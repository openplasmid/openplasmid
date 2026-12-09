"""Offline peptide-tag, canonical DNA motif and saved-primer annotation scanners."""

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from hashlib import sha256
import json
from uuid import uuid4

from Bio.Data import CodonTable
from Bio.SeqFeature import SeqFeature

from openplasmid.domain.coordinates import SelectionSegment
from openplasmid.domain.features import (
    ANNOTATION_CURATION_QUALIFIER,
    OFFLINE_MOTIF_CURATION,
)
from openplasmid.domain.primers import PrimerRevision, SavedPrimerPair
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.operations.annotation_support import (
    AnnotationEdit,
    isReferenceOnlyStrand,
    buildFeatureLocation,
    featureLocus,
    finishAnnotationEdit,
    revisionFeatureIds,
    validateFeatureType,
    validateLabel,
)
from openplasmid.operations.conversion import (
    CodonPlacement,
    GeneticCodePreference,
    geneticCodeProblem,
    translateAllCds,
    translateCodon,
)
from openplasmid.operations.orfs import OrfOptions, scanOrfs
from openplasmid.operations.pcr import PcrSettings, previewPrimerBindings
from openplasmid.operations.search import MAX_SEARCH_HITS, iterExactDnaHits


@dataclass(frozen=True, slots=True)
class OfflineMotifHit:
    """One deterministic offline motif, peptide-tag, or saved-primer match."""

    hitId: str
    label: str
    featureType: str
    category: str
    parts: tuple[SelectionSegment, ...]
    strand: int
    matchedSequence: str
    evidence: str
    alreadyAnnotated: bool = False
    overlappingLabels: tuple[str, ...] = ()
    extraQualifiers: tuple[tuple[str, tuple[str, ...]], ...] = ()
    referenceOnly: bool = False


@dataclass(frozen=True, slots=True)
class OfflineMotifReview:
    """Offline scan summary for a single immutable sequence revision."""

    revisionId: str
    tableId: int
    hits: tuple[OfflineMotifHit, ...]
    truncatedMotifs: tuple[str, ...] = ()


# Ordered longest/most-specific first so shorter embedded tags are subsumed cleanly.
_PEPTIDE_TAGS: tuple[tuple[str, str], ...] = (
    ("3xFLAG", "DYKDHDGDYKDHDIDYKDDDDK"),
    ("E2A", "QCTNYALLKLAGDVESNPGP"),
    ("F2A", "VKQTLNFDLLKLAGDVESNPGP"),
    ("P2A", "ATNFSLLKQAGDVEENPGP"),
    ("T2A", "EGRGSLLTCGDVEENPGP"),
    ("V5", "GKPIPNPLLGLDST"),
    ("Myc", "EQKLISEEDL"),
    ("HA", "YPYDVPDYA"),
    ("8xHis", "HHHHHHHH"),
    ("6xHis", "HHHHHH"),
    ("FLAG", "DYKDDDDK"),
    ("Strep-II", "WSHPQFEK"),
    ("HRV 3C site", "LEVLFQGP"),
    ("TEV site", "ENLYFQG"),
    ("TEV site", "ENLYFQS"),
    ("SV40 NLS", "PKKKRKV"),
    ("Thrombin site", "LVPRGS"),
    ("Sortase A tag", "LPETGG"),
)

_DNA_MOTIFS: tuple[tuple[str, str, str, tuple[tuple[str, tuple[str, ...]], ...]], ...] = (
    ("loxP", "ATAACTTCGTATAGCATACATTATACGAAGTTAT", "misc_recomb", ()),
    ("FRT", "GAAGTTCCTATTCTCTAGAAAGTATAGGAACTTC", "misc_recomb", ()),
    ("attB1", "ACAAGTTTGTACAAAAAAGCAGGCT", "misc_recomb", ()),
    ("attB2", "ACCACTTTGTACAAGAAAGCTGGGT", "misc_recomb", ()),
    ("T7 promoter", "TAATACGACTCACTATAGG", "promoter", ()),
    ("SP6 promoter", "ATTTAGGTGACACTATAG", "promoter", ()),
    ("T3 promoter", "AATTAACCCTCACTAAAG", "promoter", ()),
    ("lacO", "AATTGTGAGCGGATAACAATT", "regulatory", (("regulatory_class", ("operator",)),)),
)

_POLYA_MOTIF = ("poly(A) signal", "AATAAA", "polyA_signal", ())


def _hitId(
    label: str, featureType: str, category: str,
    parts: tuple[SelectionSegment, ...], strand: int,
) -> str:
    payload = json.dumps((label, featureType, category, parts, strand), separators=(",", ":"))
    return sha256(payload.encode("utf-8")).hexdigest()[:24]


def _codonsToParts(
    codons: Sequence[CodonPlacement], strand: int,
) -> tuple[SelectionSegment, ...]:
    """Coalesce strand-ordered codon base indices into exact half-open SelectionSegments."""
    orderedBases = [pos for codon in codons for pos in codon.positions]
    if not orderedBases:
        return ()
    parts: list[SelectionSegment] = []
    curStart = orderedBases[0]
    curEnd = curStart + 1
    for pos in orderedBases[1:]:
        if strand == 1 and pos == curEnd:
            curEnd += 1
        elif strand == -1 and pos == curStart - 1:
            curStart -= 1
        else:
            parts.append((curStart, curEnd))
            curStart = pos
            curEnd = pos + 1
    parts.append((curStart, curEnd))
    return tuple(parts)


def _partsBaseSet(parts: tuple[SelectionSegment, ...]) -> set[int]:
    return {pos for start, end in parts for pos in range(start, end)}


def _existingAnnotationContext(
    revision: SequenceRevision,
    parts: tuple[SelectionSegment, ...],
    strand: int,
    label: str,
) -> tuple[bool, tuple[str, ...]]:
    normalizedLabel = label.strip().casefold()
    sameLocus = False
    overlaps: list[str] = []
    for feature in revision.features:
        if feature.type.casefold() == "source":
            continue
        locus = None if revision.hasUnverifiedFeatureTraversal(feature) else featureLocus(feature)
        if (
            locus == (parts, strand)
            and feature.label.strip().casefold() == normalizedLabel
        ):
            sameLocus = True
        elif feature.strand == strand and any(
            part.isSelectable and part.start is not None and part.end is not None
            and max(start, part.start) < min(end, part.end)
            for part in feature.parts
            for start, end in parts
        ):
            overlaps.append(feature.label)
    return sameLocus, tuple(dict.fromkeys(overlaps))


def _scanTagInStream(
    revision: SequenceRevision,
    tagLabel: str,
    peptide: str,
    protein: str,
    codons: Sequence[CodonPlacement],
    strand: int,
    sourceName: str,
    hits: list[OfflineMotifHit],
    seenKeys: set[tuple[tuple[SelectionSegment, ...], int, str]],
    coveredByLongerTag: dict[int, list[set[int]]],
) -> None:
    startIdx = 0
    while (foundAt := protein.find(peptide, startIdx)) != -1:
        startIdx = foundAt + 1
        matchedCodons = codons[foundAt:foundAt + len(peptide)]
        parts = _codonsToParts(matchedCodons, strand)
        if not parts or not revision.containsStrandParts(parts, strand):
            continue
        key = (parts, strand, tagLabel)
        if key in seenKeys:
            continue
        baseSet = _partsBaseSet(parts)
        # Suppress shorter embedded tags (e.g. 6xHis inside 8xHis, FLAG inside 3xFLAG).
        if any(baseSet.issubset(existing) for existing in coveredByLongerTag.get(strand, ())):
            continue
        seenKeys.add(key)
        coveredByLongerTag.setdefault(strand, []).append(baseSet)
        already, overlaps = _existingAnnotationContext(revision, parts, strand, tagLabel)
        hits.append(OfflineMotifHit(
            hitId=_hitId(tagLabel, "misc_feature", "peptide_tag", parts, strand),
            label=tagLabel,
            featureType="misc_feature",
            category="peptide_tag",
            parts=parts,
            strand=strand,
            matchedSequence=peptide,
            evidence=f"Translated peptide tag ({peptide}) in {sourceName}",
            alreadyAnnotated=already,
            overlappingLabels=overlaps,
        ))


def _scanCodingStream(
    revision: SequenceRevision,
    protein: str,
    codons: Sequence[CodonPlacement],
    strand: int,
    sourceName: str,
    hits: list[OfflineMotifHit],
    seenKeys: set[tuple[tuple[SelectionSegment, ...], int, str]],
    coveredByLongerTag: dict[int, list[set[int]]],
) -> None:
    for tagLabel, peptide in _PEPTIDE_TAGS:
        _scanTagInStream(
            revision, tagLabel, peptide, protein, codons, strand,
            sourceName, hits, seenKeys, coveredByLongerTag,
        )


def _translateCandidateCodons(
    forwardLetters: str,
    reverseLetters: str,
    parts: tuple[SelectionSegment, ...],
    strand: int,
    table: CodonTable.CodonTable,
    tableId: int,
) -> tuple[str, tuple[CodonPlacement, ...]]:
    positions = [
        pos
        for start, end in parts
        for pos in (range(start, end) if strand == 1 else range(end - 1, start - 1, -1))
    ]
    letters = forwardLetters if strand == 1 else reverseLetters
    codons: list[CodonPlacement] = []
    for index, offset in enumerate(range(0, len(positions) - len(positions) % 3, 3)):
        first, center, last = positions[offset:offset + 3]
        aa = translateCodon(letters[first] + letters[center] + letters[last], table, tableId)
        codons.append(CodonPlacement(index, aa, (first, center, last), center, strand))
    return "".join(codon.aminoAcid for codon in codons), tuple(codons)


def scanPeptideTags(
    revision: SequenceRevision,
    *,
    tableId: int = 1,
    includeOrfs: bool = True,
    isCanceled: Callable[[], bool] = lambda: False,
) -> tuple[OfflineMotifHit, ...]:
    """Scan translated CDS features and complete ORFs for canonical epitope/cleavage/2A tags."""
    if revision.moleculeType != "DNA":
        raise ValueError("Peptide tag detection requires a DNA record.")
    if problem := geneticCodeProblem(tableId):
        raise ValueError(problem)
    hits: list[OfflineMotifHit] = []
    seenKeys: set[tuple[tuple[SelectionSegment, ...], int, str]] = set()
    coveredByLongerTag: dict[int, list[set[int]]] = {}

    preference = GeneticCodePreference(tableId=tableId)
    streams: list[tuple[str, Sequence[CodonPlacement], int, str]] = []
    for cds in translateAllCds(revision, preference):
        if isCanceled():
            raise InterruptedError("Motif scan was canceled.")
        if not cds.isValid or cds.strand not in (1, -1):
            continue
        streams.append((cds.proteinSequence, cds.codons, cds.strand, f"CDS {cds.label}"))

    if includeOrfs:
        orfReview = scanOrfs(
            revision, tableId=tableId,
            options=OrfOptions(minimumAa=20, includeNoStop=False),
            isCanceled=isCanceled,
        )
        forwardLetters = revision.sequence.upper()
        reverseLetters = forwardLetters.translate(str.maketrans("ACGTURYSWKMBDHVN", "TGCAAYRWSMKVHDBN"))
        table = CodonTable.unambiguous_dna_by_id[tableId]
        for candidate in orfReview.candidates:
            if isCanceled():
                raise InterruptedError("Motif scan was canceled.")
            protein, codons = _translateCandidateCodons(
                forwardLetters, reverseLetters, candidate.parts, candidate.strand, table, tableId,
            )
            streams.append((
                protein,
                codons,
                candidate.strand,
                f"ORF ({candidate.lengthAa:,} aa, frame {candidate.frame:+d})",
            ))

    # Scan longest/most-specific tags first across all streams so longer ORF tags subsume shorter CDS tags.
    for tagLabel, peptide in _PEPTIDE_TAGS:
        if isCanceled():
            raise InterruptedError("Motif scan was canceled.")
        for protein, codons, strand, sourceName in streams:
            _scanTagInStream(
                revision, tagLabel, peptide, protein, codons, strand,
                sourceName, hits, seenKeys, coveredByLongerTag,
            )
    return tuple(hits)


def scanCanonicalMotifs(
    revision: SequenceRevision,
    *,
    includeCanonical: bool = True,
    includePolyA: bool = False,
    onTruncated: Callable[[str], None] | None = None,
    isCanceled: Callable[[], bool] = lambda: False,
) -> tuple[OfflineMotifHit, ...]:
    """Scan both strands for canonical plasmid promoters, operators and recombination sites."""
    if revision.moleculeType != "DNA":
        raise ValueError("DNA motif detection requires a DNA record.")
    circular = revision.topology == "circular"
    if includeCanonical and includePolyA:
        motifs: tuple[tuple[str, str, str, tuple[tuple[str, str], ...]], ...] = (*_DNA_MOTIFS, _POLYA_MOTIF)
    elif includeCanonical:
        motifs = _DNA_MOTIFS
    elif includePolyA:
        motifs = (_POLYA_MOTIF,)
    else:
        motifs = ()
    hits: list[OfflineMotifHit] = []
    sequence = revision.sequence.upper()
    for label, pattern, featureType, extraQualifiers in motifs:
        if isCanceled():
            raise InterruptedError("Motif scan was canceled.")
        accepted = 0
        for match in iterExactDnaHits(sequence, pattern, circular=circular, isCanceled=isCanceled):
            parts = match.segments
            if not revision.containsStrandParts(parts, match.strand):
                continue
            if accepted == MAX_SEARCH_HITS:
                if onTruncated is not None:
                    onTruncated(label)
                break
            accepted += 1
            already, overlaps = _existingAnnotationContext(revision, parts, match.strand, label)
            hits.append(OfflineMotifHit(
                hitId=_hitId(label, featureType, "dna_motif", parts, match.strand),
                label=label,
                featureType=featureType,
                category="dna_motif",
                parts=parts,
                strand=match.strand,
                matchedSequence=pattern,
                evidence=f"Exact canonical {label} DNA motif ({len(pattern)} bp)",
                alreadyAnnotated=already,
                overlappingLabels=overlaps,
                extraQualifiers=extraQualifiers,
                referenceOnly=isReferenceOnlyStrand(revision, match.strand),
            ))
    return tuple(hits)


def scanSavedPrimerLabels(
    revision: SequenceRevision,
    savedPrimerPairs: Sequence[SavedPrimerPair],
    *,
    isCanceled: Callable[[], bool] = lambda: False,
) -> tuple[OfflineMotifHit, ...]:
    """Scan saved project or session primers for exact binding footprints."""
    if revision.moleculeType != "DNA" or not savedPrimerPairs:
        return ()
    seenPrimers: dict[tuple[str, str, int], tuple[str, PrimerRevision]] = {}
    for pair in savedPrimerPairs:
        for member in (pair.forward, pair.reverse):
            name = member.name.strip() or f"{pair.name}"
            key = (name, member.sequence, member.tailLength)
            if len(member.annealingSequence) >= 4 and key not in seenPrimers:
                seenPrimers[key] = (name, member)
    settings = PcrSettings(
        bindingMode="exact",
        allowStickyTemplate=(revision.duplexGeometry is not None),
    )
    hits: list[OfflineMotifHit] = []
    seenLoci: set[tuple[tuple[SelectionSegment, ...], int, str]] = set()
    for displayName, primer in seenPrimers.values():
        if isCanceled():
            raise InterruptedError("Motif scan was canceled.")
        preview = previewPrimerBindings(revision, primer, settings, isCanceled=isCanceled)
        if isCanceled():
            raise InterruptedError("Motif scan was canceled.")
        for site in preview.sites:
            parts = site.sourceSegments
            if not revision.containsStrandParts(parts, site.strand):
                continue
            key = (parts, site.strand, displayName)
            if key in seenLoci:
                continue
            seenLoci.add(key)
            already, overlaps = _existingAnnotationContext(revision, parts, site.strand, displayName)
            tailNote = f" + {len(site.tailSequence)} nt 5′ tail" if site.tailSequence else ""
            hits.append(OfflineMotifHit(
                hitId=_hitId(displayName, "primer_bind", "saved_primer", parts, site.strand),
                label=displayName,
                featureType="primer_bind",
                category="saved_primer",
                parts=parts,
                strand=site.strand,
                matchedSequence=site.annealingSequence,
                evidence=f"Saved primer {displayName} ({len(site.annealingSequence)} bp binding{tailNote})",
                alreadyAnnotated=already,
                overlappingLabels=overlaps,
            ))
    return tuple(hits)


def scanOfflineMotifs(
    revision: SequenceRevision,
    *,
    tableId: int = 1,
    includePeptideTags: bool = True,
    includeDnaMotifs: bool = True,
    includePolyA: bool = False,
    savedPrimerPairs: Sequence[SavedPrimerPair] = (),
    isCanceled: Callable[[], bool] = lambda: False,
) -> OfflineMotifReview:
    """Run selected offline sequence-level peptide tag, DNA motif and saved-primer scans."""
    if revision.moleculeType != "DNA":
        raise ValueError("Offline tag & motif scanning requires a DNA record.")
    hits: list[OfflineMotifHit] = []
    truncated: list[str] = []
    if includePeptideTags:
        hits.extend(scanPeptideTags(revision, tableId=tableId, isCanceled=isCanceled))
    if includeDnaMotifs or includePolyA:
        hits.extend(scanCanonicalMotifs(
            revision, includeCanonical=includeDnaMotifs, includePolyA=includePolyA,
            isCanceled=isCanceled, onTruncated=truncated.append,
        ))
    if savedPrimerPairs:
        hits.extend(scanSavedPrimerLabels(revision, savedPrimerPairs, isCanceled=isCanceled))
    ordered = sorted(
        hits,
        key=lambda item: (item.alreadyAnnotated, item.parts[0][0], item.label.casefold(), item.strand),
    )
    return OfflineMotifReview(revision.revisionId, tableId, tuple(ordered), tuple(truncated))


def acceptOfflineMotifs(
    revision: SequenceRevision,
    review: OfflineMotifReview,
    selected: frozenset[OfflineMotifHit],
    *,
    recordId: str | None = None,
) -> AnnotationEdit:
    """Apply selected offline motif hits as an undoable annotation edit."""
    if revision.revisionId != review.revisionId:
        raise ValueError("The sequence changed. Scan for tags & motifs again.")
    applicable = [hit for hit in review.hits if hit in selected and not hit.alreadyAnnotated]
    if not applicable:
        return AnnotationEdit(revision)
    for hit in applicable:
        if hit.category == "dna_motif" and isReferenceOnlyStrand(revision, hit.strand):
            raise ValueError("A reverse reference-only match on single-stranded DNA cannot be adopted.")
        if not revision.containsStrandParts(hit.parts, hit.strand):
            raise ValueError("A motif hit includes positions without bases on its annotated strand.")

    payload = revision.toSeqRecord(resolveSnapgeneDirection=True)
    featureIds = revisionFeatureIds(revision)
    firstId: str | None = None
    for hit in applicable:
        qualifiers: dict[str, list[str]] = {
            "label": [validateLabel(hit.label)],
            ANNOTATION_CURATION_QUALIFIER: [OFFLINE_MOTIF_CURATION],
            "note": [hit.evidence],
        }
        for key, values in hit.extraQualifiers:
            qualifiers[key] = list(values)
        feature = SeqFeature(
            buildFeatureLocation(revision, hit.parts, hit.strand),
            type=validateFeatureType(hit.featureType),
            qualifiers=qualifiers,
        )
        featureId = str(uuid4())
        payload.features.append(feature)
        featureIds.append(featureId)
        if firstId is None:
            firstId = featureId
    return finishAnnotationEdit(
        revision, payload, featureIds, recordId=recordId, featureId=firstId,
    )
