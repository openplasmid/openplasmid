"""Offline peptide-tag, canonical DNA motif and saved-primer annotation scanners."""

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
import json
import re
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
)
from openplasmid.operations.orfs import OrfCandidate, OrfOptions, scanOrfs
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


_COMPLEMENT_TABLE = str.maketrans("ACGTURYSWKMBDHVN", "TGCAAYRWSMKVHDBN")
_DEFINITE_DNA_LETTERS = frozenset("ACGT")

# Ordered longest/most-specific first so shorter embedded tags are subsumed cleanly.
_PEPTIDE_MOTIF_SPECS: tuple[tuple[str, str, str, str], ...] = (
    ("SBP-tag", "MDEKTTGWRGGHVVEGLAGELEQLRARLEHHPQGQREP", "misc_feature", "any"),
    ("3xHA", "YPYDVPDYAGYPYDVPDYAGSYPYDVPDYA", "misc_feature", "any"),
    ("Twin-Strep-tag", "SAWSHPQFEKGGGSGGGSGGSAWSHPQFEK", "misc_feature", "any"),
    ("Twin-Strep-tag", "WSHPQFEKGGGSGGGSGGSAWSHPQFEK", "misc_feature", "any"),
    ("3xHA", "YPYDVPDYAYPYDVPDYAYPYDVPDYA", "misc_feature", "any"),
    ("CBP-tag", "KRRWKKNFIAVSAANRFKKISSSGAL", "misc_feature", "any"),
    ("F2A", "GSGVKQTLNFDLLKLAGDVESNPGP", "misc_feature", "any"),
    ("3xFLAG", "DYKDDDDKDYKDDDDKDYKDDDDK", "misc_feature", "any"),
    ("E2A", "GSGQCTNYALLKLAGDVESNPGP", "misc_feature", "any"),
    ("tPA signal", "MDAMKRGLCCVLLLCGAVFVSPS", "sig_peptide", "nterm"),
    ("3xFLAG", "DYKDHDGDYKDHDIDYKDDDDK", "misc_feature", "any"),
    ("F2A", "VKQTLNFDLLKLAGDVESNPGP", "misc_feature", "any"),
    ("P2A", "GSGATNFSLLKQAGDVEENPGP", "misc_feature", "any"),
    ("PelB signal", "MKYLLPTAAAGLLLLAAQPAMA", "sig_peptide", "nterm"),
    ("IgK leader", "METDTLLLWVLLLWVPGSTGD", "sig_peptide", "nterm"),
    ("OmpA signal", "MKKTAIAIAVALAGFATVAQA", "sig_peptide", "nterm"),
    ("T2A", "GSGEGRGSLLTCGDVEENPGP", "misc_feature", "any"),
    ("E2A", "QCTNYALLKLAGDVESNPGP", "misc_feature", "any"),
    ("IL-2 signal", "MYRMQLLSCIALSLALVTNS", "sig_peptide", "nterm"),
    ("gp67 signal", "MVSAIVLYVLLAAAAHSAFA", "sig_peptide", "nterm"),
    ("DsbA signal", "MKKIWLALAGLVLAFSASA", "sig_peptide", "nterm"),
    ("P2A", "ATNFSLLKQAGDVEENPGP", "misc_feature", "any"),
    ("T2A", "EGRGSLLTCGDVEENPGP", "misc_feature", "any"),
    ("Nucleoplasmin bipartite NLS", "KRPAATKKAGQAKKKK", "misc_feature", "any"),
    ("SpyTag003", "RGVPHIVMVDAYKRYK", "misc_feature", "any"),
    ("AviTag", "GLNDIFEAQKIEWHE", "misc_feature", "any"),
    ("S-tag", "KETAAAKFERQHMDS", "misc_feature", "any"),
    ("KRAS4B CAAX", "KKKKKKSKTKCVIM", "misc_feature", "cterm"),
    ("OLLAS", "SGFANELGPRLMGK", "misc_feature", "any"),
    ("V5", "GKPIPNPLLGLDST", "misc_feature", "any"),
    ("ALFA-tag", "SRLEEELRRRLTE", "misc_feature", "any"),
    ("E-tag", "GAPVPYPDPLEPR", "misc_feature", "any"),
    ("SpyTag", "AHIVMVDAYKPTK", "misc_feature", "any"),
    ("Spot-tag", "PDRVRAVSHWSS", "misc_feature", "any"),
    ("HiBiT", "VSGWRLFKKIS", "misc_feature", "any"),
    ("Myc", "EQKLISEEDL", "misc_feature", "any"),
    ("HA", "YPYDVPDYA", "misc_feature", "any"),
    ("HIV-1 Rev NES", "LPPLERLTL", "misc_feature", "any"),
    ("c-Myc NLS", "PAAKRVKLD", "misc_feature", "any"),
    ("FLAG", "DYKDDDDK", "misc_feature", "any"),
    ("HRV 3C site", "LEVLFQGP", "misc_feature", "any"),
    ("Strep-II", "WSHPQFEK", "misc_feature", "any"),
    ("SV40 NLS", "PKKKRKV", "misc_feature", "any"),
    ("Factor Xa site", "LGIEGR", "misc_feature", "any"),
    ("Sortase A tag", "LPETGG", "misc_feature", "any"),
    ("Thrombin site", "LVPRGS", "misc_feature", "any"),
    ("Enterokinase site", "DDDDK", "misc_feature", "any"),
    ("Factor Xa site", "IEGRG", "misc_feature", "any"),
    ("Factor Xa site", "IEGR", "misc_feature", "factor_xa"),
    ("HDEL", "HDEL", "misc_feature", "cterm"),
    ("KDEL", "KDEL", "misc_feature", "cterm"),
)

_POLY_HIS_RE = re.compile(r"H{6,}")
_TEV_SITE_RE = re.compile(r"ENLYFQ[ACDEFGHIKLMNQRSTVWY]")

_PEPTIDE_TAGS: tuple[tuple[str, str], ...] = tuple(
    (label, peptide) for label, peptide, _ftype, _rule in _PEPTIDE_MOTIF_SPECS
)

_PEPTIDE_MOTIF_RULES: dict[tuple[str, str], tuple[str, str]] = {
    (label, peptide): (ftype, rule)
    for label, peptide, ftype, rule in _PEPTIDE_MOTIF_SPECS
}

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
    *,
    featureType: str = "",
) -> tuple[bool, tuple[str, ...]]:
    normalizedLabel = label.strip().casefold()
    firstWord = normalizedLabel.split()[0] if normalizedLabel else ""
    featureTypeFold = featureType.strip().casefold()
    candBases = _partsBaseSet(parts)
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
            continue
        if feature.strand == strand and any(
            part.isSelectable and part.start is not None and part.end is not None
            and max(start, part.start) < min(end, part.end)
            for part in feature.parts
            for start, end in parts
        ):
            overlaps.append(feature.label)
            featBases = {
                pos
                for part in feature.parts
                if part.isSelectable and part.start is not None and part.end is not None
                for pos in range(part.start, part.end)
            }
            if candBases and featBases:
                interCount = len(candBases & featBases)
                sameOrCont = candBases <= featBases or interCount >= 0.85 * max(len(candBases), len(featBases))
                featLabelFold = feature.label.strip().casefold()
                if sameOrCont and (
                    featLabelFold == normalizedLabel
                    or (featureTypeFold and feature.type.casefold() == featureTypeFold and firstWord and firstWord in featLabelFold)
                ):
                    sameLocus = True
    return sameLocus, tuple(dict.fromkeys(overlaps))


def _mapOrfSliceToParts(
    parts: tuple[SelectionSegment, ...],
    strand: int,
    ntStart: int,
    ntEnd: int,
) -> tuple[SelectionSegment, ...]:
    """Map coding-order nucleotide range [ntStart, ntEnd) onto physical SelectionSegments lazily."""
    mapped: list[SelectionSegment] = []
    cursor = 0
    for partStart, partEnd in parts:
        partLen = partEnd - partStart
        segEnd = cursor + partLen
        ovStart = max(ntStart, cursor)
        ovEnd = min(ntEnd, segEnd)
        if ovStart < ovEnd:
            localStart = ovStart - cursor
            localEnd = ovEnd - cursor
            if strand == 1:
                mapped.append((partStart + localStart, partStart + localEnd))
            else:
                mapped.append((partEnd - localEnd, partEnd - localStart))
        cursor = segEnd
    return tuple(mapped)


def _passesPeptidePositionRule(
    positionRule: str,
    foundAt: int,
    matchEnd: int,
    proteinCodingLen: int,
    streamIntervals: Sequence[tuple[int, int]],
    *,
    protein: str = "",
    peptide: str = "",
) -> bool:
    if positionRule == "any":
        return True
    if positionRule == "nterm":
        if foundAt <= 5:
            return True
        if peptide.startswith("M") and foundAt <= 60 and "M" in protein[:foundAt]:
            return True
        return False
    if positionRule == "cterm":
        return matchEnd == proteinCodingLen
    if positionRule == "factor_xa":
        if foundAt <= 35:
            return True
        return any(max(0, tStart - matchEnd, foundAt - tEnd) <= 35 for tStart, tEnd in streamIntervals)
    return True


def _emitMatchedPeptideHit(
    revision: SequenceRevision,
    tagLabel: str,
    featureType: str,
    peptide: str,
    foundAt: int,
    matchEnd: int,
    codons: Sequence[CodonPlacement] | None,
    orfParts: tuple[SelectionSegment, ...] | None,
    strand: int,
    sourceName: str,
    hits: list[OfflineMotifHit],
    seenKeys: set[tuple[tuple[SelectionSegment, ...], int, str]],
    coveredByLongerTag: dict[int, list[set[int]]],
    streamIntervals: list[tuple[int, int]],
) -> None:
    if codons is not None:
        parts = _codonsToParts(codons[foundAt:matchEnd], strand)
    elif orfParts is not None:
        parts = _mapOrfSliceToParts(orfParts, strand, foundAt * 3, matchEnd * 3)
    else:
        return
    if not parts or not revision.containsStrandParts(parts, strand):
        return
    if len(peptide) > 4:
        streamIntervals.append((foundAt, matchEnd))
    key = (parts, strand, tagLabel)
    if key in seenKeys:
        return
    baseSet = _partsBaseSet(parts)
    # Suppress shorter embedded tags (e.g. 6xHis inside 8xHis, FLAG inside 3xFLAG).
    if any(baseSet.issubset(existing) for existing in coveredByLongerTag.get(strand, ())):
        return
    seenKeys.add(key)
    coveredByLongerTag.setdefault(strand, []).append(baseSet)
    already, overlaps = _existingAnnotationContext(
        revision, parts, strand, tagLabel, featureType=featureType,
    )
    hits.append(OfflineMotifHit(
        hitId=_hitId(tagLabel, featureType, "peptide_tag", parts, strand),
        label=tagLabel,
        featureType=featureType,
        category="peptide_tag",
        parts=parts,
        strand=strand,
        matchedSequence=peptide,
        evidence=f"Translated peptide tag ({peptide}) in {sourceName}",
        alreadyAnnotated=already,
        overlappingLabels=overlaps,
    ))


def _scanTagInStream(
    revision: SequenceRevision,
    tagLabel: str,
    peptide: str,
    protein: str,
    proteinCodingLen: int,
    codons: Sequence[CodonPlacement] | None,
    orfParts: tuple[SelectionSegment, ...] | None,
    strand: int,
    sourceName: str,
    hits: list[OfflineMotifHit],
    seenKeys: set[tuple[tuple[SelectionSegment, ...], int, str]],
    coveredByLongerTag: dict[int, list[set[int]]],
    streamIntervals: list[tuple[int, int]],
) -> None:
    featureType, positionRule = _PEPTIDE_MOTIF_RULES.get((tagLabel, peptide), ("misc_feature", "any"))
    peptideLen = len(peptide)
    startIdx = 0
    while (foundAt := protein.find(peptide, startIdx)) != -1:
        startIdx = foundAt + 1
        matchEnd = foundAt + peptideLen
        if not _passesPeptidePositionRule(
            positionRule, foundAt, matchEnd, proteinCodingLen, streamIntervals,
            protein=protein, peptide=peptide,
        ):
            continue
        _emitMatchedPeptideHit(
            revision, tagLabel, featureType, peptide, foundAt, matchEnd,
            codons, orfParts, strand, sourceName,
            hits, seenKeys, coveredByLongerTag, streamIntervals,
        )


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
    proteinCodingLen = len(protein.rstrip("*"))
    streamIntervals: list[tuple[int, int]] = []
    for tagLabel, peptide in _PEPTIDE_TAGS:
        _scanTagInStream(
            revision, tagLabel, peptide, protein, proteinCodingLen, codons, None, strand,
            sourceName, hits, seenKeys, coveredByLongerTag, streamIntervals,
        )


@lru_cache(maxsize=8)
def _dicodonTable(tableId: int) -> tuple[dict[str, str], dict[str, str]]:
    table = CodonTable.unambiguous_dna_by_id[tableId]
    codons = {f"{a}{b}{c}": table.forward_table.get(f"{a}{b}{c}", "*") for a in "ACGT" for b in "ACGT" for c in "ACGT"}
    dicodons = {c1 + c2: aa1 + aa2 for c1, aa1 in codons.items() for c2, aa2 in codons.items()}
    return dicodons, codons


def _translateOrfFast(
    forwardLetters: str,
    reverseLetters: str,
    parts: tuple[SelectionSegment, ...],
    strand: int,
    tableId: int,
    codonMap: dict[str, str],
) -> str:
    codingDna = "".join(
        forwardLetters[start:end] if strand == 1 else reverseLetters[start:end][::-1]
        for start, end in parts
    )
    limit = len(codingDna) - len(codingDna) % 3
    if limit <= 0:
        return ""
    if set(codingDna[:limit]) <= _DEFINITE_DNA_LETTERS:
        dicodons, singleCodons = _dicodonTable(tableId)
        limit6 = limit - (limit % 6)
        seq6 = codingDna[:limit6]
        res = "".join(dicodons[seq6[i:i + 6]] for i in range(0, limit6, 6))
        if limit > limit6:
            res += singleCodons[codingDna[limit6:limit]]
        return res
    return "".join(codonMap.get(codingDna[i:i + 3], "X") for i in range(0, limit, 3))


def scanPeptideTags(
    revision: SequenceRevision,
    *,
    tableId: int = 1,
    includeOrfs: bool = True,
    precomputedOrfs: Sequence[OrfCandidate] | None = None,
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
    # Each stream: (protein, codingLen, codonsOrNone, orfPartsOrNone, strand, sourceName, intervals)
    streams: list[tuple[
        str, int, Sequence[CodonPlacement] | None, tuple[SelectionSegment, ...] | None,
        int, str, list[tuple[int, int]],
    ]] = []
    for cds in translateAllCds(revision, preference):
        if isCanceled():
            raise InterruptedError("Motif scan was canceled.")
        if not cds.isValid or cds.strand not in (1, -1):
            continue
        streams.append((
            cds.proteinSequence,
            len(cds.proteinSequence.rstrip("*")),
            cds.codons,
            None,
            cds.strand,
            f"CDS {cds.label}",
            [],
        ))

    if includeOrfs:
        shortOrfs = scanOrfs(
            revision, tableId=tableId,
            options=OrfOptions(minimumAa=6, includeNoStop=False),
            isCanceled=isCanceled,
        ).candidates
        if precomputedOrfs is not None:
            seenOrfKeys = {(c.parts, c.strand) for c in precomputedOrfs if c.hasStop}
            orfCandidates = (
                *(c for c in precomputedOrfs if c.hasStop),
                *(c for c in shortOrfs if c.hasStop and (c.parts, c.strand) not in seenOrfKeys),
            )
        else:
            orfCandidates = tuple(c for c in shortOrfs if c.hasStop)
        forwardLetters = revision.sequence.upper()
        reverseLetters = forwardLetters.translate(_COMPLEMENT_TABLE)
        table = CodonTable.unambiguous_dna_by_id[tableId]
        codonMap = {**table.forward_table, **dict.fromkeys(table.stop_codons, "*")}
        for candidate in orfCandidates:
            if isCanceled():
                raise InterruptedError("Motif scan was canceled.")
            protein = _translateOrfFast(
                forwardLetters, reverseLetters, candidate.parts, candidate.strand, tableId, codonMap,
            )
            streams.append((
                protein,
                len(protein.rstrip("*")),
                None,
                candidate.parts,
                candidate.strand,
                f"ORF ({candidate.lengthAa:,} aa, frame {candidate.frame:+d})",
                [],
            ))

    if not streams:
        return tuple(hits)

    joinedProteins = "|".join(stream[0] for stream in streams)
    if "HHHHHH" in joinedProteins:
        for protein, _codingLen, codons, orfParts, strand, sourceName, streamIntervals in streams:
            if "HHHHHH" not in protein:
                continue
            for match in _POLY_HIS_RE.finditer(protein):
                polySeq = match.group(0)
                _emitMatchedPeptideHit(
                    revision, f"{len(polySeq)}xHis", "misc_feature", polySeq,
                    match.start(), match.end(), codons, orfParts, strand, sourceName,
                    hits, seenKeys, coveredByLongerTag, streamIntervals,
                )
    if "ENLYFQ" in joinedProteins:
        for protein, _codingLen, codons, orfParts, strand, sourceName, streamIntervals in streams:
            if "ENLYFQ" not in protein:
                continue
            for match in _TEV_SITE_RE.finditer(protein):
                _emitMatchedPeptideHit(
                    revision, "TEV site", "misc_feature", match.group(0),
                    match.start(), match.end(), codons, orfParts, strand, sourceName,
                    hits, seenKeys, coveredByLongerTag, streamIntervals,
                )
    # Scan longest/most-specific tags first across all streams so longer ORF tags subsume shorter CDS tags.
    for tagLabel, peptide in _PEPTIDE_TAGS:
        if isCanceled():
            raise InterruptedError("Motif scan was canceled.")
        if peptide not in joinedProteins:
            continue
        for protein, proteinCodingLen, codons, orfParts, strand, sourceName, streamIntervals in streams:
            if peptide not in protein:
                continue
            _scanTagInStream(
                revision, tagLabel, peptide, protein, proteinCodingLen, codons, orfParts,
                strand, sourceName, hits, seenKeys, coveredByLongerTag, streamIntervals,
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
            already, overlaps = _existingAnnotationContext(
                revision, parts, match.strand, label, featureType=featureType,
            )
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
        sites = preview.sites
        if not sites and primer.tailLength == 0 and len(primer.sequence) >= 16:
            maxCore = min(len(primer.sequence) - 1, 35)
            for coreLen in range(maxCore, 14, -1):
                if isCanceled():
                    raise InterruptedError("Motif scan was canceled.")
                tailed = PrimerRevision(
                    name=primer.name,
                    sequence=primer.sequence,
                    tailLength=len(primer.sequence) - coreLen,
                    modifications=primer.modifications,
                    allowDegenerate=primer.allowDegenerate,
                )
                tailPreview = previewPrimerBindings(revision, tailed, settings, isCanceled=isCanceled)
                if tailPreview.sites:
                    sites = tailPreview.sites
                    break
        for site in sites:
            parts = site.sourceSegments
            if not revision.containsStrandParts(parts, site.strand):
                continue
            key = (parts, site.strand, displayName)
            if key in seenLoci:
                continue
            seenLoci.add(key)
            already, overlaps = _existingAnnotationContext(
                revision, parts, site.strand, displayName, featureType="primer_bind",
            )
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
    precomputedOrfs: Sequence[OrfCandidate] | None = None,
    isCanceled: Callable[[], bool] = lambda: False,
) -> OfflineMotifReview:
    """Run selected offline sequence-level peptide tag, DNA motif and saved-primer scans."""
    if revision.moleculeType != "DNA":
        raise ValueError("Offline tag & motif scanning requires a DNA record.")
    hits: list[OfflineMotifHit] = []
    truncated: list[str] = []
    if includePeptideTags:
        hits.extend(scanPeptideTags(
            revision, tableId=tableId, precomputedOrfs=precomputedOrfs, isCanceled=isCanceled,
        ))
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
