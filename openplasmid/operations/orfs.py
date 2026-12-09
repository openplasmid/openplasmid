"""Find contiguous candidate coding regions on either strand of a DNA revision."""

from collections.abc import Callable
from dataclasses import dataclass
from typing import Literal

from Bio.Data import CodonTable

from openplasmid.domain.coordinates import SelectionSegment
from openplasmid.domain.features import ANNOTATION_CURATION_QUALIFIER, ORF_PREDICTION_CURATION, SequenceFeature
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.operations.conversion import geneticCodeProblem, reverseComplementBases


StartCodonMode = Literal["atg", "table"]


@dataclass(frozen=True, slots=True)
class OrfOptions:
    """Choose minimum peptide length, no-stop inclusion, start codons and nesting."""

    minimumAa: int = 30
    includeNoStop: bool = True
    startCodons: StartCodonMode = "atg"
    includeNested: bool = False

    def __post_init__(self) -> None:
        if type(self.minimumAa) is not int or self.minimumAa < 1:
            raise ValueError("Minimum ORF length must be a positive number of amino acids.")
        if type(self.includeNoStop) is not bool:
            raise ValueError("Choose whether to include ORFs without a terminal stop.")
        if self.startCodons not in ("atg", "table"):
            raise ValueError("Choose 'atg' or 'table' start codons for ORF discovery.")
        if type(self.includeNested) is not bool:
            raise ValueError("Choose whether to include nested start codons.")


@dataclass(frozen=True, slots=True)
class OrfCandidate:
    """A start-initiated candidate with half-open parts in coding order and a signed frame.

    Parts include the terminal stop if present. The peptide length excludes it.
    """

    parts: tuple[SelectionSegment, ...]
    frame: int
    lengthAa: int
    hasStop: bool
    startCodon: str = "ATG"
    startContext: str = ""
    overlapsExistingCds: bool = False

    @property
    def strand(self) -> int:
        return 1 if self.frame > 0 else -1


@dataclass(frozen=True, slots=True)
class OrfReview:
    """Transient predictions for one revision, genetic code and search setting."""

    revisionId: str
    tableId: int
    options: OrfOptions
    candidates: tuple[OrfCandidate, ...]


def _scoreStartContext(
    bases: str, start: int, length: int, isCircular: bool, tableId: int,
) -> str:
    """Score deterministic Kozak (eukaryotic) or Shine-Dalgarno RBS (Code 11) context."""
    if tableId == 11:
        if isCircular:
            upstream = "".join(bases[(start - offset) % length] for offset in range(15, 3, -1))
        else:
            upstream = bases[max(0, start - 15):max(0, start - 3)]
        if "AGGAGG" in upstream:
            return "RBS (AGGAGG)"
        if any(motif in upstream for motif in ("AGGAG", "GGAGG", "AAGGA")):
            return "RBS-like"
        return ""
    if tableId != 1:
        return ""
    minus3 = bases[(start - 3) % length] if isCircular else (bases[start - 3] if start >= 3 else "")
    plus4 = bases[(start + 3) % length] if isCircular else (bases[start + 3] if start + 3 < length else "")
    hasPurineMinus3 = minus3 in ("A", "G")
    hasGPlus4 = plus4 == "G"
    if hasPurineMinus3 and hasGPlus4:
        return "Strong Kozak"
    if hasPurineMinus3 or hasGPlus4:
        return "Adequate Kozak"
    return ""


def _candidateParts(
    start: int, end: int, length: int, strand: int, lower: int,
) -> tuple[SelectionSegment, ...]:
    parts = ((start, min(end, length)),)
    if end > length:
        parts += ((0, end - length),)
    if strand == -1:
        parts = tuple((length - stop, length - begin) for begin, stop in parts)
    return tuple((lower + begin, lower + stop) for begin, stop in parts)


def _scanStrand(
    revision: SequenceRevision, strand: int, table: CodonTable.CodonTable, tableId: int,
    options: OrfOptions, isCanceled: Callable[[], bool],
) -> tuple[OrfCandidate, ...]:
    lower, upper = revision.strandBounds(strand)
    bases = revision.sequenceSlice(lower, upper).upper()
    if strand == -1:
        bases = reverseComplementBases(bases, "DNA")
    length = len(bases)
    isCircular = revision.topology == "circular"
    scan = bases + bases if isCircular else bases
    stops = frozenset(table.stop_codons)
    allowedStarts = (
        frozenset(("ATG",))
        if options.startCodons == "atg"
        else frozenset(str(codon).upper() for codon in table.start_codons)
    )
    selectedHits: dict[tuple[int, int, bool] | tuple[int, bool], tuple[int, int, int, str]] = {}
    for offset in range(3):
        end = len(scan) - (len(scan) - offset) % 3
        hasStop = False
        hasEndpoint = options.includeNoStop and not isCircular
        # Walk backwards so each start can use the next stop in constant time.
        for index, start in enumerate(range(end - 3, offset - 1, -3)):
            if index % 2048 == 0 and isCanceled():
                raise InterruptedError("ORF search was canceled.")
            codon = scan[start:start + 3]
            if codon in stops:
                end, hasStop, hasEndpoint = start, True, True
            elif codon not in table.forward_table:
                hasEndpoint = False
            elif codon in allowedStarts and start < length and hasEndpoint:
                codingLength = end - start
                stopLength = 3 if hasStop else 0
                if codingLength < options.minimumAa * 3 or codingLength + stopLength > length:
                    continue
                # Distinct passes through a circular stop refer to the same physical endpoint.
                stopKey = end % length if isCircular else end
                key = (start, stopKey, hasStop) if options.includeNested else (stopKey, hasStop)
                previous = selectedHits.get(key)
                if previous is None or codingLength > previous[1]:
                    selectedHits[key] = start, codingLength, (offset + 1) * strand, codon
    return tuple(
        OrfCandidate(
            _candidateParts(start, start + codingLength + (3 if hasStop else 0), length, strand, lower),
            frame, codingLength // 3, hasStop, startCodon=codon,
            startContext=_scoreStartContext(bases, start, length, isCircular, tableId),
        )
        for key, (start, codingLength, frame, codon) in selectedHits.items()
        for hasStop in (key[-1],)
    )


def _cdsTraversal(feature: SequenceFeature) -> tuple[SelectionSegment, ...]:
    """Coalesce consecutive bases in traversal order, retaining gaps and origin breaks."""
    parts: list[SelectionSegment] = []
    for part in feature.parts:
        if feature.strand == 1 and parts and parts[-1][1] == part.start:
            parts[-1] = parts[-1][0], part.end
        elif feature.strand == -1 and parts and parts[-1][0] == part.end:
            parts[-1] = part.start, parts[-1][1]
        else:
            parts.append((part.start, part.end))
    return tuple(parts)


def scanOrfs(
    revision: SequenceRevision, *, tableId: int = 1, options: OrfOptions = OrfOptions(),
    isCanceled: Callable[[], bool] = lambda: False,
) -> OrfReview:
    """Scan six frames using configured start codons, table stops and breaks at ambiguous codons.

    Frames start at each strand’s physical 5′ end. A declared circle can wrap once.
    Keep the longest candidate at each in-frame endpoint unless nested starts are enabled,
    and omit already annotated exact CDS or ORF loci. Raise InterruptedError on cancel.
    """
    if revision.moleculeType != "DNA":
        raise ValueError("ORF discovery requires DNA.")
    if type(tableId) is not int:
        raise ValueError("Choose a genetic code by its integer table ID.")
    if problem := geneticCodeProblem(tableId):
        raise ValueError(problem)
    table = CodonTable.unambiguous_dna_by_id[tableId]
    annotated = {
        (_cdsTraversal(feature), feature.strand)
        for feature in revision.features
        if feature.type.casefold() in {"cds", "orf", "misc_feature"}
        and (feature.type.casefold() != "misc_feature"
             or feature.qualifierValues(ANNOTATION_CURATION_QUALIFIER)
             == (ORF_PREDICTION_CURATION,))
        and feature.operator in (None, "join")
        and all(part.isSelectable and part.strand == feature.strand for part in feature.parts)
        and not revision.hasUnverifiedFeatureTraversal(feature)
    }
    cdsIntervalsByStrand: dict[int, list[SelectionSegment]] = {1: [], -1: []}
    for feature in revision.features:
        if feature.type.casefold() != "cds" or feature.strand not in (1, -1):
            continue
        for part in feature.parts:
            if part.isSelectable and part.start is not None and part.end is not None:
                cdsIntervalsByStrand[feature.strand].append((part.start, part.end))

    forward = _scanStrand(revision, 1, table, tableId, options, isCanceled)
    reverse = () if revision.strandState == "single" else _scanStrand(
        revision, -1, table, tableId, options, isCanceled,
    )
    if isCanceled():
        raise InterruptedError("ORF search was canceled.")
    filtered = []
    for rawCandidate in (*forward, *reverse):
        if (rawCandidate.parts, rawCandidate.strand) in annotated:
            continue
        overlaps = any(
            max(s0, c0) < min(s1, c1)
            for s0, s1 in rawCandidate.parts
            for c0, c1 in cdsIntervalsByStrand.get(rawCandidate.strand, ())
        )
        candidate = (
            OrfCandidate(
                rawCandidate.parts, rawCandidate.frame, rawCandidate.lengthAa, rawCandidate.hasStop,
                startCodon=rawCandidate.startCodon, startContext=rawCandidate.startContext,
                overlapsExistingCds=True,
            )
            if overlaps
            else rawCandidate
        )
        filtered.append(candidate)
    candidates = sorted(
        filtered,
        key=lambda item: (-item.lengthAa, item.parts, -item.frame),
    )
    return OrfReview(revision.revisionId, tableId, options, tuple(candidates))
