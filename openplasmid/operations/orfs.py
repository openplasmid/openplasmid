"""Find contiguous candidate coding regions on either strand of a DNA revision."""

from collections.abc import Callable
from dataclasses import dataclass
from functools import lru_cache
import re
from typing import Literal

from Bio.Data import CodonTable, IUPACData

from openplasmid.domain.coordinates import SelectionSegment
from openplasmid.domain.features import ANNOTATION_CURATION_QUALIFIER, ORF_PREDICTION_CURATION, SequenceFeature
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.operations.conversion import geneticCodeProblem, reverseComplementBases


StartCodonMode = Literal["atg", "table"]
_DEFINITE_DNA_BASES = frozenset("ACGT")


@lru_cache(maxsize=16)
def _ambiguousCodonSets(tableId: int) -> tuple[frozenset[str], frozenset[str]]:
    """Return (unambiguousDegenerateValidCodons, definiteDegenerateStopCodons) for IUPAC scanning."""
    table = CodonTable.unambiguous_dna_by_id[tableId]
    forward = table.forward_table
    stops = frozenset(table.stop_codons)
    ambigMap = IUPACData.ambiguous_dna_values
    # Only letters containing at least one IUPAC ambiguity symbol (beyond ACGT) belong here.
    letters = "ACGTRYSWKMBDHVN"
    validAmb: set[str] = set()
    stopAmb: set[str] = set()
    for a in letters:
        ea = ambigMap[a]
        for b in letters:
            eb = ambigMap[b]
            for c in letters:
                if a in _DEFINITE_DNA_BASES and b in _DEFINITE_DNA_BASES and c in _DEFINITE_DNA_BASES:
                    continue
                ec = ambigMap[c]
                allStop = True
                aa: str | None = None
                allSameAa = True
                for x in ea:
                    for y in eb:
                        for z in ec:
                            tri = x + y + z
                            if tri in stops:
                                allSameAa = False
                            else:
                                allStop = False
                                res = forward.get(tri)
                                if res is None:
                                    allSameAa = False
                                    break
                                if aa is None:
                                    aa = res
                                elif aa != res:
                                    allSameAa = False
                                    break
                        if not allStop and not allSameAa:
                            break
                    if not allStop and not allSameAa:
                        break
                codon = a + b + c
                if allStop:
                    stopAmb.add(codon)
                elif allSameAa and aa is not None:
                    validAmb.add(codon)
    return frozenset(validAmb), frozenset(stopAmb)


@lru_cache(maxsize=16)
def _compiledCodonRegex(tokens: tuple[str, ...]) -> re.Pattern[str]:
    if tokens and all(len(t) == 3 and t[0] == "T" and "T" not in t[1:] for t in tokens):
        return re.compile("|".join(tokens))
    return re.compile("(?=(" + "|".join(tokens) + "))")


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
    bases: str, start: int, length: int, isCircular: bool, tableId: int, *, startCodon: str = "ATG",
) -> str:
    """Score deterministic Kozak (eukaryotic ATG) or Shine-Dalgarno RBS (Code 11) context."""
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
    if tableId != 1 or startCodon != "ATG":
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
    parts: list[SelectionSegment] = []
    cursor = start
    while cursor < end:
        lapStart = (cursor // length) * length
        lapEnd = lapStart + length
        segEnd = min(end, lapEnd)
        parts.append((cursor - lapStart, segEnd - lapStart))
        cursor = segEnd
    result = tuple(parts)
    if strand == -1:
        result = tuple((length - stop, length - begin) for begin, stop in result)
    return tuple((lower + begin, lower + stop) for begin, stop in result)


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
    if not isCircular:
        scan = bases
        maxStopSpan = length
    elif length % 3 != 0:
        scan = bases * 4
        maxStopSpan = 3 * length
    else:
        scan = bases + bases
        maxStopSpan = length
    stops = frozenset(table.stop_codons)
    allowedStarts = (
        frozenset(("ATG",))
        if options.startCodons == "atg"
        else frozenset(str(codon).upper() for codon in table.start_codons)
    )
    ambigValid, ambigStops = _ambiguousCodonSets(tableId)
    stopSet = set(stops) | ambigStops
    validSet = set(table.forward_table) | ambigValid | stopSet
    startSet = set(allowedStarts)
    minimumCodingLength = options.minimumAa * 3
    includeNoStop = options.includeNoStop
    includeNested = options.includeNested
    selectedHits: dict[tuple[int, int, bool] | tuple[int, bool], tuple[int, int, int, str]] = {}
    if set(bases) <= _DEFINITE_DNA_BASES and len(scan) >= 3 and options.startCodons == "atg" and not includeNested:
        stopPattern = _compiledCodonRegex(tuple(sorted(stops)))
        stopsByFrame: tuple[list[int], list[int], list[int]] = ([], [], [])
        a0, a1, a2 = stopsByFrame[0].append, stopsByFrame[1].append, stopsByFrame[2].append
        for match in stopPattern.finditer(scan):
            pos = match.start()
            mod = pos % 3
            if mod == 0:
                a0(pos)
            elif mod == 1:
                a1(pos)
            else:
                a2(pos)
        scanLen = len(scan)
        scanFind = scan.find
        for offset in range(3):
            if isCanceled():
                raise InterruptedError("ORF search was canceled.")
            frameEnd = scanLen - (scanLen - offset) % 3
            prevStop = offset - 3
            for stopPos in stopsByFrame[offset]:
                if stopPos > frameEnd - 3:
                    break
                if stopPos - (prevStop + 3) >= minimumCodingLength:
                    winLow = max(prevStop + 3, stopPos + 3 - maxStopSpan)
                    rem = (winLow - offset) % 3
                    cursor = winLow if rem == 0 else winLow + (3 - rem)
                    limitHigh = min(length, stopPos)
                    while cursor < limitHigh:
                        atg = scanFind("ATG", cursor, limitHigh + 2)
                        if atg < 0 or atg >= limitHigh:
                            break
                        if (atg - offset) % 3 == 0:
                            codingLength = stopPos - atg
                            if codingLength >= minimumCodingLength:
                                stopKey = stopPos % length if isCircular else stopPos
                                key = (stopKey, True)
                                previous = selectedHits.get(key)
                                if (
                                    previous is None
                                    or codingLength > previous[1]
                                    or (codingLength == previous[1] and atg < previous[0])
                                ):
                                    selectedHits[key] = atg, codingLength, (offset + 1) * strand, "ATG"
                            break
                        cursor = atg + 1
                prevStop = stopPos
            if includeNoStop and not isCircular:
                winLow = max(offset, prevStop + 3)
                limitHigh = min(length, frameEnd - 2)
                rem = (winLow - offset) % 3
                cursor = winLow if rem == 0 else winLow + (3 - rem)
                while cursor < limitHigh:
                    atg = scanFind("ATG", cursor, limitHigh + 2)
                    if atg < 0 or atg >= limitHigh:
                        break
                    if (atg - offset) % 3 == 0:
                        codingLength = frameEnd - atg
                        if codingLength >= minimumCodingLength and codingLength <= length:
                            key = (frameEnd, False)
                            previous = selectedHits.get(key)
                            if (
                                previous is None
                                or codingLength > previous[1]
                                or (codingLength == previous[1] and atg < previous[0])
                            ):
                                selectedHits[key] = atg, codingLength, (offset + 1) * strand, "ATG"
                        break
                    cursor = atg + 1
        if isCircular and includeNoStop and length >= 3:
            circularCodingLength = (length // 3) * 3
            if circularCodingLength >= minimumCodingLength:
                if length % 3 == 0:
                    for offset in range(3):
                        fStops = stopsByFrame[offset]
                        if fStops and fStops[0] < length:
                            continue
                        cursor = offset
                        while cursor < length:
                            atg = scanFind("ATG", cursor, length + 2)
                            if atg < 0 or atg >= length:
                                break
                            if (atg - offset) % 3 == 0:
                                key = (-(offset + 1), False)
                                if key not in selectedHits:
                                    selectedHits[key] = (
                                        atg, circularCodingLength, (offset + 1) * strand, "ATG",
                                    )
                                break
                            cursor = atg + 1
                elif not any(fStops and fStops[0] < length for fStops in stopsByFrame):
                    atg = scanFind("ATG", 0, length + 2)
                    if 0 <= atg < length:
                        key = (-1, False)
                        if key not in selectedHits:
                            selectedHits[key] = (
                                atg, circularCodingLength, ((atg % 3) + 1) * strand, "ATG",
                            )
    elif set(bases) <= _DEFINITE_DNA_BASES and len(scan) >= 3:
        pattern = _compiledCodonRegex(tuple(sorted(stops | allowedStarts)))
        byFrame: tuple[list[tuple[int, str]], list[tuple[int, str]], list[tuple[int, str]]] = ([], [], [])
        hasStopInCircle = [False, False, False]
        for match in pattern.finditer(scan):
            pos = match.start()
            codon = match.group(1)
            frameIdx = pos % 3
            byFrame[frameIdx].append((pos, codon))
            if pos < length and codon in stopSet:
                hasStopInCircle[frameIdx] = True
        scanLen = len(scan)
        for offset in range(3):
            if isCanceled():
                raise InterruptedError("ORF search was canceled.")
            end = scanLen - (scanLen - offset) % 3
            hasStop = False
            hasEndpoint = includeNoStop and not isCircular
            for start, codon in reversed(byFrame[offset]):
                if start > end - 3:
                    continue
                if codon in stopSet:
                    end, hasStop, hasEndpoint = start, True, True
                elif start < length and hasEndpoint:
                    codingLength = end - start
                    stopLength = 3 if hasStop else 0
                    limitSpan = maxStopSpan if hasStop else length
                    if codingLength < minimumCodingLength or codingLength + stopLength > limitSpan:
                        continue
                    stopKey = end % length if isCircular else end
                    key = (start, stopKey, hasStop) if includeNested else (stopKey, hasStop)
                    previous = selectedHits.get(key)
                    if (
                        previous is None
                        or codingLength > previous[1]
                        or (codingLength == previous[1] and start < previous[0])
                    ):
                        selectedHits[key] = start, codingLength, (offset + 1) * strand, codon
        if isCircular and includeNoStop and length >= 3:
            circularCodingLength = (length // 3) * 3
            if circularCodingLength >= minimumCodingLength:
                if length % 3 == 0:
                    for offset in range(3):
                        if hasStopInCircle[offset]:
                            continue
                        for startPos, codon in byFrame[offset]:
                            if startPos >= length or codon not in startSet:
                                continue
                            key = (
                                (startPos, -1, False)
                                if includeNested
                                else (-(offset + 1), False)
                            )
                            if key not in selectedHits:
                                selectedHits[key] = (
                                    startPos, circularCodingLength, (offset + 1) * strand, codon,
                                )
                elif not any(hasStopInCircle):
                    allStarts = [
                        (startPos, codon)
                        for frameList in byFrame
                        for startPos, codon in frameList
                        if startPos < length and codon in startSet
                    ]
                    if allStarts:
                        if includeNested:
                            for startPos, codon in sorted(allStarts):
                                selectedHits[(startPos, -1, False)] = (
                                    startPos, circularCodingLength, ((startPos % 3) + 1) * strand, codon,
                                )
                        else:
                            firstPos, firstCodon = min(allStarts, key=lambda item: item[0])
                            selectedHits[(-1, False)] = (
                                firstPos, circularCodingLength, ((firstPos % 3) + 1) * strand, firstCodon,
                            )
    else:
        for offset in range(3):
            if isCanceled():
                raise InterruptedError("ORF search was canceled.")
            end = len(scan) - (len(scan) - offset) % 3
            hasStop = False
            hasEndpoint = includeNoStop and not isCircular
            cancelCountdown = 2048
            # Walk backwards so each start can use the next stop in constant time.
            for start in range(end - 3, offset - 1, -3):
                cancelCountdown -= 1
                if cancelCountdown == 0:
                    cancelCountdown = 2048
                    if isCanceled():
                        raise InterruptedError("ORF search was canceled.")
                codon = scan[start:start + 3]
                if codon in stopSet:
                    end, hasStop, hasEndpoint = start, True, True
                elif codon not in validSet:
                    hasEndpoint = False
                elif codon in startSet and start < length and hasEndpoint:
                    codingLength = end - start
                    stopLength = 3 if hasStop else 0
                    limitSpan = maxStopSpan if hasStop else length
                    if codingLength < minimumCodingLength or codingLength + stopLength > limitSpan:
                        continue
                    # Distinct passes through a circular stop refer to the same physical endpoint.
                    stopKey = end % length if isCircular else end
                    key = (start, stopKey, hasStop) if includeNested else (stopKey, hasStop)
                    previous = selectedHits.get(key)
                    if (
                        previous is None
                        or codingLength > previous[1]
                        or (codingLength == previous[1] and start < previous[0])
                    ):
                        selectedHits[key] = start, codingLength, (offset + 1) * strand, codon
        if isCircular and includeNoStop and length >= 3:
            circularCodingLength = (length // 3) * 3
            if circularCodingLength >= minimumCodingLength:
                if length % 3 == 0:
                    for offset in range(3):
                        if isCanceled():
                            raise InterruptedError("ORF search was canceled.")
                        frameClean = True
                        frameStarts: list[tuple[int, str]] = []
                        for pos in range(offset, length, 3):
                            codon = scan[pos:pos + 3]
                            if codon not in validSet or codon in stopSet:
                                frameClean = False
                                break
                            if codon in startSet:
                                frameStarts.append((pos, codon))
                        if frameClean:
                            for startPos, codon in frameStarts:
                                key = (
                                    (startPos, -1, False)
                                    if includeNested
                                    else (-(offset + 1), False)
                                )
                                if key not in selectedHits:
                                    selectedHits[key] = (
                                        startPos, circularCodingLength, (offset + 1) * strand, codon,
                                    )
                else:
                    if isCanceled():
                        raise InterruptedError("ORF search was canceled.")
                    cycleClean = True
                    cycleStarts: list[tuple[int, str]] = []
                    cancelCountdown = 2048
                    for pos in range(length):
                        cancelCountdown -= 1
                        if cancelCountdown == 0:
                            cancelCountdown = 2048
                            if isCanceled():
                                raise InterruptedError("ORF search was canceled.")
                        codon = scan[pos:pos + 3]
                        if codon not in validSet or codon in stopSet:
                            cycleClean = False
                            break
                        if codon in startSet:
                            cycleStarts.append((pos, codon))
                    if cycleClean:
                        for startPos, codon in cycleStarts:
                            key = (startPos, -1, False) if includeNested else (-1, False)
                            if key not in selectedHits:
                                selectedHits[key] = (
                                    startPos, circularCodingLength, ((startPos % 3) + 1) * strand, codon,
                                )
    return tuple(
        OrfCandidate(
            _candidateParts(start, start + codingLength + (3 if hasStop else 0), length, strand, lower),
            frame, codingLength // 3, hasStop, startCodon=codon,
            startContext=_scoreStartContext(bases, start, length, isCircular, tableId, startCodon=codon),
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
