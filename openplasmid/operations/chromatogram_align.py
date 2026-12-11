"""Place measured base calls against an existing DNA reference for display."""

from collections.abc import Callable, Iterator
from dataclasses import dataclass, replace
from itertools import islice, pairwise

from Bio.Align import Alignment, PairwiseAligner, substitution_matrices
from Bio.Data import IUPACData

from openplasmid.domain.chromatogram import ChromatogramTrace, TraceChannelBuffers
from openplasmid.domain.trace_placement import AlignedTracePlacement
from openplasmid.domain.validation import DEFINITE_DNA_BASES, DNA_ALPHABET
from openplasmid.operations.alignment import AlignmentCanceled
from openplasmid.operations.conversion import reverseComplementBases


_MOTT_ERROR_CUTOFF = 0.05
_MOTT_CALL_SCORES = tuple(_MOTT_ERROR_CUTOFF - 10 ** (-quality / 10) for quality in range(256))
_EXACT_CHUNK_STARTS = 16_384
_TARGET_WINDOW_CELLS = 1_000_000
_MAX_PARTIAL_CELLS = 32_000_000
_MAX_TIED_PATHS = 32
_SEED_MIN_REFERENCE_LENGTH = 512
_SEED_MIN_QUERY_LENGTH = 24
_SEED_UNSEEDED_CELL_THRESHOLD = 2_000_000
_MAX_KMER_SEED_HITS = 64
_MAX_SEED_LOCI = 8
_ROTATION_UNBOUNDED_LIMIT = 2_000
_MATCH = 3
_MISMATCH = -3
_OPEN_GAP = -4
_EXTEND_GAP = -2
_DNA_VALUES = {
    base: frozenset(IUPACData.ambiguous_dna_values[base]) for base in DNA_ALPHABET
}


class TracePlacementLimitError(ValueError):
    """The bounded approximate comparison would exceed its work limit."""


@dataclass(frozen=True, slots=True)
class _Match:
    score: float
    strand: int
    positions: tuple[int | None, ...]


def _checkCanceled(isCanceled: Callable[[], bool] | None) -> None:
    if isCanceled is not None and isCanceled():
        raise AlignmentCanceled("Trace placement canceled.")


def hasPlaceholderQualities(trace: ChromatogramTrace) -> bool:
    """Return whether multi-call quality bytes contain only uncalibrated 0/1 placeholders."""
    return bool(trace.qualities) and len(trace.qualities) >= 2 and max(trace.qualities) <= 1


def traceQualityBounds(trace: ChromatogramTrace) -> tuple[int, int]:
    """Return the half-open Modified Mott interval in acquisition order."""
    if not trace.qualities or hasPlaceholderQualities(trace):
        return 0, len(trace.sequence)
    # Modified Mott keeps the contiguous interval with the largest positive sum.
    bestStart = bestEnd = start = 0
    bestScore = score = 0.0
    for end, quality in enumerate(trace.qualities, start=1):
        score += _MOTT_CALL_SCORES[quality]
        if score <= 0:
            score, start = 0.0, end
        elif score > bestScore:
            bestStart, bestEnd, bestScore = start, end, score
    return bestStart, bestEnd


def reverseComplementTrace(trace: ChromatogramTrace) -> ChromatogramTrace:
    """Reverse the measured sample order and complement the calls and dye channels."""
    channels = trace.channels
    # Keep each sample's four bytes intact, including on a big-endian host.
    def reverseSamples(samples: bytes) -> bytes:
        return memoryview(samples).cast("i")[::-1].tobytes()

    lastSample = trace.scanCount - 1
    return replace(
        trace,
        sequence=reverseComplementBases(trace.sequence, "DNA"),
        qualities=trace.qualities[::-1],
        peakLocations=tuple(lastSample - peak for peak in reversed(trace.peakLocations)),
        channels=TraceChannelBuffers(
            a=reverseSamples(channels.t), c=reverseSamples(channels.g),
            g=reverseSamples(channels.c), t=reverseSamples(channels.a),
        ),
    )


def _exactStarts(
    reference: str, query: str, stop: int, isCanceled: Callable[[], bool] | None,
) -> Iterator[int]:
    for start in range(0, stop, _EXACT_CHUNK_STARTS):
        _checkCanceled(isCanceled)
        end = min(start + _EXACT_CHUNK_STARTS, stop) + len(query) - 1
        position = reference.find(query, start, end)
        while position >= 0:
            yield position
            position = reference.find(query, position + 1, end)


def _exactMatch(
    reference: str, orientations: tuple[tuple[int, str], ...], circular: bool,
    isCanceled: Callable[[], bool] | None,
) -> tuple[_Match | None, bool]:
    length = len(reference)
    queryLength = len(orientations[0][1])
    if queryLength > length or not set(orientations[0][1]) <= DEFINITE_DNA_BASES:
        return None, False
    region = reference + reference[:queryLength - 1] if circular else reference
    stop = len(region) - queryLength + 1
    match = None
    for strand, query in orientations:
        for start in _exactStarts(region, query, stop, isCanceled):
            if match is not None:
                return match, True
            positions = tuple(position % length for position in range(start, start + queryLength))
            match = _Match(float(queryLength * _MATCH), strand, positions)
    return match, False


def _localAligner() -> PairwiseAligner:
    matrix = substitution_matrices.Array("".join(sorted(DNA_ALPHABET)), dims=2)
    for referenceBase in matrix.alphabet:
        for queryBase in matrix.alphabet:
            if referenceBase == queryBase and referenceBase in DEFINITE_DNA_BASES:
                score = _MATCH
            else:
                score = 0 if _DNA_VALUES[referenceBase] & _DNA_VALUES[queryBase] else _MISMATCH
            matrix[referenceBase, queryBase] = score
    return PairwiseAligner(
        mode="local", substitution_matrix=matrix,
        open_gap_score=_OPEN_GAP, extend_gap_score=_EXTEND_GAP,
    )


def _mappedPositions(
    alignment: Alignment, reference: str, query: str, windowStart: int, referenceLength: int,
) -> tuple[int | None, ...] | None:
    positions: list[int | None] = [None] * len(query)
    coordinates = alignment.coordinates.T.tolist()
    paired = matches = 0
    for (refStart, queryStart), (refEnd, queryEnd) in pairwise(coordinates):
        if refStart == refEnd or queryStart == queryEnd:
            continue
        paired += refEnd - refStart
        for refIndex, queryIndex in zip(range(refStart, refEnd), range(queryStart, queryEnd), strict=True):
            absolutePosition = windowStart + refIndex
            positions[queryIndex] = absolutePosition % referenceLength
            base = query[queryIndex]
            matches += base in DEFINITE_DNA_BASES and reference[absolutePosition] == base
    # A small matching patch or a mostly ambiguous path is weak placement evidence.
    minimumPaired = max(min(5, len(query)), (len(query) + 1) // 2)
    minimumMatches = min(4, (len(query) + 1) // 2)
    if paired < minimumPaired or matches < minimumMatches or 5 * matches < 3 * paired:
        return None
    return tuple(positions)


def _matchLocus(match: _Match) -> tuple[int, int, int, int, int]:
    firstQ = next(i for i, pos in enumerate(match.positions) if pos is not None)
    lastQ = next(i for i in range(len(match.positions) - 1, -1, -1) if match.positions[i] is not None)
    firstRef = match.positions[firstQ]
    lastRef = match.positions[lastQ]
    assert firstRef is not None and lastRef is not None
    return (match.strand, firstQ, firstRef, lastQ, lastRef)


def _preferCanonicalPlacement(
    candidate: tuple[int | None, ...], current: tuple[int | None, ...], referenceLength: int,
) -> bool:
    """Resolve equivalent gap placements at the same locus deterministically (left-aligned)."""
    for idx, (candPos, curPos) in enumerate(zip(candidate, current, strict=True)):
        if candPos == curPos:
            continue
        if candPos is None:
            return True
        if curPos is None:
            return False
        if idx > 0 and candidate[idx - 1] is not None and candidate[idx - 1] == current[idx - 1]:
            prev = candidate[idx - 1]
            assert prev is not None
            return (candPos - prev) % referenceLength > (curPos - prev) % referenceLength
        return candPos < curPos
    return False


def _searchWindows(
    aligner: PairwiseAligner, region: str, referenceLength: int,
    windows: tuple[tuple[int, int], ...], orientations: tuple[tuple[int, str], ...],
    isCanceled: Callable[[], bool] | None,
) -> tuple[_Match | None, bool, float]:
    match = None
    ambiguous = False
    invalidScore = 0.0
    for windowStart, windowEnd in windows:
        window = region[windowStart:windowEnd]
        for strand, query in orientations:
            _checkCanceled(isCanceled)
            alignments = aligner.align(window, query)
            _checkCanceled(isCanceled)
            score = alignments.score
            if score <= 0 or (match is not None and score < match.score):
                continue
            for index, alignment in enumerate(islice(alignments, _MAX_TIED_PATHS + 1)):
                _checkCanceled(isCanceled)
                if index == _MAX_TIED_PATHS:
                    if windowEnd - windowStart > referenceLength:
                        invalidScore = max(invalidScore, score)
                    ambiguous |= match is not None and score == match.score
                    break
                referenceStart, referenceEnd = alignment.coordinates[0, [0, -1]]
                if referenceEnd - referenceStart > referenceLength:
                    invalidScore = max(invalidScore, score)
                    continue
                positions = _mappedPositions(alignment, region, query, windowStart, referenceLength)
                if positions is None:
                    continue
                candidate = _Match(score, strand, positions)
                if match is None or score > match.score:
                    match, ambiguous = candidate, False
                elif candidate != match:
                    if _matchLocus(candidate) != _matchLocus(match):
                        ambiguous = True
                        break
                    if _preferCanonicalPlacement(candidate.positions, match.positions, referenceLength):
                        match = candidate
    return match, ambiguous, invalidScore


def _checkPartialBudget(cells: int) -> None:
    if cells > _MAX_PARTIAL_CELLS:
        raise TracePlacementLimitError("Approximate trace placement is too large. Choose a shorter reference region.")


def _seededCandidateWindows(
    region: str,
    orientations: tuple[tuple[int, str], ...],
    queryLength: int,
    maxSpan: int,
    deletionLimit: int,
) -> tuple[tuple[tuple[int, int], ...], tuple[int, ...], bool]:
    """Identify high-vote diagonal candidate windows via k-mer diagonal-bucket seeding."""
    k = 9 if queryLength >= 60 else 7
    definite = DEFINITE_DNA_BASES
    homopolymers = {base * k for base in definite}
    allRegionDefinite = definite.issuperset(region)
    index: dict[str, list[int] | None] = {}
    for pos in range(len(region) - k + 1):
        kmer = region[pos : pos + k]
        if kmer in homopolymers or (not allRegionDefinite and not definite.issuperset(kmer)):
            continue
        hits = index.get(kmer)
        if hits is None:
            if kmer not in index:
                index[kmer] = [pos]
        elif len(hits) >= _MAX_KMER_SEED_HITS:
            # Drop over-represented k-mers so repetitive tracts do not flood anchors.
            index[kmer] = None
        else:
            hits.append(pos)

    qStep = max(1, queryLength // 160)
    bucketWidth = max(32, min(128, queryLength // 6))
    halfBucket = bucketWidth // 2
    hasQueryKmers = False
    rawLoci: list[tuple[int, int]] = []

    for _strand, query in orientations:
        allQueryDefinite = definite.issuperset(query)
        gridA: dict[int, list[int]] = {}
        gridB: dict[int, list[int]] = {}
        for qPos in range(0, queryLength - k + 1, qStep):
            kmer = query[qPos : qPos + k]
            if not allQueryDefinite and not definite.issuperset(kmer):
                continue
            hasQueryKmers = True
            hits = index.get(kmer)
            if not hits:
                continue
            for rPos in hits:
                diag = rPos - qPos
                bA = diag // bucketWidth
                entryA = gridA.get(bA)
                if entryA is None:
                    gridA[bA] = [1, diag]
                else:
                    entryA[0] += 1
                    entryA[1] += diag
                bB = (diag + halfBucket) // bucketWidth
                entryB = gridB.get(bB)
                if entryB is None:
                    gridB[bB] = [1, diag]
                else:
                    entryB[0] += 1
                    entryB[1] += diag
        for grid in (gridA, gridB):
            for bId, (cnt, dSum) in grid.items():
                if cnt < 2:
                    continue
                leftCnt = grid[bId - 1][0] if (bId - 1) in grid else 0
                rightCnt = grid[bId + 1][0] if (bId + 1) in grid else 0
                if cnt >= leftCnt and cnt >= rightCnt:
                    rawLoci.append((cnt, round(dSum / cnt)))

    if not rawLoci:
        return (), (), hasQueryKmers

    rawLoci.sort(key=lambda item: (-item[0], item[1]))
    bestVotes = rawLoci[0][0]
    chosenDiags: list[int] = []
    for cnt, diag in rawLoci:
        if cnt < 2 or cnt < 0.45 * bestVotes:
            break
        if any(abs(diag - chosen) <= bucketWidth for chosen in chosenDiags):
            continue
        chosenDiags.append(diag)
        if len(chosenDiags) >= _MAX_SEED_LOCI:
            break

    pad = max(64, min(256, deletionLimit))
    intervals = sorted(
        (max(0, diag - pad), min(len(region), diag + maxSpan + pad))
        for diag in chosenDiags
        if diag + maxSpan + pad > 0 and diag - pad < len(region)
    )
    merged: list[tuple[int, int]] = []
    for start, end in intervals:
        if end <= start:
            continue
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return tuple(merged), tuple(chosenDiags), hasQueryKmers


def _partialMatch(
    reference: str, orientations: tuple[tuple[int, str], ...], circular: bool,
    isCanceled: Callable[[], bool] | None,
) -> tuple[_Match | None, bool]:
    referenceLength = len(reference)
    queryLength = len(orientations[0][1])
    if (queryLength + 1) // 2 > referenceLength or not any(
        base in DEFINITE_DNA_BASES for base in orientations[0][1]
    ):
        return None, False
    # Positive paths cannot spend more on deletions than all their matches earn.
    deletionLimit = (_MATCH * queryLength - 1) // -_EXTEND_GAP
    maxSpan = min(referenceLength, queryLength + deletionLimit)
    region = reference + reference[:maxSpan - 1] if circular else reference
    windowLength = max(_TARGET_WINDOW_CELLS // queryLength, 2 * maxSpan - 1)
    step = windowLength - maxSpan + 1
    windowCount = (len(region) - maxSpan) // step + 1
    windowBases = len(region) + (windowCount - 1) * (maxSpan - 1)
    cellsPerReferenceBase = (queryLength + 1) * len(orientations)
    fullWindowCells = (windowBases + windowCount) * cellsPerReferenceBase

    candidateDiags: tuple[int, ...] = ()
    useSeeding = (
        referenceLength >= _SEED_MIN_REFERENCE_LENGTH
        and queryLength >= _SEED_MIN_QUERY_LENGTH
        and fullWindowCells > min(_MAX_PARTIAL_CELLS, _SEED_UNSEEDED_CELL_THRESHOLD)
    )
    if not useSeeding:
        _checkPartialBudget(fullWindowCells)
        windows = tuple(
            (start, min(start + windowLength, len(region))) for start in range(0, windowCount * step, step)
        )
        priorCells = fullWindowCells
    else:
        candidateWindows, candidateDiags, hasQueryKmers = _seededCandidateWindows(
            region, orientations, queryLength, maxSpan, deletionLimit,
        )
        minPossibleWindowCells = (min(len(region), maxSpan) + 1) * cellsPerReferenceBase
        if candidateWindows:
            evaluatedCells = sum((wEnd - wStart + 1) for wStart, wEnd in candidateWindows) * cellsPerReferenceBase
            _checkPartialBudget(evaluatedCells)
            windows = candidateWindows
            priorCells = evaluatedCells
        else:
            _checkPartialBudget(minPossibleWindowCells)
            if fullWindowCells <= _MAX_PARTIAL_CELLS:
                windows = tuple(
                    (start, min(start + windowLength, len(region)))
                    for start in range(0, windowCount * step, step)
                )
                priorCells = fullWindowCells
            else:
                if not hasQueryKmers:
                    _checkPartialBudget(fullWindowCells)
                return None, False

    aligner = _localAligner()
    match, ambiguous, invalidScore = _searchWindows(
        aligner, region, referenceLength, windows, orientations, isCanceled,
    )
    if invalidScore > (match.score if match else 0):
        # A path covering more than one revolution can hide valid, lower-scoring
        # paths. Search full rotations only when this happens and work permits.
        if referenceLength > _ROTATION_UNBOUNDED_LIMIT:
            pad = max(64, min(256, deletionLimit))
            rotStarts = tuple(dict.fromkeys((diag - pad) % referenceLength for diag in candidateDiags))
            if rotStarts:
                rotations = tuple((start, start + referenceLength) for start in rotStarts)
                rotationCells = len(rotations) * (referenceLength + 1) * cellsPerReferenceBase
            else:
                rotations = ()
                rotationCells = referenceLength * (referenceLength + 1) * cellsPerReferenceBase
            _checkPartialBudget(priorCells + rotationCells)
            if rotations:
                match, ambiguous, _ = _searchWindows(
                    aligner, reference + reference[:-1], referenceLength, rotations, orientations, isCanceled,
                )
        else:
            rotationCells = referenceLength * (referenceLength + 1) * cellsPerReferenceBase
            _checkPartialBudget(priorCells + rotationCells)
            rotations = tuple((start, start + referenceLength) for start in range(referenceLength))
            match, ambiguous, _ = _searchWindows(
                aligner, reference + reference[:-1], referenceLength, rotations, orientations, isCanceled,
            )
    return match, ambiguous


def alignTrace(
    trace: ChromatogramTrace, reference: str, *, circular: bool = False,
    allowReverse: bool = True, isCanceled: Callable[[], bool] | None = None,
) -> AlignedTracePlacement:
    """Place measured calls for display using exact search, then bounded local alignment.

    When qualities are available, Modified Mott trimming maximizes the sum of
    0.05 minus each call's error probability. All measured calls remain in the
    oriented trace. Compatible IUPAC symbols contribute zero in the local score.
    A mismatch keeps its reference coordinate while an insertion or a clipped
    base has no coordinate. Circular placements can wrap once.

    Repeated or equally scoring credible placements are ambiguous. Both ambiguous
    and unplaced traces retain their original orientation and no coordinates.
    Oversized local comparisons raise ValueError. Cancellation raises AlignmentCanceled.
    """
    _checkCanceled(isCanceled)
    if not reference or not reference.isascii():
        raise ValueError("Choose a nonempty DNA reference for trace placement.")
    reference = reference.upper()
    if not DNA_ALPHABET.issuperset(reference):
        raise ValueError("Choose a nonempty DNA reference for trace placement.")
    start, end = traceQualityBounds(trace)
    match, ambiguous = None, False
    if start < end:
        query = trace.sequence[start:end].upper()
        orientations = ((1, query),)
        if allowReverse:
            orientations += ((-1, reverseComplementBases(query, "DNA")),)
        match, ambiguous = _exactMatch(reference, orientations, circular, isCanceled)
        if match is None:
            match, ambiguous = _partialMatch(reference, orientations, circular, isCanceled)
    _checkCanceled(isCanceled)

    length = len(trace.sequence)
    if match is None or ambiguous:
        return AlignedTracePlacement(
            trace, 1, len(reference), (None,) * length, start, end, ambiguous, circular=circular,
        )
    orientedTrace = trace
    if match.strand == -1:
        orientedTrace = reverseComplementTrace(trace)
        start, end = length - end, length - start
    positions = (None,) * start + match.positions + (None,) * (length - end)
    _checkCanceled(isCanceled)
    return AlignedTracePlacement(
        orientedTrace, match.strand, len(reference), positions, start, end, circular=circular,
    )
