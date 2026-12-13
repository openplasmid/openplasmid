"""Index measured chromatograms on reference or alignment columns for display."""

from bisect import bisect_left, bisect_right
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from itertools import pairwise
from math import ceil, floor

import numpy as np

from openplasmid.domain.trace_placement import AlignedTracePlacement
from openplasmid.operations.conversion import reverseComplementBases


TRACE_BASE_COLORS = {"A": "#166534", "C": "#1d4ed8", "G": "#0f172a", "T": "#b91c1c"}
TRACE_CHANNEL_COLORS = tuple(TRACE_BASE_COLORS.values())
TRACE_HEIGHT = 49
TRACE_QUALITY_HEIGHT = 11


def qualityScoreColor(quality: int) -> str:
    """Color a reported Phred score using the Q20 and Q30 thresholds."""
    if quality < 20:
        return "#b91c1c"
    return "#92400e" if quality < 30 else "#15803d"


def robustTraceIntensityRange(
    channels: Sequence[np.ndarray], *, minPositiveScans: int = 32, percentile: float = 99.0,
) -> tuple[int, int]:
    """Compute display amplitude bounds resilient to isolated dye-blob spikes."""
    if not channels or any(ch.size == 0 for ch in channels):
        return 0, 1
    low = min(0, *(int(ch.min()) for ch in channels))
    rawHigh = max(1, *(int(ch.max()) for ch in channels))
    scanMax = np.maximum.reduce(channels)
    positiveCount = int(np.count_nonzero(scanMax > 0))
    if positiveCount < minPositiveScans:
        return low, rawHigh
    p99 = int(round(float(np.percentile(np.concatenate(channels), percentile))))
    if p99 <= 0:
        p99 = int(round(float(np.percentile(scanMax[scanMax > 0], 98.0))))
    return low, max(1, min(rawHigh, p99))


@dataclass(frozen=True, slots=True)
class TraceCall:
    """A measured call anchored to one displayed column."""

    column: int
    x: float
    symbol: str
    quality: int | None


@dataclass(frozen=True, slots=True)
class TraceInsertion:
    """Calls between two mapped anchors in display orientation."""

    x: float
    symbols: str


@dataclass(frozen=True, slots=True)
class ChromatogramGeometry:
    """Visible sample points by channel and contiguous run, in measured intensity units."""

    curves: tuple[tuple[tuple[tuple[float, float], ...], ...], ...]
    calls: tuple[TraceCall, ...]
    insertions: tuple[TraceInsertion, ...]
    deletionSpans: tuple[tuple[int, int], ...]


@dataclass(frozen=True, slots=True)
class _Anchor:
    column: int
    sourcePosition: int
    callIndex: int


def _referenceDeletions(placement: AlignedTracePlacement) -> tuple[tuple[int, int], ...]:
    spans = []
    positions = (position for position in placement.referencePositions if position is not None)
    for left, right in pairwise(positions):
        if left + 1 < right:
            spans.append((left + 1, right))
        elif left > right:
            if left + 1 < placement.referenceLength:
                spans.append((left + 1, placement.referenceLength))
            if right:
                spans.append((0, right))
    return tuple(sorted(spans))


class ProjectedChromatogram:
    """Project one trace to display columns without copying its measured channels.

    ``sourceColumns`` optionally supplies a stored coordinate or gap for each
    alignment column. Set ``reverse`` when those columns traverse the source
    in reverse. The sample axis and dye channels follow display orientation.
    """

    def __init__(
        self, placement: AlignedTracePlacement, sourceColumns: tuple[int | None, ...] | None = None,
        *, reverse: bool = False,
    ) -> None:
        trace = placement.trace
        self.sampleName = trace.sampleName
        self.origin = trace.origin
        self.isSyntheticPileup = trace.origin == "synthetic_pileup"
        self.strand = -placement.strand if reverse else placement.strand
        self._sequence = reverseComplementBases(trace.sequence, "DNA") if reverse else trace.sequence
        self._qualities = trace.qualities[::-1] if reverse else trace.qualities
        self._peaks = tuple(trace.scanCount - 1 - p for p in reversed(trace.peakLocations)) if reverse else trace.peakLocations
        self._scanCount = trace.scanCount
        self._referenceLength = placement.referenceLength
        self._circular = placement.circular
        self._sourceStep = -1 if reverse else 1
        self._channels = None
        self._intensityRange = None
        self._buffers = (trace.channels.a, trace.channels.c, trace.channels.g, trace.channels.t)
        positions = placement.referencePositions[::-1] if reverse else placement.referencePositions
        callByPosition = {position: i for i, position in enumerate(positions) if position is not None}
        deletions = _referenceDeletions(placement)
        if sourceColumns is None:
            if reverse:
                raise ValueError("Reverse display requires explicit source columns.")
            self._anchors = tuple(_Anchor(position, position, callByPosition[position]) for position in sorted(callByPosition))
            self._deletions = deletions
        else:
            self._anchors = tuple(
                _Anchor(column, position, callByPosition[position])
                for column, position in enumerate(sourceColumns) if position in callByPosition
            )
            deletionStarts = tuple(start for start, _ in deletions)
            displayDeletions: list[tuple[int, int]] = []
            if deletionStarts:
                for column, position in enumerate(sourceColumns):
                    if position is None:
                        continue
                    index = bisect_right(deletionStarts, position) - 1
                    if index >= 0 and position < deletions[index][1]:
                        if displayDeletions and displayDeletions[-1][1] == column:
                            displayDeletions[-1] = displayDeletions[-1][0], column + 1
                        else:
                            displayDeletions.append((column, column + 1))
            self._deletions = tuple(displayDeletions)
        self._columns = tuple(anchor.column for anchor in self._anchors)
        self._deletionEnds = tuple(end for _, end in self._deletions)

    @property
    def hasQuality(self) -> bool:
        return bool(self._qualities)

    @property
    def intensityRange(self) -> tuple[int, int]:
        if self._intensityRange is None:
            self._intensityRange = robustTraceIntensityRange(self._sampleChannels())
        return self._intensityRange

    def height(self, showQuality: bool, *, showWaveform: bool = True) -> int:
        return (TRACE_HEIGHT if showWaveform else 0) + (TRACE_QUALITY_HEIGHT if showQuality and self.hasQuality else 0)

    def rows(self, columnsPerRow: int, *, includeDeletions: bool = True) -> tuple[int, ...]:
        """Return just the rows with measured calls or an intervening deletion."""
        if type(columnsPerRow) is not int or columnsPerRow <= 0:
            raise ValueError("Columns per row must be a positive integer.")
        rows = {column // columnsPerRow for column in self._columns}
        if includeDeletions:
            for start, end in self._deletions:
                rows.update(range(start // columnsPerRow, (end - 1) // columnsPerRow + 1))
        return tuple(sorted(rows))

    def _deletionsIn(self, start: int, end: int) -> tuple[tuple[int, int], ...]:
        spans = []
        for index in range(bisect_right(self._deletionEnds, start), len(self._deletions)):
            left, right = self._deletions[index]
            if left >= end:
                break
            spans.append((max(left, start), min(right, end)))
        return tuple(spans)

    def intersects(self, start: int, end: int, *, includeDeletions: bool = True) -> bool:
        first = bisect_left(self._columns, start)
        if first < len(self._columns) and self._columns[first] < end:
            return True
        if not includeDeletions:
            return False
        deletion = bisect_right(self._deletionEnds, start)
        return deletion < len(self._deletions) and self._deletions[deletion][0] < end

    def callSummary(self, column: int) -> str | None:
        """Describe the dye intensities at a measured peak in display orientation."""
        index = bisect_left(self._columns, column)
        if index == len(self._columns) or self._columns[index] != column:
            return None
        anchor = self._anchors[index]
        call = anchor.callIndex
        quality = f"Phred Q{self._qualities[call]}" if self.hasQuality else "Quality unavailable"
        scan = self._peaks[call]
        signals = tuple(max(0, int(channel[scan])) for channel in self._sampleChannels())
        total = sum(signals)
        shares = " · ".join(f"{base} {signal / total:.0%}" for base, signal in zip("ACGT", signals, strict=True)) if total else ""
        originTag = " · Synthetic pileup (from FASTQ)" if self.isSyntheticPileup else ""
        return (f"{self.sampleName} · Position {anchor.sourcePosition + 1:,} · Base {self._sequence[call]} · {quality}{originTag}\n"
                + (f"Positive peak signal · {shares}" if shares else "No positive peak signal"))

    def estimateDrawItems(self, start: int, end: int, cellWidth: float) -> int:
        """Bound sampled vector points and visible marks before constructing a figure."""
        anchors = bisect_left(self._columns, end) - bisect_left(self._columns, start)
        maxPoints = min(4 * ceil(cellWidth) + 4, self._scanCount + 4)
        return 1 + anchors * (4 * maxPoints + 3) + len(self._deletionsIn(start, end))

    def _sampleChannels(self) -> tuple[np.ndarray, ...]:
        if self._channels is None:
            channels = tuple(np.frombuffer(buffer, dtype="<i4") for buffer in self._buffers)
            self._channels = tuple(channel[::-1] for channel in reversed(channels)) if self._sourceStep == -1 else channels
        return self._channels

    def _connected(self, left: _Anchor, right: _Anchor) -> bool:
        sourceStep = right.sourcePosition - left.sourcePosition
        if self._circular:
            sourceStep %= self._referenceLength
            expected = self._sourceStep % self._referenceLength
        else:
            expected = self._sourceStep
        return right.column == left.column + 1 and left.callIndex < right.callIndex and sourceStep == expected

    def geometry(
        self, start: int, end: int, columnX: Callable[[int], float], cellWidth: float,
        *, showQuality: bool = True, showWaveform: bool = True,
    ) -> ChromatogramGeometry:
        """Sample visible runs, retaining narrow measured extrema during downsampling."""
        curves: tuple[list[list[tuple[float, float]]], ...] = tuple([] for _ in self._buffers)
        calls = []
        insertions = []
        first = bisect_left(self._columns, start)
        stop = bisect_left(self._columns, end, first)
        if not showWaveform:
            calls = tuple(
                TraceCall(anchor.column, columnX(anchor.column) + cellWidth / 2,
                          self._sequence[anchor.callIndex], self._qualities[anchor.callIndex])
                for anchor in self._anchors[first:stop]
            ) if showQuality and self.hasQuality else ()
            return ChromatogramGeometry(((), (), (), ()), calls, (), self._deletionsIn(start, end))
        peaks = self._peaks
        if first < stop:
            channels = self._sampleChannels()
        for index in range(first, stop):
            anchor = self._anchors[index]
            before = self._anchors[index - 1] if index > 0 else None
            after = self._anchors[index + 1] if index + 1 < len(self._anchors) else None
            connectedLeft = before is not None and self._connected(before, anchor)
            connectedRight = after is not None and self._connected(anchor, after)
            call = anchor.callIndex
            peak = peaks[call]
            prevCall = before.callIndex if connectedLeft else call - 1
            nextCall = after.callIndex if connectedRight else call + 1
            low = (peaks[prevCall] + peak) / 2 if prevCall >= 0 else 0.0
            high = (peak + peaks[nextCall]) / 2 if nextCall < len(peaks) else self._scanCount - 1.0
            center = columnX(anchor.column) + cellWidth / 2
            xLeft = (center + columnX(before.column) + cellWidth / 2) / 2 if connectedLeft and index > first else center - cellWidth / 2
            xRight = (center + columnX(after.column) + cellWidth / 2) / 2 if connectedRight and index + 1 < stop else center + cellWidth / 2
            for channel, runs in zip(channels, curves, strict=True):
                left = _samplePoints(channel, low, peak, xLeft, center)
                right = _samplePoints(channel, peak, high, center, xRight)
                points = [*left, *right[1:]]
                if connectedLeft and index > first:
                    runs[-1].extend(points[1:])
                else:
                    runs.append(points)
            quality = self._qualities[call] if showQuality and self._qualities else None
            calls.append(TraceCall(anchor.column, center, self._sequence[call], quality))
            if connectedRight and nextCall > call + 1:
                insertions.append(TraceInsertion(xRight, self._sequence[call + 1:nextCall]))
        return ChromatogramGeometry(
            tuple(tuple(tuple(points) for points in runs) for runs in curves),
            tuple(calls), tuple(insertions), self._deletionsIn(start, end),
        )


def _intensityAt(samples: np.ndarray, scan: float) -> float:
    left = floor(scan)
    fraction = scan - left
    value = int(samples[left])
    return float(value) if not fraction else value + fraction * (int(samples[left + 1]) - value)


def _samplePoints(
    samples: np.ndarray, low: float, high: float, xLeft: float, xRight: float,
) -> list[tuple[float, float]]:
    points = [(xLeft, _intensityAt(samples, low))]
    first, stop = floor(low) + 1, ceil(high)
    count = stop - first
    buckets = max(1, ceil(xRight - xLeft))
    if count > 0:
        span = high - low
        scale = (xRight - xLeft) / span if span > 0 else 0.0
        if count <= 2 * buckets:
            indexes = range(first, stop)
        else:
            sampled = []
            for bucket in range(buckets):
                start = first + count * bucket // buckets
                end = first + count * (bucket + 1) // buckets
                values = samples[start:end]
                lowIndex = start + int(values.argmin())
                highIndex = start + int(values.argmax())
                sampled.extend(sorted({lowIndex, highIndex}))
            indexes = sampled
        points.extend((xLeft + (scan - low) * scale, float(samples[scan])) for scan in indexes)
    points.append((xRight, _intensityAt(samples, high)))
    return points
