"""Circular plasmid map geometry, zoom and feature label placement."""

from bisect import bisect_right
from collections.abc import Callable
from dataclasses import dataclass
from itertools import accumulate, pairwise
from math import atan2, ceil, cos, hypot, isfinite, pi, radians, sin, tau

from openplasmid.domain.map_features import isWholeRecordSource, mapFeatureType
from openplasmid.domain.coordinates import SequenceSelection
from openplasmid.domain.features import SequenceFeature
from openplasmid.rendering.circular_labels import (
    CircularLabelCallout,
    LabelCandidate,
    TYPE_PRIORITY,
    placeCircularCallouts,
)
from openplasmid.rendering.colors import annotationColor
from openplasmid.rendering.layout import LayerOptions, hasIntact3PrimeTip


_TICK_STEPS = (
    5, 10, 20, 25, 50, 100, 200, 250, 500,
    1_000, 2_000, 2_500, 5_000, 10_000, 20_000, 25_000, 50_000, 100_000,
)


@dataclass(frozen=True, slots=True)
class CircularTick:
    """One coordinate tick mark and optional numeric label on the plasmid ring."""

    boundary: int
    label: str
    innerX: float
    innerY: float
    outerX: float
    outerY: float
    labelX: float
    labelY: float
    showLabel: bool


@dataclass(frozen=True, slots=True)
class CircularPartArc:
    """One feature segment projected onto the map ring."""

    start: int
    end: int
    strand: int | None
    startRad: float
    sweepRad: float
    rInner: float
    rOuter: float
    hasArrowhead: bool
    rawStartRad: float = 0.0
    rawSweepRad: float = 0.0


@dataclass(frozen=True, slots=True)
class CircularFeatureArc:
    """Visual arc geometry and hit-test metadata for one circular feature."""

    featureId: str
    label: str
    featureType: str
    strand: int | None
    color: str
    lane: int
    rInner: float
    rOuter: float
    parts: tuple[CircularPartArc, ...]
    isPrimer: bool
    isSelected: bool
    isHovered: bool
    partCount: int
    isBackbone: bool = False

    @property
    def longestPart(self) -> CircularPartArc:
        """Return the displayed interval with the most room for a feature name."""
        return max(self.parts, key=lambda part: part.end - part.start)


@dataclass(frozen=True, slots=True)
class CircularSelectionArc:
    """One selected interval rendered along the circular backbone."""

    start: int
    end: int
    startRad: float
    sweepRad: float


@dataclass(frozen=True, slots=True)
class CircularMapLayout:
    """Computed geometry shared by the circular map and SVG export."""

    sequenceLength: int
    width: float
    height: float
    cx: float
    cy: float
    backboneRadius: float
    baseBackboneRadius: float
    rotationDeg: float
    zoom: float
    ticks: tuple[CircularTick, ...]
    features: tuple[CircularFeatureArc, ...]
    callouts: tuple[CircularLabelCallout, ...]
    selectionArcs: tuple[CircularSelectionArc, ...]
    visibleArc: CircularSelectionArc | None
    totalVisibleFeatures: int
    hiddenLabelCount: int
    arcLabelIds: frozenset[str] = frozenset()

    @property
    def centerTextWidth(self) -> float:
        """Width inside the labeled ticks and the horizontal map bounds, in pixels."""
        nearestTick = min(
            (hypot(tick.labelX - self.cx, tick.labelY - self.cy)
             for tick in self.ticks if tick.showLabel),
            default=self.backboneRadius,
        )
        return max(0.0, min(
            self.backboneRadius * 1.65,
            (nearestTick - 14.0) * 1.85,
            2.0 * (min(self.cx, self.width - self.cx) - 6.0),
        ))

    def angleForBoundary(self, boundary: int) -> float:
        """Return clockwise screen angle in radians with boundary 0 at 12 o'clock."""
        clamped = max(0, min(self.sequenceLength, boundary))
        return -pi / 2.0 + radians(self.rotationDeg) + tau * (clamped / self.sequenceLength)

    def boundaryAtPoint(self, x: float, y: float) -> int:
        """Convert pointer coordinates back to the nearest interbase boundary [0, length)."""
        angle = atan2(y - self.cy, x - self.cx)
        origin = -pi / 2.0 + radians(self.rotationDeg)
        delta = (angle - origin) % tau
        boundary = int((delta / tau) * self.sequenceLength + 0.5)
        return 0 if boundary >= self.sequenceLength else boundary

    def featureGapArcs(self, feature: CircularFeatureArc) -> tuple[tuple[float, float], ...]:
        """Return clockwise (start, sweep) angles between ordered feature parts.

        Reverse-strand gaps run clockwise from the next part's upper boundary
        to the previous part's lower boundary. Unknown or omitted parts do not imply a
        known connector, and adjacent parts across the origin have no gap.
        """
        if feature.strand not in (1, -1) or len(feature.parts) != feature.partCount:
            return ()
        gaps: list[tuple[float, float]] = []
        for previous, current in pairwise(feature.parts):
            # Overlapping parts (e.g. ribosomal slippage) or unverified order need no wrap-around connector.
            if max(previous.start, current.start) < min(previous.end, current.end):
                continue
            if feature.strand == -1:
                start, end = current.end, previous.start
            else:
                start, end = previous.end, current.start
            gapLength = (end - start) % self.sequenceLength
            minSpan = min(previous.end - previous.start, current.end - current.start)
            if 0 < gapLength < self.sequenceLength - minSpan:
                gaps.append((self.angleForBoundary(start), tau * gapLength / self.sequenceLength))
        return tuple(gaps)

    def featureAtPoint(
        self,
        x: float,
        y: float,
        *,
        tolerance: float = 5.0,
        includeBackboneArc: bool = True,
    ) -> CircularFeatureArc | None:
        """Hit-test callout labels first, then annular feature arcs."""
        for callout in reversed(self.callouts):
            left = callout.labelX - callout.width if callout.side == "left" else callout.labelX
            right = left + callout.width
            top = callout.labelY - callout.height / 2.0
            bottom = callout.labelY + callout.height / 2.0
            if left - 4 <= x <= right + 4 and top - 2 <= y <= bottom + 2:
                for feature in self.features:
                    if feature.featureId == callout.featureId:
                        return feature

        dx = x - self.cx
        dy = y - self.cy
        radius = (dx * dx + dy * dy) ** 0.5
        angle = atan2(dy, dx)
        visibleFeatures = [
            feature for feature in reversed(self.features)
            if includeBackboneArc or not (feature.isBackbone and not (feature.isSelected or feature.isHovered))
        ]
        # Pass 1a: true biological containment before expanded hit targets.
        for feature in visibleFeatures:
            if feature.isBackbone:
                continue
            for part in feature.parts:
                if not (part.rInner <= radius <= part.rOuter):
                    continue
                if part.rawSweepRad > 0.0 and (angle - part.rawStartRad) % tau <= part.rawSweepRad:
                    return feature
        # Pass 1b: expanded visible arcs (breaking overlaps by closest true midpoint).
        bestExpanded: CircularFeatureArc | None = None
        bestAngDist = tau + 1.0
        for feature in visibleFeatures:
            if feature.isBackbone:
                continue
            for part in feature.parts:
                if not (part.rInner <= radius <= part.rOuter):
                    continue
                rel = (angle - part.startRad) % tau
                if rel <= part.sweepRad:
                    midAngle = part.rawStartRad + part.rawSweepRad * 0.5
                    angDist = min((angle - midAngle) % tau, (midAngle - angle) % tau)
                    if angDist < bestAngDist:
                        bestAngDist = angDist
                        bestExpanded = feature
        if bestExpanded is not None:
            return bestExpanded
        for feature in visibleFeatures:
            if not feature.isBackbone:
                continue
            for part in feature.parts:
                if not (part.rInner <= radius <= part.rOuter):
                    continue
                rel = (angle - part.startRad) % tau
                if rel <= part.sweepRad:
                    return feature
        # Pass 2: nearest within radial/angular tolerance for thin arcs.
        bestFeature: CircularFeatureArc | None = None
        bestDistance = tolerance + 1.0
        for feature in visibleFeatures:
            for part in feature.parts:
                if not (part.rInner - tolerance <= radius <= part.rOuter + tolerance):
                    continue
                rel = (angle - part.startRad) % tau
                pad = max(0.015, tolerance / max(20.0, part.rOuter))
                if rel <= part.sweepRad + pad or (tau - rel) <= pad:
                    radialDist = max(0.0, part.rInner - radius, radius - part.rOuter)
                    priorityPenalty = 0.05 if feature.isBackbone else 0.0
                    score = radialDist + priorityPenalty
                    if score < bestDistance:
                        bestDistance = score
                        bestFeature = feature
        return bestFeature


def annularArrowPolygon(
    cx: float,
    cy: float,
    rInner: float,
    rOuter: float,
    startRad: float,
    sweepRad: float,
    strand: int | None,
    hasArrowhead: bool,
) -> tuple[tuple[float, float], ...]:
    """Sample a curved annular arc or directional wedge polygon in screen coordinates."""
    sweep = max(0.002, min(tau - 1e-4, sweepRad))
    midRadius = (rInner + rOuter) / 2.0
    thickness = max(2.0, rOuter - rInner)
    arrowRad = (
        min(sweep * 0.48, (thickness * 0.95) / max(15.0, midRadius))
        if hasArrowhead and strand in (1, -1)
        else 0.0
    )

    if arrowRad > 0.0 and strand == 1:
        bodyStart = startRad
        bodyEnd = startRad + sweep - arrowRad
        tipAngle = startRad + sweep
    elif arrowRad > 0.0 and strand == -1:
        bodyStart = startRad + arrowRad
        bodyEnd = startRad + sweep
        tipAngle = startRad
    else:
        bodyStart = startRad
        bodyEnd = startRad + sweep
        tipAngle = None

    arcPixels = abs(bodyEnd - bodyStart) * max(1.0, midRadius)
    steps = max(4, min(64, ceil(min(abs(bodyEnd - bodyStart) / radians(5.0), max(4.0, arcPixels / 4.0)))))
    outerPts: list[tuple[float, float]] = []
    innerPts: list[tuple[float, float]] = []
    for index in range(steps + 1):
        theta = bodyStart + (bodyEnd - bodyStart) * (index / steps)
        ct, st = cos(theta), sin(theta)
        outerPts.append((cx + rOuter * ct, cy + rOuter * st))
        innerPts.append((cx + rInner * ct, cy + rInner * st))

    if tipAngle is None:
        return tuple(outerPts + list(reversed(innerPts)))

    flare = min(1.5, thickness * 0.22) if (thickness >= 4.5 and arrowRad >= radians(0.8)) else 0.0
    tipPt = (cx + midRadius * cos(tipAngle), cy + midRadius * sin(tipAngle))
    if strand == 1:
        flareOuter = (cx + (rOuter + flare) * cos(bodyEnd), cy + (rOuter + flare) * sin(bodyEnd))
        flareInner = (cx + (rInner - flare) * cos(bodyEnd), cy + (rInner - flare) * sin(bodyEnd))
        return tuple(outerPts + [flareOuter, tipPt, flareInner] + list(reversed(innerPts)))

    flareOuter = (cx + (rOuter + flare) * cos(bodyStart), cy + (rOuter + flare) * sin(bodyStart))
    flareInner = (cx + (rInner - flare) * cos(bodyStart), cy + (rInner - flare) * sin(bodyStart))
    return tuple([tipPt, flareOuter] + outerPts + list(reversed(innerPts)) + [flareInner])


def _chooseTickStep(sequenceLength: int, zoom: float) -> int:
    targetTicks = min(48, max(8, int(10 * zoom)))
    for step in _TICK_STEPS:
        if sequenceLength / step <= targetTicks:
            return step
    return max(100_000, sequenceLength // targetTicks)


def _splitCircularArcs(
    arcs: list[tuple[float, float]], pad: float,
) -> list[tuple[float, float]] | None:
    segments: list[tuple[float, float]] = []
    for startRad, sweepRad in arcs:
        if sweepRad >= tau - 1e-4 or sweepRad + pad >= tau - 1e-4:
            return None
        s = startRad % tau
        end = s + sweepRad + pad
        if end <= tau:
            segments.append((s, end))
        else:
            segments.append((s, tau))
            segments.append((0.0, end - tau))
    return segments


def _laneOverlapsSegments(
    starts: list[float], ends: list[float], segments: list[tuple[float, float]],
) -> bool:
    eps = 1e-6
    for qStart, qEnd in segments:
        idx = bisect_right(starts, qStart)
        if idx > 0 and ends[idx - 1] > qStart + eps:
            return True
        if idx < len(starts) and starts[idx] < qEnd - eps:
            return True
    return False


def _insertLaneInterval(starts: list[float], ends: list[float], qStart: float, qEnd: float) -> None:
    idx = bisect_right(starts, qStart)
    if idx > 0 and ends[idx - 1] >= qStart:
        idx -= 1
        qStart = starts[idx]
        qEnd = max(ends[idx], qEnd)
        starts.pop(idx)
        ends.pop(idx)
    while idx < len(starts) and starts[idx] <= qEnd:
        qEnd = max(qEnd, ends[idx])
        starts.pop(idx)
        ends.pop(idx)
    starts.insert(idx, qStart)
    ends.insert(idx, qEnd)


def _packCircularLanes(featureArcSets: list[list[tuple[float, float]]]) -> list[int]:
    """Assign concentric track indices using each feature's actual angular part intervals."""
    if not featureArcSets:
        return []
    totalSweeps = [sum(w for _, w in arcs) for arcs in featureArcSets]
    ordered = sorted(
        range(len(featureArcSets)),
        key=lambda index: (-totalSweeps[index], featureArcSets[index][0][0]),
    )
    lanes: list[tuple[bool, list[float], list[float]]] = []
    assigned = [0] * len(featureArcSets)
    pad = 0.0
    for originalIndex in ordered:
        segments = _splitCircularArcs(featureArcSets[originalIndex], pad)
        chosen = -1
        for laneIndex, (isFull, starts, ends) in enumerate(lanes):
            if isFull:
                continue
            if segments is None:
                if not starts:
                    chosen = laneIndex
                    lanes[laneIndex] = (True, starts, ends)
                    break
                continue
            if not _laneOverlapsSegments(starts, ends, segments):
                for qStart, qEnd in segments:
                    _insertLaneInterval(starts, ends, qStart, qEnd)
                chosen = laneIndex
                break
        if chosen < 0:
            chosen = len(lanes)
            if segments is None:
                lanes.append((True, [], []))
            else:
                starts: list[float] = []
                ends: list[float] = []
                for qStart, qEnd in segments:
                    _insertLaneInterval(starts, ends, qStart, qEnd)
                lanes.append((False, starts, ends))
        assigned[originalIndex] = chosen
    return assigned


def _normalizeArc(start: int, end: int, sequenceLength: int, originRad: float) -> tuple[float, float]:
    startRad = originRad + tau * (start / sequenceLength)
    sweepRad = tau * ((end - start) / sequenceLength)
    return startRad, sweepRad


def _laneEdges(budget: float, count: int, maxPitch: float, minPitch: float = 4.0) -> list[float]:
    """Give the longest features a readable first lane, then share the remaining space."""
    if not count:
        return [0.0]
    average = budget / count
    reserve = min(minPitch, average)
    first = min(maxPitch, average * 2.5, budget - (count - 1) * reserve)
    rest = min(maxPitch, (budget - first) / max(1, count - 1))
    return list(accumulate([first] + [rest] * (count - 1), initial=0.0))


def circularBaseRadius(width: float, height: float) -> float:
    """Return the outer track budget before applying the viewport's zoom and pan."""
    sideMargin = max(84.0, min(145.0, width * 0.22))
    verticalMargin = max(24.0, min(48.0, height * 0.08))
    if width < 460 and height < 280:
        sideMargin = min(sideMargin, width * 0.235)
        verticalMargin = 13.0
    return max(52.0, min(width * 0.5 - sideMargin, height * 0.5 - verticalMargin))


def circularMaxPan(width: float, height: float, zoom: float) -> float:
    """Return the symmetric horizontal/vertical pan limit for the zoomed plasmid ring."""
    return max(40.0, circularBaseRadius(width, height) * 0.77) * max(1.0, float(zoom)) + 40.0


@dataclass(frozen=True, slots=True)
class _CircularLayoutContext:
    sequenceLength: int
    originRad: float
    zoom: float
    cx: float
    cy: float
    width: float
    height: float
    selectedFeatureId: str | None
    hoveredFeatureId: str | None
    denseLabels: bool


def _classifyCircularFeatures(
    features: tuple[SequenceFeature, ...],
    sequenceLength: int,
    options: LayerOptions,
    originRad: float,
    zoom: float,
) -> tuple[
    list[tuple[int, SequenceFeature, list[tuple[float, float]]]],
    list[tuple[int, SequenceFeature, list[tuple[float, float]]]],
    list[tuple[int, SequenceFeature]],
    list[tuple[int, SequenceFeature]],
]:
    """Partition selectable features into outer, inner, primer, and backbone entries."""
    outerEntries: list[tuple[int, SequenceFeature, list[tuple[float, float]]]] = []
    innerEntries: list[tuple[int, SequenceFeature, list[tuple[float, float]]]] = []
    primerEntries: list[tuple[int, SequenceFeature]] = []
    sourceEntries: list[tuple[int, SequenceFeature]] = []
    for index, feature in enumerate(features):
        exactParts = [
            part for part in feature.parts
            if part.isSelectable and part.start is not None and part.end is not None
        ]
        if not exactParts:
            continue
        if feature.type == "primer_bind":
            if options.showPrimers:
                primerEntries.append((index, feature))
            continue
        if not options.showFeatures:
            continue
        if isWholeRecordSource(feature, sequenceLength):
            sourceEntries.append((index, feature))
            continue
        minSweep = radians(1.4 / max(zoom, 1e-6))
        partArcsNorm = []
        for part in exactParts:
            rawStart = originRad + tau * (part.start / sequenceLength)
            rawSweep = tau * ((part.end - part.start) / sequenceLength)
            visibleSweep = max(rawSweep, minSweep)
            visibleStart = rawStart - (visibleSweep - rawSweep) * 0.5
            partArcsNorm.append((visibleStart, visibleSweep))
        if feature.strand == -1:
            innerEntries.append((index, feature, partArcsNorm))
        else:
            outerEntries.append((index, feature, partArcsNorm))
    return outerEntries, innerEntries, primerEntries, sourceEntries


def _buildCircularTicks(
    sequenceLength: int,
    zoom: float,
    originRad: float,
    cx: float,
    cy: float,
    tickRingRadius: float,
) -> tuple[CircularTick, ...]:
    """Build coordinate ticks and optional numeric labels along the inner ring."""
    step = _chooseTickStep(sequenceLength, zoom)
    tickStep = step // 5 if tickRingRadius >= 80 and step % 5 == 0 else step
    ticks: list[CircularTick] = []
    minTickGapRad = radians(16.0 / zoom)
    for boundary in range(0, sequenceLength, tickStep):
        angle = originRad + tau * (boundary / sequenceLength)
        ct, st = cos(angle), sin(angle)
        major = boundary % step == 0
        tickLength = 5.0 if major else 2.5
        # The inspector map can be only 140 pixels tall. Keep tick marks, but
        # reserve its small center for the record size until coordinates fit.
        showLabel = major and tickRingRadius >= 62 and (
            boundary == 0 or (tau - tau * (boundary / sequenceLength)) >= minTickGapRad
        )
        label = "1" if boundary == 0 else f"{boundary:,}"
        labelRadius = max(18.0, tickRingRadius - 10 - len(label) * 3)
        ticks.append(
            CircularTick(
                boundary=boundary,
                label=label,
                innerX=cx + (tickRingRadius - tickLength) * ct,
                innerY=cy + (tickRingRadius - tickLength) * st,
                outerX=cx + tickRingRadius * ct,
                outerY=cy + tickRingRadius * st,
                labelX=cx + labelRadius * ct,
                labelY=cy + labelRadius * st,
                showLabel=showLabel,
            )
        )
    return tuple(ticks)


def _buildCircularFeatureArc(
    context: _CircularLayoutContext,
    featureIndex: int,
    feature: SequenceFeature,
    lane: int,
    innerRadius: float,
    outerRadius: float,
    isPrimer: bool,
    *,
    isBackbone: bool = False,
) -> tuple[CircularFeatureArc, LabelCandidate | None]:
    """Project one feature's selectable parts onto an annular lane and optional label candidate."""
    minSweep = radians((1.0 if isPrimer else 1.4) / context.zoom)
    partArcs: list[CircularPartArc] = []
    for partIndex, part in enumerate(feature.parts):
        if not part.isSelectable or part.start is None or part.end is None:
            continue
        partStart, partEnd = part.start, part.end
        rawStartRad, rawSweepRad = _normalizeArc(
            partStart, partEnd, context.sequenceLength, context.originRad,
        )
        visibleSweepRad = max(rawSweepRad, minSweep)
        visibleStartRad = rawStartRad - (visibleSweepRad - rawSweepRad) * 0.5
        is3pTip = hasIntact3PrimeTip(feature, partIndex)
        partArcs.append(
            CircularPartArc(
                start=partStart,
                end=partEnd,
                strand=part.strand if part.strand is not None else feature.strand,
                startRad=visibleStartRad,
                sweepRad=visibleSweepRad,
                rInner=innerRadius,
                rOuter=outerRadius,
                hasArrowhead=is3pTip and feature.strand in (1, -1) and not isBackbone,
                rawStartRad=rawStartRad,
                rawSweepRad=rawSweepRad,
            )
        )

    isSelected = feature.featureId == context.selectedFeatureId
    isHovered = feature.featureId == context.hoveredFeatureId
    color = annotationColor(feature)
    arc = CircularFeatureArc(
        featureId=feature.featureId,
        label=feature.displayLabel,
        featureType=feature.type,
        strand=feature.strand,
        color=color,
        lane=lane,
        rInner=innerRadius,
        rOuter=outerRadius,
        parts=tuple(partArcs),
        isPrimer=isPrimer,
        isSelected=isSelected,
        isHovered=isHovered,
        partCount=len(feature.parts),
        isBackbone=isBackbone,
    )
    if isBackbone and not (context.denseLabels or isSelected or isHovered):
        return arc, None
    longest = arc.longestPart
    longestMidpointRad = longest.startRad + longest.sweepRad / 2
    anchorX = context.cx + outerRadius * cos(longestMidpointRad)
    anchorY = context.cy + outerRadius * sin(longestMidpointRad)
    if context.zoom > 1.05 and not (isSelected or isHovered):
        if not (-24.0 <= anchorX <= context.width + 24.0 and -24.0 <= anchorY <= context.height + 24.0):
            return arc, None
    if isPrimer and context.zoom < 2.2 and not (context.denseLabels or isSelected or isHovered):
        return arc, None

    totalLength = sum(part.end - part.start for part in partArcs)
    text = feature.displayLabel
    mappedType = mapFeatureType(feature)
    candidate = LabelCandidate(
        featureId=feature.featureId,
        rawLabel=feature.displayLabel,
        featureType=feature.type,
        text=text,
        color=color,
        theta=longestMidpointRad,
        anchorX=anchorX,
        anchorY=anchorY,
        width=max(28.0, len(text) * 6.4 + 8.0),
        totalBp=totalLength,
        isPrimer=isPrimer,
        priority=(
            2 if isSelected else int(isHovered),
            TYPE_PRIORITY.get(mappedType, 1),
            totalLength,
            -featureIndex,
        ),
        isSelected=isSelected,
        isHovered=isHovered,
        regulatoryClasses=feature.qualifierValues("regulatory_class"),
    )
    return arc, candidate


def _buildFeatureArcsAndCandidates(
    context: _CircularLayoutContext,
    backboneRadius: float,
    trackGap: float,
    sourceEntries: list[tuple[int, SequenceFeature]],
    outerEntries: list[tuple[int, SequenceFeature, list[tuple[float, float]]]],
    outerLanes: list[int],
    outerEdges: list[float],
    innerEntries: list[tuple[int, SequenceFeature, list[tuple[float, float]]]],
    innerLanes: list[int],
    innerEdges: list[float],
    primerEntries: list[tuple[int, SequenceFeature]],
) -> tuple[tuple[CircularFeatureArc, ...], list[LabelCandidate]]:
    """Construct feature arcs across backbone, outer/inner lanes, and primer tracks."""
    arcs: list[CircularFeatureArc] = []
    rawCandidates: list[LabelCandidate] = []

    def appendArc(arc: CircularFeatureArc, candidate: LabelCandidate | None) -> None:
        arcs.append(arc)
        if candidate is not None:
            rawCandidates.append(candidate)

    for index, feature in sourceEntries:
        appendArc(*_buildCircularFeatureArc(
            context, index, feature, 0, backboneRadius - 1, backboneRadius + 1, False, isBackbone=True,
        ))

    for entries, lanes, edges, direction in (
        (outerEntries, outerLanes, outerEdges, 1),
        (innerEntries, innerLanes, innerEdges, -1),
    ):
        for (index, feature, _), lane in zip(entries, lanes, strict=True):
            pitch = edges[lane + 1] - edges[lane]
            near = backboneRadius + direction * (trackGap + edges[lane])
            far = near + direction * (pitch - min(2.0, pitch * 0.15))
            appendArc(*_buildCircularFeatureArc(
                context, index, feature, lane, min(near, far), max(near, far), False,
            ))

    for index, feature in primerEntries:
        reverse = feature.strand == -1
        edges = innerEdges if reverse else outerEdges
        direction = -1 if reverse else 1
        near = backboneRadius + direction * (trackGap + edges[-2])
        far = near + direction * min(4.0, edges[-1] - edges[-2])
        appendArc(*_buildCircularFeatureArc(
            context, index, feature, len(edges) - 2, min(near, far), max(near, far), True,
        ))

    return tuple(arcs), rawCandidates


def _buildSelectionAndViewportArcs(
    selection: SequenceSelection | None,
    visibleInterval: tuple[int, int] | None,
    sequenceLength: int,
    originRad: float,
) -> tuple[tuple[CircularSelectionArc, ...], CircularSelectionArc | None]:
    """Project selected intervals and the optional viewport highlight onto the backbone."""
    selArcs: list[CircularSelectionArc] = []
    if selection is not None and len(selection):
        for segmentStart, segmentEnd in selection.segments:
            if segmentStart < segmentEnd:
                startRad, sweepRad = _normalizeArc(segmentStart, segmentEnd, sequenceLength, originRad)
                selArcs.append(CircularSelectionArc(segmentStart, segmentEnd, startRad, sweepRad))

    visibleArc: CircularSelectionArc | None = None
    if visibleInterval is not None and visibleInterval[0] < visibleInterval[1]:
        visibleStart, visibleEnd = visibleInterval
        visibleStartRad, visibleSweepRad = _normalizeArc(
            visibleStart, visibleEnd, sequenceLength, originRad,
        )
        visibleArc = CircularSelectionArc(visibleStart, visibleEnd, visibleStartRad, visibleSweepRad)
    return tuple(selArcs), visibleArc


def _resolveCircularContext(
    sequenceLength: int,
    width: float,
    height: float,
    rotationDeg: float,
    zoom: float,
    panX: float,
    panY: float,
    selection: SequenceSelection | None,
    hoveredFeatureId: str | None,
    denseLabels: bool,
) -> tuple[_CircularLayoutContext, float, float, float]:
    """Validate sequence length and clamp zoom, pan, and ring center geometry."""
    if sequenceLength <= 0:
        raise ValueError("Sequence length must be positive for circular layout.")
    if any(not isfinite(value) for value in (width, height, rotationDeg, zoom, panX, panY)):
        raise ValueError("Circular layout dimensions and view transforms must be finite.")
    if width <= 0 or height <= 0:
        raise ValueError("Circular layout width and height must be positive.")
    clampedZoom = max(1.0, min(8.0, float(zoom)))
    baseMaxRadius = circularBaseRadius(width, height)
    baseBackboneRadius = max(40.0, baseMaxRadius * 0.77)
    maxRingRadius = baseMaxRadius * clampedZoom
    backboneRadius = baseBackboneRadius * clampedZoom
    if clampedZoom <= 1.0 + 1e-4:
        panX = panY = 0.0
    else:
        maxPan = circularMaxPan(width, height, clampedZoom)
        panX = max(-maxPan, min(maxPan, panX))
        panY = max(-maxPan, min(maxPan, panY))
    context = _CircularLayoutContext(
        sequenceLength=sequenceLength,
        originRad=-pi / 2.0 + radians(rotationDeg),
        zoom=clampedZoom,
        cx=width / 2.0 + panX,
        cy=height / 2.0 + panY,
        width=width,
        height=height,
        selectedFeatureId=selection.featureId if selection is not None else None,
        hoveredFeatureId=hoveredFeatureId,
        denseLabels=denseLabels,
    )
    return context, baseBackboneRadius, backboneRadius, maxRingRadius


def _resolveCircularTrackBudgets(
    backboneRadius: float,
    maxRingRadius: float,
    outerEntries: list[tuple[int, SequenceFeature, list[tuple[float, float]]]],
    innerEntries: list[tuple[int, SequenceFeature, list[tuple[float, float]]]],
    primerEntries: list[tuple[int, SequenceFeature]],
) -> tuple[list[int], list[int], list[float], list[float], float, float]:
    """Pack feature lanes and allocate concentric radial budgets within the ring."""
    outerLanes = _packCircularLanes([item[2] for item in outerEntries])
    innerLanes = _packCircularLanes([item[2] for item in innerEntries])
    # Dense overlaps must fit the radial budget with a minimum lane pitch floor so
    # bands and arrowheads remain legible; zooming unpacks overflow lanes smoothly.
    trackGap = min(7.0, backboneRadius * 0.04)
    minPitch = 3.5 if backboneRadius < 80.0 else 5.5
    maxPitch = min(20.0, backboneRadius * 0.13)
    outerBudget = max(minPitch, maxRingRadius - backboneRadius - trackGap)
    innerCoreFloor = 64.0 if backboneRadius >= 120.0 else 18.0
    innerBudget = max(minPitch, backboneRadius - trackGap - innerCoreFloor)
    hasOuterPrimer = any(feature.strand != -1 for _, feature in primerEntries)
    hasInnerPrimer = any(feature.strand == -1 for _, feature in primerEntries)
    maxOuterFeatureLanes = max(1, int(outerBudget // minPitch) - int(hasOuterPrimer))
    maxInnerFeatureLanes = max(1, int(innerBudget // minPitch) - int(hasInnerPrimer))
    outerLanes = [min(lane, maxOuterFeatureLanes - 1) for lane in outerLanes]
    innerLanes = [min(lane, maxInnerFeatureLanes - 1) for lane in innerLanes]
    outerTrackCount = max(outerLanes, default=-1) + 1 + int(hasOuterPrimer)
    innerTrackCount = max(innerLanes, default=-1) + 1 + int(hasInnerPrimer)
    outerEdges = _laneEdges(outerBudget, outerTrackCount, maxPitch, minPitch)
    innerEdges = _laneEdges(innerBudget, innerTrackCount, maxPitch, minPitch)
    tickRingRadius = max(18.0, backboneRadius - trackGap - innerEdges[-1] - 2.0)
    return outerLanes, innerLanes, outerEdges, innerEdges, trackGap, tickRingRadius


_DEFAULT_LAYER_OPTIONS = LayerOptions()


def buildCircularMapLayout(
    sequenceLength: int,
    features: tuple[SequenceFeature, ...],
    *,
    width: float,
    height: float,
    options: LayerOptions = _DEFAULT_LAYER_OPTIONS,
    selection: SequenceSelection | None = None,
    visibleInterval: tuple[int, int] | None = None,
    hoveredFeatureId: str | None = None,
    denseLabels: bool = False,
    rotationDeg: float = 0.0,
    zoom: float = 1.0,
    panX: float = 0.0,
    panY: float = 0.0,
    maxLabels: int = 22,
    labelHeader: float = 20.0,
    labelFooter: float = 20.0,
    showCalloutIntervals: bool = False,
    arcLabelWidth: Callable[[str], float] | None = None,
) -> CircularMapLayout:
    """Compute concentric feature arcs, ticks, selection arcs, zoom, and relevant labels."""
    context, baseBackboneRadius, backboneRadius, maxRingRadius = _resolveCircularContext(
        sequenceLength, width, height, rotationDeg, zoom, panX, panY,
        selection, hoveredFeatureId, denseLabels,
    )
    outerEntries, innerEntries, primerEntries, sourceEntries = _classifyCircularFeatures(
        features, sequenceLength, options, context.originRad, context.zoom,
    )
    outerLanes, innerLanes, outerEdges, innerEdges, trackGap, tickRingRadius = (
        _resolveCircularTrackBudgets(
            backboneRadius, maxRingRadius, outerEntries, innerEntries, primerEntries,
        )
    )
    ticks = _buildCircularTicks(
        sequenceLength, context.zoom, context.originRad, context.cx, context.cy, tickRingRadius,
    )
    arcs, rawCandidates = _buildFeatureArcsAndCandidates(
        context, backboneRadius, trackGap,
        sourceEntries, outerEntries, outerLanes, outerEdges,
        innerEntries, innerLanes, innerEdges, primerEntries,
    )
    callouts, arcLabelIds, hiddenLabelCount = placeCircularCallouts(
        arcs, rawCandidates,
        sequenceLength=sequenceLength, width=width, height=height, cx=context.cx, cy=context.cy,
        backboneRadius=backboneRadius, zoom=context.zoom, denseLabels=denseLabels,
        maxLabels=maxLabels, labelHeader=labelHeader, labelFooter=labelFooter,
        showCalloutIntervals=showCalloutIntervals, arcLabelWidth=arcLabelWidth,
    )
    selectionArcs, visibleArc = _buildSelectionAndViewportArcs(
        selection, visibleInterval, sequenceLength, context.originRad,
    )
    return CircularMapLayout(
        sequenceLength=sequenceLength, width=width, height=height,
        cx=context.cx, cy=context.cy,
        backboneRadius=backboneRadius, baseBackboneRadius=baseBackboneRadius,
        rotationDeg=rotationDeg, zoom=context.zoom,
        ticks=ticks, features=arcs, callouts=callouts, arcLabelIds=arcLabelIds,
        selectionArcs=selectionArcs, visibleArc=visibleArc,
        totalVisibleFeatures=len(arcs), hiddenLabelCount=hiddenLabelCount,
    )
