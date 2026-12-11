"""Label clustering, inline arc selection, and callout collision relaxation for circular maps."""

from collections import defaultdict
from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace
from math import cos, sin, sqrt
import re
from typing import Protocol

from openplasmid.domain.map_features import LANDMARK_TYPES


TYPE_PRIORITY = {
    "misc_recomb": 8,
    "gene": 6,
    "CDS": 6,
    "promoter": 5,
    "enhancer": 4,
    "regulatory": 4,
    "rep_origin": 4,
    "polyA_signal": 3,
    "terminator": 3,
    "misc_feature": 2,
    "protein_bind": 1,
    "primer_bind": 0,
}

_SHORT_LABEL_TYPES = LANDMARK_TYPES | {"enhancer", "regulatory", "polyA_signal", "misc_recomb"}
_COORDINATE_LABEL = re.compile(r"(?:translation|CDS|feature)\s+[\d,]+\s*[-–:]\s*[\d,]+", re.I)


class ArcLabelGeometry(Protocol):
    """Minimal arc geometry protocol needed for inline label placement."""

    @property
    def featureId(self) -> str: ...
    @property
    def label(self) -> str: ...
    @property
    def rInner(self) -> float: ...
    @property
    def rOuter(self) -> float: ...
    @property
    def isBackbone(self) -> bool: ...
    @property
    def isPrimer(self) -> bool: ...
    @property
    def isSelected(self) -> bool: ...
    @property
    def isHovered(self) -> bool: ...
    @property
    def longestPart(self) -> object: ...


@dataclass(frozen=True, slots=True)
class CircularLabelCallout:
    """Collision-resolved external label with an elbowed leader line."""

    featureId: str
    text: str
    color: str
    side: str  # "left" or "right"
    anchorX: float
    anchorY: float
    elbowX: float
    elbowY: float
    labelX: float
    labelY: float
    width: float
    height: float
    isSelected: bool
    isHovered: bool


@dataclass(frozen=True, slots=True)
class LabelCandidate:
    """Candidate feature label prior to clustering, inline placement, and relaxation."""

    featureId: str
    rawLabel: str
    featureType: str
    text: str
    color: str
    theta: float
    anchorX: float
    anchorY: float
    width: float
    totalBp: int
    isPrimer: bool
    priority: tuple[int, int, int, int]
    isSelected: bool
    isHovered: bool
    regulatoryClasses: tuple[str, ...]


def relaxVerticalPositions(targets: list[float], minY: float, maxY: float, pitch: float) -> list[float]:
    """Push overlapping callouts apart deterministically while staying inside vertical bounds."""
    if not targets:
        return []
    # Pool neighboring labels whose ideal positions would violate the minimum pitch.
    # Each pool stays centered on its anchors, including dense clusters near a pole.
    pools: list[tuple[float, int]] = []
    for index, y in enumerate(targets):
        mean, count = y - index * pitch, 1
        while pools and pools[-1][0] > mean:
            previous, size = pools.pop()
            mean = (previous * size + mean * count) / (size + count)
            count += size
        pools.append((mean, count))
    lastStart = max(minY, maxY - (len(targets) - 1) * pitch)
    positions = [min(lastStart, max(minY, mean)) for mean, size in pools for _ in range(size)]
    return [start + index * pitch for index, start in enumerate(positions)]


def _truncateLabel(label: str, limit: int = 22) -> str:
    return label if len(label) <= limit else label[:limit - 1] + "…"


def _collapseCandidateGroup(items: list[LabelCandidate]) -> LabelCandidate:
    """Represent several identically named annotations of the same kind."""
    itemsSorted = sorted(items, key=lambda x: x.theta)
    chosen = itemsSorted[len(itemsSorted) // 2]
    text = f"{_truncateLabel(chosen.rawLabel, 18)} (×{len(items)})"
    return replace(
        chosen,
        text=text,
        width=max(32.0, len(text) * 6.4 + 8.0),
        priority=(
            0,
            chosen.priority[1],
            max(item.totalBp for item in items) + len(items) * 20,
            chosen.priority[3],
        ),
    )


def selectOverviewCandidates(
    rawCandidates: list[LabelCandidate],
    *,
    sequenceLength: int,
    zoom: float,
    denseLabels: bool,
) -> tuple[list[LabelCandidate], int]:
    """Group identical labels and prioritize landmark annotations at overview zoom."""
    if denseLabels or zoom >= 1.8:
        return rawCandidates, 0

    # Numbered names and changes of case can identify distinct loci.
    exactGroups: dict[tuple[str, tuple[str, ...], str], list[LabelCandidate]] = defaultdict(list)
    for item in rawCandidates:
        if item.isSelected or item.isHovered or item.isPrimer:
            continue
        exactGroups[(item.featureType, item.regulatoryClasses, item.rawLabel)].append(item)

    groupedIds: set[str] = set()
    kept: list[LabelCandidate] = [
        item for item in rawCandidates if item.isSelected or item.isHovered
    ]
    collapsedHidden = 0

    for items in exactGroups.values():
        if len(items) < 3:
            continue
        kept.append(_collapseCandidateGroup(items))
        groupedIds.update(x.featureId for x in items)
        collapsedHidden += len(items) - 1

    # Skip short fragment labels in the overview of larger plasmids.
    minFragmentLength = 15 if sequenceLength >= 1000 else 1
    for item in rawCandidates:
        if item.isSelected or item.isHovered or item.featureId in groupedIds:
            continue
        if item.isPrimer:
            collapsedHidden += 1
            continue
        if item.totalBp < minFragmentLength and item.featureType not in _SHORT_LABEL_TYPES:
            collapsedHidden += 1
            continue
        if item.totalBp < 12 and sequenceLength >= 1000 and item.featureType == "CDS":
            # Partial CDS fragments (< 12 bp) stay clickable on ring without crowding overview labels.
            collapsedHidden += 1
            continue
        kept.append(item)

    return kept, collapsedHidden


def _orientation(ax: float, ay: float, bx: float, by: float, cx: float, cy: float) -> float:
    return (cy - ay) * (bx - ax) - (by - ay) * (cx - ax)


def _segmentsIntersect(
    ax: float, ay: float, bx: float, by: float,
    cx: float, cy: float, dx: float, dy: float,
) -> bool:
    """Return True when two 2D segments strictly cross away from shared endpoints."""
    if max(ax, bx) < min(cx, dx) or max(cx, dx) < min(ax, bx):
        return False
    if max(ay, by) < min(cy, dy) or max(cy, dy) < min(ay, by):
        return False
    d1 = _orientation(cx, cy, dx, dy, ax, ay)
    d2 = _orientation(cx, cy, dx, dy, bx, by)
    if (d1 > 0.0 and d2 > 0.0) or (d1 < 0.0 and d2 < 0.0) or d1 == 0.0 or d2 == 0.0:
        return False
    d3 = _orientation(ax, ay, bx, by, cx, cy)
    d4 = _orientation(ax, ay, bx, by, dx, dy)
    return (d3 > 0.0 and d4 < 0.0) or (d3 < 0.0 and d4 > 0.0)


def _leaderSegments(
    side: str, ax: float, ay: float, ex: float, ey: float, lx: float, ly: float,
) -> tuple[tuple[float, float, float, float], ...]:
    direction = -1.0 if side == "left" else 1.0
    endX = lx - 5.0 * direction
    stub = min(7.0, max(0.0, (endX - ex) * direction))
    bendX = endX - stub * direction
    return ((ax, ay, ex, ey), (ex, ey, bendX, ly), (bendX, ly, endX, ly))


def _polylinesCross(
    side: str,
    first: tuple[LabelCandidate, float, float, float, float, float | None],
    second: tuple[LabelCandidate, float, float, float, float, float | None],
) -> bool:
    segsA = _leaderSegments(side, first[0].anchorX, first[0].anchorY, first[1], first[2], first[3], first[4])
    segsB = _leaderSegments(side, second[0].anchorX, second[0].anchorY, second[1], second[2], second[3], second[4])
    return any(_segmentsIntersect(*sa, *sb) for sa in segsA for sb in segsB)


def _eliminateLeaderCrossings(
    side: str,
    entries: list[tuple[LabelCandidate, float, float, float, float, float | None]],
    *,
    nonZoomed: bool,
) -> None:
    """Uncross leader polylines while keeping vertical slot positions fixed."""
    count = len(entries)
    if count < 2:
        return
    if nonZoomed:
        # Triangle inequality guarantees termination when swapping intersecting anchor->elbow pairs.
        for _ in range(count * 2):
            changed = False
            for i in range(count):
                itemA, exA, eyA, lxA, lyA, wA = entries[i]
                axA, ayA = itemA.anchorX, itemA.anchorY
                for j in range(i + 1, count):
                    itemB, exB, eyB, lxB, lyB, wB = entries[j]
                    if _segmentsIntersect(axA, ayA, exA, eyA, itemB.anchorX, itemB.anchorY, exB, eyB):
                        if not _segmentsIntersect(itemB.anchorX, itemB.anchorY, exA, eyA, axA, ayA, exB, eyB):
                            entries[i] = (itemB, exA, eyA, lxA, lyA, wA)
                            entries[j] = (itemA, exB, eyB, lxB, lyB, wB)
                            itemA = itemB
                            axA, ayA = itemA.anchorX, itemA.anchorY
                            changed = True
            if not changed:
                break

    for _ in range(count):
        changed = False
        for i in range(count):
            entryA = entries[i]
            for j in range(i + 1, count):
                entryB = entries[j]
                if not _polylinesCross(side, entryA, entryB):
                    continue
                swappedA = (entryB[0], entryA[1], entryA[2], entryA[3], entryA[4], entryA[5])
                swappedB = (entryA[0], entryB[1], entryB[2], entryB[3], entryB[4], entryB[5])
                if _polylinesCross(side, swappedA, swappedB):
                    continue
                beforePairs = sum(
                    1 for k in range(count) if k != i and k != j
                    and (_polylinesCross(side, entryA, entries[k]) or _polylinesCross(side, entryB, entries[k]))
                )
                afterPairs = sum(
                    1 for k in range(count) if k != i and k != j
                    and (_polylinesCross(side, swappedA, entries[k]) or _polylinesCross(side, swappedB, entries[k]))
                )
                if afterPairs <= beforePairs:
                    entries[i] = swappedA
                    entries[j] = swappedB
                    entryA = swappedA
                    changed = True
        if not changed:
            break


def _fitColumnLabel(item: LabelCandidate, maxWidth: float | None) -> tuple[str, float]:
    if maxWidth is None or item.width <= maxWidth:
        return item.text, item.width
    maxChars = max(4, int((maxWidth - 8.0) // 6.4))
    text = _truncateLabel(item.text, maxChars)
    return text, max(28.0, len(text) * 6.4 + 8.0)


def _relaxSideCallouts(
    candidates: list[LabelCandidate],
    side: str,
    cx: float,
    cy: float,
    elbowRadius: float,
    labelX: float,
    minY: float,
    maxY: float,
    pitch: float,
    labelHeight: float,
    zoomed: bool,
    compact: bool,
    columnPitch: float | None,
    *,
    outerLabelX: float | None = None,
    innerMaxWidth: float | None = None,
    outerMaxWidth: float | None = None,
) -> list[CircularLabelCallout]:
    if not candidates:
        return []

    def idealY(item: LabelCandidate) -> float:
        return item.anchorY if zoomed else cy + elbowRadius * sin(item.theta)

    ordered = sorted(
        candidates,
        key=lambda item: (idealY(item), item.anchorX if side == "right" else -item.anchorX),
    )
    singleCap = int((maxY - minY) // pitch) + 1
    useTwoTier = outerLabelX is not None and not zoomed and not compact and len(ordered) > singleCap

    slotCoords: list[tuple[float, float, float | None]] = []
    if useTwoTier:
        innerItems = ordered[0::2]
        outerItems = ordered[1::2]
        ysInner = relaxVerticalPositions([idealY(item) for item in innerItems], minY, maxY, pitch)
        ysOuter = relaxVerticalPositions(
            [idealY(item) + pitch * 0.5 for item in outerItems],
            minY + pitch * 0.5,
            maxY,
            pitch,
        )
        innerIndex = outerIndex = 0
        for index in range(len(ordered)):
            if index % 2 == 0:
                slotCoords.append((labelX, ysInner[innerIndex], innerMaxWidth))
                innerIndex += 1
            else:
                slotCoords.append((outerLabelX, ysOuter[outerIndex], outerMaxWidth))
                outerIndex += 1
    else:
        targets = [idealY(item) for item in ordered]
        if columnPitch is not None:
            spacing = min(columnPitch, (maxY - minY) / max(1, len(ordered) - 1))
            # A lone label follows its feature. A crowded column uses the available height.
            count = len(ordered)
            center = cy + (sum(targets) / count - cy) / count
            targets = [center + (index - (count - 1) / 2) * spacing for index in range(count)]
        ys = relaxVerticalPositions(targets, minY, maxY, pitch)
        for y in ys:
            slotCoords.append((labelX, y, None))

    ry = max(elbowRadius, cy - minY + 2.0, maxY - cy + 2.0)
    entries: list[tuple[LabelCandidate, float, float, float, float, float | None]] = []
    for item, (slotX, y, slotMaxWidth) in zip(ordered, slotCoords, strict=True):
        textX = slotX
        if zoomed:
            elbowX = (item.anchorX + textX) * 0.5
            elbowY = (item.anchorY + y) * 0.5
        elif compact:
            elbowX = cx + elbowRadius * cos(item.theta)
            elbowY = cy + elbowRadius * sin(item.theta)
        else:
            elbowY = y
            dx = elbowRadius * sqrt(max(0.0, 1.0 - ((elbowY - cy) / ry) ** 2))
            elbowX = (cx + dx) if side == "right" else (cx - dx)

        if compact or (not zoomed and len(ordered) < 5):
            # Sparse labels follow the rim. Crowded sides share a common text edge.
            dy = max(0.0, abs(y - cy) - labelHeight / 2)
            halfChord = sqrt(max(0.0, elbowRadius ** 2 - dy ** 2))
            offset = max(halfChord, abs(elbowX - cx)) + (4 if compact else 14)
            textX = min(cx + offset, textX) if side == "right" else max(cx - offset, textX)

        if not zoomed and not compact:
            if side == "right":
                elbowX = min(textX - 9.0, elbowX)
            else:
                elbowX = max(textX + 9.0, elbowX)

        entries.append((item, elbowX, elbowY, textX, y, slotMaxWidth))

    _eliminateLeaderCrossings(side, entries, nonZoomed=not zoomed and not compact)

    result: list[CircularLabelCallout] = []
    for item, elbowX, elbowY, textX, y, slotMaxWidth in entries:
        text, calloutWidth = _fitColumnLabel(item, slotMaxWidth)
        result.append(
            CircularLabelCallout(
                featureId=item.featureId,
                text=text,
                color=item.color,
                side=side,
                anchorX=item.anchorX,
                anchorY=item.anchorY,
                elbowX=elbowX,
                elbowY=elbowY,
                labelX=textX,
                labelY=y,
                width=calloutWidth,
                height=labelHeight,
                isSelected=item.isSelected,
                isHovered=item.isHovered,
            )
        )
    return result


def selectArcLabelIds(
    arcs: Sequence[ArcLabelGeometry],
    candidates: list[LabelCandidate],
    arcLabelWidth: Callable[[str], float] | None,
) -> set[str]:
    """Identify candidate labels that fit directly inside their feature arc."""
    if arcLabelWidth is None:
        return set()
    byId = {arc.featureId: arc for arc in arcs}
    arcLabelIds: set[str] = set()
    for item in candidates:
        arc = byId[item.featureId]
        if (arc.isBackbone or arc.isPrimer or arc.isSelected or arc.isHovered
                or arc.label != item.text or arc.rOuter - arc.rInner < 14):
            continue
        part = arc.longestPart
        available = part.sweepRad * (arc.rInner + arc.rOuter) / 2 - (arc.rOuter - arc.rInner) * 2 - 8
        if arcLabelWidth(arc.label) <= available:
            arcLabelIds.add(arc.featureId)
    return arcLabelIds


def placeCircularCallouts(
    arcs: Sequence[ArcLabelGeometry],
    rawCandidates: list[LabelCandidate],
    *,
    sequenceLength: int,
    width: float,
    height: float,
    cx: float,
    cy: float,
    backboneRadius: float,
    zoom: float,
    denseLabels: bool,
    maxLabels: int,
    labelHeader: float,
    labelFooter: float,
    showCalloutIntervals: bool,
    arcLabelWidth: Callable[[str], float] | None,
) -> tuple[tuple[CircularLabelCallout, ...], frozenset[str], int]:
    """Filter, bucket, and relax external callouts plus inline arc labels."""
    candidates, prefilteredHidden = selectOverviewCandidates(
        rawCandidates, sequenceLength=sequenceLength, zoom=zoom, denseLabels=denseLabels,
    )
    arcLabelIds = selectArcLabelIds(arcs, candidates, arcLabelWidth)
    if arcLabelIds:
        candidates = [item for item in candidates if item.featureId not in arcLabelIds]

    compact = width < 460 and height < 280 and zoom <= 1.05 and not denseLabels
    if showCalloutIntervals:
        labelHeight = 43.0 if width < 720 else 30.0
        columnPitch = None
    else:
        labelHeight = 39.0 if compact else 15.0
        columnPitch = 44.0 if compact else None
    labelPitch = labelHeight + (1.0 if denseLabels else 5.0)
    minY = labelHeader
    maxY = max(minY + 20.0, height - labelFooter)
    zoomed = zoom > 1.05

    trackRadius = max((arc.rOuter for arc in arcs), default=backboneRadius)
    elbowRadius = max(trackRadius, backboneRadius) + (3.0 if compact else 10.0)
    if zoomed:
        leftLabelX = min(132.0, width * 0.28)
        rightLabelX = max(width - 132.0, width * 0.72)
    else:
        stub = 3.0 if compact else 26.0
        leftLabelX = max(8.0, cx - elbowRadius - stub)
        rightLabelX = min(width - 8.0, cx + elbowRadius + stub)

    leftOuterLabelX: float | None = None
    rightOuterLabelX: float | None = None
    leftInnerWidth: float | None = None
    leftOuterWidth: float | None = None
    rightInnerWidth: float | None = None
    rightOuterWidth: float | None = None
    capacityPerSide = int((maxY - minY) // labelPitch) + 1
    leftSideCap = capacityPerSide
    rightSideCap = capacityPerSide

    if denseLabels and not compact and not showCalloutIntervals and width >= 640.0 and not zoomed:
        singleColPerSide = int((maxY - minY) // 16.0) + 1
        leftAllCount = sum(1 for item in candidates if cos(item.theta) < 0.0)
        rightAllCount = len(candidates) - leftAllCount
        if max(leftAllCount, rightAllCount) > singleColPerSide:
            labelHeight = 12.0
            labelPitch = 13.0
            capacityPerSide = int((maxY - minY) // labelPitch) + 1
            outerColCap = int((maxY - (minY + labelPitch * 0.5)) // labelPitch) + 1
            leftMarginRoom = cx - trackRadius
            rightMarginRoom = width - (cx + trackRadius)
            if leftMarginRoom >= 140.0:
                offset = min(88.0, max(56.0, leftLabelX * 0.52))
                candidateOuter = max(44.0, leftLabelX - offset)
                if leftLabelX - candidateOuter >= 44.0:
                    leftOuterLabelX = candidateOuter
                    leftOuterWidth = leftOuterLabelX - 4.0
                    leftInnerWidth = leftLabelX - leftOuterLabelX - 4.0
            if rightMarginRoom >= 140.0:
                offset = min(88.0, max(56.0, (width - rightLabelX) * 0.52))
                candidateOuter = min(width - 44.0, rightLabelX + offset)
                if candidateOuter - rightLabelX >= 44.0:
                    rightOuterLabelX = candidateOuter
                    rightOuterWidth = (width - rightOuterLabelX) - 4.0
                    rightInnerWidth = rightOuterLabelX - rightLabelX - 4.0
            leftSideCap = (capacityPerSide + outerColCap) if leftOuterLabelX is not None else capacityPerSide
            rightSideCap = (capacityPerSide + outerColCap) if rightOuterLabelX is not None else capacityPerSide

    totalCap = (
        min(len(candidates), leftSideCap + rightSideCap)
        if denseLabels
        else min(capacityPerSide * 2, max(maxLabels, int(maxLabels * zoom)))
    )
    sideCap = min(capacityPerSide, max(3, totalCap // 2))

    def labelPriority(item: LabelCandidate) -> tuple:
        active, *importance = item.priority
        named = item.rawLabel.casefold() != item.featureType.casefold()
        descriptive = named and not _COORDINATE_LABEL.fullmatch(item.rawLabel)
        return (active, bool(compact and descriptive), *importance)

    leftBucket: list[LabelCandidate] = []
    rightBucket: list[LabelCandidate] = []
    cappedHidden = 0
    for item in sorted(candidates, key=labelPriority, reverse=True):
        isLeft = (item.anchorX < width / 2.0) if zoomed else (cos(item.theta) < 0.0)
        sideList = leftBucket if isLeft else rightBucket
        mustKeep = item.isSelected or item.isHovered or item.featureType == "misc_recomb"
        hasCapacity = len(sideList) < sideCap and len(leftBucket) + len(rightBucket) < totalCap
        denseLimit = leftSideCap if isLeft else rightSideCap
        canFitDense = denseLabels and len(sideList) < denseLimit
        if canFitDense or mustKeep or hasCapacity:
            sideList.append(item)
        else:
            cappedHidden += 1

    callouts = tuple(
        _relaxSideCallouts(
            leftBucket, "left", cx, cy, elbowRadius, leftLabelX,
            minY, maxY, labelPitch, labelHeight, zoomed, compact, columnPitch,
            outerLabelX=leftOuterLabelX, innerMaxWidth=leftInnerWidth, outerMaxWidth=leftOuterWidth,
        )
        + _relaxSideCallouts(
            rightBucket, "right", cx, cy, elbowRadius, rightLabelX,
            minY, maxY, labelPitch, labelHeight, zoomed, compact, columnPitch,
            outerLabelX=rightOuterLabelX, innerMaxWidth=rightInnerWidth, outerMaxWidth=rightOuterWidth,
        )
    )
    return callouts, frozenset(arcLabelIds), prefilteredHidden + cappedHidden
