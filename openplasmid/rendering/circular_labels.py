"""Label clustering, inline arc selection, and callout collision relaxation for circular maps."""

from collections import defaultdict
from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace
from math import cos, sin, sqrt
import re
from typing import Protocol

from openplasmid.domain.map_features import LANDMARK_TYPES


TYPE_PRIORITY = {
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

_SHORT_LABEL_TYPES = LANDMARK_TYPES | {"enhancer", "regulatory", "polyA_signal"}
_NUMBERED_SERIES_RE = re.compile(r"^([A-Za-z][A-Za-z0-9]{1,}?)[_-]?(\d+)$")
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
    mapType: str = ""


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


def _collapseCandidateGroup(
    items: list[LabelCandidate],
    stem: str,
    typePriority: int,
) -> LabelCandidate:
    """Collapse a cluster of repeated candidates into a single representative label."""
    itemsSorted = sorted(items, key=lambda x: x.theta)
    chosen = itemsSorted[len(itemsSorted) // 2]
    text = f"{_truncateLabel(stem, 18)} (×{len(items)})"
    return replace(
        chosen,
        text=text,
        width=max(32.0, len(text) * 6.4 + 8.0),
        priority=(
            0,
            typePriority,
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
    """Group repeated motifs and prioritize landmark annotations at overview zoom."""
    if denseLabels or zoom >= 1.8:
        return rawCandidates, 0

    # Shared names across feature types do not establish a repeated biological motif.
    exactGroups: dict[tuple[str, str], list[LabelCandidate]] = defaultdict(list)
    seriesGroups: dict[tuple[str, str], list[LabelCandidate]] = defaultdict(list)
    for item in rawCandidates:
        if item.isSelected or item.isHovered or item.isPrimer:
            continue
        exactGroups[(item.featureType, item.rawLabel.casefold().strip())].append(item)
        match = _NUMBERED_SERIES_RE.match(item.rawLabel.strip())
        if match:
            seriesGroups[(item.mapType or item.featureType, match.group(1).casefold())].append(item)

    groupedIds: set[str] = set()
    kept: list[LabelCandidate] = [
        item for item in rawCandidates if item.isSelected or item.isHovered
    ]
    collapsedHidden = 0

    # Collapse exact repeat clusters (>= 3 occurrences) into one representative callout.
    for items in exactGroups.values():
        if len(items) < 3:
            continue
        chosen = sorted(items, key=lambda x: x.theta)[len(items) // 2]
        kept.append(_collapseCandidateGroup(
            items, chosen.rawLabel, max(item.priority[1] for item in items),
        ))
        groupedIds.update(x.featureId for x in items)
        collapsedHidden += len(items) - 1

    # Collapse numbered repeat arrays (>= 4 occurrences, not already exact-grouped).
    for (mappedType, _seriesStem), items in seriesGroups.items():
        remaining = [x for x in items if x.featureId not in groupedIds]
        if len(remaining) < 4:
            continue
        chosen = sorted(remaining, key=lambda x: x.theta)[len(remaining) // 2]
        seriesMatch = _NUMBERED_SERIES_RE.match(chosen.rawLabel.strip())
        stemDisplay = seriesMatch.group(1) if seriesMatch is not None else chosen.rawLabel.strip()
        kept.append(_collapseCandidateGroup(
            remaining, stemDisplay, TYPE_PRIORITY.get(mappedType, 1),
        ))
        groupedIds.update(x.featureId for x in remaining)
        collapsedHidden += len(remaining) - 1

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
) -> list[CircularLabelCallout]:
    if not candidates:
        return []

    def idealY(item: LabelCandidate) -> float:
        return item.anchorY if zoomed else cy + elbowRadius * sin(item.theta)

    ordered = sorted(candidates, key=idealY)
    targets = [idealY(item) for item in ordered]
    if columnPitch is not None:
        spacing = min(columnPitch, (maxY - minY) / max(1, len(ordered) - 1))
        # A lone label follows its feature. A crowded column uses the available height.
        count = len(ordered)
        center = cy + (sum(targets) / count - cy) / count
        targets = [center + (index - (count - 1) / 2) * spacing for index in range(count)]
    ys = relaxVerticalPositions(targets, minY, maxY, pitch)
    result: list[CircularLabelCallout] = []
    for item, y in zip(ordered, ys):
        if zoomed:
            elbowX = (item.anchorX + labelX) * 0.5
            elbowY = (item.anchorY + y) * 0.5
        else:
            elbowX = cx + elbowRadius * cos(item.theta)
            elbowY = cy + elbowRadius * sin(item.theta)
        textX = labelX
        if compact or (not zoomed and len(ordered) < 5):
            # Sparse labels follow the rim. Crowded sides share a common text edge.
            dy = max(0.0, abs(y - cy) - labelHeight / 2)
            halfChord = sqrt(max(0.0, elbowRadius ** 2 - dy ** 2))
            offset = max(halfChord, abs(elbowX - cx)) + (4 if compact else 14)
            textX = min(cx + offset, labelX) if side == "right" else max(cx - offset, labelX)
        result.append(
            CircularLabelCallout(
                featureId=item.featureId,
                text=item.text,
                color=item.color,
                side=side,
                anchorX=item.anchorX,
                anchorY=item.anchorY,
                elbowX=elbowX,
                elbowY=elbowY,
                labelX=textX,
                labelY=y,
                width=item.width,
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
    capacityPerSide = int((maxY - minY) // labelPitch) + 1
    zoomed = zoom > 1.05
    totalCap = (
        min(len(candidates), capacityPerSide * 2)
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
        mustKeep = item.isSelected or item.isHovered
        hasCapacity = len(sideList) < sideCap and len(leftBucket) + len(rightBucket) < totalCap
        canFitDense = denseLabels and len(sideList) < capacityPerSide
        if canFitDense or mustKeep or hasCapacity:
            sideList.append(item)
        else:
            cappedHidden += 1

    trackRadius = max((arc.rOuter for arc in arcs), default=backboneRadius)
    elbowRadius = max(trackRadius, backboneRadius) + (3.0 if compact else 10.0)
    if zoomed:
        leftLabelX = min(132.0, width * 0.28)
        rightLabelX = max(width - 132.0, width * 0.72)
    else:
        stub = 3.0 if compact else 26.0
        leftLabelX = max(8.0, cx - elbowRadius - stub)
        rightLabelX = min(width - 8.0, cx + elbowRadius + stub)

    callouts = tuple(
        _relaxSideCallouts(
            leftBucket, "left", cx, cy, elbowRadius, leftLabelX,
            minY, maxY, labelPitch, labelHeight, zoomed, compact, columnPitch,
        )
        + _relaxSideCallouts(
            rightBucket, "right", cx, cy, elbowRadius, rightLabelX,
            minY, maxY, labelPitch, labelHeight, zoomed, compact, columnPitch,
        )
    )
    return callouts, frozenset(arcLabelIds), prefilteredHidden + cappedHidden
