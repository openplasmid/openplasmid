"""Shared geometry for grouped sequence rows, layered tracks and coordinate overviews."""

from bisect import bisect_right
from collections.abc import Iterable
from dataclasses import dataclass, replace
from heapq import heappop, heappush
from math import ceil, isfinite
from operator import itemgetter

from openplasmid.domain.cds_annotations import CDS_ENDS, PARTIAL_ENDS
from openplasmid.domain.features import SequenceFeature
from openplasmid.domain.sequence import MoleculeType
from openplasmid.operations.conversion import CdsTranslation, CodonPlacement, FrameTranslation
from openplasmid.operations.restriction import RecognitionSite, RestrictionCut
from openplasmid.rendering.chromatograms import ProjectedChromatogram
from openplasmid.rendering.colors import (
    annotationColor,
    featureColor,
)


def packLanes(
    intervals: Iterable[tuple[float, float]],
    *,
    separation: float = 0.0,
    maxLanes: int | None = None,
) -> tuple[list[int | None], int]:
    """Assign greedy first-fit lanes to ordered [start, end] intervals."""
    active: list[tuple[float, int]] = []
    freeLanes: list[int] = []
    laneCount = 0
    assigned: list[int | None] = []
    appendAssigned = assigned.append
    pop = heappop
    push = heappush
    previousStart: float | None = None
    for start, end in intervals:
        if previousStart is not None and start < previousStart:
            raise ValueError("Intervals must be ordered by non-decreasing start.")
        previousStart = start
        while active and active[0][0] <= start:
            _, freedLane = pop(active)
            push(freeLanes, freedLane)
        if freeLanes:
            lane = pop(freeLanes)
        elif maxLanes is not None and laneCount >= maxLanes:
            appendAssigned(None)
            continue
        else:
            lane = laneCount
            laneCount += 1
        push(active, (end if separation == 0.0 else end + separation, lane))
        appendAssigned(lane)
    return assigned, laneCount


@dataclass(frozen=True, slots=True)
class LayerOptions:
    """View-only visibility settings for sequence and map layers."""

    showFeatures: bool = True
    showPrimers: bool = False
    showComplement: bool = True
    showTranslations: bool = True
    showBaseColors: bool = True
    showChromatogram: bool = True
    showQualityScores: bool = True


def hasIntact3PrimeTip(feature: SequenceFeature, partIndex: int) -> bool:
    """Return True only for the biological 3' terminal part when its 3' end is not truncated."""
    if partIndex != len(feature.parts) - 1:
        return False
    return (
        "3prime" not in feature.qualifierValues(CDS_ENDS)
        and "3prime" not in feature.qualifierValues(PARTIAL_ENDS)
    )


@dataclass(frozen=True, slots=True)
class RowFeatureSpan:
    """One exact feature segment clipped to a single sequence row and assigned a lane."""

    featureId: str
    label: str
    featureType: str
    partIndex: int
    partCount: int
    start: int
    end: int
    fullStart: int
    fullEnd: int
    strand: int | None
    lane: int
    color: str
    has3PrimeTip: bool = True

    @property
    def startsHere(self) -> bool:
        return self.start == self.fullStart

    @property
    def endsHere(self) -> bool:
        return self.end == self.fullEnd


@dataclass(frozen=True, slots=True)
class RowCdsTrack:
    """Annotated CDS or free-frame codons intersecting a single sequence row."""

    featureId: str | None
    label: str
    strand: int | None
    color: str
    codons: tuple[CodonPlacement, ...]
    translTable: int
    annotatedTable: int | None
    frame: int | None


@dataclass(frozen=True, slots=True)
class RowRestrictionSpan:
    """A recognition motif clipped to this row, with room for its enzyme label."""

    site: RecognitionSite
    start: int
    end: int
    lane: int


@dataclass(frozen=True, slots=True)
class RowRestrictionMark:
    """A predicted interbase cut on one of the two stored-coordinate strands."""

    boundary: int
    isTopStrand: bool
    enzymeNames: frozenset[str]


@dataclass(frozen=True, slots=True)
class SequenceRowPlan:
    """Vertical offsets and packed track items for one row."""

    rowIndex: int
    rowStart: int
    rowEnd: int
    rowHeight: int
    featureLaneCount: int
    featuresTop: int
    restrictionTop: int
    forwardY: int
    complementY: int | None
    translationTop: int
    features: tuple[RowFeatureSpan, ...]
    cdsTracks: tuple[RowCdsTrack, ...]
    restrictionSpans: tuple[RowRestrictionSpan, ...]
    restrictionMarks: tuple[RowRestrictionMark, ...]
    primerTopY: int = 0
    primerBottomY: int = 0
    primerTopLaneCount: int = 0
    primerBottomLaneCount: int = 0
    chromatogramTop: int = 0
    chromatograms: tuple[ProjectedChromatogram, ...] = ()
    showQualityScores: bool = False
    showChromatogram: bool = False

    def clippedTo(self, start: int, end: int) -> "SequenceRowPlan":
        """Clip tracks to an included slice while retaining the native row grid and lanes."""
        if not self.rowStart <= start < end <= self.rowEnd:
            raise ValueError("Sequence detail bounds must lie within the row.")
        if start == self.rowStart and end == self.rowEnd:
            return self
        features = tuple(
            replace(span, start=max(start, span.start), end=min(end, span.end))
            for span in self.features if span.start < end and span.end > start
        )
        restrictionSpans = tuple(
            replace(span, start=max(start, span.start), end=min(end, span.end))
            for span in self.restrictionSpans if span.start < end and span.end > start
        )
        chromatograms = tuple(
            track for track in self.chromatograms
            if track.intersects(start, end, includeDeletions=self.showChromatogram)
        )
        hiddenTraceHeight = sum(
            track.height(self.showQualityScores, showWaveform=self.showChromatogram)
            for track in self.chromatograms if track not in chromatograms
        )
        return replace(
            self, features=features, restrictionSpans=restrictionSpans,
            rowHeight=self.rowHeight - hiddenTraceHeight,
            restrictionMarks=tuple(
                mark for mark in self.restrictionMarks if start <= mark.boundary <= end
            ),
            chromatograms=chromatograms,
        )


@dataclass(frozen=True, slots=True)
class SequenceLayout:
    """Map interbase boundaries to grouped monospace cells, independent of Qt."""

    viewportWidth: float
    characterWidth: float
    gutter: int = 82
    strandHeight: int = 18

    def __post_init__(self) -> None:
        if (
            not isfinite(self.viewportWidth)
            or not isfinite(self.characterWidth)
            or not isfinite(self.gutter)
            or not isfinite(self.strandHeight)
            or self.viewportWidth <= 0
            or self.characterWidth <= 0
            or self.strandHeight <= 0
        ):
            raise ValueError("Layout dimensions must be finite and positive.")

    @property
    def basesPerRow(self) -> int:
        available = max(0, self.viewportWidth - self.gutter - 24)
        groups = max(1, min(20, int(available // (11 * self.characterWidth))))
        return groups * 10

    def baseX(self, column: int) -> float:
        """Return the left edge of a base, with a one-cell gap every ten bases."""
        return self.gutter + (column + column // 10) * self.characterWidth

    def boundaryAt(self, x: float, row: int, sequenceLength: int) -> int:
        """Snap a pointer to the nearest interbase boundary, including row ends."""
        row = max(0, row)
        remaining = max(0, min(self.basesPerRow, sequenceLength - row * self.basesPerRow))
        column = min(range(remaining + 1), key=lambda c: abs(self.baseX(c) - x))
        return min(sequenceLength, row * self.basesPerRow + column)

    def restrictionRight(self, rowStart: int, start: int, end: int, name: str) -> float:
        """Fit a clickable enzyme label against the row's right edge."""
        left = self.baseX(start - rowStart)
        motifRight = self.baseX(end - rowStart - 1) + self.characterWidth
        return max(motifRight, min(self.viewportWidth - 4.0, left + len(name) * 7 + 8))

    def rowCount(self, sequenceLength: int) -> int:
        return max(1, ceil(sequenceLength / self.basesPerRow))

    def rowsCovering(self, start: int, end: int) -> range:
        """Return the native row indexes intersecting a nonempty half-open interval."""
        if not 0 <= start < end:
            raise ValueError("Sequence detail needs a nonempty interval.")
        width = self.basesPerRow
        return range(start // width, (end - 1) // width + 1)

    def visibleInterval(self, firstRow: int, rowCount: int, sequenceLength: int) -> tuple[int, int]:
        """Return the half-open sequence interval covered by visible rows."""
        start = min(sequenceLength, max(0, firstRow) * self.basesPerRow)
        end = min(sequenceLength, start + max(0, rowCount) * self.basesPerRow)
        return start, end


class SequenceRowIndex:
    """Index variable-height layered rows with an O(1) fast path for plain rows."""

    _TOP_PAD = 17
    _BOTTOM_PAD = 6
    FEATURE_STEP = 16
    _LANE_GAP = 2
    TRANSLATION_STEP = 16
    RESTRICTION_STEP = 17
    PRIMER_STEP = 16
    _PRIMER_GAP = 2

    def __init__(
        self,
        sequenceLength: int,
        layout: SequenceLayout,
        moleculeType: MoleculeType | None,
        features: tuple[SequenceFeature, ...],
        cdsTranslations: tuple[CdsTranslation, ...],
        options: LayerOptions,
        *,
        frameTranslation: FrameTranslation | None = None,
        restrictionSites: tuple[RecognitionSite, ...] = (),
        restrictionCuts: tuple[RestrictionCut, ...] = (),
        restrictionRecipe: tuple[str, ...] = (),
        isCircular: bool = False,
        strandState: str = "double",
        primerTopLanes: dict[int, int] | None = None,
        primerBottomLanes: dict[int, int] | None = None,
        chromatograms: tuple[ProjectedChromatogram, ...] = (),
    ) -> None:
        self.sequenceLength = max(0, sequenceLength)
        self.layout = layout
        self.moleculeType = moleculeType
        self.options = options
        self.rowCount = layout.rowCount(max(1, self.sequenceLength))
        self.hasComplement = (
            options.showComplement and moleculeType in ("DNA", "RNA") and strandState != "single"
        )
        self.frameTranslation = frameTranslation if (
            options.showTranslations and frameTranslation is not None and frameTranslation.isValid
        ) else None
        self._baseRowHeight = (
            self._TOP_PAD
            + layout.strandHeight * (2 if self.hasComplement else 1)
            + (self.TRANSLATION_STEP if self.frameTranslation is not None else 0)
            + self._BOTTOM_PAD
        )

        self._rowFeatures: dict[int, tuple[RowFeatureSpan, ...]] = {}
        self._partRefs: list[tuple[SequenceFeature, int, int, int, int | None, str]] = []
        self._pendingRowFeatures: dict[
            int,
            tuple[list[tuple[int, int, int, int, int]], list[int | None]],
        ] = {}
        self._rowLaneCounts: dict[int, int] = {}
        self._rowCds: dict[int, tuple[RowCdsTrack, ...]] = {}
        self._rowRestrictionSpans: dict[int, tuple[RowRestrictionSpan, ...]] = {}
        self._rowRestrictionMarks: dict[int, tuple[RowRestrictionMark, ...]] = {}
        self._restrictionLaneCounts: dict[int, int] = {}
        self._primerTopLanes: dict[int, int] = dict(primerTopLanes) if primerTopLanes else {}
        self._primerBottomLanes: dict[int, int] = dict(primerBottomLanes) if primerBottomLanes else {}
        self._rowChromatograms: dict[int, list[ProjectedChromatogram]] = {}
        self._chromatogramHeights: dict[int, int] = {}

        if self.sequenceLength > 0:
            self._indexFeatures(features)
            if frameTranslation is None:
                self._indexTranslations(cdsTranslations)
            self._indexRestrictionSites(restrictionSites, restrictionCuts, restrictionRecipe, isCircular)
            if (options.showChromatogram or options.showQualityScores) and moleculeType == "DNA":
                for track in chromatograms:
                    height = track.height(options.showQualityScores, showWaveform=options.showChromatogram)
                    if not height:
                        continue
                    for row in track.rows(layout.basesPerRow, includeDeletions=options.showChromatogram):
                        if row < self.rowCount:
                            self._rowChromatograms.setdefault(row, []).append(track)
                            self._chromatogramHeights[row] = self._chromatogramHeights.get(row, 0) + height

        self.isUniform = not (
            self._rowLaneCounts or self._rowCds or self._rowRestrictionSpans
            or self._primerTopLanes or self._primerBottomLanes or self._rowChromatograms
        )
        self._rowTops: list[int] = []
        if self.isUniform:
            self.totalHeight = self.rowCount * self._baseRowHeight
        else:
            tops = [0]
            running = 0
            for row in range(self.rowCount):
                running += self.rowHeight(row)
                tops.append(running)
            self._rowTops = tops
            self.totalHeight = running

    @property
    def hasChromatograms(self) -> bool:
        return bool(self._rowChromatograms)

    @property
    def hasRestrictionSites(self) -> bool:
        return bool(self._rowRestrictionSpans)

    @property
    def hasRestrictionCuts(self) -> bool:
        return bool(self._rowRestrictionMarks)

    @property
    def hasCdsTranslations(self) -> bool:
        return bool(self._rowCds)

    def _indexFeatures(self, features: tuple[SequenceFeature, ...]) -> None:
        if not features or (not self.options.showFeatures and not self.options.showPrimers):
            return
        basesPerRow = self.layout.basesPerRow
        sequenceLength = self.sequenceLength
        ranked: list[tuple[tuple[int, int, int], SequenceFeature, str]] = []
        for featureIndex, feature in enumerate(features):
            isPrimer = feature.type == "primer_bind"
            if isPrimer and not self.options.showPrimers:
                continue
            if not isPrimer and not self.options.showFeatures:
                continue
            totalSpan = sum(
                part.end - part.start
                for part in feature.parts
                if part.isSelectable and part.start is not None and part.end is not None
            )
            priority = (1 if isPrimer else 0, -totalSpan, featureIndex)
            ranked.append((priority, feature, annotationColor(feature)))
        if not ranked:
            return
        ranked.sort(key=itemgetter(0))

        byRow: dict[int, list[tuple[int, int, int, int, int]]] = {}
        lastEntry: dict[int, tuple[int, int, int, int, int]] = {}
        unsortedRows: set[int] = set()
        partRefs = self._partRefs
        for rank, (_, feature, color) in enumerate(ranked):
            for partIndex, part in enumerate(feature.parts):
                if not part.isSelectable or part.start is None or part.end is None:
                    continue
                clippedStart = max(0, part.start)
                clippedEnd = min(sequenceLength, part.end)
                if clippedStart >= clippedEnd:
                    continue
                refIndex = len(partRefs)
                partRefs.append((feature, partIndex, part.start, part.end, part.strand, color))
                firstRow = clippedStart // basesPerRow
                lastRow = (clippedEnd - 1) // basesPerRow
                for row in range(firstRow, lastRow + 1):
                    rowStart = row * basesPerRow
                    segmentStart = clippedStart if row == firstRow else rowStart
                    segmentEnd = clippedEnd if row == lastRow else rowStart + basesPerRow
                    entry = (segmentStart, rank, -segmentEnd, segmentEnd, refIndex)
                    entries = byRow.get(row)
                    if entries is None:
                        byRow[row] = [entry]
                        lastEntry[row] = entry
                    else:
                        entries.append(entry)
                        if row not in unsortedRows:
                            if entry < lastEntry[row]:
                                unsortedRows.add(row)
                            else:
                                lastEntry[row] = entry

        sortKey = itemgetter(0, 1, 2)
        for row, entries in byRow.items():
            # Sweep from left to right; imported order and length must not add false overlaps.
            if row in unsortedRows:
                entries.sort(key=sortKey)
            lanes, laneCount = packLanes([(entry[0], entry[3]) for entry in entries])
            self._pendingRowFeatures[row] = (entries, lanes)
            self._rowLaneCounts[row] = laneCount

    def _featuresForRow(self, row: int) -> tuple[RowFeatureSpan, ...]:
        cached = self._rowFeatures.get(row)
        if cached is not None:
            return cached
        pending = self._pendingRowFeatures.pop(row, None)
        if pending is None:
            return ()
        entries, lanes = pending
        partRefs = self._partRefs
        spans = []
        for (segmentStart, _, _, segmentEnd, refIndex), lane in zip(entries, lanes, strict=True):
            if lane is None:
                continue
            feature, partIndex, fullStart, fullEnd, partStrand, color = partRefs[refIndex]
            spans.append(RowFeatureSpan(
                featureId=feature.featureId,
                label=feature.displayLabel,
                featureType=feature.type,
                partIndex=partIndex,
                partCount=len(feature.parts),
                start=segmentStart,
                end=segmentEnd,
                fullStart=fullStart,
                fullEnd=fullEnd,
                strand=partStrand if partStrand is not None else feature.strand,
                lane=lane,
                color=color,
                has3PrimeTip=hasIntact3PrimeTip(feature, partIndex),
            ))
        result = tuple(spans)
        self._rowFeatures[row] = result
        return result

    def _indexTranslations(self, translations: tuple[CdsTranslation, ...]) -> None:
        if not self.options.showTranslations:
            return
        basesPerRow = self.layout.basesPerRow
        byRow: dict[int, list[RowCdsTrack]] = {}
        for translation in translations:
            codonsByRow: dict[int, list[CodonPlacement]] = {}
            for codon in translation.codons:
                codonsByRow.setdefault(codon.centerPosition // basesPerRow, []).append(codon)
            for row, codons in codonsByRow.items():
                track = RowCdsTrack(
                    featureId=translation.featureId,
                    label=translation.label,
                    strand=translation.strand,
                    color=featureColor("CDS"),
                    codons=tuple(codons),
                    translTable=translation.translTable,
                    annotatedTable=translation.annotatedTable,
                    frame=None,
                )
                byRow.setdefault(row, []).append(track)
        self._rowCds = {row: tuple(tracks) for row, tracks in byRow.items()}

    def _translationTracks(self, row: int, start: int, end: int) -> tuple[RowCdsTrack, ...]:
        frame = self.frameTranslation
        if frame is None:
            return self._rowCds.get(row, ())
        codons = frame.codonsInRange(max(0, start), min(self.sequenceLength, end))
        if not codons:
            return ()
        return (RowCdsTrack(
            featureId=None,
            label=f"Frame {frame.frame:+d}",
            strand=frame.strand,
            color=featureColor("CDS"),
            codons=codons,
            translTable=frame.translTable,
            annotatedTable=None,
            frame=frame.frame,
        ),)

    def _indexRestrictionSites(
        self, sites: tuple[RecognitionSite, ...], cuts: tuple[RestrictionCut, ...],
        recipe: tuple[str, ...], isCircular: bool,
    ) -> None:
        width = self.layout.basesPerRow
        # Full-catalogue views can have several recognition labels per base. Keep
        # representative labels in that case and preserve every actual cut mark.
        dense = len(sites) > max(self.sequenceLength, 4 * width)
        recipeNames = frozenset(recipe)
        byRow: dict[int, list[tuple[int, int, RecognitionSite]]] = {}
        byBucket: dict[tuple[int, int], tuple[int, int, RecognitionSite]] = {}
        for site in sites:
            isRecipeSite = site.enzymeName in recipeNames
            for start, end in site.sourceParts:
                for row in range(start // width, (end - 1) // width + 1):
                    rowStart = row * width
                    left = max(start, rowStart)
                    piece = (left, min(end, rowStart + width), site)
                    if dense and not isRecipeSite:
                        bucket = (row, (left - rowStart) // 4)
                        if bucket not in byBucket:
                            byBucket[bucket] = piece
                    else:
                        byRow.setdefault(row, []).append(piece)
        if dense:
            for (row, _column), piece in byBucket.items():
                byRow.setdefault(row, []).append(piece)
        for row, pieces in byRow.items():
            rowStart = row * width
            ordered = sorted(pieces, key=lambda piece: (piece[0], piece[1]))
            lanes, laneCount = packLanes(
                (
                    (
                        self.layout.baseX(start - rowStart),
                        self.layout.restrictionRight(rowStart, start, end, site.enzymeName),
                    )
                    for start, end, site in ordered
                ),
                separation=3.0,
            )
            self._rowRestrictionSpans[row] = tuple(
                RowRestrictionSpan(site, start, end, lane)
                for (start, end, site), lane in zip(ordered, lanes, strict=True)
                if lane is not None
            )
            self._restrictionLaneCounts[row] = laneCount

        displayed = frozenset(sites)
        marksByRow: dict[int, list[RowRestrictionMark]] = {}
        for cut in cuts:
            names = frozenset(site.enzymeName for site in cut.sites if site in displayed)
            if not names:
                continue
            strands = ((cut.topBoundary, True), (cut.bottomBoundary, False)) if self.hasComplement else (
                (cut.topBoundary, True),
            )
            for boundary, isTopStrand in strands:
                positions = (0, self.sequenceLength) if isCircular and boundary == 0 else (boundary,)
                for position in positions:
                    mark = RowRestrictionMark(position, isTopStrand, names)
                    first = max(0, (position - 1) // width)
                    last = min(self.rowCount - 1, position // width)
                    for row in range(first, last + 1):
                        marksByRow.setdefault(row, []).append(mark)
        self._rowRestrictionMarks = {row: tuple(marks) for row, marks in marksByRow.items()}

    def rowHeight(self, row: int) -> int:
        if self.isUniform:
            return self._baseRowHeight
        lanes = self._rowLaneCounts.get(row, 0)
        cdsCount = len(self._rowCds.get(row, ()))
        lanesH = (lanes * self.FEATURE_STEP + self._LANE_GAP) if lanes else 0
        cdsH = cdsCount * self.TRANSLATION_STEP
        restrictionH = self._restrictionLaneCounts.get(row, 0) * self.RESTRICTION_STEP
        topPrimers = self._primerTopLanes.get(row, 0)
        bottomPrimers = self._primerBottomLanes.get(row, 0)
        primerTopH = (topPrimers * self.PRIMER_STEP + self._PRIMER_GAP) if topPrimers else 0
        primerBottomH = (bottomPrimers * self.PRIMER_STEP + self._PRIMER_GAP) if bottomPrimers else 0
        return (
            self._baseRowHeight + lanesH + cdsH + restrictionH + primerTopH + primerBottomH
            + self._chromatogramHeights.get(row, 0)
        )

    def rowTop(self, row: int) -> int:
        clamped = max(0, min(self.rowCount, row))
        if self.isUniform:
            return clamped * self._baseRowHeight
        return self._rowTops[clamped]

    def rowAtY(self, y: float) -> int:
        if y <= 0:
            return 0
        if self.isUniform:
            return min(self.rowCount - 1, int(y // self._baseRowHeight))
        index = bisect_right(self._rowTops, y) - 1
        return max(0, min(self.rowCount - 1, index))

    def rowPlan(self, row: int) -> SequenceRowPlan:
        basesPerRow = self.layout.basesPerRow
        rowStart = min(self.sequenceLength, max(0, row) * basesPerRow)
        rowEnd = min(self.sequenceLength, rowStart + basesPerRow)
        lanes = self._rowLaneCounts.get(row, 0)
        lanesH = (lanes * self.FEATURE_STEP + self._LANE_GAP) if lanes else 0
        restrictionTop = self._TOP_PAD + lanesH
        primerTopY = restrictionTop + self._restrictionLaneCounts.get(row, 0) * self.RESTRICTION_STEP
        topPrimers = self._primerTopLanes.get(row, 0)
        bottomPrimers = self._primerBottomLanes.get(row, 0)
        primerTopH = (topPrimers * self.PRIMER_STEP + self._PRIMER_GAP) if topPrimers else 0
        primerBottomH = (bottomPrimers * self.PRIMER_STEP + self._PRIMER_GAP) if bottomPrimers else 0
        forwardY = primerTopY + primerTopH
        complementY = (forwardY + self.layout.strandHeight) if self.hasComplement else None
        primerBottomY = forwardY + self.layout.strandHeight * (2 if self.hasComplement else 1)
        translationTop = primerBottomY + primerBottomH
        translationCount = 1 if self.frameTranslation is not None else len(self._rowCds.get(row, ()))
        return SequenceRowPlan(
            rowIndex=row,
            rowStart=rowStart,
            rowEnd=rowEnd,
            rowHeight=self.rowHeight(row),
            featureLaneCount=lanes,
            featuresTop=self._TOP_PAD,
            restrictionTop=restrictionTop,
            forwardY=forwardY,
            complementY=complementY,
            translationTop=translationTop,
            features=self._featuresForRow(row),
            cdsTracks=self._translationTracks(row, rowStart, rowEnd),
            restrictionSpans=self._rowRestrictionSpans.get(row, ()),
            restrictionMarks=self._rowRestrictionMarks.get(row, ()),
            primerTopY=primerTopY,
            primerBottomY=primerBottomY,
            primerTopLaneCount=topPrimers,
            primerBottomLaneCount=bottomPrimers,
            chromatogramTop=translationTop + translationCount * self.TRANSLATION_STEP,
            chromatograms=tuple(self._rowChromatograms.get(row, ())),
            showQualityScores=self.options.showQualityScores,
            showChromatogram=self.options.showChromatogram,
        )


@dataclass(frozen=True, slots=True)
class OverviewLayout:
    """Map the stored sequence to a linear coordinate axis regardless of topology."""

    sequenceLength: int
    left: float
    width: float

    def __post_init__(self) -> None:
        if (
            self.sequenceLength <= 0
            or not isfinite(self.left)
            or not isfinite(self.width)
            or self.width <= 0
        ):
            raise ValueError("Overview length and width must be finite and positive.")

    def positionX(self, boundary: int) -> float:
        return self.left + self.width * max(0, min(self.sequenceLength, boundary)) / self.sequenceLength

    def boundaryAt(self, x: float) -> int:
        fraction = max(0.0, min(1.0, (x - self.left) / self.width))
        return min(self.sequenceLength, int(fraction * self.sequenceLength + 0.5))


@dataclass(frozen=True, slots=True)
class LinearFeatureSpan:
    """One visible feature part on a linear axis, packed in screen-coordinate order."""

    feature: SequenceFeature
    partIndex: int
    xStart: float
    xEnd: float
    strand: int | None
    lane: int


def buildLinearFeatureSpans(
    geometry: OverviewLayout,
    features: tuple[SequenceFeature, ...],
    options: LayerOptions,
    *, maxLanes: int | None = None, selectedId: str | None = None,
) -> tuple[LinearFeatureSpan, ...]:
    """Pack visible feature parts by coordinate, independent of annotation order.

    The one-lane overview uses exact projected endpoints so neighboring annotations
    can share a boundary. Expanded maps enlarge short hit targets to five pixels
    and separate their lanes by three pixels.
    """
    parts = []
    axisEnd = geometry.left + geometry.width
    minimumWidth = 0.0 if maxLanes == 1 else min(5.0, geometry.width)
    separation = 0.0 if maxLanes == 1 else 3.0
    for featureIndex, feature in enumerate(features):
        isPrimer = feature.type == "primer_bind"
        if not (options.showPrimers if isPrimer else options.showFeatures):
            continue
        for partIndex, part in enumerate(feature.parts):
            if not part.isSelectable or part.start is None or part.end is None:
                continue
            xStart = geometry.positionX(part.start)
            xEnd = min(axisEnd, max(xStart + minimumWidth, geometry.positionX(part.end)))
            xStart = max(geometry.left, min(xStart, xEnd - minimumWidth))
            strand = part.strand if part.strand is not None else feature.strand
            parts.append((xStart, xEnd, featureIndex, partIndex, strand))
    parts.sort(key=lambda item: (item[0], -item[1], item[2], item[3]))
    if maxLanes == 1 and selectedId is not None:
        reserved = [(x0, x1) for x0, x1, index, _, _ in parts if features[index].featureId == selectedId]
        visible = []
        reservedIndex = 0
        for part in parts:
            xStart, xEnd, featureIndex, _, _ = part
            # All parts are ordered by start, so expired reservations stay expired.
            while reservedIndex < len(reserved) and reserved[reservedIndex][1] <= xStart:
                reservedIndex += 1
            if (features[featureIndex].featureId == selectedId or reservedIndex == len(reserved)
                    or xEnd <= reserved[reservedIndex][0]):
                visible.append(part)
        parts = visible
    lanes, _ = packLanes(
        ((xStart, xEnd) for xStart, xEnd, _, _, _ in parts),
        separation=separation,
        maxLanes=maxLanes,
    )
    return tuple(
        LinearFeatureSpan(features[featureIndex], partIndex, xStart, xEnd, strand, lane)
        for (xStart, xEnd, featureIndex, partIndex, strand), lane in zip(parts, lanes, strict=True)
        if lane is not None
    )
