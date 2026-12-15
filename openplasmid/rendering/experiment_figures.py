"""Print-sized vector figures for pinned experiment results and provenance."""

from collections import Counter, defaultdict
from collections.abc import Iterable
from dataclasses import dataclass, replace
from math import cos, sin, tau
import re

from openplasmid.domain.coordinates import SelectionSegment, SequenceSelection
from openplasmid.domain.geometry import FragmentSpan
from openplasmid.domain.map_features import LANDMARK_TYPES, isWholeRecordSource
from openplasmid.domain.primers import PrimerBinding
from openplasmid.domain.provenance import DeclaredParent, IllustrationAttribution
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.operations.assembly import AssemblyRun
from openplasmid.operations.gel import (
    GelMarker, GelProduct, GelSettings, GelState, digestLane, linearizedPreviewLane, pcrLane, untreatedLane,
)
from openplasmid.operations.gibson import GibsonDesignResult
from openplasmid.operations.gibson_reference import recordedGibsonJunctions, referenceFeatureLocation
from openplasmid.operations.golden_gate import GoldenGateDesignResult
from openplasmid.operations.history import (
    HistoryNode, RecordedHistory, formatAssemblyRoleLabel, formatFragmentEndText, isLinearAssemblyNode, sequenceUnit,
)
from openplasmid.operations.pcr import PcrProduct, PcrRun
from openplasmid.operations.restriction import RestrictionDigest
from openplasmid.rendering import colors
from openplasmid.rendering.gels import (
    GelBand, GelLayout, GelProductPlacement, buildGelLayout, gelLabelPositions,
)
from openplasmid.rendering.layout import LayerOptions, OverviewLayout, buildLinearFeatureSpans
from openplasmid.rendering.maps import MapFigureSource, MapScene
from openplasmid.rendering.svg import (
    fitSvgLines, fitSvgText, svgArcPath, svgLine, svgPolygon, svgStart, svgText, textWidth, xmlText,
)


_WIDTH = 532
_INSET = 18
_TRACK_COLORS = (colors.ACCENT_INK, colors.PCR_FWD_BORDER, colors.PCR_REV_BORDER, "#6d28d9")
_MAP_OPTIONS = LayerOptions(showPrimers=True)
_PCR_MAP_OPTIONS = LayerOptions(showPrimers=False)


def _text(
    label: str, x: float, y: float, *, size: int = 10, fill: str = colors.INK,
    bold: bool = False, anchor: str = "start", width: float | None = None,
) -> str:
    label = " ".join(label.split())
    if width is not None:
        label = fitSvgText(label, width - 2, size, bold=bold, middle=True)
    return svgText(label, x, y, pixels=size, fill=fill, anchor=anchor, bold=bold)


def _rect(
    x: float, y: float, width: float, height: float, fill: str, *,
    stroke: str = "none", radius: float = 0,
) -> str:
    return (
        f'<rect x="{x:.2f}" y="{y:.2f}" width="{width:.2f}" height="{height:.2f}" '
        f'rx="{radius:g}" fill="{fill}" stroke="{stroke}"/>'
    )


def _finish(shapes: list[str]) -> str:
    return "\n".join((*shapes, "</svg>"))


def _mapSource(revision: SequenceRevision, *, displayName: str | None = None) -> MapFigureSource:
    return MapFigureSource(
        revision, displayName or revision.name, revision.topology == "circular",
        options=_MAP_OPTIONS, denseLabels=True, mapFeatureTypes=None, printLabels=True,
    )


def _mapScene(source: MapFigureSource, *, compact: bool = False) -> tuple[MapScene, int]:
    if source.isCircular:
        height = 176 if compact else 249
        return source.scene(_WIDTH, height, showTitle=False), height
    geometry = OverviewLayout(len(source.revision), 22, _WIDTH - 44)
    features = tuple(
        feature for feature in source.visibleFeatures
        if not isWholeRecordSource(feature, len(source.revision))
    )
    spans = buildLinearFeatureSpans(geometry, features, source.options)
    tracks = max((span.lane + 1 for span in spans), default=0)
    minimum = 164 if source.restrictionSites else 124
    # Bounded tracks keep native label dimensions even for revisions with hundreds of feature lanes.
    height = min(152 if compact else 220, minimum + 20 * tracks)
    return source.scene(_WIDTH, height, native=height < minimum + 20 * tracks), height


def _unlabeledFeatures(
    source: MapFigureSource, scene: MapScene, *, bottom: int,
) -> list[str]:
    if scene.circularLayout is not None:
        count = scene.circularLayout.hiddenLabelCount
        return [_text(f"{count:,} crowded labels", _WIDTH - _INSET, bottom - 10,
                      size=9, fill=colors.MUTED, anchor="end")] if count else []
    drawn = {hit[-1] for hit in scene.linearHits}
    visible = {
        feature.featureId for feature in source.visibleFeatures
        if (feature.type != "source" and (source.options.showPrimers or feature.type != "primer_bind")
            and any(part.isSelectable for part in feature.parts))
    }
    undisplayed = len(visible - drawn)
    if not undisplayed:
        return []
    return [_text(f"{undisplayed:,} additional annotations", _WIDTH - _INSET, bottom - 10,
                  size=9, fill=colors.MUTED, anchor="end")]


def _composeMap(
    scene: MapScene, height: int, name: str, *, before: Iterable[str] = (),
    after: Iterable[str] = (), top: int = 0, bottom: int = 0,
    template: Iterable[str] = (),
) -> str:
    """Keep each component in its native SVG point grid."""
    shapes = svgStart(_WIDTH, top + height + bottom, name)
    if top:
        shapes.extend(template)
        shapes.append(f'<g transform="translate(0 {top})">')
    # The map SVG already carries its own metadata, white backdrop and complete point grid.
    inner = scene.svg.split("</title>", 1)[1].rsplit("</svg>", 1)[0].strip().splitlines()
    insertAt = next((index for index, line in enumerate(inner) if 'class="map-backbone"' in line), 2)
    shapes.extend(inner[:insertAt + 1])
    shapes.extend(before)
    shapes.extend(inner[insertAt + 1:])
    shapes.extend(after)
    if top:
        shapes.append("</g>")
    return _finish(shapes)


def _circularMapHeading(source: MapFigureSource) -> tuple[int, tuple[str, ...]]:
    if not source.isCircular:
        return 0, ()
    revision = source.revision
    return 38, (
        _text(source.displayName, _INSET, 21, size=15, bold=True, width=_WIDTH - 2 * _INSET),
        _text(f"{revision.moleculeType} · {len(revision):,} {sequenceUnit(revision)} · Circular",
              _INSET, 37, size=10, fill=colors.MUTED),
    )


def constructMapSvg(revision: SequenceRevision, *, compact: bool = False) -> str:
    """Draw an annotated circular or linear map of the recorded construct."""
    source = _mapSource(revision)
    scene, height = _mapScene(source, compact=compact)
    top, heading = _circularMapHeading(source)
    return _composeMap(
        scene, height, revision.name, after=_unlabeledFeatures(source, scene, bottom=height),
        top=top, template=heading,
    )


def _spanStroke(
    scene: MapScene, start: int, end: int, color: str, *, width: float,
    linearY: float = 57, radialOffset: float = 0,
) -> str:
    if scene.circularLayout is not None:
        layout = scene.circularLayout
        path = svgArcPath(
            layout.cx, layout.cy, layout.backboneRadius + radialOffset,
            layout.angleForBoundary(start), tau * (end - start) / layout.sequenceLength,
        )
        return f'<path d="{path}" fill="none" stroke="{color}" stroke-width="{width:g}"/>'
    geometry = scene.linearGeometry
    assert geometry is not None
    return svgLine(geometry.positionX(start), linearY, geometry.positionX(end), linearY, color, width)


@dataclass(frozen=True, slots=True)
class _MapKey:
    tag: str
    label: str
    kind: str
    color: str
    boundary: float
    spans: tuple[SelectionSegment, ...] = ()


def _spanKey(
    tag: str, label: str, kind: str, color: str, spans: tuple[SelectionSegment, ...],
) -> _MapKey:
    start, end = max(spans, key=lambda span: span[1] - span[0])
    return _MapKey(tag, label, kind, color, (start + end) / 2, spans)


def _mapKeyTracks(scene: MapScene, entries: Iterable[_MapKey]) -> list[str]:
    shapes = []
    for entry in entries:
        if entry.spans:
            shapes.append(f'<g class="experiment-{entry.kind}-track"><title>{xmlText(entry.label)}</title>')
            for start, end in entry.spans:
                shapes.append(_spanStroke(scene, start, end, entry.color, width=3.6))
            shapes.append("</g>")
    return shapes


def _keyBox(x: float, y: float, width: float) -> tuple[float, float, float, float]:
    return x - width / 2, y - 6, x + width / 2, y + 6


def _keyBoxesOverlap(
    first: tuple[float, float, float, float], second: tuple[float, float, float, float],
) -> bool:
    return first[0] < second[2] and first[2] > second[0] and first[1] < second[3] and first[3] > second[1]


def _locationTags(scene: MapScene, entries: tuple[_MapKey, ...], y: int) -> tuple[list[str], int]:
    """Tag selected recorded positions and keep the boxes clear of labels and each other."""
    circular = scene.circularLayout
    shapes = []
    occupied: list[tuple[float, float, float, float]] = []
    if circular is not None:
        occupied.extend(
            _keyBox(tick.labelX, tick.labelY, textWidth(tick.label, 10, False) + 4)
            for tick in circular.ticks if tick.showLabel
        )
        for label in circular.callouts:
            left = label.labelX - label.width if label.side == "left" else label.labelX
            occupied.append((left - 3, label.labelY - 8, left + label.width + 3, label.labelY + 9))
    else:
        geometry = scene.linearGeometry
        assert geometry is not None
        shapes.append(svgLine(geometry.left, y + 6, geometry.left + geometry.width, y + 6, colors.LINE, 1.2))
    for entry in entries:
        width = textWidth(entry.tag, 8, True) + 7
        if circular is not None:
            angle = circular.angleForBoundary(entry.boundary)
            radialX, radialY = cos(angle), sin(angle)
            radius = circular.backboneRadius
            x = circular.cx + radius * radialX
            markY = circular.cy + radius * radialY
            candidates = (
                (x + radialX * offset - radialY * slide, markY + radialY * offset + radialX * slide)
                for offset, slide in ((-16, 0), (-21, 13), (-21, -13), (16, 0), (-33, 0))
            )
        else:
            x, markY = geometry.positionX(entry.boundary), y + 6
            candidates = (
                (min(_WIDTH - _INSET - width / 2, max(_INSET + width / 2, x + slide)), markY + row)
                for row, slide in ((10, 0), (24, 0), (10, 16), (10, -16), (24, 16), (24, -16))
            )
        for labelX, labelY in candidates:
            box = _keyBox(labelX, labelY, width)
            if box[0] < 12 or box[2] > _WIDTH - 12 or box[1] < 3:
                continue
            if any(_keyBoxesOverlap(box, existing) for existing in occupied):
                continue
            occupied.append(box)
            shapes.extend((
                svgLine(x, markY, labelX, labelY, entry.color, 0.7),
                _rect(box[0], box[1], width, 12, colors.CANVAS, stroke=entry.color, radius=3),
                _text(entry.tag, labelX, labelY + 3, size=8, fill=entry.color, bold=True, anchor="middle"),
            ))
            break
    used = 0 if circular is not None else 38
    return shapes, used


def _mapLegend(
    scene: MapScene, y: int, groups: tuple[tuple[_MapKey, ...], ...], *,
    details: tuple[str, ...] = (), limit: int = 12,
) -> tuple[list[str], int]:
    # Detailed report tables retain the full inventory when the in-figure key would become too tall.
    visibleGroups = tuple(
        group if len(group) <= limit else
        tuple(group[round(index * (len(group) - 1) / (limit - 1))] for index in range(limit))
        for group in groups
    )
    locationGroups = tuple(group if len(group) <= 7 else group[::2] for group in visibleGroups)
    entries = tuple(entry for group in locationGroups for entry in group)
    markers, used = _locationTags(scene, entries, y) if entries else ([], 0)
    y += used
    if not groups:
        return [], y
    available = _WIDTH - 2 * _INSET
    widths = (
        (190, available - 190)
        if len(groups) == 2 and groups[0] and groups[0][0].kind == "cut"
        else (available / len(groups),) * len(groups)
    )
    x = _INSET
    for width, group in zip(widths, visibleGroups, strict=True):
        for index, entry in enumerate(group):
            baseline = y + (index + 1) * 13
            markers.extend((
                f'<g class="experiment-{entry.kind}-key"><title>{xmlText(entry.label)}</title>',
                _text(entry.tag, x, baseline, size=9, fill=entry.color, bold=True),
                _text(entry.label, x + 27, baseline, size=9, width=width - 33),
                "</g>",
            ))
        x += width
    rows = max(map(len, visibleGroups), default=0)
    y += 13 * rows
    if any(len(group) > limit for group in groups):
        details += ("Additional positions and sizes are listed in the report tables.",)
    for detail in details:
        y += 13
        markers.append(_text(detail, _INSET, y, size=9, fill=colors.MUTED, width=_WIDTH - 2 * _INSET))
    return markers, y + 7


def _missingCutMarks(scene: MapScene, run: RestrictionDigest) -> list[str]:
    """Keep every distinct recorded boundary visible when the viewport aggregates recognition sites."""
    shown = {(strand, int(boundary)) for strand, boundary in re.findall(
        r'class="restriction-(top|bottom)-cut" data-boundary="([0-9]+)"', scene.svg,
    )}
    shapes = []
    for cut in run.cuts:
        for boundary, strand, direction, color in (
            (cut.topBoundary, "top", 1, colors.GREEN), (cut.bottomBoundary, "bottom", -1, colors.RED),
        ):
            if (strand, boundary) in shown:
                continue
            shown.add((strand, boundary))
            circular = scene.circularLayout
            if circular is not None:
                angle = circular.angleForBoundary(boundary)
                radius = circular.backboneRadius
                x = circular.cx + (radius + direction) * cos(angle)
                y = circular.cy + (radius + direction) * sin(angle)
                xEnd = circular.cx + (radius + 7 * direction) * cos(angle)
                yEnd = circular.cy + (radius + 7 * direction) * sin(angle)
            else:
                geometry = scene.linearGeometry
                assert geometry is not None
                x = xEnd = geometry.positionX(boundary)
                y, yEnd = 57, 57 - 7 * direction
            shapes.extend((
                f'<g class="restriction-{strand}-cut" data-boundary="{boundary}">',
                svgLine(x, y, xEnd, yEnd, color, 1.6), "</g>",
            ))
    return shapes


def digestMapSvg(run: RestrictionDigest) -> str:
    """Overlay named recorded cuts and fragment spans on the annotated substrate."""
    source = replace(
        _mapSource(run.template), restrictionSites=run.sites, restrictionCuts=run.cuts,
        restrictionRecipe=tuple(enzyme.name for enzyme in run.enzymes),
    )
    scene, height = _mapScene(source, compact=len(run.cuts) > 4 or not source.visibleFeatures)
    cuts = []
    for index, cut in enumerate(run.cuts, 1):
        enzymes = " + ".join(dict.fromkeys(site.enzymeName for site in cut.sites))
        label = f"{enzymes} · {cut.topBoundary:,} / {cut.bottomBoundary:,}"
        cuts.append(_MapKey(f"C{index}", label, "cut", colors.INK, cut.topBoundary))
    fragments = tuple(
        _spanKey(
            f"F{index}", f"Fragment {index} · {fragment.forwardLength:,} bp · "
            f"{_intervalText((span.start, span.end) for span in fragment.sourceSpans)}", "fragment",
            _TRACK_COLORS[(index - 1) % len(_TRACK_COLORS)],
            tuple((span.start, span.end) for span in fragment.sourceSpans),
        )
        for index, fragment in enumerate(run.fragments, 1)
    )
    details = (
        ("Cut boundaries are top / bottom. Fragment spans use inclusive source coordinates.",)
        if cuts else ("No active cuts · the recorded substrate remains uncut.",)
    )
    if not cuts and source.restrictionRecipe:
        details += ("Selected enzymes · " + " + ".join(source.restrictionRecipe),)
    groups = (tuple(cuts), fragments) if cuts else (fragments,)
    labels, end = _mapLegend(scene, height, groups, details=details)
    if source.isCircular and run.sites:
        for x, name, color in (
            (_INSET, "Recognition", colors.ACCENT), (111, "Top strand cut", colors.GREEN),
            (222, "Bottom strand cut", colors.RED),
        ):
            if run.cuts or name == "Recognition":
                labels.extend((
                    svgLine(x, height - 6, x + 10, height - 6, color, 1.6),
                    _text(name, x + 14, height - 3, fill=colors.MUTED, size=9),
                ))
    top, heading = _circularMapHeading(source)
    return _composeMap(
        scene, height, "Restriction digest map", before=_mapKeyTracks(scene, fragments),
        after=(*_unlabeledFeatures(source, scene, bottom=height), *_missingCutMarks(scene, run), *labels),
        top=top, template=heading, bottom=end - height,
    )


def _contributionMap(revision: SequenceRevision, parts: tuple[_MapKey, ...], *, compact: bool) -> str:
    source = _mapSource(revision)
    scene, height = _mapScene(source, compact=compact)
    top, heading = _circularMapHeading(source)
    groups = tuple(parts[column::2] for column in range(2)) if len(parts) > 3 else (parts,)
    labels, end = _mapLegend(scene, height, groups, limit=8 if compact else 10)
    return _composeMap(
        scene, height, revision.name, before=_mapKeyTracks(scene, parts),
        after=(*_unlabeledFeatures(source, scene, bottom=height), *labels),
        top=top, template=heading, bottom=end - height,
    )


def gibsonSchematicSvg(revision: SequenceRevision) -> str:
    """Show the assembled sequence with junction markers from its stored annotations."""
    junctions = recordedGibsonJunctions(revision)
    if not junctions:
        return constructMapSvg(revision, compact=True)

    displayed = junctions[:8]
    source = _mapSource(revision)
    if len(junctions) > len(displayed):
        source = replace(source, mapFeatureTypes=LANDMARK_TYPES)
    scene, height = _mapScene(source, compact=len(junctions) > 4)
    tracks = []
    taggedTracks = []
    for index, feature in enumerate(junctions, 1):
        spans = tuple(
            (part.start, part.end) for part in feature.parts
            if part.isSelectable and part.start is not None and part.end is not None
        )
        if spans:
            track = _spanKey(
                f"M{index}", feature.displayLabel, "junction", _TRACK_COLORS[(index - 1) % len(_TRACK_COLORS)],
                spans,
            )
            tracks.append(track)
            if index <= len(displayed):
                taggedTracks.append(track)

    labels, tagHeight = _locationTags(scene, tuple(taggedTracks), height) if taggedTracks else ([], 0)
    top, heading = _circularMapHeading(source)
    columns = 1 if len(displayed) <= 4 else 2
    columnWidth = (_WIDTH - 2 * _INSET) / columns
    legendTop = height + tagHeight + 14
    labels.append(_text("Recorded junction annotations", _INSET, legendTop, size=10, bold=True))
    for index, feature in enumerate(displayed):
        row, column = divmod(index, columns)
        x = _INSET + columnWidth * column
        y = legendTop + (row + 1) * 25 - 8
        color = _TRACK_COLORS[index % len(_TRACK_COLORS)]
        labels.extend((
            f'<g class="experiment-junction-key"><title>{xmlText(feature.displayLabel)}</title>',
            _text(f"M{index + 1}", x, y, size=9, fill=color, bold=True),
            _text(feature.displayLabel, x + 28, y, bold=True, width=columnWidth - 34),
            _text(referenceFeatureLocation(feature, revision=revision), x + 28, y + 11,
                  size=9, fill=colors.MUTED, width=columnWidth - 34),
            "</g>",
        ))
    end = legendTop + ((len(displayed) + columns - 1) // columns) * 25 + 3
    if len(displayed) < len(junctions):
        labels.append(_text("Additional junction annotations are listed in the annotation table.",
                            _INSET, end + 14, size=9, fill=colors.MUTED))
        end += 22
    return _composeMap(
        scene, height, "Construct map and recorded junctions", top=top, template=heading, bottom=end - height,
        after=(*_unlabeledFeatures(source, scene, bottom=height), *_mapKeyTracks(scene, tracks), *labels),
    )


def assemblyMapSvg(run: AssemblyRun) -> str:
    """Show the sequence's recorded features and the mapped spans of its input parts."""
    if run.product is None:
        raise ValueError("An assembly map requires a recorded product.")
    positions: dict[str, list[SelectionSegment]] = defaultdict(list)
    for mapping in run.segmentMappings:
        positions[mapping.occurrenceId].append(mapping.productSpan)
    parts = []
    for index, item in enumerate(run.plan.occurrences):
        spans = tuple(positions[item.occurrenceId])
        if spans:
            role = formatAssemblyRoleLabel(
                item.role, index, isLinear=run.plan.targetTopology == "linear",
                insertCount=len(run.plan.inserts),
            )
            parts.append(_spanKey(
                f"P{index + 1}", f"{role} · {item.inputRevision.name}", "part",
                _TRACK_COLORS[index % len(_TRACK_COLORS)], spans,
            ))
    return _contributionMap(run.product, tuple(parts), compact=not run.product.features)


def gibsonDesignMapSvg(result: GibsonDesignResult) -> str:
    """Show the assembled Gibson / HiFi construct with part contributions and overlap seams."""
    if result.product is None:
        raise ValueError("A Gibson construct map requires a completed assembly product.")
    spansByPart: dict[str, list[tuple[int, int]]] = {}
    for partId, start, end in result.productPartSpans:
        if end > start:
            spansByPart.setdefault(partId, []).append((start, end))
    parts = []
    insertCount = max(0, len(result.preparedParts) - 1)
    for index, item in enumerate(result.preparedParts):
        spans = spansByPart.get(item.partId)
        if spans:
            role = formatAssemblyRoleLabel(
                item.role, index, isLinear=result.settings.targetTopology == "linear",
                insertCount=insertCount,
            )
            parts.append(_spanKey(
                f"P{index + 1}", f"{role} · {item.label}", "part",
                colors.PART_PROVENANCE_COLORS[index % len(colors.PART_PROVENANCE_COLORS)], tuple(spans),
            ))
    if not parts:
        return constructMapSvg(result.product, compact=True)
    return _contributionMap(result.product, tuple(parts), compact=not result.product.features)


def goldenGateDesignMapSvg(result: GoldenGateDesignResult) -> str:
    """Show the assembled Golden Gate construct with part contributions and scarless/fusion seams."""
    if result.productRevision is None:
        raise ValueError("A Golden Gate construct map requires an assembled product.")
    product = result.productRevision
    parts = []
    cursor = 0
    totalLen = len(product)
    insertCount = sum(1 for item in result.preparedParts if item.role == "insert")
    isLinear = product.topology == "linear"
    hasProductSpans = any(item.productSpans for item in result.preparedParts)
    if hasProductSpans:
        for index, item in enumerate(result.preparedParts):
            if not item.productSpans:
                continue
            role = formatAssemblyRoleLabel(
                item.role, index, isLinear=isLinear, insertCount=insertCount,
            )
            parts.append(_spanKey(
                f"P{index + 1}", f"{role} · {item.label}", "part",
                colors.PART_PROVENANCE_COLORS[index % len(colors.PART_PROVENANCE_COLORS)],
                item.productSpans,
            ))
    else:
        for index, item in enumerate(result.preparedParts):
            partLen = min(max(0, item.payloadLengthBp), max(0, totalLen - cursor))
            if partLen > 0:
                role = formatAssemblyRoleLabel(
                    item.role, index, isLinear=isLinear, insertCount=insertCount,
                )
                parts.append(_spanKey(
                    f"P{index + 1}", f"{role} · {item.label}", "part",
                    colors.PART_PROVENANCE_COLORS[index % len(colors.PART_PROVENANCE_COLORS)],
                    ((cursor, cursor + partLen),),
                ))
                cursor += max(0, item.payloadLengthBp - len(item.rightOverhang)) if len(result.preparedParts) > 1 else partLen
                if cursor >= totalLen:
                    break
    if not parts:
        return constructMapSvg(product, compact=True)
    return _contributionMap(product, tuple(parts), compact=not product.features)


def historySnapshotMapSvg(node: HistoryNode) -> str:
    """Add the recorded contributions available for the historical snapshot."""
    revision = node.revision
    if node.operation == "assembly":
        parts = []
        insertCount = sum(item.role == "insert" for item in node.inputs)
        for index, item in enumerate(node.inputs):
            if item.spans:
                role = formatAssemblyRoleLabel(
                    item.role, index, isLinear=isLinearAssemblyNode(node), insertCount=insertCount,
                )
                parts.append(_spanKey(
                    f"P{index + 1}", f"{role} · {item.sourceName}", "part",
                    _TRACK_COLORS[index % len(_TRACK_COLORS)], tuple(span.productSpan for span in item.spans),
                ))
        if parts:
            return _contributionMap(revision, tuple(parts), compact=True)
    elif node.operation == "digest":
        template = next((item for item in node.inputs if item.role == "template"), None)
        if template is not None and template.spans:
            enzymes = dict(node.settings).get("Enzymes", "")
            caption = f"From {template.sourceName} · {_intervalText(span.sourceSpan for span in template.spans)}"
            if enzymes:
                caption = f"Recipe {enzymes} · {caption}"
            track = _spanKey(
                "F", caption, "fragment", _TRACK_COLORS[0], tuple(span.productSpan for span in template.spans),
            )
            return _contributionMap(revision, (track,), compact=True)
    return constructMapSvg(revision, compact=True)


def _intervalText(spans: Iterable[SelectionSegment]) -> str:
    return " → ".join(f"{start + 1:,}–{end:,}" for start, end in spans)


def _arrowTip(
    x: float, y: float, dx: float, dy: float, color: str, *, length: float = 6, halfWidth: float = 3.2,
) -> str:
    return svgPolygon(
        (
            (x, y),
            (x - dx * length + dy * halfWidth, y - dy * length - dx * halfWidth),
            (x - dx * length - dy * halfWidth, y - dy * length + dx * halfWidth),
        ), color, color, 0.3,
    )


def _primerMark(scene: MapScene, binding: PrimerBinding, role: str, color: str) -> list[str]:
    strand = binding.strand
    start, end = binding.sourceSegments[-1]
    tip = end if strand == 1 else start
    label = f"{role} primer · {_intervalText(binding.sourceSegments)} · {'+' if strand == 1 else '−'} strand"
    shapes = [f'<g class="pcr-primer"><title>{xmlText(label)}</title>']
    for left, right in binding.sourceSegments:
        shapes.append(_spanStroke(scene, left, right, color, width=2.5, linearY=70, radialOffset=-4))
    if scene.circularLayout is not None:
        layout = scene.circularLayout
        angle = layout.angleForBoundary(tip)
        radius = layout.backboneRadius - 4
        x, y = layout.cx + radius * cos(angle), layout.cy + radius * sin(angle)
        shapes.append(_arrowTip(x, y, -strand * sin(angle), strand * cos(angle), color))
    else:
        geometry = scene.linearGeometry
        assert geometry is not None
        shapes.append(_arrowTip(geometry.positionX(tip), 70, strand, 0, color))
    shapes.append("</g>")
    return shapes


def pcrTemplateSvg(run: PcrRun, *, product: PcrProduct | None = None) -> str:
    """Show the binding orientation and recorded amplified interval on the whole template."""
    revision = run.template
    product = product if product is not None else next(iter(run.products), None)
    selection = None
    if product is not None:
        spans = product.sourceSegments
        selection = SequenceSelection(
            revision.revisionId, spans[0][0], spans[-1][1], segments=spans, strand=product.orientation,
        )
    source = replace(_mapSource(revision), selection=selection, options=_PCR_MAP_OPTIONS)
    scene, height = _mapScene(source)
    forwardColor, reverseColor = colors.PCR_FWD_BORDER, colors.PCR_REV_BORDER
    if product is None:
        forward = (binding for binding in run.bindings if binding.primerRevisionId == run.forwardPrimer.revisionId)
        reverse = (binding for binding in run.bindings if binding.primerRevisionId == run.reversePrimer.revisionId)
    else:
        forward, reverse = (product.forwardBinding,), (product.reverseBinding,)
    shapes = []
    for bindings, role, color in ((forward, "Forward", forwardColor), (reverse, "Reverse", reverseColor)):
        for binding in bindings:
            shapes.extend(_primerMark(scene, binding, role, color))
    shapes.extend(_unlabeledFeatures(source, scene, bottom=height - 13 if product else height))
    shapes.extend((
        _text("F  Forward primer", _INSET, height + 11, fill=forwardColor, bold=True),
        _text("R  Reverse primer", 149, height + 11, fill=reverseColor, bold=True),
        _text("Amplified interval" if product else "No predicted amplified interval",
              282, height + 11, fill=colors.ACCENT_INK),
    ))
    bottom = 22
    if product is not None and 'class="selection-summary"' not in scene.svg:
        intervals = _intervalText(product.sourceSegments)
        if source.isCircular and len(product.sourceSegments) > 1:
            intervals += " (wraps origin)"
        shapes.append(_text(intervals, _INSET, height + 26, size=9, fill=colors.ACCENT_INK))
        bottom = 34
    top, heading = _circularMapHeading(source)
    return _composeMap(
        scene, height, "PCR whole-template map", after=shapes, top=top, template=heading, bottom=bottom,
    )


def _ampliconPrimer(
    shapes: list[str], binding: PrimerBinding, *, left: bool,
) -> None:
    side, direction, y, role, color = (
        (_INSET + 58, 1, 69, "F", colors.PCR_FWD_BORDER) if left
        else (_WIDTH - _INSET - 58, -1, 93, "R", colors.PCR_REV_BORDER)
    )
    arrowEnd = side + direction * 89
    shapes.extend((
        svgLine(side, y, arrowEnd, y, color, 2.1),
        _arrowTip(arrowEnd, y, direction, 0, color, length=8, halfWidth=3.7),
        _text(f"{role} · {len(binding.annealingSequence):,} nt anneals", side + direction * 99,
              y + 3.5, size=10, fill=color, anchor="start" if left else "end"),
    ))
    if binding.tailSequence:
        tailX, tailY = side - direction * 31, y - direction * 12
        shapes.append(svgLine(side, y, tailX, tailY, color, 1.7, stroke_dasharray="3 2"))
        shapes.append(_text(
            f"5′ tail · {len(binding.tailSequence):,} nt", tailX,
            tailY - 5 if left else tailY + 11, size=9, fill=color, anchor="start" if left else "end",
        ))


def ampliconSvg(run: PcrRun, product: PcrProduct) -> str:
    """Draw the recorded annealing/tail geometry and inherited product annotations."""
    name = product.revision.name
    source = _mapSource(product.revision, displayName="Product annotations")
    scene, height = _mapScene(source, compact=True)
    spans = product.sourceSegments
    coords = _intervalText(spans)
    if run.template.topology == "circular" and len(spans) > 1:
        coords += " (wraps origin)"
    geometry = product.revision.duplexGeometry
    if geometry is None:
        ends = "Terminal chemistry uncharacterized"
    else:
        left = formatFragmentEndText(geometry.leftEnd, includeChemistry=True)
        right = formatFragmentEndText(geometry.rightEnd, includeChemistry=True)
        ends = f"Left end  {left}     ·     Right end  {right}"
    shapes = [
        _text(f"{product.sizeBp:,} bp modeled amplicon", _INSET, 19, size=13, bold=True),
        _text(f"Template interval  {coords}", _INSET, 37, fill=colors.MUTED, width=_WIDTH - 2 * _INSET),
    ]
    for strand, y in ((1, 79), (-1, 84)):
        leftOffset = rightOffset = 0
        if geometry is not None:
            leftOffset = 9 if geometry.leftEnd and geometry.leftEnd.protrudingStrand == strand else 0
            rightOffset = 9 if geometry.rightEnd and geometry.rightEnd.protrudingStrand == strand else 0
        shapes.append(svgLine(_INSET + 58 - leftOffset, y, _WIDTH - _INSET - 58 + rightOffset, y,
                              colors.MAP_BACKBONE, 2.4))
    _ampliconPrimer(shapes, product.forwardBinding, left=True)
    _ampliconPrimer(shapes, product.reverseBinding, left=False)
    shapes.extend((
        _text(ends, _INSET, 135, size=10, width=_WIDTH - 2 * _INSET),
        svgLine(_INSET, 147, _WIDTH - _INSET, 147, colors.LINE),
    ))
    return _composeMap(
        scene, height, name, after=_unlabeledFeatures(source, scene, bottom=height), top=155,
        template=shapes,
    )


def assemblySchematicSvg(run: AssemblyRun) -> str:
    """Draw the recorded contributions, orientations and junctions in assembly order."""
    occurrences = run.plan.occurrences
    isLinear = run.plan.targetTopology == "linear"
    junctionByLeft = {item.leftOccurrenceId: item for item in run.junctions}
    segments: dict[str, list[SelectionSegment]] = defaultdict(list)
    for mapping in run.segmentMappings:
        segments[mapping.occurrenceId].append(mapping.productSpan)
    columns = min(3, len(occurrences))
    cardWidth = (_WIDTH - 2 * _INSET - (columns - 1) * 32) / columns
    displayed = occurrences[:15]
    rows = (len(displayed) + columns - 1) // columns
    height = 74 + rows * 81 + (15 if len(displayed) < len(occurrences) else 0)
    shapes = svgStart(_WIDTH, height, "Part contributions and recorded junctions")
    shapes.append(_text(
        "Linear assembly · fragment order" if isLinear else "Circular assembly · clockwise part order",
        _INSET, 23, size=12, bold=True,
    ))
    for index, item in enumerate(displayed):
        row, column = divmod(index, columns)
        x = _INSET + column * (cardWidth + 32)
        y = 38 + row * 81
        color = _TRACK_COLORS[index % len(_TRACK_COLORS)]
        role = formatAssemblyRoleLabel(item.role, index, isLinear=isLinear, insertCount=len(run.plan.inserts))
        orientation = "Flipped ←" if item.orientation == "reverse" else "Forward →"
        shapes.extend((
            _rect(x, y, cardWidth, 66, colors.INSPECTOR, stroke=colors.LINE, radius=4),
            _rect(x + 1, y + 1, 3, 64, color, radius=1),
            _text(role, x + 10, y + 15, size=10, bold=True, width=cardWidth - 19),
            _text(item.inputRevision.name, x + 10, y + 29, size=9, width=cardWidth - 19),
            _text(f"{len(item.inputRevision):,} bp · {orientation}", x + 10, y + 43,
                  size=9, fill=colors.MUTED, width=cardWidth - 19),
        ))
        positions = segments[item.occurrenceId]
        if positions:
            shapes.append(_text(
                f"Product {_intervalText(positions)}", x + 10, y + 56, size=9,
                fill=colors.MUTED, width=cardWidth - 19,
            ))
        junction = junctionByLeft.get(item.occurrenceId)
        nextCardOnRow = column + 1 < columns and index + 1 < len(displayed)
        if junction is not None and nextCardOnRow:
            end = x + cardWidth + 31
            shapes.extend((
                svgLine(x + cardWidth, y + 31, end, y + 31, colors.MUTED),
                _arrowTip(end, y + 31, 1, 0, colors.MUTED, length=4, halfWidth=2.4),
                _text(f"J{junction.index}", x + cardWidth + 15.5, y + 23, size=8, anchor="middle"),
            ))
        elif junction is not None:
            target = "Backbone" if junction.closesCircle else (
                f"Fragment {index + 2}" if isLinear else f"Insert {index + 1}"
            )
            connector = f"J{junction.index} → {target}"
            shapes.append(_text(connector, _WIDTH - _INSET, y + 77, size=8, anchor="end", bold=True))
    if len(displayed) != len(occurrences):
        shapes.append(_text(
            f"{len(occurrences) - len(displayed):,} further parts and junctions are listed in the report.",
            _INSET, height - 28, size=9, fill=colors.MUTED,
        ))
    shapes.append(_text("Junction labels follow the recorded assembly order.", _INSET, height - 12,
                        size=9, fill=colors.MUTED))
    return _finish(shapes)


@dataclass(frozen=True, slots=True)
class _GelColumn:
    label: str
    bands: tuple[GelBand, ...]
    notes: tuple[str, ...] = ()


def _sizes(sizes: Iterable[int]) -> str:
    counts = Counter(sizes)
    return ", ".join(
        f"{size:,} ×{count}" if count > 1 else f"{size:,}"
        for size, count in sorted(counts.items(), reverse=True)
    )


def _gelNotes(placements: Iterable[GelProductPlacement]) -> tuple[str, ...]:
    lengths: dict[str, list[int]] = defaultdict(list)
    single = 0
    for placement in placements:
        length = placement.product.lengthBp
        if placement.status == "outside-display-range":
            lengths["Outside display range"].append(length)
        elif placement.status == "circular":
            lengths["Uncut circular DNA, omitted from linear migration model"].append(length)
        elif placement.status == "unknown-topology":
            lengths["Unknown topology, omitted from linear migration model"].append(length)
        elif placement.status == "single-stranded":
            single += 1
    notices = tuple(f"{label} (bp) · {_sizes(sizes)}" for label, sizes in lengths.items())
    if single:
        notices += (f"{single} single-stranded input{'s' if single > 1 else ''} omitted from duplex plot.",)
    return notices


def _mergeBands(bands: Iterable[GelBand]) -> tuple[GelBand, ...]:
    groups: dict[int, list[GelBand]] = defaultdict(list)
    for band in bands:
        groups[band.sizeBp].append(band)
    return tuple(
        replace(
            group[0], products=tuple(product for band in group for product in band.products),
        )
        for _, group in sorted(groups.items(), reverse=True)
    )


def _gelColumnBands(
    shapes: list[str], bands: tuple[GelBand, ...], x: float, top: float, height: float, *,
    capacity: int, labelRight: float, marker: bool,
) -> None:
    selected = set(range(len(bands)))
    if len(bands) > capacity:
        distinct = sorted(
            range(len(bands)), key=lambda index: (
                index not in (0, len(bands) - 1), not bands[index].outsideMarkerRange,
                len(bands[index].products) <= 1,
                # Prefer evenly spaced entries when choosing from otherwise equal bands.
                index % max(1, round(len(bands) / capacity)) != 0, index,
            ),
        )
        selected = set(distinct[:capacity])
    annotations = tuple(band for index, band in enumerate(bands) if index in selected)
    positions = gelLabelPositions(tuple(band.position for band in annotations), height, minimumGap=10)
    color = colors.INK if marker else colors.ACCENT_INK
    for band in bands:
        y = top + band.position * height
        label = f"{band.label} bp"
        shapes.append(svgLine(x - 16, y, x + 16, y, color, 2.0,
                              title=label, stroke_linecap="round"))
    for band, position in zip(annotations, positions, strict=True):
        y, labelY = top + band.position * height, top + position * height
        shapes.append(svgLine(x + 19, y, x + 30, labelY, colors.MAP_LEADER, 0.7))
        label = band.label + ("*" if band.outsideMarkerRange else "")
        shapes.append(_text(label, x + 34, labelY + 3, size=8, width=labelRight - x - 34))


def _gelSvg(
    layout: GelLayout, columns: tuple[_GelColumn, ...], *, circularReference: bool = False,
) -> str:
    marker = layout.marker.marker
    markerName = marker.profile.name if marker.profile else f"Missing definition for {marker.ladderId}"
    markerHeading = f"Marker · {markerName}"
    firstNote = (
        "Logarithmic linear dsDNA size scale (bp). Fixed band brightness."
        if not circularReference else
        "Circular construct band is a linearized size reference. Supercoiled migration is not modeled."
    )
    notes = [firstNote, markerHeading]
    if layout.marker.offScale:
        notes.append(f"Marker outside display range (bp) · {_sizes(item.size for item in layout.marker.offScale)}")
    if marker.release is not None and marker.profile is not None:
        notes.append(f"Ladder reference · {marker.release.name}")
    if marker.profile is not None:
        notes.extend(marker.profile.attributions)
    groups = (_GelColumn("DNA ladder", layout.marker.bands), *columns)
    width = max(_WIDTH, 55 + _INSET + len(groups) * 124)
    if any(band.outsideMarkerRange for group in groups for band in group.bands):
        notes.append("* Band size outside marker range.")
    for column in columns:
        notes.extend(f"{column.label} · {note}" for note in column.notes)
    maximumBands = max(len(group.bands) for group in groups)
    if maximumBands > 30:
        notes.append("Selected band sizes are labeled. All sample sizes are listed in the report.")
    lines = [
        line for note in notes
        for line in fitSvgLines(note, width - 2 * _INSET - 3, 8, bold=False, maxLines=2)
    ]
    shownLines = lines[:11]
    if len(shownLines) < len(lines):
        shownLines[-1] = "Additional size and marker details appear in the report."
    top = 45
    plotHeight = min(292, max(170, 10 * (maximumBands - 1)))
    bottom = top + plotHeight
    shapes = svgStart(width, bottom + 27 + 11 * len(shownLines), "Predicted agarose gel")
    plotLeft, plotRight = 55, width - _INSET
    shapes.append(_rect(plotLeft, top - 6, plotRight - plotLeft, plotHeight + 12,
                        colors.INSPECTOR, stroke=colors.LINE, radius=4))
    shapes.append(_text("bp", 47, 26, size=9, bold=True, anchor="end"))
    for tick in layout.ticks:
        y = top + tick.position * plotHeight
        shapes.append(svgLine(plotLeft + 1, y, plotRight - 1, y, colors.ROW_DIVIDER, 0.7))
        shapes.append(_text(f"{tick.sizeBp:,}", 47, y + 3, size=8, fill=colors.MUTED,
                            anchor="end", width=43))
    columnWidth = (plotRight - plotLeft) / len(groups)
    for index, group in enumerate(groups):
        left = plotLeft + index * columnWidth
        x = left + 29
        if index:
            shapes.append(svgLine(left, top - 6, left, bottom + 6, colors.LINE, 0.7))
        shapes.extend((
            _text(group.label, left + 11, 19, size=9, bold=True, width=columnWidth - 17),
            _rect(x - 16, 29, 32, 5, colors.MUTED, radius=1.5),
        ))
        _gelColumnBands(
            shapes, group.bands, x, top, plotHeight, capacity=30,
            labelRight=left + columnWidth - 6, marker=index == 0,
        )
    for index, line in enumerate(shownLines):
        shapes.append(_text(line, _INSET, bottom + 22 + index * 11, size=8, fill=colors.MUTED))
    return _finish(shapes)


def digestGelSvg(run: RestrictionDigest, marker: GelMarker, settings: GelSettings) -> str:
    """Display the chosen marker and recorded digest sizes using the shared gel model."""
    lane = digestLane(run.template, run, laneId="digest", label="Digest")
    layout = buildGelLayout(GelState(marker, settings, (lane,)))
    laneLayout = layout.lanes[0]
    notes = _gelNotes(laneLayout.placements)
    if any(placement.status == "circular" for placement in laneLayout.placements):
        notes += ("Circular and supercoiled DNA can migrate differently from linear DNA.",)
    return _gelSvg(layout, (_GelColumn(lane.label, laneLayout.bands, notes),))


def pcrGelSvg(run: PcrRun, marker: GelMarker, settings: GelSettings) -> str:
    """Render all recorded PCR products with identical sizes grouped into one band."""
    lane = pcrLane(run, laneId="pcr-products", label="PCR products")
    layout = buildGelLayout(GelState(marker, settings, (lane,)))
    laneLayout = layout.lanes[0]
    notes = _gelNotes(laneLayout.placements)
    if not run.products:
        notes += ("No predicted products.",)
    return _gelSvg(layout, (_GelColumn(lane.label, laneLayout.bands, notes),))


def assemblyGelSvg(run: AssemblyRun, marker: GelMarker, settings: GelSettings) -> str:
    """Compare the pooled recorded inputs and the recorded construct size."""
    if run.product is None:
        raise ValueError("A verification gel requires a recorded assembly product.")
    inputs = tuple(
        untreatedLane(item.inputRevision, laneId=f"assembly-part-{index}")
        for index, item in enumerate(run.plan.occurrences)
    )
    circular = run.product.topology == "circular"
    product = (
        linearizedPreviewLane(run.product) if circular
        else untreatedLane(run.product, laneId="assembly-product")
    )
    layout = buildGelLayout(GelState(marker, settings, (*inputs, product)))
    partLayouts, productLayout = layout.lanes[:-1], layout.lanes[-1]
    parts = _GelColumn(
        "Input parts", _mergeBands(band for item in partLayouts for band in item.bands),
        _gelNotes(placement for item in partLayouts for placement in item.placements),
    )
    construct = _GelColumn("Assembled construct", productLayout.bands, _gelNotes(productLayout.placements))
    return _gelSvg(layout, (parts, construct), circularReference=circular)


def gibsonDesignGelSvg(result: GibsonDesignResult, marker: GelMarker, settings: GelSettings) -> str:
    """Render a simulated verification gel comparing prepared dsDNA parts and the assembled plasmid."""
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord

    if result.product is None:
        raise ValueError("A Gibson verification gel requires a completed assembly product.")
    dsLanes = []
    laneTitles = []
    for index, part in enumerate(result.preparedParts):
        if part.mode == "ssdna_bridge" or part.preparedLengthBp < 20:
            continue
        rec = SeqRecord(
            Seq(part.preparedSequence),
            id=f"gibson_part_{index + 1}",
            name=part.label[:24] or f"Part {index + 1}",
            annotations={"molecule_type": "DNA", "topology": "linear"},
        )
        rev = SequenceRevision.fromSeqRecord(rec, moleculeType="DNA")
        dsLanes.append(untreatedLane(rev, laneId=f"gibson-part-{index + 1}"))
        laneTitles.append(f"P{index + 1}: {part.label[:14]}")
    circular = result.product.topology == "circular"
    productLane = (
        linearizedPreviewLane(result.product) if circular
        else untreatedLane(result.product, laneId="gibson-product")
    )
    layout = buildGelLayout(GelState(marker, settings, (*dsLanes, productLane)))
    columns = []
    if len(dsLanes) <= 10:
        for title, laneLayout in zip(laneTitles, layout.lanes[:-1], strict=True):
            columns.append(_GelColumn(title, laneLayout.bands, _gelNotes(laneLayout.placements)))
    elif dsLanes:
        partLayouts = layout.lanes[:-1]
        columns.append(_GelColumn(
            "Prepared parts",
            _mergeBands(band for item in partLayouts for band in item.bands),
            _gelNotes(placement for item in partLayouts for placement in item.placements),
        ))
    productLayout = layout.lanes[-1]
    columns.append(_GelColumn("Assembled construct", productLayout.bands, _gelNotes(productLayout.placements)))
    return _gelSvg(layout, tuple(columns), circularReference=circular)


def goldenGateDesignGelSvg(result: GoldenGateDesignResult, marker: GelMarker, settings: GelSettings) -> str:
    """Render a simulated agarose verification gel for assembled Golden Gate product and top diagnostic digests."""
    if result.productRevision is None:
        raise ValueError("A Golden Gate verification gel requires an assembled product.")
    product = result.productRevision
    circular = product.topology == "circular"
    productLane = (
        linearizedPreviewLane(product)
        if circular
        else untreatedLane(product, laneId="gg-product")
    )
    layout = buildGelLayout(GelState(marker, settings, (productLane,)))
    columns = [
        _GelColumn("Assembled product", layout.lanes[0].bands, _gelNotes(layout.lanes[0].placements)),
    ]
    markerRange = marker.rangeBp
    prodLen = max(1, len(product))
    for diag in result.diagnosticDigests[:2]:
        counts = Counter(bp for bp in diag.constructBandsBp if bp > 0)
        bands = []
        offScale = []
        for bp, count in sorted(counts.items(), reverse=True):
            pos = settings.position(bp)
            if pos is None:
                offScale.extend([bp] * count)
                continue
            prods = (GelProduct(bp, "linear", (FragmentSpan(0, min(bp, prodLen)),)),) * count
            outsideMarker = markerRange is not None and not (markerRange[0] <= bp <= markerRange[1])
            bands.append(GelBand(bp, pos, products=prods, outsideMarkerRange=outsideMarker))
        notes: list[str] = []
        if offScale:
            notes.append(f"Outside display range (bp) · {_sizes(offScale)}")
        if diag.summary:
            notes.append(diag.summary)
        columns.append(_GelColumn(diag.recipeLabel[:18], tuple(bands), tuple(notes)))
    return _gelSvg(layout, tuple(columns), circularReference=circular)


def gibsonDiagnosticGelSvg(
    productDigest: RestrictionDigest,
    referenceDigest: RestrictionDigest | None,
    marker: GelMarker,
    settings: GelSettings,
    *,
    productLabel: str = "Construct",
    referenceLabel: str = "Vector",
) -> str:
    """Render a side-by-side diagnostic restriction digest verification gel."""
    lanes = []
    titles = []
    if referenceDigest is not None:
        lanes.append(digestLane(referenceDigest.template, referenceDigest, label=referenceLabel))
        titles.append(f"Ref: {referenceLabel[:14]}")
    lanes.append(digestLane(productDigest.template, productDigest, label=productLabel))
    titles.append(f"New: {productLabel[:14]}")
    layout = buildGelLayout(GelState(marker, settings, tuple(lanes)))
    columns = tuple(
        _GelColumn(title, laneLayout.bands, _gelNotes(laneLayout.placements))
        for title, laneLayout in zip(titles, layout.lanes, strict=True)
    )
    return _gelSvg(layout, columns, circularReference=False)


@dataclass(frozen=True, slots=True)
class _AncestryCard:
    key: str
    name: str
    number: int
    operation: str
    evidence: str
    size: str = ""
    topology: str = ""
    inputs: tuple[tuple[str, str], ...] = ()
    rank: int = 0


@dataclass(frozen=True, slots=True)
class _AncestryRow:
    rank: int
    cards: tuple[_AncestryCard, ...]
    continued: bool

    @property
    def height(self) -> int:
        return 78 + 11 * min(_ANCESTRY_CARD_LINKS, max(len(card.inputs) for card in self.cards))


@dataclass(frozen=True, slots=True)
class _AncestryPlacement:
    card: _AncestryCard
    sheet: int
    row: int
    x: float
    y: int
    bottom: int


@dataclass(frozen=True, slots=True)
class _AncestryLink:
    source: _AncestryPlacement
    target: _AncestryPlacement
    role: str
    ordinal: int

    @property
    def isSameTilePath(self) -> bool:
        return self.source.sheet == self.target.sheet and self.source.row < self.target.row


_ANCESTRY_COLUMNS = 4
_ANCESTRY_CARD_WIDTH = 116
_ANCESTRY_CARD_GAP = 10
_ANCESTRY_ROW_GAP = 27
_ANCESTRY_TILE_LIMIT = 474
_ANCESTRY_CARD_LINKS = 13
_HISTORY_OPERATIONS = {
    "digest": "Restriction digest", "pcr": "PCR", "assembly": "Assembly",
    "annotation": "Annotation edit", "name": "Name edit", "end_modification": "End modification",
}
_HISTORY_EVIDENCE = {
    "source": "Source snapshot", "recorded": "Recorded evidence", "missing": "Missing evidence",
    "malformed": "Malformed evidence", "cycle": "Ancestry cycle", "unsupported": "Unsupported evidence",
}


def _revisionCard(
    revision: SequenceRevision, number: int, operation: str, evidence: str, *,
    inputs: tuple[tuple[str, str], ...] = (), rank: int = 0,
) -> _AncestryCard:
    return _AncestryCard(
        revision.revisionId, revision.name, number, operation, evidence,
        f"{len(revision):,} {sequenceUnit(revision)}", revision.topology or "Unknown topology",
        inputs, rank,
    )


def _historyCards(history: RecordedHistory) -> tuple[_AncestryCard, ...]:
    realKeys = {node.revision.revisionId for node in history.nodes}
    virtual: dict[str, _AncestryCard] = {}
    cards: dict[str, _AncestryCard] = {}
    for index, node in enumerate(history.nodes, 1):
        inputs = []
        insertCount = sum(item.role == "insert" for item in node.inputs)
        isLinear = node.operation == "assembly" and node.revision.topology == "linear"
        for inputIndex, item in enumerate(node.inputs):
            key = item.sourceRevisionId
            if item.role == "forwardPrimer":
                label = "Fwd primer"
            elif item.role == "reversePrimer":
                label = "Rev primer"
            else:
                label = formatAssemblyRoleLabel(item.role, inputIndex, isLinear=isLinear, insertCount=insertCount)
            inputs.append((key, label))
            if key not in realKeys and key not in virtual:
                primer = item.primerSequence
                virtual[key] = _AncestryCard(
                    key, item.sourceName, len(history.nodes) + len(virtual) + 1,
                    "Primer source" if primer else "Source", "Recorded oligo" if primer else "Missing snapshot",
                    f"{len(primer):,} nt" if primer else "", "linear" if primer else "",
                )
        # RecordedHistory guarantees ancestor-first order. Missing and cyclic links stay visibly referenced.
        rank = 1 + max((cards[key].rank if key in cards else 0 for key, _ in inputs), default=-1)
        operation = _HISTORY_OPERATIONS.get(node.operation, "Source")
        evidence = _HISTORY_EVIDENCE[node.status]
        cards[node.revision.revisionId] = _revisionCard(
            node.revision, index, operation, evidence, inputs=tuple(inputs), rank=rank,
        )
    return (*virtual.values(), *cards.values())


def _ancestryTiles(cards: tuple[_AncestryCard, ...]) -> tuple[tuple[_AncestryRow, ...], ...]:
    ranked: dict[int, list[_AncestryCard]] = defaultdict(list)
    for card in cards:
        ranked[card.rank].append(card)
    tiles: list[tuple[_AncestryRow, ...]] = []
    current: list[_AncestryRow] = []
    height = 51
    for rank, group in sorted(ranked.items()):
        for index in range(0, len(group), _ANCESTRY_COLUMNS):
            members = tuple(group[index:index + _ANCESTRY_COLUMNS])
            row = _AncestryRow(rank, members, bool(index))
            rowHeight = _ANCESTRY_ROW_GAP + row.height
            if current and height + rowHeight > _ANCESTRY_TILE_LIMIT:
                tiles.append(tuple(current))
                current = []
                height = 51
            current.append(row)
            height += rowHeight
    if current:
        tiles.append(tuple(current))
    return tuple(tiles)


def _edgeGroup(link: _AncestryLink, route: str) -> str:
    source, target = link.source, link.target
    return (
        f'<g class="ancestry-edge" data-route="{route}" data-source="{source.card.number}" '
        f'data-target="{target.card.number}" data-role="{xmlText(link.role)}" '
        f'data-source-sheet="{source.sheet}" data-target-sheet="{target.sheet}">'
        f'<title>#{source.card.number} → #{target.card.number} · {xmlText(link.role)}</title>'
    )


def _continuationEntry(
    link: _AncestryLink, x: float, y: float, *, width: float, full: bool = False,
) -> list[str]:
    source, target = link.source, link.target
    route = "cross-tile" if source.sheet != target.sheet else "reference"
    shortRole = {"Reported parent": "Parent", "Previous revision": "Prior revision"}.get(link.role, link.role)
    sourceLabel = f"#{source.card.number}"
    sheet = f"S{source.sheet}" if route == "cross-tile" else ""
    label = (
        f"{sourceLabel} → #{target.card.number} · {link.role} · Source sheet {source.sheet} · Product sheet {target.sheet}"
        if full else f"{shortRole} {sourceLabel}"
    )
    color = colors.ACCENT_INK
    shapes = [
        _edgeGroup(link, route),
        svgLine(x, y - 2.7, x + 8, y - 2.7, color, 1.0),
        _arrowTip(x + 8, y - 2.7, 1, 0, color, length=3.5, halfWidth=2),
        _text(label, x + 12, y, size=8, width=width - 12 - (17 if sheet and not full else 0)),
    ]
    if sheet and not full:
        shapes.append(_text(sheet, x + width, y, size=8, fill=color, anchor="end"))
    shapes.append("</g>")
    return shapes


def _ancestryCardShapes(
    placement: _AncestryPlacement, parents: tuple[_AncestryLink, ...], *, focalKey: str,
) -> list[str]:
    card, x, y = placement.card, placement.x, placement.y
    focal = card.key == focalKey
    width = _ANCESTRY_CARD_WIDTH - 20
    shapes = [
        f'<g class="ancestry-card"><title>{xmlText(f"#{card.number} {card.name}")}</title>',
        _rect(x, y, _ANCESTRY_CARD_WIDTH, placement.bottom - y, colors.SELECTION if focal else colors.INSPECTOR,
              stroke=colors.ACCENT_INK if focal else colors.LINE, radius=4),
        _text(f"#{card.number}", x + 9, y + 15, size=8, bold=True, fill=colors.ACCENT_INK, width=33),
        _text(card.operation, x + 31, y + 15, size=8, width=_ANCESTRY_CARD_WIDTH - 35),
    ]
    for index, name in enumerate(fitSvgLines(
        " ".join(card.name.split()), width, 10, bold=True, maxLines=2,
    )):
        shapes.append(_text(name, x + 9, y + 31 + 12 * index, size=10, bold=True))
    if card.topology:
        iconX = x + 13
        if card.topology == "circular":
            shapes.append(
                f'<circle cx="{iconX:.2f}" cy="{y + 54:.2f}" r="3.5" fill="none" stroke="{colors.MUTED}"/>'
            )
        elif card.topology == "linear":
            shapes.append(svgLine(iconX - 4, y + 54, iconX + 4, y + 54, colors.MUTED))
        shapes.append(_text(
            f"{card.size} · {card.topology.capitalize()}", x + 21, y + 57, size=8,
            fill=colors.MUTED, width=width - 8,
        ))
    shapes.append(_text(card.evidence, x + 9, y + 70, size=8, fill=colors.MUTED, width=width))
    parentLimit = _ANCESTRY_CARD_LINKS - (len(parents) > _ANCESTRY_CARD_LINKS)
    for index, link in enumerate(parents[:parentLimit]):
        baseline = y + 83 + 11 * index
        if link.isSameTilePath:
            shapes.append(_text(f"{link.role} #{link.source.card.number}", x + 9, baseline, size=8, width=width))
        else:
            shapes.extend(_continuationEntry(link, x + 9, baseline, width=width + 2))
    if len(parents) > _ANCESTRY_CARD_LINKS:
        shapes.append(_text("More inputs in link index", x + 9, y + 83 + 11 * parentLimit,
                            size=8, fill=colors.MUTED, width=width))
    shapes.append("</g>")
    return shapes


def _ancestryPorts(
    links: tuple[_AncestryLink, ...], *, outgoing: bool,
) -> dict[_AncestryLink, float]:
    groups: dict[_AncestryPlacement, list[_AncestryLink]] = defaultdict(list)
    for link in links:
        placement = link.source if outgoing else link.target
        groups[placement].append(link)
    ports = {}
    for placement, group in groups.items():
        ordered = sorted(group, key=lambda link: (link.target if outgoing else link.source).x)
        for index, link in enumerate(ordered, 1):
            ports[link] = placement.x + 18 + (_ANCESTRY_CARD_WIDTH - 36) * index / (len(ordered) + 1)
    return ports


def _ancestryConnectors(links: tuple[_AncestryLink, ...]) -> list[str]:
    """Join card ports through horizontal row gaps and rails outside all card bounds."""
    outgoing = _ancestryPorts(links, outgoing=True)
    incoming = _ancestryPorts(links, outgoing=False)
    gaps: dict[int, list[tuple[int, _AncestryLink]]] = defaultdict(list)
    rails: dict[bool, list[_AncestryLink]] = defaultdict(list)
    for link in links:
        gaps[link.source.bottom].append((0, link))
        if link.target.row > link.source.row + 1:
            gaps[link.target.y - _ANCESTRY_ROW_GAP].append((1, link))
            rails[outgoing[link] + incoming[link] < _WIDTH].append(link)
    levels = {
        leg: y + 3 + (_ANCESTRY_ROW_GAP - 15) * index / (len(gap) + 1)
        for y, gap in gaps.items()
        for index, leg in enumerate(gap, 1)
    }
    sideX = {
        link: x if left else _WIDTH - x
        for left, group in rails.items()
        for index, link in enumerate(group, 1)
        for x in (5 + 10 * index / (len(group) + 1),)
    }
    shapes = []
    for link in links:
        x0, x1 = outgoing[link], incoming[link]
        y0, y1 = link.source.bottom, link.target.y
        shelf = levels[0, link]
        route = "direct"
        color = colors.MAP_LEADER
        dash = ""
        middle = f"H {x1:.2f}"
        if link in sideX:
            route = "skip-row"
            color = "#6d28d9"
            dash = ' stroke-dasharray="3 1.6"'
            middle = f"H {sideX[link]:.2f} V {levels[1, link]:.2f} H {x1:.2f}"
        shapes.extend((
            _edgeGroup(link, route),
            f'<path d="M {x0:.2f} {y0} V {shelf:.2f} {middle} V {y1 - 2}" '
            f'fill="none" stroke="{color}" stroke-width="0.8" stroke-linejoin="round"{dash}/>',
            _arrowTip(x1, y1, 0, 1, color, length=4, halfWidth=2.25),
            "</g>",
        ))
    return shapes


def _ancestryPlacements(tiles: tuple[tuple[_AncestryRow, ...], ...]) -> dict[str, _AncestryPlacement]:
    placements = {}
    for sheet, rows in enumerate(tiles, 1):
        y = 55
        for index, row in enumerate(rows):
            count = len(row.cards)
            totalWidth = count * (_ANCESTRY_CARD_WIDTH + _ANCESTRY_CARD_GAP) - _ANCESTRY_CARD_GAP
            start = max(_INSET, (_WIDTH + (58 if count < _ANCESTRY_COLUMNS else 0) - totalWidth) / 2)
            for column, card in enumerate(row.cards):
                x = start + column * (_ANCESTRY_CARD_WIDTH + _ANCESTRY_CARD_GAP)
                placements[card.key] = _AncestryPlacement(card, sheet, index, x, y, y + row.height)
            y += row.height + _ANCESTRY_ROW_GAP
    return placements


def _ancestryTileSvg(
    graphTitle: str, rows: tuple[_AncestryRow, ...], index: int, count: int, *,
    focalKey: str, placements: dict[str, _AncestryPlacement],
    parents: dict[str, tuple[_AncestryLink, ...]], outgoing: tuple[_AncestryLink, ...],
) -> str:
    height = 51 + sum(row.height + _ANCESTRY_ROW_GAP for row in rows)
    lastBottom = placements[rows[-1].cards[0].key].bottom
    outgoingRows = (len(outgoing) + 2) // 3
    outgoingHeight = lastBottom + 28 + 11 * outgoingRows
    showOutgoing = outgoingRows and outgoingHeight <= _ANCESTRY_TILE_LIMIT
    if showOutgoing:
        height = max(height, outgoingHeight)
    title = graphTitle if count == 1 else f"{graphTitle} · {index} of {count}"
    shapes = svgStart(_WIDTH, height, title)
    shapes.append(_text(title, _INSET, 19, size=12, bold=True))
    shapes.append(_text(
        "Arrows point to products. Dashed paths skip rows. S marks a continued sheet.",
        _INSET, 36, size=8, fill=colors.MUTED,
    ))
    links = tuple(
        link for row in rows for card in row.cards for link in parents[card.key] if link.isSameTilePath
    )
    incomingRows = {link.target.row for link in links}
    shapes.extend(_ancestryConnectors(links))
    for rowIndex, row in enumerate(rows):
        y = placements[row.cards[0].key].y
        if len(row.cards) == _ANCESTRY_COLUMNS:
            connected = rowIndex in incomingRows
            label = f"G{row.rank + 1}" if connected else f"Generation {row.rank + 1}"
            if row.continued and not connected:
                label += " · continued"
            shapes.append(_text(label, _INSET, y - 6, size=8, bold=True, width=24 if connected else None))
        else:
            shapes.append(_text(f"Generation {row.rank + 1}", _INSET, y + 15, size=8, bold=True))
            if row.continued:
                shapes.append(_text("Continued", _INSET, y + 27, size=8, fill=colors.MUTED))
        for card in row.cards:
            shapes.extend(_ancestryCardShapes(placements[card.key], parents[card.key], focalKey=focalKey))
    if showOutgoing:
        shapes.append(_text("Continues on other sheets", _INSET, lastBottom + 16, size=8, bold=True))
        columnWidth = (_WIDTH - 2 * _INSET) / 3
        for offset, link in enumerate(outgoing):
            row, column = divmod(offset, 3)
            label = (
                f"#{link.source.card.number} → #{link.target.card.number} · {link.role} · S{link.target.sheet}"
            )
            shapes.append(_text(label, _INSET + column * columnWidth, lastBottom + 28 + 11 * row,
                                size=8, width=columnWidth - 5))
    return _finish(shapes)


def _additionalLinkSvgs(links: tuple[_AncestryLink, ...]) -> tuple[str, ...]:
    """Keep excess role indicators printable when one card has many inputs."""
    figures = []
    perSheet = 32
    count = (len(links) + perSheet - 1) // perSheet
    for offset in range(0, len(links), perSheet):
        entries = links[offset:offset + perSheet]
        name = "Ancestry link index" if count == 1 else f"Ancestry link index · {offset // perSheet + 1} of {count}"
        shapes = svgStart(_WIDTH, 48 + 12 * len(entries), name)
        shapes.append(_text(name, _INSET, 20, size=12, bold=True))
        for index, link in enumerate(entries):
            y = 37 + 12 * index
            if link.isSameTilePath:
                label = (
                    f"#{link.source.card.number} → #{link.target.card.number} · {link.role} · Sheet {link.source.sheet}"
                )
                shapes.append(_text(label, _INSET, y, size=8, width=_WIDTH - 2 * _INSET))
            else:
                shapes.extend(_continuationEntry(link, _INSET, y, width=_WIDTH - 2 * _INSET, full=True))
        figures.append(_finish(shapes))
    return tuple(figures)


def _ancestrySvgs(
    title: str, cards: tuple[_AncestryCard, ...], focalKey: str,
) -> tuple[str, ...]:
    tiles = _ancestryTiles(cards)
    placements = _ancestryPlacements(tiles)
    parents = {
        card.key: tuple(
            _AncestryLink(placements[source], placements[card.key], role, ordinal)
            for ordinal, (source, role) in enumerate(card.inputs)
        )
        for card in cards
    }
    outgoing: dict[int, list[_AncestryLink]] = defaultdict(list)
    additional = []
    for links in parents.values():
        if len(links) > _ANCESTRY_CARD_LINKS:
            additional.extend(links[_ANCESTRY_CARD_LINKS - 1:])
        for link in links:
            if link.source.sheet != link.target.sheet:
                outgoing[link.source.sheet].append(link)
    figures = tuple(
        _ancestryTileSvg(
            title, tile, index, len(tiles), focalKey=focalKey, placements=placements,
            parents=parents, outgoing=tuple(outgoing[index]),
        )
        for index, tile in enumerate(tiles, 1)
    )
    return (*figures, *_additionalLinkSvgs(tuple(additional)))


def genealogySvgs(history: RecordedHistory) -> tuple[str, ...]:
    """Tile a provenance DAG in ancestor-first generations with print-sized node text."""
    return _ancestrySvgs("Recorded ancestry", _historyCards(history), history.rootRevisionId)


def reportedParentSvgs(
    focal: SequenceRevision, parents: tuple[DeclaredParent, ...],
    parentRevisions: tuple[SequenceRevision, ...],
) -> tuple[str, ...]:
    """Show user-reported parent identities and the available revision evidence."""
    revisions = {revision.revisionId: revision for revision in parentRevisions}
    cards = []
    inputs = []
    uniqueIds = tuple(dict.fromkeys(parent.revisionId for parent in parents))
    for index, key in enumerate(uniqueIds, 1):
        revision = revisions.get(key)
        if revision is None:
            cards.append(_AncestryCard(key, key, index, "Reported parent", "Missing snapshot"))
        else:
            cards.append(_revisionCard(revision, index, "Reported parent", "Source snapshot"))
    for parent in parents:
        inputs.append((parent.revisionId, "Reported parent"))
    summary = _revisionCard(
        focal, len(cards) + 1, "Focal construct", "Reported parents",
        inputs=tuple(inputs), rank=1,
    )
    return _ancestrySvgs("Reported parent relationships", (*cards, summary), focal.revisionId)


def illustrationAttributionSvg(focal: SequenceRevision, attribution: IllustrationAttribution) -> str:
    """Show the original names and roles supplied by an illustration attribution."""
    backboneKey, insertKey = "illustrated-backbone", "illustrated-insert"
    cards = (
        _AncestryCard(backboneKey, attribution.backboneSource, 1, "Backbone source", "Illustration credit"),
        _AncestryCard(insertKey, attribution.insertSource, 2, "Insert source", "Illustration credit"),
        _revisionCard(
            focal, 3, "Focal construct", "GenBank attribution",
            inputs=((backboneKey, "Backbone"), (insertKey, "Insert")), rank=1,
        ),
    )
    return _ancestrySvgs("Illustrated source attribution", cards, focal.revisionId)[0]
