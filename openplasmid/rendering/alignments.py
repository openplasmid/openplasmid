"""Qt-free vector SVG rendering for pairwise sequence alignments."""

from itertools import groupby
from textwrap import shorten

from openplasmid.domain.features import isFeatureColor
from openplasmid.operations.alignment import AlignmentResult
from openplasmid.rendering import colors
from openplasmid.rendering.svg import svgLine, xmlText


MAX_PAIRWISE_FIGURE_COLUMNS = 10_000
_MAX_PAIRWISE_FIGURE_WIDTH = 16_384


def pairwiseFigure(
    result: AlignmentResult, interval: tuple[int, int], width: int,
    *, featureTracks: tuple[tuple[tuple[str, str] | None, ...], ...] = (),
) -> str:
    """Render captured alignment columns with fixed letter spacing and visible differences."""
    reference = result.referenceAligned
    query = result.queryAligned
    if width < 1 or width > _MAX_PAIRWISE_FIGURE_WIDTH:
        raise ValueError(f"Choose an alignment figure width between 1 and {_MAX_PAIRWISE_FIGURE_WIDTH:,} px.")
    first, end = interval
    if not (0 <= first <= end <= len(reference)):
        raise ValueError("Alignment interval lies outside the aligned columns.")
    if end - first > MAX_PAIRWISE_FIGURE_COLUMNS:
        raise ValueError(
            f"Alignment figure supports up to {MAX_PAIRWISE_FIGURE_COLUMNS:,} columns at once; "
            "select a shorter range to export."
        )
    if len(featureTracks) > 2:
        raise ValueError("Pairwise alignment figure supports at most two feature tracks.")
    columnsPerRow = max(10, (width - 164) // 9)
    viewWidth = max(width, 130 + columnsPerRow * 9 + 20)
    rowCount = max(1, (end - first + columnsPerRow - 1) // columnsPerRow) if end > first else 0
    height = 65 + rowCount * 64
    caption = xmlText(
        shorten(f"{result.reference.name} · {result.query.name}", width=max(30, viewWidth // 8)),
        replacement=" ",
    )
    rangeLabel = f"Alignment columns {first + 1:,}–{end:,}" if end > first else "Alignment columns: none"
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {viewWidth} {height}">',
        f'<rect width="{viewWidth}" height="{height}" fill="{colors.CANVAS}"/>',
        f'<g fill="{colors.INK}" font-family="\'Menlo\', \'Consolas\', \'DejaVu Sans Mono\', \'Courier New\', monospace" font-size="13">',
        f'<text x="20" y="26">{caption}</text>',
        f'<text x="20" y="44">{rangeLabel}</text>',
    ]
    for row, start in enumerate(range(first, end, columnsPerRow)):
        stop = min(end, start + columnsPerRow)
        y = 68 + row * 64
        top, bottom = reference[start:stop], query[start:stop]
        parts.append(f'<text x="20" y="{y}">Reference</text>')
        parts.append(f'<text x="20" y="{y + 16}">{start + 1}</text>')
        parts.append(f'<text x="20" y="{y + 32}">Query</text>')
        for col, (refCh, qryCh) in enumerate(zip(top, bottom, strict=True)):
            cx = 130 + col * 9 + 4.5
            parts.append(
                f'<text x="{cx:.1f}" y="{y}" text-anchor="middle">{xmlText(refCh, replacement=" ")}</text>'
            )
            if refCh != qryCh:
                parts.append(f'<circle cx="{cx:.1f}" cy="{y + 12}" r="2" fill="{colors.AMBER}"/>')
            parts.append(
                f'<text x="{cx:.1f}" y="{y + 32}" text-anchor="middle">{xmlText(qryCh, replacement=" ")}</text>'
            )
        for trackY, track in zip((y + 4, y + 36)[:len(featureTracks)], featureTracks, strict=True):
            left = 130
            for feature, group in groupby(track[start:stop]):
                right = left + 9 * sum(1 for _ in group)
                if feature is not None:
                    label, color = feature
                    safeColor = color if isFeatureColor(color) else colors.DEFAULT_FEATURE_COLOR
                    parts.append(svgLine(left, trackY, right, trackY, safeColor, 2, title=label, replacement=" "))
                left = right
    parts.append("</g></svg>")
    return "".join(parts)
