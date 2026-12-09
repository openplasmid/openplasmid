"""Shared XML escaping, sans-serif font metrics, and SVG primitive builders."""

from collections.abc import Sequence
from functools import lru_cache
from html import escape
from math import cos, pi, sin, tau
from pathlib import Path
import re
from threading import local

from openplasmid.rendering import colors


_INVALID_XML_CHARACTERS = re.compile(
    r"[^\x09\x0a\x0d\x20-\ud7ff\ue000-\ufffd\U00010000-\U0010ffff]"
)
_SVG_ATTR_NAME = re.compile(r"^[A-Za-z_][A-Za-z0-9_:-]*$")


class _FontState(local):
    def __init__(self) -> None:
        self.fonts: dict[tuple[int, bool], object] = {}


_FONT_STATE = _FontState()


def sanitizeXmlText(value: str, *, replacement: str = "\ufffd") -> str:
    """Replace characters disallowed in XML 1.0 text nodes or attributes."""
    return _INVALID_XML_CHARACTERS.sub(replacement, value)


def xmlText(value: str, *, replacement: str = "\ufffd") -> str:
    """Sanitize and HTML/XML-escape text for safe inclusion in SVG."""
    return escape(sanitizeXmlText(value, replacement=replacement))


@lru_cache(maxsize=4096)
def textWidth(text: str, pixels: int, bold: bool) -> float:
    """Measure DejaVu Sans text width in SVG pixels without starting Qt."""
    from matplotlib import get_data_path
    from matplotlib.ft2font import FT2Font

    key = (pixels, bold)
    font = _FONT_STATE.fonts.get(key)
    if font is None:
        filename = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
        font = FT2Font(Path(get_data_path()) / "fonts/ttf" / filename)
        font.set_size(pixels, 72)
        _FONT_STATE.fonts[key] = font
    supported = "".join(character for character in text if font.get_char_index(ord(character)))
    font.set_text(supported, 0)
    advance, _ = font.get_width_height()
    # Reserve a full em for glyphs the reader draws in a fallback font.
    return advance / 64 + (len(text) - len(supported)) * pixels


def fitSvgText(
    text: str, width: float, pixels: int, *, bold: bool = False, middle: bool = False,
) -> str:
    """Elide text at the end or middle so its measured width fits within width."""
    if textWidth(text, pixels, bold) <= width:
        return text
    if textWidth("…", pixels, bold) > width:
        return ""
    best = "…"
    lo, hi = 1, len(text) - 1
    while lo <= hi:
        keep = (lo + hi) // 2
        candidate = text[:keep] + "…"
        if middle:
            candidate = text[:(keep + 1) // 2] + "…" + text[len(text) - keep // 2:]
        if textWidth(candidate, pixels, bold) <= width:
            best = candidate
            lo = keep + 1
        else:
            hi = keep - 1
    return best


def fitSvgLines(
    text: str, width: float, pixels: int, *, bold: bool, maxLines: int,
) -> list[str]:
    """Wrap source names at spaces, hyphens and underscores before eliding."""
    lines = []
    remaining = text.strip()
    for _ in range(maxLines - 1):
        if textWidth(remaining, pixels, bold) <= width:
            break
        split = 0
        for separator in re.finditer(r"[\s_-]+", remaining):
            if textWidth(remaining[:separator.start()], pixels, bold) > width:
                break
            withSeparator = remaining[:separator.end()].rstrip()
            split = (
                separator.end()
                if textWidth(withSeparator, pixels, bold) <= width
                else separator.start()
            )
        if not split:
            break
        lines.append(remaining[:split].rstrip())
        remaining = remaining[split:].lstrip()
    lines.append(fitSvgText(remaining, width, pixels, bold=bold, middle=bold))
    return lines


def svgStart(
    width: int,
    height: int,
    name: str,
    description: str = "",
    background: str = colors.CANVAS,
    *,
    fontFamily: str = "DejaVu Sans",
) -> list[str]:
    """Build the opening SVG element, title/desc metadata, and background rect."""
    shapes = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="{xmlText(fontFamily)}">',
        f"<title>{xmlText(name)}</title>",
        f'<rect width="{width}" height="{height}" fill="{xmlText(background)}"/>',
    ]
    if description:
        shapes.insert(2, f"<desc>{xmlText(description)}</desc>")
    return shapes


def svgText(
    text: str,
    x: float,
    y: float,
    *,
    cssClass: str | None = None,
    fill: str | None = None,
    pixels: int = 11,
    anchor: str = "start",
    bold: bool | None = None,
    replacement: str = "\ufffd",
) -> str:
    """Build an escaped SVG text element with optional class, fill, and weight."""
    parts = []
    if cssClass is not None:
        parts.append(f'class="{xmlText(cssClass)}"')
    parts.append(f'x="{x:.2f}" y="{y:.2f}" text-anchor="{xmlText(anchor)}"')
    if fill is not None:
        parts.append(f'fill="{xmlText(fill)}"')
    parts.append(f'font-size="{pixels}"')
    if bold is not None:
        parts.append(f'font-weight="{700 if bold else 400}"')
    attrs = " ".join(parts)
    return f"<text {attrs}>{xmlText(text, replacement=replacement)}</text>"


def svgLine(
    x0: float,
    y0: float,
    x1: float,
    y1: float,
    color: str,
    width: float | None = None,
    *,
    title: str | None = None,
    replacement: str = "\ufffd",
    **attributes: object,
) -> str:
    """Build an SVG line element with optional stroke width, attributes, and title."""
    widthAttr = f' stroke-width="{width}"' if width is not None else ""
    extraParts: list[str] = []
    for attribute, value in attributes.items():
        attrName = attribute.replace("_", "-")
        if not _SVG_ATTR_NAME.fullmatch(attrName):
            raise ValueError(f"Invalid SVG attribute name: {attrName!r}")
        extraParts.append(f' {attrName}="{xmlText(str(value), replacement=replacement)}"')
    extras = "".join(extraParts)
    body = (
        f'<line x1="{x0:.2f}" y1="{y0:.2f}" x2="{x1:.2f}" y2="{y1:.2f}" '
        f'stroke="{xmlText(color, replacement=replacement)}"{widthAttr}{extras}'
    )
    if title is not None:
        return f"{body}><title>{xmlText(title, replacement=replacement)}</title></line>"
    return f"{body}/>"


def svgPolygon(
    points: Sequence[tuple[float, float]], fill: str, stroke: str, width: float,
) -> str:
    """Build an SVG polygon element from (x, y) coordinates."""
    coords = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
    return (
        f'<polygon points="{coords}" fill="{xmlText(fill)}" '
        f'stroke="{xmlText(stroke)}" stroke-width="{width}"/>'
    )


def svgArcPath(
    cx: float, cy: float, radius: float, startRad: float, sweepRad: float,
) -> str:
    """Build an SVG path data string for a circular arc (splitting full turns)."""
    x0 = cx + radius * cos(startRad)
    y0 = cy + radius * sin(startRad)
    if sweepRad >= tau - 1e-9:
        # A full turn needs two arcs because coincident SVG endpoints draw nothing.
        oppositeX, oppositeY = 2 * cx - x0, 2 * cy - y0
        return (
            f"M {x0:.3f} {y0:.3f} A {radius:.3f} {radius:.3f} 0 1 1 {oppositeX:.3f} {oppositeY:.3f} "
            f"A {radius:.3f} {radius:.3f} 0 1 1 {x0:.3f} {y0:.3f}"
        )
    x1 = cx + radius * cos(startRad + sweepRad)
    y1 = cy + radius * sin(startRad + sweepRad)
    return f"M {x0:.3f} {y0:.3f} A {radius:.3f} {radius:.3f} 0 {int(sweepRad > pi)} 1 {x1:.3f} {y1:.3f}"
