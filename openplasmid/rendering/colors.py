"""Presentation colors shared by the desktop canvases and their exported figures."""

from functools import lru_cache
import re

from openplasmid.domain.features import SequenceFeature, isFeatureColor
from openplasmid.domain.map_features import mapFeatureType


CANVAS = "#ffffff"
SURFACE = "#f1f5f9"
INSPECTOR = "#f8fafc"
LINE = "#cbd5e1"
INK = "#0f172a"
MUTED = "#334155"
ACCENT = "#0f62fe"
ACCENT_INK = "#0353e9"
SELECTION = "#dbeafe"
AMBER = "#92400e"
AMBER_SOFT = "#fef6e7"
GREEN = "#0e7490"
RED = "#be123c"

BASE_COLORS = {
    "A": "#085266", "C": "#0043ce", "G": "#0f172a", "T": "#9f1239", "U": "#9f1239",
}
COMPLEMENT_BASE_COLORS = {
    "A": "#0c6c85", "C": "#1d56d8", "G": "#475569", "T": "#c21a46", "U": "#c21a46",
}

FEATURE_COLORS: dict[str, str] = {
    "source": "#e8effa",
    "CDS": "#4f46e5",
    "gene": "#2563eb",
    "promoter": "#7c3aed",
    "enhancer": "#0c7489",
    "regulatory": "#0f687a",
    "rep_origin": "#0270ad",
    "polyA_signal": "#d11942",
    "terminator": "#d11942",
    "protein_bind": "#0369a1",
    "primer_bind": "#5252e0",
    "misc_feature": "#dc2646",
    "misc_binding": "#0270ad",
    "misc_recomb": "#be185d",
    "repeat_region": "#9333ea",
    "sig_peptide": "#0369a1",
    "mat_peptide": "#0369a1",
}
DEFAULT_FEATURE_COLOR = "#475569"

GEL_CANVAS = "#0f172a"
GEL_GRID = "#1e293b"
GEL_WELL = "#475569"
GEL_BAND_INK = "#f8fafc"
GEL_BAND_SELECTED = "#38bdf8"
GEL_BAND_LEADER = "#94a3b8"

MAP_LEADER = "#475569"
MAP_BACKBONE = "#475569"
MAP_RULER = "#94a3b8"
MAP_TICK = "#475569"
MAP_TRANSLATION_LINE = "#3b82f6"
MAP_TRANSLATION_ARROW = "#bfdbfe"

ROW_DIVIDER = "#e2e8f0"
SELECTION_RULE = "#3b82f6"
OVERVIEW_TICK = "#64748b"
PCR_FWD_ACCENT = "#047857"
PCR_FWD_BORDER = "#065f46"
PCR_FWD_SOFT = "#ecfdf5"
PCR_REV_ACCENT = "#c2410c"
PCR_REV_BORDER = "#9a3412"
PCR_REV_SOFT = "#fff7ed"
PCR_PICKED_FILL = {1: "#a7f3d0", -1: "#fde082"}
PCR_EDITED_FILL = {1: "#dcfce7", -1: "#fef3c7"}
PART_PROVENANCE_COLORS = ("#0353e9", "#0e7490", "#15803d", "#7c3aed", "#92400e", "#be123c")
MATRIX_CURRENT_COLUMN = "#eff6ff"
MATRIX_ALT_ROW = "#f8fafc"
MATRIX_GRID = "#e2e8f0"
MATRIX_HEADER_BG = "#f1f5f9"
MATRIX_TRACK_BG = "#e2e8f0"


_CSS_NAMED_COLORS: dict[str, str] = {
    "aliceblue": "#f0f8ff",
    "antiquewhite": "#faebd7",
    "aqua": "#00ffff",
    "aquamarine": "#7fffd4",
    "azure": "#f0ffff",
    "beige": "#f5f5dc",
    "bisque": "#ffe4c4",
    "black": "#000000",
    "blanchedalmond": "#ffebcd",
    "blue": "#0000ff",
    "blueviolet": "#8a2be2",
    "brown": "#a52a2a",
    "burlywood": "#deb887",
    "cadetblue": "#5f9ea0",
    "chartreuse": "#7fff00",
    "chocolate": "#d2691e",
    "coral": "#ff7f50",
    "cornflowerblue": "#6495ed",
    "cornsilk": "#fff8dc",
    "crimson": "#dc143c",
    "cyan": "#00ffff",
    "darkblue": "#00008b",
    "darkcyan": "#008b8b",
    "darkgoldenrod": "#b8860b",
    "darkgray": "#a9a9a9",
    "darkgreen": "#006400",
    "darkgrey": "#a9a9a9",
    "darkkhaki": "#bdb76b",
    "darkmagenta": "#8b008b",
    "darkolivegreen": "#556b2f",
    "darkorange": "#ff8c00",
    "darkorchid": "#9932cc",
    "darkred": "#8b0000",
    "darksalmon": "#e9967a",
    "darkseagreen": "#8fbc8f",
    "darkslateblue": "#483d8b",
    "darkslategray": "#2f4f4f",
    "darkslategrey": "#2f4f4f",
    "darkturquoise": "#00ced1",
    "darkviolet": "#9400d3",
    "deeppink": "#ff1493",
    "deepskyblue": "#00bfff",
    "dimgray": "#696969",
    "dimgrey": "#696969",
    "dodgerblue": "#1e90ff",
    "firebrick": "#b22222",
    "floralwhite": "#fffaf0",
    "forestgreen": "#228b22",
    "fuchsia": "#ff00ff",
    "gainsboro": "#dcdcdc",
    "ghostwhite": "#f8f8ff",
    "gold": "#ffd700",
    "goldenrod": "#daa520",
    "gray": "#808080",
    "green": "#008000",
    "greenyellow": "#adff2f",
    "grey": "#808080",
    "honeydew": "#f0fff0",
    "hotpink": "#ff69b4",
    "indianred": "#cd5c5c",
    "indigo": "#4b0082",
    "ivory": "#fffff0",
    "khaki": "#f0e68c",
    "lavender": "#e6e6fa",
    "lavenderblush": "#fff0f5",
    "lawngreen": "#7cfc00",
    "lemonchiffon": "#fffacd",
    "lightblue": "#add8e6",
    "lightcoral": "#f08080",
    "lightcyan": "#e0ffff",
    "lightgoldenrodyellow": "#fafad2",
    "lightgray": "#d3d3d3",
    "lightgreen": "#90ee90",
    "lightgrey": "#d3d3d3",
    "lightpink": "#ffb6c1",
    "lightsalmon": "#ffa07a",
    "lightseagreen": "#20b2aa",
    "lightskyblue": "#87cefa",
    "lightslategray": "#778899",
    "lightslategrey": "#778899",
    "lightsteelblue": "#b0c4de",
    "lightyellow": "#ffffe0",
    "lime": "#00ff00",
    "limegreen": "#32cd32",
    "linen": "#faf0e6",
    "magenta": "#ff00ff",
    "maroon": "#800000",
    "mediumaquamarine": "#66cdaa",
    "mediumblue": "#0000cd",
    "mediumorchid": "#ba55d3",
    "mediumpurple": "#9370db",
    "mediumseagreen": "#3cb371",
    "mediumslateblue": "#7b68ee",
    "mediumspringgreen": "#00fa9a",
    "mediumturquoise": "#48d1cc",
    "mediumvioletred": "#c71585",
    "midnightblue": "#191970",
    "mintcream": "#f5fffa",
    "mistyrose": "#ffe4e1",
    "moccasin": "#ffe4b5",
    "navajowhite": "#ffdead",
    "navy": "#000080",
    "oldlace": "#fdf5e6",
    "olive": "#808000",
    "olivedrab": "#6b8e23",
    "orange": "#ffa500",
    "orangered": "#ff4500",
    "orchid": "#da70d6",
    "palegoldenrod": "#eee8aa",
    "palegreen": "#98fb98",
    "paleturquoise": "#afeeee",
    "palevioletred": "#db7093",
    "papayawhip": "#ffefd5",
    "peachpuff": "#ffdab9",
    "peru": "#cd853f",
    "pink": "#ffc0cb",
    "plum": "#dda0dd",
    "powderblue": "#b0e0e6",
    "purple": "#800080",
    "rebeccapurple": "#663399",
    "red": "#ff0000",
    "rosybrown": "#bc8f8f",
    "royalblue": "#4169e1",
    "saddlebrown": "#8b4513",
    "salmon": "#fa8072",
    "sandybrown": "#f4a460",
    "seagreen": "#2e8b57",
    "seashell": "#fff5ee",
    "sienna": "#a0522d",
    "silver": "#c0c0c0",
    "skyblue": "#87ceeb",
    "slateblue": "#6a5acd",
    "slategray": "#708090",
    "slategrey": "#708090",
    "snow": "#fffafa",
    "springgreen": "#00ff7f",
    "steelblue": "#4682b4",
    "tan": "#d2b48c",
    "teal": "#008080",
    "thistle": "#d8bfd8",
    "tomato": "#ff6347",
    "turquoise": "#40e0d0",
    "violet": "#ee82ee",
    "wheat": "#f5deb3",
    "white": "#ffffff",
    "whitesmoke": "#f5f5f5",
    "yellow": "#ffff00",
    "yellowgreen": "#9acd32",
}
_SNAPGENE_NOTE_COLOR_RE = re.compile(r"(?<![A-Za-z0-9_-])color:\s*(#[0-9A-Fa-f]{6}|[A-Za-z]+)\b", re.IGNORECASE)


def featureColor(featureType: str) -> str:
    """Return a consistent presentation color for a feature type."""
    return FEATURE_COLORS.get(featureType, DEFAULT_FEATURE_COLOR)


def resolveCommercialColor(raw: str | None) -> str | None:
    """Resolve a #RRGGBB hex string or W3C CSS named color into a validated #RRGGBB string."""
    if not isinstance(raw, str):
        return None
    cleaned = raw.strip()
    if isFeatureColor(cleaned):
        return cleaned
    mapped = _CSS_NAMED_COLORS.get(cleaned.lower())
    return mapped if isFeatureColor(mapped) else None


def annotationColor(feature: SequenceFeature) -> str:
    """Prefer the local override, then ApE, Benchling /color, SnapGene /note color, and feature type."""
    if isFeatureColor(feature.color):
        return feature.color
    forward = next(iter(feature.qualifierValues("ApEinfo_fwdcolor")), None)
    reverse = next(iter(feature.qualifierValues("ApEinfo_revcolor")), None)
    apeRaw = {1: forward, -1: reverse}.get(feature.strand, forward if forward == reverse else None)
    if (apeColor := resolveCommercialColor(apeRaw)) is not None:
        return apeColor
    for rawColor in feature.qualifierValues("color"):
        if (color := resolveCommercialColor(rawColor)) is not None:
            return color
    for note in feature.qualifierValues("note"):
        match = _SNAPGENE_NOTE_COLOR_RE.search(note)
        if match is not None and (noteColor := resolveCommercialColor(match.group(1))) is not None:
            return noteColor
    return featureColor(mapFeatureType(feature))


def recognitionMarkerColor(*, isFocused: bool, isInRecipe: bool, isDefinite: bool) -> str:
    """Return the shared display color for a recognition marker."""
    if isInRecipe:
        return ACCENT
    if isFocused:
        return INK
    return AMBER if isDefinite else MUTED


@lru_cache(maxsize=256)
def featureBorderColor(fill: str) -> str:
    """Return a refined darker edge color derived from an opaque six-digit RGB fill."""
    if not isFeatureColor(fill):
        raise ValueError(f"Expected a #RRGGBB hex color, got {fill!r}.")
    r, g, b = (int(fill[offset:offset + 2], 16) for offset in (1, 3, 5))
    return f"#{int(r * 0.78):02x}{int(g * 0.78):02x}{int(b * 0.78):02x}"


def _srgbChannels(hexColor: str) -> tuple[float, float, float]:
    """Decode a six-digit hex color into normalized sRGB channel floats."""
    if not isFeatureColor(hexColor):
        raise ValueError(f"Expected a #RRGGBB hex color, got {hexColor!r}.")
    return tuple(int(hexColor[offset:offset + 2], 16) / 255.0 for offset in (1, 3, 5))


@lru_cache(maxsize=256)
def relativeLuminance(hexColor: str) -> float:
    """Return the WCAG 2.1 relative luminance for a six-digit hex color."""
    linear = (
        value / 12.92 if value <= 0.04045 else ((value + 0.055) / 1.055) ** 2.4
        for value in _srgbChannels(hexColor)
    )
    return sum(value * weight for value, weight in zip(linear, (0.2126, 0.7152, 0.0722), strict=True))


def contrastRatio(foreground: str, background: str) -> float:
    """Return the WCAG 2.1 contrast ratio between two six-digit hex colors."""
    fgLum = relativeLuminance(foreground)
    bgLum = relativeLuminance(background)
    return (max(fgLum, bgLum) + 0.05) / (min(fgLum, bgLum) + 0.05)


def perceptualContrast(foreground: str, background: str) -> float:
    """Return the APCA Lc contrast (-108..+106) of foreground text on background fill."""
    def _apcaY(hexColor: str) -> float:
        r, g, b = _srgbChannels(hexColor)
        y = 0.2126729 * (r ** 2.4) + 0.7151522 * (g ** 2.4) + 0.0721750 * (b ** 2.4)
        return y + (0.022 - y) ** 1.414 if y < 0.022 else y

    yt, yb = _apcaY(foreground), _apcaY(background)
    if abs(yb - yt) < 0.0005:
        return 0.0
    if yb > yt:
        sapc = (yb ** 0.56 - yt ** 0.57) * 1.14
        return 0.0 if sapc < 0.1 else (sapc - 0.027) * 100.0
    sapc = (yb ** 0.65 - yt ** 0.62) * 1.14
    return 0.0 if sapc > -0.1 else (sapc + 0.027) * 100.0


@lru_cache(maxsize=256)
def featureTextColor(fill: str) -> str:
    """Choose the higher-contrast white or deep-ink label for an opaque six-digit RGB fill."""
    whiteContrast = abs(perceptualContrast("#ffffff", fill))
    inkContrast = abs(perceptualContrast(INK, fill))
    return "#ffffff" if whiteContrast >= inkContrast else INK
