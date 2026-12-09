"""Presentation colors shared by the desktop canvases and their exported figures."""

from functools import lru_cache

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


def featureColor(featureType: str) -> str:
    """Return a consistent presentation color for a feature type."""
    return FEATURE_COLORS.get(featureType, DEFAULT_FEATURE_COLOR)


def annotationColor(feature: SequenceFeature) -> str:
    """Prefer the local override, then ApE's color for the annotated strand."""
    if isFeatureColor(feature.color):
        return feature.color
    forward = next(iter(feature.qualifierValues("ApEinfo_fwdcolor")), None)
    reverse = next(iter(feature.qualifierValues("ApEinfo_revcolor")), None)
    imported = {1: forward, -1: reverse}.get(feature.strand, forward if forward == reverse else None)
    return imported if isFeatureColor(imported) else featureColor(mapFeatureType(feature))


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
