"""Presentation colors shared by the desktop canvases and their exported figures."""

from functools import lru_cache

from openplasmid.domain.features import SequenceFeature, isFeatureColor
from openplasmid.domain.map_features import mapFeatureType


CANVAS = "#ffffff"
SURFACE = "#f1f5f9"
INSPECTOR = "#f8fafc"
LINE = "#cbd5e1"
INK = "#0f172a"
MUTED = "#475569"
ACCENT = "#0f62fe"
ACCENT_INK = "#0353e9"
SELECTION = "#dbeafe"
AMBER = "#b45309"
AMBER_SOFT = "#fef6e7"
GREEN = "#0891b2"
RED = "#e11d48"

BASE_COLORS = {
    "A": "#0891b2", "C": "#0f62fe", "G": "#334155", "T": "#e11d48", "U": "#e11d48",
}
COMPLEMENT_BASE_COLORS = {
    "A": "#38a9c4", "C": "#558eff", "G": "#64748b", "T": "#ec5f7e", "U": "#ec5f7e",
}

FEATURE_COLORS: dict[str, str] = {
    "source": "#e8effa",
    "CDS": "#4f46e5",
    "gene": "#2563eb",
    "promoter": "#7c3aed",
    "enhancer": "#0891b2",
    "regulatory": "#0e7490",
    "rep_origin": "#0284c7",
    "polyA_signal": "#e11d48",
    "terminator": "#e11d48",
    "protein_bind": "#0369a1",
    "primer_bind": "#6366f1",
    "misc_feature": "#f43f5e",
    "misc_binding": "#0284c7",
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
GEL_BAND_LEADER = "#64748b"

MAP_LEADER = "#64748b"
MAP_BACKBONE = "#475569"
MAP_RULER = "#cbd5e1"
MAP_TICK = "#64748b"
MAP_TRANSLATION_LINE = "#3b82f6"
MAP_TRANSLATION_ARROW = "#bfdbfe"

ROW_DIVIDER = "#e2e8f0"
SELECTION_RULE = "#3b82f6"
OVERVIEW_TICK = "#94a3b8"
PCR_FWD_ACCENT = "#047857"
PCR_FWD_BORDER = "#065f46"
PCR_FWD_SOFT = "#ecfdf5"
PCR_REV_ACCENT = "#c2410c"
PCR_REV_BORDER = "#9a3412"
PCR_REV_SOFT = "#fff7ed"
PCR_PICKED_FILL = {1: "#a7f3d0", -1: "#fde082"}
PCR_EDITED_FILL = {1: "#dcfce7", -1: "#fef3c7"}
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
    if feature.color:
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
    r, g, b = (int(fill[offset:offset + 2], 16) for offset in (1, 3, 5))
    return f"#{int(r * 0.78):02x}{int(g * 0.78):02x}{int(b * 0.78):02x}"


@lru_cache(maxsize=256)
def featureTextColor(fill: str) -> str:
    """Choose the higher-contrast white or deep-ink label for an opaque six-digit RGB fill."""
    def _luminance(hexColor: str) -> float:
        channels = (int(hexColor[offset:offset + 2], 16) / 255 for offset in (1, 3, 5))
        linear = (
            value / 12.92 if value <= 0.04045 else ((value + 0.055) / 1.055) ** 2.4
            for value in channels
        )
        return sum(value * weight for value, weight in zip(linear, (0.2126, 0.7152, 0.0722)))

    luminance = _luminance(fill)
    inkLuminance = _luminance(INK)
    whiteContrast = 1.05 / (luminance + 0.05)
    inkContrast = (max(luminance, inkLuminance) + 0.05) / (min(luminance, inkLuminance) + 0.05)
    return "#ffffff" if whiteContrast >= inkContrast else INK
