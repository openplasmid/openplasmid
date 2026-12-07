"""Canonical JSON encoding and decoding for saved gel view settings."""

import json

from openplasmid.domain.catalogues import LadderComponent, LadderProfile, LadderRelease
from openplasmid.operations.gel import GEL_MODEL_VERSION, GelMarker, GelSettings, GelViewSettings
from openplasmid.storage.codec_helpers import (
    encodeCanonicalJson, jsonArray, jsonTexts, uniqueJsonObject,
)


def _encodeLadderRelease(release: LadderRelease) -> dict[str, object]:
    return {
        "name": release.name,
        "snapshot_sha256": release.snapshotSha256,
        "schema_version": release.schemaVersion,
        "biopython_version": release.biopythonVersion,
        "reviewed": release.reviewed,
    }


def _decodeLadderRelease(value: dict[str, object]) -> LadderRelease:
    return LadderRelease(
        name=value["name"],
        snapshotSha256=value["snapshot_sha256"],
        schemaVersion=value["schema_version"],
        biopythonVersion=value["biopython_version"],
        reviewed=value["reviewed"],
    )


def encodeGelViewDocument(view: GelViewSettings) -> dict[str, object]:
    """Build the canonical JSON dictionary for recorded gel view settings."""
    if type(view) is not GelViewSettings:
        raise TypeError("Expected recorded gel view settings.")
    marker = view.marker
    profile = marker.profile
    return {
        "model": GEL_MODEL_VERSION,
        "unit": "bp",
        "minimum_bp": view.settings.minimumBp,
        "maximum_bp": view.settings.maximumBp,
        "selected_output_key": view.selectedOutputKey,
        "marker": {
            "ladder_id": marker.ladderId,
            "release": None if marker.release is None else _encodeLadderRelease(marker.release),
            "profile": None if profile is None else {
                "name": profile.name,
                "unit": profile.unit,
                "attributions": profile.attributions,
                "components": [
                    [value.preparation, value.ordinal, value.size, value.nominalSize, value.sourceId]
                    for value in profile.components
                ],
            },
        },
    }


def encodeGelView(view: GelViewSettings) -> str:
    """Encode presentation settings separately from immutable run identity."""
    return encodeCanonicalJson(encodeGelViewDocument(view))


def decodeGelViewDocument(value: dict[str, object]) -> GelViewSettings:
    """Validate and restore recorded gel view settings from a decoded JSON dictionary."""
    if value["model"] != GEL_MODEL_VERSION or value["unit"] != "bp":
        raise ValueError("Unsupported saved gel model or unit.")
    marker = value["marker"]
    release = _decodeLadderRelease(marker["release"]) if marker["release"] is not None else None
    definition = marker["profile"]
    profile = None
    if definition is not None:
        profile = LadderProfile(
            ladderId=marker["ladder_id"],
            name=definition["name"],
            unit=definition["unit"],
            release=release,
            attributions=jsonTexts(definition["attributions"]),
            components=jsonArray(
                definition["components"],
                lambda row: LadderComponent(*jsonArray(row, lambda item: item)),
            ),
        )
    result = GelViewSettings(
        settings=GelSettings(minimumBp=value["minimum_bp"], maximumBp=value["maximum_bp"]),
        marker=GelMarker(ladderId=marker["ladder_id"], profile=profile, release=release),
        selectedOutputKey=value["selected_output_key"],
    )
    if encodeCanonicalJson(value) != encodeGelView(result):
        raise ValueError("Saved gel fields differ from their native representation.")
    return result


def decodeGelView(encoded: str) -> GelViewSettings:
    """Validate and restore a recorded gel view without resolving a live catalogue."""
    try:
        return decodeGelViewDocument(json.loads(encoded, object_pairs_hook=uniqueJsonObject))
    except (AttributeError, KeyError, TypeError, ValueError, OverflowError, RecursionError) as error:
        raise ValueError(f"Invalid saved gel view: {error}") from error
