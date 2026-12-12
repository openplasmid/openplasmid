"""Encode and decode reconstructable Gibson design snapshots in canonical JSON."""

from __future__ import annotations

import json
import math

from openplasmid.domain.gibson_record import GibsonDesignPartSnapshot, GibsonDesignSnapshot
from openplasmid.storage.codec_helpers import (
    encodeCanonicalJson,
    jsonArray,
    jsonBoolean,
    jsonIdentity,
    jsonInteger,
    jsonOptionalText,
    jsonText,
    jsonTexts,
    uniqueJsonObject,
)


GIBSON_DESIGN_CODEC_SCHEMA = "openplasmid.project.gibson_design.v1"


def _jsonFloat(value: object) -> float:
    if type(value) not in (int, float):
        raise ValueError("Expected a numeric value in stored Gibson design.")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError("Expected a finite numeric value in stored Gibson design.")
    return result


def _encodePart(part: GibsonDesignPartSnapshot) -> dict[str, object]:
    return {
        "part_id": part.partId,
        "mode": part.mode,
        "label": part.label,
        "source_revision_id": part.sourceRevisionId,
        "orientation": part.orientation,
        "enzyme_names": list(part.enzymeNames),
        "digest_fragment_index": part.digestFragmentIndex,
        "site_policy": part.sitePolicy,
        "target_start": part.targetStart,
        "target_end": part.targetEnd,
        "homology_mode": part.homologyMode,
        "bridge_payload": part.bridgePayload,
    }


def _decodePart(raw: object) -> GibsonDesignPartSnapshot:
    if type(raw) is not dict:
        raise ValueError("Invalid part entry in stored Gibson design.")
    tStart = raw.get("target_start")
    tEnd = raw.get("target_end")
    return GibsonDesignPartSnapshot(
        partId=jsonIdentity(raw.get("part_id")),
        mode=jsonText(raw.get("mode")),
        label=jsonText(raw.get("label")),
        sourceRevisionId=jsonOptionalText(raw.get("source_revision_id")),
        orientation=jsonText(raw.get("orientation")),
        enzymeNames=jsonTexts(raw.get("enzyme_names", [])),
        digestFragmentIndex=jsonInteger(raw.get("digest_fragment_index", 0)),
        sitePolicy=jsonText(raw.get("site_policy", "regenerate")),
        targetStart=jsonInteger(tStart) if tStart is not None else None,
        targetEnd=jsonInteger(tEnd) if tEnd is not None else None,
        homologyMode=jsonText(raw.get("homology_mode", "append_for_synthesis")),
        bridgePayload=jsonText(raw.get("bridge_payload", "")),
    )


def _decodeSpacer(raw: object) -> tuple[str, str, str]:
    match raw:
        case [leftId, rightId, bases]:
            return jsonIdentity(leftId), jsonIdentity(rightId), jsonText(bases)
    raise ValueError("Invalid spacer tuple in stored Gibson design.")


def _decodeNamedFloat(raw: object) -> tuple[str, float]:
    match raw:
        case [partId, value]:
            return jsonIdentity(partId), _jsonFloat(value)
    raise ValueError("Invalid part float pair in stored Gibson design.")


def encodeGibsonDesignPayload(snapshot: GibsonDesignSnapshot) -> str:
    """Serialize a GibsonDesignSnapshot into canonical deterministic JSON."""
    if type(snapshot) is not GibsonDesignSnapshot:
        raise ValueError("Expected a GibsonDesignSnapshot.")
    payload = {
        "schema": GIBSON_DESIGN_CODEC_SCHEMA,
        "design_id": snapshot.designId,
        "product_revision_id": snapshot.productRevisionId,
        "construct_name": snapshot.constructName,
        "created_at": snapshot.createdAt,
        "target_topology": snapshot.targetTopology,
        "kit": snapshot.kit,
        "polymerase_preset": snapshot.polymerasePreset,
        "min_overlap_bp": snapshot.minOverlapBp,
        "max_overlap_bp": snapshot.maxOverlapBp,
        "target_overlap_tm_c": snapshot.targetOverlapTmC,
        "design_sanger_primers": snapshot.designSangerPrimers,
        "annotate_junctions": snapshot.annotateJunctions,
        "vector_mass_ng": snapshot.vectorMassNg,
        "reaction_volume_ul": snapshot.reactionVolumeUl,
        "global_insert_ratio": snapshot.globalInsertRatio,
        "parts": [_encodePart(p) for p in snapshot.parts],
        "spacers": [[l, r, b] for l, r, b in snapshot.spacers],
        "part_stocks": [[pid, v] for pid, v in snapshot.partStocks],
        "part_ratios": [[pid, v] for pid, v in snapshot.partRatios],
        "warnings": list(snapshot.warnings),
        "primer_count": snapshot.primerCount,
        "junction_count": snapshot.junctionCount,
    }
    encoded = encodeCanonicalJson(payload)
    decoded = decodeGibsonDesignPayload(encoded)
    if decoded != snapshot or type(decoded.designSangerPrimers) is not type(snapshot.designSangerPrimers) or type(decoded.annotateJunctions) is not type(snapshot.annotateJunctions):
        raise ValueError("Gibson design snapshot failed strict round-trip validation.")
    return encoded


def decodeGibsonDesignPayload(payloadJson: str) -> GibsonDesignSnapshot:
    """Decode and validate a serialized GibsonDesignSnapshot JSON string."""
    raw = json.loads(payloadJson, object_pairs_hook=uniqueJsonObject)
    if type(raw) is not dict or raw.get("schema") != GIBSON_DESIGN_CODEC_SCHEMA:
        raise ValueError("Unsupported or invalid Gibson design payload schema.")
    globalRatioRaw = raw.get("global_insert_ratio")
    return GibsonDesignSnapshot(
        designId=jsonIdentity(raw.get("design_id")),
        productRevisionId=jsonIdentity(raw.get("product_revision_id")),
        constructName=jsonText(raw.get("construct_name")),
        createdAt=jsonText(raw.get("created_at")),
        targetTopology=jsonText(raw.get("target_topology")),
        kit=jsonText(raw.get("kit")),
        polymerasePreset=jsonText(raw.get("polymerase_preset")),
        minOverlapBp=jsonInteger(raw.get("min_overlap_bp")),
        maxOverlapBp=jsonInteger(raw.get("max_overlap_bp")),
        targetOverlapTmC=_jsonFloat(raw.get("target_overlap_tm_c")),
        designSangerPrimers=jsonBoolean(raw.get("design_sanger_primers")),
        annotateJunctions=jsonBoolean(raw.get("annotate_junctions")),
        vectorMassNg=_jsonFloat(raw.get("vector_mass_ng")),
        reactionVolumeUl=_jsonFloat(raw.get("reaction_volume_ul")),
        globalInsertRatio=_jsonFloat(globalRatioRaw) if globalRatioRaw is not None else None,
        parts=jsonArray(raw.get("parts"), _decodePart),
        spacers=jsonArray(raw.get("spacers", []), _decodeSpacer),
        partStocks=jsonArray(raw.get("part_stocks", []), _decodeNamedFloat),
        partRatios=jsonArray(raw.get("part_ratios", []), _decodeNamedFloat),
        warnings=jsonTexts(raw.get("warnings", [])),
        primerCount=jsonInteger(raw.get("primer_count", 0)),
        junctionCount=jsonInteger(raw.get("junction_count", 0)),
    )
