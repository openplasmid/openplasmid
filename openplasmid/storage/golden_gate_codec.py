"""Encode and decode reconstructable Golden Gate design snapshots in canonical JSON."""

from __future__ import annotations

import json
import math

from openplasmid.domain.golden_gate_record import (
    GoldenGateDesignPartSnapshot,
    GoldenGateDesignSnapshot,
)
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


GOLDEN_GATE_DESIGN_CODEC_SCHEMA = "openplasmid.project.golden_gate_design.v1"


def _jsonFloat(value: object) -> float:
    if type(value) not in (int, float):
        raise ValueError("Expected a numeric value in stored Golden Gate design.")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError("Expected a finite numeric value in stored Golden Gate design.")
    return result


def _encodePart(part: GoldenGateDesignPartSnapshot) -> dict[str, object]:
    return {
        "slot_ordinal": part.slotOrdinal,
        "part_id": part.partId,
        "part_role": part.partRole,
        "mode": part.mode,
        "label": part.label,
        "source_revision_id": part.sourceRevisionId,
        "circular_source": part.circularSource,
        "start": part.start,
        "end": part.end,
        "reverse_complement": part.reverseComplement,
        "selected_fragment_index": part.selectedFragmentIndex,
        "inline_sequence": part.inlineSequence,
        "left_overhang_override": part.leftOverhangOverride,
        "right_overhang_override": part.rightOverhangOverride,
        "left_fusion_mode": part.leftFusionMode,
        "right_fusion_mode": part.rightFusionMode,
        "five_prime_phosphorylated": part.fivePrimePhosphorylated,
        "stock_ng_per_ul": part.stockNgPerUl,
        "molar_concentration_um": part.molarConcentrationUm,
        "molar_ratio_override": part.molarRatioOverride,
    }


def _decodePart(raw: object) -> GoldenGateDesignPartSnapshot:
    if type(raw) is not dict:
        raise ValueError("Invalid part entry in stored Golden Gate design.")
    rawEnd = raw.get("end")
    rawFrag = raw.get("selected_fragment_index")
    rawUm = raw.get("molar_concentration_um")
    rawRatio = raw.get("molar_ratio_override")
    return GoldenGateDesignPartSnapshot(
        slotOrdinal=jsonInteger(raw.get("slot_ordinal")),
        partId=jsonIdentity(raw.get("part_id")),
        partRole=jsonText(raw.get("part_role")),  # type: ignore[arg-type]
        mode=jsonText(raw.get("mode")),
        label=jsonText(raw.get("label")),
        sourceRevisionId=jsonOptionalText(raw.get("source_revision_id")),
        circularSource=jsonBoolean(raw.get("circular_source", False)),
        start=jsonInteger(raw.get("start", 0)),
        end=jsonInteger(rawEnd) if rawEnd is not None else None,
        reverseComplement=jsonBoolean(raw.get("reverse_complement", False)),
        selectedFragmentIndex=jsonInteger(rawFrag) if rawFrag is not None else None,
        inlineSequence=jsonText(raw.get("inline_sequence", "")),
        leftOverhangOverride=jsonText(raw.get("left_overhang_override", "")),
        rightOverhangOverride=jsonText(raw.get("right_overhang_override", "")),
        leftFusionMode=jsonText(raw.get("left_fusion_mode", "auto")),
        rightFusionMode=jsonText(raw.get("right_fusion_mode", "auto")),
        fivePrimePhosphorylated=jsonText(raw.get("five_prime_phosphorylated", "auto")),
        stockNgPerUl=_jsonFloat(raw.get("stock_ng_per_ul", 25.0)),
        molarConcentrationUm=_jsonFloat(rawUm) if rawUm is not None else None,
        molarRatioOverride=_jsonFloat(rawRatio) if rawRatio is not None else None,
    )


def encodeGoldenGateDesignPayload(snapshot: GoldenGateDesignSnapshot) -> str:
    """Serialize a GoldenGateDesignSnapshot into canonical deterministic JSON."""
    if type(snapshot) is not GoldenGateDesignSnapshot:
        raise ValueError("Expected a GoldenGateDesignSnapshot.")
    payload = {
        "schema": GOLDEN_GATE_DESIGN_CODEC_SCHEMA,
        "design_id": snapshot.designId,
        "product_revision_id": snapshot.productRevisionId,
        "snapshot_version": snapshot.snapshotVersion,
        "construct_name": snapshot.constructName,
        "created_at": snapshot.createdAt,
        "enzyme_name": snapshot.enzymeName,
        "protocol_mode": snapshot.protocolMode,
        "grammar_preset": snapshot.grammarPreset,
        "circular": snapshot.circular,
        "flank_cap_bp": snapshot.flankCapBp,
        "polymerase_preset": snapshot.polymerasePreset,
        "auto_phosphorylate_adjacent_oligos": snapshot.autoPhosphorylateAdjacentOligos,
        "vector_mass_ng": snapshot.vectorMassNg,
        "reaction_volume_ul": snapshot.reactionVolumeUl,
        "screen_secondary_enzymes": list(snapshot.screenSecondaryEnzymes),
        "parts": [_encodePart(part) for part in snapshot.parts],
        "warnings": list(snapshot.warnings),
        "order_item_count": snapshot.orderItemCount,
        "junction_count": snapshot.junctionCount,
        "engine_version": snapshot.engineVersion,
        "fidelity_dataset_release": snapshot.fidelityDatasetRelease,
        "fidelity_dataset_sha256": snapshot.fidelityDatasetSha256,
        "historical_overall_fidelity": snapshot.historicalOverallFidelity,
    }
    encoded = encodeCanonicalJson(payload)
    decoded = decodeGoldenGateDesignPayload(encoded)
    if (
        decoded != snapshot
        or type(decoded.circular) is not type(snapshot.circular)
        or type(decoded.autoPhosphorylateAdjacentOligos) is not type(snapshot.autoPhosphorylateAdjacentOligos)
    ):
        raise ValueError("Golden Gate design snapshot failed strict round-trip validation.")
    return encoded


def decodeGoldenGateDesignPayload(payloadJson: str) -> GoldenGateDesignSnapshot:
    """Decode and validate a serialized GoldenGateDesignSnapshot JSON string."""
    raw = json.loads(payloadJson, object_pairs_hook=uniqueJsonObject)
    if type(raw) is not dict or raw.get("schema") != GOLDEN_GATE_DESIGN_CODEC_SCHEMA:
        raise ValueError("Unsupported or invalid Golden Gate design payload schema.")
    decodedParts = jsonArray(raw.get("parts"), _decodePart)
    rawEngineVer = raw.get("engine_version")
    rawHistFid = raw.get("historical_overall_fidelity")
    return GoldenGateDesignSnapshot(
        designId=jsonIdentity(raw.get("design_id")),
        productRevisionId=jsonIdentity(raw.get("product_revision_id")),
        snapshotVersion=jsonInteger(raw.get("snapshot_version")),
        constructName=jsonText(raw.get("construct_name")),
        createdAt=jsonText(raw.get("created_at")),
        enzymeName=jsonText(raw.get("enzyme_name")),
        protocolMode=jsonText(raw.get("protocol_mode")),
        grammarPreset=jsonText(raw.get("grammar_preset")),
        circular=jsonBoolean(raw.get("circular")),
        flankCapBp=jsonInteger(raw.get("flank_cap_bp")),
        polymerasePreset=jsonText(raw.get("polymerase_preset")),
        autoPhosphorylateAdjacentOligos=jsonBoolean(raw.get("auto_phosphorylate_adjacent_oligos", True)),
        vectorMassNg=_jsonFloat(raw.get("vector_mass_ng")),
        reactionVolumeUl=_jsonFloat(raw.get("reaction_volume_ul")),
        screenSecondaryEnzymes=jsonTexts(raw.get("screen_secondary_enzymes", [])),
        parts=decodedParts,
        warnings=jsonTexts(raw.get("warnings", [])),
        orderItemCount=jsonInteger(raw.get("order_item_count", 0)),
        junctionCount=jsonInteger(raw.get("junction_count", 0)),
        engineVersion=jsonInteger(rawEngineVer) if rawEngineVer is not None else None,
        fidelityDatasetRelease=jsonOptionalText(raw.get("fidelity_dataset_release")),
        fidelityDatasetSha256=jsonOptionalText(raw.get("fidelity_dataset_sha256")),
        historicalOverallFidelity=_jsonFloat(rawHistFid) if rawHistFid is not None else None,
    )
