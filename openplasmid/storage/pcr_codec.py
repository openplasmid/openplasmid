"""Encode PCR evidence independently from the simulation engine and revision payloads."""

from __future__ import annotations

from datetime import datetime, timedelta
from hashlib import sha256
import json

from openplasmid.domain.coordinates import SequenceSelection
from openplasmid.domain.fragment_annotations import FragmentFeatureMapping
from openplasmid.domain.primers import PrimerBinding, PrimerChemistry, PrimerRevision
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.operations.pcr import PcrProduct, PcrRun, PcrSettings, PcrSourceMapping, validatePcrEvidence
from openplasmid.storage.codec_helpers import (
    encodeCanonicalJson,
    jsonSegments,
    jsonTexts,
    uniqueJsonObject,
)
from openplasmid.storage.revision_codec import revisionReference


_RUN_SCHEMA = "vibegene.project.pcr.v1"
_PRIMER_SCHEMA = "vibegene.project.primer.v1"


def encodePrimerRevision(primer: PrimerRevision) -> str:
    """Serialize the immutable primer independently of its role in a run."""
    if type(primer) is not PrimerRevision:
        raise TypeError("Expected a primer revision.")
    document = {
        "schema": _PRIMER_SCHEMA,
        "primer_id": primer.primerId,
        "revision_id": primer.revisionId,
        "name": primer.name,
        "sequence": primer.sequence,
        "tail_length": primer.tailLength,
        "modifications": primer.modifications,
    }
    if primer.allowDegenerate:
        document["allow_degenerate"] = True
    return encodeCanonicalJson(document)


def decodePrimerRevision(payload: str) -> PrimerRevision:
    """Restore an exact primer revision and reject noncanonical or unknown fields."""
    try:
        value = json.loads(payload, object_pairs_hook=uniqueJsonObject)
        if value["schema"] != _PRIMER_SCHEMA:
            raise ValueError("Unsupported primer revision schema.")
        primer = PrimerRevision(
            name=value["name"], sequence=value["sequence"], tailLength=value["tail_length"],
            modifications=jsonTexts(value["modifications"]), primerId=value["primer_id"],
            revisionId=value["revision_id"],
            allowDegenerate=bool(value.get("allow_degenerate", False)),
        )
        if encodePrimerRevision(primer) != payload:
            raise ValueError("Invalid recorded primer revision.")
        return primer
    except (AttributeError, IndexError, KeyError, TypeError, ValueError, OverflowError, RecursionError) as error:
        raise ValueError(f"Invalid primer revision payload: {error}") from error


def _primerReference(primer: PrimerRevision) -> list[str]:
    return [primer.revisionId, sha256(encodePrimerRevision(primer).encode("ascii")).hexdigest()]


def _targetDocument(target: SequenceSelection | None) -> dict[str, object] | None:
    if target is None:
        return None
    document = {
        "revision_id": target.revisionId, "anchor": target.anchor, "caret": target.caret,
        "feature_id": target.featureId, "part_index": target.partIndex, "segments": target.segments,
        "whole_feature": target.wholeFeature, "strand": target.strand,
    }
    if target.retainsReverseTraversal:
        document["retains_reverse_traversal"] = True
    return document


def _readTarget(value: dict[str, object] | None) -> SequenceSelection | None:
    if value is None:
        return None
    if type(value["whole_feature"]) is not bool or (
        value["strand"] is not None and type(value["strand"]) is not int
    ):
        raise ValueError("Invalid saved PCR target flags.")
    return SequenceSelection(
        value["revision_id"], value["anchor"], value["caret"], value["feature_id"],
        value["part_index"], jsonSegments(value["segments"]), value["whole_feature"], value["strand"],
        retainsReverseTraversal=value.get("retains_reverse_traversal", False),
    )


def _settingsDocument(settings: PcrSettings) -> dict[str, object]:
    document = {
        "binding_mode": settings.bindingMode, "min_product_bp": settings.minProductBp,
        "max_product_bp": settings.maxProductBp, "max_template_bp": settings.maxTemplateBp,
        "max_bindings": settings.maxBindings, "max_pairings": settings.maxPairings,
        "max_products": settings.maxProducts,
    }
    if settings.chemistry is not None:
        chemistry = settings.chemistry
        chemDoc: dict[str, object] = {
            "monovalent_mm": chemistry.monovalentMm, "magnesium_mm": chemistry.magnesiumMm,
            "dntp_mm": chemistry.dntpMm, "primer_nm": chemistry.primerNm,
        }
        if chemistry.saltModel != "santalucia_von_ahsen":
            chemDoc["salt_model"] = chemistry.saltModel
        if chemistry.polymerasePreset != "standard":
            chemDoc["polymerase_preset"] = chemistry.polymerasePreset
        document["chemistry"] = chemDoc
    if settings.maxMismatches:
        document["max_mismatches"] = settings.maxMismatches
    if settings.minSeedBp != 10:
        document["min_seed_bp"] = settings.minSeedBp
    if settings.autoSplitTail:
        document["auto_split_tail"] = True
    if settings.allowOverlappingProducts:
        document["allow_overlapping_products"] = True
    if settings.annotatePrimers:
        document["annotate_primers"] = True
    if settings.endMode != "unknown":
        document["end_mode"] = settings.endMode
    if settings.allowStickyTemplate:
        document["allow_sticky_template"] = True
    if settings.allowDegenerate:
        document["allow_degenerate"] = True
    return document


def _readSettings(value: dict[str, object]) -> PcrSettings:
    chemistry = value.get("chemistry")
    if chemistry is not None and type(chemistry) is not dict:
        raise ValueError("Invalid recorded primer chemistry.")
    return PcrSettings(
        bindingMode=value["binding_mode"], minProductBp=value["min_product_bp"],
        maxProductBp=value["max_product_bp"], maxTemplateBp=value["max_template_bp"],
        maxBindings=value["max_bindings"], maxPairings=value["max_pairings"],
        maxProducts=value["max_products"],
        chemistry=None if chemistry is None else PrimerChemistry(
            chemistry["monovalent_mm"], chemistry["magnesium_mm"],
            chemistry["dntp_mm"], chemistry["primer_nm"],
            saltModel=chemistry.get("salt_model", "santalucia_von_ahsen"),
            polymerasePreset=chemistry.get("polymerase_preset", "standard"),
        ),
        maxMismatches=value.get("max_mismatches", 0),
        minSeedBp=value.get("min_seed_bp", 10),
        autoSplitTail=value.get("auto_split_tail", False),
        allowOverlappingProducts=value.get("allow_overlapping_products", False),
        annotatePrimers=value.get("annotate_primers", False),
        endMode=value.get("end_mode", "unknown"),
        allowStickyTemplate=value.get("allow_sticky_template", False),
        allowDegenerate=value.get("allow_degenerate", False),
    )


def _bindingDocument(binding: PrimerBinding) -> dict[str, object]:
    document: dict[str, object] = {
        "template_revision_id": binding.templateRevisionId,
        "primer_revision_id": binding.primerRevisionId, "strand": binding.strand,
        "source_segments": binding.sourceSegments, "annealing_sequence": binding.annealingSequence,
        "tail_sequence": binding.tailSequence,
    }
    if binding.mismatches:
        document["mismatches"] = binding.mismatches
    return document


def _readBinding(value: dict[str, object]) -> PrimerBinding:
    return PrimerBinding(
        value["template_revision_id"], value["primer_revision_id"], value["strand"],
        jsonSegments(value["source_segments"]), value["annealing_sequence"], value["tail_sequence"],
        mismatches=value.get("mismatches", 0),
    )


def _productDocument(product: PcrProduct, bindings: dict[PrimerBinding, int]) -> dict[str, object]:
    return {
        "operation_id": product.operationId, "output_key": product.outputKey,
        "revision": revisionReference(product.revision),
        "orientation": product.orientation, "source_segments": product.sourceSegments,
        "forward_binding": bindings[product.forwardBinding],
        "reverse_binding": bindings[product.reverseBinding],
        "source_mappings": [
            [item.role, item.sourceRevisionId, item.sourceSpan, item.productSpan, item.orientation]
            for item in product.sourceMappings
        ],
        "feature_mappings": [
            [item.featureId, item.sourceFeatureId, item.partial] for item in product.featureMappings
        ],
        "warnings": product.warnings,
    }


def _readProduct(
    value: dict[str, object], key: str, revision: SequenceRevision, bindings: tuple[PrimerBinding, ...],
) -> PcrProduct:
    if value["output_key"] != key or value["revision"] != revisionReference(revision):
        raise ValueError("A PCR output differs from its linked revision.")
    indexes = (value["forward_binding"], value["reverse_binding"])
    if any(type(index) is not int or not 0 <= index < len(bindings) for index in indexes):
        raise ValueError("A PCR output refers to an unrecorded binding.")
    forward, reverse = (bindings[index] for index in indexes)
    return PcrProduct(
        operationId=value["operation_id"], outputKey=key, revision=revision,
        orientation=value["orientation"], sourceSegments=jsonSegments(value["source_segments"]),
        forwardBinding=forward, reverseBinding=reverse,
        sourceMappings=tuple(
            PcrSourceMapping(role, source, (start, end), (productStart, productEnd), orientation)
            for role, source, (start, end), (productStart, productEnd), orientation in value["source_mappings"]
        ),
        featureMappings=tuple(FragmentFeatureMapping(*item) for item in value["feature_mappings"]),
        warnings=jsonTexts(value["warnings"]),
    )


def encodePcrRun(run: PcrRun) -> str:
    """Record exact inputs, settings, outputs and evidence without embedding revision bytes."""
    if type(run) is not PcrRun:
        raise TypeError("Expected a PCR run.")
    bindings = {binding: index for index, binding in enumerate(run.bindings)}
    return encodeCanonicalJson({
        "schema": _RUN_SCHEMA, "operation_id": run.operationId, "created_at": run.createdAt,
        "template": revisionReference(run.template),
        "forward_primer": _primerReference(run.forwardPrimer),
        "reverse_primer": _primerReference(run.reversePrimer),
        "target": _targetDocument(run.target), "settings": _settingsDocument(run.settings),
        "status": run.status, "engine_version": run.engineVersion, "assumptions": run.assumptions,
        "bindings": [_bindingDocument(item) for item in run.bindings],
        "products": [_productDocument(item, bindings) for item in run.products],
        "warnings": run.warnings,
    })


def decodePcrRun(
    payload: str, template: SequenceRevision, forwardPrimer: PrimerRevision,
    reversePrimer: PrimerRevision, outputs: tuple[tuple[str, SequenceRevision], ...], *,
    checkCompleteness: bool = False,
) -> PcrRun:
    """Check the stored links and restore the recorded result without rerunning PCR."""
    try:
        value = json.loads(payload, object_pairs_hook=uniqueJsonObject)
        if value["schema"] != _RUN_SCHEMA:
            raise ValueError("Unsupported PCR run schema.")
        if datetime.fromisoformat(value["created_at"]).utcoffset() != timedelta(0):
            raise ValueError("A PCR run requires a UTC creation time.")
        if (value["template"] != revisionReference(template)
            or value["forward_primer"] != _primerReference(forwardPrimer)
            or value["reverse_primer"] != _primerReference(reversePrimer)):
            raise ValueError("The PCR inputs differ from their linked revisions.")
        if len(value["products"]) != len(outputs):
            raise ValueError("The PCR run's output count differs from its linked revisions.")
        bindings = tuple(_readBinding(item) for item in value["bindings"])
        run = PcrRun(
            operationId=value["operation_id"], createdAt=value["created_at"], template=template,
            forwardPrimer=forwardPrimer, reversePrimer=reversePrimer, target=_readTarget(value["target"]),
            settings=_readSettings(value["settings"]), status=value["status"], bindings=bindings,
            products=tuple(
                _readProduct(item, key, revision, bindings)
                for item, (key, revision) in zip(value["products"], outputs, strict=True)
            ),
            warnings=jsonTexts(value["warnings"]), engineVersion=value["engine_version"],
            assumptions=jsonTexts(value["assumptions"]),
        )
        validatePcrEvidence(run, checkCompleteness=checkCompleteness)
        if encodePcrRun(run) != payload:
            raise ValueError("Invalid recorded PCR run fields.")
        return run
    except (AttributeError, IndexError, KeyError, TypeError, ValueError, OverflowError, RecursionError) as error:
        raise ValueError(f"Invalid PCR run payload: {error}") from error
