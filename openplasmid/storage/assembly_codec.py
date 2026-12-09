"""Encode circular and linear assembly runs independently from the engine and revision payloads."""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timedelta
import json
from typing import Literal

from openplasmid.domain.fragment_annotations import AssemblyFeatureMapping
from openplasmid.domain.fragments import FragmentEnd
from openplasmid.domain.provenance import OutputReference
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.operations.assembly import (
    AssemblyInputSpec,
    AssemblyOrientation,
    AssemblyPlan,
    AssemblyRole,
    AssemblyRun,
    AssemblySegmentMapping,
    JunctionEvaluation,
)
from openplasmid.storage.codec_helpers import (
    encodeCanonicalJson,
    jsonArray,
    jsonBoolean,
    jsonIdentity,
    jsonInteger,
    jsonSpan,
    jsonText,
    uniqueJsonObject,
)
from openplasmid.storage.revision_codec import revisionReference


ASSEMBLY_CODEC_SCHEMA = "vibegene.project.assembly.v1"


@dataclass(frozen=True, slots=True)
class StoredAssemblyInput:
    """One ordered input row loaded from the project's assembly_inputs table."""

    inputOrdinal: int
    occurrenceId: str
    role: AssemblyRole
    inputRevision: SequenceRevision
    orientation: Literal[1, -1]
    preparationReference: OutputReference | None


def _encodeOutputReference(reference: OutputReference | None) -> list[str] | None:
    if reference is None:
        return None
    return [reference.operationId, reference.outputKey]


def _decodeOutputReference(value: object) -> OutputReference | None:
    if value is None:
        return None
    match value:
        case [operationId, outputKey]:
            return OutputReference(jsonIdentity(operationId), jsonIdentity(outputKey))
    raise ValueError("Invalid output reference in the assembly result.")


def _encodeEnd(end: FragmentEnd | None) -> dict[str, object] | None:
    if end is None:
        return None
    return {
        "kind": end.kind,
        "overhang_sequence": end.overhangSequence,
        "protruding_strand": end.protrudingStrand,
        "five_prime_chemistry": end.fivePrimeChemistry,
        "three_prime_chemistry": end.threePrimeChemistry,
    }


def _decodeEnd(value: object) -> FragmentEnd | None:
    if value is None:
        return None
    if type(value) is not dict:
        raise ValueError("Expected an end descriptor object in the assembly result.")
    strand = value["protruding_strand"]
    if strand is not None and type(strand) is not int:
        raise ValueError("Invalid protruding strand in the assembly result.")
    return FragmentEnd(
        kind=jsonText(value["kind"]),
        overhangSequence=jsonText(value["overhang_sequence"]),
        protrudingStrand=strand,
        fivePrimeChemistry=jsonText(value["five_prime_chemistry"]),
        threePrimeChemistry=jsonText(value["three_prime_chemistry"]),
    )


def _encodeOccurrence(spec: AssemblyInputSpec) -> dict[str, object]:
    return {
        "occurrence_id": spec.occurrenceId,
        "role": spec.role,
        "orientation": spec.orientation,
        "input_revision": revisionReference(spec.inputRevision),
        "source_revision_id": spec.sourceRevisionId,
        "output_reference": _encodeOutputReference(spec.outputReference),
        "source_origin_offsets": list(spec.sourceOriginOffsets),
    }


def _decodeOccurrence(
    value: object, stored: StoredAssemblyInput, expectedOrdinal: int,
) -> AssemblyInputSpec:
    if type(value) is not dict:
        raise ValueError("Expected an occurrence object in the assembly result.")
    if stored.inputOrdinal != expectedOrdinal:
        raise ValueError("Invalid assembly input ordinal sequence.")
    occurrenceId = jsonIdentity(value["occurrence_id"])
    role = jsonText(value["role"])
    orientation: AssemblyOrientation = jsonText(value["orientation"])  # type: ignore[assignment]
    if orientation not in ("forward", "reverse"):
        raise ValueError("Invalid assembly occurrence orientation.")
    expectedOrientation: Literal[1, -1] = 1 if orientation == "forward" else -1
    outputReference = _decodeOutputReference(value["output_reference"])
    if (
        stored.occurrenceId != occurrenceId
        or stored.role != role
        or stored.orientation != expectedOrientation
        or stored.preparationReference != outputReference
        or value["input_revision"] != revisionReference(stored.inputRevision)
    ):
        raise ValueError(
            f"Assembly occurrence {occurrenceId!r} differs from its stored input row."
        )
    if stored.inputRevision.outputReference != outputReference:
        raise ValueError(
            f"Assembly occurrence {occurrenceId!r} conflicts with its input revision output reference."
        )
    return AssemblyInputSpec(
        occurrenceId=occurrenceId,
        role=role,  # type: ignore[arg-type]
        orientation=orientation,
        inputRevision=stored.inputRevision,
        sourceRevisionId=jsonIdentity(value["source_revision_id"]),
        outputReference=outputReference,
        sourceOriginOffsets=jsonArray(value["source_origin_offsets"], jsonInteger),
    )


def _encodeJunction(junction: JunctionEvaluation) -> dict[str, object]:
    return {
        "index": junction.index,
        "left_occurrence_id": junction.leftOccurrenceId,
        "right_occurrence_id": junction.rightOccurrenceId,
        "closes_circle": junction.closesCircle,
        "status": junction.status,
        "left_end": _encodeEnd(junction.leftEnd),
        "right_end": _encodeEnd(junction.rightEnd),
        "kind": junction.kind,
        "reason": junction.reason,
        "alternate_orientation_compatible": junction.alternateOrientationCompatible,
        "junction_boundary": junction.junctionBoundary,
        "flank_left": junction.flankLeft,
        "flank_right": junction.flankRight,
    }


def _decodeJunction(value: object) -> JunctionEvaluation:
    if type(value) is not dict:
        raise ValueError("Expected a junction object in the assembly result.")
    boundary = value["junction_boundary"]
    if boundary is not None and type(boundary) is not int:
        raise ValueError("Invalid junction boundary in the assembly result.")
    return JunctionEvaluation(
        index=jsonInteger(value["index"]),
        leftOccurrenceId=jsonIdentity(value["left_occurrence_id"]),
        rightOccurrenceId=jsonIdentity(value["right_occurrence_id"]),
        closesCircle=jsonBoolean(value["closes_circle"]),
        status=jsonText(value["status"]),  # type: ignore[arg-type]
        leftEnd=_decodeEnd(value["left_end"]),
        rightEnd=_decodeEnd(value["right_end"]),
        kind=jsonText(value["kind"]),  # type: ignore[arg-type]
        reason=jsonText(value["reason"]),
        alternateOrientationCompatible=jsonBoolean(value["alternate_orientation_compatible"]),
        junctionBoundary=boundary,
        flankLeft=jsonText(value["flank_left"]),
        flankRight=jsonText(value["flank_right"]),
    )


def _encodeSegmentMapping(mapping: AssemblySegmentMapping) -> list[object]:
    return [
        mapping.occurrenceId,
        mapping.inputRevisionId,
        mapping.sourceRevisionId,
        mapping.orientation,
        list(mapping.sourceSpan),
        list(mapping.productSpan),
    ]


def _decodeSegmentMapping(value: object) -> AssemblySegmentMapping:
    match value:
        case [occId, inputRevId, sourceRevId, orientation, sourceSpan, productSpan]:
            return AssemblySegmentMapping(
                occurrenceId=jsonIdentity(occId),
                inputRevisionId=jsonIdentity(inputRevId),
                sourceRevisionId=jsonIdentity(sourceRevId),
                orientation=jsonInteger(orientation),  # type: ignore[arg-type]
                sourceSpan=jsonSpan(sourceSpan),
                productSpan=jsonSpan(productSpan),
            )
    raise ValueError("Invalid assembly segment mapping.")


def _encodeFeatureMapping(mapping: AssemblyFeatureMapping) -> list[object]:
    return [
        mapping.featureId,
        mapping.occurrenceId,
        mapping.inputRevisionId,
        mapping.sourceFeatureId,
        mapping.partial,
    ]


def _decodeFeatureMapping(value: object) -> AssemblyFeatureMapping:
    match value:
        case [featureId, occId, inputRevId, sourceFeatureId, partial]:
            return AssemblyFeatureMapping(
                featureId=jsonIdentity(featureId),
                occurrenceId=jsonIdentity(occId),
                inputRevisionId=jsonIdentity(inputRevId),
                sourceFeatureId=jsonIdentity(sourceFeatureId),
                partial=jsonBoolean(partial),
            )
    raise ValueError("Invalid assembly feature mapping.")


def encodeAssemblyRun(run: AssemblyRun) -> str:
    """Serialize exact assembly plan, junctions, mappings, and revision references."""
    if type(run) is not AssemblyRun:
        raise TypeError("Expected an AssemblyRun.")
    document = {
        "schema": ASSEMBLY_CODEC_SCHEMA,
        "operation_id": run.operationId,
        "output_key": run.outputKey,
        "created_at": run.createdAt,
        "engine_version": run.engineVersion,
        "status": run.status,
        "plan": {
            "target_topology": run.plan.targetTopology,
            "origin_convention": run.plan.originConvention,
            "model_version": run.plan.modelVersion,
            "occurrences": [_encodeOccurrence(spec) for spec in run.plan.occurrences],
        },
        "junctions": [_encodeJunction(junction) for junction in run.junctions],
        "product": None if run.product is None else revisionReference(run.product),
        "origin_offset": run.originOffset,
        "segment_mappings": [_encodeSegmentMapping(item) for item in run.segmentMappings],
        "feature_mappings": [_encodeFeatureMapping(item) for item in run.featureMappings],
        "warnings": list(run.warnings),
    }
    return encodeCanonicalJson(document)


def _validateCompletedRun(run: AssemblyRun) -> None:
    product = run.product
    if product is None:
        raise ValueError("A completed assembly run requires a product revision.")
    expectedReference = OutputReference(run.operationId, run.outputKey)
    if (
        product.outputReference != expectedReference
        or product.topology != run.plan.targetTopology
        or product.sourceArtifactId is not None
    ):
        raise ValueError("The assembled product revision has invalid provenance or topology.")
    inputRecordIds = {spec.inputRevision.recordId for spec in run.plan.occurrences}
    if product.recordId in inputRecordIds:
        raise ValueError("The assembled product record ID conflicts with an input record.")

    byOccurrence = {spec.occurrenceId: spec for spec in run.plan.occurrences}
    productLength = len(product)
    covered = 0
    for mapping in sorted(run.segmentMappings, key=lambda item: item.productSpan[0]):
        spec = byOccurrence.get(mapping.occurrenceId)
        if spec is None:
            raise ValueError(f"Segment mapping refers to unknown occurrence {mapping.occurrenceId!r}.")
        expectedOrientation = 1 if spec.orientation == "forward" else -1
        if (
            mapping.inputRevisionId != spec.inputRevision.revisionId
            or mapping.sourceRevisionId != spec.sourceRevisionId
            or mapping.orientation != expectedOrientation
            or mapping.sourceSpan[1] > len(spec.inputRevision)
            or mapping.productSpan[1] > productLength
        ):
            raise ValueError("Assembly segment mapping conflicts with its input or product bounds.")
        if mapping.productSpan[0] != covered:
            raise ValueError("Assembly segment mappings do not contiguously partition the product.")
        covered = mapping.productSpan[1]
    if covered != productLength:
        raise ValueError(
            f"Assembly segment mappings do not cover the full {run.plan.targetTopology} product."
        )

    featuresByOccurrence = {
        spec.occurrenceId: {feature.featureId for feature in spec.inputRevision.features}
        for spec in run.plan.occurrences
    }
    productFeatures = {feature.featureId for feature in product.features}
    for featureMapping in run.featureMappings:
        spec = byOccurrence.get(featureMapping.occurrenceId)
        if (
            spec is None
            or featureMapping.inputRevisionId != spec.inputRevision.revisionId
            or featureMapping.sourceFeatureId not in featuresByOccurrence[featureMapping.occurrenceId]
            or featureMapping.featureId not in productFeatures
        ):
            raise ValueError("Assembly feature mapping refers to an unknown input or product feature.")


def decodeAssemblyRun(
    encoded: str,
    inputs: tuple[StoredAssemblyInput, ...],
    outputs: tuple[tuple[str, SequenceRevision], ...],
) -> AssemblyRun:
    """Restore a recorded assembly run and verify every linked input and output row."""
    try:
        value = json.loads(jsonText(encoded), object_pairs_hook=uniqueJsonObject)
        if type(value) is not dict or value.get("schema") != ASSEMBLY_CODEC_SCHEMA:
            raise ValueError("Unsupported assembly result schema.")
        createdAt = jsonIdentity(value["created_at"])
        if datetime.fromisoformat(createdAt).utcoffset() != timedelta(0):
            raise ValueError("An assembly run requires a UTC creation time.")
        planDoc = value["plan"]
        if type(planDoc) is not dict or type(planDoc.get("occurrences")) is not list:
            raise ValueError("Invalid assembly plan document.")
        rawOccurrences = planDoc["occurrences"]
        if len(rawOccurrences) != len(inputs):
            raise ValueError("Assembly input row count differs from the recorded plan.")
        occurrences = tuple(
            _decodeOccurrence(item, stored, ordinal)
            for ordinal, (item, stored) in enumerate(zip(rawOccurrences, inputs, strict=True), start=1)
        )
        plan = AssemblyPlan(
            occurrences=occurrences,
            targetTopology=jsonText(planDoc["target_topology"]),  # type: ignore[arg-type]
            originConvention=jsonIdentity(planDoc["origin_convention"]),
            modelVersion=jsonIdentity(planDoc["model_version"]),
        )
        status = jsonText(value["status"])
        outputKey = jsonIdentity(value["output_key"])
        product: SequenceRevision | None = None
        if status == "completed":
            if len(outputs) != 1:
                raise ValueError("A completed assembly run requires exactly one linked output.")
            linkedKey, linkedRevision = outputs[0]
            if linkedKey != outputKey or value["product"] != revisionReference(linkedRevision):
                raise ValueError("The assembly output differs from its linked revision.")
            product = linkedRevision
        else:
            if outputs or value["product"] is not None:
                raise ValueError("A non-completed assembly run cannot have linked outputs.")

        originOffset = value["origin_offset"]
        if originOffset is not None and type(originOffset) is not int:
            raise ValueError("Invalid assembly origin offset.")

        run = AssemblyRun(
            operationId=jsonIdentity(value["operation_id"]),
            outputKey=outputKey,
            plan=plan,
            status=status,  # type: ignore[arg-type]
            junctions=jsonArray(value["junctions"], _decodeJunction),
            product=product,
            originOffset=originOffset,
            segmentMappings=jsonArray(value["segment_mappings"], _decodeSegmentMapping),
            featureMappings=jsonArray(value["feature_mappings"], _decodeFeatureMapping),
            warnings=jsonArray(value["warnings"], jsonText),
            engineVersion=jsonInteger(value["engine_version"]),
            createdAt=createdAt,
        )
        if run.status == "completed":
            _validateCompletedRun(run)
        if encodeAssemblyRun(run) != encoded:
            raise ValueError("Assembly result fields differ from the native representation.")
        return run
    except (ValueError, TypeError, KeyError, IndexError, AttributeError, RecursionError) as error:
        raise ValueError(f"Invalid assembly result: {error}") from error
