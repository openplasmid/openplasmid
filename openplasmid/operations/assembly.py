"""Evaluate circular DNA ligation plans and build verified assembled constructs."""

from collections.abc import Sequence
from dataclasses import dataclass, replace
from datetime import datetime, timezone
import json
import re
from typing import Literal
from uuid import NAMESPACE_URL, uuid4, uuid5

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.fragment_annotations import (
    AssemblyFeatureMapping,
    AssemblyOccurrencePlacement,
    mapAssemblyAnnotations,
)
from openplasmid.domain.fragments import DuplexGeometry, FragmentEnd, FragmentSpan
from openplasmid.domain.provenance import OutputReference
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.domain.validation import DEFINITE_DNA_BASES, isValidIdentity, validateSpan
from openplasmid.operations.conversion import reverseComplementBases


ASSEMBLY_ENGINE_VERSION = 2
ASSEMBLY_MODEL_VERSION = "ideal-ligation-v1"
ASSEMBLY_ORIGIN_CONVENTION = "preserve-backbone-origin"
DEFAULT_ASSEMBLY_OUTPUT_KEY = "construct-1"

_FLANK_WIDTH = 24
_END_LABELS = {
    "blunt": "blunt end",
    "5-prime-overhang": "5′ overhang",
    "3-prime-overhang": "3′ overhang",
    "unknown": "unknown end",
}

AssemblyRole = Literal["backbone", "insert"]
AssemblyOrientation = Literal["forward", "reverse"]
AssemblyTargetTopology = Literal["circular"]
JunctionStatus = Literal["compatible", "incompatible", "unsupported", "incomplete"]
JunctionKind = Literal["cohesive", "blunt", "none"]
AssemblyStatus = Literal["completed", "incompatible", "unsupported", "incomplete"]
AssemblySlotInput = tuple[str, str, SequenceRevision | None, AssemblyOrientation]


def _derivedId(*parts: str) -> str:
    return str(uuid5(NAMESPACE_URL, json.dumps(["vibegene.assembly", *parts], ensure_ascii=True)))


@dataclass(frozen=True, slots=True)
class AssemblyInputSpec:
    """One pinned DNA occurrence in an ordered circular assembly plan."""

    occurrenceId: str
    role: AssemblyRole
    orientation: AssemblyOrientation
    inputRevision: SequenceRevision
    sourceRevisionId: str
    outputReference: OutputReference | None = None
    sourceOriginOffsets: tuple[int, ...] = ()

    def __post_init__(self) -> None:
        if not isValidIdentity(self.occurrenceId):
            raise ValueError("An assembly occurrence requires a nonblank occurrenceId.")
        if not isValidIdentity(self.sourceRevisionId):
            raise ValueError("An assembly occurrence requires a nonblank sourceRevisionId.")
        if self.role not in ("backbone", "insert"):
            raise ValueError("An assembly occurrence role must be 'backbone' or 'insert'.")
        if self.orientation not in ("forward", "reverse"):
            raise ValueError("An assembly occurrence orientation must be 'forward' or 'reverse'.")
        if not isinstance(self.inputRevision, SequenceRevision):
            raise ValueError("An assembly occurrence requires a SequenceRevision input.")
        if not isAssemblySource(self.inputRevision):
            raise ValueError(
                "An assembly occurrence requires DNA that is linear or has unspecified topology."
            )
        if self.outputReference is not None and type(self.outputReference) is not OutputReference:
            raise ValueError("An assembly outputReference must be an OutputReference or None.")
        if type(self.sourceOriginOffsets) is not tuple or any(
            type(offset) is not int or not 0 <= offset < len(self.inputRevision)
            for offset in self.sourceOriginOffsets
        ):
            raise ValueError(
                "sourceOriginOffsets must be a tuple of valid zero-based input indices."
            )


@dataclass(frozen=True, slots=True)
class AssemblyPlan:
    """An ordered circular plan of one backbone followed by one or more inserts."""

    occurrences: tuple[AssemblyInputSpec, ...]
    targetTopology: AssemblyTargetTopology = "circular"
    originConvention: str = ASSEMBLY_ORIGIN_CONVENTION
    modelVersion: str = ASSEMBLY_MODEL_VERSION

    def __post_init__(self) -> None:
        if (
            type(self.occurrences) is not tuple
            or len(self.occurrences) < 2
            or any(not isinstance(item, AssemblyInputSpec) for item in self.occurrences)
        ):
            raise ValueError("An assembly plan requires a backbone and at least one insert.")
        if self.occurrences[0].role != "backbone" or any(
            item.role != "insert" for item in self.occurrences[1:]
        ):
            raise ValueError(
                "An assembly plan must start with one backbone followed by insert occurrences."
            )
        occurrenceIds = {item.occurrenceId for item in self.occurrences}
        if len(occurrenceIds) != len(self.occurrences):
            raise ValueError("Assembly occurrences must have distinct occurrenceIds.")
        if self.targetTopology != "circular":
            raise ValueError("Only circular target topology is supported by ideal ligation.")
        if not isValidIdentity(self.originConvention) or not isValidIdentity(self.modelVersion):
            raise ValueError("Assembly originConvention and modelVersion must be nonblank.")

    @property
    def backbone(self) -> AssemblyInputSpec:
        return self.occurrences[0]

    @property
    def inserts(self) -> tuple[AssemblyInputSpec, ...]:
        return self.occurrences[1:]


@dataclass(frozen=True, slots=True)
class JunctionEvaluation:
    """Compatibility assessment and optional assembled coordinates for one circular junction."""

    index: int
    leftOccurrenceId: str
    rightOccurrenceId: str
    closesCircle: bool
    status: JunctionStatus
    leftEnd: FragmentEnd | None
    rightEnd: FragmentEnd | None
    kind: JunctionKind
    reason: str
    alternateOrientationCompatible: bool = False
    junctionBoundary: int | None = None
    flankLeft: str = ""
    flankRight: str = ""

    def __post_init__(self) -> None:
        if type(self.index) is not int or self.index < 1:
            raise ValueError("A junction index must be a positive one-based integer.")
        if not isValidIdentity(self.leftOccurrenceId) or not isValidIdentity(self.rightOccurrenceId):
            raise ValueError("A junction evaluation requires valid occurrence IDs.")
        if type(self.closesCircle) is not bool:
            raise ValueError("closesCircle must be a boolean.")
        if self.status not in ("compatible", "incompatible", "unsupported", "incomplete"):
            raise ValueError(f"Unsupported junction status: {self.status!r}.")
        if self.leftEnd is not None and not isinstance(self.leftEnd, FragmentEnd):
            raise ValueError("leftEnd must be a FragmentEnd or None.")
        if self.rightEnd is not None and not isinstance(self.rightEnd, FragmentEnd):
            raise ValueError("rightEnd must be a FragmentEnd or None.")
        if self.kind not in ("cohesive", "blunt", "none"):
            raise ValueError(f"Unsupported junction kind: {self.kind!r}.")
        if type(self.reason) is not str or not self.reason.strip():
            raise ValueError("A junction evaluation requires a nonblank reason.")
        if type(self.alternateOrientationCompatible) is not bool:
            raise ValueError("alternateOrientationCompatible must be a boolean.")
        if self.junctionBoundary is not None and (
            type(self.junctionBoundary) is not int or self.junctionBoundary < 0
        ):
            raise ValueError("junctionBoundary must be a nonnegative integer or None.")
        if type(self.flankLeft) is not str or type(self.flankRight) is not str:
            raise ValueError("Junction flanks must be strings.")


@dataclass(frozen=True, slots=True)
class AssemblySegmentMapping:
    """Map one half-open input span onto a half-open span of the rotated circular product."""

    occurrenceId: str
    inputRevisionId: str
    sourceRevisionId: str
    orientation: Literal[1, -1]
    sourceSpan: tuple[int, int]
    productSpan: tuple[int, int]

    def __post_init__(self) -> None:
        if any(
            not isValidIdentity(value)
            for value in (self.occurrenceId, self.inputRevisionId, self.sourceRevisionId)
        ):
            raise ValueError("An assembly segment mapping requires valid identities.")
        if type(self.orientation) is not int or self.orientation not in (1, -1):
            raise ValueError("An assembly segment orientation must be +1 or -1.")
        validateSpan(self.sourceSpan, "sourceSpan must be a nonempty zero-based half-open integer tuple.")
        validateSpan(self.productSpan, "productSpan must be a nonempty zero-based half-open integer tuple.")
        if self.sourceSpan[1] - self.sourceSpan[0] != self.productSpan[1] - self.productSpan[0]:
            raise ValueError("sourceSpan and productSpan must have identical lengths.")


@dataclass(frozen=True, slots=True)
class AssemblyRun:
    """Recorded evaluation and optional circular product for one assembly plan."""

    operationId: str
    outputKey: str
    plan: AssemblyPlan
    status: AssemblyStatus
    junctions: tuple[JunctionEvaluation, ...]
    product: SequenceRevision | None
    originOffset: int | None
    segmentMappings: tuple[AssemblySegmentMapping, ...]
    featureMappings: tuple[AssemblyFeatureMapping, ...]
    warnings: tuple[str, ...]
    engineVersion: int = ASSEMBLY_ENGINE_VERSION
    createdAt: str = ""

    def __post_init__(self) -> None:
        if not isValidIdentity(self.operationId) or not isValidIdentity(self.outputKey):
            raise ValueError("An assembly run requires valid operationId and outputKey.")
        if not isinstance(self.plan, AssemblyPlan):
            raise ValueError("An assembly run requires an AssemblyPlan.")
        if self.status not in ("completed", "incompatible", "unsupported", "incomplete"):
            raise ValueError(f"Unsupported assembly status: {self.status!r}.")
        if type(self.junctions) is not tuple or any(
            not isinstance(item, JunctionEvaluation) for item in self.junctions
        ):
            raise ValueError("Assembly junctions must be a tuple of JunctionEvaluation values.")
        if type(self.segmentMappings) is not tuple or any(
            not isinstance(item, AssemblySegmentMapping) for item in self.segmentMappings
        ):
            raise ValueError("segmentMappings must be a tuple of AssemblySegmentMapping values.")
        if type(self.featureMappings) is not tuple or any(
            not isinstance(item, AssemblyFeatureMapping) for item in self.featureMappings
        ):
            raise ValueError("featureMappings must be a tuple of AssemblyFeatureMapping values.")
        if type(self.warnings) is not tuple or any(type(item) is not str for item in self.warnings):
            raise ValueError("warnings must be a tuple of strings.")
        if type(self.engineVersion) is not int or self.engineVersion < 1:
            raise ValueError("engineVersion must be a positive integer.")
        if type(self.createdAt) is not str:
            raise ValueError("createdAt must be a string.")
        if self.status == "completed":
            if (
                not isinstance(self.product, SequenceRevision)
                or type(self.originOffset) is not int
                or not 0 <= self.originOffset < len(self.product)
                or not self.segmentMappings
            ):
                raise ValueError(
                    "A completed assembly run requires a product, valid originOffset, and mappings."
                )
            if tuple(item.featureId for item in self.featureMappings) != tuple(
                feature.featureId for feature in self.product.features
            ):
                raise ValueError(
                    "featureMappings must account for every product feature in exact order."
                )
        else:
            if (
                self.product is not None
                or self.originOffset is not None
                or self.segmentMappings
                or self.featureMappings
            ):
                raise ValueError(
                    "A non-completed assembly run must not carry product or coordinate mappings."
                )


def _flipEnd(end: FragmentEnd | None) -> FragmentEnd | None:
    if end is None:
        return None
    strand = None if end.protrudingStrand is None else -end.protrudingStrand
    return FragmentEnd(
        end.kind,
        end.overhangSequence,
        strand,
        end.fivePrimeChemistry,
        end.threePrimeChemistry,
    )


def orientedAssemblyEnds(
    revision: SequenceRevision, orientation: AssemblyOrientation,
) -> tuple[FragmentEnd | None, FragmentEnd | None]:
    """Return the recorded left and right ends in the chosen traversal orientation."""
    geometry = revision.duplexGeometry
    if geometry is None:
        return None, None
    if orientation == "forward":
        return geometry.leftEnd, geometry.rightEnd
    return _flipEnd(geometry.rightEnd), _flipEnd(geometry.leftEnd)


def _requireGeometry(revision: SequenceRevision) -> DuplexGeometry:
    geometry = revision.duplexGeometry
    if geometry is None:
        raise ValueError("Assembly input requires recorded duplex geometry.")
    return geometry


def _orientedForwardSequence(
    revision: SequenceRevision, orientation: AssemblyOrientation,
) -> str:
    geometry = _requireGeometry(revision)
    if orientation == "forward":
        span = geometry.forwardSpan
        return revision.sequence[span.start:span.end]
    span = geometry.reverseSpan
    return reverseComplementBases(revision.sequence[span.start:span.end], "DNA")


def _orientedReverseAxisSequence(
    revision: SequenceRevision, orientation: AssemblyOrientation,
) -> str:
    """Return the physical bottom strand projected onto the forward 5'->3' axis."""
    geometry = _requireGeometry(revision)
    if orientation == "forward":
        span = geometry.reverseSpan
        return revision.sequence[span.start:span.end]
    span = geometry.forwardSpan
    return reverseComplementBases(revision.sequence[span.start:span.end], "DNA")


def _orientedLeftStagger(
    revision: SequenceRevision, orientation: AssemblyOrientation,
) -> int:
    """Return oriented (reverseSpan.start - forwardSpan.start) for circular alignment."""
    geometry = _requireGeometry(revision)
    if orientation == "forward":
        return geometry.reverseSpan.start - geometry.forwardSpan.start
    return geometry.reverseSpan.end - geometry.forwardSpan.end


def _oppositeOrientation(orientation: AssemblyOrientation) -> AssemblyOrientation:
    return "reverse" if orientation == "forward" else "forward"


def _assessTerminalChemistry(
    leftEnd: FragmentEnd | None, rightEnd: FragmentEnd | None,
) -> tuple[JunctionStatus, JunctionKind, str] | None:
    if leftEnd is None or rightEnd is None:
        return (
            "unsupported",
            "none",
            "Source end geometry is unrecorded for one or both inputs.",
        )
    if leftEnd.kind == "unknown" or rightEnd.kind == "unknown":
        return (
            "unsupported",
            "none",
            "One or both termini have unknown end geometry.",
        )
    if leftEnd.threePrimeChemistry != "hydroxyl" or rightEnd.fivePrimeChemistry != "phosphate":
        return (
            "unsupported",
            "none",
            "Top-strand ligation requires a 3′ hydroxyl on the left terminus and a 5′ phosphate "
            "on the right terminus.",
        )
    if rightEnd.threePrimeChemistry != "hydroxyl" or leftEnd.fivePrimeChemistry != "phosphate":
        return (
            "unsupported",
            "none",
            "Bottom-strand ligation requires a 5′ phosphate on the left terminus and a 3′ hydroxyl "
            "on the right terminus.",
        )
    return None


def _assessOverhangCompatibility(
    leftEnd: FragmentEnd, rightEnd: FragmentEnd,
) -> tuple[JunctionStatus, JunctionKind, str]:
    if leftEnd.kind == "blunt" and rightEnd.kind == "blunt":
        return (
            "compatible",
            "blunt",
            "Compatible blunt ends (5′ phosphate and 3′ hydroxyl on both strands).",
        )
    if leftEnd.kind == "blunt" or rightEnd.kind == "blunt":
        return (
            "incompatible",
            "none",
            "A blunt end cannot ligate directly to a staggered overhang without unmodeled repair.",
        )
    if leftEnd.kind != rightEnd.kind:
        return (
            "incompatible",
            "none",
            f"Incompatible overhang polarity: left terminus has a {_END_LABELS[leftEnd.kind]} "
            f"while right terminus has a {_END_LABELS[rightEnd.kind]}.",
        )
    expectedLeftStrand = -1 if leftEnd.kind == "5-prime-overhang" else 1
    if (
        leftEnd.protrudingStrand != expectedLeftStrand
        or rightEnd.protrudingStrand != -expectedLeftStrand
    ):
        return (
            "incompatible",
            "none",
            "Protruding overhang strands do not face opposite strands across the junction.",
        )
    leftSeq = leftEnd.overhangSequence.upper()
    rightSeq = rightEnd.overhangSequence.upper()
    if set(leftSeq) - DEFINITE_DNA_BASES or set(rightSeq) - DEFINITE_DNA_BASES:
        return (
            "unsupported",
            "none",
            "Overhang contains ambiguous IUPAC bases that cannot verify definite cohesive pairing.",
        )
    if len(leftSeq) != len(rightSeq):
        return (
            "incompatible",
            "none",
            f"Incompatible overhang lengths: left 5′→3′ {leftSeq} ({len(leftSeq)} nt) "
            f"versus right 5′→3′ {rightSeq} ({len(rightSeq)} nt).",
        )
    if reverseComplementBases(leftSeq, "DNA") != rightSeq:
        return (
            "incompatible",
            "none",
            f"Non-complementary {_END_LABELS[leftEnd.kind]}s: left 5′→3′ {leftSeq} "
            f"does not pair with right 5′→3′ {rightSeq}.",
        )
    return (
        "compatible",
        "cohesive",
        f"Compatible {len(leftSeq)}-nt {_END_LABELS[leftEnd.kind]}s "
        f"(5′→3′ {leftSeq} / {rightSeq}).",
    )


def _assessEndPair(
    leftEnd: FragmentEnd | None, rightEnd: FragmentEnd | None,
) -> tuple[JunctionStatus, JunctionKind, str]:
    chemistryIssue = _assessTerminalChemistry(leftEnd, rightEnd)
    if chemistryIssue is not None:
        return chemistryIssue
    assert leftEnd is not None and rightEnd is not None
    return _assessOverhangCompatibility(leftEnd, rightEnd)


def areOrientedEndsCompatible(
    leftRevision: SequenceRevision,
    leftOrientation: AssemblyOrientation,
    rightRevision: SequenceRevision,
    rightOrientation: AssemblyOrientation,
) -> bool:
    """Return whether two oriented assembly slots form a compatible ligation junction."""
    if not isAssemblySource(leftRevision) or not isAssemblySource(rightRevision):
        return False
    leftEnd = orientedAssemblyEnds(leftRevision, leftOrientation)[1]
    rightEnd = orientedAssemblyEnds(rightRevision, rightOrientation)[0]
    return _assessEndPair(leftEnd, rightEnd)[0] == "compatible"


def isAssemblySource(revision: SequenceRevision) -> bool:
    """Return whether a DNA revision can occupy an Assembly role (linear or unknown topology)."""
    return (
        isinstance(revision, SequenceRevision)
        and revision.moleculeType == "DNA"
        and revision.topology != "circular"
    )


def _evaluateSingleJunction(
    index: int,
    leftSlot: AssemblySlotInput,
    rightSlot: AssemblySlotInput,
    *,
    closesCircle: bool,
) -> JunctionEvaluation:
    leftId, _, leftRevision, leftOrientation = leftSlot
    rightId, _, rightRevision, rightOrientation = rightSlot
    leftEnd = (
        orientedAssemblyEnds(leftRevision, leftOrientation)[1]
        if leftRevision is not None and isAssemblySource(leftRevision)
        else None
    )
    rightEnd = (
        orientedAssemblyEnds(rightRevision, rightOrientation)[0]
        if rightRevision is not None and isAssemblySource(rightRevision)
        else None
    )
    if leftRevision is None or rightRevision is None:
        return JunctionEvaluation(
            index=index,
            leftOccurrenceId=leftId,
            rightOccurrenceId=rightId,
            closesCircle=closesCircle,
            status="incomplete",
            leftEnd=leftEnd,
            rightEnd=rightEnd,
            kind="none",
            reason="One or both neighboring slots have no assigned source.",
        )
    if not isAssemblySource(leftRevision) or not isAssemblySource(rightRevision):
        return JunctionEvaluation(
            index=index,
            leftOccurrenceId=leftId,
            rightOccurrenceId=rightId,
            closesCircle=closesCircle,
            status="unsupported",
            leftEnd=leftEnd,
            rightEnd=rightEnd,
            kind="none",
            reason="Ligation inputs must be DNA that is linear or has unspecified topology.",
        )

    status, kind, reason = _assessEndPair(leftEnd, rightEnd)
    alternateCompatible = False
    if leftRevision.duplexGeometry is not None and rightRevision.duplexGeometry is not None:
        for altLeftOri, altRightOri in (
            (leftOrientation, _oppositeOrientation(rightOrientation)),
            (_oppositeOrientation(leftOrientation), rightOrientation),
        ):
            altLeftEnd = orientedAssemblyEnds(leftRevision, altLeftOri)[1]
            altRightEnd = orientedAssemblyEnds(rightRevision, altRightOri)[0]
            if _assessEndPair(altLeftEnd, altRightEnd)[0] == "compatible":
                alternateCompatible = True
                break

    flankLeft = ""
    flankRight = ""
    if status == "compatible":
        flankLeft = _orientedForwardSequence(leftRevision, leftOrientation)[-_FLANK_WIDTH:]
        flankRight = _orientedForwardSequence(rightRevision, rightOrientation)[:_FLANK_WIDTH]

    return JunctionEvaluation(
        index=index,
        leftOccurrenceId=leftId,
        rightOccurrenceId=rightId,
        closesCircle=closesCircle,
        status=status,
        leftEnd=leftEnd,
        rightEnd=rightEnd,
        kind=kind,
        reason=reason,
        alternateOrientationCompatible=alternateCompatible,
        junctionBoundary=None,
        flankLeft=flankLeft,
        flankRight=flankRight,
    )


def evaluateAssemblyInputs(
    slots: Sequence[AssemblySlotInput],
) -> tuple[JunctionEvaluation, ...]:
    """Evaluate all adjacent circular junctions for filled or partially filled slots.

    Each slot is ``(occurrenceId, role, inputRevision, orientation)``. Slots with
    ``inputRevision is None`` yield ``status="incomplete"`` on adjacent junctions
    while still reporting the recorded end of any occupied neighbor.
    """
    if len(slots) < 2:
        return ()
    evaluations = []
    count = len(slots)
    for idx in range(count):
        leftSlot = slots[idx]
        rightSlot = slots[(idx + 1) % count]
        evaluations.append(_evaluateSingleJunction(
            idx + 1, leftSlot, rightSlot, closesCircle=(idx == count - 1),
        ))
    return tuple(evaluations)


def evaluateAssemblyPlan(plan: AssemblyPlan) -> tuple[JunctionEvaluation, ...]:
    """Evaluate every circular junction of a complete assembly plan."""
    if not isinstance(plan, AssemblyPlan):
        raise ValueError("plan must be an AssemblyPlan.")
    slots: tuple[AssemblySlotInput, ...] = tuple(
        (spec.occurrenceId, spec.role, spec.inputRevision, spec.orientation)
        for spec in plan.occurrences
    )
    return evaluateAssemblyInputs(slots)


def _computeOriginOffset(
    backbone: AssemblyInputSpec, productLength: int, engineVersion: int,
) -> int:
    if not backbone.sourceOriginOffsets:
        return 0
    geometry = _requireGeometry(backbone.inputRevision)
    # Reproduce the original offset for existing runs when rebuilding their evidence.
    fallback = backbone.sourceOriginOffsets[0] if engineVersion == 1 else None
    if backbone.orientation == "forward":
        span = geometry.forwardSpan
        chosen = next(
            (offset for offset in backbone.sourceOriginOffsets if span.start <= offset < span.end),
            fallback,
        )
        return 0 if chosen is None else (chosen - span.start) % productLength
    span = geometry.reverseSpan
    chosen = next(
        (offset for offset in backbone.sourceOriginOffsets if span.start < offset <= span.end),
        fallback,
    )
    if chosen is None and engineVersion >= 2 and span.start in backbone.sourceOriginOffsets:
        chosen = span.start
    return 0 if chosen is None else (span.end - chosen) % productLength


def _circularFlanks(sequence: str, boundary: int) -> tuple[str, str]:
    length = len(sequence)
    width = min(_FLANK_WIDTH, length)
    if boundary >= width:
        flankLeft = sequence[boundary - width:boundary]
    else:
        flankLeft = sequence[length - (width - boundary):] + sequence[:boundary]
    if boundary + width <= length:
        flankRight = sequence[boundary:boundary + width]
    else:
        flankRight = sequence[boundary:] + sequence[:(boundary + width) - length]
    return flankLeft, flankRight


def _buildSegmentMappings(
    plan: AssemblyPlan,
    unrotatedOffsets: tuple[int, ...],
    topLengths: tuple[int, ...],
    *,
    originOffset: int,
    productLength: int,
) -> tuple[AssemblySegmentMapping, ...]:
    segments: list[AssemblySegmentMapping] = []
    for spec, unrotatedOffset, topLength in zip(
        plan.occurrences, unrotatedOffsets, topLengths, strict=True,
    ):
        geometry = _requireGeometry(spec.inputRevision)
        orientation: Literal[1, -1] = 1 if spec.orientation == "forward" else -1
        span = geometry.forwardSpan if orientation == 1 else geometry.reverseSpan
        productStart = (unrotatedOffset - originOffset) % productLength
        if productStart + topLength <= productLength:
            segments.append(AssemblySegmentMapping(
                occurrenceId=spec.occurrenceId,
                inputRevisionId=spec.inputRevision.revisionId,
                sourceRevisionId=spec.sourceRevisionId,
                orientation=orientation,
                sourceSpan=(span.start, span.end),
                productSpan=(productStart, productStart + topLength),
            ))
        else:
            firstLength = productLength - productStart
            secondLength = topLength - firstLength
            if orientation == 1:
                highSource = (span.start, span.start + firstLength)
                lowSource = (span.start + firstLength, span.end)
            else:
                highSource = (span.end - firstLength, span.end)
                lowSource = (span.start, span.end - firstLength)
            segments.append(AssemblySegmentMapping(
                occurrenceId=spec.occurrenceId,
                inputRevisionId=spec.inputRevision.revisionId,
                sourceRevisionId=spec.sourceRevisionId,
                orientation=orientation,
                sourceSpan=highSource,
                productSpan=(productStart, productLength),
            ))
            segments.append(AssemblySegmentMapping(
                occurrenceId=spec.occurrenceId,
                inputRevisionId=spec.inputRevision.revisionId,
                sourceRevisionId=spec.sourceRevisionId,
                orientation=orientation,
                sourceSpan=lowSource,
                productSpan=(0, secondLength),
            ))
    segments.sort(key=lambda item: item.productSpan[0])
    return tuple(segments)


def _rejectedStatus(junctions: tuple[JunctionEvaluation, ...]) -> AssemblyStatus:
    statuses = {junction.status for junction in junctions}
    if "incomplete" in statuses:
        return "incomplete"
    if "incompatible" in statuses:
        return "incompatible"
    return "unsupported"


def assembleCircularPlan(
    plan: AssemblyPlan,
    *,
    name: str = "Construct",
    operationId: str | None = None,
    outputKey: str = DEFAULT_ASSEMBLY_OUTPUT_KEY,
    createdAt: str | None = None,
) -> AssemblyRun:
    """Validate all circular junctions and assemble a verified circular DNA construct.

    Preserves a source origin that falls on the oriented backbone's retained
    forward strand, or starts at the backbone's first retained base. Verifies
    exact dual-strand complementarity and projects annotations from every input.

    Raises:
        ValueError: Invalid plan, model/origin convention, name, or identity arguments.
    """
    return _assembleCircularPlan(
        plan, name=name, operationId=operationId, outputKey=outputKey,
        createdAt=createdAt, engineVersion=ASSEMBLY_ENGINE_VERSION,
    )


def _validatePlanArguments(
    plan: AssemblyPlan,
    *,
    name: str,
    operationId: str | None,
    outputKey: str,
    createdAt: str | None,
) -> tuple[str, str, str, str]:
    if not isinstance(plan, AssemblyPlan):
        raise ValueError("plan must be an AssemblyPlan.")
    if plan.modelVersion != ASSEMBLY_MODEL_VERSION:
        raise ValueError(f"Unsupported assembly model version: {plan.modelVersion!r}.")
    if plan.originConvention != ASSEMBLY_ORIGIN_CONVENTION:
        raise ValueError(f"Unsupported assembly origin convention: {plan.originConvention!r}.")
    if type(name) is not str or not name.strip():
        raise ValueError("Construct name must be a nonblank string.")
    if operationId is None:
        operationId = str(uuid4())
    elif not isValidIdentity(operationId):
        raise ValueError("An assembly operationId must be a nonblank string.")
    if not isValidIdentity(outputKey):
        raise ValueError("An assembly outputKey must be a nonblank string.")
    if createdAt is None:
        createdAt = datetime.now(timezone.utc).isoformat()
    elif type(createdAt) is not str:
        raise ValueError("createdAt must be a string.")
    return name.strip(), operationId, outputKey, createdAt


def _ligateAndVerifyStrands(
    plan: AssemblyPlan,
) -> tuple[str, tuple[int, ...], tuple[int, ...]]:
    topParts: list[str] = []
    bottomAxisParts: list[str] = []
    unrotatedOffsets: list[int] = []
    topLengths: list[int] = []
    cursor = 0
    for spec in plan.occurrences:
        topSeq = _orientedForwardSequence(spec.inputRevision, spec.orientation)
        bottomAxisSeq = _orientedReverseAxisSequence(spec.inputRevision, spec.orientation)
        unrotatedOffsets.append(cursor)
        topParts.append(topSeq)
        bottomAxisParts.append(bottomAxisSeq)
        topLengths.append(len(topSeq))
        cursor += len(topSeq)

    unrotatedTop = "".join(topParts)
    unrotatedBottomAxis = "".join(bottomAxisParts)
    productLength = len(unrotatedTop)
    if productLength == 0 or len(unrotatedBottomAxis) != productLength:
        raise ValueError("Assembled circular top and bottom strand lengths do not agree.")
    shift = _orientedLeftStagger(plan.backbone.inputRevision, plan.backbone.orientation) % productLength
    alignedTop = unrotatedTop[shift:] + unrotatedTop[:shift]
    if alignedTop.upper() != unrotatedBottomAxis.upper():
        raise ValueError("Assembled circular top and bottom strands are not complementary.")
    return unrotatedTop, tuple(unrotatedOffsets), tuple(topLengths)


def _locateAssembledJunctions(
    junctions: tuple[JunctionEvaluation, ...],
    unrotatedOffsets: tuple[int, ...],
    topLengths: tuple[int, ...],
    rotatedSequence: str,
    *,
    originOffset: int,
    productLength: int,
) -> tuple[JunctionEvaluation, ...]:
    located: list[JunctionEvaluation] = []
    for idx, junction in enumerate(junctions):
        unrotatedBoundary = (unrotatedOffsets[idx] + topLengths[idx]) % productLength
        boundary = (unrotatedBoundary - originOffset) % productLength
        flankLeft, flankRight = _circularFlanks(rotatedSequence, boundary)
        located.append(replace(
            junction, junctionBoundary=boundary, flankLeft=flankLeft, flankRight=flankRight,
        ))
    return tuple(located)


def _buildAssembledProduct(
    plan: AssemblyPlan,
    junctions: tuple[JunctionEvaluation, ...],
    unrotatedTop: str,
    unrotatedOffsets: tuple[int, ...],
    topLengths: tuple[int, ...],
    *,
    cleanName: str,
    operationId: str,
    outputKey: str,
    createdAt: str,
    engineVersion: int,
) -> AssemblyRun:
    productLength = len(unrotatedTop)
    originOffset = _computeOriginOffset(plan.backbone, productLength, engineVersion)
    rotatedSequence = unrotatedTop[originOffset:] + unrotatedTop[:originOffset]
    assembledJunctions = _locateAssembledJunctions(
        junctions, unrotatedOffsets, topLengths, rotatedSequence,
        originOffset=originOffset, productLength=productLength,
    )
    segmentMappings = _buildSegmentMappings(
        plan, unrotatedOffsets, topLengths, originOffset=originOffset, productLength=productLength,
    )
    identifier = re.sub(r"[^A-Za-z0-9_.-]", "_", cleanName) or outputKey
    record = SeqRecord(
        Seq(rotatedSequence),
        id=identifier,
        name=cleanName,
        description=f"Circular ligation assembly of {len(plan.occurrences)} fragments",
        annotations={"molecule_type": "ds-DNA", "topology": "circular"},
    )
    recordId = _derivedId(operationId, outputKey, "record")
    revisionId = _derivedId(operationId, outputKey, "revision")
    occurrencePlacements = tuple(
        AssemblyOccurrencePlacement(
            occurrenceId=spec.occurrenceId,
            inputRevision=spec.inputRevision,
            orientation=1 if spec.orientation == "forward" else -1,
            unrotatedOffset=unrotatedOffset,
        )
        for spec, unrotatedOffset in zip(plan.occurrences, unrotatedOffsets, strict=True)
    )
    featureMappings, annotationWarnings = mapAssemblyAnnotations(
        occurrencePlacements,
        record,
        productLength=productLength,
        originOffset=originOffset,
        makeFeatureId=lambda occId, sourceFeatureId, partIndex: _derivedId(
            recordId, "feature", occId, sourceFeatureId, str(partIndex),
        ),
    )
    wholeSpan = FragmentSpan(0, productLength)
    product = SequenceRevision.fromStoredRecord(
        record,
        moleculeType="DNA",
        recordId=recordId,
        revisionId=revisionId,
        featureIds=tuple(mapping.featureId for mapping in featureMappings),
        duplexGeometry=DuplexGeometry(wholeSpan, wholeSpan, None, None),
        outputReference=OutputReference(operationId, outputKey),
    )
    return AssemblyRun(
        operationId=operationId,
        outputKey=outputKey,
        plan=plan,
        status="completed",
        junctions=assembledJunctions,
        product=product,
        originOffset=originOffset,
        segmentMappings=segmentMappings,
        featureMappings=featureMappings,
        warnings=annotationWarnings,
        engineVersion=engineVersion,
        createdAt=createdAt,
    )


def _assembleCircularPlan(
    plan: AssemblyPlan,
    *,
    name: str,
    operationId: str | None,
    outputKey: str,
    createdAt: str | None,
    engineVersion: int,
) -> AssemblyRun:
    cleanName, operationId, outputKey, createdAt = _validatePlanArguments(
        plan, name=name, operationId=operationId, outputKey=outputKey, createdAt=createdAt,
    )
    junctions = evaluateAssemblyPlan(plan)
    if any(junction.status != "compatible" for junction in junctions):
        failureWarnings = tuple(
            f"J{junction.index}: {junction.reason}"
            for junction in junctions
            if junction.status != "compatible"
        )
        return AssemblyRun(
            operationId=operationId,
            outputKey=outputKey,
            plan=plan,
            status=_rejectedStatus(junctions),
            junctions=junctions,
            product=None,
            originOffset=None,
            segmentMappings=(),
            featureMappings=(),
            warnings=failureWarnings,
            engineVersion=engineVersion,
            createdAt=createdAt,
        )
    unrotatedTop, unrotatedOffsets, topLengths = _ligateAndVerifyStrands(plan)
    return _buildAssembledProduct(
        plan, junctions, unrotatedTop, unrotatedOffsets, topLengths,
        cleanName=cleanName, operationId=operationId, outputKey=outputKey,
        createdAt=createdAt, engineVersion=engineVersion,
    )


def rebuildAssemblyRun(run: AssemblyRun, *, name: str | None = None) -> AssemblyRun:
    """Rebuild a recorded assembly with its original engine and an optional product name."""
    if not isinstance(run, AssemblyRun):
        raise ValueError("run must be an AssemblyRun.")
    if run.engineVersion not in (1, ASSEMBLY_ENGINE_VERSION):
        raise ValueError(f"Unsupported recorded assembly engine version: {run.engineVersion!r}.")
    if name is None:
        name = run.product.name if run.product is not None else "Construct"
    return _assembleCircularPlan(
        run.plan,
        name=name,
        operationId=run.operationId,
        outputKey=run.outputKey,
        createdAt=run.createdAt,
        engineVersion=run.engineVersion,
    )
