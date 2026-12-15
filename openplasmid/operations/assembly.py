"""Evaluate circular and linear DNA ligation plans and build verified assembled constructs."""

from collections.abc import Callable, Sequence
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
from openplasmid.operations.frame_check import JunctionFrameStatus, checkJunctionReadingFrame


ASSEMBLY_ENGINE_VERSION = 4
ASSEMBLY_MODEL_VERSION = "ideal-ligation-v1"
ASSEMBLY_ORIGIN_CONVENTION = "preserve-backbone-origin"
ASSEMBLY_LINEAR_ORIGIN_CONVENTION = "preserve-linear-order"
DEFAULT_ASSEMBLY_OUTPUT_KEY = "construct-1"
_MAX_AUTO_ARRANGE_INSERTS = 8
_MAX_AUTO_ARRANGE_VISITS = 50_000

_FLANK_WIDTH = 24
_END_LABELS = {
    "blunt": "blunt end",
    "5-prime-overhang": "5′ overhang",
    "3-prime-overhang": "3′ overhang",
    "unknown": "unknown end",
}

AssemblyRole = Literal["backbone", "insert"]
AssemblyOrientation = Literal["forward", "reverse"]
AssemblyTargetTopology = Literal["circular", "linear"]
JunctionStatus = Literal["compatible", "incompatible", "unsupported", "incomplete"]
JunctionKind = Literal["cohesive", "blunt", "none"]
AssemblyStatus = Literal["completed", "incompatible", "unsupported", "incomplete"]
AssemblySlotInput = tuple[str, str, SequenceRevision | None, AssemblyOrientation]


def _derivedId(*parts: str) -> str:
    return str(uuid5(NAMESPACE_URL, json.dumps(["vibegene.assembly", *parts], ensure_ascii=True)))


@dataclass(frozen=True, slots=True)
class AssemblyInputSpec:
    """One pinned DNA occurrence in an ordered circular or linear assembly plan."""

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
    """An ordered plan of one primary fragment followed by zero or more inserts."""

    occurrences: tuple[AssemblyInputSpec, ...]
    targetTopology: AssemblyTargetTopology = "circular"
    originConvention: str = ""
    modelVersion: str = ASSEMBLY_MODEL_VERSION

    def __post_init__(self) -> None:
        if self.targetTopology not in ("circular", "linear"):
            raise ValueError("Assembly targetTopology must be 'circular' or 'linear'.")
        if not self.originConvention:
            defaultConvention = (
                ASSEMBLY_ORIGIN_CONVENTION
                if self.targetTopology == "circular"
                else ASSEMBLY_LINEAR_ORIGIN_CONVENTION
            )
            object.__setattr__(self, "originConvention", defaultConvention)
        minCount = 1 if self.targetTopology == "circular" else 2
        if (
            type(self.occurrences) is not tuple
            or len(self.occurrences) < minCount
            or any(not isinstance(item, AssemblyInputSpec) for item in self.occurrences)
        ):
            if self.targetTopology == "circular":
                raise ValueError("A circular assembly plan requires at least a backbone occurrence.")
            raise ValueError("A linear assembly plan requires at least two ordered occurrences.")
        if self.occurrences[0].role != "backbone" or any(
            item.role != "insert" for item in self.occurrences[1:]
        ):
            raise ValueError(
                "An assembly plan must start with one backbone followed by insert occurrences."
            )
        occurrenceIds = {item.occurrenceId for item in self.occurrences}
        if len(occurrenceIds) != len(self.occurrences):
            raise ValueError("Assembly occurrences must have distinct occurrenceIds.")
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

    @property
    def hasNick(self) -> bool:
        """Return True when compatible ligation leaves one single-strand 5′-OH nick."""
        if self.status != "compatible" or self.leftEnd is None or self.rightEnd is None:
            return False
        chems = {self.leftEnd.fivePrimeChemistry, self.rightEnd.fivePrimeChemistry}
        return chems == {"phosphate", "hydroxyl"}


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
    if leftEnd.threePrimeChemistry != "hydroxyl" or rightEnd.fivePrimeChemistry == "unknown":
        return (
            "unsupported",
            "none",
            "Top-strand ligation requires a 3′ hydroxyl on the left terminus and a 5′ phosphate "
            "on the right terminus.",
        )
    if rightEnd.threePrimeChemistry != "hydroxyl" or leftEnd.fivePrimeChemistry == "unknown":
        return (
            "unsupported",
            "none",
            "Bottom-strand ligation requires a 5′ phosphate on the left terminus and a 3′ hydroxyl "
            "on the right terminus.",
        )
    if leftEnd.fivePrimeChemistry == "hydroxyl" and rightEnd.fivePrimeChemistry == "hydroxyl":
        return (
            "incompatible",
            "none",
            "Both facing termini have 5′ hydroxyls (unphosphorylated) — no phosphodiester bond "
            "can form without 5′-phosphorylated primers or T4 PNK.",
        )
    if (
        leftEnd.fivePrimeChemistry not in ("phosphate", "hydroxyl")
        or rightEnd.fivePrimeChemistry not in ("phosphate", "hydroxyl")
    ):
        return (
            "unsupported",
            "none",
            "Ligation requires a 5′ phosphate (or single-strand nick with 5′ OH) and 3′ hydroxyl.",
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
    status, kind, reason = _assessOverhangCompatibility(leftEnd, rightEnd)
    if status == "compatible" and (
        leftEnd.fivePrimeChemistry == "hydroxyl" or rightEnd.fivePrimeChemistry == "hydroxyl"
    ):
        ohSide = "left 5′-OH / right 5′-PO4" if leftEnd.fivePrimeChemistry == "hydroxyl" else "left 5′-PO4 / right 5′-OH"
        reason = (
            f"{reason[:-1]} with 1 single-strand nick ({ohSide}; "
            "repaired in vivo by E. coli LigA, or seal with T4 PNK)."
        )
    return status, kind, reason


_BLUNT_CUTTERS: dict[str, str] = {
    "GATATC": "EcoRV",
    "CCCGGG": "SmaI",
    "CAGCTG": "PvuII",
    "AGGCCT": "StuI",
    "AGTACT": "ScaI",
    "TCGCGA": "NruI",
    "GTTAAC": "HpaI",
    "TACGTA": "SnaBI",
    "GTTTAAAC": "PmeI",
    "ATTTAAAT": "SwaI",
    "AGCGCT": "Eco47III",
}

_BLUNT_ONLY_MOTIFS: frozenset[str] = frozenset({"GATATC", "AGCGCT", "ATTTAAAT"})

_COMMON_SIX_CUTTERS: dict[str, str] = {
    "GAATTC": "EcoRI",
    "GGATCC": "BamHI",
    "AAGCTT": "HindIII",
    "CTCGAG": "XhoI",
    "GTCGAC": "SalI",
    "TCTAGA": "XbaI",
    "ACTAGT": "SpeI",
    "GCTAGC": "NheI",
    "AGATCT": "BglII",
    "CCATGG": "NcoI",
    "CATATG": "NdeI",
    "CTGCAG": "PstI",
    "GGTACC": "KpnI",
    "GCATGC": "SphI",
    "GAGCTC": "SacI",
    "CCCGGG": "SmaI / XmaI",
    "GATATC": "EcoRV",
    "AGCGCT": "Eco47III",
    "GCGCGC": "BssHII",
    "GCGGCCGC": "NotI",
    "ATTTAAAT": "SwaI",
    "TTAATTAA": "PacI",
}

_ISOCAUDOMER_SCARS: dict[str, str] = {
    "GGATCT": "BamHI / BglII hybrid scar — both sites destroyed",
    "AGATCC": "BglII / BamHI hybrid scar — both sites destroyed",
    "ACTAGA": "SpeI / XbaI hybrid scar — both sites destroyed",
    "TCTAGT": "XbaI / SpeI hybrid scar — both sites destroyed",
    "GCTAGA": "NheI / XbaI hybrid scar — both sites destroyed",
    "TCTAGC": "XbaI / NheI hybrid scar — both sites destroyed",
    "GCTAGT": "NheI / SpeI hybrid scar — both sites destroyed",
    "ACTAGC": "SpeI / NheI hybrid scar — both sites destroyed",
    "GTCGAG": "SalI / XhoI hybrid scar — both sites destroyed",
    "CTCGAC": "XhoI / SalI hybrid scar — both sites destroyed",
    "GAATTG": "EcoRI / MfeI hybrid scar — both sites destroyed",
    "CAATTC": "MfeI / EcoRI hybrid scar — both sites destroyed",
    "TCATGG": "BspHI / NcoI hybrid scar — NcoI destroyed",
    "CCATGA": "NcoI / BspHI hybrid scar — NcoI destroyed",
    "ACATGG": "PciI / NcoI hybrid scar — NcoI destroyed",
    "CCATGT": "NcoI / PciI hybrid scar — NcoI destroyed",
    "ATGCAG": "NsiI / PstI hybrid scar — both sites destroyed",
    "CTGCAT": "PstI / NsiI hybrid scar — both sites destroyed",
}


def describeRestrictionScar(
    junction: JunctionEvaluation,
    flankLeft: str = "",
    flankRight: str = "",
) -> str:
    """Identify whether a ligated junction regenerates a common enzyme site or forms a hybrid scar."""
    if junction.status != "compatible":
        return ""
    left = (flankLeft or junction.flankLeft).upper()
    right = (flankRight or junction.flankRight).upper()
    if len(left) < 3 or len(right) < 3:
        return ""
    mid = len(left)
    combined = left + right
    if junction.kind == "blunt":
        for size in (8, 6):
            half = size // 2
            start = mid - half
            if 0 <= start and start + size <= len(combined):
                motif = combined[start : start + size]
                if motif in _BLUNT_CUTTERS:
                    return f"{_BLUNT_CUTTERS[motif]} site ({motif})"
        return "Blunt seam"

    ov = (
        junction.leftEnd.overhangSequence.upper()
        if junction.leftEnd and junction.leftEnd.overhangSequence
        else ""
    )
    ovLen = len(ov)
    if junction.kind == "cohesive" and ovLen > 0 and junction.leftEnd is not None:
        for size in (8, 6):
            if (size - ovLen) % 2 != 0 or ovLen >= size:
                continue
            leftOff = (size - ovLen) // 2
            rightOff = (size + ovLen) // 2
            for start in range(max(0, mid - size + 1), min(len(combined) - size + 1, mid)):
                if not (start + leftOff <= mid <= start + rightOff):
                    continue
                if junction.leftEnd.kind == "5-prime-overhang" and mid != start + leftOff:
                    continue
                if junction.leftEnd.kind == "3-prime-overhang" and mid != start + rightOff:
                    continue
                motif = combined[start : start + size]
                if motif[leftOff:rightOff] != ov:
                    continue
                if motif in _COMMON_SIX_CUTTERS and motif not in _BLUNT_ONLY_MOTIFS:
                    return f"{_COMMON_SIX_CUTTERS[motif]} site ({motif})"
                if motif in _ISOCAUDOMER_SCARS:
                    return f"{_ISOCAUDOMER_SCARS[motif]} ({motif})"
        return f"Cohesive {ovLen}-nt overhang scar"
    return ""


def checkAssemblyJunctionFrame(
    product: SequenceRevision | None,
    junction: JunctionEvaluation,
) -> tuple[JunctionFrameStatus, str, tuple[str, ...]]:
    """Inspect CDS reading-frame continuity across a ligated assembly junction."""
    if product is None or junction.junctionBoundary is None:
        return "none", "", ()
    return checkJunctionReadingFrame(
        product,
        junction.junctionBoundary,
        junction.junctionBoundary,
        maxGapBp=150,
    )


def orderAssemblyOutcomes(
    outcomes: tuple["AssemblyOrientationOutcome", ...],
    currentOrientations: tuple[AssemblyOrientation, ...] = (),
) -> tuple["AssemblyOrientationOutcome", ...]:
    """Order valid assembly outcomes deterministically: all-forward first, then fewest flips from current."""
    if not outcomes:
        return ()
    return tuple(sorted(
        outcomes,
        key=lambda o: (
            (
                sum(a != b for a, b in zip(currentOrientations, o.orientations, strict=True))
                if currentOrientations and len(currentOrientations) == len(o.orientations)
                else (0 if all(ori == "forward" for ori in o.orientations) else 1)
            ),
            0 if all(ori == "forward" for ori in o.orientations) else 1,
            sum(ori == "reverse" for ori in o.orientations),
            tuple(0 if ori == "forward" else 1 for ori in o.orientations),
        ),
    ))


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
    if (
        leftId != rightId
        and leftRevision.duplexGeometry is not None
        and rightRevision.duplexGeometry is not None
    ):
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
    *,
    targetTopology: AssemblyTargetTopology = "circular",
) -> tuple[JunctionEvaluation, ...]:
    """Evaluate adjacent junctions for filled or partially filled slots.

    Each slot is ``(occurrenceId, role, inputRevision, orientation)``. Slots with
    ``inputRevision is None`` yield ``status="incomplete"`` on adjacent junctions
    while still reporting the recorded end of any occupied neighbor.
    """
    if targetTopology not in ("circular", "linear"):
        raise ValueError("Assembly targetTopology must be 'circular' or 'linear'.")
    count = len(slots)
    if targetTopology == "circular":
        if count < 1:
            return ()
        pairs = ((idx, slots[idx], slots[(idx + 1) % count], idx == count - 1) for idx in range(count))
    else:
        if count < 2:
            return ()
        pairs = ((idx, slots[idx], slots[idx + 1], False) for idx in range(count - 1))
    return tuple(
        _evaluateSingleJunction(idx + 1, leftSlot, rightSlot, closesCircle=closesCircle)
        for idx, leftSlot, rightSlot, closesCircle in pairs
    )


def evaluateAssemblyPlan(plan: AssemblyPlan) -> tuple[JunctionEvaluation, ...]:
    """Evaluate every junction of a complete assembly plan."""
    if not isinstance(plan, AssemblyPlan):
        raise ValueError("plan must be an AssemblyPlan.")
    slots: tuple[AssemblySlotInput, ...] = tuple(
        (spec.occurrenceId, spec.role, spec.inputRevision, spec.orientation)
        for spec in plan.occurrences
    )
    return evaluateAssemblyInputs(slots, targetTopology=plan.targetTopology)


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


def assemblePlan(
    plan: AssemblyPlan,
    *,
    name: str = "Construct",
    operationId: str | None = None,
    outputKey: str = DEFAULT_ASSEMBLY_OUTPUT_KEY,
    createdAt: str | None = None,
) -> AssemblyRun:
    """Validate all junctions and assemble a verified circular or linear DNA construct."""
    return _assemblePlan(
        plan, name=name, operationId=operationId, outputKey=outputKey,
        createdAt=createdAt, engineVersion=ASSEMBLY_ENGINE_VERSION,
    )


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
    if not isinstance(plan, AssemblyPlan):
        raise ValueError("plan must be an AssemblyPlan.")
    if plan.targetTopology != "circular":
        raise ValueError("assembleCircularPlan requires a circular AssemblyPlan.")
    return _assemblePlan(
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
    expectedOriginConvention = (
        ASSEMBLY_ORIGIN_CONVENTION
        if plan.targetTopology == "circular"
        else ASSEMBLY_LINEAR_ORIGIN_CONVENTION
    )
    if plan.originConvention != expectedOriginConvention:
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


def _collectAlignedStrands(
    items: Sequence[tuple[SequenceRevision, AssemblyOrientation]],
) -> tuple[str, str, tuple[int, ...], tuple[int, ...]]:
    topParts: list[str] = []
    bottomAxisParts: list[str] = []
    unrotatedOffsets: list[int] = []
    topLengths: list[int] = []
    cursor = 0
    for revision, orientation in items:
        topSeq = _orientedForwardSequence(revision, orientation)
        bottomAxisSeq = _orientedReverseAxisSequence(revision, orientation)
        unrotatedOffsets.append(cursor)
        topParts.append(topSeq)
        bottomAxisParts.append(bottomAxisSeq)
        topLengths.append(len(topSeq))
        cursor += len(topSeq)
    return "".join(topParts), "".join(bottomAxisParts), tuple(unrotatedOffsets), tuple(topLengths)


def _ligateAndVerifyStrands(
    plan: AssemblyPlan,
) -> tuple[str, tuple[int, ...], tuple[int, ...]]:
    unrotatedTop, unrotatedBottomAxis, unrotatedOffsets, topLengths = _collectAlignedStrands(
        tuple((spec.inputRevision, spec.orientation) for spec in plan.occurrences),
    )
    productLength = len(unrotatedTop)
    if productLength == 0 or len(unrotatedBottomAxis) != productLength:
        raise ValueError("Assembled circular top and bottom strand lengths do not agree.")
    shift = _orientedLeftStagger(plan.backbone.inputRevision, plan.backbone.orientation) % productLength
    alignedTop = unrotatedTop[shift:] + unrotatedTop[:shift]
    if alignedTop.upper() != unrotatedBottomAxis.upper():
        raise ValueError("Assembled circular top and bottom strands are not complementary.")
    return unrotatedTop, unrotatedOffsets, topLengths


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
        rejoinCutSplitFeatures=(engineVersion >= 4),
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
    ligationWarnings = (
        _collectLigationRiskNotes(
            tuple(
                (spec.occurrenceId, spec.role, spec.inputRevision, spec.orientation)
                for spec in plan.occurrences
            ),
            targetTopology=plan.targetTopology,
        )
        if engineVersion >= 4
        else ()
    )
    frameWarnings = (
        tuple(
            f"J{jEval.index}: {warn}"
            for jEval in assembledJunctions
            for warn in checkAssemblyJunctionFrame(product, jEval)[2]
        )
        if engineVersion >= 4
        else ()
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
        warnings=tuple(dict.fromkeys((*annotationWarnings, *ligationWarnings, *frameWarnings))),
        engineVersion=engineVersion,
        createdAt=createdAt,
    )


def _linearFlanks(sequence: str, boundary: int) -> tuple[str, str]:
    return (
        sequence[max(0, boundary - _FLANK_WIDTH):boundary],
        sequence[boundary:boundary + _FLANK_WIDTH],
    )


def _ligateLinearAndVerifyStrands(
    plan: AssemblyPlan,
) -> tuple[str, int, int, int, int, tuple[int, ...], tuple[int, ...]]:
    unrotatedTop, unrotatedBottomAxis, unrotatedOffsets, topLengths = _collectAlignedStrands(
        tuple((spec.inputRevision, spec.orientation) for spec in plan.occurrences),
    )
    s0 = _orientedLeftStagger(plan.occurrences[0].inputRevision, plan.occurrences[0].orientation)
    fwdStart = max(0, -s0)
    revStart = max(0, s0)
    fwdEnd = fwdStart + len(unrotatedTop)
    revEnd = revStart + len(unrotatedBottomAxis)
    pairedStart = max(fwdStart, revStart)
    pairedEnd = min(fwdEnd, revEnd)
    if pairedStart >= pairedEnd:
        raise ValueError("Assembled linear top and bottom strands share no paired columns.")
    if (
        unrotatedTop[pairedStart - fwdStart:pairedEnd - fwdStart].upper()
        != unrotatedBottomAxis[pairedStart - revStart:pairedEnd - revStart].upper()
    ):
        raise ValueError("Assembled linear top and bottom strands are not complementary.")
    alignedSequence = (
        unrotatedBottomAxis[:fwdStart] + unrotatedTop + unrotatedBottomAxis[fwdEnd - revStart:]
    )
    return (
        alignedSequence,
        fwdStart,
        fwdEnd,
        revStart,
        revEnd,
        unrotatedOffsets,
        topLengths,
    )


def _buildLinearSegmentMappings(
    plan: AssemblyPlan,
    unrotatedOffsets: tuple[int, ...],
    topLengths: tuple[int, ...],
    *,
    fwdStart: int,
    fwdEnd: int,
    revEnd: int,
    productLength: int,
) -> tuple[AssemblySegmentMapping, ...]:
    segments: list[AssemblySegmentMapping] = []
    lastIndex = len(plan.occurrences) - 1
    for index, (spec, unrotatedOffset, topLength) in enumerate(
        zip(plan.occurrences, unrotatedOffsets, topLengths, strict=True),
    ):
        geometry = _requireGeometry(spec.inputRevision)
        orientation: Literal[1, -1] = 1 if spec.orientation == "forward" else -1
        span = geometry.forwardSpan if orientation == 1 else geometry.reverseSpan
        sourceStart, sourceEnd = span.start, span.end
        productStart = fwdStart + unrotatedOffset
        productEnd = productStart + topLength
        if index == 0 and fwdStart > 0:
            delta = fwdStart
            productStart = 0
            if orientation == 1:
                sourceStart -= delta
            else:
                sourceEnd += delta
        if index == lastIndex and revEnd > fwdEnd:
            delta = revEnd - fwdEnd
            productEnd = productLength
            if orientation == 1:
                sourceEnd += delta
            else:
                sourceStart -= delta
        if (
            not 0 <= sourceStart < sourceEnd <= len(spec.inputRevision)
            or (sourceEnd - sourceStart) != (productEnd - productStart)
        ):
            raise ValueError("Linear assembly segment bounds exceed input sequence limits.")
        segments.append(AssemblySegmentMapping(
            occurrenceId=spec.occurrenceId,
            inputRevisionId=spec.inputRevision.revisionId,
            sourceRevisionId=spec.sourceRevisionId,
            orientation=orientation,
            sourceSpan=(sourceStart, sourceEnd),
            productSpan=(productStart, productEnd),
        ))
    return tuple(segments)


def _locateLinearJunctions(
    junctions: tuple[JunctionEvaluation, ...],
    unrotatedOffsets: tuple[int, ...],
    topLengths: tuple[int, ...],
    alignedSequence: str,
    *,
    fwdStart: int,
) -> tuple[JunctionEvaluation, ...]:
    located: list[JunctionEvaluation] = []
    for idx, junction in enumerate(junctions):
        boundary = fwdStart + unrotatedOffsets[idx] + topLengths[idx]
        flankLeft, flankRight = _linearFlanks(alignedSequence, boundary)
        located.append(replace(
            junction, junctionBoundary=boundary, flankLeft=flankLeft, flankRight=flankRight,
        ))
    return tuple(located)


def _buildLinearAssembledProduct(
    plan: AssemblyPlan,
    junctions: tuple[JunctionEvaluation, ...],
    *,
    cleanName: str,
    operationId: str,
    outputKey: str,
    createdAt: str,
    engineVersion: int,
) -> AssemblyRun:
    (
        alignedSequence,
        fwdStart,
        fwdEnd,
        revStart,
        revEnd,
        unrotatedOffsets,
        topLengths,
    ) = _ligateLinearAndVerifyStrands(plan)
    productLength = max(fwdEnd, revEnd)
    originOffset = 0
    assembledJunctions = _locateLinearJunctions(
        junctions, unrotatedOffsets, topLengths, alignedSequence, fwdStart=fwdStart,
    )
    segmentMappings = _buildLinearSegmentMappings(
        plan, unrotatedOffsets, topLengths,
        fwdStart=fwdStart, fwdEnd=fwdEnd, revEnd=revEnd, productLength=productLength,
    )
    identifier = re.sub(r"[^A-Za-z0-9_.-]", "_", cleanName) or outputKey
    record = SeqRecord(
        Seq(alignedSequence),
        id=identifier,
        name=cleanName,
        description=f"Linear ligation assembly of {len(plan.occurrences)} fragments",
        annotations={"molecule_type": "ds-DNA", "topology": "linear"},
    )
    recordId = _derivedId(operationId, outputKey, "record")
    revisionId = _derivedId(operationId, outputKey, "revision")
    occurrencePlacements = tuple(
        AssemblyOccurrencePlacement(
            occurrenceId=spec.occurrenceId,
            inputRevision=spec.inputRevision,
            orientation=1 if spec.orientation == "forward" else -1,
            unrotatedOffset=fwdStart + unrotatedOffset,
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
        circular=False,
        rejoinCutSplitFeatures=(engineVersion >= 4),
    )
    outerLeft = orientedAssemblyEnds(plan.occurrences[0].inputRevision, plan.occurrences[0].orientation)[0]
    outerRight = orientedAssemblyEnds(plan.occurrences[-1].inputRevision, plan.occurrences[-1].orientation)[1]
    duplexGeometry = DuplexGeometry(
        FragmentSpan(fwdStart, fwdEnd),
        FragmentSpan(revStart, revEnd),
        outerLeft,
        outerRight,
    )
    product = SequenceRevision.fromStoredRecord(
        record,
        moleculeType="DNA",
        recordId=recordId,
        revisionId=revisionId,
        featureIds=tuple(mapping.featureId for mapping in featureMappings),
        duplexGeometry=duplexGeometry,
        outputReference=OutputReference(operationId, outputKey),
    )
    ligationWarnings = (
        _collectLigationRiskNotes(
            tuple(
                (spec.occurrenceId, spec.role, spec.inputRevision, spec.orientation)
                for spec in plan.occurrences
            ),
            targetTopology=plan.targetTopology,
        )
        if engineVersion >= 4
        else ()
    )
    frameWarnings = (
        tuple(
            f"J{jEval.index}: {warn}"
            for jEval in assembledJunctions
            for warn in checkAssemblyJunctionFrame(product, jEval)[2]
        )
        if engineVersion >= 4
        else ()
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
        warnings=tuple(dict.fromkeys((*annotationWarnings, *ligationWarnings, *frameWarnings))),
        engineVersion=engineVersion,
        createdAt=createdAt,
    )


def _assemblePlan(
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
    if plan.targetTopology == "linear":
        return _buildLinearAssembledProduct(
            plan, junctions,
            cleanName=cleanName, operationId=operationId, outputKey=outputKey,
            createdAt=createdAt, engineVersion=engineVersion,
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
    if run.engineVersion not in (1, 2, 3, ASSEMBLY_ENGINE_VERSION):
        raise ValueError(f"Unsupported recorded assembly engine version: {run.engineVersion!r}.")
    if name is None:
        name = run.product.name if run.product is not None else "Construct"
    return _assemblePlan(
        run.plan,
        name=name,
        operationId=run.operationId,
        outputKey=run.outputKey,
        createdAt=run.createdAt,
        engineVersion=run.engineVersion,
    )


@dataclass(frozen=True, slots=True)
class AssemblyOrientationOutcome:
    """One physically distinct valid orientation outcome for an assembly slot list."""

    orientations: tuple[AssemblyOrientation, ...]
    order: tuple[int, ...]
    label: str


@dataclass(frozen=True, slots=True)
class AssemblyOutcomeAnalysis:
    """Valid orientation outcomes, reorderability check, and molecular biology notes."""

    outcomes: tuple[AssemblyOrientationOutcome, ...]
    truncated: bool
    canFixByReorder: bool
    biologyNotes: tuple[str, ...]


def _boothMinimalRotation(text: str) -> str:
    n = len(text)
    if n <= 1:
        return text
    doubled = text + text
    failure = [-1] * (2 * n)
    k = 0
    for j in range(1, 2 * n):
        i = failure[j - k - 1]
        while i != -1 and doubled[j] != doubled[k + i + 1]:
            if doubled[j] < doubled[k + i + 1]:
                k = j - i - 1
            i = failure[i]
        if doubled[j] != doubled[k + i + 1]:
            if doubled[j] < doubled[k]:
                k = j
            failure[j - k] = -1
        else:
            failure[j - k] = i + 1
    return doubled[k:k + n]


def _canonicalCircularKey(sequence: str) -> str:
    upper = sequence.upper()
    rc = reverseComplementBases(upper, "DNA")
    return min(_boothMinimalRotation(upper), _boothMinimalRotation(rc))


def _canonicalLinearKey(sequence: str) -> str:
    upper = sequence.upper()
    return min(upper, reverseComplementBases(upper, "DNA"))


def _linearAlignedSequence(
    revisions: Sequence[SequenceRevision],
    orientations: Sequence[AssemblyOrientation],
) -> str:
    top, bottomAxis, _, _ = _collectAlignedStrands(tuple(zip(revisions, orientations, strict=True)))
    s0 = _orientedLeftStagger(revisions[0], orientations[0])
    fwdStart = max(0, -s0)
    revStart = max(0, s0)
    fwdEnd = fwdStart + len(top)
    return bottomAxis[:fwdStart] + top + bottomAxis[fwdEnd - revStart:]


def _outcomeLabel(
    slots: Sequence[AssemblySlotInput],
    orientations: tuple[AssemblyOrientation, ...],
    *,
    targetTopology: AssemblyTargetTopology,
) -> str:
    if targetTopology == "circular" and len(slots) == 1:
        return "Self-ligation"
    current = tuple(slot[3] for slot in slots)
    if orientations == current:
        return "Current orientation"
    changed = [
        "Backbone" if role == "backbone" else f"Insert {idx}"
        for idx, ((_, role, _, curOri), newOri) in enumerate(zip(slots, orientations, strict=True))
        if curOri != newOri
    ]
    return "Flip " + ", ".join(changed) if changed else "Valid orientation"


def _hasValidPermutation(
    slots: Sequence[AssemblySlotInput],
    *,
    targetTopology: AssemblyTargetTopology,
    visitLimit: int = _MAX_AUTO_ARRANGE_VISITS,
) -> bool:
    revisions = tuple(slot[2] for slot in slots)
    if any(rev is None or not isAssemblySource(rev) for rev in revisions):
        return False
    validRevs: tuple[SequenceRevision, ...] = tuple(rev for rev in revisions if rev is not None)
    count = len(validRevs)
    failedStates: set[tuple[int, int, AssemblyOrientation]] = set()
    visits = 0

    if targetTopology == "circular":
        if not 3 <= count <= _MAX_AUTO_ARRANGE_INSERTS + 1:
            return False
        bbRev = validRevs[0]
        bbOri = slots[0][3]
        inserts = validRevs[1:]
        fullMask = (1 << len(inserts)) - 1

        def searchCircular(
            usedMask: int, prevIdx: int, prevRev: SequenceRevision, prevOri: AssemblyOrientation,
        ) -> bool:
            nonlocal visits
            if usedMask == fullMask:
                return areOrientedEndsCompatible(prevRev, prevOri, bbRev, bbOri)
            stateKey = (usedMask, prevIdx, prevOri)
            if stateKey in failedStates or visits >= visitLimit:
                return False
            visits += 1
            for index, rev in enumerate(inserts):
                bit = 1 << index
                if usedMask & bit:
                    continue
                for orientation in ("forward", "reverse"):
                    if areOrientedEndsCompatible(prevRev, prevOri, rev, orientation):
                        if searchCircular(usedMask | bit, index, rev, orientation):
                            return True
                        if visits >= visitLimit:
                            return False
            failedStates.add(stateKey)
            return False

        return searchCircular(0, -1, bbRev, bbOri)

    if not 2 <= count <= _MAX_AUTO_ARRANGE_INSERTS + 1:
        return False
    fullMask = (1 << count) - 1

    def searchLinear(
        usedMask: int, prevIdx: int, prevRev: SequenceRevision | None, prevOri: AssemblyOrientation,
    ) -> bool:
        nonlocal visits
        if usedMask == fullMask:
            return True
        stateKey = (usedMask, prevIdx, prevOri)
        if stateKey in failedStates or visits >= visitLimit:
            return False
        visits += 1
        for index, rev in enumerate(validRevs):
            bit = 1 << index
            if usedMask & bit:
                continue
            for orientation in ("forward", "reverse"):
                if prevRev is None or areOrientedEndsCompatible(prevRev, prevOri, rev, orientation):
                    if searchLinear(usedMask | bit, index, rev, orientation):
                        return True
                    if visits >= visitLimit:
                        return False
        failedStates.add(stateKey)
        return False

    return searchLinear(0, -1, None, "forward")


def _slotDisplayLabel(idx: int, role: AssemblyRole, revision: SequenceRevision) -> str:
    base = "Backbone" if role == "backbone" else f"Insert {idx}"
    name = (revision.name or "").strip()
    return f"{base} ({name})" if name else base


def _collectLigationRiskNotes(
    slots: Sequence[AssemblySlotInput],
    *,
    targetTopology: AssemblyTargetTopology,
) -> tuple[str, ...]:
    notes: list[str] = []
    n = len(slots)
    if targetTopology == "circular" and n >= 2:
        _, _, bbRev, bbOri = slots[0]
        if bbRev is not None and isAssemblySource(bbRev) and areOrientedEndsCompatible(
            bbRev, bbOri, bbRev, bbOri,
        ):
            notes.append(
                "Backbone ends are self-compatible — dephosphorylate vector (CIP/rSAP) "
                "to prevent empty-vector self-ligation."
            )

    if n >= 2:
        for idx, (_, role, rev, ori) in enumerate(slots):
            if role != "insert" or rev is None or not isAssemblySource(rev) or rev.duplexGeometry is None:
                continue
            oppOri = _oppositeOrientation(ori)
            if (
                _orientedForwardSequence(rev, ori).upper() == _orientedForwardSequence(rev, oppOri).upper()
                and orientedAssemblyEnds(rev, ori) == orientedAssemblyEnds(rev, oppOri)
            ):
                continue
            leftIdx = (idx - 1) % n if targetTopology == "circular" else (idx - 1 if idx > 0 else None)
            rightIdx = (idx + 1) % n if targetTopology == "circular" else (idx + 1 if idx + 1 < n else None)
            neighborsOk = True
            hasNeighbor = False
            if leftIdx is not None:
                _, _, lRev, lOri = slots[leftIdx]
                if lRev is None or not isAssemblySource(lRev):
                    neighborsOk = False
                else:
                    hasNeighbor = True
                    if not (
                        areOrientedEndsCompatible(lRev, lOri, rev, ori)
                        and areOrientedEndsCompatible(lRev, lOri, rev, oppOri)
                    ):
                        neighborsOk = False
            if neighborsOk and rightIdx is not None:
                _, _, rRev, rOri = slots[rightIdx]
                if rRev is None or not isAssemblySource(rRev):
                    neighborsOk = False
                else:
                    hasNeighbor = True
                    if not (
                        areOrientedEndsCompatible(rev, ori, rRev, rOri)
                        and areOrientedEndsCompatible(rev, oppOri, rRev, rOri)
                    ):
                        neighborsOk = False
            if neighborsOk and hasNeighbor:
                label = _slotDisplayLabel(idx, role, rev)
                notes.append(
                    f"{label} can also ligate in the reverse orientation — screen clones for insert orientation."
                )

    for idx, (_, role, rev, ori) in enumerate(slots):
        if role != "insert" or rev is None or not isAssemblySource(rev):
            continue
        if areOrientedEndsCompatible(rev, ori, rev, ori):
            label = _slotDisplayLabel(idx, role, rev)
            notes.append(
                f"{label} has self-compatible ends and may self-circularize or form tandem concatamers."
            )

    if n >= 3:
        for i in range(n):
            _, iRole, iRev, iOri = slots[i]
            if iRev is None or not isAssemblySource(iRev):
                continue
            jCandidates = (
                [j for j in range(n) if j != i and j != (i + 1) % n]
                if targetTopology == "circular"
                else list(range(i + 2, n))
            )
            for j in jCandidates:
                _, jRole, jRev, jOri = slots[j]
                if jRev is None or not isAssemblySource(jRev):
                    continue
                if targetTopology == "circular":
                    skipped: list[int] = []
                    cursor = (i + 1) % n
                    while cursor != j:
                        skipped.append(cursor)
                        cursor = (cursor + 1) % n
                else:
                    skipped = list(range(i + 1, j))
                skippedInsertLabels = [
                    _slotDisplayLabel(k, slots[k][1], slots[k][2])
                    if slots[k][2] is not None
                    else f"Insert {k}"
                    for k in skipped
                    if slots[k][1] == "insert"
                ]
                if not skippedInsertLabels:
                    continue
                compatibleSkip = areOrientedEndsCompatible(iRev, iOri, jRev, jOri) or (
                    jRole == "insert"
                    and areOrientedEndsCompatible(iRev, iOri, jRev, _oppositeOrientation(jOri))
                )
                if compatibleSkip:
                    leftLabel = _slotDisplayLabel(i, iRole, iRev)
                    rightLabel = _slotDisplayLabel(j, jRole, jRev)
                    skippedText = ", ".join(skippedInsertLabels)
                    notes.append(
                        f"Non-adjacent {leftLabel} and {rightLabel} share compatible ends — "
                        f"risk of {skippedText} dropout."
                    )

    return tuple(dict.fromkeys(notes))


def _collectBiologyNotes(
    slots: Sequence[AssemblySlotInput],
    *,
    targetTopology: AssemblyTargetTopology,
) -> tuple[str, ...]:
    notes: list[str] = list(_collectLigationRiskNotes(slots, targetTopology=targetTopology))
    hasBothOh = False
    hasSingleNickOh = False
    n = len(slots)
    if n >= 1:
        pairCount = n if targetTopology == "circular" else max(0, n - 1)
        for i in range(pairCount):
            _, _, lRev, lOri = slots[i]
            _, _, rRev, rOri = slots[(i + 1) % n]
            if lRev is None or rRev is None or not isAssemblySource(lRev) or not isAssemblySource(rRev):
                continue
            lEnd = orientedAssemblyEnds(lRev, lOri)[1]
            rEnd = orientedAssemblyEnds(rRev, rOri)[0]
            if lEnd is None or rEnd is None:
                continue
            lChem, rChem = lEnd.fivePrimeChemistry, rEnd.fivePrimeChemistry
            if lChem == "hydroxyl" and rChem == "hydroxyl":
                hasBothOh = True
            elif lChem == "hydroxyl" or rChem == "hydroxyl":
                hasSingleNickOh = True
    if hasBothOh:
        notes.append(
            "Both facing ends at one or more junctions lack a 5′ phosphate (5′-OH) — "
            "phosphorylate with T4 PNK or use 5′-phosphorylated primers before ligation."
        )
    elif hasSingleNickOh:
        notes.append(
            "One or more junctions carry a single-strand 5′-OH nick (5′-OH / 5′-PO4) — "
            "E. coli LigA repairs single nicks in vivo, or phosphorylate with T4 PNK to seal both strands in vitro."
        )
    return tuple(notes)


def _analyzeCircularOutcomes(
    slots: Sequence[AssemblySlotInput],
    revisions: tuple[SequenceRevision, ...],
    currentOrientations: tuple[AssemblyOrientation, ...],
    *,
    maxOutcomes: int,
) -> tuple[tuple[AssemblyOrientationOutcome, ...], bool]:
    order = tuple(range(len(slots)))
    outcomes: list[AssemblyOrientationOutcome] = []
    seenKeys: set[str] = set()
    truncated = False

    if len(slots) == 1:
        bbRev, bbOri = revisions[0], currentOrientations[0]
        if areOrientedEndsCompatible(bbRev, bbOri, bbRev, bbOri):
            outcomes.append(AssemblyOrientationOutcome((bbOri,), order, "Self-ligation"))
        return tuple(outcomes), False

    bbRev, bbOri = revisions[0], currentOrientations[0]
    chosen: list[AssemblyOrientation] = [bbOri]

    def searchCircularOrientations(idx: int, prevRev: SequenceRevision, prevOri: AssemblyOrientation) -> None:
        nonlocal truncated
        if truncated:
            return
        if idx == len(revisions):
            if not areOrientedEndsCompatible(prevRev, prevOri, bbRev, bbOri):
                return
            candidate = tuple(chosen)
            seq = "".join(
                _orientedForwardSequence(rev, ori)
                for rev, ori in zip(revisions, candidate, strict=True)
            )
            key = _canonicalCircularKey(seq)
            if key in seenKeys:
                return
            if len(outcomes) >= maxOutcomes:
                truncated = True
                return
            seenKeys.add(key)
            outcomes.append(AssemblyOrientationOutcome(
                candidate,
                order,
                _outcomeLabel(slots, candidate, targetTopology="circular"),
            ))
            return
        currRev = revisions[idx]
        curOri = currentOrientations[idx]
        for ori in (curOri, _oppositeOrientation(curOri)):
            if areOrientedEndsCompatible(prevRev, prevOri, currRev, ori):
                chosen.append(ori)
                searchCircularOrientations(idx + 1, currRev, ori)
                chosen.pop()
                if truncated:
                    return

    searchCircularOrientations(1, bbRev, bbOri)
    return tuple(outcomes), truncated


def _analyzeLinearOutcomes(
    slots: Sequence[AssemblySlotInput],
    revisions: tuple[SequenceRevision, ...],
    currentOrientations: tuple[AssemblyOrientation, ...],
    *,
    maxOutcomes: int,
) -> tuple[tuple[AssemblyOrientationOutcome, ...], bool]:
    order = tuple(range(len(slots)))
    outcomes: list[AssemblyOrientationOutcome] = []
    seenKeys: set[str] = set()
    truncated = False
    chosen: list[AssemblyOrientation] = []

    def searchLinearOrientations(
        idx: int, prevRev: SequenceRevision | None, prevOri: AssemblyOrientation,
    ) -> None:
        nonlocal truncated
        if truncated:
            return
        if idx == len(revisions):
            candidate = tuple(chosen)
            key = _canonicalLinearKey(_linearAlignedSequence(revisions, candidate))
            if key in seenKeys:
                return
            if len(outcomes) >= maxOutcomes:
                truncated = True
                return
            seenKeys.add(key)
            outcomes.append(AssemblyOrientationOutcome(
                candidate,
                order,
                _outcomeLabel(slots, candidate, targetTopology="linear"),
            ))
            return
        currRev = revisions[idx]
        curOri = currentOrientations[idx]
        for ori in (curOri, _oppositeOrientation(curOri)):
            if prevRev is None or areOrientedEndsCompatible(prevRev, prevOri, currRev, ori):
                chosen.append(ori)
                searchLinearOrientations(idx + 1, currRev, ori)
                chosen.pop()
                if truncated:
                    return

    searchLinearOrientations(0, None, "forward")
    return tuple(outcomes), truncated


def analyzeAssemblyOutcomes(
    slots: Sequence[AssemblySlotInput],
    *,
    targetTopology: AssemblyTargetTopology = "circular",
    maxOutcomes: int = 32,
    checkReorder: bool = True,
    isCanceled: Callable[[], bool] | None = None,
) -> AssemblyOutcomeAnalysis:
    """Enumerate distinct valid orientation outcomes, reorderability, and biology notes."""
    if targetTopology not in ("circular", "linear"):
        raise ValueError("Assembly targetTopology must be 'circular' or 'linear'.")
    if type(maxOutcomes) is not int or maxOutcomes < 1:
        raise ValueError("maxOutcomes must be a positive integer.")

    biologyNotes = _collectBiologyNotes(slots, targetTopology=targetTopology)
    minSlots = 1 if targetTopology == "circular" else 2
    if len(slots) < minSlots or any(
        rev is None or not isAssemblySource(rev) for _, _, rev, _ in slots
    ):
        return AssemblyOutcomeAnalysis(
            outcomes=(),
            truncated=False,
            canFixByReorder=False,
            biologyNotes=biologyNotes,
        )

    revisions: tuple[SequenceRevision, ...] = tuple(
        slot[2] for slot in slots if slot[2] is not None
    )
    currentOrientations: tuple[AssemblyOrientation, ...] = tuple(slot[3] for slot in slots)
    if targetTopology == "circular":
        outcomes, truncated = _analyzeCircularOutcomes(
            slots, revisions, currentOrientations, maxOutcomes=maxOutcomes,
        )
    else:
        outcomes, truncated = _analyzeLinearOutcomes(
            slots, revisions, currentOrientations, maxOutcomes=maxOutcomes,
        )

    canFixByReorder = False
    if not (isCanceled is not None and isCanceled()) and not outcomes and checkReorder and (
        (targetTopology == "circular" and 3 <= len(slots) <= _MAX_AUTO_ARRANGE_INSERTS + 1)
        or (targetTopology == "linear" and 2 <= len(slots) <= _MAX_AUTO_ARRANGE_INSERTS + 1)
    ):
        canFixByReorder = _hasValidPermutation(slots, targetTopology=targetTopology)

    return AssemblyOutcomeAnalysis(
        outcomes=outcomes,
        truncated=truncated,
        canFixByReorder=canFixByReorder,
        biologyNotes=biologyNotes,
    )
