"""Pin source revisions in the backbone and insert slots of an Assembly session."""

from __future__ import annotations

from dataclasses import InitVar, dataclass, fields, is_dataclass, replace
from itertools import pairwise
from typing import Literal
from uuid import uuid4

from openplasmid.application.pcr_session import AssemblyPcrInput
from openplasmid.domain.fragments import DNAFragment
from openplasmid.domain.primers import PrimerBinding
from openplasmid.domain.provenance import OutputReference
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.operations.assembly import (
    AssemblyInputSpec,
    AssemblyOrientation,
    AssemblyPlan,
    AssemblyRole,
    AssemblySlotInput,
    AssemblyTargetTopology,
    JunctionEvaluation,
    areOrientedEndsCompatible,
    evaluateAssemblyInputs,
    isAssemblySource,
)
from openplasmid.operations.restriction import RestrictionDigest
from openplasmid.storage.revision_codec import sameRevisionSnapshot


def _sameOutputEvidence(recorded: object, offered: object) -> bool:
    """Compare immutable output fields, preserving IDs and the types of coordinates and flags."""
    if recorded is offered:
        return True
    if type(recorded) is not type(offered):
        return False
    if isinstance(recorded, SequenceRevision):
        return sameRevisionSnapshot(recorded, offered)
    if isinstance(recorded, tuple):
        return len(recorded) == len(offered) and all(
            _sameOutputEvidence(a, b) for a, b in zip(recorded, offered, strict=True)
        )
    if is_dataclass(recorded):
        return all(_sameOutputEvidence(getattr(recorded, field.name), getattr(offered, field.name))
                   for field in fields(recorded))
    return recorded == offered


@dataclass(frozen=True, slots=True)
class AssemblyDigestInput:
    """A recorded fragment and the restriction run that produced it."""

    run: RestrictionDigest
    fragment: DNAFragment

    @property
    def revision(self) -> SequenceRevision:
        return self.fragment.revision


@dataclass(frozen=True, slots=True)
class AssemblySource:
    """A pinned revision or a product from a recorded run.

    If recordedIndex is supplied, check the product at that index in the run.
    Otherwise find the product by its output key.
    """

    label: str
    value: SequenceRevision | AssemblyDigestInput | AssemblyPcrInput
    recordedIndex: InitVar[int | None] = None
    sourceOriginOffsets: tuple[int, ...] = ()
    upstreamSource: AssemblySource | None = None
    endModification: Literal["CIP", "PNK", "Blunt"] | None = None
    retainedStart: int = 0
    retainedEnd: int | None = None

    def __post_init__(self, recordedIndex: int | None) -> None:
        if not isAssemblySource(self.revision):
            raise ValueError("Choose a DNA input that is linear or has unspecified topology.")
        value = self.value
        if isinstance(value, AssemblyDigestInput) and not self.sourceOriginOffsets:
            object.__setattr__(self, "sourceOriginOffsets", value.fragment.sourceOriginOffsets)
        if type(self.sourceOriginOffsets) is not tuple or any(
            type(offset) is not int or not 0 <= offset < len(self.revision)
            for offset in self.sourceOriginOffsets
        ):
            raise ValueError(
                "sourceOriginOffsets must be a tuple of valid zero-based input indices."
            )
        if (self.upstreamSource is None) != (self.endModification is None):
            raise ValueError("upstreamSource and endModification must be provided together.")
        if self.upstreamSource is not None:
            if not isinstance(value, SequenceRevision):
                raise ValueError("End-modified assembly sources must hold the modified SequenceRevision.")
            parentRev = self.upstreamSource.revision
            endBound = len(parentRev) if self.retainedEnd is None else self.retainedEnd
            object.__setattr__(self, "retainedEnd", endBound)
            if (
                type(self.retainedStart) is not int
                or type(endBound) is not int
                or not 0 <= self.retainedStart < endBound <= len(parentRev)
                or endBound - self.retainedStart != len(self.revision)
            ):
                raise ValueError("End-modified assembly source retained bounds must match the child length.")
        if isinstance(value, SequenceRevision):
            return
        if isinstance(value, AssemblyDigestInput):
            offered, outputs = value.fragment, value.run.fragments
            parentIds = (offered.sourceRevisionId,)
        else:
            offered, outputs = value.product, value.run.products
            bindings = (offered.forwardBinding, offered.reverseBinding)
            if not all(isinstance(binding, PrimerBinding) for binding in bindings):
                raise ValueError("The selected output has incomplete preparation evidence.")
            parentIds = tuple(binding.templateRevisionId for binding in bindings)
        if value.run.status != "completed":
            raise ValueError("Choose an output from a completed preparation.")
        reference = self.outputReference
        if (reference is None or reference.operationId != value.run.operationId
                or offered.operationId != value.run.operationId or offered.outputKey != reference.outputKey
                or any(parentId != value.run.template.revisionId for parentId in parentIds)):
            raise ValueError("The selected output does not match its recorded preparation.")
        if recordedIndex is None:
            recorded = next((item for item in outputs if item.outputKey == offered.outputKey), None)
        elif 0 <= recordedIndex < len(outputs):
            recorded = outputs[recordedIndex]
        else:
            recorded = None
        if not _sameOutputEvidence(recorded, offered):
            raise ValueError("The selected output differs from the one stored in its preparation.")

    @property
    def revision(self) -> SequenceRevision:
        return self.value if isinstance(self.value, SequenceRevision) else self.value.revision

    @property
    def sourceRevision(self) -> SequenceRevision:
        """The original record pinned for this input, including the template of a recorded run."""
        if isinstance(self.value, SequenceRevision):
            return self.value
        return self.value.run.template

    @property
    def sourceRevisionId(self) -> str:
        return self.sourceRevision.revisionId

    @property
    def outputReference(self) -> OutputReference | None:
        return self.revision.outputReference


@dataclass(frozen=True, slots=True)
class AssemblyOccurrence:
    """An Assembly slot whose ID survives reordering and source changes."""

    occurrenceId: str
    source: AssemblySource | None = None
    orientation: AssemblyOrientation = "forward"


class AssemblySession:
    """Maintain one primary slot and an ordered list of insert slots in memory."""

    def __init__(self) -> None:
        self._targetTopology: AssemblyTargetTopology = "circular"
        self._backbone = self._emptySlot()
        self._inserts = [self._emptySlot()]

    @staticmethod
    def _emptySlot() -> AssemblyOccurrence:
        return AssemblyOccurrence(uuid4().hex)

    @property
    def targetTopology(self) -> AssemblyTargetTopology:
        return self._targetTopology

    def setTargetTopology(self, topology: AssemblyTargetTopology) -> None:
        """Switch between circular and linear assembly topology."""
        if topology not in ("circular", "linear"):
            raise ValueError("Assembly targetTopology must be 'circular' or 'linear'.")
        self._targetTopology = topology
        if topology == "linear" and not self._inserts:
            self._inserts.append(self._emptySlot())

    @property
    def backbone(self) -> AssemblyOccurrence:
        return self._backbone

    @property
    def inserts(self) -> tuple[AssemblyOccurrence, ...]:
        return tuple(self._inserts)

    @property
    def occurrences(self) -> tuple[AssemblyOccurrence, ...]:
        return (self._backbone, *self._inserts)

    @property
    def plannedJunctions(self) -> tuple[tuple[AssemblyOccurrence, AssemblyOccurrence], ...]:
        """List adjacent slots in planned topology order, including empty slots."""
        occurrences = self.occurrences
        if self._targetTopology == "circular":
            if len(occurrences) == 1:
                return ((occurrences[0], occurrences[0]),)
            return tuple(pairwise((*occurrences, self.backbone)))
        if len(occurrences) < 2:
            return ()
        return tuple(pairwise(occurrences))

    def assign(
        self,
        source: AssemblySource,
        occurrenceId: str | None,
        orientation: AssemblyOrientation = "forward",
    ) -> AssemblyOccurrence:
        """Pin a source in an existing slot, or append a new insert when ID is absent."""
        if orientation not in ("forward", "reverse"):
            raise ValueError("Assembly orientation must be 'forward' or 'reverse'.")
        if occurrenceId is None:
            if len(self.occurrences) >= 9:
                raise ValueError("An Assembly plan supports at most 9 fragments.")
            occurrence = replace(self._emptySlot(), source=source, orientation=orientation)
            self._inserts.append(occurrence)
            return occurrence
        occurrence = AssemblyOccurrence(occurrenceId, source, orientation)
        self._replaceOccurrence(occurrence)
        return occurrence

    def addEmptySlot(self) -> AssemblyOccurrence:
        """Append a new empty insert/fragment slot (up to 9 total)."""
        if len(self.occurrences) >= 9:
            raise ValueError("An Assembly plan supports at most 9 fragments.")
        slot = self._emptySlot()
        self._inserts.append(slot)
        return slot

    def moveInsert(self, occurrenceId: str, destinationIndex: int) -> None:
        """Move an insert to a zero-based destination index in the insert list."""
        index = self._insertIndex(occurrenceId)
        if not 0 <= destinationIndex < len(self._inserts):
            raise ValueError("The destination must be within the current insert list.")
        self._inserts.insert(destinationIndex, self._inserts.pop(index))

    def reorder(self, occurrenceId: str, offset: int) -> None:
        """Move an insert relative to its current position."""
        index = self._insertIndex(occurrenceId)
        self.moveInsert(occurrenceId, index + offset)

    def flip(self, occurrenceId: str) -> None:
        """Reverse a pinned orientation choice while preserving its recorded input."""
        occurrence = next(
            (item for item in self.occurrences if item.occurrenceId == occurrenceId), None,
        )
        if occurrence is None or occurrence.source is None:
            raise ValueError("Choose a source before setting its orientation.")
        orientation = "reverse" if occurrence.orientation == "forward" else "forward"
        self._replaceOccurrence(replace(occurrence, orientation=orientation))

    def applyOrientations(self, orientations: tuple[AssemblyOrientation, ...]) -> None:
        """Apply an orientation tuple across all staged occurrences."""
        occurrences = self.occurrences
        if len(orientations) != len(occurrences):
            raise ValueError("Orientation count must match the staged occurrences.")
        if any(ori not in ("forward", "reverse") for ori in orientations):
            raise ValueError("Each orientation must be 'forward' or 'reverse'.")
        for occ, ori in zip(occurrences, orientations, strict=True):
            if occ.source is None and ori != occ.orientation:
                raise ValueError("Choose a source before setting its orientation.")
        self._backbone = replace(self._backbone, orientation=orientations[0])
        self._inserts = [
            replace(occ, orientation=ori)
            for occ, ori in zip(self._inserts, orientations[1:], strict=True)
        ]

    def setSelfLigation(self, enabled: bool) -> None:
        """Toggle single-fragment circular self-ligation mode."""
        if enabled:
            if self._targetTopology != "circular" or self._backbone.source is None:
                raise ValueError(
                    "Self-ligation requires circular topology with an assigned backbone."
                )
            self._inserts = []
        elif not self._inserts:
            self._inserts.append(self._emptySlot())

    def remove(self, occurrenceId: str) -> None:
        """Remove an insert or release the backbone pin."""
        if occurrenceId == self._backbone.occurrenceId:
            self._backbone = self._emptySlot()
            if not self._inserts:
                self._inserts.append(self._emptySlot())
            return
        self._inserts.pop(self._insertIndex(occurrenceId))
        if not self._inserts and (self._targetTopology != "circular" or self._backbone.source is None):
            self._inserts.append(self._emptySlot())

    def replaceArrangement(self, inserts: tuple[AssemblyOccurrence, ...]) -> None:
        """Replace staged insert order and orientations while preserving slot IDs and sources."""
        existingById = {item.occurrenceId: item for item in self._inserts}
        if (
            len(inserts) != len(self._inserts)
            or {item.occurrenceId for item in inserts} != set(existingById)
            or any(item.source != existingById[item.occurrenceId].source for item in inserts)
        ):
            raise ValueError("Rearranged inserts must keep the exact staged insert slots.")
        self._inserts = list(inserts)

    def replaceLinearArrangement(self, occurrences: tuple[AssemblyOccurrence, ...]) -> None:
        """Replace full slot order and orientations for linear assembly while keeping IDs and sources."""
        existingById = {item.occurrenceId: item for item in self.occurrences}
        if (
            len(occurrences) != len(existingById)
            or len(occurrences) < 2
            or {item.occurrenceId for item in occurrences} != set(existingById)
            or any(item.source != existingById[item.occurrenceId].source for item in occurrences)
        ):
            raise ValueError("Rearranged linear occurrences must keep the exact staged slots.")
        self._backbone = occurrences[0]
        self._inserts = list(occurrences[1:])

    def clear(self, *, preserveTopology: bool = False) -> None:
        """Release all pins and return to two empty starting roles (optionally keeping topology)."""
        if not preserveTopology:
            self._targetTopology = "circular"
        self._backbone = self._emptySlot()
        self._inserts = [self._emptySlot()]

    def _replaceOccurrence(self, occurrence: AssemblyOccurrence) -> None:
        if occurrence.occurrenceId == self._backbone.occurrenceId:
            self._backbone = occurrence
        else:
            self._inserts[self._insertIndex(occurrence.occurrenceId)] = occurrence

    def _insertIndex(self, occurrenceId: str) -> int:
        for index, item in enumerate(self._inserts):
            if item.occurrenceId == occurrenceId:
                return index
        raise ValueError("This Assembly insert slot is no longer available.")


def sessionSlotInputs(session: AssemblySession) -> tuple[AssemblySlotInput, ...]:
    """Snapshot ordered slot coordinates and revisions from an AssemblySession for evaluation."""
    slots: list[AssemblySlotInput] = []
    for index, occurrence in enumerate(session.occurrences):
        role: AssemblyRole = "backbone" if index == 0 else "insert"
        revision = occurrence.source.revision if occurrence.source is not None else None
        slots.append((occurrence.occurrenceId, role, revision, occurrence.orientation))
    return tuple(slots)


def evaluateSessionJunctions(session: AssemblySession) -> tuple[JunctionEvaluation, ...]:
    """Evaluate live junctions directly from an AssemblySession, including empty slots."""
    return evaluateAssemblyInputs(
        sessionSlotInputs(session),
        targetTopology=session.targetTopology,
    )


def buildPlanFromSession(session: AssemblySession) -> AssemblyPlan | None:
    """Convert a fully occupied AssemblySession into an AssemblyPlan, or None if incomplete."""
    occurrences = session.occurrences
    minCount = 1 if session.targetTopology == "circular" else 2
    if len(occurrences) < minCount or any(item.source is None for item in occurrences):
        return None
    specs = []
    for index, occurrence in enumerate(occurrences):
        source = occurrence.source
        assert source is not None
        role: AssemblyRole = "backbone" if index == 0 else "insert"
        originOffsets = source.sourceOriginOffsets
        if not originOffsets and isinstance(source.value, AssemblyDigestInput):
            originOffsets = source.value.fragment.sourceOriginOffsets
        specs.append(AssemblyInputSpec(
            occurrenceId=occurrence.occurrenceId,
            role=role,
            orientation=occurrence.orientation,
            inputRevision=source.revision,
            sourceRevisionId=source.sourceRevisionId,
            outputReference=source.outputReference,
            sourceOriginOffsets=originOffsets,
        ))
    return AssemblyPlan(occurrences=tuple(specs), targetTopology=session.targetTopology)


_MAX_AUTO_ARRANGE_INSERTS = 8
_MAX_AUTO_ARRANGE_VISITS = 50_000


def _autoArrangeLinear(session: AssemblySession) -> bool:
    occurrences = session.occurrences
    if (
        not 2 <= len(occurrences) <= _MAX_AUTO_ARRANGE_INSERTS + 1
        or any(item.source is None for item in occurrences)
    ):
        return False
    if all(j.status == "compatible" for j in evaluateSessionJunctions(session)):
        return False
    revisions = tuple(occ.source.revision for occ in occurrences if occ.source is not None)
    fullMask = (1 << len(occurrences)) - 1
    chosen: list[AssemblyOccurrence] = []
    failedStates: set[tuple[int, int, AssemblyOrientation]] = set()
    visits = 0

    def search(
        usedMask: int, prevIdx: int, prevRev: SequenceRevision | None, prevOri: AssemblyOrientation,
    ) -> bool:
        nonlocal visits
        if usedMask == fullMask:
            return True
        stateKey = (usedMask, prevIdx, prevOri)
        if stateKey in failedStates or visits >= _MAX_AUTO_ARRANGE_VISITS:
            return False
        visits += 1
        for index, (occ, rev) in enumerate(zip(occurrences, revisions, strict=True)):
            bit = 1 << index
            if usedMask & bit:
                continue
            for orientation in ("forward", "reverse"):
                if prevRev is None or areOrientedEndsCompatible(prevRev, prevOri, rev, orientation):
                    chosen.append(replace(occ, orientation=orientation))
                    if search(usedMask | bit, index, rev, orientation):
                        return True
                    chosen.pop()
                    if visits >= _MAX_AUTO_ARRANGE_VISITS:
                        return False
        failedStates.add(stateKey)
        return False

    if not search(0, -1, None, "forward"):
        return False
    session.replaceLinearArrangement(tuple(chosen))
    return True


def autoArrangeInserts(session: AssemblySession) -> bool:
    """Reorder and orient staged fragments for a compatible junction chain.

    In circular mode, keeps the backbone slot fixed and searches permutations and
    orientations of up to 8 inserts. In linear mode, searches permutations and
    orientations across all staged fragments. Returns True only if the arrangement changed.
    """
    if session.targetTopology == "linear":
        return _autoArrangeLinear(session)
    backbone = session.backbone
    inserts = session.inserts
    if (
        backbone.source is None
        or not 1 <= len(inserts) <= _MAX_AUTO_ARRANGE_INSERTS
        or any(item.source is None for item in inserts)
    ):
        return False
    if all(j.status == "compatible" for j in evaluateSessionJunctions(session)):
        return False
    backboneRev = backbone.source.revision
    backboneOri = backbone.orientation
    revisions = tuple(occ.source.revision for occ in inserts if occ.source is not None)
    # Fast fail unless distinct opener/closer inserts can connect both ends of the backbone.
    openers = [
        index for index, rev in enumerate(revisions)
        if any(areOrientedEndsCompatible(backboneRev, backboneOri, rev, ori) for ori in ("forward", "reverse"))
    ]
    closers = [
        index for index, rev in enumerate(revisions)
        if any(areOrientedEndsCompatible(rev, ori, backboneRev, backboneOri) for ori in ("forward", "reverse"))
    ]
    if not openers or not closers:
        return False
    if len(inserts) > 1 and len(set(openers) | set(closers)) < 2:
        return False

    fullMask = (1 << len(inserts)) - 1
    chosen: list[AssemblyOccurrence] = []
    failedStates: set[tuple[int, int, AssemblyOrientation]] = set()
    visits = 0

    def search(usedMask: int, prevIdx: int, prevRev: SequenceRevision, prevOri: AssemblyOrientation) -> bool:
        nonlocal visits
        if usedMask == fullMask:
            return areOrientedEndsCompatible(prevRev, prevOri, backboneRev, backboneOri)
        stateKey = (usedMask, prevIdx, prevOri)
        if stateKey in failedStates or visits >= _MAX_AUTO_ARRANGE_VISITS:
            return False
        visits += 1
        for index, (occ, rev) in enumerate(zip(inserts, revisions, strict=True)):
            bit = 1 << index
            if usedMask & bit:
                continue
            for orientation in ("forward", "reverse"):
                if areOrientedEndsCompatible(prevRev, prevOri, rev, orientation):
                    chosen.append(replace(occ, orientation=orientation))
                    if search(usedMask | bit, index, rev, orientation):
                        return True
                    chosen.pop()
                    if visits >= _MAX_AUTO_ARRANGE_VISITS:
                        return False
        failedStates.add(stateKey)
        return False

    if not search(0, -1, backboneRev, backboneOri):
        return False
    session.replaceArrangement(tuple(chosen))
    return True
