"""Pure provenance DAG value models and coordinate tracing for sequence ancestry."""

from collections.abc import Callable
from dataclasses import dataclass, field
from typing import Literal

from openplasmid.domain.coordinates import SelectionSegment
from openplasmid.domain.fragments import FragmentEnd
from openplasmid.domain.provenance import OutputReference
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.operations.assembly import AssemblyRun, AssemblyTargetTopology, JunctionEvaluation
from openplasmid.operations.pcr import PcrRun, PcrSourceRole
from openplasmid.operations.restriction import RestrictionDigest


HistoryStatus = Literal["source", "recorded", "missing", "malformed", "cycle", "unsupported"]
HistoryOperation = Literal["digest", "pcr", "assembly", "annotation", "name", "end_modification"]
HistoryRole = PcrSourceRole | Literal["parent", "backbone", "insert"]
RecordedRun = RestrictionDigest | PcrRun | AssemblyRun
GibsonPedigree = tuple[tuple[SequenceRevision, tuple[SequenceRevision, ...]], ...]


@dataclass(frozen=True, slots=True)
class GoldenGatePedigreeParent:
    """One recorded Golden Gate parent slot preserving explicit ordinal and role."""

    slotOrdinal: int
    partRole: Literal["backbone", "insert"]
    revision: SequenceRevision


@dataclass(frozen=True, slots=True)
class GoldenGatePedigreeEntry:
    """Recorded Golden Gate construct pedigree and design metadata for History and reports."""

    product: SequenceRevision
    parents: tuple[GoldenGatePedigreeParent, ...]
    hasSavedDesign: bool = False
    snapshotVersion: int | None = None
    enzymeName: str | None = None
    protocolMode: str | None = None
    grammarPreset: str | None = None
    discrepancies: tuple[str, ...] = ()
    unrecordedDraftSlots: tuple[str, ...] = ()

    @property
    def evidenceTier(self) -> Literal["Designed / In-silico", "User-reported"]:
        return "Designed / In-silico" if (self.hasSavedDesign and not self.discrepancies) else "User-reported"


GoldenGatePedigree = tuple[GoldenGatePedigreeEntry, ...]


class HistoryCanceled(Exception):
    """Stop a history request before returning a partial view."""


class HistoryEvidenceChanged(ValueError):
    """The project no longer corroborates a previously displayed ancestry claim."""


@dataclass(frozen=True, slots=True)
class HistorySpan:
    """One ordered half-open mapping in the stored source and product axes."""

    sourceSpan: SelectionSegment
    productSpan: SelectionSegment
    orientation: Literal[1, -1]


@dataclass(frozen=True, slots=True)
class HistoryInput:
    """One source role and its ordered spans, including overlaps in PCR evidence."""

    role: HistoryRole
    sourceRevisionId: str
    sourceName: str
    spans: tuple[HistorySpan, ...]
    occurrenceId: str | None = None
    primerSequence: str | None = None
    primerTailLength: int = 0
    primerFivePrimePhosphate: bool | None = None


@dataclass(frozen=True, slots=True)
class HistoryTrace:
    """A terminal contribution mapped onto the requested product's stored axis."""

    role: HistoryRole
    sourceRevisionId: str
    sourceName: str
    span: HistorySpan
    status: HistoryStatus


@dataclass(frozen=True, slots=True)
class HistoryNode:
    """A recorded revision and the operation that produced it or the reason tracing stopped."""

    revision: SequenceRevision
    reference: OutputReference | None
    status: HistoryStatus
    detail: str
    isPersisted: bool
    operation: HistoryOperation | None = None
    inputs: tuple[HistoryInput, ...] = ()
    candidateRevisionId: str | None = None
    engineVersion: str | None = None
    createdAt: str | None = None
    settings: tuple[tuple[str, str], ...] = ()
    canOpenSnapshot: bool = True
    checkStoredEvidence: bool = False
    originOffset: int | None = None
    junctions: tuple[JunctionEvaluation, ...] = ()
    operationSummary: str = ""
    targetTopology: AssemblyTargetTopology | None = None
    pcrEndMode: str | None = None
    notes: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class RecordedHistory:
    """Sequence revisions in ancestor-first order. Primer uses are attached to their operations."""

    rootRevisionId: str
    nodes: tuple[HistoryNode, ...]
    _verifier: Callable[..., None] | None = field(default=None, repr=False, compare=False)
    gibsonPedigree: GibsonPedigree = ()
    goldenGatePedigree: GoldenGatePedigree = ()
    gibsonDesignRevisionIds: frozenset[str] = frozenset()

    def gibsonSnapshots(self) -> dict[str, SequenceRevision]:
        """Index the named snapshots in user-reported Gibson parentage."""
        return {
            revision.revisionId: revision
            for product, parents in self.gibsonPedigree
            for revision in (product, *parents)
        }

    def goldenGateSnapshots(self) -> dict[str, SequenceRevision]:
        """Index the named snapshots in recorded Golden Gate parentage."""
        snapshots: dict[str, SequenceRevision] = {}
        for entry in self.goldenGatePedigree:
            snapshots[entry.product.revisionId] = entry.product
            for parent in entry.parents:
                snapshots[parent.revision.revisionId] = parent.revision
        return snapshots

    def node(self, revisionId: str) -> HistoryNode:
        """Look up an exact sequence snapshot; raise KeyError for an absent revision."""
        for node in self.nodes:
            if node.revision.revisionId == revisionId:
                return node
        raise KeyError(revisionId)

    def verifyStoredEvidence(
        self, project: object, *, isCanceled: Callable[[], bool] | None = None,
    ) -> None:
        """Recheck the displayed project relationships before using them for navigation or export."""
        _checkCancellation(isCanceled)
        if self._verifier is not None:
            self._verifier(self, project, isCanceled=isCanceled)
            return
        if any(node.checkStoredEvidence for node in self.nodes):
            raise RuntimeError("No stored-evidence verifier was attached to this history.")

    def trace(
        self, revisionId: str, productSpan: SelectionSegment,
        *, isCanceled: Callable[[], bool] | None = None,
    ) -> tuple[HistoryTrace, ...]:
        """Compose recorded intervals through earlier generations onto one product axis.

        ``productSpan`` is a nonempty zero-based half-open interval on the specified
        revision. Primer and template evidence can overlap. Gaps end at the last
        recorded snapshot and retain its evidence status. Cancellation raises
        HistoryCanceled without returning partial intervals.
        """
        _checkCancellation(isCanceled)
        start = self.node(revisionId)
        if type(productSpan) is not tuple or len(productSpan) != 2:
            raise ValueError("Trace interval needs two product boundaries.")
        lower, upper = productSpan
        length = len(start.revision)
        if type(lower) is not int or type(upper) is not int or lower == upper:
            raise ValueError("Trace interval must be nonempty and within the selected revision.")
        if 0 <= lower < upper <= length:
            initialSpans = ((lower, upper),)
        elif (
            start.revision.topology == "circular"
            and 0 <= lower < length and 0 < upper <= length and lower > upper
        ):
            initialSpans = ((lower, length), (0, upper))
        else:
            raise ValueError("Trace interval must be nonempty and within the selected revision.")
        byRevision = {node.revision.revisionId: node for node in self.nodes}
        rootIds = frozenset((start.revision.revisionId,))
        pending = [(start, HistorySpan(segment, segment, 1), rootIds) for segment in initialSpans]
        terminal = []
        while pending:
            _checkCancellation(isCanceled)
            node, projection, branchIds = pending.pop()
            if node.status != "recorded":
                terminal.append(HistoryTrace(
                    "template", node.revision.revisionId, node.revision.name, projection, node.status,
                ))
                continue
            for source in node.inputs:
                for mapping in source.spans:
                    span = _intersectMapping(projection, mapping)
                    if span is None:
                        continue
                    if source.role in ("template", "parent", "backbone", "insert"):
                        parent = byRevision.get(source.sourceRevisionId)
                        if parent is None:
                            terminal.append(HistoryTrace(
                                source.role, source.sourceRevisionId, source.sourceName, span, "missing",
                            ))
                        elif source.sourceRevisionId in branchIds:
                            terminal.append(HistoryTrace(
                                source.role, source.sourceRevisionId, source.sourceName, span, "cycle",
                            ))
                        else:
                            pending.append((parent, span, branchIds | {source.sourceRevisionId}))
                    else:
                        terminal.append(HistoryTrace(
                            source.role, source.sourceRevisionId, source.sourceName, span, "recorded",
                        ))
        traces = tuple(sorted(terminal, key=lambda source: source.span.productSpan))
        _checkCancellation(isCanceled)
        return traces


def checkCancellation(isCanceled: Callable[[], bool] | None) -> None:
    """Raise ``HistoryCanceled`` when cooperative cancellation has been requested."""
    if isCanceled is not None and isCanceled():
        raise HistoryCanceled()


def _checkCancellation(isCanceled: Callable[[], bool] | None) -> None:
    checkCancellation(isCanceled)


def sequenceUnit(revision: SequenceRevision) -> str:
    """Return the coordinate/length unit ('aa', 'nt', or 'bp') for a sequence snapshot."""
    if revision.moleculeType == "protein":
        return "aa"
    if revision.moleculeType == "RNA" or revision.strandState == "single":
        return "nt"
    return "bp"


def formatFragmentEndText(end: FragmentEnd | None, *, includeChemistry: bool = False) -> str:
    """Format a duplex fragment terminus, optionally including 5′/3′ end chemistry."""
    if end is None:
        return "—"
    if end.kind == "5-prime-overhang":
        base = f"5′-{end.overhangSequence}"
    elif end.kind == "3-prime-overhang":
        base = f"3′-{end.overhangSequence}"
    else:
        base = end.kind
    if not includeChemistry:
        return base
    chemistry: list[str] = []
    if end.fivePrimeChemistry == "phosphate":
        chemistry.append("5′-PO4")
    elif end.fivePrimeChemistry == "hydroxyl":
        chemistry.append("5′-OH")
    if end.threePrimeChemistry == "hydroxyl":
        chemistry.append("3′-OH")
    return f"{base} ({' / '.join(chemistry)})" if chemistry else base


def formatFivePrimeStatus(hasPhosphate: bool | None) -> str:
    """Format a 5′ phosphorylation state for display."""
    if hasPhosphate is True:
        return "5′-PO4"
    if hasPhosphate is False:
        return "5′-OH"
    return "unspecified"


def isLinearAssemblyNode(node: HistoryNode) -> bool:
    """Return whether ``node`` represents a linear DNA assembly."""
    if node.operation != "assembly":
        return False
    if node.targetTopology == "linear" or node.revision.topology == "linear":
        return True
    return dict(node.settings).get("Target topology") == "linear"


_ROLE_LABELS = {
    "template": "Template",
    "parent": "Previous revision",
    "backbone": "Backbone",
    "insert": "Insert",
    "forwardPrimer": "Forward primer",
    "reversePrimer": "Reverse primer",
}
_CONCISE_ROLE_LABELS = {
    "template": "Template",
    "parent": "Parent",
    "backbone": "Backbone",
    "insert": "Insert",
    "forwardPrimer": "Fwd",
    "reversePrimer": "Rev",
}


def formatAssemblyRoleLabel(
    role: str,
    index: int,
    *,
    isLinear: bool = False,
    insertCount: int = 1,
    concise: bool = False,
    insertOrdinal: int | None = None,
) -> str:
    """Format an operation input role, numbering linear fragments or multiple inserts clearly."""
    if isLinear and role in ("backbone", "insert"):
        return f"Frag {index + 1}" if concise else f"Fragment {index + 1}"
    if role == "backbone":
        return "Backbone"
    if role == "insert":
        if insertCount <= 1:
            return "Insert"
        ordinal = index if insertOrdinal is None else insertOrdinal
        return f"Ins {ordinal}" if concise else f"Insert {ordinal}"
    labels = _CONCISE_ROLE_LABELS if concise else _ROLE_LABELS
    return labels.get(role, role.capitalize())


def _intersectMapping(projection: HistorySpan, mapping: HistorySpan) -> HistorySpan | None:
    """Compose two mappings over the interval where their shared coordinates overlap."""
    start = max(projection.sourceSpan[0], mapping.productSpan[0])
    end = min(projection.sourceSpan[1], mapping.productSpan[1])
    if start >= end:
        return None
    sourceSpan = _correspondingSpan(
        start, end, mapping.productSpan[0], mapping.sourceSpan, mapping.orientation,
    )
    productSpan = _correspondingSpan(
        start, end, projection.sourceSpan[0], projection.productSpan, projection.orientation,
    )
    orientation = 1 if projection.orientation == mapping.orientation else -1
    return HistorySpan(sourceSpan, productSpan, orientation)


def _correspondingSpan(
    start: int, end: int, origin: int, corresponding: SelectionSegment, orientation: Literal[1, -1],
) -> SelectionSegment:
    lower, upper = corresponding
    if orientation == 1:
        return lower + start - origin, lower + end - origin
    return upper - (end - origin), upper - (start - origin)
