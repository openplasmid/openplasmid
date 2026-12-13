"""Write the evidence displayed for one active revision as a read-only JSON report."""

from __future__ import annotations

from collections.abc import Callable
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING, Protocol, TextIO

from openplasmid.domain.sequence import SequenceRevision
from openplasmid.io.atomic_io import (
    checkExportDestination, exportDestinationVersion, publishStagedExport, resolveExportDestination,
)
from openplasmid.io.file_sync import syncDescriptor, syncDirectory
from openplasmid.operations.history import HistoryEvidenceChanged, HistoryNode, RecordedHistory
from openplasmid.storage.revision_codec import matchesRecordedProduct, sameRevisionSnapshot

if TYPE_CHECKING:
    from openplasmid.domain.provenance import DeclaredParent
    from openplasmid.operations.assembly import AssemblyRun


class HistoryReportRepository(Protocol):
    """Read-only project repository contract consumed when exporting a provenance report."""

    def assemblyRunForOutput(self, revisionId: str) -> AssemblyRun | None: ...

    def verifyRevisionSnapshots(self, revisions: tuple[SequenceRevision, ...]) -> None: ...

    def declaredParentGraph(
        self, revisionIds: tuple[str, ...],
    ) -> dict[str, tuple[DeclaredParent, ...]]: ...

    def getRevision(self, revisionId: str) -> SequenceRevision: ...

    def checkFigureDestination(self, destination: str | Path) -> None: ...


def _describeRevision(revision: SequenceRevision) -> dict:
    return {
        "revision_id": revision.revisionId,
        "record_id": revision.recordId,
        "name": revision.name,
        "molecule_type": revision.moleculeType,
        "length": len(revision),
        "content_sha256": revision.contentDigest,
        "source_artifact_id": revision.sourceArtifactId,
        "source_ordinal": revision.sourceOrdinal,
        "source_format": revision.sourceFormat,
    }


def _reportNode(node: HistoryNode) -> dict:
    reference = node.reference
    return {
        **_describeRevision(node.revision),
        "project_snapshot": node.isPersisted,
        "snapshot_available": node.canOpenSnapshot,
        "evidence_status": node.status,
        "evidence_detail": node.detail,
        "operation": node.operation,
        "operation_id": reference.operationId if reference is not None else None,
        "output_key": reference.outputKey if reference is not None else None,
        "recorded_output_revision_id": node.candidateRevisionId,
        "recorded_at": node.createdAt,
        "engine_version": node.engineVersion,
        "displayed_settings": dict(node.settings),
        "inputs": [
            {
                "role": item.role,
                **({"occurrence_id": item.occurrenceId} if item.occurrenceId is not None else {}),
                "source_revision_id": item.sourceRevisionId,
                "source_name": item.sourceName,
                "spans": [
                    {"source": span.sourceSpan, "product": span.productSpan,
                     "orientation": span.orientation}
                    for span in item.spans
                ],
            }
            for item in node.inputs
        ],
        **_assemblyEvidence(node),
    }


def _assemblyEvidence(node: HistoryNode) -> dict:
    if node.operation != "assembly" or node.status != "recorded":
        return {}
    return {
        "origin_offset": node.originOffset,
        "junctions": [
            {
                "index": junction.index,
                "left_occurrence_id": junction.leftOccurrenceId,
                "right_occurrence_id": junction.rightOccurrenceId,
                "closes_circle": junction.closesCircle,
                "status": junction.status,
                "kind": junction.kind,
                "reason": junction.reason,
                "product_boundary": junction.junctionBoundary,
                "left_flank": junction.flankLeft,
                "right_flank": junction.flankRight,
            }
            for junction in node.junctions
        ],
    }


def _validateAssemblySnapshots(
    history: RecordedHistory,
    automatic: dict[str, SequenceRevision],
    project: HistoryReportRepository | None,
) -> None:
    """Confirm recorded assembly nodes carry valid multi-parent structure and persisted outputs."""
    if len(automatic) != len(history.nodes):
        raise ValueError("Provenance history contains duplicate revision entries.")
    if history.rootRevisionId not in automatic:
        raise ValueError("Provenance history does not contain its declared root revision.")
    for node in history.nodes:
        if node.operation != "assembly" or node.status != "recorded":
            continue
        isValidCircular = node.revision.topology == "circular" and len(node.inputs) >= 1
        isValidLinear = (
            node.revision.topology == "linear"
            and len(node.inputs) >= 2
            and node.originOffset == 0
        )
        if (
            node.reference is None
            or not (isValidCircular or isValidLinear)
            or (node.targetTopology is not None and node.targetTopology != node.revision.topology)
            or node.inputs[0].role != "backbone"
            or any(item.role != "insert" for item in node.inputs[1:])
        ):
            raise ValueError(
                f"Recorded assembly node {node.revision.revisionId!r} has invalid provenance metadata."
            )
        for item in node.inputs:
            if item.sourceRevisionId not in automatic or not item.spans:
                raise ValueError(
                    f"Recorded assembly node {node.revision.revisionId!r} has an incomplete input edge."
                )
        if project is not None and node.checkStoredEvidence and node.candidateRevisionId is not None:
            storedRun = project.assemblyRunForOutput(node.candidateRevisionId)
            if (
                storedRun is None
                or storedRun.operationId != node.reference.operationId
                or storedRun.outputKey != node.reference.outputKey
                or storedRun.product is None
                or not matchesRecordedProduct(node.revision, storedRun.product)
            ):
                raise HistoryEvidenceChanged(
                    f"Stored assembly output changed for {node.reference.operationId}."
                )


def _checkStoredSnapshots(
    history: RecordedHistory,
    automatic: dict[str, SequenceRevision],
    storedSnapshots: dict[str, SequenceRevision],
    project: HistoryReportRepository | None,
) -> None:
    _validateAssemblySnapshots(history, automatic, project)
    if project is None:
        return
    history.verifyStoredEvidence(project)
    try:
        if storedSnapshots:
            project.verifyRevisionSnapshots(tuple(storedSnapshots.values()))
    except ValueError as error:
        raise HistoryEvidenceChanged(f"Stored ancestry changed. {error}") from error


def _checkHistoryReportTarget(
    target: Path,
    protected: tuple[Path, ...],
    project: HistoryReportRepository | None,
    ensureCurrent: Callable[[], None] | None,
) -> None:
    if ensureCurrent is not None:
        ensureCurrent()
    checkExportDestination(target, protected)
    if project is not None:
        project.checkFigureDestination(target)


_UNSET_VERSION = object()


def writeVerifiedFigureArtifact(
    destination: str | Path,
    payload: bytes,
    *,
    allowedSuffixes: tuple[str, ...],
    suffixError: str,
    stagedFilename: str,
    project: HistoryReportRepository | None = None,
    protectedPaths: tuple[Path, ...] = (),
    approvedVersion: tuple[int, ...] | None | object = _UNSET_VERSION,
    ensureCurrent: Callable[[], None] | None = None,
    errorLabel: str = "diagram",
) -> Path:
    """Validate destination protections and atomically publish a binary/vector figure artifact."""
    target = resolveExportDestination(destination)
    if target.suffix.lower() not in allowedSuffixes:
        raise ValueError(suffixError)
    expectedVersion = (
        exportDestinationVersion(target)
        if approvedVersion is _UNSET_VERSION
        else approvedVersion
    )
    _checkHistoryReportTarget(target, protectedPaths, project, ensureCurrent)
    with TemporaryDirectory(
        dir=target.parent,
        prefix=".openplasmid-figure-",
        ignore_cleanup_errors=(sys.platform == "win32"),
    ) as directory:
        staged = Path(directory) / stagedFilename
        with staged.open("wb") as handle:
            handle.write(payload)
            handle.flush()
            syncDescriptor(handle.fileno())
        _checkHistoryReportTarget(target, protectedPaths, project, ensureCurrent)
        publishStagedExport(staged, target, expectedVersion)
    try:
        syncDirectory(target.parent)
    except OSError as error:
        raise OSError(
            f"The {errorLabel} was written. The destination folder sync failed. {error}"
        ) from error
    return target


def _collectReportedRevisions(
    history: RecordedHistory,
    automatic: dict[str, SequenceRevision],
    originals: set[Path],
    storedSnapshots: dict[str, SequenceRevision],
    project: HistoryReportRepository | None,
) -> tuple[tuple[str, ...], dict[str, tuple[DeclaredParent, ...]], list[dict]]:
    available = tuple(node.revision.revisionId for node in history.nodes if node.canOpenSnapshot)
    declared = project.declaredParentGraph(available) if project is not None else {}
    reported: list[dict] = []
    if project is None:
        return available, declared, reported
    revisionIds = set(declared)
    for parents in declared.values():
        revisionIds.update(parent.revisionId for parent in parents)
    for revisionId in sorted(revisionIds):
        stored = project.getRevision(revisionId)
        if revisionId not in automatic:
            reported.append(_describeRevision(stored))
            if stored.sourcePath is not None:
                originals.add(stored.sourcePath)
        elif not sameRevisionSnapshot(stored, automatic[revisionId]):
            raise ValueError(f"Reported parentage conflicts with revision {revisionId!r}.")
        storedSnapshots[revisionId] = stored
    return available, declared, reported


def _buildHistoryReportDocument(
    history: RecordedHistory,
    declared: dict[str, tuple[DeclaredParent, ...]],
    reported: list[dict],
) -> dict:
    document = {
        "file_kind": "vibegene.provenance-report",
        "schema_version": 1,
        "root_revision_id": history.rootRevisionId,
        "coordinate_system": "zero-based half-open",
        "evidence_gaps": sum(node.status not in ("recorded", "source") for node in history.nodes),
        "revisions": [_reportNode(node) for node in history.nodes],
        "additional_reported_revisions": reported,
        "user_reported_parentage": {
            childId: [
                {"parent_revision_id": parent.revisionId, "source_span": parent.sourceSpan,
                 "product_span": parent.productSpan, "orientation": parent.orientation}
                for parent in parents
            ]
            for childId, parents in declared.items()
        },
    }
    if history.gibsonPedigree:
        document["user_reported_gibson_records"] = [
            {
                "construct": _describeRevision(child),
                "has_saved_design": child.revisionId in history.gibsonDesignRevisionIds,
                "parents": [
                    {"role": "backbone" if index == 0 else "insert", **_describeRevision(parent)}
                    for index, parent in enumerate(parents)
                ],
            }
            for child, parents in history.gibsonPedigree
        ]
    if history.goldenGatePedigree:
        document["golden_gate_records"] = [
            {
                "construct": _describeRevision(entry.product),
                "evidence_tier": entry.evidenceTier,
                "has_saved_design": entry.hasSavedDesign,
                "snapshot_version": entry.snapshotVersion,
                "enzyme_name": entry.enzymeName,
                "protocol_mode": entry.protocolMode,
                "grammar_preset": entry.grammarPreset,
                "lineage_discrepancies": list(entry.discrepancies),
                "parents": [
                    {
                        "slot_ordinal": parent.slotOrdinal,
                        "role": parent.partRole,
                        **_describeRevision(parent.revision),
                    }
                    for parent in entry.parents
                ],
            }
            for entry in history.goldenGatePedigree
        ]
    return document


def _publishHistoryArtifact(
    target: Path,
    approvedVersion: tuple[int, ...] | None,
    stagedFilename: str,
    writePayload: Callable[[TextIO], None],
    *,
    history: RecordedHistory,
    automatic: dict[str, SequenceRevision],
    storedSnapshots: dict[str, SequenceRevision],
    available: tuple[str, ...],
    declared: dict[str, tuple[DeclaredParent, ...]],
    project: HistoryReportRepository | None,
    protected: tuple[Path, ...],
    ensureCurrent: Callable[[], None] | None,
    errorLabel: str = "report",
) -> None:
    with TemporaryDirectory(
        dir=target.parent,
        prefix=".openplasmid-history-",
        ignore_cleanup_errors=(sys.platform == "win32"),
    ) as directory:
        staged = Path(directory) / stagedFilename
        with staged.open("w", encoding="utf-8") as handle:
            writePayload(handle)
            handle.flush()
            syncDescriptor(handle.fileno())
        _checkHistoryReportTarget(target, protected, project, ensureCurrent)
        _checkStoredSnapshots(history, automatic, storedSnapshots, project)
        if project is not None and project.declaredParentGraph(available) != declared:
            raise HistoryEvidenceChanged("Reported parentage changed. Export the report again.")
        publishStagedExport(staged, target, approvedVersion)
    try:
        syncDirectory(target.parent)
    except OSError as error:
        raise OSError(
            f"The {errorLabel} was written. The destination folder sync failed. {error}"
        ) from error


def exportVerifiedHistoryArtifact(
    history: RecordedHistory,
    destination: str | Path,
    *,
    allowedSuffixes: tuple[str, ...],
    suffixError: str,
    stagedFilename: str,
    buildPayload: Callable[
        [RecordedHistory, dict[str, tuple[DeclaredParent, ...]], list[dict]],
        Callable[[TextIO], None],
    ],
    project: HistoryReportRepository | None = None,
    protectedPaths: tuple[Path, ...] = (),
    ensureCurrent: Callable[[], None] | None = None,
    errorLabel: str = "report",
) -> Path:
    """Verify stored provenance evidence and atomically publish a read-only history artifact."""
    target = resolveExportDestination(destination)
    if target.suffix.lower() not in allowedSuffixes:
        raise ValueError(suffixError)
    approvedVersion = exportDestinationVersion(target)
    automatic = {node.revision.revisionId: node.revision for node in history.nodes}
    originals = {revision.sourcePath for revision in automatic.values() if revision.sourcePath}
    originals.update(revision.sourcePath for revision in history.gibsonSnapshots().values() if revision.sourcePath)
    originals.update(revision.sourcePath for revision in history.goldenGateSnapshots().values() if revision.sourcePath)
    storedSnapshots = {
        node.revision.revisionId: node.revision for node in history.nodes
        if node.isPersisted and node.canOpenSnapshot
    }
    _checkStoredSnapshots(history, automatic, storedSnapshots, project)
    available, declared, reported = _collectReportedRevisions(
        history, automatic, originals, storedSnapshots, project,
    )
    protected = (*originals, *protectedPaths)
    _checkHistoryReportTarget(target, protected, project, ensureCurrent)
    writePayload = buildPayload(history, declared, reported)
    _publishHistoryArtifact(
        target,
        approvedVersion,
        stagedFilename,
        writePayload,
        history=history,
        automatic=automatic,
        storedSnapshots=storedSnapshots,
        available=available,
        declared=declared,
        project=project,
        protected=protected,
        ensureCurrent=ensureCurrent,
        errorLabel=errorLabel,
    )
    return target


def writeHistoryReport(
    history: RecordedHistory, destination: str | Path, *,
    project: HistoryReportRepository | None = None,
    protectedPaths: tuple[Path, ...] = (), ensureCurrent: Callable[[], None] | None = None,
) -> Path:
    """Atomically export ordered revision identities, interval evidence and gaps.

    Sequence letters and machine-local source paths are omitted. The report uses
    zero-based half-open coordinates on the recorded source and product axes.
    User-reported links are listed separately from automatic evidence. A source
    without a recorded operation keeps that status. The optional workspace
    check guards the active revision before publication. Previously verified
    project snapshots and reported parent links must still match. Original
    source paths and managed project files are protected from replacement.
    """
    def _buildJsonWriter(
        resolvedHistory: RecordedHistory,
        declared: dict[str, tuple[DeclaredParent, ...]],
        reported: list[dict],
    ) -> Callable[[TextIO], None]:
        document = _buildHistoryReportDocument(resolvedHistory, declared, reported)

        def _writeJson(handle: TextIO) -> None:
            json.dump(document, handle, indent=2, ensure_ascii=False)
            handle.write("\n")

        return _writeJson

    return exportVerifiedHistoryArtifact(
        history,
        destination,
        allowedSuffixes=(".json",),
        suffixError="Use a .json filename for the provenance report.",
        stagedFilename="report.json",
        buildPayload=_buildJsonWriter,
        project=project,
        protectedPaths=protectedPaths,
        ensureCurrent=ensureCurrent,
        errorLabel="report",
    )
