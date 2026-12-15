"""Draft persistence, staged analysis evidence collection, and intake rebinding."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
import sqlite3
from typing import TYPE_CHECKING
from uuid import NAMESPACE_URL, uuid5

from openplasmid.application.pcr_session import RetainedPcrRun, pcrOutput
from openplasmid.application.workspace_preferences import RecordPreferenceStore, RecordPreferences
from openplasmid.domain.provenance import OutputReference
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.domain.trace_evidence import TraceAttachment
from openplasmid.io.digestion import SavedDigestion
from openplasmid.io.formats import SequenceImportResult
from openplasmid.operations.conversion import DEFAULT_GENETIC_CODE, GeneticCodePreference
from openplasmid.operations.gel import GelViewSettings
from openplasmid.operations.pcr import PcrRun
from openplasmid.storage.project_core import matchRevisionCapture
from openplasmid.storage.project_edits import AnnotationEvidence
from openplasmid.storage.projects import ProjectRepository

if TYPE_CHECKING:
    from openplasmid.application.workspace import (
        ClosePlan,
        DocumentTarget,
        Workspace,
        WorkspaceDocument,
    )
    from openplasmid.storage.project_pcr import CertifiedPcrRun


class StaleWorkspaceError(ValueError):
    """A document or pending request changed after a deferred action was prepared."""


@dataclass(frozen=True, slots=True)
class AnalysisEvidence:
    """Locally available analysis runs, ordered from the source capture to the selected product."""

    runs: tuple[PcrRun | SavedDigestion, ...] = ()
    capture: SequenceImportResult | None = None
    independent: bool = False
    certifications: tuple[CertifiedPcrRun, ...] = ()
    views: tuple[tuple[str, GelViewSettings], ...] = ()
    annotations: tuple[AnnotationEvidence, ...] = ()


@dataclass(frozen=True, slots=True)
class IntakeRebind:
    """Deferred rebinding of an open draft tab onto a matching stored intake record."""

    target: DocumentTarget
    revision: SequenceRevision
    preferences: RecordPreferences
    isDraft: bool


@dataclass(frozen=True, slots=True)
class _PreparedSave:
    registeredCapture: SequenceImportResult | None
    storedPreferences: RecordPreferences
    siblingBindings: tuple[IntakeRebind, ...]
    reconciliationError: str | None = None


@dataclass(frozen=True, slots=True)
class WorkspaceSaveSnapshot:
    """Thread-safe in-memory state captured before off-thread SQLite project persistence."""

    workspaceId: str
    startedDetached: bool
    repository: ProjectRepository | None
    target: DocumentTarget
    name: str
    revision: SequenceRevision
    pendingDigestion: object | None
    requestId: str
    editEvidence: AnnotationEvidence | None
    capture: SequenceImportResult | None
    independent: bool
    preferredName: str | None
    nameEditVersion: int | None
    preferenceVersion: int
    geneticCode: GeneticCodePreference | None
    codeEditVersion: int | None
    registeredCapture: SequenceImportResult | None
    evidence: AnalysisEvidence
    analysisArgs: dict[str, object]
    preferenceCapture: SequenceImportResult | None
    intakeGeneticCodes: dict[int, GeneticCodePreference]
    intakeCodeVersions: dict[int, int]
    siblingTargets: tuple[tuple[DocumentTarget, int], ...]
    traceAttachments: tuple[TraceAttachment, ...] = ()


def _matchCaptureOrNone(
    capture: SequenceImportResult | None, revision: SequenceRevision,
) -> SequenceImportResult | None:
    return capture if matchRevisionCapture(capture, revision) else None


def collectAnalysisEvidence(
    workspace: Workspace,
    revision: SequenceRevision,
    *,
    digestion: SavedDigestion | None = None,
    pcr: PcrRun | None = None,
) -> AnalysisEvidence:
    """Collect recorded analyses, annotation edits, and available source data for this revision."""
    reverseRuns: list[PcrRun | SavedDigestion] = []
    certifications: list[CertifiedPcrRun] = []
    views: list[tuple[str, GelViewSettings]] = []
    annotations: dict[str, AnnotationEvidence] = {}
    seen: set[OutputReference] = set()
    capture = None
    independent = False
    template = revision
    while True:
        annotated = workspace.annotationEvidence(template)
        source = annotated.history[0] if annotated is not None else template
        if annotated is not None:
            annotations[template.revisionId] = annotated
        reference = source.outputReference
        if reference is None:
            break
        if reference in seen:
            raise ValueError("An analysis source refers to a circular generating chain.")
        seen.add(reference)
        entry = workspace.pcrRuns.get(reference.operationId)
        if pcr is not None and entry is None and pcr.operationId == reference.operationId:
            entry = RetainedPcrRun(pcr)
        if entry is not None:
            result = entry.result
            pcrOutput(result, reference.outputKey)
            if entry.capture is not None:
                capture, independent = entry.capture, entry.independent
            if entry.certification is not None:
                certifications.append(entry.certification)
            view = workspace.pcrRuns.getView(result.operationId)
            if view is not None:
                views.append((result.operationId, view))
            reverseRuns.append(result)
            template = result.template
            continue
        bundle = workspace.digestions.get(reference.operationId)
        if digestion is not None and digestion.result.operationId == reference.operationId:
            bundle = bundle or digestion
        if bundle is None:
            break
        reverseRuns.append(bundle)
        earliest = (bundle.ancestorRuns or (bundle.result,))[0]
        for run in (*bundle.ancestorRuns, bundle.result):
            annotated = workspace.annotationEvidence(run.template)
            if annotated is not None:
                annotations[run.template.revisionId] = annotated
        template = earliest.template
    return AnalysisEvidence(
        tuple(reversed(reverseRuns)), capture, independent, tuple(certifications), tuple(views),
        tuple(annotations.values()),
    )


def _siblingOrdinal(document: WorkspaceDocument, capture: SequenceImportResult) -> int | None:
    """Find an untouched draft at its original one-based capture ordinal."""
    revision = document.revision
    ordinal = revision.sourceOrdinal
    if (
        ordinal is None or not 1 <= ordinal <= len(capture.records)
        or capture.records[ordinal - 1].revisionId != revision.revisionId
        or not document.hasUnsavedRoot or document.session.hasEdits or document.session.canRedo
        or document.capture is None or document.capture.source.artifactId != capture.source.artifactId
    ):
        return None
    return ordinal


def _intakeSiblingTargets(
    workspace: Workspace, capture: SequenceImportResult,
    exceptDocument: WorkspaceDocument | None = None,
) -> tuple[tuple[DocumentTarget, int], ...]:
    return tuple(
        (workspace.targetFor(document.documentId), ordinal)
        for document in workspace.documents
        if document is not exceptDocument and (ordinal := _siblingOrdinal(document, capture)) is not None
    )


def _intakeBindings(
    project: ProjectRepository, registered: SequenceImportResult,
    targets: tuple[tuple[DocumentTarget, int], ...],
) -> tuple[IntakeRebind, ...]:
    bindings: list[IntakeRebind] = []
    for target, ordinal in targets:
        revision = registered.records[ordinal - 1]
        bindings.append(IntakeRebind(
            target, revision, RecordPreferenceStore.readFromProject(project, revision.recordId),
            project.getSavedRevision(revision.recordId) is None,
        ))
    return tuple(bindings)


def prepareIntakeRebind(
    workspace: Workspace,
    project: ProjectRepository,
    capture: SequenceImportResult,
    registered: SequenceImportResult,
) -> tuple[IntakeRebind, ...]:
    """Stage unchanged draft tabs for the registered intake."""
    return _intakeBindings(project, registered, _intakeSiblingTargets(workspace, capture))


def applyIntakeRebind(
    workspace: Workspace,
    preferences: RecordPreferenceStore,
    original: SequenceImportResult,
    capture: SequenceImportResult,
    bindings: tuple[IntakeRebind, ...],
) -> None:
    """Revalidate and bind unchanged sibling tabs to the committed intake."""
    openRevisionIds = {document.revision.revisionId for document in workspace.documents}
    for binding in bindings:
        if not workspace.documentMatchesTarget(binding.target):
            continue
        document = workspace.getDocument(binding.target.documentId)
        if _siblingOrdinal(document, original) != binding.revision.sourceOrdinal:
            continue
        recordId = binding.revision.recordId
        preferences.rebindLocalPreferences(binding.target.recordId, recordId)
        preferences.store(recordId, binding.preferences)
        document.capture = capture
        document.session.adoptEquivalentRevision(binding.revision)
        document.hasUnsavedRoot = binding.isDraft and binding.revision.revisionId not in openRevisionIds
        openRevisionIds.add(binding.revision.revisionId)


def _resolveSaveProject(
    workspace: Workspace, project: ProjectRepository | None, *, allowMissingProject: bool,
) -> ProjectRepository | None:
    if workspace.project is not None:
        if project is not None and project.path != workspace.project.path:
            raise ValueError("Save into the current project, or switch projects first.")
        return workspace.project
    if project is None and not allowMissingProject:
        raise ValueError("Choose a project before saving this sequence.")
    return project


def _applySavedDocumentState(
    workspace: Workspace,
    preferences: RecordPreferenceStore,
    document: WorkspaceDocument,
    snapshot: WorkspaceSaveSnapshot,
    prepared: _PreparedSave,
    saved: SequenceRevision,
) -> set[str]:
    target = snapshot.target
    preferences.rebindLocalPreferences(target.recordId, saved.recordId)
    registeredCapture = prepared.registeredCapture
    if registeredCapture is not None and registeredCapture.source.artifactId == saved.sourceArtifactId:
        preferences.projectRecordIds.update(record.recordId for record in registeredCapture.records)
        if snapshot.capture is not None:
            applyIntakeRebind(
                workspace, preferences, snapshot.capture, registeredCapture, prepared.siblingBindings,
            )
    else:
        registeredCapture = None
    document.capture = registeredCapture
    preferenceCapture = snapshot.preferenceCapture
    if snapshot.capture is not None and preferenceCapture is snapshot.capture:
        preferenceCapture = registeredCapture
    if preferenceCapture is not None:
        preferences.adoptIntakeGeneticCodePreferences(
            preferenceCapture, snapshot.intakeGeneticCodes, committedVersions=snapshot.intakeCodeVersions,
        )
    preferences.adoptNamedPreferences(
        saved.recordId, prepared.storedPreferences, snapshot.nameEditVersion, snapshot.codeEditVersion,
    )
    document.session.adoptEquivalentRevision(saved)
    document.session.markTracesStored(saved.revisionId, snapshot.traceAttachments)
    document.hasUnsavedRoot = False
    document.clearTopologyHistory()
    document.pendingDigestion = None
    document.pendingPcr = None
    savedRevisions = {target.revisionId, saved.revisionId}
    if registeredCapture is not None:
        savedRevisions.update(
            record.revisionId for record in registeredCapture.records if record.recordId == saved.recordId
        )
    for peer in workspace.documents:
        if peer.revision.revisionId in savedRevisions and not peer.session.hasEdits:
            peer.hasUnsavedRoot = False
    affectedRecords = {saved.recordId}
    if preferenceCapture is not None:
        affectedRecords.update(record.recordId for record in preferenceCapture.records)
    return affectedRecords


def captureWorkspaceSaveSnapshot(
    workspace: Workspace,
    preferences: RecordPreferenceStore,
    target: DocumentTarget,
    name: str,
    requestId: str | None,
    project: ProjectRepository | None,
    *,
    allowMissingProject: bool = False,
) -> WorkspaceSaveSnapshot:
    """Validate draft invariants and snapshot in-memory save inputs without SQLite I/O."""
    if not workspace.targetIsCurrent(target):
        raise StaleWorkspaceError("The sequence changed before it could be saved.")
    document = workspace.getDocument(target.documentId)
    if not document.isDraft:
        raise StaleWorkspaceError("Only draft sequences can be saved as new records.")
    if document.pendingDigestion is not None:
        workspace.digestions.requireAdoptable(document.pendingDigestion.result)
    resolved = _resolveSaveProject(workspace, project, allowMissingProject=allowMissingProject)

    if requestId is None:
        requestKey = f"vibeGene:save:{target.documentId}:{target.revisionId}:{name}"
        requestId = str(uuid5(NAMESPACE_URL, requestKey))
    editEvidence = workspace.annotationEvidence(document.revision) if document.session.hasEdits else None
    base = document.session.baseRevision
    assert base is not None
    capture = _matchCaptureOrNone(document.capture, base)
    independent = document.isIndependentIntake and capture is not None
    nameEdit = preferences.pendingName(target.recordId)
    codeEdit = preferences.pendingCodeEdit(target.recordId)
    geneticCode = codeEdit.value if codeEdit is not None else None
    if geneticCode is None and base.recordId != target.recordId:
        inheritedCode = preferences.geneticCodePreference(document)
        if inheritedCode != DEFAULT_GENETIC_CODE:
            geneticCode = inheritedCode

    registeredCapture = document.capture
    canRebindIntake = (
        editEvidence is None
        and capture is not None
        and not independent
        and target.recordId not in preferences.projectRecordIds
    )
    siblingTargets = (
        _intakeSiblingTargets(workspace, capture, exceptDocument=document)
        if canRebindIntake and capture is not None else ()
    )

    evidence = workspace.analysisEvidence(
        base, digestion=document.pendingDigestion, pcr=document.pendingPcr,
    )
    analysisArgs: dict[str, object] = {}
    if any(isinstance(run, PcrRun) for run in evidence.runs):
        analysisArgs = {
            "analysisRuns": evidence.runs[:-1] if document.pendingDigestion else evidence.runs,
            "analysisCapture": evidence.capture,
            "analysisIndependent": evidence.independent,
            "analysisCertifications": evidence.certifications,
            "analysisViews": evidence.views,
        }
    preferenceCapture = capture if editEvidence is None else editEvidence.capture
    if preferenceCapture is None and analysisArgs:
        preferenceCapture = evidence.capture
    intakeGeneticCodes = preferences.intakeGeneticCodePreferences(preferenceCapture)
    intakeCodeVersions = (
        {
            ordinal: pending.version
            for ordinal, item in enumerate(preferenceCapture.records, start=1)
            if (pending := preferences.pendingCodeEdit(item.recordId)) is not None
        }
        if preferenceCapture is not None else {}
    )
    return WorkspaceSaveSnapshot(
        workspaceId=workspace.workspaceId,
        startedDetached=workspace.project is None,
        repository=resolved,
        target=target,
        name=name,
        revision=document.revision,
        pendingDigestion=document.pendingDigestion,
        requestId=requestId,
        editEvidence=editEvidence,
        capture=capture,
        independent=independent,
        preferredName=nameEdit.value if nameEdit is not None else None,
        nameEditVersion=nameEdit.version if nameEdit is not None else None,
        preferenceVersion=preferences.version,
        geneticCode=geneticCode,
        codeEditVersion=codeEdit.version if codeEdit is not None else None,
        registeredCapture=registeredCapture,
        evidence=evidence,
        analysisArgs=analysisArgs,
        preferenceCapture=preferenceCapture,
        intakeGeneticCodes=intakeGeneticCodes,
        intakeCodeVersions=intakeCodeVersions,
        siblingTargets=siblingTargets,
        traceAttachments=document.session.traceAttachments,
    )


def commitWorkspaceSaveSnapshot(
    snapshot: WorkspaceSaveSnapshot,
    *,
    project: ProjectRepository | None = None,
    projectPath: Path | None = None,
    openProject: Callable[[Path], ProjectRepository] | None = None,
) -> tuple[ProjectRepository, _PreparedSave, SequenceRevision]:
    """Perform all SQLite opens, lookups, and atomic revision persistence (thread-safe)."""
    resolvedProject = snapshot.repository or project
    if resolvedProject is None:
        assert projectPath is not None and openProject is not None
        resolvedProject = openProject(projectPath)
    elif project is not None and project.path != resolvedProject.path:
        raise ValueError("The chosen destination changed before saving.")

    preference = {"preferredName": snapshot.preferredName} if snapshot.nameEditVersion is not None else {}
    saved = resolvedProject.saveRevision(
        snapshot.revision,
        snapshot.name,
        requestId=snapshot.requestId,
        capture=snapshot.capture if snapshot.editEvidence is None else None,
        independent=snapshot.independent and snapshot.editEvidence is None,
        digestion=snapshot.pendingDigestion,
        annotationEvidence=snapshot.editEvidence,
        analysisAnnotations=snapshot.evidence.annotations,
        geneticCodePreference=snapshot.geneticCode,
        intakeGeneticCodePreferences=snapshot.intakeGeneticCodes,
        **preference,
        **({"traceAttachments": snapshot.traceAttachments} if snapshot.traceAttachments else {}),
        **snapshot.analysisArgs,  # type: ignore[arg-type]
    )
    registeredCapture = snapshot.registeredCapture
    siblingBindings: tuple[IntakeRebind, ...] = ()
    try:
        if (
            snapshot.capture is not None and snapshot.editEvidence is None
            and saved.sourceArtifactId is not None
            and saved.sourceArtifactId != snapshot.capture.source.artifactId
        ):
            # The transaction can adopt an intake registered by another writer.
            registeredCapture = resolvedProject.getIntake(saved.sourceArtifactId)
            siblingBindings = _intakeBindings(resolvedProject, registeredCapture, snapshot.siblingTargets)
        storedPreferences = RecordPreferenceStore.readFromProject(resolvedProject, saved.recordId)
    except (OSError, ValueError, KeyError, sqlite3.Error) as error:
        # Post-commit reads cannot turn a durable save into a failed write.
        prepared = _PreparedSave(None, RecordPreferences(), (), str(error))
    else:
        prepared = _PreparedSave(registeredCapture, storedPreferences, siblingBindings)
    return resolvedProject, prepared, saved


def finalizeWorkspaceSave(
    workspace: Workspace,
    preferences: RecordPreferenceStore,
    snapshot: WorkspaceSaveSnapshot,
    repository: ProjectRepository,
    prepared: _PreparedSave,
    saved: SequenceRevision,
    closePlan: ClosePlan | None,
    attachProject: Callable[[ProjectRepository], None],
) -> SequenceRevision:
    """Revalidate target currency and bind committed save state back on the GUI thread."""
    target = snapshot.target
    closeCurrent = closePlan is None or workspace.closeIsCurrent(closePlan)
    project = workspace.project
    currentVersion = workspace.taskContext(False).projectVersion
    sameProject = project is not None and project.path == repository.path
    attachedHere = snapshot.startedDetached and sameProject and currentVersion == target.projectVersion + 1
    if (
        workspace.workspaceId != snapshot.workspaceId
        or (project is not None and not sameProject)
        or (currentVersion != target.projectVersion and not attachedHere)
    ):
        raise StaleWorkspaceError(
            f"Saved {saved.name} in {repository.path}. The workspace or active project changed."
        )
    if not workspace.documentMatchesTarget(target):
        raise StaleWorkspaceError(f"Saved {saved.name}. Its original tab changed or closed.")
    if prepared.reconciliationError is not None:
        raise StaleWorkspaceError(
            f"Saved {saved.name}. Could not load its project state: {prepared.reconciliationError}"
        )
    document = workspace.getDocument(target.documentId)
    attachProject(repository)
    affectedRecords = _applySavedDocumentState(workspace, preferences, document, snapshot, prepared, saved)
    try:
        preferences.persistEditsAfter(repository, affectedRecords, snapshot.preferenceVersion)
    except (OSError, ValueError, KeyError, sqlite3.Error) as error:
        raise StaleWorkspaceError(
            f"Saved {saved.name}. Could not write later record preferences: {error}"
        ) from error
    finally:
        workspace.synchronizeAlignment()
    if not closeCurrent:
        raise StaleWorkspaceError("The save committed, but the close review changed.")
    return saved


def saveWorkspaceDocument(
    workspace: Workspace,
    preferences: RecordPreferenceStore,
    target: DocumentTarget,
    name: str,
    requestId: str | None,
    project: ProjectRepository | None,
    closePlan: ClosePlan | None,
    attachProject: Callable[[ProjectRepository], None],
) -> SequenceRevision:
    """Validate, persist, and rebind a draft document and any matching open intake peers."""
    if not workspace.targetIsCurrent(target):
        raise StaleWorkspaceError("The sequence changed before it could be saved.")
    document = workspace.getDocument(target.documentId)
    if not document.isDraft:
        return document.revision
    snapshot = captureWorkspaceSaveSnapshot(
        workspace, preferences, target, name, requestId, project,
    )
    repository, prepared, saved = commitWorkspaceSaveSnapshot(snapshot)
    return finalizeWorkspaceSave(
        workspace, preferences, snapshot, repository, prepared, saved, closePlan, attachProject,
    )
