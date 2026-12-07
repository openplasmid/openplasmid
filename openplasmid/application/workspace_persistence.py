"""Draft persistence, staged analysis evidence collection, and intake rebinding."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import TYPE_CHECKING
from uuid import NAMESPACE_URL, uuid5

from openplasmid.application.pcr_session import RetainedPcrRun, pcrOutput
from openplasmid.application.workspace_preferences import RecordPreferenceStore, RecordPreferences
from openplasmid.domain.provenance import OutputReference
from openplasmid.domain.sequence import SequenceRevision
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
    project: ProjectRepository
    requestId: str
    editEvidence: AnnotationEvidence | None
    capture: SequenceImportResult | None
    independent: bool
    preferredName: str | None
    geneticCode: GeneticCodePreference | None
    registeredCapture: SequenceImportResult | None
    storedPreferences: RecordPreferences
    siblingBindings: tuple[IntakeRebind, ...]
    evidence: AnalysisEvidence
    analysisArgs: dict[str, object]
    preferenceCapture: SequenceImportResult | None
    intakeGeneticCodes: dict[int, GeneticCodePreference]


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


def prepareIntakeRebind(
    workspace: Workspace,
    project: ProjectRepository,
    capture: SequenceImportResult,
    registered: SequenceImportResult,
    *,
    exceptDocument: WorkspaceDocument | None = None,
) -> tuple[IntakeRebind, ...]:
    """Stage draft tabs without edits or redo history for the registered intake."""
    originalRevisions = {revision.revisionId: index for index, revision in enumerate(capture.records)}
    bindings: list[IntakeRebind] = []
    for document in workspace.documents:
        index = originalRevisions.get(document.revision.revisionId)
        if (
            document is exceptDocument or not document.hasUnsavedRoot or document.session.canRedo
            or index is None or document.capture is None
            or document.capture.source.artifactId != capture.source.artifactId
        ):
            continue
        revision = registered.records[index]
        existing = next(
            (doc for doc in workspace.documents if doc.revision.revisionId == revision.revisionId),
            None,
        )
        bindings.append(IntakeRebind(
            workspace.targetFor(document.documentId),
            revision,
            RecordPreferenceStore.readFromProject(project, revision.recordId),
            existing is None and project.getSavedRevision(revision.recordId) is None,
        ))
    return tuple(bindings)


def applyIntakeRebind(
    workspace: Workspace,
    preferences: RecordPreferenceStore,
    capture: SequenceImportResult,
    bindings: tuple[IntakeRebind, ...],
) -> None:
    """Commit staged intake rebindings across open sibling tabs."""
    for binding in bindings:
        document = workspace.getDocument(binding.target.documentId)
        recordId = binding.revision.recordId
        preferences.rebindLocalPreferences(binding.target.recordId, recordId)
        preferences.store(recordId, binding.preferences)
        document.capture = capture
        document.session.adoptEquivalentRevision(binding.revision)
        document.hasUnsavedRoot = binding.isDraft


def _resolveSaveProject(
    workspace: Workspace, project: ProjectRepository | None,
) -> ProjectRepository:
    if workspace.project is not None:
        if project is not None and project.path != workspace.project.path:
            raise ValueError("Save into the current project, or switch projects first.")
        return workspace.project
    if project is None:
        raise ValueError("Choose a project before saving this sequence.")
    return project


def _prepareSave(
    workspace: Workspace,
    preferences: RecordPreferenceStore,
    document: WorkspaceDocument,
    target: DocumentTarget,
    name: str,
    requestId: str | None,
    project: ProjectRepository | None,
) -> _PreparedSave:
    resolvedProject = _resolveSaveProject(workspace, project)
    if requestId is None:
        requestKey = f"vibeGene:save:{target.documentId}:{target.revisionId}:{name}"
        requestId = str(uuid5(NAMESPACE_URL, requestKey))
    editEvidence = workspace.annotationEvidence(document.revision) if document.session.hasEdits else None
    base = document.session.baseRevision
    assert base is not None
    capture = _matchCaptureOrNone(document.capture, base)
    independent = document.isIndependentIntake and capture is not None
    preferredName = preferences.localPreferredNames.get(target.recordId)
    geneticCode = preferences.localGeneticCodePreferences.get(target.recordId)
    if geneticCode is None and base.recordId != target.recordId:
        inheritedCode = preferences.geneticCodePreference(document)
        if inheritedCode != DEFAULT_GENETIC_CODE:
            geneticCode = inheritedCode

    registeredCapture = document.capture
    storedPreferences = RecordPreferences(
        preferences.preferredNames.get(target.recordId),
        preferences.geneticCodePreferences.get(target.recordId, DEFAULT_GENETIC_CODE),
    )
    siblingBindings: tuple[IntakeRebind, ...] = ()
    if (editEvidence is None and capture is not None
            and not independent and target.recordId not in preferences.projectRecordIds):
        known = resolvedProject.findMatchingIntake(capture)
        if known is not None:
            assert document.revision.sourceOrdinal is not None
            knownRecord = known.records[document.revision.sourceOrdinal - 1]
            storedPreferences = RecordPreferenceStore.readFromProject(
                resolvedProject, knownRecord.recordId,
            )
            if known.source.artifactId != capture.source.artifactId:
                registeredCapture = known
                siblingBindings = prepareIntakeRebind(
                    workspace, resolvedProject, capture, known, exceptDocument=document,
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
    return _PreparedSave(
        project=resolvedProject,
        requestId=requestId,
        editEvidence=editEvidence,
        capture=capture,
        independent=independent,
        preferredName=preferredName,
        geneticCode=geneticCode,
        registeredCapture=registeredCapture,
        storedPreferences=storedPreferences,
        siblingBindings=siblingBindings,
        evidence=evidence,
        analysisArgs=analysisArgs,
        preferenceCapture=preferenceCapture,
        intakeGeneticCodes=intakeGeneticCodes,
    )


def _applySavedDocumentState(
    workspace: Workspace,
    preferences: RecordPreferenceStore,
    document: WorkspaceDocument,
    target: DocumentTarget,
    prepared: _PreparedSave,
    saved: SequenceRevision,
    siblingBindings: tuple[IntakeRebind, ...],
) -> None:
    registeredCapture = prepared.registeredCapture
    if registeredCapture is not None and registeredCapture.source.artifactId == saved.sourceArtifactId:
        preferences.projectRecordIds.update(record.recordId for record in registeredCapture.records)
        applyIntakeRebind(workspace, preferences, registeredCapture, siblingBindings)
    else:
        registeredCapture = None
    document.capture = registeredCapture
    preferenceCapture = prepared.preferenceCapture
    if prepared.capture is not None and preferenceCapture is prepared.capture:
        preferenceCapture = registeredCapture
    if preferenceCapture is not None:
        preferences.adoptIntakeGeneticCodePreferences(preferenceCapture, prepared.intakeGeneticCodes)
    preferences.store(saved.recordId, RecordPreferences(
        prepared.preferredName or prepared.storedPreferences.preferredName,
        prepared.geneticCode if prepared.geneticCode is not None
        else prepared.storedPreferences.geneticCode,
    ))
    preferences.localPreferredNames.pop(target.recordId, None)
    preferences.localGeneticCodePreferences.pop(target.recordId, None)
    document.session.adoptEquivalentRevision(saved)
    document.hasUnsavedRoot = False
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
    workspace.synchronizeAlignment()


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
    if document.pendingDigestion is not None:
        workspace.digestions.requireAdoptable(document.pendingDigestion.result)

    prepared = _prepareSave(workspace, preferences, document, target, name, requestId, project)
    preference = {"preferredName": prepared.preferredName} if prepared.preferredName else {}
    saved = prepared.project.saveRevision(
        document.revision,
        name,
        requestId=prepared.requestId,
        capture=prepared.capture if prepared.editEvidence is None else None,
        independent=prepared.independent and prepared.editEvidence is None,
        digestion=document.pendingDigestion,
        annotationEvidence=prepared.editEvidence,
        analysisAnnotations=prepared.evidence.annotations,
        geneticCodePreference=prepared.geneticCode,
        intakeGeneticCodePreferences=prepared.intakeGeneticCodes,
        **preference,
        **prepared.analysisArgs,  # type: ignore[arg-type]
    )
    closeCurrent = closePlan is None or workspace.closeIsCurrent(closePlan)
    if not workspace.targetIsCurrent(target):
        raise StaleWorkspaceError("The save committed, but its original tab changed.")
    siblingBindings = tuple(
        binding for binding in prepared.siblingBindings if workspace.targetIsCurrent(binding.target)
    )
    attachProject(prepared.project)
    _applySavedDocumentState(
        workspace, preferences, document, target, prepared, saved, siblingBindings,
    )
    if not closeCurrent:
        raise StaleWorkspaceError("The save committed, but the close review changed.")
    return saved
