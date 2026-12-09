"""Collect and atomically commit the exact evidence pinned to an Assembly plan."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING
from uuid import NAMESPACE_URL, uuid5

from openplasmid.application.assembly_session import AssemblyDigestInput, AssemblyOccurrence
from openplasmid.application.pcr_session import AssemblyPcrInput
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.io.digestion import SavedDigestion
from openplasmid.io.formats import SequenceImportResult
from openplasmid.operations.assembly import AssemblyRun, assemblePlan
from openplasmid.operations.gel import GelViewSettings
from openplasmid.operations.pcr import PcrRun
from openplasmid.operations.restriction import RestrictionDigest
from openplasmid.storage.project_analysis import anySnapshotMatchesCapture, indexAncestorGraph
from openplasmid.storage.project_assembly import certifyAssemblyRun
from openplasmid.storage.project_core import matchRevisionCapture
from openplasmid.storage.project_edits import AnnotationEvidence
from openplasmid.storage.project_pcr import CertifiedPcrRun
from openplasmid.storage.project_runs import CertifiedRestrictionRun
from openplasmid.storage.projects import ProjectRepository

if TYPE_CHECKING:
    from openplasmid.application.workspace import Workspace


@dataclass(frozen=True, slots=True)
class AssemblySaveEvidence:
    """Immutable ancestor runs, captures, and annotation edits snapshot for an off-thread save."""

    ancestors: tuple[RestrictionDigest | PcrRun | SavedDigestion, ...] = ()
    captures: tuple[tuple[SequenceImportResult, bool], ...] = ()
    certifications: tuple[CertifiedPcrRun | CertifiedRestrictionRun, ...] = ()
    views: tuple[tuple[str, GelViewSettings], ...] = ()
    annotations: tuple[AnnotationEvidence, ...] = ()
    directInputs: tuple[SequenceRevision, ...] = ()


def _matchOpenCapture(
    workspace: Workspace, revision: SequenceRevision,
) -> tuple[SequenceImportResult, bool] | None:
    """Find an exact open capture matching this source revision, if available."""
    if revision.sourceArtifactId is None or revision.sourceOrdinal is None:
        return None
    for document in workspace.documents:
        if matchRevisionCapture(document.capture, revision):
            assert document.capture is not None
            return document.capture, document.isIndependentIntake
    return None


def collectAssemblySaveEvidence(
    workspace: Workspace, occurrences: tuple[AssemblyOccurrence, ...],
) -> AssemblySaveEvidence:
    """Snapshot staged ancestry evidence before starting the save worker."""
    ancestorsByOp: dict[str, RestrictionDigest | PcrRun | SavedDigestion] = {}
    capturesByArtifact: dict[str, tuple[SequenceImportResult, bool]] = {}
    certificationsByRun: dict[str, CertifiedPcrRun | CertifiedRestrictionRun] = {}
    viewsByOp: dict[str, GelViewSettings] = {}
    annotationsByRevision: dict[str, AnnotationEvidence] = {}
    directInputsByRevision: dict[str, SequenceRevision] = {}

    def recordCapture(capture: SequenceImportResult | None, independent: bool) -> None:
        if capture is not None and capture.source.artifactId not in capturesByArtifact:
            capturesByArtifact[capture.source.artifactId] = (capture, independent)

    def recordCaptureForRevision(revision: SequenceRevision) -> None:
        matched = _matchOpenCapture(workspace, revision)
        if matched is not None:
            recordCapture(*matched)

    def recordAncestor(item: RestrictionDigest | PcrRun | SavedDigestion) -> None:
        if isinstance(item, SavedDigestion):
            for run in (*item.ancestorRuns, item.result):
                recordCaptureForRevision(run.template)
            primaryOp = item.result.operationId
            existing = ancestorsByOp.get(primaryOp)
            if existing is None or isinstance(existing, RestrictionDigest):
                ancestorsByOp[primaryOp] = item
        else:
            recordCaptureForRevision(item.template)
            ancestorsByOp.setdefault(item.operationId, item)

    for occurrence in occurrences:
        source = occurrence.source
        if source is None:
            continue
        digestion = None
        pcr = None
        if isinstance(source.value, AssemblyDigestInput):
            digestion = workspace.digestions.get(source.value.run.operationId)
        elif isinstance(source.value, AssemblyPcrInput):
            pcr = source.value.run
        evidence = workspace.analysisEvidence(source.revision, digestion=digestion, pcr=pcr)
        for item in evidence.runs:
            recordAncestor(item)
        if isinstance(source.value, (AssemblyDigestInput, AssemblyPcrInput)):
            recordAncestor(source.value.run)
        recordCapture(evidence.capture, evidence.independent)
        recordCaptureForRevision(source.sourceRevision)
        recordCaptureForRevision(source.revision)
        for cert in evidence.certifications:
            certificationsByRun.setdefault(cert.result.operationId, cert)
        for opId, view in evidence.views:
            viewsByOp.setdefault(opId, view)
        for annotation in evidence.annotations:
            annotationsByRevision.setdefault(annotation.history[-1].revisionId, annotation)
        directAnnotation = workspace.annotationEvidence(source.revision)
        if directAnnotation is not None:
            annotationsByRevision.setdefault(
                directAnnotation.history[-1].revisionId, directAnnotation,
            )
            recordCapture(directAnnotation.capture, directAnnotation.independent)
        elif source.revision.outputReference is None and source.revision.sourceArtifactId is None:
            directInputsByRevision.setdefault(source.revision.revisionId, source.revision)

    directInputs = tuple(
        rev for revId, rev in directInputsByRevision.items()
        if revId not in annotationsByRevision
    )

    return AssemblySaveEvidence(
        ancestors=tuple(ancestorsByOp.values()),
        captures=tuple(capturesByArtifact.values()),
        certifications=tuple(certificationsByRun.values()),
        views=tuple(viewsByOp.items()),
        annotations=tuple(annotationsByRevision.values()),
        directInputs=directInputs,
    )


def _ancestorSnapshots(
    run: AssemblyRun, ancestors: tuple[RestrictionDigest | PcrRun | SavedDigestion, ...],
) -> tuple[SequenceRevision, ...]:
    snapshots: list[SequenceRevision] = [spec.inputRevision for spec in run.plan.occurrences]
    for item in ancestors:
        if isinstance(item, SavedDigestion):
            for digest in (*item.ancestorRuns, item.result):
                snapshots.append(digest.template)
            snapshots.extend(item.intakeRevisions)
        else:
            snapshots.append(item.template)
    return tuple(snapshots)


def _selectMissingAncestors(
    repository: ProjectRepository,
    run: AssemblyRun,
    evidence: AssemblySaveEvidence,
) -> tuple[
    tuple[RestrictionDigest | PcrRun | SavedDigestion, ...],
    tuple[CertifiedPcrRun | CertifiedRestrictionRun, ...],
    tuple[tuple[str, GelViewSettings], ...],
    tuple[AnnotationEvidence, ...],
]:
    """Filter staged ancestors down to the reachable subgraph not yet stored in repository."""
    annotationBases = {
        item.history[-1].revisionId: item.history[0] for item in evidence.annotations
    }
    _, byOp, opParents, _ = indexAncestorGraph(evidence.ancestors, annotationBases)

    existingOps = repository.existingOperationIds(byOp)
    neededItems: list[RestrictionDigest | PcrRun | SavedDigestion] = []
    seenItems: set[int] = set()
    visitedOps: set[str] = set()
    inputBases = (annotationBases.get(spec.inputRevision.revisionId, spec.inputRevision)
                  for spec in run.plan.occurrences)
    frontier = [base.outputReference.operationId for base in inputBases
                if base.outputReference is not None]
    while frontier:
        opId = frontier.pop()
        if opId in visitedOps:
            continue
        visitedOps.add(opId)
        if opId in existingOps:
            continue
        item = byOp.get(opId)
        if item is None:
            continue
        if id(item) not in seenItems:
            seenItems.add(id(item))
            neededItems.append(item)
        if isinstance(item, SavedDigestion):
            ownOps = {digest.operationId for digest in (*item.ancestorRuns, item.result)}
            for digest in (*item.ancestorRuns, item.result):
                parentOp = opParents.get(digest.operationId)
                if (
                    parentOp is not None
                    and parentOp not in ownOps
                    and parentOp not in visitedOps
                ):
                    frontier.append(parentOp)
        else:
            parentOp = opParents.get(opId)
            if parentOp is not None and parentOp not in visitedOps:
                frontier.append(parentOp)

    neededAncestors = tuple(neededItems)
    stagedRunIds = {
        item.operationId
        for item in neededAncestors
        if isinstance(item, (PcrRun, RestrictionDigest))
    }
    neededRunIds = stagedRunIds | {
        digest.operationId
        for item in neededAncestors
        if isinstance(item, SavedDigestion)
        for digest in (*item.ancestorRuns, item.result)
    }
    neededCerts = tuple(
        cert for cert in evidence.certifications if cert.result.operationId in neededRunIds
    )
    neededViews = tuple((opId, view) for opId, view in evidence.views if opId in stagedRunIds)
    relevantRevisions = {
        rev.revisionId for rev in _ancestorSnapshots(run, neededAncestors)
    }
    candidateAnnotations = [
        item for item in evidence.annotations
        if item.history[-1].revisionId in relevantRevisions
    ]
    existingRevs = repository.existingRevisionIds(
        item.history[-1].revisionId for item in candidateAnnotations
    )
    neededAnnotations = tuple(
        item for item in candidateAnnotations
        if item.history[-1].revisionId not in existingRevs
    )
    return neededAncestors, neededCerts, neededViews, neededAnnotations


def commitAssemblyRun(
    repository: ProjectRepository,
    run: AssemblyRun,
    cleanName: str,
    requestId: str,
    evidence: AssemblySaveEvidence,
) -> AssemblyRun:
    """Certify and commit a named circular construct and the evidence reachable from its inputs."""
    neededAncestors, neededCerts, neededViews, neededAnnotations = _selectMissingAncestors(
        repository, run, evidence,
    )
    inputIds = {spec.inputRevision.revisionId for spec in run.plan.occurrences}
    annotationChildIds = {item.history[-1].revisionId for item in evidence.annotations}
    candidateDirect = [
        rev for rev in evidence.directInputs
        if rev.revisionId in inputIds and rev.revisionId not in annotationChildIds
    ]
    existingDirect = repository.existingRevisionIds(rev.revisionId for rev in candidateDirect)
    neededDirectInputs = tuple(
        rev for rev in candidateDirect if rev.revisionId not in existingDirect
    )
    snapshots = (
        *_ancestorSnapshots(run, neededAncestors),
        *(item.history[0] for item in neededAnnotations),
    )
    captures = tuple(
        (capture, independent)
        for capture, independent in evidence.captures
        if anySnapshotMatchesCapture(capture, snapshots)
    )

    namedRun = assemblePlan(
        run.plan,
        name=cleanName,
        operationId=str(uuid5(NAMESPACE_URL, f"openplasmid:assembly-save:{requestId}")),
        outputKey=run.outputKey,
        createdAt=run.createdAt,
    )
    certification = certifyAssemblyRun(namedRun)
    return repository.registerAssemblyRun(
        namedRun,
        cleanName,
        requestId=requestId,
        certification=certification,
        ancestors=neededAncestors,
        ancestorCaptures=captures,
        ancestorCertifications=neededCerts,
        ancestorViews=neededViews,
        ancestorAnnotations=neededAnnotations,
        directInputs=neededDirectInputs,
    )
