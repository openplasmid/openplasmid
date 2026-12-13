"""Collect and atomically commit the exact evidence pinned to an Assembly plan."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING
from uuid import NAMESPACE_URL, uuid5

from openplasmid.application.assembly_session import (
    AssemblyDigestInput,
    AssemblyOccurrence,
    AssemblySource,
)
from openplasmid.application.pcr_session import AssemblyPcrInput
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.io.digestion import SavedDigestion
from openplasmid.io.formats import SequenceImportResult
from openplasmid.operations.assembly import AssemblyRun, assemblePlan
from openplasmid.operations.gel import GelViewSettings
from openplasmid.operations.pcr import PcrRun
from openplasmid.operations.restriction import RestrictionDigest
from openplasmid.storage.project_analysis import anySnapshotMatchesCapture, indexAncestorGraph
from openplasmid.storage.project_assembly import EndModificationStep, certifyAssemblyRun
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
    endModifications: tuple[EndModificationStep, ...] = ()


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
    endModificationsByChild: dict[str, EndModificationStep] = {}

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

    def collectSourceEvidence(source: AssemblySource) -> None:
        current: AssemblySource | None = source
        while current is not None:
            digestion = None
            pcr = None
            if isinstance(current.value, AssemblyDigestInput):
                digestion = workspace.digestions.get(current.value.run.operationId)
            elif isinstance(current.value, AssemblyPcrInput):
                pcr = current.value.run
            evidence = workspace.analysisEvidence(current.revision, digestion=digestion, pcr=pcr)
            for item in evidence.runs:
                recordAncestor(item)
            if isinstance(current.value, (AssemblyDigestInput, AssemblyPcrInput)):
                recordAncestor(current.value.run)
            recordCapture(evidence.capture, evidence.independent)
            recordCaptureForRevision(current.sourceRevision)
            recordCaptureForRevision(current.revision)
            for cert in evidence.certifications:
                certificationsByRun.setdefault(cert.result.operationId, cert)
            for opId, view in evidence.views:
                viewsByOp.setdefault(opId, view)
            for annotation in evidence.annotations:
                annotationsByRevision.setdefault(annotation.history[-1].revisionId, annotation)
            directAnnotation = workspace.annotationEvidence(current.revision)
            if directAnnotation is not None:
                annotationsByRevision.setdefault(
                    directAnnotation.history[-1].revisionId, directAnnotation,
                )
                recordCapture(directAnnotation.capture, directAnnotation.independent)
            elif (
                current.upstreamSource is None
                and current.revision.outputReference is None
                and current.revision.sourceArtifactId is None
            ):
                directInputsByRevision.setdefault(current.revision.revisionId, current.revision)
            if current.upstreamSource is not None:
                assert current.endModification is not None
                retainedEnd = (
                    len(current.upstreamSource.revision)
                    if current.retainedEnd is None
                    else current.retainedEnd
                )
                endModificationsByChild.setdefault(
                    current.revision.revisionId,
                    EndModificationStep(
                        child=current.revision,
                        parent=current.upstreamSource.revision,
                        kind=current.endModification,
                        retainedStart=current.retainedStart,
                        retainedEnd=retainedEnd,
                    ),
                )
            current = current.upstreamSource

    for occurrence in occurrences:
        if occurrence.source is not None:
            collectSourceEvidence(occurrence.source)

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
        endModifications=tuple(endModificationsByChild.values()),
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


def _peelEndModificationsAndAnnotations(
    rev: SequenceRevision,
    endModByChild: dict[str, EndModificationStep],
    annotationBases: dict[str, SequenceRevision],
) -> tuple[SequenceRevision, list[EndModificationStep]]:
    steps: list[EndModificationStep] = []
    seen: set[str] = set()
    while rev.revisionId not in seen:
        seen.add(rev.revisionId)
        if rev.revisionId in endModByChild:
            step = endModByChild[rev.revisionId]
            steps.append(step)
            rev = step.parent
        elif rev.revisionId in annotationBases:
            rev = annotationBases[rev.revisionId]
        else:
            break
    return rev, steps


def _selectMissingEndModifications(
    repository: ProjectRepository,
    run: AssemblyRun,
    evidence: AssemblySaveEvidence,
) -> tuple[EndModificationStep, ...]:
    if not evidence.endModifications:
        return ()
    annotationBases = {
        item.history[-1].revisionId: item.history[0] for item in evidence.annotations
    }
    endModByChild = {step.child.revisionId: step for step in evidence.endModifications}
    reachableByChild: dict[str, EndModificationStep] = {}
    for spec in run.plan.occurrences:
        _, steps = _peelEndModificationsAndAnnotations(spec.inputRevision, endModByChild, annotationBases)
        for step in steps:
            reachableByChild.setdefault(step.child.revisionId, step)
    if not reachableByChild:
        return ()
    existingRevs = repository.existingRevisionIds(reachableByChild)
    return tuple(step for childId, step in reachableByChild.items() if childId not in existingRevs)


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
    endModByChild = {step.child.revisionId: step for step in evidence.endModifications}
    _, byOp, opParents, _ = indexAncestorGraph(evidence.ancestors, annotationBases)

    existingOps = repository.existingOperationIds(byOp)
    neededItems: list[RestrictionDigest | PcrRun | SavedDigestion] = []
    seenItems: set[int] = set()
    visitedOps: set[str] = set()
    frontier: list[str] = []
    endModParents: set[str] = set()
    for spec in run.plan.occurrences:
        base, steps = _peelEndModificationsAndAnnotations(spec.inputRevision, endModByChild, annotationBases)
        for step in steps:
            endModParents.add(step.parent.revisionId)
        if base.outputReference is not None:
            frontier.append(base.outputReference.operationId)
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
    } | endModParents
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
    neededEndModifications = _selectMissingEndModifications(repository, run, evidence)
    inputIds = {spec.inputRevision.revisionId for spec in run.plan.occurrences}
    endModParents = {step.parent.revisionId for step in neededEndModifications}
    allowedDirectIds = inputIds | endModParents
    annotationChildIds = {item.history[-1].revisionId for item in evidence.annotations}
    candidateDirect = [
        rev for rev in evidence.directInputs
        if rev.revisionId in allowedDirectIds and rev.revisionId not in annotationChildIds
    ]
    existingDirect = repository.existingRevisionIds(rev.revisionId for rev in candidateDirect)
    neededDirectInputs = tuple(
        rev for rev in candidateDirect if rev.revisionId not in existingDirect
    )
    snapshots = (
        *_ancestorSnapshots(run, neededAncestors),
        *(item.history[0] for item in neededAnnotations),
        *(step.parent for step in neededEndModifications),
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
        endModifications=neededEndModifications,
    )
