"""Shared ancestor-graph indexing, capture verification, and storage helpers."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from graphlib import CycleError, TopologicalSorter
import sqlite3
from typing import TYPE_CHECKING, Protocol

from openplasmid.domain.sequence import SequenceRevision
from openplasmid.io.digestion import DigestionSourceArtifact, SavedDigestion
from openplasmid.io.formats import SequenceImportResult
from openplasmid.operations.gel import GelViewSettings
from openplasmid.operations.pcr import PcrRun
from openplasmid.operations.restriction import RestrictionDigest
from openplasmid.storage.gel_view_codec import encodeGelView
from openplasmid.storage.pcr_codec import encodePcrRun
from openplasmid.storage.project_core import (
    ProjectConnection,
    ProjectError,
    canonicalKey,
    matchRevisionCapture,
)
from openplasmid.storage.project_edits import AnnotationEvidence, AnnotationStep, annotationBase
from openplasmid.storage.restriction_codec import encodeRestrictionRun
from openplasmid.storage.revision_codec import sameRevisionSnapshot

if TYPE_CHECKING:
    from openplasmid.storage.project_pcr import CertifiedPcrRun
    from openplasmid.storage.project_runs import CertifiedRestrictionRun


@dataclass(frozen=True, slots=True)
class AncestorStorageCallbacks:
    """Public callback bundle supplied by a repository mixin for storing staged ancestors."""

    storeDigestion: Callable[..., None]
    storeDigestionAnnotations: Callable[..., None]
    storeAnnotationEvidence: Callable[..., SequenceImportResult | None]
    storeRevision: Callable[[ProjectConnection, SequenceRevision], None]
    verifyRunInput: Callable[[ProjectConnection, SequenceRevision], None]
    storeRestrictionRun: Callable[..., RestrictionDigest]
    storeRestrictionView: Callable[..., None]
    storePcrRun: Callable[..., None]
    storePcrView: Callable[..., None]


class _AncestorStoreProtocol(Protocol):
    """Typed mixin contract for storing staged ancestor runs and artifacts."""

    def _storeDigestion(
        self, connection: ProjectConnection, digestion: SavedDigestion, *, updateView: bool,
    ) -> None: ...
    def _storeDigestionAnnotations(
        self, connection: ProjectConnection, digestion: SavedDigestion,
        annotations: tuple[AnnotationEvidence, ...],
    ) -> None: ...
    def _storeAnnotationEvidence(
        self, connection: sqlite3.Connection, evidence: AnnotationEvidence, requestId: str,
        *, deferArtifact: bool = False,
    ) -> SequenceImportResult | None: ...
    def _storeRevision(
        self, connection: sqlite3.Connection, revision: SequenceRevision, *,
        isNamed: bool = False, isOperationOutput: bool = False, isPortableEvidence: bool = False,
    ) -> None: ...
    def _verifyRunInput(self, connection: sqlite3.Connection, template: SequenceRevision) -> None: ...
    def _storeRestrictionRun(
        self, connection: sqlite3.Connection, result: RestrictionDigest, payload: str, *, certify: bool,
    ) -> RestrictionDigest: ...
    def _storeRestrictionView(
        self, connection: sqlite3.Connection, run: RestrictionDigest, view: GelViewSettings,
        *, updateExisting: bool = True,
    ) -> None: ...
    def _storePcrRun(
        self, connection: sqlite3.Connection, result: PcrRun, *, certify: bool,
    ) -> None: ...
    def _storePcrView(
        self, connection: sqlite3.Connection, operationId: str, view: GelViewSettings,
        *, updateExisting: bool = True,
    ) -> None: ...


def buildAncestorCallbacks(store: _AncestorStoreProtocol) -> AncestorStorageCallbacks:
    """Construct an AncestorStorageCallbacks bundle from a repository/mixin instance."""
    return AncestorStorageCallbacks(
        storeDigestion=store._storeDigestion,
        storeDigestionAnnotations=store._storeDigestionAnnotations,
        storeAnnotationEvidence=store._storeAnnotationEvidence,
        storeRevision=store._storeRevision,
        verifyRunInput=store._verifyRunInput,
        storeRestrictionRun=store._storeRestrictionRun,
        storeRestrictionView=store._storeRestrictionView,
        storePcrRun=store._storePcrRun,
        storePcrView=store._storePcrView,
    )


def _primaryOpId(item: RestrictionDigest | PcrRun | SavedDigestion) -> str:
    """Return the primary operation ID owned by a staged run or saved digestion."""
    if type(item) is SavedDigestion:
        return item.result.operationId
    return item.operationId


def _itemOps(item: RestrictionDigest | PcrRun | SavedDigestion) -> tuple[str, ...]:
    """Return every operation ID carried by a staged run or saved digestion."""
    if type(item) is SavedDigestion:
        return tuple(digest.operationId for digest in (*item.ancestorRuns, item.result))
    return (item.operationId,)


def _sameDigestRun(first: RestrictionDigest, second: RestrictionDigest) -> bool:
    if first is second:
        return True
    return (
        encodeRestrictionRun(first) == encodeRestrictionRun(second)
        and sameRevisionSnapshot(first.template, second.template)
        and len(first.fragments) == len(second.fragments)
        and all(
            left.outputKey == right.outputKey
            and sameRevisionSnapshot(left.revision, right.revision)
            for left, right in zip(first.fragments, second.fragments, strict=True)
        )
    )


def _sameSavedDigestion(first: SavedDigestion, second: SavedDigestion) -> bool:
    if first is second:
        return True
    return (
        _sameDigestRun(first.result, second.result)
        and len(first.ancestorRuns) == len(second.ancestorRuns)
        and all(
            _sameDigestRun(left, right)
            for left, right in zip(first.ancestorRuns, second.ancestorRuns, strict=True)
        )
        and encodeGelView(first.view) == encodeGelView(second.view)
        and first.sourceArtifacts == second.sourceArtifacts
        and first.ancestryGaps == second.ancestryGaps
        and len(first.intakeRevisions) == len(second.intakeRevisions)
        and all(
            sameRevisionSnapshot(left, right)
            for left, right in zip(first.intakeRevisions, second.intakeRevisions, strict=True)
        )
        and len(first.annotationSteps) == len(second.annotationSteps)
        and all(
            left.isNameOnly == right.isNameOnly
            and sameRevisionSnapshot(left.parent, right.parent)
            and sameRevisionSnapshot(left.revision, right.revision)
            for left, right in zip(first.annotationSteps, second.annotationSteps, strict=True)
        )
    )


def _sameStagedRun(
    first: RestrictionDigest | PcrRun | SavedDigestion,
    second: RestrictionDigest | PcrRun | SavedDigestion,
) -> bool:
    """Return whether two staged ancestor entries represent the exact same run or bundle."""
    if first is second:
        return True
    if type(first) is PcrRun or type(second) is PcrRun:
        return (
            type(first) is PcrRun
            and type(second) is PcrRun
            and encodePcrRun(first) == encodePcrRun(second)
        )
    if type(first) is RestrictionDigest and type(second) is RestrictionDigest:
        return _sameDigestRun(first, second)
    if type(first) is SavedDigestion and type(second) is SavedDigestion:
        return _sameSavedDigestion(first, second)
    return False


def indexAncestorGraph(
    ancestors: tuple[RestrictionDigest | PcrRun | SavedDigestion, ...],
    annotationBases: dict[str, SequenceRevision],
    *,
    checkDigestion: object = None,
    allowDuplicateOpIds: bool = True,
) -> tuple[
    list[RestrictionDigest | PcrRun | SavedDigestion],
    dict[str, RestrictionDigest | PcrRun | SavedDigestion],
    dict[str, str | None],
    list[SequenceRevision],
]:
    """Normalize staged ancestors and index operation IDs, parent links, and snapshots."""
    normalized: list[RestrictionDigest | PcrRun | SavedDigestion] = []
    byOpId: dict[str, RestrictionDigest | PcrRun | SavedDigestion] = {}
    opParents: dict[str, str | None] = {}
    snapshots: list[SequenceRevision] = []
    runsByOp: dict[str, RestrictionDigest | PcrRun] = {}
    resolvedBases: dict[str, SequenceRevision] = {}
    primaryIndexByOp: dict[str, int] = {}
    seenSources: dict[str, DigestionSourceArtifact] = {}
    seenIntakes: dict[str, SequenceRevision] = {}
    seenSteps: dict[str, AnnotationStep] = {}

    for item in ancestors:
        if type(item) is RestrictionDigest or type(item) is PcrRun:
            checkedItem: RestrictionDigest | PcrRun | SavedDigestion = item
            primaryOp = item.operationId
            runEntries: tuple[tuple[RestrictionDigest | PcrRun, SequenceRevision], ...] = (
                (item, annotationBases.get(item.template.revisionId, item.template)),
            )
        elif type(item) is SavedDigestion:
            checked = checkDigestion(item) if callable(checkDigestion) else item
            checkedItem = checked
            primaryOp = checked.result.operationId
            steps = {step.revision.revisionId: step for step in checked.annotationSteps}
            runEntries = tuple(
                (
                    digest,
                    annotationBases.get(
                        (base := annotationBase(digest.template, steps)).revisionId, base,
                    ),
                )
                for digest in (*checked.ancestorRuns, checked.result)
            )
        else:
            raise ProjectError("Expected a staged restriction digest, PCR run, or saved digestion.")

        if not allowDuplicateOpIds:
            for run, _ in runEntries:
                if run.operationId in byOpId:
                    raise ProjectError(f"Duplicate staged ancestor operation ID {run.operationId!r}.")

        try:
            if type(checkedItem) is SavedDigestion:
                for source in checkedItem.sourceArtifacts:
                    existingSource = seenSources.setdefault(source.artifact.artifactId, source)
                    if existingSource != source:
                        raise ProjectError(
                            f"Conflicting staged source artifact ID {source.artifact.artifactId!r} "
                            f"for operation {primaryOp!r}."
                        )
                for intake in checkedItem.intakeRevisions:
                    existingIntake = seenIntakes.setdefault(intake.revisionId, intake)
                    if not sameRevisionSnapshot(existingIntake, intake):
                        raise ProjectError(
                            f"Conflicting staged intake revision ID {intake.revisionId!r} "
                            f"for operation {primaryOp!r}."
                        )
                for step in checkedItem.annotationSteps:
                    existingStep = seenSteps.setdefault(step.revision.revisionId, step)
                    if (
                        existingStep.isNameOnly != step.isNameOnly
                        or not sameRevisionSnapshot(existingStep.parent, step.parent)
                        or not sameRevisionSnapshot(existingStep.revision, step.revision)
                    ):
                        raise ProjectError(
                            f"Conflicting staged annotation step for {step.revision.revisionId!r} "
                            f"in operation {primaryOp!r}."
                        )

            for run, base in runEntries:
                opId = run.operationId
                parentOp = base.outputReference.operationId if base.outputReference is not None else None
                if opId in runsByOp:
                    existingRun = runsByOp[opId]
                    if (
                        not _sameStagedRun(existingRun, run)
                        or opParents[opId] != parentOp
                        or not sameRevisionSnapshot(resolvedBases[opId], base)
                    ):
                        raise ProjectError(f"Conflicting staged ancestor operation ID {opId!r}.")
                else:
                    runsByOp[opId] = run
                    opParents[opId] = parentOp
                    resolvedBases[opId] = base
                    snapshots.append(run.template)

            existingIndex = primaryIndexByOp.get(primaryOp)
            if existingIndex is not None:
                existingPrimary = normalized[existingIndex]
                if type(existingPrimary) is RestrictionDigest and type(checkedItem) is SavedDigestion:
                    normalized[existingIndex] = checkedItem
                    byOpId[primaryOp] = checkedItem
                    for digest in checkedItem.ancestorRuns:
                        byOpId.setdefault(digest.operationId, checkedItem)
                    snapshots.extend(checkedItem.intakeRevisions)
                elif type(existingPrimary) is SavedDigestion and type(checkedItem) is RestrictionDigest:
                    pass
                elif not _sameStagedRun(existingPrimary, checkedItem):
                    raise ProjectError(
                        f"Conflicting staged ancestor operation ID {primaryOp!r}."
                    )
                continue
        except (ValueError, TypeError, AttributeError) as error:
            if isinstance(error, ProjectError):
                raise
            raise ProjectError(str(error)) from error

        primaryIndexByOp[primaryOp] = len(normalized)
        normalized.append(checkedItem)
        byOpId[primaryOp] = checkedItem
        if type(checkedItem) is SavedDigestion:
            for digest in checkedItem.ancestorRuns:
                byOpId.setdefault(digest.operationId, checkedItem)
            snapshots.extend(checkedItem.intakeRevisions)

    return normalized, byOpId, opParents, snapshots


def orderReachableAncestors(
    normalized: list[RestrictionDigest | PcrRun | SavedDigestion],
    byOpId: dict[str, RestrictionDigest | PcrRun | SavedDigestion],
    opParents: dict[str, str | None],
    entryOperationIds: list[str],
    *,
    unreachableMessage: str,
    cycleMessage: str,
) -> tuple[RestrictionDigest | PcrRun | SavedDigestion, ...]:
    """Verify all staged operations are reachable from entry points and topologically sorted."""
    reachable: set[str] = set()
    frontier = list(entryOperationIds)
    while frontier:
        opId = frontier.pop()
        if opId in reachable or opId not in byOpId:
            continue
        reachable.add(opId)
        parentOp = opParents[opId]
        if parentOp is not None and parentOp in byOpId:
            frontier.append(parentOp)
    if reachable != set(byOpId):
        raise ProjectError(unreachableMessage)

    itemDependencies: dict[int, set[int]] = {index: set() for index in range(len(normalized))}
    ownOps = [frozenset(_itemOps(item)) for item in normalized]
    provider: dict[str, int] = {}
    for index, item in enumerate(normalized):
        primaryOp = _primaryOpId(item)
        for opId in ownOps[index]:
            if opId == primaryOp or opId not in provider:
                provider[opId] = index
    for childIndex, ops in enumerate(ownOps):
        for opId in ops:
            parentOp = opParents[opId]
            if parentOp is None:
                continue
            if parentOp == opId:
                raise ProjectError(cycleMessage)
            if parentOp in ops or parentOp not in provider:
                continue
            parentIndex = provider[parentOp]
            if parentIndex != childIndex:
                itemDependencies[childIndex].add(parentIndex)
    try:
        orderedIndices = tuple(TopologicalSorter(itemDependencies).static_order())
    except CycleError as error:
        raise ProjectError(cycleMessage) from error
    return tuple(normalized[index] for index in orderedIndices)


def validateStagedViewsAndCerts(
    analyses: tuple[RestrictionDigest | PcrRun | SavedDigestion, ...],
    certifications: tuple[CertifiedPcrRun | CertifiedRestrictionRun, ...],
    views: tuple[tuple[str, GelViewSettings], ...],
    *,
    allowedCertTypes: tuple[type, ...],
    certError: str,
    viewError: str,
) -> tuple[set[int], dict[str, GelViewSettings]]:
    """Validate ancestor certifications and per-run initial gel views."""
    if any(type(proof) not in allowedCertTypes for proof in certifications):
        raise ProjectError(certError)
    certified = {id(proof.result) for proof in certifications}
    stagedIds = {
        item.operationId for item in analyses if type(item) in (PcrRun, RestrictionDigest)
    }
    stagedViews = dict(views)
    if len(stagedViews) != len(views) or not stagedViews.keys() <= stagedIds:
        raise ProjectError(viewError)
    return certified, stagedViews


def storeStagedRunItem(
    callbacks: AncestorStorageCallbacks,
    connection: ProjectConnection,
    item: RestrictionDigest | PcrRun | SavedDigestion,
    annotations: tuple[AnnotationEvidence, ...],
    certifiedIds: set[int],
    stagedViews: dict[str, GelViewSettings],
) -> None:
    """Persist one staged SavedDigestion, RestrictionDigest, or PcrRun and its optional view."""
    if type(item) is SavedDigestion:
        callbacks.storeDigestion(connection, item, updateView=False)
        callbacks.storeDigestionAnnotations(connection, item, annotations)
        return
    if type(item) is RestrictionDigest:
        for evidence in annotations:
            if not evidence.history:
                raise ProjectError("Annotation evidence does not match the requested revision.")
            if evidence.history[-1].revisionId == item.template.revisionId:
                callbacks.storeAnnotationEvidence(
                    connection, evidence, f"restriction-edit-{canonicalKey(item.operationId)}",
                )
        callbacks.storeRevision(connection, item.template)
        callbacks.verifyRunInput(connection, item.template)
        retained = callbacks.storeRestrictionRun(
            connection, item, encodeRestrictionRun(item), certify=id(item) not in certifiedIds,
        )
        if item.operationId in stagedViews:
            callbacks.storeRestrictionView(
                connection, retained, stagedViews[item.operationId], updateExisting=False,
            )
        return
    assert type(item) is PcrRun
    for evidence in annotations:
        if not evidence.history:
            raise ProjectError("Annotation evidence does not match the requested revision.")
        if evidence.history[-1].revisionId == item.template.revisionId:
            callbacks.storeAnnotationEvidence(
                connection, evidence, f"pcr-edit-{canonicalKey(item.operationId)}",
            )
    callbacks.storePcrRun(connection, item, certify=id(item) not in certifiedIds)
    if item.operationId in stagedViews:
        callbacks.storePcrView(
            connection, item.operationId, stagedViews[item.operationId], updateExisting=False,
        )


def anySnapshotMatchesCapture(
    capture: SequenceImportResult,
    snapshots: tuple[SequenceRevision, ...] | list[SequenceRevision],
    *,
    exactEncoding: bool = False,
) -> bool:
    """Return whether at least one snapshot matches an ordinal record in capture."""
    return any(
        matchRevisionCapture(capture, revision, exactEncoding=exactEncoding)
        for revision in snapshots
    )
