"""Keep digestion results and source records available in the workspace."""

from collections.abc import Iterable
from dataclasses import replace
from hashlib import sha256
from itertools import chain, pairwise
import json

from openplasmid.domain.sequence import SequenceRevision
from openplasmid.io.digestion import DigestionSourceArtifact, SavedDigestion
from openplasmid.io.formats import SequenceImportResult
from openplasmid.operations.gel import GelViewSettings
from openplasmid.operations.restriction import DigestVerification, RestrictionDigest
from openplasmid.storage.project_edits import (
    AnnotationEvidence, AnnotationStep, annotationBase, annotationTrail, conflictingFeatureId,
    validateRecordOwnership,
)
from openplasmid.storage.restriction_codec import encodeRestrictionRun
from openplasmid.storage.revision_codec import (
    encodeRevision, matchesRecordedProduct, sameRevisionSnapshot,
)


class DigestionSession:
    """Keep accepted digestions by operation ID and support opening their source revisions."""

    def __init__(self) -> None:
        self._runs: dict[str, SavedDigestion] = {}
        self._checks: dict[str, dict[bytes, DigestVerification]] = {}
        self._lastCheck: dict[str, tuple[RestrictionDigest, DigestVerification]] = {}

    @staticmethod
    def _evidenceKey(run: RestrictionDigest) -> bytes:
        # The run codec references revisions. Include their entire encoded provenance and features.
        digest = sha256(encodeRestrictionRun(run).encode("utf-8"))
        for revision in (run.template, *(part.revision for part in run.fragments)):
            digest.update(b"\0")
            digest.update(encodeRevision(revision).encode("utf-8"))
        return digest.digest()

    def rememberVerification(self, run: RestrictionDigest, verdict: DigestVerification) -> None:
        self._checks.setdefault(run.operationId, {})[self._evidenceKey(run)] = verdict
        self._lastCheck[run.operationId] = (run, verdict)

    def verificationFor(self, run: RestrictionDigest) -> DigestVerification:
        """Return the explicit verification of this exact payload in this session."""
        cached = self._lastCheck.get(run.operationId)
        if cached is not None and cached[0] is run:
            return cached[1]
        checks = self._checks.get(run.operationId)
        if checks is None:
            return DigestVerification()
        verdict = checks.get(self._evidenceKey(run), DigestVerification())
        self._lastCheck[run.operationId] = (run, verdict)
        return verdict

    def requireAdoptable(self, run: RestrictionDigest) -> None:
        verdict = self.verificationFor(run)
        if verdict.status == "failed":
            raise ValueError(f"Digest verification failed for run {run.operationId}. {verdict.detail}")

    @property
    def runs(self) -> tuple[RestrictionDigest, ...]:
        return tuple(value.result for value in self._runs.values())

    @property
    def retainedAnnotationSteps(self) -> tuple[AnnotationStep, ...]:
        """Collect the verified annotation links carried by retained portable digestions."""
        steps = {step.revision.revisionId: step
                 for bundle in self._runs.values() for step in bundle.annotationSteps}
        return tuple(steps.values())

    def get(self, operationId: str) -> SavedDigestion | None:
        digestion = self._runs.get(operationId)
        if digestion is None:
            return None
        # A subsequent portable import may supply a previously unresolved ancestor.
        seenOperations = {operationId}
        while digestion.ancestryGaps:
            reference, = digestion.ancestryGaps
            if reference.operationId in seenOperations:
                raise ValueError(f"Digestion ancestry contains a cycle at {reference.operationId!r}.")
            seenOperations.add(reference.operationId)
            parent = self._runs.get(reference.operationId)
            if parent is None:
                break
            ancestorRuns = tuple(
                {run.operationId: run for run in (*parent.ancestorRuns, parent.result, *digestion.ancestorRuns)}.values()
            )
            sourceArtifacts = tuple(
                {src.artifact.artifactId: src for src in (*parent.sourceArtifacts, *digestion.sourceArtifacts)}.values()
            )
            intakeRevisions = tuple(
                {rev.revisionId: rev for rev in (*parent.intakeRevisions, *digestion.intakeRevisions)}.values()
            )
            annotationSteps = tuple(
                {step.revision.revisionId: step for step in (*parent.annotationSteps, *digestion.annotationSteps)}.values()
            )
            digestion = replace(
                digestion,
                ancestorRuns=ancestorRuns,
                sourceArtifacts=sourceArtifacts,
                ancestryGaps=parent.ancestryGaps,
                intakeRevisions=intakeRevisions,
                annotationSteps=annotationSteps,
            )
        return digestion

    def sourceBundle(self, revisionId: str) -> SavedDigestion | None:
        return next((
            value for value in self._runs.values()
            if any(item.revisionId == revisionId for item in self._snapshots(value))
        ), None)

    @staticmethod
    def _snapshots(digestion: SavedDigestion) -> Iterable[SequenceRevision]:
        yield from digestion.intakeRevisions
        for step in digestion.annotationSteps:
            yield step.parent
            yield step.revision
        for run in (*digestion.ancestorRuns, digestion.result):
            yield run.template
            yield from (fragment.revision for fragment in run.fragments)

    def snapshot(self, revisionId: str) -> SequenceRevision | None:
        bundle = self.sourceBundle(revisionId)
        if bundle is None:
            return None
        return next(item for item in self._snapshots(bundle) if item.revisionId == revisionId)

    def build(
        self, result: RestrictionDigest, view: GelViewSettings, capture: SequenceImportResult | None,
        annotationEvidence: AnnotationEvidence | None = None,
    ) -> SavedDigestion:
        """Include any earlier runs and the selected original record in the saved digestion."""
        template = result.template
        baseHint = (
            annotationEvidence.history[0]
            if annotationEvidence is not None and annotationEvidence.history
            else template
        )
        prior = self.sourceBundle(baseHint.revisionId) or self.sourceBundle(template.revisionId)
        indexedSteps = {
            step.revision.revisionId: step for step in prior.annotationSteps
        } if prior is not None else {}
        if annotationEvidence is not None:
            history = annotationEvidence.history
            indexedSteps.update((child.revisionId, AnnotationStep(parent, child))
                                for parent, child in pairwise(history))
            capture = annotationEvidence.capture or capture
        trail = annotationTrail(template, indexedSteps)
        base = trail[0].parent if trail else template
        reference = base.outputReference
        parent = self.get(reference.operationId) if reference is not None else None
        if parent is not None:
            return SavedDigestion(
                result, view, (*parent.ancestorRuns, parent.result),
                parent.sourceArtifacts, parent.ancestryGaps, parent.intakeRevisions,
                (*parent.annotationSteps, *trail),
            )
        sources = ()
        intake = ()
        if capture is not None:
            sources = (DigestionSourceArtifact(capture.source, capture.formatName),)
            if type(base.sourceOrdinal) is int and 1 <= base.sourceOrdinal <= len(capture.records):
                original = capture.records[base.sourceOrdinal - 1]
                if original.revisionId != base.revisionId:
                    intake = (original,)
        elif base.sourceArtifactId is not None:
            bundle = prior or self.sourceBundle(base.revisionId)
            if bundle is not None:
                sources = tuple(
                    value for value in bundle.sourceArtifacts
                    if value.artifact.artifactId == base.sourceArtifactId
                )
                intake = tuple(
                    value for value in bundle.intakeRevisions
                    if value.sourceArtifactId == base.sourceArtifactId
                )
        return SavedDigestion(
            result, view, sourceArtifacts=sources,
            ancestryGaps=() if reference is None else (reference,), intakeRevisions=intake,
            annotationSteps=trail,
        )

    def checkCompatible(
        self, digestion: SavedDigestion, snapshots: Iterable[SequenceRevision] = (),
        captures: Iterable[SequenceImportResult] = (),
        annotationSteps: Iterable[AnnotationStep] = (),
    ) -> None:
        """Reject a conflicting portable import before mutating the session or project."""
        combined = {operationId: value.result for operationId, value in self._runs.items()}
        for run in (*digestion.ancestorRuns, digestion.result):
            cached = combined.get(run.operationId)
            if cached is not None and encodeRestrictionRun(cached) != encodeRestrictionRun(run):
                raise ValueError(f"Conflicting restriction operation ID {run.operationId!r}.")
            combined[run.operationId] = run
        steps = {step.revision.revisionId: step for step in annotationSteps}
        for value in (*self._runs.values(), digestion):
            for step in value.annotationSteps:
                previous = steps.setdefault(step.revision.revisionId, step)
                if (not sameRevisionSnapshot(previous.parent, step.parent)
                        or not sameRevisionSnapshot(previous.revision, step.revision)
                        or previous.isNameOnly != step.isNameOnly):
                    raise ValueError(f"Conflicting annotation history for {step.revision.revisionId!r}.")
        self._checkParents(combined, steps)
        bundled = (item for value in (*self._runs.values(), digestion)
                   for item in self._snapshots(value))
        edited = (item for step in steps.values() for item in (step.parent, step.revision))
        existing = {}
        for revision in chain(snapshots, bundled, edited):
            prior = existing.setdefault(revision.revisionId, revision)
            if not sameRevisionSnapshot(prior, revision):
                raise ValueError(f"Conflicting revision ID {revision.revisionId!r}.")
        validateRecordOwnership(existing.values(), steps)
        self._checkSnapshotOwners(existing, steps)
        descriptors = {
            source.artifact.artifactId: source
            for value in self._runs.values()
            for source in value.sourceArtifacts
        }
        descriptors.update((capture.source.artifactId, DigestionSourceArtifact(
            capture.source, capture.formatName,
        )) for capture in captures)
        for source in digestion.sourceArtifacts:
            existing = descriptors.get(source.artifact.artifactId)
            if existing is not None and existing != source:
                raise ValueError(f"Conflicting source artifact ID {source.artifact.artifactId!r}.")

    @staticmethod
    def _checkSnapshotOwners(
        snapshots: dict[str, SequenceRevision], steps: dict[str, AnnotationStep],
    ) -> None:
        origins = {}
        for revision in snapshots.values():
            base = annotationBase(revision, steps)
            if base.sourceArtifactId is not None:
                origin = (base.sourceArtifactId, base.sourceOrdinal)
                if origins.setdefault(origin, base.recordId) != base.recordId:
                    raise ValueError(f"Conflicting source record ID at ordinal {base.sourceOrdinal}.")
        encoded = (json.loads(encodeRevision(revision)) for revision in snapshots.values())
        featureId = conflictingFeatureId(encoded, steps)
        if featureId is not None:
            raise ValueError(f"Conflicting feature ID {featureId!r}.")

    @staticmethod
    def _checkParents(runs: dict[str, RestrictionDigest], steps: dict[str, AnnotationStep]) -> None:
        complete = set()
        for operationId in runs:
            currentOp = operationId
            path = set()
            while currentOp in runs and currentOp not in complete:
                if currentOp in path:
                    raise ValueError(f"Circular restriction ancestry at {currentOp!r}.")
                path.add(currentOp)
                template = annotationBase(runs[currentOp].template, steps)
                reference = template.outputReference
                if reference is None or reference.operationId not in runs:
                    break
                currentOp = reference.operationId
                candidate = next((
                    fragment.revision for fragment in runs[currentOp].fragments
                    if fragment.outputKey == reference.outputKey
                ), None)
                if candidate is None:
                    raise ValueError(f"Unknown generating restriction output {reference.outputKey!r}.")
                if not matchesRecordedProduct(template, candidate):
                    raise ValueError("The recorded source differs from its generating restriction output.")
            complete.update(path)

    def retain(self, digestion: SavedDigestion) -> None:
        """Record an accepted result and register any previously unknown ancestry."""
        indexSteps = {step.revision.revisionId: step for step in digestion.annotationSteps}
        for index, run in enumerate(digestion.ancestorRuns):
            if run.operationId not in self._runs:
                view = replace(digestion.view, selectedOutputKey=None)
                neededSteps = {
                    step.revision.revisionId: step
                    for ancestor in digestion.ancestorRuns[:index + 1]
                    for step in annotationTrail(ancestor.template, indexSteps)
                }
                self._runs[run.operationId] = replace(
                    digestion, result=run, view=view, ancestorRuns=digestion.ancestorRuns[:index],
                    annotationSteps=tuple(neededSteps.values()),
                )
        self._runs[digestion.result.operationId] = digestion
