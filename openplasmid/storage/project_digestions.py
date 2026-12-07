"""Link portable restriction evidence and saved gel views to native projects."""

from __future__ import annotations

import sqlite3
from typing import TYPE_CHECKING

from openplasmid.domain.provenance import OutputReference
from openplasmid.io.digestion import (
    DigestionSourceArtifact,
    SavedDigestion,
    validateDigestion,
    validateDigestionView,
)
from openplasmid.operations.gel import GelViewSettings
from openplasmid.operations.pcr import PcrRun
from openplasmid.storage.project_analysis import (
    AncestorStorageCallbacks,
    anySnapshotMatchesCapture,
    indexAncestorGraph,
    orderReachableAncestors,
    storeStagedRunItem,
    validateStagedViewsAndCerts,
)
from openplasmid.storage.project_core import (
    ProjectConnection,
    ProjectError,
    canonicalKey,
    firstRecordRevision,
    loadArtifact,
    loadGelView,
    operationKind,
    projectHeader,
    storeGelView,
    validateCapture,
)
from openplasmid.storage.project_edits import AnnotationEvidence, annotationTrail
from openplasmid.storage.project_pcr import CertifiedPcrRun
from openplasmid.storage.restriction_codec import encodeRestrictionRun
from openplasmid.storage.revision_codec import (
    encodeRevision,
    matchesRecordedProduct,
    renamedRevisionPayload,
)

if TYPE_CHECKING:
    from openplasmid.domain.sequence import SequenceRevision
    from openplasmid.io.formats import SequenceImportResult
    from openplasmid.operations.restriction import RestrictionDigest


def loadRestrictionView(
    connection: sqlite3.Connection, run: RestrictionDigest,
) -> GelViewSettings:
    """Load and validate a restriction run's saved gel view, or return defaults."""
    if projectHeader(connection) < 4:
        return GelViewSettings()
    view = loadGelView(
        connection,
        "restriction_views",
        run.operationId,
        validate=lambda candidate: validateDigestionView(run, candidate),
        errorLabel="gel view",
    )
    return GelViewSettings() if view is None else view


class ProjectDigestionMixin:
    """Store the run data needed to reopen the digestion in another project."""

    @staticmethod
    def _storeRestrictionView(
        connection: sqlite3.Connection, run: RestrictionDigest, view: GelViewSettings,
        *, updateExisting: bool = True,
    ) -> None:
        storeGelView(
            connection,
            "restriction_views",
            run.operationId,
            view,
            validate=lambda checked: validateDigestionView(run, checked),
            errorLabel=f"gel view for run {run.operationId!r}",
            updateExisting=updateExisting,
        )

    def saveRestrictionView(
        self, operationId: str, view: GelViewSettings, *, timeout: float = 30.0,
    ) -> None:
        """Replace a run's presentation settings without changing the run itself."""
        with self._write(timeout=timeout) as connection:
            run = self._loadRestrictionRun(connection, operationId)
            self._storeRestrictionView(connection, run, view)

    def getDigestion(self, operationId: str) -> SavedDigestion:
        """Resolve the stored run, exact source ancestry and view without engine or catalogue access."""
        with self._read() as connection:
            return self._loadDigestion(connection, operationId)

    def _loadDigestion(self, connection: sqlite3.Connection, operationId: str) -> SavedDigestion:
        result = self._loadRestrictionRun(connection, operationId)
        ancestors, gaps = self._restrictionAncestry(connection, result)
        sources, intakes, annotationSteps = {}, {}, {}
        for run in (*ancestors, result):
            trail = self._loadAnnotationTrail(connection, run.template)
            annotationSteps.update((step.revision.revisionId, step) for step in trail)
            base = trail[0].parent if trail else run.template
            if base.sourceArtifactId is not None:
                source, intake = self._loadDigestionSource(connection, base)
                sources[source.artifact.artifactId] = source
                if intake is not None and intake.revisionId != base.revisionId:
                    intakes[intake.revisionId] = intake
        return SavedDigestion(
            result, loadRestrictionView(connection, result), ancestors, tuple(sources.values()),
            gaps, tuple(intakes.values()), tuple(annotationSteps.values()),
        )

    def _restrictionAncestry(
        self, connection: sqlite3.Connection, result: RestrictionDigest,
    ) -> tuple[tuple[RestrictionDigest, ...], tuple[OutputReference, ...]]:
        run = result
        visited = {run.operationId}
        ancestors = []
        while True:
            trail = self._loadAnnotationTrail(connection, run.template)
            base = trail[0].parent if trail else run.template
            reference = base.outputReference
            if reference is None:
                return tuple(reversed(ancestors)), ()
            if reference.operationId in visited:
                raise ProjectError(f"Circular restriction ancestry at run {reference.operationId!r}.")
            visited.add(reference.operationId)
            if operationKind(connection, reference.operationId) in ("pcr", "assembly"):
                # A portable digestion can carry the exact PCR- or assembly-derived snapshot and its
                # reference, while the full non-digest run remains in the native project.
                return tuple(reversed(ancestors)), (reference,)
            try:
                run = self._loadRestrictionRun(connection, reference.operationId)
            except KeyError as error:
                if projectHeader(connection) >= 4:
                    origin = self._loadOutputOrigin(connection, base.recordId)
                    if origin is not None and origin["was_gap"]:
                        return tuple(reversed(ancestors)), (reference,)
                raise ProjectError(f"Missing generating run {reference.operationId!r}.") from error
            ancestors.append(run)

    def _loadDigestionSource(
        self, connection: sqlite3.Connection, revision: SequenceRevision,
    ) -> tuple[DigestionSourceArtifact, SequenceRevision | None]:
        artifactId = revision.sourceArtifactId
        source = loadArtifact(connection, artifactId)
        formatName = connection.execute(
            "SELECT format FROM artifacts WHERE artifact_id = ?", (artifactId,),
        ).fetchone()[0]
        fields = (artifactId, revision.sourceOrdinal)
        match = connection.execute(
            "SELECT revision_id FROM intake_revisions WHERE artifact_id = ? AND source_ordinal = ?",
            fields,
        ).fetchone()
        if match is None and projectHeader(connection) >= 4:
            match = connection.execute(
                "SELECT revision_id FROM portable_intake_revisions "
                "WHERE artifact_id = ? AND source_ordinal = ?", fields,
            ).fetchone()
        intake = self._loadRevision(connection, match[0]) if match is not None else None
        return DigestionSourceArtifact(source, formatName), intake

    def registerDigestion(self, digestion: SavedDigestion, *, timeout: float = 30.0) -> SavedDigestion:
        """Import a digestion in one transaction and update the main run's saved view.

        Reopening reuses exact revision and operation identities even when the supplied
        presentation settings differ. Offline replay uses recorded outcomes.
        """
        digestion = self._checkedDigestion(digestion)
        with self._write(timeout=timeout) as connection:
            self._storeDigestion(connection, digestion, updateView=True)
            return self._loadDigestion(connection, digestion.result.operationId)

    @staticmethod
    def _checkedDigestion(digestion: SavedDigestion) -> SavedDigestion:
        try:
            return validateDigestion(digestion)
        except ValueError as error:
            raise ProjectError(str(error)) from error

    def _checkedAdoptionDigestion(
        self, digestion: SavedDigestion, revision: SequenceRevision, revisionPayload: str,
    ) -> SavedDigestion:
        digestion = self._checkedDigestion(digestion)
        reference = revision.outputReference
        if (reference is None or reference.operationId != digestion.result.operationId
                or not any(fragment.outputKey == reference.outputKey
                           and encodeRevision(fragment.revision) == revisionPayload
                           for fragment in digestion.result.fragments)):
            raise ProjectError("The candidate is not an exact output of the supplied digestion.")
        return digestion

    def _storeDigestion(
        self, connection: sqlite3.Connection, digestion: SavedDigestion, *, updateView: bool,
    ) -> None:
        for source in digestion.sourceArtifacts:
            self._storePortableSource(connection, source)
        for revision in digestion.intakeRevisions:
            self._storePortableIntake(connection, revision)
        steps = {step.revision.revisionId: step for step in digestion.annotationSteps}
        for run in (*digestion.ancestorRuns, digestion.result):
            trail = annotationTrail(run.template, steps)
            base = trail[0].parent if trail else run.template
            self._storePortableRevision(connection, base, digestion.ancestryGaps)
            for step in trail:
                self._storeAnnotationStep(
                    connection, step.parent, step.revision, isNameOnly=step.isNameOnly,
                )
            self._storeRestrictionRun(connection, run, encodeRestrictionRun(run), certify=False)
        self._storeRestrictionView(
            connection, digestion.result, digestion.view, updateExisting=updateView,
        )
        self._verifyStoredRuns(connection)

    def _storeDigestionAnnotations(
        self, connection: ProjectConnection, digestion: SavedDigestion,
        annotations: tuple[AnnotationEvidence, ...],
    ) -> None:
        """Store annotation edits and available source captures for the digestion templates."""
        templates = {run.template.revisionId for run in (*digestion.ancestorRuns, digestion.result)}
        for evidence in annotations:
            if evidence.history[-1].revisionId in templates:
                self._validateAnnotationEvidence(evidence, evidence.history[-1])
                self._storeAnnotationEvidence(
                    connection, evidence, f"restriction-edit-{canonicalKey(digestion.result.operationId)}",
                )

    def _storePortableSource(
        self, connection: sqlite3.Connection, source: DigestionSourceArtifact,
    ) -> None:
        self._recordArtifact(connection, source.artifact, source.formatName, "original")
        artifactId = source.artifact.artifactId
        intake = connection.execute("SELECT 1 FROM intakes WHERE artifact_id = ?", (artifactId,))
        if intake.fetchone() is None:
            connection.execute("INSERT OR IGNORE INTO portable_sources VALUES (?)", (artifactId,))

    def _storePortableIntake(self, connection: sqlite3.Connection, revision: SequenceRevision) -> None:
        self._storePortableRevision(connection, revision, ())
        fields = (revision.sourceArtifactId, revision.sourceOrdinal)
        existing = connection.execute(
            "SELECT revision_id FROM intake_revisions WHERE artifact_id = ? AND source_ordinal = ? "
            "UNION ALL SELECT revision_id FROM portable_intake_revisions "
            "WHERE artifact_id = ? AND source_ordinal = ?", (*fields, *fields),
        ).fetchone()
        if existing is not None and existing[0] != revision.revisionId:
            raise ProjectError(f"Conflicting intake revision at source ordinal {revision.sourceOrdinal}.")
        if existing is None:
            connection.execute(
                "INSERT INTO portable_intake_revisions VALUES (?, ?, ?)",
                (*fields, revision.revisionId),
            )

    def _storePortableRevision(
        self, connection: sqlite3.Connection, revision: SequenceRevision,
        gaps: tuple[OutputReference, ...],
    ) -> None:
        existing = firstRecordRevision(connection, revision.recordId)
        if (existing is not None
                and renamedRevisionPayload(existing) != renamedRevisionPayload(revision)):
            raise ProjectError(f"Conflicting record ID {revision.recordId!r} in portable evidence.")
        if revision.sourceArtifactId is not None:
            self._checkPortableSourceRevision(connection, revision)
        reference = revision.outputReference
        self._storeRevision(connection, revision, isPortableEvidence=True)
        if reference is not None:
            candidate = self._portableGeneratingProduct(connection, reference, gaps)
            if candidate is not None and not matchesRecordedProduct(revision, candidate):
                raise ProjectError("Portable source revision differs from its generating output.")
            if candidate is None or candidate.recordId != revision.recordId:
                connection.execute(
                    "INSERT OR IGNORE INTO restriction_origins VALUES (?, ?, ?, ?)",
                    (revision.recordId, reference.operationId, reference.outputKey, candidate is None),
                )

    def _portableGeneratingProduct(
        self, connection: sqlite3.Connection, reference: OutputReference,
        gaps: tuple[OutputReference, ...],
    ) -> SequenceRevision | None:
        try:
            revision, _, _ = self._loadGeneratingOutput(connection, reference)
        except KeyError as error:
            if reference in gaps:
                return None
            raise ProjectError(f"Missing generating run {reference.operationId!r}.") from error
        return revision

    @staticmethod
    def _checkPortableSourceRevision(connection: sqlite3.Connection, revision: SequenceRevision) -> None:
        fields = (revision.sourceArtifactId, revision.sourceOrdinal)
        records = {row[0] for row in connection.execute(
            "SELECT record_id FROM revisions WHERE source_artifact_id = ? AND source_ordinal = ? "
            "AND revision_id NOT IN (SELECT child_revision_id FROM annotation_steps)", fields,
        )}
        if records and records != {revision.recordId}:
            raise ProjectError(f"Conflicting portable source record ID at ordinal {revision.sourceOrdinal}.")
        if connection.execute("SELECT 1 FROM intakes WHERE artifact_id = ?", (fields[0],)).fetchone():
            if connection.execute(
                "SELECT 1 FROM intake_revisions WHERE artifact_id = ? AND source_ordinal = ?", fields,
            ).fetchone() is None:
                raise ProjectError(f"Portable source ordinal {revision.sourceOrdinal} is outside the intake.")

    def _prepareAnalysisRuns(
        self, runs: tuple[PcrRun | SavedDigestion, ...], capture: SequenceImportResult | None,
        independent: bool, *, trailing: PcrRun | SavedDigestion | None = None,
        output: OutputReference | None = None, terminalTemplate: SequenceRevision | None = None,
        annotations: tuple[AnnotationEvidence, ...] = (),
    ) -> tuple[PcrRun | SavedDigestion, ...]:
        """Validate staged evidence and its relationship to the final operation or adopted output."""
        if type(independent) is not bool:
            raise TypeError("independent must be a boolean.")
        if independent and capture is None:
            raise ProjectError("An independent analysis intake requires its source capture.")
        bases = {}
        for evidence in annotations:
            self._validateAnnotationEvidence(evidence, evidence.history[-1])
            bases[evidence.history[-1].revisionId] = evidence.history[0]
        if terminalTemplate is not None:
            terminalTemplate = bases.get(terminalTemplate.revisionId, terminalTemplate)
        staged = (*runs, trailing) if trailing is not None else runs
        if any(type(value) not in (PcrRun, SavedDigestion) for value in staged):
            raise ProjectError("Expected a staged PCR run or saved digestion.")
        normalized, byOpId, opParents, snapshots = indexAncestorGraph(
            staged, bases, checkDigestion=self._checkedDigestion, allowDuplicateOpIds=True,
        )
        if trailing is not None:
            entryPoint = trailing.result.operationId if type(trailing) is SavedDigestion else trailing.operationId
        else:
            reference = terminalTemplate.outputReference if terminalTemplate is not None else output
            entryPoint = reference.operationId if reference is not None else None
        ordered = orderReachableAncestors(
            normalized,
            byOpId,
            opParents,
            [entryPoint] if entryPoint is not None else [],
            unreachableMessage="Staged analyses must supply the selected output's ancestry.",
            cycleMessage="Staged analyses must supply the selected output's ancestry.",
        )
        if output is not None and trailing is None and output.operationId not in byOpId:
            raise ProjectError("Staged analyses do not include the selected generating run.")
        if capture is not None:
            validateCapture(capture)
            if not anySnapshotMatchesCapture(capture, snapshots, exactEncoding=True):
                raise ProjectError("No analysis input matches the supplied source capture.")
        return ordered  # type: ignore[return-value]

    def _analysisCallbacks(self) -> AncestorStorageCallbacks:
        return AncestorStorageCallbacks(
            storeDigestion=self._storeDigestion,
            storeDigestionAnnotations=self._storeDigestionAnnotations,
            storeAnnotationEvidence=self._storeAnnotationEvidence,
            storeRevision=self._storeRevision,
            verifyRunInput=self._verifyRunInput,
            storeRestrictionRun=self._storeRestrictionRun,
            storeRestrictionView=self._storeRestrictionView,
            storePcrRun=self._storePcrRun,
            storePcrView=self._storePcrView,
        )

    def _storeAnalysisRuns(
        self, connection: ProjectConnection, analyses: tuple[PcrRun | SavedDigestion, ...],
        capture: SequenceImportResult | None, independent: bool, *,
        certifications: tuple[CertifiedPcrRun, ...] = (),
        views: tuple[tuple[str, GelViewSettings], ...] = (),
        annotations: tuple[AnnotationEvidence, ...] = (),
    ) -> SequenceImportResult | None:
        certified, stagedViews = validateStagedViewsAndCerts(
            analyses,
            certifications,
            views,
            allowedCertTypes=(CertifiedPcrRun,),
            certError="Invalid PCR certification.",
            viewError="Staged PCR views require unique IDs of staged PCR runs.",
        )
        newCapture = None
        if capture is not None:
            registered, isNew = self._registerCapture(
                connection, capture, independent=independent, preserveCaptureIdentity=True,
            )
            if registered.source.artifactId != capture.source.artifactId:
                raise ProjectError("The analysis input differs from the registered intake.")
            if isNew:
                newCapture = registered
        callbacks = self._analysisCallbacks()
        for analysis in analyses:
            storeStagedRunItem(
                callbacks, connection, analysis, annotations, certified, stagedViews,
            )
        return newCapture
