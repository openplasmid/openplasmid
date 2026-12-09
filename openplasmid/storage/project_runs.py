"""Save restriction runs and reopen their recorded inputs and outputs."""

from __future__ import annotations

from dataclasses import dataclass
from graphlib import CycleError, TopologicalSorter
from pathlib import Path
import sqlite3
import threading
from typing import TYPE_CHECKING

from openplasmid.domain.provenance import OutputReference
from openplasmid.operations.restriction import DigestVerification, RestrictionDigest, rebuildRestrictionRun
from openplasmid.storage.project_core import (
    ProjectError,
    ProjectStoreProtocol,
    annotationProductBase,
    canonicalKey,
    firstRecordRevision,
    independentProduct,
    loadOperationOutputs,
    loadOutputOrigin,
    loadRevision,
    matchRevisionCapture,
    operationKind,
    payloadChecksum,
    projectHeader,
    requireCatalogueDigestReader,
    requireCdsProjectionReader,
    validateCapture,
    verifyRunInput,
)
from openplasmid.storage.project_digestions import loadRestrictionView
from openplasmid.storage.restriction_codec import decodeRestrictionRun, encodeRestrictionRun
from openplasmid.storage.revision_codec import (
    matchesRecordedProduct,
    renamedRevisionPayload,
    sameRevisionSnapshot,
)

if TYPE_CHECKING:
    from openplasmid.domain.features import SnapgeneFeatureEvidence
    from openplasmid.domain.fragments import DNAFragment
    from openplasmid.domain.sequence import SequenceRevision
    from openplasmid.io.digestion import SavedDigestion
    from openplasmid.io.formats import SequenceImportResult
    from openplasmid.operations.assembly import AssemblyRun
    from openplasmid.operations.gel import GelViewSettings
    from openplasmid.operations.pcr import PcrRun
    from openplasmid.storage.project_edits import AnnotationEvidence
    from openplasmid.storage.project_pcr import CertifiedPcrRun


def operationOutputOwners(connection: sqlite3.Connection) -> dict[str, OutputReference]:
    """Resolve each product record to its single generating operation and output key."""
    version = projectHeader(connection)
    if version < 3:
        return {}
    owners = {}
    tables: tuple[str, ...] = ("restriction_outputs",)
    if version >= 5:
        tables = (*tables, "pcr_outputs")
    if version >= 12:
        tables = (*tables, "assembly_outputs")
    for table in tables:
        for recordId, operationId, key in connection.execute(
            f"SELECT r.record_id, o.operation_id, o.output_key FROM {table} o "
            "JOIN revisions r USING (revision_id)",
        ):
            if recordId in owners:
                raise ProjectError(f"Multiple operation outputs claim record {recordId!r}.")
            owners[recordId] = OutputReference(operationId, key)
    if version >= 4:
        # Schema v4 named this ledger for restriction, its only operation type at the time.
        for recordId, operationId, key in connection.execute(
            "SELECT record_id, operation_id, output_key FROM restriction_origins",
        ):
            reference = OutputReference(operationId, key)
            if recordId in owners and owners[recordId] != reference:
                raise ProjectError(f"Conflicting output owners for record {recordId!r}.")
            owners[recordId] = reference
    return owners


def _verifyNewRestrictionRun(result: RestrictionDigest) -> None:
    expected = rebuildRestrictionRun(result)
    if (result.scan.status, result.status) != (expected.scan.status, expected.status):
        raise ValueError("The recorded scan or digest status differs from the modeled outcome.")
    if (result.matchingPolicy, result.duplexPolicy, result.coordinateConvention, result.digestModel) != (
        expected.matchingPolicy, expected.duplexPolicy, expected.coordinateConvention, expected.digestModel,
    ):
        raise ValueError("The recorded digest policies differ from the modeled policies.")
    if len(result.cuts) != len(expected.cuts):
        raise ValueError(f"Expected {len(expected.cuts)} cuts, recorded {len(result.cuts)}.")
    for n, (recorded, modeled) in enumerate(zip(result.cuts, expected.cuts, strict=True), 1):
        if recorded != modeled:
            raise ValueError(
                f"Cleavage boundaries or site evidence differ at cut {n}. "
                f"Expected top/bottom {modeled.topBoundary}/{modeled.bottomBoundary}, "
                f"recorded {recorded.topBoundary}/{recorded.bottomBoundary}."
            )
    if len(result.fragments) != len(expected.fragments):
        raise ValueError(f"Expected {len(expected.fragments)} products, recorded {len(result.fragments)}.")
    if (not set(expected.scan.warnings).issubset(result.scan.warnings)
            or not set(expected.warnings).issubset(result.warnings)):
        raise ValueError("The restriction run omits model diagnostics.")
    for fragment, projected in zip(result.fragments, expected.fragments, strict=True):
        key = fragment.outputKey
        if (fragment.operationId, key, fragment.sourceRevisionId) != (
            projected.operationId, projected.outputKey, projected.sourceRevisionId,
        ):
            raise ValueError(f"Restriction product {key!r} has inconsistent output or source identity.")
        if fragment.featureMappings != projected.featureMappings:
            raise ValueError(f"Restriction product {key!r} has inconsistent feature mappings.")
        if fragment.sourceSpans != projected.sourceSpans:
            raise ValueError(f"Restriction product {key!r} differs in its source spans.")
        if fragment.revision.duplexGeometry != projected.revision.duplexGeometry:
            raise ValueError(f"Restriction product {key!r} differs in its strand occupancy or ends.")
        if not sameRevisionSnapshot(fragment.revision, projected.revision):
            raise ValueError(f"Restriction product {key!r} differs from the modeled revision.")
        if not set(projected.warnings).issubset(fragment.warnings):
            raise ValueError(f"Restriction product {key!r} omits model diagnostics.")


@dataclass(frozen=True, slots=True, init=False)
class CertifiedRestrictionRun:
    """A restriction result reconstructed with its recorded supported engine version."""

    result: RestrictionDigest

    def __init__(self, result: RestrictionDigest) -> None:
        _verifyNewRestrictionRun(result)
        object.__setattr__(self, "result", result)


def certifyRestrictionRun(result: RestrictionDigest) -> CertifiedRestrictionRun:
    """Check the predicted sites and products before accepting a worker's new digest."""
    return CertifiedRestrictionRun(result)


def checkRecordedDigest(result: RestrictionDigest) -> DigestVerification:
    """Compare this run with its recorded engine and inputs, offline and without writing."""
    try:
        _verifyNewRestrictionRun(result)
    except ValueError as error:
        return DigestVerification("failed", str(error))
    return DigestVerification("verified")


def verifyAncestry(parents: dict[str, tuple[str, ...]]) -> None:
    """Verify the cross-operation ancestry graph is acyclic."""
    try:
        TopologicalSorter(parents).prepare()
    except CycleError as error:
        cycle = error.args[1] if len(error.args) > 1 and error.args[1] else ()
        culprit = cycle[0] if cycle else "unknown"
        raise ProjectError(f"Circular operation ancestry at operation {culprit!r}.") from error


def loadRestrictionRun(
    connection: sqlite3.Connection,
    root: Path,
    operationId: str,
    *,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> RestrictionDigest:
    """Load and decode a stored restriction run without instantiating a repository."""
    if projectHeader(connection) < 3:
        raise KeyError(operationId)
    row = connection.execute(
        "SELECT * FROM restriction_runs WHERE operation_id = ?", (operationId,),
    ).fetchone()
    if row is None:
        raise KeyError(operationId)
    try:
        payload = row["payload"]
        if payloadChecksum(payload) != row["payload_sha256"]:
            raise ValueError("Stored restriction payload checksum differs.")
        template = loadRevision(
            connection, root, row["template_revision_id"],
            snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
        outputs = loadOperationOutputs(
            connection, root, "restriction_outputs", operationId,
            label="restriction", snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
        result = decodeRestrictionRun(payload, template, outputs)
        if result.operationId != operationId:
            raise ValueError("Stored restriction operation identity differs.")
        return result
    except (ValueError, TypeError, KeyError, AttributeError) as error:
        raise ProjectError(f"Invalid stored restriction run {operationId!r}: {error}") from error


def verifyRestrictionRuns(
    connection: sqlite3.Connection,
    root: Path,
    *,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> dict[str, tuple[str, ...]]:
    """Verify stored restriction runs, their views, and return parent operation IDs."""
    version = projectHeader(connection)
    if version < 3:
        return {}
    named = dict(connection.execute("SELECT record_id, revision_id FROM named_records"))
    parents: dict[str, tuple[str, ...]] = {}
    loadedRuns: dict[str, RestrictionDigest] = {}
    for operationId, in connection.execute("SELECT operation_id FROM restriction_runs"):
        run = loadRestrictionRun(
            connection, root, operationId,
            snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
        loadedRuns[operationId] = run
        reference = run.template.outputReference
        if reference is not None:
            parents[operationId] = (reference.operationId,)
            verifyRunInput(
                connection, root, run.template,
                snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
            )
        for fragment in run.fragments:
            namedId = named.get(fragment.revision.recordId)
            if namedId is None:
                continue
            revision = loadRevision(
                connection, root, namedId,
                snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
            )
            base = annotationProductBase(
                connection, root, revision,
                snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
            )
            if (not run.cuts or revision.name.strip().casefold() == run.template.name.strip().casefold()
                    or not matchesRecordedProduct(base, fragment.revision)):
                raise ProjectError(f"Invalid named restriction product {namedId!r}.")
    if version >= 4:
        for operationId, in connection.execute("SELECT operation_id FROM restriction_views"):
            run = loadedRuns.get(operationId)
            if run is None:
                run = loadRestrictionRun(
                    connection, root, operationId,
                    snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
                )
            loadRestrictionView(connection, run)
    return parents


class ProjectRunMixin:
    """Provide the restriction-run operations used by ProjectRepository."""

    def registerRestrictionRun(
        self: ProjectStoreProtocol, result: RestrictionDigest, *, capture: SequenceImportResult | None = None,
        independent: bool = False, view: GelViewSettings | None = None,
        certification: CertifiedRestrictionRun | None = None,
        ancestors: tuple[PcrRun | SavedDigestion, ...] = (),
        ancestorCapture: SequenceImportResult | None = None, ancestorIndependent: bool = False,
        ancestorCertifications: tuple[CertifiedPcrRun, ...] = (),
        ancestorViews: tuple[tuple[str, GelViewSettings], ...] = (),
        annotationEvidence: AnnotationEvidence | None = None,
        ancestorAnnotations: tuple[AnnotationEvidence, ...] = (),
        timeout: float = 30.0,
    ) -> RestrictionDigest:
        """Retain a run and all its snapshots in one write, without naming products.

        First registration checks occurrences and products using captured inputs.
        A matching operation ID is idempotent. A source without a managed artifact
        can be stored directly. Supply an exact capture for a new file intake.
        Only an explicitly independent intake can keep new identities for an
        already known source.
        """
        try:
            payload = encodeRestrictionRun(result)
            outputs = tuple((item.outputKey, item.revision) for item in result.fragments)
            decodeRestrictionRun(payload, result.template, outputs)
        except (ValueError, TypeError, AttributeError) as error:
            raise ProjectError(f"Invalid restriction run: {error}") from error
        if certification is not None and (
            type(certification) is not CertifiedRestrictionRun or certification.result is not result
        ):
            raise ProjectError("Restriction certification belongs to another result.")
        prepared = ()
        if (ancestors or ancestorCapture is not None or ancestorIndependent
                or ancestorViews or ancestorCertifications or ancestorAnnotations):
            prepared = self._prepareAnalysisRuns(
                ancestors, ancestorCapture, ancestorIndependent, terminalTemplate=result.template,
                annotations=ancestorAnnotations,
            )

        if type(independent) is not bool:
            raise TypeError("independent must be a boolean.")
        if independent and capture is None:
            raise ProjectError("An independent restriction intake requires its source capture.")
        if capture is not None:
            validateCapture(capture)
            if not matchRevisionCapture(capture, result.template, exactEncoding=True):
                raise ProjectError("The restriction input differs from its supplied source capture.")
            ordinal = result.template.sourceOrdinal

        operationId = result.operationId
        if annotationEvidence is not None:
            self._validateAnnotationEvidence(annotationEvidence, result.template)
        with self._write(timeout=timeout) as connection:
            newAncestorCapture = self._storeAnalysisRuns(
                connection, prepared, ancestorCapture, ancestorIndependent,
                certifications=ancestorCertifications, views=ancestorViews,
                annotations=ancestorAnnotations,
            ) if prepared or ancestorViews or ancestorCertifications or ancestorAnnotations else None
            newCapture = False
            if capture is not None:
                capture, newCapture = self._registerCapture(
                    connection, capture, independent=independent, preserveCaptureIdentity=True,
                )
                if capture.records[ordinal - 1].revisionId != result.template.revisionId:
                    raise ProjectError("The restriction input differs from the registered intake.")
            if annotationEvidence is not None:
                self._storeAnnotationEvidence(
                    connection, annotationEvidence, f"restriction-edit-{canonicalKey(operationId)}",
                )
            self._storeRevision(connection, result.template)
            verifyRunInput(
                connection, self.path, result.template,
                snapgeneSources=self._snapgeneSources, snapgeneLock=self._snapgeneSourcesLock,
            )
            retained = self._storeRestrictionRun(
                connection, result, payload, certify=certification is None,
            )
            if view is not None:
                self._storeRestrictionView(connection, retained, view)
            if newCapture:
                stagingId = f"restriction-{canonicalKey(operationId)}"
                self._preserveArtifact(
                    capture.source, capture.captureBytes, stagingId,
                    promotedPaths=connection.newManagedArtifacts,
                )
            if newAncestorCapture is not None:
                stagingId = f"restriction-ancestor-{canonicalKey(operationId)}"
                self._preserveArtifact(
                    newAncestorCapture.source, newAncestorCapture.captureBytes, stagingId,
                    promotedPaths=connection.newManagedArtifacts,
                )
            return retained

    def _storeRestrictionRun(
        self, connection: sqlite3.Connection, result: RestrictionDigest, payload: str,
        *, certify: bool,
    ) -> RestrictionDigest:
        operationId = result.operationId
        if operationKind(connection, operationId) in ("pcr", "assembly"):
            raise ProjectError(f"Conflicting operation ID {operationId!r}.")
        row = connection.execute(
            "SELECT payload FROM restriction_runs WHERE operation_id = ?", (operationId,),
        ).fetchone()
        if row is not None and row["payload"] != payload:
            raise ProjectError(f"Conflicting restriction operation ID {operationId!r}.")
        closesGap = False
        if row is None:
            closesGap = self._hasAncestryGap(connection, operationId)
            if certify:
                try:
                    _verifyNewRestrictionRun(result)
                except ValueError as error:
                    raise ProjectError(
                        f"Cannot certify a new run from restriction engine {result.engineVersion!r}. "
                        f"{error}"
                    ) from error
            try:
                engineNumber = int(result.engineVersion)
            except ValueError as error:
                raise ProjectError(
                    f"Unsupported restriction engine version {result.engineVersion!r}."
                ) from error
            if engineNumber >= 7:
                requireCatalogueDigestReader(connection)
            elif result.engineVersion == "6":
                requireCdsProjectionReader(connection)
            connection.execute(
                "INSERT INTO restriction_runs VALUES (?, ?, ?, ?)",
                (operationId, result.template.revisionId, payload, payloadChecksum(payload)),
            )
        for ordinal, fragment in enumerate(result.fragments, start=1):
            revision = fragment.revision
            if row is None:
                self._storeOutputCandidate(connection, revision)
                connection.execute(
                    "INSERT INTO restriction_outputs VALUES (?, ?, ?, ?)",
                    (operationId, fragment.outputKey, revision.revisionId, ordinal),
                )
                connection.execute(
                    "DELETE FROM restriction_origins WHERE record_id = ?", (revision.recordId,),
                )
            else:
                self._storeRevision(connection, revision, isOperationOutput=True)
        retained = self._loadRestrictionRun(connection, operationId)
        if closesGap:
            self._closeAncestryGap(connection, operationId)
        return retained

    def _storeOutputCandidate(
        self, connection: sqlite3.Connection, revision: SequenceRevision,
    ) -> None:
        existing = firstRecordRevision(connection, revision.recordId)
        if existing is None:
            self._storeRevision(connection, revision, isOperationOutput=True)
            return
        origin = loadOutputOrigin(connection, revision.recordId)
        if (origin is None or not origin["was_gap"]
                or (origin["operation_id"], origin["output_key"]) != (
                    revision.outputReference.operationId, revision.outputReference.outputKey,
                )
                or renamedRevisionPayload(existing) != renamedRevisionPayload(revision)):
            raise ProjectError(f"Conflicting output record ID {revision.recordId!r}.")
        self._storeRevision(connection, revision, isPortableEvidence=True)

    def _loadRestrictionRun(
        self, connection: sqlite3.Connection, operationId: str,
    ) -> RestrictionDigest:
        return loadRestrictionRun(
            connection, self.path, operationId,
            snapgeneSources=self._snapgeneSources, snapgeneLock=self._snapgeneSourcesLock,
        )

    def _verifyRunInput(self, connection: sqlite3.Connection, template: SequenceRevision) -> None:
        verifyRunInput(
            connection, self.path, template,
            snapgeneSources=self._snapgeneSources, snapgeneLock=self._snapgeneSourcesLock,
        )

    @staticmethod
    def _loadOutputOrigin(
        connection: sqlite3.Connection, recordId: str,
    ) -> sqlite3.Row | None:
        return loadOutputOrigin(connection, recordId)

    @staticmethod
    def _hasAncestryGap(connection: sqlite3.Connection, operationId: str) -> bool:
        return connection.execute(
            "SELECT 1 FROM restriction_origins WHERE operation_id = ? AND was_gap = 1 LIMIT 1",
            (operationId,),
        ).fetchone() is not None

    def _closeAncestryGap(self, connection: sqlite3.Connection, operationId: str) -> None:
        self._verifyStoredRuns(connection)
        connection.execute(
            "UPDATE restriction_origins SET was_gap = 0 WHERE operation_id = ?", (operationId,),
        )

    def listRestrictionRuns(self, revisionId: str | None = None) -> tuple[RestrictionDigest, ...]:
        """List completed runs, optionally for one exact input, newest registration first."""
        with self._read() as connection:
            if projectHeader(connection) < 3:
                return ()
            byRevision = "AND template_revision_id = ?" if revisionId is not None else ""
            rows = connection.execute(
                "SELECT operation_id FROM restriction_runs "
                f"WHERE json_extract(payload, '$.status') = 'completed' {byRevision} ORDER BY rowid DESC",
                (revisionId,) if revisionId is not None else (),
            )
            return tuple(self._loadRestrictionRun(connection, row[0]) for row in rows)

    def getRestrictionRun(self, operationId: str) -> RestrictionDigest:
        """Reopen an exact recorded result without originals, catalogue lookup or engine work."""
        with self._read() as connection:
            return self._loadRestrictionRun(connection, operationId)

    def getRecordedRun(self, operationId: str) -> RestrictionDigest | PcrRun | AssemblyRun:
        """Load a retained analysis from its global operation ID in one read transaction."""
        with self._read() as connection:
            kind = operationKind(connection, operationId)
            if kind == "restriction":
                return self._loadRestrictionRun(connection, operationId)
            if kind == "pcr":
                return self._loadPcrRun(connection, operationId)
            if kind == "assembly":
                return self._loadAssemblyRun(connection, operationId)
            raise KeyError(operationId)

    def getRestrictionOutput(self, operationId: str, outputKey: str) -> DNAFragment:
        """Return a product of this recorded operation by its stable output key."""
        for fragment in self.getRestrictionRun(operationId).fragments:
            if fragment.outputKey == outputKey:
                return fragment
        raise KeyError(OutputReference(operationId, outputKey))

    def getRestrictionOutputReference(self, revisionId: str) -> OutputReference | None:
        """Return the generating reference for a candidate or a named snapshot of it."""
        with self._read() as connection:
            try:
                reference = self._loadRevision(connection, revisionId).outputReference
            except KeyError:
                return None
            if reference is not None and operationKind(connection, reference.operationId) in ("pcr", "assembly"):
                return None
            return reference

    def _checkOutputAdoption(
        self, connection: sqlite3.Connection, revision: SequenceRevision, nameKey: str,
    ) -> None:
        reference = revision.outputReference
        if reference is None:
            return
        _, template, canAdopt = self._loadGeneratingOutput(connection, reference)
        if not canAdopt:
            raise ProjectError("An uncut restriction product cannot be named as a descendant.")
        if template is not None and template.name.strip().casefold() == nameKey:
            raise ProjectError("A product name must differ from its template name.")

    def saveRestrictionOutput(
        self, operationId: str, outputKey: str, name: str, *, requestId: str,
        independent: bool = False,
    ) -> SequenceRevision:
        """Name a candidate or explicitly save an independent copy with its generating reference."""
        if type(independent) is not bool:
            raise TypeError("independent must be a boolean.")
        fragment = self.getRestrictionOutput(operationId, outputKey)
        revision = fragment.revision
        if independent:
            self._validateRequestId(requestId)
            revision = independentProduct(revision, requestId)
        return self.saveRevision(revision, name, requestId=requestId)

    def adoptRestrictionOutput(self: ProjectStoreProtocol, operationId: str, outputKey: str) -> SequenceRevision:
        """Resolve adoption to the named record, or to the same immutable candidate."""
        with self._read() as connection:
            run = self._loadRestrictionRun(connection, operationId)
            if not run.cuts:
                raise ProjectError("An uncut restriction product cannot be adopted as a descendant.")
            for fragment in run.fragments:
                if fragment.outputKey == outputKey:
                    candidate = fragment.revision
                    named = connection.execute(
                        "SELECT revision_id FROM named_records WHERE record_id = ?",
                        (candidate.recordId,),
                    ).fetchone()
                    if named is None:
                        return candidate
                    return self._loadRevision(connection, named[0])
            raise KeyError(OutputReference(operationId, outputKey))

    def _storeOutputAdoptionCandidate(
        self, connection: sqlite3.Connection, revision: SequenceRevision,
    ) -> None:
        reference = revision.outputReference
        try:
            product, _, _ = self._loadGeneratingOutput(connection, reference)
        except KeyError as error:
            raise ProjectError(
                "Register the generating restriction run or PCR run (or assembly run) before using its output."
            ) from error
        if not matchesRecordedProduct(revision, product):
            raise ProjectError("Adoption differs from its recorded output.")
        if firstRecordRevision(connection, revision.recordId) is None:
            self._storeRevision(connection, revision, isOperationOutput=True)
            connection.execute(
                "INSERT INTO restriction_origins VALUES (?, ?, ?, 0)",
                (revision.recordId, reference.operationId, reference.outputKey),
            )
        else:
            self._storeRevision(connection, revision)
