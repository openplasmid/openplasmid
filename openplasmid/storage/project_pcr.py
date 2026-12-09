"""Commit and reopen PCR results, exact primer revisions and selected gel views."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
import sqlite3
import threading
from typing import TYPE_CHECKING

from openplasmid.domain.provenance import OutputReference
from openplasmid.operations.gel import GelViewSettings
from openplasmid.operations.pcr import PcrProduct, PcrRun, validatePcrEvidence
from openplasmid.storage.pcr_codec import decodePcrRun, encodePcrRun
from openplasmid.storage.project_core import (
    ProjectError,
    ProjectStoreProtocol,
    annotationProductBase,
    canonicalKey,
    independentProduct,
    isIdentity,
    loadGelView,
    loadOperationOutputs,
    loadRevision,
    operationKind,
    payloadChecksum,
    projectHeader,
    requireCdsProjectionReader,
    storeGelView,
    verifyRunInput,
)
from openplasmid.storage.project_primer_pairs import (
    listStoredPrimerPairs,
    loadPrimerRevision,
    storePrimerRevision,
    unownedPrimerCondition,
)
from openplasmid.storage.revision_codec import renamedRevisionPayload

if TYPE_CHECKING:
    from openplasmid.domain.features import SnapgeneFeatureEvidence
    from openplasmid.domain.sequence import SequenceRevision
    from openplasmid.io.formats import SequenceImportResult
    from openplasmid.storage.project_edits import AnnotationEvidence


@dataclass(frozen=True, slots=True, init=False)
class CertifiedPcrRun:
    """A PCR result whose evidence and completeness have been checked."""

    result: PcrRun

    def __init__(self, result: PcrRun, *, isCanceled: Callable[[], bool] | None = None) -> None:
        validatePcrEvidence(result, checkCompleteness=True, isCanceled=isCanceled)
        object.__setattr__(self, "result", result)


def certifyPcrRun(
    result: PcrRun, *, isCanceled: Callable[[], bool] | None = None,
) -> CertifiedPcrRun:
    """Validate one result's prediction and completeness before publication."""
    return CertifiedPcrRun(result, isCanceled=isCanceled)


def _checkPcrView(connection: sqlite3.Connection, operationId: str, view: GelViewSettings) -> None:
    key = view.selectedOutputKey
    if key is not None and connection.execute(
        "SELECT 1 FROM pcr_outputs WHERE operation_id = ? AND output_key = ?", (operationId, key),
    ).fetchone() is None:
        raise ValueError("The saved gel selection refers to an unknown PCR output.")


def loadPcrView(connection: sqlite3.Connection, operationId: str) -> GelViewSettings | None:
    """Load, verify, and validate a PCR run's saved gel view."""
    return loadGelView(
        connection,
        "pcr_views",
        operationId,
        validate=lambda view: _checkPcrView(connection, operationId, view),
        errorLabel="PCR gel view",
    )


def storePcrView(
    connection: sqlite3.Connection,
    operationId: str,
    view: GelViewSettings,
    *,
    updateExisting: bool = True,
) -> None:
    """Encode, validate, and upsert a PCR run's gel view."""
    storeGelView(
        connection,
        "pcr_views",
        operationId,
        view,
        validate=lambda checked: _checkPcrView(connection, operationId, checked),
        errorLabel="PCR gel view",
        updateExisting=updateExisting,
    )


def loadPcrRun(
    connection: sqlite3.Connection,
    root: Path,
    operationId: str,
    *,
    checkCompleteness: bool = False,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> PcrRun:
    """Load and decode a stored PCR run without instantiating a repository."""
    if projectHeader(connection) < 5:
        raise KeyError(operationId)
    row = connection.execute("SELECT * FROM pcr_runs WHERE operation_id = ?", (operationId,)).fetchone()
    if row is None:
        raise KeyError(operationId)
    try:
        payload = row["payload"]
        if payloadChecksum(payload) != row["payload_sha256"]:
            raise ValueError("Stored PCR payload checksum differs.")
        template = loadRevision(
            connection, root, row["template_revision_id"],
            snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
        forward = loadPrimerRevision(connection, row["forward_primer_revision_id"])
        reverse = loadPrimerRevision(connection, row["reverse_primer_revision_id"])
        outputs = loadOperationOutputs(
            connection, root, "pcr_outputs", operationId,
            label="PCR", snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
        run = decodePcrRun(
            payload, template, forward, reverse, outputs, checkCompleteness=checkCompleteness,
        )
        if run.operationId != operationId:
            raise ValueError("Stored PCR operation identity differs.")
        return run
    except (ValueError, TypeError, KeyError, AttributeError, OverflowError, RecursionError) as error:
        raise ProjectError(f"Invalid stored PCR run {operationId!r}: {error}") from error


def verifyPcrRuns(
    connection: sqlite3.Connection,
    root: Path,
    *,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> dict[str, tuple[str, ...]]:
    """Verify stored PCR metadata, named products and cross-operation input links."""
    version = projectHeader(connection)
    if version < 5:
        return {}
    if version >= 9:
        listStoredPrimerPairs(connection)
    orphan = connection.execute(
        "SELECT revision_id FROM pcr_primer_revisions WHERE "
        + unownedPrimerCondition(includeSavedPairs=version >= 9) + " LIMIT 1",
    ).fetchone()
    if orphan is not None:
        raise ProjectError(f"Missing owner for primer revision {orphan[0]!r}.")
    named = dict(connection.execute("SELECT record_id, revision_id FROM named_records"))
    parents: dict[str, tuple[str, ...]] = {}
    for operationId, in connection.execute("SELECT operation_id FROM pcr_runs"):
        run = loadPcrRun(
            connection, root, operationId,
            snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
        reference = run.template.outputReference
        if reference is not None:
            parents[operationId] = (reference.operationId,)
            verifyRunInput(
                connection, root, run.template,
                snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
            )
        for product in run.products:
            namedId = named.get(product.revision.recordId)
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
            if (revision.name.strip().casefold() == run.template.name.strip().casefold()
                    or renamedRevisionPayload(base) != renamedRevisionPayload(product.revision)):
                raise ProjectError(f"Invalid named PCR product {namedId!r}.")
        loadPcrView(connection, operationId)
    return parents


class ProjectPcrMixin:
    """Store PCR results in a project and reopen them without rerunning PCR."""

    def registerPcrRun(
        self, result: PcrRun, *, capture: SequenceImportResult | None = None,
        independent: bool = False, ancestors: tuple[object, ...] = (),
        view: GelViewSettings | None = None, certification: CertifiedPcrRun | None = None,
        ancestorCertifications: tuple[CertifiedPcrRun, ...] = (),
        ancestorViews: tuple[tuple[str, GelViewSettings], ...] = (), timeout: float = 30.0,
        annotationEvidence: AnnotationEvidence | None = None,
        ancestorAnnotations: tuple[AnnotationEvidence, ...] = (),
    ) -> PcrRun:
        """Save the PCR result, inputs, and any staged ancestry in one transaction."""
        if certification is not None and (
            type(certification) is not CertifiedPcrRun or certification.result is not result
        ):
            raise ProjectError("PCR certification belongs to another result.")
        annotations = (*ancestorAnnotations, annotationEvidence) if annotationEvidence else ancestorAnnotations
        analyses = self._prepareAnalysisRuns(
            ancestors, capture, independent, trailing=result, annotations=annotations,
        )
        if annotationEvidence is not None:
            self._validateAnnotationEvidence(annotationEvidence, result.template)
        with self._write(timeout=timeout) as connection:
            newCapture = self._storeAnalysisRuns(
                connection, analyses[:-1], capture, independent, certifications=ancestorCertifications,
                views=ancestorViews,
                annotations=ancestorAnnotations,
            )
            if annotationEvidence is not None:
                self._storeAnnotationEvidence(
                    connection, annotationEvidence, f"pcr-edit-{canonicalKey(result.operationId)}",
                )
            retained = self._storePcrRun(connection, result, certify=certification is None)
            if view is not None:
                self._storePcrView(connection, retained.operationId, view)
            if newCapture is not None:
                self._preserveArtifact(
                    newCapture.source, newCapture.captureBytes,
                    f"pcr-{canonicalKey(result.operationId)}",
                    promotedPaths=connection.newManagedArtifacts,
                )
            return retained

    def _storePcrRun(self, connection: sqlite3.Connection, run: PcrRun, *, certify: bool) -> PcrRun:
        try:
            if not isIdentity(run.operationId):
                raise ValueError("A PCR run requires a valid operation ID.")
            payload = encodePcrRun(run)
        except (ValueError, TypeError, KeyError, AttributeError) as error:
            raise ProjectError(f"Invalid PCR run: {error}") from error
        operationId = run.operationId
        kind = operationKind(connection, operationId)
        if kind in ("restriction", "assembly"):
            raise ProjectError(f"Conflicting operation ID {operationId!r}.")
        if kind == "pcr":
            existing = connection.execute(
                "SELECT payload FROM pcr_runs WHERE operation_id = ?", (operationId,),
            ).fetchone()[0]
            if existing != payload:
                raise ProjectError(f"Conflicting PCR operation ID {operationId!r}.")
            return self._loadPcrRun(connection, operationId)
        self._storeRevision(connection, run.template)
        self._verifyRunInput(connection, run.template)
        for primer in (run.forwardPrimer, run.reversePrimer):
            storePrimerRevision(connection, primer)
        if run.engineVersion not in ("1", "2", "3", "4", "5"):
            requireCdsProjectionReader(connection)
        connection.execute(
            "INSERT INTO pcr_runs VALUES (?, ?, ?, ?, ?, ?)",
            (operationId, run.template.revisionId, run.forwardPrimer.revisionId,
             run.reversePrimer.revisionId, payload, payloadChecksum(payload)),
        )
        closesGap = self._hasAncestryGap(connection, operationId)
        for ordinal, product in enumerate(run.products, start=1):
            revision = product.revision
            self._storeOutputCandidate(connection, revision)
            connection.execute(
                "INSERT INTO pcr_outputs VALUES (?, ?, ?, ?)",
                (operationId, product.outputKey, revision.revisionId, ordinal),
            )
            connection.execute("DELETE FROM restriction_origins WHERE record_id = ?", (revision.recordId,))
        retained = self._loadPcrRun(connection, operationId, checkCompleteness=certify)
        if closesGap:
            self._closeAncestryGap(connection, operationId)
        return retained

    def _loadPcrRun(
        self, connection: sqlite3.Connection, operationId: str, *, checkCompleteness: bool = False,
    ) -> PcrRun:
        return loadPcrRun(
            connection, self.path, operationId,
            checkCompleteness=checkCompleteness,
            snapgeneSources=self._snapgeneSources,
            snapgeneLock=self._snapgeneSourcesLock,
        )

    def listPcrRuns(self, revisionId: str | None = None) -> tuple[PcrRun, ...]:
        """List retained results and their recorded statuses, newest registration first."""
        with self._read() as connection:
            return tuple(
                self._loadPcrRun(connection, operationId)
                for operationId in self._listPcrRunIds(connection, revisionId)
            )

    def listPcrRunIds(self, revisionId: str | None = None) -> tuple[str, ...]:
        """List stored run IDs for history without loading their results."""
        with self._read() as connection:
            return self._listPcrRunIds(connection, revisionId)

    @staticmethod
    def _listPcrRunIds(connection: sqlite3.Connection, revisionId: str | None) -> tuple[str, ...]:
        if projectHeader(connection) < 5:
            return ()
        where = "WHERE template_revision_id = ?" if revisionId is not None else ""
        return tuple(row[0] for row in connection.execute(
            f"SELECT operation_id FROM pcr_runs {where} ORDER BY rowid DESC",
            (revisionId,) if revisionId is not None else (),
        ))

    def getPcrRun(self, operationId: str) -> PcrRun:
        """Reopen recorded values without invoking the search engine."""
        with self._read() as connection:
            return self._loadPcrRun(connection, operationId)

    def getPcrOutput(self, operationId: str, outputKey: str) -> PcrProduct:
        """Find a completed PCR product by its output key."""
        for product in self.getPcrRun(operationId).products:
            if product.outputKey == outputKey:
                return product
        raise KeyError(OutputReference(operationId, outputKey))

    def adoptPcrOutput(self: ProjectStoreProtocol, operationId: str, outputKey: str) -> SequenceRevision:
        """Return the named revision of an adopted product, or its original candidate."""
        with self._read() as connection:
            run = self._loadPcrRun(connection, operationId)
            for product in run.products:
                if product.outputKey == outputKey:
                    candidate = product.revision
                    named = connection.execute(
                        "SELECT revision_id FROM named_records WHERE record_id = ?",
                        (candidate.recordId,),
                    ).fetchone()
                    if named is None:
                        return candidate
                    return self._loadRevision(connection, named[0])
            raise KeyError(OutputReference(operationId, outputKey))

    def savePcrOutput(
        self, operationId: str, outputKey: str, name: str, *, requestId: str,
        independent: bool = False,
    ) -> SequenceRevision:
        """Name the exact candidate or explicitly save a separately identified copy."""
        if type(independent) is not bool:
            raise TypeError("independent must be a boolean.")
        revision = self.getPcrOutput(operationId, outputKey).revision
        if independent:
            self._validateRequestId(requestId)
            revision = independentProduct(revision, requestId, kind="pcr")
        return self.saveRevision(revision, name, requestId=requestId)

    def getPcrView(self, operationId: str) -> GelViewSettings | None:
        """Read the optional saved preview settings for an exact retained run."""
        with self._read() as connection:
            if operationKind(connection, operationId) != "pcr":
                raise KeyError(operationId)
            return self._loadPcrView(connection, operationId)

    def updatePcrView(
        self, operationId: str, view: GelViewSettings, *, timeout: float = 30.0,
    ) -> None:
        """Persist marker, display bounds and contributor selection separately from the run."""
        with self._write(timeout=timeout) as connection:
            if operationKind(connection, operationId) != "pcr":
                raise KeyError(operationId)
            self._storePcrView(connection, operationId, view)

    @staticmethod
    def _loadPcrView(connection: sqlite3.Connection, operationId: str) -> GelViewSettings | None:
        return loadPcrView(connection, operationId)

    @staticmethod
    def _storePcrView(
        connection: sqlite3.Connection, operationId: str, view: GelViewSettings,
        *, updateExisting: bool = True,
    ) -> None:
        storePcrView(connection, operationId, view, updateExisting=updateExisting)
