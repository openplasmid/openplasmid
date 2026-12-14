"""Portable SQLite projects with immutable revisions and managed source bytes."""

from collections.abc import Iterable, Iterator, Mapping
from contextlib import closing, contextmanager
from dataclasses import dataclass, replace
from enum import Enum
import errno
import os
from pathlib import Path
import sqlite3
import sys
from tempfile import NamedTemporaryFile, TemporaryDirectory
import threading
from typing import TYPE_CHECKING

from openplasmid.domain.cds_annotations import CDS_ENDS, CDS_EXCEPTION_MAP, CDS_REVIEW
from openplasmid.domain.features import SnapgeneFeatureEvidence, canonicalFeature
from openplasmid.domain.provenance import OutputReference, SourceArtifact
from openplasmid.domain.sequence import MoleculeType, SequenceRevision
from openplasmid.domain.trace_evidence import TraceAttachment
from openplasmid.io.atomic_io import MAX_FILE_BYTES, publishFileNoReplace
from openplasmid.io.file_sync import syncDirectory, syncFile, syncFilePath
from openplasmid.io.formats import SequenceImportResult
from openplasmid.operations.conversion import GeneticCodePreference
from openplasmid.storage.sqlite_uri import checkSqliteSidecars, sqliteFileUri
from openplasmid.storage.project_assembly import ProjectAssemblyMixin
from openplasmid.storage.project_backup import (
    backupProject,
    loadGeneratingOutput,
    verifyProject,
    verifyStoredRuns,
)
from openplasmid.storage.project_core import (
    APPLICATION_ID,
    DATABASE_FILENAME,
    PROJECT_TABLE_VERSION,
    READABLE_SCHEMA_VERSIONS,
    SCHEMA_VERSION,
    ProjectConnection,
    ProjectError,
    RecordPreferenceConflict,
    ReopenableRevision,
    captureKey,
    captureRequestKey,
    checkedEncoding,
    decodeStoredRevision,
    findContainingProject,
    firstRecordRevision,
    hasPortableSource,
    insideProject,
    isIdentity,
    loadAnnotationStep,
    loadArtifact,
    loadIntake,
    loadRevision,
    matchKey,
    matchRevisionCapture,
    normalizePreferredName,
    pathValue,
    payloadChecksum,
    projectHeader,
    readArtifact,
    readArtifactFile,
    requireAssemblyReader,
    requireCatalogueDigestReader,
    requireCdsProjectionReader,
    requireSequencingReader,
    reviewSnapgene,
    validateArtifact,
    validateCapture,
    validateRequestId,
    verifyArtifactBytes,
)
from openplasmid.storage.project_digestions import ProjectDigestionMixin
from openplasmid.storage.project_edits import AnnotationEvidence, ProjectEditMixin
from openplasmid.storage.project_exports import ProjectExportMixin
from openplasmid.storage.project_gibson import (
    getGibsonDesign,
    getGibsonRecord,
    getGibsonRecordGraph,
    listGibsonDesigns,
    saveGibsonDesign,
    saveGibsonRecord,
)
from openplasmid.storage.project_golden_gate import (
    UNSET_EXPECTED_RECORD,
    getGoldenGateDesign,
    getGoldenGateRecord,
    getGoldenGateRecordGraph,
    listGoldenGateDesigns,
    saveGoldenGateRecord,
    writeGoldenGateConstructOnConnection,
)
from openplasmid.storage.project_parents import (
    getDeclaredParentGraph,
    getDeclaredParents,
    resolveDeclaredParent,
    saveDeclaredParents,
)
from openplasmid.storage.project_pcr import CertifiedPcrRun, ProjectPcrMixin
from openplasmid.storage.project_preferences import (
    checkGeneticCodePreference,
    checkIntakeGeneticCodePreferences,
    encodeIntakePreferences,
    getGeneticCodePreference,
    getPreferredName,
    getRecordPreferences,
    getRecordPreferencesBatch,
    setGeneticCodePreference,
    setGeneticCodePreferences,
    setPreferredName,
    setRecordPreferenceChanges,
    storeGeneticCodePreference,
    storeIntakeGeneticCodePreferences,
    storePreferredName,
)
from openplasmid.storage.project_primer_pairs import (
    deleteProjectPrimerPair,
    listProjectPrimerPairs,
    saveProjectPrimerPair,
    saveProjectPrimerPairs,
)
from openplasmid.storage.project_runs import ProjectRunMixin
from openplasmid.storage.project_schema import createProjectSchemaScript, upgradeProjectSchema
from openplasmid.storage.project_sequencing import ProjectSequencingMixin, traceAttachmentClaims
from openplasmid.storage.revision_codec import (
    encodeCanonicalJson,
    encodeRevision,
    renamedRevisionPayload,
    sameRevisionSnapshot,
)

if TYPE_CHECKING:
    from openplasmid.domain.gibson_record import GibsonDesignSnapshot, GibsonRecord
    from openplasmid.domain.golden_gate_record import (
        GoldenGateDesignSnapshot,
        GoldenGateRecord,
        GoldenGateRecordParent,
    )
    from openplasmid.domain.primers import SavedPrimerPair
    from openplasmid.domain.provenance import DeclaredParent
    from openplasmid.io.digestion import SavedDigestion
    from openplasmid.operations.gel import GelViewSettings
    from openplasmid.operations.pcr import PcrRun


__all__ = (
    "APPLICATION_ID",
    "DATABASE_FILENAME",
    "PROJECT_TABLE_VERSION",
    "ProjectError",
    "ProjectRepository",
    "RecordPreferenceConflict",
    "ReopenableRevision",
    "SCHEMA_VERSION",
    "requireAssemblyReader",
    "requireCatalogueDigestReader",
    "requireCdsProjectionReader",
)


_READABLE_SCHEMA_VERSIONS = READABLE_SCHEMA_VERSIONS
_IN_CLAUSE_CHUNK = 250
_MAX_PROJECT_DB_BYTES = 512 * 1024 * 1024


class _SavePreference(Enum):
    KEEP = "keep"


@dataclass(frozen=True, slots=True)
class _ValidatedSaveInputs:
    name: str
    nameKey: str
    base: SequenceRevision
    updatesPreferredName: bool
    normalizedPreference: str | None
    digestion: "SavedDigestion | None"
    analyses: tuple["PcrRun | SavedDigestion", ...]
    preferenceCapture: SequenceImportResult | None
    intakePreferences: dict[int, GeneticCodePreference]
    revisionKey: str | int
    currentCaptureKey: str | None
    ordinal: int | None


def _connectDatabase(root: Path, mode: str, *, timeout: float = 30.0) -> ProjectConnection:
    databasePath = root / DATABASE_FILENAME
    try:
        checkSqliteSidecars(databasePath)
    except ValueError as error:
        raise ProjectError(str(error)) from error
    uri = sqliteFileUri(databasePath, mode)
    connection = sqlite3.connect(uri, uri=True, timeout=timeout, factory=ProjectConnection)
    try:
        connection.row_factory = sqlite3.Row
        connection.execute("PRAGMA trusted_schema = OFF")
        if hasattr(connection, "setlimit"):
            connection.setlimit(sqlite3.SQLITE_LIMIT_LENGTH, MAX_FILE_BYTES)
    except BaseException:
        connection.close()
        raise
    return connection


@contextmanager
def _openProjectRead(root: Path) -> Iterator[sqlite3.Connection]:
    with closing(_connectDatabase(root, "ro")) as connection:
        connection.execute("PRAGMA query_only = ON")
        pageCount = int(connection.execute("PRAGMA page_count").fetchone()[0])
        pageSize = int(connection.execute("PRAGMA page_size").fetchone()[0])
        if pageCount * pageSize > _MAX_PROJECT_DB_BYTES:
            raise ProjectError("OpenPlasmid project database exceeds the maximum supported size.")
        connection.execute("BEGIN")
        projectHeader(connection, readableVersions=_READABLE_SCHEMA_VERSIONS)
        yield connection


def _verifyProjectOpen(root: Path) -> None:
    with _openProjectRead(root) as connection:
        verifyProject(connection, root)


def _recoverProjectJournal(root: Path, databasePath: Path) -> None:
    """Permit SQLite to roll back an interrupted write after checking the disk header."""
    with databasePath.open("rb") as handle:
        header = handle.read(100)
    if (
        len(header) != 100
        or header[:16] != b"SQLite format 3\x00"
        or int.from_bytes(header[68:72], "big") != APPLICATION_ID
    ):
        raise ProjectError("Invalid OpenPlasmid project signature.")
    version = int.from_bytes(header[60:64], "big")
    if version not in _READABLE_SCHEMA_VERSIONS:
        raise ProjectError(f"Unsupported OpenPlasmid project schema version {version}.")
    with closing(_connectDatabase(root, "rw")) as connection:
        projectHeader(connection, readableVersions=_READABLE_SCHEMA_VERSIONS)


class ProjectRepository(
    ProjectExportMixin, ProjectRunMixin, ProjectDigestionMixin, ProjectPcrMixin,
    ProjectAssemblyMixin, ProjectEditMixin, ProjectSequencingMixin,
):
    """Read and commit sequence snapshots, source bytes and recorded analyses."""

    def __init__(self, path: Path) -> None:
        self.path = path
        self._snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] = {}
        self._snapgeneSourcesLock = threading.Lock()

    @classmethod
    def create(cls, path: str | Path) -> "ProjectRepository":
        """Create a project in a new or empty directory without replacing any file."""
        root = Path(path).resolve()
        containing = findContainingProject(root)
        if containing is not None:
            raise ProjectError(f"Choose a folder outside existing OpenPlasmid project {containing}.")
        existedBefore = root.exists()
        root.mkdir(exist_ok=True)
        if any(root.iterdir()):
            raise FileExistsError(f"Project directory is not empty: {root}")
        with NamedTemporaryFile(dir=root, prefix=".new-project-", delete=False) as handle:
            stagedPath = Path(handle.name)
        try:
            with closing(sqlite3.connect(stagedPath)) as connection:
                connection.executescript(createProjectSchemaScript())
            syncFilePath(stagedPath)
            publishFileNoReplace(stagedPath, root / DATABASE_FILENAME, link=os.link)
            syncDirectory(root)
            if not existedBefore:
                try:
                    syncDirectory(root.parent)
                except OSError as error:
                    if error.errno not in (errno.EACCES, errno.EPERM, errno.EROFS):
                        raise
        finally:
            try:
                stagedPath.unlink(missing_ok=True)
            except OSError:
                pass
        return cls.open(root)

    @classmethod
    def open(cls, path: str | Path) -> "ProjectRepository":
        """Open and validate a complete project without touching external originals."""
        repository = cls(Path(path).resolve())
        databasePath = repository.path / DATABASE_FILENAME
        try:
            isMissingOrLink = databasePath.is_symlink() or not databasePath.is_file()
        except OSError as error:
            raise ProjectError(f"Cannot access {DATABASE_FILENAME} at {repository.path}: {error}") from error
        if isMissingOrLink:
            raise ProjectError(f"No regular {DATABASE_FILENAME} at {repository.path}.")
        try:
            if databasePath.stat().st_size > _MAX_PROJECT_DB_BYTES:
                raise ProjectError("OpenPlasmid project database exceeds the maximum supported size.")
        except OSError as error:
            raise ProjectError(f"Cannot access {DATABASE_FILENAME} at {repository.path}: {error}") from error
        try:
            _verifyProjectOpen(repository.path)
        except sqlite3.DatabaseError as error:
            if getattr(error, "sqlite_errorcode", None) != sqlite3.SQLITE_READONLY_ROLLBACK:
                raise ProjectError(f"Invalid OpenPlasmid project database: {error}") from error
            try:
                _recoverProjectJournal(repository.path, databasePath)
                _verifyProjectOpen(repository.path)
            except (sqlite3.DatabaseError, OSError) as recoveredError:
                raise ProjectError(f"Invalid OpenPlasmid project database: {recoveredError}") from recoveredError
        return repository

    def _connect(self, mode: str, *, timeout: float = 30.0) -> ProjectConnection:
        return _connectDatabase(self.path, mode, timeout=timeout)

    @contextmanager
    def _read(self) -> Iterator[sqlite3.Connection]:
        with _openProjectRead(self.path) as connection:
            yield connection

    @contextmanager
    def _write(self, *, timeout: float = 30.0) -> Iterator[ProjectConnection]:
        with closing(self._connect("rw", timeout=timeout)) as connection:
            connection.execute("PRAGMA foreign_keys=ON")
            connection.execute("PRAGMA synchronous=FULL")
            connection.execute("PRAGMA fullfsync=ON")
            connection.execute("BEGIN IMMEDIATE")
            version = projectHeader(connection, readableVersions=_READABLE_SCHEMA_VERSIONS)
            upgradeProjectSchema(connection, version, errorType=ProjectError)
            connection.newManagedArtifacts = []
            try:
                yield connection
                self._commit(connection)
            except BaseException as error:
                # Only unlink while holding the writer lock. A failed commit can
                # have ended the transaction, in which case its outcome may be unclear.
                if connection.in_transaction:
                    for path in connection.newManagedArtifacts:
                        try:
                            path.unlink()
                            syncDirectory(path.parent)
                        except OSError as cleanupError:
                            error.add_note(f"Could not roll back artifact {path.name}: {cleanupError}")
                raise

    def _commit(self, connection: sqlite3.Connection) -> None:
        connection.commit()

    def _verifyStoredRuns(self, connection: sqlite3.Connection) -> None:
        verifyStoredRuns(
            connection, self.path,
            snapgeneSources=self._snapgeneSources, snapgeneLock=self._snapgeneSourcesLock,
        )

    def _loadGeneratingOutput(
        self, connection: sqlite3.Connection, reference: OutputReference,
    ) -> tuple[SequenceRevision, SequenceRevision | None, bool]:
        return loadGeneratingOutput(
            connection, self.path, reference,
            snapgeneSources=self._snapgeneSources, snapgeneLock=self._snapgeneSourcesLock,
        )

    @staticmethod
    def _validateRequestId(requestId: str) -> None:
        validateRequestId(requestId)

    def _checkRequest(
        self, connection: sqlite3.Connection, requestId: str, kind: str, payload: str,
    ) -> str | None:
        row = connection.execute(
            "SELECT kind, payload, result_id FROM requests WHERE request_id = ?", (requestId,),
        ).fetchone()
        if row is None:
            return None
        if (row["kind"], row["payload"]) != (kind, payload):
            raise ProjectError(f"Request ID {requestId!r} already has a different payload.")
        return row["result_id"]

    def _recordRequest(
        self, connection: sqlite3.Connection, requestId: str, kind: str, payload: str, resultId: str,
    ) -> None:
        connection.execute(
            "INSERT INTO requests (request_id, kind, payload, result_id) VALUES (?, ?, ?, ?)",
            (requestId, kind, payload, resultId),
        )

    def _dataDirectory(self, parent: Path, name: str) -> tuple[Path, bool]:
        target = parent / name
        try:
            target.mkdir()
            created = True
        except FileExistsError:
            created = False
        if target.is_symlink() or not target.is_dir():
            raise ProjectError(f"Project data path is not a regular directory: {target}")
        syncDirectory(parent)
        return target, created

    def _promoteArtifact(
        self, stagedPath: Path, artifactPath: Path, *, promotedPaths: list[Path] | None,
    ) -> None:
        publishFileNoReplace(stagedPath, artifactPath, link=os.link)
        if promotedPaths is not None:
            promotedPaths.append(artifactPath)
        syncDirectory(artifactPath.parent)

    def _storeArtifact(
        self, connection: ProjectConnection, artifact: SourceArtifact, raw: bytes,
        formatName: str, kind: str, requestId: str,
    ) -> None:
        validateArtifact(artifact)
        verifyArtifactBytes(artifact, raw)
        self._recordArtifact(connection, artifact, formatName, kind)
        self._preserveArtifact(
            artifact, raw, requestId, promotedPaths=connection.newManagedArtifacts,
        )

    def _recordArtifact(
        self, connection: sqlite3.Connection, artifact: SourceArtifact, formatName: str, kind: str,
    ) -> None:
        if formatName == "abif":
            requireSequencingReader(connection)
        row = connection.execute(
            "SELECT filename, sha256, byte_count, format, kind FROM artifacts WHERE artifact_id = ?",
            (artifact.artifactId,),
        ).fetchone()
        data = (artifact.filename, artifact.sha256, artifact.byteCount, formatName, kind)
        if row is None:
            connection.execute(
                "INSERT INTO artifacts VALUES (?, ?, ?, ?, ?, ?)", (artifact.artifactId, *data),
            )
        elif tuple(row) != data:
            raise ProjectError(f"Conflicting artifact ID {artifact.artifactId!r}.")

    def _preserveAnnotationCapture(
        self, connection: ProjectConnection, capture: SequenceImportResult, requestId: str,
    ) -> None:
        self._preserveArtifact(
            capture.source, capture.captureBytes, requestId,
            promotedPaths=connection.newManagedArtifacts,
        )

    def _preserveArtifact(
        self, artifact: SourceArtifact, raw: bytes, requestId: str,
        *, promotedPaths: list[Path] | None = None,
    ) -> None:
        artifactDirectory, _ = self._dataDirectory(self.path, "artifacts")
        artifactPath = artifactDirectory / artifact.sha256
        if artifactPath.exists() or artifactPath.is_symlink():
            readArtifact(self.path, artifact)
            syncFilePath(artifactPath)
            syncDirectory(artifactDirectory)
            self._clearStagedArtifact(artifact, requestId)
        else:
            self._stageArtifact(artifact, raw, requestId, artifactPath, promotedPaths=promotedPaths)

    def _stageArtifact(
        self, artifact: SourceArtifact, raw: bytes, requestId: str, artifactPath: Path,
        *, promotedPaths: list[Path] | None,
    ) -> None:
        self._validateRequestId(requestId)
        staging, _ = self._dataDirectory(self.path, "staging")
        requestDirectory, created = self._dataDirectory(staging, requestId)
        stagedPath = requestDirectory / f"{artifact.sha256}.verified"
        if stagedPath.exists() or stagedPath.is_symlink():
            readArtifactFile(stagedPath, artifact)
        else:
            tempPath: Path | None = None
            try:
                with NamedTemporaryFile(
                    dir=requestDirectory, prefix="writing-", delete=False,
                ) as handle:
                    tempPath = Path(handle.name)
                    handle.write(raw)
                    syncFile(handle)
                readArtifactFile(tempPath, artifact)
                publishFileNoReplace(tempPath, stagedPath, link=os.link)
            finally:
                if tempPath is not None:
                    try:
                        tempPath.unlink(missing_ok=True)
                    except OSError:
                        pass
            syncDirectory(requestDirectory)
        self._promoteArtifact(stagedPath, artifactPath, promotedPaths=promotedPaths)
        self._removeStagedPath(stagedPath, removeParent=created)

    @staticmethod
    def _removeStagedPath(stagedPath: Path, *, removeParent: bool) -> None:
        stagedPath.unlink()
        requestDirectory = stagedPath.parent
        if removeParent and not any(requestDirectory.iterdir()):
            requestDirectory.rmdir()
            syncDirectory(requestDirectory.parent)
        else:
            syncDirectory(requestDirectory)

    def _clearStagedArtifact(self, artifact: SourceArtifact, requestId: str) -> None:
        """Remove verified staging files left by an interrupted promotion."""
        self._validateRequestId(requestId)
        root = self.path / "staging"
        request = root / requestId
        stagedPath = request / f"{artifact.sha256}.verified"
        if root.is_symlink() or request.is_symlink() or not stagedPath.is_file():
            return
        try:
            readArtifactFile(stagedPath, artifact)
        except ProjectError:
            return
        self._removeStagedPath(stagedPath, removeParent=False)

    def _storeRevision(
        self, connection: sqlite3.Connection, revision: SequenceRevision, *,
        isIntake: bool = False, isNamed: bool = False, isOperationOutput: bool = False,
        isPortableEvidence: bool = False, annotationParent: SequenceRevision | None = None,
    ) -> None:
        payload = checkedEncoding(revision)
        data = (
            revision.recordId, revision.sourceArtifactId, revision.sourceOrdinal,
            revision.contentDigest, payload,
        )
        row = connection.execute(
            "SELECT record_id, source_artifact_id, source_ordinal, content_digest, payload "
            "FROM revisions WHERE revision_id = ?", (revision.revisionId,),
        ).fetchone()
        if row is not None:
            if tuple(row) != data:
                raise ProjectError(f"Conflicting revision ID {revision.revisionId!r}.")
            return
        if revision.outputReference is not None and not (isOperationOutput or isNamed or isPortableEvidence):
            raise ProjectError(
                "Register the generating restriction run or PCR run (or assembly run) before using its output."
            )

        exists = connection.execute(
            "SELECT 1 FROM records WHERE record_id = ?", (revision.recordId,),
        ).fetchone() is not None
        sameAnnotationRecord = (
            annotationParent is not None and annotationParent.recordId == revision.recordId
        )
        if not isPortableEvidence and exists != (isNamed or sameAnnotationRecord):
            raise ProjectError(f"Conflicting record ID {revision.recordId!r}.")
        # A record first introduced by an annotation edge cannot gain an unlinked root.
        if exists and annotationParent is None and connection.execute(
            "SELECT 1 FROM revisions r JOIN annotation_steps a ON a.child_revision_id = r.revision_id "
            "JOIN revisions p ON p.revision_id = a.parent_revision_id "
            "WHERE r.record_id = ? AND p.record_id <> r.record_id LIMIT 1", (revision.recordId,),
        ).fetchone() is not None:
            raise ProjectError(f"Conflicting record ID {revision.recordId!r}.")
        if revision.sourceArtifactId is not None:
            if (not (isIntake or isPortableEvidence or annotationParent is not None)
                    and (not isNamed or not self._hasSourceRecord(connection, revision))):
                raise ProjectError("Revision must link to its exact registered intake.")
        elif any(value is not None for value in (
            revision.sourceOrdinal, revision.sourceFormat, revision.sourcePath,
        )):
            raise ProjectError("Revision has source metadata without an artifact.")

        if not exists:
            connection.execute("INSERT INTO records (record_id) VALUES (?)", (revision.recordId,))
        connection.execute("INSERT INTO revisions VALUES (?, ?, ?, ?, ?, ?)", (revision.revisionId, *data))
        self._storeFeatures(connection, revision, annotationParent)

    @staticmethod
    def _hasSourceRecord(connection: sqlite3.Connection, revision: SequenceRevision) -> bool:
        return connection.execute(
            "SELECT 1 FROM revisions r WHERE r.source_artifact_id = ? AND r.source_ordinal = ? "
            "AND r.record_id = ? AND (EXISTS (SELECT 1 FROM intake_revisions i "
            "WHERE i.revision_id = r.revision_id) OR EXISTS (SELECT 1 FROM portable_sources p "
            "WHERE p.artifact_id = r.source_artifact_id))",
            (revision.sourceArtifactId, revision.sourceOrdinal, revision.recordId),
        ).fetchone() is not None

    @staticmethod
    def _firstRecordRevision(connection: sqlite3.Connection, recordId: str) -> SequenceRevision | None:
        return firstRecordRevision(connection, recordId)

    def _storeFeatures(
        self, connection: sqlite3.Connection, revision: SequenceRevision,
        annotationParent: SequenceRevision | None,
    ) -> None:
        record = revision.toSeqRecord()
        if any(f.type == "CDS" and {CDS_ENDS, CDS_REVIEW, CDS_EXCEPTION_MAP}.intersection(f.qualifiers)
               for f in record.features):
            requireCdsProjectionReader(connection)
        inheritedIds = {item.featureId for item in annotationParent.features} if annotationParent else set()
        featureIds = set()
        for ordinal, (projection, feature) in enumerate(
            zip(revision.features, record.features, strict=True), start=1,
        ):
            if not isIdentity(projection.featureId) or projection.featureId in featureIds:
                raise ProjectError(f"Invalid or repeated feature ID {projection.featureId!r}.")
            featureIds.add(projection.featureId)
            featureData = (
                revision.recordId,
                encodeCanonicalJson(canonicalFeature(feature, len(revision), native=True)),
            )
            row = connection.execute(
                "SELECT record_id, payload FROM features WHERE feature_id = ?", (projection.featureId,),
            ).fetchone()
            annotationPayload = None
            if row is None:
                connection.execute(
                    "INSERT INTO features VALUES (?, ?, ?)", (projection.featureId, *featureData),
                )
            elif tuple(row) != featureData:
                if projection.featureId not in inheritedIds:
                    raise ProjectError(f"Conflicting feature ID {projection.featureId!r}.")
                annotationPayload = featureData[1]
            elif projection.featureId not in inheritedIds and annotationParent is not None:
                raise ProjectError(f"Conflicting feature ID {projection.featureId!r}.")
            connection.execute(
                "INSERT INTO revision_features VALUES (?, ?, ?, ?)",
                (revision.revisionId, ordinal, projection.featureId, annotationPayload),
            )

    def _registerCapture(
        self, connection: sqlite3.Connection, capture: SequenceImportResult,
        *, independent: bool, preserveCaptureIdentity: bool = False,
    ) -> tuple[SequenceImportResult, bool]:
        key = captureKey(capture)
        artifactId = capture.source.artifactId
        existing = self._checkCaptureIdentities(connection, capture, key)
        wasPortable = hasPortableSource(connection, artifactId)
        if existing and (
            preserveCaptureIdentity or (capture.sourceOrigin is None and not independent)
        ):
            return self._loadIntake(connection, artifactId), False
        if (existing or wasPortable) and independent and not preserveCaptureIdentity:
            capture = capture.independentCopy()
            artifactId = capture.source.artifactId
            key = captureKey(capture)
            wasPortable = False
            self._checkCaptureIdentities(connection, capture, key)

        currentMatchKey = matchKey(capture)
        if not independent and capture.sourceOrigin is not None:
            known = self._findMatchingIntake(connection, currentMatchKey)
            if known is not None:
                if not wasPortable:
                    return known, False
                # This occurrence already has immutable references in portable run history.
                independent = True

        self._recordArtifact(connection, capture.source, capture.formatName, "original")
        connection.execute(
            "INSERT INTO intakes VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            (artifactId, pathValue(capture.sourceOrigin), pathValue(capture.sourcePath),
             capture.interpretation, encodeCanonicalJson(capture.warnings), capture.biopythonVersion,
             currentMatchKey, key, independent),
        )
        for revision in capture.records:
            self._storeRevision(connection, revision, isIntake=True, isPortableEvidence=wasPortable)
            connection.execute(
                "INSERT INTO intake_revisions VALUES (?, ?, ?)",
                (artifactId, revision.sourceOrdinal, revision.revisionId),
            )
        if wasPortable:
            connection.execute("DELETE FROM portable_intake_revisions WHERE artifact_id = ?", (artifactId,))
            connection.execute("DELETE FROM portable_sources WHERE artifact_id = ?", (artifactId,))
        if any(revision.hasLegacySnapgeneFeatures for revision in capture.records):
            capture = replace(capture, records=tuple(
                self._reviewSnapgene(connection, revision, capture.captureBytes) for revision in capture.records
            ))
        return capture, True

    def _findMatchingIntake(
        self, connection: sqlite3.Connection, targetMatchKey: str,
    ) -> SequenceImportResult | None:
        known = connection.execute(
            "SELECT artifact_id FROM intakes WHERE match_key = ? AND source_origin IS NOT NULL "
            "ORDER BY is_independent, rowid LIMIT 1", (targetMatchKey,),
        ).fetchone()
        return self._loadIntake(connection, known["artifact_id"]) if known is not None else None

    def findMatchingIntake(self, capture: SequenceImportResult) -> SequenceImportResult | None:
        """Read a matching file intake without recording a request or writing artifacts."""
        validateCapture(capture)
        if capture.sourceOrigin is None:
            return None
        with self._read() as connection:
            self._checkCaptureIdentities(connection, capture, captureKey(capture))
            return self._findMatchingIntake(connection, matchKey(capture))

    def _checkCaptureIdentities(
        self, connection: sqlite3.Connection, capture: SequenceImportResult, key: str,
    ) -> bool:
        artifactId = capture.source.artifactId
        row = connection.execute(
            "SELECT capture_key FROM intakes WHERE artifact_id = ?", (artifactId,),
        ).fetchone()
        if row is not None:
            if row["capture_key"] != key:
                raise ProjectError(f"Conflicting intake artifact ID {artifactId!r}.")
            return True
        if hasPortableSource(connection, artifactId):
            claimed, exact = self._checkPortableCapture(connection, capture)
            identities = []
        else:
            claimed, exact = set(), set()
            identities = [("artifacts", "artifact_id", artifactId)]
        for revision in capture.records:
            if revision.recordId not in claimed:
                identities.append(("records", "record_id", revision.recordId))
                identities.extend(("features", "feature_id", item.featureId) for item in revision.features)
            if revision.revisionId not in exact:
                identities.append(("revisions", "revision_id", revision.revisionId))
        for table, column, identity in identities:
            if connection.execute(
                f"SELECT 1 FROM {table} WHERE {column} = ?", (identity,),
            ).fetchone() is not None:
                raise ProjectError(f"Conflicting immutable ID {identity!r} in {table}.")
        return False

    def _checkPortableCapture(
        self, connection: sqlite3.Connection, capture: SequenceImportResult,
    ) -> tuple[set[str], set[str]]:
        artifactId = capture.source.artifactId
        formatName = connection.execute(
            "SELECT format FROM artifacts WHERE artifact_id = ?", (artifactId,),
        ).fetchone()[0]
        if loadArtifact(connection, artifactId) != capture.source or formatName != capture.formatName:
            raise ProjectError(f"Conflicting portable source descriptor for artifact {artifactId!r}.")
        excludeAnnotations = (
            " AND r.revision_id NOT IN (SELECT child_revision_id FROM annotation_steps)"
            if projectHeader(connection) >= 6 else ""
        )
        rows = connection.execute(
            "SELECT r.*, p.revision_id IS NOT NULL AS is_intake "
            "FROM revisions r LEFT JOIN portable_intake_revisions p USING (revision_id) "
            "WHERE r.source_artifact_id = ?" + excludeAnnotations, (artifactId,),
        )
        claimed, exact = set(), set()
        for row in rows:
            known = decodeStoredRevision(row)
            ordinal = known.sourceOrdinal
            if not 1 <= ordinal <= len(capture.records):
                raise ProjectError(f"Capture is missing portable source ordinal {ordinal}.")
            incoming = capture.records[ordinal - 1]
            if known.revisionId == incoming.revisionId and row["payload"] == encodeRevision(incoming):
                exact.add(incoming.revisionId)
            elif (row["is_intake"] or known.revisionId == incoming.revisionId
                    or renamedRevisionPayload(known) != renamedRevisionPayload(incoming)):
                raise ProjectError(f"Capture conflicts with portable source revision {known.revisionId!r}.")
            claimed.add(incoming.recordId)
        return claimed, exact

    def acceptImport(
        self, capture: SequenceImportResult, *, requestId: str, independent: bool = False,
        intakeGeneticCodePreferences: Mapping[int, GeneticCodePreference] | None = None,
    ) -> SequenceImportResult:
        """Commit captured originals and ordered intake snapshots together."""
        self._validateRequestId(requestId)
        validateCapture(capture)
        if type(independent) is not bool:
            raise TypeError("independent must be a boolean.")
        preferences = checkIntakeGeneticCodePreferences(capture, intakeGeneticCodePreferences)
        request = {"capture": captureRequestKey(capture), "independent": independent}
        if preferences:
            request["intake_genetic_code_preferences"] = encodeIntakePreferences(preferences)
        payload = encodeCanonicalJson(request)
        with self._write() as connection:
            previousId = self._checkRequest(connection, requestId, "intake", payload)
            if previousId is not None:
                self._checkCaptureIdentities(connection, capture, captureKey(capture))
                return self._loadIntake(connection, previousId)
            accepted, isNew = self._registerCapture(connection, capture, independent=independent)
            storeIntakeGeneticCodePreferences(connection, accepted, preferences)
            self._recordRequest(connection, requestId, "intake", payload, accepted.source.artifactId)
            if isNew:
                self._preserveArtifact(
                    accepted.source, accepted.captureBytes, requestId,
                    promotedPaths=connection.newManagedArtifacts,
                )
            return accepted

    def saveRevision(
        self, revision: SequenceRevision, name: str, *, requestId: str,
        capture: SequenceImportResult | None = None, independent: bool = False,
        preferredName: str | None | _SavePreference = _SavePreference.KEEP,
        geneticCodePreference: GeneticCodePreference | None = None,
        intakeGeneticCodePreferences: Mapping[int, GeneticCodePreference] | None = None,
        digestion: "SavedDigestion | None" = None,
        analysisRuns: "tuple[PcrRun | SavedDigestion, ...]" = (),
        analysisCapture: SequenceImportResult | None = None, analysisIndependent: bool = False,
        analysisCertifications: tuple[CertifiedPcrRun, ...] = (),
        analysisViews: "tuple[tuple[str, GelViewSettings], ...]" = (),
        annotationEvidence: AnnotationEvidence | None = None,
        analysisAnnotations: tuple[AnnotationEvidence, ...] = (),
        traceAttachments: tuple[TraceAttachment, ...] = (),
    ) -> SequenceRevision:
        """Commit a named revision, its supplied evidence and optional display preference.

        An independent capture keeps its own intake identities. Omitting the preference
        preserves it, while passing None or blank text clears it. A digestion supplied
        with one of its exact output candidates retains its evidence in the same write.
        Supply additional staged analyses in dependency order, with an exact source
        capture when their intake still needs to be made durable. Staged PCR views
        initialize preview settings alongside their runs on the first save.
        Reusing a matching request returns its committed revision after checking evidence.
        Annotation evidence stores the applied snapshots and their immutable parent links.
        Supplied genetic code preferences are committed with the named record and
        its accepted source capture. Intake settings bind to one-based source ordinals.
        Supplied trace attachments are committed on the final named revision.
        """
        validated = self._validateSaveInputs(
            revision, name, requestId=requestId, capture=capture, independent=independent,
            preferredName=preferredName, geneticCodePreference=geneticCodePreference,
            intakeGeneticCodePreferences=intakeGeneticCodePreferences, digestion=digestion,
            analysisRuns=analysisRuns, analysisCapture=analysisCapture,
            analysisIndependent=analysisIndependent, analysisViews=analysisViews,
            annotationEvidence=annotationEvidence, analysisAnnotations=analysisAnnotations,
        )
        traceClaims = traceAttachmentClaims(traceAttachments)
        payload = self._buildSaveRequestPayload(
            validated, independent=independent, geneticCodePreference=geneticCodePreference,
            annotationEvidence=annotationEvidence, traceClaims=traceClaims,
        )
        with self._write() as connection:
            previousId = self._checkRequest(connection, requestId, "save", payload)
            if previousId is not None:
                named = self._replaySavedRevision(
                    connection, previousId, requestId, validated, capture=capture,
                    analysisCapture=analysisCapture, analysisIndependent=analysisIndependent,
                    analysisCertifications=analysisCertifications, analysisViews=analysisViews,
                    annotationEvidence=annotationEvidence, analysisAnnotations=analysisAnnotations,
                )
                self._storeTraceAttachments(connection, named, traceAttachments, requestId, replay=True)
                return named
            return self._commitNamedRevision(
                connection, revision, requestId, payload, validated, capture=capture,
                independent=independent, geneticCodePreference=geneticCodePreference,
                analysisCapture=analysisCapture, analysisIndependent=analysisIndependent,
                analysisCertifications=analysisCertifications, analysisViews=analysisViews,
                annotationEvidence=annotationEvidence, analysisAnnotations=analysisAnnotations,
                traceAttachments=traceAttachments,
            )

    def _validateSaveInputs(
        self, revision: SequenceRevision, name: str, *, requestId: str,
        capture: SequenceImportResult | None, independent: bool,
        preferredName: str | None | _SavePreference,
        geneticCodePreference: GeneticCodePreference | None,
        intakeGeneticCodePreferences: Mapping[int, GeneticCodePreference] | None,
        digestion: "SavedDigestion | None",
        analysisRuns: "tuple[PcrRun | SavedDigestion, ...]",
        analysisCapture: SequenceImportResult | None, analysisIndependent: bool,
        analysisViews: "tuple[tuple[str, GelViewSettings], ...]",
        annotationEvidence: AnnotationEvidence | None,
        analysisAnnotations: tuple[AnnotationEvidence, ...],
    ) -> _ValidatedSaveInputs:
        self._validateRequestId(requestId)
        if type(name) is not str or not name.strip() or "\x00" in name:
            raise ProjectError("A saved revision requires a nonblank name.")
        if type(independent) is not bool:
            raise TypeError("independent must be a boolean.")
        if independent and capture is None:
            raise ProjectError("An independent save requires its source capture.")
        updatesPreferredName = preferredName is not _SavePreference.KEEP
        normalizedPreference = normalizePreferredName(preferredName) if updatesPreferredName else None
        if geneticCodePreference is not None:
            checkGeneticCodePreference(geneticCodePreference)
        cleanName = name.strip()
        nameKey = cleanName.casefold()
        encoded = checkedEncoding(revision)
        base = revision
        if annotationEvidence is not None:
            self._validateAnnotationEvidence(annotationEvidence, revision)
            if capture is not None or independent:
                raise ProjectError("Pass an edited intake through its annotation evidence.")
            base = annotationEvidence.history[0]
            if base.recordId != revision.recordId and base.name.strip().casefold() == nameKey:
                raise ProjectError("A descendant name must differ from its parent's name.")
        if digestion is not None:
            digestion = self._checkedAdoptionDigestion(digestion, base, checkedEncoding(base))
        if analysisRuns or analysisCapture is not None or analysisIndependent or analysisViews:
            if base.outputReference is None:
                raise ProjectError("Staged analyses require a generating output reference.")
            analyses = self._prepareAnalysisRuns(
                analysisRuns, analysisCapture, analysisIndependent, trailing=digestion,
                output=base.outputReference, annotations=analysisAnnotations,
            )
        else:
            analyses = ()
        preferenceCapture = capture or (annotationEvidence.capture if annotationEvidence else None)
        if preferenceCapture is None and analyses:
            preferenceCapture = analysisCapture
        intakePreferences = checkIntakeGeneticCodePreferences(
            preferenceCapture, intakeGeneticCodePreferences,
        )
        revisionKey: str | int = payloadChecksum(encoded, encoding="utf-8")
        currentCaptureKey = None
        ordinal: int | None = None
        if capture is not None:
            validateCapture(capture)
            if not matchRevisionCapture(capture, revision, exactEncoding=True):
                raise ProjectError("The candidate is not an exact snapshot from the supplied capture.")
            ordinal = revision.sourceOrdinal
            currentCaptureKey = captureRequestKey(capture)
            revisionKey = ordinal
        return _ValidatedSaveInputs(
            name=cleanName, nameKey=nameKey, base=base,
            updatesPreferredName=updatesPreferredName, normalizedPreference=normalizedPreference,
            digestion=digestion, analyses=analyses, preferenceCapture=preferenceCapture,
            intakePreferences=intakePreferences, revisionKey=revisionKey,
            currentCaptureKey=currentCaptureKey, ordinal=ordinal,
        )

    def _buildSaveRequestPayload(
        self, validated: _ValidatedSaveInputs, *, independent: bool,
        geneticCodePreference: GeneticCodePreference | None,
        annotationEvidence: AnnotationEvidence | None,
        traceClaims: tuple[str, ...],
    ) -> str:
        request: dict[str, object] = {
            "revision": validated.revisionKey,
            "name": validated.name,
            "capture": validated.currentCaptureKey,
        }
        if independent:
            request["independent"] = True
        if validated.updatesPreferredName:
            request["preferred_name"] = validated.normalizedPreference
        if geneticCodePreference is not None:
            request["genetic_code_preference"] = (
                geneticCodePreference.tableId, geneticCodePreference.overrideAnnotated,
            )
        if validated.intakePreferences:
            request["intake_genetic_code_preferences"] = encodeIntakePreferences(
                validated.intakePreferences,
            )
        if annotationEvidence is not None:
            request["annotation_revisions"] = [
                item.revisionId for item in annotationEvidence.history
            ]
        if traceClaims:
            request["trace_attachments"] = traceClaims
        return encodeCanonicalJson(request)

    def _storeSaveEvidence(
        self, connection: ProjectConnection, requestId: str, validated: _ValidatedSaveInputs, *,
        analysisCapture: SequenceImportResult | None, analysisIndependent: bool,
        analysisCertifications: tuple[CertifiedPcrRun, ...],
        analysisViews: "tuple[tuple[str, GelViewSettings], ...]",
        annotationEvidence: AnnotationEvidence | None,
        analysisAnnotations: tuple[AnnotationEvidence, ...],
    ) -> tuple[SequenceImportResult | None, SequenceImportResult | None]:
        newAnalysisCapture = self._storeAnalysisRuns(
            connection, validated.analyses, analysisCapture, analysisIndependent,
            certifications=analysisCertifications, views=analysisViews,
            annotations=analysisAnnotations,
        ) if validated.analyses or analysisViews else None
        if validated.digestion is not None and not validated.analyses:
            self._storeDigestion(connection, validated.digestion, updateView=False)
            self._storeDigestionAnnotations(connection, validated.digestion, analysisAnnotations)
        newAnnotationCapture = None
        if annotationEvidence is not None:
            newAnnotationCapture = self._storeAnnotationEvidence(
                connection, annotationEvidence, requestId, deferArtifact=True,
            )
        return newAnalysisCapture, newAnnotationCapture

    def _replaySavedRevision(
        self, connection: ProjectConnection, previousId: str, requestId: str,
        validated: _ValidatedSaveInputs, *, capture: SequenceImportResult | None,
        analysisCapture: SequenceImportResult | None, analysisIndependent: bool,
        analysisCertifications: tuple[CertifiedPcrRun, ...],
        analysisViews: "tuple[tuple[str, GelViewSettings], ...]",
        annotationEvidence: AnnotationEvidence | None,
        analysisAnnotations: tuple[AnnotationEvidence, ...],
    ) -> SequenceRevision:
        named = self._loadRevision(connection, previousId)
        if (capture is not None
                and self._checkCaptureIdentities(connection, capture, captureKey(capture))
                and capture.source.artifactId != named.sourceArtifactId):
            raise ProjectError(f"Request ID {requestId!r} already names a different intake.")
        # Validate replay evidence through ordinary registration. All captures must
        # already be committed so the savepoint cannot cause managed file writes.
        evidenceCaptures = (analysisCapture, *(item.capture for item in analysisAnnotations))
        if annotationEvidence is not None:
            evidenceCaptures += (annotationEvidence.capture,)
        for evidenceCapture in evidenceCaptures:
            if evidenceCapture is not None and not self._checkCaptureIdentities(
                connection, evidenceCapture, captureKey(evidenceCapture),
            ):
                raise ProjectError(f"Save request {requestId!r} has an uncommitted evidence capture.")
        connection.execute("SAVEPOINT save_replay")
        self._storeSaveEvidence(
            connection, requestId, validated, analysisCapture=analysisCapture,
            analysisIndependent=analysisIndependent, analysisCertifications=analysisCertifications,
            analysisViews=analysisViews, annotationEvidence=annotationEvidence,
            analysisAnnotations=analysisAnnotations,
        )
        connection.execute("ROLLBACK TO save_replay")
        connection.execute("RELEASE save_replay")
        return named

    def _commitNamedRevision(
        self, connection: ProjectConnection, revision: SequenceRevision, requestId: str,
        payload: str, validated: _ValidatedSaveInputs, *, capture: SequenceImportResult | None,
        independent: bool, geneticCodePreference: GeneticCodePreference | None,
        analysisCapture: SequenceImportResult | None, analysisIndependent: bool,
        analysisCertifications: tuple[CertifiedPcrRun, ...],
        analysisViews: "tuple[tuple[str, GelViewSettings], ...]",
        annotationEvidence: AnnotationEvidence | None,
        analysisAnnotations: tuple[AnnotationEvidence, ...],
        traceAttachments: tuple[TraceAttachment, ...],
    ) -> SequenceRevision:
        newAnalysisCapture, newAnnotationCapture = self._storeSaveEvidence(
            connection, requestId, validated, analysisCapture=analysisCapture,
            analysisIndependent=analysisIndependent, analysisCertifications=analysisCertifications,
            analysisViews=analysisViews, annotationEvidence=annotationEvidence,
            analysisAnnotations=analysisAnnotations,
        )
        newCapture = None
        preferenceCapture = validated.preferenceCapture
        if capture is not None:
            assert validated.ordinal is not None
            accepted, isNew = self._registerCapture(
                connection, capture, independent=independent, preserveCaptureIdentity=True,
            )
            revision = accepted.records[validated.ordinal - 1]
            if isNew:
                newCapture = accepted
            preferenceCapture = accepted
        if annotationEvidence is not None:
            if validated.base.recordId == revision.recordId:
                self._checkOutputAdoption(connection, validated.base, validated.nameKey)
        elif revision.outputReference is None:
            self._storeRevision(connection, revision)
        else:
            self._storeOutputAdoptionCandidate(connection, revision)
        named = self._nameRoot(connection, revision, validated.name, validated.nameKey)
        storeIntakeGeneticCodePreferences(
            connection, preferenceCapture, validated.intakePreferences,
        )
        if validated.updatesPreferredName:
            storePreferredName(connection, named.recordId, validated.normalizedPreference)
        if geneticCodePreference is not None:
            storeGeneticCodePreference(connection, named.recordId, geneticCodePreference)
        self._recordRequest(connection, requestId, "save", payload, named.revisionId)
        for pendingCapture in (newCapture, newAnalysisCapture):
            if pendingCapture is not None:
                self._preserveArtifact(
                    pendingCapture.source, pendingCapture.captureBytes, requestId,
                    promotedPaths=connection.newManagedArtifacts,
                )
        if newAnnotationCapture is not None:
            self._preserveAnnotationCapture(connection, newAnnotationCapture, requestId)
        self._storeTraceAttachments(connection, named, traceAttachments, requestId)
        return named

    def _nameRoot(
        self, connection: sqlite3.Connection, revision: SequenceRevision, name: str, nameKey: str,
    ) -> SequenceRevision:
        self._checkOutputAdoption(connection, self._annotationProductBase(connection, revision), nameKey)
        existing = connection.execute(
            "SELECT record_id, revision_id, name FROM named_records WHERE name_key = ?", (nameKey,),
        ).fetchone()
        if existing is not None:
            if (revision.outputReference is not None
                    and (existing["record_id"], existing["name"]) == (revision.recordId, name)):
                return self._loadRevision(connection, existing["revision_id"])
            if tuple(existing) != (revision.recordId, revision.revisionId, name):
                raise ProjectError(f"Saved name {name!r} is already in use.")
            return revision
        if connection.execute(
            "SELECT 1 FROM named_records WHERE record_id = ?", (revision.recordId,),
        ).fetchone() is not None:
            raise ProjectError(f"Record ID {revision.recordId!r} already has a named revision.")
        named = revision.withName(name)
        if named.revisionId != revision.revisionId:
            if loadAnnotationStep(connection, revision.revisionId) is not None:
                self._storeAnnotationStep(connection, revision, named, isNameOnly=True)
            else:
                self._storeRevision(connection, named, isNamed=True)
        connection.execute(
            "INSERT INTO named_records VALUES (?, ?, ?, ?)",
            (named.recordId, named.revisionId, name, nameKey),
        )
        return named

    def _loadRevision(self, connection: sqlite3.Connection, revisionId: str) -> SequenceRevision:
        return loadRevision(
            connection, self.path, revisionId,
            snapgeneSources=self._snapgeneSources, snapgeneLock=self._snapgeneSourcesLock,
        )

    def _reviewSnapgene(
        self, connection: sqlite3.Connection, revision: SequenceRevision, raw: bytes | None = None,
    ) -> SequenceRevision:
        return reviewSnapgene(
            connection, self.path, revision, raw,
            snapgeneSources=self._snapgeneSources, snapgeneLock=self._snapgeneSourcesLock,
        )

    def getRevision(self, revisionId: str) -> SequenceRevision:
        """Return the immutable snapshot with this revision ID."""
        with self._read() as connection:
            return self._loadRevision(connection, revisionId)

    def existingRevisionIds(self, revisionIds: Iterable[str]) -> frozenset[str]:
        """Return the subset of revision IDs already stored without hydrating payloads."""
        ids = tuple(dict.fromkeys(revisionIds))
        if not ids:
            return frozenset()
        found: set[str] = set()
        with self._read() as connection:
            for start in range(0, len(ids), _IN_CLAUSE_CHUNK):
                chunk = ids[start:start + _IN_CLAUSE_CHUNK]
                placeholders = ", ".join("?" for _ in chunk)
                rows = connection.execute(
                    f"SELECT revision_id FROM revisions WHERE revision_id IN ({placeholders})",
                    chunk,
                )
                found.update(row[0] for row in rows)
        return frozenset(found)

    def existingOperationIds(self, operationIds: Iterable[str]) -> frozenset[str]:
        """Return the subset of operation IDs already stored across run tables in one read."""
        ids = tuple(dict.fromkeys(operationIds))
        if not ids:
            return frozenset()
        with self._read() as connection:
            version = projectHeader(connection)
            tables: list[str] = []
            if version >= 3:
                tables.append("restriction_runs")
            if version >= 5:
                tables.append("pcr_runs")
            if version >= 12:
                tables.append("assembly_runs")
            if not tables:
                return frozenset()
            found: set[str] = set()
            for start in range(0, len(ids), _IN_CLAUSE_CHUNK):
                chunk = ids[start:start + _IN_CLAUSE_CHUNK]
                placeholders = ", ".join("?" for _ in chunk)
                unionSql = " UNION ALL ".join(
                    f"SELECT operation_id FROM {table} WHERE operation_id IN ({placeholders})"
                    for table in tables
                )
                rows = connection.execute(unionSql, chunk * len(tables))
                found.update(row[0] for row in rows)
            return frozenset(found)

    def verifyRevisionSnapshots(self, revisions: tuple[SequenceRevision, ...]) -> None:
        """Check that the supplied exact revisions are still available in the same read snapshot."""
        with self._read() as connection:
            for revision in revisions:
                try:
                    stored = self._loadRevision(connection, revision.revisionId)
                except KeyError as error:
                    raise ProjectError(f"Stored revision {revision.revisionId!r} is missing.") from error
                if not sameRevisionSnapshot(stored, revision):
                    raise ProjectError(f"Stored revision {revision.revisionId!r} has changed.")

    def getNamedRevision(self, name: str) -> SequenceRevision:
        """Return the saved snapshot by its trimmed, case-insensitive name."""
        with self._read() as connection:
            row = connection.execute(
                "SELECT revision_id FROM named_records WHERE name_key = ?", (name.strip().casefold(),),
            ).fetchone()
            if row is None:
                raise KeyError(name)
            return self._loadRevision(connection, row["revision_id"])

    def getSavedRevision(self, recordId: str) -> SequenceRevision | None:
        """Return the named snapshot for a record ID if the record has been saved."""
        with self._read() as connection:
            row = connection.execute(
                "SELECT revision_id FROM named_records WHERE record_id = ?", (recordId,),
            ).fetchone()
            return self._loadRevision(connection, row["revision_id"]) if row is not None else None

    def getOriginalName(self, recordId: str) -> str | None:
        """Return the name on the first stored snapshot, before any named save."""
        with self._read() as connection:
            revision = self._firstRecordRevision(connection, recordId)
            return revision.name if revision is not None else None

    def listSavedNames(self) -> tuple[str, ...]:
        """Return the committed construct names in case-insensitive order."""
        with self._read() as connection:
            return tuple(row[0] for row in connection.execute(
                "SELECT name FROM named_records ORDER BY name_key",
            ))

    def namedRevisionNames(self, *, moleculeType: MoleculeType | None = None) -> dict[str, str]:
        """List named revision IDs and labels in name order, with an optional molecule type filter."""
        with self._read() as connection:
            if moleculeType is not None:
                return dict(connection.execute(
                    "SELECT n.revision_id, n.name FROM named_records n "
                    "JOIN revisions r USING (record_id, revision_id) "
                    "WHERE json_extract(r.payload, '$.molecule_type') = ? ORDER BY n.name_key",
                    (moleculeType,),
                ))
            return dict(connection.execute(
                "SELECT revision_id, name FROM named_records ORDER BY name_key",
            ))

    def listNamedRevisionSummaries(
        self, *, moleculeType: MoleculeType | None = None,
    ) -> tuple[tuple[str, str, int, str], ...]:
        """List ``(revision_id, name, length_bp, topology)`` for named records in one query without hydrating."""
        with self._read() as connection:
            where = "WHERE json_extract(r.payload, '$.molecule_type') = ? " if moleculeType is not None else ""
            params = (moleculeType,) if moleculeType is not None else ()
            rows = connection.execute(
                "SELECT n.revision_id, n.name, "
                "COALESCE(length(json_extract(r.payload, '$.sequence')), 0), "
                "COALESCE("
                "  (SELECT CASE "
                "     WHEN json_type(a.value, '$[1]') = 'array' AND json_extract(a.value, '$[1][0]') = 'str' "
                "       THEN json_extract(a.value, '$[1][1]') "
                "     WHEN json_type(a.value, '$[1]') = 'text' "
                "       THEN json_extract(a.value, '$[1]') "
                "   END "
                "   FROM json_each(r.payload, '$.annotations') AS a "
                "   WHERE json_extract(a.value, '$[0]') = 'topology' "
                "   LIMIT 1), "
                "  json_extract(r.payload, '$.topology'), "
                "  'linear'"
                ") "
                "FROM named_records n JOIN revisions r USING (record_id, revision_id) "
                + where
                + "ORDER BY n.name_key",
                params,
            )
            return tuple((str(r[0]), str(r[1]), int(r[2] or 0), str(r[3] or "linear")) for r in rows)

    def listNamedRecords(self) -> tuple[ReopenableRevision, ...]:
        """List committed named snapshots in case-insensitive name order."""
        return tuple(entry for entry in self.listReopenableRevisions() if entry.isNamed)

    def listReopenableRevisions(self) -> tuple[ReopenableRevision, ...]:
        """List named and exact intake snapshots once each, with display metadata."""
        with self._read() as connection:
            preference = "NULL" if projectHeader(connection) == 1 else "records.preferred_name"
            rows = connection.execute(f"""
                SELECT r.revision_id, r.record_id,
                    COALESCE(n.name, json_extract(r.payload, '$.name')) AS name,
                    json_extract(original.payload, CASE a.format WHEN 'fasta' THEN '$.description'
                                                                  ELSE '$.name' END) AS original_name,
                    {preference} AS preferred_name, a.filename, r.source_ordinal,
                    n.revision_id IS NOT NULL AS is_named
                FROM (
                    SELECT revision_id FROM named_records
                    UNION
                    SELECT revision_id FROM intake_revisions
                ) AS target
                CROSS JOIN revisions AS r ON r.revision_id = target.revision_id
                JOIN records ON records.record_id = r.record_id
                JOIN revisions AS original ON original.rowid = (
                    SELECT MIN(rowid) FROM revisions WHERE record_id = r.record_id
                )
                LEFT JOIN named_records AS n ON n.revision_id = r.revision_id
                LEFT JOIN intake_revisions AS i ON i.revision_id = r.revision_id
                LEFT JOIN intakes ON intakes.artifact_id = i.artifact_id
                LEFT JOIN artifacts AS a ON a.artifact_id = r.source_artifact_id
                ORDER BY is_named DESC, n.name_key, intakes.rowid, i.source_ordinal
            """)
            entries = []
            for row in rows:
                if not isinstance(row["name"], str) or not isinstance(row["original_name"], str):
                    raise ProjectError(f"Invalid names for stored revision {row['revision_id']!r}.")
                entries.append(ReopenableRevision(
                    row["revision_id"], row["record_id"], row["name"], row["original_name"],
                    row["preferred_name"], row["filename"], row["source_ordinal"],
                    bool(row["is_named"]),
                ))
            return tuple(entries)

    def getArtifact(self, artifactId: str) -> SourceArtifact:
        """Return a verified capture descriptor or the descriptor from portable evidence."""
        with self._read() as connection:
            return loadArtifact(connection, artifactId)

    def getArtifactBytes(self, artifactId: str) -> bytes:
        """Read and verify exact managed bytes without opening an external path."""
        with self._read() as connection:
            artifact = loadArtifact(connection, artifactId)
            if not self._canReadArtifact(connection, artifact):
                raise ProjectError(f"Original bytes unavailable for artifact {artifactId!r}.")
            return readArtifact(self.path, artifact)

    def retrieveOriginal(self, artifactId: str, folder: str | Path) -> Path:
        """Publish verified capture bytes with their original filename to an outside folder."""
        with self._read() as connection:
            artifact = loadArtifact(connection, artifactId)
            kind, isPaste = connection.execute(
                "SELECT a.kind, a.format = 'text' AND i.artifact_id IS NOT NULL "
                "AND i.source_origin IS NULL AND i.source_path IS NULL "
                "FROM artifacts AS a LEFT JOIN intakes AS i USING (artifact_id) "
                "WHERE a.artifact_id = ?", (artifactId,),
            ).fetchone()
            if kind != "original" or not self._canReadArtifact(connection, artifact):
                raise ProjectError("The registered original is unavailable.")
            raw = readArtifact(self.path, artifact)
        name = Path(artifact.filename)
        if (
            name.name != artifact.filename
            or name.is_reserved()
            or (
                os.name == "nt"
                and (
                    any(ch in '*?"<>|:' or ord(ch) < 32 for ch in name.name)
                    or name.name.endswith((" ", "."))
                )
            )
        ):
            raise ProjectError("The original filename is unsafe on this filesystem.")
        # Pasted text has a registered display label but never had a file extension.
        if isPaste and name.suffix.lower() != ".txt":
            name = name.with_name(name.name + ".txt")
        directory = Path(folder).resolve(strict=True)
        destination = directory / name
        if insideProject(self.path, directory):
            raise ProjectError("Choose a destination outside the managed project.")

        identity = directory.stat()
        with TemporaryDirectory(
            dir=directory,
            prefix=".openplasmid-original-",
            ignore_cleanup_errors=(sys.platform == "win32"),
        ) as stage:
            stagedPath = Path(stage) / "capture"
            with stagedPath.open("xb") as handle:
                handle.write(raw)
                syncFile(handle)
            readArtifactFile(stagedPath, artifact)
            if not os.path.samestat(directory.stat(), identity) or insideProject(self.path, directory):
                raise ProjectError("The destination folder changed. Choose the folder again.")
            try:
                publishFileNoReplace(stagedPath, destination, link=os.link)
            except FileExistsError as error:
                raise FileExistsError(
                    f"{destination.name} already exists. Choose a different folder."
                ) from error
        syncDirectory(directory)
        return destination

    def hasOriginalBytes(self, artifactId: str) -> bool:
        """Report whether the project owns and can verify the captured bytes of an artifact."""
        with self._read() as connection:
            artifact = loadArtifact(connection, artifactId)
            if not self._canReadArtifact(connection, artifact):
                return False
            readArtifact(self.path, artifact)
            return True

    def _canReadArtifact(self, connection: sqlite3.Connection, artifact: SourceArtifact) -> bool:
        if not hasPortableSource(connection, artifact.artifactId):
            return True
        return connection.execute(
            "SELECT 1 FROM artifacts a JOIN intakes i USING (artifact_id) "
            "WHERE a.sha256 = ? AND a.byte_count = ? LIMIT 1", (artifact.sha256, artifact.byteCount),
        ).fetchone() is not None

    def _loadIntake(self, connection: sqlite3.Connection, artifactId: str) -> SequenceImportResult:
        return loadIntake(
            connection, self.path, artifactId,
            snapgeneSources=self._snapgeneSources, snapgeneLock=self._snapgeneSourcesLock,
        )

    def getIntake(self, artifactId: str) -> SequenceImportResult:
        """Return the source capture metadata and exact ordered intake snapshots."""
        with self._read() as connection:
            return self._loadIntake(connection, artifactId)

    def listIntakes(self) -> tuple[SourceArtifact, ...]:
        """Return registered intake artifact descriptors in registration order."""
        with self._read() as connection:
            return tuple(SourceArtifact(*row) for row in connection.execute(
                "SELECT i.artifact_id, a.filename, a.sha256, a.byte_count "
                "FROM intakes AS i JOIN artifacts AS a USING (artifact_id) ORDER BY i.rowid",
            ))

    def declaredParents(self, childRevisionId: str) -> "tuple[DeclaredParent, ...]":
        """Return direct reported parents in order. An unnamed child raises KeyError."""
        return getDeclaredParents(self._read, childRevisionId)

    def declaredParentGraph(
        self, revisionIds: Iterable[str],
    ) -> "dict[str, tuple[DeclaredParent, ...]]":
        """Read reachable reported links in one snapshot, skipping roots without declarations."""
        return getDeclaredParentGraph(self._read, revisionIds)

    def resolveDeclaredParent(
        self, childRevisionId: str, index: int, *, expected: "tuple[DeclaredParent, ...]",
    ) -> SequenceRevision:
        """Confirm the reported occurrence and load its named revision in one read."""
        return resolveDeclaredParent(
            self._read, self._loadRevision, childRevisionId, index, expected=expected,
        )

    def setDeclaredParents(
        self, childRevisionId: str, parents: "tuple[DeclaredParent, ...]",
        *, expected: "tuple[DeclaredParent, ...]", timeout: float = 30.0,
    ) -> None:
        """Replace the reported parents if the stored version matches the caller's version."""
        saveDeclaredParents(
            self._write, childRevisionId, parents, expected=expected, timeout=timeout,
        )

    def gibsonRecord(self, revisionId: str) -> "GibsonRecord | None":
        """Return the reported Gibson record for the saved revision, if present."""
        with self._read() as connection:
            return getGibsonRecord(connection, revisionId)

    def gibsonRecordGraph(self, revisionIds: tuple[str, ...]) -> "dict[str, GibsonRecord]":
        """Read the Gibson records reachable from the given revisions in one snapshot."""
        with self._read() as connection:
            return getGibsonRecordGraph(connection, revisionIds)

    def saveGibsonRecord(self, record: "GibsonRecord", *, expected: "GibsonRecord | None") -> None:
        """Store reported Gibson provenance if the reviewed value is still current."""
        saveGibsonRecord(self._write, record, expected=expected)

    def gibsonDesign(self, productRevisionId: str) -> "GibsonDesignSnapshot | None":
        """Return the saved reconstructable Gibson design snapshot for a product revision, if present."""
        with self._read() as connection:
            return getGibsonDesign(connection, productRevisionId)

    def listGibsonDesigns(self) -> "tuple[GibsonDesignSnapshot, ...]":
        """Return all saved reconstructable Gibson design snapshots ordered newest first."""
        with self._read() as connection:
            return listGibsonDesigns(connection)

    def saveGibsonDesign(
        self,
        snapshot: "GibsonDesignSnapshot",
        *,
        expected: "GibsonDesignSnapshot | None" = None,
    ) -> None:
        """Store a reconstructable Gibson design snapshot linked to its saved construct."""
        saveGibsonDesign(self._write, snapshot, expected=expected)

    def goldenGateRecord(self, revisionId: str) -> "GoldenGateRecord | None":
        """Return the Golden Gate lineage record for a saved revision, if present."""
        with self._read() as connection:
            return getGoldenGateRecord(connection, revisionId)

    def goldenGateRecordGraph(self, revisionIds: tuple[str, ...]) -> "dict[str, GoldenGateRecord]":
        """Read reachable Golden Gate records from `revisionIds` in one snapshot."""
        with self._read() as connection:
            return getGoldenGateRecordGraph(connection, revisionIds)

    def saveGoldenGateRecord(
        self,
        record: "GoldenGateRecord",
        *,
        expected: "GoldenGateRecord | None",
    ) -> None:
        """Store Golden Gate parent lineage if the reviewed record is still current."""
        saveGoldenGateRecord(self._write, record, expected=expected)

    def goldenGateDesign(self, productRevisionId: str) -> "GoldenGateDesignSnapshot | None":
        """Return the saved reconstructable Golden Gate design snapshot for a product revision, if present."""
        with self._read() as connection:
            return getGoldenGateDesign(connection, productRevisionId)

    def listGoldenGateDesigns(self) -> "tuple[GoldenGateDesignSnapshot, ...]":
        """Return all saved reconstructable Golden Gate design snapshots ordered newest first."""
        with self._read() as connection:
            return listGoldenGateDesigns(connection)

    def saveGoldenGateConstruct(
        self,
        revision: SequenceRevision,
        name: str,
        *,
        requestId: str,
        parents: "tuple[GoldenGateRecordParent, ...]",
        designSnapshot: "GoldenGateDesignSnapshot | None" = None,
        preferredName: str | None | _SavePreference = _SavePreference.KEEP,
        expectedRecord: "GoldenGateRecord | None | object" = UNSET_EXPECTED_RECORD,
        expectedSnapshotVersion: int | None = None,
    ) -> tuple[SequenceRevision, "GoldenGateRecord", "GoldenGateDesignSnapshot | None"]:
        """Atomically save a Golden Gate construct revision, explicit-role parents, and design snapshot in one transaction."""
        from openplasmid.domain.golden_gate_record import GoldenGateDesignSnapshot, GoldenGateRecord
        from openplasmid.storage.golden_gate_codec import encodeGoldenGateDesignPayload

        if designSnapshot is not None:
            if type(designSnapshot) is not GoldenGateDesignSnapshot:
                raise ProjectError("Supply a valid GoldenGateDesignSnapshot.")
            encodeGoldenGateDesignPayload(designSnapshot)

        validated = self._validateSaveInputs(
            revision,
            name,
            requestId=requestId,
            capture=None,
            independent=False,
            preferredName=preferredName,
            geneticCodePreference=None,
            intakeGeneticCodePreferences=None,
            digestion=None,
            analysisRuns=(),
            analysisCapture=None,
            analysisIndependent=False,
            analysisViews=(),
            annotationEvidence=None,
            analysisAnnotations=(),
        )
        payload = self._buildSaveRequestPayload(
            validated,
            independent=False,
            geneticCodePreference=None,
            annotationEvidence=None,
            traceClaims=(),
        )
        with self._write() as connection:
            previousId = self._checkRequest(connection, requestId, "save", payload)
            if previousId is not None:
                named = self._replaySavedRevision(
                    connection,
                    previousId,
                    requestId,
                    validated,
                    capture=None,
                    analysisCapture=None,
                    analysisIndependent=False,
                    analysisCertifications=(),
                    analysisViews=(),
                    annotationEvidence=None,
                    analysisAnnotations=(),
                )
            else:
                named = self._commitNamedRevision(
                    connection,
                    revision,
                    requestId,
                    payload,
                    validated,
                    capture=None,
                    independent=False,
                    geneticCodePreference=None,
                    analysisCapture=None,
                    analysisIndependent=False,
                    analysisCertifications=(),
                    analysisViews=(),
                    annotationEvidence=None,
                    analysisAnnotations=(),
                    traceAttachments=(),
                )
            record = GoldenGateRecord(named.revisionId, tuple(parents))
            if designSnapshot is not None and designSnapshot.productRevisionId not in (
                revision.revisionId,
                named.revisionId,
            ):
                raise ProjectError("Golden Gate design snapshot belongs to a different product revision.")
            finalSnapshot = (
                replace(designSnapshot, productRevisionId=named.revisionId)
                if designSnapshot is not None
                else None
            )
            writeGoldenGateConstructOnConnection(
                connection,
                record,
                finalSnapshot,
                expectedRecord=expectedRecord,
                expectedSnapshotVersion=expectedSnapshotVersion,
            )
            return named, record, finalSnapshot

    def listPrimerPairs(self) -> "tuple[SavedPrimerPair, ...]":
        """List active project pairs by label and identity, including duplicate labels."""
        return listProjectPrimerPairs(self._read)

    def savePrimerPair(
        self, pair: "SavedPrimerPair", *, expected: "SavedPrimerPair | None" = None,
        timeout: float = 30.0,
    ) -> "SavedPrimerPair":
        """Create or replace one pair if its reviewed contents are still current."""
        return saveProjectPrimerPair(self._write, pair, expected=expected, timeout=timeout)

    def savePrimerPairs(
        self, pairs: "tuple[SavedPrimerPair, ...] | list[SavedPrimerPair]", *, timeout: float = 30.0,
    ) -> "tuple[SavedPrimerPair, ...]":
        """Store multiple primer pairs in one atomic transaction, skipping duplicates."""
        return saveProjectPrimerPairs(self._write, pairs, timeout=timeout)

    def deletePrimerPair(self, pair: "SavedPrimerPair", *, timeout: float = 30.0) -> None:
        """Remove the reviewed pair, retaining any revisions used by other pairs or recorded runs."""
        deleteProjectPrimerPair(self._write, pair, timeout=timeout)

    def getPreferredName(self, recordId: str) -> str | None:
        """Return the optional display name associated with a stable record ID."""
        return getPreferredName(self._read, recordId)

    def setPreferredName(
        self, recordId: str, preferredName: str | None, *, expectedName: str | None = None,
    ) -> None:
        """Set or clear the label. An expected name (empty for unset) guards an interactive edit."""
        setPreferredName(self._write, recordId, preferredName, expectedName=expectedName)

    def clearPreferredName(self, recordId: str) -> None:
        """Clear the record's display preference."""
        self.setPreferredName(recordId, None)

    def getGeneticCodePreference(self, recordId: str) -> GeneticCodePreference:
        """Read the record's preview settings, defaulting to annotated codes."""
        return getGeneticCodePreference(self._read, recordId)

    def getRecordPreferences(self, recordId: str) -> tuple[str | None, GeneticCodePreference]:
        """Read preferred name and genetic code preference together in one transaction."""
        return getRecordPreferences(self._read, recordId)

    def getRecordPreferencesBatch(
        self, recordIds: Iterable[str],
    ) -> dict[str, tuple[str | None, GeneticCodePreference]]:
        """Read preferred name and genetic code preferences for multiple records in one read."""
        return getRecordPreferencesBatch(self._read, recordIds)

    def setGeneticCodePreference(
        self,
        recordId: str,
        preference: GeneticCodePreference,
        *,
        expected: GeneticCodePreference | None = None,
    ) -> None:
        """Save the preview settings, comparing the previous selection in the same transaction."""
        setGeneticCodePreference(self._write, recordId, preference, expected=expected)

    def setGeneticCodePreferences(self, preferences: Mapping[str, GeneticCodePreference]) -> None:
        """Apply all supplied preferences together to existing record IDs."""
        setGeneticCodePreferences(self._write, preferences)

    def setRecordPreferenceChanges(
        self, names: Mapping[str, str | None], codes: Mapping[str, GeneticCodePreference],
    ) -> None:
        """Persist a set of completed name and code edits in one write."""
        setRecordPreferenceChanges(self._write, names, codes)

    def backup(self, destination: str | Path) -> "ProjectRepository":
        """Create and verify a complete, independent project at the destination."""
        return backupProject(self, destination, openRead=self._read)
