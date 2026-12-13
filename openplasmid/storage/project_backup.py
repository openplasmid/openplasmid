"""Check project integrity and create a standalone backup."""

from __future__ import annotations

from collections.abc import Callable, Iterator
from contextlib import AbstractContextManager, closing, contextmanager
import errno
from hashlib import sha256
from itertools import pairwise
import json
import os
from pathlib import Path
import re
import sqlite3
import stat
import sys
from tempfile import TemporaryDirectory
import threading
from typing import BinaryIO, Protocol, TypeVar

from openplasmid.domain.features import SnapgeneFeatureEvidence, canonicalFeature
from openplasmid.domain.provenance import OutputReference
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.io.atomic_io import restoreWindowsInheritedDacl
from openplasmid.io.file_sync import syncDescriptor, syncDirectory, syncFilePath
from openplasmid.operations.conversion import GeneticCodePreference
from openplasmid.storage.project_assembly import (
    loadAssemblyRun,
    verifyAssemblyRuns,
    verifyEndModificationSteps,
)
from openplasmid.storage.project_core import (
    DATABASE_FILENAME,
    ProjectError,
    annotationProductBase,
    captureKey,
    captureRequestKey,
    decodeStoredRevision,
    encodeCanonicalJson,
    firstRecordRevision,
    findContainingProject,
    insideProject,
    loadAnnotationStep,
    loadArtifact,
    loadIntake,
    loadRevision,
    loadStoredRevision,
    matchKey,
    normalizePreferredName,
    operationKind,
    payloadChecksum,
    projectHeader,
    validateArtifact,
    validateCapture,
    validateRequestId,
)
from openplasmid.storage.project_edits import validateAnnotationStep
from openplasmid.storage.project_exports import verifyExportRows
from openplasmid.storage.project_gibson import verifyGibsonDesigns, verifyGibsonRecords
from openplasmid.storage.project_golden_gate import verifyGoldenGateDesigns, verifyGoldenGateRecords
from openplasmid.storage.project_parents import verifyDeclaredParents
from openplasmid.storage.project_pcr import loadPcrRun, verifyPcrRuns
from openplasmid.storage.project_runs import (
    loadRestrictionRun,
    operationOutputOwners,
    verifyAncestry,
    verifyRestrictionRuns,
)
from openplasmid.storage.project_sequencing import verifyTraceAttachments, verifyTraceSaveRequest
from openplasmid.storage.revision_codec import (
    decodeRevision,
    matchesRecordedProduct,
    renamedRevisionPayload,
)

class _ReadableProject(Protocol):
    path: Path

    @classmethod
    def open(cls, path: str | Path) -> "_ReadableProject": ...


_ProjectRepo = TypeVar("_ProjectRepo", bound=_ReadableProject)


@contextmanager
def _openArtifactRead(root: Path, digest: str, byteCount: int) -> Iterator[BinaryIO]:
    """Open a managed artifact without following symlinks or blocking on FIFOs."""
    if not isinstance(digest, str) or not re.fullmatch("[a-f0-9]{64}", digest):
        raise ProjectError(f"Invalid managed artifact digest: {digest!r}")
    if isinstance(byteCount, bool) or not isinstance(byteCount, int) or byteCount < 0:
        raise ProjectError(f"Invalid managed artifact size: {byteCount!r}")
    artifactsDir = root / "artifacts"
    if artifactsDir.is_symlink():
        raise ProjectError(f"Missing managed artifact or invalid file: {digest}")
    path = artifactsDir / digest
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as error:
        if (
            isinstance(error, (FileNotFoundError, IsADirectoryError, NotADirectoryError))
            or error.errno in (errno.ELOOP, errno.ENOENT, errno.ENOTDIR)
        ):
            raise ProjectError(f"Missing managed artifact or invalid file: {digest}") from error
        raise ProjectError(f"Unreadable managed artifact ({digest}): {error}") from error
    try:
        metadata = os.fstat(fd)
        if not stat.S_ISREG(metadata.st_mode):
            raise ProjectError(f"Missing managed artifact or invalid file: {digest}")
        if metadata.st_size != byteCount:
            raise ProjectError(f"Corrupt managed artifact (size): {digest}")
        handle = os.fdopen(fd, "rb")
    except BaseException:
        os.close(fd)
        raise
    with handle:
        yield handle


def _verifyRevisions(connection: sqlite3.Connection) -> None:
    outputOwners = operationOutputOwners(connection)
    hasAnnotations = projectHeader(connection) >= 6
    steps = dict(connection.execute(
        "SELECT child_revision_id, parent_revision_id FROM annotation_steps",
    )) if hasAnnotations else {}
    verified = set()
    for startRevisionId in steps:
        revisionId = startRevisionId
        seen = set()
        while revisionId in steps and revisionId not in verified:
            if revisionId in seen:
                raise ProjectError(f"Circular annotation ancestry at revision {revisionId!r}.")
            seen.add(revisionId)
            revisionId = steps[revisionId]
        verified.update(seen)
    annotationColumn = "rf.annotation_payload" if hasAnnotations else "NULL"
    recordRoots: dict[str, str | None] = {}
    for row in connection.execute("SELECT * FROM revisions"):
        revision = decodeStoredRevision(row)
        step = loadAnnotationStep(
            connection, revision.revisionId,
        ) if revision.revisionId in steps else None
        parent = loadStoredRevision(connection, step[0]) if step is not None else None
        if parent is not None:
            validateAnnotationStep(parent, revision, isNameOnly=bool(step[1]))
        elif revision.outputReference != outputOwners.get(revision.recordId):
            raise ProjectError(f"Broken operation output reference on revision: {revision.revisionId}")
        if hasAnnotations and (parent is None or parent.recordId != revision.recordId):
            # Unlinked root snapshots can coexist across a rename. An annotation
            # descendant has exactly one entry revision, with its recorded parent.
            owner = None if parent is None else revision.revisionId
            if recordRoots.setdefault(revision.recordId, owner) != owner:
                raise ProjectError(f"Conflicting record ID {revision.recordId!r}.")
        featureRows = connection.execute(
            f"SELECT rf.feature_ordinal, rf.feature_id, f.record_id, f.payload, {annotationColumn} "
            "FROM revision_features rf "
            "JOIN features f USING (feature_id) WHERE rf.revision_id = ? "
            "ORDER BY rf.feature_ordinal", (revision.revisionId,),
        )
        record = revision.toSeqRecord()
        inheritedIds = {item.featureId for item in parent.features} if parent is not None else set()
        expected = [
            (index, projection.featureId, encodeCanonicalJson(canonicalFeature(feature, len(record), native=True)))
            for index, (projection, feature) in enumerate(
                zip(revision.features, record.features, strict=True), start=1,
            )
        ]
        actual = []
        for index, featureId, ownerId, content, annotation in featureRows:
            if annotation is None and ownerId == revision.recordId:
                actual.append((index, featureId, content))
            elif annotation is not None and featureId in inheritedIds:
                actual.append((index, featureId, annotation))
            else:
                raise ProjectError(f"Inconsistent features on revision: {revision.revisionId}")
        if actual != expected:
            raise ProjectError(f"Inconsistent features on revision: {revision.revisionId}")
        nameRow = connection.execute(
            "SELECT name, name_key, record_id FROM named_records WHERE revision_id = ?",
            (revision.revisionId,),
        ).fetchone()
        if nameRow and tuple(nameRow) != (revision.name, revision.name.casefold(), revision.recordId):
            raise ProjectError(f"Inconsistent named revision: {revision.revisionId}")


def _verifyIntakes(
    connection: sqlite3.Connection,
    root: Path,
    *,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> dict[str, str]:
    requestKeys = {}
    for row in connection.execute("SELECT * FROM intakes"):
        artifactId = row["artifact_id"]
        try:
            intake = loadIntake(
                connection, root, artifactId,
                snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
            )
            validateCapture(intake)
            if (encodeCanonicalJson(intake.warnings), matchKey(intake), captureKey(intake)) != (
                row["warnings"], row["match_key"], row["capture_key"]
            ):
                raise ValueError("Stored capture identity or interpretation differs.")
            requestKeys[artifactId] = captureRequestKey(intake)
        except (ValueError, TypeError, KeyError, RecursionError) as error:
            raise ProjectError(f"Invalid intake {artifactId}: {error}") from error
    return requestKeys


def _verifyRequests(connection: sqlite3.Connection, intakeKeys: dict[str, str]) -> None:
    for row in connection.execute("SELECT * FROM requests WHERE kind <> 'export'"):
        requestId = row["request_id"]
        validateRequestId(requestId)
        payload = json.loads(row["payload"])
        resultId = row["result_id"]
        if row["kind"] == "intake":
            if (not isinstance(payload, dict) or type(payload.get("independent")) is not bool
                    or resultId not in intakeKeys or payload.get("capture") != intakeKeys[resultId]):
                raise ProjectError(f"Inconsistent intake request: {requestId}")
            continue
        saved = connection.execute(
            "SELECT n.name, n.record_id, r.source_artifact_id, r.source_ordinal "
            "FROM named_records n JOIN revisions r USING (revision_id) WHERE n.revision_id = ?",
            (resultId,),
        ).fetchone()
        if saved is None or not isinstance(payload, dict) or saved["name"] != payload.get("name"):
            raise ProjectError(f"Inconsistent named save request: {requestId}")
        if payload["capture"] is None:
            snapshots = connection.execute(
                "SELECT payload FROM revisions WHERE record_id = ?", (saved["record_id"],)
            )
            matches = any(payloadChecksum(item[0], encoding="utf-8") == payload["revision"]
                          for item in snapshots)
            annotationIds = payload.get("annotation_revisions")
            if annotationIds is not None:
                matches = matches and _verifyAnnotationRequest(connection, annotationIds, resultId)
            assemblyOperationId = payload.get("assembly_operation_id")
            if assemblyOperationId is not None:
                matches = matches and _verifyAssemblyRequest(connection, payload, resultId)
        else:
            matches = (intakeKeys.get(saved["source_artifact_id"]) == payload["capture"]
                       and type(payload["revision"]) is int
                       and payload["revision"] == saved["source_ordinal"])
        if not matches:
            raise ProjectError(f"Save request points to a different input: {requestId}")
        if "trace_attachments" in payload and not verifyTraceSaveRequest(
            connection, resultId, payload["trace_attachments"],
        ):
            raise ProjectError(f"Save request has inconsistent trace evidence: {requestId}")


def _verifyAssemblyRequest(
    connection: sqlite3.Connection, payload: dict[str, object], savedId: str,
) -> bool:
    if projectHeader(connection) < 12:
        return False
    operationId = payload.get("assembly_operation_id")
    outputKey = payload.get("assembly_output_key")
    digest = payload.get("assembly_payload_sha256")
    if not all(type(value) is str and value.strip() for value in (operationId, outputKey, digest)):
        return False
    row = connection.execute(
        "SELECT r.payload_sha256 FROM assembly_runs r "
        "JOIN assembly_outputs o USING (operation_id) "
        "WHERE o.operation_id = ? AND o.output_key = ? AND o.revision_id = ?",
        (operationId, outputKey, savedId),
    ).fetchone()
    return row is not None and row["payload_sha256"] == digest


def _verifyAssemblyTables(connection: sqlite3.Connection) -> None:
    """Confirm schema v12 assembly tables exist and have no orphaned input/output rows."""
    tables = {
        row[0]
        for row in connection.execute(
            "SELECT name FROM sqlite_master WHERE type = 'table' "
            "AND name IN ('assembly_runs', 'assembly_inputs', 'assembly_outputs')"
        )
    }
    expectedTables = {"assembly_runs", "assembly_inputs", "assembly_outputs"}
    if tables != expectedTables:
        missing = ", ".join(sorted(expectedTables - tables))
        raise ProjectError(f"Missing schema v12 assembly tables: {missing}.")
    orphanInput = connection.execute(
        "SELECT i.operation_id FROM assembly_inputs i "
        "LEFT JOIN assembly_runs r USING (operation_id) "
        "WHERE r.operation_id IS NULL LIMIT 1"
    ).fetchone()
    if orphanInput is not None:
        raise ProjectError(f"Orphaned assembly input for operation {orphanInput[0]!r}.")
    orphanOutput = connection.execute(
        "SELECT o.operation_id FROM assembly_outputs o "
        "LEFT JOIN assembly_runs r USING (operation_id) "
        "WHERE r.operation_id IS NULL LIMIT 1"
    ).fetchone()
    if orphanOutput is not None:
        raise ProjectError(f"Orphaned assembly output for operation {orphanOutput[0]!r}.")


def _verifyAnnotationRequest(
    connection: sqlite3.Connection, revisionIds: object, savedId: str,
) -> bool:
    if (projectHeader(connection) < 6 or type(revisionIds) is not list or len(revisionIds) < 2
            or any(type(revisionId) is not str for revisionId in revisionIds)):
        return False
    if revisionIds[-1] != savedId:
        step = loadAnnotationStep(connection, savedId)
        if step is None or tuple(step) != (revisionIds[-1], 1):
            return False
    for parent, child in pairwise(revisionIds):
        step = loadAnnotationStep(connection, child)
        if step is None or tuple(step) != (parent, 0):
            return False
    return True


def _verifyPortableSources(connection: sqlite3.Connection) -> None:
    excludeAnnotations = (
        " AND r.revision_id NOT IN (SELECT child_revision_id FROM annotation_steps)"
        if projectHeader(connection) >= 6 else ""
    )
    for row in connection.execute(
        "SELECT a.*, i.artifact_id AS has_intake FROM portable_sources p JOIN artifacts a USING (artifact_id) "
        "LEFT JOIN intakes i USING (artifact_id)"
    ):
        artifactId = row["artifact_id"]
        validateArtifact(loadArtifact(connection, artifactId))
        if row["kind"] != "original" or row["has_intake"] is not None:
            raise ProjectError(f"Conflicting portable source ownership for artifact {artifactId!r}.")
        snapshots = connection.execute(
            "SELECT r.payload FROM revisions r WHERE source_artifact_id = ?" + excludeAnnotations,
            (artifactId,),
        )
        recordPayloads = {}
        for (payload,) in snapshots:
            revision = decodeRevision(payload)
            record = renamedRevisionPayload(revision)
            if (revision.sourceFormat != row["format"] or revision.outputReference is not None
                    or recordPayloads.setdefault(revision.sourceOrdinal, record) != record):
                raise ProjectError(f"Conflicting portable source snapshot {revision.revisionId!r}.")
        if not recordPayloads:
            raise ProjectError(f"Missing portable source snapshots for artifact {artifactId!r}.")


def loadGeneratingOutput(
    connection: sqlite3.Connection,
    root: Path,
    reference: OutputReference,
    *,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> tuple[SequenceRevision, SequenceRevision | None, bool]:
    """Find the candidate output and its input revision, and check whether it can be adopted."""
    operationId = reference.operationId
    kind = operationKind(connection, operationId)
    if kind == "restriction":
        run = loadRestrictionRun(
            connection, root, operationId,
            snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
        for fragment in run.fragments:
            if fragment.outputKey == reference.outputKey:
                return fragment.revision, run.template, bool(run.cuts)
    elif kind == "pcr":
        run = loadPcrRun(
            connection, root, operationId,
            snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
        for product in run.products:
            if product.outputKey == reference.outputKey:
                return product.revision, run.template, True
    elif kind == "assembly":
        run = loadAssemblyRun(
            connection, root, operationId,
            snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
        if (
            run.status == "completed"
            and run.product is not None
            and run.outputKey == reference.outputKey
        ):
            return run.product, None, True
    else:
        raise KeyError(operationId)
    raise ProjectError(f"Missing {kind} output {reference.outputKey!r} for run {operationId!r}.")


def _verifyOutputOrigin(
    connection: sqlite3.Connection,
    root: Path,
    row: sqlite3.Row,
    named: dict[str, str],
    *,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> None:
    recordId = row["record_id"]
    revision = firstRecordRevision(connection, recordId)
    reference = OutputReference(row["operation_id"], row["output_key"])
    if revision is None or revision.outputReference != reference:
        raise ProjectError(f"Invalid output provenance for record {recordId!r}.")
    try:
        candidate, template, canAdopt = loadGeneratingOutput(
            connection, root, reference,
            snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
    except KeyError as error:
        if row["was_gap"] and recordId not in named:
            return
        raise ProjectError(f"Missing generating run for record {recordId!r}.") from error
    saved = (
        loadRevision(
            connection, root, named[recordId],
            snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
        if recordId in named
        else None
    )
    if (not matchesRecordedProduct(revision, candidate)
            or (saved is not None and (not canAdopt or not matchesRecordedProduct(
                annotationProductBase(
                    connection, root, saved,
                    snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
                ),
                revision,
            )
                or (template is not None
                    and saved.name.strip().casefold() == template.name.strip().casefold())))):
        raise ProjectError(f"Invalid output provenance for record {recordId!r}.")


def verifyStoredRuns(
    connection: sqlite3.Connection,
    root: Path,
    *,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> None:
    """Verify all stored restriction, PCR, and assembly runs, views, ancestry, and output origins."""
    version = projectHeader(connection)
    if version >= 5:
        overlap = connection.execute(
            "SELECT operation_id FROM restriction_runs JOIN pcr_runs USING (operation_id) LIMIT 1",
        ).fetchone()
        if overlap is not None:
            raise ProjectError(f"Conflicting operation ID {overlap[0]!r}.")
    if version >= 12:
        for otherTable in ("restriction_runs", "pcr_runs"):
            overlap = connection.execute(
                f"SELECT operation_id FROM assembly_runs JOIN {otherTable} USING (operation_id) LIMIT 1",
            ).fetchone()
            if overlap is not None:
                raise ProjectError(f"Conflicting operation ID {overlap[0]!r}.")
    restrictionParents = verifyRestrictionRuns(
        connection, root, snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
    )
    pcrParents = verifyPcrRuns(
        connection, root, snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
    )
    assemblyParents = verifyAssemblyRuns(
        connection, root, snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
    )
    verifyAncestry(restrictionParents | pcrParents | assemblyParents)
    if version >= 4:
        named = dict(connection.execute("SELECT record_id, revision_id FROM named_records"))
        for row in connection.execute("SELECT * FROM restriction_origins"):
            _verifyOutputOrigin(
                connection, root, row, named,
                snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
            )


def _verifySchemaObjects(connection: sqlite3.Connection) -> None:
    """Reject triggers, views, and virtual tables before any schema-level queries execute."""
    row = connection.execute(
        "SELECT type, name FROM sqlite_master "
        "WHERE type NOT IN ('table', 'index') "
        "OR (type = 'table' AND (rootpage IS NULL OR rootpage = 0)) "
        "LIMIT 1"
    ).fetchone()
    if row is not None:
        raise ProjectError(f"Unsupported project schema object ({row[0]} {row[1]!r}).")
    for tableRow in connection.execute("PRAGMA table_list"):
        if tableRow[2] != "table":
            raise ProjectError(f"Unsupported project schema object ({tableRow[2]} {tableRow[1]!r}).")


def verifyProject(
    connection: sqlite3.Connection,
    root: Path,
    *,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> None:
    """Validate SQLite references, stored revisions, preferences, and managed files in a read transaction."""
    _verifySchemaObjects(connection)
    if connection.execute("PRAGMA integrity_check").fetchone()[0] != "ok":
        raise ProjectError("Damaged project database.")
    invalidLink = connection.execute("PRAGMA foreign_key_check").fetchone()
    if invalidLink is not None:
        raise ProjectError(f"Broken project reference in {invalidLink[0]}.")
    if snapgeneSources is None:
        snapgeneSources = {}
    if snapgeneLock is None:
        snapgeneLock = threading.Lock()
    try:
        version = projectHeader(connection)
        if version >= 12:
            _verifyAssemblyTables(connection)
        if version >= 13:
            verifyTraceAttachments(connection, root)
        elif connection.execute(
            "SELECT 1 FROM sqlite_schema WHERE name = 'trace_attachments' "
            "UNION ALL SELECT 1 FROM artifacts WHERE format = 'abif' LIMIT 1"
        ).fetchone() is not None:
            raise ProjectError("Stored chromatogram evidence requires project schema version 13.")
        _verifyRevisions(connection)
        intakeKeys = _verifyIntakes(
            connection, root, snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
        _verifyRequests(connection, intakeKeys)
        verifyExportRows(connection)
        verifyStoredRuns(
            connection, root, snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
        verifyEndModificationSteps(
            connection, root, snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
        if version >= 4:
            _verifyPortableSources(connection)
        if version >= 8:
            verifyDeclaredParents(connection)
        verifyGibsonRecords(connection, version)
        verifyGibsonDesigns(connection, version)
        verifyGoldenGateRecords(connection, version)
        verifyGoldenGateDesigns(connection, version)
        if version >= 2:
            for recordId, preferredName in connection.execute(
                "SELECT record_id, preferred_name FROM records WHERE preferred_name IS NOT NULL"
            ):
                if preferredName != normalizePreferredName(preferredName):
                    raise ProjectError(f"Invalid preferred name on record {recordId!r}.")
        if version >= 7:
            for tableId, override in connection.execute(
                "SELECT table_id, override_annotated FROM record_translation_preferences",
            ):
                GeneticCodePreference(tableId, bool(override))
    except ProjectError:
        raise
    except (ValueError, TypeError, KeyError, RecursionError) as error:
        raise ProjectError(f"Invalid stored project metadata: {error}") from error
    portableJoin = ""
    ownsOriginal = "i.artifact_id IS NOT NULL"
    if projectHeader(connection) >= 4:
        portableJoin = "LEFT JOIN portable_sources p USING (artifact_id) "
        ownsOriginal += " OR p.artifact_id IS NOT NULL"
    if version >= 13:
        ownsOriginal += " OR EXISTS (SELECT 1 FROM trace_attachments t WHERE t.artifact_id = a.artifact_id)"
    orphan = connection.execute(
        "SELECT a.artifact_id FROM artifacts a LEFT JOIN intakes i USING (artifact_id) "
        f"LEFT JOIN export_requests e USING (artifact_id) {portableJoin} WHERE "
        f"(a.kind = 'original') <> ({ownsOriginal}) OR "
        "(a.kind = 'export') <> (e.artifact_id IS NOT NULL) LIMIT 1"
    ).fetchone()
    if orphan:
        raise ProjectError(f"Missing project owner for artifact: {orphan[0]}")
    for digest, byteCount in connection.execute(
        "SELECT DISTINCT sha256, byte_count FROM artifacts WHERE kind = 'export'"
    ):
        hasher = sha256()
        totalRead = 0
        try:
            with _openArtifactRead(root, digest, byteCount) as payload:
                while totalRead <= byteCount:
                    chunk = payload.read(min(65_536, byteCount - totalRead + 1))
                    if not chunk:
                        break
                    totalRead += len(chunk)
                    if totalRead > byteCount:
                        raise ProjectError(f"Corrupt managed artifact (size): {digest}")
                    hasher.update(chunk)
        except OSError as error:
            raise ProjectError(f"Unreadable managed artifact ({digest}): {error}") from error
        if totalRead != byteCount:
            raise ProjectError(f"Corrupt managed artifact (size): {digest}")
        if hasher.hexdigest() != digest:
            raise ProjectError(f"Corrupt managed artifact (SHA-256): {digest}")


def _manifest(connection: sqlite3.Connection) -> sqlite3.Cursor:
    filterClause = ""
    if projectHeader(connection) >= 4:
        filterClause = "WHERE artifact_id NOT IN (SELECT artifact_id FROM portable_sources)"
    return connection.execute(f"SELECT DISTINCT sha256, byte_count FROM artifacts {filterClause}")


def backupProject(
    repository: _ProjectRepo,
    destination: str | Path,
    *,
    openRead: Callable[[], AbstractContextManager[sqlite3.Connection]],
) -> _ProjectRepo:
    """Copy one SQLite snapshot and its immutable files to a new independent directory.

    Validate the complete staged copy before atomically publishing the directory.
    """
    target = Path(destination).absolute()
    if target.exists() or target.is_symlink():
        raise FileExistsError(f"Backup destination already exists: {target}")
    if insideProject(repository.path, target) or findContainingProject(target) is not None:
        raise ProjectError("Choose a backup destination outside any existing OpenPlasmid project.")
    with TemporaryDirectory(
        prefix=".openplasmid-backup-",
        dir=target.parent,
        ignore_cleanup_errors=(sys.platform == "win32"),
    ) as directory:
        stage = Path(directory) / "project"
        stage.mkdir()
        database = stage / DATABASE_FILENAME
        with openRead() as source, closing(sqlite3.connect(database)) as snapshot:
            snapshot.execute("PRAGMA trusted_schema = OFF")
            source.backup(snapshot)
            # Fold committed WAL pages into the standalone backup before closing it.
            snapshot.execute("PRAGMA journal_mode=DELETE")
            for digest, byteCount in _manifest(snapshot):
                artifactDirectory = stage / "artifacts"
                artifactDirectory.mkdir(exist_ok=True)
                with (
                    _openArtifactRead(repository.path, digest, byteCount) as reader,
                    (artifactDirectory / digest).open("xb") as writer,
                ):
                    totalCopied = 0
                    while totalCopied <= byteCount:
                        chunk = reader.read(min(65_536, byteCount - totalCopied + 1))
                        if not chunk:
                            break
                        totalCopied += len(chunk)
                        if totalCopied > byteCount:
                            raise ProjectError(f"Corrupt managed artifact (size): {digest}")
                        writer.write(chunk)
                    if totalCopied != byteCount:
                        raise ProjectError(f"Corrupt managed artifact (size): {digest}")
                    writer.flush()
                    syncDescriptor(writer.fileno())
        type(repository).open(stage)
        syncFilePath(database)
        artifactDirectory = stage / "artifacts"
        if artifactDirectory.exists():
            syncDirectory(artifactDirectory)
        syncDirectory(stage)
        if os.name == "nt":
            # Windows cannot replace an existing directory, and os.rename fails if target exists.
            os.rename(stage, target)
            restoreWindowsInheritedDacl(target)
        else:
            # rename(2) may replace an empty directory. Reserve the name exclusively
            # so a preexisting empty destination is preserved as well.
            target.mkdir()
            reservation = target.lstat()
            try:
                stage.replace(target)
            except OSError:
                if target.is_dir() and not target.is_symlink() and os.path.samestat(target.lstat(), reservation):
                    target.rmdir()
                raise
        syncDirectory(target.parent)
    return type(repository).open(target)
