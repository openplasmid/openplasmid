"""Shared exceptions, validation, checksums, and SQLite helpers for project storage."""

from __future__ import annotations

from collections.abc import Callable
from contextlib import AbstractContextManager
from dataclasses import dataclass, replace
from hashlib import sha256
import json
import os
from pathlib import Path, PurePath
import re
import sqlite3
import stat
import threading
from typing import TYPE_CHECKING, Literal, Protocol, cast
from uuid import NAMESPACE_URL, uuid5

from openplasmid.domain.chromatogram import ChromatogramTrace
from openplasmid.domain.features import SnapgeneFeatureEvidence
from openplasmid.domain.provenance import OutputReference, SourceArtifact
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.domain.trace_evidence import TraceAttachment
from openplasmid.domain.validation import isSha256Hex, isValidIdentity, parseStoredPath
from openplasmid.io.abif import readAbifBytes
from openplasmid.io.atomic_io import MAX_FILE_BYTES, SUPPORTED_SEQUENCE_FORMATS
from openplasmid.io.formats import SequenceFormat, SequenceImportResult
from openplasmid.io.snapgene import inspectSnapgeneTraces, recoverSnapgeneEvidence
from openplasmid.operations.gel import GelViewSettings
from openplasmid.storage.gel_view_codec import decodeGelView, encodeGelView
from openplasmid.storage.project_schema import (
    APPLICATION_ID,
    ARTIFACTS_V13_MIGRATION,
    ASSEMBLY_SCHEMA,
    DATABASE_FILENAME,
    PROJECT_TABLE_VERSION as PROJECT_TABLE_VERSION,
    READABLE_SCHEMA_VERSIONS,
    SCHEMA_VERSION as SCHEMA_VERSION,
    SEQUENCING_SCHEMA,
)
from openplasmid.storage.revision_codec import (
    decodeRevision,
    encodeCanonicalJson,
    encodeRevision,
    matchesRecordedProduct,
    renamedRevisionPayload as renamedRevisionPayload,
    sameRevisionSnapshot,
)

if TYPE_CHECKING:
    from openplasmid.io.digestion import SavedDigestion
    from openplasmid.operations.assembly import AssemblyRun
    from openplasmid.operations.pcr import PcrRun
    from openplasmid.operations.restriction import RestrictionDigest
    from openplasmid.storage.project_edits import AnnotationEvidence


_REQUEST_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,127}\Z")
STORAGE_DATABASE_ERROR = sqlite3.Error


class ProjectError(ValueError):
    """Report an invalid project, immutable identity conflict or invalid mutation."""


class RecordPreferenceConflict(ProjectError):
    """Another project writer changed the preference shown when editing began."""


@dataclass(frozen=True, slots=True)
class ReopenableRevision:
    """Describe one stored snapshot without hydrating its sequence or source bytes."""

    revisionId: str
    recordId: str
    name: str
    originalName: str
    preferredName: str | None
    sourceFilename: str | None
    sourceOrdinal: int | None
    isNamed: bool


class ProjectConnection(sqlite3.Connection):
    """Track managed files to remove if the current write rolls back."""

    newManagedArtifacts: list[Path]


class ProjectRepositoryProtocol(Protocol):
    """Minimal read contract for helpers that resolve revisions and recorded runs."""

    def getAnnotationHistory(self, revisionId: str) -> tuple[SequenceRevision, ...]: ...

    def getRecordedRun(
        self, operationId: str,
    ) -> RestrictionDigest | PcrRun | AssemblyRun: ...


@dataclass(frozen=True, slots=True)
class ProjectContext:
    """Shared path and SnapGene recovery cache context for storage helpers."""

    path: Path
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]]
    snapgeneLock: threading.Lock


class ProjectStoreProtocol(Protocol):
    """Static interface for ProjectRepository transactional mixins."""

    path: Path
    _snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]]
    _snapgeneSourcesLock: threading.Lock

    def _read(self) -> AbstractContextManager[sqlite3.Connection]: ...
    def _write(self, *, timeout: float = 30.0) -> AbstractContextManager[ProjectConnection]: ...
    def _loadRevision(self, connection: sqlite3.Connection, revisionId: str) -> SequenceRevision: ...
    def _storeRevision(
        self, connection: sqlite3.Connection, revision: SequenceRevision, *,
        isNamed: bool = False, isOperationOutput: bool = False, isPortableEvidence: bool = False,
    ) -> None: ...
    def _storeOutputAdoptionCandidate(
        self, connection: sqlite3.Connection, revision: SequenceRevision,
    ) -> None: ...
    def _storeArtifact(
        self, connection: ProjectConnection, artifact: SourceArtifact, raw: bytes,
        formatName: str, kind: str, requestId: str,
    ) -> None: ...
    def _registerCapture(
        self, connection: sqlite3.Connection, capture: SequenceImportResult, *,
        independent: bool = False, preserveCaptureIdentity: bool = False,
    ) -> tuple[SequenceImportResult, bool]: ...
    def _preserveArtifact(
        self, artifact: SourceArtifact, raw: bytes, requestId: str, *,
        promotedPaths: list[Path] | None = None,
    ) -> None: ...
    def _recordArtifact(
        self, connection: sqlite3.Connection, artifact: SourceArtifact, formatName: str, kind: str,
    ) -> None: ...
    def _storeTraceAttachments(
        self, connection: ProjectConnection, revision: SequenceRevision,
        attachments: tuple[TraceAttachment, ...], requestId: str, *, replay: bool = False,
    ) -> None: ...
    def _recordRequest(
        self, connection: sqlite3.Connection, requestId: str, kind: str, payload: str, resultId: str,
    ) -> None: ...
    def _validateRequestId(self, requestId: str) -> None: ...
    def _validateAnnotationEvidence(
        self, evidence: AnnotationEvidence, revision: SequenceRevision,
    ) -> None: ...
    def _storeAnnotationEvidence(
        self, connection: sqlite3.Connection, evidence: AnnotationEvidence, requestId: str,
        *, deferArtifact: bool = False,
    ) -> SequenceImportResult | None: ...
    def _findAnnotationIntake(
        self, connection: sqlite3.Connection, capture: SequenceImportResult,
    ) -> SequenceImportResult | None: ...
    def _checkedDigestion(self, digestion: SavedDigestion) -> SavedDigestion: ...
    def _storeDigestion(
        self, connection: ProjectConnection, digestion: SavedDigestion, *, updateView: bool,
    ) -> None: ...
    def _storeDigestionAnnotations(
        self, connection: ProjectConnection, digestion: SavedDigestion,
        annotations: tuple[AnnotationEvidence, ...],
    ) -> None: ...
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
    def _verifyRunInput(self, connection: sqlite3.Connection, template: SequenceRevision) -> None: ...
    def _loadGeneratingOutput(
        self, connection: sqlite3.Connection, reference: OutputReference,
    ) -> tuple[SequenceRevision, SequenceRevision | None, bool]: ...
    def _closeAncestryGap(self, connection: sqlite3.Connection, operationId: str) -> None: ...
    def _loadPcrRun(
        self, connection: sqlite3.Connection, operationId: str, *, checkCompleteness: bool = False,
    ) -> PcrRun: ...
    def _loadRestrictionRun(
        self, connection: sqlite3.Connection, operationId: str,
    ) -> RestrictionDigest: ...
    def _loadAssemblyRun(
        self, connection: sqlite3.Connection, operationId: str, *, verifyModel: bool = False,
    ) -> AssemblyRun: ...


def payloadChecksum(payload: str, *, encoding: str = "ascii") -> str:
    """Compute the SHA-256 hex digest of an encoded JSON payload."""
    return sha256(payload.encode(encoding)).hexdigest()


def canonicalKey(value: object) -> str:
    """Compute a deterministic SHA-256 key from canonical ASCII JSON."""
    return payloadChecksum(encodeCanonicalJson(value), encoding="ascii")


def isIdentity(value: object) -> bool:
    """Return whether value is a nonblank, null-free string identifier."""
    return isValidIdentity(value)


def pathValue(path: Path | None) -> str | None:
    """Convert an optional Path to its string representation."""
    return str(path) if path is not None else None


def normalizePreferredName(value: object) -> str | None:
    """Normalize an optional display preference or reject invalid types/characters."""
    if value is None:
        return None
    if not isinstance(value, str):
        raise TypeError("A preferred name must be text or None.")
    if "\x00" in value:
        raise ProjectError("A preferred name cannot contain a null character.")
    return value.strip() or None


def insideProject(root: Path, candidate: Path) -> bool:
    """Check real directory ancestry, even when the target itself does not exist."""
    resolved = candidate.resolve()
    if resolved.is_relative_to(root.resolve()):
        return True
    rootInfo = root.stat()
    for ancestor in (resolved, *resolved.parents):
        try:
            if os.path.samestat(rootInfo, ancestor.stat()):
                return True
        except OSError:
            continue
    return False


def findContainingProject(candidate: Path) -> Path | None:
    """Return any ancestor directory that already hosts a project database, checking both resolved and raw paths."""
    seen: set[Path] = set()
    roots = (candidate.resolve(strict=False), candidate.absolute())
    for start in roots:
        for ancestor in start.parents:
            if ancestor in seen:
                continue
            seen.add(ancestor)
            db = ancestor / DATABASE_FILENAME
            try:
                if db.exists() or db.is_symlink():
                    return ancestor
            except OSError:
                continue
    return None


def validateRequestId(requestId: str) -> None:
    """Ensure requestId is a safe, nonempty project staging token."""
    if type(requestId) is not str or not _REQUEST_ID.fullmatch(requestId):
        raise ProjectError("Request ID must be a safe, nonempty project staging name.")


def validateArtifact(artifact: SourceArtifact) -> None:
    """Validate immutable artifact descriptor fields and SHA-256 digest."""
    if (
        not isinstance(artifact, SourceArtifact)
        or not isIdentity(artifact.artifactId)
        or not isIdentity(artifact.filename)
        or "/" in artifact.filename
        or "\\" in artifact.filename
        or artifact.filename in (".", "..")
        or not isSha256Hex(artifact.sha256)
        or type(artifact.byteCount) is not int
        or artifact.byteCount <= 0
        or artifact.byteCount > MAX_FILE_BYTES
    ):
        raise ProjectError("Invalid artifact descriptor.")


def matchRevisionCapture(
    capture: SequenceImportResult | None,
    revision: SequenceRevision,
    *,
    exactEncoding: bool = False,
) -> bool:
    """Return whether capture holds the matching ordinal snapshot for revision."""
    if capture is None or revision.sourceArtifactId != capture.source.artifactId:
        return False
    ordinal = revision.sourceOrdinal
    if type(ordinal) is not int or not 1 <= ordinal <= len(capture.records):
        return False
    captured = capture.records[ordinal - 1]
    if exactEncoding:
        return checkedEncoding(captured) == checkedEncoding(revision)
    return sameRevisionSnapshot(captured, revision)


def verifyArtifactBytes(artifact: SourceArtifact, raw: bytes) -> None:
    """Verify raw bytes match the artifact descriptor's size and SHA-256."""
    try:
        artifact.verifyCapture(raw)
    except ValueError as error:
        raise ProjectError(str(error)) from error


def readArtifact(root: Path, artifact: SourceArtifact) -> bytes:
    """Read and verify a managed artifact file from the project artifacts directory."""
    validateArtifact(artifact)
    directory = root / "artifacts"
    if directory.is_symlink():
        raise ProjectError(f"Managed artifact directory is a symbolic link: {directory}.")
    return readArtifactFile(directory / artifact.sha256, artifact)


def readArtifactFile(path: Path, artifact: SourceArtifact) -> bytes:
    """Read and verify an explicit regular artifact file path."""
    if artifact.byteCount <= 0 or artifact.byteCount > MAX_FILE_BYTES:
        raise ProjectError("Invalid artifact descriptor.")
    if path.is_symlink():
        raise ProjectError(f"Managed artifact {artifact.artifactId} must be a regular file.")
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        descriptor = os.open(path, flags)
    except OSError as error:
        raise ProjectError(
            f"Missing or unreadable managed artifact {artifact.artifactId} ({artifact.sha256})."
        ) from error
    try:
        info = os.fstat(descriptor)
        if not stat.S_ISREG(info.st_mode):
            raise ProjectError(f"Managed artifact {artifact.artifactId} must be a regular file.")
        if info.st_size != artifact.byteCount:
            raise ProjectError(
                f"Managed artifact {artifact.artifactId} size ({info.st_size}) "
                f"does not match recorded byte count ({artifact.byteCount})."
            )
        with os.fdopen(descriptor, "rb") as handle:
            descriptor = -1
            raw = handle.read(artifact.byteCount + 1)
    except OSError as error:
        raise ProjectError(
            f"Missing or unreadable managed artifact {artifact.artifactId} ({artifact.sha256})."
        ) from error
    finally:
        if descriptor >= 0:
            try:
                os.close(descriptor)
            except OSError:
                pass
    verifyArtifactBytes(artifact, raw)
    return raw


def loadArtifact(connection: sqlite3.Connection, artifactId: str) -> SourceArtifact:
    """Load an artifact descriptor row by ID or raise KeyError."""
    row = connection.execute(
        "SELECT filename, sha256, byte_count FROM artifacts WHERE artifact_id = ?", (artifactId,),
    ).fetchone()
    if row is None:
        raise KeyError(artifactId)
    return SourceArtifact(artifactId, row["filename"], row["sha256"], row["byte_count"])


def matchKey(capture: SequenceImportResult) -> str:
    """Compute the content-and-origin intake deduplication key for a capture."""
    snapshots = []
    for revision in capture.records:
        content = json.loads(encodeRevision(revision))
        for field in ("source_artifact_id", "source_path", "record_id", "revision_id", "feature_ids"):
            del content[field]
        snapshots.append(canonicalKey(content))
    return canonicalKey((
        pathValue(capture.sourceOrigin), capture.source.sha256, capture.formatName,
        capture.interpretation, snapshots,
    ))


def captureKey(capture: SequenceImportResult) -> str:
    """Compute the exact capture key including source identities and warnings."""
    return canonicalKey((
        pathValue(capture.sourceOrigin),
        capture.source.sha256, capture.formatName, capture.interpretation, capture.biopythonVersion,
        capture.source.artifactId, capture.source.filename,
        pathValue(capture.sourcePath), capture.warnings,
        [payloadChecksum(encodeRevision(revision), encoding="utf-8") for revision in capture.records],
    ))


def captureRequestKey(capture: SequenceImportResult) -> str:
    """Compute the idempotent request key for an intake capture."""
    # A parser upgrade or new warning can leave the interpreted content unchanged.
    # The original occurrence still retains its exact version and warnings.
    return canonicalKey((matchKey(capture), capture.source.filename))


def checkedEncoding(revision: SequenceRevision) -> str:
    """Encode a revision and confirm round-trip feature projection consistency."""
    if not isinstance(revision, SequenceRevision):
        raise TypeError("Expected a sequence revision.")
    if not isIdentity(revision.recordId) or not isIdentity(revision.revisionId):
        raise ProjectError("Invalid record or revision ID.")
    try:
        payload = encodeRevision(revision)
        hydrated = decodeRevision(payload)
    except ValueError as error:
        raise ProjectError(str(error)) from error
    if not revision.sameStoredFeatureProjections(hydrated):
        raise ProjectError(f"Inconsistent feature projections on revision {revision.revisionId!r}.")
    return payload


def decodeStoredRevision(
    row: sqlite3.Row, *, requestedRevisionId: str | None = None,
) -> SequenceRevision:
    """Hydrate a stored revision row and verify indexed columns match its payload."""
    revision = decodeRevision(row["payload"])
    if requestedRevisionId is not None and revision.revisionId != requestedRevisionId:
        raise ProjectError(
            f"Stored snapshot does not match requested revision ID {requestedRevisionId!r}."
        )
    metadata = {
        "revision_id": revision.revisionId,
        "record_id": revision.recordId,
        "source_artifact_id": revision.sourceArtifactId,
        "source_ordinal": revision.sourceOrdinal,
        "content_digest": revision.contentDigest,
    }
    conflicts = ", ".join(field for field, value in metadata.items() if row[field] != value)
    if conflicts:
        raise ProjectError(f"Inconsistent stored revision: {row['revision_id']} ({conflicts}).")
    return revision


def loadStoredRevision(connection: sqlite3.Connection, revisionId: str) -> SequenceRevision:
    """Load and verify the raw stored revision row without SnapGene recovery."""
    row = connection.execute(
        "SELECT * FROM revisions WHERE revision_id = ?", (revisionId,),
    ).fetchone()
    if row is None:
        raise KeyError(revisionId)
    return decodeStoredRevision(row, requestedRevisionId=revisionId)


def loadAnnotationStep(connection: sqlite3.Connection, revisionId: str) -> sqlite3.Row | None:
    """Load the direct parent_revision_id and is_name_only row for revisionId, if present."""
    return connection.execute(
        "SELECT parent_revision_id, is_name_only FROM annotation_steps WHERE child_revision_id = ?",
        (revisionId,),
    ).fetchone()


def hasEndModificationTable(connection: sqlite3.Connection) -> bool:
    """Return whether the optional end_modification_steps table exists in this database."""
    return (
        connection.execute(
            "SELECT 1 FROM sqlite_schema WHERE type = 'table' AND name = 'end_modification_steps'",
        ).fetchone()
        is not None
    )


def loadEndModificationStep(connection: sqlite3.Connection, revisionId: str) -> sqlite3.Row | None:
    """Load the parent_revision_id, modification_kind, and retained bounds for revisionId, if present."""
    if not hasEndModificationTable(connection):
        return None
    return connection.execute(
        "SELECT parent_revision_id, modification_kind, retained_start, retained_end "
        "FROM end_modification_steps WHERE child_revision_id = ?",
        (revisionId,),
    ).fetchone()


def storedFeatureStrands(revision: SequenceRevision, featureIds: set[str]) -> dict[str, int | None]:
    """Return stored location strands keyed by featureId for the requested featureIds."""
    return {
        view.featureId: feature.location.strand
        for feature, view in zip(revision.toSeqRecord().features, revision.features, strict=True)
        if view.featureId in featureIds and feature.location is not None
    }


def reviewSnapgene(
    connection: sqlite3.Connection,
    root: Path,
    revision: SequenceRevision,
    raw: bytes | None = None,
    *,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> SequenceRevision:
    """Attach recovered SnapGene direction evidence when legacy features are present."""
    if not revision.hasLegacySnapgeneFeatures or revision.sourceArtifactId is None:
        return revision
    artifactId = revision.sourceArtifactId
    source = None
    if snapgeneSources is not None:
        if snapgeneLock is not None:
            with snapgeneLock:
                source = snapgeneSources.get(artifactId)
        else:
            source = snapgeneSources.get(artifactId)
    if source is None:
        intake = connection.execute(
            "SELECT revision_id FROM intake_revisions WHERE artifact_id = ? AND source_ordinal = ?",
            (artifactId, revision.sourceOrdinal),
        ).fetchone()
        source = {}
        if intake is not None:
            intakeRevision = loadStoredRevision(connection, intake[0])
            readFromArchive = raw is None
            if readFromArchive:
                raw = readArtifact(root, loadArtifact(connection, artifactId))
            source = recoverSnapgeneEvidence(raw, intakeRevision)
            if readFromArchive and snapgeneSources is not None:
                if snapgeneLock is not None:
                    with snapgeneLock:
                        source = snapgeneSources.setdefault(artifactId, source)
                else:
                    source = snapgeneSources.setdefault(artifactId, source)

    legacyIds = {f.featureId for f in revision.features if f.snapgeneDirection == "legacy unverified"}
    evidence = {key: source[key] for key in legacyIds & source.keys()}
    if projectHeader(connection) >= 6:
        # A historical user can assign the opposite strand and later switch back.
        # Only a recorded strand transition establishes such an assignment.
        step = loadAnnotationStep(connection, revision.revisionId)
        if step is not None:
            currentStrands = initialStrands = storedFeatureStrands(revision, legacyIds)
            seen = {revision.revisionId}
            while step is not None:
                parentId = step[0]
                if parentId in seen:
                    raise ProjectError(f"Annotation history contains a cycle at {parentId!r}.")
                seen.add(parentId)
                parent = loadStoredRevision(connection, parentId)
                parentStrands = storedFeatureStrands(parent, legacyIds)
                for key in parentStrands.keys() & currentStrands.keys() & initialStrands.keys():
                    if parentStrands[key] != currentStrands[key]:
                        previous = evidence.get(key, SnapgeneFeatureEvidence("legacy unverified", None))
                        evidence[key] = replace(previous, strand=initialStrands[key], assigned=True)
                currentStrands = parentStrands
                step = loadAnnotationStep(connection, parent.revisionId)
    return revision.withSnapgeneEvidence(evidence)


def loadRevision(
    connection: sqlite3.Connection,
    root: Path,
    revisionId: str,
    *,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> SequenceRevision:
    """Load a stored revision and recover any legacy SnapGene direction evidence."""
    revision = loadStoredRevision(connection, revisionId)
    return reviewSnapgene(
        connection, root, revision,
        snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
    )


def firstRecordRevision(connection: sqlite3.Connection, recordId: str) -> SequenceRevision | None:
    """Load the earliest stored revision for recordId, or None if absent."""
    row = connection.execute(
        "SELECT * FROM revisions WHERE record_id = ? ORDER BY rowid LIMIT 1", (recordId,),
    ).fetchone()
    return decodeStoredRevision(row) if row is not None else None


def annotationProductBase(
    connection: sqlite3.Connection,
    root: Path,
    revision: SequenceRevision,
    *,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> SequenceRevision:
    """Resolve changes made before a product's first save within that product record."""
    if projectHeader(connection) < 6:
        return revision
    seen = {revision.revisionId}
    while (step := loadAnnotationStep(connection, revision.revisionId)) is not None:
        parentId = step[0]
        if parentId in seen:
            raise ProjectError(f"Annotation history contains a cycle at {parentId!r}.")
        seen.add(parentId)
        parent = loadRevision(
            connection, root, parentId, snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
        if parent.recordId != revision.recordId:
            break
        revision = parent
    return revision


def loadIntake(
    connection: sqlite3.Connection,
    root: Path,
    artifactId: str,
    *,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> SequenceImportResult:
    """Load an intake capture and its verified source bytes from connection and root."""
    row = connection.execute(
        "SELECT i.*, a.format FROM intakes AS i JOIN artifacts AS a USING (artifact_id) "
        "WHERE i.artifact_id = ?", (artifactId,),
    ).fetchone()
    if row is None:
        raise KeyError(artifactId)
    records = tuple(decodeStoredRevision(item) for item in connection.execute(
        "SELECT r.* FROM intake_revisions AS i JOIN revisions AS r USING (revision_id) "
        "WHERE i.artifact_id = ? ORDER BY i.source_ordinal", (artifactId,),
    ))
    source = loadArtifact(connection, artifactId)
    raw = readArtifact(root, source)
    records = tuple(
        reviewSnapgene(
            connection, root, revision, raw,
            snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
        for revision in records
    )
    return SequenceImportResult(
        records=records, source=source,
        sourcePath=parseStoredPath(row["source_path"]) if row["source_path"] is not None else None,
        warnings=tuple(json.loads(row["warnings"])), biopythonVersion=row["biopython_version"],
        formatName=cast(SequenceFormat, row["format"]), captureBytes=raw,
        sourceOrigin=parseStoredPath(row["source_origin"]) if row["source_origin"] is not None else None,
        interpretation=row["interpretation"],
        traces=readCapturedTraces(row["format"], raw),
    )


def readCapturedTraces(formatName: str, raw: bytes) -> tuple[ChromatogramTrace, ...]:
    """Recover measured trace data from a verified capture without placing it."""
    if formatName == "abif":
        return (readAbifBytes(raw),)
    if formatName == "snapgene":
        return inspectSnapgeneTraces(raw)
    return ()


def hasPortableSource(connection: sqlite3.Connection, artifactId: str) -> bool:
    """Return whether artifactId is registered as a portable digestion source."""
    return projectHeader(connection) >= 4 and connection.execute(
        "SELECT 1 FROM portable_sources WHERE artifact_id = ?", (artifactId,),
    ).fetchone() is not None


def operationKind(connection: sqlite3.Connection, operationId: str) -> str | None:
    """Look up an operation ID across the tables for each analysis type."""
    version = projectHeader(connection)
    matches = []
    if version >= 3 and connection.execute(
        "SELECT 1 FROM restriction_runs WHERE operation_id = ?", (operationId,),
    ).fetchone() is not None:
        matches.append("restriction")
    if version >= 5 and connection.execute(
        "SELECT 1 FROM pcr_runs WHERE operation_id = ?", (operationId,),
    ).fetchone() is not None:
        matches.append("pcr")
    if version >= 12 and connection.execute(
        "SELECT 1 FROM assembly_runs WHERE operation_id = ?", (operationId,),
    ).fetchone() is not None:
        matches.append("assembly")
    if len(matches) > 1:
        raise ProjectError(f"Conflicting operation ID {operationId!r}.")
    return matches[0] if matches else None


def loadOutputOrigin(connection: sqlite3.Connection, recordId: str) -> sqlite3.Row | None:
    """Load the provenance origin row for a product record ID, if any."""
    return connection.execute(
        "SELECT * FROM restriction_origins WHERE record_id = ?", (recordId,),
    ).fetchone()


def verifyRunInput(
    connection: sqlite3.Connection,
    root: Path,
    template: SequenceRevision,
    *,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> None:
    """Verify that a run input's output reference matches its stored generating run."""
    reference = template.outputReference
    if reference is None:
        return
    kind = operationKind(connection, reference.operationId)
    if kind is None:
        if projectHeader(connection) >= 4:
            origin = loadOutputOrigin(connection, template.recordId)
            if (origin is not None and origin["was_gap"]
                    and (origin["operation_id"], origin["output_key"])
                    == (reference.operationId, reference.outputKey)):
                return
        raise ProjectError(
            "Register the generating restriction run or PCR run (or assembly run) before using its output."
        )
    row = connection.execute(
        f"SELECT revision_id FROM {kind}_outputs WHERE operation_id = ? AND output_key = ?",
        (reference.operationId, reference.outputKey),
    ).fetchone()
    if row is None or not matchesRecordedProduct(
        template,
        loadRevision(connection, root, row[0], snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock),
    ):
        raise ProjectError(f"Invalid generating output for source {template.revisionId!r}.")


def validateCapture(capture: SequenceImportResult) -> None:
    """Validate an import capture's artifact, bytes, format metadata, and ordered revisions."""
    if not isinstance(capture, SequenceImportResult):
        raise TypeError("Expected a sequence import capture.")
    validateArtifact(capture.source)
    verifyArtifactBytes(capture.source, capture.captureBytes)
    if (
        capture.formatName not in SUPPORTED_SEQUENCE_FORMATS
        or not isIdentity(capture.biopythonVersion)
        or capture.interpretation not in (
            "automatic", "declared", "chosen:DNA", "chosen:RNA", "chosen:protein",
        )
        or type(capture.warnings) is not tuple
        or any(type(warning) is not str for warning in capture.warnings)
        or type(capture.records) is not tuple
        or not capture.records
        or (capture.sourceOrigin is None) != (capture.sourcePath is None)
        or any(path is not None and (not isinstance(path, PurePath) or not path.is_absolute())
               for path in (capture.sourceOrigin, capture.sourcePath))
    ):
        raise ProjectError("Invalid import capture metadata.")
    if capture.sourceOrigin is not None and capture.sourceOrigin.name != capture.source.filename:
        raise ProjectError("Captured filename differs from the declared source origin.")
    if (
        capture.formatName in ("genbank", "snapgene", "abif") and capture.interpretation != "declared"
        or capture.formatName == "fasta" and capture.interpretation == "declared"
        or capture.formatName == "text" and not capture.interpretation.startswith("chosen:")
        or capture.sourceOrigin is None and capture.formatName != "text"
        or capture.formatName in ("snapgene", "text", "abif") and len(capture.records) != 1
        or type(capture.traces) is not tuple
    ):
        raise ProjectError("Import interpretation and format are inconsistent.")
    recordIds, revisionIds, featureIds = set(), set(), set()
    for ordinal, revision in enumerate(capture.records, start=1):
        if (
            not isinstance(revision, SequenceRevision)
            or revision.sourceArtifactId != capture.source.artifactId
            or revision.outputReference is not None
            or type(revision.sourceOrdinal) is not int
            or revision.sourceOrdinal != ordinal
            or revision.sourceFormat != capture.formatName
            or revision.sourcePath != capture.sourcePath
            or capture.interpretation.startswith("chosen:")
            and capture.interpretation != f"chosen:{revision.moleculeType}"
            or not isIdentity(revision.recordId)
            or not isIdentity(revision.revisionId)
            or revision.recordId in recordIds
            or revision.revisionId in revisionIds
        ):
            raise ProjectError(f"Inconsistent imported record at ordinal {ordinal}.")
        checkedEncoding(revision)
        recordIds.add(revision.recordId)
        revisionIds.add(revision.revisionId)
        for feature in revision.features:
            if not isIdentity(feature.featureId) or feature.featureId in featureIds:
                raise ProjectError(f"Conflicting imported feature ID {feature.featureId!r}.")
            featureIds.add(feature.featureId)

    if capture.traces or capture.formatName == "abif":
        try:
            traces = readCapturedTraces(capture.formatName, capture.captureBytes)
        except ValueError as error:
            raise ProjectError(f"Invalid captured chromatogram: {error}") from error
        if capture.traces and capture.traces != traces:
            raise ProjectError("Imported chromatograms differ from the captured source bytes.")
        if capture.formatName == "abif" and (
            capture.records[0].moleculeType != "DNA" or capture.records[0].sequence != traces[0].sequence
        ):
            raise ProjectError("Imported base calls differ from the captured ABIF source.")


def independentProduct(
    revision: SequenceRevision, requestId: str, *, kind: str = "restriction",
) -> SequenceRevision:
    """Derive deterministic independent record/revision/feature IDs for an adopted product."""
    reference = revision.outputReference
    assert reference is not None
    # The save request always describes the same candidate across retries.
    namespace = uuid5(
        NAMESPACE_URL,
        encodeCanonicalJson((f"vibeGene {kind} copy", reference.operationId, reference.outputKey, requestId)),
    )
    record = revision.toSeqRecord()
    if revision.moleculeDeclaration is None:
        del record.annotations["molecule_type"]
    return SequenceRevision.fromStoredRecord(
        record,
        moleculeType=revision.moleculeType,
        recordId=str(uuid5(namespace, "record")),
        revisionId=str(uuid5(namespace, "revision")),
        featureIds=tuple(str(uuid5(namespace, item.featureId)) for item in revision.features),
        duplexGeometry=revision.duplexGeometry,
        outputReference=reference,
        methylation=revision.methylation,
    )


def projectHeader(
    connection: sqlite3.Connection,
    *,
    readableVersions: tuple[int, ...] = READABLE_SCHEMA_VERSIONS,
) -> int:
    """Verify the SQLite application signature and return the supported user_version."""
    if connection.execute("PRAGMA application_id").fetchone()[0] != APPLICATION_ID:
        raise ProjectError("Invalid OpenPlasmid project signature.")
    version = connection.execute("PRAGMA user_version").fetchone()[0]
    if version not in readableVersions:
        raise ProjectError(f"Unsupported OpenPlasmid project schema version {version}.")
    return version


def requireCdsProjectionReader(connection: sqlite3.Connection) -> None:
    """Gate a v6 run or a standalone revision containing its CDS evidence before commit."""
    if projectHeader(connection) < 10:
        connection.execute("PRAGMA user_version = 10")


def requireCatalogueDigestReader(connection: sqlite3.Connection) -> None:
    """Protect a project containing catalogue-wide digests from earlier readers."""
    if projectHeader(connection) < 11:
        connection.execute("PRAGMA user_version = 11")


def requireAssemblyReader(connection: sqlite3.Connection) -> None:
    """Create assembly tables if absent and gate the project for v12 readers before commit."""
    if projectHeader(connection) < 12:
        for statement in ASSEMBLY_SCHEMA:
            connection.execute(statement)
        connection.execute("PRAGMA user_version = 12")


def requireSequencingReader(connection: sqlite3.Connection) -> None:
    """Upgrade the artifact format constraint and trace tables inside the current write."""
    if projectHeader(connection) >= 13:
        return
    requireAssemblyReader(connection)
    # The old parent table is briefly absent. Keep all child table definitions
    # and their keys intact, then verify every reference before clearing deferral.
    connection.execute("PRAGMA defer_foreign_keys = ON")
    for statement in (*ARTIFACTS_V13_MIGRATION, *SEQUENCING_SCHEMA):
        connection.execute(statement)
    invalidLink = connection.execute("PRAGMA foreign_key_check").fetchone()
    if invalidLink is not None:
        raise ProjectError(f"Could not validate upgraded trace and artifact references in {invalidLink[0]}.")
    connection.execute("PRAGMA defer_foreign_keys = OFF")
    connection.execute("PRAGMA user_version = 13")


def loadOperationOutputs(
    connection: sqlite3.Connection,
    root: Path,
    table: Literal["restriction_outputs", "pcr_outputs", "assembly_outputs"],
    operationId: str,
    *,
    label: str,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> tuple[tuple[str, SequenceRevision], ...]:
    """Load and verify ordinal-ordered output revisions for a recorded operation."""
    rows = connection.execute(
        f"SELECT output_key, revision_id, output_ordinal FROM {table} "
        "WHERE operation_id = ? ORDER BY output_ordinal",
        (operationId,),
    )
    outputs: list[tuple[str, SequenceRevision]] = []
    for ordinal, row in enumerate(rows, start=1):
        if row["output_ordinal"] != ordinal:
            raise ValueError(f"Invalid {label} output order.")
        outputs.append((
            row["output_key"],
            loadRevision(
                connection, root, row["revision_id"],
                snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
            ),
        ))
    return tuple(outputs)


def loadGelView(
    connection: sqlite3.Connection,
    table: Literal["restriction_views", "pcr_views"],
    operationId: str,
    *,
    validate: Callable[[GelViewSettings], None],
    errorLabel: str,
) -> GelViewSettings | None:
    """Load, checksum-verify, decode, and validate a stored gel view row."""
    row = connection.execute(
        f"SELECT payload, payload_sha256 FROM {table} WHERE operation_id = ?",
        (operationId,),
    ).fetchone()
    if row is None:
        return None
    try:
        payload = row["payload"]
        if payloadChecksum(payload) != row["payload_sha256"]:
            raise ValueError(f"Stored {errorLabel} checksum differs.")
        view = decodeGelView(payload)
        validate(view)
        return view
    except (ValueError, AttributeError) as error:
        raise ProjectError(f"Invalid {errorLabel} for run {operationId!r}: {error}") from error


def storeGelView(
    connection: sqlite3.Connection,
    table: Literal["restriction_views", "pcr_views"],
    operationId: str,
    view: GelViewSettings,
    *,
    validate: Callable[[GelViewSettings], None],
    errorLabel: str,
    updateExisting: bool = True,
) -> None:
    """Encode, validate, and upsert a gel view row with its SHA-256 checksum."""
    try:
        payload = encodeGelView(view)
        validate(decodeGelView(payload))
    except (ValueError, TypeError, AttributeError) as error:
        raise ProjectError(f"Invalid {errorLabel}: {error}") from error
    connection.execute(
        f"INSERT INTO {table} VALUES (?, ?, ?) ON CONFLICT (operation_id) "
        f"DO UPDATE SET payload = excluded.payload, payload_sha256 = excluded.payload_sha256 "
        f"WHERE ? AND ({table}.payload <> excluded.payload "
        f"OR {table}.payload_sha256 <> excluded.payload_sha256)",
        (operationId, payload, payloadChecksum(payload), updateExisting),
    )
