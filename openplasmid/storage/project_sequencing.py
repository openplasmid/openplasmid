"""Retain verified chromatograms and display placements on exact project revisions."""

from __future__ import annotations

from collections.abc import Iterator
import json
from pathlib import Path
import sqlite3
from typing import TYPE_CHECKING
from uuid import uuid4

from openplasmid.domain.chromatogram import ChromatogramTrace
from openplasmid.domain.provenance import SourceArtifact
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.domain.trace_evidence import (
    MAX_ATTACHED_TRACES, MAX_DECODED_TRACE_BYTES, MAX_TRACE_SOURCE_BYTES, TraceAttachment, TraceSource,
)
from openplasmid.domain.trace_placement import AlignedTracePlacement
from openplasmid.domain.validation import isSha256Hex
from openplasmid.operations.annotation_support import isReferenceOnlyStrand
from openplasmid.operations.chromatogram_align import reverseComplementTrace
from openplasmid.storage.codec_helpers import encodeCanonicalJson, uniqueJsonObject
from openplasmid.storage.project_core import (
    ProjectConnection, ProjectError, canonicalKey, loadStoredRevision, projectHeader, readArtifact,
    readCapturedTraces, requireSequencingReader, validateArtifact,
)

if TYPE_CHECKING:
    from openplasmid.storage.project_core import ProjectStoreProtocol


def _placementData(placement: AlignedTracePlacement) -> str:
    return encodeCanonicalJson({
        "version": 1,
        "strand": placement.strand,
        "reference_length": placement.referenceLength,
        "reference_positions": placement.referencePositions,
        "trimmed_start": placement.trimmedStart,
        "trimmed_end": placement.trimmedEnd,
        "ambiguous": placement.ambiguous,
        "circular": placement.circular,
    })


def _traceClaim(formatName: str, digest: str, traceIndex: int, payload: str) -> str:
    return canonicalKey((formatName, digest, traceIndex, payload))


def traceAttachmentClaims(attachments: tuple[TraceAttachment, ...]) -> tuple[str, ...]:
    """Fingerprint the sources and their pinned coordinate claims for a save request."""
    if type(attachments) is not tuple or len(attachments) > MAX_ATTACHED_TRACES:
        raise ProjectError(f"Trace attachments must be a tuple of at most {MAX_ATTACHED_TRACES} reads.")
    claims = {}
    for item in attachments:
        if (not isinstance(item, TraceAttachment) or not isinstance(item.source, TraceSource)
                or not isinstance(item.placement, AlignedTracePlacement)):
            raise ProjectError("Expected a measured trace and a display placement for each attachment.")
        source = item.source
        claim = _traceClaim(source.formatName, source.digest, source.traceIndex, _placementData(item.placement))
        if claims.setdefault(source.key, claim) != claim:
            raise ProjectError("Conflicting placements for the same captured chromatogram.")
    return tuple(claims.values())


def _placementChecksum(
    revision: SequenceRevision, ordinal: int, artifact: SourceArtifact, formatName: str,
    traceIndex: int, payload: str,
) -> str:
    return canonicalKey((revision.revisionId, revision.contentDigest, ordinal, artifact.artifactId,
                         artifact.filename, artifact.sha256, artifact.byteCount, formatName, traceIndex, payload))


def _validateReference(revision: SequenceRevision, placement: AlignedTracePlacement) -> None:
    if (revision.moleculeType != "DNA" or placement.referenceLength != len(revision)
            or placement.circular != (revision.topology == "circular")
            or isReferenceOnlyStrand(revision, placement.strand)):
        raise ProjectError("The trace placement differs from its pinned DNA reference.")


def _sourceTrace(
    source: TraceSource, decoded: dict[tuple[str, str], tuple[ChromatogramTrace, ...]],
) -> ChromatogramTrace:
    key = (source.formatName, source.digest)
    if key not in decoded:
        # Keep only the most recent decoded container. A container can include
        # other reads that the project did not attach.
        decoded.clear()
        try:
            decoded[key] = readCapturedTraces(source.formatName, source.raw)
        except ValueError as error:
            raise ProjectError(f"Invalid trace source {source.filename!r}: {error}") from error
    if source.traceIndex >= len(decoded[key]):
        raise ProjectError("The stored trace index is outside its captured source.")
    return decoded[key][source.traceIndex]


def _readPlacement(rawTrace: ChromatogramTrace, revision: SequenceRevision, payload: str) -> AlignedTracePlacement:
    # Allow one position per call, including commas and the null marker.
    if len(payload) > 1024 + len(rawTrace.sequence) * (max(4, len(str(len(revision)))) + 1):
        raise ProjectError("Stored trace placement exceeds the coordinate size limit.")
    try:
        value = json.loads(payload, object_pairs_hook=uniqueJsonObject)
        if type(value) is not dict or type(value["reference_positions"]) is not list:
            raise ValueError("Expected a position list in the placement document.")
        strand = value["strand"]
        trace = reverseComplementTrace(rawTrace) if strand == -1 else rawTrace
        placement = AlignedTracePlacement(
            trace, strand, value["reference_length"], tuple(value["reference_positions"]),
            value["trimmed_start"], value["trimmed_end"], value["ambiguous"], value["circular"],
        )
        if payload != _placementData(placement):
            raise ValueError("Stored trace placement document is inconsistent.")
    except (KeyError, TypeError, ValueError, RecursionError) as error:
        raise ProjectError(f"Invalid trace placement on revision {revision.revisionId!r}: {error}") from error
    _validateReference(revision, placement)
    return placement


def _traceRows(connection: sqlite3.Connection, revisionId: str) -> Iterator[sqlite3.Row]:
    return iter(connection.execute(
        "SELECT t.*, a.filename, a.sha256, a.byte_count, a.format, a.kind, "
        "EXISTS (SELECT 1 FROM portable_sources p WHERE p.artifact_id = t.artifact_id) AS is_portable "
        "FROM trace_attachments t LEFT JOIN artifacts a USING (artifact_id) "
        "WHERE t.revision_id = ? ORDER BY t.ordinal LIMIT ?", (revisionId, MAX_ATTACHED_TRACES + 1),
    ))


def loadTraceAttachments(
    connection: sqlite3.Connection, root: Path, revisionId: str,
) -> tuple[TraceAttachment, ...]:
    """Read and verify the attachment rows with their archived original bytes."""
    if projectHeader(connection) < 13:
        return ()
    rows = tuple(_traceRows(connection, revisionId))
    if not rows:
        return ()
    if len(rows) > MAX_ATTACHED_TRACES:
        raise ProjectError("Stored trace attachments exceed the per-revision read limit.")
    revision = loadStoredRevision(connection, revisionId)
    files: dict[str, bytes] = {}
    decoded: dict[tuple[str, str], tuple[ChromatogramTrace, ...]] = {}
    remainingSourceBytes = MAX_TRACE_SOURCE_BYTES
    remainingDecodedBytes = MAX_DECODED_TRACE_BYTES
    result = []
    for ordinal, row in enumerate(rows, start=1):
        artifact = SourceArtifact(row["artifact_id"], row["filename"], row["sha256"], row["byte_count"])
        validateArtifact(artifact)
        formatName, traceIndex, payload = row["format"], row["trace_index"], row["placement"]
        if (row["ordinal"] != ordinal or row["source_sha256"] != artifact.sha256
                or row["is_portable"] or row["kind"] != "original" or formatName not in ("abif", "snapgene")
                or not isinstance(payload, str)
                or row["placement_sha256"] != _placementChecksum(
                    revision, ordinal, artifact, formatName, traceIndex, payload,
                )):
            raise ProjectError(f"Inconsistent trace attachment evidence on revision {revisionId!r}.")
        if artifact.sha256 not in files:
            if artifact.byteCount > remainingSourceBytes:
                raise ProjectError("Stored trace sources exceed the per-revision byte limit.")
            files[artifact.sha256] = readArtifact(root, artifact)
            remainingSourceBytes -= artifact.byteCount
        raw = files[artifact.sha256]
        if len(raw) != artifact.byteCount:
            raise ProjectError("Inconsistent stored trace source size.")
        try:
            source = TraceSource(artifact.filename, formatName, raw, artifact.sha256, traceIndex)
        except ValueError as error:
            raise ProjectError(f"Invalid stored trace source on revision {revisionId!r}: {error}") from error
        placement = _readPlacement(_sourceTrace(source, decoded), revision, payload)
        attachment = TraceAttachment(source, placement)
        remainingDecodedBytes -= attachment.decodedSize
        if remainingDecodedBytes < 0:
            raise ProjectError("Stored traces exceed the per-revision decoded byte limit.")
        result.append(attachment)
    return tuple(result)


def verifyTraceAttachments(connection: sqlite3.Connection, root: Path) -> None:
    """Verify persisted evidence during project open and backup validation."""
    for (revisionId,) in connection.execute("SELECT DISTINCT revision_id FROM trace_attachments"):
        loadTraceAttachments(connection, root, revisionId)


def verifyTraceSaveRequest(connection: sqlite3.Connection, revisionId: str, claims: object) -> bool:
    """Check that every trace claimed by a named save still belongs to its result."""
    if (projectHeader(connection) < 13 or type(claims) is not list or not claims
            or len(claims) > MAX_ATTACHED_TRACES or not all(isSha256Hex(item) for item in claims)
            or len(set(claims)) != len(claims)):
        return False
    available = {
        _traceClaim(row["format"], row["source_sha256"], row["trace_index"], row["placement"])
        for row in _traceRows(connection, revisionId)
    }
    return available.issuperset(claims)


def _artifactForTrace(connection: sqlite3.Connection, source: TraceSource) -> SourceArtifact:
    row = connection.execute(
        "SELECT a.artifact_id FROM artifacts a WHERE a.sha256 = ? AND a.byte_count = ? "
        "AND a.filename = ? AND a.format = ? AND a.kind = 'original' "
        "AND NOT EXISTS (SELECT 1 FROM portable_sources p WHERE p.artifact_id = a.artifact_id) "
        "ORDER BY a.rowid LIMIT 1", (source.digest, len(source.raw), source.filename, source.formatName),
    ).fetchone()
    return SourceArtifact(row[0] if row is not None else str(uuid4()),
                          source.filename, source.digest, len(source.raw))


class ProjectSequencingMixin:
    """Manage read attachments alongside an immutable project revision."""

    def loadTraceAttachments(self: ProjectStoreProtocol, revisionId: str) -> tuple[TraceAttachment, ...]:
        """Return archived chromatograms and placements without accessing external originals."""
        with self._read() as connection:
            return loadTraceAttachments(connection, self.path, revisionId)

    def saveTraceAttachments(
        self: ProjectStoreProtocol, revisionId: str, attachments: tuple[TraceAttachment, ...],
    ) -> None:
        """Merge trace evidence into a saved revision in a single transaction."""
        if not traceAttachmentClaims(attachments):
            return
        with self._write() as connection:
            revision = self._loadRevision(connection, revisionId)
            self._storeTraceAttachments(connection, revision, attachments, f"traces-{canonicalKey(revisionId)}")

    def _storeTraceAttachments(
        self: ProjectStoreProtocol, connection: ProjectConnection, revision: SequenceRevision,
        attachments: tuple[TraceAttachment, ...], requestId: str, *, replay: bool = False,
    ) -> None:
        if not attachments:
            return
        restored = loadTraceAttachments(connection, self.path, revision.revisionId)
        existing = {item.source.key: item for item in restored}
        merged = existing | {item.source.key: item for item in attachments}
        sizes = {item.source.digest: len(item.source.raw) for item in merged.values()}
        if (len(merged) > MAX_ATTACHED_TRACES
                or sum(sizes.values()) > MAX_TRACE_SOURCE_BYTES):
            raise ProjectError("Trace attachments exceed the per-revision read or original-byte limit.")
        if sum(item.decodedSize for item in merged.values()) > MAX_DECODED_TRACE_BYTES:
            raise ProjectError("Trace attachments exceed the per-revision decoded byte limit.")
        decoded: dict[tuple[str, str], tuple[ChromatogramTrace, ...]] = {}
        for item in attachments:
            source, placement = item.source, item.placement
            _validateReference(revision, placement)
            known = existing.get(source.key)
            if known is not None:
                if source.formatName != known.source.formatName or placement != known.placement:
                    raise ProjectError("Conflicting evidence for the same captured chromatogram.")
                continue
            if replay:
                raise ProjectError("A saved request is missing its trace attachment evidence.")
            trace = _sourceTrace(source, decoded)
            expected = reverseComplementTrace(trace) if placement.strand == -1 else trace
            if placement.trace != expected:
                raise ProjectError("The placement trace differs from the measured calls and signals in its source.")
            requireSequencingReader(connection)
            artifact = _artifactForTrace(connection, source)
            validateArtifact(artifact)
            self._recordArtifact(connection, artifact, source.formatName, "original")
            self._preserveArtifact(
                artifact, source.raw, requestId, promotedPaths=connection.newManagedArtifacts,
            )
            ordinal = len(existing) + 1
            payload = _placementData(placement)
            checksum = _placementChecksum(revision, ordinal, artifact, source.formatName, source.traceIndex, payload)
            connection.execute(
                "INSERT INTO trace_attachments VALUES (?, ?, ?, ?, ?, ?, ?)",
                (revision.revisionId, ordinal, artifact.artifactId, source.digest, source.traceIndex, payload, checksum),
            )
            existing[source.key] = item
