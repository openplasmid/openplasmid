"""Persistence, cross-table cycle checks, and v16 atomic storage for Golden Gate assemblies."""

from __future__ import annotations

from collections.abc import Callable
from contextlib import AbstractContextManager
import json
import sqlite3

from openplasmid.domain.golden_gate_record import (
    GoldenGateDesignSnapshot,
    GoldenGateRecord,
    GoldenGateRecordParent,
    reconcileGoldenGateDesignLineage,
)
from openplasmid.storage.golden_gate_codec import (
    decodeGoldenGateDesignPayload,
    encodeGoldenGateDesignPayload,
)
from openplasmid.storage.project_core import ProjectError, projectHeader, requireSequencingReader
from openplasmid.storage.project_parents import verifyCrossTableLineageAcyclic
from openplasmid.storage.project_schema import (
    GIBSON_DESIGN_SCHEMA,
    GIBSON_DESIGN_SCHEMA_VERSION,
    GIBSON_SCHEMA,
    GIBSON_SCHEMA_VERSION,
    GOLDEN_GATE_SCHEMA,
    GOLDEN_GATE_SCHEMA_VERSION,
)


def _readRecords(
    connection: sqlite3.Connection,
    *,
    revisionId: str | None = None,
    roots: tuple[str, ...] | None = None,
) -> dict[str, GoldenGateRecord]:
    if projectHeader(connection) < GOLDEN_GATE_SCHEMA_VERSION:
        return {}
    prefix, where, parameters = "", "", ()
    if roots is not None:
        prefix = (
            "WITH RECURSIVE reachable(id) AS (SELECT value FROM json_each(?) UNION "
            "SELECT p.parent_revision_id FROM golden_gate_record_parents p JOIN reachable ON p.revision_id = reachable.id) "
        )
        where = " WHERE g.revision_id IN (SELECT id FROM reachable)"
        parameters = (json.dumps(roots),)
    elif revisionId is not None:
        where, parameters = " WHERE g.revision_id = ?", (revisionId,)

    parentsByChild: dict[str, list[GoldenGateRecordParent]] = {}
    for childId, moleculeType in connection.execute(
        prefix
        + "SELECT g.revision_id, json_extract(r.payload, '$.molecule_type') FROM golden_gate_records g "
        "LEFT JOIN named_records n USING (revision_id) "
        "LEFT JOIN revisions r ON r.revision_id = n.revision_id AND r.record_id = n.record_id"
        + where,
        parameters,
    ):
        if moleculeType != "DNA" or childId in parentsByChild:
            raise ProjectError(f"Invalid Golden Gate product revision {childId!r}. Expected a named DNA revision.")
        parentsByChild[childId] = []

    for childId, slotOrdinal, partRole, parentId, moleculeType in connection.execute(
        prefix
        + "SELECT g.revision_id, g.slot_ordinal, g.part_role, g.parent_revision_id, "
        "json_extract(r.payload, '$.molecule_type') "
        "FROM golden_gate_record_parents g "
        "LEFT JOIN named_records n ON n.revision_id = g.parent_revision_id "
        "LEFT JOIN revisions r ON r.revision_id = n.revision_id AND r.record_id = n.record_id"
        + where
        + " ORDER BY g.revision_id, g.slot_ordinal",
        parameters,
    ):
        if childId not in parentsByChild or moleculeType != "DNA":
            raise ProjectError(
                f"Invalid Golden Gate parent revision {parentId!r} on {childId!r}. Expected a named DNA revision."
            )
        if type(slotOrdinal) is not int or slotOrdinal < 0 or partRole not in ("backbone", "insert"):
            raise ProjectError(f"Invalid Golden Gate parent slot metadata on {childId!r}.")
        parentsByChild[childId].append(GoldenGateRecordParent(slotOrdinal, partRole, parentId))  # type: ignore[arg-type]

    return {
        childId: GoldenGateRecord(childId, tuple(parents))
        for childId, parents in parentsByChild.items()
    }


GOLDEN_GATE_CYCLE_ERROR = "Golden Gate parent lineage would form an ancestry cycle."
UNSET_EXPECTED_RECORD = object()


def _tableExists(connection: sqlite3.Connection, tableName: str) -> bool:
    return (
        connection.execute(
            "SELECT 1 FROM sqlite_schema WHERE type = 'table' AND name = ?",
            (tableName,),
        ).fetchone()
        is not None
    )


def verifyGoldenGateRecords(connection: sqlite3.Connection, version: int) -> None:
    """Check stored Golden Gate lineage records and cross-table acyclicity when opening or backing up."""
    tables = {
        row[0]
        for row in connection.execute(
            "SELECT name FROM sqlite_schema WHERE type = 'table' "
            "AND name IN ('golden_gate_records', 'golden_gate_record_parents')"
        )
    }
    if version < GOLDEN_GATE_SCHEMA_VERSION:
        if tables:
            raise ProjectError(
                f"Golden Gate records require project schema version {GOLDEN_GATE_SCHEMA_VERSION}."
            )
        return
    if tables != {"golden_gate_records", "golden_gate_record_parents"}:
        raise ProjectError("Missing Golden Gate record tables.")
    _readRecords(connection)
    verifyCrossTableLineageAcyclic(connection, errorMessage=GOLDEN_GATE_CYCLE_ERROR)


def verifyGoldenGateDesigns(connection: sqlite3.Connection, version: int) -> None:
    """Validate stored v16 Golden Gate design snapshots when opening or backing up a project."""
    table = _tableExists(connection, "golden_gate_designs")
    if version < GOLDEN_GATE_SCHEMA_VERSION:
        if table:
            raise ProjectError(
                f"Golden Gate design snapshots require project schema version {GOLDEN_GATE_SCHEMA_VERSION}."
            )
        return
    if not table:
        raise ProjectError("Missing Golden Gate design snapshots table.")
    for designId, productRevId, snapVersion, constructName, createdAt, payloadJson in connection.execute(
        "SELECT design_id, product_revision_id, snapshot_version, construct_name, created_at, payload_json "
        "FROM golden_gate_designs"
    ):
        named = connection.execute(
            "SELECT json_extract(r.payload, '$.molecule_type') "
            "FROM named_records n JOIN revisions r USING (record_id, revision_id) "
            "WHERE n.revision_id = ?",
            (productRevId,),
        ).fetchone()
        if named is None or named[0] != "DNA":
            raise ProjectError(
                f"Invalid Golden Gate design product revision {productRevId!r} on {designId!r}."
            )
        try:
            snap = decodeGoldenGateDesignPayload(payloadJson)
        except ValueError as error:
            raise ProjectError(f"Corrupt Golden Gate design snapshot {designId!r}: {error}") from error
        if (
            snap.designId != designId
            or snap.productRevisionId != productRevId
            or snap.snapshotVersion != snapVersion
            or snap.constructName != constructName
            or snap.createdAt != createdAt
        ):
            raise ProjectError(f"Golden Gate design snapshot metadata mismatch on {designId!r}.")


def ensureGoldenGateSchema(connection: sqlite3.Connection) -> None:
    """Lazily cascade project schema v9..v15 -> v16 inside an active write transaction."""
    version = projectHeader(connection)
    if version < GIBSON_SCHEMA_VERSION:
        requireSequencingReader(connection)
        if not _tableExists(connection, "gibson_records"):
            for statement in GIBSON_SCHEMA:
                connection.execute(statement)
        connection.execute(f"PRAGMA user_version = {GIBSON_SCHEMA_VERSION}")
        version = GIBSON_SCHEMA_VERSION
    if version < GIBSON_DESIGN_SCHEMA_VERSION:
        for statement in GIBSON_DESIGN_SCHEMA:
            connection.execute(statement)
        connection.execute(f"PRAGMA user_version = {GIBSON_DESIGN_SCHEMA_VERSION}")
        version = GIBSON_DESIGN_SCHEMA_VERSION
    if version < GOLDEN_GATE_SCHEMA_VERSION:
        for statement in GOLDEN_GATE_SCHEMA:
            connection.execute(statement)
        connection.execute(f"PRAGMA user_version = {GOLDEN_GATE_SCHEMA_VERSION}")


def getGoldenGateRecord(connection: sqlite3.Connection, revisionId: str) -> GoldenGateRecord | None:
    """Read the Golden Gate record keyed by `revisionId`, if documented (never bumps schema)."""
    return _readRecords(connection, revisionId=revisionId).get(revisionId)


def getGoldenGateRecordGraph(
    connection: sqlite3.Connection,
    revisionIds: tuple[str, ...],
) -> dict[str, GoldenGateRecord]:
    """Read reachable Golden Gate records from `revisionIds` in one snapshot (never bumps schema)."""
    if not revisionIds or projectHeader(connection) < GOLDEN_GATE_SCHEMA_VERSION:
        return {}
    records = _readRecords(connection, roots=revisionIds)
    reachable: dict[str, GoldenGateRecord] = {}
    pending = list(reversed(revisionIds))
    while pending:
        childId = pending.pop()
        if childId in records and childId not in reachable:
            rec = records[childId]
            reachable[childId] = rec
            pending.extend(reversed(rec.parentRevisionIds))
    verifyCrossTableLineageAcyclic(connection, errorMessage=GOLDEN_GATE_CYCLE_ERROR)
    return reachable


def getGoldenGateDesign(
    connection: sqlite3.Connection,
    productRevisionId: str,
) -> GoldenGateDesignSnapshot | None:
    """Return the saved Golden Gate design snapshot for a product revision (never bumps schema)."""
    if projectHeader(connection) < GOLDEN_GATE_SCHEMA_VERSION:
        return None
    row = connection.execute(
        "SELECT payload_json FROM golden_gate_designs WHERE product_revision_id = ?",
        (productRevisionId,),
    ).fetchone()
    if row is None:
        return None
    return decodeGoldenGateDesignPayload(row[0])


def listGoldenGateDesigns(connection: sqlite3.Connection) -> tuple[GoldenGateDesignSnapshot, ...]:
    """Return all saved Golden Gate design snapshots ordered newest first (never bumps schema)."""
    if projectHeader(connection) < GOLDEN_GATE_SCHEMA_VERSION:
        return ()
    rows = connection.execute(
        "SELECT payload_json FROM golden_gate_designs ORDER BY created_at DESC, design_id DESC"
    ).fetchall()
    return tuple(decodeGoldenGateDesignPayload(row[0]) for row in rows)


def _requireNamedDnaRevision(connection: sqlite3.Connection, revisionId: str, *, roleLabel: str) -> None:
    named = connection.execute(
        "SELECT json_extract(r.payload, '$.molecule_type') "
        "FROM named_records n JOIN revisions r USING (record_id, revision_id) "
        "WHERE n.revision_id = ?",
        (revisionId,),
    ).fetchone()
    if named is None:
        raise KeyError(f"No named project revision {revisionId!r} for {roleLabel}.")
    if named[0] != "DNA":
        raise ProjectError(f"Golden Gate {roleLabel} requires a named DNA revision ({revisionId!r}).")


def writeGoldenGateConstructOnConnection(
    connection: sqlite3.Connection,
    record: GoldenGateRecord,
    snapshot: GoldenGateDesignSnapshot | None,
    *,
    expectedRecord: GoldenGateRecord | None | object = UNSET_EXPECTED_RECORD,
    expectedSnapshotVersion: int | None = None,
) -> None:
    """Atomically write Golden Gate record + design inside an existing write transaction with optimistic concurrency."""
    if type(record) is not GoldenGateRecord:
        raise ProjectError("Supply a valid GoldenGateRecord.")
    payloadJson: str | None = None
    if snapshot is not None:
        if type(snapshot) is not GoldenGateDesignSnapshot:
            raise ProjectError("Supply a valid GoldenGateDesignSnapshot.")
        if snapshot.productRevisionId != record.revisionId:
            raise ProjectError("Golden Gate design snapshot productRevisionId must match GoldenGateRecord.revisionId.")
        payloadJson = encodeGoldenGateDesignPayload(snapshot)
    if expectedRecord is not UNSET_EXPECTED_RECORD and expectedRecord is not None:
        if type(expectedRecord) is not GoldenGateRecord or expectedRecord.revisionId != record.revisionId:
            raise ProjectError("Supply expected GoldenGateRecord for the same product revision.")

    childId = record.revisionId
    _requireNamedDnaRevision(connection, childId, roleLabel="product")
    for parent in record.parents:
        _requireNamedDnaRevision(connection, parent.parentRevisionId, roleLabel="parent")

    if snapshot is not None:
        snapshotSourceIds = tuple(dict.fromkeys(
            part.sourceRevisionId for part in snapshot.parts if part.sourceRevisionId is not None
        ))
        namedInSnapshot: set[str] = set()
        if snapshotSourceIds:
            placeholders = ",".join("?" for _ in snapshotSourceIds)
            namedInSnapshot = {
                row[0]
                for row in connection.execute(
                    f"SELECT n.revision_id FROM named_records n "
                    f"JOIN revisions r USING (record_id, revision_id) "
                    f"WHERE n.revision_id IN ({placeholders}) "
                    "AND json_extract(r.payload, '$.molecule_type') = 'DNA'",
                    snapshotSourceIds,
                )
            }
        discrepancies = reconcileGoldenGateDesignLineage(
            record, snapshot, knownRevisionIds=namedInSnapshot,
        )
        if discrepancies:
            raise ProjectError(f"Golden Gate lineage contradicts design snapshot: {discrepancies[0]}")

    currentRecord = getGoldenGateRecord(connection, childId)
    currentDesign = getGoldenGateDesign(connection, childId) if snapshot is not None else None

    if snapshot is not None:
        if currentDesign is not None and currentDesign == snapshot and currentRecord == record:
            return
        if currentDesign is None:
            if expectedSnapshotVersion is not None:
                raise ProjectError(
                    f"Golden Gate design {childId!r} no longer exists (expected version {expectedSnapshotVersion})."
                )
        else:
            if expectedSnapshotVersion is None or currentDesign.snapshotVersion != expectedSnapshotVersion:
                raise ProjectError(
                    "The Golden Gate design has changed concurrently. Reload it before saving."
                )
            if snapshot.snapshotVersion != currentDesign.snapshotVersion + 1:
                raise ProjectError(
                    f"Expected next snapshotVersion {currentDesign.snapshotVersion + 1}, got {snapshot.snapshotVersion}."
                )
        if expectedRecord is not UNSET_EXPECTED_RECORD:
            if currentRecord != expectedRecord:
                raise ProjectError("The Golden Gate record has changed. Reload it before saving.")
        elif currentDesign is None and currentRecord is not None:
            raise ProjectError("The Golden Gate record has changed. Reload it before saving.")
        elif currentDesign is not None and currentRecord != record:
            raise ProjectError(
                "The Golden Gate record has changed. Supply expectedRecord or reload before saving."
            )
    else:
        if expectedRecord is UNSET_EXPECTED_RECORD:
            raise ProjectError("Supply expectedRecord when updating Golden Gate lineage.")
        if currentRecord == record:
            return
        if currentRecord != expectedRecord:
            raise ProjectError("The Golden Gate record has changed. Reload it before saving.")

    ensureGoldenGateSchema(connection)

    connection.execute(
        "INSERT INTO golden_gate_records (revision_id) VALUES (?) ON CONFLICT (revision_id) DO NOTHING",
        (childId,),
    )
    connection.execute("DELETE FROM golden_gate_record_parents WHERE revision_id = ?", (childId,))
    connection.executemany(
        "INSERT INTO golden_gate_record_parents (revision_id, slot_ordinal, part_role, parent_revision_id) "
        "VALUES (?, ?, ?, ?)",
        (
            (childId, p.slotOrdinal, p.partRole, p.parentRevisionId)
            for p in record.parents
        ),
    )

    if snapshot is not None:
        assert payloadJson is not None
        if expectedSnapshotVersion is None:
            connection.execute(
                "INSERT INTO golden_gate_designs (design_id, product_revision_id, snapshot_version, construct_name, created_at, payload_json) "
                "VALUES (?, ?, ?, ?, ?, ?)",
                (
                    snapshot.designId,
                    snapshot.productRevisionId,
                    snapshot.snapshotVersion,
                    snapshot.constructName,
                    snapshot.createdAt,
                    payloadJson,
                ),
            )
        else:
            cursor = connection.execute(
                "UPDATE golden_gate_designs "
                "SET design_id = ?, snapshot_version = ?, construct_name = ?, created_at = ?, payload_json = ? "
                "WHERE product_revision_id = ? AND snapshot_version = ?",
                (
                    snapshot.designId,
                    snapshot.snapshotVersion,
                    snapshot.constructName,
                    snapshot.createdAt,
                    payloadJson,
                    snapshot.productRevisionId,
                    expectedSnapshotVersion,
                ),
            )
            if cursor.rowcount != 1:
                raise ProjectError("Golden Gate design update failed optimistic concurrency check.")

    _readRecords(connection)
    verifyCrossTableLineageAcyclic(connection, errorMessage=GOLDEN_GATE_CYCLE_ERROR)


def saveGoldenGateRecord(
    openWrite: Callable[[], AbstractContextManager[sqlite3.Connection]],
    record: GoldenGateRecord,
    *,
    expected: GoldenGateRecord | None,
) -> None:
    """Persist reported Golden Gate parent lineage with optimistic comparison."""
    with openWrite() as connection:
        writeGoldenGateConstructOnConnection(
            connection,
            record,
            None,
            expectedRecord=expected,
            expectedSnapshotVersion=None,
        )
