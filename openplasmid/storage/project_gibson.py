"""Persistence for reported Gibson provenance on named revisions."""

from collections.abc import Callable
from contextlib import AbstractContextManager
from graphlib import CycleError, TopologicalSorter
import json
import sqlite3

from openplasmid.domain.gibson_record import GibsonDesignSnapshot, GibsonRecord
from openplasmid.storage.gibson_codec import decodeGibsonDesignPayload, encodeGibsonDesignPayload
from openplasmid.storage.project_core import ProjectError, projectHeader, requireSequencingReader
from openplasmid.storage.project_parents import verifyCrossTableLineageAcyclic
from openplasmid.storage.project_schema import (
    GIBSON_DESIGN_SCHEMA,
    GIBSON_DESIGN_SCHEMA_VERSION,
    GIBSON_SCHEMA,
    GIBSON_SCHEMA_VERSION,
)


def _readRecords(
    connection: sqlite3.Connection, *, revisionId: str | None = None, roots: tuple[str, ...] | None = None,
) -> dict[str, GibsonRecord]:
    if projectHeader(connection) < GIBSON_SCHEMA_VERSION:
        return {}
    prefix, where, parameters = "", "", ()
    if roots is not None:
        # UNION also terminates on damaged cyclic links, which the graph validator reports.
        prefix = (
            "WITH RECURSIVE reachable(id) AS (SELECT value FROM json_each(?) UNION "
            "SELECT p.parent_revision_id FROM gibson_record_parents p JOIN reachable ON p.revision_id = reachable.id) "
        )
        where = " WHERE g.revision_id IN (SELECT id FROM reachable)"
        parameters = (json.dumps(roots),)
    elif revisionId is not None:
        where, parameters = " WHERE g.revision_id = ?", (revisionId,)
    parentIds: dict[str, list[str]] = {}
    for childId, moleculeType in connection.execute(
        prefix + "SELECT g.revision_id, json_extract(r.payload, '$.molecule_type') FROM gibson_records g "
        "LEFT JOIN named_records n USING (revision_id) "
        "LEFT JOIN revisions r ON r.revision_id = n.revision_id AND r.record_id = n.record_id"
        + where, parameters,
    ):
        if moleculeType != "DNA" or childId in parentIds:
            raise ProjectError(f"Invalid Gibson product revision {childId!r}. Expected a named DNA revision.")
        parentIds[childId] = []
    for childId, ordinal, parentId, moleculeType in connection.execute(
        prefix + "SELECT g.revision_id, g.ordinal, g.parent_revision_id, json_extract(r.payload, '$.molecule_type') "
        "FROM gibson_record_parents g "
        "LEFT JOIN named_records n ON n.revision_id = g.parent_revision_id "
        "LEFT JOIN revisions r ON r.revision_id = n.revision_id AND r.record_id = n.record_id"
        + where + " ORDER BY g.revision_id, g.ordinal", parameters,
    ):
        if childId not in parentIds or moleculeType != "DNA":
            raise ProjectError(
                f"Invalid Gibson parent revision {parentId!r} on {childId!r}. Expected a named DNA revision."
            )
        parents = parentIds[childId]
        if type(ordinal) is not int or ordinal != len(parents):
            raise ProjectError(f"Invalid Gibson parent order on {childId!r}.")
        parents.append(parentId)
    return {childId: GibsonRecord(childId, tuple(parents)) for childId, parents in parentIds.items()}


def _verifyAcyclic(records: dict[str, GibsonRecord]) -> None:
    dependencies = {childId: record.parentRevisionIds for childId, record in records.items()}
    try:
        TopologicalSorter(dependencies).prepare()
    except CycleError as error:
        raise ProjectError("Gibson parent records would form a cycle.") from error


def verifyGibsonRecords(connection: sqlite3.Connection, version: int) -> None:
    """Check stored Gibson references and ordering when opening or backing up a project."""
    tables = {row[0] for row in connection.execute(
        "SELECT name FROM sqlite_schema WHERE type = 'table' "
        "AND name IN ('gibson_records', 'gibson_record_parents')",
    )}
    if version < GIBSON_SCHEMA_VERSION:
        if tables:
            raise ProjectError(f"Gibson records require project schema version {GIBSON_SCHEMA_VERSION}.")
        return
    if tables != {"gibson_records", "gibson_record_parents"}:
        raise ProjectError("Missing Gibson record tables.")
    _verifyAcyclic(_readRecords(connection))


def getGibsonRecord(connection: sqlite3.Connection, revisionId: str) -> GibsonRecord | None:
    """Read the record keyed by the given revision, if documented."""
    return _readRecords(connection, revisionId=revisionId).get(revisionId)


def getGibsonRecordGraph(
    connection: sqlite3.Connection, revisionIds: tuple[str, ...],
) -> dict[str, GibsonRecord]:
    """Read the Gibson records reachable from the given roots in one snapshot."""
    if not revisionIds:
        return {}
    records = _readRecords(connection, roots=revisionIds)
    reachable = {}
    pending = list(reversed(revisionIds))
    while pending:
        childId = pending.pop()
        if childId in records and childId not in reachable:
            record = records[childId]
            reachable[childId] = record
            pending.extend(reversed(record.parentRevisionIds))
    _verifyAcyclic(reachable)
    return reachable


def saveGibsonRecord(
    openWrite: Callable[[], AbstractContextManager[sqlite3.Connection]],
    record: GibsonRecord, *, expected: GibsonRecord | None,
) -> None:
    """Replace the reviewed record, accepting retries that already committed."""
    if type(record) is not GibsonRecord or (expected is not None and (
        type(expected) is not GibsonRecord or expected.revisionId != record.revisionId
    )):
        raise ProjectError("Supply Gibson records for the same product revision.")
    childId = record.revisionId
    with openWrite() as connection:
        current = getGibsonRecord(connection, childId)
        if current == record:
            connection.rollback()
            return
        if current != expected:
            raise ProjectError("The Gibson record has changed. Reload it before saving.")
        for revisionId in dict.fromkeys((childId, *record.parentRevisionIds)):
            named = connection.execute(
                "SELECT json_extract(r.payload, '$.molecule_type') "
                "FROM named_records n JOIN revisions r USING (record_id, revision_id) "
                "WHERE n.revision_id = ?", (revisionId,),
            ).fetchone()
            if named is None:
                raise KeyError(f"No named project revision {revisionId!r}.")
            if named[0] != "DNA":
                raise ProjectError(f"Gibson records require named DNA revisions ({revisionId!r}).")
        if projectHeader(connection) < GIBSON_SCHEMA_VERSION:
            requireSequencingReader(connection)
            for statement in GIBSON_SCHEMA:
                connection.execute(statement)
            connection.execute(f"PRAGMA user_version = {GIBSON_SCHEMA_VERSION}")
        connection.execute(
            "INSERT INTO gibson_records VALUES (?) ON CONFLICT (revision_id) DO NOTHING", (childId,),
        )
        connection.execute("DELETE FROM gibson_record_parents WHERE revision_id = ?", (childId,))
        connection.executemany(
            "INSERT INTO gibson_record_parents VALUES (?, ?, ?)",
            ((childId, ordinal, parentId) for ordinal, parentId in enumerate(record.parentRevisionIds)),
        )
        _verifyAcyclic(_readRecords(connection))
        verifyCrossTableLineageAcyclic(
            connection,
            errorMessage="Gibson parent records would form an ancestry cycle.",
        )


def verifyGibsonDesigns(connection: sqlite3.Connection, version: int) -> None:
    """Validate stored v15 Gibson design snapshot rows when opening or backing up a project."""
    table = connection.execute(
        "SELECT name FROM sqlite_schema WHERE type = 'table' AND name = 'gibson_designs'",
    ).fetchone()
    if version < GIBSON_DESIGN_SCHEMA_VERSION:
        if table is not None:
            raise ProjectError(
                f"Gibson design snapshots require project schema version {GIBSON_DESIGN_SCHEMA_VERSION}."
            )
        return
    if table is None:
        raise ProjectError("Missing Gibson design snapshots table.")
    for designId, productRevId, constructName, createdAt, payloadJson in connection.execute(
        "SELECT d.design_id, d.product_revision_id, d.construct_name, d.created_at, d.payload_json "
        "FROM gibson_designs d",
    ):
        named = connection.execute(
            "SELECT json_extract(r.payload, '$.molecule_type') "
            "FROM named_records n JOIN revisions r USING (record_id, revision_id) "
            "WHERE n.revision_id = ?",
            (productRevId,),
        ).fetchone()
        if named is None or named[0] != "DNA":
            raise ProjectError(
                f"Invalid Gibson design product revision {productRevId!r} on {designId!r}."
            )
        try:
            snap = decodeGibsonDesignPayload(payloadJson)
        except ValueError as error:
            raise ProjectError(f"Corrupt Gibson design snapshot {designId!r}: {error}") from error
        if (
            snap.designId != designId
            or snap.productRevisionId != productRevId
            or snap.constructName != constructName
            or snap.createdAt != createdAt
        ):
            raise ProjectError(f"Gibson design snapshot metadata mismatch on {designId!r}.")


def getGibsonDesign(connection: sqlite3.Connection, productRevisionId: str) -> GibsonDesignSnapshot | None:
    """Return the saved reconstructable Gibson design snapshot for a product revision, if any."""
    if projectHeader(connection) < GIBSON_DESIGN_SCHEMA_VERSION:
        return None
    row = connection.execute(
        "SELECT payload_json FROM gibson_designs WHERE product_revision_id = ?",
        (productRevisionId,),
    ).fetchone()
    if row is None:
        return None
    return decodeGibsonDesignPayload(row[0])


def listGibsonDesigns(connection: sqlite3.Connection) -> tuple[GibsonDesignSnapshot, ...]:
    """Return all saved Gibson design snapshots ordered newest first."""
    if projectHeader(connection) < GIBSON_DESIGN_SCHEMA_VERSION:
        return ()
    rows = connection.execute(
        "SELECT payload_json FROM gibson_designs ORDER BY created_at DESC, design_id DESC",
    ).fetchall()
    return tuple(decodeGibsonDesignPayload(row[0]) for row in rows)


def saveGibsonDesign(
    openWrite: Callable[[], AbstractContextManager[sqlite3.Connection]],
    snapshot: GibsonDesignSnapshot,
    *,
    expected: GibsonDesignSnapshot | None = None,
) -> None:
    """Persist a reconstructable Gibson design snapshot with optimistic concurrency and lazy schema v15 upgrade."""
    if type(snapshot) is not GibsonDesignSnapshot:
        raise ProjectError("Supply a valid GibsonDesignSnapshot.")
    if expected is not None and (
        type(expected) is not GibsonDesignSnapshot or expected.productRevisionId != snapshot.productRevisionId
    ):
        raise ProjectError("Supply expected Gibson designs for the same product revision.")
    payloadJson = encodeGibsonDesignPayload(snapshot)
    with openWrite() as connection:
        named = connection.execute(
            "SELECT json_extract(r.payload, '$.molecule_type') "
            "FROM named_records n JOIN revisions r USING (record_id, revision_id) "
            "WHERE n.revision_id = ?",
            (snapshot.productRevisionId,),
        ).fetchone()
        if named is None:
            raise KeyError(f"No named project revision {snapshot.productRevisionId!r}.")
        if named[0] != "DNA":
            raise ProjectError(f"Gibson designs require a named DNA product revision ({snapshot.productRevisionId!r}).")
        current = getGibsonDesign(connection, snapshot.productRevisionId)
        if current == snapshot:
            connection.rollback()
            return
        if current != expected:
            raise ProjectError("The Gibson design has changed. Reload it before saving.")
        version = projectHeader(connection)
        if version < GIBSON_SCHEMA_VERSION:
            requireSequencingReader(connection)
            for statement in GIBSON_SCHEMA:
                connection.execute(statement)
            connection.execute(f"PRAGMA user_version = {GIBSON_SCHEMA_VERSION}")
            version = GIBSON_SCHEMA_VERSION
        if version < GIBSON_DESIGN_SCHEMA_VERSION:
            for statement in GIBSON_DESIGN_SCHEMA:
                connection.execute(statement)
            connection.execute(f"PRAGMA user_version = {GIBSON_DESIGN_SCHEMA_VERSION}")
        if current is None:
            connection.execute(
                "INSERT INTO gibson_designs (design_id, product_revision_id, construct_name, created_at, payload_json) "
                "VALUES (?, ?, ?, ?, ?)",
                (
                    snapshot.designId,
                    snapshot.productRevisionId,
                    snapshot.constructName,
                    snapshot.createdAt,
                    payloadJson,
                ),
            )
        else:
            connection.execute(
                "UPDATE gibson_designs "
                "SET design_id = ?, construct_name = ?, created_at = ?, payload_json = ? "
                "WHERE product_revision_id = ?",
                (
                    snapshot.designId,
                    snapshot.constructName,
                    snapshot.createdAt,
                    payloadJson,
                    snapshot.productRevisionId,
                ),
            )
