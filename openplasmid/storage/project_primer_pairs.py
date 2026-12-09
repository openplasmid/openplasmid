"""Store a project's named pairs while sharing immutable primer revisions with PCR runs."""

from collections.abc import Callable, Sequence
from contextlib import AbstractContextManager
import sqlite3

from openplasmid.domain.primers import PrimerRevision, SavedPrimerPair
from openplasmid.storage.pcr_codec import decodePrimerRevision, encodePrimerRevision
from openplasmid.storage.project_core import ProjectError, payloadChecksum, projectHeader


def unownedPrimerCondition(*, includeSavedPairs: bool) -> str:
    """Select revisions with no remaining run or library ownership in this schema."""
    tables = ("pcr_runs", "saved_primer_pairs") if includeSavedPairs else ("pcr_runs",)
    return " AND ".join(
        f"NOT EXISTS (SELECT 1 FROM {table} WHERE {role}_primer_revision_id = pcr_primer_revisions.revision_id)"
        for table in tables for role in ("forward", "reverse")
    )


def storePrimerRevision(connection: sqlite3.Connection, primer: PrimerRevision) -> None:
    """Validate and persist an immutable primer revision row."""
    try:
        payload = encodePrimerRevision(primer)
        decodePrimerRevision(payload)
    except (ValueError, TypeError, KeyError, AttributeError) as error:
        raise ProjectError(f"Invalid primer revision: {error}") from error
    fields = (payload, payloadChecksum(payload))
    row = connection.execute(
        "SELECT payload, payload_sha256 FROM pcr_primer_revisions WHERE revision_id = ?",
        (primer.revisionId,),
    ).fetchone()
    if row is None:
        connection.execute("INSERT INTO pcr_primer_revisions VALUES (?, ?, ?)", (primer.revisionId, *fields))
    elif tuple(row) != fields:
        raise ProjectError(f"Conflicting primer revision ID {primer.revisionId!r}.")


def loadPrimerRevision(connection: sqlite3.Connection, revisionId: str) -> PrimerRevision:
    """Load and checksum-verify a stored primer revision row."""
    row = connection.execute(
        "SELECT payload, payload_sha256 FROM pcr_primer_revisions WHERE revision_id = ?",
        (revisionId,),
    ).fetchone()
    if row is None or payloadChecksum(row["payload"]) != row["payload_sha256"]:
        raise ValueError(f"Missing or damaged primer revision {revisionId!r}.")
    result = decodePrimerRevision(row["payload"])
    if result.revisionId != revisionId:
        raise ValueError("Stored primer identity differs.")
    return result


def readPrimerPair(connection: sqlite3.Connection, row: sqlite3.Row) -> SavedPrimerPair:
    """Hydrate and verify a saved primer pair row."""
    try:
        pair = SavedPrimerPair(
            row["name"],
            loadPrimerRevision(connection, row["forward_primer_revision_id"]),
            loadPrimerRevision(connection, row["reverse_primer_revision_id"]),
            row["pair_id"],
        )
        if pair.name != row["name"]:
            raise ValueError("Invalid stored pair name.")
        return pair
    except (ValueError, TypeError, KeyError) as error:
        raise ProjectError(f"Invalid saved primer pair {row['pair_id']!r}: {error}") from error


def _hydrateJoinedPrimer(revisionId: str, payload: str | None, checksum: str | None) -> PrimerRevision:
    if payload is None or checksum is None or payloadChecksum(payload) != checksum:
        raise ValueError(f"Missing or damaged primer revision {revisionId!r}.")
    result = decodePrimerRevision(payload)
    if result.revisionId != revisionId:
        raise ValueError("Stored primer identity differs.")
    return result


def listStoredPrimerPairs(connection: sqlite3.Connection) -> tuple[SavedPrimerPair, ...]:
    """List active saved primer pairs in a single JOIN read query (no N+1 query storm)."""
    rows = connection.execute(
        "SELECT sp.pair_id, sp.name, sp.forward_primer_revision_id, sp.reverse_primer_revision_id, "
        "fwd.payload AS fwd_payload, fwd.payload_sha256 AS fwd_sha256, "
        "rev.payload AS rev_payload, rev.payload_sha256 AS rev_sha256 "
        "FROM saved_primer_pairs sp "
        "LEFT JOIN pcr_primer_revisions fwd ON fwd.revision_id = sp.forward_primer_revision_id "
        "LEFT JOIN pcr_primer_revisions rev ON rev.revision_id = sp.reverse_primer_revision_id "
        "WHERE sp.name IS NOT NULL ORDER BY sp.name COLLATE NOCASE, sp.pair_id"
    )
    pairs: list[SavedPrimerPair] = []
    for row in rows:
        try:
            pair = SavedPrimerPair(
                row["name"],
                _hydrateJoinedPrimer(row["forward_primer_revision_id"], row["fwd_payload"], row["fwd_sha256"]),
                _hydrateJoinedPrimer(row["reverse_primer_revision_id"], row["rev_payload"], row["rev_sha256"]),
                row["pair_id"],
            )
            if pair.name != row["name"]:
                raise ValueError("Invalid stored pair name.")
            pairs.append(pair)
        except (ValueError, TypeError, KeyError) as error:
            raise ProjectError(f"Invalid saved primer pair {row['pair_id']!r}: {error}") from error
    return tuple(pairs)


def _releasePairRevisions(connection: sqlite3.Connection, old: SavedPrimerPair) -> None:
    connection.execute(
        "DELETE FROM pcr_primer_revisions WHERE revision_id IN (?, ?) AND "
        + unownedPrimerCondition(includeSavedPairs=True),
        (old.forward.revisionId, old.reverse.revisionId),
    )


def listProjectPrimerPairs(
    openRead: Callable[[], AbstractContextManager[sqlite3.Connection]],
) -> tuple[SavedPrimerPair, ...]:
    """List active project pairs by label and identity, including duplicate labels."""
    with openRead() as connection:
        return listStoredPrimerPairs(connection) if projectHeader(connection) >= 9 else ()


def saveProjectPrimerPair(
    openWrite: Callable[..., AbstractContextManager[sqlite3.Connection]],
    pair: SavedPrimerPair,
    *,
    expected: SavedPrimerPair | None = None,
    timeout: float = 30.0,
) -> SavedPrimerPair:
    """Create or replace one pair if its reviewed contents are still current."""
    if expected is not None and expected.pairId != pair.pairId:
        raise ProjectError("The reviewed primer pair has a different identity.")
    with openWrite(timeout=timeout) as connection:
        row = connection.execute("SELECT * FROM saved_primer_pairs WHERE pair_id=?", (pair.pairId,)).fetchone()
        if row is not None and row["name"] is None:
            raise ProjectError("This primer pair was deleted. Reload the saved pairs.")
        stored = readPrimerPair(connection, row) if row is not None else None
        if stored == pair:
            connection.rollback()
            return stored
        if stored != expected:
            raise ProjectError("This primer pair changed. Reload the saved pairs before editing.")
        storePrimerRevision(connection, pair.forward)
        storePrimerRevision(connection, pair.reverse)
        connection.execute(
            "INSERT INTO saved_primer_pairs "
            "(pair_id, name, forward_primer_revision_id, reverse_primer_revision_id) "
            "VALUES (?, ?, ?, ?) ON CONFLICT(pair_id) DO UPDATE SET name=excluded.name, "
            "forward_primer_revision_id=excluded.forward_primer_revision_id, "
            "reverse_primer_revision_id=excluded.reverse_primer_revision_id",
            (pair.pairId, pair.name, pair.forward.revisionId, pair.reverse.revisionId),
        )
        if stored is not None:
            _releasePairRevisions(connection, stored)
    return pair


def saveProjectPrimerPairs(
    openWrite: Callable[..., AbstractContextManager[sqlite3.Connection]],
    pairs: Sequence[SavedPrimerPair],
    *,
    timeout: float = 30.0,
) -> tuple[SavedPrimerPair, ...]:
    """Store multiple primer pairs in one atomic write transaction, deduplicating existing entries."""
    if not pairs:
        return ()
    storedList: list[SavedPrimerPair] = []
    with openWrite(timeout=timeout) as connection:
        existing = listStoredPrimerPairs(connection) if projectHeader(connection) >= 9 else ()
        seenKeys = {
            (item.name.casefold(), item.forward.sequence.upper(), item.reverse.sequence.upper())
            for item in existing
        }
        for pair in pairs:
            key = (pair.name.casefold(), pair.forward.sequence.upper(), pair.reverse.sequence.upper())
            if key in seenKeys:
                continue
            seenKeys.add(key)
            storePrimerRevision(connection, pair.forward)
            storePrimerRevision(connection, pair.reverse)
            connection.execute(
                "INSERT INTO saved_primer_pairs "
                "(pair_id, name, forward_primer_revision_id, reverse_primer_revision_id) "
                "VALUES (?, ?, ?, ?) ON CONFLICT(pair_id) DO NOTHING",
                (pair.pairId, pair.name, pair.forward.revisionId, pair.reverse.revisionId),
            )
            storedList.append(pair)
        if not storedList:
            connection.rollback()
    return tuple(storedList)


def deleteProjectPrimerPair(
    openWrite: Callable[..., AbstractContextManager[sqlite3.Connection]],
    pair: SavedPrimerPair,
    *,
    timeout: float = 30.0,
) -> None:
    """Remove the reviewed pair, retaining any revisions used by other pairs or recorded runs."""
    with openWrite(timeout=timeout) as connection:
        row = connection.execute("SELECT * FROM saved_primer_pairs WHERE pair_id=?", (pair.pairId,)).fetchone()
        if row is None or row["name"] is None:
            connection.rollback()
            return
        if readPrimerPair(connection, row) != pair:
            raise ProjectError("This primer pair changed. Reload the saved pairs before deleting.")
        # Keep only the identity so a delayed retry cannot recreate the deleted pair.
        connection.execute(
            "UPDATE saved_primer_pairs SET name=NULL, forward_primer_revision_id=NULL, "
            "reverse_primer_revision_id=NULL WHERE pair_id=?", (pair.pairId,),
        )
        _releasePairRevisions(connection, pair)
