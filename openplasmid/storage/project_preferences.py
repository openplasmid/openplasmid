"""Persist and read per-record display names and genetic code preferences."""

from collections.abc import Callable, Iterable, Mapping
from contextlib import AbstractContextManager
import sqlite3

from openplasmid.io.formats import SequenceImportResult
from openplasmid.operations.conversion import DEFAULT_GENETIC_CODE, GeneticCodePreference
from openplasmid.storage.project_core import (
    ProjectError,
    RecordPreferenceConflict,
    normalizePreferredName,
    projectHeader,
)


_IN_CLAUSE_CHUNK = 250


def readGeneticCodePreference(
    connection: sqlite3.Connection, recordId: str,
) -> GeneticCodePreference:
    """Read one record's genetic code preference inside an open transaction."""
    row = connection.execute(
        "SELECT table_id, override_annotated FROM record_translation_preferences "
        "WHERE record_id = ?", (recordId,),
    ).fetchone()
    return GeneticCodePreference(row[0], bool(row[1])) if row else DEFAULT_GENETIC_CODE


def checkGeneticCodePreference(preference: GeneticCodePreference) -> None:
    """Validate that a genetic code preference can be serialized to SQLite."""
    if not isinstance(preference, GeneticCodePreference):
        raise ProjectError("Expected a genetic code preference.")
    if preference.tableId is not None and preference.tableId > (1 << 63) - 1:
        raise ProjectError("The genetic code ID is too large to store.")


def checkIntakeGeneticCodePreferences(
    capture: SequenceImportResult | None,
    preferences: Mapping[int, GeneticCodePreference] | None,
) -> dict[int, GeneticCodePreference]:
    """Validate intake ordinal genetic code preferences against a capture."""
    checked = dict(preferences or {})
    for ordinal, preference in checked.items():
        if capture is None or type(ordinal) is not int or not 1 <= ordinal <= len(capture.records):
            raise ProjectError("A genetic code preference does not identify a captured record.")
        checkGeneticCodePreference(preference)
    return checked


def encodeIntakePreferences(preferences: Mapping[int, GeneticCodePreference]) -> list[tuple]:
    """Encode ordinal genetic code preferences deterministically for request hashes."""
    return [
        (ordinal, preference.tableId, preference.overrideAnnotated)
        for ordinal, preference in sorted(preferences.items())
    ]


def storeGeneticCodePreference(
    connection: sqlite3.Connection, recordId: str, preference: GeneticCodePreference,
) -> None:
    """Persist or clear one record's genetic code preference row."""
    if connection.execute(
        "SELECT 1 FROM records WHERE record_id = ?", (recordId,),
    ).fetchone() is None:
        raise KeyError(recordId)
    if preference.tableId is None:
        connection.execute(
            "DELETE FROM record_translation_preferences WHERE record_id = ?", (recordId,),
        )
    else:
        connection.execute(
            "INSERT INTO record_translation_preferences (record_id, table_id, override_annotated) "
            "VALUES (?, ?, ?) ON CONFLICT (record_id) DO UPDATE SET "
            "table_id = excluded.table_id, override_annotated = excluded.override_annotated",
            (recordId, preference.tableId, preference.overrideAnnotated),
        )


def storeIntakeGeneticCodePreferences(
    connection: sqlite3.Connection,
    capture: SequenceImportResult | None,
    preferences: Mapping[int, GeneticCodePreference],
) -> None:
    """Persist validated genetic code preferences for a newly registered intake."""
    if capture is not None:
        for ordinal, preference in preferences.items():
            storeGeneticCodePreference(
                connection, capture.records[ordinal - 1].recordId, preference,
            )


def storePreferredName(
    connection: sqlite3.Connection, recordId: str, preferredName: str | None,
) -> None:
    """Update the persisted display name preference for a stored record."""
    updated = connection.execute(
        "UPDATE records SET preferred_name = ? WHERE record_id = ?", (preferredName, recordId),
    )
    if not updated.rowcount:
        raise KeyError(recordId)


def readPreferredName(connection: sqlite3.Connection, recordId: str) -> str | None:
    """Read one record's preferred display name inside an open transaction."""
    if projectHeader(connection) == 1:
        return None
    row = connection.execute(
        "SELECT preferred_name FROM records WHERE record_id = ?", (recordId,),
    ).fetchone()
    return row["preferred_name"] if row is not None else None


def readRecordPreferences(
    connection: sqlite3.Connection, recordId: str,
) -> tuple[str | None, GeneticCodePreference]:
    """Read preferred name and genetic code preference in one transaction."""
    version = projectHeader(connection)
    preferredName = readPreferredName(connection, recordId) if version >= 2 else None
    codePreference = (
        readGeneticCodePreference(connection, recordId) if version >= 7 else DEFAULT_GENETIC_CODE
    )
    return preferredName, codePreference


def readRecordPreferencesBatch(
    connection: sqlite3.Connection, recordIds: Iterable[str],
) -> dict[str, tuple[str | None, GeneticCodePreference]]:
    """Read preferred name and genetic code preferences for many record IDs in chunked SQL."""
    ids = tuple(dict.fromkeys(recordIds))
    if not ids:
        return {}
    version = projectHeader(connection)
    preferredNames: dict[str, str | None] = {}
    codePreferences: dict[str, GeneticCodePreference] = {}
    for start in range(0, len(ids), _IN_CLAUSE_CHUNK):
        chunk = ids[start:start + _IN_CLAUSE_CHUNK]
        placeholders = ", ".join("?" for _ in chunk)
        if version >= 2:
            for row in connection.execute(
                f"SELECT record_id, preferred_name FROM records WHERE record_id IN ({placeholders})",
                chunk,
            ):
                preferredNames[row["record_id"]] = row["preferred_name"]
        if version >= 7:
            for row in connection.execute(
                "SELECT record_id, table_id, override_annotated "
                f"FROM record_translation_preferences WHERE record_id IN ({placeholders})",
                chunk,
            ):
                codePreferences[row["record_id"]] = GeneticCodePreference(row[1], bool(row[2]))
    return {
        recordId: (preferredNames.get(recordId), codePreferences.get(recordId, DEFAULT_GENETIC_CODE))
        for recordId in ids
    }


def getPreferredName(
    openRead: Callable[[], AbstractContextManager[sqlite3.Connection]],
    recordId: str,
) -> str | None:
    """Return the optional display name associated with a stable record ID."""
    with openRead() as connection:
        return readPreferredName(connection, recordId)


def setPreferredName(
    openWrite: Callable[..., AbstractContextManager[sqlite3.Connection]],
    recordId: str,
    preferredName: str | None,
    *,
    expectedName: str | None = None,
) -> None:
    """Set or clear the label. An expected name (empty for unset) guards an interactive edit."""
    preferredName = normalizePreferredName(preferredName)
    with openWrite() as connection:
        if expectedName is not None:
            row = connection.execute(
                "SELECT preferred_name FROM records WHERE record_id = ?", (recordId,),
            ).fetchone()
            if row is None:
                raise KeyError(recordId)
            if row[0] != normalizePreferredName(expectedName):
                current = repr(row[0]) if row[0] is not None else "unset"
                raise RecordPreferenceConflict(
                    f"The preferred name changed in another window. It is now {current}. "
                    "Reopen the name editor to change it."
                )
        storePreferredName(connection, recordId, preferredName)


def getGeneticCodePreference(
    openRead: Callable[[], AbstractContextManager[sqlite3.Connection]],
    recordId: str,
) -> GeneticCodePreference:
    """Read the record's preview settings, defaulting to annotated codes."""
    with openRead() as connection:
        if projectHeader(connection) < 7:
            return DEFAULT_GENETIC_CODE
        return readGeneticCodePreference(connection, recordId)


def getRecordPreferences(
    openRead: Callable[[], AbstractContextManager[sqlite3.Connection]],
    recordId: str,
) -> tuple[str | None, GeneticCodePreference]:
    """Read preferred name and genetic code preference together in a single SQLite read."""
    with openRead() as connection:
        return readRecordPreferences(connection, recordId)


def getRecordPreferencesBatch(
    openRead: Callable[[], AbstractContextManager[sqlite3.Connection]],
    recordIds: Iterable[str],
) -> dict[str, tuple[str | None, GeneticCodePreference]]:
    """Read preferred name and genetic code preferences for multiple record IDs in one read."""
    ids = tuple(dict.fromkeys(recordIds))
    if not ids:
        return {}
    with openRead() as connection:
        return readRecordPreferencesBatch(connection, ids)


def setGeneticCodePreference(
    openWrite: Callable[..., AbstractContextManager[sqlite3.Connection]],
    recordId: str,
    preference: GeneticCodePreference,
    *,
    expected: GeneticCodePreference | None = None,
) -> None:
    """Save the preview settings, comparing the previous selection in the same transaction."""
    checkGeneticCodePreference(preference)
    with openWrite() as connection:
        if expected is not None:
            if connection.execute(
                "SELECT 1 FROM records WHERE record_id = ?", (recordId,),
            ).fetchone() is None:
                raise KeyError(recordId)
            if readGeneticCodePreference(connection, recordId) != expected:
                raise RecordPreferenceConflict(
                    "The genetic code changed in another window. Review the updated selection before editing it."
                )
        storeGeneticCodePreference(connection, recordId, preference)


def setRecordPreferenceChanges(
    openWrite: Callable[..., AbstractContextManager[sqlite3.Connection]],
    names: Mapping[str, str | None], codes: Mapping[str, GeneticCodePreference],
) -> None:
    """Persist a set of completed local edits together, including cleared preferences."""
    cleanNames = {recordId: normalizePreferredName(name) for recordId, name in names.items()}
    for code in codes.values():
        checkGeneticCodePreference(code)
    with openWrite() as connection:
        for recordId, name in cleanNames.items():
            storePreferredName(connection, recordId, name)
        for recordId, code in codes.items():
            storeGeneticCodePreference(connection, recordId, code)


def setGeneticCodePreferences(
    openWrite: Callable[..., AbstractContextManager[sqlite3.Connection]],
    preferences: Mapping[str, GeneticCodePreference],
) -> None:
    """Apply all supplied preferences together to existing record IDs."""
    setRecordPreferenceChanges(openWrite, {}, preferences)
