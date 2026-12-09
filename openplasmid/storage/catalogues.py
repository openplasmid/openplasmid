"""Read-only restriction and size-marker catalogues shared by the GUI and notebooks."""

from collections.abc import Mapping
from contextlib import closing
from hashlib import sha256
from pathlib import Path
from string import hexdigits
import sqlite3

from openplasmid.data import DATABASE_DIRECTORY
from openplasmid.io.atomic_io import MAX_FILE_BYTES
from openplasmid.storage.sqlite_uri import checkSqliteSidecars, sqliteFileUri
from openplasmid.domain.catalogues import (
    CatalogueIssue,
    CatalogueRelease,
    CleavagePair,
    EnzymeAlias,
    EnzymeRecord,
    EnzymeSupplier,
    LadderComponent,
    LadderProfile,
    LadderRelease,
)


def openReadOnlyCatalogue(
    path: str | Path,
    *,
    requiredColumns: Mapping[str, tuple[str, ...]],
    label: str,
    allowedViews: frozenset[str] = frozenset(),
) -> tuple[sqlite3.Connection, str]:
    """Open an existing schema-1 read-only SQLite catalogue and return (connection, sha256)."""
    sourcePath = Path(path).resolve()
    if not sourcePath.exists():
        raise FileNotFoundError(sourcePath)
    if not sourcePath.is_file():
        raise ValueError(f"The {label} path must identify a file.")
    if sourcePath.stat().st_size > MAX_FILE_BYTES:
        raise ValueError(f"The {label} exceeds the {MAX_FILE_BYTES // (1024 * 1024)} MiB file limit.")
    checkSqliteSidecars(sourcePath)
    connection: sqlite3.Connection | None = None
    try:
        connection = sqlite3.connect(sqliteFileUri(sourcePath, "ro"), uri=True)
        connection.row_factory = sqlite3.Row
        connection.execute("PRAGMA trusted_schema = OFF")
        connection.execute("PRAGMA query_only = ON")
        connection.execute("BEGIN")
        if connection.execute("PRAGMA user_version").fetchone()[0] != 1:
            raise ValueError(f"Expected {label} schema version 1.")
        for objType, objName, rootpage in connection.execute(
            "SELECT type, name, rootpage FROM sqlite_master"
        ):
            if objType == "view" and objName in allowedViews:
                continue
            if objType in ("table", "index") and not (
                objType == "table" and (rootpage is None or rootpage == 0)
            ):
                continue
            raise ValueError(f"Unsupported {label} schema object ({objType} {objName!r}).")
        for row in connection.execute("PRAGMA table_list"):
            tblType, tblName = row[2], row[1]
            if tblType == "view" and tblName in allowedViews:
                continue
            if tblType != "table":
                raise ValueError(f"Unsupported {label} schema object ({tblType} {tblName!r}).")
        if connection.execute("PRAGMA quick_check").fetchone()[0] != "ok":
            raise ValueError(f"{label.capitalize()} failed SQLite quick_check.")
        tables = {row[0] for row in connection.execute(
            "SELECT name FROM sqlite_master WHERE type = 'table'"
        )}
        for name, required in requiredColumns.items():
            if name not in tables:
                raise ValueError(f"Missing required table: {name}.")
            columns = {row[1] for row in connection.execute(f"PRAGMA table_info({name})")}
            missing = set(required) - columns
            if missing:
                raise ValueError(f"Missing columns in {name}: {', '.join(sorted(missing))}.")
        if connection.execute("PRAGMA foreign_key_check").fetchall():
            raise ValueError(f"{label.capitalize()} failed foreign key (foreign-key) validation.")
        pageCount = int(connection.execute("PRAGMA page_count").fetchone()[0])
        pageSize = int(connection.execute("PRAGMA page_size").fetchone()[0])
        if pageCount * pageSize > MAX_FILE_BYTES:
            raise ValueError(f"The {label} exceeds the {MAX_FILE_BYTES // (1024 * 1024)} MiB database limit.")
        snapshotSha256 = sha256(connection.serialize()).hexdigest()
        return connection, snapshotSha256
    except (sqlite3.Error, ValueError) as error:
        if connection is not None:
            connection.close()
        raise ValueError(f"Invalid {label}: {error}") from error


_REQUIRED_COLUMNS = {
    "metadata": ("key", "value"),
    "enzymes": (
        "name", "rebase_id", "source_url", "recognition_site", "recognition_length",
        "cut_notation", "cleavage_known", "overhang_type", "overhang_length",
        "overhang_pattern", "commercial_in_snapshot",
    ),
    "cleavage_pairs": (
        "enzyme_name", "pair_number", "top_offset", "bottom_offset", "biopython_bottom_from_end",
    ),
    "suppliers": ("code", "name"),
    "enzyme_suppliers": ("enzyme_name", "supplier_code"),
    "data_issues": ("enzyme_name", "code", "detail"),
}
_RELEASE_METADATA = (
    "source", "biopython_version", "source_release_description", "source_dictionary_sha256",
    "created_utc",
)


class RestrictionCatalogue:
    """Own a read-only SQLite connection to one explicitly selected snapshot.

    Use as a context manager or call close(). One read transaction binds the release
    checksum to the rows returned by the reader. The reader never creates a missing
    database or updates catalogue data. Connections follow sqlite3's thread ownership;
    open a reader in each worker.
    """

    def __init__(self, path: str | Path) -> None:
        """Open an existing schema-1 catalogue and validate its structure.

        Args:
            path: Existing SQLite snapshot; there is no implicit active catalogue.

        Raises:
            FileNotFoundError: The supplied path does not exist.
            ValueError: The path is not a file or its SQLite/schema data is invalid.
        """
        self.path = Path(path).resolve()
        self._connection: sqlite3.Connection | None = None
        connection, snapshotSha256 = openReadOnlyCatalogue(
            self.path, requiredColumns=_REQUIRED_COLUMNS, label="restriction catalogue",
        )
        self._connection = connection
        self._hasAliasesTable = False
        try:
            tables = {
                row[0] for row in connection.execute(
                    "SELECT name FROM sqlite_master WHERE type = 'table'"
                )
            }
            if "enzyme_aliases" in tables:
                aliasCols = {
                    row[1] for row in connection.execute("PRAGMA table_info(enzyme_aliases)")
                }
                missingAlias = {"alias_name", "canonical_name", "alias_kind"} - aliasCols
                if missingAlias:
                    raise ValueError(
                        f"Missing columns in enzyme_aliases: {', '.join(sorted(missingAlias))}."
                    )
                self._hasAliasesTable = True
            metadata = self._validateMetadataAndCleavage()
            self._release = CatalogueRelease(
                source=metadata["source"],
                biopythonVersion=metadata["biopython_version"],
                sourceReleaseDescription=metadata["source_release_description"],
                sourceDictionarySha256=metadata["source_dictionary_sha256"],
                snapshotSha256=snapshotSha256,
                schemaVersion=int(metadata["schema_version"]),
                createdUtc=metadata["created_utc"],
            )
        except (sqlite3.Error, ValueError) as error:
            self.close()
            raise ValueError(f"Invalid restriction catalogue: {error}") from error

    def _requireConnection(self) -> sqlite3.Connection:
        if self._connection is None:
            raise ValueError("This restriction catalogue is closed.")
        return self._connection

    def _validateMetadataAndCleavage(self) -> dict[str, str]:
        connection = self._requireConnection()
        metadata = self.metadata
        if metadata.get("schema_version") != "1":
            raise ValueError("Catalogue metadata does not identify schema version 1.")
        if not all(isinstance(key, str) and isinstance(value, str)
                   for key, value in metadata.items()):
            raise ValueError("Catalogue metadata keys and values must be text.")
        for key in _RELEASE_METADATA:
            if not metadata.get(key, "").strip():
                raise ValueError(f"Missing catalogue release metadata: {key}.")
        sourceDigest = metadata["source_dictionary_sha256"]
        if len(sourceDigest) != 64 or any(digit not in hexdigits for digit in sourceDigest):
            raise ValueError("Invalid SHA-256 in catalogue release metadata.")
        invalidCleavage = connection.execute("""
            SELECT e.name FROM enzymes e
            WHERE e.cleavage_known != EXISTS (
                SELECT 1 FROM cleavage_pairs c WHERE c.enzyme_name = e.name COLLATE NOCASE
            )
            OR (e.cleavage_known = 1 AND NOT EXISTS (
                SELECT 1 FROM cleavage_pairs c
                WHERE c.enzyme_name = e.name COLLATE NOCASE AND c.pair_number = 1
            ))
            UNION
            SELECT e.name FROM enzymes e JOIN cleavage_pairs c ON c.enzyme_name = e.name COLLATE NOCASE
            WHERE c.bottom_offset != e.recognition_length + c.biopython_bottom_from_end
        """).fetchone()
        if invalidCleavage is not None:
            raise ValueError(f"Inconsistent cleavage metadata for {invalidCleavage[0]}.")
        return metadata

    @property
    def release(self) -> CatalogueRelease:
        """Return the immutable provenance of the snapshot supplying the definitions."""
        self._requireConnection()
        return self._release

    @property
    def metadata(self) -> dict[str, str]:
        """Return a fresh metadata dictionary, preserving source notices and limitations."""
        return dict(self._requireConnection().execute("SELECT key, value FROM metadata"))

    def summary(self) -> dict[str, int]:
        """Count catalogue coverage; these counts do not measure simulation support."""
        connection = self._requireConnection()
        row = connection.execute("""
            SELECT COUNT(*), COALESCE(SUM(cleavage_known), 0),
                   COALESCE(SUM(commercial_in_snapshot), 0)
            FROM enzymes
        """).fetchone()
        return {
            "enzymes": row[0], "known_cleavage": row[1],
            "unknown_cleavage": row[0] - row[1], "commercial_enzymes": row[2],
            "cleavage_pairs": connection.execute("SELECT COUNT(*) FROM cleavage_pairs").fetchone()[0],
            "flagged_enzymes": connection.execute(
                "SELECT COUNT(DISTINCT enzyme_name) FROM data_issues"
            ).fetchone()[0],
            "aliases": (
                connection.execute("SELECT COUNT(*) FROM enzyme_aliases").fetchone()[0]
                if self._hasAliasesTable else 0
            ),
        }

    def resolveAlias(self, name: str) -> tuple[str, str] | None:
        """Resolve an alias name case-insensitively to (canonicalName, aliasKind), or None."""
        if not isinstance(name, str) or not name.strip():
            raise ValueError("Choose a nonempty enzyme name.")
        connection = self._requireConnection()
        if not self._hasAliasesTable:
            return None
        row = connection.execute(
            "SELECT canonical_name, alias_kind FROM enzyme_aliases WHERE alias_name = ? COLLATE NOCASE",
            (name,),
        ).fetchone()
        if row is None:
            return None
        return row["canonical_name"], row["alias_kind"]

    def get(self, name: str) -> EnzymeRecord:
        """Look up an exact enzyme name (or alias) case-insensitively.

        Raises:
            KeyError: No enzyme or alias has that name.
            ValueError: The name is not a nonempty string or this reader is closed.
        """
        if not isinstance(name, str) or not name.strip():
            raise ValueError("Choose a nonempty enzyme name.")
        connection = self._requireConnection()
        columns = ", ".join(_REQUIRED_COLUMNS["enzymes"])
        row = connection.execute(
            f"SELECT {columns} FROM enzymes WHERE name = ? COLLATE NOCASE", (name,),
        ).fetchone()
        if row is None and self._hasAliasesTable:
            aliasRow = connection.execute(
                "SELECT canonical_name FROM enzyme_aliases WHERE alias_name = ? COLLATE NOCASE",
                (name,),
            ).fetchone()
            if aliasRow is not None:
                row = connection.execute(
                    f"SELECT {columns} FROM enzymes WHERE name = ? COLLATE NOCASE",
                    (aliasRow["canonical_name"],),
                ).fetchone()
        if row is None:
            raise KeyError(name)
        return self._record(row)

    def search(
        self, text: str = "", *, commercialOnly: bool = False,
        cleavageKnown: bool | None = None, includeFlagged: bool = True,
        limit: int = 100, offset: int = 0,
    ) -> tuple[EnzymeRecord, ...]:
        """Find literal name/motif substrings in stable case-insensitive name order.

        Args:
            text: Literal substring; SQL wildcard characters have no special meaning.
            commercialOnly: Require supplier availability recorded in this snapshot.
            cleavageKnown: True/False filters known/unknown cuts; None includes both.
            includeFlagged: Include source-quality issues unless explicitly excluded.
            limit: Maximum returned entries, from 1 through 1,000.
            offset: Nonnegative number of matching entries to skip.

        Raises:
            ValueError: An argument is invalid or this reader is closed.
        """
        self._validateSearch(text, commercialOnly, cleavageKnown, includeFlagged, limit, offset)
        literal = text.replace("\\", "\\\\").replace("%", "\\%").replace("_", "\\_")
        if self._hasAliasesTable and text:
            clauses = [(
                "(name LIKE ? ESCAPE '\\' OR recognition_site LIKE ? ESCAPE '\\' "
                "OR EXISTS (SELECT 1 FROM enzyme_aliases a "
                "WHERE a.canonical_name = enzymes.name COLLATE NOCASE AND a.alias_name LIKE ? ESCAPE '\\'))"
            )]
            parameters = [f"%{literal}%", f"%{literal}%", f"%{literal}%"]
        else:
            clauses = ["(name LIKE ? ESCAPE '\\' OR recognition_site LIKE ? ESCAPE '\\')"]
            parameters = [f"%{literal}%", f"%{literal}%"]
        if commercialOnly:
            clauses.append("commercial_in_snapshot = 1")
        if cleavageKnown is not None:
            clauses.append("cleavage_known = ?")
            parameters.append(int(cleavageKnown))
        if not includeFlagged:
            clauses.append("NOT EXISTS (SELECT 1 FROM data_issues WHERE enzyme_name = enzymes.name COLLATE NOCASE)")
        columns = ", ".join(_REQUIRED_COLUMNS["enzymes"])
        query = (f"SELECT {columns} FROM enzymes WHERE {' AND '.join(clauses)} "
                 "ORDER BY name COLLATE NOCASE LIMIT ? OFFSET ?")
        rows = self._requireConnection().execute(query, (*parameters, limit, offset)).fetchall()
        if not rows:
            return ()
        connection = self._requireConnection()
        names = [row["name"] for row in rows]
        pairsByName: dict[str, list[CleavagePair]] = {name.casefold(): [] for name in names}
        suppliersByName: dict[str, list[EnzymeSupplier]] = {name.casefold(): [] for name in names}
        issuesByName: dict[str, list[CatalogueIssue]] = {name.casefold(): [] for name in names}
        aliasesByName: dict[str, list[EnzymeAlias]] = {name.casefold(): [] for name in names}
        for start in range(0, len(names), 500):
            chunk = names[start:start + 500]
            placeholders = ", ".join("?" for _ in chunk)
            for enzymeName, pairNumber, topOffset, bottomOffset, biopythonBottom in connection.execute(
                f"SELECT enzyme_name, pair_number, top_offset, bottom_offset, biopython_bottom_from_end "
                f"FROM cleavage_pairs WHERE enzyme_name COLLATE NOCASE IN ({placeholders}) ORDER BY pair_number",
                chunk,
            ):
                pairsByName[enzymeName.casefold()].append(
                    CleavagePair(pairNumber, topOffset, bottomOffset, biopythonBottom)
                )
            for enzymeName, code, supplierName in connection.execute(
                f"SELECT es.enzyme_name, s.code, s.name FROM suppliers s "
                f"JOIN enzyme_suppliers es ON es.supplier_code = s.code "
                f"WHERE es.enzyme_name COLLATE NOCASE IN ({placeholders}) ORDER BY s.code",
                chunk,
            ):
                suppliersByName[enzymeName.casefold()].append(EnzymeSupplier(code, supplierName))
            for enzymeName, code, detail in connection.execute(
                f"SELECT enzyme_name, code, detail FROM data_issues "
                f"WHERE enzyme_name COLLATE NOCASE IN ({placeholders}) ORDER BY code",
                chunk,
            ):
                issuesByName[enzymeName.casefold()].append(CatalogueIssue(code, detail))
            if self._hasAliasesTable:
                for canonicalName, aliasName, aliasKind in connection.execute(
                    f"SELECT canonical_name, alias_name, alias_kind FROM enzyme_aliases "
                    f"WHERE canonical_name COLLATE NOCASE IN ({placeholders}) "
                    f"ORDER BY alias_name COLLATE NOCASE",
                    chunk,
                ):
                    aliasesByName[canonicalName.casefold()].append(EnzymeAlias(aliasName, aliasKind))
        return tuple(
            self._buildEnzymeRecord(
                row,
                tuple(pairsByName[row["name"].casefold()]),
                tuple(suppliersByName[row["name"].casefold()]),
                tuple(issuesByName[row["name"].casefold()]),
                tuple(aliasesByName[row["name"].casefold()]),
            )
            for row in rows
        )

    @staticmethod
    def _validateSearch(
        text: str, commercialOnly: bool, cleavageKnown: bool | None,
        includeFlagged: bool, limit: int, offset: int,
    ) -> None:
        if not isinstance(text, str):
            raise ValueError("Search text must be a string.")
        if type(commercialOnly) is not bool or type(includeFlagged) is not bool:
            raise ValueError("Commercial and quality filters must be booleans.")
        if cleavageKnown is not None and type(cleavageKnown) is not bool:
            raise ValueError("cleavageKnown must be True, False, or None.")
        if type(limit) is not int or not 1 <= limit <= 1000:
            raise ValueError("Search limit must be an integer from 1 through 1000.")
        if type(offset) is not int or offset < 0:
            raise ValueError("Search offset must be a nonnegative integer.")

    @staticmethod
    def _buildEnzymeRecord(
        row: sqlite3.Row,
        pairs: tuple[CleavagePair, ...],
        suppliers: tuple[EnzymeSupplier, ...],
        issues: tuple[CatalogueIssue, ...],
        aliases: tuple[EnzymeAlias, ...] = (),
    ) -> EnzymeRecord:
        return EnzymeRecord(
            name=row["name"], rebaseId=row["rebase_id"], sourceUrl=row["source_url"],
            recognitionSite=row["recognition_site"], recognitionLength=row["recognition_length"],
            cutNotation=row["cut_notation"], cleavageKnown=bool(row["cleavage_known"]),
            overhangType=row["overhang_type"], overhangLength=row["overhang_length"],
            overhangPattern=row["overhang_pattern"],
            commercialInSnapshot=bool(row["commercial_in_snapshot"]),
            cleavagePairs=pairs, suppliers=suppliers, issues=issues, aliases=aliases,
        )

    def _record(self, row: sqlite3.Row) -> EnzymeRecord:
        connection = self._requireConnection()
        name = row["name"]
        pairs = tuple(CleavagePair(*values) for values in connection.execute(
            "SELECT pair_number, top_offset, bottom_offset, biopython_bottom_from_end "
            "FROM cleavage_pairs WHERE enzyme_name = ? COLLATE NOCASE ORDER BY pair_number", (name,),
        ))
        suppliers = tuple(EnzymeSupplier(*values) for values in connection.execute(
            "SELECT s.code, s.name FROM suppliers s JOIN enzyme_suppliers es "
            "ON es.supplier_code = s.code WHERE es.enzyme_name = ? COLLATE NOCASE ORDER BY s.code", (name,),
        ))
        issues = tuple(CatalogueIssue(*values) for values in connection.execute(
            "SELECT code, detail FROM data_issues WHERE enzyme_name = ? COLLATE NOCASE ORDER BY code", (name,),
        ))
        aliases = (
            tuple(EnzymeAlias(*values) for values in connection.execute(
                "SELECT alias_name, alias_kind FROM enzyme_aliases "
                "WHERE canonical_name = ? COLLATE NOCASE ORDER BY alias_name COLLATE NOCASE", (name,),
            ))
            if self._hasAliasesTable else ()
        )
        return self._buildEnzymeRecord(row, pairs, suppliers, issues, aliases)

    def close(self) -> None:
        """Close this connection; repeated calls are harmless."""
        if self._connection is not None:
            self._connection.close()
            self._connection = None

    def __enter__(self) -> "RestrictionCatalogue":
        self._requireConnection()
        return self

    def __exit__(self, excType, excValue, traceback) -> None:
        self.close()


DEFAULT_LADDER_CATALOGUE_PATH = DATABASE_DIRECTORY / "ladders/ladders.sqlite3"


_LADDER_REQUIRED_COLUMNS = {
    "metadata": ("key", "value"),
    "ladders": ("id", "name", "unit"),
    "components": ("ladder_id", "prep", "ordinal", "length_bp", "nominal_bp"),
    "preparations": ("ladder_id", "prep", "source_id"),
    "sources": ("id", "attribution", "terms_url"),
}


def loadDnaLadders(
    path: str | Path = DEFAULT_LADDER_CATALOGUE_PATH,
) -> tuple[LadderProfile, ...]:
    """Read DNA profiles, exact components and attribution from one SQLite snapshot.

    Raise FileNotFoundError for a missing path and ValueError for an invalid
    catalogue. One read transaction binds copied values to the snapshot digest.
    Keep preparation order and component identity, including equal-size entries.
    """
    connection, snapshotSha256 = openReadOnlyCatalogue(
        path,
        requiredColumns=_LADDER_REQUIRED_COLUMNS,
        label="ladder catalogue",
        allowedViews=frozenset({"size_classes"}),
    )
    try:
        with closing(connection):
            metadata = dict(connection.execute("SELECT key, value FROM metadata"))
            if metadata.get("schema_version") != "1":
                raise ValueError("Expected ladder catalogue schema version 1.")
            release = LadderRelease(
                metadata["release"], snapshotSha256, 1,
                metadata["biopython"], metadata["reviewed"],
            )
            return _readDnaProfiles(connection, release)
    except (sqlite3.Error, KeyError, ValueError) as error:
        raise ValueError(f"Invalid ladder catalogue: {error}") from error


def _readDnaProfiles(
    connection: sqlite3.Connection, release: LadderRelease,
) -> tuple[LadderProfile, ...]:
    rows = connection.execute("""
        SELECT l.id, l.name, c.prep, c.ordinal, c.length_bp, c.nominal_bp,
               p.source_id, s.attribution, s.terms_url
        FROM ladders l
        LEFT JOIN components c ON c.ladder_id = l.id
        LEFT JOIN preparations p ON p.ladder_id = l.id AND p.prep = c.prep
        LEFT JOIN sources s ON s.id = p.source_id
        WHERE l.unit = 'bp'
        ORDER BY l.name COLLATE NOCASE, l.id, c.prep, c.ordinal
    """)
    groups: dict[str, tuple[str, list[LadderComponent], dict[str, None]]] = {}
    for ladderId, name, prep, ordinal, exact, nominal, sourceId, attribution, termsUrl in rows:
        if any(type(text) is not str or not text.strip() for text in (attribution, termsUrl)):
            raise ValueError(f"Missing source attribution for ladder {ladderId}.")
        _, components, attributions = groups.setdefault(ladderId, (name, [], {}))
        components.append(LadderComponent(prep, ordinal, exact, nominal, sourceId))
        attributions[f"{attribution} {termsUrl}"] = None
    return tuple(
        LadderProfile(ladderId, name, "bp", release, tuple(components), tuple(attributions))
        for ladderId, (name, components, attributions) in groups.items()
    )
