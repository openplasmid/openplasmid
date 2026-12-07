"""Build and validate the OpenPlasmid Open Restriction Enzyme Catalogue from references.json."""

from datetime import datetime, timezone
import hashlib
from importlib.metadata import PackageNotFoundError, distribution
import json
from pathlib import Path
import sqlite3
import sys
import tempfile

import Bio

from openplasmid.data import DATABASE_DIRECTORY
from openplasmid.io.atomic_io import publishFileNoReplace
from openplasmid.io.file_sync import syncDirectory, syncFilePath
from openplasmid.runtime import compiledBundleRoot


_SCHEMA = """
PRAGMA foreign_keys = ON;
PRAGMA user_version = 1;
CREATE TABLE metadata (key TEXT PRIMARY KEY, value TEXT NOT NULL);
CREATE TABLE enzymes (
    name TEXT PRIMARY KEY COLLATE NOCASE,
    rebase_id INTEGER,
    source_url TEXT,
    recognition_site TEXT NOT NULL,
    recognition_length INTEGER NOT NULL CHECK (recognition_length > 0),
    cut_notation TEXT,
    cleavage_known INTEGER NOT NULL CHECK (cleavage_known IN (0, 1)),
    overhang_type TEXT NOT NULL,
    overhang_length INTEGER,
    overhang_pattern TEXT,
    commercial_in_snapshot INTEGER NOT NULL CHECK (commercial_in_snapshot IN (0, 1))
);
CREATE INDEX enzymes_recognition_site ON enzymes(recognition_site);
CREATE TABLE cleavage_pairs (
    enzyme_name TEXT NOT NULL REFERENCES enzymes(name),
    pair_number INTEGER NOT NULL CHECK (pair_number IN (1, 2)),
    top_offset INTEGER NOT NULL,
    bottom_offset INTEGER NOT NULL,
    biopython_bottom_from_end INTEGER NOT NULL,
    PRIMARY KEY (enzyme_name, pair_number)
);
CREATE TABLE suppliers (
    code TEXT PRIMARY KEY,
    name TEXT NOT NULL
);
CREATE TABLE enzyme_suppliers (
    enzyme_name TEXT NOT NULL REFERENCES enzymes(name),
    supplier_code TEXT NOT NULL REFERENCES suppliers(code),
    PRIMARY KEY (enzyme_name, supplier_code)
);
CREATE TABLE data_issues (
    enzyme_name TEXT NOT NULL REFERENCES enzymes(name),
    code TEXT NOT NULL,
    detail TEXT NOT NULL,
    PRIMARY KEY (enzyme_name, code)
);
CREATE TABLE enzyme_aliases (
    alias_name TEXT PRIMARY KEY COLLATE NOCASE,
    canonical_name TEXT NOT NULL REFERENCES enzymes(name),
    alias_kind TEXT NOT NULL CHECK (alias_kind IN ('isoschizomer', 'discontinued'))
);
CREATE INDEX enzyme_aliases_canonical ON enzyme_aliases(canonical_name);
"""


def _referencesPath() -> Path:
    return DATABASE_DIRECTORY / "enzymes" / "references.json"


def _findPackageLicensePath(packageName: str, filenames: tuple[str, ...]) -> Path | None:
    try:
        package = distribution(packageName)
    except PackageNotFoundError:
        return None
    matches = [
        entry for entry in package.files or []
        if entry.name in filenames
    ]
    if not matches:
        return None
    return Path(package.locate_file(sorted(matches, key=str)[0]))


def _teselagenLicensePath() -> Path | None:
    checkoutPath = DATABASE_DIRECTORY / "enzymes" / "TESELAGEN-LICENSE.txt"
    if checkoutPath.is_file():
        return checkoutPath
    distMatch = _findPackageLicensePath("openplasmid", ("TESELAGEN-LICENSE.txt",))
    if distMatch is not None and distMatch.is_file():
        return distMatch
    bundleRoot = compiledBundleRoot()
    for candidate in (
        bundleRoot / "Resources" / "Notices" / "OpenPlasmid" / "TESELAGEN-LICENSE.txt",
        bundleRoot / "Notices" / "OpenPlasmid" / "TESELAGEN-LICENSE.txt",
    ):
        if candidate.is_file():
            return candidate
    return None


def installedSourceFiles() -> dict[str, Path]:
    """Locate canonical open catalogue inputs and license texts without network access."""
    referencesPath = _referencesPath()
    if not referencesPath.is_file():
        raise RuntimeError(f"Open enzyme references file was not found: {referencesPath}")
    teselagenLicensePath = _teselagenLicensePath()
    if teselagenLicensePath is None:
        raise RuntimeError("TESELAGEN-LICENSE.txt was not found; MIT attribution is required.")
    return {
        "references.json": referencesPath,
        "TESELAGEN-LICENSE.txt": teselagenLicensePath,
    }


def _teselagenLicenseText() -> str:
    candidate = _teselagenLicensePath()
    if candidate is not None and candidate.is_file():
        return candidate.read_text(encoding="utf-8")
    return (
        "MIT License - Copyright (c) 2023 Teselagen Biotechnology, Inc. "
        "(see bundled TESELAGEN-LICENSE.txt)."
    )


def _loadReferences() -> tuple[dict, bytes]:
    referencesPath = _referencesPath()
    if not referencesPath.is_file():
        raise RuntimeError(f"Open enzyme references file was not found: {referencesPath}")
    raw = referencesPath.read_bytes()
    data = json.loads(raw.decode("utf-8"))
    return data, raw


def _sourceMetadata(data: dict, rawBytes: bytes) -> dict[str, str]:
    """Capture the exact open catalogue source, checksum, and attributions."""
    releaseTag = str(data.get("release") or "2026-12-05.2")
    teselagenLicense = _teselagenLicenseText()
    sourceSummary = (
        "OpenPlasmid Open Restriction Catalogue (TeselaGen MIT, UniProtKB CC BY 4.0, "
        "BRENDA CC BY 4.0, primary literature; non-REBASE)"
    )
    return {
        "schema_version": "1",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "source": sourceSummary,
        "biopython_version": Bio.__version__,
        "source_release_description": (
            f"OpenPlasmid Open Restriction Enzyme Catalogue {releaseTag} (independent of NEB REBASE)"
        ),
        "source_dictionary_sha256": hashlib.sha256(rawBytes).hexdigest(),
        "source_dictionary_header": str(data.get("description") or sourceSummary),
        "teselagen_license": teselagenLicense,
        "reference_url": "https://www.uniprot.org/uniprotkb?query=ec:3.1.21.4",
        "coverage": "Curated open restriction endonuclease catalogue; independent of NEB REBASE",
        "redistribution_status": (
            "Permissively licensed open sources (MIT, CC BY 4.0, and primary literature "
            "biochemical facts); cleared for commercial distribution"
        ),
        "coordinate_convention": (
            "0-based interbase offsets from the left edge of the forward recognition motif. "
            "Top is 5'-to-3' left-to-right; bottom is 3'-to-5' left-to-right. "
            "Negative offsets and offsets beyond motif length are allowed. "
            "bottom_offset = recognition_length + biopython_bottom_from_end. "
            "Reverse-strand hits require orientation conversion before sequence mapping."
        ),
        "limitations": (
            "Recognition motifs may contain IUPAC codes and alternative motifs separated by |. "
            "Missing cut positions remain unknown. No methylation model, reaction efficiency, "
            "star activity, buffer compatibility, or digestion implementation is provided."
        ),
    }


def _populate(connection: sqlite3.Connection) -> None:
    """Copy every open enzyme definition and known cleavage pair without inferring unknown cuts."""
    data, rawBytes = _loadReferences()
    connection.executescript(_SCHEMA)
    connection.executemany("INSERT INTO metadata VALUES (?, ?)", _sourceMetadata(data, rawBytes).items())
    connection.executemany(
        "INSERT INTO suppliers VALUES (?, ?)",
        [(supplier["code"], supplier["name"]) for supplier in data["suppliers"]],
    )
    for entry in data["enzymes"]:
        name = entry["name"]
        pairs = entry["cleavage_pairs"]
        known = bool(entry["cleavage_known"])
        if known != bool(pairs):
            raise ValueError(f"Inconsistent cleavage_known state for {name}")
        connection.execute(
            "INSERT INTO enzymes VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            (
                name,
                None,
                entry["source_url"],
                entry["recognition_site"],
                entry["recognition_length"],
                entry["cut_notation"],
                int(known),
                entry["overhang_type"],
                entry["overhang_length"],
                entry["overhang_pattern"],
                int(bool(entry["commercial_in_snapshot"])),
            ),
        )
        for pair in pairs:
            connection.execute(
                "INSERT INTO cleavage_pairs VALUES (?, ?, ?, ?, ?)",
                (
                    name,
                    pair["pair_number"],
                    pair["top_offset"],
                    pair["bottom_offset"],
                    pair["bottom_from_end"],
                ),
            )
        connection.executemany(
            "INSERT INTO enzyme_suppliers VALUES (?, ?)",
            [(name, code) for code in entry["suppliers"]],
        )
        connection.executemany(
            "INSERT INTO data_issues VALUES (?, ?, ?)",
            [(name, issue["code"], issue["detail"]) for issue in entry.get("issues", ())],
        )
    connection.executemany(
        "INSERT INTO enzyme_aliases VALUES (?, ?, ?)",
        [
            (alias["alias_name"], alias["canonical_name"], alias["alias_kind"])
            for alias in data.get("aliases", ())
        ],
    )
    for key, query in (
        ("enzyme_count", "SELECT COUNT(*) FROM enzymes"),
        ("known_cleavage_count", "SELECT COUNT(*) FROM enzymes WHERE cleavage_known = 1"),
        ("cleavage_pair_count", "SELECT COUNT(*) FROM cleavage_pairs"),
        ("alias_count", "SELECT COUNT(*) FROM enzyme_aliases"),
    ):
        value = str(connection.execute(query).fetchone()[0])
        connection.execute("INSERT INTO metadata VALUES (?, ?)", (key, value))


def validateDatabase(connection: sqlite3.Connection) -> dict:
    """Reject incomplete catalogues, invalid links, REBASE traces, or inconsistent cut coordinates."""
    if connection.execute("PRAGMA integrity_check").fetchone()[0] != "ok":
        raise ValueError("SQLite integrity check failed")
    if connection.execute("PRAGMA foreign_key_check").fetchall():
        raise ValueError("Invalid enzyme/supplier references")
    rebaseRows = connection.execute(
        "SELECT COUNT(*) FROM enzymes WHERE rebase_id IS NOT NULL "
        "OR lower(coalesce(source_url, '')) LIKE '%rebase%' "
        "OR lower(coalesce(source_url, '')) LIKE '%neb.com%'"
    ).fetchone()[0]
    if rebaseRows:
        raise ValueError("Catalogue must not contain REBASE IDs or REBASE/NEB URLs.")
    data, _ = _loadReferences()
    names = {row[0] for row in connection.execute("SELECT name FROM enzymes")}
    if names != {entry["name"] for entry in data["enzymes"]}:
        raise ValueError("Catalogue does not contain exactly the open source enzyme set")
    invalid = connection.execute("""
        SELECT e.name FROM enzymes e
        WHERE e.cleavage_known != EXISTS (
            SELECT 1 FROM cleavage_pairs c WHERE c.enzyme_name = e.name AND c.pair_number = 1
        )
        UNION
        SELECT e.name FROM enzymes e JOIN cleavage_pairs c ON e.name = c.enzyme_name
        WHERE c.bottom_offset != e.recognition_length + c.biopython_bottom_from_end
    """).fetchall()
    if invalid:
        raise ValueError(f"Inconsistent cleavage metadata: {invalid}")
    mismatches = {row[0] for row in connection.execute("""
        SELECT e.name FROM enzymes e JOIN cleavage_pairs c ON e.name = c.enzyme_name
        WHERE c.top_offset - c.bottom_offset != CASE e.overhang_type
            WHEN '5'' overhang' THEN -e.overhang_length
            WHEN '3'' overhang' THEN e.overhang_length ELSE 0 END
    """)}
    flagged = {row[0] for row in connection.execute(
        "SELECT enzyme_name FROM data_issues WHERE code = 'overhang_mismatch'"
    )}
    if mismatches != flagged:
        raise ValueError(
            "Source overhang inconsistencies must be explicitly recorded in data_issues"
        )
    collisions = connection.execute(
        "SELECT a.alias_name FROM enzyme_aliases a JOIN enzymes e ON e.name = a.alias_name COLLATE NOCASE"
    ).fetchall()
    if collisions:
        raise ValueError(f"Alias names cannot duplicate primary enzyme names: {collisions}")
    return _reconcileSource(connection, data)


def _reconcileSource(connection: sqlite3.Connection, data: dict) -> dict:
    """Compare every stored source field and relationship against references.json."""
    expected = {table: set() for table in (
        "enzymes", "cleavage_pairs", "suppliers", "enzyme_suppliers", "data_issues",
        "enzyme_aliases",
    )}
    expected["suppliers"] = {
        (supplier["code"], supplier["name"]) for supplier in data["suppliers"]
    }
    expected["enzyme_aliases"] = {
        (alias["alias_name"], alias["canonical_name"], alias["alias_kind"])
        for alias in data.get("aliases", ())
    }
    for entry in data["enzymes"]:
        name = entry["name"]
        expected["enzymes"].add((
            name,
            None,
            entry["source_url"],
            entry["recognition_site"],
            entry["recognition_length"],
            entry["cut_notation"],
            int(bool(entry["cleavage_known"])),
            entry["overhang_type"],
            entry["overhang_length"],
            entry["overhang_pattern"],
            int(bool(entry["commercial_in_snapshot"])),
        ))
        for pair in entry["cleavage_pairs"]:
            expected["cleavage_pairs"].add((
                name,
                pair["pair_number"],
                pair["top_offset"],
                pair["bottom_offset"],
                pair["bottom_from_end"],
            ))
        expected["enzyme_suppliers"].update((name, code) for code in entry["suppliers"])
        expected["data_issues"].update(
            (name, issue["code"], issue["detail"]) for issue in entry.get("issues", ())
        )
    for table, rows in expected.items():
        # Table names are the fixed internal set above, never user-supplied SQL.
        actual = set(connection.execute(f"SELECT * FROM {table}"))
        if actual != rows:
            raise ValueError(f"Source reconciliation failed for {table}")
    return {**{table: len(rows) for table, rows in expected.items()},
            "all_represented_fields_match": True}


def buildDatabase(output: Path) -> None:
    """Build and validate a complete snapshot, refusing to replace an existing file.

    Args:
        output: Destination SQLite file; the parent directory is created if needed.

    Raises:
        FileExistsError: The output already exists.
        ValueError: Source data or the resulting database fails validation.
    """
    output = Path(output)
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Keep the existing snapshot and choose a new output path: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(
        prefix=".restriction-build-",
        dir=output.parent,
        ignore_cleanup_errors=(sys.platform == "win32"),
    ) as temporary:
        database = Path(temporary) / "catalogue.sqlite3"
        connection = sqlite3.connect(database)
        try:
            with connection:
                _populate(connection)
            validateDatabase(connection)
        finally:
            connection.close()
        # Same-filesystem hard linking publishes a complete file without replacing an existing path.
        syncFilePath(database)
        publishFileNoReplace(database, output)
        syncDirectory(output.parent)
