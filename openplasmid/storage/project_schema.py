"""Centralized SQLite DDL constants and schema upgrade ladder for OpenPlasmid projects."""

import sqlite3


DATABASE_FILENAME = "project.sqlite3"
APPLICATION_ID = 0x5647454E  # VGEN
PROJECT_TABLE_VERSION = 9
GIBSON_SCHEMA_VERSION = 14
GIBSON_DESIGN_SCHEMA_VERSION = 15
GOLDEN_GATE_SCHEMA_VERSION = 16
SCHEMA_VERSION = GOLDEN_GATE_SCHEMA_VERSION
READABLE_SCHEMA_VERSIONS = tuple(range(1, SCHEMA_VERSION + 1))

PREFERRED_NAME_COLUMN = (
    "preferred_name TEXT CHECK (preferred_name IS NULL OR length(preferred_name) > 0)"
)

TRANSLATION_PREFERENCES_SCHEMA = """
CREATE TABLE IF NOT EXISTS record_translation_preferences (
    record_id TEXT PRIMARY KEY NOT NULL REFERENCES records,
    table_id INTEGER NOT NULL CHECK (typeof(table_id) = 'integer' AND table_id > 0),
    override_annotated INTEGER NOT NULL CHECK (override_annotated IN (0, 1))
)
"""

_ARTIFACTS_TABLE = """
CREATE TABLE {table} (
    artifact_id TEXT PRIMARY KEY NOT NULL,
    filename TEXT NOT NULL,
    sha256 TEXT NOT NULL CHECK (length(sha256) = 64),
    byte_count INTEGER NOT NULL CHECK (byte_count > 0),
    format TEXT NOT NULL CHECK ({formats}),
    kind TEXT NOT NULL CHECK (kind IN ('original', 'export'))
)
"""
_ARTIFACT_FORMATS = "format IN ('fasta', 'genbank', 'snapgene', 'text')"
ARTIFACTS_V13_MIGRATION = (
    _ARTIFACTS_TABLE.format(
        table="artifacts_v13", formats=f"{_ARTIFACT_FORMATS} OR (format = 'abif' AND kind = 'original')",
    ),
    "INSERT INTO artifacts_v13 SELECT * FROM artifacts ORDER BY rowid",
    "DROP TABLE artifacts",
    "ALTER TABLE artifacts_v13 RENAME TO artifacts",
)

CORE_SCHEMA = f"""
{_ARTIFACTS_TABLE.format(table="artifacts", formats=_ARTIFACT_FORMATS)};
CREATE TABLE records (record_id TEXT PRIMARY KEY NOT NULL, {PREFERRED_NAME_COLUMN});
CREATE TABLE revisions (
    revision_id TEXT PRIMARY KEY NOT NULL,
    record_id TEXT NOT NULL REFERENCES records,
    source_artifact_id TEXT REFERENCES artifacts,
    source_ordinal INTEGER,
    content_digest TEXT NOT NULL CHECK (length(content_digest) = 64),
    payload TEXT NOT NULL,
    UNIQUE (record_id, revision_id),
    UNIQUE (source_artifact_id, source_ordinal, revision_id),
    CHECK ((source_artifact_id IS NULL AND source_ordinal IS NULL) OR
           (source_artifact_id IS NOT NULL AND source_ordinal IS NOT NULL AND source_ordinal > 0))
);
CREATE TABLE features (
    feature_id TEXT PRIMARY KEY NOT NULL,
    record_id TEXT NOT NULL REFERENCES records,
    payload TEXT NOT NULL
);
CREATE TABLE revision_features (
    revision_id TEXT NOT NULL REFERENCES revisions,
    feature_ordinal INTEGER NOT NULL CHECK (feature_ordinal > 0),
    feature_id TEXT NOT NULL REFERENCES features,
    annotation_payload TEXT,
    PRIMARY KEY (revision_id, feature_ordinal),
    UNIQUE (revision_id, feature_id)
);
CREATE TABLE named_records (
    record_id TEXT PRIMARY KEY NOT NULL REFERENCES records,
    revision_id TEXT NOT NULL UNIQUE,
    name TEXT NOT NULL,
    name_key TEXT NOT NULL UNIQUE,
    FOREIGN KEY (record_id, revision_id) REFERENCES revisions (record_id, revision_id)
);
CREATE TABLE intakes (
    artifact_id TEXT PRIMARY KEY NOT NULL REFERENCES artifacts,
    source_origin TEXT,
    source_path TEXT,
    interpretation TEXT NOT NULL,
    warnings TEXT NOT NULL,
    biopython_version TEXT NOT NULL,
    match_key TEXT NOT NULL,
    capture_key TEXT NOT NULL,
    is_independent INTEGER NOT NULL CHECK (is_independent IN (0, 1))
);
CREATE UNIQUE INDEX ordinary_intake ON intakes (match_key)
    WHERE source_origin IS NOT NULL AND is_independent = 0;
CREATE INDEX known_intake ON intakes (match_key, is_independent)
    WHERE source_origin IS NOT NULL;
CREATE TABLE intake_revisions (
    artifact_id TEXT NOT NULL REFERENCES intakes,
    source_ordinal INTEGER NOT NULL CHECK (source_ordinal > 0),
    revision_id TEXT NOT NULL UNIQUE,
    PRIMARY KEY (artifact_id, source_ordinal),
    FOREIGN KEY (artifact_id, source_ordinal, revision_id)
        REFERENCES revisions (source_artifact_id, source_ordinal, revision_id)
);
CREATE TABLE requests (
    request_id TEXT PRIMARY KEY NOT NULL,
    kind TEXT NOT NULL CHECK (kind IN ('intake', 'save', 'export')),
    payload TEXT NOT NULL,
    result_id TEXT NOT NULL
);
"""

EXPORT_SCHEMA = """
CREATE TABLE export_requests (
    request_id TEXT PRIMARY KEY NOT NULL REFERENCES requests(request_id),
    source_revision_id TEXT NOT NULL REFERENCES revisions(revision_id),
    destination_path TEXT NOT NULL,
    sha256 TEXT NOT NULL,
    byte_count INTEGER NOT NULL CHECK (byte_count > 0),
    report TEXT NOT NULL,
    producer TEXT NOT NULL,
    producer_version TEXT NOT NULL,
    witness_name TEXT,
    witness_device TEXT,
    witness_inode TEXT,
    witness_directory_inode TEXT,
    artifact_id TEXT UNIQUE REFERENCES artifacts(artifact_id),
    created INTEGER CHECK (created IN (0, 1)),
    CHECK ((artifact_id IS NULL) = (created IS NULL)),
    CHECK ((witness_name IS NULL) = (witness_device IS NULL)),
    CHECK ((witness_name IS NULL) = (witness_inode IS NULL)),
    CHECK ((witness_name IS NULL) = (witness_directory_inode IS NULL))
);
"""

RESTRICTION_SCHEMA = (
    """CREATE TABLE restriction_runs (
        operation_id TEXT PRIMARY KEY NOT NULL,
        template_revision_id TEXT NOT NULL REFERENCES revisions(revision_id),
        payload TEXT NOT NULL,
        payload_sha256 TEXT NOT NULL CHECK (length(payload_sha256) = 64)
    )""",
    """CREATE INDEX restriction_runs_by_input ON restriction_runs (template_revision_id)""",
    """CREATE TABLE restriction_outputs (
        operation_id TEXT NOT NULL REFERENCES restriction_runs(operation_id),
        output_key TEXT NOT NULL,
        revision_id TEXT UNIQUE NOT NULL REFERENCES revisions(revision_id),
        output_ordinal INTEGER NOT NULL CHECK (output_ordinal > 0),
        PRIMARY KEY (operation_id, output_key),
        UNIQUE (operation_id, output_ordinal)
    )""",
)

DIGESTION_SCHEMA = (
    """CREATE TABLE restriction_views (
        operation_id TEXT PRIMARY KEY NOT NULL REFERENCES restriction_runs(operation_id),
        payload TEXT NOT NULL,
        payload_sha256 TEXT NOT NULL CHECK (length(payload_sha256) = 64)
    )""",
    """CREATE TABLE portable_sources (
        artifact_id TEXT PRIMARY KEY NOT NULL REFERENCES artifacts(artifact_id)
    )""",
    """CREATE TABLE portable_intake_revisions (
        artifact_id TEXT NOT NULL REFERENCES portable_sources(artifact_id),
        source_ordinal INTEGER NOT NULL CHECK (source_ordinal > 0),
        revision_id TEXT NOT NULL UNIQUE,
        PRIMARY KEY (artifact_id, source_ordinal),
        FOREIGN KEY (artifact_id, source_ordinal, revision_id)
            REFERENCES revisions (source_artifact_id, source_ordinal, revision_id)
    )""",
    """CREATE TABLE restriction_origins (
        record_id TEXT PRIMARY KEY NOT NULL REFERENCES records(record_id),
        operation_id TEXT NOT NULL,
        output_key TEXT NOT NULL,
        was_gap INTEGER NOT NULL CHECK (was_gap IN (0, 1))
    )""",
)

PCR_SCHEMA = (
    """CREATE TABLE pcr_primer_revisions (
        revision_id TEXT PRIMARY KEY NOT NULL,
        payload TEXT NOT NULL,
        payload_sha256 TEXT NOT NULL CHECK (length(payload_sha256) = 64)
    )""",
    """CREATE TABLE pcr_runs (
        operation_id TEXT PRIMARY KEY NOT NULL,
        template_revision_id TEXT NOT NULL REFERENCES revisions(revision_id),
        forward_primer_revision_id TEXT NOT NULL REFERENCES pcr_primer_revisions(revision_id),
        reverse_primer_revision_id TEXT NOT NULL REFERENCES pcr_primer_revisions(revision_id),
        payload TEXT NOT NULL,
        payload_sha256 TEXT NOT NULL CHECK (length(payload_sha256) = 64)
    )""",
    """CREATE INDEX pcr_runs_by_input ON pcr_runs (template_revision_id)""",
    """CREATE INDEX pcr_runs_by_forward_primer ON pcr_runs (forward_primer_revision_id)""",
    """CREATE INDEX pcr_runs_by_reverse_primer ON pcr_runs (reverse_primer_revision_id)""",
    """CREATE TABLE pcr_outputs (
        operation_id TEXT NOT NULL REFERENCES pcr_runs(operation_id),
        output_key TEXT NOT NULL,
        revision_id TEXT UNIQUE NOT NULL REFERENCES revisions(revision_id),
        output_ordinal INTEGER NOT NULL CHECK (output_ordinal > 0),
        PRIMARY KEY (operation_id, output_key),
        UNIQUE (operation_id, output_ordinal)
    )""",
    """CREATE TABLE pcr_views (
        operation_id TEXT PRIMARY KEY NOT NULL REFERENCES pcr_runs(operation_id),
        payload TEXT NOT NULL,
        payload_sha256 TEXT NOT NULL CHECK (length(payload_sha256) = 64)
    )""",
)

ANNOTATION_SCHEMA = """
CREATE TABLE IF NOT EXISTS annotation_steps (
    child_revision_id TEXT PRIMARY KEY NOT NULL REFERENCES revisions (revision_id),
    parent_revision_id TEXT NOT NULL REFERENCES revisions (revision_id),
    is_name_only INTEGER NOT NULL CHECK (is_name_only IN (0, 1)),
    CHECK (child_revision_id <> parent_revision_id)
)
"""

END_MODIFICATION_SCHEMA = """
CREATE TABLE IF NOT EXISTS end_modification_steps (
    child_revision_id TEXT PRIMARY KEY NOT NULL REFERENCES revisions (revision_id),
    parent_revision_id TEXT NOT NULL REFERENCES revisions (revision_id),
    modification_kind TEXT NOT NULL CHECK (modification_kind IN ('CIP', 'PNK', 'Blunt')),
    retained_start INTEGER NOT NULL CHECK (retained_start >= 0),
    retained_end INTEGER NOT NULL CHECK (retained_end > retained_start),
    CHECK (child_revision_id <> parent_revision_id)
)
"""

DECLARED_PARENT_SCHEMA = """
CREATE TABLE IF NOT EXISTS declared_parents (
    child_revision_id TEXT NOT NULL REFERENCES named_records(revision_id),
    ordinal INTEGER NOT NULL CHECK (typeof(ordinal) = 'integer' AND ordinal >= 0),
    parent_revision_id TEXT NOT NULL REFERENCES named_records(revision_id),
    source_start INTEGER, source_end INTEGER, product_start INTEGER, product_end INTEGER,
    orientation INTEGER CHECK (orientation IS NULL OR orientation IN (-1, 1)),
    PRIMARY KEY (child_revision_id, ordinal),
    CHECK (child_revision_id <> parent_revision_id),
    CHECK ((source_start IS NULL AND source_end IS NULL AND product_start IS NULL AND product_end IS NULL)
        OR (typeof(source_start) = 'integer' AND typeof(source_end) = 'integer'
            AND typeof(product_start) = 'integer' AND typeof(product_end) = 'integer'
            AND source_start >= 0 AND product_start >= 0 AND source_start < source_end
            AND (source_end - source_start) = (product_end - product_start)))
)
"""

SAVED_PAIR_SCHEMA = (
    """CREATE TABLE IF NOT EXISTS saved_primer_pairs (
        pair_id TEXT PRIMARY KEY NOT NULL CHECK (length(trim(pair_id)) > 0),
        name TEXT,
        forward_primer_revision_id TEXT REFERENCES pcr_primer_revisions(revision_id),
        reverse_primer_revision_id TEXT REFERENCES pcr_primer_revisions(revision_id),
        CHECK ((name IS NULL AND forward_primer_revision_id IS NULL AND reverse_primer_revision_id IS NULL)
            OR (name IS NOT NULL AND length(trim(name)) > 0
                AND forward_primer_revision_id IS NOT NULL AND reverse_primer_revision_id IS NOT NULL))
    )""",
    "CREATE INDEX IF NOT EXISTS saved_pairs_by_forward ON saved_primer_pairs (forward_primer_revision_id)",
    "CREATE INDEX IF NOT EXISTS saved_pairs_by_reverse ON saved_primer_pairs (reverse_primer_revision_id)",
)

ASSEMBLY_SCHEMA = (
    """CREATE TABLE IF NOT EXISTS assembly_runs (
        operation_id TEXT PRIMARY KEY NOT NULL CHECK (length(trim(operation_id)) > 0),
        payload TEXT NOT NULL,
        payload_sha256 TEXT NOT NULL CHECK (length(payload_sha256) = 64)
    )""",
    """CREATE TABLE IF NOT EXISTS assembly_inputs (
        operation_id TEXT NOT NULL REFERENCES assembly_runs(operation_id),
        input_ordinal INTEGER NOT NULL CHECK (typeof(input_ordinal) = 'integer' AND input_ordinal > 0),
        occurrence_id TEXT NOT NULL CHECK (length(trim(occurrence_id)) > 0),
        role TEXT NOT NULL CHECK (role IN ('backbone', 'insert')),
        input_revision_id TEXT NOT NULL REFERENCES revisions(revision_id),
        orientation INTEGER NOT NULL CHECK (orientation IN (-1, 1)),
        preparation_operation_id TEXT,
        preparation_output_key TEXT,
        PRIMARY KEY (operation_id, input_ordinal),
        UNIQUE (operation_id, occurrence_id),
        CHECK ((preparation_operation_id IS NULL AND preparation_output_key IS NULL)
            OR (preparation_operation_id IS NOT NULL AND preparation_output_key IS NOT NULL
                AND length(trim(preparation_operation_id)) > 0
                AND length(trim(preparation_output_key)) > 0))
    )""",
    "CREATE INDEX IF NOT EXISTS assembly_inputs_by_revision ON assembly_inputs (input_revision_id)",
    """CREATE TABLE IF NOT EXISTS assembly_outputs (
        operation_id TEXT NOT NULL REFERENCES assembly_runs(operation_id),
        output_key TEXT NOT NULL CHECK (length(trim(output_key)) > 0),
        revision_id TEXT UNIQUE NOT NULL REFERENCES revisions(revision_id),
        output_ordinal INTEGER NOT NULL CHECK (typeof(output_ordinal) = 'integer' AND output_ordinal > 0),
        PRIMARY KEY (operation_id, output_key),
        UNIQUE (operation_id, output_ordinal)
    )""",
)


SEQUENCING_SCHEMA = (
    """CREATE TABLE trace_attachments (
        revision_id TEXT NOT NULL REFERENCES revisions(revision_id),
        ordinal INTEGER NOT NULL CHECK (typeof(ordinal) = 'integer' AND ordinal > 0),
        artifact_id TEXT NOT NULL REFERENCES artifacts(artifact_id),
        source_sha256 TEXT NOT NULL CHECK (length(source_sha256) = 64),
        trace_index INTEGER NOT NULL CHECK (typeof(trace_index) = 'integer' AND trace_index >= 0),
        placement TEXT NOT NULL,
        placement_sha256 TEXT NOT NULL CHECK (length(placement_sha256) = 64),
        PRIMARY KEY (revision_id, source_sha256, trace_index),
        UNIQUE (revision_id, ordinal)
    )""",
    "CREATE INDEX trace_attachments_by_source ON trace_attachments (artifact_id)",
)


GIBSON_SCHEMA = (
    """CREATE TABLE gibson_records (
        revision_id TEXT PRIMARY KEY NOT NULL REFERENCES named_records(revision_id)
    )""",
    """CREATE TABLE gibson_record_parents (
        revision_id TEXT NOT NULL REFERENCES gibson_records(revision_id),
        ordinal INTEGER NOT NULL CHECK (typeof(ordinal) = 'integer' AND ordinal >= 0),
        parent_revision_id TEXT NOT NULL REFERENCES named_records(revision_id),
        PRIMARY KEY (revision_id, ordinal),
        CHECK (revision_id <> parent_revision_id)
    )""",
)


GIBSON_DESIGN_SCHEMA = (
    """CREATE TABLE IF NOT EXISTS gibson_designs (
        design_id TEXT PRIMARY KEY NOT NULL,
        product_revision_id TEXT NOT NULL UNIQUE REFERENCES named_records(revision_id),
        construct_name TEXT NOT NULL,
        created_at TEXT NOT NULL,
        payload_json TEXT NOT NULL
    )""",
)


GOLDEN_GATE_SCHEMA = (
    """CREATE TABLE IF NOT EXISTS golden_gate_records (
        revision_id TEXT PRIMARY KEY NOT NULL REFERENCES named_records(revision_id)
    )""",
    """CREATE TABLE IF NOT EXISTS golden_gate_record_parents (
        revision_id TEXT NOT NULL REFERENCES golden_gate_records(revision_id),
        slot_ordinal INTEGER NOT NULL CHECK (typeof(slot_ordinal) = 'integer' AND slot_ordinal >= 0),
        part_role TEXT NOT NULL CHECK (part_role IN ('backbone', 'insert')),
        parent_revision_id TEXT NOT NULL REFERENCES named_records(revision_id),
        PRIMARY KEY (revision_id, slot_ordinal),
        CHECK (revision_id <> parent_revision_id)
    )""",
    "CREATE INDEX IF NOT EXISTS golden_gate_record_parents_by_parent ON golden_gate_record_parents (parent_revision_id)",
    """CREATE TABLE IF NOT EXISTS golden_gate_designs (
        design_id TEXT PRIMARY KEY NOT NULL,
        product_revision_id TEXT NOT NULL UNIQUE REFERENCES golden_gate_records(revision_id),
        snapshot_version INTEGER NOT NULL CHECK (typeof(snapshot_version) = 'integer' AND snapshot_version >= 1),
        construct_name TEXT NOT NULL,
        created_at TEXT NOT NULL,
        payload_json TEXT NOT NULL
    )""",
)


def createProjectSchemaScript() -> str:
    """Return the complete transactional DDL script for a fresh project database."""
    runSchema = ";".join(
        (*RESTRICTION_SCHEMA, *DIGESTION_SCHEMA, *PCR_SCHEMA, *ASSEMBLY_SCHEMA,
         ANNOTATION_SCHEMA, TRANSLATION_PREFERENCES_SCHEMA, DECLARED_PARENT_SCHEMA,
         *SAVED_PAIR_SCHEMA),
    )
    return (
        f"PRAGMA synchronous=FULL; PRAGMA fullfsync=ON; BEGIN IMMEDIATE;"
        f"PRAGMA application_id={APPLICATION_ID}; PRAGMA user_version={PROJECT_TABLE_VERSION};"
        f"{CORE_SCHEMA}{EXPORT_SCHEMA}{runSchema};COMMIT;"
    )


def upgradeProjectSchema(
    connection: sqlite3.Connection,
    version: int,
    *,
    errorType: type[ValueError] = ValueError,
) -> None:
    """Upgrade an older project schema up to PROJECT_TABLE_VERSION inside a write transaction."""
    if not 1 <= version <= SCHEMA_VERSION:
        raise errorType(f"Unsupported project schema version {version}.")
    if version < 2:
        connection.execute(f"ALTER TABLE records ADD COLUMN {PREFERRED_NAME_COLUMN}")
        if connection.execute("PRAGMA integrity_check('records')").fetchone()[0] != "ok":
            raise errorType("Could not validate the upgraded project records.")
    if version < 3:
        for statement in RESTRICTION_SCHEMA:
            connection.execute(statement)
    if version < 4:
        for statement in DIGESTION_SCHEMA:
            connection.execute(statement)
    if version < 5:
        for statement in PCR_SCHEMA:
            connection.execute(statement)
    if version < 6:
        featureColumns = {row[1] for row in connection.execute(
            "PRAGMA table_info(revision_features)",
        )}
        if "annotation_payload" not in featureColumns:
            connection.execute("ALTER TABLE revision_features ADD COLUMN annotation_payload TEXT")
        connection.execute(ANNOTATION_SCHEMA)
        if connection.execute("PRAGMA foreign_key_check").fetchone() is not None:
            raise errorType("Could not validate the upgraded project references.")
    if version < 7:
        connection.execute(TRANSLATION_PREFERENCES_SCHEMA)
    if version < 8:
        connection.execute(DECLARED_PARENT_SCHEMA)
    if version < 9:
        for statement in SAVED_PAIR_SCHEMA:
            connection.execute(statement)
        connection.execute(f"PRAGMA user_version = {PROJECT_TABLE_VERSION}")
