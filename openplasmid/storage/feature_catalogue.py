"""Read-only queries and exact DNA identification for a feature catalogue."""

from collections.abc import Callable, Iterator
from hashlib import sha256
from itertools import chain, groupby
from operator import itemgetter
from pathlib import Path
import sqlite3

from openplasmid.data import DATABASE_DIRECTORY
from openplasmid.domain.catalogues import (
    FeatureHit,
    FeatureMatch,
    FeatureRecord,
    FeatureSource,
    MatchStrand,
)
from openplasmid.domain.features import LabelEvidence
from openplasmid.domain.validation import DNA_ALPHABET, isSha256Hex, isValidIdentity
from openplasmid.operations.conversion import reverseComplementBases
from openplasmid.storage.catalogues import openReadOnlyCatalogue


DEFAULT_FEATURE_CATALOGUE_PATH = DATABASE_DIRECTORY / "features/features.sqlite3"
_REQUIRED_COLUMNS = {
    "sources": ("id", "title", "url", "license", "license_url", "attribution"),
    "features": ("id", "label", "kind", "source_id", "source_record", "length_bp",
                 "sequence_sha256", "topology"),
    "aliases": ("feature_id", "alias"),
}
_SELECT_FEATURES = """
    SELECT f.id, f.label, f.kind, f.source_record, f.length_bp, f.sequence_sha256, f.topology,
           s.id AS source_id, s.title, s.url, s.license, s.license_url, s.attribution, a.alias
    FROM features f JOIN sources s ON s.id = f.source_id
    LEFT JOIN aliases a ON a.feature_id = f.id
"""
_ORDER_FEATURES = " ORDER BY f.id, a.alias COLLATE NOCASE, a.alias"


def _normalizeDna(sequence: str, circular: bool) -> str:
    if type(circular) is not bool:
        raise ValueError("circular must be a boolean.")
    if not isinstance(sequence, str) or not sequence.isascii():
        raise ValueError("Supply a DNA string using IUPAC letters.")
    dna = sequence.upper()
    if set(dna) - DNA_ALPHABET:
        raise ValueError("Supply a DNA string using IUPAC letters.")
    return dna


def _leastRotation(sequence: str) -> str:
    """Find the lexicographically least rotation of a nonempty string in linear time."""
    length = len(sequence)
    doubled = sequence + sequence
    first, second, matched = 0, 1, 0
    while first < length and second < length and matched < length:
        firstBase, secondBase = doubled[first + matched], doubled[second + matched]
        if firstBase == secondBase:
            matched += 1
            continue
        # The losing start and the next `matched` starts cannot be minimal.
        if firstBase > secondBase:
            first = max(first + matched + 1, second + 1)
        else:
            second = max(second + matched + 1, first + 1)
        matched = 0
    start = min(first, second)
    return doubled[start:start + length]


def _orientedSequences(dna: str, circular: bool) -> tuple[str, str]:
    reverse = reverseComplementBases(dna, "DNA")
    if circular:
        return _leastRotation(dna), _leastRotation(reverse)
    return dna, reverse


def _fingerprint(dna: str) -> str:
    return sha256(dna.encode("ascii")).hexdigest()


def sequenceFingerprint(sequence: str, *, circular: bool = False) -> str:
    """Hash uppercase IUPAC DNA, interpreting ambiguity symbols literally.

    Linear fingerprints preserve the supplied orientation. Circular fingerprints
    use the lexicographically least rotation across both orientations. Empty DNA,
    invalid symbols and a non-boolean circular flag raise ValueError.
    """
    dna = _normalizeDna(sequence, circular)
    if not dna:
        raise ValueError("A sequence fingerprint requires at least one DNA base.")
    if circular:
        dna = min(_orientedSequences(dna, circular))
    return _fingerprint(dna)


class FeatureCatalogue:
    """Open one explicit SQLite snapshot read-only. Use as a context manager or close."""

    def __init__(self, path: str | Path) -> None:
        """Open a schema-1 database. Raise FileNotFoundError for a missing path."""
        self.path = Path(path).resolve()
        self._connection, self._release = openReadOnlyCatalogue(
            self.path, requiredColumns=_REQUIRED_COLUMNS, label="feature catalogue",
        )
        try:
            self._validateRows()
        except (sqlite3.Error, ValueError) as error:
            self.close()
            raise ValueError(f"Invalid feature catalogue: {error}") from error

    def _validateRows(self) -> None:
        connection = self._requireConnection()
        badFeature = connection.execute(
            "SELECT 1 FROM features WHERE "
            "typeof(id) != 'text' OR length(trim(id)) = 0 OR "
            "typeof(source_id) != 'text' OR length(trim(source_id)) = 0 OR "
            "typeof(label) != 'text' OR length(trim(label)) = 0 OR "
            "typeof(kind) != 'text' OR length(trim(kind)) = 0 OR "
            "typeof(topology) != 'text' OR topology NOT IN ('linear', 'circular') OR "
            "typeof(length_bp) != 'integer' OR length_bp <= 0 OR "
            "typeof(sequence_sha256) != 'text' OR length(sequence_sha256) != 64 "
            "LIMIT 1"
        ).fetchone()
        if badFeature is not None:
            raise ValueError("Feature catalogue contains invalid feature row types or bounds.")
        badSource = connection.execute(
            "SELECT 1 FROM sources WHERE "
            "typeof(id) != 'text' OR length(trim(id)) = 0 OR "
            "typeof(title) != 'text' OR length(trim(title)) = 0 "
            "LIMIT 1"
        ).fetchone()
        if badSource is not None:
            raise ValueError("Feature catalogue contains invalid source metadata.")
        for row in connection.execute("SELECT id, title, url, license, license_url, attribution FROM sources"):
            if any(not isValidIdentity(value) for value in row):
                raise ValueError("Feature catalogue contains invalid source identifier or attribution text.")
        for featureId, label, kind, sourceId, sourceRecord in connection.execute(
            "SELECT id, label, kind, source_id, source_record FROM features"
        ):
            if any(not isValidIdentity(value) for value in (featureId, label, kind, sourceId, sourceRecord)):
                raise ValueError(
                    f"Feature {featureId!r} requires nonblank, NUL-free source_record and identity fields."
                )
        for featureId, alias in connection.execute("SELECT feature_id, alias FROM aliases"):
            if not isValidIdentity(featureId) or not isValidIdentity(alias):
                raise ValueError("Feature catalogue contains an invalid alias identifier.")
        for (digest,) in connection.execute("SELECT DISTINCT sequence_sha256 FROM features"):
            if not isSha256Hex(digest):
                raise ValueError("Feature catalogue contains an invalid SHA-256 sequence digest.")

    def _requireConnection(self) -> sqlite3.Connection:
        if self._connection is None:
            raise ValueError("This feature catalogue is closed.")
        return self._connection

    @property
    def release(self) -> str:
        """SHA-256 of the SQLite snapshot supplying this reader's exact matches."""
        self._requireConnection()
        return self._release

    @staticmethod
    def _source(row: sqlite3.Row) -> FeatureSource:
        return FeatureSource(
            id=row["source_id"], title=row["title"], url=row["url"], license=row["license"],
            licenseUrl=row["license_url"], attribution=row["attribution"],
        )

    def _records(self, rows: sqlite3.Cursor) -> Iterator[FeatureRecord]:
        for _, values in groupby(rows, key=itemgetter("id")):
            row = next(values)
            aliases = tuple(value["alias"] for value in chain((row,), values)
                            if value["alias"] is not None)
            yield FeatureRecord(
                id=row["id"], label=row["label"], kind=row["kind"], source=self._source(row),
                sourceRecord=row["source_record"], lengthBp=row["length_bp"],
                sequenceSha256=row["sequence_sha256"], topology=row["topology"], aliases=aliases,
            )

    def sources(self) -> tuple[FeatureSource, ...]:
        """List provenance entries in source ID order, even if they have no references."""
        rows = self._requireConnection().execute(
            "SELECT id AS source_id, title, url, license, license_url, attribution "
            "FROM sources ORDER BY id"
        )
        return tuple(self._source(row) for row in rows)

    def get(self, featureId: str) -> FeatureRecord:
        """Look up a feature by exact ID. Raise KeyError if the ID is absent."""
        if not isinstance(featureId, str) or not featureId.strip():
            raise ValueError("Choose a nonempty feature ID.")
        rows = self._requireConnection().execute(
            _SELECT_FEATURES + " WHERE f.id = ?" + _ORDER_FEATURES, (featureId,),
        )
        record = next(self._records(rows), None)
        if record is None:
            raise KeyError(featureId)
        return record

    def corroboratesLabel(self, evidence: LabelEvidence) -> bool:
        """Verify a recorded label against the same catalogue release and reference row."""
        if self.release != evidence.catalogueRelease:
            return False
        try:
            record = self.get(evidence.referenceId)
        except KeyError:
            return False
        length = sum(end - start for start, end in evidence.parts)
        return (
            record.topology == "linear"
            and record.lengthBp == length
            and record.source.id == evidence.referenceSourceId
            and record.sourceRecord == evidence.referenceSourceRecord
            and record.sequenceSha256 == evidence.referenceSequenceSha256
        )

    def __iter__(self) -> Iterator[FeatureRecord]:
        """Iterate feature records in ID order while this reader stays open."""
        rows = self._requireConnection().execute(_SELECT_FEATURES + _ORDER_FEATURES)
        return self._records(rows)

    def identify(self, sequence: str, *, circular: bool = False) -> tuple[FeatureMatch, ...]:
        """Identify exactly the supplied DNA by reference length and fingerprint.

        Pass a complete selected interval for linear references or the whole
        molecule for circular references. There is no substring search. Empty DNA
        yields no matches. Invalid DNA or a non-boolean circular flag raises
        ValueError. IUPAC ambiguity symbols compare literally.
        """
        connection = self._requireConnection()
        dna = _normalizeDna(sequence, circular)
        if not dna:
            return ()
        forward, reverse = _orientedSequences(dna, circular)
        strands: dict[str, MatchStrand]
        if forward == reverse:
            strands = {_fingerprint(forward): None}
        elif circular:
            canonical = min(forward, reverse)
            strands = {_fingerprint(canonical): 1 if forward == canonical else -1}
        else:
            strands = {_fingerprint(forward): 1, _fingerprint(reverse): -1}

        topology = "circular" if circular else "linear"
        placeholders = ", ".join("?" for _ in strands)
        rows = connection.execute(
            _SELECT_FEATURES + f" WHERE f.topology = ? AND f.length_bp = ? "
            f"AND f.sequence_sha256 IN ({placeholders})" + _ORDER_FEATURES,
            (topology, len(dna), *strands),
        )
        return tuple(
            FeatureMatch(record, strands[record.sequenceSha256]) for record in self._records(rows)
        )

    def scan(
        self, sequence: str, *, circular: bool = False,
        isCanceled: Callable[[], bool] | None = None,
    ) -> tuple[FeatureHit, ...]:
        """Find exact linear-reference windows on either strand of the supplied DNA.

        Circular sequences can have origin-crossing windows. Use identify with
        circular=True for whole circular references. Hits are ordered by start,
        length, then reference ID. Empty DNA yields no hits. Invalid DNA or a
        non-boolean circular flag raises ValueError. IUPAC symbols compare literally.

        Hashes are computed for both orientations at each possible start and
        distinct eligible reference length. The amount of DNA hashed is bounded
        by twice the sequence length times the sum of those reference lengths.
        Cancellation raises InterruptedError without returning partial matches.
        """
        connection = self._requireConnection()
        if isCanceled is not None and isCanceled():
            raise InterruptedError("Label detection canceled.")
        dna = _normalizeDna(sequence, circular)
        if not dna:
            return ()
        moleculeLength = len(dna)
        rows = connection.execute(
            _SELECT_FEATURES + " WHERE f.topology = 'linear' AND f.length_bp BETWEEN 1 AND ?"
            + _ORDER_FEATURES,
            (moleculeLength,),
        )
        referencesByLength: dict[int, dict[bytes, list[FeatureRecord]]] = {}
        for record in self._records(rows):
            fingerprints = referencesByLength.setdefault(record.lengthBp, {})
            fingerprints.setdefault(bytes.fromhex(record.sequenceSha256), []).append(record)
        if not referencesByLength:
            return ()

        forwardBytes = dna.encode("ascii")
        reverseBytes = reverseComplementBases(dna, "DNA").encode("ascii")
        if circular:
            tailLength = max(referencesByLength) - 1
            forwardBytes += forwardBytes[:tailLength]
            reverseBytes += reverseBytes[:tailLength]
        forward, reverse = memoryview(forwardBytes), memoryview(reverseBytes)
        hits: list[FeatureHit] = []
        for lengthBp, fingerprints in referencesByLength.items():
            positions = moleculeLength if circular else moleculeLength - lengthBp + 1
            for start0 in range(positions):
                if start0 % 256 == 0 and isCanceled is not None and isCanceled():
                    raise InterruptedError("Label detection canceled.")
                end0 = start0 + lengthBp
                # The last forward base is the first base of this reverse window.
                reverseStart = (moleculeLength - end0) % moleculeLength
                forwardDigest = sha256(forward[start0:end0]).digest()
                reverseDigest = sha256(reverse[reverseStart:reverseStart + lengthBp]).digest()
                forwardMatches = fingerprints.get(forwardDigest, ())
                reverseMatches = fingerprints.get(reverseDigest, ())
                if not forwardMatches and not reverseMatches:
                    continue
                if end0 > moleculeLength:
                    segments = ((start0, moleculeLength), (0, end0 - moleculeLength))
                else:
                    segments = ((start0, end0),)
                if forwardDigest == reverseDigest:
                    hits.extend(FeatureHit(record, segments, None) for record in forwardMatches)
                else:
                    hits.extend(FeatureHit(record, segments, 1) for record in forwardMatches)
                    hits.extend(FeatureHit(record, segments, -1) for record in reverseMatches)
        return tuple(sorted(hits, key=lambda hit: (hit.start0, hit.lengthBp, hit.record.id)))

    def close(self) -> None:
        """Close the reader. Repeated calls are harmless."""
        if self._connection is not None:
            self._connection.close()
            self._connection = None

    def __enter__(self) -> "FeatureCatalogue":
        self._requireConnection()
        return self

    def __exit__(self, excType, excValue, traceback) -> None:
        self.close()
