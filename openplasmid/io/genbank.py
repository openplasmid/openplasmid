"""Read, validate, and serialize GenBank DNA records."""

from collections.abc import Callable, Iterator
from copy import deepcopy
from dataclasses import replace
from io import StringIO
from pathlib import Path
import re
from textwrap import wrap
from typing import TextIO

import Bio
from Bio import SeqIO
from Bio.GenBank.Scanner import GenBankScanner
from Bio.Seq import UndefinedSequenceError
from Bio.SeqFeature import Location
from Bio.SeqIO.InsdcIO import GenBankWriter
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.cds_annotations import setExchangeCdsLocation
from openplasmid.domain.features import PublicationReference, canonicalFeature, positionBounds
from openplasmid.domain.provenance import SourceArtifact
from openplasmid.domain.sequence import UNVERIFIED_TRAVERSAL_WARNING, SequenceRevision
from openplasmid.domain.validation import sanitizeAsciiRecordIdentifier
from openplasmid.io.atomic_io import (
    GENBANK_IMPORT_EXTENSIONS,
    MAX_FILE_BYTES,
    MAX_RECORDS,
    SequenceImportResult,
    captureBioWarnings,
    captureSourcePaths,
    decodeFormatText,
    singleStagedRecord,
    validateRecordLimit,
)
from openplasmid.io.snapgene import discardEmptyQualifiers, normalizeSnapgeneCommentLabels


_UNTITLED_TEXT_LABEL = "Untitled sequence"
_GENBANK_LOCUS = re.compile(r"LOCUS {7}(\S+) +([0-9]+) +bp(?: +(.*?))? *\Z")
_GENBANK_DATE = re.compile(r"[0-9]{2}-[A-Z]{3}-[0-9]{4}")
_GENBANK_VERSION = re.compile(r"(\S+)(?: +GI:[0-9]+)?")
_GENBANK_DIVISIONS = frozenset(
    "PRI ROD MAM VRT INV PLN BCT VRL PHG SYN UNA EST PAT STS GSS HTG HTC ENV CON TSA WGS TPA UNK UNC"
    .split()
)
_GENBANK_DNA_DECLARATIONS = frozenset(("DNA", "ds-DNA", "ss-DNA", "ms-DNA"))
_GENBANK_SEQUENCE_LINE = re.compile(r" *([1-9][0-9]*) +([A-Za-z]+(?: +[A-Za-z]+)*) *")
_GENBANK_BASE = r"0*[1-9][0-9]*"
_GENBANK_FUZZY_POSITION = (
    rf"(?:[<>]?{_GENBANK_BASE}|\({_GENBANK_BASE}\.{_GENBANK_BASE}\)"
    rf"|one-of\({_GENBANK_BASE}(?:,{_GENBANK_BASE})+\))"
)
_GENBANK_LOCATION_ATOM = (
    rf"(?:[A-Za-z0-9_.*'|\-]+:)?(?:{_GENBANK_FUZZY_POSITION}\.\.{_GENBANK_FUZZY_POSITION}"
    rf"|{_GENBANK_BASE}\^{_GENBANK_BASE}|[<>]?{_GENBANK_BASE})"
)
_GENBANK_SIMPLE_LOCATION = re.compile(_GENBANK_LOCATION_ATOM)
_GENBANK_LOCATION_PART = rf"(?:{_GENBANK_LOCATION_ATOM}|complement\({_GENBANK_LOCATION_ATOM}\))"
_GENBANK_COMPOUND_LOCATION = re.compile(
    rf"(join|order|bond)\({_GENBANK_LOCATION_PART}(?:,{_GENBANK_LOCATION_PART})+\)"
)
_GENBANK_BETWEEN_BASES = re.compile(
    r"(?:^|(?<=[(,]))(?:([^(),:^]+):)?([0-9]+)\^([0-9]+)(?=$|[,)])"
)
_GENBANK_FEATURE_NAME = re.compile(r"(?=[^A-Za-z]*[A-Za-z])[A-Za-z0-9_'*-]+")
_GENBANK_FEATURE_INDENT = " " * 21
_GENBANK_HEADER_FIELDS = frozenset((
    "DEFINITION", "ACCESSION", "VERSION", "NID", "PID", "DBSOURCE", "KEYWORDS", "SEGMENT",
    "SOURCE", "PROJECT", "DBLINK", "REFERENCE", "COMMENT",
))
_GENBANK_SINGLETON_HEADER_FIELDS = frozenset((
    "DEFINITION", "VERSION", "NID", "PID", "DBSOURCE", "SEGMENT", "SOURCE", "ORGANISM",
))
_GENBANK_REFERENCE_FIELDS = frozenset((
    "AUTHORS", "CONSRTM", "TITLE", "JOURNAL", "MEDLINE", "PUBMED", "REMARK",
))
_GENBANK_SOURCE_ONLY_FIELDS = frozenset((
    "PRIMARY", "BASE COUNT", "WGS", "WGS_SCAFLD", "TSA", "TLS",
))
_GENBANK_CORE_ANNOTATIONS = {
    "accession", "accessions", "genbank_version", "sequence_version", "references",
    "molecule_type", "topology", "date", "data_file_division",
}


def _genbankFrames(text: str, maxRecords: int) -> Iterator[list[str]]:
    """Find complete records without SeqIO's permissive search for the next LOCUS."""
    lines = []
    ordinal = 1
    for lineNumber, rawLine in enumerate(StringIO(text, newline=None), start=1):
        line = rawLine.rstrip("\n")
        isLocus = re.match(r"LOCUS(?:[ \t]|$)", line) is not None
        if not lines:
            if not line.strip():
                continue
            if not isLocus:
                raise ValueError(
                    f"GenBank record {ordinal}: expected LOCUS, found unexpected content "
                    f"at line {lineNumber}."
                )
            if ordinal > maxRecords:
                raise ValueError(
                    f"GenBank record {ordinal} exceeds the limit of {maxRecords} records."
                )
        elif isLocus:
            raise ValueError(f"GenBank record {ordinal}: missing // terminator before the next LOCUS.")
        if "\x00" in line:
            raise ValueError(f"GenBank record {ordinal}: unexpected NUL at line {lineNumber}.")
        lines.append(line)
        if line.rstrip() == "//":
            yield lines
            lines = []
            ordinal += 1
    if lines:
        raise ValueError(f"GenBank record {ordinal}: missing // terminator.")
    if ordinal == 1:
        raise ValueError("The file contains no GenBank records.")


def _genbankLocus(line: str) -> tuple[str, int, str, str | None, str | None, str | None]:
    match = _GENBANK_LOCUS.fullmatch(line)
    if match is None:
        raise ValueError("Malformed LOCUS or unsupported sequence units. GenBank requires DNA in bp.")
    name, lengthText, declarationFields = match.groups()
    length = int(lengthText)
    if not length:
        raise ValueError("LOCUS declares an empty sequence.")
    fields = (declarationFields or "").split()
    if not fields or fields[0] not in _GENBANK_DNA_DECLARATIONS:
        raise ValueError(
            "LOCUS requires a supported DNA molecule declaration (DNA, ds-DNA, ss-DNA, or ms-DNA)."
        )
    declaration = fields.pop(0)
    date = fields.pop() if fields and _GENBANK_DATE.fullmatch(fields[-1]) else None
    division = fields.pop() if fields and fields[-1] in _GENBANK_DIVISIONS else None
    if fields not in ([], ["linear"], ["circular"]):
        raise ValueError(
            f"LOCUS has an invalid explicit topology or unrecognized fields: {' '.join(fields)!r}."
        )
    return name, length, declaration, fields[0] if fields else None, division, date


def _genbankSections(lines: list[str]) -> tuple[list[str], slice, list[str]]:
    """Find the header fields, feature table slice and ORIGIN lines in one frame."""
    headers = []
    featureStart = None
    featureEnd = None
    for index, line in enumerate(lines[1:-1], start=1):
        key = line[:12].rstrip()
        if key == "CONTIG":
            raise ValueError("CONTIG specifies undefined sequence data. Defined ORIGIN bases are required.")
        if key == "ORIGIN":
            featureStart = index if featureStart is None else featureStart
            featureEnd = index if featureEnd is None else featureEnd
            return headers, slice(featureStart, featureEnd), lines[index + 1:-1]
        if line.strip().split() == ["FEATURES", "Location/Qualifiers"] or line.startswith(
            "FEATURES"
        ):
            if not line.startswith("FEATURES"):
                raise ValueError("Malformed indentation before the FEATURES table.")
            if featureStart is not None:
                raise ValueError("Duplicate FEATURES table.")
            featureStart = index
        elif featureStart is None:
            headers.append(line)
        elif featureEnd is not None:
            if line.strip():
                raise ValueError("Unexpected content after BASE COUNT before ORIGIN.")
        elif key == "BASE COUNT":
            featureEnd = index
            headers.append(line)
    raise ValueError("Defined ORIGIN bases are required.")


def _genbankOrigin(lines: list[str], length: int) -> str:
    chunks = []
    offset = 0
    for line in lines:
        match = _GENBANK_SEQUENCE_LINE.fullmatch(line)
        if match is None:
            raise ValueError("Invalid ORIGIN sequence line.")
        if int(match[1]) != offset + 1:
            raise ValueError(f"Invalid ORIGIN line coordinate. Expected {offset + 1}.")
        letters = match[2].replace(" ", "")
        chunks.append(letters)
        offset += len(letters)
    if offset != length:
        raise ValueError(f"LOCUS declared length {length} does not match {offset} ORIGIN bases.")
    return "".join(chunks)


def _genbankFeatureLines(lines: list[str]) -> Iterator[tuple[str, list[str]]]:
    if lines and lines[0].split() != ["FEATURES", "Location/Qualifiers"]:
        raise ValueError("Malformed FEATURES table header.")
    key = None
    payload = []
    ordinal = 1
    for line in lines[1:]:
        if not line.strip():
            continue
        if line.startswith(_GENBANK_FEATURE_INDENT) and key is not None:
            payload.append(line[21:].strip())
        elif line.startswith(" " * 5) and line[5:21].strip() and len(line) > 21:
            if key is not None:
                yield key, payload
                ordinal += 1
            key = line[5:21].strip()
            payload = [line[21:].strip()]
        else:
            raise ValueError(f"Feature {ordinal}: malformed feature table line.")
    if key is not None:
        yield key, payload


def _genbankQualifierLayout(lines: list[str]) -> list[str]:
    """Unfold quoted values where a physical line ends with an escaped quote."""
    parserLines = []
    pending = []
    merged = []
    isOpen = False
    needsUnfolding = False
    for line in lines:
        payload = line[21:].strip() if line.startswith(_GENBANK_FEATURE_INDENT) else ""
        if not line.strip():
            if not pending:
                parserLines.append(line)
            continue
        if pending and payload:
            previous = pending[-1].rstrip()
            trailingQuotes = len(previous) - len(previous.rstrip('"'))
            splitEscape = trailingQuotes % 2 == 1 and payload.startswith('"')
            if isOpen or splitEscape:
                pending.append(line)
                merged.append(payload if splitEscape else " " + payload)
                isOpen = isOpen != (payload.count('"') % 2 == 1)
                needsUnfolding = needsUnfolding or trailingQuotes > 0
                continue
        # Biopython stops a quoted value at any newline preceded by a quote.
        parserLines.extend(("".join(merged),) if needsUnfolding else pending)
        pending.clear()
        merged.clear()
        needsUnfolding = False
        value = payload.partition("=")[2].lstrip()
        if payload.startswith("/") and value.startswith('"'):
            pending.append(line)
            merged.append(line.rstrip())
            isOpen = value.count('"') % 2 == 1
        else:
            parserLines.append(line)
    parserLines.extend(("".join(merged),) if needsUnfolding else pending)
    return parserLines


def _checkedGenbankLocation(text: str, length: int, topology: str | None) -> Location:
    expression = text
    if text.startswith("complement(") and text.endswith(")"):
        expression = text.removeprefix("complement(").removesuffix(")")
    compound = _GENBANK_COMPOUND_LOCATION.fullmatch(expression)
    if compound is None and _GENBANK_SIMPLE_LOCATION.fullmatch(expression) is None:
        raise ValueError(f"Malformed location {text!r}.")
    betweenBaseCount = 0
    for match in _GENBANK_BETWEEN_BASES.finditer(text):
        remote, leftText, rightText = match.groups()
        left, right = int(leftText), int(rightText)
        if remote and right == 1:
            raise ValueError(f"Cannot verify remote origin in between-base location {text!r}.")
        isAdjacent = 0 < left and right == left + 1 and (remote is not None or right <= length)
        isOrigin = remote is None and topology == "circular" and left == length and right == 1
        if not (isAdjacent or isOrigin):
            raise ValueError(f"Invalid between-base location {text!r}.")
        betweenBaseCount += 1
    with captureBioWarnings(Bio.BiopythonParserWarning) as notices:
        location = Location.fromstring(text, length=length, circular=topology == "circular")
    expectedOperator = compound[1] if compound else None
    if notices or getattr(location, "operator", None) != expectedOperator:
        raise ValueError(f"Unsupported location semantics in {text!r}.")
    if sum(part.start == part.end for part in location.parts) != betweenBaseCount:
        raise ValueError(f"Location {text!r} has a reversed or empty range.")
    for part in location.parts:
        if part.start == part.end:
            continue
        starts = positionBounds(part.start, validateOrder=True)
        ends = positionBounds(part.end, validateOrder=True)
        if min(starts) < 0 or min(ends) < 1:
            raise ValueError(f"Location {text!r} uses a non-positive base coordinate.")
        isLocal = part.ref is None and part.ref_db is None
        if isLocal and (max(starts) >= length or max(ends) > length):
            raise ValueError(f"Local location {text!r} lies outside its {length} bases.")
    return location


def _genbankFeatures(
    lines: list[str], length: int, topology: str | None,
) -> Iterator[tuple[str, Location, list[tuple[str, str | None]]]]:
    scanner = GenBankScanner()
    for index, (key, linesForFeature) in enumerate(_genbankFeatureLines(lines), start=1):
        try:
            if _GENBANK_FEATURE_NAME.fullmatch(key) is None:
                raise ValueError(f"Invalid feature key {key!r}.")
            _, locationText, qualifiers = scanner.parse_feature(key, linesForFeature)
            location = _checkedGenbankLocation(
                re.sub(r"(?<=,)[ \t]+", "", locationText), length, topology,
            )
            for qualifier, value in qualifiers:
                if _GENBANK_FEATURE_NAME.fullmatch(qualifier) is None:
                    raise ValueError(f"Invalid qualifier key {qualifier!r}.")
                if value is not None and '"' in value and (
                    len(value) < 2 or value[0] != '"' or value[-1] != '"'
                    or '"' in value[1:-1].replace('""', "")
                ):
                    raise ValueError(f"Qualifier /{qualifier} has malformed double quotes.")
        except (ValueError, AssertionError, IndexError) as error:
            raise ValueError(f"Feature {index}: invalid location or qualifier. {error}") from error
        yield key, location, qualifiers


def _genbankQualifierFlags(
    parsed: dict[str, str | None | list[str | None]], raw: list[tuple[str, str | None]],
) -> None:
    """Restore valueless tokens using scanner evidence and SeqIO's cleaned text."""
    byKey: dict[str, list[bool]] = {}
    for key, value in raw:
        byKey.setdefault(key, []).append(value is None)
    for key, flags in byKey.items():
        if not any(flags):
            continue
        values = parsed[key]
        if not isinstance(values, list) or len(values) != flags.count(False) + flags[0]:
            raise ValueError(f"The parser changed the number of values for qualifier /{key}.")
        # SeqIO inserts one empty placeholder only when the first token is a flag.
        texts = iter(values[int(flags[0]):])
        parsed[key] = [None if isFlag else next(texts) for isFlag in flags] if len(flags) > 1 else None


def _genbankRecord(lines: list[str], warnings: list[str]) -> SeqRecord:
    name, length, declaration, topology, division, date = _genbankLocus(lines[0])
    headers, featureSection, sequenceLines = _genbankSections(lines)
    fields, links = _genbankHeaders(headers)
    letters = _genbankOrigin(sequenceLines, length)
    featureLines = _genbankQualifierLayout(lines[featureSection])
    # The frame is a parser view. SourceArtifact and captureBytes retain the original bytes.
    lines[featureSection] = featureLines
    with captureBioWarnings(Bio.BiopythonParserWarning) as notices:
        features = list(_genbankFeatures(featureLines, length, topology))
        try:
            record = SeqIO.read(StringIO("\n".join(lines) + "\n"), "genbank")
        except AttributeError as error:
            raise ValueError("The parser could not read the GenBank record header or features.") from error
    warnings.extend(str(notice.message) for notice in notices)
    if record.name != name or str(record.seq) != letters.upper():
        raise ValueError("The parser did not preserve the LOCUS name or ORIGIN letters.")
    if len(record.features) != len(features):
        raise ValueError("The parser changed the feature count.")
    for index, (feature, (key, location, qualifiers)) in enumerate(
        zip(record.features, features, strict=True), start=1,
    ):
        if feature.type != key or feature.location != location:
            raise ValueError(f"Feature {index}: the parser changed its key or location semantics.")
        try:
            _genbankQualifierFlags(feature.qualifiers, qualifiers)
        except (KeyError, ValueError) as error:
            raise ValueError(f"Feature {index}: {error}") from error
    _genbankMetadata(record, fields, links, warnings)
    for key, value in (
        ("molecule_type", declaration), ("topology", topology),
        ("data_file_division", division), ("date", date),
    ):
        if value is not None:
            record.annotations[key] = value
        else:
            record.annotations.pop(key, None)
    if letters != letters.upper():
        warnings.append("GenBank ORIGIN letters were normalized to uppercase.")
    return record


def _isGenbankIdentifier(value: object) -> bool:
    return (
        isinstance(value, str) and value.isascii() and value.isprintable()
        and not any(character.isspace() for character in value)
        and any(character.isalnum() for character in value)
        and ";" not in value and not value.startswith("GI:")
    )


def _validateGenbankHeaderField(
    field: str,
    prefix: str,
    value: str,
    section: str,
    fields: dict[str, list[str]],
    citationIdentifiers: set[str],
) -> str:
    parent = ""
    if field in _GENBANK_REFERENCE_FIELDS:
        parent = "REFERENCE"
    elif field == "ORGANISM":
        parent = "SOURCE"
    if parent:
        if section != parent:
            raise ValueError(f"GenBank header {field} requires a preceding {parent} field.")
        if len(prefix) - len(field) not in (2, 3):
            raise ValueError(f"Invalid indentation for GenBank header {field}.")
    elif prefix == field and (
        field in _GENBANK_HEADER_FIELDS or field in _GENBANK_SOURCE_ONLY_FIELDS
    ):
        section = field
    else:
        raise ValueError(f"Unexpected content in the GenBank record header: {prefix!r}.")
    if field in _GENBANK_SINGLETON_HEADER_FIELDS and field in fields:
        raise ValueError(f"Duplicate GenBank {field} header.")
    if field == "VERSION" and value not in ("", ".", "<unknown id>"):
        version = _GENBANK_VERSION.fullmatch(value)
        if version is None or not _isGenbankIdentifier(version[1]):
            raise ValueError("Invalid GenBank VERSION. Expected an identifier and optional GI.")
    if field == "REFERENCE":
        if re.match(r"[1-9][0-9]*(?: +\(|$)", value) is None:
            raise ValueError("Invalid GenBank REFERENCE header. Expected a citation number.")
        citationIdentifiers.clear()
    elif field in ("MEDLINE", "PUBMED"):
        if field in citationIdentifiers:
            raise ValueError(f"Duplicate GenBank {field} identifier in the same REFERENCE.")
        citationIdentifiers.add(field)
    return section


def _genbankHeaders(headers: list[str]) -> tuple[dict[str, list[str]], list[str]]:
    fields: dict[str, list[str]] = {}
    links = []
    key = ""
    section = ""
    hasDblinkValue = False
    citationIdentifiers: set[str] = set()
    for line in headers:
        if not line.strip():
            continue
        prefix = line[:12].rstrip(" ")
        field = prefix.lstrip(" ")
        value = line[12:].strip()
        if field:
            section = _validateGenbankHeaderField(
                field, prefix, value, section, fields, citationIdentifiers,
            )
            key = field
        elif not key:
            raise ValueError("Unexpected GenBank header continuation before the first field.")
        elif key == "VERSION":
            raise ValueError("GenBank VERSION must fit on one line.")
        if key in ("MEDLINE", "PUBMED") and (
            len(value.split()) > 1 or (not field and fields[key][-1] and value)
        ):
            raise ValueError(f"GenBank {key} must contain a single citation identifier.")
        fields.setdefault(key, []).append(value)
        if key == "DBLINK":
            if field:
                hasDblinkValue = False
            if not value:
                continue
            if not hasDblinkValue or ":" in value:
                links.append(re.sub(r":[ \t]+", ":", value))
                hasDblinkValue = True
            else:
                links[-1] += " " + value
        elif key == "PROJECT":
            links.extend(value.replace("GenomeProject:", "Project:").split())
    return fields, links


def _genbankMetadata(
    record: SeqRecord, fields: dict[str, list[str]], links: list[str], warnings: list[str],
) -> None:
    if "structured_comment" in record.annotations:
        # Biopython accumulates parsed sections in a defaultdict. Snapshots store their entries.
        record.annotations["structured_comment"] = dict(record.annotations["structured_comment"])
    omitted = sorted(fields.keys() & _GENBANK_SOURCE_ONLY_FIELDS)
    if omitted:
        warnings.append(f"GenBank metadata fields outside the snapshot: {', '.join(omitted)}.")
    if definition := fields.get("DEFINITION"):
        record.description = " ".join(definition)
        if len(definition) > 1:
            warnings.append("GenBank definition text was unfolded across lines.")
    rawVersion = " ".join(fields.get("VERSION", ())).strip()
    version = [] if rawVersion in ("", ".", "<unknown id>") else rawVersion.split()
    if version and version[0] != ".":
        record.id = record.annotations["genbank_version"] = version[0]
    else:
        record.annotations.pop("genbank_version", None)
        record.annotations.pop("sequence_version", None)
    if "ACCESSION" in fields:
        rawAccession = " ".join(fields["ACCESSION"]).strip()
        accessions = (
            []
            if rawAccession in ("", ".", "<unknown id>")
            else [item for item in rawAccession.split() if item != "."]
        )
    else:
        accessions = []
    if accessions:
        record.annotations["accessions"] = accessions
    else:
        record.annotations.pop("accessions", None)
    if record.id in ("", ".", "<unknown id>"):
        record.id = accessions[0] if accessions else record.name
    if links or "DBLINK" in fields:
        record.dbxrefs = links
    if links:
        warnings.append("GenBank cross-reference separators are normalized.")
    if "REFERENCE" in fields:
        warnings.append("GenBank reference text is unfolded; source numbering is retained by order.")
        if any(re.search(r"\(\s*(?:sites|bases)\s*\)", text) for text in fields["REFERENCE"]):
            warnings.append("A site or unspecified-base citation scope remains in the source.")


def readGenbankBytes(
    sourcePath: Path, resolvedPath: Path, raw: bytes, maxRecords: int = MAX_RECORDS,
) -> SequenceImportResult:
    """Parse captured GenBank bytes into validated immutable DNA revisions."""
    validateRecordLimit(maxRecords)
    source = SourceArtifact.fromCapture(sourcePath.name, raw)
    records = []
    warnings = []
    text = decodeFormatText(raw, "GenBank")
    for ordinal, lines in enumerate(_genbankFrames(text, maxRecords), start=1):
        recordWarnings: list[str] = []
        try:
            record = _genbankRecord(lines, recordWarnings)
            revision = SequenceRevision.fromSeqRecord(
                record, moleculeType="DNA", sourceArtifactId=source.artifactId,
                sourceOrdinal=ordinal, sourcePath=resolvedPath, sourceFormat="genbank",
            )
        except (ValueError, AssertionError, IndexError, UndefinedSequenceError) as error:
            raise ValueError(f"GenBank record {ordinal}: {error}") from error
        records.append(revision)
        for feature in revision.features:
            if revision.hasUnverifiedFeatureTraversal(feature):
                recordWarnings.append(f"Feature {feature.label!r}: {UNVERIFIED_TRAVERSAL_WARNING}")
        warnings.extend(f"GenBank record {ordinal}: {item}" for item in dict.fromkeys(recordWarnings))
    if sourcePath.suffix.lower() not in GENBANK_IMPORT_EXTENSIONS:
        warnings.append("GenBank content was read from a nonstandard filename extension.")
    return SequenceImportResult(
        tuple(records), source, resolvedPath, tuple(warnings), Bio.__version__, "genbank", raw,
        sourcePath, "declared",
    )


def readGenbank(
    path: str | Path, *, maxBytes: int = MAX_FILE_BYTES, maxRecords: int = MAX_RECORDS,
) -> SequenceImportResult:
    """Read fully defined GenBank DNA in file order and retain the exact source bytes.

    Malformed records, unsupported declarations, or a breached limit raise ValueError
    for the entire intake. An unreadable path raises OSError.
    """
    return readGenbankBytes(*captureSourcePaths(path, maxBytes), maxRecords)


def _genbankLocusName(name: str) -> str:
    if (
        name == "<unknown name>" or not name.isascii()
        or not all(character.isprintable() for character in name)
    ):
        raise ValueError("GenBank export requires a printable, single-line ASCII LOCUS name.")
    return name.replace(" ", "_")


def sanitizeGenbankIdentifier(raw: str, fallback: str = "Construct", *, maxLength: int = 64) -> str:
    """Normalize arbitrary user text into a single-token ASCII GenBank LOCUS/VERSION identifier."""
    return sanitizeAsciiRecordIdentifier(raw, fallback, maxLength=maxLength)


def coerceGenbankCompatibleRevision(
    revision: SequenceRevision,
    fallback: str = "Construct",
    *,
    maxLength: int = 64,
) -> SequenceRevision:
    """Return ``revision`` unchanged if GenBank-compatible, or a normalized copy for automated exports."""
    locusValid = (
        revision.name != "<unknown name>"
        and revision.name.isascii()
        and all(ch.isprintable() for ch in revision.name)
        and any(ch.isalnum() for ch in revision.name)
    )
    candidateId = revision.name.replace(" ", "_") if revision.sourceId == "<unknown id>" else revision.sourceId
    idValid = _isGenbankIdentifier(candidateId)
    descLines = revision.description.splitlines()
    descValid = descLines in ([], [revision.description]) and "\x00" not in revision.description
    if locusValid and idValid and descValid:
        return revision
    record = revision.toSeqRecord()
    safeLocus = sanitizeGenbankIdentifier(revision.name, fallback, maxLength=maxLength)
    if not locusValid:
        record.name = safeLocus
    else:
        record.name = revision.name
    if not idValid:
        record.id = sanitizeGenbankIdentifier(record.name, fallback, maxLength=maxLength)
    if not descValid:
        record.description = " ".join(
            line.strip() for line in revision.description.replace("\x00", "").splitlines() if line.strip()
        )
    return SequenceRevision.fromStoredRecord(
        record,
        moleculeType=revision.moleculeType,
        recordId=revision.recordId,
        revisionId=revision.revisionId,
        featureIds=tuple(feature.featureId for feature in revision.features),
        sourceArtifactId=revision.sourceArtifactId,
        sourceOrdinal=revision.sourceOrdinal,
        sourcePath=revision.sourcePath,
        sourceFormat=revision.sourceFormat,
        duplexGeometry=revision.duplexGeometry,
        outputReference=revision.outputReference,
        methylation=revision.methylation,
    )


def _validateGenbankIdentifier(identifier: str, field: str) -> None:
    if not _isGenbankIdentifier(identifier):
        raise ValueError(f"GenBank export cannot represent {field} {identifier!r}.")


def _genbankAccessions(record: SeqRecord) -> tuple[str, ...]:
    accessions = record.annotations.get("accessions")
    if accessions is None:
        accession = record.annotations.get("accession")
        accessions = () if accession is None else (accession,)
    if not isinstance(accessions, (tuple, list)):
        raise ValueError("GenBank export requires a list or tuple of accession identifiers.")
    return tuple(accessions)


def _wrapGenbankAccessions(accessions: tuple[str, ...]) -> str:
    return "\n".join(wrap(
        " ".join(accessions), width=79, initial_indent="ACCESSION   ",
        subsequent_indent=" " * 12, break_long_words=False, break_on_hyphens=False,
    ))


class GenbankExportWriter(GenBankWriter):
    """GenBank writer preserving literal qualifier tokens and remote between-base sites."""

    def _write_feature_qualifier(
        self, key: str, value: str | int | None = None, quote: bool | None = None,
    ) -> None:
        if isinstance(value, str) and ("\n" in value or "\r" in value):
            value = re.sub(r"\s*[\r\n]+\s*", " ", value).strip()
        if value == "":
            super()._write_feature_qualifier(key, value, quote=True)
            return
        if not isinstance(value, str) or key == "translation":
            super()._write_feature_qualifier(key, value, quote)
            return
        # GenBank joins wrapped prose with a space when it reopens. Let an
        # unbreakable token overrun the usual width to preserve its literal text.
        escaped = value.replace('"', '""')
        if quote is True or (quote is None and key not in self.FTQUAL_NO_QUOTE):
            escaped = f'"{escaped}"'
        first, *rest = escaped.split(" ")
        widest = max(len(key) + 2 + len(first), max(map(len, rest), default=0))
        originalWidth = self.MAX_WIDTH
        self.MAX_WIDTH = max(originalWidth, self.QUALIFIER_INDENT + widest)
        try:
            super()._write_feature_qualifier(key, value, quote)
        finally:
            self.MAX_WIDTH = originalWidth

    def _wrap_location(self, location: str) -> str:
        # Biopython uses the local record length to emit N^1 even for remote
        # zero-width parts. With no remote topology or length, encode adjacency.
        location = re.sub(
            r":([1-9][0-9]*)\^1(?=[,)]|$)",
            lambda match: f":{match[1]}^{int(match[1]) + 1}",
            location,
        )
        return super()._wrap_location(location)


def _collapseQualifierNewlines(value: object) -> tuple[object, bool]:
    if isinstance(value, str):
        if "\n" in value or "\r" in value:
            return re.sub(r"\s*[\r\n]+\s*", " ", value).strip(), True
        return value, False
    if isinstance(value, list):
        changed = False
        cleaned = []
        for item in value:
            nextItem, itemChanged = _collapseQualifierNewlines(item)
            changed = changed or itemChanged
            cleaned.append(nextItem)
        return cleaned, changed
    if isinstance(value, tuple):
        changed = False
        cleaned = []
        for item in value:
            nextItem, itemChanged = _collapseQualifierNewlines(item)
            changed = changed or itemChanged
            cleaned.append(nextItem)
        return cleaned, changed
    return value, False


def buildGenbankExchangeRecord(
    revision: SequenceRevision,
    recoverCds: Callable[[SequenceRevision, SeqRecord], None] | None,
    *,
    omitUnstrandedFeatures: bool,
) -> tuple[SeqRecord, tuple[str, ...]]:
    """Build the SeqRecord prepared for GenBank export and report omitted unstranded features."""
    record = revision.toSeqRecord(preserveTraversalEvidence=True, resolveSnapgeneDirection=True)
    if recoverCds is not None:
        recoverCds(revision, record)
    retained = []
    omitted = []
    warnings: list[str] = []
    for ordinal, (feature, view) in enumerate(zip(record.features, revision.features, strict=True), 1):
        if any(part.strand not in (-1, 1) for part in view.parts):
            omitted.append(f"{view.label} (feature {ordinal})")
            continue
        setExchangeCdsLocation(feature, view.label, isProduct=revision.outputReference is not None)
        retainedIdx = len(retained) + 1
        for key, rawVal in list(feature.qualifiers.items()):
            cleanedVal, changed = _collapseQualifierNewlines(rawVal)
            if changed:
                feature.qualifiers[key] = cleanedVal
                warnings.append(
                    f"GenBank collapsed line breaks in feature {retainedIdx} qualifier /{key}."
                )
        retained.append(feature)
    if omitted and not omitUnstrandedFeatures:
        raise ValueError(
            f"GenBank requires a known strand for {', '.join(omitted)}. "
            "Save a native project to retain annotations and source evidence, "
            "or export FASTA or text for sequence alone."
        )
    record.features = retained
    warnings.extend(f"GenBank omits {label} because its strand is unspecified." for label in omitted)
    return record, tuple(warnings)


def writeGenbankRecord(
    handle: TextIO, revision: SequenceRevision, expected: SeqRecord,
) -> tuple[str, tuple[str, ...]]:
    """Serialize one prepared GenBank exchange record and return its LOCUS name and warnings."""
    record = deepcopy(expected)
    if revision.sourceFormat == "snapgene":
        normalizeSnapgeneCommentLabels(record)
        discardEmptyQualifiers(record)
    record.name = _genbankLocusName(record.name)
    if revision.topology is None:
        record.annotations.pop("topology", None)
    if record.description.splitlines() not in ([], [record.description]):
        if revision.sourceFormat != "snapgene":
            raise ValueError("GenBank export requires a single-line record definition.")
        record.description = " ".join(line.strip() for line in record.description.splitlines())
    # Biopython adds the terminal delimiter unconditionally. Preserve existing punctuation.
    record.description = record.description.removesuffix(".")
    if record.id == "<unknown id>":
        record.id = record.name
    elif revision.sourceFormat == "text" and record.id == _UNTITLED_TEXT_LABEL:
        record.id = record.name if _isGenbankIdentifier(record.name) else "Untitled_sequence"
    _validateGenbankIdentifier(record.id, "record identifier")
    accessions = _genbankAccessions(record)
    for accession in accessions:
        _validateGenbankIdentifier(accession, "ACCESSION")
    if accessions:
        record.annotations["accession"] = accessions[0]
    for ordinal, feature in enumerate(record.features, 1):
        if feature.location is None:
            raise ValueError(f"GenBank feature {ordinal} has no representable location.")

    with captureBioWarnings(Bio.BiopythonWarning) as capturedWarnings:
        if len(accessions) <= 1:
            GenbankExportWriter(handle).write_file((record,))
        else:
            # Biopython emits only the primary accession. Extend that header while
            # retaining its VERSION and the entire remainder of the serialization.
            staged = StringIO()
            GenbankExportWriter(staged).write_file((record,))
            primary = f"\nACCESSION   {accessions[0]}\n"
            written = staged.getvalue()
            if primary not in written:
                raise ValueError("GenBank export did not emit the expected primary accession.")
            handle.write(written.replace(primary, f"\n{_wrapGenbankAccessions(accessions)}\n", 1))
    return record.name, tuple(f"Biopython: {item.message}" for item in capturedWarnings)


def _qualifierValues(value: object) -> tuple[str | None, ...]:
    """Project supported GenBank text values and valueless flags for comparison."""
    values = value if isinstance(value, (list, tuple)) else (value,)
    if not values or any(type(item) not in (str, int, type(None)) for item in values):
        raise ValueError("GenBank qualifiers require nonempty lists of strings, integers or flags.")
    return tuple(None if item is None else str(item) for item in values)


def _validateGenbankFeatures(
    original: SeqRecord, reopened: SeqRecord, warnings: list[str],
) -> None:
    if len(original.features) != len(reopened.features):
        raise ValueError("Staged GenBank export changed the number of features.")
    for ordinal, (before, after) in enumerate(zip(original.features, reopened.features, strict=True), start=1):
        prior = canonicalFeature(before, len(original))
        emitted = canonicalFeature(after, len(reopened))
        if prior["type"] != emitted["type"] or prior["location"] != emitted["location"]:
            raise ValueError(
                f"Staged GenBank export changed feature {ordinal}'s key or location semantics."
            )
        try:
            qualifiers = [(key, _qualifierValues(value)) for key, value in before.qualifiers.items()]
        except ValueError as error:
            raise ValueError(f"GenBank feature {ordinal}: {error}") from error
        if qualifiers != [(key, _qualifierValues(value)) for key, value in after.qualifiers.items()]:
            raise ValueError(
                f"Staged GenBank export changed feature {ordinal}'s qualifiers or their order."
            )
        if prior["qualifiers"] != emitted["qualifiers"]:
            warnings.append(f"GenBank uses its own representation for feature {ordinal} qualifier values.")
        if before.id != after.id:
            warnings.append(f"GenBank omits feature {ordinal}'s separate identifier {before.id!r}.")


def _validateGenbankReferences(
    references: tuple[PublicationReference, ...],
    emittedReferences: tuple[PublicationReference, ...],
    warnings: list[str],
) -> None:
    if len(references) != len(emittedReferences):
        raise ValueError("Staged GenBank export changed the number of publication references.")
    for ordinal, (rawBefore, after) in enumerate(zip(references, emittedReferences, strict=True), start=1):
        before = rawBefore
        if len(before.ranges) > 1 and not after.ranges:
            for interval in before.ranges:
                warnings.append(
                    f"GenBank dropped publication reference {ordinal} range "
                    f"[{interval.start},{interval.end}) (zero-based, half-open)."
                )
            before = replace(before, ranges=())
        if before != after:
            raise ValueError(f"Staged GenBank export changed publication reference {ordinal}.")


def _describeGenbankMetadata(
    original: SeqRecord, reopened: SeqRecord, details: list[str], warnings: list[str],
) -> None:
    before = original.annotations
    after = reopened.annotations
    accessions = _genbankAccessions(original)
    emittedAccessions = _genbankAccessions(reopened)
    if accessions and accessions != emittedAccessions:
        raise ValueError("Staged GenBank export changed deposited accessions or their order.")
    if not accessions:
        details.append(f"Generated ACCESSION {', '.join(emittedAccessions)!r} for serialization.")
    version = before.get("genbank_version")
    emittedVersion = after.get("genbank_version", reopened.id)
    if not version:
        details.append(f"Generated VERSION {emittedVersion!r} for serialization.")
    elif version != emittedVersion:
        warnings.append(f"GenBank changed VERSION from {version!r} to {emittedVersion!r}.")
    if original.id != reopened.id:
        warnings.append(f"GenBank changed identifier from {original.id!r} to {reopened.id!r}.")
    if original.description in ("", "<unknown description>") and reopened.description == ".":
        details.append("GenBank generated placeholder DEFINITION '.' for serialization.")
    elif original.description != reopened.description:
        warnings.append(
            f"GenBank changed DEFINITION from {original.description!r} to {reopened.description!r}."
        )
    for key, label, placeholder in (
        ("date", "date", "01-JAN-1980"), ("data_file_division", "division", "UNK"),
    ):
        oldValue, newValue = before.get(key), after.get(key)
        if oldValue == newValue:
            continue
        if newValue == placeholder:
            details.append(f"GenBank generated placeholder {label} {newValue!r} for serialization.")
        else:
            details.append(f"GenBank serialized {label} {newValue!r} from {oldValue!r}.")
    for key, value in before.items():
        if key in _GENBANK_CORE_ANNOTATIONS or key in after and value == after[key]:
            continue
        if key in after:
            warnings.append(f"GenBank changed record annotation {key!r} during serialization.")
        else:
            warnings.append(f"GenBank omits record annotation {key!r}.")
    for key in ("source", "organism", "taxonomy", "keywords"):
        if key not in before and key in after:
            details.append(f"GenBank generated placeholder {key} {after[key]!r} for serialization.")


def validateStagedGenbank(
    revision: SequenceRevision,
    stagedPath: Path,
    raw: bytes,
    emittedName: str,
    warnings: list[str],
    details: list[str],
    originalRecord: SeqRecord,
    *,
    readGenbankBytesFn: Callable[[Path, Path, bytes], SequenceImportResult] | None = None,
) -> None:
    """Reopen staged GenBank bytes and verify round-trip fidelity against the exchange record."""
    reader = readGenbankBytes if readGenbankBytesFn is None else readGenbankBytesFn
    reopened = singleStagedRecord(reader(stagedPath, stagedPath, raw), "GenBank")
    if reopened.name != emittedName:
        raise ValueError("Staged GenBank export changed the emitted LOCUS name.")
    if revision.name != emittedName:
        warnings.append(f"GenBank uses LOCUS {emittedName!r} for record name {revision.name!r}.")
    if reopened.sequence != revision.sequence.upper():
        raise ValueError("Staged GenBank export changed the stored bases.")
    if reopened.sequence != revision.sequence:
        warnings.append("GenBank round trip normalizes case to uppercase and loses lowercase masking.")
    if reopened.topology != revision.topology:
        raise ValueError("Staged GenBank export changed topology.")
    declaration = revision.moleculeDeclaration
    if reopened.moleculeDeclaration != (declaration or revision.moleculeType):
        raise ValueError("Staged GenBank export changed the molecule declaration.")
    if declaration is None:
        details.append(f"GenBank generated the {reopened.moleculeDeclaration} molecule declaration.")
    reopenedRecord = reopened.toSeqRecord()
    if revision.dbxrefs != reopened.dbxrefs:
        raise ValueError("Staged GenBank export changed the record cross-references or their order.")
    if revision.sourceFormat == "snapgene":
        missingQualifiers = discardEmptyQualifiers(originalRecord)
        if missingQualifiers:
            warnings.append(
                f"GenBank omits empty SnapGene feature qualifiers: {', '.join(missingQualifiers)}."
            )
    _validateGenbankFeatures(originalRecord, reopenedRecord, warnings)
    for feature in revision.features:
        if (all(part.strand in (-1, 1) for part in feature.parts)
                and revision.hasUnverifiedFeatureTraversal(feature)):
            warnings.append(
                f"Feature {feature.label!r}: {UNVERIFIED_TRAVERSAL_WARNING} "
                "The exported feature qualifier records this limitation."
            )
    _validateGenbankReferences(revision.references, reopened.references, warnings)
    _describeGenbankMetadata(originalRecord, reopenedRecord, details, warnings)
    warnings.append(
        "GenBank has no representation here for appearance beyond stored qualifiers, "
        "complete primer records, physical ends or project history."
    )
