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
from Bio.SeqFeature import Location, SeqFeature
from Bio.SeqIO.InsdcIO import GenBankWriter
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.cds_annotations import setExchangeCdsLocation
from openplasmid.domain.features import (
    PublicationReference,
    canonicalFeature,
    isFeatureColor,
    positionBounds,
)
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
_GENBANK_LOCUS = re.compile(r"LOCUS[ \t]+(.+)[ \t]+([0-9]+)[ \t]+bp(?:[ \t]+(.*?))?[ \t]*\Z")
_GENBANK_DATE = re.compile(r"([0-9]{1,2})-([A-Za-z]{3})-([0-9]{4})")
_GENBANK_VERSION = re.compile(r"(\S+)(?: +GI:[0-9]+)?")
_GENBANK_DIVISIONS = frozenset(
    "PRI ROD MAM VRT INV PLN BCT VRL PHG SYN UNA EST PAT STS GSS HTG HTC ENV CON TSA WGS TPA UNK UNC PRO"
    .split()
)
_GENBANK_DIVISION_ALIASES = {"BACTERIA": "BCT"}
_GENBANK_DNA_CANONICAL = {"dna": "DNA", "ds-dna": "ds-DNA", "ss-dna": "ss-DNA", "ms-dna": "ms-DNA"}
_GENBANK_MULTIWORD_DNA_PREFIX = re.compile(r"(?:(ds|ss|ms)-)?(genomic|other|unassigned)", re.IGNORECASE)
_GENBANK_GAP_LOCATION = re.compile(r"gap\((?:unk(?:[1-9][0-9]*)?|[1-9][0-9]*|)\)")
_GENBANK_SPACED_QUALIFIER_NAME = re.compile(r"[A-Z][A-Za-z0-9_'*-]*(?: [A-Z][A-Za-z0-9_'*-]*)+")
_LONG_FEATURE_KEY_MAP = {"origin_of_replication": "rep_origin"}
_GENBANK_SEQUENCE_LINE = re.compile(r" *([1-9][0-9]*) +([A-Za-z\-]+(?: +[A-Za-z\-]+)*) *")
_GENBANK_UNNUMBERED_SEQUENCE_LINE = re.compile(r" *([A-Za-z\-]+(?: +[A-Za-z\-]+)*) *")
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


def _decodeGenbankText(raw: bytes) -> tuple[str, str | None]:
    """Decode GenBank bytes as UTF-8, falling back to CP1252/Latin-1 without binary control bytes."""
    try:
        return decodeFormatText(raw, "GenBank"), None
    except ValueError as error:
        if any(byte < 0x20 and byte not in (9, 10, 13) for byte in raw):
            raise ValueError("Expected a UTF-8 GenBank document.") from error
        try:
            text = raw.decode("cp1252")
        except UnicodeDecodeError:
            text = raw.decode("latin-1")
            if any("\u0080" <= ch <= "\u009f" for ch in text):
                raise ValueError("Expected a UTF-8 GenBank document.") from error
        return (
            text,
            "GenBank input was not valid UTF-8 and was decoded using Windows-1252/Latin-1 fallback; "
            "verify non-ASCII symbols.",
        )


def _hasOriginHeader(lines: list[str]) -> bool:
    return any(item[:12].rstrip() == "ORIGIN" for item in lines)


def _genbankFrames(
    text: str,
    maxRecords: int,
    *,
    allowRecovery: bool = False,
    recoveryWarnings: list[str] | None = None,
) -> Iterator[list[str]]:
    """Find complete records without SeqIO's permissive search for the next LOCUS."""
    lines: list[str] = []
    ordinal = 1
    skippedPreambleLines = 0
    firstUnexpectedLineNumber: int | None = None
    for lineNumber, rawLine in enumerate(StringIO(text, newline=None), start=1):
        line = rawLine.rstrip("\n")
        if "\x00" in line:
            raise ValueError(f"GenBank record {ordinal}: unexpected NUL at line {lineNumber}.")
        isLocus = re.match(r"LOCUS(?:[ \t]|$)", line) is not None
        if lines and isLocus:
            if allowRecovery and _hasOriginHeader(lines):
                lines.append("//")
                if recoveryWarnings is not None:
                    recoveryWarnings.append(
                        f"GenBank record {ordinal} was missing a trailing '//' terminator and was closed automatically."
                    )
                yield lines
                lines = []
                ordinal += 1
            else:
                raise ValueError(f"GenBank record {ordinal}: missing // terminator before the next LOCUS.")
        if not lines:
            if not line.strip():
                continue
            if not isLocus:
                if allowRecovery and ordinal == 1:
                    if firstUnexpectedLineNumber is None:
                        firstUnexpectedLineNumber = lineNumber
                    skippedPreambleLines += 1
                    continue
                raise ValueError(
                    f"GenBank record {ordinal}: expected LOCUS, found unexpected content "
                    f"at line {lineNumber}."
                )
            if ordinal == 1 and skippedPreambleLines > 0 and recoveryWarnings is not None:
                recoveryWarnings.append(
                    f"Skipped {skippedPreambleLines} leading non-LOCUS preamble "
                    f"line{'s' if skippedPreambleLines != 1 else ''} before GenBank record 1."
                )
            if ordinal > maxRecords:
                raise ValueError(
                    f"GenBank record {ordinal} exceeds the limit of {maxRecords} records."
                )
        lines.append(line)
        if line.rstrip() == "//":
            yield lines
            lines = []
            ordinal += 1
    if lines:
        if allowRecovery and _hasOriginHeader(lines):
            lines.append("//")
            if recoveryWarnings is not None:
                recoveryWarnings.append(
                    f"GenBank record {ordinal} was missing a trailing '//' terminator and was closed automatically."
                )
            yield lines
            ordinal += 1
        else:
            raise ValueError(f"GenBank record {ordinal}: missing // terminator.")
    elif ordinal == 1:
        if firstUnexpectedLineNumber is not None:
            raise ValueError(
                f"GenBank record 1: expected LOCUS, found unexpected content "
                f"at line {firstUnexpectedLineNumber}."
            )
        raise ValueError("The file contains no GenBank records.")


def _genbankLocus(
    line: str, warnings: list[str] | None = None,
) -> tuple[str, int, str, str | None, str | None, str | None]:
    match = _GENBANK_LOCUS.fullmatch(line)
    if match is None:
        raise ValueError("Malformed LOCUS or unsupported sequence units. GenBank requires DNA in bp.")
    rawName, lengthText, declarationFields = match.groups()
    rawName = rawName.strip()
    if any(ch.isspace() for ch in rawName):
        name = re.sub(r"\s+", "_", rawName)
        if warnings is not None:
            warnings.append(
                f"GenBank LOCUS name {rawName!r} contained whitespace and was normalized to {name!r}."
            )
    else:
        name = rawName
    length = int(lengthText)
    if not length:
        raise ValueError("LOCUS declares an empty sequence.")
    fields = (declarationFields or "").split()
    if (
        len(fields) >= 2
        and fields[1].lower() == "dna"
        and (multiMatch := _GENBANK_MULTIWORD_DNA_PREFIX.fullmatch(fields[0])) is not None
    ):
        prefix = f"{multiMatch.group(1).lower()}-" if multiMatch.group(1) else ""
        declaration = f"{prefix}DNA"
        rawDeclaration = f"{fields[0]} {fields[1]}"
        del fields[:2]
        if warnings is not None:
            warnings.append(
                f"GenBank LOCUS molecule declaration {rawDeclaration!r} was normalized to {declaration!r}."
            )
    elif fields and fields[0].lower() in _GENBANK_DNA_CANONICAL:
        rawDeclaration = fields.pop(0)
        declaration = _GENBANK_DNA_CANONICAL[rawDeclaration.lower()]
        if rawDeclaration != declaration and warnings is not None:
            warnings.append(
                f"GenBank LOCUS molecule declaration {rawDeclaration!r} was normalized to {declaration!r}."
            )
    else:
        raise ValueError(
            "LOCUS requires a supported DNA molecule declaration (DNA, ds-DNA, ss-DNA, or ms-DNA)."
        )
    if fields and (dateMatch := _GENBANK_DATE.fullmatch(fields[-1])) is not None:
        rawDate = fields.pop()
        day, month, year = dateMatch.groups()
        date = f"{int(day):02d}-{month.upper()}-{year}"
        if rawDate != date and warnings is not None:
            warnings.append(f"GenBank LOCUS date {rawDate!r} was normalized to {date!r}.")
    else:
        date = None

    def _consumeDivision(token: str) -> str | None:
        if token in _GENBANK_DIVISIONS:
            return token
        if token in _GENBANK_DIVISION_ALIASES:
            mapped = _GENBANK_DIVISION_ALIASES[token]
            if warnings is not None:
                warnings.append(f"GenBank LOCUS division {token!r} was normalized to {mapped!r}.")
            return mapped
        return None

    if fields and (mappedDiv := _consumeDivision(fields[-1])) is not None:
        fields.pop()
        division = mappedDiv
    elif (
        len(fields) >= 2
        and fields[1].lower() in ("linear", "circular")
        and (mappedDiv := _consumeDivision(fields[0])) is not None
    ):
        fields.pop(0)
        division = mappedDiv
        if warnings is not None:
            warnings.append("GenBank LOCUS division and topology order was normalized.")
    else:
        division = None

    if not fields:
        topology = None
    elif len(fields) == 1 and fields[0].lower() in ("linear", "circular"):
        rawTopology = fields[0]
        topology = rawTopology.lower()
        if rawTopology != topology and warnings is not None:
            warnings.append(f"GenBank LOCUS topology {rawTopology!r} was normalized to {topology!r}.")
    else:
        raise ValueError(
            f"LOCUS has an invalid explicit topology or unrecognized fields: {' '.join(fields)!r}."
        )
    return name, length, declaration, topology, division, date


def _formatCanonicalGenbankLocus(
    name: str,
    length: int,
    declaration: str,
    topology: str | None,
    division: str | None,
    date: str | None,
) -> str:
    """Format a normalized LOCUS line compatible with Biopython's fixed-column and token scanners."""
    mol = declaration.rjust(6).ljust(10) if "-" in declaration else f"   {declaration:<7}"
    divToken = f"{division or 'UNK':<3}"
    dateToken = date or "01-JAN-1980"
    if len(name) + 1 + len(str(length)) <= 28:
        nameLength = f"{name}{str(length).rjust(28 - len(name))}"
        return f"LOCUS       {nameLength} bp {mol} {topology or '':<8} {divToken} {dateToken}"
    if topology is not None:
        return f"LOCUS       {name} {length} bp {mol} {topology:<8} {divToken} {dateToken}"
    return f"LOCUS       {name} {length} bp {declaration} {divToken} {dateToken}"


def _genbankSections(lines: list[str]) -> tuple[list[str], slice, list[str], int]:
    """Find the header fields, feature table slice, ORIGIN lines, and ORIGIN line index in one frame."""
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
            return headers, slice(featureStart, featureEnd), lines[index + 1:-1], index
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


def _formatGenbankOriginLines(letters: str) -> list[str]:
    """Format sequence letters into canonical numbered 60-bp GenBank ORIGIN lines."""
    formatted = []
    for offset in range(0, len(letters), 60):
        chunk = letters[offset:offset + 60]
        groups = " ".join(chunk[idx:idx + 10] for idx in range(0, len(chunk), 10))
        formatted.append(f"{offset + 1:>9} {groups}")
    return formatted


def _genbankOrigin(
    lines: list[str],
    length: int,
    *,
    warnings: list[str] | None = None,
    allowLengthMismatch: bool = False,
) -> tuple[str, int, bool]:
    chunks = []
    offset = 0
    rawOffsetWithGaps = 0
    sawGaps = False
    sawUnnumbered = False
    for line in lines:
        match = _GENBANK_SEQUENCE_LINE.fullmatch(line)
        if match is not None:
            coordinate = int(match[1])
            if coordinate not in (offset + 1, rawOffsetWithGaps + 1):
                raise ValueError(f"Invalid ORIGIN line coordinate. Expected {offset + 1}.")
            rawTokens = match[2].replace(" ", "")
        else:
            unnumberedMatch = _GENBANK_UNNUMBERED_SEQUENCE_LINE.fullmatch(line)
            if unnumberedMatch is None:
                raise ValueError("Invalid ORIGIN sequence line.")
            sawUnnumbered = True
            rawTokens = unnumberedMatch[1].replace(" ", "")
        rawOffsetWithGaps += len(rawTokens)
        if "-" in rawTokens:
            sawGaps = True
            letters = rawTokens.replace("-", "")
        else:
            letters = rawTokens
        chunks.append(letters)
        offset += len(letters)
    if sawGaps and warnings is not None:
        warnings.append(
            "GenBank ORIGIN gaps ('-') were stripped during import; verify coordinates and length."
        )
    if sawUnnumbered and warnings is not None:
        warnings.append(
            "GenBank ORIGIN sequence lines lacked numbering and coordinates were inferred by order."
        )
    resolvedLength = length
    if offset != length:
        if allowLengthMismatch and offset > 0:
            if warnings is not None:
                warnings.append(
                    f"LOCUS declared length {length} did not match {offset} ORIGIN bases; "
                    f"recovered using {offset} bp."
                )
            resolvedLength = offset
        else:
            raise ValueError(f"LOCUS declared length {length} does not match {offset} ORIGIN bases.")
    return "".join(chunks), resolvedLength, sawGaps or sawUnnumbered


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


def _normalizeGenbankFeatureTable(
    lines: list[str], warnings: list[str],
) -> tuple[list[str], dict[int, str]]:
    """Normalize tab indentation, >15-char feature keys, and ApE unescaped internal quotes for parsing."""
    if not lines:
        return lines, {}
    normalized = [lines[0]]
    tabQualifierWarned = False
    tabFeatureWarned = False
    for line in lines[1:]:
        if re.match(r"^[ \t]*\t[ \t]*/", line):
            line = _GENBANK_FEATURE_INDENT + line.lstrip(" \t")
            tabQualifierWarned = True
        elif line.startswith("\t"):
            body = line.lstrip(" \t")
            match = re.match(r"^(\S+)[ \t]+(.+?)[ \t]*\Z", body)
            if match is not None:
                line = f"     {match.group(1):<15} {match.group(2)}"
                tabFeatureWarned = True
        elif line.startswith(" " * 5) and not line.startswith(" " * 21) and "\t" in line[5:]:
            match = re.match(r"^ {5}(\S+)\t+(.+?)[ \t]*\Z", line)
            if match is not None:
                line = f"     {match.group(1):<15} {match.group(2)}"
                tabFeatureWarned = True
        normalized.append(line)
    if tabFeatureWarned:
        warnings.append("GenBank tab-indented feature lines were normalized.")
    if tabQualifierWarned:
        warnings.append("GenBank tab-indented feature qualifier lines were normalized.")

    featureOrdinal = 0
    longKeyByOrdinal: dict[int, str] = {}
    for index in range(1, len(normalized)):
        line = normalized[index]
        if not line.strip():
            continue
        if line.startswith(" " * 5) and not line.startswith(" " * 21) and len(line) > 21:
            if not line[20].isspace():
                candidateKey, sep, rest = line[5:].partition(" ")
                if (
                    sep
                    and len(candidateKey) > 15
                    and _GENBANK_FEATURE_NAME.fullmatch(candidateKey) is not None
                    and rest.strip()
                ):
                    featureOrdinal += 1
                    longKeyByOrdinal[featureOrdinal] = candidateKey
                    normalized[index] = f"     {'misc_feature':<15} {rest.lstrip()}"
                    warnings.append(
                        f"Feature {featureOrdinal}: GenBank feature key {candidateKey!r} exceeds the "
                        "15-character INSDC limit."
                    )
                    continue
            if line[5:21].strip():
                featureOrdinal += 1
            continue
        if line.startswith(_GENBANK_FEATURE_INDENT):
            payload = line[21:].strip()
            if payload.startswith("/") and "=" in payload:
                qualKey, _, rawValue = payload[1:].partition("=")
                value = rawValue.strip()
                if (
                    len(value) >= 2
                    and value.startswith('"')
                    and value.endswith('"')
                    and '"' in value[1:-1].replace('""', "")
                ):
                    nextNonBlank = next(
                        (candidate for candidate in normalized[index + 1:] if candidate.strip()), "",
                    )
                    nextPayload = (
                        nextNonBlank[21:].strip()
                        if nextNonBlank.startswith(_GENBANK_FEATURE_INDENT)
                        else ""
                    )
                    trailingQuotes = len(value) - len(value.rstrip('"'))
                    isWrappedContinuation = bool(nextPayload) and (
                        nextPayload.startswith('"')
                        or (trailingQuotes % 2 == 0 and nextPayload.count('"') % 2 == 1)
                    )
                    if not isWrappedContinuation:
                        fixedInner = re.sub(
                            r'"+',
                            lambda m: m[0] if len(m[0]) % 2 == 0 else m[0] + '"',
                            value[1:-1],
                        )
                        normalized[index] = f'{_GENBANK_FEATURE_INDENT}/{qualKey}="{fixedInner}"'
                        warnings.append(
                            f"Feature {max(featureOrdinal, 1)}: normalized unescaped internal quotes in /{qualKey}."
                        )
    return normalized, longKeyByOrdinal


def _checkedGenbankLocation(text: str, length: int, topology: str | None) -> Location | None:
    if _GENBANK_GAP_LOCATION.fullmatch(text) is not None:
        return None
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
    lines: list[str],
    length: int,
    topology: str | None,
    *,
    warnings: list[str] | None = None,
    longKeyByOrdinal: dict[int, str] | None = None,
) -> Iterator[tuple[str, Location | None, list[tuple[str, str | None]]]]:
    scanner = GenBankScanner()
    for index, (key, linesForFeature) in enumerate(_genbankFeatureLines(lines), start=1):
        effectiveKey = longKeyByOrdinal.get(index, key) if longKeyByOrdinal else key
        try:
            if _GENBANK_FEATURE_NAME.fullmatch(effectiveKey) is None:
                raise ValueError(f"Invalid feature key {effectiveKey!r}.")
            _, locationText, qualifiers = scanner.parse_feature(key, linesForFeature)
            location = _checkedGenbankLocation(
                re.sub(r"(?<=,)[ \t]+", "", locationText), length, topology,
            )
            for qualifier, value in qualifiers:
                if _GENBANK_FEATURE_NAME.fullmatch(qualifier) is None:
                    if _GENBANK_SPACED_QUALIFIER_NAME.fullmatch(qualifier) is not None:
                        if warnings is not None:
                            warnings.append(
                                f"Feature {index}: qualifier key /{qualifier} contains spaces (SnapGene extension)."
                            )
                    else:
                        raise ValueError(f"Invalid qualifier key {qualifier!r}.")
                if value is not None and '"' in value and (
                    len(value) < 2 or value[0] != '"' or value[-1] != '"'
                    or '"' in value[1:-1].replace('""', "")
                ):
                    raise ValueError(f"Qualifier /{qualifier} has malformed double quotes.")
        except (ValueError, AssertionError, IndexError) as error:
            raise ValueError(f"Feature {index}: invalid location or qualifier. {error}") from error
        yield effectiveKey, location, qualifiers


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


def _genbankRecord(
    lines: list[str], warnings: list[str], *, allowRecovery: bool = False,
) -> SeqRecord:
    name, length, declaration, topology, division, date = _genbankLocus(lines[0], warnings)
    headers, featureSection, sequenceLines, originLineIndex = _genbankSections(lines)
    fields, links = _genbankHeaders(headers)
    letters, length, rewrittenNeeded = _genbankOrigin(
        sequenceLines, length, warnings=warnings, allowLengthMismatch=allowRecovery,
    )
    normalizedFeatures, longKeyByOrdinal = _normalizeGenbankFeatureTable(lines[featureSection], warnings)
    featureLines = _genbankQualifierLayout(normalizedFeatures)
    # The frame is a parser view. SourceArtifact and captureBytes retain the original bytes.
    if rewrittenNeeded:
        lines[originLineIndex + 1:-1] = _formatGenbankOriginLines(letters)
    lines[0] = _formatCanonicalGenbankLocus(name, length, declaration, topology, division, date)
    lines[featureSection] = featureLines
    with captureBioWarnings(Bio.BiopythonParserWarning) as notices:
        features = list(
            _genbankFeatures(
                featureLines, length, topology, warnings=warnings, longKeyByOrdinal=longKeyByOrdinal,
            )
        )
        try:
            record = SeqIO.read(StringIO("\n".join(lines) + "\n"), "genbank")
        except AttributeError as error:
            raise ValueError("The parser could not read the GenBank record header or features.") from error
    for ordinal, longKey in longKeyByOrdinal.items():
        if 1 <= ordinal <= len(record.features):
            record.features[ordinal - 1].type = longKey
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
    *, allowRecovery: bool = False,
) -> SequenceImportResult:
    """Parse captured GenBank bytes into validated immutable DNA revisions."""
    validateRecordLimit(maxRecords)
    source = SourceArtifact.fromCapture(sourcePath.name, raw)
    records = []
    warnings: list[str] = []
    text, encodingWarning = _decodeGenbankText(raw)
    if encodingWarning is not None:
        warnings.append(encodingWarning)
    framingWarnings: list[str] = []
    for ordinal, lines in enumerate(
        _genbankFrames(text, maxRecords, allowRecovery=allowRecovery, recoveryWarnings=framingWarnings),
        start=1,
    ):
        if framingWarnings:
            warnings.extend(framingWarnings)
            framingWarnings.clear()
        recordWarnings: list[str] = []
        try:
            record = _genbankRecord(lines, recordWarnings, allowRecovery=allowRecovery)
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
    allowRecovery: bool = False,
) -> SequenceImportResult:
    """Read fully defined GenBank DNA in file order and retain the exact source bytes.

    Malformed records, unsupported declarations, or a breached limit raise ValueError
    for the entire intake. An unreadable path raises OSError.
    """
    return readGenbankBytes(*captureSourcePaths(path, maxBytes), maxRecords, allowRecovery=allowRecovery)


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


def _mapLongGenbankFeatureKey(feature: SeqFeature) -> tuple[str, str] | None:
    """Map feature keys exceeding 15 characters to INSDC-compliant keys and preserve the original key in /note."""
    if len(feature.type) <= 15:
        return None
    originalType = feature.type
    mappedType = _LONG_FEATURE_KEY_MAP.get(originalType.lower(), "misc_feature")
    feature.type = mappedType
    existingNotes = feature.qualifiers.get("note", ())
    notes = (
        list(existingNotes)
        if isinstance(existingNotes, (list, tuple))
        else ([existingNotes] if existingNotes is not None else [])
    )
    notes.append(f"Original feature key: {originalType}")
    feature.qualifiers["note"] = notes
    return originalType, mappedType


def coerceGenbankCompatibleRevision(
    revision: SequenceRevision,
    fallback: str = "Construct",
    *,
    maxLength: int = 16,
) -> SequenceRevision:
    """Return ``revision`` unchanged if GenBank-compatible, or a normalized copy for automated exports."""
    locusValid = (
        revision.name != "<unknown name>"
        and len(revision.name) <= maxLength
        and revision.name.isascii()
        and all(ch.isprintable() and not ch.isspace() for ch in revision.name)
        and any(ch.isalnum() for ch in revision.name)
    )
    candidateId = revision.name.replace(" ", "_") if revision.sourceId == "<unknown id>" else revision.sourceId
    idValid = _isGenbankIdentifier(candidateId)
    descLines = revision.description.splitlines()
    descValid = descLines in ([], [revision.description]) and "\x00" not in revision.description
    featuresValid = all(len(feature.type) <= 15 for feature in revision.features)
    if locusValid and idValid and descValid and featuresValid:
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
    if not locusValid and record.description in ("", ".", "<unknown description>"):
        preservedName = " ".join(revision.name.replace("\x00", "").split())
        if preservedName and preservedName != "<unknown name>":
            record.description = preservedName
    if not featuresValid:
        for feature in record.features:
            _mapLongGenbankFeatureKey(feature)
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
        if (mapped := _mapLongGenbankFeatureKey(feature)) is not None:
            originalType, mappedType = mapped
            warnings.append(
                f"GenBank mapped feature {retainedIdx} key {originalType!r} (>15 characters) "
                f"to {mappedType!r} and recorded the original key in /note."
            )
        if (
            isFeatureColor(view.color)
            and not any(key in feature.qualifiers for key in ("ApEinfo_fwdcolor", "ApEinfo_revcolor", "color"))
        ):
            apeKey = "ApEinfo_revcolor" if view.strand == -1 else "ApEinfo_fwdcolor"
            feature.qualifiers[apeKey] = [view.color]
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
    handle: TextIO,
    revision: SequenceRevision,
    expected: SeqRecord,
    *,
    maxLocusLength: int | None = None,
) -> tuple[str, tuple[str, ...]]:
    """Serialize one prepared GenBank exchange record and return its LOCUS name and warnings."""
    if maxLocusLength is not None and (type(maxLocusLength) is not int or maxLocusLength < 1):
        raise ValueError("maxLocusLength must be a positive integer.")
    record = deepcopy(expected)
    if revision.sourceFormat == "snapgene":
        normalizeSnapgeneCommentLabels(record)
        discardEmptyQualifiers(record)
    record.name = _genbankLocusName(record.name)
    extraWarnings: list[str] = []
    if maxLocusLength is not None and len(record.name) > maxLocusLength:
        fullLocus = record.name
        record.name = sanitizeGenbankIdentifier(fullLocus, "Construct", maxLength=maxLocusLength)
        if record.description in ("", ".", "<unknown description>"):
            record.description = fullLocus
        extraWarnings.append(
            f"GenBank truncated LOCUS name {fullLocus!r} to {record.name!r} (max {maxLocusLength} chars)."
        )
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
    return record.name, (*extraWarnings, *(f"Biopython: {item.message}" for item in capturedWarnings))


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
    if revision.methylation is not None and (
        revision.methylation.dam is not None
        or revision.methylation.dcm is not None
        or revision.methylation.cpg is not None
    ):
        warnings.append("GenBank omits DNA methylation metadata (Dam, Dcm, CpG).")
    warnings.append(
        "GenBank has no representation here for appearance beyond stored qualifiers, "
        "complete primer records, physical ends or project history."
    )
