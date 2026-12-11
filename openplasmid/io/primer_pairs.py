"""Exchange two named, unmodified DNA oligos through ordinary nucleotide FASTA."""

from collections.abc import Callable
from dataclasses import dataclass
import csv
import os
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
from textwrap import wrap

from openplasmid.domain.primers import (
    PrimerEntry, PrimerRevision, isSupportedPrimerModification, normalizePrimerPaste,
)
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.io.atomic_io import captureBoundedFile, publishStagedExport, resolveExportDestination
from openplasmid.io.file_sync import syncDirectory, syncFile
from openplasmid.io.formats import readFasta, readFastaBytes


_MARKER = "openplasmid:"
_METADATA = re.compile(r"openplasmid:v1 role=(forward|reverse) tail=(0|[1-9][0-9]{0,3})")
_MAX_PRIMER_FILE_BYTES = 512 * 1024


def validatePrimerIdentifier(name: str) -> None:
    """Ensure a primer name is a single-token FASTA identifier."""
    if not name or ">" in name or any(char.isspace() or not char.isprintable() for char in name):
        raise ValueError("Use a FASTA identifier without spaces, '>' or control characters.")


def _sanitizeIdentifier(raw: str) -> str:
    cleaned = re.sub(r"\s+", "_", raw.strip()).replace(">", "")
    return cleaned


@dataclass(frozen=True, slots=True)
class PairRecord:
    """A FASTA/CSV oligo with a declared role, or an unassigned external record."""

    primer: PrimerRevision
    role: str | None


def _buildPairRecord(
    name: str, bases: str, tail: int, modifications: object, role: str | None,
    *, allowDegenerate: bool = False,
) -> PairRecord:
    if not bases or tail >= len(bases):
        raise ValueError(f"{name}: A 5′ tail must leave at least one 3′ annealing base.")
    entry = PrimerEntry(
        role.capitalize() if role else f"Record {name}",
        bases[tail:],
        bases[:tail],
        modifications,
        allowDegenerate=allowDegenerate,
    )
    if entry.problem:
        raise ValueError(entry.problem)
    return PairRecord(
        PrimerRevision(
            name, entry.sequence, len(entry.tail), modifications,
            allowDegenerate=allowDegenerate and entry.hasDegenerateBases,
        ),
        role,
    )


_NAME_HEADERS = frozenset(("name", "primer", "id", "oligo", "oligo name", "primer name"))
_SEQUENCE_HEADERS = frozenset(("sequence", "seq", "bases", "oligo sequence", "primer sequence"))
_NUMERIC_TAIL_HEADERS = ("tail_length", "tail length")
_LITERAL_TAIL_HEADERS = ("tail", "5' tail")


def _validateMinPrimers(minPrimers: int) -> None:
    if type(minPrimers) is not int or minPrimers < 1:
        raise ValueError("minPrimers must be a positive integer.")


def _findHeaderColumn(header: list[str], candidates: frozenset[str]) -> int | None:
    return next((i for i, h in enumerate(header) if h in candidates), None)


def _hasNameAndSequenceHeaders(line: str, delimiter: str) -> bool:
    try:
        rows = list(csv.reader([line], delimiter=delimiter))
    except csv.Error:
        return False
    if not rows:
        return False
    header = [cell.strip().lower() for cell in rows[0]]
    return (
        _findHeaderColumn(header, _NAME_HEADERS) is not None
        and _findHeaderColumn(header, _SEQUENCE_HEADERS) is not None
    )


def _detectTabularDelimiter(text: str, *, default: str = ",", allowTab: bool = False) -> str:
    """Detect tab, semicolon, or comma delimiter from the first non-empty line outside quotes."""
    firstLine = ""
    for line in text.splitlines():
        if line.strip():
            firstLine = line
            break
    if not firstLine:
        return default
    inQuotes = False
    unquotedTabs = 0
    unquotedSemicolons = 0
    unquotedCommas = 0
    for ch in firstLine:
        if ch == '"':
            inQuotes = not inQuotes
        elif not inQuotes:
            if ch == "\t":
                unquotedTabs += 1
            elif ch == ";":
                unquotedSemicolons += 1
            elif ch == ",":
                unquotedCommas += 1
    if allowTab and unquotedTabs > 0:
        return "\t"
    if unquotedSemicolons >= 1:
        if unquotedCommas == 0:
            return ";"
        if _hasNameAndSequenceHeaders(firstLine, ";") and not _hasNameAndSequenceHeaders(firstLine, ","):
            return ";"
    return default


def _parseTabularPrimers(
    text: str, *, delimiter: str, allowDegenerate: bool = False, minPrimers: int = 1,
) -> tuple[PairRecord, ...]:
    _validateMinPrimers(minPrimers)
    if "\x00" in text:
        raise ValueError("Primer table cannot contain NUL bytes.")
    try:
        rawRows = list(enumerate(csv.reader(text.splitlines(), delimiter=delimiter), start=1))
    except csv.Error as error:
        raise ValueError(f"Invalid primer table: {error}") from error
    rows = [
        (lineNo, [cell.strip() for cell in row])
        for lineNo, row in rawRows
        if any(cell.strip() for cell in row)
    ]
    if not rows:
        raise ValueError("The primer table is empty.")
    header = [cell.lower() for cell in rows[0][1]]
    nameIdx = _findHeaderColumn(header, _NAME_HEADERS)
    seqIdx = _findHeaderColumn(header, _SEQUENCE_HEADERS)
    tailIdx = next((i for i, h in enumerate(header) if h in (*_LITERAL_TAIL_HEADERS, *_NUMERIC_TAIL_HEADERS)), None)
    roleIdx = next((i for i, h in enumerate(header) if h in ("role", "strand", "direction")), None)
    hasHeader = nameIdx is not None and seqIdx is not None
    tailIsNumeric = hasHeader and tailIdx is not None and header[tailIdx] in _NUMERIC_TAIL_HEADERS
    dataRows = rows[1:] if hasHeader else rows
    if not hasHeader:
        if len(rows[0][1]) < 2:
            raise ValueError("A CSV/TSV primer table needs at least Name and Sequence columns.")
        nameIdx, seqIdx = 0, 1

    parsed: list[PairRecord] = []
    seenNames: set[str] = set()
    for physicalRow, row in dataRows:
        if max(nameIdx, seqIdx) >= len(row):
            raise ValueError(f"Row {physicalRow}: missing required Name or Sequence column.")
        rawName = _sanitizeIdentifier(row[nameIdx])
        if not rawName:
            raise ValueError(f"Row {physicalRow}: primer name is blank.")
        candidate = rawName
        suffix = physicalRow
        while candidate in seenNames:
            candidate = f"{rawName}_{suffix}"
            suffix += 1
        rawName = candidate
        seenNames.add(rawName)
        validatePrimerIdentifier(rawName)
        bases, _, mods, _ = normalizePrimerPaste(row[seqIdx])
        tail = 0
        if tailIdx is not None and tailIdx < len(row) and row[tailIdx]:
            rawTail = row[tailIdx]
            if tailIsNumeric:
                if not (rawTail.isascii() and rawTail.isdigit()):
                    raise ValueError(
                        f"Row {physicalRow}: tail length {rawTail!r} must be a non-negative integer."
                    )
                tail = int(rawTail)
            elif rawTail.isascii() and rawTail.isdigit():
                tail = int(rawTail)
            elif rawTail.startswith("-") and rawTail[1:].isascii() and rawTail[1:].isdigit():
                raise ValueError(
                    f"Row {physicalRow}: tail length {rawTail!r} must be a non-negative integer."
                )
            else:
                tailBases, _, tailMods, _ = normalizePrimerPaste(rawTail)
                if not tailBases and not tailMods:
                    raise ValueError(f"Row {physicalRow}: 5′ tail {rawTail!r} contains no DNA bases.")
                if tailBases and any(
                    isSupportedPrimerModification(m) or m.lower().startswith("/5")
                    for m in mods
                ):
                    raise ValueError(
                        f"Row {physicalRow}: place 5′ modification tokens on the 5′ tail rather than after it."
                    )
                mods = (*tailMods, *mods)
                bases = tailBases + bases
                tail = len(tailBases)
        role: str | None = None
        if roleIdx is not None and roleIdx < len(row) and row[roleIdx]:
            token = row[roleIdx].lower()
            if token in ("forward", "fwd", "f", "+", "+1", "1"):
                role = "forward"
            elif token in ("reverse", "rev", "r", "-", "-1"):
                role = "reverse"
        parsed.append(_buildPairRecord(rawName, bases, tail, mods, role, allowDegenerate=allowDegenerate))
    if len(parsed) < minPrimers:
        if minPrimers == 1:
            raise ValueError("The primer table contains no primers.")
        raise ValueError("Choose a primer file with at least two primers.")
    return tuple(parsed)


def _parseFlexibleFastaPrimers(
    text: str, *, allowDegenerate: bool = False, minPrimers: int = 1,
) -> tuple[PairRecord, ...]:
    """Parse 1+ FASTA primer records, tolerating internal spaces and disambiguating multi-word headers."""
    _validateMinPrimers(minPrimers)
    rawEntries: list[tuple[str, str]] = []
    currentHeader: str | None = None
    seqChunks: list[str] = []
    for rawLine in text.splitlines():
        line = rawLine.strip()
        if not line:
            continue
        if line.startswith(">"):
            if currentHeader is not None:
                rawEntries.append((currentHeader, "".join(seqChunks)))
            currentHeader = line[1:].strip()
            seqChunks = []
        else:
            if currentHeader is None:
                raise ValueError("FASTA primer files must begin with a '>' header line.")
            seqChunks.append(line)
    if currentHeader is not None:
        rawEntries.append((currentHeader, "".join(seqChunks)))
    if len(rawEntries) < minPrimers:
        if minPrimers == 1:
            raise ValueError("Choose at least one FASTA primer record.")
        raise ValueError("Choose at least two FASTA primer records.")

    # Disambiguate identifiers if multi-word headers share the same first token (e.g. >GFP primer fwd / rev).
    firstTokens = [header.split()[0] if header.split() else "" for header, _ in rawEntries]
    tokenCounts: dict[str, int] = {}
    for tok in firstTokens:
        tokenCounts[tok] = tokenCounts.get(tok, 0) + 1

    parsed: list[PairRecord] = []
    usedNames: set[str] = set()
    for header, rawSeq in rawEntries:
        parts = header.split(maxsplit=1)
        if not parts:
            raise ValueError("FASTA record is missing an identifier.")
        sourceId = parts[0]
        role, tail = None, 0
        if len(parts) == 2 and parts[1].lower().startswith(_MARKER):
            metadata = _METADATA.fullmatch(parts[1].rstrip())
            if metadata is None:
                raise ValueError("The OpenPlasmid pair header is incomplete or unsupported.")
            role, tail = metadata[1], int(metadata[2])
        elif tokenCounts.get(sourceId, 0) > 1 and len(parts) == 2:
            sourceId = _sanitizeIdentifier(header)
        validatePrimerIdentifier(sourceId)
        if sourceId in usedNames:
            raise ValueError("Choose FASTA records with different identifiers.")
        usedNames.add(sourceId)
        bases, _, mods, _ = normalizePrimerPaste(rawSeq)
        parsed.append(_buildPairRecord(sourceId, bases, tail, mods, role, allowDegenerate=allowDegenerate))
    return tuple(parsed)


def readPrimerCollection(
    path: str | Path,
    *,
    allowMultiFasta: bool = False,
    allowDegenerate: bool = False,
    minPrimers: int = 1,
) -> tuple[PairRecord, ...]:
    """Read 1 or more primers from CSV/TSV vendor sheets or FASTA files.

    Strict 2-record FASTA pair rules remain enforced by default unless ``allowMultiFasta=True``.
    """
    _validateMinPrimers(minPrimers)
    filePath = Path(path)
    rawBytes = captureBoundedFile(filePath, _MAX_PRIMER_FILE_BYTES)
    try:
        text = rawBytes.decode("utf-8-sig")
    except UnicodeDecodeError as error:
        raise ValueError(f"Primer file {filePath.name} is not valid UTF-8 text.") from error
    suffix = filePath.suffix.lower()
    if suffix == ".csv":
        delimiter = _detectTabularDelimiter(text, default=",")
        return _parseTabularPrimers(
            text, delimiter=delimiter, allowDegenerate=allowDegenerate, minPrimers=minPrimers,
        )
    if suffix == ".tsv":
        return _parseTabularPrimers(
            text, delimiter="\t", allowDegenerate=allowDegenerate, minPrimers=minPrimers,
        )
    if suffix in (".fa", ".fas", ".fasta", ".fna") or text.lstrip().startswith(">"):
        if allowMultiFasta:
            return _parseFlexibleFastaPrimers(
                text, allowDegenerate=allowDegenerate, minPrimers=minPrimers,
            )
        if len(rawBytes) > 64 * 1024:
            raise ValueError("Choose a primer FASTA file up to 64 KB.")
        resolved = filePath.resolve()
        records = readFastaBytes(filePath, resolved, rawBytes, "DNA", maxRecords=2).records
        return _parseStrictPrimerPair(records, allowDegenerate=allowDegenerate)
    delimiter = _detectTabularDelimiter(text, default=",", allowTab=True)
    return _parseTabularPrimers(
        text, delimiter=delimiter, allowDegenerate=allowDegenerate, minPrimers=minPrimers,
    )


def _parseStrictPrimerPair(
    records: tuple[SequenceRevision, ...], *, allowDegenerate: bool = False,
) -> tuple[PairRecord, PairRecord]:
    if len(records) != 2 or records[0].sourceId == records[1].sourceId:
        raise ValueError("Choose two FASTA records with different identifiers.")
    parsed = []
    for record in records:
        validatePrimerIdentifier(record.sourceId)
        role, tail = None, 0
        header = record.description.split(maxsplit=1)
        if len(header) == 2 and header[1].lower().startswith(_MARKER):
            metadata = _METADATA.fullmatch(header[1].rstrip())
            if metadata is None:
                raise ValueError("The OpenPlasmid pair header is incomplete or unsupported.")
            role, tail = metadata[1], int(metadata[2])
        sequence = record.sequence
        if tail >= len(sequence):
            raise ValueError(f"{record.sourceId}: A 5′ tail must leave at least one 3′ annealing base.")
        label = role.capitalize() if role else f"Record {record.sourceId}"
        entry = PrimerEntry(label, sequence[tail:], sequence[:tail], allowDegenerate=allowDegenerate)
        if entry.problem:
            raise ValueError(entry.problem)
        revision = entry.toRevision(record.sourceId)
        if revision.allowDegenerate and not entry.hasDegenerateBases:
            revision = PrimerEntry(label, sequence[tail:], sequence[:tail]).toRevision(record.sourceId)
        parsed.append(PairRecord(revision, role))
    roles = {item.role for item in parsed}
    if roles not in ({None}, {"forward", "reverse"}):
        raise ValueError("A marked pair needs one forward record and one reverse record.")
    return parsed[0], parsed[1]


def readPrimerPair(path: str | Path, *, allowDegenerate: bool = False) -> tuple[PairRecord, PairRecord]:
    """Validate both records before exposing any of the pair to the editor."""
    records = readFasta(path, moleculeType="DNA", maxRecords=2, maxBytes=64 * 1024).records
    return _parseStrictPrimerPair(records, allowDegenerate=allowDegenerate)


def writePrimerPair(
    path: str | Path, names: tuple[str, str], entries: tuple[PrimerEntry, PrimerEntry],
    approvedVersion: tuple[int, ...] | None, checkDestination: Callable[[], None],
) -> None:
    """Stage both oligos, verify the chosen destination and publish the FASTA atomically."""

    path = resolveExportDestination(path)
    if len(set(names)) != 2:
        raise ValueError("The two oligos need different FASTA identifiers.")
    lines = []
    for role, name, entry in zip(("forward", "reverse"), names, entries, strict=True):
        validatePrimerIdentifier(name)
        if entry.problem:
            raise ValueError(entry.problem)
        if entry.modifications:
            raise ValueError(
                f"{role.capitalize()} primer has chemical modifications that cannot be saved to plain FASTA."
            )
        lines.append(f">{name} openplasmid:v1 role={role} tail={len(entry.tail)}")
        lines.extend(wrap(entry.sequence, 80))
    checkDestination()
    with TemporaryDirectory(
        dir=path.parent,
        prefix=".openplasmid-primers-",
        ignore_cleanup_errors=(sys.platform == "win32"),
    ) as directory:
        staged = Path(directory) / "pair.fasta"
        with staged.open("wb") as handle:
            handle.write(("\n".join(lines) + "\n").encode("utf-8"))
            syncFile(handle)
        verified = readPrimerPair(staged, allowDegenerate=any(e.allowDegenerate for e in entries))
        for record, name, entry, role in zip(verified, names, entries, ("forward", "reverse"), strict=True):
            if (record.role, record.primer.name, record.primer.sequence, record.primer.tailLength) != (
                role, name, entry.sequence, len(entry.tail),
            ):
                raise ValueError("The saved FASTA differs from the reviewed primer pair.")
        checkDestination()
        publishStagedExport(staged, path, approvedVersion)
    if getattr(os, "O_DIRECTORY", None) is None:
        return
    try:
        syncDirectory(path.parent)
    except OSError as error:
        raise OSError(
            f"The primer pair was written. The destination folder sync failed. {error}"
        ) from error
