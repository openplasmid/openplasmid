"""Plain-text sequence capture, format sniffing, and normalization previews."""

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
import re

import Bio
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.provenance import SourceArtifact
from openplasmid.domain.sequence import MoleculeType, SequenceRevision
from openplasmid.io.atomic_io import (
    ABIF_EXTENSIONS,
    FASTA_EXTENSIONS,
    GENBANK_IMPORT_EXTENSIONS,
    MAX_FILE_BYTES,
    SNAPGENE_EXTENSIONS,
    TEXT_EXTENSIONS,
    SequenceFormat,
    SequenceImportResult,
    captureSourcePaths,
    checkCaptureSize,
    decodeFormatText,
    validateByteLimit,
)


_SNAPGENE_COOKIE = b"\x09\x00\x00\x00\x0eSnapGene"
_GENBANK_TEXT_MARKER = re.compile(rb"LOCUS[ \t]+[^ \t\r\n]")
_GENBANK_PREAMBLE_LINE = re.compile(rb"LOCUS[ \t]+\S.*[ \t][0-9]+[ \t]+bp\b")
_LITERAL_TEXT = re.compile(rb"[A-Za-z* \t\r\n]+\Z")
_UNTITLED_TEXT_LABEL = "Untitled sequence"

CLIPBOARD_INVISIBLE_SPACE_CHARS = ("\u00a0", "\u200b", "\u200c", "\u200d", "\u2060")
CLIPBOARD_INVISIBLE_SPACE_TABLE = str.maketrans("", "", "".join(CLIPBOARD_INVISIBLE_SPACE_CHARS))
_ASCII_TEXT_STRIP_TABLE = str.maketrans("", "", " \t\r\n")
_TEXT_WITH_NUMBERING_STRIP_TABLE = str.maketrans("", "", " \t\r\n0123456789")


def stripClipboardInvisibleSpaces(text: str) -> tuple[str, int]:
    """Remove clipboard invisible spacing in O(N) time, returning (cleaned, removedCount)."""
    cleaned = text.translate(CLIPBOARD_INVISIBLE_SPACE_TABLE)
    return cleaned, len(text) - len(cleaned)


@dataclass(frozen=True, slots=True)
class TextNormalization:
    """Preview the exact letters and ASCII formatting removed from literal text."""

    sequence: str
    groupingCharactersRemoved: int
    lineBreaksRemoved: int
    hasInitialBom: bool = False


@dataclass(frozen=True, slots=True)
class PlainTextSource:
    """Keep one bounded file or clipboard capture for explicit text intake."""

    sourcePath: Path | None
    resolvedPath: Path | None
    captureBytes: bytes

    def preview(
        self, moleculeType: MoleculeType, *, maxLetters: int | None = None,
        stripNumbering: bool = False,
    ) -> tuple[SequenceImportResult, TextNormalization | None]:
        """Prepare a record and show the formatting removed before accepting the import."""
        requireTextSource(
            self.sourcePath,
            detectSequenceFormat(self.captureBytes, literalProtein=moleculeType == "protein"),
        )
        return prepareTextBytes(
            self.sourcePath, self.resolvedPath, self.captureBytes, moleculeType, maxLetters,
            stripNumbering=stripNumbering,
        )


def detectSequenceFormat(
    raw: bytes, *, literalProtein: bool = False, allowGenbankPreamble: bool = False,
) -> SequenceFormat | None:
    """Detect structured sequence framing from leading source bytes."""
    if raw.startswith(b"ABIF") and len(raw) >= 6 and raw[4] <= 1:
        return "abif"
    if raw.startswith(_SNAPGENE_COOKIE):
        return "snapgene"
    start = raw.removeprefix(b"\xef\xbb\xbf").lstrip(b" \t\r\n")
    if _GENBANK_TEXT_MARKER.match(start):
        # LOCUS itself consists of valid protein symbols. Keep the standard
        # header and any content with structural syntax on the GenBank path.
        if literalProtein and not start.startswith(b"LOCUS       ") and _LITERAL_TEXT.fullmatch(start):
            return None
        return "genbank"
    if start.startswith(b">"):
        return "fasta"
    if allowGenbankPreamble:
        for line in raw[:8192].splitlines():
            if _GENBANK_PREAMBLE_LINE.match(line):
                return "genbank"
    return None


def requireTextSource(sourcePath: Path | None, detectedFormat: SequenceFormat | None) -> None:
    """Reject structured sequence content or structured suffixes during literal text intake."""
    suffix = sourcePath.suffix.lower() if sourcePath is not None else ""
    if detectedFormat or suffix in FASTA_EXTENSIONS + GENBANK_IMPORT_EXTENSIONS + SNAPGENE_EXTENSIONS + ABIF_EXTENSIONS:
        raise ValueError("Plain text intake rejects structured sequence content or structured filenames.")


def prepareTextBytes(
    sourcePath: Path | None, resolvedPath: Path | None, raw: bytes, moleculeType: MoleculeType | None,
    maxLetters: int | None = None, *, stripNumbering: bool = False,
) -> tuple[SequenceImportResult, TextNormalization | None]:
    """Validate plain-text bytes and build an import result with normalization preview."""
    hasInitialBom = raw.startswith(b"\xef\xbb\xbf")
    text = decodeFormatText(raw, "plain text", allowBom=True)
    invisibleRemoved = 0
    if sourcePath is None or stripNumbering:
        text, invisibleRemoved = stripClipboardInvisibleSpaces(text)
    if not text.isascii():
        raise ValueError("Plain text contains non-ASCII sequence or grouping symbols.")
    stripTable = _TEXT_WITH_NUMBERING_STRIP_TABLE if stripNumbering else _ASCII_TEXT_STRIP_TABLE
    sequence = text.translate(stripTable)
    if maxLetters is not None and len(sequence) > maxLetters:
        raise ValueError(f"The viewer supports up to {maxLetters:,} total sequence letters.")
    record = SeqRecord(
        Seq(sequence), id=_UNTITLED_TEXT_LABEL, name=_UNTITLED_TEXT_LABEL, description="",
    )
    source = SourceArtifact.fromCapture(
        sourcePath.name if sourcePath is not None else "Pasted sequence", raw,
    )
    try:
        revision = SequenceRevision.fromSeqRecord(
            record, moleculeType=moleculeType, sourceArtifactId=source.artifactId,
            sourceOrdinal=1, sourcePath=resolvedPath, sourceFormat="text",
        )
    except ValueError as error:
        raise ValueError(f"Plain text record 1: {error}") from error
    rawLineBreaks = text.count("\n") + text.count("\r")
    lineBreaks = rawLineBreaks - text.count("\r\n")
    grouping = (len(text) - len(sequence) - rawLineBreaks) + invisibleRemoved
    warnings = [
        f"Caller-selected {moleculeType} interpretation applies to the plain-text sequence.",
        "Plain text has no biological name, so a display label was generated.",
        "Plain text contains no structured features or construct history.",
    ]
    preview = None
    if grouping or lineBreaks:
        preview = TextNormalization(sequence, grouping, lineBreaks, hasInitialBom=hasInitialBom)
        warnings.append(
            f"Removed {grouping} ASCII grouping characters and {lineBreaks} line breaks."
        )
    if moleculeType != "protein":
        warnings.append("Topology and single/duplex strand state remain unknown.")
    if sourcePath is not None and sourcePath.suffix.lower() not in TEXT_EXTENSIONS:
        warnings.append("Plain text was read from a nonstandard filename extension.")
    return SequenceImportResult(
        (revision,), source, resolvedPath, tuple(warnings), Bio.__version__, "text", raw,
        sourcePath, f"chosen:{moleculeType}",
    ), preview


def readTextBytes(
    sourcePath: Path | None, resolvedPath: Path | None, raw: bytes, moleculeType: MoleculeType | None,
    confirmNormalization: Callable[[TextNormalization], bool] | None = None,
    *, stripNumbering: bool = False,
) -> SequenceImportResult:
    """Parse captured plain-text bytes, requiring confirmation when whitespace was removed."""
    requireTextSource(
        sourcePath, detectSequenceFormat(raw, literalProtein=moleculeType == "protein"),
    )
    result, preview = prepareTextBytes(
        sourcePath, resolvedPath, raw, moleculeType, stripNumbering=stripNumbering,
    )
    if preview is not None:
        if confirmNormalization is None:
            raise ValueError("Plain text record 1: normalization requires confirmation.")
        if confirmNormalization(preview) is not True:
            raise ValueError("Plain text record 1: normalization was declined.")
    return result


def readText(
    path: str | Path, *, moleculeType: MoleculeType,
    confirmNormalization: Callable[[TextNormalization], bool] | None = None,
    maxBytes: int = MAX_FILE_BYTES,
    stripNumbering: bool = False,
) -> SequenceImportResult:
    """Read one explicitly typed UTF-8 text sequence with no structured header.

    When normalization removes ASCII spaces, tabs or line breaks, the callback
    receives the preview and must return True for intake. Invalid or unconfirmed
    input raises ValueError. An unreadable path raises OSError.
    """
    return readTextBytes(
        *captureSourcePaths(path, maxBytes), moleculeType, confirmNormalization,
        stripNumbering=stripNumbering,
    )


def readPastedText(
    text: str, *, moleculeType: MoleculeType,
    confirmNormalization: Callable[[TextNormalization], bool] | None = None,
    maxBytes: int = MAX_FILE_BYTES,
    stripNumbering: bool = False,
) -> SequenceImportResult:
    """Capture and read literal pasted text with the same confirmation as readText.

    The capture retains the original text as UTF-8 bytes. Pasted input has no path.
    """
    capture = capturePastedText(text, maxBytes=maxBytes)
    return readTextBytes(
        None, None, capture.captureBytes, moleculeType, confirmNormalization,
        stripNumbering=stripNumbering,
    )


def capturePastedText(text: str, *, maxBytes: int = MAX_FILE_BYTES) -> PlainTextSource:
    """Capture literal pasted text independently of any external file."""
    validateByteLimit(maxBytes)
    checkCaptureSize(len(text), maxBytes)
    raw = text.encode("utf-8")
    checkCaptureSize(len(raw), maxBytes)
    cleaned, _ = stripClipboardInvisibleSpaces(text.removeprefix("\ufeff"))
    if not cleaned.isascii():
        raise ValueError("Plain text contains non-ASCII sequence or grouping symbols.")
    return PlainTextSource(None, None, raw)
