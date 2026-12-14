"""Stream bounded, four-line FASTQ records with Phred+33 quality bytes."""

from __future__ import annotations

from collections.abc import Callable, Iterator
from dataclasses import dataclass
import gzip
import hashlib
import os
from pathlib import Path
from typing import BinaryIO
import zlib

from openplasmid.io.atomic_io import (
    fileStatVersion, openRegularInput, validateByteLimit, validateRecordLimit,
)


FASTQ_EXTENSIONS = (".fastq", ".fq", ".fastq.gz", ".fq.gz")
MAX_COMPRESSED_BYTES = 256 * 1024 * 1024
MAX_UNCOMPRESSED_BYTES = 1024 * 1024 * 1024
MAX_LINE_BYTES = 1024 * 1024
MAX_RECORDS = 10_000_000
PHRED_OFFSET = 33
MAX_PHRED = 93

_HEADER_BYTES = b"\t" + bytes(range(32, 127))
_BASE_BYTES = b"ACGTURYSWKMBDHVNacgturyswkmbdhvn"
_QUALITY_BYTES = bytes(range(PHRED_OFFSET, PHRED_OFFSET + MAX_PHRED + 1))


class FastqFormatError(ValueError):
    """The input is malformed, has changed during inspection, or exceeds a limit."""


@dataclass(frozen=True, slots=True)
class FastqRecord:
    """One read with its full ASCII header (after @), bases, and Phred+33 bytes."""

    header: bytes
    sequence: bytes
    quality: bytes


def _checkCanceled(isCanceled: Callable[[], bool] | None) -> None:
    if isCanceled is not None and isCanceled():
        raise InterruptedError("FASTQ inspection was canceled.")


def _checkByteLimit(size: int, maximum: int, kind: str) -> None:
    if size > maximum:
        raise FastqFormatError(f"FASTQ exceeds the {maximum:,}-byte {kind} limit.")


class _BoundedGzipInput:
    """Cap compressed bytes even when gzip reads headers or metadata without producing output."""

    def __init__(
        self,
        source: BinaryIO,
        maximum: int,
        isCanceled: Callable[[], bool] | None,
        *,
        onChunk: Callable[[bytes], None] | None = None,
    ) -> None:
        self._source = source
        self._maximum = maximum
        self._remaining = maximum
        self._isCanceled = isCanceled
        self._onChunk = onChunk

    def read(self, size: int = -1) -> bytes:
        _checkCanceled(self._isCanceled)
        if size == 0:
            return b""
        if size < 0:
            chunks: list[bytes] = []
            while True:
                _checkCanceled(self._isCanceled)
                chunk = self._source.read(self._remaining + 1)
                _checkCanceled(self._isCanceled)
                if not chunk:
                    return b"".join(chunks)
                if len(chunk) > self._remaining:
                    _checkByteLimit(self._maximum + 1, self._maximum, "compressed input")
                self._remaining -= len(chunk)
                if self._onChunk is not None:
                    self._onChunk(chunk)
                chunks.append(chunk)
        data = self._source.read(min(size, self._remaining + 1))
        _checkCanceled(self._isCanceled)
        if len(data) > self._remaining:
            _checkByteLimit(self._maximum + 1, self._maximum, "compressed input")
        self._remaining -= len(data)
        if data and self._onChunk is not None:
            self._onChunk(data)
        return data


class _HashingLineInput:
    """Forward bounded readline() calls while incrementally hashing exact raw bytes."""

    def __init__(self, source: BinaryIO, onChunk: Callable[[bytes], None]) -> None:
        self._source = source
        self._onChunk = onChunk

    def readline(self, size: int = -1) -> bytes:
        data = self._source.readline(size)
        if data:
            self._onChunk(data)
        return data


def _iterRecords(
    source: BinaryIO, *, maxUncompressedBytes: int, maxLineBytes: int, maxRecords: int,
    isCanceled: Callable[[], bool] | None,
) -> Iterator[FastqRecord]:
    remaining = maxUncompressedBytes

    def readLine(ordinal: int) -> bytes | None:
        nonlocal remaining
        _checkCanceled(isCanceled)
        raw = source.readline(min(remaining + 1, maxLineBytes + 3))
        _checkCanceled(isCanceled)
        if not raw:
            return None
        if len(raw) > remaining:
            _checkByteLimit(maxUncompressedBytes + 1, maxUncompressedBytes, "uncompressed input")
        remaining -= len(raw)
        if raw.endswith(b"\n"):
            raw = raw[:-2] if raw.endswith(b"\r\n") else raw[:-1]
        if len(raw) > maxLineBytes:
            raise FastqFormatError(f"FASTQ record {ordinal:,} exceeds the {maxLineBytes:,}-byte line limit.")
        return raw

    ordinal = 1
    while (header := readLine(ordinal)) is not None:
        if ordinal > maxRecords:
            raise FastqFormatError(f"FASTQ exceeds the {maxRecords:,}-record limit.")
        title = header[1:]
        if not header.startswith(b"@") or not title or title[:1].isspace() or title.translate(None, _HEADER_BYTES):
            raise FastqFormatError(f"FASTQ record {ordinal:,} needs an @ header with an ASCII read identifier.")

        sequence = readLine(ordinal)
        separator = readLine(ordinal)
        quality = readLine(ordinal)
        if sequence is None or separator is None or quality is None:
            raise FastqFormatError(f"FASTQ record {ordinal:,} is truncated. Expected four lines per record.")
        if not sequence or sequence.translate(None, _BASE_BYTES):
            raise FastqFormatError(f"FASTQ record {ordinal:,} needs one line of IUPAC nucleotide letters.")
        if not separator.startswith(b"+") or separator[1:] not in (b"", title):
            raise FastqFormatError(f"FASTQ record {ordinal:,} needs a + separator matching its header when repeated.")
        if len(sequence) != len(quality):
            raise FastqFormatError(f"FASTQ record {ordinal:,} has different sequence and quality lengths.")
        if quality.translate(None, _QUALITY_BYTES):
            raise FastqFormatError(f"FASTQ record {ordinal:,} has a quality byte outside ASCII 33–126 (Phred+33).")

        yield FastqRecord(title, sequence, quality)
        ordinal += 1

    if ordinal == 1:
        raise FastqFormatError("FASTQ input contains no reads.")


def iterFastq(
    path: str | Path, *, isCanceled: Callable[[], bool] | None = None,
    maxCompressedBytes: int = MAX_COMPRESSED_BYTES, maxUncompressedBytes: int = MAX_UNCOMPRESSED_BYTES,
    maxLineBytes: int = MAX_LINE_BYTES, maxRecords: int = MAX_RECORDS,
    compressed: bool | None = None,
    onSha256: Callable[[str], None] | None = None,
) -> Iterator[FastqRecord]:
    """Yield records from a regular file and check the complete input when exhausted.

    Default compression detection uses the chosen filename's .gz suffix. The
    explicit override is useful when opening a resolved target under another name.
    Byte limits include line endings except for the per-line limit. The last
    quality line may end at EOF. Earlier yielded records may precede a later error.
    When ``onSha256`` is supplied, the SHA-256 hex digest of the exact raw file
    bytes read from the pinned file descriptor is passed once EOF and stat
    stability checks succeed.
    """
    for limit in (maxCompressedBytes, maxUncompressedBytes, maxLineBytes):
        validateByteLimit(limit)
    validateRecordLimit(maxRecords)
    sourcePath = Path(path)
    if compressed is None:
        compressed = sourcePath.suffix.lower() == ".gz"

    hasher = hashlib.sha256() if onSha256 is not None else None
    onChunk = hasher.update if hasher is not None else None

    _checkCanceled(isCanceled)
    with openRegularInput(sourcePath) as source:
        initial = os.fstat(source.fileno())
        if compressed:
            _checkByteLimit(initial.st_size, maxCompressedBytes, "compressed input")
            bounded = _BoundedGzipInput(source, maxCompressedBytes, isCanceled, onChunk=onChunk)
            try:
                with gzip.GzipFile(fileobj=bounded, mode="rb") as decoded:
                    yield from _iterRecords(
                        decoded, maxUncompressedBytes=maxUncompressedBytes, maxLineBytes=maxLineBytes,
                        maxRecords=maxRecords, isCanceled=isCanceled,
                    )
                while bounded.read(65_536):
                    pass
            except (gzip.BadGzipFile, EOFError, zlib.error) as error:
                raise FastqFormatError("FASTQ gzip data is invalid or truncated.") from error
        else:
            _checkByteLimit(initial.st_size, maxUncompressedBytes, "uncompressed input")
            lineSource = _HashingLineInput(source, onChunk) if onChunk is not None else source
            yield from _iterRecords(
                lineSource,  # type: ignore[arg-type]
                maxUncompressedBytes=maxUncompressedBytes, maxLineBytes=maxLineBytes,
                maxRecords=maxRecords, isCanceled=isCanceled,
            )
        final = os.fstat(source.fileno())
        contentStable = (
            final.st_dev == initial.st_dev
            and final.st_ino == initial.st_ino
            and final.st_size == initial.st_size
            and final.st_mtime_ns == initial.st_mtime_ns
        )
        onlyLinkCountChanged = contentStable and final.st_nlink != initial.st_nlink
        if not contentStable or (
            not onlyLinkCountChanged and fileStatVersion(final) != fileStatVersion(initial)
        ):
            raise FastqFormatError("The FASTQ source changed during inspection.")
    _checkCanceled(isCanceled)
    if hasher is not None and onSha256 is not None:
        onSha256(hasher.hexdigest())
