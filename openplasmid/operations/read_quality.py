"""Summarize local FASTQ read lengths and Phred+33 scores."""

from __future__ import annotations

import argparse
from collections.abc import Callable, Iterable
from dataclasses import dataclass
import json
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

from openplasmid.io.atomic_io import (
    CAPTURE_EXPORT_VERSION, ExpectedExportVersion, captureBoundedFile, captureExportDestinationVersion,
    checkExportDestination,
    publishStagedExport, resolveExportDestination,
)
from openplasmid.io.fastq import MAX_PHRED, PHRED_OFFSET, iterFastq
from openplasmid.io.file_sync import syncDirectory, syncFile


_BELOW_Q20 = bytes(range(PHRED_OFFSET, PHRED_OFFSET + 20))
_BELOW_Q30 = bytes(range(PHRED_OFFSET, PHRED_OFFSET + 30))


@dataclass(frozen=True, slots=True)
class ReadQualityReport:
    """Read counts and base-weighted quality totals for one validated source.

    The fractions and mean Phred use all base calls as their denominator.
    Mean read length is the number of base calls divided by the number of reads.
    """

    sourcePath: Path
    sourceOrigin: Path
    readCount: int
    baseCount: int
    minLength: int
    maxLength: int
    q20BaseCount: int
    q30BaseCount: int
    totalPhred: int

    def __post_init__(self) -> None:
        if not all(isinstance(path, Path) and path.is_absolute() for path in (self.sourcePath, self.sourceOrigin)):
            raise ValueError("Read quality reports require absolute source paths.")
        if any(type(value) is not int for value in (
            self.readCount, self.baseCount, self.minLength, self.maxLength,
            self.q20BaseCount, self.q30BaseCount, self.totalPhred,
        )):
            raise ValueError("Read quality totals must be integers.")
        if self.readCount < 1 or not 1 <= self.minLength <= self.maxLength:
            raise ValueError("Read quality reports require at least one nonempty read and valid length bounds.")
        otherReads = self.readCount - 1
        if not self.maxLength + otherReads * self.minLength <= self.baseCount <= self.minLength + otherReads * self.maxLength:
            raise ValueError("Total bases do not match the read count and length bounds.")
        if not 0 <= self.q30BaseCount <= self.q20BaseCount <= self.baseCount:
            raise ValueError("Q20 and Q30 base counts exceed their valid bounds.")
        belowQ20 = self.baseCount - self.q20BaseCount
        q20To29 = self.q20BaseCount - self.q30BaseCount
        minPhred = q20To29 * 20 + self.q30BaseCount * 30
        maxPhred = belowQ20 * 19 + q20To29 * 29 + self.q30BaseCount * MAX_PHRED
        if not minPhred <= self.totalPhred <= maxPhred:
            raise ValueError("The Phred total is inconsistent with the base counts.")

    @property
    def meanReadLength(self) -> float:
        return self.baseCount / self.readCount

    @property
    def q20Fraction(self) -> float:
        return self.q20BaseCount / self.baseCount

    @property
    def q30Fraction(self) -> float:
        return self.q30BaseCount / self.baseCount

    @property
    def meanPhred(self) -> float:
        return self.totalPhred / self.baseCount


def summarizeFastq(
    path: str | Path, *, isCanceled: Callable[[], bool] | None = None,
) -> ReadQualityReport:
    """Return a report only after every record and the gzip trailer have been checked."""
    origin = Path(path).absolute()
    try:
        sourcePath = origin.resolve()
    except RuntimeError as error:
        raise OSError(f"Cannot resolve FASTQ source: {origin}") from error
    readCount = baseCount = minLength = maxLength = q20 = q30 = totalPhred = 0
    for record in iterFastq(sourcePath, compressed=origin.suffix.lower() == ".gz", isCanceled=isCanceled):
        length = len(record.sequence)
        minLength = min(minLength, length) if readCount else length
        maxLength = max(maxLength, length)
        readCount += 1
        baseCount += length
        q20 += len(record.quality.translate(None, _BELOW_Q20))
        q30 += len(record.quality.translate(None, _BELOW_Q30))
        totalPhred += sum(record.quality) - PHRED_OFFSET * length

    return ReadQualityReport(sourcePath, origin, readCount, baseCount, minLength, maxLength, q20, q30, totalPhred)


def _reportData(report: ReadQualityReport) -> dict[str, object]:
    return {
        "schema_version": 1,
        "source_name": report.sourceOrigin.name,
        "quality_encoding": "Phred+33",
        "read_count": report.readCount,
        "base_count": report.baseCount,
        "min_length": report.minLength,
        "max_length": report.maxLength,
        "mean_read_length": report.meanReadLength,
        "q20_base_count": report.q20BaseCount,
        "q30_base_count": report.q30BaseCount,
        "q20_fraction": report.q20Fraction,
        "q30_fraction": report.q30Fraction,
        "mean_phred": report.meanPhred,
        "definitions": {
            "mean_read_length": "Total base calls divided by the read count",
            "q20_fraction": "Base calls with Phred score at least 20 divided by total base calls",
            "q30_fraction": "Base calls with Phred score at least 30 divided by total base calls",
            "mean_phred": "Sum of Phred scores divided by total base calls",
        },
    }


def _jsonText(data: dict[str, object]) -> str:
    return json.dumps(data, indent=2, allow_nan=False) + "\n"


def _markdownText(report: ReadQualityReport) -> str:
    filename = json.dumps(report.sourceOrigin.name)
    fence = "`" * (max(map(len, re.findall(r"`+", filename)), default=0) + 1)
    return (
        "# FASTQ read quality\n\n"
        f"Source file {fence} {filename} {fence}\n\n"
        "Quality encoding Phred+33\n\n"
        "| Metric | Value |\n"
        "| --- | ---: |\n"
        f"| Reads | {report.readCount:,} |\n"
        f"| Base calls | {report.baseCount:,} |\n"
        f"| Shortest read (bases) | {report.minLength:,} |\n"
        f"| Longest read (bases) | {report.maxLength:,} |\n"
        f"| Mean length (bases per read) | {report.meanReadLength:.6g} |\n"
        f"| Q20 (base calls at Q20 or higher) | {report.q20BaseCount:,} ({report.q20Fraction:.4%}) |\n"
        f"| Q30 (base calls at Q30 or higher) | {report.q30BaseCount:,} ({report.q30Fraction:.4%}) |\n"
        f"| Mean Phred (per base call) | {report.meanPhred:.6g} |\n\n"
        "Q20 and Q30 percentages use all base calls as their denominator.\n"
    )


def writeQualityReport(
    report: ReadQualityReport, path: str | Path, *, protectedPaths: Iterable[str | Path] = (),
    expectedVersion: ExpectedExportVersion = CAPTURE_EXPORT_VERSION,
) -> Path:
    """Stage, reopen and publish a report against an optional approved destination version."""
    if not isinstance(report, ReadQualityReport):
        raise TypeError("Expected a ReadQualityReport.")
    destination = resolveExportDestination(path)
    suffix = destination.suffix.lower()
    if suffix not in (".json", ".md"):
        raise ValueError("Use a .json or .md suffix for a FASTQ quality report.")
    protected = (report.sourcePath, report.sourceOrigin, *map(Path, protectedPaths))
    checkExportDestination(destination, protected)
    version = captureExportDestinationVersion(destination, expectedVersion)

    data = _reportData(report) if suffix == ".json" else None
    payload = (_jsonText(data) if data is not None else _markdownText(report)).encode("utf-8")
    with TemporaryDirectory(
        prefix=".openplasmid-quality-", dir=destination.parent, ignore_cleanup_errors=(sys.platform == "win32"),
    ) as directory:
        staged = Path(directory) / destination.name
        with staged.open("wb") as handle:
            handle.write(payload)
            syncFile(handle)
        reopened = captureBoundedFile(staged, len(payload))
        if reopened != payload or (data is not None and json.loads(reopened) != data):
            raise ValueError("The staged FASTQ quality report failed verification.")
        checkExportDestination(destination, protected)
        publishStagedExport(staged, destination, version, requireAtomic=True)
    try:
        syncDirectory(destination.parent)
    except OSError as error:
        raise OSError(f"The quality report was written. The destination folder sync failed. {error}") from error
    return destination


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="FASTQ source file (.fastq, .fq, or gzip-compressed)")
    parser.add_argument("-o", "--output", type=Path, help="Destination .json or .md file (default: JSON to stdout)")
    options = parser.parse_args(argv)
    try:
        report = summarizeFastq(options.source)
        if options.output is None:
            sys.stdout.write(_jsonText(_reportData(report)))
        else:
            writeQualityReport(report, options.output)
    except KeyboardInterrupt:
        print("FASTQ inspection was canceled.", file=sys.stderr)
        return 130
    except (ValueError, OSError) as error:
        print(f"FASTQ report failed. {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
