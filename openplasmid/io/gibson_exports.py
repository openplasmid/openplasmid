"""Vendor-ready oligo/dsDNA Block order tables and sequencing reference exports for Gibson assemblies."""

from __future__ import annotations

from collections.abc import Callable, Sequence
import csv
from io import StringIO
from pathlib import Path, PurePath
import re
import sys
from tempfile import TemporaryDirectory
from typing import Literal

from openplasmid.domain.sequence import SequenceRevision
from openplasmid.io.atomic_io import (
    CAPTURE_EXPORT_VERSION,
    ExpectedExportVersion,
    ExportFormat,
    captureExportDestinationVersion,
    checkExportDestination,
    checkExportDestinationVersion,
    publishStagedExport,
    resolveExportDestination,
)
from openplasmid.io.file_sync import syncDirectory, syncFile
from openplasmid.io.formats import SequenceExportResult, writeSequence
from openplasmid.io.genbank import coerceGenbankCompatibleRevision
from openplasmid.io.markdown_text import singleLineText
from openplasmid.operations.gibson import GibsonOligoOrderItem


OligoExportFormat = Literal["csv", "tsv", "fasta"]
OligoVendorPreset = Literal["idt", "idt_oligos", "idt_blocks", "idt_gblocks", "twist", "azenta", "generic"]
_VALID_VENDORS = ("idt", "idt_oligos", "idt_blocks", "idt_gblocks", "twist", "azenta", "generic")
_FORMULA_TRIGGERS = ("=", "+", "-", "@")
_FASTA_ID_SEPARATORS = re.compile(r"[\s>]+")


def sanitizeVendorIdentifierCell(value: str, fallback: str = "Oligo") -> str:
    """Keep oligo names single-line and strip leading spreadsheet formula triggers without adding quotes."""
    cleaned = singleLineText(value).strip()
    while cleaned and cleaned[0] in _FORMULA_TRIGGERS:
        cleaned = cleaned.lstrip("=+-@").strip()
    return cleaned or fallback


def deduplicateSanitizedOrderNames(
    rawNames: Sequence[str],
    *,
    fallback: str = "Oligo",
) -> tuple[str, ...]:
    """Sanitize vendor identifiers FIRST, normalize FASTA-unsafe separators, then deduplicate deterministically."""
    sanitizedBases = [
        _FASTA_ID_SEPARATORS.sub("_", sanitizeVendorIdentifierCell(raw, fallback)).strip("_") or fallback
        for raw in rawNames
    ]
    usedLower: set[str] = set()
    unique: list[str] = []
    for base in sanitizedBases:
        candidate = base
        counter = 2
        while candidate.casefold() in usedLower:
            candidate = f"{base}_{counter}"
            counter += 1
        usedLower.add(candidate.casefold())
        unique.append(candidate)
    return tuple(unique)


def sanitizeSpreadsheetTextCell(value: str) -> str:
    """Keep prose table cells single-line and neutralize Excel/Calc formula prefixes."""
    cleaned = singleLineText(value).strip()
    if cleaned.startswith(_FORMULA_TRIGGERS):
        return f"'{cleaned}"
    return cleaned


def _idtScale(item: GibsonOligoOrderItem) -> str:
    if item.role == "dsdna_synthesis":
        return "dsDNA Block"
    if item.lengthNt <= 60:
        return "25nm"
    if item.lengthNt <= 100:
        return "100nm"
    return "4nmU"


def _idtPurification(item: GibsonOligoOrderItem) -> str:
    if item.role == "dsdna_synthesis":
        return "dsDNA"
    if _idtScale(item) == "4nmU":
        # Long synthetic oligos (>100 nt) ship standard desalt ("STD") by default; PAGE is optional/61-100 nt.
        return "STD"
    if item.lengthNt <= 60:
        return "STD"
    return "PAGE"


def filterOligoOrderItems(
    items: Sequence[GibsonOligoOrderItem],
    vendor: OligoVendorPreset,
) -> tuple[GibsonOligoOrderItem, ...]:
    """Filter oligo/synthesis items matching the selected vendor preset."""
    if vendor not in _VALID_VENDORS:
        raise ValueError(f"Unsupported oligo vendor preset: {vendor!r}.")
    if vendor == "idt_oligos":
        return tuple(item for item in items if item.role != "dsdna_synthesis")
    if vendor in ("idt_blocks", "idt_gblocks"):
        return tuple(item for item in items if item.role == "dsdna_synthesis")
    return tuple(items)


def _requireFilteredVendorItems(
    items: Sequence[GibsonOligoOrderItem],
    vendor: OligoVendorPreset,
) -> tuple[GibsonOligoOrderItem, ...]:
    filtered = filterOligoOrderItems(items, vendor)
    if items and not filtered:
        if vendor in ("idt_blocks", "idt_gblocks"):
            raise ValueError(
                "No dsDNA synthesis Blocks are in this assembly. Pick 'IDT (Full)', 'IDT Oligos CSV', or 'Twist' instead."
            )
        raise ValueError(
            "No single-stranded primers or bridges are in this assembly for 'IDT Oligos CSV'. "
            "Pick 'IDT (Full)', 'dsDNA Blocks CSV', or 'Detailed' instead."
        )
    return filtered


def formatOligoOrderDelimited(
    items: Sequence[GibsonOligoOrderItem],
    *,
    delimiter: str = ",",
    vendor: OligoVendorPreset = "idt",
) -> str:
    """Serialize Gibson primers, ssDNA bridges, dsDNA Blocks, and Sanger primers as CSV or TSV."""
    filtered = _requireFilteredVendorItems(items, vendor)
    dedupNames = deduplicateSanitizedOrderNames([item.name for item in filtered])
    buffer = StringIO()
    writer = csv.writer(buffer, delimiter=delimiter, lineterminator="\n")
    if vendor == "idt":
        writer.writerow(["Name", "Sequence", "Scale", "Purification", "Role", "Notes"])
        for safeName, item in zip(dedupNames, filtered, strict=True):
            writer.writerow([
                safeName,
                singleLineText(item.sequence).strip(),
                _idtScale(item),
                _idtPurification(item),
                sanitizeSpreadsheetTextCell(item.role),
                sanitizeSpreadsheetTextCell(item.notes),
            ])
    elif vendor == "idt_oligos":
        writer.writerow(["Name", "Sequence", "Scale", "Purification"])
        for safeName, item in zip(dedupNames, filtered, strict=True):
            writer.writerow([
                safeName,
                singleLineText(item.sequence).strip(),
                _idtScale(item),
                _idtPurification(item),
            ])
    elif vendor in ("idt_blocks", "idt_gblocks"):
        writer.writerow(["Name", "Sequence"])
        for safeName, item in zip(dedupNames, filtered, strict=True):
            writer.writerow([safeName, singleLineText(item.sequence).strip()])
    elif vendor == "twist":
        writer.writerow(["Name", "Sequence"])
        for safeName, item in zip(dedupNames, filtered, strict=True):
            writer.writerow([safeName, singleLineText(item.sequence).strip()])
    elif vendor == "azenta":
        writer.writerow(["Primer Name", "Sequence (5'->3')", "Length (nt)", "Purification", "Part", "Notes"])
        for safeName, item in zip(dedupNames, filtered, strict=True):
            writer.writerow([
                safeName,
                singleLineText(item.sequence).strip(),
                item.lengthNt,
                sanitizeSpreadsheetTextCell(item.purification),
                sanitizeSpreadsheetTextCell(item.partLabel),
                sanitizeSpreadsheetTextCell(item.notes),
            ])
    else:
        writer.writerow([
            "Name", "Role", "Part", "5' Tail", "3' Annealing", "Full Sequence (5'->3')",
            "Length (nt)", "Core Tm (C)", "Recommended Ta (C)", "Purification", "Notes",
        ])
        for safeName, item in zip(dedupNames, filtered, strict=True):
            writer.writerow([
                safeName,
                sanitizeSpreadsheetTextCell(item.role),
                sanitizeSpreadsheetTextCell(item.partLabel),
                singleLineText(item.tailSequence).strip(),
                singleLineText(item.annealingSequence).strip(),
                singleLineText(item.sequence).strip(),
                item.lengthNt,
                f"{item.coreTmC:.1f}" if item.coreTmC is not None else "",
                f"{item.recommendedTaC:.1f}" if item.recommendedTaC is not None else "",
                sanitizeSpreadsheetTextCell(item.purification),
                sanitizeSpreadsheetTextCell(item.notes),
            ])
    return buffer.getvalue()


def _checkFastaHeaderField(value: str, label: str) -> str:
    if "\r" in value or "\n" in value or "\x00" in value:
        raise ValueError(f"FASTA {label} cannot contain line breaks or null bytes.")
    return singleLineText(value).strip()


def formatOligoOrderFasta(
    items: Sequence[GibsonOligoOrderItem],
    *,
    vendor: OligoVendorPreset = "idt",
) -> str:
    """Serialize ordered Gibson oligos, synthesis fragments, and Sanger primers as multi-FASTA."""
    filtered = _requireFilteredVendorItems(items, vendor)
    for item in filtered:
        checkedName = _checkFastaHeaderField(item.name, "name")
        if not _FASTA_ID_SEPARATORS.sub("_", checkedName).strip("_"):
            raise ValueError("FASTA record requires a nonempty name.")
    dedupNames = deduplicateSanitizedOrderNames([item.name for item in filtered])
    lines: list[str] = []
    for fastaId, item in zip(dedupNames, filtered, strict=True):
        role = _checkFastaHeaderField(item.role, "role")
        partLabel = _checkFastaHeaderField(item.partLabel, "part label")
        purification = _checkFastaHeaderField(item.purification, "purification")
        desc = f"{role} | {partLabel} | {item.lengthNt} nt | {purification}"
        if item.notes:
            notes = _checkFastaHeaderField(item.notes, "notes")
            if notes:
                desc = f"{desc} | {notes}"
        lines.append(f">{fastaId} {desc}")
        seq = item.sequence
        if not seq or "\x00" in seq or any(ch.isspace() for ch in seq):
            raise ValueError(
                "FASTA sequence must be nonempty and cannot contain whitespace, line breaks, or null bytes."
            )
        for start in range(0, len(seq), 80):
            lines.append(seq[start : start + 80])
    return "\n".join(lines) + ("\n" if lines else "")


def formatOligoOrderText(
    items: Sequence[GibsonOligoOrderItem],
    *,
    formatKind: OligoExportFormat = "csv",
    vendor: OligoVendorPreset = "idt",
) -> str:
    """Render an oligo/synthesis order payload in CSV, TSV, or FASTA format."""
    if formatKind == "fasta":
        return formatOligoOrderFasta(items, vendor=vendor)
    if formatKind == "tsv":
        return formatOligoOrderDelimited(items, delimiter="\t", vendor=vendor)
    if formatKind == "csv":
        return formatOligoOrderDelimited(items, delimiter=",", vendor=vendor)
    raise ValueError(f"Unsupported oligo export format: {formatKind!r}.")


def writeGibsonOligoOrder(
    destination: Path,
    items: Sequence[GibsonOligoOrderItem],
    *,
    formatKind: OligoExportFormat = "csv",
    vendor: OligoVendorPreset = "idt",
    protectedPaths: Sequence[Path | str | PurePath] = (),
    expectedVersion: ExpectedExportVersion = CAPTURE_EXPORT_VERSION,
) -> Path:
    """Atomically write an oligo/synthesis order file without touching protected open sources."""
    if not items:
        raise ValueError("There are no primers or synthesis fragments to export.")
    resolved = resolveExportDestination(destination)
    protected = tuple(item if isinstance(item, PurePath) else Path(item) for item in protectedPaths)
    checkExportDestination(resolved, protected)
    version = captureExportDestinationVersion(resolved, expectedVersion)
    payload = formatOligoOrderText(items, formatKind=formatKind, vendor=vendor).encode("utf-8")
    with TemporaryDirectory(
        prefix=".openplasmid-gibson-order-",
        dir=resolved.parent,
        ignore_cleanup_errors=sys.platform == "win32",
    ) as tmpDir:
        staged = Path(tmpDir) / f"oligos.{formatKind}"
        with staged.open("xb") as handle:
            handle.write(payload)
            syncFile(handle)
        checkExportDestination(resolved, protected)
        publishStagedExport(staged, resolved, version, requireAtomic=True)
    try:
        syncDirectory(resolved.parent)
    except OSError as error:
        raise OSError(
            f"Exported oligo order to {resolved}, but could not sync parent directory: {error}"
        ) from error
    return resolved


def writeGibsonSequencingReference(
    destination: Path,
    product: SequenceRevision,
    *,
    formatName: ExportFormat = "genbank",
    protectedPaths: Sequence[Path | str | PurePath] = (),
    confirm: Callable[[SequenceExportResult], bool] | None = None,
    expectedVersion: ExpectedExportVersion = CAPTURE_EXPORT_VERSION,
) -> Path | None:
    """Atomically write the assembled construct reference (.gbk, .dna, or .fasta) for sequencing submission."""
    if product.moleculeType != "DNA":
        raise ValueError("Sequencing reference export requires a DNA construct.")
    if formatName not in ("genbank", "fasta", "snapgene"):
        raise ValueError("Sequencing reference export supports 'genbank', 'snapgene', or 'fasta'.")
    resolved = resolveExportDestination(destination)
    protected = tuple(item if isinstance(item, PurePath) else Path(item) for item in protectedPaths)
    checkExportDestination(resolved, protected)
    approvedVersion = captureExportDestinationVersion(resolved, expectedVersion)
    exportRevision = (
        coerceGenbankCompatibleRevision(product, "Gibson_construct")
        if formatName == "genbank"
        else product
    )
    fastaHeader = singleLineText(product.name).strip() or "Gibson_construct" if formatName == "fasta" else None

    def _confirmWithVersion(report: SequenceExportResult) -> bool:
        checkExportDestinationVersion(resolved, approvedVersion)
        if confirm is None:
            return True
        return confirm(report)

    outcome = writeSequence(
        exportRevision,
        resolved,
        formatName=formatName,
        header=fastaHeader,
        protectedPaths=protected,
        confirm=_confirmWithVersion,
        omitUnstrandedFeatures=(formatName == "genbank"),
    )
    if outcome is None:
        return None
    return resolved
