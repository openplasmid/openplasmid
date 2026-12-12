"""Vendor-ready oligo, annealed duplex, dsDNA gene block, and Sanger exports for Golden Gate."""

from __future__ import annotations

from collections.abc import Sequence
import csv
from io import StringIO
from pathlib import Path, PurePath
import sys
from tempfile import TemporaryDirectory

from openplasmid.io.atomic_io import (
    CAPTURE_EXPORT_VERSION,
    ExpectedExportVersion,
    captureExportDestinationVersion,
    checkExportDestination,
    checkExportDestinationVersion,
    publishStagedExport,
    resolveExportDestination,
)
from openplasmid.io.file_sync import syncDirectory, syncFile
from openplasmid.io.gibson_exports import (
    OligoExportFormat,
    OligoVendorPreset,
    _checkFastaHeaderField,
    _FASTA_ID_SEPARATORS,
    _VALID_VENDORS,
    deduplicateSanitizedOrderNames,
    sanitizeSpreadsheetTextCell,
)
from openplasmid.io.markdown_text import singleLineText
from openplasmid.operations.golden_gate import GoldenGateOrderItem


def filterGoldenGateOrderItems(
    items: Sequence[GoldenGateOrderItem],
    vendor: OligoVendorPreset,
) -> tuple[GoldenGateOrderItem, ...]:
    """Filter Golden Gate primers, duplex strands, or dsDNA blocks matching the selected vendor preset."""
    if vendor not in _VALID_VENDORS:
        raise ValueError(f"Unsupported Golden Gate export vendor preset: {vendor!r}.")
    if vendor == "idt_oligos":
        return tuple(item for item in items if item.role != "dsdna_synthesis")
    if vendor in ("idt_blocks", "idt_gblocks"):
        return tuple(item for item in items if item.role == "dsdna_synthesis")
    return tuple(items)


def _requireFilteredGoldenGateItems(
    items: Sequence[GoldenGateOrderItem],
    vendor: OligoVendorPreset,
) -> tuple[GoldenGateOrderItem, ...]:
    filtered = filterGoldenGateOrderItems(items, vendor)
    if items and not filtered:
        if vendor in ("idt_blocks", "idt_gblocks"):
            raise ValueError(
                "No dsDNA synthesis blocks are in this assembly. Pick 'IDT (Full)', 'IDT Oligos', or 'Detailed' instead."
            )
        raise ValueError(
            "No single-stranded primers or oligo duplex strands are in this assembly for 'IDT Oligos'."
        )
    return filtered


def _idtScale(item: GoldenGateOrderItem) -> str:
    if item.role == "dsdna_synthesis":
        return "dsDNA Block"
    if item.lengthNt <= 60:
        return "25nm"
    if item.lengthNt <= 100:
        return "100nm"
    return "4nmU"


def _idtPurification(item: GoldenGateOrderItem) -> str:
    if item.role == "dsdna_synthesis":
        return "dsDNA"
    if item.lengthNt <= 60:
        return "STD"
    if item.lengthNt <= 100:
        return "PAGE"
    return "STD"


def _idtSequenceWithMods(item: GoldenGateOrderItem) -> str:
    baseSeq = singleLineText(item.sequence).strip()
    if item.fivePrimePhosphorylated and item.role != "dsdna_synthesis":
        return f"/5Phos/{baseSeq}"
    return baseSeq


def formatGoldenGateOrderDelimited(
    items: Sequence[GoldenGateOrderItem],
    *,
    delimiter: str = ",",
    vendor: OligoVendorPreset = "idt",
) -> str:
    """Serialize Golden Gate primers, annealed duplex oligos (/5Phos/), and dsDNA blocks as CSV/TSV."""
    filtered = _requireFilteredGoldenGateItems(items, vendor)
    dedupNames = deduplicateSanitizedOrderNames([item.name for item in filtered])
    buffer = StringIO()
    writer = csv.writer(buffer, delimiter=delimiter, lineterminator="\n")

    if vendor == "idt":
        writer.writerow(["Name", "Sequence", "Scale", "Purification", "5' Modification", "Role", "Notes"])
        for safeName, item in zip(dedupNames, filtered, strict=True):
            writer.writerow([
                safeName,
                _idtSequenceWithMods(item),
                _idtScale(item),
                _idtPurification(item),
                "5Phos" if item.fivePrimePhosphorylated else "None",
                sanitizeSpreadsheetTextCell(item.role),
                sanitizeSpreadsheetTextCell(item.notes),
            ])
    elif vendor == "idt_oligos":
        writer.writerow(["Name", "Sequence", "Scale", "Purification"])
        for safeName, item in zip(dedupNames, filtered, strict=True):
            writer.writerow([
                safeName,
                _idtSequenceWithMods(item),
                _idtScale(item),
                _idtPurification(item),
            ])
    elif vendor in ("idt_blocks", "idt_gblocks", "twist"):
        writer.writerow(["Name", "Sequence"])
        for safeName, item in zip(dedupNames, filtered, strict=True):
            writer.writerow([safeName, singleLineText(item.sequence).strip()])
    elif vendor == "azenta":
        writer.writerow([
            "Primer Name", "Sequence (5'->3')", "5' Modification", "Length (nt)",
            "Purification", "Part", "Notes",
        ])
        for safeName, item in zip(dedupNames, filtered, strict=True):
            writer.writerow([
                safeName,
                singleLineText(item.sequence).strip(),
                "5Phos" if item.fivePrimePhosphorylated else "None",
                item.lengthNt,
                sanitizeSpreadsheetTextCell(item.purification),
                sanitizeSpreadsheetTextCell(item.partLabel),
                sanitizeSpreadsheetTextCell(item.notes),
            ])
    else:
        writer.writerow([
            "Name", "Role", "Part", "5' Cap", "Motif", "Spacer", "Overhang",
            "3' Core / Body", "Full Sequence (5'->3')", "5' Modification",
            "Length (nt)", "Core Tm (C)", "Recommended Ta (C)", "Purification", "Notes",
        ])
        for safeName, item in zip(dedupNames, filtered, strict=True):
            writer.writerow([
                safeName,
                sanitizeSpreadsheetTextCell(item.role),
                sanitizeSpreadsheetTextCell(item.partLabel),
                item.capSequence,
                item.recognitionMotif,
                item.spacerSequence,
                item.overhangSequence,
                item.annealingOrBodySequence,
                singleLineText(item.sequence).strip(),
                "5Phos" if item.fivePrimePhosphorylated else "None",
                item.lengthNt,
                f"{item.coreTmC:.1f}" if item.coreTmC is not None else "",
                f"{item.recommendedTaC:.1f}" if item.recommendedTaC is not None else "",
                sanitizeSpreadsheetTextCell(item.purification),
                sanitizeSpreadsheetTextCell(item.notes),
            ])
    return buffer.getvalue()


def formatGoldenGateOrderFasta(
    items: Sequence[GoldenGateOrderItem],
    *,
    vendor: OligoVendorPreset = "idt",
) -> str:
    """Serialize Golden Gate oligos, duplexes, and synthesis blocks as multi-FASTA using identical sanitized IDs."""
    filtered = _requireFilteredGoldenGateItems(items, vendor)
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
        phosTag = " | 5Phos" if item.fivePrimePhosphorylated else ""
        desc = f"{role} | {partLabel} | {item.lengthNt} nt | {purification}{phosTag}"
        if item.notes:
            notes = _checkFastaHeaderField(item.notes, "notes")
            if notes:
                desc = f"{desc} | {notes}"
        lines.append(f">{fastaId} {desc}")
        seq = singleLineText(item.sequence).strip()
        if not seq or "\x00" in seq or any(ch.isspace() for ch in seq):
            raise ValueError(
                "FASTA sequence must be nonempty and cannot contain whitespace, line breaks, or null bytes."
            )
        for start in range(0, len(seq), 80):
            lines.append(seq[start : start + 80])
    return "\n".join(lines) + ("\n" if lines else "")


def formatGoldenGateOrderText(
    items: Sequence[GoldenGateOrderItem],
    *,
    formatKind: OligoExportFormat = "csv",
    vendor: OligoVendorPreset = "idt",
) -> str:
    """Render a Golden Gate order payload in CSV, TSV, or FASTA format."""
    if formatKind == "fasta":
        return formatGoldenGateOrderFasta(items, vendor=vendor)
    if formatKind == "tsv":
        return formatGoldenGateOrderDelimited(items, delimiter="\t", vendor=vendor)
    if formatKind == "csv":
        return formatGoldenGateOrderDelimited(items, delimiter=",", vendor=vendor)
    raise ValueError(f"Unsupported export format: {formatKind!r}.")


def writeGoldenGateOrder(
    destination: Path,
    items: Sequence[GoldenGateOrderItem],
    *,
    formatKind: OligoExportFormat = "csv",
    vendor: OligoVendorPreset = "idt",
    protectedPaths: Sequence[Path | str | PurePath] = (),
    expectedVersion: ExpectedExportVersion = CAPTURE_EXPORT_VERSION,
) -> Path:
    """Atomically write a Golden Gate order file without overwriting protected paths."""
    if not items:
        raise ValueError("There are no primers, duplex oligos, or gene blocks to export.")
    resolved = resolveExportDestination(destination)
    protected = tuple(item if isinstance(item, PurePath) else Path(item) for item in protectedPaths)
    checkExportDestination(resolved, protected)
    version = captureExportDestinationVersion(resolved, expectedVersion)
    payload = formatGoldenGateOrderText(items, formatKind=formatKind, vendor=vendor).encode("utf-8")

    with TemporaryDirectory(
        dir=resolved.parent,
        prefix=".openplasmid-gg-export-",
        ignore_cleanup_errors=(sys.platform == "win32"),
    ) as directory:
        staged = Path(directory) / resolved.name
        with staged.open("xb") as handle:
            handle.write(payload)
            syncFile(handle)
        checkExportDestination(resolved, protected)
        checkExportDestinationVersion(resolved, version)
        publishStagedExport(staged, resolved, version, requireAtomic=True)
    syncDirectory(resolved.parent)
    return resolved
