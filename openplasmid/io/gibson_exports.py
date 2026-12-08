"""Vendor-ready oligo/gBlock order tables and sequencing reference exports for Gibson assemblies."""

from __future__ import annotations

from collections.abc import Sequence
import csv
from io import StringIO
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from typing import Literal

from openplasmid.domain.sequence import SequenceRevision
from openplasmid.io.atomic_io import (
    ExportFormat,
    checkExportDestination,
    checkExportDestinationVersion,
    publishStagedExport,
    resolveExportDestination,
)
from openplasmid.io.file_sync import syncDirectory, syncFile
from openplasmid.io.formats import writeSequence
from openplasmid.operations.gibson import GibsonOligoOrderItem


OligoExportFormat = Literal["csv", "tsv", "fasta"]
OligoVendorPreset = Literal["idt", "azenta", "generic"]


def _idtScale(item: GibsonOligoOrderItem) -> str:
    if item.role == "dsdna_synthesis":
        return "gBlock"
    if item.lengthNt <= 60:
        return "25nm"
    if item.lengthNt <= 100:
        return "100nm"
    return "4nmU"


def _idtPurification(item: GibsonOligoOrderItem) -> str:
    if item.role == "dsdna_synthesis":
        return "dsDNA"
    if item.lengthNt <= 60:
        return "STD"
    return "PAGE"


def formatOligoOrderDelimited(
    items: Sequence[GibsonOligoOrderItem],
    *,
    delimiter: str = ",",
    vendor: OligoVendorPreset = "idt",
) -> str:
    """Serialize Gibson primers, ssDNA bridges, gBlocks, and Sanger primers as CSV or TSV."""
    buffer = StringIO()
    writer = csv.writer(buffer, delimiter=delimiter, lineterminator="\n")
    if vendor == "idt":
        writer.writerow(["Name", "Sequence", "Scale", "Purification", "Role", "Notes"])
        for item in items:
            writer.writerow([
                item.name,
                item.sequence,
                _idtScale(item),
                _idtPurification(item),
                item.role,
                item.notes,
            ])
    elif vendor == "azenta":
        writer.writerow(["Primer Name", "Sequence (5'->3')", "Length (nt)", "Purification", "Part", "Notes"])
        for item in items:
            writer.writerow([
                item.name,
                item.sequence,
                item.lengthNt,
                item.purification,
                item.partLabel,
                item.notes,
            ])
    else:
        writer.writerow([
            "Name", "Role", "Part", "5' Tail", "3' Annealing", "Full Sequence (5'->3')",
            "Length (nt)", "Core Tm (C)", "Recommended Ta (C)", "Purification", "Notes",
        ])
        for item in items:
            writer.writerow([
                item.name,
                item.role,
                item.partLabel,
                item.tailSequence,
                item.annealingSequence,
                item.sequence,
                item.lengthNt,
                f"{item.coreTmC:.1f}" if item.coreTmC is not None else "",
                f"{item.recommendedTaC:.1f}" if item.recommendedTaC is not None else "",
                item.purification,
                item.notes,
            ])
    return buffer.getvalue()


def formatOligoOrderFasta(items: Sequence[GibsonOligoOrderItem]) -> str:
    """Serialize ordered Gibson oligos, synthesis fragments, and Sanger primers as multi-FASTA."""
    lines: list[str] = []
    for item in items:
        desc = f"{item.role} | {item.partLabel} | {item.lengthNt} nt | {item.purification}"
        if item.notes:
            desc = f"{desc} | {item.notes}"
        lines.append(f">{item.name} {desc}")
        seq = item.sequence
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
        return formatOligoOrderFasta(items)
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
    protectedPaths: Sequence[Path] = (),
    expectedVersion: tuple[int, ...] | None = None,
) -> Path:
    """Atomically write an oligo/synthesis order file without touching protected open sources."""
    if not items:
        raise ValueError("There are no primers or synthesis fragments to export.")
    resolved = resolveExportDestination(destination)
    checkExportDestination(resolved, protectedPaths)
    if expectedVersion is not None:
        checkExportDestinationVersion(resolved, expectedVersion)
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
        publishStagedExport(staged, resolved, expectedVersion, requireAtomic=True)
    syncDirectory(resolved.parent)
    return resolved


def writeGibsonSequencingReference(
    destination: Path,
    product: SequenceRevision,
    *,
    formatName: ExportFormat = "genbank",
    protectedPaths: Sequence[Path] = (),
) -> Path:
    """Atomically write the assembled construct reference (.gbk or .fasta) for sequencing submission."""
    if product.moleculeType != "DNA":
        raise ValueError("Sequencing reference export requires a DNA construct.")
    if formatName not in ("genbank", "fasta"):
        raise ValueError("Sequencing reference export supports 'genbank' or 'fasta'.")
    resolved = resolveExportDestination(destination)
    checkExportDestination(resolved, protectedPaths)
    writeSequence(
        product, resolved, formatName=formatName,
        protectedPaths=protectedPaths, confirm=lambda _report: True,
    )
    return resolved
