"""Serialize and atomically publish Whole-Plasmid Sequencing (.fasta, .gbk, .ab1, QC) deliverables."""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import replace
import json
from pathlib import Path, PureWindowsPath
import re
import sys
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING

from openplasmid.io.abif import writeAbif
from openplasmid.io.atomic_io import (
    checkExportDestination,
    exportDestinationVersion,
    publishStagedExport,
    resolveExportDestination,
)
from openplasmid.io.file_sync import syncDirectory, syncFile
from openplasmid.io.formats import writeSequence
from openplasmid.io.genbank import coerceGenbankCompatibleRevision
from openplasmid.io.markdown_text import (
    markdownCodeSpan,
    markdownInline,
    markdownTableCell,
    singleLineText,
)

if TYPE_CHECKING:
    from openplasmid.operations.plasmid_pipeline import SequencingQcReport, WholePlasmidRunResult


def formatQcReportJson(report: SequencingQcReport) -> str:
    """Serialize SequencingQcReport to formatted JSON."""
    payload = {
        "schema_version": 1,
        "sample_name": report.sampleName,
        "source_file": report.sourcePath.name,
        "engine": report.engineUsed,
        "status": report.status,
        "topology": report.topology,
        "plasmid_length_bp": report.plasmidLengthBp,
        "raw_read_count": report.rawReadCount,
        "filtered_read_count": report.filteredReadCount,
        "mapped_read_count": report.mappedReadCount,
        "estimated_modal_length_bp": report.estimatedModalLengthBp,
        "mean_coverage": round(report.meanCoverage, 2),
        "min_coverage": report.minCoverage,
        "p10_coverage": round(report.p10Coverage, 2),
        "mean_phred": round(report.meanPhred, 2),
        "low_quality_positions": list(report.lowQualityPositions),
        "mixed_peak_positions": list(report.mixedPeakPositions),
        "homopolymer_alert_positions": list(report.homopolymerAlertPositions),
        "reference_name": report.referenceName,
        "variants": [
            {
                "position": v.position,
                "kind": v.kind,
                "reference": v.referenceBases,
                "observed": v.observedBases,
                "depth": v.depth,
                "allele_fraction": round(v.alleleFraction, 4),
                "phred": v.phred,
                "feature_impact": v.featureImpact,
            }
            for v in report.variants
        ],
        "warnings": list(report.warnings),
    }
    return json.dumps(payload, indent=2, allow_nan=False) + "\n"


def formatQcReportMarkdown(report: SequencingQcReport) -> str:
    """Render SequencingQcReport as a clean Markdown summary."""
    lines = [
        f"# Whole-Plasmid Sequencing QC — {markdownInline(report.sampleName)}",
        "",
        f"- **Status**: `{report.status}`",
        f"- **Engine**: {markdownInline(report.engineUsed)}",
        f"- **Consensus length**: {report.plasmidLengthBp:,} bp ({report.topology})",
        f"- **Reads**: {report.rawReadCount:,} raw · {report.filteredReadCount:,} filtered · {report.mappedReadCount:,} mapped",
        f"- **Coverage depth**: mean {report.meanCoverage:.1f}× · P10 {report.p10Coverage:.1f}× · min {report.minCoverage}×",
        f"- **Mean Phred quality**: Q{report.meanPhred:.1f}",
        f"- **Mixed-peak loci (>=10% minor allele)**: {len(report.mixedPeakPositions)}",
        f"- **Low-quality loci (Q < 20)**: {len(report.lowQualityPositions)}",
    ]
    if report.referenceName:
        lines.append(f"- **Expected reference**: {markdownInline(report.referenceName)}")
    lines.append("")
    if report.variants:
        lines.extend([
            "## Variants vs. Reference",
            "",
            "| Position | Kind | Ref | Obs | Depth | Allele Freq | Phred | Impact |",
            "| ---: | --- | --- | --- | ---: | ---: | ---: | --- |",
        ])
        for v in report.variants:
            lines.append(
                f"| {v.position:,} | {markdownTableCell(v.kind)} "
                f"| {markdownCodeSpan(v.referenceBases, inTable=True)} "
                f"| {markdownCodeSpan(v.observedBases, inTable=True)} "
                f"| {v.depth}× | {v.alleleFraction:.1%} | Q{v.phred} "
                f"| {markdownTableCell(v.featureImpact)} |"
            )
        lines.append("")
    elif report.referenceName:
        lines.extend(["## Variants vs. Reference", "", "No mismatches or indels detected (100% match).", ""])
    if report.warnings:
        lines.extend(["## QC Warnings", ""])
        lines.extend(f"- {markdownInline(w)}" for w in report.warnings)
        lines.append("")
    return "\n".join(lines)


def _atomicWriteText(destination: Path, text: str, *, protectedPaths: Sequence[Path]) -> Path:
    resolved = resolveExportDestination(destination)
    checkExportDestination(resolved, protectedPaths)
    version = exportDestinationVersion(resolved)
    payload = text.encode("utf-8")
    with TemporaryDirectory(
        prefix=".openplasmid-wps-", dir=resolved.parent, ignore_cleanup_errors=(sys.platform == "win32"),
    ) as tmpDir:
        staged = Path(tmpDir) / resolved.name
        with staged.open("xb") as handle:
            handle.write(payload)
            syncFile(handle)
        publishStagedExport(staged, resolved, version, requireAtomic=True)
    syncDirectory(resolved.parent)
    return resolved


def sanitizeWpsDeliverableStem(raw: str, fallback: str = "plasmid_consensus") -> str:
    """Normalize a user or sample name into a safe single-segment deliverable filename stem."""
    cleaned = "".join(
        ch if (ch.isascii() and ch.isalnum()) or ch in ("_", "-") else "_"
        for ch in singleLineText(raw)
    )
    cleaned = re.sub(r"_+", "_", cleaned).strip("._- ")
    if len(cleaned) > 96:
        cleaned = cleaned[:96].rstrip("._- ")
    if not cleaned or not any(ch.isalnum() for ch in cleaned):
        cleaned = fallback
    if PureWindowsPath(cleaned).is_reserved():
        cleaned = f"_{cleaned}"
    return cleaned


def wpsDeliverablePaths(
    outputDirectory: str | Path,
    sampleName: str,
    *,
    stem: str | None = None,
) -> dict[str, Path]:
    """Compute the canonical 5 deliverable paths inside ``outputDirectory``."""
    outDir = Path(outputDirectory).resolve()
    baseStem = sanitizeWpsDeliverableStem(stem if stem is not None else sampleName)
    return {
        "fasta": outDir / f"{baseStem}.fasta",
        "gbk": outDir / f"{baseStem}.gbk",
        "ab1": outDir / f"{baseStem}.ab1",
        "qc_json": outDir / f"{baseStem}_qc.json",
        "qc_md": outDir / f"{baseStem}_qc.md",
    }


def writeWholePlasmidDeliverables(
    result: WholePlasmidRunResult,
    outputDirectory: str | Path,
    *,
    stem: str | None = None,
    protectedPaths: Iterable[str | Path] = (),
) -> dict[str, Path]:
    """Atomically write .fasta, .gbk, .ab1, _qc.json, and _qc.md deliverables to outputDirectory."""
    rawDir = Path(outputDirectory)
    if rawDir.is_symlink() or (rawDir.exists() and not rawDir.is_dir()):
        raise ValueError(f"Output directory must be a regular directory: {rawDir}")
    outDir = rawDir.resolve()
    outDir.mkdir(parents=True, exist_ok=True)
    paths = wpsDeliverablePaths(outDir, result.qcReport.sampleName, stem=stem)
    protected = (result.qcReport.sourcePath, *(Path(p) for p in protectedPaths))
    for target in paths.values():
        checkExportDestination(resolveExportDestination(target), protected)

    fastaHeader = singleLineText(result.consensusRevision.name).strip() or "plasmid_consensus"
    gbkRevision = coerceGenbankCompatibleRevision(result.annotatedRevision, "plasmid_consensus")
    safeAbifName = singleLineText(result.chromatogram.sampleName).strip() or "plasmid_consensus"
    abifTrace = (
        result.chromatogram
        if result.chromatogram.sampleName == safeAbifName
        else replace(result.chromatogram, sampleName=safeAbifName)
    )

    writeSequence(
        result.consensusRevision, paths["fasta"], formatName="fasta", header=fastaHeader,
        protectedPaths=protected, confirm=lambda _report: True,
    )
    writeSequence(
        gbkRevision, paths["gbk"], formatName="genbank",
        protectedPaths=protected, confirm=lambda _report: True, omitUnstrandedFeatures=True,
    )
    writeAbif(abifTrace, paths["ab1"], protectedPaths=protected)
    _atomicWriteText(paths["qc_json"], formatQcReportJson(result.qcReport), protectedPaths=protected)
    _atomicWriteText(paths["qc_md"], formatQcReportMarkdown(result.qcReport), protectedPaths=protected)
    return paths
