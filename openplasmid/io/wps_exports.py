"""Serialize and atomically publish Whole-Plasmid Sequencing (.fasta, .gbk, .ab1, QC) deliverables."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import replace
import json
import os
from pathlib import Path, PureWindowsPath
import re
import shutil
import sys
from tempfile import TemporaryDirectory, mkdtemp
from typing import TYPE_CHECKING

from openplasmid.io.abif import writeAbif
from openplasmid.io.atomic_io import (
    CAPTURE_EXPORT_VERSION,
    ExpectedExportVersion,
    captureExportDestinationVersion,
    checkExportDestination,
    checkExportDestinationVersion,
    exportDestinationVersion,
    publishStagedExport,
    resolveExportDestination,
    restoreWindowsInheritedDacl,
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
        "reference_status": report.referenceStatus,
        "reference_revision_id": report.referenceRevisionId,
        "reference_content_sha256": report.referenceContentSha256,
        "source_sha256": report.sourceSha256,
        "chromatogram_origin": "synthetic_pileup",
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
        "- **Chromatogram**: Synthetic 4-channel AB1 derived from read pileup (not an independent Sanger read)",
    ]
    if report.referenceName:
        refDigest = f" (`{report.referenceContentSha256[:12]}`)" if report.referenceContentSha256 else ""
        lines.append(f"- **Expected reference**: {markdownInline(report.referenceName)}{refDigest}")
    else:
        lines.append("- **Expected reference**: None supplied (consensus not compared against an expected sequence)")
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


def _stageTextFile(destination: Path, text: str) -> Path:
    payload = text.encode("utf-8")
    with destination.open("xb") as handle:
        handle.write(payload)
        syncFile(handle)
    return destination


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
    expectedVersions: Mapping[str, ExpectedExportVersion] | None = None,
) -> dict[str, Path]:
    """Stage, verify, and atomically publish .fasta, .gbk, .ab1, _qc.json, and _qc.md deliverables."""
    rawDir = Path(outputDirectory)
    if rawDir.is_symlink() or (rawDir.exists() and not rawDir.is_dir()):
        raise ValueError(f"Output directory must be a regular directory: {rawDir}")
    protectedList = [result.qcReport.sourcePath]
    if result.qcReport.referencePath is not None:
        protectedList.append(result.qcReport.referencePath)
    protectedList.extend(Path(p) for p in protectedPaths)
    protected = tuple(dict.fromkeys(protectedList))

    probedOutDir = rawDir.resolve() if rawDir.exists() else resolveExportDestination(rawDir / "probe").parent
    probedPaths = wpsDeliverablePaths(probedOutDir, result.qcReport.sampleName, stem=stem)
    for target in probedPaths.values():
        checkExportDestination(resolveExportDestination(target), protected)

    outDir = rawDir.resolve()
    outDir.mkdir(parents=True, exist_ok=True)
    paths = wpsDeliverablePaths(outDir, result.qcReport.sampleName, stem=stem)
    resolvedTargets = {key: resolveExportDestination(target) for key, target in paths.items()}
    versions: dict[str, tuple[int, ...] | None] = {}
    for key, dest in resolvedTargets.items():
        checkExportDestination(dest, protected)
        expected = (
            expectedVersions[key]
            if expectedVersions is not None and key in expectedVersions
            else CAPTURE_EXPORT_VERSION
        )
        versions[key] = captureExportDestinationVersion(dest, expected)

    fastaHeader = singleLineText(result.consensusRevision.name).strip() or "plasmid_consensus"
    gbkRevision = coerceGenbankCompatibleRevision(result.annotatedRevision, "plasmid_consensus")
    safeAbifName = singleLineText(result.chromatogram.sampleName).strip() or "plasmid_consensus"
    if result.chromatogram.origin == "synthetic_pileup" and "synthetic" not in safeAbifName.casefold():
        suffix = " [synthetic pileup]"
        maxPrefixBytes = 4095 - len(suffix.encode("utf-8"))
        prefixBytes = safeAbifName.encode("utf-8")[:maxPrefixBytes]
        abifSampleName = prefixBytes.decode("utf-8", errors="ignore").rstrip() + suffix
    else:
        abifSampleName = safeAbifName
    abifTrace = (
        result.chromatogram
        if result.chromatogram.sampleName == abifSampleName
        else replace(result.chromatogram, sampleName=abifSampleName)
    )

    with TemporaryDirectory(
        prefix=".openplasmid-wps-bundle-",
        dir=outDir,
        ignore_cleanup_errors=(sys.platform == "win32"),
    ) as tmpDir:
        stagedDir = Path(tmpDir) / "staged"
        backupDir = Path(tmpDir) / "backup"
        stagedDir.mkdir()
        backupDir.mkdir()

        stagedPaths = {key: stagedDir / dest.name for key, dest in resolvedTargets.items()}
        writeSequence(
            result.consensusRevision, stagedPaths["fasta"], formatName="fasta", header=fastaHeader,
            protectedPaths=protected, confirm=lambda _report: True,
        )
        writeSequence(
            gbkRevision, stagedPaths["gbk"], formatName="genbank",
            protectedPaths=protected, confirm=lambda _report: True, omitUnstrandedFeatures=True,
        )
        writeAbif(abifTrace, stagedPaths["ab1"], protectedPaths=protected)
        _stageTextFile(stagedPaths["qc_json"], formatQcReportJson(result.qcReport))
        _stageTextFile(stagedPaths["qc_md"], formatQcReportMarkdown(result.qcReport))

        for key, dest in resolvedTargets.items():
            checkExportDestination(dest, protected)
            checkExportDestinationVersion(dest, versions[key])

        backupPaths: dict[str, Path] = {}
        for key, dest in resolvedTargets.items():
            if versions[key] is not None:
                backupTarget = backupDir / dest.name
                with dest.open("rb") as src, backupTarget.open("xb") as dst:
                    shutil.copyfileobj(src, dst)
                    syncFile(dst)
                backupPaths[key] = backupTarget

        publishedEntries: list[tuple[str, tuple[int, ...] | None]] = []
        try:
            for key in ("fasta", "gbk", "ab1", "qc_json", "qc_md"):
                dest = resolvedTargets[key]
                publishStagedExport(stagedPaths[key], dest, versions[key], requireAtomic=True)
                publishedVersion = exportDestinationVersion(dest)
                publishedEntries.append((key, publishedVersion))
        except BaseException as publishError:
            rollbackFailures: list[tuple[str, Path, Path | None, OSError]] = []
            rollbackConflicts: list[tuple[str, Path, Path | None]] = []
            for key, publishedVersion in reversed(publishedEntries):
                dest = resolvedTargets[key]
                backupTarget = backupPaths.get(key)
                try:
                    currentVersion = exportDestinationVersion(dest)
                except OSError as statError:
                    rollbackFailures.append((key, dest, backupTarget, statError))
                    continue
                if publishedVersion is None or currentVersion != publishedVersion:
                    if currentVersion is None and backupTarget is None:
                        continue
                    rollbackConflicts.append((key, dest, backupTarget))
                    continue
                try:
                    if backupTarget is not None and backupTarget.exists():
                        os.replace(backupTarget, dest)
                        restoreWindowsInheritedDacl(dest)
                    else:
                        dest.unlink(missing_ok=True)
                except OSError as rollbackError:
                    rollbackFailures.append((key, dest, backupTarget, rollbackError))

            if rollbackFailures or rollbackConflicts:
                recoveryDir: Path | None = None
                preservedFiles: list[Path] = []
                preserveErrors: list[str] = []
                unrestoredBackups = [
                    (dest, backupTarget)
                    for _key, dest, backupTarget, _err in rollbackFailures
                    if backupTarget is not None and backupTarget.exists()
                ] + [
                    (dest, backupTarget)
                    for _key, dest, backupTarget in rollbackConflicts
                    if backupTarget is not None and backupTarget.exists()
                ]
                if unrestoredBackups:
                    try:
                        recoveryDir = Path(mkdtemp(prefix="openplasmid-wps-recovery-", dir=outDir))
                    except OSError as mkdirError:
                        preserveErrors.append(f"could not create recovery directory in {outDir}: {mkdirError}")
                    else:
                        for dest, backupTarget in unrestoredBackups:
                            savedBackup = recoveryDir / dest.name
                            try:
                                try:
                                    os.replace(backupTarget, savedBackup)
                                except OSError:
                                    with backupTarget.open("rb") as src, savedBackup.open("xb") as dst:
                                        shutil.copyfileobj(src, dst)
                                        syncFile(dst)
                                restoreWindowsInheritedDacl(savedBackup)
                                preservedFiles.append(savedBackup)
                            except OSError as copyError:
                                preserveErrors.append(f"{dest.name}: {copyError}")
                        if preservedFiles:
                            try:
                                syncDirectory(recoveryDir)
                            except OSError:
                                pass
                            try:
                                syncDirectory(outDir)
                            except OSError:
                                pass
                        else:
                            try:
                                recoveryDir.rmdir()
                            except OSError:
                                pass
                            recoveryDir = None

                msgParts = [f"Whole-plasmid export failed ({publishError})."]
                if rollbackConflicts:
                    conflictNames = ", ".join(dest.name for _key, dest, _bk in rollbackConflicts)
                    msgParts.append(
                        f"Rollback detected concurrent external modifications and left these file(s) "
                        f"untouched: {conflictNames}."
                    )
                if rollbackFailures:
                    failureDetails = "; ".join(
                        f"{dest.name} ({err})" for _key, dest, _bk, err in rollbackFailures
                    )
                    msgParts.append(f"Rollback could not restore all files: {failureDetails}.")
                if recoveryDir is not None and preservedFiles:
                    savedNames = ", ".join(p.name for p in preservedFiles)
                    msgParts.append(
                        f"Original backup(s) ({savedNames}) were preserved in recovery directory: {recoveryDir}"
                    )
                if preserveErrors:
                    msgParts.append(f"Backup preservation errors: {'; '.join(preserveErrors)}")
                if isinstance(publishError, Exception):
                    raise OSError(" ".join(msgParts)) from publishError
                raise
            raise

    syncDirectory(outDir)
    return paths
