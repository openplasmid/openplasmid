"""Format and atomically export lab-notebook Cloning Summary Markdown documents."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import TextIO

from openplasmid.domain.cds_annotations import PARTIAL_QUALIFIER
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.io.history_report import (
    HistoryReportRepository,
    exportVerifiedHistoryArtifact,
)
from openplasmid.io.markdown_text import markdownCodeSpan, markdownInline, markdownTableCell
from openplasmid.operations.history import (
    HistoryInput,
    HistoryNode,
    RecordedHistory,
    formatAssemblyRoleLabel,
    formatFivePrimeStatus,
    formatFragmentEndText,
    isLinearAssemblyNode,
    sequenceUnit,
)


def _escapeCell(value: str) -> str:
    return markdownTableCell(value)


def _formatMoleculeLabel(revision: SequenceRevision) -> str:
    declaration = revision.moleculeDeclaration
    if declaration and declaration != revision.moleculeType:
        return f"{revision.moleculeType} ({declaration})"
    return revision.moleculeType


def _formatHeader(root: HistoryNode) -> list[str]:
    revision = root.revision
    unit = sequenceUnit(revision)
    topology = revision.topology or "unspecified"
    partialCount = sum(
        1 for feature in revision.features if feature.hasQualifier(PARTIAL_QUALIFIER)
    )
    featureSummary = f"{len(revision.features):,}"
    if partialCount:
        featureSummary += f" ({partialCount:,} partial)"
    lines = [
        f"# Cloning Summary: {markdownInline(revision.name)}",
        "",
        f"- **Length**: {len(revision):,} {unit}",
        f"- **Topology**: {topology}",
        f"- **Molecule type**: {markdownInline(_formatMoleculeLabel(revision))}",
        f"- **Content SHA-256**: `{revision.contentDigest[:12]}`",
        f"- **Features**: {featureSummary}",
    ]
    return lines


def _formatSourceMaterials(history: RecordedHistory) -> list[str]:
    sources = [node for node in history.nodes if node.status == "source"]
    lines = ["## Source Materials", ""]
    if not sources:
        lines.append("No verified source materials reached.")
        return lines
    lines.extend([
        "| Name | Length | Topology | Molecule | Source Format |",
        "| --- | ---: | --- | --- | --- |",
    ])
    for node in sources:
        rev = node.revision
        lines.append(
            f"| {_escapeCell(rev.name)} | {len(rev):,} {sequenceUnit(rev)} | "
            f"{rev.topology or 'unspecified'} | {rev.moleculeType} | {rev.sourceFormat or '—'} |"
        )
    return lines


def _formatDigestStep(
    node: HistoryNode,
    settingsMap: dict[str, str],
    byRevision: dict[str, HistoryNode],
) -> list[str]:
    rev = node.revision
    unit = sequenceUnit(rev)
    templateInput = next((item for item in node.inputs if item.role == "template"), None)
    templateLabel = templateInput.sourceName if templateInput is not None else "—"
    if templateInput is not None and templateInput.sourceRevisionId in byRevision:
        templateRev = byRevision[templateInput.sourceRevisionId].revision
        templateLabel += f" ({len(templateRev):,} {sequenceUnit(templateRev)})"
    enzymes = settingsMap.get("Enzymes") or node.operationSummary or "—"
    cuts = settingsMap.get("Cuts", "—")
    cutLabel = "1 cut" if cuts == "1" else f"{cuts} cuts"
    leftEnd = (
        formatFragmentEndText(rev.duplexGeometry.leftEnd, includeChemistry=True)
        if rev.duplexGeometry is not None
        else settingsMap.get("Left end")
    )
    rightEnd = (
        formatFragmentEndText(rev.duplexGeometry.rightEnd, includeChemistry=True)
        if rev.duplexGeometry is not None
        else settingsMap.get("Right end")
    )
    lines = [
        f"- **Enzymes**: {markdownInline(enzymes)} ({cutLabel})",
        f"- **Template**: {markdownInline(templateLabel)}",
    ]
    if leftEnd is not None or rightEnd is not None:
        lines.append(
            f"- **Isolated fragment**: {len(rev):,} {unit} "
            f"(left end: {leftEnd or '—'}, right end: {rightEnd or '—'})"
        )
    else:
        lines.append(f"- **Isolated fragment**: {len(rev):,} {unit}")
    if methylation := settingsMap.get("Methylation"):
        lines.append(f"- **Template methylation**: {methylation}")
    return lines


def _formatPcrStep(
    node: HistoryNode,
    settingsMap: dict[str, str],
    byRevision: dict[str, HistoryNode],
) -> list[str]:
    rev = node.revision
    unit = sequenceUnit(rev)
    templateInput = next((item for item in node.inputs if item.role == "template"), None)
    templateLabel = templateInput.sourceName if templateInput is not None else "—"
    if templateInput is not None and templateInput.sourceRevisionId in byRevision:
        templateRev = byRevision[templateInput.sourceRevisionId].revision
        templateLabel += f" ({len(templateRev):,} {sequenceUnit(templateRev)})"
    endMode = settingsMap.get("End mode", "uncharacterized")
    lines = [
        f"- **Template**: {markdownInline(templateLabel)}",
        f"- **Product**: {len(rev):,} {unit} (end mode: {markdownInline(endMode)})",
    ]
    extraConditions: list[str] = []
    if maxMismatches := settingsMap.get("Max mismatches"):
        extraConditions.append(f"max mismatches: {maxMismatches}")
    if autoSplit := settingsMap.get("Auto-split 5′ tail"):
        extraConditions.append(f"auto-split 5′ tail: {autoSplit}")
    if degenerate := settingsMap.get("Degenerate bases"):
        extraConditions.append(f"degenerate bases: {degenerate}")
    if extraConditions:
        lines.append(f"- **PCR conditions**: {', '.join(extraConditions)}")
    if prodMethyl := settingsMap.get("Product methylation"):
        lines.append(f"- **Product methylation**: {prodMethyl}")
    for role, label in (("forwardPrimer", "Forward primer"), ("reversePrimer", "Reverse primer")):
        primer = next((item for item in node.inputs if item.role == role), None)
        if primer is None:
            continue
        seqText = markdownCodeSpan(f"5′-{primer.primerSequence}-3′") if primer.primerSequence else "—"
        lenText = f"{len(primer.primerSequence):,} nt" if primer.primerSequence else "—"
        endStatus = formatFivePrimeStatus(primer.primerFivePrimePhosphate)
        lines.append(
            f"- **{label}**: {markdownInline(primer.sourceName)} ({lenText}) · {seqText} · "
            f"5′ tail: {primer.primerTailLength:,} nt · {endStatus}"
        )
    return lines


def _inputOrientationLabel(item: HistoryInput) -> str:
    orientations = {span.orientation for span in item.spans}
    if orientations == {1}:
        return "forward"
    if orientations == {-1}:
        return "reverse"
    return "mixed"


def _formatAssemblyStep(
    node: HistoryNode,
    settingsMap: dict[str, str],
    byRevision: dict[str, HistoryNode],
) -> list[str]:
    isLinear = isLinearAssemblyNode(node)
    partCount = len(node.inputs)
    insertCount = sum(1 for item in node.inputs if item.role == "insert")
    if isLinear:
        modeLabel = f"Linear ligation ({partCount} fragments)"
    elif partCount == 1:
        modeLabel = "Circular self-ligation (1 part)"
    else:
        modeLabel = f"Circular ligation (backbone + {partCount - 1} insert(s))"
    lines = [f"- **Assembly mode**: {modeLabel}"]
    if not isLinear:
        convention = settingsMap.get("Origin convention")
        if convention and node.originOffset is not None:
            lines.append(f"- **Origin**: {convention} (offset {node.originOffset:,} bp)")
        elif convention:
            lines.append(f"- **Origin convention**: {convention}")
    lines.append("- **Ordered inputs**:")
    insertOrdinal = 0
    for idx, item in enumerate(node.inputs):
        if item.role == "insert":
            insertOrdinal += 1
        roleLabel = formatAssemblyRoleLabel(
            item.role,
            idx,
            isLinear=isLinear,
            insertCount=insertCount,
            insertOrdinal=insertOrdinal if item.role == "insert" else None,
        )
        sizeNote = ""
        if item.sourceRevisionId in byRevision:
            sourceRev = byRevision[item.sourceRevisionId].revision
            sizeNote = f" ({len(sourceRev):,} {sequenceUnit(sourceRev)})"
        lines.append(
            f"  {idx + 1}. {roleLabel}: {markdownInline(item.sourceName)}{sizeNote} — {_inputOrientationLabel(item)}"
        )
    if node.junctions:
        occNames = {
            item.occurrenceId: item.sourceName
            for item in node.inputs
            if item.occurrenceId is not None
        }
        lines.extend([
            "",
            "| Junction | Connection | Kind | Status | Flanking Sequence | Boundary |",
            "| --- | --- | --- | --- | --- | ---: |",
        ])
        for junction in node.junctions:
            leftName = _escapeCell(occNames.get(junction.leftOccurrenceId, junction.leftOccurrenceId))
            rightName = _escapeCell(occNames.get(junction.rightOccurrenceId, junction.rightOccurrenceId))
            if junction.kind == "cohesive":
                overhangEnd = next(
                    (
                        end for end in (junction.leftEnd, junction.rightEnd)
                        if end is not None and end.overhangSequence
                    ),
                    None,
                )
                kindLabel = (
                    f"cohesive ({formatFragmentEndText(overhangEnd)})"
                    if overhangEnd is not None else "cohesive"
                )
            else:
                kindLabel = junction.kind
            if junction.closesCircle:
                kindLabel = f"{kindLabel} (closes circle)"
            statusLabel = (
                f"{junction.status} ({_escapeCell(junction.reason)})"
                if junction.reason else junction.status
            )
            flanks = (
                f"<code>5′ {junction.flankLeft} &#124; {junction.flankRight} 3′</code>"
                if (junction.flankLeft or junction.flankRight)
                else "—"
            )
            boundary = f"{junction.junctionBoundary:,} bp" if junction.junctionBoundary is not None else "—"
            lines.append(
                f"| J{junction.index} | {leftName} → {rightName} | {kindLabel} | "
                f"{statusLabel} | {flanks} | {boundary} |"
            )
    return lines


def _formatAnnotationStep(node: HistoryNode) -> list[str]:
    summary = node.operationSummary or node.detail or (
        "End modification" if node.operation == "end_modification"
        else "Renamed" if node.operation == "name"
        else "Annotations edited"
    )
    parent = next((item for item in node.inputs if item.role == "parent"), None)
    lines = [f"- **Change**: {markdownInline(summary)}"]
    if parent is not None:
        lines.append(f"- **Previous revision**: {markdownInline(parent.sourceName)}")
    return lines


def _formatConstructionSteps(
    history: RecordedHistory,
    byRevision: dict[str, HistoryNode],
) -> list[str]:
    recorded = [node for node in history.nodes if node.status == "recorded"]
    lines = ["## Construction Steps", ""]
    if not recorded:
        lines.append("No recorded construction operations.")
        return lines

    opTitles = {
        "digest": "Restriction Digest",
        "pcr": "PCR Amplification",
        "assembly": "Ligation Assembly",
        "annotation": "Annotation Edit",
        "name": "Rename",
        "end_modification": "End Modification",
    }
    for index, node in enumerate(recorded, start=1):
        rev = node.revision
        title = opTitles.get(node.operation or "", "Operation")
        topo = rev.topology or "unspecified"
        lines.append(
            f"### {index}. {title}: {markdownInline(rev.name)} ({len(rev):,} {sequenceUnit(rev)}, {topo})"
        )
        lines.append("")
        settingsMap = dict(node.settings)
        if node.operation == "digest":
            lines.extend(_formatDigestStep(node, settingsMap, byRevision))
        elif node.operation == "pcr":
            lines.extend(_formatPcrStep(node, settingsMap, byRevision))
        elif node.operation == "assembly":
            lines.extend(_formatAssemblyStep(node, settingsMap, byRevision))
        elif node.operation in ("annotation", "name", "end_modification"):
            lines.extend(_formatAnnotationStep(node))
        else:
            if node.operationSummary:
                lines.append(f"- **Summary**: {markdownInline(node.operationSummary)}")
        if node.notes:
            for note in node.notes:
                lines.append(f"- **Note**: {markdownInline(note)}")
        lines.append("")
    if lines and lines[-1] == "":
        lines.pop()
    return lines


def _formatPrimersUsed(history: RecordedHistory) -> list[str]:
    seen: set[tuple[str, str, str, str | None, int, bool | None]] = set()
    rows: list[str] = []
    for node in history.nodes:
        for item in node.inputs:
            if item.role not in ("forwardPrimer", "reversePrimer"):
                continue
            roleLabel = "Forward" if item.role == "forwardPrimer" else "Reverse"
            key = (
                roleLabel,
                item.sourceRevisionId,
                item.sourceName,
                item.primerSequence,
                item.primerTailLength,
                item.primerFivePrimePhosphate,
            )
            if key in seen:
                continue
            seen.add(key)
            seqCell = markdownCodeSpan(item.primerSequence, inTable=True) if item.primerSequence else "—"
            lenCell = f"{len(item.primerSequence):,} nt" if item.primerSequence else "—"
            endCell = formatFivePrimeStatus(item.primerFivePrimePhosphate)
            rows.append(
                f"| {roleLabel} | {_escapeCell(item.sourceName)} | {lenCell} | "
                f"{seqCell} | {item.primerTailLength:,} nt | {endCell} |"
            )
    if not rows:
        return []
    return [
        "## Primers Used",
        "",
        "| Role | Name | Length | Sequence (5′→3′) | 5′ Tail | 5′ End |",
        "| --- | --- | ---: | --- | ---: | --- |",
        *rows,
    ]


def _formatIntegrityAndNotes(
    history: RecordedHistory,
    *,
    declaredParents: dict | None = None,
) -> list[str]:
    gaps = [node for node in history.nodes if node.status not in ("recorded", "source")]
    unrecordedNotes = [
        (node.revision.name, note)
        for node in history.nodes
        if node.status != "recorded"
        for note in node.notes
    ]
    declaredCount = sum(1 for parents in (declaredParents or {}).values() if parents)
    ggDiscrepancies = [
        (entry.product.name, msg)
        for entry in history.goldenGatePedigree
        for msg in entry.discrepancies
    ]
    lines = ["## Integrity & Notes", ""]
    if not gaps and not unrecordedNotes and not declaredCount and not ggDiscrepancies:
        lines.append("- **Evidence gaps**: 0 (all recorded revisions and sources verified).")
        return lines
    lines.append(f"- **Evidence gaps**: {len(gaps)}")
    for node in gaps:
        lines.append(
            f"- **Gap ({markdownInline(node.status)}) — {markdownInline(node.revision.name)}**: "
            f"{markdownInline(node.detail)}"
        )
    if declaredCount:
        unit = "revision" if declaredCount == 1 else "revisions"
        lines.append(
            f"- **User-reported parents**: {declaredCount} {unit} carry user-declared parent links "
            "(recorded separately from verified construction steps)."
        )
    for name, note in unrecordedNotes:
        lines.append(f"- **Note ({markdownInline(name)})**: {markdownInline(note)}")
    for name, msg in ggDiscrepancies:
        lines.append(f"- **Golden Gate lineage note ({markdownInline(name)})**: {markdownInline(msg)}")
    return lines


def formatCloningSummaryMarkdown(
    history: RecordedHistory,
    *,
    declaredParents: dict | None = None,
) -> str:
    """Format a verified provenance history into a lab-notebook Markdown cloning summary."""
    root = history.node(history.rootRevisionId)
    byRevision = {node.revision.revisionId: node for node in history.nodes}
    sections: list[list[str]] = [
        _formatHeader(root),
        _formatSourceMaterials(history),
        _formatConstructionSteps(history, byRevision),
    ]
    primersSection = _formatPrimersUsed(history)
    if primersSection:
        sections.append(primersSection)
    if history.gibsonPedigree:
        hasRecordedGibsonDesign = all(
            child.revisionId in history.gibsonDesignRevisionIds
            for child, _ in history.gibsonPedigree
        )
        heading = (
            "## Recorded in-silico Gibson design"
            if hasRecordedGibsonDesign
            else "## User-reported Gibson parentage"
        )
        lines = [
            heading, "",
            "| Construct | Parent role | Parent snapshot |",
            "| --- | --- | --- |",
        ]
        for child, parents in history.gibsonPedigree:
            label = f"{_escapeCell(child.name)} (`{child.revisionId}`)"
            if not parents:
                lines.append(f"| {label} | — | No parents recorded |")
            for index, parent in enumerate(parents):
                role = "Backbone" if index == 0 else f"Insert {index}"
                lines.append(f"| {label} | {role} | {_escapeCell(parent.name)} (`{parent.revisionId}`) |")
        sections.append(lines)
    if history.goldenGatePedigree:
        ggLines = [
            "## Golden Gate parentage", "",
            "| Construct | Evidence tier | Enzyme | Slot | Part role | Parent snapshot |",
            "| --- | --- | --- | --- | --- | --- |",
        ]
        for entry in history.goldenGatePedigree:
            label = f"{_escapeCell(entry.product.name)} (`{entry.product.revisionId}`)"
            enz = _escapeCell(entry.enzymeName or "—")
            if not entry.parents:
                if entry.unrecordedDraftSlots:
                    slotsText = ", ".join(entry.unrecordedDraftSlots)
                    noParentNote = f"Unrecorded draft source(s): {_escapeCell(slotsText)}"
                elif entry.discrepancies:
                    noParentNote = "Unrecorded draft source(s) — see lineage discrepancies"
                else:
                    noParentNote = "Synthetic / oligo duplexes only"
                ggLines.append(f"| {label} | {entry.evidenceTier} | {enz} | — | — | {noParentNote} |")
            for parent in entry.parents:
                roleLabel = "Backbone" if parent.partRole == "backbone" else f"Insert (slot {parent.slotOrdinal})"
                ggLines.append(
                    f"| {label} | {entry.evidenceTier} | {enz} | {parent.slotOrdinal} | {roleLabel} | "
                    f"{_escapeCell(parent.revision.name)} (`{parent.revision.revisionId}`) |"
                )
        sections.append(ggLines)
    sections.append(_formatIntegrityAndNotes(history, declaredParents=declaredParents))
    return "\n\n".join("\n".join(section) for section in sections) + "\n"


def writeCloningSummary(
    history: RecordedHistory,
    destination: str | Path,
    *,
    project: HistoryReportRepository | None = None,
    protectedPaths: tuple[Path, ...] = (),
    ensureCurrent: Callable[[], None] | None = None,
) -> Path:
    """Verify stored provenance evidence and atomically write a Markdown cloning summary."""
    def _buildMarkdownWriter(
        resolvedHistory: RecordedHistory,
        declared: dict,
        _reported: list[dict],
    ) -> Callable[[TextIO], None]:
        markdown = formatCloningSummaryMarkdown(resolvedHistory, declaredParents=declared)

        def _writeMarkdown(handle: TextIO) -> None:
            handle.write(markdown)

        return _writeMarkdown

    return exportVerifiedHistoryArtifact(
        history,
        destination,
        allowedSuffixes=(".md", ".txt"),
        suffixError="Use a .md or .txt filename for the cloning summary.",
        stagedFilename="summary.md",
        buildPayload=_buildMarkdownWriter,
        project=project,
        protectedPaths=protectedPaths,
        ensureCurrent=ensureCurrent,
        errorLabel="cloning summary",
    )
