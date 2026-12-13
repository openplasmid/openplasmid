"""Build printable evidence from immutable OpenPlasmid workflow snapshots."""

from collections import defaultdict
from collections.abc import Iterable
from itertools import pairwise
import re

from Bio.SeqUtils import gc_fraction

from openplasmid.domain.cds_annotations import PARTIAL_QUALIFIER
from openplasmid.domain.coordinates import SelectionSegment
from openplasmid.domain.geometry import FragmentEnd
from openplasmid.domain.primers import (
    PrimerBinding, PrimerRevision, isSupportedPrimerModification,
)
from openplasmid.domain.provenance import DeclaredParent, IllustrationAttribution, OutputReference
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.domain.validation import DEFINITE_DNA_BASES
from openplasmid.operations.assembly import AssemblyInputSpec, AssemblyRun, JunctionEvaluation, orientedAssemblyEnds
from openplasmid.operations.conversion import complementBases, extractSegmentsSequence, reverseComplementBases
from openplasmid.operations.experiment_report_model import (
    ExperimentReport, ReportBlock, ReportCard, ReportFigure, ReportTable, ReportText,
)
from openplasmid.operations.gel import GelMarker, GelSettings
from openplasmid.operations.gibson import GibsonDesignResult
from openplasmid.operations.gibson_reference import recordedGibsonJunctions, referenceFeatureLocation
from openplasmid.operations.gibson_stoichiometry import GibsonReactionMix
from openplasmid.operations.golden_gate import GoldenGateDesignResult
from openplasmid.operations.golden_gate_stoichiometry import GoldenGateReactionMix
from openplasmid.operations.history import (
    GibsonPedigree, GoldenGatePedigree, HistoryNode, RecordedHistory, formatAssemblyRoleLabel, formatFivePrimeStatus,
    formatFragmentEndText, isLinearAssemblyNode, sequenceUnit,
)
from openplasmid.operations.pcr import PcrRun, bindingMismatchPositions, effectiveRunPrimerSpecs
from openplasmid.operations.primer_structures import (
    PrimerMeltingEstimate, PrimerStructureResult, assessPrimerStructures, estimateFullPrimerMelting,
    estimatePrimerMelting, structureEngineVersion,
)
from openplasmid.operations.restriction import DAM_METHYLATED_GATC_MODEL, RestrictionCut, RestrictionDigest
from openplasmid.operations.restriction_requirements import isDamBlockedSite
from openplasmid.rendering.experiment_figures import (
    ampliconSvg, assemblyGelSvg, assemblyMapSvg, assemblySchematicSvg, constructMapSvg, digestGelSvg, digestMapSvg,
    genealogySvgs, gibsonDesignGelSvg, gibsonDesignMapSvg, gibsonSchematicSvg,
    goldenGateDesignGelSvg, goldenGateDesignMapSvg, historySnapshotMapSvg,
    illustrationAttributionSvg, pcrGelSvg, pcrTemplateSvg,
    reportedParentSvgs,
)
from openplasmid.storage.catalogues import loadDnaLadders


_MISSING = "—"
_OPERATIONS = {
    "digest": "Restriction digest", "pcr": "PCR amplification", "assembly": "Ligation assembly",
    "annotation": "Annotation edit", "name": "Rename", "end_modification": "End modification",
}
_END_MODES = {"unknown": "Uncharacterized", "blunt": "Blunt", "taq_3prime_a": "Taq 3′-A overhang"}
_POLYMERASES = {
    "standard": "Standard", "neb_q5": "NEB Q5", "phusion_hf": "Phusion HF", "taq": "Taq",
    "primer3": "Primer3", "custom": "Custom",
}


def _length(revision: SequenceRevision) -> str:
    return f"{len(revision):,} {sequenceUnit(revision)}"


def _countLabel(count: int, label: str) -> str:
    return f"{count:,} {label}{'' if count == 1 else 's'}"


def _topology(revision: SequenceRevision) -> str:
    return (revision.topology or "unspecified").capitalize()


def _orientation(strand: int | None) -> str:
    if strand == 1:
        return "Forward (+)"
    if strand == -1:
        return "Reverse (−)"
    if strand == 0:
        return "Unstranded"
    if strand is None:
        return "Unspecified"
    return f"Strand {strand}"


def _intervals(spans: Iterable[SelectionSegment], *, circleLength: int = 0) -> str:
    """Display ordered, zero-based half-open spans as one-based inclusive bases."""
    segments = tuple(spans)
    if not segments:
        return _MISSING
    text = " → ".join(f"{start + 1:,}–{end:,}" for start, end in segments)
    wraps = circleLength and any(
        (left[1] == circleLength and right[0] == 0)
        or (left[0] == 0 and right[1] == circleLength)
        for left, right in pairwise(segments)
    )
    return f"{text} (wraps origin)" if wraps else text


def _boundary(coordinate: int, revision: SequenceRevision) -> str:
    if coordinate == 0 and revision.topology == "circular":
        return f"{len(revision):,}|1"
    return f"{coordinate:,}|{coordinate + 1:,}"


def _groupBases(bases: str) -> str:
    return " ".join(bases[start:start + 10] for start in range(0, len(bases), 10))


def _gc(bases: str) -> str:
    if not set(bases.upper()) & set("ACGTUSW"):
        return "Unresolved"
    return f"{100 * gc_fraction(bases):.1f}%"


def _revisionFields(revision: SequenceRevision) -> tuple[tuple[str, str], ...]:
    strand = {
        "duplex": "Double-stranded", "single": "Single-stranded", "unknown": "Strand state unspecified",
        "not_applicable": "",
    }[revision.strandState]
    molecule = "Protein" if revision.moleculeType == "protein" else f"{revision.moleculeType} · {strand}"
    composition = () if revision.moleculeType == "protein" else (("GC (resolved composition)", _gc(revision.sequence)),)
    return (
        ("Name", revision.name), ("Length", _length(revision)), ("Topology", _topology(revision)),
        ("Molecule", molecule), *composition,
        ("Features", f"{len(revision.features):,}"), ("Content SHA-256", revision.contentDigest[:12]),
    )


def _end(end: FragmentEnd | None) -> str:
    if end is None:
        return "Unrecorded"
    return formatFragmentEndText(end, includeChemistry=True)


def _terminalFields(revision: SequenceRevision) -> tuple[tuple[str, str], ...]:
    if revision.topology == "circular" or revision.moleculeType != "DNA":
        return ()
    geometry = revision.duplexGeometry
    return (
        ("Left terminus", _end(geometry.leftEnd if geometry else None)),
        ("Right terminus", _end(geometry.rightEnd if geometry else None)),
    )


def _marker(marker: GelMarker | None) -> GelMarker:
    if marker is not None:
        return marker
    default = GelMarker()
    try:
        profile = next(
            (item for item in loadDnaLadders() if item.ladderId == default.ladderId), None,
        )
    except (OSError, ValueError):
        return default
    return GelMarker.fromProfile(profile) if profile is not None else default


def _gelCaption(marker: GelMarker, settings: GelSettings) -> str:
    markerLabel = marker.profile.name if marker.profile is not None else f"{marker.ladderId} (profile unavailable)"
    return (
        f"{markerLabel} · {settings.minimumBp:,}–{settings.maximumBp:,} bp display range. "
        "Illustrative linear dsDNA size scale. Migration and yield are uncalibrated."
    )


def _notes(blocks: list[ReportBlock], title: str, notes: Iterable[str]) -> None:
    values = tuple(dict.fromkeys(note for note in notes if note))
    if values:
        blocks.append(ReportText(title, "\n".join(f"• {note}" for note in values)))


def _featureNames(revision: SequenceRevision, partialIds: set[str]) -> str:
    return "\n".join(
        f"{feature.displayLabel}{' (partial)' if feature.featureId in partialIds or feature.hasQualifier(PARTIAL_QUALIFIER) else ''}"
        for feature in revision.features
    ) or _MISSING


def _generatedOverhang(cut: RestrictionCut, sequence: str) -> str:
    if cut.bottomOffset == 0:
        return "Blunt"
    start = cut.topBoundary if cut.bottomOffset > 0 else cut.bottomBoundary
    length = abs(cut.bottomOffset)
    bases = sequence[start:start + length]
    if len(bases) < length:
        bases += sequence[:length - len(bases)]
    kind = "5′" if cut.bottomOffset > 0 else "3′"
    return f"{kind} · {_groupBases(bases)} / {_groupBases(reverseComplementBases(bases, 'DNA'))}"


def _digestTables(run: RestrictionDigest) -> tuple[ReportTable, ...]:
    template = run.template
    sequence = template.sequence
    circular = template.topology == "circular"
    circleLength = len(template) if circular else 0
    counts: dict[str, int] = defaultdict(int)
    cutRows = []
    for cut in run.cuts:
        names = tuple(dict.fromkeys(site.enzymeName for site in cut.sites))
        for name in names:
            counts[name] += 1
        cutRows.append((
            " / ".join(names), _boundary(cut.topBoundary, template), _boundary(cut.bottomBoundary, template),
            _generatedOverhang(cut, sequence),
            "\n".join(dict.fromkeys(
                f"{site.enzymeName} · {_intervals(site.sourceParts, circleLength=circleLength)} · {_orientation(site.orientation)}"
                for site in cut.sites
            )),
        ))

    damSites: dict[str, set[tuple[int, int]]] = defaultdict(set)
    possible: dict[str, set[tuple[int, int]]] = defaultdict(set)
    definite: dict[str, set[tuple[int, int]]] = defaultdict(set)
    damPossible = (
        run.digestModel != DAM_METHYLATED_GATC_MODEL
        and (template.methylation is None or template.methylation.dam is not False)
    )
    for site in run.sites:
        span = (site.start, site.end)
        if site.certainty == "possible":
            possible[site.enzymeName].add(span)
            continue
        definite[site.enzymeName].add(span)
        if damPossible and isDamBlockedSite(site.enzymeName, sequence, *span, circular):
            damSites[site.enzymeName].add(span)

    warningsText = "\n".join(run.warnings)
    recipeRows = []
    for enzyme in run.enzymes:
        name = enzyme.name
        cutOffsets = " / ".join(f"{pair.topOffset}/{pair.bottomOffset}" for pair in enzyme.cleavagePairs)
        motif = f"{enzyme.recognitionSite}\nTop/Bottom {cutOffsets or 'unrecorded'}"
        notes = []
        if set(enzyme.recognitionSite) - DEFINITE_DNA_BASES:
            notes.append("IUPAC motif")
        if ambiguous := len(possible[name] - definite[name]):
            notes.append(f"{ambiguous:,} possible site(s) only")
        if damCount := len(damSites[name]):
            notes.append(f"{damCount:,} site(s) sensitive to Dam inhibition. Ideal-model cuts retained.")
        if warningsText and re.search(rf"(?<!\w){re.escape(name)}(?!\w)", warningsText):
            notes.append("See recorded warnings")
        count = counts[name]
        recipeRows.append((name, motif, f"{count:,} {'cut' if count == 1 else 'cuts'}", "\n".join(notes) or _MISSING))
    tables = [ReportTable(
        "Digestion recipe", ("Enzyme", "Recognition motif and cut offsets", "Cuts", "Notes and warnings"),
        tuple(recipeRows), (1, 1.8, 0.7, 2.9),
    )]
    if cutRows:
        tables.append(ReportTable(
            "Cleavage table", ("Enzyme", "Top cut", "Bottom cut", "Generated overhang", "Recognition interval"),
            tuple(cutRows), (1.1, 0.85, 0.85, 1.6, 2.2), (3,),
        ))
    return tuple(tables)


_DEFAULT_GEL_SETTINGS = GelSettings()


def buildDigestionReport(
    run: RestrictionDigest, *, marker: GelMarker | None = None, settings: GelSettings = _DEFAULT_GEL_SETTINGS,
) -> ExperimentReport:
    """Snapshot one recorded restriction digest and its predicted fragments."""
    template = run.template
    model = (
        "Assumed fully Dam-methylated GATC"
        if run.digestModel == DAM_METHYLATED_GATC_MODEL else "Default ideal digest"
    )
    stateLabels = {True: "methylated", False: "unmethylated", None: "unspecified"}
    methylation = template.methylation
    methylationText = "Unspecified"
    if methylation is not None:
        methylationText = " · ".join(
            f"{name} {stateLabels[value]}"
            for name, value in (("Dam", methylation.dam), ("Dcm", methylation.dcm), ("CpG", methylation.cpg))
        )
    blocks: list[ReportBlock] = [ReportCard("Substrate sequence", (
        *_revisionFields(template), *_terminalFields(template), ("Digest model", model),
        ("Recorded methylation", methylationText),
    ))]
    if run.status == "completed":
        blocks.append(ReportFigure(
            "Construct and cleavage sites", digestMapSvg(run),
            maxHeight=410,
        ))
    blocks.extend(_digestTables(run))
    release = run.catalogueRelease
    blocks.append(ReportCard("Digest run record", (
        ("Status", run.status.capitalize()), ("Run recorded", run.createdAt), ("Engine", run.engineVersion),
        ("Enzyme catalogue", release.source), ("Catalogue snapshot SHA-256", release.snapshotSha256[:12]),
        ("Biopython", release.biopythonVersion),
    )))
    notes = [warning.replace(" (for example, PCR product or DNA from a dam- host)", "") for warning in run.warnings]
    if run.status == "completed" and template.topology == "circular":
        if not run.cuts:
            notes.append("Zero cuts. Intact circular DNA is omitted from the linear size scale, as supercoiled and relaxed species can migrate differently.")
        elif len(run.cuts) == 1:
            notes.append("A single paired cut linearizes the circular substrate.")
    _notes(blocks, "Digestion warnings and model notes", notes)
    if run.fragments:
        circleLength = len(template) if template.topology == "circular" else 0
        fragments = sorted(enumerate(run.fragments, start=1), key=lambda item: -item[1].forwardLength)
        rows = tuple((
            f"#{index}", f"{fragment.forwardLength:,}",
            _intervals(((span.start, span.end) for span in fragment.sourceSpans), circleLength=circleLength),
            _topology(fragment.revision),
            _end(fragment.leftEnd) if fragment.topology != "circular" else _MISSING,
            _end(fragment.rightEnd) if fragment.topology != "circular" else _MISSING,
            _featureNames(fragment.revision, {mapping.featureId for mapping in fragment.featureMappings if mapping.partial}),
        ) for index, fragment in fragments)
        blocks.append(ReportTable(
            "Predicted restriction fragments",
            ("Fragment", "Size (bp)", "Source coordinates", "Topology", "Left end", "Right end", "Inherited features"),
            rows, (0.72, 0.74, 1.42, 0.85, 1.0, 1.0, 1.65),
        ))
        marker = _marker(marker)
        blocks.append(ReportFigure(
            "Predicted agarose gel", digestGelSvg(run, marker, settings),
            f"{_gelCaption(marker, settings)} Fragment size counts the forward strand. Coordinates cover the aligned duplex, including overhangs.",
            maxHeight=435,
        ))
    subtitle = " · ".join((_length(template), _topology(template), _countLabel(len(run.cuts), "cut"),
                           _countLabel(len(run.fragments), "predicted fragment")))
    return ExperimentReport("Restriction digestion", template.name, subtitle, tuple(blocks))


def _estimateText(estimate: PrimerMeltingEstimate) -> str:
    if estimate.isRange:
        value = f"{estimate.minTmC:.1f}–{estimate.maxTmC:.1f} °C"
    elif estimate.tmC is not None:
        value = f"{estimate.tmC:.1f} °C"
    else:
        return f"Unavailable · {estimate.reason}"
    return f"{value} ({estimate.model})"


def _primerRows(
    primer: PrimerRevision, role: str, annealing: PrimerMeltingEstimate, full: PrimerMeltingEstimate,
    *, usesTemplateComplement: bool = False,
) -> ReportTable:
    annealingLabel = (
        "Annealing Tm · template complement" if usesTemplateComplement else "Annealing Tm · ideal complement"
    )
    return ReportTable(f"{role} primer", ("Field", "Recorded value"), (
        ("Name", primer.name),
        ("Complete oligo (5′→3′)", _groupBases(primer.sequence)),
        (f"Declared 5′ tail ({primer.tailLength:,} nt)", _groupBases(primer.tailSequence) or _MISSING),
        (f"Declared binding segment ({len(primer.annealingSequence):,} nt)", _groupBases(primer.annealingSequence)),
        ("Total length", f"{len(primer.sequence):,} nt"),
        ("5′ phosphate", "Declared" if any(map(isSupportedPrimerModification, primer.modifications)) else "Unspecified"),
        ("Modifications", ", ".join(primer.modifications) or "None declared"),
        ("Oligo GC (resolved composition)", _gc(primer.sequence)),
        (annealingLabel, _estimateText(annealing)),
        ("Full-length Tm · ideal complement", _estimateText(full)),
    ), (1.2, 2.5), (1,))


def _bindingEvidence(binding: PrimerBinding, template: SequenceRevision) -> tuple[str, str]:
    annealing = binding.annealingSequence
    footprint = extractSegmentsSequence(template, binding.sourceSegments, strand=binding.strand).upper()
    positions = bindingMismatchPositions(annealing, footprint)
    distances = tuple(len(annealing) - position + 1 for position in positions)
    mismatch = f"{binding.mismatches:,}"
    if positions:
        mismatch += (
            "\nOligo 5′ " + ", ".join(str(position + len(binding.tailSequence)) for position in positions)
            + "\nOligo 3′ " + ", ".join(map(str, distances))
        )
    duplex = complementBases(footprint, "DNA")
    lines = []
    for start in range(0, len(annealing), 20):
        direction5, direction3 = ("5′", "3′") if start == 0 else ("  ", "  ")
        lines.extend((
            f"Primer   {direction5} {_groupBases(annealing[start:start + 20])}",
            f"Template {direction3} {_groupBases(duplex[start:start + 20])}",
        ))
    if binding.tailSequence:
        lines.append(f"5′ tail {_groupBases(binding.tailSequence)}")
    return mismatch, "\n".join(lines)


def _structureTable(structures: tuple[PrimerStructureResult, ...]) -> ReportTable:
    rows = []
    for outcome in structures:
        if outcome.predicted is None:
            parts = ["Unassessed", outcome.reason]
        elif outcome.predicted:
            parts = ["Predicted"]
            if outcome.tmC is not None:
                parts.append(f"Tm {outcome.tmC:.1f} °C")
            if outcome.dg37 is not None:
                parts.append(f"ΔG°37 {outcome.dg37:.2f} kcal/mol")
            if outcome.threePrimeExtendable:
                extendable = "3′ extendable"
                if outcome.threePrimeTmC is not None and outcome.threePrimeDg37 is not None:
                    extendable += f" ({outcome.threePrimeTmC:.1f} °C, {outcome.threePrimeDg37:.2f} kcal/mol)"
                parts.append(extendable)
        else:
            parts = ["Below reporting threshold"]
        rows.append((outcome.name, " · ".join(filter(None, parts))))
    return ReportTable(
        "Primer secondary-structure predictions", ("In-silico check", "Modeled finding"), tuple(rows), (1.3, 3),
    )


def buildPcrReport(
    run: PcrRun, *, marker: GelMarker | None = None, settings: GelSettings = _DEFAULT_GEL_SETTINGS,
    structures: tuple[PrimerStructureResult, ...] | None = None, selectedOutputKey: str | None = None,
) -> ExperimentReport:
    """Snapshot a PCR search, captured inputs and in-silico assay checks."""
    template = run.template
    search = run.settings
    chemistry = search.chemistry
    mode = (
        f"Up to {search.maxMismatches} mismatches"
        if run.bindingModeLabel == "mismatch-tolerant" else "Exact match"
    )
    circleLength = len(template) if template.topology == "circular" else 0
    fields = (
        *_revisionFields(template), ("Predicted products", f"{len(run.products):,}"),
        ("Product ends", _END_MODES[search.endMode]), ("Binding mode", mode),
        ("Auto-split 5′ tail", "Enabled" if search.autoSplitTail else "Disabled"),
        ("Degenerate IUPAC search", "Enabled" if search.allowDegenerate else "Disabled"),
    )
    if chemistry is not None:
        presetLabel = _POLYMERASES.get(
            chemistry.polymerasePreset,
            chemistry.polymerasePreset.replace("_", " ").capitalize() or "Custom",
        )
        fields += (("Polymerase preset", presetLabel),)
    details = (
        ("Run recorded", run.createdAt), ("Status", run.status.capitalize()), ("Engine", run.engineVersion),
        ("3′ seed", f"{search.minSeedBp:,} bp"),
        ("Overlapping products", "Allowed" if search.allowOverlappingProducts else "Excluded"),
        ("Sticky-ended template", "Allowed" if search.allowStickyTemplate else "Excluded"),
        ("Primer annotations", "Included" if search.annotatePrimers else "Excluded"),
        ("Product size filter", f"{search.minProductBp:,}–{search.maxProductBp:,} bp"),
        ("Search limits", f"{search.maxTemplateBp:,} template bp · {search.maxBindings:,} bindings · "
         f"{search.maxPairings:,} pairings · {search.maxProducts:,} products"),
    )
    if run.target is not None:
        details += (("Recorded target", _intervals(run.target.segments, circleLength=circleLength)),)
    if chemistry is not None:
        details += (
            ("Thermal model inputs", f"{chemistry.monovalentMm:g} mM monovalent ions · {chemistry.magnesiumMm:g} mM Mg²⁺"
             f" · {chemistry.dntpMm:g} mM dNTP · {chemistry.primerNm:g} nM oligo"),
            ("Salt correction", chemistry.saltModel.replace("_", " ")),
        )
    blocks: list[ReportBlock] = [ReportCard("Template and assay conditions", fields)]
    selected = next(
        (product for product in run.products if product.outputKey == selectedOutputKey),
        run.products[0] if run.products else None,
    )
    if run.status == "completed":
        blocks.append(ReportFigure("Template map", pcrTemplateSvg(run, product=selected), maxHeight=330))
    if selected is not None:
        caption = (
            f"{selected.sizeBp:,} bp · Template bases "
            f"{_intervals(selected.sourceSegments, circleLength=circleLength)} · "
            f"{_orientation(selected.orientation)} on stored template."
        )
        blocks.append(ReportFigure("Amplicon detail", ampliconSvg(run, selected), caption, maxHeight=325))

    blocks.append(ReportCard("Recorded search and thermal settings", details))
    specs = effectiveRunPrimerSpecs(run)
    ((fwdEntry, fwdComp), (revEntry, revComp)) = specs
    entries = (fwdEntry, revEntry)
    annealing = tuple(
        estimatePrimerMelting(entry, chemistry, templateComplement=comp)
        for entry, comp in specs
    )
    full = tuple(estimateFullPrimerMelting(entry, chemistry) for entry in entries)
    blocks.extend(
        _primerRows(
            primer, entry.role, estimate, fullEstimate,
            usesTemplateComplement=comp is not None,
        )
        for primer, (entry, comp), estimate, fullEstimate in zip(
            (run.forwardPrimer, run.reversePrimer), specs, annealing, full, strict=True,
        )
    )

    if structures is None:
        structures = assessPrimerStructures(*entries, chemistry)
    if structures:
        blocks.append(_structureTable(structures))
    notes = list(run.warnings)
    notes.extend(warning for product in run.products for warning in product.warnings)
    if any(entry.hasDegenerateBases for entry in entries):
        notes.append("One or both recorded oligos contain degenerate IUPAC bases.")
    forwardTm, reverseTm = (estimate.tmC if not estimate.isRange else None for estimate in annealing)
    if forwardTm is not None and reverseTm is not None:
        delta = abs(forwardTm - reverseTm)
        comparison = " (above 5 °C)" if delta > 5 else ""
        basis = (
            "Estimate accounts for template mismatches."
            if (fwdComp or revComp) else "Estimate uses ideal complements."
        )
        notes.append(f"Annealing-segment ΔTm {delta:.1f} °C{comparison}. {basis}")
    else:
        notes.append("A single annealing-segment ΔTm estimate is unavailable.")
    if len(run.products) > 1:
        notes.append(f"The recorded search predicts a mixture of {len(run.products):,} products.")
    if run.status == "completed" and not run.products:
        notes.append("The recorded search predicts zero amplicons.")
    if structures:
        notes.append(f"Secondary structures are modeled from the recorded full-length oligos ({structureEngineVersion()}).")
    bindingRows = []
    bindingLabels = {}
    for index, binding in enumerate(run.bindings, start=1):
        role = (
            "Forward / reverse" if run.forwardPrimer.revisionId == run.reversePrimer.revisionId
            else "Forward" if binding.primerRevisionId == run.forwardPrimer.revisionId else "Reverse"
        )
        label = f"B{index}"
        bindingLabels[binding] = label
        mismatch, alignment = _bindingEvidence(binding, template)
        bindingRows.append((
            f"{label} · {role}", _intervals(binding.sourceSegments, circleLength=circleLength),
            _orientation(binding.strand), mismatch, alignment,
        ))
    for primer, entry in zip((run.forwardPrimer, run.reversePrimer), entries, strict=True):
        siteCount = sum(binding.primerRevisionId == primer.revisionId for binding in run.bindings)
        if siteCount != 1:
            notes.append(f"{entry.role} primer has {siteCount:,} recorded binding sites.")
    _notes(blocks, "PCR warnings and assay notes", notes)
    if bindingRows:
        blocks.append(ReportTable(
            "Primer binding evidence", ("Binding", "Template bases", "Strand", "Mismatches", "Duplex and modeled 5′ tail"),
            tuple(bindingRows), (1.12, 1.28, 0.75, 0.95, 3.5), (4,),
        ))
    if run.products:
        productRows = []
        for index, product in enumerate(run.products, start=1):
            geometry = product.revision.duplexGeometry
            leftEnd = _end(geometry.leftEnd if geometry else None)
            rightEnd = _end(geometry.rightEnd if geometry else None)
            labels = f"{bindingLabels.get(product.forwardBinding, _MISSING)} / {bindingLabels.get(product.reverseBinding, _MISSING)}"
            features = _featureNames(product.revision, {mapping.featureId for mapping in product.featureMappings if mapping.partial})
            productRows.append((
                f"#{index}{' · detail' if product is selected else ''}", f"{product.sizeBp:,}",
                _intervals(product.sourceSegments, circleLength=circleLength), labels,
                f"L  {leftEnd}\nR  {rightEnd}", features,
            ))
        blocks.append(ReportTable(
            "Predicted amplicons", ("Product", "Size (bp)", "Template bases", "F / R binding", "Terminal chemistry", "Features"),
            tuple(productRows), (1.02, 0.65, 1.45, 0.95, 1.7, 1.45),
        ))
    if run.status == "completed":
        marker = _marker(marker)
        blocks.append(ReportFigure(
            "Predicted PCR gel", pcrGelSvg(run, marker, settings), _gelCaption(marker, settings), maxHeight=435,
        ))
    subtitle = f"{_length(template)} template · {_topology(template)} · {_countLabel(len(run.products), 'predicted product')}"
    return ExperimentReport("PCR amplification", template.name, subtitle, tuple(blocks))


def _junctionNotes(junction: JunctionEvaluation) -> str:
    if junction.hasNick:
        reason = "Single-strand unphosphorylated 5′-OH nick at a joining terminus; repaired in vivo after transformation."
    elif any(
        end is not None and end.fivePrimeChemistry == "hydroxyl"
        for end in (junction.leftEnd, junction.rightEnd)
    ):
        reason = "Unphosphorylated 5′-OH at both joining termini. Covalent closure is unsupported."
    else:
        reason = junction.reason
    if junction.alternateOrientationCompatible:
        reason += " Another orientation is locally compatible."
    return reason


def _junctionTable(
    junctions: tuple[JunctionEvaluation, ...], names: dict[str, str], revision: SequenceRevision | None,
) -> ReportTable:
    rows = []
    for junction in junctions:
        label = f"J{junction.index}" + (" · circular closure" if junction.closesCircle else "")
        left = names.get(junction.leftOccurrenceId, junction.leftOccurrenceId)
        right = names.get(junction.rightOccurrenceId, junction.rightOccurrenceId)
        boundary = (
            _boundary(junction.junctionBoundary, revision)
            if revision is not None and junction.junctionBoundary is not None else _MISSING
        )
        flanks = (
            f"{_groupBases(junction.flankLeft)} | {_groupBases(junction.flankRight)}"
            if junction.flankLeft or junction.flankRight else _MISSING
        )
        ends = f"L  {_end(junction.leftEnd)}\nR  {_end(junction.rightEnd)}"
        kind = {"cohesive": "Cohesive", "blunt": "Blunt", "none": _MISSING}[junction.kind]
        rows.append((
            label, f"{left} → {right}", boundary, kind, ends, flanks, _junctionNotes(junction),
        ))
    return ReportTable(
        "Junction compatibility and warnings",
        ("Junction", "Connection", "Boundary", "Join", "Joining termini", "Flanks (5′→3′)", "Assessment"),
        tuple(rows), (0.8, 1.45, 0.85, 0.85, 1.3, 1.25, 2), (5,),
    )


def _assemblyNote(note: str) -> str:
    if note.startswith("Backbone ends are self-compatible"):
        return "Backbone ends are self-compatible. Backbone self-ligation is possible."
    if note.startswith("One or more ends lack a 5′ phosphate"):
        return "One or more termini have an unphosphorylated 5′-OH."
    return note


def _upstreamTrace(
    spec: AssemblyInputSpec, byRevision: dict[str, HistoryNode], byReference: dict[OutputReference, HistoryNode],
) -> tuple[HistoryNode, ...]:
    node = byRevision.get(spec.inputRevision.revisionId)
    if node is None and spec.outputReference is not None:
        node = byReference.get(spec.outputReference)
    trail = []
    seen = set()
    while node is not None and node.revision.revisionId not in seen:
        trail.append(node)
        seen.add(node.revision.revisionId)
        if node.status != "recorded" or node.operation not in ("digest", "annotation", "name", "end_modification"):
            break
        parent = next((item for item in node.inputs if item.role in ("template", "parent")), None)
        node = byRevision.get(parent.sourceRevisionId) if parent is not None else None
    return tuple(trail)


def _upstreamLabel(spec: AssemblyInputSpec, trail: tuple[HistoryNode, ...]) -> str:
    lines = []
    for node in trail:
        if node.status != "recorded":
            if node.status != "source":
                lines.append(f"{node.status.capitalize()} evidence · {node.detail}")
            break
        if node.operation in ("digest", "pcr", "assembly"):
            template = next((item for item in node.inputs if item.role == "template"), None)
            parts = [_OPERATIONS[node.operation]]
            if template is not None:
                parts.append(template.sourceName)
            if node.operation == "digest":
                parts.append(dict(node.settings).get("Enzymes") or node.operationSummary)
            if node.reference is not None:
                parts.append(node.reference.outputKey)
            lines.append(" · ".join(filter(None, parts)))
    if lines:
        return "\n".join(lines)
    if spec.outputReference is not None:
        reference = spec.outputReference
        return f"Recorded output {reference.outputKey}\nOperation {reference.operationId}"
    return f"Direct sequence · {_topology(spec.inputRevision)}"


def _historyPrimerRows(node: HistoryNode) -> tuple[tuple[str, ...], ...]:
    rows = []
    for item in node.inputs:
        if item.primerSequence is None:
            continue
        tail = item.primerSequence[:item.primerTailLength]
        annealing = item.primerSequence[item.primerTailLength:]
        rows.append((
            formatAssemblyRoleLabel(item.role, 0), item.sourceName,
            _groupBases(tail) or _MISSING, _groupBases(annealing),
            formatFivePrimeStatus(item.primerFivePrimePhosphate),
        ))
    return tuple(rows)


def buildAssemblyReport(
    run: AssemblyRun, *, saved: bool = False, notes: Iterable[str] = (),
    marker: GelMarker | None = None, settings: GelSettings = _DEFAULT_GEL_SETTINGS, history: RecordedHistory | None = None,
    orientation: tuple[int, int] | None = None,
) -> ExperimentReport:
    """Snapshot the selected assembly outcome and available pinned source evidence."""
    revision = run.product
    linear = run.plan.targetTopology == "linear"
    topology = "Linear fragment" if linear else "Circular plasmid"
    partCount = len(run.plan.occurrences)
    if linear:
        parts = f"{partCount:,} linear fragments"
    elif partCount == 1:
        parts = "Backbone only"
    else:
        parts = f"Backbone + {partCount - 1:,} " + ("insert" if partCount == 2 else "inserts")
    status = "Saved construct" if saved else "Compatible" if revision is not None else run.status.capitalize()
    title = revision.name if revision is not None else "Assembly evaluation"
    fields = (
        *((*_revisionFields(revision), *_terminalFields(revision)) if revision is not None else ()),
        ("Target topology", topology), ("Status", status), ("Input parts", parts),
        ("Engine", str(run.engineVersion)), ("Model", run.plan.modelVersion),
        ("Origin convention", run.plan.originConvention.replace("-", " ")),
    )
    if run.createdAt:
        fields += (("Run recorded", run.createdAt),)
    if orientation is not None:
        fields += (("Selected orientation", f"{orientation[0]} of {orientation[1]}"),)
    if run.originOffset is not None and not linear:
        fields += (("Reference rotation", f"{run.originOffset:,} bp"),)

    blocks: list[ReportBlock] = [ReportCard("Assembled construct", fields)]
    if revision is not None:
        blocks.extend((
            ReportFigure("Assembled product map", assemblyMapSvg(run), maxHeight=430),
            ReportFigure(
                "Part contribution and junction schematic", assemblySchematicSvg(run),
                "Part spans follow the recorded product reference. Reverse parts are shown in their assembly orientation.",
                maxHeight=360,
            ),
        ))
    names = {}
    rows = []
    primerRows = []
    byRevision = {node.revision.revisionId: node for node in history.nodes} if history is not None else {}
    byReference = {node.reference: node for node in byRevision.values() if node.reference is not None}
    for index, spec in enumerate(run.plan.occurrences):
        role = formatAssemblyRoleLabel(spec.role, index, isLinear=linear, insertCount=max(2, partCount - 1))
        names[spec.occurrenceId] = f"{role} · {spec.inputRevision.name}"
        left, right = orientedAssemblyEnds(spec.inputRevision, spec.orientation)
        spans = tuple(
            item.productSpan for item in run.segmentMappings if item.occurrenceId == spec.occurrenceId
        )
        circleLength = len(revision) if revision is not None and not linear else 0
        if circleLength and len(spans) > 1 and spans[0][0] == 0 and spans[-1][1] == circleLength:
            spans = (spans[-1], *spans[:-1])
        trail = _upstreamTrace(spec, byRevision, byReference)
        rows.append((
            role, spec.inputRevision.name, f"{len(spec.inputRevision):,}",
            "Forward →" if spec.orientation == "forward" else "Flipped ←",
            _upstreamLabel(spec, trail), _end(left), _end(right),
            _intervals(spans, circleLength=circleLength),
        ))
        for node in trail:
            if node.status == "recorded" and node.operation == "pcr":
                primerRows.extend((role, *row) for row in _historyPrimerRows(node))

    blocks.append(ReportTable(
        "Input parts and upstream provenance",
        ("Role", "Source name", "Length (bp)", "Orientation", "Preparation", "Left end", "Right end", "Product span"),
        tuple(rows), (0.85, 1.25, 0.7, 1.15, 1.55, 0.95, 0.95, 1.15),
    ))
    if primerRows:
        blocks.append(ReportTable(
            "Upstream PCR primers (5′→3′)",
            ("Part", "Primer role", "Name", "Modeled 5′ tail", "Binding segment", "5′ chemistry"),
            tuple(primerRows), (0.8, 0.9, 1, 1.7, 1.7, 0.9), (3, 4),
        ))
    if run.junctions:
        blocks.append(_junctionTable(run.junctions, names, revision))
    warnings = [_assemblyNote(note) for note in (*run.warnings, *notes)]
    if revision is not None:
        partialIds = {mapping.featureId for mapping in run.featureMappings if mapping.partial}
        warnings.extend(
            f"Partial inherited {feature.type} · {feature.displayLabel}"
            for feature in revision.features
            if feature.type == "CDS" and (feature.featureId in partialIds or feature.hasQualifier(PARTIAL_QUALIFIER))
        )
    _notes(blocks, "Assembly warnings and model notes", warnings)
    if revision is not None:
        marker = _marker(marker)
        caption = _gelCaption(marker, settings)
        if not linear:
            caption += " The assembled construct is shown as a linearized size reference. Migration of supercoiled circles can differ."
        blocks.append(ReportFigure("Verification gel simulation", assemblyGelSvg(run, marker, settings), caption, maxHeight=435))
    subtitle = f"{_length(revision)} · {topology} · {status}" if revision is not None else f"{topology} · {status}"
    return ExperimentReport("Construct assembly", title, subtitle, tuple(blocks))


def _gibsonParentRows(parentRevisions: tuple[SequenceRevision, ...]) -> tuple[tuple[str, str, str], ...]:
    return tuple((
        formatAssemblyRoleLabel("backbone" if index == 0 else "insert", index, insertCount=len(parentRevisions) - 1),
        parent.name, parent.revisionId,
    ) for index, parent in enumerate(parentRevisions))


def buildGibsonReport(
    revision: SequenceRevision, *, parentRevisions: tuple[SequenceRevision, ...] = (),
) -> ExperimentReport:
    """Report the annotations and user-declared parents of an assembled DNA revision."""
    if revision.moleculeType != "DNA":
        raise ValueError("A Gibson / HiFi construct reference requires a DNA revision.")
    junctionTags = {
        feature.featureId: f"M{index}"
        for index, feature in enumerate(recordedGibsonJunctions(revision), 1)
    }
    blocks: list[ReportBlock] = [
        ReportCard("Construct reference", (
            *_revisionFields(revision), ("Revision ID", revision.revisionId),
            ("Recorded junction annotations", f"{len(junctionTags):,}"),
        )),
        ReportFigure(
            "Construct map and recorded junctions", gibsonSchematicSvg(revision), maxHeight=420,
        ),
    ]
    if parentRevisions:
        blocks.append(ReportTable(
            "Self-reported Gibson / HiFi parents", ("Declared role", "Parent name", "Parent revision ID"),
            _gibsonParentRows(parentRevisions), (1, 2.15, 2.85),
        ))
    else:
        blocks.append(ReportText("Self-reported Gibson / HiFi parents", "No parent revisions were declared."))

    if revision.features:
        blocks.append(ReportTable(
            "Construct annotations", ("Map marker", "Annotation", "Feature type", "Recorded location"),
            tuple((
                junctionTags.get(feature.featureId, _MISSING), feature.displayLabel, feature.type,
                referenceFeatureLocation(feature, revision=revision),
            ) for feature in revision.features), (1, 2.25, 1.35, 2.8),
        ))
    else:
        blocks.append(ReportText("Construct annotations", "This revision has no annotations."))
    subtitle = f"{_length(revision)} · {_topology(revision)} · Construct reference"
    return ExperimentReport("Gibson / HiFi assembly", revision.name, subtitle, tuple(blocks))


def buildGibsonDesignReport(
    result: GibsonDesignResult,
    stoichiometry: GibsonReactionMix | None = None,
    *,
    marker: GelMarker | None = None,
    gelSettings: GelSettings | None = None,
) -> ExperimentReport:
    """Build a complete US Letter bench protocol for a designed multi-mode Gibson / HiFi assembly."""
    if not result.isReady or result.product is None:
        raise ValueError("A Gibson bench report requires a completed assembly construct.")
    product = result.product
    kitLabel = "HiFi DNA Assembly (2X)" if result.settings.kit == "nebuilder_hifi" else "Gibson Assembly Master Mix (2X)"
    polyLabel = _POLYMERASES.get(result.settings.chemistry.polymerasePreset, result.settings.chemistry.polymerasePreset)
    incMins = stoichiometry.incubationMinutes if stoichiometry is not None else (60 if len(result.preparedParts) >= 4 else 15)
    summaryFields: tuple[tuple[str, str], ...] = (
        *_revisionFields(product),
        ("Assembly kit", kitLabel),
        ("Parts & junctions", f"{len(result.preparedParts)} parts · {len(result.junctions)} junctions"),
        ("PCR polymerase", polyLabel),
        ("Isothermal incubation", f"50 °C for {incMins} min"),
        ("Warnings", f"{len(result.warnings) + (len(stoichiometry.warnings) if stoichiometry else 0):,}"),
    )
    blocks: list[ReportBlock] = [
        ReportCard("Gibson / HiFi assembly summary", summaryFields),
        ReportFigure(
            "Assembled construct map and part contributions",
            gibsonDesignMapSvg(result),
            caption="Annotated final sequence showing each contributing fragment (P1–PN) and collapsed homology junctions.",
            maxHeight=340,
        ),
    ]

    modeLabels = {
        "digest": "Restriction digest",
        "pcr": "PCR amplification",
        "dsdna_fragment": "Linear dsDNA / Block",
        "ssdna_bridge": "ssDNA bridge oligo",
    }
    prepRows = []
    for index, part in enumerate(result.preparedParts, 1):
        role = formatAssemblyRoleLabel(
            part.role, index - 1, isLinear=result.settings.targetTopology == "linear",
            insertCount=max(0, len(result.preparedParts) - 1),
        )
        recipe = part.sourceSpanSummary or _MISSING
        if part.mode == "pcr" and part.recommendedTaC is not None and part.extensionSeconds is not None:
            dpni = " · DpnI treat" if part.needsDpnI else ""
            recipe = f"{recipe} · Ta {part.recommendedTaC:.1f} °C · ext {part.extensionSeconds} s{dpni}"
        unit = "nt" if part.mode == "ssdna_bridge" else "bp"
        prepRows.append((
            f"P{index} ({role})",
            part.label,
            modeLabels.get(part.mode, part.mode),
            f"{part.preparedLengthBp:,} {unit}",
            recipe,
        ))
    blocks.append(ReportTable(
        "Fragment preparation protocol",
        ("Part", "Source", "Preparation mode", "Prepared size", "Reaction setup"),
        tuple(prepRows),
        (1.2, 1.5, 1.35, 0.95, 2.5),
    ))

    junctionRows = []
    frameLabels = {
        "none": "—",
        "in_frame": "In-frame",
        "frameshift": "Frameshift",
        "internal_stop": "Internal stop (*)",
    }
    for j in result.junctions:
        tmText = f"{j.standardTmC:.1f} °C" if j.standardTmC is not None else _MISSING
        dgText = f"{j.dg50Kcal:.1f} kcal/mol" if j.dg50Kcal is not None else _MISSING
        frameText = frameLabels.get(j.frameStatus, j.frameStatus)
        if j.frameTranslation:
            frameText = f"{frameText} · {j.frameTranslation}"
        junctionRows.append((
            f"J{j.index}",
            f"{j.leftPartLabel} → {j.rightPartLabel}",
            f"{j.overlapLengthBp} bp" + (f" (+{len(j.spacerBases)} spacer)" if j.spacerBases else ""),
            f"{tmText} · {dgText}",
            frameText,
            j.overlapSequence or _MISSING,
        ))
    blocks.append(ReportTable(
        "Homology junctions, 50 °C thermodynamics, and reading frame",
        ("Seam", "Parts joined", "Overlap", "50 °C Tm / ΔG°50", "Frame seam", "Overlap sequence (5′→3′)"),
        tuple(junctionRows),
        (0.55, 1.45, 0.95, 1.25, 1.25, 2.05),
        monoColumns=(5,),
    ))

    allOligos = (*result.oligos, *result.sangerPrimers)
    if allOligos:
        oligoRows = []
        for item in allOligos:
            displaySeq = (
                f"{item.tailSequence.lower()}{item.annealingSequence.upper()}"
                if item.tailSequence and item.role in ("forward_primer", "reverse_primer")
                else item.sequence
            )
            tmCell = f"{item.coreTmC:.1f} °C" if item.coreTmC is not None else _MISSING
            taCell = f"{item.recommendedTaC:.1f} °C" if item.recommendedTaC is not None else _MISSING
            oligoRows.append((
                item.name,
                item.partLabel,
                f"{item.lengthNt} nt",
                f"{tmCell} / {taCell}",
                item.purification,
                displaySeq,
            ))
        blocks.append(ReportTable(
            "Oligos, synthesis fragments, and Sanger verification primers",
            ("Name", "Target", "Length", "Core Tm / Ta", "Purification", "Sequence (5′→3′, lowercase = 5′ tail)"),
            tuple(oligoRows),
            (1.3, 1.15, 0.65, 1.0, 1.0, 2.4),
            monoColumns=(5,),
        ))

    if stoichiometry is not None:
        mixRows = []
        for row in stoichiometry.rows:
            mixRows.append((
                row.label,
                f"{row.lengthNt:,} {'nt' if row.mode == 'ssdna_bridge' else 'bp'}",
                f"{row.molarRatio:g}:1",
                f"{row.targetPmol:.3f} pmol",
                f"{row.targetMassNg:.1f} ng",
                f"{row.stockNgPerUl:.1f} ng/µL",
                f"{row.volumeUl:.2f} µL",
            ))
        mixRows.append((
            kitLabel,
            "2X Mix",
            "—",
            "—",
            "—",
            "2X stock",
            f"{stoichiometry.masterMixVolumeUl:.2f} µL",
        ))
        isOverflow = stoichiometry.hasVolumeOverflow or stoichiometry.waterVolumeUl < 0
        waterVolText = "0.00 µL (overflow)" if isOverflow else f"{stoichiometry.waterVolumeUl:.2f} µL"
        actualTotalUl = stoichiometry.masterMixVolumeUl + stoichiometry.totalDnaVolumeUl + max(0.0, stoichiometry.waterVolumeUl)
        totalVolText = (
            f"{actualTotalUl:.2f} µL (exceeds {stoichiometry.reactionVolumeUl:.1f} µL)"
            if isOverflow
            else f"{stoichiometry.reactionVolumeUl:.2f} µL"
        )
        mixRows.append((
            "Nuclease-free H₂O",
            "Top-up",
            "—",
            "—",
            "—",
            "—",
            waterVolText,
        ))
        mixRows.append((
            "Total reaction",
            "—",
            "—",
            f"{stoichiometry.totalDnaPmol:.3f} pmol",
            f"50 °C · {stoichiometry.incubationMinutes} min",
            "Transform 2 µL",
            totalVolText,
        ))
        blocks.append(ReportTable(
            f"Wet-lab reaction mix ({stoichiometry.reactionVolumeUl:.0f} µL assembly setup)",
            ("Component", "Size", "Ratio", "Moles", "Mass", "Stock conc.", "Volume"),
            tuple(mixRows),
            (1.9, 0.95, 0.65, 0.95, 0.85, 1.0, 0.85),
        ))

    activeMarker = _marker(marker)
    blocks.append(ReportFigure(
        "Simulated verification agarose gel",
        gibsonDesignGelSvg(result, activeMarker, gelSettings or GelSettings()),
        caption="Expected band sizes for prepared dsDNA fragments alongside the linearized assembled construct.",
        maxHeight=260,
    ))

    oligoWarnings = [f"{item.name}: {w}" for item in (*result.oligos, *result.sangerPrimers) for w in item.warnings]
    combinedWarnings = tuple(dict.fromkeys((
        *result.warnings,
        *oligoWarnings,
        *(stoichiometry.warnings if stoichiometry is not None else ()),
    )))
    if combinedWarnings:
        blocks.append(ReportText(
            "Experimental QC & bench warnings",
            "\n".join(f"• {warning}" for warning in combinedWarnings),
        ))

    subtitle = f"{_length(product)} · {_topology(product)} · {len(result.preparedParts)} parts · {kitLabel}"
    return ExperimentReport("Gibson / HiFi assembly", product.name, subtitle, tuple(blocks))


def buildGoldenGateDesignReport(
    result: GoldenGateDesignResult,
    stoichiometry: GoldenGateReactionMix | None = None,
    *,
    marker: GelMarker | None = None,
    gelSettings: GelSettings | None = None,
) -> ExperimentReport:
    """Build a complete US Letter bench protocol for a designed Golden Gate / Type IIS assembly."""
    if result.productRevision is None:
        raise ValueError("A Golden Gate bench report requires an assembled construct.")
    product = result.productRevision
    mix = stoichiometry if stoichiometry is not None else result.stoichiometry
    fidelity = result.fidelityReport
    if fidelity.overallFidelity is not None:
        fidelityText = f"{fidelity.overallFidelity * 100.0:.1f}%"
        if fidelity.isProxy and fidelity.proxyDisclosure:
            fidelityText = f"{fidelityText} ({fidelity.proxyDisclosure})"
    else:
        fidelityText = fidelity.statusMessage

    protocolLabel = "One-pot cycling" if result.settings.protocolMode == "one_pot" else "Two-step digest + heat-kill"
    summaryFields = (
        ("Construct", product.name),
        ("Length / Topology", f"{_length(product)} · {_topology(product)}"),
        ("Type IIS Enzyme", f"{result.enzyme.displayName} ({result.enzyme.recognitionMotif}, {result.enzyme.overhangLength}-bp 5')"),
        ("Protocol Mode", protocolLabel),
        ("Grammar Preset", result.settings.grammarPreset),
        ("5' Protective Cap", f"{result.settings.flankCapBp} bp"),
        (fidelity.metricLabel, fidelityText),
        ("Assembly Status", f"Computational checks passed ({protocolLabel.lower()}; experimental verification not recorded)" if result.ready else "Blocked (see errors)"),
    )
    blocks: list[ReportBlock] = [
        ReportCard("Golden Gate / Type IIS assembly summary", summaryFields),
        ReportFigure(
            "Assembled Golden Gate construct map",
            goldenGateDesignMapSvg(result),
            maxHeight=340,
        ),
    ]

    if result.blockingErrors:
        blocks.append(ReportText(
            "Blocking equilibrium / design hazards",
            "\n".join(f"• {err}" for err in result.blockingErrors),
        ))

    if result.preparedParts:
        partRows = []
        for idx, part in enumerate(result.preparedParts):
            wasteText = (
                ", ".join(f"{bp:,} bp" for bp in part.wasteStufferLengthsBp)
                if part.wasteStufferLengthsBp
                else "—"
            )
            partRows.append((
                f"{idx + 1}. {part.label}",
                "Backbone" if part.role == "backbone" else "Insert",
                part.mode,
                f"{part.leftOverhang or '—'} / {part.rightOverhang or '—'}",
                f"{part.payloadLengthBp:,} bp",
                wasteText,
            ))
        blocks.append(ReportTable(
            "Prepared parts & excised stuffer/cap fragments",
            ("Slot / Part", "Role", "Mode", "5' Overhangs (L / R)", "Retained", "Excised stuffer/stubs"),
            tuple(partRows),
            (1.6, 0.85, 1.35, 1.1, 0.85, 1.25),
        ))

    if result.junctions:
        jRows = []
        for j in result.junctions:
            jRows.append((
                f"J{j.junctionIndex}: {j.leftPartLabel} → {j.rightPartLabel}",
                j.overhang5to3,
                j.fidelityStatusLabel,
                j.frameDisplayLabel,
                j.nickStatus.replace("_", " "),
            ))
        blocks.append(ReportTable(
            "Junction overhangs, Pryor 2020 fidelity & reading frames",
            ("Junction", "5' Overhang", "Pryor F(o)", "Reading frame", "Ligation nick state"),
            tuple(jRows),
            (2.0, 0.85, 1.0, 1.15, 1.2),
        ))

    allOrders = (*result.orderItems, *result.sangerPrimers)
    if allOrders:
        orderRows = []
        for item in allOrders:
            tmText = f"{item.coreTmC:.1f} / {item.recommendedTaC:.1f} °C" if (item.coreTmC and item.recommendedTaC) else (
                f"{item.coreTmC:.1f} °C" if item.coreTmC else "—"
            )
            seqDisplay = f"/5Phos/{item.sequence}" if item.fivePrimePhosphorylated else item.sequence
            orderRows.append((
                item.name,
                item.partLabel,
                f"{item.lengthNt} nt",
                tmText,
                "5'-Phos" if item.fivePrimePhosphorylated else item.purification,
                seqDisplay,
            ))
        blocks.append(ReportTable(
            "Primers, oligo duplexes, gene blocks & Sanger primers",
            ("Name", "Part", "Length", "Tm / Ta", "Mod / Purif", "Sequence (5'→3')"),
            tuple(orderRows),
            (1.2, 1.1, 0.65, 1.0, 0.95, 2.3),
            monoColumns=(5,),
        ))

    if mix is not None:
        mixRows = [
            (
                row.label,
                f"{row.lengthBp:,} bp",
                f"{row.molarRatio:g}:1",
                f"{row.targetPmol:.3f} pmol ({row.targetMassNg:.1f} ng)",
                row.stockDisplay,
                f"{row.volumeUl:.2f} µL",
            )
            for row in mix.rows
        ]
        mixRows.append(("10X T4 DNA Ligase Buffer", "—", "—", "1X final", "10X", f"{mix.bufferVolumeUl:.2f} µL"))
        mixRows.append((f"{mix.enzymeName} / T4 Ligase", "—", "—", "Reaction mix", "Master", f"{mix.enzymeVolumeUl:.2f} µL"))
        if mix.activatorVolumeUl > 0:
            mixRows.append(("PaqCI Activator", "—", "—", "Equimolar to PaqCI", "20 µM", f"{mix.activatorVolumeUl:.2f} µL"))
        mixRows.append(("Nuclease-free H2O", "Top-up", "—", "—", "—", f"{max(0.0, mix.waterVolumeUl):.2f} µL"))
        blocks.append(ReportTable(
            f"Golden Gate reaction mix ({mix.reactionVolumeUl:.0f} µL total · vector {mix.vectorMassNg:.0f} ng / {mix.vectorFmol:.1f} fmol)",
            ("Component", "Size", "Ratio", "Target", "Stock", "Volume"),
            tuple(mixRows),
            (1.75, 0.85, 0.65, 1.35, 0.95, 0.8),
        ))
        schedRows = [
            (step.phase, str(step.cycles), f"{step.temperatureC:.0f} °C", step.durationText, step.notes)
            for step in mix.protocol.steps
        ]
        blocks.append(ReportTable(
            f"Thermocycling protocol: {mix.protocol.summary}",
            ("Step / Phase", "Cycles", "Temp", "Duration", "Notes"),
            tuple(schedRows),
            (1.4, 0.6, 0.65, 0.85, 2.5),
        ))

    activeMarker = _marker(marker)
    blocks.append(ReportFigure(
        "Simulated verification agarose gel",
        goldenGateDesignGelSvg(result, activeMarker, gelSettings or GelSettings()),
        caption="Expected assembled construct band and top diagnostic restriction digests.",
        maxHeight=260,
    ))

    combinedNotes = tuple(dict.fromkeys((*result.notes, *result.warnings)))
    if combinedNotes:
        blocks.append(ReportText(
            "Protocol notes & QC advisories",
            "\n".join(f"• {note}" for note in combinedNotes),
        ))

    subtitle = f"{_length(product)} · {_topology(product)} · {len(result.preparedParts)} parts · {result.enzyme.displayName}"
    return ExperimentReport("Golden Gate assembly", product.name, subtitle, tuple(blocks))


def _historyNodeBlocks(node: HistoryNode, index: int, focal: bool) -> tuple[ReportBlock, ...]:
    revision = node.revision
    operation = _OPERATIONS.get(node.operation, "Source" if node.status == "source" else "Sequence")
    fields = (
        *_revisionFields(revision), ("Evidence", f"{node.status.capitalize()} · {node.detail}"),
        ("Operation", operation),
    )
    if node.operationSummary:
        fields += (("Summary", node.operationSummary),)
    if node.reference is not None:
        fields += (("Operation output", node.reference.outputKey),)
    if node.createdAt:
        fields += (("Recorded", node.createdAt),)
    if node.engineVersion is not None:
        fields += (("Engine", node.engineVersion),)
    fields += node.settings
    if node.operation in ("digest", "pcr") or isLinearAssemblyNode(node):
        fields += _terminalFields(revision)

    roleTitle = " · Focal construct" if focal else ""
    blocks: list[ReportBlock] = [ReportCard(f"{index}. {operation}{roleTitle}", fields)]
    if node.canOpenSnapshot or focal:
        blocks.append(ReportFigure(
            "Construct snapshot", historySnapshotMapSvg(node), maxHeight=320,
        ))
    else:
        blocks.append(ReportText("Construct snapshot unavailable", node.detail))

    rows = []
    occurrenceNames = {}
    primerRows = _historyPrimerRows(node)
    for ordinal, item in enumerate(node.inputs):
        role = formatAssemblyRoleLabel(
            item.role, ordinal, isLinear=isLinearAssemblyNode(node), insertCount=max(2, len(node.inputs) - 1),
        )
        if item.occurrenceId is not None:
            occurrenceNames[item.occurrenceId] = f"{role} · {item.sourceName}"
        if item.primerSequence is not None:
            continue
        if not item.spans:
            rows.append((role, item.sourceName, _MISSING, _MISSING, _MISSING))
        for span in item.spans:
            rows.append((
                role, item.sourceName, _intervals((span.sourceSpan,)),
                _intervals((span.productSpan,)), _orientation(span.orientation),
            ))
    if rows:
        blocks.append(ReportTable(
            "Recorded source contributions",
            ("Role", "Source", "Source bases", "Product bases", "Orientation"),
            tuple(rows), (1, 2.6, 1, 1, 1.1),
        ))
    if primerRows:
        blocks.append(ReportTable(
            "Recorded primers (5′→3′)", ("Role", "Name", "Modeled 5′ tail", "Binding segment", "5′ chemistry"),
            primerRows, (1, 1.2, 2, 2, 1), (2, 3),
        ))
    if node.junctions:
        blocks.append(_junctionTable(node.junctions, occurrenceNames, revision))
    _notes(blocks, "Recorded warnings", (_assemblyNote(note) for note in node.notes))
    return tuple(blocks)


def _genealogyFigures(title: str, figures: tuple[str, ...]) -> tuple[ReportFigure, ...]:
    return tuple(
        ReportFigure(title if len(figures) == 1 else f"{title} · {index} of {len(figures)}", svg, maxHeight=490)
        for index, svg in enumerate(figures, start=1)
    )


def buildHistoryReport(
    revision: SequenceRevision, history: RecordedHistory | None = None, *,
    attribution: IllustrationAttribution | None = None, parents: tuple[DeclaredParent, ...] = (),
    parentRevisions: tuple[SequenceRevision, ...] = (),
    gibsonPedigree: GibsonPedigree | None = None,
    goldenGatePedigree: GoldenGatePedigree | None = None,
) -> ExperimentReport:
    """Snapshot ancestor-first recorded history, or attributed and reported relationships."""
    if history is not None and history.rootRevisionId != revision.revisionId:
        raise ValueError("The recorded history belongs to a different focal revision.")
    if gibsonPedigree is None:
        gibsonPedigree = history.gibsonPedigree if history is not None else ()
    if goldenGatePedigree is None:
        goldenGatePedigree = history.goldenGatePedigree if history is not None else ()
    if attribution is None:
        attribution = revision.illustrationAttribution
    nodes = history.nodes if history is not None else ()
    count = len(nodes)
    sources = sum(node.status == "source" for node in nodes)
    gibsonDesignIds = history.gibsonDesignRevisionIds if history is not None else frozenset()
    hasRecordedGibsonDesign = bool(
        gibsonPedigree and all(child.revisionId in gibsonDesignIds for child, _ in gibsonPedigree)
    )
    if any(node.status not in ("source", "recorded") for node in nodes):
        status = "Contains missing or external evidence"
    elif any(node.status == "recorded" for node in nodes):
        status = "Local snapshots verified" if all(node.isPersisted for node in nodes) else "Recorded session snapshots"
    elif parents:
        status = "Reported parents"
    elif gibsonPedigree:
        status = (
            "Recorded in-silico Gibson design"
            if hasRecordedGibsonDesign
            else "Self-reported Gibson / HiFi parentage"
        )
    elif goldenGatePedigree:
        status = (
            "Designed / In-silico Golden Gate assembly"
            if any(entry.evidenceTier == "Designed / In-silico" for entry in goldenGatePedigree)
            else "User-reported Golden Gate parentage"
        )
    elif attribution is not None:
        status = "GenBank source attribution"
    else:
        status = "Source sequence"
    oligos = {
        item.sourceRevisionId
        for node in nodes for item in node.inputs if item.primerSequence is not None
    }
    blocks: list[ReportBlock] = [ReportCard("Focal construct", (
        *_revisionFields(revision),
        ("Lineage", f"{_countLabel(count, 'revision')} · {_countLabel(sources, 'root sequence')} · "
         f"{_countLabel(len(oligos), 'primer source')}"),
        ("Provenance", status),
    ))]
    if history is not None and (count > 1 or any(node.inputs for node in nodes)):
        blocks.extend(_genealogyFigures("Recorded genealogy", genealogySvgs(history)))
    if parents:
        blocks.extend(_genealogyFigures(
            "Reported parents diagram", reportedParentSvgs(revision, parents, parentRevisions),
        ))
    if attribution is not None:
        blocks.extend((
            ReportFigure("Illustrated sources diagram", illustrationAttributionSvg(revision, attribution), maxHeight=390),
            ReportCard("GenBank source attribution", (
                ("Illustration", attribution.illustration), ("Record name", attribution.recordName),
                ("Backbone source", attribution.backboneSource), ("Insert source", attribution.insertSource),
                ("Insert label", attribution.insertLabel),
            )),
        ))
    if nodes:
        for index, node in enumerate(nodes, start=1):
            blocks.extend(_historyNodeBlocks(node, index, node.revision.revisionId == revision.revisionId))
    else:
        blocks.append(ReportFigure("Focal sequence snapshot", constructMapSvg(revision, compact=True), maxHeight=235))

    if parents:
        byRevision = {item.revisionId: item for item in parentRevisions}
        rows = []
        for parent in parents:
            source = byRevision.get(parent.revisionId)
            evidence = "Reported relationship" if source is not None else "Source snapshot unavailable"
            rows.append((
                source.name if source is not None else parent.revisionId,
                _intervals((parent.sourceSpan,)) if parent.sourceSpan is not None else _MISSING,
                _intervals((parent.productSpan,)) if parent.productSpan is not None else _MISSING,
                _orientation(parent.orientation), evidence,
            ))
        blocks.append(ReportTable(
            "Reported parents", ("Source revision", "Source interval", "Product interval", "Orientation", "Evidence"),
            tuple(rows), (2, 1, 1, 1, 1.6),
        ))
        addedIds = {node.revision.revisionId for node in nodes}
        for source in parentRevisions:
            if source.revisionId in addedIds:
                continue
            addedIds.add(source.revisionId)
            blocks.extend((
                ReportCard("Reported source sequence", _revisionFields(source)),
                ReportFigure("Reported source snapshot", constructMapSvg(source, compact=True), maxHeight=235),
            ))
    if gibsonPedigree:
        pedigreeRows = []
        for child, childParents in gibsonPedigree:
            childLabel = f"{child.name}\n{child.revisionId}"
            if not childParents:
                pedigreeRows.append((childLabel, _MISSING, "No parents declared"))
                continue
            pedigreeRows.extend(
                (childLabel, role, f"{name}\n{revisionId}")
                for role, name, revisionId in _gibsonParentRows(childParents)
            )
        gibsonTitle = (
            "Recorded in-silico Gibson design"
            if hasRecordedGibsonDesign
            else "Self-reported Gibson / HiFi parentage"
        )
        blocks.append(ReportTable(
            gibsonTitle,
            ("Assembled revision", "Declared role", "Declared parent revision"),
            tuple(pedigreeRows), (2.5, 1.15, 2.5),
        ))
    if goldenGatePedigree:
        ggRows = []
        for entry in goldenGatePedigree:
            childLabel = f"{entry.product.name}\n{entry.product.revisionId}"
            if not entry.parents:
                if entry.unrecordedDraftSlots:
                    noParentNote = f"Unrecorded draft source(s): {', '.join(entry.unrecordedDraftSlots)}"
                elif entry.discrepancies:
                    noParentNote = "Unrecorded draft source(s) — see lineage discrepancies"
                else:
                    noParentNote = "Synthetic / oligo duplexes only"
                ggRows.append((childLabel, entry.evidenceTier, entry.enzymeName or _MISSING, _MISSING, noParentNote))
                continue
            for p in entry.parents:
                roleText = "Backbone" if p.partRole == "backbone" else f"Insert (slot {p.slotOrdinal})"
                ggRows.append((
                    childLabel,
                    entry.evidenceTier,
                    entry.enzymeName or _MISSING,
                    roleText,
                    f"{p.revision.name}\n{p.revision.revisionId}",
                ))
        blocks.append(ReportTable(
            "Golden Gate parentage",
            ("Assembled revision", "Evidence tier", "Enzyme", "Slot role", "Parent revision"),
            tuple(ggRows), (2.0, 1.2, 0.85, 1.0, 2.0),
        ))
        ggNotes = [
            f"{entry.product.name}: {msg}"
            for entry in goldenGatePedigree
            for msg in entry.discrepancies
        ]
        if ggNotes:
            _notes(blocks, "Golden Gate lineage discrepancies", ggNotes)
    subtitle = f"{_length(revision)} · {_topology(revision)} · {status}"
    return ExperimentReport("Construct genealogy", revision.name, subtitle, tuple(blocks))
