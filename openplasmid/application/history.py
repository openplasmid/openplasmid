"""Trace recorded digestions, PCR runs, and circular and linear assemblies into a sequence ancestry view."""

from collections.abc import Callable
from dataclasses import replace

from openplasmid.domain.fragments import DNAFragment
from openplasmid.domain.golden_gate_record import (
    reconcileGoldenGateDesignLineage,
    unrecordedGoldenGateDraftSlots,
)
from openplasmid.domain.primers import PrimerRevision, isSupportedPrimerModification
from openplasmid.domain.sequence import MethylationState, SequenceRevision
from openplasmid.operations.assembly import AssemblyRun
from openplasmid.operations.history import (
    GoldenGatePedigreeEntry,
    GoldenGatePedigreeParent,
    HistoryCanceled,
    HistoryEvidenceChanged,
    HistoryInput,
    HistoryNode,
    HistoryOperation,
    HistoryRole,
    HistorySpan,
    HistoryStatus,
    HistoryTrace,
    RecordedHistory,
    RecordedRun,
    checkCancellation,
    formatFragmentEndText,
)
from openplasmid.operations.pcr import PcrProduct, PcrRun, PcrSourceRole
from openplasmid.operations.restriction import RestrictionDigest
from openplasmid.storage.project_assembly import EndModificationStep, verifyAssemblyRunEvidence
from openplasmid.storage.project_core import ProjectError
from openplasmid.storage.project_edits import AnnotationStep, validateAnnotationStep
from openplasmid.storage.projects import ProjectRepository
from openplasmid.storage.revision_codec import matchesRecordedProduct, sameRevisionSnapshot


__all__ = [
    "HistoryCanceled",
    "HistoryEvidenceChanged",
    "HistoryInput",
    "HistoryNode",
    "HistoryOperation",
    "HistoryRole",
    "HistorySpan",
    "HistoryStatus",
    "HistoryTrace",
    "RecordedHistory",
    "RecordedRun",
    "resolveHistory",
]


def _digestInput(run: RestrictionDigest, product: DNAFragment) -> tuple[HistoryInput, ...]:
    if product.sourceRevisionId != run.template.revisionId:
        raise ValueError("The fragment source differs from its run's template revision.")
    spans = []
    offset = 0
    for span in product.sourceSpans:
        if span.end > len(run.template):
            raise ValueError("A fragment span crosses its stored source bounds.")
        end = offset + len(span)
        spans.append(HistorySpan((span.start, span.end), (offset, end), 1))
        offset = end
    return (HistoryInput("template", run.template.revisionId, run.template.name, tuple(spans)),)


def _pcrInputs(run: PcrRun, product: PcrProduct) -> tuple[HistoryInput, ...]:
    sources: tuple[tuple[PcrSourceRole, SequenceRevision | PrimerRevision, int], ...] = (
        ("template", run.template, len(run.template)),
        ("forwardPrimer", run.forwardPrimer, len(run.forwardPrimer.sequence)),
        ("reversePrimer", run.reversePrimer, len(run.reversePrimer.sequence)),
    )
    bindings = {
        "forwardPrimer": product.forwardBinding,
        "reversePrimer": product.reverseBinding,
    }
    inputs = []
    for role, source, size in sources:
        spans = []
        for mapping in product.sourceMappings:
            if mapping.role != role:
                continue
            if (
                mapping.sourceRevisionId != source.revisionId
                or mapping.sourceSpan[1] > size
                or mapping.productSpan[1] > product.sizeBp
            ):
                raise ValueError("A PCR mapping differs from its recorded source or product.")
            spans.append(HistorySpan(mapping.sourceSpan, mapping.productSpan, mapping.orientation))
        if not spans:
            raise ValueError(f"The PCR product has no mapping for the {role} role.")
        if role == "template":
            inputs.append(HistoryInput(role, source.revisionId, source.name, tuple(spans)))
        else:
            assert isinstance(source, PrimerRevision)
            binding = bindings[role]
            inputs.append(HistoryInput(
                role,
                source.revisionId,
                source.name,
                tuple(spans),
                primerSequence=source.sequence,
                primerTailLength=len(binding.tailSequence),
                primerFivePrimePhosphate=any(
                    isSupportedPrimerModification(mod) for mod in source.modifications
                ),
            ))
    extraA = 1 if run.settings.endMode == "taq_3prime_a" else 0
    covered = extraA
    for start, end in sorted(span.productSpan for source in inputs for span in source.spans):
        if start > covered:
            raise ValueError("The PCR mappings leave an unaccounted product interval.")
        covered = max(covered, end)
    if covered != product.sizeBp - extraA:
        raise ValueError("The PCR mappings do not reach the end of the product.")
    return tuple(inputs)


def _assemblyInputs(run: AssemblyRun) -> tuple[HistoryInput, ...]:
    verifyAssemblyRunEvidence(run, requireCompleted=True)
    product = run.product
    assert product is not None
    productLength = len(product)
    byOccurrence: dict[str, list[HistorySpan]] = {spec.occurrenceId: [] for spec in run.plan.occurrences}
    specByOccurrence = {spec.occurrenceId: spec for spec in run.plan.occurrences}
    for mapping in run.segmentMappings:
        spec = specByOccurrence.get(mapping.occurrenceId)
        if spec is None:
            raise ValueError(
                f"An assembly segment mapping refers to unknown occurrence {mapping.occurrenceId!r}."
            )
        expectedOrientation = 1 if spec.orientation == "forward" else -1
        if (
            mapping.inputRevisionId != spec.inputRevision.revisionId
            or mapping.orientation != expectedOrientation
            or mapping.sourceSpan[1] > len(spec.inputRevision)
            or mapping.productSpan[1] > productLength
        ):
            raise ValueError("An assembly segment mapping differs from its recorded input or product.")
        byOccurrence[mapping.occurrenceId].append(
            HistorySpan(mapping.sourceSpan, mapping.productSpan, mapping.orientation),
        )
    inputs: list[HistoryInput] = []
    for spec in run.plan.occurrences:
        spans = tuple(byOccurrence[spec.occurrenceId])
        if not spans:
            raise ValueError(f"Assembly occurrence {spec.occurrenceId!r} has no segment mappings.")
        inputs.append(HistoryInput(
            spec.role, spec.inputRevision.revisionId, spec.inputRevision.name, spans,
            occurrenceId=spec.occurrenceId,
        ))
    covered = 0
    for start, end in sorted(span.productSpan for item in inputs for span in item.spans):
        if start != covered:
            raise ValueError("The assembly mappings do not contiguously partition the product.")
        covered = end
    if covered != productLength:
        raise ValueError("The assembly mappings do not reach the end of the product.")
    return tuple(inputs)


def _formatMethylation(methylation: MethylationState | None) -> str:
    if methylation is None:
        return ""
    parts = []
    for label, flag in (("Dam", methylation.dam), ("Dcm", methylation.dcm), ("CpG", methylation.cpg)):
        if flag is True:
            parts.append(f"{label}+")
        elif flag is False:
            parts.append(f"{label}-")
    return " / ".join(parts)


def _formatPcrEndMode(endMode: str) -> str:
    return {
        "unknown": "uncharacterized",
        "blunt": "blunt",
        "taq_3prime_a": "3′-A overhang",
    }.get(endMode, endMode)


def _assemblySummary(run: AssemblyRun) -> str:
    count = len(run.plan.occurrences)
    if run.plan.targetTopology == "linear":
        return f"Linear ligation · {count} fragments"
    if count == 1:
        return "Circular self-ligation"
    return f"Circular ligation · {count} parts"


def _pcrSummary(run: PcrRun) -> str:
    summary = f"{len(run.forwardPrimer.sequence)} / {len(run.reversePrimer.sequence)} nt primers"
    if run.settings.endMode == "blunt":
        return f"{summary} · blunt"
    if run.settings.endMode == "taq_3prime_a":
        return f"{summary} · 3′-A"
    return summary


def _annotationSummary(parent: SequenceRevision, revision: SequenceRevision, nameOnly: bool) -> str:
    if nameOnly:
        return f"Renamed from {parent.name}"
    parentIds = {feature.featureId for feature in parent.features}
    childIds = {feature.featureId for feature in revision.features}
    added = len(childIds - parentIds)
    removed = len(parentIds - childIds)
    if added > 0 and removed == 0:
        return f"+{added:,} feature" if added == 1 else f"+{added:,} features"
    if removed > 0 and added == 0:
        return f"-{removed:,} feature" if removed == 1 else f"-{removed:,} features"
    if added > 0 and removed > 0:
        return f"+{added:,} / -{removed:,} features"
    return "Annotations edited"


def _describeRun(run: RecordedRun) -> tuple[tuple[str, str], ...]:
    if isinstance(run, RestrictionDigest):
        settings: list[tuple[str, str]] = [
            ("Enzymes", " + ".join(enzyme.name for enzyme in run.enzymes)),
            ("Catalogue", f"Biopython {run.catalogueRelease.biopythonVersion}"),
            ("Matching policy", run.matchingPolicy),
            ("Cuts", str(len(run.cuts))),
        ]
        if methylation := _formatMethylation(run.template.methylation):
            settings.append(("Methylation", methylation))
        return tuple(settings)
    if isinstance(run, AssemblyRun):
        return (
            ("Model", run.plan.modelVersion),
            ("Origin convention", run.plan.originConvention),
            ("Target topology", run.plan.targetTopology),
            ("Inputs", str(len(run.plan.occurrences))),
        )
    settings: list[tuple[str, str]] = [
        ("Binding mode", run.settings.bindingMode),
        ("Product size range", f"{run.settings.minProductBp:,}–{run.settings.maxProductBp:,} bp"),
        ("End mode", _formatPcrEndMode(run.settings.endMode)),
        ("Forward primer", f"{len(run.forwardPrimer.sequence):,} nt"),
        ("Reverse primer", f"{len(run.reversePrimer.sequence):,} nt"),
    ]
    if run.settings.maxMismatches > 0:
        settings.append(("Max mismatches", str(run.settings.maxMismatches)))
    if run.settings.autoSplitTail:
        settings.append(("Auto-split 5′ tail", f"Yes (min {run.settings.minSeedBp} bp 3′ seed)"))
    if run.settings.allowDegenerate:
        settings.append(("Degenerate bases", "Allowed"))
    if run.products:
        if methylation := _formatMethylation(run.products[0].revision.methylation):
            settings.append(("Product methylation", methylation))
    return tuple(settings)


def _validateRunOutputStatus(
    node: HistoryNode,
    status: str,
    *,
    hasCompletedProduct: bool = True,
    actualOutputKey: str | None = None,
    expectedOutputKey: str | None = None,
) -> HistoryNode | None:
    if status == "unsupported":
        detail = "The recorded operation was unsupported and has no verified product."
        return replace(node, status="unsupported", detail=detail)
    if status != "completed" or not hasCompletedProduct:
        detail = f"The recorded operation has status {status!r} and has no completed product."
        return replace(node, status="malformed", detail=detail)
    if expectedOutputKey is not None and actualOutputKey != expectedOutputKey:
        detail = f"The operation does not resolve to one output with key {expectedOutputKey!r}."
        return replace(node, status="malformed", detail=detail)
    return None


def _projectAssemblyNode(
    node: HistoryNode, run: AssemblyRun, isRunPersisted: bool,
) -> tuple[HistoryNode, tuple[SequenceRevision, ...]]:
    reference = node.reference
    assert reference is not None
    node = replace(
        node, operation="assembly", engineVersion=str(run.engineVersion),
        createdAt=run.createdAt, settings=_describeRun(run),
        operationSummary=_assemblySummary(run),
        targetTopology=run.plan.targetTopology,
        notes=run.warnings,
    )
    if invalid := _validateRunOutputStatus(
        node, run.status,
        hasCompletedProduct=(run.product is not None),
        actualOutputKey=run.outputKey,
        expectedOutputKey=reference.outputKey,
    ):
        return invalid, ()
    assert run.product is not None
    try:
        if run.operationId != reference.operationId or not matchesRecordedProduct(
            node.revision, run.product,
        ):
            raise ValueError("The revision differs from the recorded output snapshot.")
        if run.plan.targetTopology == "linear" and run.originOffset != 0:
            raise ValueError("A linear assembly run must have originOffset == 0.")
        inputs = _assemblyInputs(run)
    except (TypeError, ValueError) as error:
        return replace(node, status="malformed", detail=str(error)), ()
    detail = "Stored project evidence." if isRunPersisted else "Session evidence."
    return replace(
        node, status="recorded", detail=detail, inputs=inputs,
        candidateRevisionId=run.product.revisionId,
        originOffset=run.originOffset, junctions=run.junctions,
    ), tuple(spec.inputRevision for spec in run.plan.occurrences)


def _projectDigestOrPcrNode(
    node: HistoryNode, run: RestrictionDigest | PcrRun, isRunPersisted: bool,
) -> tuple[HistoryNode, tuple[SequenceRevision, ...]]:
    reference = node.reference
    assert reference is not None
    isDigest = isinstance(run, RestrictionDigest)
    summary = " + ".join(enzyme.name for enzyme in run.enzymes) if isDigest else _pcrSummary(run)
    node = replace(
        node, operation="digest" if isDigest else "pcr", engineVersion=run.engineVersion,
        createdAt=run.createdAt, settings=_describeRun(run),
        operationSummary=summary,
        pcrEndMode=None if isDigest else run.settings.endMode,
        notes=() if isDigest else run.warnings,
    )
    if invalid := _validateRunOutputStatus(node, run.status):
        return invalid, ()
    products = run.fragments if isDigest else run.products
    outputs = [product for product in products if product.outputKey == reference.outputKey]
    if len(outputs) != 1:
        detail = f"The operation does not resolve to one output with key {reference.outputKey!r}."
        return replace(node, status="malformed", detail=detail), ()
    product = outputs[0]
    try:
        if product.operationId != reference.operationId or not matchesRecordedProduct(
            node.revision, product.revision,
        ):
            raise ValueError("The revision differs from the recorded output snapshot.")
        if isinstance(run, RestrictionDigest):
            assert isinstance(product, DNAFragment)
            inputs = _digestInput(run, product)
            extraSettings = ()
            if product.leftEnd is not None and product.rightEnd is not None:
                extraSettings = (
                    ("Left end", formatFragmentEndText(product.leftEnd)),
                    ("Right end", formatFragmentEndText(product.rightEnd)),
                )
            settings = (*node.settings, *extraSettings)
            notes = product.warnings
        else:
            assert isinstance(product, PcrProduct)
            inputs = _pcrInputs(run, product)
            settings = node.settings
            notes = tuple(dict.fromkeys((*run.warnings, *product.warnings)))
    except (TypeError, ValueError) as error:
        return replace(node, status="malformed", detail=str(error)), ()
    detail = "Stored project evidence." if isRunPersisted else "Session evidence."
    return replace(
        node, status="recorded", detail=detail, inputs=inputs,
        candidateRevisionId=product.revision.revisionId,
        settings=settings, notes=notes,
    ), (run.template,)


def _projectNode(
    node: HistoryNode, run: RecordedRun, isRunPersisted: bool,
) -> tuple[HistoryNode, tuple[SequenceRevision, ...]]:
    if isinstance(run, AssemblyRun):
        return _projectAssemblyNode(node, run, isRunPersisted)
    return _projectDigestOrPcrNode(node, run, isRunPersisted)


def _inspectAnnotation(
    node: HistoryNode,
    revision: SequenceRevision,
    project: ProjectRepository | None,
    editSteps: dict[str, AnnotationStep],
) -> tuple[HistoryNode, tuple[SequenceRevision, ...]] | None:
    step = None
    if node.isPersisted and project is not None:
        try:
            step = project.getAnnotationStep(revision.revisionId)
        except (ValueError, KeyError) as error:
            return replace(node, status="malformed", detail=str(error), checkStoredEvidence=True), ()
    storedStep = step is not None
    if step is None and revision.revisionId in editSteps:
        retained = editSteps[revision.revisionId]
        if not sameRevisionSnapshot(retained.revision, revision):
            detail = "The annotation step conflicts with the exact revision."
            return replace(node, status="malformed", detail=detail), ()
        step = retained.parent, retained.isNameOnly
    if step is None:
        return None
    parent, nameOnly = step
    try:
        validateAnnotationStep(parent, revision, isNameOnly=nameOnly)
    except ValueError as error:
        return replace(node, status="malformed", detail=str(error), checkStoredEvidence=storedStep), ()
    axis = (0, len(revision))
    source = HistoryInput(
        "parent", parent.revisionId, parent.name,
        (HistorySpan(axis, axis, 1),) if len(revision) else (),
    )
    return replace(
        node, reference=None, status="recorded", operation="name" if nameOnly else "annotation",
        inputs=(source,), detail="The DNA or residue sequence is unchanged.",
        operationSummary=_annotationSummary(parent, revision, nameOnly),
        checkStoredEvidence=storedStep,
    ), (parent,)


_END_MOD_LABELS = {
    "CIP": "5′ dephosphorylation (CIP / rSAP)",
    "PNK": "5′ phosphorylation (T4 PNK)",
    "Blunt": "Klenow / T4 polymerase blunting",
}


def _inspectEndModification(
    node: HistoryNode,
    revision: SequenceRevision,
    project: ProjectRepository | None,
    endModSteps: dict[str, EndModificationStep],
) -> tuple[HistoryNode, tuple[SequenceRevision, ...]] | None:
    step = None
    if node.isPersisted and project is not None:
        try:
            step = project.getEndModificationStep(revision.revisionId)
        except (ValueError, KeyError) as error:
            return replace(node, status="malformed", detail=str(error), checkStoredEvidence=True), ()
    storedStep = step is not None
    if step is None and revision.revisionId in endModSteps:
        retained = endModSteps[revision.revisionId]
        if not sameRevisionSnapshot(retained.child, revision):
            detail = "The end-modification step conflicts with the exact revision."
            return replace(node, status="malformed", detail=detail), ()
        step = (retained.parent, retained.kind, retained.retainedStart, retained.retainedEnd)
    if step is None:
        return None
    parent, kind, retainedStart, retainedEnd = step
    summary = _END_MOD_LABELS.get(kind, f"End modification ({kind})")
    source = HistoryInput(
        "parent", parent.revisionId, parent.name,
        (HistorySpan((retainedStart, retainedEnd), (0, len(revision)), 1),) if len(revision) else (),
    )
    return replace(
        node,
        reference=None,
        status="recorded",
        operation="end_modification",
        inputs=(source,),
        detail="Stored project evidence." if storedStep else "Session evidence.",
        operationSummary=summary,
        settings=(("Modification", summary),),
        checkStoredEvidence=storedStep,
    ), (parent,)


def _inspectNode(
    revision: SequenceRevision, project: ProjectRepository | None,
    sessionRuns: dict[str, RecordedRun], editSteps: dict[str, AnnotationStep],
    checkpoint: Callable[[], None],
    endModSteps: dict[str, EndModificationStep] | None = None,
) -> tuple[HistoryNode, tuple[SequenceRevision, ...]]:
    reference = revision.outputReference
    node = HistoryNode(revision, reference, "source", "No generating operation was recorded.", False)
    if project is not None:
        checkpoint()
        try:
            stored = project.getRevision(revision.revisionId)
            if not sameRevisionSnapshot(stored, revision):
                raise ValueError("The revision conflicts with its exact stored snapshot.")
        except KeyError:
            pass
        except (TypeError, ValueError) as error:
            return replace(
                node, status="malformed", detail=str(error), canOpenSnapshot=False, checkStoredEvidence=True,
            ), ()
        else:
            node = replace(node, revision=stored, isPersisted=True)
    annotated = _inspectAnnotation(node, revision, project, editSteps)
    if annotated is not None:
        return annotated
    endModified = _inspectEndModification(node, revision, project, endModSteps or {})
    if endModified is not None:
        return endModified
    if reference is None:
        return replace(node, checkStoredEvidence=node.isPersisted), ()
    run = None
    if project is not None:
        checkpoint()
        try:
            run = project.getRecordedRun(reference.operationId)
        except KeyError:
            pass
        except ProjectError as error:
            return replace(node, status="malformed", detail=str(error), checkStoredEvidence=True), ()
    isRunPersisted = run is not None
    if run is None:
        run = sessionRuns.get(reference.operationId)
    if run is None:
        detail = "The generating operation is unavailable in the project or session."
        return replace(node, status="missing", detail=detail, checkStoredEvidence=node.isPersisted), ()
    checkpoint()
    return _projectNode(replace(node, checkStoredEvidence=isRunPersisted), run, isRunPersisted)


def _expandReportedPedigreeGraphs(
    project: ProjectRepository,
    rootIds: tuple[str, ...],
    checkpoint: Callable[[], None],
) -> tuple[dict[str, object], dict[str, object]]:
    """Expand mixed Gibson and Golden Gate parentage together to a fixed point."""
    frontier = tuple(dict.fromkeys(rootIds))
    queried: set[str] = set()
    gibsonRecords: dict[str, object] = {}
    ggRecords: dict[str, object] = {}
    while frontier:
        checkpoint()
        queried.update(frontier)
        gBatch = project.gibsonRecordGraph(frontier)
        ggBatch = project.goldenGateRecordGraph(frontier)
        nextFrontier: list[str] = []
        for childId, record in gBatch.items():
            if childId not in gibsonRecords:
                gibsonRecords[childId] = record
            if childId not in queried:
                nextFrontier.append(childId)
            for parentId in record.parentRevisionIds:
                if parentId not in queried:
                    nextFrontier.append(parentId)
        for childId, ggRecord in ggBatch.items():
            if childId not in ggRecords:
                ggRecords[childId] = ggRecord
            if childId not in queried:
                nextFrontier.append(childId)
            for parentId in ggRecord.parentRevisionIds:
                if parentId not in queried:
                    nextFrontier.append(parentId)
        frontier = tuple(dict.fromkeys(nextFrontier))
    return gibsonRecords, ggRecords


def _verifyStoredEvidence(
    history: RecordedHistory,
    project: ProjectRepository,
    *,
    isCanceled: Callable[[], bool] | None = None,
) -> None:
    """Recheck the displayed project relationships before using them for navigation or export."""
    def checkpoint() -> None:
        checkCancellation(isCanceled)

    if project is not None:
        roots = tuple(node.revision.revisionId for node in history.nodes if node.isPersisted and node.canOpenSnapshot)
        current, ggCurrent = _expandReportedPedigreeGraphs(project, roots, checkpoint) if roots else ({}, {})
        expected = {
            child.revisionId: tuple(parent.revisionId for parent in parents)
            for child, parents in history.gibsonPedigree
        }
        if {key: record.parentRevisionIds for key, record in current.items()} != expected:
            raise HistoryEvidenceChanged("Reported Gibson parentage changed. Refresh History.")
        expectedGibsonDesigns = frozenset(
            childId for childId in expected if project.gibsonDesign(childId) is not None
        )
        if expectedGibsonDesigns != history.gibsonDesignRevisionIds:
            raise HistoryEvidenceChanged("Recorded Gibson design snapshot changed. Refresh History.")
        if expected:
            project.verifyRevisionSnapshots(tuple(history.gibsonSnapshots().values()))

        ggExpected = {
            entry.product.revisionId: tuple(
                (parent.slotOrdinal, parent.partRole, parent.revision.revisionId)
                for parent in entry.parents
            )
            for entry in history.goldenGatePedigree
        }
        ggActual = {
            key: tuple((p.slotOrdinal, p.partRole, p.parentRevisionId) for p in record.parents)
            for key, record in ggCurrent.items()
        }
        if ggActual != ggExpected:
            raise HistoryEvidenceChanged("Golden Gate parentage changed. Refresh History.")
        for entry in history.goldenGatePedigree:
            design = project.goldenGateDesign(entry.product.revisionId)
            hasDesign = design is not None
            snapVer = design.snapshotVersion if design is not None else None
            if hasDesign != entry.hasSavedDesign or snapVer != entry.snapshotVersion:
                raise HistoryEvidenceChanged("Golden Gate design snapshot changed. Refresh History.")
        if ggExpected:
            project.verifyRevisionSnapshots(tuple(history.goldenGateSnapshots().values()))

    for node in history.nodes:
        checkpoint()
        if not node.checkStoredEvidence:
            continue
        current, _ = _inspectNode(node.revision, project, {}, {}, checkpoint)
        # Hydration creates a new Python object for an identical immutable revision.
        # The reader checks its full snapshot. Compare every displayed edge and status here.
        if replace(current, revision=node.revision) != node:
            identity = node.reference.operationId if node.reference is not None else node.revision.revisionId
            raise HistoryEvidenceChanged(f"Stored ancestry changed for {identity}. {current.detail}")


def resolveHistory(
    revision: SequenceRevision, project: ProjectRepository | None,
    *, runs: tuple[RecordedRun, ...] = (), annotationSteps: tuple[AnnotationStep, ...] = (),
    endModificationSteps: tuple[EndModificationStep, ...] = (),
    isCanceled: Callable[[], bool] | None = None,
) -> RecordedHistory:
    """Follow applied annotation edits and exact digest, PCR, and assembly references without mutating state.

    Stored runs take precedence over retained session values. Shared ancestors
    appear once in ancestor-first topological order. Missing or invalid evidence
    ends its branch, and a revision returning to an active ancestor ends a cyclic
    branch. Cancellation raises HistoryCanceled without returning a partial view.
    """
    def checkpoint() -> None:
        checkCancellation(isCanceled)

    rootRevisionId = revision.revisionId
    sessionRuns = {run.operationId: run for run in runs}
    editSteps = {step.revision.revisionId: step for step in annotationSteps}
    endModSteps = {step.child.revisionId: step for step in endModificationSteps}
    resolved: dict[str, HistoryNode] = {}
    ordered: list[HistoryNode] = []
    active: set[str] = set()
    frames: list[tuple[SequenceRevision, HistoryNode | None, tuple[SequenceRevision, ...], int]] = [
        (revision, None, (), 0)
    ]

    while frames:
        current, node, parents, childIndex = frames.pop()
        revisionId = current.revisionId
        if node is None:
            if revisionId in resolved:
                continue
            checkpoint()
            active.add(revisionId)
            inspectedNode, inspectedParents = _inspectNode(
                current, project, sessionRuns, editSteps, checkpoint, endModSteps,
            )
            cyclicParent = next((parent for parent in inspectedParents if parent.revisionId in active), None)
            if cyclicParent is not None:
                detail = f"Ancestry returns to revision {cyclicParent.revisionId!r}."
                inspectedNode = replace(
                    inspectedNode, status="cycle", detail=detail, inputs=(), checkStoredEvidence=False,
                )
                active.discard(revisionId)
                resolved[revisionId] = inspectedNode
                ordered.append(inspectedNode)
                continue
            if not inspectedParents:
                active.discard(revisionId)
                resolved[revisionId] = inspectedNode
                ordered.append(inspectedNode)
                continue
            frames.append((current, inspectedNode, tuple(inspectedParents), 0))
            frames.append((inspectedParents[0], None, (), 0))
            continue

        nextIndex = childIndex + 1
        if nextIndex < len(parents):
            frames.append((current, node, parents, nextIndex))
            frames.append((parents[nextIndex], None, (), 0))
        else:
            active.discard(revisionId)
            resolved[revisionId] = node
            ordered.append(node)

    checkpoint()
    snapshots = {node.revision.revisionId: node.revision for node in ordered if node.isPersisted and node.canOpenSnapshot}
    pedigree = []
    gibsonDesignIds: set[str] = set()
    ggPedigree = []
    if project is not None and snapshots:
        records, ggRecords = _expandReportedPedigreeGraphs(project, tuple(snapshots), checkpoint)
        for childId, record in records.items():
            for revisionId in (childId, *record.parentRevisionIds):
                checkpoint()
                if revisionId not in snapshots:
                    snapshots[revisionId] = project.getRevision(revisionId)
            if project.gibsonDesign(childId) is not None:
                gibsonDesignIds.add(childId)
            pedigree.append((snapshots[childId], tuple(snapshots[key] for key in record.parentRevisionIds)))
        if ggRecords:
            namedDnaIds = set(project.namedRevisionNames(moleculeType="DNA"))
        else:
            namedDnaIds = set()
        for childId, ggRecord in ggRecords.items():
            for revisionId in (childId, *ggRecord.parentRevisionIds):
                checkpoint()
                if revisionId not in snapshots:
                    snapshots[revisionId] = project.getRevision(revisionId)
            ggDesign = project.goldenGateDesign(childId)
            discrepancies = reconcileGoldenGateDesignLineage(
                ggRecord, ggDesign, knownRevisionIds=namedDnaIds,
            )
            unrecordedDrafts = unrecordedGoldenGateDraftSlots(
                ggRecord, ggDesign, knownRevisionIds=namedDnaIds,
            )
            ggParents = tuple(
                GoldenGatePedigreeParent(
                    slotOrdinal=parent.slotOrdinal,
                    partRole=parent.partRole,
                    revision=snapshots[parent.parentRevisionId],
                )
                for parent in ggRecord.parents
            )
            ggPedigree.append(GoldenGatePedigreeEntry(
                product=snapshots[childId],
                parents=ggParents,
                hasSavedDesign=ggDesign is not None,
                snapshotVersion=ggDesign.snapshotVersion if ggDesign is not None else None,
                enzymeName=ggDesign.enzymeName if ggDesign is not None else None,
                protocolMode=ggDesign.protocolMode if ggDesign is not None else None,
                grammarPreset=ggDesign.grammarPreset if ggDesign is not None else None,
                discrepancies=discrepancies,
                unrecordedDraftSlots=unrecordedDrafts,
            ))
    return RecordedHistory(
        rootRevisionId,
        tuple(ordered),
        _verifier=_verifyStoredEvidence,
        gibsonPedigree=tuple(pedigree),
        goldenGatePedigree=tuple(ggPedigree),
        gibsonDesignRevisionIds=frozenset(gibsonDesignIds),
    )
