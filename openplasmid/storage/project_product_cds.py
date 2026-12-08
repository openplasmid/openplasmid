"""Recover a historical CDS's exchange projection from recorded parent and product mappings."""

from collections import defaultdict
from copy import deepcopy
from typing import TYPE_CHECKING

from Bio.SeqRecord import SeqRecord

from openplasmid.domain.cds_annotations import (
    CDS_ENDS, CDS_REVIEW, MISSING_PARENT_END, protectInheritedProductExceptions, protectProductException,
)
from openplasmid.domain.fragment_annotations import hasPartialQualifier, mapDigestAnnotations
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.operations.assembly import AssemblyRun
from openplasmid.operations.pcr import PcrRun, projectPcrAnnotations
from openplasmid.storage.revision_codec import matchesRecordedProduct

if TYPE_CHECKING:
    from openplasmid.storage.project_core import ProjectRepositoryProtocol


def _needsRecovery(record: SeqRecord) -> bool:
    return any(
        feature.type == "CDS" and (
            hasPartialQualifier(feature) and CDS_ENDS not in feature.qualifiers and (
                CDS_REVIEW not in feature.qualifiers or MISSING_PARENT_END in feature.qualifiers[CDS_REVIEW]
            ) or "transl_except" in feature.qualifiers or "vibegene_lost_except" in feature.qualifiers
        )
        for feature in record.features
    )


def recoverProductCds(
    project: "ProjectRepositoryProtocol", revision: SequenceRevision, record: SeqRecord,
) -> None:
    """Use retained mappings only for an unchanged feature in a uniquely identified product."""
    pending = []
    seen = set()
    while _needsRecovery(record):
        base = revision
        if base.outputReference is None:
            try:
                history = project.getAnnotationHistory(base.revisionId)
            except KeyError:
                break
            base = history[0]
        reference = base.outputReference
        if reference is None or reference in seen:
            break
        seen.add(reference)
        try:
            run = project.getRecordedRun(reference.operationId)
        except KeyError:
            if revision.outputReference is None:
                protectInheritedProductExceptions(base, (v.featureId for v in revision.features), record.features)
            break
        if isinstance(run, AssemblyRun):
            # Schema-12 assembly runs are post-engine-5 and do not use fragment/PCR legacy recovery.
            if revision.outputReference is None:
                protectInheritedProductExceptions(base, (v.featureId for v in revision.features), record.features)
            break
        outputs = run.products if isinstance(run, PcrRun) else run.fragments
        output = next((item for item in outputs if item.outputKey == reference.outputKey), None)
        if output is None or not matchesRecordedProduct(base, output.revision):
            break
        pending.append((run, output, base, revision, record))
        revision = run.template
        record = revision.toSeqRecord(preserveTraversalEvidence=True, resolveSnapgeneDirection="recorded")

    # Only historical engines need a corrected view. A newer descendant can inherit
    # their missing phase or their old absolute translation-exception coordinates.
    if not any(str(run.engineVersion) in ("1", "2", "3", "4", "5") for run, *_ in pending):
        return
    for run, output, base, revision, target in reversed(pending):
        projected = SeqRecord(output.revision.toSeqRecord().seq)
        if isinstance(run, PcrRun):
            links, _ = projectPcrAnnotations(
                record, run.template, projected, output.sourceMappings[:-2], lambda: None,
            )
            sourceIds = [sourceId for sourceId, _ in links]
        else:
            links, _ = mapDigestAnnotations(
                run.template, projected, output.sourceSpans, output.geometry,
                isUncut=not run.cuts, sourceRecord=record, makeFeatureId=lambda sourceId, _: sourceId,
            )
            sourceIds = [link.sourceFeatureId for link in links]
        bySource = defaultdict(list)
        for sourceId, feature in zip(sourceIds, projected.features, strict=True):
            bySource[sourceId, str(feature.location)].append(feature)
        recorded = output.revision.toSeqRecord()
        # An independent adoption can have new feature IDs. Its recorded order was verified above.
        mappedCount = len(output.featureMappings)
        originalById = {
            view.featureId: (link, feature)
            for view, link, feature in zip(
                base.features[:mappedCount], output.featureMappings, recorded.features[:mappedCount], strict=True,
            )
        }
        for view, feature in zip(revision.features, target.features, strict=True):
            if feature.type != "CDS" or view.featureId not in originalById:
                continue
            link, prior = originalById[view.featureId]
            if not (hasPartialQualifier(prior) or "transl_except" in prior.qualifiers
                    or "vibegene_lost_except" in prior.qualifiers):
                continue
            matches = bySource[link.sourceFeatureId, str(prior.location)]
            if len(matches) != 1 or feature.location != prior.location:
                feature.qualifiers[CDS_REVIEW] = ["stored parental mapping does not uniquely resolve this CDS"]
                continue
            corrected = matches[0]
            # Local label/appearance edits are orthogonal. Only apply scientific values still inherited.
            protected = protectProductException(prior).qualifiers
            for key in set(prior.qualifiers) | set(protected) | set(corrected.qualifiers):
                if feature.qualifiers.get(key) in (prior.qualifiers.get(key), protected.get(key)):
                    if key in corrected.qualifiers:
                        feature.qualifiers[key] = deepcopy(corrected.qualifiers[key])
                    else:
                        feature.qualifiers.pop(key, None)
        record = target
