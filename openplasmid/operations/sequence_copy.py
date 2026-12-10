"""Make independent annotated records from a whole snapshot or its selected intervals."""

from copy import copy, deepcopy
from dataclasses import replace
from itertools import accumulate, pairwise
from uuid import uuid4

from Bio.Seq import Seq
from Bio.SeqFeature import AfterPosition, BeforePosition, CompoundLocation, ExactPosition, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.cds_annotations import (
    AnnotationPlacement, CDS_EXCEPTION_MAP, CDS_REVIEW, CdsProjection, PARTIAL_OPERATIONS,
    PARTIAL_QUALIFIER, appendQualifierValues, partialOperations, protectProductException,
    retireProteinIdentity,
)
from openplasmid.domain.coordinates import SelectionSegment, SequenceSelection
from openplasmid.domain.features import LABEL_EVIDENCE_QUALIFIER, SequenceFeature, positionBounds
from openplasmid.domain.fragment_annotations import groupCircularAnnotationPlacements
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.operations.conversion import extractSegmentsSequence, storedSelectionSegments


def _unplacedFeature(source: SeqFeature) -> SeqFeature:
    """Keep the label and its source evidence when a local placement would be ambiguous."""
    feature = deepcopy(source)
    feature.location = None
    appendQualifierValues(feature, "note", [
        f"Source location (0-based, half-open): {source.location}. "
        "Placement in this selection is unresolved.",
    ])
    if feature.type == "CDS":
        for key, evidence in (("translation", "vibegene_source_translation"),
                              ("transl_except", "vibegene_lost_except")):
            if key in feature.qualifiers:
                values = feature.qualifiers.pop(key)
                appendQualifierValues(feature, evidence, values if isinstance(values, (list, tuple)) else [values])
        feature.qualifiers.pop(CDS_EXCEPTION_MAP, None)
        appendQualifierValues(feature, CDS_REVIEW, ["coding location in this selection is unresolved"])
        retireProteinIdentity(feature, "the selected coding location is unresolved", sameLocus=True)
    return feature


def _partPlacements(
    part: SimpleLocation, index: int, spans: tuple[SelectionSegment, ...], offsets: tuple[int, ...],
) -> list[AnnotationPlacement] | None:
    """Map one part in biological traversal order. None means its placement is unresolved."""
    starts, ends = positionBounds(part.start), positionBounds(part.end)
    if part.ref is not None or part.ref_db is not None or not starts or not ends:
        return None
    exact = type(part.start) is ExactPosition and type(part.end) is ExactPosition
    placements = []
    for (first, last), offset in zip(spans, offsets, strict=True):
        shift = offset - first
        if first <= min(starts) and max(ends) <= last:
            start, end = int(part.start), int(part.end)
            location = part + shift
        elif (max(ends) <= first and not isinstance(part.end, AfterPosition)
              or last <= min(starts) and not isinstance(part.start, BeforePosition)):
            continue
        elif exact:
            start, end = max(first, int(part.start)), min(last, int(part.end))
            location = SimpleLocation(start + shift, end + shift, strand=part.strand)
        else:
            return None
        placements.append(AnnotationPlacement(index, start, end, location))
    placements.sort(key=lambda item: (item.sourceStart, item.sourceEnd))
    if any(a.sourceEnd > b.sourceStart or a.sourceStart == b.sourceStart
           for a, b in pairwise(placements)):
        return None  # The selection contains more than one destination for these source bases.
    if part.strand == -1:
        placements.reverse()
    return placements


def _coalesceOriginBridgeLocations(
    parts: list[SimpleLocation],
    byLocationId: dict[int, AnnotationPlacement],
    circularLength: int,
) -> list[SimpleLocation]:
    """Merge adjacent same-strand placements that only split across the circular origin."""
    if len(parts) < 2:
        return parts
    merged: list[SimpleLocation] = [parts[0]]
    prevPlacement = byLocationId[id(parts[0])]
    for loc in parts[1:]:
        curPlacement = byLocationId[id(loc)]
        prevLoc = merged[-1]
        if (
            prevLoc.strand in (1, -1)
            and prevLoc.strand == loc.strand
            and (
                (
                    loc.strand == 1
                    and int(prevLoc.end) == int(loc.start)
                    and prevPlacement.sourceEnd == circularLength
                    and curPlacement.sourceStart == 0
                )
                or (
                    loc.strand == -1
                    and int(loc.end) == int(prevLoc.start)
                    and prevPlacement.sourceStart == 0
                    and curPlacement.sourceEnd == circularLength
                )
            )
        ):
            if loc.strand == 1:
                merged[-1] = SimpleLocation(prevLoc.start, loc.end, strand=1)
                prevPlacement = AnnotationPlacement(
                    prevPlacement.sourcePart,
                    prevPlacement.sourceStart,
                    curPlacement.sourceEnd,
                    merged[-1],
                )
            else:
                merged[-1] = SimpleLocation(loc.start, prevLoc.end, strand=-1)
                prevPlacement = AnnotationPlacement(
                    curPlacement.sourcePart,
                    curPlacement.sourceStart,
                    prevPlacement.sourceEnd,
                    merged[-1],
                )
            continue
        merged.append(loc)
        prevPlacement = curPlacement
    return merged


def _selectedFeatures(
    source: SeqFeature, view: SequenceFeature, spans: tuple[SelectionSegment, ...],
    offsets: tuple[int, ...], unverified: bool, *, circularLength: int | None,
) -> list[SeqFeature]:
    if source.location is None:
        return [_unplacedFeature(source)]
    placements = []
    for i, part in enumerate(source.location.parts):
        pieces = _partPlacements(part, i, spans, offsets)
        if pieces is None:
            return [_unplacedFeature(source)]
        placements.extend(pieces)
    if not placements:
        return []
    exact = all(type(bound) is ExactPosition for part in source.location.parts
                for bound in (part.start, part.end))
    if circularLength is not None and exact:
        groups = groupCircularAnnotationPlacements(
            list(source.location.parts), placements, circularLength, 1, unverifiedTraversal=unverified,
        )
    else:
        groups = [[piece.location for piece in placements]]
    if not groups:
        return []
    operator = getattr(source.location, "operator", "join")
    clipped = len(groups) > 1 or sum(len(piece.location) for piece in placements) != len(source.location)
    byLocationId = {id(piece.location): piece for piece in placements}
    coding = CdsProjection(source, placements) if source.type == "CDS" else None
    projected: list[SeqFeature] = []
    for group in groups:
        feature = copy(source)
        feature.qualifiers = deepcopy(source.qualifiers)
        feature.location = group[0] if len(group) == 1 else CompoundLocation(group, operator=operator)
        if clipped:
            appendQualifierValues(feature, PARTIAL_QUALIFIER, ["selection"])
        if source.type == "CDS":
            partial = clipped or bool(set(partialOperations(source.qualifiers)).intersection(PARTIAL_OPERATIONS))
            if partial and "translation" in feature.qualifiers:
                previous = feature.qualifiers.pop("translation")
                values = previous if isinstance(previous, (list, tuple)) else [previous]
                appendQualifierValues(feature, "vibegene_source_translation", values)
            assert coding is not None
            coding.apply(
                feature, partial=partial, unverifiedTraversal=unverified or not exact, label=view.label,
            )
        finalParts = list(group)
        if circularLength is not None and exact and not unverified and operator == "join" and len(finalParts) >= 2:
            mergedParts = _coalesceOriginBridgeLocations(finalParts, byLocationId, circularLength)
            if len(mergedParts) < len(finalParts):
                finalParts = mergedParts
                feature.location = finalParts[0] if len(finalParts) == 1 else CompoundLocation(finalParts, operator=operator)
        if view.labelEvidence is not None and not clipped:
            positions = tuple((int(part.start), int(part.end)) for part in finalParts)
            evidence = replace(view.labelEvidence, parts=positions)
            feature.qualifiers[LABEL_EVIDENCE_QUALIFIER] = list(evidence.qualifierValues())
        projected.append(feature)
    return projected


def copyAnnotatedSequence(
    revision: SequenceRevision, selection: SequenceSelection | None = None,
) -> SequenceRevision:
    """Copy all features on a whole snapshot or rebase them onto selected stored-strand bases."""
    spans = ((0, len(revision)),)
    if selection is not None:
        if selection.revisionId != revision.revisionId or not len(selection):
            raise ValueError("Select a region on the current sequence.")
        spans = storedSelectionSegments(revision, selection)
        if any(end > len(revision) for _, end in spans):
            raise ValueError("The selected range extends beyond the source sequence.")
        # Adjoining selected parts form one interval on the stored axis.
        merged: list[SelectionSegment] = []
        for start, end in spans:
            if merged and merged[-1][1] == start:
                merged[-1] = (merged[-1][0], end)
            else:
                merged.append((start, end))
        spans = tuple(merged)
    whole = spans == ((0, len(revision)),)
    record = revision.toSeqRecord(preserveTraversalEvidence=True, resolveSnapgeneDirection=True)
    if revision.outputReference is not None:
        record.features = [protectProductException(feature) for feature in record.features]
    if whole:
        if revision.moleculeDeclaration is None:
            record.annotations.pop("molecule_type", None)
        record.name = f"{revision.name} copy"
    else:
        offsets = tuple(accumulate((end - start for start, end in spans), initial=0))[:-1]
        if len(spans) == 1:
            name = f"{revision.name} {spans[0][0] + 1}-{spans[0][1]}"
        else:
            name = f"{revision.name} selection"
        # An excerpt of the aligned reference has no newly established physical ends.
        declaration = revision.moleculeDeclaration or revision.moleculeType
        if revision.duplexGeometry is not None:
            declaration = "DNA"
        output = SeqRecord(
            Seq(extractSegmentsSequence(revision, spans)), id=f"selection_{uuid4().hex}", name=name,
            description=f"Selected from {revision.name} in stored reference orientation.",
            annotations={"molecule_type": declaration, "topology": "linear"},
        )
        circularLength = len(revision) if revision.topology == "circular" else None
        for feature, view in zip(record.features, revision.features, strict=True):
            output.features.extend(_selectedFeatures(
                feature, view, spans, offsets, revision.hasUnverifiedFeatureTraversal(view),
                circularLength=circularLength,
            ))
        record = output
    record.annotations["openplasmid_copy_source"] = {
        "name": revision.name, "revision_id": revision.revisionId, "source_intervals_0_based_half_open": spans,
    }
    if reference := revision.outputReference:
        record.annotations["openplasmid_copy_source"].update(
            operation_id=reference.operationId, output_key=reference.outputKey,
        )
    return SequenceRevision.fromSeqRecord(
        record, moleculeType=revision.moleculeType,
        duplexGeometry=revision.duplexGeometry if whole else None, methylation=revision.methylation,
    )
