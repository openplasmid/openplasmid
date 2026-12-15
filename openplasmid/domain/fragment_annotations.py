"""Project surviving feature locations into a physical digest product."""

from collections.abc import Callable, Sequence
from copy import deepcopy
from dataclasses import dataclass, replace
from itertools import accumulate, groupby, pairwise
from typing import TYPE_CHECKING

from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.cds_annotations import (
    AnnotationPlacement, CDS_ENDS, CDS_EXCEPTION_MAP, CDS_REVIEW, CUT_SPLIT_ORIGIN, CdsProjection,
    PARTIAL_ENDS, PARTIAL_QUALIFIER, appendQualifierValues, exactLocalParts, hasSourceMetadata,
    partialOperations, protectProductException, retireProteinIdentity, shouldReverseUnstrandedJoin,
)
from openplasmid.domain.validation import isValidIdentity

if TYPE_CHECKING:
    from openplasmid.domain.geometry import DuplexGeometry, FragmentSpan
    from openplasmid.domain.sequence import SequenceRevision


_DIGEST_PARTIAL = "digest"
_ASSEMBLY_PARTIAL = "assembly"
_MERGE_IGNORED_QUALIFIERS = frozenset({
    PARTIAL_QUALIFIER,
    CDS_ENDS,
    PARTIAL_ENDS,
    CUT_SPLIT_ORIGIN,
    "codon_start",
    "translation",
    "vibegene_retired_protein_id",
})
_VALID_CODON_STARTS = frozenset({"1", "2", "3"})


@dataclass(frozen=True, slots=True)
class FragmentFeatureMapping:
    """Link one retained candidate annotation to an annotation on the template."""

    featureId: str
    sourceFeatureId: str
    partial: bool

    def __post_init__(self) -> None:
        if any(not isValidIdentity(value) for value in (
            self.featureId, self.sourceFeatureId,
        )) or type(self.partial) is not bool:
            raise ValueError("A digest feature mapping needs valid identities and a partial flag.")


@dataclass(frozen=True, slots=True)
class AssemblyFeatureMapping:
    """Link one retained assembled annotation to its source occurrence and feature."""

    featureId: str
    occurrenceId: str
    inputRevisionId: str
    sourceFeatureId: str
    partial: bool

    def __post_init__(self) -> None:
        if any(not isValidIdentity(value) for value in (
            self.featureId, self.occurrenceId, self.inputRevisionId, self.sourceFeatureId,
        )) or type(self.partial) is not bool:
            raise ValueError(
                "An assembly feature mapping needs valid identities and a partial flag."
            )


@dataclass(frozen=True, slots=True)
class AssemblyOccurrencePlacement:
    """Placement of one assembly occurrence on the unrotated circular product."""

    occurrenceId: str
    inputRevision: "SequenceRevision"
    orientation: int
    unrotatedOffset: int


def hasPartialQualifier(
    feature: SeqFeature, *, includePcr: bool = True, includeAssembly: bool = True,
) -> bool:
    """Recognize the partial-feature markers written by the recorded projection rules."""
    values = partialOperations(feature.qualifiers)
    return (
        _DIGEST_PARTIAL in values
        or "selection" in values
        or (includePcr and "pcr" in values)
        or (includeAssembly and _ASSEMBLY_PARTIAL in values)
    )


def uncertainCircularJoinBreak(
    previous: AnnotationPlacement, current: AnnotationPlacement, length: int, orientation: int,
    *, unverifiedTraversal: bool,
) -> bool | None:
    """Apply the historical uncertain-join rule used when replaying saved products."""
    if previous.sourcePart == current.sourcePart or not (
        unverifiedTraversal or (
            previous.location.strand in (None, 0) and current.location.strand in (None, 0)
        )
    ):
        return None
    forward = previous.sourceEnd % length == current.sourceStart
    reverse = current.sourceEnd % length == previous.sourceStart
    before, after = previous.location, current.location
    if orientation == -1:
        before, after = after, before
    return (forward or reverse) and not (
        (forward and before.end == after.start) or (reverse and after.end == before.start)
    )


def _uncertainAdjacentDirections(
    before: SimpleLocation, after: SimpleLocation, length: int, unverifiedTraversal: bool,
) -> tuple[int, ...]:
    if not (unverifiedTraversal or before.strand in (None, 0) and after.strand in (None, 0)):
        return ()
    directions = []
    if before.end % length == after.start:
        directions.append(1)
    if after.end % length == before.start:
        directions.append(-1)
    return tuple(directions)


def _expectedJoinOffset(
    before: SimpleLocation, after: SimpleLocation, length: int, direction: int,
) -> int:
    # Overlapping parts within the same turn intentionally refer to the same bases.
    if before.start < after.end and after.start < before.end:
        return 0
    crossesOrigin = after.start < before.start if direction == 1 else after.end > before.end
    return direction * length if crossesOrigin else 0


def groupCircularAnnotationPlacements(
    parts: list[SimpleLocation], placements: list[AnnotationPlacement], length: int,
    orientation: int, *, unverifiedTraversal: bool,
) -> list[list[SimpleLocation]]:
    """Group surviving intervals on a linear view of a circular source.

    On each mapped span, the product coordinate in source-forward orientation
    differs from the source coordinate by a constant. That offset changes at
    the source origin. Compare the change between placements with what the
    original join implies to distinguish a retained origin from a new end.
    """
    adjacent = [()]
    adjacent.extend(
        _uncertainAdjacentDirections(before, after, length, unverifiedTraversal)
        for before, after in pairwise(parts)
    )
    adjacent.append(())
    ordered = []
    for partIndex, items in groupby(placements, key=lambda item: item.sourcePart):
        pieces = list(items)
        # Infer only the order of pieces of one part so its joined edge can be
        # tested. Either direction may fit a full turn. Keep the default order
        # when that's ambiguous, and preserve the recorded source part order.
        directions = set(adjacent[partIndex] + adjacent[partIndex + 1])
        if len(pieces) > 1 and len(directions) == 1:
            reverse = directions == {-1}
            pieces.sort(key=lambda item: item.sourceEnd if reverse else item.sourceStart,
                        reverse=reverse)
        ordered.extend(pieces)

    if not ordered:
        return []
    offsets = [
        (piece.location.start if orientation == 1 else -piece.location.end) - piece.sourceStart
        for piece in ordered
    ]
    groups = [[ordered[0].location]]
    for index, (previous, current) in enumerate(pairwise(ordered)):
        delta = offsets[index + 1] - offsets[index]
        before, after = parts[previous.sourcePart], parts[current.sourcePart]
        if previous.sourcePart == current.sourcePart:
            crossesEnd = delta != 0
        else:
            directions = (
                adjacent[current.sourcePart] if current.sourcePart == previous.sourcePart + 1 else ()
            )
            if not directions and before.strand == after.strand and after.strand in (1, -1):
                directions = (after.strand,)
            crossesEnd = bool(directions) and all(
                delta != _expectedJoinOffset(before, after, length, direction)
                for direction in directions
            )
        if crossesEnd:
            groups.append([])
        groups[-1].append(current.location)
    return groups


def _mappedPart(
    part: SimpleLocation, partIndex: int, sourceSpans: "tuple[FragmentSpan, ...]",
    geometry: "DuplexGeometry",
) -> list[AnnotationPlacement]:
    occupied = {1: geometry.forwardSpan, -1: geometry.reverseSpan}.get(part.strand)
    placements = []
    offset = 0
    for span in sourceSpans:
        start = max(int(part.start), span.start)
        end = min(int(part.end), span.end)
        productStart, productEnd = offset + start - span.start, offset + end - span.start
        if occupied is not None:
            productStart = max(productStart, occupied.start)
            productEnd = min(productEnd, occupied.end)
        if productStart < productEnd:
            placements.append(AnnotationPlacement(
                partIndex, span.start + productStart - offset, span.start + productEnd - offset,
                SimpleLocation(productStart, productEnd, strand=part.strand),
            ))
        offset += len(span)
    if part.strand == -1:
        placements.sort(key=lambda item: (-item.sourceEnd, -int(item.location.end)))
    else:
        placements.sort(key=lambda item: (item.sourceStart, int(item.location.start)))
    return placements


def _splitPlacements(
    placements: list[AnnotationPlacement], *, circularSourceLength: int | None,
    splitUnstrandedCircularJoins: bool, preserveAnnotationIntegrity: bool, unverifiedTraversal: bool,
) -> list[list[SimpleLocation]]:
    if not placements:
        return []
    groups = [[placements[0].location]]
    for previous, current in pairwise(placements):
        strand = current.location.strand
        isSamePart = current.sourcePart == previous.sourcePart
        canSplit = previous.location.strand == strand and (
            isSamePart or (circularSourceLength is not None and strand in (1, -1))
        )
        if strand == -1:
            isReordered = current.location.end > previous.location.start
            repeatsSource = current.sourceEnd > previous.sourceStart
        else:
            isReordered = current.location.start < previous.location.end
            repeatsSource = current.sourceStart < previous.sourceEnd
        splitsAtEnds = canSplit and (isReordered or (isSamePart and repeatsSource))
        physicalBreak = None
        if preserveAnnotationIntegrity and circularSourceLength is not None:
            physicalBreak = uncertainCircularJoinBreak(
                previous, current, circularSourceLength, 1, unverifiedTraversal=unverifiedTraversal,
            )
        if physicalBreak is not None:
            splitsAtEnds = physicalBreak
        elif (splitUnstrandedCircularJoins and circularSourceLength is not None and not isSamePart
                and previous.location.strand in (None, 0) and strand in (None, 0)):
            # For an unstranded join, part order alone cannot establish that a cut
            # broke the join. Compare adjacent source bases with their new positions.
            adjacentForward = previous.sourceEnd % circularSourceLength == current.sourceStart
            adjacentReverse = current.sourceEnd % circularSourceLength == previous.sourceStart
            splitsAtEnds = (
                (adjacentForward and current.location.start < previous.location.end)
                or (adjacentReverse and previous.location.start < current.location.end)
            )
        if splitsAtEnds:
            groups.append([])
        groups[-1].append(current.location)
    return groups


def _setNonCdsPartialEnds(
    child: SeqFeature,
    sourceParts: tuple[SimpleLocation, ...],
    placements: list[AnnotationPlacement],
    parentEnds: list[str],
) -> None:
    offsets = tuple(accumulate(map(len, sourceParts), initial=0))
    byPart = {id(piece.location): piece for piece in placements}
    intervals: list[tuple[int, int]] = []
    for partLoc in child.location.parts:
        piece = byPart.get(id(partLoc))
        if piece is None:
            return
        srcPart = sourceParts[piece.sourcePart]
        withinPart = (
            piece.sourceStart - int(srcPart.start)
            if srcPart.strand == 1
            else int(srcPart.end) - piece.sourceEnd
        )
        first = offsets[piece.sourcePart] + withinPart
        intervals.append((first, first + len(piece.location)))
    if not intervals:
        return
    ends = set(parentEnds)
    if intervals[0][0] > 0:
        ends.add("5prime")
    if intervals[-1][1] < offsets[-1]:
        ends.add("3prime")
    if ends:
        child.qualifiers[PARTIAL_ENDS] = sorted(ends, reverse=True)


def _projectFeature(
    feature: SeqFeature, label: str, sourceSpans: "tuple[FragmentSpan, ...]",
    geometry: "DuplexGeometry", *, circularSourceLength: int | None,
    splitUnstrandedCircularJoins: bool, preserveAnnotationIntegrity: bool,
    preserveCircularAnnotationContinuity: bool, unverifiedTraversal: bool, preserveCdsEvidence: bool,
    partialValue: str = _DIGEST_PARTIAL, trackCutSplitOrigin: bool = False, sourceOriginTag: str | None = None,
) -> tuple[list[SeqFeature], bool, tuple[str, ...]]:
    location = feature.location
    parts = exactLocalParts(location)
    if parts is None:
        return [], False, (
            f"Feature {label!r} has an unsupported location. Inspect it on the source revision.",
        )

    placements = [
        placement for index, part in enumerate(parts)
        for placement in _mappedPart(part, index, sourceSpans, geometry)
    ]
    if preserveCircularAnnotationContinuity and circularSourceLength is not None:
        groups = groupCircularAnnotationPlacements(
            parts, placements, circularSourceLength, 1, unverifiedTraversal=unverifiedTraversal,
        )
    else:
        groups = _splitPlacements(
            placements, circularSourceLength=circularSourceLength,
            splitUnstrandedCircularJoins=splitUnstrandedCircularJoins,
            preserveAnnotationIntegrity=preserveAnnotationIntegrity, unverifiedTraversal=unverifiedTraversal,
        )
    if not groups:
        return [], False, ()
    wasPartial = hasPartialQualifier(
        feature, includePcr=preserveAnnotationIntegrity, includeAssembly=preserveAnnotationIntegrity,
    )
    clipped = (
        len(groups) > 1
        or sum(len(placement.location) for placement in placements) != sum(map(len, parts))
    )
    partial = wasPartial or clipped
    operator = location.operator if isinstance(location, CompoundLocation) else "join"
    projected = []
    warnings = ()
    coding = CdsProjection(feature, placements) if preserveCdsEvidence and feature.type == "CDS" else None
    parentPartialEnds = [str(v) for v in feature.qualifiers.get(PARTIAL_ENDS, ())]
    for group in groups:
        qualifiers = deepcopy(feature.qualifiers)
        if partial:
            if feature.type == "CDS" and "translation" in qualifiers:
                del qualifiers["translation"]
                warning = f"Removed the stale translation of partial or split CDS {label!r}."
                if warning not in warnings:
                    warnings += (warning,)
        mappedLocation = group[0] if len(group) == 1 else CompoundLocation(group, operator=operator)
        child = SeqFeature(mappedLocation, type=feature.type, id=feature.id, qualifiers=qualifiers)
        if partial and clipped and not hasPartialQualifier(
            feature, includePcr=False, includeAssembly=False,
        ):
            appendQualifierValues(child, PARTIAL_QUALIFIER, [partialValue])
        if trackCutSplitOrigin and clipped:
            if sourceOriginTag is not None:
                child.qualifiers[CUT_SPLIT_ORIGIN] = [sourceOriginTag]
            if feature.type != "CDS" and not unverifiedTraversal and location.strand in (1, -1):
                _setNonCdsPartialEnds(child, parts, placements, parentPartialEnds)
        if coding is not None:
            warnings += coding.apply(child, partial=partial, unverifiedTraversal=unverifiedTraversal, label=label)
        projected.append(child)
    return projected, partial, tuple(dict.fromkeys(warnings))


def mapDigestAnnotations(
    template: "SequenceRevision", output: SeqRecord, sourceSpans: "tuple[FragmentSpan, ...]",
    geometry: "DuplexGeometry", *, isUncut: bool,
    makeFeatureId: Callable[[str, int], str],
    splitUnstrandedCircularJoins: bool = True,
    sourceRecord: SeqRecord | None = None,
    preserveAnnotationIntegrity: bool = True,
    preserveCircularAnnotationContinuity: bool = True, preserveCdsEvidence: bool = True,
    featurePairs: Sequence[tuple[object, SeqFeature]] | None = None,
    partialValue: str = _DIGEST_PARTIAL,
    trackCutSplitOrigin: bool = False,
) -> tuple[tuple[FragmentFeatureMapping, ...], tuple[str, ...]]:
    """Keep exact local coordinates and provenance, reporting unsupported transfer.

    A stranded annotation follows retained bases on its physical strand. For
    unstranded annotations the aligned reference is used. References, external
    accessions and other record-level metadata remain on the digest source when
    bases were cut. An uncut product keeps its source metadata and locations.
    sourceRecord can supply the template copy prepared for this engine version.
    """
    source = (
        sourceRecord if sourceRecord is not None else template.toSeqRecord(
            preserveTraversalEvidence=True, resolveSnapgeneDirection="recorded" if preserveCdsEvidence else False,
        )
    )
    circularSourceLength = len(template) if template.topology == "circular" else None
    warnings = []
    if not isUncut and hasSourceMetadata(source):
        warnings.append("Record annotations and cross-references remain on the digest source.")
    outputFeatures = []
    mappings = []
    pairs = featurePairs if featurePairs is not None else zip(template.features, source.features, strict=True)
    for projection, sourceFeature in pairs:
        original = (
            protectProductException(sourceFeature)
            if preserveCdsEvidence and template.outputReference is not None
            else sourceFeature
        )
        if isUncut:
            uncutFeature = SeqFeature(
                original.location,
                type=original.type,
                id=original.id,
                qualifiers=deepcopy(original.qualifiers),
            )
            projected, partial = [uncutFeature], hasPartialQualifier(
                uncutFeature,
                includePcr=preserveAnnotationIntegrity,
                includeAssembly=preserveAnnotationIntegrity,
            )
            if preserveCdsEvidence and partial and uncutFeature.type == "CDS":
                uncutFeature.qualifiers.pop("translation", None)
                warnings.extend(retireProteinIdentity(
                    uncutFeature, f"only part of CDS {projection.label!r} is retained", sameLocus=True,
                ))
            if preserveCdsEvidence and uncutFeature.type == "CDS" and "transl_except" in uncutFeature.qualifiers:
                uncutFeature.qualifiers[CDS_EXCEPTION_MAP] = deepcopy(uncutFeature.qualifiers["transl_except"])
        else:
            projected, partial, featureWarnings = _projectFeature(
                original, projection.label, sourceSpans, geometry,
                circularSourceLength=circularSourceLength,
                splitUnstrandedCircularJoins=splitUnstrandedCircularJoins,
                preserveAnnotationIntegrity=preserveAnnotationIntegrity,
                preserveCircularAnnotationContinuity=preserveCircularAnnotationContinuity,
                unverifiedTraversal=template.hasUnverifiedFeatureTraversal(projection),
                preserveCdsEvidence=preserveCdsEvidence,
                partialValue=partialValue,
                trackCutSplitOrigin=trackCutSplitOrigin,
                sourceOriginTag=f"{template.revisionId}:{projection.featureId}",
            )
            warnings.extend(featureWarnings)
        for partIndex, feature in enumerate(projected):
            outputFeatures.append(feature)
            mappings.append(FragmentFeatureMapping(
                makeFeatureId(projection.featureId, partIndex), projection.featureId, partial,
            ))
    output.features = outputFeatures
    return tuple(mappings), tuple(warnings)


def _mapAssemblyPart(
    part: SimpleLocation, partIndex: int, geometry: "DuplexGeometry", orientation: int,
    unrotatedOffset: int, originOffset: int, productLength: int, *, circular: bool = True,
) -> list[AnnotationPlacement]:
    occupied = {1: geometry.forwardSpan, -1: geometry.reverseSpan}.get(part.strand)
    sourceStart, sourceEnd = int(part.start), int(part.end)
    if occupied is not None:
        sourceStart = max(sourceStart, occupied.start)
        sourceEnd = min(sourceEnd, occupied.end)
    if sourceStart >= sourceEnd:
        return []
    productStrand = part.strand * orientation if part.strand in (1, -1) else part.strand
    if orientation == 1:
        unrotatedStart = unrotatedOffset + (sourceStart - geometry.forwardSpan.start)
    else:
        unrotatedStart = unrotatedOffset + (geometry.reverseSpan.end - sourceEnd)
    width = sourceEnd - sourceStart
    if not circular:
        productStart = unrotatedStart
        productEnd = unrotatedStart + width
        clippedStart = max(0, productStart)
        clippedEnd = min(productLength, productEnd)
        if clippedStart >= clippedEnd:
            return []
        leftTrim = clippedStart - productStart
        rightTrim = productEnd - clippedEnd
        if orientation == 1:
            sourceStart += leftTrim
            sourceEnd -= rightTrim
        else:
            sourceStart += rightTrim
            sourceEnd -= leftTrim
        return [AnnotationPlacement(
            partIndex, sourceStart, sourceEnd,
            SimpleLocation(clippedStart, clippedEnd, strand=productStrand),
        )]
    if width > productLength:
        # Unstranded features spanning sticky overhangs on a 1-fragment circle cannot exceed one turn.
        if orientation == 1:
            sourceEnd = sourceStart + productLength
        else:
            sourceStart = sourceEnd - productLength
        width = productLength
    productStart = (unrotatedStart - originOffset) % productLength
    if productStart + width <= productLength:
        return [AnnotationPlacement(
            partIndex, sourceStart, sourceEnd,
            SimpleLocation(productStart, productStart + width, strand=productStrand),
        )]
    firstLength = productLength - productStart
    secondLength = width - firstLength
    if orientation == 1:
        highPiece = AnnotationPlacement(
            partIndex, sourceStart, sourceStart + firstLength,
            SimpleLocation(productStart, productLength, strand=productStrand),
        )
        lowPiece = AnnotationPlacement(
            partIndex, sourceStart + firstLength, sourceEnd,
            SimpleLocation(0, secondLength, strand=productStrand),
        )
    else:
        highPiece = AnnotationPlacement(
            partIndex, sourceEnd - firstLength, sourceEnd,
            SimpleLocation(productStart, productLength, strand=productStrand),
        )
        lowPiece = AnnotationPlacement(
            partIndex, sourceStart, sourceEnd - firstLength,
            SimpleLocation(0, secondLength, strand=productStrand),
        )
    return [lowPiece, highPiece] if productStrand == -1 else [highPiece, lowPiece]


def _canCoalesceAssemblyPlacements(
    previous: AnnotationPlacement,
    current: AnnotationPlacement,
    previousLocation: SimpleLocation,
    orientation: int,
    circularSourceLength: int | None,
    unverifiedTraversal: bool,
) -> bool:
    strand = previousLocation.strand
    currLoc = current.location
    if strand not in (1, -1) or currLoc.strand != strand:
        return False
    if strand == 1:
        if int(previousLocation.end) != int(currLoc.start) or int(previousLocation.end) == 0:
            return False
    elif int(currLoc.end) != int(previousLocation.start) or int(currLoc.end) == 0:
        return False
    sourceDirection = strand * orientation
    if sourceDirection == 1:
        if previous.sourceEnd == current.sourceStart:
            return True
        return (
            not unverifiedTraversal
            and circularSourceLength is not None
            and previous.sourceEnd == circularSourceLength
            and current.sourceStart == 0
        )
    if current.sourceEnd == previous.sourceStart:
        return True
    return (
        not unverifiedTraversal
        and circularSourceLength is not None
        and current.sourceEnd == circularSourceLength
        and previous.sourceStart == 0
    )


def _coalesceAssemblyJoinLocations(
    placements: list[AnnotationPlacement],
    orientation: int,
    circularSourceLength: int | None,
    unverifiedTraversal: bool,
) -> list[SimpleLocation]:
    coalesced: list[SimpleLocation] = [placements[0].location]
    lastPlacement = placements[0]
    for current in placements[1:]:
        prevLoc = coalesced[-1]
        if _canCoalesceAssemblyPlacements(
            lastPlacement, current, prevLoc, orientation, circularSourceLength, unverifiedTraversal,
        ):
            strand = int(prevLoc.strand)
            if strand == 1:
                coalesced[-1] = SimpleLocation(int(prevLoc.start), int(current.location.end), strand=1)
            else:
                coalesced[-1] = SimpleLocation(int(current.location.start), int(prevLoc.end), strand=-1)
        else:
            coalesced.append(current.location)
        lastPlacement = current
    return coalesced


def _projectAssemblyFeature(
    feature: SeqFeature, label: str, geometry: "DuplexGeometry", orientation: int,
    unrotatedOffset: int, originOffset: int, productLength: int, *,
    unverifiedTraversal: bool, preserveCdsEvidence: bool, circular: bool = True,
    circularSourceLength: int | None = None,
) -> tuple[SeqFeature | None, bool, tuple[str, ...], tuple[AnnotationPlacement, ...]]:
    location = feature.location
    parts = exactLocalParts(location)
    if parts is None:
        return None, False, (
            f"Feature {label!r} has an unsupported location. Inspect it on the source revision.",
        ), ()

    perPart = [
        _mapAssemblyPart(
            part, partIndex, geometry, orientation, unrotatedOffset, originOffset, productLength,
            circular=circular,
        )
        for partIndex, part in enumerate(parts)
    ]
    operator = location.operator if isinstance(location, CompoundLocation) else "join"
    if shouldReverseUnstrandedJoin(parts, operator, orientation):
        perPart.reverse()
    placements = [item for group in perPart for item in group]
    if not placements:
        return None, False, (), ()

    retainedLength = sum(len(item.location) for item in placements)
    clipped = retainedLength != sum(map(len, parts))
    wasPartial = hasPartialQualifier(feature, includePcr=True, includeAssembly=True)
    partial = wasPartial or clipped

    locations = [item.location for item in placements]
    mappedLocation = locations[0] if len(locations) == 1 else CompoundLocation(locations, operator=operator)
    qualifiers = deepcopy(feature.qualifiers)
    warnings: list[str] = []
    if partial and feature.type == "CDS" and "translation" in qualifiers:
        del qualifiers["translation"]
        warnings.append(f"Removed the stale translation of partial CDS {label!r}.")

    child = SeqFeature(mappedLocation, type=feature.type, id=feature.id, qualifiers=qualifiers)
    if clipped:
        appendQualifierValues(child, PARTIAL_QUALIFIER, [_ASSEMBLY_PARTIAL])
    if preserveCdsEvidence and feature.type == "CDS":
        coding = CdsProjection(feature, placements)
        warnings.extend(coding.apply(
            child, partial=partial, unverifiedTraversal=unverifiedTraversal, label=label,
        ))
    if operator == "join" and len(locations) > 1:
        coalesced = _coalesceAssemblyJoinLocations(
            placements, orientation, circularSourceLength, unverifiedTraversal,
        )
        child.location = (
            coalesced[0] if len(coalesced) == 1 else CompoundLocation(coalesced, operator=operator)
        )
    return child, partial, tuple(dict.fromkeys(warnings)), tuple(placements)


@dataclass(slots=True)
class _ProjectedAssemblyEntry:
    feature: SeqFeature
    mapping: AssemblyFeatureMapping
    occurrenceIndex: int
    geometry: "DuplexGeometry"
    placements: tuple[AnnotationPlacement, ...]
    sourceStrand: int | None


def _qualifierTexts(value: object) -> list[str]:
    return [str(item) for item in (value if isinstance(value, (list, tuple)) else [value])]


def _compatibleQualifiers(left: dict[str, object], right: dict[str, object]) -> bool:
    leftFiltered = {k: v for k, v in left.items() if k not in _MERGE_IGNORED_QUALIFIERS}
    rightFiltered = {k: v for k, v in right.items() if k not in _MERGE_IGNORED_QUALIFIERS}
    return leftFiltered == rightFiltered


def _codonStartPhase(feature: SeqFeature) -> int | None:
    values = _qualifierTexts(feature.qualifiers.get("codon_start", ["1"]))
    if len(values) == 1 and values[0] in _VALID_CODON_STARTS:
        return int(values[0])
    return None


def _canMergeCutSplitPair(
    left: _ProjectedAssemblyEntry,
    right: _ProjectedAssemblyEntry,
    *,
    occurrenceCount: int,
    productLength: int,
    circular: bool,
) -> bool:
    if left is right:
        return False
    leftPartial = partialOperations(left.feature.qualifiers)
    rightPartial = partialOperations(right.feature.qualifiers)
    if _DIGEST_PARTIAL not in leftPartial or _DIGEST_PARTIAL not in rightPartial:
        return False
    if _ASSEMBLY_PARTIAL in leftPartial or _ASSEMBLY_PARTIAL in rightPartial:
        return False
    if CDS_REVIEW in left.feature.qualifiers or CDS_REVIEW in right.feature.qualifiers:
        return False
    if (
        (CUT_SPLIT_ORIGIN in left.feature.qualifiers or CUT_SPLIT_ORIGIN in right.feature.qualifiers)
        and left.feature.qualifiers.get(CUT_SPLIT_ORIGIN) != right.feature.qualifiers.get(CUT_SPLIT_ORIGIN)
    ):
        return False
    if left.feature.type != right.feature.type or left.feature.id != right.feature.id:
        return False
    strand = left.feature.location.strand
    if strand not in (1, -1) or right.feature.location.strand != strand:
        return False
    if left.sourceStrand not in (1, -1) or right.sourceStrand not in (1, -1):
        return False
    if not _compatibleQualifiers(left.feature.qualifiers, right.feature.qualifiers):
        return False

    if circular:
        if occurrenceCount > 1:
            expectedOcc = (left.occurrenceIndex + (1 if strand == 1 else -1)) % occurrenceCount
            if right.occurrenceIndex != expectedOcc:
                return False
        elif left.occurrenceIndex != 0 or right.occurrenceIndex != 0:
            return False
    else:
        expectedOcc = left.occurrenceIndex + (1 if strand == 1 else -1)
        if right.occurrenceIndex != expectedOcc:
            return False

    # Verify both halves touch the physical cut ends of their digested fragments.
    occLeft = left.geometry.forwardSpan if left.sourceStrand == 1 else left.geometry.reverseSpan
    leftLast = left.placements[-1]
    leftTouchedCut = (
        (leftLast.sourceEnd == occLeft.end) if left.sourceStrand == 1 else (leftLast.sourceStart == occLeft.start)
    )
    occRight = right.geometry.forwardSpan if right.sourceStrand == 1 else right.geometry.reverseSpan
    rightFirst = right.placements[0]
    rightTouchedCut = (
        (rightFirst.sourceStart == occRight.start) if right.sourceStrand == 1 else (rightFirst.sourceEnd == occRight.end)
    )
    if not (leftTouchedCut and rightTouchedCut):
        return False

    leftParts = list(left.feature.location.parts)
    rightParts = list(right.feature.location.parts)
    if strand == 1:
        bioEnd = int(leftParts[-1].end)
        bioStart = int(rightParts[0].start)
        abuts = bioEnd == bioStart or (circular and bioEnd == productLength and bioStart == 0)
    else:
        bioEnd = int(leftParts[-1].start)
        bioStart = int(rightParts[0].end)
        abuts = bioEnd == bioStart or (circular and bioEnd == 0 and bioStart == productLength)
    if not abuts:
        return False

    if left.feature.type == "CDS":
        endsL = set(_qualifierTexts(left.feature.qualifiers.get(CDS_ENDS, [])))
        endsR = set(_qualifierTexts(right.feature.qualifiers.get(CDS_ENDS, [])))
        if "3prime" not in endsL or "5prime" not in endsR:
            return False
        phaseL = _codonStartPhase(left.feature)
        phaseR = _codonStartPhase(right.feature)
        if phaseL is None or phaseR is None:
            return False
        if phaseR != 1 + (phaseL - 1 - len(left.feature)) % 3:
            return False
    return True


def _coalesceParts(parts: list[SimpleLocation], strand: int) -> list[SimpleLocation]:
    if not parts:
        return []
    coalesced: list[SimpleLocation] = [
        SimpleLocation(int(parts[0].start), int(parts[0].end), strand=strand),
    ]
    for part in parts[1:]:
        prev = coalesced[-1]
        if strand == 1 and int(prev.end) == int(part.start):
            coalesced[-1] = SimpleLocation(int(prev.start), int(part.end), strand=1)
        elif strand == -1 and int(prev.start) == int(part.end):
            coalesced[-1] = SimpleLocation(int(part.start), int(prev.end), strand=-1)
        else:
            coalesced.append(SimpleLocation(int(part.start), int(part.end), strand=strand))
    return coalesced


def _mergeCutSplitChain(chain: list[_ProjectedAssemblyEntry]) -> tuple[SeqFeature, AssemblyFeatureMapping]:
    head = chain[0]
    tail = chain[-1]
    strand = int(head.feature.location.strand)
    allParts = [part for entry in chain for part in entry.feature.location.parts]
    coalesced = _coalesceParts(allParts, strand)
    operator = head.feature.location.operator if isinstance(head.feature.location, CompoundLocation) else "join"
    mergedLocation = coalesced[0] if len(coalesced) == 1 else CompoundLocation(coalesced, operator=operator)

    qualifiers = deepcopy(head.feature.qualifiers)
    nonDigestPartial = list(dict.fromkeys(
        op
        for entry in chain
        for op in partialOperations(entry.feature.qualifiers)
        if op != _DIGEST_PARTIAL
    ))
    if head.feature.type == "CDS":
        endsHead = set(_qualifierTexts(head.feature.qualifiers.get(CDS_ENDS, [])))
        endsTail = set(_qualifierTexts(tail.feature.qualifiers.get(CDS_ENDS, [])))
        remainingEnds = [
            endTag
            for endTag in ("5prime", "3prime")
            if (endTag == "5prime" and "5prime" in endsHead) or (endTag == "3prime" and "3prime" in endsTail)
        ]
        if remainingEnds:
            qualifiers[CDS_ENDS] = remainingEnds
            qualifiers[PARTIAL_QUALIFIER] = (
                list(dict.fromkeys([*nonDigestPartial, _DIGEST_PARTIAL]))
                if nonDigestPartial
                else [_DIGEST_PARTIAL]
            )
        else:
            qualifiers.pop(CDS_ENDS, None)
            qualifiers.pop(CUT_SPLIT_ORIGIN, None)
            if nonDigestPartial:
                qualifiers[PARTIAL_QUALIFIER] = nonDigestPartial
            else:
                qualifiers.pop(PARTIAL_QUALIFIER, None)
                if "codon_start" not in qualifiers:
                    qualifiers["codon_start"] = ["1"]
    else:
        endsHead = set(_qualifierTexts(head.feature.qualifiers.get(PARTIAL_ENDS, [])))
        endsTail = set(_qualifierTexts(tail.feature.qualifiers.get(PARTIAL_ENDS, [])))
        remainingNonCdsEnds = [
            endTag
            for endTag in ("5prime", "3prime")
            if (endTag == "5prime" and "5prime" in endsHead) or (endTag == "3prime" and "3prime" in endsTail)
        ]
        if remainingNonCdsEnds:
            qualifiers[PARTIAL_ENDS] = remainingNonCdsEnds
            if nonDigestPartial or _DIGEST_PARTIAL in partialOperations(head.feature.qualifiers):
                qualifiers[PARTIAL_QUALIFIER] = (
                    list(dict.fromkeys([*nonDigestPartial, _DIGEST_PARTIAL]))
                    if nonDigestPartial
                    else [_DIGEST_PARTIAL]
                )
        else:
            qualifiers.pop(PARTIAL_ENDS, None)
            qualifiers.pop(CUT_SPLIT_ORIGIN, None)
            if nonDigestPartial:
                qualifiers[PARTIAL_QUALIFIER] = nonDigestPartial
            else:
                qualifiers.pop(PARTIAL_QUALIFIER, None)

    partialFlag = bool(qualifiers.get(PARTIAL_QUALIFIER)) or bool(qualifiers.get(CDS_ENDS))
    mergedFeature = SeqFeature(
        mergedLocation, type=head.feature.type, id=head.feature.id, qualifiers=qualifiers,
    )
    mergedMapping = replace(head.mapping, partial=partialFlag)
    return mergedFeature, mergedMapping


def _rejoinCutSplitEntries(
    entries: list[_ProjectedAssemblyEntry],
    *,
    occurrenceCount: int,
    productLength: int,
    circular: bool,
) -> tuple[list[SeqFeature], list[AssemblyFeatureMapping]]:
    count = len(entries)
    if count < 2:
        return [e.feature for e in entries], [e.mapping for e in entries]

    nextEdge: dict[int, int] = {}
    prevEdge: dict[int, int] = {}
    ambiguousPrev: set[int] = set()
    for i in range(count):
        candidates = [
            j
            for j in range(count)
            if j != i
            and _canMergeCutSplitPair(
                entries[i],
                entries[j],
                occurrenceCount=occurrenceCount,
                productLength=productLength,
                circular=circular,
            )
        ]
        if len(candidates) == 1:
            j = candidates[0]
            if j in prevEdge:
                ambiguousPrev.add(j)
            else:
                nextEdge[i] = j
                prevEdge[j] = i

    for j in ambiguousPrev:
        i = prevEdge.pop(j)
        nextEdge.pop(i, None)

    consumed: set[int] = set()
    mergedFeatures: list[SeqFeature] = []
    mergedMappings: list[AssemblyFeatureMapping] = []
    for idx in range(count):
        if idx in consumed or idx in prevEdge:
            continue
        chainIndices = [idx]
        consumed.add(idx)
        cursor = idx
        while cursor in nextEdge and nextEdge[cursor] not in consumed:
            nxt = nextEdge[cursor]
            chainIndices.append(nxt)
            consumed.add(nxt)
            cursor = nxt
        if len(chainIndices) == 1:
            mergedFeatures.append(entries[idx].feature)
            mergedMappings.append(entries[idx].mapping)
        else:
            feat, mapping = _mergeCutSplitChain([entries[i] for i in chainIndices])
            mergedFeatures.append(feat)
            mergedMappings.append(mapping)

    # Handle any closed cycle cleanly by breaking at its lowest index.
    for idx in range(count):
        if idx in consumed:
            continue
        chainIndices = [idx]
        consumed.add(idx)
        cursor = idx
        while cursor in nextEdge and nextEdge[cursor] not in consumed:
            nxt = nextEdge[cursor]
            chainIndices.append(nxt)
            consumed.add(nxt)
            cursor = nxt
        feat, mapping = _mergeCutSplitChain([entries[i] for i in chainIndices])
        mergedFeatures.append(feat)
        mergedMappings.append(mapping)
    return mergedFeatures, mergedMappings


def mapAssemblyAnnotations(
    placements: tuple[AssemblyOccurrencePlacement, ...],
    output: SeqRecord,
    *,
    productLength: int,
    originOffset: int,
    makeFeatureId: Callable[[str, str, int], str],
    preserveCdsEvidence: bool = True,
    circular: bool = True,
    rejoinCutSplitFeatures: bool = False,
) -> tuple[tuple[AssemblyFeatureMapping, ...], tuple[str, ...]]:
    """Project annotations from ordered circular or linear assembly occurrences onto the product.

    Stranded features follow their physical strand on each occurrence and flip
    strand when the occurrence is placed in reverse orientation. In circular mode,
    features that cross the rotated origin are represented as ordered compound
    joins without marking them partial. Features clipped at a physical strand
    boundary receive ``vibegene_partial="assembly"`` and retire stale CDS evidence.
    When ``rejoinCutSplitFeatures`` is enabled, contiguous digest-split halves of
    the same feature rejoined across an assembly junction are coalesced seamlessly.
    """
    if circular:
        if productLength <= 0 or not 0 <= originOffset < productLength:
            raise ValueError("Assembly annotation projection requires valid circular bounds.")
    elif productLength <= 0 or originOffset != 0:
        raise ValueError("Assembly annotation projection requires valid linear bounds.")
    projectedEntries: list[_ProjectedAssemblyEntry] = []
    warnings: list[str] = []
    metadataWarned = False
    for occIndex, placement in enumerate(placements):
        revision = placement.inputRevision
        geometry = revision.duplexGeometry
        if geometry is None:
            raise ValueError("Assembly annotation projection requires input duplex geometry.")
        if placement.orientation not in (1, -1):
            raise ValueError("Assembly occurrence orientation must be +1 or -1.")
        source = revision.toSeqRecord(
            preserveTraversalEvidence=True,
            resolveSnapgeneDirection="recorded" if preserveCdsEvidence else False,
        )
        if not metadataWarned and hasSourceMetadata(source):
            warnings.append("Record annotations and cross-references remain on the assembly inputs.")
            metadataWarned = True
        for projection, sourceFeature in zip(revision.features, source.features, strict=True):
            original = (
                protectProductException(sourceFeature)
                if preserveCdsEvidence and revision.outputReference is not None
                else sourceFeature
            )
            child, partial, featureWarnings, featurePlacements = _projectAssemblyFeature(
                original, projection.label, geometry, placement.orientation,
                placement.unrotatedOffset, originOffset, productLength,
                unverifiedTraversal=revision.hasUnverifiedFeatureTraversal(projection),
                preserveCdsEvidence=preserveCdsEvidence,
                circular=circular,
                circularSourceLength=len(revision) if revision.topology == "circular" else None,
            )
            warnings.extend(featureWarnings)
            if child is None:
                continue
            mapping = AssemblyFeatureMapping(
                makeFeatureId(placement.occurrenceId, projection.featureId, 0),
                placement.occurrenceId,
                revision.revisionId,
                projection.featureId,
                partial,
            )
            projectedEntries.append(_ProjectedAssemblyEntry(
                feature=child,
                mapping=mapping,
                occurrenceIndex=occIndex,
                geometry=geometry,
                placements=featurePlacements,
                sourceStrand=original.location.strand,
            ))
    if rejoinCutSplitFeatures:
        outputFeatures, mappings = _rejoinCutSplitEntries(
            projectedEntries,
            occurrenceCount=len(placements),
            productLength=productLength,
            circular=circular,
        )
    else:
        outputFeatures = [entry.feature for entry in projectedEntries]
        mappings = [entry.mapping for entry in projectedEntries]
    output.features = outputFeatures
    return tuple(mappings), tuple(dict.fromkeys(warnings))
