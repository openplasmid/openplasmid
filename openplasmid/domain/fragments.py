"""Physical, complementary DNA products and their ordered source coordinates."""

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from itertools import pairwise
import json
from typing import Literal
from uuid import NAMESPACE_URL, uuid5

from Bio.Seq import Seq, reverse_complement
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.fragment_annotations import (
    FragmentFeatureMapping,
    exactLocalParts,
    mapDigestAnnotations,
)
from openplasmid.domain.geometry import (
    DuplexGeometry,
    EndKind,
    FivePrimeChemistry,
    FragmentEnd,
    FragmentSpan,
    FragmentTopology,
    ThreePrimeChemistry,
    UnsupportedFragmentGeometry,
    endForSpans,
)
from openplasmid.domain.provenance import OutputReference
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.domain.validation import isValidIdentity


__all__ = [
    "DNAFragment",
    "DuplexGeometry",
    "EndKind",
    "FivePrimeChemistry",
    "FragmentEnd",
    "FragmentSpan",
    "FragmentTopology",
    "MAX_DIGEST_FRAGMENTS",
    "ThreePrimeChemistry",
    "UnsupportedFragmentGeometry",
    "buildDigestFragments",
    "endForSpans",
    "validateDigestFragmentGeometry",
]


MAX_DIGEST_FRAGMENTS = 4_096


@dataclass(frozen=True, slots=True)
class DNAFragment:
    """A digest output keyed within its run and bound to a candidate revision.

    Source spans follow the aligned product reference in order. On an opened
    circle, source positions in staggered ends may contribute to both termini.
    """

    operationId: str
    outputKey: str
    sourceRevisionId: str
    sourceSpans: tuple[FragmentSpan, ...]
    revision: SequenceRevision
    warnings: tuple[str, ...] = ()
    featureMappings: tuple[FragmentFeatureMapping, ...] = ()

    def __post_init__(self) -> None:
        if any(not isValidIdentity(value) for value in (
            self.operationId, self.outputKey, self.sourceRevisionId,
        )):
            raise ValueError("A DNA fragment requires operation, output and source identities.")
        if (type(self.sourceSpans) is not tuple or not self.sourceSpans
                or any(not isinstance(span, FragmentSpan) for span in self.sourceSpans)):
            raise ValueError("A DNA fragment requires ordered nonempty source spans.")
        if sum(map(len, self.sourceSpans)) != len(self.revision):
            raise ValueError("The source spans must account for all aligned reference columns.")
        if self.revision.moleculeType != "DNA" or self.revision.duplexGeometry is None:
            raise ValueError("A DNA fragment requires a DNA revision with duplex geometry.")
        if self.revision.outputReference != OutputReference(self.operationId, self.outputKey):
            raise ValueError("The candidate revision must identify this operation output.")
        if (type(self.warnings) is not tuple
                or any(type(warning) is not str for warning in self.warnings)):
            raise ValueError("Fragment warnings must be an immutable tuple of strings.")
        if (type(self.featureMappings) is not tuple
                or any(not isinstance(mapping, FragmentFeatureMapping)
                       for mapping in self.featureMappings)
                or tuple(mapping.featureId for mapping in self.featureMappings)
                != tuple(feature.featureId for feature in self.revision.features)):
            raise ValueError("Feature mappings must account for each candidate feature in order.")

    @property
    def geometry(self) -> DuplexGeometry:
        """Return the geometry recorded in the candidate revision."""
        return self.revision.duplexGeometry

    @property
    def topology(self) -> FragmentTopology:
        return self.revision.topology

    @property
    def referenceSequence(self) -> str:
        """Return the full aligned reference in forward 5′→3′ orientation."""
        return self.revision.sequence

    @property
    def forwardSpan(self) -> FragmentSpan:
        return self.geometry.forwardSpan

    @property
    def reverseSpan(self) -> FragmentSpan:
        return self.geometry.reverseSpan

    @property
    def forwardSequence(self) -> str:
        """Return only the physical forward strand in 5′→3′ order."""
        return self.referenceSequence[self.forwardSpan.start:self.forwardSpan.end]

    @property
    def reverseSequence(self) -> str:
        """Return only the physical reverse strand in its own 5′→3′ order."""
        bases = self.referenceSequence[self.reverseSpan.start:self.reverseSpan.end]
        return reverse_complement(bases)

    @property
    def leftEnd(self) -> FragmentEnd | None:
        return self.geometry.leftEnd

    @property
    def rightEnd(self) -> FragmentEnd | None:
        return self.geometry.rightEnd

    @property
    def referenceLength(self) -> int:
        return len(self.revision)

    @property
    def forwardLength(self) -> int:
        return len(self.forwardSpan)

    @property
    def reverseLength(self) -> int:
        return len(self.reverseSpan)

    @property
    def pairedLength(self) -> int:
        return len(self.geometry.pairedSpan)

    @property
    def sourceOriginOffsets(self) -> tuple[int, ...]:
        """Return all product reference indices corresponding to source index zero."""
        origins = []
        offset = 0
        for span in self.sourceSpans:
            if span.start == 0:
                origins.append(offset)
            offset += len(span)
        return tuple(origins)


def _sourceSpans(
    start: int, end: int, length: int, *, isCircular: bool,
) -> tuple[FragmentSpan, ...]:
    if not isCircular:
        return (FragmentSpan(start, end),)
    spans = []
    while start < end:
        normalized = start % length
        spanLength = min(end - start, length - normalized)
        spans.append(FragmentSpan(normalized, normalized + spanLength))
        start += spanLength
    return tuple(spans)


def _derivedId(*parts: str) -> str:
    return str(uuid5(NAMESPACE_URL, json.dumps(["vibegene.digest", *parts], ensure_ascii=True)))


def _createFragment(
    template: SequenceRevision, source: SeqRecord, operationId: str, ordinal: int,
    sourceSpans: tuple[FragmentSpan, ...], reference: str, geometry: DuplexGeometry, *,
    splitUnstrandedCircularJoins: bool, preserveAnnotationIntegrity: bool,
    preserveCircularAnnotationContinuity: bool, preserveCdsEvidence: bool,
    isUncut: bool = False, featurePairs: Sequence[tuple[object, object]] | None = None,
    propagateMethylation: bool = False, trackCutSplitOrigin: bool = False,
) -> DNAFragment:
    outputKey = f"fragment-{ordinal}"
    recordId = _derivedId(operationId, outputKey, "record")
    if isUncut:
        record = source
        if template.moleculeDeclaration is None:
            del record.annotations["molecule_type"]
    else:
        record = SeqRecord(
            Seq(reference), id=outputKey, name=f"Fragment {ordinal}",
            description=f"Restriction fragment of {template.name}",
            annotations={"molecule_type": "ds-DNA", "topology": "linear"},
        )
    featureMappings, warnings = mapDigestAnnotations(
        template, record, sourceSpans, geometry, isUncut=isUncut, sourceRecord=source,
        splitUnstrandedCircularJoins=splitUnstrandedCircularJoins,
        preserveAnnotationIntegrity=preserveAnnotationIntegrity,
        preserveCdsEvidence=preserveCdsEvidence,
        preserveCircularAnnotationContinuity=preserveCircularAnnotationContinuity,
        featurePairs=featurePairs,
        trackCutSplitOrigin=trackCutSplitOrigin,
        makeFeatureId=lambda sourceId, part: _derivedId(recordId, "feature", sourceId, str(part)),
    )
    revision = SequenceRevision.fromStoredRecord(
        record, moleculeType="DNA", recordId=recordId,
        revisionId=_derivedId(operationId, outputKey, "revision"),
        featureIds=tuple(mapping.featureId for mapping in featureMappings),
        duplexGeometry=geometry, outputReference=OutputReference(operationId, outputKey),
        methylation=template.methylation if propagateMethylation else None,
    )
    return DNAFragment(
        operationId, outputKey, template.revisionId, sourceSpans, revision,
        warnings, featureMappings,
    )


def _digestSourceGeometry(template: SequenceRevision) -> DuplexGeometry:
    if template.moleculeType != "DNA" or template.topology not in ("linear", "circular"):
        raise UnsupportedFragmentGeometry("A fragment template must be DNA with explicit topology.")
    if template.duplexGeometry is not None:
        return template.duplexGeometry
    wholeSpan = FragmentSpan(0, len(template))
    terminal = None if template.topology == "circular" else FragmentEnd("unknown")
    return DuplexGeometry(wholeSpan, wholeSpan, terminal, terminal)


def _supportedBoundaries(
    template: SequenceRevision, sourceGeometry: DuplexGeometry,
    cuts: tuple[tuple[int, int], ...],
) -> tuple[tuple[tuple[int, int], bool], ...]:
    circular = template.topology == "circular"
    paired = sourceGeometry.pairedSpan
    for forward, reverse in cuts:
        if type(forward) is not int or type(reverse) is not int:
            raise UnsupportedFragmentGeometry("Strand cuts must use integer interbase coordinates.")
        if circular:
            if not 0 <= forward < len(template) or abs(reverse - forward) >= len(template):
                raise UnsupportedFragmentGeometry("Circular cuts must fit within one template turn.")
        elif not paired.start <= min(forward, reverse) <= max(forward, reverse) <= paired.end:
            raise UnsupportedFragmentGeometry("A strand cut lies outside the paired template.")
    boundaries = tuple((cut, True) for cut in sorted(cuts))
    if circular and cuts:
        forward, reverse = boundaries[0][0]
        boundaries = (*boundaries, ((forward + len(template), reverse + len(template)), True))
    else:
        forward, reverse = sourceGeometry.forwardSpan, sourceGeometry.reverseSpan
        boundaries = (
            ((forward.start, reverse.start), False), *boundaries, ((forward.end, reverse.end), False),
        )
    if len(boundaries) - 1 > MAX_DIGEST_FRAGMENTS:
        raise UnsupportedFragmentGeometry(
            f"Digest exceeds the {MAX_DIGEST_FRAGMENTS:,}-fragment limit."
        )
    for (left, _), (right, _) in pairwise(boundaries):
        if max(left) >= min(right):
            raise UnsupportedFragmentGeometry(
                "Overlapping strand cuts or a terminal cut leave a product without paired bases."
            )
    return boundaries


def validateDigestFragmentGeometry(
    template: SequenceRevision, cuts: tuple[tuple[int, int], ...],
) -> None:
    """Raise UnsupportedFragmentGeometry if paired boundaries cannot partition the duplex.

    Cuts are interbase forward and reverse coordinates. On a circle, the forward
    cut is normalized and the reverse cut retains its signed stagger. Validation
    uses only the template topology and strand spans.
    """
    _supportedBoundaries(template, _digestSourceGeometry(template), cuts)


def digestFragmentLengths(
    template: SequenceRevision, cuts: tuple[tuple[int, int], ...],
    *, metric: Literal["reference", "forward"] = "reference",
) -> tuple[int, ...]:
    """Return ordered linear fragment lengths for distinct paired breaks.

    Matches :func:`buildDigestFragments` fragment ``referenceLength`` (default)
    or ``forwardLength`` (``metric="forward"``) without constructing ``SeqRecord``
    objects or projecting annotations.
    """
    if metric not in ("reference", "forward"):
        raise ValueError(f"Unsupported fragment length metric: {metric!r}.")
    sourceGeometry = _digestSourceGeometry(template)
    boundaries = _supportedBoundaries(template, sourceGeometry, cuts)
    if not cuts:
        return (len(sourceGeometry.forwardSpan),) if metric == "forward" else (len(template),)
    if metric == "forward":
        return tuple(
            forwardEnd - forwardStart
            for ((forwardStart, _), _), ((forwardEnd, _), _) in pairwise(boundaries)
        )
    return tuple(
        max(forwardEnd, reverseEnd) - min(forwardStart, reverseStart)
        for ((forwardStart, reverseStart), _), ((forwardEnd, reverseEnd), _) in pairwise(boundaries)
    )


def _indexTemplateFeatures(
    template: SequenceRevision, source: SeqRecord,
) -> tuple[
    tuple[tuple[object, object], ...],
    int,
    int,
    list[int],
    list[int],
    list[list[int]],
]:
    entries = tuple(zip(template.features, source.features, strict=True))
    sequenceLength = len(template)
    numBins = min(4096, max(1, sequenceLength))
    binWidth = (sequenceLength + numBins - 1) // numBins
    alwaysIndices: list[int] = []
    globalIndices: list[int] = []
    bins: list[list[int]] = [[] for _ in range(numBins)]
    globalThreshold = max(4, numBins // 4)
    for index, (_projection, original) in enumerate(entries):
        parts = exactLocalParts(original.location)
        if parts is None:
            alwaysIndices.append(index)
            continue
        fMin = min(int(part.start) for part in parts)
        fMax = max(int(part.end) for part in parts)
        firstBin = max(0, min(numBins - 1, fMin // binWidth))
        lastBin = max(0, min(numBins - 1, (max(fMin + 1, fMax) - 1) // binWidth))
        if lastBin - firstBin + 1 > globalThreshold:
            globalIndices.append(index)
        else:
            for binIndex in range(firstBin, lastBin + 1):
                bins[binIndex].append(index)
    return entries, numBins, binWidth, alwaysIndices, globalIndices, bins


def _candidateFeaturePairs(
    indexData: tuple[tuple[tuple[object, object], ...], int, int, list[int], list[int], list[list[int]]],
    sourceSpans: tuple[FragmentSpan, ...],
) -> tuple[tuple[object, object], ...]:
    entries, numBins, binWidth, alwaysIndices, globalIndices, bins = indexData
    if not entries:
        return ()
    candidateIndices = set(alwaysIndices)
    candidateIndices.update(globalIndices)
    for span in sourceSpans:
        firstBin = max(0, min(numBins - 1, span.start // binWidth))
        lastBin = max(0, min(numBins - 1, (max(span.start + 1, span.end) - 1) // binWidth))
        for binIndex in range(firstBin, lastBin + 1):
            candidateIndices.update(bins[binIndex])
    if len(candidateIndices) == len(entries):
        return entries
    return tuple(entries[idx] for idx in sorted(candidateIndices))


def buildDigestFragments(
    template: SequenceRevision, cuts: tuple[tuple[int, int], ...], *, operationId: str,
    splitUnstrandedCircularJoins: bool = True, preserveTraversalEvidence: bool = True,
    preserveAnnotationIntegrity: bool = True,
    preserveCircularAnnotationContinuity: bool = True, preserveCdsEvidence: bool = True,
    propagateMethylation: bool = False,
    trackCutSplitOrigin: bool = False,
    isCanceled: Callable[[], bool] | None = None,
    cancelError: type[Exception] = RuntimeError,
) -> tuple[DNAFragment, ...]:
    """Build ordered complementary duplex products from distinct paired breaks.

    The caller supplies conventional pairs of interbase cuts up to one stagger
    per break. A circular pair uses a forward boundary normalized to [0, N)
    and a reverse boundary with the signed stagger preserved on the same turn.
    Source termini retain their geometry and chemistry when known. New cleavage
    ends use the idealized 5′ phosphate and 3′ hydroxyl chemistry of the digest.
    Disabling unstranded join splitting preserves engine 1 annotation projection.
    Engines 1 and 2 copied annotations without adding SnapGene traversal evidence.
    Engine 4 preserves inherited PCR partiality and uses physical adjacency for uncertain joins.
    Engine 5 distinguishes cuts within a circular join from an intact overlap.

    Raises:
        UnsupportedFragmentGeometry: Substrate or overlapping/tied cuts would
            require invalid fragments, internal gaps or unpaired-only products.
    """
    sourceGeometry = _digestSourceGeometry(template)
    boundaries = _supportedBoundaries(template, sourceGeometry, cuts)
    isCircular = template.topology == "circular"
    sequence = template.sequence
    source = template.toSeqRecord(
        preserveTraversalEvidence=preserveTraversalEvidence,
        resolveSnapgeneDirection="recorded" if preserveCdsEvidence else False,
    )
    if not cuts:
        return (_createFragment(
            template, source, operationId, 1, (FragmentSpan(0, len(template)),),
            sequence, sourceGeometry,
            splitUnstrandedCircularJoins=splitUnstrandedCircularJoins,
            preserveAnnotationIntegrity=preserveAnnotationIntegrity,
            preserveCdsEvidence=preserveCdsEvidence,
            preserveCircularAnnotationContinuity=preserveCircularAnnotationContinuity, isUncut=True,
            propagateMethylation=propagateMethylation,
            trackCutSplitOrigin=trackCutSplitOrigin,
        ),)

    featureIndex = _indexTemplateFeatures(template, source)
    products = []
    for ordinal, (left, right) in enumerate(pairwise(boundaries), start=1):
        if ordinal % 32 == 1 and isCanceled is not None and isCanceled():
            raise cancelError("Restriction digest canceled.")
        (forwardStart, reverseStart), leftIsCut = left
        (forwardEnd, reverseEnd), rightIsCut = right
        start, end = min(forwardStart, reverseStart), max(forwardEnd, reverseEnd)
        sourceSpans = _sourceSpans(start, end, len(template), isCircular=isCircular)
        reference = "".join(sequence[span.start:span.end] for span in sourceSpans)
        forward = FragmentSpan(forwardStart - start, forwardEnd - start)
        reverse = FragmentSpan(reverseStart - start, reverseEnd - start)
        geometry = DuplexGeometry(
            forward, reverse,
            endForSpans(reference, forward, reverse, isLeft=True)
            if leftIsCut else sourceGeometry.leftEnd,
            endForSpans(reference, forward, reverse, isLeft=False)
            if rightIsCut else sourceGeometry.rightEnd,
        )
        candidatePairs = _candidateFeaturePairs(featureIndex, sourceSpans)
        products.append(_createFragment(
            template, source, operationId, ordinal, sourceSpans, reference, geometry,
            splitUnstrandedCircularJoins=splitUnstrandedCircularJoins,
            preserveAnnotationIntegrity=preserveAnnotationIntegrity,
            preserveCdsEvidence=preserveCdsEvidence,
            preserveCircularAnnotationContinuity=preserveCircularAnnotationContinuity,
            featurePairs=candidatePairs,
            propagateMethylation=propagateMethylation,
            trackCutSplitOrigin=trackCutSplitOrigin,
        ))
    return tuple(products)
