"""Align two sequences and map the alignment columns to their source coordinates."""

from bisect import bisect_left
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor, wait
from dataclasses import astuple, dataclass, replace
from functools import lru_cache
from itertools import pairwise
import json
from math import isfinite
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
from time import monotonic
from typing import Literal
from urllib.parse import quote

from Bio import __version__ as BIOPYTHON_VERSION
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Data import CodonTable, IUPACData
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.cds_annotations import PARTIAL_QUALIFIER
from openplasmid.domain.coordinates import SelectionSegment, SequenceSelection
from openplasmid.domain.features import SequenceFeature
from openplasmid.domain.fragments import DuplexGeometry
from openplasmid.domain.sequence import UNVERIFIED_TRAVERSAL_WARNING, MoleculeType, SequenceRevision
from openplasmid.operations.conversion import (
    cdsOccupancyProblem, cdsTranslationSettings, extractSegmentsSequence, reverseComplementBases,
)
from openplasmid.runtime import isCompiledBundle


MAX_ALIGNMENT_CELLS = 64_000_000
MAX_ALIGNMENT_INPUT_LENGTH = 50_000
PAIRWISE_ALIGNMENT_TIMEOUT_SECONDS = 30
ALIGNMENT_ENGINE_VERSION = f"Biopython {BIOPYTHON_VERSION} / first traceback v1"
PROTEIN_SUBSTITUTION_MATRIX = "BLOSUM62"

# Larger cancellable calls isolate the native score matrix so cancellation can stop it.
_INLINE_CELLS = 250_000
_FEATURE_TYPES = frozenset(("gene", "cds", "orf", "rep_origin"))
_CANCEL_CHECK_COLUMNS = 512
_SCORE_SCALE = 1000
_ANCHOR_TRIM = 4
_ANCHOR_TRIM_MIN_LEN = 16
_DNA_ANCHOR_KS = (15, 11)
_PROTEIN_ANCHOR_KS = (6,)
_MAX_WINDOW_KMER_OCCURRENCES = 8
_DIAGONAL_BIN_WIDTH = 256
_CIRCULAR_BIN_WIDTH = 64
_CIRCULAR_HEAD_BASES = 120
_CIRCULAR_REFINE_PAD = 512
_LOCAL_FLANK_BASES = 256
_FIT_FLANK_PAD = 512

AlignmentMode = Literal["global", "local", "fit"]
AlignmentFrame = Literal["source", "off", -3, -2, -1, 1, 2, 3]
DifferenceKind = Literal["substitution", "insertion", "deletion"]
CodonEffect = Literal["unchanged", "synonymous", "changed", "unpaired", "unknown"]
_Path = tuple[tuple[int, int], ...]
_PathResult = tuple[float, str, _Path]


class AlignmentCanceled(Exception):
    """The caller canceled the comparison before accepting a result."""


@dataclass(frozen=True, slots=True)
class AlignmentSettings:
    """Explicit substitution and affine gap scores for a pairwise comparison.

    Scores support up to three decimal places. A gap of length k scores
    openGapScore + (k - 1) × extendGapScore. Equal open and extend scores
    request a linear gap penalty. Match and mismatch scores apply to exact
    nucleotide symbols. Proteins use the recorded substitution matrix.
    Fit mode allows free reference flanks while aligning the entire query.
    """

    mode: AlignmentMode = "global"
    matchScore: float = 2
    mismatchScore: float = -1
    openGapScore: float = -4
    extendGapScore: float = -1
    circular: bool = False

    def __post_init__(self) -> None:
        if self.mode not in ("global", "local", "fit"):
            raise ValueError("Choose global, local or query placement alignment.")
        if type(self.circular) is not bool:
            raise ValueError("Circular alignment flag must be a boolean.")
        scores = self.matchScore, self.mismatchScore, self.openGapScore, self.extendGapScore
        if any(
            type(score) not in (int, float) or abs(score) > 1000 or not isfinite(score)
            for score in scores
        ):
            raise ValueError("Alignment scores must be finite numbers from −1000 to 1000.")
        if self.matchScore < 0 or any(score > 0 for score in scores[1:]):
            raise ValueError(
                "Use a nonnegative match score and nonpositive mismatch and gap scores."
            )
        if any(round(score * _SCORE_SCALE) / _SCORE_SCALE != score for score in scores):
            raise ValueError("Use at most three decimal places for alignment scores.")


@dataclass(frozen=True, slots=True)
class AlignmentInput:
    """An oriented region from one revision, created by alignmentInput."""

    recordId: str
    revisionId: str
    name: str
    sourceLength: int
    topology: Literal["linear", "circular"] | None
    selection: SequenceSelection
    featureLabel: str | None
    sequence: str
    reverseComplement: bool
    codingOffset: int | None
    moleculeType: MoleculeType = "DNA"
    sourceTranslationTable: int | None = 1
    sourceTranslationProblem: str | None = None

    sourceFeatureType: str | None = None
    phaseDeclared: bool = False
    tableDeclared: bool = False
    geometry: DuplexGeometry | None = None

    def frameDescription(self, frame: AlignmentFrame) -> str:
        """Describe the frame and code used for this oriented row."""
        table = self.translationTable(frame)
        if table is None:
            return self.sourceTranslationProblem or "Translation unavailable."
        if frame != "source":
            return f"User-selected explicit frame {frame:+d} · Genetic code {table}"
        if self.sourceFeatureType == "cds":
            phase = "annotated" if self.phaseDeclared else "default"
            code = "annotated" if self.tableDeclared else "default"
            return f"CDS codon_start {self.codingOffset + 1} ({phase}) · Genetic code {table} ({code})"
        region = {"orf": "ORF", "gene": "Gene"}.get(self.sourceFeatureType, "Whole record")
        return f"{region} · assumed +1 · Genetic code {table}"

    def translationTable(self, frame: AlignmentFrame) -> int | None:
        """Return the effective NCBI code for this row and frame."""
        if self.moleculeType == "protein" or frame == "off":
            return None
        return self.sourceTranslationTable if frame == "source" else 1

    @property
    def strand(self) -> int:
        """Return the stored-coordinate traversal direction, forward for a protein."""
        return -1 if self.selection.strand == -1 else 1

    def __len__(self) -> int:
        return len(self.sequence)


@dataclass(frozen=True, slots=True)
class AlignmentColumn:
    """Stored zero-based symbol positions and gap-side boundaries.

    Each residue or base has a position and an empty boundary tuple. A gap
    has no position and typically one boundary. At a discontinuous feature
    join it has two boundaries, ordered from the preceding to following part.
    """

    referencePosition: int | None
    queryPosition: int | None
    referenceBoundary: tuple[int, ...]
    queryBoundary: tuple[int, ...]


@dataclass(frozen=True, slots=True)
class AlignmentDifference:
    """A contiguous difference of one kind over half-open alignment columns."""

    kind: DifferenceKind
    start: int
    end: int


@dataclass(frozen=True, slots=True)
class AlignmentResult:
    """The aligned reference and query, score, and mappings to their source coordinates.

    Spans are zero-based, half-open offsets within each oriented input.
    """

    reference: AlignmentInput
    query: AlignmentInput
    settings: AlignmentSettings
    score: float
    algorithm: str
    referenceAligned: str
    queryAligned: str
    referenceSpan: SelectionSegment
    querySpan: SelectionSegment
    columns: tuple[AlignmentColumn, ...]
    differences: tuple[AlignmentDifference, ...]
    pairedLength: int
    matches: int
    engineVersion: str = ALIGNMENT_ENGINE_VERSION
    substitutionMatrix: str | None = None

    @property
    def alignedLength(self) -> int:
        """Return alignment columns, including mismatch and gap columns."""
        return len(self.columns)

    @property
    def gapColumns(self) -> int:
        """Count columns containing a gap in either input."""
        return self.alignedLength - self.pairedLength

    @property
    def identity(self) -> float | None:
        """Return percent exact symbol matches among paired positions, if any."""
        return 100 * self.matches / self.pairedLength if self.pairedLength else None

    @property
    def referenceCoverage(self) -> float:
        """Return paired positions as a percentage of the selected reference length."""
        return 100 * self.pairedLength / len(self.reference)

    @property
    def referenceIntervals(self) -> tuple[SelectionSegment, ...]:
        """Map the aligned reference span to stored intervals in traversal order."""
        start, end = self.referenceSpan
        intervals = []
        offset = 0
        for lower, upper in self.reference.selection.segments:
            length = upper - lower
            left, right = max(0, start - offset), min(length, end - offset)
            if left < right:
                if self.reference.strand == -1:
                    intervals.append((upper - right, upper - left))
                else:
                    intervals.append((lower + left, lower + right))
            offset += length
        return tuple(intervals)

    @property
    def hasRepeatedExactPlacement(self) -> bool:
        """Detect another exact copy of a query placed end to end."""
        if self.settings.mode != "fit" or self.matches != len(self.query) or self.gapColumns:
            return False
        reference, query = self.reference.sequence, self.query.sequence
        return reference.find(query, reference.find(query) + 1) >= 0


@dataclass(frozen=True, slots=True)
class AlignmentCodon:
    """A codon, its possible residues (including stop), alignment columns and source positions."""

    aminoAcid: str
    triplet: str
    footprint: tuple[int, int, int]
    sourcePositions: tuple[int, int, int]
    effect: CodonEffect = "unpaired"
    assignments: frozenset[str] = frozenset()


@dataclass(frozen=True, slots=True)
class ResolvedAlignmentFrame:
    """Resolved reading frame, coding offset, genetic code, and provenance for one row."""

    tableId: int | None
    codingOffset: int | None
    reverse: bool
    anchoredToReference: bool = False
    inheritedTable: bool = False
    problem: str | None = None
    description: str = ""


def _featureSegments(feature: SequenceFeature) -> tuple[SelectionSegment, ...]:
    if (
        feature.type.casefold() not in _FEATURE_TYPES
        or feature.strand not in (-1, 1)
        or feature.operator not in (None, "join")
    ):
        return ()
    segments = []
    for part in feature.parts:
        if (
            not part.isSelectable or part.start is None or part.end is None
            or part.strand != feature.strand
        ):
            return ()
        segments.append((part.start, part.end))
    return tuple(segments)


def alignmentFeatures(revision: SequenceRevision) -> tuple[SequenceFeature, ...]:
    """List exact local genes, CDSs, ORFs and replication origins with a known strand."""
    if revision.moleculeType == "protein":
        return ()
    return tuple(
        feature for feature in revision.features
        if _featureSegments(feature) and not revision.hasUnverifiedFeatureTraversal(feature)
    )


def _resolveFeatureAlignmentConfig(
    revision: SequenceRevision, feature: SequenceFeature,
) -> tuple[tuple[SelectionSegment, ...], int, int | None, int | None, str | None]:
    """Validate and derive segments, strand, and translation settings for a feature input."""
    if revision.hasUnverifiedFeatureTraversal(feature):
        raise ValueError(
            f"{UNVERIFIED_TRAVERSAL_WARNING} Choose the whole record or another region."
        )
    segments = _featureSegments(feature)
    if not segments or feature.strand not in (-1, 1):
        raise ValueError("Choose an exact gene, CDS, ORF or replication origin with one known strand.")
    strand = feature.strand
    featureType = feature.type.casefold()
    if featureType == "rep_origin":
        return segments, strand, None, None, "Replication origins have no annotated coding frame."
    if featureType == "cds":
        settings = cdsTranslationSettings(dict(feature.qualifiers))
        problem = settings.problem or cdsOccupancyProblem(revision, feature, strand)
        if problem is None and feature.hasQualifier(PARTIAL_QUALIFIER):
            problem = "Only part of this feature was retained."
        sourceTable = settings.tableId if problem is None else None
        codingOffset = settings.codonStart - 1 if sourceTable is not None else None
        return segments, strand, codingOffset, sourceTable, problem
    if feature.hasQualifier(PARTIAL_QUALIFIER):
        return segments, strand, None, None, "Only part of this feature was retained."
    return segments, strand, 0, 1, None


def alignmentInput(
    revision: SequenceRevision,
    featureId: str | None = None,
    reverseComplement: bool = False,
    *,
    checkProteinMatrix: bool = True,
) -> AlignmentInput:
    """Capture the selected input without modifying its sequence or features.

    A whole record uses its stored origin. A feature follows its ordered
    location parts and annotated strand. Reverse complementation flips the
    complete nucleotide selection, including the traversal order of joined
    parts. Proteins use whole records in stored order. The pairwise workflow
    checks BLOSUM62 here. Other engines can validate their own alphabet.

    Raises:
        KeyError: The selected feature is absent from this exact revision.
        ValueError: The molecule, feature geometry or selected length is unsupported.
    """
    moleculeType = revision.moleculeType
    if moleculeType == "protein" and (featureId is not None or reverseComplement):
        raise ValueError("Choose the whole protein in stored order; it has no reverse complement.")
    feature = revision.getFeature(featureId) if featureId is not None else None
    segments: tuple[SelectionSegment, ...] = ((0, len(revision)),)
    strand = 1
    codingOffset = None if moleculeType == "protein" else 0
    sourceTable = None if moleculeType == "protein" else 1
    translationProblem = None
    if feature is not None:
        segments, strand, codingOffset, sourceTable, translationProblem = _resolveFeatureAlignmentConfig(
            revision, feature,
        )
    if reverseComplement:
        segments = segments[::-1]
        strand = -strand
    anchor = segments[0][0 if strand == 1 else 1]
    caret = segments[-1][1 if strand == 1 else 0]
    selection = SequenceSelection(
        revision.revisionId, anchor, caret,
        featureId=featureId, segments=segments, wholeFeature=feature is not None,
        strand=None if moleculeType == "protein" else strand,
    )
    _checkInputLength(len(selection))
    sequence = extractSegmentsSequence(
        revision, segments, strand=strand, moleculeType=moleculeType,
    ).upper()
    if moleculeType == "protein" and checkProteinMatrix:
        unsupported = set(sequence).difference(_proteinScores().alphabet)
        if unsupported:
            raise ValueError(
                f"{PROTEIN_SUBSTITUTION_MATRIX} has no scores for "
                f"{', '.join(sorted(unsupported))} in {revision.name}."
            )
    return AlignmentInput(
        revision.recordId, revision.revisionId, revision.name, len(revision), revision.topology,
        selection, feature.label if feature is not None else None,
        sequence, reverseComplement, codingOffset, moleculeType, sourceTable, translationProblem,
        feature.type.casefold() if feature is not None else None,
        feature is not None and feature.hasQualifier("codon_start"),
        feature is not None and feature.hasQualifier("transl_table"), revision.duplexGeometry,
    )


def _checkInputLength(length: int) -> None:
    if not 0 < length <= MAX_ALIGNMENT_INPUT_LENGTH:
        raise ValueError(
            f"Choose a nonempty region with a length up to {MAX_ALIGNMENT_INPUT_LENGTH:,} symbols."
        )


def pairwiseCellCount(referenceLength: int, queryLength: int) -> int:
    """Return the pair's matrix size or reject work above its supported bounds."""
    _checkInputLength(referenceLength)
    _checkInputLength(queryLength)
    cells = (referenceLength + 1) * (queryLength + 1)
    if cells > MAX_ALIGNMENT_CELLS:
        raise ValueError(
            f"This pair exceeds {MAX_ALIGNMENT_CELLS:,} alignment cells. Choose a shorter region."
        )
    return cells


def _checkCanceled(isCanceled: Callable[[], bool] | None) -> None:
    if isCanceled is not None and isCanceled():
        raise AlignmentCanceled("Alignment canceled.")


@lru_cache(maxsize=1)
def _proteinScores() -> substitution_matrices.Array:
    try:
        matrix = substitution_matrices.load(PROTEIN_SUBSTITUTION_MATRIX)
    except OSError as error:
        raise RuntimeError(
            f"The installed Biopython package could not read {PROTEIN_SUBSTITUTION_MATRIX}."
        ) from error
    return matrix * _SCORE_SCALE


def _configureAligner(
    mode: AlignmentMode | Literal["global", "local"],
    settings: AlignmentSettings,
    moleculeType: MoleculeType,
) -> PairwiseAligner:
    """Create a scaled integer PairwiseAligner for exact deterministic comparisons."""
    aligner = PairwiseAligner(
        mode=mode, epsilon=0.5,
        open_gap_score=round(settings.openGapScore * _SCORE_SCALE),
        extend_gap_score=round(settings.extendGapScore * _SCORE_SCALE),
    )
    if moleculeType == "protein":
        aligner.substitution_matrix = _proteinScores()
    else:
        aligner.match_score = round(settings.matchScore * _SCORE_SCALE)
        aligner.mismatch_score = round(settings.mismatchScore * _SCORE_SCALE)
    return aligner


def _biopythonPath(
    reference: str, query: str, settings: AlignmentSettings, moleculeType: MoleculeType,
) -> _PathResult:
    # Integer scaling keeps the C engine's score comparisons exact at this precision.
    fit = settings.mode == "fit"
    aligner = _configureAligner("global" if fit else settings.mode, settings, moleculeType)
    if fit:
        # Deletions at either query end consume only the reference flanks.
        aligner.end_deletion_score = 0
    # Take one traceback in the installed engine's deterministic order. Counting
    # paths or scanning ties can overflow even for short, repetitive inputs.
    alignments = aligner.align(reference, query)
    score = alignments.score / _SCORE_SCALE
    if fit and score <= 0:
        return score, aligner.algorithm, ()
    alignment = next(alignments, None)
    path = () if alignment is None else tuple(
        (int(left), int(right)) for left, right in alignment.coordinates.T
    )
    if fit and path:
        # Drop free flanks before building columns and source mappings.
        first = int(path[1][1] == 0)
        stop = len(path) - int(path[-2][1] == len(query))
        path = path[first:stop]
    return score, aligner.algorithm, path


def _uniqueKmerAnchors(
    reference: str,
    query: str,
    k: int,
    moleculeType: MoleculeType,
    isCanceled: Callable[[], bool] | None = None,
) -> tuple[tuple[int, int, int, int], ...]:
    """Return non-overlapping colinear exact anchors from unique shared k-mers."""
    if len(reference) < k or len(query) < k:
        return ()
    refIndex: dict[str, int] = {}
    for rPos in range(len(reference) - k + 1):
        if rPos & 8191 == 0:
            _checkCanceled(isCanceled)
        kmer = reference[rPos:rPos + k]
        refIndex[kmer] = -1 if kmer in refIndex else rPos
    queryIndex: dict[str, int] = {}
    for qPos in range(len(query) - k + 1):
        if qPos & 8191 == 0:
            _checkCanceled(isCanceled)
        kmer = query[qPos:qPos + k]
        if refIndex.get(kmer, -1) >= 0:
            queryIndex[kmer] = -1 if kmer in queryIndex else qPos
    hits = sorted(
        (refIndex[kmer], qPos)
        for kmer, qPos in queryIndex.items()
        if qPos >= 0
    )
    if not hits:
        return ()

    tailQ: list[int] = []
    tailHitIndex: list[int] = []
    parent = [-1] * len(hits)
    for index, (_, qPos) in enumerate(hits):
        if index & 8191 == 0:
            _checkCanceled(isCanceled)
        pos = bisect_left(tailQ, qPos)
        if pos == len(tailQ):
            tailQ.append(qPos)
            tailHitIndex.append(index)
        else:
            tailQ[pos] = qPos
            tailHitIndex[pos] = index
        parent[index] = tailHitIndex[pos - 1] if pos > 0 else -1

    chain: list[tuple[int, int]] = []
    cursor = tailHitIndex[-1]
    while cursor != -1:
        chain.append(hits[cursor])
        cursor = parent[cursor]
    chain.reverse()

    runs: list[list[int]] = []
    for rPos, qPos in chain:
        if not runs:
            runs.append([rPos, rPos + k, qPos, qPos + k])
            continue
        prevRStart, prevREnd, prevQStart, prevQEnd = runs[-1]
        if rPos - prevRStart == qPos - prevQStart and rPos <= prevREnd:
            runs[-1][1] = max(prevREnd, rPos + k)
            runs[-1][3] = max(prevQEnd, qPos + k)
        elif rPos >= prevREnd and qPos >= prevQEnd:
            runs.append([rPos, rPos + k, qPos, qPos + k])
        else:
            shift = max(prevREnd - rPos, prevQEnd - qPos)
            newRStart = rPos + shift
            newQStart = qPos + shift
            if newRStart < rPos + k and newQStart < qPos + k:
                runs.append([newRStart, rPos + k, newQStart, qPos + k])

    minAnchorLen = 6 if moleculeType == "protein" else 8
    anchors: list[tuple[int, int, int, int]] = []
    for rStart, rEnd, qStart, qEnd in runs:
        runLen = rEnd - rStart
        if runLen >= _ANCHOR_TRIM_MIN_LEN:
            rStart += _ANCHOR_TRIM
            rEnd -= _ANCHOR_TRIM
            qStart += _ANCHOR_TRIM
            qEnd -= _ANCHOR_TRIM
            runLen -= 2 * _ANCHOR_TRIM
        if runLen >= minAnchorLen:
            anchors.append((rStart, rEnd, qStart, qEnd))
    return tuple(anchors)


def _coalescePath(points: list[tuple[int, int]]) -> _Path:
    """Merge consecutive collinear steps in a monotone traceback path."""
    if len(points) <= 2:
        return tuple(points)
    merged = [points[0]]
    for point in points[1:]:
        if point == merged[-1]:
            continue
        if len(merged) >= 2:
            r0, q0 = merged[-2]
            r1, q1 = merged[-1]
            r2, q2 = point
            dr1, dq1 = r1 - r0, q1 - q0
            dr2, dq2 = r2 - r1, q2 - q1
            sameDir = (
                (dr1 == dq1 > 0 and dr2 == dq2 > 0)
                or (dr1 > 0 and dq1 == 0 and dr2 > 0 and dq2 == 0)
                or (dr1 == 0 and dq1 > 0 and dr2 == 0 and dq2 > 0)
            )
            if sameDir:
                merged[-1] = point
                continue
        merged.append(point)
    return tuple(merged)


def _boundedKmerPositions(
    sequence: str,
    k: int,
    length: int,
    maxOccurrences: int,
    *,
    filterKeys: dict[str, list[int]] | None = None,
    isCanceled: Callable[[], bool] | None = None,
) -> dict[str, list[int]]:
    """Index k-mer start positions occurring at most maxOccurrences times."""
    positions: dict[str, list[int]] = {}
    for pos in range(length):
        if pos & 8191 == 0:
            _checkCanceled(isCanceled)
        kmer = sequence[pos:pos + k]
        if filterKeys is not None and kmer not in filterKeys:
            continue
        bucket = positions.get(kmer)
        if bucket is None:
            positions[kmer] = [pos]
        elif len(bucket) <= maxOccurrences:
            bucket.append(pos)
    return {
        kmer: starts
        for kmer, starts in positions.items()
        if len(starts) <= maxOccurrences
    }


def _alignGapSegment(
    reference: str,
    query: str,
    gap: tuple[int, int, int, int],
    settings: AlignmentSettings,
    moleculeType: MoleculeType,
    openScaled: int,
    extendScaled: int,
    isCanceled: Callable[[], bool] | None,
) -> tuple[int, str | None, tuple[tuple[int, int], ...]]:
    """Align one inter-anchor gap and return (scaledScore, algorithm, addedBreakpoints)."""
    gRStart, gREnd, gQStart, gQEnd = gap
    _checkCanceled(isCanceled)
    if gRStart == gREnd:
        gapLen = gQEnd - gQStart
        return openScaled + (gapLen - 1) * extendScaled, None, ((gREnd, gQEnd),)
    if gQStart == gQEnd:
        gapLen = gREnd - gRStart
        return openScaled + (gapLen - 1) * extendScaled, None, ((gREnd, gQEnd),)
    segScore, segAlgo, segPath = _biopythonPath(
        reference[gRStart:gREnd], query[gQStart:gQEnd], settings, moleculeType,
    )
    steps = tuple((gRStart + dr, gQStart + dq) for dr, dq in segPath[1:])
    return round(segScore * _SCORE_SCALE), segAlgo, steps


def _appendAnchoredGap(
    reference: str,
    query: str,
    gap: tuple[int, int, int, int],
    settings: AlignmentSettings,
    moleculeType: MoleculeType,
    openScaled: int,
    extendScaled: int,
    pathPoints: list[tuple[int, int]],
    isCanceled: Callable[[], bool] | None,
) -> tuple[int, str | None]:
    """Align one inter-anchor gap and append its path breakpoints."""
    delta, segAlgo, steps = _alignGapSegment(
        reference, query, gap, settings, moleculeType, openScaled, extendScaled, isCanceled,
    )
    pathPoints.extend(steps)
    return delta, segAlgo


def _anchoredGlobalPath(
    reference: str,
    query: str,
    settings: AlignmentSettings,
    moleculeType: MoleculeType,
    isCanceled: Callable[[], bool] | None = None,
) -> _PathResult | None:
    """Align large global pairs by chaining unique k-mer anchors and aligning bounded gaps."""
    kCandidates = _PROTEIN_ANCHOR_KS if moleculeType == "protein" else _DNA_ANCHOR_KS
    chosenAnchors: tuple[tuple[int, int, int, int], ...] = ()
    chosenGaps: list[tuple[int, int, int, int]] = []
    for k in kCandidates:
        anchors = _uniqueKmerAnchors(reference, query, k, moleculeType, isCanceled)
        if not anchors:
            continue
        gaps: list[tuple[int, int, int, int]] = []
        prevR, prevQ = 0, 0
        for rStart, rEnd, qStart, qEnd in anchors:
            if prevR < rStart or prevQ < qStart:
                gaps.append((prevR, rStart, prevQ, qStart))
            prevR, prevQ = rEnd, qEnd
        if prevR < len(reference) or prevQ < len(query):
            gaps.append((prevR, len(reference), prevQ, len(query)))
        gapCells = sum((rEnd - rStart + 1) * (qEnd - qStart + 1) for rStart, rEnd, qStart, qEnd in gaps)
        if gapCells <= MAX_ALIGNMENT_CELLS:
            chosenAnchors = anchors
            chosenGaps = gaps
            break
    if not chosenAnchors:
        return None

    openScaled = round(settings.openGapScore * _SCORE_SCALE)
    extendScaled = round(settings.extendGapScore * _SCORE_SCALE)
    matchScaled = round(settings.matchScore * _SCORE_SCALE)
    proteinMatrix = _proteinScores() if moleculeType == "protein" else None

    totalScaled = 0
    algorithm = "Gotoh global alignment algorithm"
    pathPoints: list[tuple[int, int]] = [(0, 0)]

    gapIndex = 0
    for rStart, rEnd, qStart, qEnd in chosenAnchors:
        if gapIndex < len(chosenGaps) and (chosenGaps[gapIndex][1], chosenGaps[gapIndex][3]) == (rStart, qStart):
            delta, segAlgo = _appendAnchoredGap(
                reference, query, chosenGaps[gapIndex], settings, moleculeType,
                openScaled, extendScaled, pathPoints, isCanceled,
            )
            totalScaled += delta
            if segAlgo is not None:
                algorithm = segAlgo
            gapIndex += 1
        _checkCanceled(isCanceled)
        if proteinMatrix is not None:
            totalScaled += sum(round(float(proteinMatrix[aa, aa])) for aa in reference[rStart:rEnd])
        else:
            totalScaled += (rEnd - rStart) * matchScaled
        pathPoints.append((rEnd, qEnd))

    if gapIndex < len(chosenGaps):
        delta, segAlgo = _appendAnchoredGap(
            reference, query, chosenGaps[gapIndex], settings, moleculeType,
            openScaled, extendScaled, pathPoints, isCanceled,
        )
        totalScaled += delta
        if segAlgo is not None:
            algorithm = segAlgo

    return totalScaled / _SCORE_SCALE, algorithm, _coalescePath(pathPoints)


def _windowedSearchPath(
    reference: str,
    query: str,
    settings: AlignmentSettings,
    moleculeType: MoleculeType,
    isCanceled: Callable[[], bool] | None = None,
) -> _PathResult | None:
    """Locate bounded candidate reference windows via k-mer diagonal voting for fit/local."""
    maxWindowLen = MAX_ALIGNMENT_CELLS // (len(query) + 1) - 1
    if maxWindowLen < 1:
        return None
    kCandidates = _PROTEIN_ANCHOR_KS if moleculeType == "protein" else _DNA_ANCHOR_KS
    pad = max(128, min(512, len(query) // 10))
    for k in kCandidates:
        if len(reference) < k or len(query) < k:
            continue
        queryPositions = _boundedKmerPositions(
            query, k, len(query) - k + 1, _MAX_WINDOW_KMER_OCCURRENCES, isCanceled=isCanceled,
        )
        if not queryPositions:
            continue
        refPositions = _boundedKmerPositions(
            reference, k, len(reference) - k + 1, _MAX_WINDOW_KMER_OCCURRENCES,
            filterKeys=queryPositions, isCanceled=isCanceled,
        )

        # binId -> [count, minR, maxR, minQ, maxQ, minDiag, maxDiag]
        bins: dict[int, list[int]] = {}
        for kmer, rList in refPositions.items():
            qList = queryPositions[kmer]
            for rPos in rList:
                for qPos in qList:
                    diag = rPos - qPos
                    binId = diag // _DIAGONAL_BIN_WIDTH
                    stats = bins.get(binId)
                    if stats is None:
                        bins[binId] = [1, rPos, rPos, qPos, qPos, diag, diag]
                    else:
                        stats[0] += 1
                        if rPos < stats[1]:
                            stats[1] = rPos
                        if rPos > stats[2]:
                            stats[2] = rPos
                        if qPos < stats[3]:
                            stats[3] = qPos
                        if qPos > stats[4]:
                            stats[4] = qPos
                        if diag < stats[5]:
                            stats[5] = diag
                        if diag > stats[6]:
                            stats[6] = diag
        if not bins:
            continue

        rankedBins = sorted(bins.items(), key=lambda item: item[1][0], reverse=True)
        windows: list[tuple[int, int]] = []
        for binId, _ in rankedBins:
            merged = list(bins[binId][1:])
            for neighborId in (binId - 1, binId + 1):
                neighbor = bins.get(neighborId)
                if neighbor is None:
                    continue
                if neighbor[1] <= merged[1] + len(query) and neighbor[2] + len(query) >= merged[0]:
                    merged[0] = min(merged[0], neighbor[1])
                    merged[1] = max(merged[1], neighbor[2])
                    merged[2] = min(merged[2], neighbor[3])
                    merged[3] = max(merged[3], neighbor[4])
                    merged[4] = min(merged[4], neighbor[5])
                    merged[5] = max(merged[5], neighbor[6])
            minR, maxR, minQ, maxQ, minDiag, maxDiag = merged
            if settings.mode == "fit":
                wStart = max(0, minDiag - pad)
                wEnd = min(len(reference), maxDiag + len(query) + pad)
                if wEnd - wStart > maxWindowLen:
                    tightStart = max(0, minDiag - 32)
                    tightEnd = min(len(reference), maxDiag + len(query) + 32)
                    if tightEnd - tightStart > maxWindowLen:
                        continue
                    wStart, wEnd = tightStart, tightEnd
                if wEnd - wStart < max(1, len(query) // 2):
                    continue
            else:
                wStart = max(0, minR - minQ - pad)
                wEnd = min(len(reference), maxR + (len(query) - maxQ) + pad)
                if wEnd - wStart > maxWindowLen:
                    if maxR - minR + k > maxWindowLen:
                        continue
                    center = (minR + maxR + k) // 2
                    wStart = max(0, min(len(reference) - maxWindowLen, center - maxWindowLen // 2))
                    wEnd = wStart + maxWindowLen
            if any(not (wEnd <= prevStart or wStart >= prevEnd) for prevStart, prevEnd in windows):
                continue
            windows.append((wStart, wEnd))
            if len(windows) >= 3:
                break

        bestResult: _PathResult | None = None
        for wStart, wEnd in windows:
            _checkCanceled(isCanceled)
            score, algorithm, path = _biopythonPath(
                reference[wStart:wEnd], query, settings, moleculeType,
            )
            shiftedPath = tuple((r + wStart, q) for r, q in path) if path else ()
            if bestResult is None or score > bestResult[0]:
                bestResult = (score, algorithm, shiftedPath)
        if bestResult is not None:
            return bestResult
    return None


def _gotohPrefixBest(
    reference: str,
    query: str,
    settings: AlignmentSettings,
    moleculeType: MoleculeType,
    proteinMatrix: substitution_matrices.Array | None,
) -> tuple[int, _Path]:
    """Find the best-scoring prefix alignment anchored at (0, 0) in _SCORE_SCALE units."""
    m, n = len(reference), len(query)
    if m == 0 or n == 0:
        return 0, ()
    openScaled = round(settings.openGapScore * _SCORE_SCALE)
    extendScaled = round(settings.extendGapScore * _SCORE_SCALE)
    matchScaled = round(settings.matchScore * _SCORE_SCALE)
    mismatchScaled = round(settings.mismatchScore * _SCORE_SCALE)
    negInf = -10**15

    matM = [[negInf] * (n + 1) for _ in range(m + 1)]
    matD = [[negInf] * (n + 1) for _ in range(m + 1)]
    matI = [[negInf] * (n + 1) for _ in range(m + 1)]
    matM[0][0] = 0
    for i in range(1, m + 1):
        matD[i][0] = openScaled + (i - 1) * extendScaled
    for j in range(1, n + 1):
        matI[0][j] = openScaled + (j - 1) * extendScaled

    bestScore = 0
    bestEnd = (0, 0)
    for i in range(1, m + 1):
        rc = reference[i - 1]
        rowM, prevM = matM[i], matM[i - 1]
        rowD, prevD = matD[i], matD[i - 1]
        rowI, prevI = matI[i], matI[i - 1]
        for j in range(1, n + 1):
            qc = query[j - 1]
            dVal = max(prevM[j] + openScaled, prevD[j] + extendScaled, prevI[j] + openScaled)
            iVal = max(rowM[j - 1] + openScaled, rowI[j - 1] + extendScaled, rowD[j - 1] + openScaled)
            if proteinMatrix is not None:
                sub = round(float(proteinMatrix[rc, qc]))
            else:
                sub = matchScaled if rc == qc else mismatchScaled
            mVal = max(prevM[j - 1], prevD[j - 1], prevI[j - 1]) + sub
            rowD[j] = dVal
            rowI[j] = iVal
            rowM[j] = mVal
            if mVal > bestScore:
                bestScore = mVal
                bestEnd = (i, j)

    if bestScore <= 0:
        return 0, ()
    i, j = bestEnd
    state = 0
    steps = []
    while i > 0 or j > 0:
        steps.append((i, j))
        if state == 0:
            if proteinMatrix is not None:
                sub = round(float(proteinMatrix[reference[i - 1], query[j - 1]]))
            else:
                sub = matchScaled if reference[i - 1] == query[j - 1] else mismatchScaled
            prev = matM[i][j] - sub
            if matM[i - 1][j - 1] == prev:
                state = 0
            elif matD[i - 1][j - 1] == prev:
                state = 1
            else:
                state = 2
            i -= 1
            j -= 1
        elif state == 1:
            if i == 1 and j == 0:
                i = 0
                break
            if matD[i][j] == matD[i - 1][j] + extendScaled:
                state = 1
            elif matD[i][j] == matM[i - 1][j] + openScaled:
                state = 0
            else:
                state = 2
            i -= 1
        else:
            if j == 1 and i == 0:
                j = 0
                break
            if matI[i][j] == matI[i][j - 1] + extendScaled:
                state = 2
            elif matI[i][j] == matM[i][j - 1] + openScaled:
                state = 0
            else:
                state = 1
            j -= 1
    steps.append((0, 0))
    steps.reverse()
    return bestScore, tuple(steps)


def _fitFlankPath(
    refSlice: str,
    qrySlice: str,
    settings: AlignmentSettings,
    moleculeType: MoleculeType,
    *,
    isLeft: bool,
) -> tuple[int, str, _Path] | None:
    """Align a bounded fit flank with free reference deletions on the outer side."""
    if not qrySlice:
        return 0, "Gotoh global alignment algorithm", ()
    openScaled = round(settings.openGapScore * _SCORE_SCALE)
    extendScaled = round(settings.extendGapScore * _SCORE_SCALE)
    if not refSlice:
        scoreScaled = openScaled + (len(qrySlice) - 1) * extendScaled
        return scoreScaled, "Gotoh global alignment algorithm", ((0, 0), (0, len(qrySlice)))
    if (len(refSlice) + 1) * (len(qrySlice) + 1) > MAX_ALIGNMENT_CELLS:
        return None
    aligner = _configureAligner("global", settings, moleculeType)
    if isLeft:
        aligner.left_deletion_score = 0
    else:
        aligner.right_deletion_score = 0
    alignments = aligner.align(refSlice, qrySlice)
    scoreScaled = round(alignments.score)
    alignment = next(alignments, None)
    if alignment is None:
        return None
    path = tuple((int(left), int(right)) for left, right in alignment.coordinates.T)
    if isLeft and len(path) >= 2 and path[1][1] == 0:
        path = path[1:]
    elif not isLeft and len(path) >= 2 and path[-2][1] == len(qrySlice):
        path = path[:-1]
    return scoreScaled, aligner.algorithm, path


def _anchorExactScore(
    reference: str,
    anchor: tuple[int, int, int, int],
    matchScaled: int,
    proteinMatrix: substitution_matrices.Array | None,
) -> int:
    rStart, rEnd, _, _ = anchor
    if proteinMatrix is not None:
        return sum(round(float(proteinMatrix[aa, aa])) for aa in reference[rStart:rEnd])
    return (rEnd - rStart) * matchScaled


def _splitAnchorComponents(
    anchors: tuple[tuple[int, int, int, int], ...],
) -> list[tuple[tuple[int, int, int, int], ...]]:
    """Group anchors into components whose internal gaps fit within MAX_ALIGNMENT_CELLS."""
    components: list[list[tuple[int, int, int, int]]] = [[anchors[0]]]
    componentCells = 0
    for anchor in anchors[1:]:
        prev = components[-1][-1]
        gapCells = (anchor[0] - prev[1] + 1) * (anchor[2] - prev[3] + 1)
        if gapCells > MAX_ALIGNMENT_CELLS or componentCells + gapCells > MAX_ALIGNMENT_CELLS:
            components.append([anchor])
            componentCells = 0
        else:
            components[-1].append(anchor)
            componentCells += gapCells
    return [tuple(comp) for comp in components]


def _anchoredFitPath(
    reference: str,
    query: str,
    settings: AlignmentSettings,
    moleculeType: MoleculeType,
    anchors: tuple[tuple[int, int, int, int], ...],
    isCanceled: Callable[[], bool] | None,
) -> _PathResult | None:
    """Align a large query in fit mode around chained k-mer anchors."""
    gaps: list[tuple[int, int, int, int]] = []
    for prev, nxt in pairwise(anchors):
        if prev[1] < nxt[0] or prev[3] < nxt[2]:
            gaps.append((prev[1], nxt[0], prev[3], nxt[2]))
    if any((rE - rS + 1) * (qE - qS + 1) > MAX_ALIGNMENT_CELLS for rS, rE, qS, qE in gaps):
        return None
    if sum((rE - rS + 1) * (qE - qS + 1) for rS, rE, qS, qE in gaps) > MAX_ALIGNMENT_CELLS:
        return None

    firstRStart, _, firstQStart, _ = anchors[0]
    _, lastREnd, _, lastQEnd = anchors[-1]

    leftPad = max(128, min(_FIT_FLANK_PAD, firstQStart // 4))
    leftRStart = max(0, firstRStart - firstQStart - leftPad)
    leftFlank = _fitFlankPath(
        reference[leftRStart:firstRStart], query[0:firstQStart],
        settings, moleculeType, isLeft=True,
    )
    if leftFlank is None:
        return None

    remQ = len(query) - lastQEnd
    rightPad = max(128, min(_FIT_FLANK_PAD, remQ // 4))
    rightREnd = min(len(reference), lastREnd + remQ + rightPad)
    rightFlank = _fitFlankPath(
        reference[lastREnd:rightREnd], query[lastQEnd:],
        settings, moleculeType, isLeft=False,
    )
    if rightFlank is None:
        return None

    openScaled = round(settings.openGapScore * _SCORE_SCALE)
    extendScaled = round(settings.extendGapScore * _SCORE_SCALE)
    matchScaled = round(settings.matchScore * _SCORE_SCALE)
    proteinMatrix = _proteinScores() if moleculeType == "protein" else None

    leftScaled, algorithm, leftPath = leftFlank
    rightScaled, rightAlgo, rightPath = rightFlank
    if leftPath:
        pathPoints = [(leftRStart + r, q) for r, q in leftPath]
    else:
        pathPoints = [(firstRStart, 0)]

    totalScaled = leftScaled
    globalSettings = replace(settings, mode="global")
    gapIndex = 0
    for idx, anchor in enumerate(anchors):
        if idx > 0 and gapIndex < len(gaps) and (gaps[gapIndex][1], gaps[gapIndex][3]) == (anchor[0], anchor[2]):
            delta, segAlgo = _appendAnchoredGap(
                reference, query, gaps[gapIndex], globalSettings, moleculeType,
                openScaled, extendScaled, pathPoints, isCanceled,
            )
            totalScaled += delta
            if segAlgo is not None:
                algorithm = segAlgo
            gapIndex += 1
        _checkCanceled(isCanceled)
        totalScaled += _anchorExactScore(reference, anchor, matchScaled, proteinMatrix)
        pathPoints.append((anchor[1], anchor[3]))

    totalScaled += rightScaled
    if rightPath:
        algorithm = rightAlgo
        for dr, dq in rightPath[1:]:
            pathPoints.append((lastREnd + dr, lastQEnd + dq))

    finalScore = totalScaled / _SCORE_SCALE
    if finalScore <= 0:
        return finalScore, algorithm, ()
    return finalScore, algorithm, _coalescePath(pathPoints)


def _anchoredLocalPath(
    reference: str,
    query: str,
    settings: AlignmentSettings,
    moleculeType: MoleculeType,
    anchors: tuple[tuple[int, int, int, int], ...],
    isCanceled: Callable[[], bool] | None,
) -> _PathResult | None:
    """Find the highest-scoring local chain across anchor components and extend tips."""
    openScaled = round(settings.openGapScore * _SCORE_SCALE)
    extendScaled = round(settings.extendGapScore * _SCORE_SCALE)
    matchScaled = round(settings.matchScore * _SCORE_SCALE)
    proteinMatrix = _proteinScores() if moleculeType == "protein" else None
    globalSettings = replace(settings, mode="global")

    bestScore = 0
    bestAlgorithm = "Smith-Waterman local alignment algorithm"
    bestPath: _Path = ()

    for comp in _splitAnchorComponents(anchors):
        anchorScores = [
            _anchorExactScore(reference, anchor, matchScaled, proteinMatrix)
            for anchor in comp
        ]
        gapResults: list[tuple[int, str | None, tuple[tuple[int, int], ...]]] = []
        for prev, nxt in pairwise(comp):
            if prev[1] == nxt[0] and prev[3] == nxt[2]:
                gapResults.append((0, None, ()))
            else:
                gapResults.append(_alignGapSegment(
                    reference, query, (prev[1], nxt[0], prev[3], nxt[2]),
                    globalSettings, moleculeType, openScaled, extendScaled, isCanceled,
                ))

        # Kadane's maximum-scoring contiguous sub-chain inside comp.
        curStart = 0
        curSum = anchorScores[0]
        maxSum = curSum
        maxRange = (0, 0)
        for idx in range(1, len(comp)):
            stepSum = curSum + gapResults[idx - 1][0] + anchorScores[idx]
            if anchorScores[idx] > stepSum:
                curStart = idx
                curSum = anchorScores[idx]
            else:
                curSum = stepSum
            if curSum > maxSum:
                maxSum = curSum
                maxRange = (curStart, idx)

        startIdx, endIdx = maxRange
        subAnchors = comp[startIdx:endIdx + 1]
        firstRStart, _, firstQStart, _ = subAnchors[0]
        _, lastREnd, _, lastQEnd = subAnchors[-1]

        leftRStart = max(0, firstRStart - _LOCAL_FLANK_BASES)
        leftQStart = max(0, firstQStart - _LOCAL_FLANK_BASES)
        leftExtScore, leftExtPath = _gotohPrefixBest(
            reference[leftRStart:firstRStart][::-1],
            query[leftQStart:firstQStart][::-1],
            settings, moleculeType, proteinMatrix,
        )

        rightREnd = min(len(reference), lastREnd + _LOCAL_FLANK_BASES)
        rightQEnd = min(len(query), lastQEnd + _LOCAL_FLANK_BASES)
        rightExtScore, rightExtPath = _gotohPrefixBest(
            reference[lastREnd:rightREnd],
            query[lastQEnd:rightQEnd],
            settings, moleculeType, proteinMatrix,
        )

        totalScaled = leftExtScore + maxSum + rightExtScore
        if totalScaled <= bestScore:
            continue

        pathPoints: list[tuple[int, int]] = []
        if leftExtPath:
            for dr, dq in reversed(leftExtPath):
                pathPoints.append((firstRStart - dr, firstQStart - dq))
        else:
            pathPoints.append((firstRStart, firstQStart))
        pathPoints.append((subAnchors[0][1], subAnchors[0][3]))
        for idx in range(startIdx + 1, endIdx + 1):
            pathPoints.extend(gapResults[idx - 1][2])
            pathPoints.append((comp[idx][1], comp[idx][3]))
        if rightExtPath:
            for dr, dq in rightExtPath[1:]:
                pathPoints.append((lastREnd + dr, lastQEnd + dq))

        bestScore = totalScaled
        bestPath = _coalescePath(pathPoints)

    return bestScore / _SCORE_SCALE, bestAlgorithm, bestPath


def _anchoredFitOrLocalPath(
    reference: str,
    query: str,
    settings: AlignmentSettings,
    moleculeType: MoleculeType,
    isCanceled: Callable[[], bool] | None = None,
) -> _PathResult | None:
    """Align large pairs in fit or local mode by chaining unique k-mer anchors."""
    kCandidates = _PROTEIN_ANCHOR_KS if moleculeType == "protein" else _DNA_ANCHOR_KS
    for k in kCandidates:
        anchors = _uniqueKmerAnchors(reference, query, k, moleculeType, isCanceled)
        if not anchors:
            continue
        if settings.mode == "fit":
            result = _anchoredFitPath(reference, query, settings, moleculeType, anchors, isCanceled)
        else:
            result = _anchoredLocalPath(reference, query, settings, moleculeType, anchors, isCanceled)
        if result is not None:
            return result
    return None


def _computePairwisePath(
    reference: str,
    query: str,
    settings: AlignmentSettings,
    moleculeType: MoleculeType,
    isCanceled: Callable[[], bool] | None = None,
) -> _PathResult:
    """Compute a pairwise traceback directly or via anchored/windowed decomposition."""
    _checkInputLength(len(reference))
    _checkInputLength(len(query))
    rawCells = (len(reference) + 1) * (len(query) + 1)
    if rawCells <= MAX_ALIGNMENT_CELLS:
        return _biopythonPath(reference, query, settings, moleculeType)
    if settings.mode == "global":
        anchored = _anchoredGlobalPath(reference, query, settings, moleculeType, isCanceled)
    elif (len(query) + 128) * (len(query) + 1) <= MAX_ALIGNMENT_CELLS:
        anchored = _windowedSearchPath(reference, query, settings, moleculeType, isCanceled)
    else:
        anchored = _anchoredFitOrLocalPath(reference, query, settings, moleculeType, isCanceled)
    if anchored is None:
        raise ValueError(
            f"This pair exceeds {MAX_ALIGNMENT_CELLS:,} alignment cells. Choose a shorter region."
        )
    return anchored


def rotateCircularQueryInput(referenceSeq: str, query: AlignmentInput) -> AlignmentInput:
    """Rotate a whole-record query input to best match referenceSeq's origin."""
    qLen = len(query)
    if (
        qLen < 8
        or len(referenceSeq) < 8
        or query.selection.featureId is not None
        or query.selection.segments != ((0, query.sourceLength),)
    ):
        return query
    qSeq = query.sequence
    doubled = qSeq + qSeq
    refHead = referenceSeq[:min(_CIRCULAR_HEAD_BASES, len(referenceSeq))]
    kCandidates = (6, 4) if query.moleculeType == "protein" else (15, 11, 8, 6)

    topOffsets: list[int] = []
    for k in kCandidates:
        if k > min(qLen, len(referenceSeq)):
            continue
        qIndex = _boundedKmerPositions(doubled, k, qLen, _MAX_WINDOW_KMER_OCCURRENCES)
        if not qIndex:
            continue
        rIndex = _boundedKmerPositions(
            referenceSeq, k, len(referenceSeq) - k + 1, _MAX_WINDOW_KMER_OCCURRENCES,
            filterKeys=qIndex,
        )

        bins: dict[int, list[int]] = {}
        for kmer, rList in rIndex.items():
            dList = qIndex[kmer]
            for rPos in rList:
                for dPos in dList:
                    offset = (dPos - rPos) % qLen
                    binId = offset // _CIRCULAR_BIN_WIDTH
                    stats = bins.get(binId)
                    if stats is None:
                        bins[binId] = [1, offset]
                    else:
                        stats[0] += 1
        if bins:
            ranked = sorted(bins.values(), key=lambda item: item[0], reverse=True)
            topOffsets = [entry[1] for entry in ranked[:2]]
            break

    fitSettings = AlignmentSettings(mode="fit")
    bestScore = float("-inf")
    bestRot = 0
    if not topOffsets:
        if qLen <= 2 * _CIRCULAR_REFINE_PAD + len(refHead):
            score, _, path = _biopythonPath(doubled, refHead, fitSettings, query.moleculeType)
            if score > 0 and path:
                bestRot = path[0][0] % qLen
        else:
            return query
    elif qLen <= len(refHead) + 64:
        score, _, path = _biopythonPath(doubled, refHead, fitSettings, query.moleculeType)
        if score > 0 and path:
            bestRot = path[0][0] % qLen
    else:
        pad = min(_CIRCULAR_REFINE_PAD, max(32, (qLen - len(refHead)) // 3))
        for estRot in topOffsets:
            wStart = (estRot - pad) % qLen
            windowSeq = doubled[wStart:wStart + 2 * pad + len(refHead)]
            score, _, path = _biopythonPath(windowSeq, refHead, fitSettings, query.moleculeType)
            if score > 0 and path and score > bestScore:
                bestScore = score
                bestRot = (wStart + path[0][0]) % qLen

    if not 0 < bestRot < qLen:
        return query
    if query.strand != -1:
        segments = ((bestRot, query.sourceLength), (0, bestRot))
        cut = bestRot
    else:
        cut = query.sourceLength - bestRot
        segments = ((0, cut), (cut, query.sourceLength))
    rotatedSelection = replace(
        query.selection,
        anchor=cut,
        caret=cut,
        segments=segments,
    )
    return replace(
        query,
        sequence=qSeq[bestRot:] + qSeq[:bestRot],
        selection=rotatedSelection,
    )


def runPairwiseWorkerStdio() -> None:
    """Read one alignment request from stdin and write its traceback to stdout."""
    reference, query, settings, moleculeType = json.load(sys.stdin)
    path = _computePairwisePath(reference, query, AlignmentSettings(*settings), moleculeType)
    json.dump(path, sys.stdout)


def _cancellablePath(
    reference: str,
    query: str,
    settings: AlignmentSettings,
    moleculeType: MoleculeType,
    isCanceled: Callable[[], bool],
) -> _PathResult:
    score, algorithm, path = runAlignmentWorker(
        "pairwise",
        (reference, query, astuple(settings), moleculeType), isCanceled, engineName="Biopython",
        timeoutSeconds=PAIRWISE_ALIGNMENT_TIMEOUT_SECONDS,
    )
    return score, algorithm, tuple((left, right) for left, right in path)


def _killWorkerProcessTree(worker: subprocess.Popen[bytes]) -> None:
    if worker.poll() is not None:
        return
    if os.name != "nt":
        try:
            os.killpg(worker.pid, signal.SIGKILL)
        except (ProcessLookupError, PermissionError):
            if worker.poll() is None:
                worker.kill()
        return
    try:
        taskkillKwargs: dict[str, object] = {
            "stdin": subprocess.DEVNULL,
            "stdout": subprocess.DEVNULL,
            "stderr": subprocess.DEVNULL,
            "check": False,
            "timeout": 10,
        }
        if hasattr(subprocess, "CREATE_NO_WINDOW"):
            taskkillKwargs["creationflags"] = subprocess.CREATE_NO_WINDOW
        systemRoot = Path(os.environ.get("SystemRoot", r"C:\Windows"))
        taskkillPath = systemRoot / "System32" / "taskkill.exe"
        taskkillExe = str(taskkillPath) if taskkillPath.is_file() else "taskkill"
        subprocess.run([taskkillExe, "/T", "/F", "/PID", str(worker.pid)], **taskkillKwargs)
    except (OSError, subprocess.TimeoutExpired):
        pass
    if worker.poll() is None:
        worker.kill()


def runAlignmentWorker(
    operation: Literal["pairwise", "shared-columns"], request: object,
    isCanceled: Callable[[], bool] | None,
    *, engineName: str, timeoutSeconds: float | None = None,
) -> object:
    """Exchange JSON with an isolated alignment engine and reap it on cancellation or timeout."""
    if isCompiledBundle():
        helperName = (
            "openplasmid-alignment-worker.exe"
            if sys.platform == "win32"
            else "openplasmid-alignment-worker"
        )
        rawExecutable = Path(sys.executable)
        executablePath = rawExecutable.resolve() if rawExecutable.is_symlink() else rawExecutable
        sibling = executablePath.with_name(helperName)
        nested = executablePath.parent / "alignment-worker" / helperName
        if nested.is_file() and not sibling.is_file():
            command = [str(nested), operation]
        elif sibling.is_file() or not executablePath.is_file():
            command = [str(sibling), operation]
        else:
            command = [str(executablePath), "--alignment-worker", operation]
        directory = None
    else:
        command = [sys.executable, "-m", "openplasmid.operations.alignment_worker", operation]
        # Source checkouts and installed wheels can both be launched from another directory.
        directory = Path(__file__).resolve().parents[2]
    payload = json.dumps(request).encode()
    deadline = None if timeoutSeconds is None else monotonic() + timeoutSeconds
    _checkCanceled(isCanceled)
    popenKwargs: dict[str, object] = {
        "cwd": directory,
        "stdin": subprocess.PIPE,
        "stdout": subprocess.PIPE,
        "stderr": subprocess.PIPE,
    }
    if os.name != "nt":
        popenKwargs["start_new_session"] = True
    elif sys.platform == "win32":
        creationFlags = getattr(subprocess, "CREATE_NO_WINDOW", 0) | getattr(
            subprocess, "CREATE_NEW_PROCESS_GROUP", 0,
        )
        if creationFlags:
            popenKwargs["creationflags"] = creationFlags
    with subprocess.Popen(command, **popenKwargs) as worker, ThreadPoolExecutor(max_workers=1) as pipes:
        # Use a separate thread for pipe I/O so cancellation or timeout can stop the child
        # even when a write exceeds pipe capacity.
        message = pipes.submit(worker.communicate, payload)
        try:
            while not message.done():
                _checkCanceled(isCanceled)
                if deadline is not None and monotonic() >= deadline:
                    raise RuntimeError(f"{engineName} exceeded its {timeoutSeconds:g}-second time limit.")
                wait((message,), timeout=0.01)
        finally:
            _killWorkerProcessTree(worker)
        output, errors = message.result()
    _checkCanceled(isCanceled)
    if worker.returncode:
        diagnostics = errors.decode(errors="replace").strip().splitlines()
        reason = diagnostics[-1][:300] if diagnostics else f"worker exit {worker.returncode}"
        raise RuntimeError(f"{engineName} stopped before producing a result. {reason}") from (
            subprocess.CalledProcessError(worker.returncode, command, stderr=errors)
        )
    try:
        return json.loads(output)
    except (UnicodeError, ValueError) as error:
        raise RuntimeError(f"{engineName} returned unreadable alignment data.") from error


def runCancellableCommand(
    command: Sequence[str],
    *,
    timeoutSeconds: float | None,
    isCanceled: Callable[[], bool] | None,
    cancelMessage: str = "Operation canceled.",
) -> subprocess.CompletedProcess[str]:
    """Run an external CLI command in an isolated process tree and reap it on cancellation or timeout."""
    if isCanceled is not None and isCanceled():
        raise InterruptedError(cancelMessage)
    cmd = list(command)
    deadline = None if timeoutSeconds is None else monotonic() + timeoutSeconds
    popenKwargs: dict[str, object] = {
        "stdin": subprocess.DEVNULL,
        "stdout": subprocess.PIPE,
        "stderr": subprocess.PIPE,
    }
    if os.name != "nt":
        popenKwargs["start_new_session"] = True
    elif sys.platform == "win32":
        creationFlags = getattr(subprocess, "CREATE_NO_WINDOW", 0) | getattr(
            subprocess, "CREATE_NEW_PROCESS_GROUP", 0,
        )
        if creationFlags:
            popenKwargs["creationflags"] = creationFlags
    with subprocess.Popen(cmd, **popenKwargs) as worker, ThreadPoolExecutor(max_workers=1) as pipes:
        message = pipes.submit(worker.communicate)
        try:
            while not message.done():
                if isCanceled is not None and isCanceled():
                    raise InterruptedError(cancelMessage)
                if deadline is not None and monotonic() >= deadline:
                    raise subprocess.TimeoutExpired(cmd, timeoutSeconds)
                wait((message,), timeout=0.02)
        finally:
            _killWorkerProcessTree(worker)
        outputBytes, errorBytes = message.result(timeout=5.0)
    if isCanceled is not None and isCanceled():
        raise InterruptedError(cancelMessage)
    return subprocess.CompletedProcess(
        cmd,
        worker.returncode or 0,
        outputBytes.decode("utf-8", errors="replace"),
        errorBytes.decode("utf-8", errors="replace"),
    )


def alignmentSourcePositions(source: AlignmentInput) -> tuple[int, ...]:
    """Map ungapped row offsets to zero-based original revision positions in traversal order."""
    if source.strand == 1:
        return tuple(
            position
            for start, end in source.selection.segments
            for position in range(start, end)
        )
    return tuple(
        position
        for start, end in source.selection.segments
        for position in range(end - 1, start - 1, -1)
    )


def alignedFastaText(rows: tuple[tuple[str, AlignmentInput, str, SelectionSegment], ...]) -> str:
    """Serialize aligned rows and their exact spans within oriented source selections."""
    records = []
    for rowId, source, aligned, span in rows:
        name = re.sub(r"[^\w.-]+", "_", source.name).strip("_") or "sequence"
        revision = quote(source.revisionId, safe="")
        strand = "NA" if source.moleculeType == "protein" else f"{source.strand:+d}"
        segments = ",".join(f"{start}-{end}" for start, end in source.selection.segments)
        description = (
            f"{name} revision={revision} moleculeType={source.moleculeType} strand={strand} "
            f"segments={segments} coords=0-based-half-open"
        )
        if span != (0, len(source)):
            description += f" input_span={span[0]}-{span[1]}"
        if source.selection.featureId is not None:
            feature = re.sub(r"[^\w.-]+", "_", source.featureLabel or "").strip("_") or "feature"
            featureId = quote(source.selection.featureId, safe="")
            description += f" feature={feature} feature_id={featureId}"
        records.append(SeqRecord(Seq(aligned), id=rowId, description=description).format("fasta"))
    return "".join(records)


def _gapBoundaries(positions: tuple[int, ...], offset: int, strand: int) -> tuple[int, ...]:
    if offset == 0:
        return (positions[0] + (strand == -1),)
    preceding = positions[offset - 1] + (strand == 1)
    if offset == len(positions):
        return (preceding,)
    following = positions[offset] + (strand == -1)
    return (preceding,) if preceding == following else (preceding, following)


def _alignedRows(reference: str, query: str, path: _Path) -> tuple[str, str]:
    referenceChunks = []
    queryChunks = []
    for (refStart, queryStart), (refEnd, queryEnd) in pairwise(path):
        span = max(refEnd - refStart, queryEnd - queryStart)
        referenceChunks.append(reference[refStart:refEnd] or "-" * span)
        queryChunks.append(query[queryStart:queryEnd] or "-" * span)
    return "".join(referenceChunks), "".join(queryChunks)


def _summarize(
    reference: AlignmentInput,
    query: AlignmentInput,
    settings: AlignmentSettings,
    pathResult: _PathResult,
    isCanceled: Callable[[], bool] | None,
) -> AlignmentResult:
    score, algorithm, path = pathResult
    referenceAligned, queryAligned = _alignedRows(reference.sequence, query.sequence, path)
    refStart, queryStart = path[0] if path else (0, 0)
    refEnd, queryEnd = path[-1] if path else (0, 0)
    refOffset, queryOffset = refStart, queryStart
    refPositions, queryPositions = alignmentSourcePositions(reference), alignmentSourcePositions(query)
    columns = []
    differences: list[AlignmentDifference] = []
    paired = matches = 0
    for index, (refBase, queryBase) in enumerate(zip(referenceAligned, queryAligned, strict=True)):
        if index % _CANCEL_CHECK_COLUMNS == 0:
            _checkCanceled(isCanceled)
        refPosition = refPositions[refOffset] if refBase != "-" else None
        queryPosition = queryPositions[queryOffset] if queryBase != "-" else None
        columns.append(AlignmentColumn(
            refPosition, queryPosition,
            _gapBoundaries(refPositions, refOffset, reference.strand)
            if refPosition is None else (),
            _gapBoundaries(queryPositions, queryOffset, query.strand)
            if queryPosition is None else (),
        ))
        refOffset += refPosition is not None
        queryOffset += queryPosition is not None
        if refPosition is not None and queryPosition is not None:
            paired += 1
        if refBase == queryBase:
            matches += 1
            continue
        kind: DifferenceKind = "substitution"
        if refPosition is None:
            kind = "insertion"
        elif queryPosition is None:
            kind = "deletion"
        if differences and differences[-1].kind == kind and differences[-1].end == index:
            previous = differences[-1]
            differences[-1] = AlignmentDifference(kind, previous.start, index + 1)
        else:
            differences.append(AlignmentDifference(kind, index, index + 1))
    _checkCanceled(isCanceled)
    return AlignmentResult(
        reference, query, settings, score, algorithm, referenceAligned, queryAligned,
        (refStart, refEnd), (queryStart, queryEnd),
        tuple(columns), tuple(differences), paired, matches,
        substitutionMatrix=(
            PROTEIN_SUBSTITUTION_MATRIX if reference.moleculeType == "protein" else None
        ),
    )


def alignPair(
    reference: AlignmentInput,
    query: AlignmentInput,
    settings: AlignmentSettings = AlignmentSettings(),
    *,
    isCanceled: Callable[[], bool] | None = None,
) -> AlignmentResult:
    """Align a single pair and take the first native traceback without enumerating ties.

    The score matrix is bounded by (reference length + 1) × (query length + 1).
    Local and fit alignments with no positive scoring span have zero columns and coverage.
    For cancellable calls, larger score matrices run in a child process that is
    terminated on cancellation. The callback runs on the calling thread.

    Raises:
        AlignmentCanceled: The caller canceled while the comparison was running.
        ValueError: The inputs differ in molecule type or exceed a supported work bound.
        RuntimeError: The isolated engine exited without returning a result.
    """
    _checkCanceled(isCanceled)
    if reference.moleculeType != query.moleculeType:
        raise ValueError("Choose a reference and query of the same molecule type.")
    _checkInputLength(len(reference))
    _checkInputLength(len(query))
    if settings.circular and settings.mode == "global":
        query = rotateCircularQueryInput(reference.sequence, query)
    rawCells = (len(reference) + 1) * (len(query) + 1)
    if isCanceled is not None and rawCells > _INLINE_CELLS:
        path = _cancellablePath(
            reference.sequence, query.sequence, settings, reference.moleculeType, isCanceled,
        )
    else:
        path = _computePairwisePath(
            reference.sequence, query.sequence, settings, reference.moleculeType, isCanceled,
        )
    _checkCanceled(isCanceled)
    return _summarize(reference, query, settings, path, isCanceled)


@lru_cache(maxsize=64)
def _codonLookup(tableId: int) -> dict[str, str]:
    table = CodonTable.unambiguous_dna_by_id[tableId]
    return table.forward_table | dict.fromkeys(table.stop_codons, "*")


@lru_cache(maxsize=4096)
def _codonAssignments(dnaTriplet: str, tableId: int) -> tuple[str, frozenset[str]]:
    lookup = _codonLookup(tableId)
    if dnaTriplet in lookup:
        residue = lookup[dnaTriplet]
        return residue, frozenset((residue,))
    assignments = frozenset(CodonTable.list_possible_proteins(
        dnaTriplet, lookup, IUPACData.ambiguous_dna_values,
    ))
    symbol = next(iter(assignments)) if len(assignments) == 1 else str(
        Seq(dnaTriplet).translate(table=tableId)
    )
    return symbol, assignments


def _validateAlignmentFrame(frame: AlignmentFrame) -> None:
    if frame not in ("source", "off", -3, -2, -1, 1, 2, 3) or type(frame) not in (int, str):
        raise ValueError("Choose source, off or a reading frame from +1 to +3 or −1 to −3.")


def _anchorPairedIndexes(
    referenceAligned: str,
    queryAligned: str,
    referenceSpan: SelectionSegment,
    querySpan: SelectionSegment,
) -> tuple[tuple[int, int] | None, tuple[int, int] | None]:
    """Return the first and last paired (reference, query) input indexes across the alignment."""
    refIndex, queryIndex = referenceSpan[0], querySpan[0]
    firstPaired: tuple[int, int] | None = None
    lastPaired: tuple[int, int] | None = None
    for refBase, queryBase in zip(referenceAligned, queryAligned, strict=True):
        hasRef = refBase != "-"
        hasQuery = queryBase != "-"
        if hasRef and hasQuery:
            pair = (refIndex, queryIndex)
            if firstPaired is None:
                firstPaired = pair
            lastPaired = pair
        if hasRef:
            refIndex += 1
        if hasQuery:
            queryIndex += 1
    return firstPaired, lastPaired


def _anchoredQueryOffset(
    result: AlignmentResult,
    refOffset: int,
    reverse: bool,
    firstPaired: tuple[int, int],
    lastPaired: tuple[int, int],
) -> int:
    if not reverse:
        refFirst, queryFirst = firstPaired
        return (queryFirst - ((refFirst - refOffset) % 3)) % 3
    refLast, queryLast = lastPaired
    refRev = len(result.reference.sequence) - 1 - refLast
    queryRev = len(result.query.sequence) - 1 - queryLast
    return (queryRev - ((refRev - refOffset) % 3)) % 3


def _unannotatedQueryDescription(
    query: AlignmentInput,
    tableId: int,
    codingOffset: int,
    reverse: bool,
    *,
    anchoredToReference: bool,
    inheritedTable: bool,
) -> str:
    region = {"orf": "ORF", "gene": "Gene"}.get(query.sourceFeatureType, "Whole record")
    if anchoredToReference:
        strandFrame = f"-{codingOffset + 1}" if reverse else f"+{codingOffset + 1}"
        frameLabel = f"anchored to reference ({strandFrame})"
    else:
        frameLabel = "assumed +1"
    codeLabel = (
        f"Genetic code {tableId} (inherited from reference)"
        if inheritedTable else f"Genetic code {tableId}"
    )
    return f"{region} · {frameLabel} · {codeLabel}"


def alignmentFrameInfo(
    result: AlignmentResult,
    frame: AlignmentFrame = "source",
) -> tuple[ResolvedAlignmentFrame, ResolvedAlignmentFrame]:
    """Resolve reading frame, coding offset, genetic code, and provenance for both aligned rows."""
    _validateAlignmentFrame(frame)
    reference, query = result.reference, result.query
    if reference.moleculeType == "protein" or query.moleculeType == "protein":
        return (
            ResolvedAlignmentFrame(
                None, None, False, False, False,
                reference.sourceTranslationProblem or "Protein sequences have no codon frames.",
                reference.sourceTranslationProblem or "Translation unavailable.",
            ),
            ResolvedAlignmentFrame(
                None, None, False, False, False,
                query.sourceTranslationProblem or "Protein sequences have no codon frames.",
                query.sourceTranslationProblem or "Translation unavailable.",
            ),
        )
    if frame == "off":
        off = ResolvedAlignmentFrame(None, None, False, False, False, None, "Translation off.")
        return off, off

    firstPaired, lastPaired = _anchorPairedIndexes(
        result.referenceAligned, result.queryAligned, result.referenceSpan, result.querySpan,
    )
    if frame != "source":
        explicitOffset = abs(frame) - 1
        explicitReverse = frame < 0
        refInfo = ResolvedAlignmentFrame(
            1, explicitOffset, explicitReverse, False, False, None,
            f"User-selected explicit frame {frame:+d} · Genetic code 1",
        )
        if firstPaired is not None and lastPaired is not None:
            queryOffset = _anchoredQueryOffset(
                result, explicitOffset, explicitReverse, firstPaired, lastPaired,
            )
            queryOffsetLabel = f"-{queryOffset + 1}" if explicitReverse else f"+{queryOffset + 1}"
            queryInfo = ResolvedAlignmentFrame(
                1, queryOffset, explicitReverse, True, False, None,
                f"User-selected explicit frame {frame:+d} · anchored to reference ({queryOffsetLabel}) · Genetic code 1",
            )
        else:
            queryInfo = ResolvedAlignmentFrame(
                1, explicitOffset, explicitReverse, False, False, None,
                f"User-selected explicit frame {frame:+d} · Genetic code 1",
            )
        return refInfo, queryInfo

    refTable = reference.sourceTranslationTable
    refOffset = reference.codingOffset
    if refTable is None or refOffset is None:
        refProblem = reference.sourceTranslationProblem
        refInfo = ResolvedAlignmentFrame(
            None, None, False, False, False, refProblem, refProblem or "Translation unavailable.",
        )
    else:
        refReverse = reference.selection.wholeFeature and reference.reverseComplement
        refInfo = ResolvedAlignmentFrame(
            refTable, refOffset, refReverse, False, False, None,
            reference.frameDescription("source"),
        )

    queryTable = query.sourceTranslationTable
    queryOffset = query.codingOffset
    if queryTable is None or queryOffset is None:
        queryProblem = query.sourceTranslationProblem
        return refInfo, ResolvedAlignmentFrame(
            None, None, False, False, False,
            queryProblem, queryProblem or "Translation unavailable.",
        )
    if query.sourceFeatureType == "cds":
        queryReverse = query.selection.wholeFeature and query.reverseComplement
        return refInfo, ResolvedAlignmentFrame(
            queryTable, queryOffset, queryReverse, False, False, None,
            query.frameDescription("source"),
        )

    refValidCds = (
        reference.sourceFeatureType == "cds"
        and refInfo.tableId is not None
        and reference.sourceTranslationProblem is None
    )
    inheritedTable = False
    if not query.tableDeclared and refValidCds:
        queryTable = refInfo.tableId
        inheritedTable = True

    if (
        refInfo.tableId is not None
        and refInfo.codingOffset is not None
        and firstPaired is not None
        and lastPaired is not None
    ):
        queryReverse = refInfo.reverse
        queryOffset = _anchoredQueryOffset(
            result, refInfo.codingOffset, queryReverse, firstPaired, lastPaired,
        )
        anchoredToReference = True
    else:
        queryReverse = query.selection.wholeFeature and query.reverseComplement
        queryOffset = query.codingOffset
        anchoredToReference = False

    queryInfo = ResolvedAlignmentFrame(
        queryTable,
        queryOffset,
        queryReverse,
        anchoredToReference,
        inheritedTable,
        None,
        _unannotatedQueryDescription(
            query, queryTable, queryOffset, queryReverse,
            anchoredToReference=anchoredToReference, inheritedTable=inheritedTable,
        ),
    )
    return refInfo, queryInfo


def _translationTrack(
    source: AlignmentInput,
    aligned: str,
    span: SelectionSegment,
    frameInfo: ResolvedAlignmentFrame,
) -> list[AlignmentCodon | None]:
    track: list[AlignmentCodon | None] = [None] * len(aligned)
    tableId = frameInfo.tableId
    offset = frameInfo.codingOffset
    if tableId is None or offset is None or not aligned:
        return track
    reverse = frameInfo.reverse
    sequence = (
        reverseComplementBases(source.sequence, source.moleculeType) if reverse else source.sequence
    )
    positions = alignmentSourcePositions(source)
    columns = [column for column, base in enumerate(aligned) if base != "-"]
    start, end = span
    for index in range(offset, len(sequence) - 2, 3):
        if reverse:
            first = len(sequence) - index - 1
            sourceIndexes = first, first - 1, first - 2
        else:
            sourceIndexes = index, index + 1, index + 2
        first, middle, last = sourceIndexes
        if not (start <= first < end and start <= last < end):
            continue
        footprint = columns[first - start], columns[middle - start], columns[last - start]
        triplet = sequence[index:index + 3]
        symbol, assignments = _codonAssignments(triplet.replace("U", "T"), tableId)
        track[footprint[1]] = AlignmentCodon(
            symbol, triplet, footprint, (positions[first], positions[middle], positions[last]),
            assignments=assignments,
        )
    return track


def alignmentTranslations(
    result: AlignmentResult, frame: AlignmentFrame = "source",
) -> tuple[tuple[AlignmentCodon | None, ...], tuple[AlignmentCodon | None, ...]]:
    """Translate selected ungapped inputs and project complete codons to the result.

    Each track is indexed by alignment column. Codons occupy their middle
    base's column and keep all three column and source indexes. In source mode,
    an annotated CDS query keeps its own coding offset, strand, and genetic
    code; an unannotated query anchors its reading frame to the aligned
    reference at the first paired column (forward) or last paired column
    (reverse) and inherits a valid reference CDS's genetic code when the query
    has no declared code. Explicit frames anchor all queries to the reference
    frame using standard code 1. Ungapped inputs are translated linearly so
    internal indels remain visibly frameshifted. Effects compare all possible
    ordinary codon assignments at matching footprints, including stop. A protein
    input or off frame returns None at each column.
    """
    refFrame, queryFrame = alignmentFrameInfo(result, frame)
    reference = _translationTrack(
        result.reference, result.referenceAligned, result.referenceSpan, refFrame,
    )
    query = _translationTrack(
        result.query, result.queryAligned, result.querySpan, queryFrame,
    )
    for column, (refCodon, queryCodon) in enumerate(zip(reference, query, strict=True)):
        if refCodon is None or queryCodon is None or refCodon.footprint != queryCodon.footprint:
            continue
        if refCodon.assignments.isdisjoint(queryCodon.assignments):
            effect: CodonEffect = "changed"
        elif len(refCodon.assignments) > 1 or len(queryCodon.assignments) > 1:
            effect = "unknown"
        elif refCodon.triplet != queryCodon.triplet:
            effect = "synonymous"
        else:
            effect = "unchanged"
        reference[column] = replace(refCodon, effect=effect)
        query[column] = replace(queryCodon, effect=effect)
    return tuple(reference), tuple(query)
