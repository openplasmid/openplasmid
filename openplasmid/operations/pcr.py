"""Evaluate a pair of existing DNA primers on one immutable template."""

from collections.abc import Callable, Iterator
from copy import deepcopy
from dataclasses import dataclass, replace
from datetime import datetime, timezone
from itertools import pairwise
import re
from typing import Literal
from uuid import uuid4

from Bio.Data.IUPACData import ambiguous_dna_values
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.cds_annotations import (
    CdsProjection, PARTIAL_QUALIFIER, appendQualifierValues, exactLocalParts, hasSourceMetadata,
    protectProductException, retireProteinIdentity, shouldReverseUnstrandedJoin, supportedPeptide,
)
from openplasmid.domain.coordinates import SelectionSegment, SequenceSelection
from openplasmid.domain.fragment_annotations import (
    AnnotationPlacement,
    FragmentFeatureMapping,
    groupCircularAnnotationPlacements,
    hasPartialQualifier,
    uncertainCircularJoinBreak,
)
from openplasmid.domain.fragments import DuplexGeometry, FragmentEnd, FragmentSpan
from openplasmid.domain.primers import (
    PrimerBinding,
    PrimerChemistry,
    PrimerEntry,
    PrimerRevision,
    PrimerStrand,
    isSupportedPrimerModification,
)
from openplasmid.domain.provenance import OutputReference
from openplasmid.domain.sequence import SequenceRevision, UNMETHYLATED_DNA
from openplasmid.domain.validation import DEFINITE_DNA_BASES, isValidIdentity, isValidSpan
from openplasmid.operations.conversion import (
    complementBases,
    extractSegmentsSequence,
    reverseComplementBases,
)


# Version 3 projects uncertain circular joins by physical adjacency and retains inherited partiality.
# Version 4 tests circular joins against their original, unclipped intervals.
# Version 5 reverses unstranded join order on a reverse-oriented product.
# Version 6 projects coding ends, phase, translation exceptions and protein identity.
# Version 7 marks in vitro PCR products as unmethylated (Dam-/Dcm-/CpG-).
# Version 8 detects off-target single-primer inverted-repeat amplicons (F×F and R×R).
PCR_ENGINE_VERSION = "8"
_SUPPORTED_ENGINE_VERSIONS = ("1", "2", "3", "4", "5", "6", "7", PCR_ENGINE_VERSION)
_LEGACY_NO_SINGLE_PRIMER_VERSIONS = ("1", "2", "3", "4", "5", "6", "7")
_MAX_TOTAL_PRODUCT_BP = 8_000_000
_MAX_FEATURE_PROJECTIONS = 1_000_000
_MAX_MUTAGENIC_INDEL_BP = 12
_MIN_INDEL_UPSTREAM_ARM_BP = 8
PCR_ASSUMPTIONS = (
    "Scope: one complete selected template; the target is recorded for context.",
    "Exact binding requires the complete 3′ annealing segment with unambiguous DNA bases.",
    "Both template orientations are searched for the entered primer pair.",
    "Same-oligo pairing requires identical entered oligos; equivalent duplexes are counted once.",
    "Products use the entered forward primer's orientation and allow one traversal of a circle.",
    "Mature complementary duplex is modeled; end geometry and chemistry are unknown.",
    "Templates with unknown strand state are interpreted as duplex DNA.",
    f"Run materialization limits: {_MAX_TOTAL_PRODUCT_BP:,} total product bp and "
    f"{_MAX_FEATURE_PROJECTIONS:,} source feature projections.",
)
_SEARCH_CHUNK_BP = 16_384
_AMBIGUOUS_TEMPLATE = (
    "Ambiguous template positions are excluded from exact binding and retained in product interiors."
)
_SINGLE_PRIMER_RUN_WARNING = (
    "Single-primer inverted-repeat amplification detected (one primer binds both strands in inward orientation)."
)

PcrStatus = Literal[
    "completed", "invalid", "unavailable", "unsupported", "canceled", "capped", "failed",
]
PcrSourceRole = Literal["template", "forwardPrimer", "reversePrimer"]
_Pairing = tuple[PrimerBinding, PrimerBinding, tuple[SelectionSegment, ...]]


PcrEndMode = Literal["unknown", "blunt", "taq_3prime_a"]


@dataclass(frozen=True, slots=True)
class PcrSettings:
    """Size, binding, overlap, end chemistry, annotation and work limits for a PCR search."""

    bindingMode: str = "exact"
    minProductBp: int = 1
    maxProductBp: int = 100_000
    maxTemplateBp: int = 1_000_000
    maxBindings: int = 4096
    maxPairings: int = 100_000
    maxProducts: int = 256
    chemistry: PrimerChemistry | None = PrimerChemistry()
    maxMismatches: int = 0
    minSeedBp: int = 10
    autoSplitTail: bool = False
    allowOverlappingProducts: bool = False
    annotatePrimers: bool = False
    endMode: PcrEndMode = "unknown"
    allowStickyTemplate: bool = True
    allowDegenerate: bool = False

    def __post_init__(self) -> None:
        if type(self.bindingMode) is not str or not self.bindingMode.strip():
            raise ValueError("PCR settings need a binding mode.")
        limits = (
            (self.minProductBp, self.maxProductBp, 100_000, "Product size range (bp)"),
            (1, self.maxTemplateBp, _MAX_TOTAL_PRODUCT_BP, "Template limit (bp)"),
            (1, self.maxBindings, 4096, "Binding site limit"),
            (1, self.maxPairings, 100_000, "Site pairing limit"),
            (1, self.maxProducts, 256, "Product count limit"),
        )
        for low, high, ceiling, label in limits:
            if type(low) is not int or type(high) is not int or not 1 <= low <= high <= ceiling:
                raise ValueError(f"{label} requires integer bounds between 1 and {ceiling:,}.")
        if self.chemistry is not None and not isinstance(self.chemistry, PrimerChemistry):
            raise ValueError("PCR settings need valid primer chemistry.")
        if type(self.maxMismatches) is not int or not 0 <= self.maxMismatches <= 5:
            raise ValueError("Allowed mismatches must be an integer between 0 and 5.")
        if type(self.minSeedBp) is not int or not 4 <= self.minSeedBp <= 30:
            raise ValueError("Minimum 3′ seed length must be an integer between 4 and 30 bp.")
        if self.endMode not in ("unknown", "blunt", "taq_3prime_a"):
            raise ValueError(f"Unsupported PCR end mode: {self.endMode!r}.")
        for flag in (
            "autoSplitTail", "allowOverlappingProducts", "annotatePrimers",
            "allowStickyTemplate", "allowDegenerate",
        ):
            if type(getattr(self, flag)) is not bool:
                raise ValueError(f"PCR setting {flag} must be a boolean.")


@dataclass(frozen=True, slots=True)
class PcrSourceMapping:
    """Map one exact half-open source span onto a half-open product span.

    Primer-source spans use each oligo's complete 5′→3′ sequence. Primer and
    template mappings overlap at the two exact annealing footprints.
    """

    role: PcrSourceRole
    sourceRevisionId: str
    sourceSpan: SelectionSegment
    productSpan: SelectionSegment
    orientation: PrimerStrand

    def __post_init__(self) -> None:
        if type(self.role) is not str or self.role not in ("template", "forwardPrimer", "reversePrimer"):
            raise ValueError("Unknown PCR source mapping role.")
        if not isValidIdentity(self.sourceRevisionId):
            raise ValueError("A PCR mapping needs a source revision.")
        if type(self.orientation) is not int or self.orientation not in (1, -1):
            raise ValueError("A PCR source mapping orientation must be +1 or -1.")
        for span in (self.sourceSpan, self.productSpan):
            if not isValidSpan(span):
                raise ValueError("A PCR mapping span must be a nonempty interval.")
        if self.sourceSpan[1] - self.sourceSpan[0] != self.productSpan[1] - self.productSpan[0]:
            raise ValueError("An exact PCR mapping preserves the length of its source span.")


@dataclass(frozen=True, slots=True)
class PcrProduct:
    """A linear PCR product identified by the pair of primer bindings that produced it."""

    operationId: str
    outputKey: str
    revision: SequenceRevision
    orientation: PrimerStrand
    sourceSegments: tuple[SelectionSegment, ...]
    forwardBinding: PrimerBinding
    reverseBinding: PrimerBinding
    sourceMappings: tuple[PcrSourceMapping, ...]
    featureMappings: tuple[FragmentFeatureMapping, ...]
    warnings: tuple[str, ...] = ()

    def targetCoverage(self, target: SequenceSelection) -> tuple[int, int]:
        """Count covered and selected distinct template bases; tails contribute no bases."""
        if target.revisionId != self.templateRevisionId:
            raise ValueError("The target belongs to a different template revision.")
        mergedSources: list[tuple[int, int]] = []
        for left, right in sorted(self.sourceSegments):
            if right <= left:
                continue
            if mergedSources and left <= mergedSources[-1][1]:
                mergedSources[-1] = (mergedSources[-1][0], max(mergedSources[-1][1], right))
            else:
                mergedSources.append((left, right))
        covered = total = previousEnd = 0
        for rawStart, end in sorted(target.segments):
            start = max(rawStart, previousEnd)
            if end <= start:
                continue
            total += end - start
            covered += sum(max(0, min(end, right) - max(start, left))
                           for left, right in mergedSources)
            previousEnd = end
        return covered, total

    @property
    def sizeBp(self) -> int:
        """Return full product length, including the two primer tails."""
        return len(self.revision)

    @property
    def templateRevisionId(self) -> str:
        """Return the ID of the template revision used to evaluate primer binding."""
        return self.forwardBinding.templateRevisionId


@dataclass(frozen=True, slots=True)
class PcrRun:
    """The input revisions, settings, primer bindings and products recorded for one PCR run."""

    operationId: str
    createdAt: str
    template: SequenceRevision
    forwardPrimer: PrimerRevision
    reversePrimer: PrimerRevision
    target: SequenceSelection | None
    settings: PcrSettings
    status: PcrStatus
    bindings: tuple[PrimerBinding, ...]
    products: tuple[PcrProduct, ...]
    warnings: tuple[str, ...]
    engineVersion: str = PCR_ENGINE_VERSION
    assumptions: tuple[str, ...] = PCR_ASSUMPTIONS

    @property
    def bindingModeLabel(self) -> str:
        """The recorded search policy for result descriptions and figures."""
        if self.settings.bindingMode == "mismatch" or self.settings.maxMismatches > 0:
            return "mismatch-tolerant"
        return "exact-match"


def _effectivePrimerSpec(
    role: str,
    primer: PrimerRevision,
    binding: PrimerBinding | None,
    templateSequence: str,
) -> tuple[PrimerEntry, str | None]:
    """Resolve the active Cycle-1 PrimerEntry and mismatch template complement for one primer."""
    if binding is None:
        return PrimerEntry.fromRevision(role, primer), None
    entry = PrimerEntry(
        role,
        binding.annealingSequence,
        binding.tailSequence,
        primer.modifications,
        allowDegenerate=primer.allowDegenerate,
    )
    footprint = extractSegmentsSequence(templateSequence, binding.sourceSegments, strand=binding.strand).upper()
    annealing = binding.annealingSequence.upper()
    if (
        binding.mismatches > 0
        and len(footprint) == len(annealing)
        and not (set(footprint) | set(annealing)) - DEFINITE_DNA_BASES
    ):
        return entry, complementBases(footprint, "DNA")
    return entry, None


def effectiveRunPrimerSpecs(
    run: PcrRun,
) -> tuple[tuple[PrimerEntry, str | None], tuple[PrimerEntry, str | None]]:
    """Return active Cycle-1 (PrimerEntry, templateComplement) specs for forward and reverse primers."""
    def resolveBinding(primer: PrimerRevision, productBinding: PrimerBinding | None) -> PrimerBinding | None:
        if productBinding is not None:
            return productBinding
        matches = [binding for binding in run.bindings if binding.primerRevisionId == primer.revisionId]
        return matches[0] if len(matches) == 1 else None

    firstProduct = run.products[0] if run.products else None
    fwdBinding = resolveBinding(run.forwardPrimer, firstProduct.forwardBinding if firstProduct is not None else None)
    revBinding = resolveBinding(run.reversePrimer, firstProduct.reverseBinding if firstProduct is not None else None)
    templateSequence = run.template.sequence
    return (
        _effectivePrimerSpec("Forward", run.forwardPrimer, fwdBinding, templateSequence),
        _effectivePrimerSpec("Reverse", run.reversePrimer, revBinding, templateSequence),
    )


class _SearchStopped(Exception):
    def __init__(self, status: PcrStatus, message: str) -> None:
        super().__init__(message)
        self.status = status


def pcrTemplateUnavailableReason(
    template: SequenceRevision, *, allowStickyTemplate: bool = True,
) -> str:
    """Return the template's molecule, topology or duplex limitation for PCR."""
    if template.moleculeType != "DNA" or template.topology not in ("linear", "circular"):
        return "Select DNA with an explicit linear or circular topology."
    geometry = template.duplexGeometry
    if not allowStickyTemplate and geometry is not None and len(geometry.pairedSpan) != len(template):
        return (
            "Template geometry has unpaired ends. "
            "Enable 'Allow sticky-ended template' in PCR settings to amplify the paired duplex."
        )
    return ""


def _checkApplicability(
    template: SequenceRevision, forward: PrimerRevision, reverse: PrimerRevision,
    target: SequenceSelection | None, settings: PcrSettings,
) -> None:
    if target is not None and (
        target.revisionId != template.revisionId
        or max(target.anchor, target.caret) > len(template)
        or any(end > len(template) for _, end in target.segments)
    ):
        raise _SearchStopped("invalid", "The target must belong to the exact template revision.")
    if forward.revisionId == reverse.revisionId and forward != reverse:
        raise _SearchStopped("invalid", "A primer revision ID identifies conflicting oligos.")
    if settings.bindingMode not in ("exact", "mismatch"):
        raise _SearchStopped("unavailable", "Only exact and mismatch binding modes are available.")
    templateProblem = pcrTemplateUnavailableReason(
        template, allowStickyTemplate=settings.allowStickyTemplate,
    )
    if templateProblem:
        raise _SearchStopped("unsupported", templateProblem)
    nonPhosMods = tuple(
        m for m in (*forward.modifications, *reverse.modifications)
        if not isSupportedPrimerModification(m)
    )
    if nonPhosMods:
        raise _SearchStopped("unsupported", "Primer modifications are outside the exact DNA model.")
    if len(template) > settings.maxTemplateBp:
        raise _SearchStopped("capped", f"Template exceeds the {settings.maxTemplateBp:,} bp limit.")


def _segments(
    start: int, width: int, length: int, orientation: PrimerStrand,
) -> tuple[SelectionSegment, ...]:
    end = start + width
    if end <= length:
        return ((start, end),)
    segments = ((start, length), (0, end - length))
    return segments if orientation == 1 else segments[::-1]


def _findStarts(
    sequence: str, motif: str, circular: bool, checkpoint: Callable[[], None],
) -> Iterator[int]:
    length, width = len(sequence), len(motif)
    if width > length:
        return
    search = sequence + sequence[:width - 1] if circular else sequence
    lastStart = length if circular else length - width + 1
    for blockStart in range(0, lastStart, _SEARCH_CHUNK_BP):
        blockEnd = min(blockStart + _SEARCH_CHUNK_BP, lastStart) + width - 1
        checkpoint()
        position = search.find(motif, blockStart, blockEnd)
        while position >= 0:
            yield position
            checkpoint()
            position = search.find(motif, position + 1, blockEnd)


def _segmentsOverlapping(
    start: int, span: int, length: int, orientation: PrimerStrand,
) -> tuple[SelectionSegment, ...]:
    """Build ordered template segments supporting >360° circular traversal (overlapping SDM L+k)."""
    if span <= length:
        return _segments(start, span, length, orientation)
    extra = span - length
    if start == 0:
        segments: tuple[SelectionSegment, ...] = ((0, length), (0, extra))
    elif start + extra <= length:
        segments = ((start, length), (0, start + extra))
    else:
        segments = ((start, length), (0, length), (0, start + extra - length))
    return segments if orientation == 1 else segments[::-1]


_IUPAC_EXPAND = {k: frozenset(v) for k, v in ambiguous_dna_values.items() if k != "X"}


def _primerBaseMatchesTemplate(primerBase: str, templateBase: str) -> bool:
    """Match a primer base (including IUPAC ambiguity) against a definite template base only."""
    if templateBase not in DEFINITE_DNA_BASES:
        return False
    allowed = _IUPAC_EXPAND.get(primerBase)
    return allowed is not None and templateBase in allowed


def bindingMismatchPositions(annealing: str, footprint: str) -> tuple[int, ...]:
    """One-based positions differing from the oriented, recorded template footprint."""
    return tuple(
        position for position, (primer, base) in enumerate(zip(annealing, footprint.upper(), strict=True), 1)
        if not _primerBaseMatchesTemplate(primer, base)
    )


def _matchFromThreePrime(
    query: str, templateWindow: str, *, maxMismatches: int, minSeedBp: int, autoSplitTail: bool,
) -> tuple[int, int] | None:
    """Evaluate 3'-anchored hybridization with 3-bp upstream lookahead for internal mismatches.

    Returns ``(matchedLen, mismatchCount)`` or ``None`` if the 3' seed fails.
    """
    qLen = len(query)
    if qLen < minSeedBp or len(templateWindow) < qLen:
        return None
    # Strict 3'-end seed match (zero mismatches allowed in the 3'-most minSeedBp bases).
    for offset in range(1, minSeedBp + 1):
        if not _primerBaseMatchesTemplate(query[qLen - offset], templateWindow[qLen - offset]):
            return None
    mismatches = 0
    matched = minSeedBp
    idx = qLen - minSeedBp - 1
    while idx >= 0:
        if _primerBaseMatchesTemplate(query[idx], templateWindow[idx]):
            matched += 1
            idx -= 1
            continue
        # Bridge an internal mismatch cluster (up to remainingBudget mismatches) only if
        # at least 3 contiguous bases match immediately upstream, or (when autoSplitTail=False)
        # the remaining 5'-terminal bases fit within remainingBudget.
        remainingBudget = maxMismatches - mismatches
        if remainingBudget >= 1:
            clusterMismatches = 1
            upstreamMatches = 0
            cursor = idx - 1
            while cursor >= 0 and upstreamMatches < 3:
                if _primerBaseMatchesTemplate(query[cursor], templateWindow[cursor]):
                    upstreamMatches += 1
                else:
                    clusterMismatches += 1
                    upstreamMatches = 0
                    if clusterMismatches > remainingBudget:
                        break
                cursor -= 1
            if upstreamMatches >= 3 and clusterMismatches <= remainingBudget:
                span = idx - (cursor + upstreamMatches)
                mismatches += clusterMismatches
                matched += span
                idx -= span
                continue
            if not autoSplitTail and cursor < 0 and clusterMismatches <= remainingBudget:
                span = idx + 1
                mismatches += clusterMismatches
                matched += span
                idx = -1
                continue
        break
    if not autoSplitTail and matched < qLen:
        return None
    return matched, mismatches


def _extendedTemplateWindow(
    sequence: str, *, circular: bool, strand: PrimerStrand, threePrimePos: int, windowLen: int,
) -> str:
    """Extract a 3'-anchored template window oriented 5'->3' relative to the primer."""
    length = len(sequence)
    if strand == 1:
        if circular:
            return "".join(sequence[(threePrimePos - windowLen + k) % length] for k in range(windowLen))
        return sequence[max(0, threePrimePos - windowLen) : threePrimePos]
    if circular:
        raw = "".join(sequence[(threePrimePos + k) % length] for k in range(windowLen))
    else:
        raw = sequence[threePrimePos : min(length, threePrimePos + windowLen)]
    return reverseComplementBases(raw, "DNA")


def _matchIndelFromThreePrime(
    query: str, templateWindow: str, *, maxMismatches: int, minSeedBp: int,
) -> tuple[int, int] | None:
    """Evaluate bounded 3'-anchored hybridization with a single 1..12 bp insertion or deletion."""
    qLen = len(query)
    tLen = len(templateWindow)
    maxRightLen = min(qLen - _MIN_INDEL_UPSTREAM_ARM_BP, tLen - _MIN_INDEL_UPSTREAM_ARM_BP)
    if minSeedBp < 1 or maxRightLen < minSeedBp:
        return None
    for offset in range(1, minSeedBp + 1):
        if not _primerBaseMatchesTemplate(query[qLen - offset], templateWindow[tLen - offset]):
            return None

    cumRightMm = 0
    validRightArms: list[tuple[int, int]] = []
    for k in range(maxRightLen):
        matched = _primerBaseMatchesTemplate(query[qLen - 1 - k], templateWindow[tLen - 1 - k])
        if not matched:
            cumRightMm += 1
            if cumRightMm > maxMismatches:
                break
        rightLen = k + 1
        if rightLen >= minSeedBp and matched:
            validRightArms.append((rightLen, cumRightMm))

    if not validRightArms:
        return None

    def scoreUpstreamArm(qEnd: int, tEnd: int, armLen: int) -> tuple[int, int] | None:
        if not _primerBaseMatchesTemplate(query[qEnd - 1], templateWindow[tEnd - 1]):
            return None
        leftMm = 0
        run = 0
        longestRun = 0
        qStart = qEnd - armLen
        tStart = tEnd - armLen
        for offset in range(armLen):
            if _primerBaseMatchesTemplate(query[qStart + offset], templateWindow[tStart + offset]):
                run += 1
                if run > longestRun:
                    longestRun = run
            else:
                leftMm += 1
                run = 0
        return leftMm, longestRun

    bestKey: tuple[int, int, int] | None = None
    bestHit: tuple[int, int] | None = None
    for rightLen, rightMm in validRightArms:
        for gapLen in range(1, _MAX_MUTAGENIC_INDEL_BP + 1):
            # 1. Primer insertion: extra gapLen bases in query relative to templateWindow.
            insLeftLen = qLen - rightLen - gapLen
            if insLeftLen >= _MIN_INDEL_UPSTREAM_ARM_BP and tLen >= rightLen + insLeftLen:
                scored = scoreUpstreamArm(insLeftLen, tLen - rightLen, insLeftLen)
                if scored is not None:
                    leftMm, longestRun = scored
                    totalMm = rightMm + leftMm
                    if totalMm <= maxMismatches and longestRun >= 3:
                        key = (totalMm, gapLen, -rightLen)
                        if bestKey is None or key < bestKey:
                            bestKey = key
                            bestHit = (rightLen, rightMm)

            # 2. Template deletion: gapLen bases in templateWindow skipped by query.
            delLeftLen = qLen - rightLen
            if delLeftLen >= _MIN_INDEL_UPSTREAM_ARM_BP and tLen >= rightLen + gapLen + delLeftLen:
                scored = scoreUpstreamArm(delLeftLen, tLen - rightLen - gapLen, delLeftLen)
                if scored is not None:
                    leftMm, longestRun = scored
                    totalMm = rightMm + leftMm
                    if totalMm <= maxMismatches and longestRun >= 3:
                        key = (totalMm, gapLen, -rightLen)
                        if bestKey is None or key < bestKey:
                            bestKey = key
                            bestHit = (rightLen, rightMm)
    return bestHit


def _hasVerifiedIndelBinding(
    template: SequenceRevision,
    primer: PrimerRevision,
    binding: PrimerBinding,
    settings: PcrSettings,
) -> bool:
    """Confirm a recorded 3'-anchored gapped indel binding reproduces at its exact footprint."""
    query = primer.annealingSequence
    qLen = len(query)
    seedLen = min(settings.minSeedBp, qLen)
    sequence = template.sequence.upper()
    length = len(sequence)
    circular = template.topology == "circular"
    bindingLength = len(binding.annealingSequence)
    if seedLen < 1 or bindingLength < seedLen or bindingLength >= qLen:
        return False
    if circular and qLen > length:
        return False
    if binding.strand == 1:
        threePrimePos = binding.referenceStart + bindingLength
        if circular:
            threePrimePos %= length
        elif threePrimePos < qLen or threePrimePos > length:
            return False
        extLen = (
            min(qLen + _MAX_MUTAGENIC_INDEL_BP, length)
            if circular
            else min(qLen + _MAX_MUTAGENIC_INDEL_BP, threePrimePos)
        )
    else:
        threePrimePos = binding.referenceStart
        if not circular and length - threePrimePos < qLen:
            return False
        extLen = (
            min(qLen + _MAX_MUTAGENIC_INDEL_BP, length)
            if circular
            else min(qLen + _MAX_MUTAGENIC_INDEL_BP, length - threePrimePos)
        )

    gaplessWindow = _extendedTemplateWindow(
        sequence, circular=circular, strand=binding.strand, threePrimePos=threePrimePos, windowLen=qLen,
    )
    if _matchFromThreePrime(
        query, gaplessWindow,
        maxMismatches=settings.maxMismatches, minSeedBp=seedLen, autoSplitTail=False,
    ) is not None:
        return False
    extWindow = _extendedTemplateWindow(
        sequence, circular=circular, strand=binding.strand, threePrimePos=threePrimePos, windowLen=extLen,
    )
    return _matchIndelFromThreePrime(
        query, extWindow,
        maxMismatches=settings.maxMismatches, minSeedBp=seedLen,
    ) == (bindingLength, binding.mismatches)


def _segmentsOverlap(
    first: tuple[SelectionSegment, ...], second: tuple[SelectionSegment, ...],
) -> bool:
    """Return whether two segment tuples share at least one reference position."""
    return any(
        aStart < bEnd and bStart < aEnd
        for aStart, aEnd in first
        for bStart, bEnd in second
    )


def _collectMismatchBindings(
    template: SequenceRevision, sequence: str, primers: tuple[PrimerRevision, ...],
    settings: PcrSettings, checkpoint: Callable[[], None],
    *, onlyMismatches: bool = False, raiseOnCap: bool = True,
    engineVersion: str = PCR_ENGINE_VERSION,
) -> tuple[PrimerBinding, ...]:
    """Find 3'-seed-anchored primer bindings supporting internal mismatches, indels, and auto 5'-tail split."""
    bindings: list[PrimerBinding] = []
    circular = template.topology == "circular"
    length = len(sequence)
    seen: set[tuple[str, PrimerStrand, int, int]] = set()
    allowIndel = (
        not settings.autoSplitTail
        and not onlyMismatches
        and (settings.bindingMode == "mismatch" or settings.maxMismatches > 0)
        and engineVersion not in _LEGACY_NO_SINGLE_PRIMER_VERSIONS
    )

    def recordBinding(
        primer: PrimerRevision, strand: PrimerStrand, startPos: int, matchedLen: int, mmCount: int,
        query: str, prefixTail: str,
    ) -> bool:
        qLen = len(query)
        key = (primer.revisionId, strand, startPos, matchedLen)
        if key in seen:
            return False
        seen.add(key)
        if len(bindings) == settings.maxBindings:
            if not raiseOnCap:
                return True
            raise _SearchStopped(
                "capped", f"Binding site limit reached ({settings.maxBindings:,}).",
            )
        inferredTail = prefixTail + query[:qLen - matchedLen]
        annealedBases = query[qLen - matchedLen:]
        bindings.append(PrimerBinding(
            template.revisionId, primer.revisionId, strand,
            _segments(startPos, matchedLen, length, strand),
            annealedBases, inferredTail, mismatches=mmCount,
        ))
        return False

    for primer in primers:
        query = primer.sequence if settings.autoSplitTail and primer.tailLength == 0 else primer.annealingSequence
        prefixTail = "" if settings.autoSplitTail and primer.tailLength == 0 else primer.tailSequence
        qLen = len(query)
        seedLen = min(settings.minSeedBp, qLen)
        if seedLen < 1 or seedLen > length:
            continue
        if circular and qLen > length and not settings.autoSplitTail:
            continue
        seedPlus = query[-seedLen:]
        seedHasDegenerate = bool(set(seedPlus) - DEFINITE_DNA_BASES)
        for strand in (1, -1):
            gaplessSegments: list[tuple[SelectionSegment, ...]] = []
            indelCandidates: list[tuple[int, str]] = []
            if strand == 1:
                searchSeq = sequence + sequence[:qLen - 1] if circular else sequence
                if seedHasDegenerate:
                    candidateStarts = range(length if circular else max(0, length - seedLen + 1))
                else:
                    candidateStarts = _findStarts(sequence, seedPlus, circular, checkpoint)
                for seedStart in candidateStarts:
                    checkpoint()
                    if seedHasDegenerate and not all(
                        _primerBaseMatchesTemplate(seedPlus[k], searchSeq[(seedStart + k) % length if circular else seedStart + k])
                        for k in range(seedLen)
                    ):
                        continue
                    # Extract up to qLen bases ending at seedStart + seedLen.
                    endPos = seedStart + seedLen
                    if circular:
                        availLen = min(qLen, length)
                        window = "".join(sequence[(endPos - availLen + k) % length] for k in range(availLen))
                        availQuery = query[qLen - availLen:]
                    else:
                        availLen = min(qLen, endPos)
                        if availLen < seedLen:
                            continue
                        window = sequence[endPos - availLen : endPos]
                        availQuery = query[qLen - availLen:]
                        if not settings.autoSplitTail and availLen < qLen:
                            continue
                    hit = _matchFromThreePrime(
                        availQuery, window,
                        maxMismatches=settings.maxMismatches, minSeedBp=seedLen,
                        autoSplitTail=settings.autoSplitTail,
                    )
                    if hit is None:
                        if allowIndel:
                            indelCandidates.append((endPos, availQuery))
                        continue
                    matchedLen, mmCount = hit
                    if onlyMismatches and mmCount == 0:
                        continue
                    annealStart = (endPos - matchedLen) % length if circular else (endPos - matchedLen)
                    gaplessSegments.append(_segments(annealStart, matchedLen, length, 1))
                    if recordBinding(primer, 1, annealStart, matchedLen, mmCount, query, prefixTail):
                        return tuple(bindings)
                for endPos, availQuery in indelCandidates:
                    checkpoint()
                    extLen = min(qLen + _MAX_MUTAGENIC_INDEL_BP, length) if circular else min(qLen + _MAX_MUTAGENIC_INDEL_BP, endPos)
                    extWindow = _extendedTemplateWindow(
                        sequence, circular=circular, strand=1, threePrimePos=endPos, windowLen=extLen,
                    )
                    hit = _matchIndelFromThreePrime(
                        availQuery, extWindow,
                        maxMismatches=settings.maxMismatches, minSeedBp=seedLen,
                    )
                    if hit is None:
                        continue
                    matchedLen, mmCount = hit
                    annealStart = (endPos - matchedLen) % length if circular else (endPos - matchedLen)
                    indelSegs = _segments(annealStart, matchedLen, length, 1)
                    if any(_segmentsOverlap(indelSegs, existing) for existing in gaplessSegments):
                        continue
                    if recordBinding(primer, 1, annealStart, matchedLen, mmCount, query, prefixTail):
                        return tuple(bindings)
            else:
                seedMinus = reverseComplementBases(seedPlus, "DNA") if not seedHasDegenerate else ""
                if seedHasDegenerate:
                    candidateStarts = range(length if circular else max(0, length - seedLen + 1))
                else:
                    candidateStarts = _findStarts(sequence, seedMinus, circular, checkpoint)
                for seedStart in candidateStarts:
                    checkpoint()
                    if circular:
                        availLen = min(qLen, length)
                        rawWindow = "".join(sequence[(seedStart + k) % length] for k in range(availLen))
                        window = reverseComplementBases(rawWindow, "DNA")
                        availQuery = query[qLen - availLen:]
                    else:
                        availLen = min(qLen, length - seedStart)
                        if availLen < seedLen:
                            continue
                        rawWindow = sequence[seedStart : seedStart + availLen]
                        window = reverseComplementBases(rawWindow, "DNA")
                        availQuery = query[qLen - availLen:]
                        if not settings.autoSplitTail and availLen < qLen:
                            continue
                    hit = _matchFromThreePrime(
                        availQuery, window,
                        maxMismatches=settings.maxMismatches, minSeedBp=seedLen,
                        autoSplitTail=settings.autoSplitTail,
                    )
                    if hit is None:
                        if allowIndel:
                            indelCandidates.append((seedStart, availQuery))
                        continue
                    matchedLen, mmCount = hit
                    if onlyMismatches and mmCount == 0:
                        continue
                    gaplessSegments.append(_segments(seedStart, matchedLen, length, -1))
                    if recordBinding(primer, -1, seedStart, matchedLen, mmCount, query, prefixTail):
                        return tuple(bindings)
                for seedStart, availQuery in indelCandidates:
                    checkpoint()
                    extLen = min(qLen + _MAX_MUTAGENIC_INDEL_BP, length) if circular else min(qLen + _MAX_MUTAGENIC_INDEL_BP, length - seedStart)
                    extWindow = _extendedTemplateWindow(
                        sequence, circular=circular, strand=-1, threePrimePos=seedStart, windowLen=extLen,
                    )
                    hit = _matchIndelFromThreePrime(
                        availQuery, extWindow,
                        maxMismatches=settings.maxMismatches, minSeedBp=seedLen,
                    )
                    if hit is None:
                        continue
                    matchedLen, mmCount = hit
                    indelSegs = _segments(seedStart, matchedLen, length, -1)
                    if any(_segmentsOverlap(indelSegs, existing) for existing in gaplessSegments):
                        continue
                    if recordBinding(primer, -1, seedStart, matchedLen, mmCount, query, prefixTail):
                        return tuple(bindings)
    return tuple(bindings)


def findNearMatchOffTargetSites(
    template: SequenceRevision, primer: PrimerRevision, settings: PcrSettings | None = None,
    *, maxMismatches: int = 2, minSeedBp: int = 10,
    isCanceled: Callable[[], bool] = lambda: False,
) -> tuple[PrimerBinding, ...]:
    """Identify competing near-match off-target binding sites (1..maxMismatches internal mismatches)."""
    baseSettings = settings if settings is not None else PcrSettings()
    if pcrTemplateUnavailableReason(template, allowStickyTemplate=baseSettings.allowStickyTemplate):
        return ()
    if len(primer.annealingSequence) < 4:
        return ()
    scanSettings = replace(
        baseSettings,
        bindingMode="mismatch",
        maxMismatches=maxMismatches,
        minSeedBp=min(minSeedBp, len(primer.annealingSequence)),
        autoSplitTail=baseSettings.autoSplitTail,
        maxBindings=min(128, baseSettings.maxBindings),
    )

    def checkpoint() -> None:
        if isCanceled():
            raise _SearchStopped("canceled", "Off-target scan canceled.")

    try:
        hits = _collectMismatchBindings(
            template, template.sequence.upper(), (primer,), scanSettings, checkpoint,
            onlyMismatches=True, raiseOnCap=False,
        )
    except _SearchStopped as error:
        if error.status == "canceled":
            return ()
        raise
    return tuple(sorted(
        hits,
        key=lambda hit: (hit.mismatches, -len(hit.annealingSequence), hit.referenceStart, -hit.strand),
    ))


def _filterStickyTemplateBindings(
    template: SequenceRevision, bindings: tuple[PrimerBinding, ...],
) -> tuple[PrimerBinding, ...]:
    """Keep only bindings whose footprint lies within the paired duplex span of a sticky template."""
    geometry = template.duplexGeometry
    if geometry is None or len(geometry.pairedSpan) == len(template):
        return bindings
    pStart, pEnd = geometry.pairedSpan.start, geometry.pairedSpan.end
    return tuple(
        b for b in bindings
        if all(start >= pStart and end <= pEnd for start, end in b.sourceSegments)
    )


def _hasFivePrimePhosphate(primer: PrimerRevision) -> bool:
    return any(isSupportedPrimerModification(m) for m in primer.modifications)


def _pcrProductGeometry(
    sequenceLen: int, endMode: PcrEndMode, forward: PrimerRevision, reverse: PrimerRevision,
) -> DuplexGeometry:
    """Build duplex geometry & 5′-OH / 5′-PO4 / blunt / Taq 3′-dA end states for a PCR product."""
    if endMode == "blunt":
        span = FragmentSpan(0, sequenceLen)
        leftChem = "phosphate" if _hasFivePrimePhosphate(forward) else "hydroxyl"
        rightChem = "phosphate" if _hasFivePrimePhosphate(reverse) else "hydroxyl"
        return DuplexGeometry(
            span, span,
            FragmentEnd("blunt", fivePrimeChemistry=leftChem, threePrimeChemistry="hydroxyl"),
            FragmentEnd("blunt", fivePrimeChemistry=rightChem, threePrimeChemistry="hydroxyl"),
        )
    if endMode == "taq_3prime_a" and sequenceLen >= 3:
        # 1-nt 3'-A overhang on bottom strand at left (reference col 0) and top strand at right (col N-1).
        leftChem = "phosphate" if _hasFivePrimePhosphate(forward) else "hydroxyl"
        rightChem = "phosphate" if _hasFivePrimePhosphate(reverse) else "hydroxyl"
        return DuplexGeometry(
            FragmentSpan(1, sequenceLen),
            FragmentSpan(0, sequenceLen - 1),
            FragmentEnd("3-prime-overhang", "A", -1, fivePrimeChemistry=leftChem, threePrimeChemistry="hydroxyl"),
            FragmentEnd("3-prime-overhang", "A", 1, fivePrimeChemistry=rightChem, threePrimeChemistry="hydroxyl"),
        )
    span = FragmentSpan(0, sequenceLen)
    return DuplexGeometry(span, span, FragmentEnd("unknown"), FragmentEnd("unknown"))


def _collectBindings(
    template: SequenceRevision, sequence: str, primers: tuple[PrimerRevision, ...],
    settings: PcrSettings, checkpoint: Callable[[], None],
    *, engineVersion: str = PCR_ENGINE_VERSION,
) -> tuple[PrimerBinding, ...]:
    if (
        settings.bindingMode == "mismatch"
        or settings.maxMismatches > 0
        or settings.autoSplitTail
        or any(set(primer.annealingSequence) - DEFINITE_DNA_BASES for primer in primers)
    ):
        raw = _collectMismatchBindings(
            template, sequence, primers, settings, checkpoint, engineVersion=engineVersion,
        )
        return _filterStickyTemplateBindings(template, raw) if settings.allowStickyTemplate else raw
    bindings = []
    circular = template.topology == "circular"
    for primer in primers:
        annealing = primer.annealingSequence
        for strand, motif in ((1, annealing), (-1, reverseComplementBases(annealing, "DNA"))):
            for start in _findStarts(sequence, motif, circular, checkpoint):
                if len(bindings) == settings.maxBindings:
                    raise _SearchStopped(
                        "capped", f"Binding site limit reached ({settings.maxBindings:,}).",
                    )
                bindings.append(PrimerBinding(
                    template.revisionId, primer.revisionId, strand,
                    _segments(start, len(annealing), len(sequence), strand),
                    annealing, primer.tailSequence,
                ))
    result = tuple(bindings)
    return _filterStickyTemplateBindings(template, result) if settings.allowStickyTemplate else result


@dataclass(frozen=True, slots=True)
class ExactPrimerPreview:
    """Exact locations of a supplied oligo on one template for the PCR editor."""

    sites: tuple[PrimerBinding, ...] = ()
    summary: str = ""


def previewPrimerBindings(
    template: SequenceRevision, primer: PrimerRevision, settings: PcrSettings,
    *, isCanceled: Callable[[], bool] = lambda: False,
) -> ExactPrimerPreview:
    """Inspect one entered oligo independently with the same matcher as a recorded run."""
    try:
        _checkApplicability(template, primer, primer, None, settings)
    except _SearchStopped as error:
        return ExactPrimerPreview(summary=str(error))
    # Bound the number of footprints retained and painted by the editor.
    limit = min(128, settings.maxBindings)

    def checkpoint() -> None:
        if isCanceled():
            raise _SearchStopped("canceled", "Primer preview canceled.")

    try:
        sites = _collectBindings(template, template.sequence.upper(), (primer,),
                                 replace(settings, maxBindings=limit), checkpoint)
    except _SearchStopped as error:
        if error.status == "canceled":
            return ExactPrimerPreview()
        return ExactPrimerPreview(summary=f"More than {limit:,} exact sites (preview limit)")
    return ExactPrimerPreview(sites, f"{len(sites)} exact {'site' if len(sites) == 1 else 'sites'}")


def _pairSegments(
    first: PrimerBinding, second: PrimerBinding, template: SequenceRevision,
    *, allowOverlapping: bool = False,
) -> tuple[SelectionSegment, ...]:
    plus, minus = (first, second) if first.strand == 1 else (second, first)
    length = len(template)
    distance = minus.referenceStart - plus.referenceStart
    if template.topology == "circular":
        distance %= length
    span = distance + len(minus.annealingSequence)
    if distance >= len(plus.annealingSequence) and span <= length:
        return _segments(plus.referenceStart, span, length, first.strand)
    if not allowOverlapping:
        return ()
    # Overlapping 3' ends (short amplicon / overlap extension) on linear or circular templates.
    if (
        0 < distance < len(plus.annealingSequence)
        and span > max(len(plus.annealingSequence), len(minus.annealingSequence))
        and span <= length
    ):
        return _segments(plus.referenceStart, span, length, first.strand)
    # Circular overlapping SDM / overlapping 5'-end inverse PCR (L + k traversal).
    if template.topology == "circular":
        if (
            0 <= distance < len(plus.annealingSequence)
            and distance + len(minus.annealingSequence) <= len(plus.annealingSequence)
        ) or distance == 0:
            fullSpan = length + span
            return _segmentsOverlapping(plus.referenceStart, fullSpan, length, first.strand)
        if span > length and (span - length) <= max(len(plus.annealingSequence), len(minus.annealingSequence)):
            return _segmentsOverlapping(plus.referenceStart, span, length, first.strand)
    return ()


def diagnoseZeroProducts(run: PcrRun) -> tuple[str, ...]:
    """Explain why a completed PCR run with binding sites produced zero products."""
    if run.status != "completed" or run.products:
        return ()
    fwdSites = [b for b in run.bindings if b.primerRevisionId == run.forwardPrimer.revisionId]
    revSites = [b for b in run.bindings if b.primerRevisionId == run.reversePrimer.revisionId]
    if not fwdSites or not revSites:
        return ()
    fwdStrands = {b.strand for b in fwdSites}
    revStrands = {b.strand for b in revSites}
    if fwdStrands == {1} and revStrands == {1}:
        return ("Both primers bind only the + strand (reverse-complement one primer).",)
    if fwdStrands == {-1} and revStrands == {-1}:
        return ("Both primers bind only the − strand (reverse-complement one primer).",)

    outward = 0
    overlapping = 0
    tooShort: list[int] = []
    tooLong: list[int] = []
    length = len(run.template)
    for first in fwdSites:
        for second in revSites:
            if first.strand == second.strand:
                continue
            plus, minus = (first, second) if first.strand == 1 else (second, first)
            rawDistance = minus.referenceStart - plus.referenceStart
            if run.template.topology == "linear" and rawDistance < 0:
                outward += 1
                continue
            distance = rawDistance % length if run.template.topology == "circular" else rawDistance
            span = distance + len(minus.annealingSequence)
            tailLen = len(first.tailSequence) + len(second.tailSequence)
            if distance >= len(plus.annealingSequence) and span <= length:
                size = span + tailLen
                if size < run.settings.minProductBp:
                    tooShort.append(size)
                elif size > run.settings.maxProductBp:
                    tooLong.append(size)
            elif not run.settings.allowOverlappingProducts:
                overlapping += 1
            else:
                segments = _pairSegments(
                    first, second, run.template, allowOverlapping=True,
                )
                if segments:
                    size = sum(end - start for start, end in segments) + tailLen
                    if size < run.settings.minProductBp:
                        tooShort.append(size)
                    elif size > run.settings.maxProductBp:
                        tooLong.append(size)
    reasons: list[str] = []
    if tooShort or tooLong:
        excluded = sorted(tooShort + tooLong)
        sample = f"{excluded[0]:,} bp" if len(excluded) == 1 else f"{excluded[0]:,}–{excluded[-1]:,} bp"
        reasons.append(
            f"{len(excluded)} inward {'pair' if len(excluded) == 1 else 'pairs'} ({sample}) "
            f"excluded by {run.settings.minProductBp:,}–{run.settings.maxProductBp:,} bp size filter."
        )
    if outward:
        reasons.append("Primers face outward on this linear template.")
    if overlapping:
        reasons.append(
            "Primer footprints overlap (enable overlapping products in PCR settings for overlapping SDM or short amplicons)."
        )
    return tuple(reasons)


def _eligiblePairings(
    bindings: tuple[PrimerBinding, ...], template: SequenceRevision, forward: PrimerRevision,
    reverse: PrimerRevision, settings: PcrSettings, checkpoint: Callable[[], None],
    *, engineVersion: str = PCR_ENGINE_VERSION,
) -> Iterator[_Pairing]:
    forwardSites = [site for site in bindings if site.primerRevisionId == forward.revisionId]
    reverseSites = {1: [], -1: []}
    for site in bindings:
        if site.primerRevisionId == reverse.revisionId:
            reverseSites[site.strand].append(site)
    checkedPairings = 0
    indistinguishable = forward.sequence == reverse.sequence and forward.tailLength == reverse.tailLength
    for first in forwardSites:
        # Interchanging chemically identical oligos presents the same duplex in reverse.
        if indistinguishable and first.strand == -1:
            continue
        for second in reverseSites[-first.strand]:
            checkpoint()
            checkedPairings += 1
            if checkedPairings > settings.maxPairings:
                raise _SearchStopped("capped", f"Binding pair limit reached ({settings.maxPairings:,}).")
            segments = _pairSegments(
                first, second, template, allowOverlapping=settings.allowOverlappingProducts,
            )
            if segments:
                tailLength = len(first.tailSequence) + len(second.tailSequence)
                size = sum(end - start for start, end in segments) + tailLength
                if settings.minProductBp <= size <= settings.maxProductBp:
                    yield first, second, segments

    if engineVersion not in _LEGACY_NO_SINGLE_PRIMER_VERSIONS and not indistinguishable:
        for primer in (forward, reverse):
            plusSites = [
                site for site in bindings
                if site.primerRevisionId == primer.revisionId
                and site.strand == 1
                and len(site.annealingSequence) >= settings.minSeedBp
            ]
            minusSites = [
                site for site in bindings
                if site.primerRevisionId == primer.revisionId
                and site.strand == -1
                and len(site.annealingSequence) >= settings.minSeedBp
            ]
            if not plusSites or not minusSites:
                continue
            for first in plusSites:
                for second in minusSites:
                    checkpoint()
                    checkedPairings += 1
                    if checkedPairings > settings.maxPairings:
                        raise _SearchStopped("capped", f"Binding pair limit reached ({settings.maxPairings:,}).")
                    segments = _pairSegments(
                        first, second, template, allowOverlapping=settings.allowOverlappingProducts,
                    )
                    if segments:
                        tailLength = len(first.tailSequence) + len(second.tailSequence)
                        size = sum(end - start for start, end in segments) + tailLength
                        if settings.minProductBp <= size <= settings.maxProductBp:
                            yield first, second, segments


def _searchEvidence(
    template: SequenceRevision, sourceSequence: str, forward: PrimerRevision,
    reverse: PrimerRevision, settings: PcrSettings, checkpoint: Callable[[], None],
    *, engineVersion: str = PCR_ENGINE_VERSION,
) -> tuple[tuple[PrimerBinding, ...], tuple[_Pairing, ...]]:
    primers = tuple(dict.fromkeys((forward, reverse)))
    bindings = _collectBindings(
        template, sourceSequence.upper(), primers, settings, checkpoint, engineVersion=engineVersion,
    )
    pairings = []
    totalProductBp = 0
    featureCount = len(template.features)
    extraBp = 2 if settings.endMode == "taq_3prime_a" else 0
    for first, second, segments in _eligiblePairings(
        bindings, template, forward, reverse, settings, checkpoint, engineVersion=engineVersion,
    ):
        if len(pairings) == settings.maxProducts:
            raise _SearchStopped("capped", f"Product count limit reached ({settings.maxProducts:,}).")
        pairTail = len(first.tailSequence) + len(second.tailSequence)
        totalProductBp += sum(end - start for start, end in segments) + pairTail + extraBp
        if totalProductBp > _MAX_TOTAL_PRODUCT_BP:
            raise _SearchStopped(
                "capped", f"Total product limit reached ({_MAX_TOTAL_PRODUCT_BP:,} bp).",
            )
        if (len(pairings) + 1) * featureCount > _MAX_FEATURE_PROJECTIONS:
            raise _SearchStopped(
                "capped", f"Feature projection limit reached ({_MAX_FEATURE_PROJECTIONS:,}).",
            )
        pairings.append((first, second, segments))
    return bindings, tuple(pairings)


def _sourceMappings(
    templateRevisionId: str, forward: PrimerRevision, reverse: PrimerRevision,
    segments: tuple[SelectionSegment, ...], orientation: PrimerStrand,
    *, forwardTailLen: int | None = None, reverseTailLen: int | None = None,
    extraA: int = 0,
) -> tuple[PcrSourceMapping, ...]:
    fwdTail = forward.tailLength if forwardTailLen is None else forwardTailLen
    revTail = reverse.tailLength if reverseTailLen is None else reverseTailLen
    offset = fwdTail
    mappings = []
    for start, end in segments:
        productEnd = offset + end - start
        mappings.append(PcrSourceMapping(
            "template", templateRevisionId, (start, end), (offset, productEnd), orientation,
        ))
        offset = productEnd
    productEnd = offset + revTail
    return (
        *mappings,
        PcrSourceMapping("forwardPrimer", forward.revisionId, (0, len(forward.sequence)),
                         (extraA, extraA + len(forward.sequence)), 1),
        PcrSourceMapping("reversePrimer", reverse.revisionId, (0, len(reverse.sequence)),
                         (productEnd - extraA - len(reverse.sequence), productEnd - extraA), -1),
    )


def _resolvePairPrimers(
    forward: PrimerRevision, reverse: PrimerRevision,
    first: PrimerBinding, second: PrimerBinding,
) -> tuple[PrimerRevision, PrimerRevision, bool]:
    leftPrimer = forward if first.primerRevisionId == forward.revisionId else reverse
    rightPrimer = forward if second.primerRevisionId == forward.revisionId else reverse
    singlePrimer = (
        forward.revisionId != reverse.revisionId
        and first.primerRevisionId == second.primerRevisionId
    )
    return leftPrimer, rightPrimer, singlePrimer


def _singlePrimerProductWarning(primer: PrimerRevision) -> str:
    return (
        f"Single-primer inverted-repeat off-target product from {primer.name!r} alone "
        f"({primer.name} × {primer.name})."
    )


def _expectedRunWarnings(
    sourceSequence: str,
    forward: PrimerRevision,
    reverse: PrimerRevision,
    products: tuple[PcrProduct, ...],
    engineVersion: str,
) -> tuple[str, ...]:
    out: list[str] = []
    if set(sourceSequence.upper()) - DEFINITE_DNA_BASES:
        out.append(_AMBIGUOUS_TEMPLATE)
    if (
        engineVersion not in _LEGACY_NO_SINGLE_PRIMER_VERSIONS
        and forward.revisionId != reverse.revisionId
        and any(p.forwardBinding.primerRevisionId == p.reverseBinding.primerRevisionId for p in products)
    ):
        out.append(_SINGLE_PRIMER_RUN_WARNING)
    return tuple(out)


def _outputKey(
    forward: PrimerBinding, reverse: PrimerBinding, *,
    forwardPrimer: PrimerRevision | None = None, reversePrimer: PrimerRevision | None = None,
) -> str:
    orientation = "plus" if forward.strand == 1 else "minus"
    if (
        forwardPrimer is not None
        and reversePrimer is not None
        and forwardPrimer.revisionId != reversePrimer.revisionId
        and forward.primerRevisionId == reverse.primerRevisionId
    ):
        prefix = "ff" if forward.primerRevisionId == forwardPrimer.revisionId else "rr"
        return f"{prefix}-{orientation}-f{forward.referenceStart}-r{reverse.referenceStart}"
    return f"{orientation}-f{forward.referenceStart}-r{reverse.referenceStart}"


def _matureSequence(
    sourceBases: str, forward: PrimerRevision, reverse: PrimerRevision,
    segments: tuple[SelectionSegment, ...], orientation: PrimerStrand,
    *, forwardAnnealingLen: int | None = None, reverseAnnealingLen: int | None = None,
) -> str:
    retained = extractSegmentsSequence(sourceBases, segments, strand=orientation)
    fwdAnnLen = len(forward.annealingSequence) if forwardAnnealingLen is None else forwardAnnealingLen
    revAnnLen = len(reverse.annealingSequence) if reverseAnnealingLen is None else reverseAnnealingLen
    revRc = reverseComplementBases(reverse.sequence, "DNA")
    overlap = fwdAnnLen + revAnnLen - len(retained)
    if overlap > 0:
        return forward.sequence + revRc[overlap:]
    return (
        forward.sequence
        + retained[fwdAnnLen : len(retained) - revAnnLen]
        + revRc
    )


def _appendPrimerBindFeatures(
    output: SeqRecord, forward: PrimerRevision, reverse: PrimerRevision,
    first: PrimerBinding, second: PrimerBinding, *, extraA: int = 0,
) -> None:
    """Attach distinct forward and reverse primer_bind annotations to a PCR product."""
    productLen = len(output)
    fwdFeature = SeqFeature(
        SimpleLocation(extraA, extraA + len(forward.sequence), strand=1),
        type="primer_bind",
        qualifiers={
            "label": [forward.name],
            "note": [
                f"Forward primer ({len(forward.sequence)} nt; "
                f"5' tail {len(first.tailSequence)} nt, binding {len(first.annealingSequence)} nt"
                + (f", {first.mismatches} mismatches" if first.mismatches else "") + ")"
            ],
            "PCR_conditions": [f"primer sequence: {forward.sequence}"],
        },
    )
    revFeature = SeqFeature(
        SimpleLocation(productLen - extraA - len(reverse.sequence), productLen - extraA, strand=-1),
        type="primer_bind",
        qualifiers={
            "label": [reverse.name],
            "note": [
                f"Reverse primer ({len(reverse.sequence)} nt; "
                f"5' tail {len(second.tailSequence)} nt, binding {len(second.annealingSequence)} nt"
                + (f", {second.mismatches} mismatches" if second.mismatches else "") + ")"
            ],
            "PCR_conditions": [f"primer sequence: {reverse.sequence}"],
        },
    )
    output.features.extend((fwdFeature, revFeature))


def _projectPart(
    part: SimpleLocation, partIndex: int, mappings: tuple[PcrSourceMapping, ...],
) -> list[AnnotationPlacement]:
    projected = []
    # Preserve the biological extraction order independently of product orientation.
    for mapping in sorted(mappings, key=lambda item: item.sourceSpan, reverse=part.strand == -1):
        sourceStart = max(int(part.start), mapping.sourceSpan[0])
        sourceEnd = min(int(part.end), mapping.sourceSpan[1])
        if sourceStart >= sourceEnd:
            continue
        offset = mapping.productSpan[0]
        if mapping.orientation == 1:
            start = offset + sourceStart - mapping.sourceSpan[0]
            end = offset + sourceEnd - mapping.sourceSpan[0]
        else:
            start = offset + mapping.sourceSpan[1] - sourceEnd
            end = offset + mapping.sourceSpan[1] - sourceStart
        strand = part.strand
        if strand in (1, -1):
            strand *= mapping.orientation
        projected.append(AnnotationPlacement(
            partIndex, sourceStart, sourceEnd, SimpleLocation(start, end, strand=strand),
        ))
    return projected


def projectPcrAnnotations(
    source: SeqRecord, template: SequenceRevision, output: SeqRecord,
    mappings: tuple[PcrSourceMapping, ...], checkpoint: Callable[[], None], *,
    engineVersion: str = PCR_ENGINE_VERSION,
) -> tuple[tuple[tuple[str, bool], ...], tuple[str, ...]]:
    links, warnings = [], []
    preserveAnnotationIntegrity = engineVersion not in ("1", "2")
    circularLength = len(template) if template.topology == "circular" else None
    if hasSourceMetadata(source):
        warnings.append("Record annotations and cross-references remain on the PCR template.")
    for rawFeature, view in zip(source.features, template.features, strict=True):
        checkpoint()
        feature = (
            protectProductException(rawFeature)
            if engineVersion not in ("1", "2", "3", "4", "5") and template.outputReference is not None
            else rawFeature
        )
        parts = exactLocalParts(feature.location)
        if parts is None:
            warnings.append(f"Feature {view.label!r} has an unsupported PCR location; see the template.")
            continue
        projected = [
            mapped for index, part in enumerate(parts) for mapped in _projectPart(part, index, mappings)
        ]
        if not projected:
            continue
        unverifiedTraversal = template.hasUnverifiedFeatureTraversal(view)
        if circularLength is not None and engineVersion not in ("1", "2", "3"):
            groups = groupCircularAnnotationPlacements(
                parts, projected, circularLength, mappings[0].orientation,
                unverifiedTraversal=unverifiedTraversal,
            )
        else:
            groups = _annotationGroups(
                projected, mappings[0].orientation, circularLength,
                preserveAnnotationIntegrity=preserveAnnotationIntegrity,
                unverifiedTraversal=unverifiedTraversal,
            )
        retainedLength = sum(len(item.location) for item in projected)
        clipped = len(groups) > 1 or retainedLength != sum(map(len, parts))
        partial = clipped or (preserveAnnotationIntegrity and hasPartialQualifier(feature))
        operator = (
            feature.location.operator if isinstance(feature.location, CompoundLocation) else "join"
        )
        reverseUnstrandedJoin = (
            engineVersion not in ("1", "2", "3", "4")
            and shouldReverseUnstrandedJoin(parts, operator, mappings[0].orientation)
        )
        coding = CdsProjection(feature, projected) if engineVersion not in ("1", "2", "3", "4", "5") and feature.type == "CDS" else None
        for group in groups:
            # Reverse the surviving order after grouping so physical join breaks stay intact.
            if reverseUnstrandedJoin:
                group.reverse()
            location = group[0] if len(group) == 1 else CompoundLocation(group, operator=operator)
            qualifiers = deepcopy(feature.qualifiers)
            child = SeqFeature(location, type=feature.type, id=feature.id, qualifiers=qualifiers)
            if clipped:
                appendQualifierValues(child, PARTIAL_QUALIFIER, ["pcr"])
            evaluateBases = child.type == "CDS" and (
                "translation" in child.qualifiers or (coding is not None and
                    ("protein_id" in child.qualifiers or "db_xref" in child.qualifiers))
            )
            changedBases = evaluateBases and not partial and (
                child.extract(output.seq).upper() != feature.extract(source.seq).upper()
            )
            if child.type == "CDS" and "translation" in child.qualifiers and (
                partial or changedBases
            ):
                del child.qualifiers["translation"]
                warning = f"Removed the stale translation of changed CDS {view.label!r}."
                if warning not in warnings:
                    warnings.append(warning)
            if coding is not None:
                warnings.extend(coding.apply(
                    child, partial=partial, unverifiedTraversal=unverifiedTraversal, label=view.label,
                ))
                if changedBases:
                    before = supportedPeptide(feature, source.seq)
                    if unverifiedTraversal or before is None or before != supportedPeptide(child, output.seq):
                        warnings.extend(retireProteinIdentity(
                            child, f"the coding sequence of CDS {view.label!r} changed its peptide or "
                            "cannot support the previous peptide", sameLocus=True,
                        ))
            if (
                circularLength is not None
                and engineVersion not in ("1", "2", "3", "4", "5", "6")
                and not unverifiedTraversal
                and isinstance(child.location, CompoundLocation)
                and child.location.operator == "join"
                and len(child.location.parts) >= 2
            ):
                mergedParts = _coalesceOriginLinearParts(list(child.location.parts))
                if len(mergedParts) < len(child.location.parts):
                    child.location = (
                        mergedParts[0] if len(mergedParts) == 1
                        else CompoundLocation(mergedParts, operator="join")
                    )
            output.features.append(child)
            links.append((view.featureId, partial))
    return tuple(links), tuple(warnings)


def _coalesceOriginLinearParts(parts: list[SimpleLocation]) -> list[SimpleLocation]:
    """Merge physically contiguous parts that only split because the parent feature crossed origin."""
    if len(parts) < 2:
        return parts
    merged: list[SimpleLocation] = [parts[0]]
    for loc in parts[1:]:
        prev = merged[-1]
        if prev.strand in (1, -1) and prev.strand == loc.strand:
            if loc.strand == 1 and int(prev.end) == int(loc.start):
                merged[-1] = SimpleLocation(prev.start, loc.end, strand=1)
                continue
            if loc.strand == -1 and int(loc.end) == int(prev.start):
                merged[-1] = SimpleLocation(loc.start, prev.end, strand=-1)
                continue
        merged.append(loc)
    return merged


def _annotationGroups(
    placements: list[AnnotationPlacement], orientation: PrimerStrand, circularLength: int | None,
    *, preserveAnnotationIntegrity: bool, unverifiedTraversal: bool,
) -> list[list[SimpleLocation]]:
    if circularLength is None:
        return [[placement.location for placement in placements]]
    groups = [[placements[0].location]]
    for previous, current in pairwise(placements):
        before, after = previous.location, current.location
        isStranded = after.strand in (1, -1)
        samePart = previous.sourcePart == current.sourcePart
        sameStrand = before.strand == after.strand
        adjacent = previous.sourceEnd % circularLength == current.sourceStart
        strand = after.strand if isStranded else orientation
        crossesEnd = after.end > before.end if strand == -1 else after.start < before.start
        split = sameStrand and crossesEnd and (samePart or adjacent or isStranded)
        if preserveAnnotationIntegrity:
            physicalBreak = uncertainCircularJoinBreak(
                previous, current, circularLength, orientation, unverifiedTraversal=unverifiedTraversal,
            )
            if physicalBreak is not None:
                split = physicalBreak
        if split:
            groups.append([])
        groups[-1].append(after)
    return groups


def _productRecord(sequence: str, templateName: str, engineVersion: str = PCR_ENGINE_VERSION) -> SeqRecord:
    name = f"{templateName}_PCR"
    identifier = re.sub(r"[^A-Za-z0-9_.-]", "_", name) if engineVersion not in ("1", "2", "3", "4", "5") else name
    output = SeqRecord(Seq(sequence), id=identifier, name=name, description="Predicted PCR product")
    output.annotations.update({"molecule_type": "ds-DNA", "topology": "linear"})
    return output


def _buildProduct(
    operationId: str, template: SequenceRevision, source: SeqRecord, sourceSequence: str,
    forward: PrimerRevision, reverse: PrimerRevision, first: PrimerBinding, second: PrimerBinding,
    segments: tuple[SelectionSegment, ...], checkpoint: Callable[[], None],
    *, annotatePrimers: bool = False, endMode: PcrEndMode = "unknown",
) -> PcrProduct:
    checkpoint()
    leftPrimer, rightPrimer, singlePrimer = _resolvePairPrimers(forward, reverse, first, second)
    orientation = first.strand
    sequence = _matureSequence(
        sourceSequence, leftPrimer, rightPrimer, segments, orientation,
        forwardAnnealingLen=len(first.annealingSequence),
        reverseAnnealingLen=len(second.annealingSequence),
    )
    extraA = 1 if endMode == "taq_3prime_a" else 0
    if extraA:
        sequence = "T" + sequence + "A"
    outputKey = _outputKey(first, second, forwardPrimer=forward, reversePrimer=reverse)
    mappings = _sourceMappings(
        template.revisionId, leftPrimer, rightPrimer, segments, orientation,
        forwardTailLen=len(first.tailSequence) + extraA,
        reverseTailLen=len(second.tailSequence) + extraA,
        extraA=extraA,
    )
    output = _productRecord(sequence, template.name)
    links, warnings = projectPcrAnnotations(source, template, output, mappings[:-2], checkpoint)
    if singlePrimer:
        warnings = (*warnings, _singlePrimerProductWarning(leftPrimer))
    if annotatePrimers:
        _appendPrimerBindFeatures(output, leftPrimer, rightPrimer, first, second, extraA=extraA)
    geometry = _pcrProductGeometry(len(output), endMode, leftPrimer, rightPrimer)
    revision = SequenceRevision.fromSeqRecord(
        output, moleculeType="DNA",
        duplexGeometry=geometry,
        outputReference=OutputReference(operationId, outputKey),
        methylation=UNMETHYLATED_DNA,
    )
    featureMappings = tuple(
        FragmentFeatureMapping(feature.featureId, sourceFeatureId, partial)
        for feature, (sourceFeatureId, partial) in zip(revision.features[:len(links)], links, strict=True)
    )
    return PcrProduct(
        operationId, outputKey, revision, orientation, segments, first, second, mappings,
        featureMappings, warnings,
    )


def simulatePcr(
    template: SequenceRevision, forwardPrimer: PrimerRevision, reversePrimer: PrimerRevision,
    *, target: SequenceSelection | None = None, settings: PcrSettings | None = None,
    isCanceled: Callable[[], bool] | None = None,
) -> PcrRun:
    """Search the entire template for inward-facing, nonoverlapping exact footprints.

    The selected target is captured as context. The product size window includes
    the tails. Cancellation and hard work limits discard provisional outputs.
    """
    settings = settings if settings is not None else PcrSettings()
    operationId = str(uuid4())
    createdAt = datetime.now(timezone.utc).isoformat()

    def checkpoint() -> None:
        if isCanceled is not None and isCanceled():
            raise _SearchStopped("canceled", "PCR search canceled.")

    bindings, products, warnings = (), (), ()
    try:
        checkpoint()
        _checkApplicability(template, forwardPrimer, reversePrimer, target, settings)
        sourceSequence = template.sequence
        if set(sourceSequence.upper()) - DEFINITE_DNA_BASES:
            warnings = (_AMBIGUOUS_TEMPLATE,)
        bindings, pairings = _searchEvidence(
            template, sourceSequence, forwardPrimer, reversePrimer, settings, checkpoint,
        )
        if pairings:
            source = template.toSeqRecord(preserveTraversalEvidence=True, resolveSnapgeneDirection="recorded")
            products = tuple(
                _buildProduct(
                    operationId, template, source, sourceSequence, forwardPrimer, reversePrimer,
                    first, second, segments, checkpoint,
                    annotatePrimers=settings.annotatePrimers, endMode=settings.endMode,
                )
                for first, second, segments in pairings
            )
        warnings = _expectedRunWarnings(
            sourceSequence, forwardPrimer, reversePrimer, products, PCR_ENGINE_VERSION,
        )
        checkpoint()
    except _SearchStopped as error:
        status, bindings, products = error.status, (), ()
        warnings = (*warnings, str(error))
    except (ValueError, RuntimeError) as error:
        status, bindings, products = "failed", (), ()
        warnings = (*warnings, f"PCR calculation failed: {error}")
    else:
        status = "completed"
    return PcrRun(
        operationId, createdAt, template, forwardPrimer, reversePrimer, target, settings,
        status, bindings, products, warnings,
    )


def validatePcrEvidence(
    run: PcrRun, *, checkCompleteness: bool = False, isCanceled: Callable[[], bool] | None = None,
) -> None:
    """Check a recorded PCR run. First registration also checks that all results were recorded.

    Reopening checks the stored evidence. When checkCompleteness is enabled, compare the stored
    results and projected annotations with the bounded search without assigning new IDs.
    Raise InterruptedError if the caller cancels the check.
    """
    def checkpoint() -> None:
        if isCanceled is not None and isCanceled():
            raise InterruptedError("PCR evidence validation canceled.")

    checkpoint()
    if run.engineVersion not in _SUPPORTED_ENGINE_VERSIONS or run.assumptions != PCR_ASSUMPTIONS:
        raise ValueError("Unsupported PCR engine version or assumptions.")
    if (
        not isValidIdentity(run.operationId)
        or type(run.createdAt) is not str or datetime.fromisoformat(run.createdAt).utcoffset() is None
        or type(run.bindings) is not tuple or type(run.products) is not tuple
        or type(run.warnings) is not tuple or any(type(warning) is not str for warning in run.warnings)
    ):
        raise ValueError("Invalid PCR run identity or evidence.")
    if run.status not in (
        "completed", "invalid", "unavailable", "unsupported", "canceled", "capped", "failed",
    ):
        raise ValueError("Unknown PCR completion status.")
    if run.status != "completed":
        if run.bindings or run.products:
            raise ValueError("Incomplete PCR runs cannot carry completed output evidence.")
        _validateStoppedRun(run, checkCompleteness, checkpoint)
        return
    try:
        _checkApplicability(run.template, run.forwardPrimer, run.reversePrimer, run.target, run.settings)
    except _SearchStopped as error:
        raise ValueError(f"Invalid completed PCR run: {error}") from error
    primers = {primer.revisionId: primer for primer in (run.forwardPrimer, run.reversePrimer)}
    bindings = set(run.bindings)
    if len(bindings) != len(run.bindings) or len(bindings) > run.settings.maxBindings:
        raise ValueError("Invalid or duplicated PCR binding evidence.")
    sourceSequence = run.template.sequence
    templateLength = len(run.template)
    for binding in run.bindings:
        checkpoint()
        primer = primers.get(binding.primerRevisionId)
        bindingLength = len(binding.annealingSequence)
        if (
            binding.templateRevisionId != run.template.revisionId or primer is None
            or binding.tailSequence + binding.annealingSequence != primer.sequence
            or bindingLength > templateLength
            or (len(binding.sourceSegments) > 1 and run.template.topology != "circular")
            or binding.sourceSegments != _segments(
                binding.referenceStart, bindingLength, templateLength, binding.strand,
            )
        ):
            raise ValueError("A PCR binding does not match its recorded input revisions.")
        if not run.settings.autoSplitTail and (
            binding.annealingSequence != primer.annealingSequence
            or binding.tailSequence != primer.tailSequence
        ):
            if (
                run.engineVersion in _LEGACY_NO_SINGLE_PRIMER_VERSIONS
                or not (run.settings.bindingMode == "mismatch" or run.settings.maxMismatches > 0)
                or bindingLength < min(run.settings.minSeedBp, len(primer.annealingSequence))
                or not _hasVerifiedIndelBinding(run.template, primer, binding, run.settings)
            ):
                raise ValueError("A PCR binding does not match its recorded input revisions.")
        footprint = extractSegmentsSequence(sourceSequence, binding.sourceSegments, strand=binding.strand)
        if run.settings.bindingMode == "exact" and run.settings.maxMismatches == 0 and not primer.allowDegenerate:
            if footprint.upper() != binding.annealingSequence:
                raise ValueError("The recorded template bases do not match the PCR binding.")
        else:
            actualMismatches = len(bindingMismatchPositions(binding.annealingSequence, footprint))
            if actualMismatches != binding.mismatches or actualMismatches > run.settings.maxMismatches:
                raise ValueError("The recorded template bases do not match the PCR binding mismatches.")
            if (
                not run.settings.autoSplitTail
                and run.engineVersion not in _LEGACY_NO_SINGLE_PRIMER_VERSIONS
                and binding.annealingSequence == primer.annealingSequence
                and (run.settings.bindingMode == "mismatch" or run.settings.maxMismatches > 0)
                and _matchFromThreePrime(
                    binding.annealingSequence,
                    footprint.upper(),
                    maxMismatches=run.settings.maxMismatches,
                    minSeedBp=min(run.settings.minSeedBp, bindingLength),
                    autoSplitTail=False,
                ) != (bindingLength, binding.mismatches)
            ):
                raise ValueError("The recorded template bases do not match the PCR binding mismatches.")
    keys = {product.outputKey for product in run.products}
    if len(keys) != len(run.products) or len(keys) > run.settings.maxProducts:
        raise ValueError("Invalid or duplicated PCR output keys.")
    if (
        sum(product.sizeBp for product in run.products) > _MAX_TOTAL_PRODUCT_BP
        or len(run.products) * len(run.template.features) > _MAX_FEATURE_PROJECTIONS
    ):
        raise ValueError("Recorded PCR outputs exceed the run materialization limits.")
    templateFeatures = {feature.featureId for feature in run.template.features}
    for product in run.products:
        checkpoint()
        _validateProduct(run, product, bindings, sourceSequence, templateFeatures)
    if checkCompleteness:
        _validateCompleteSearch(run, sourceSequence, checkpoint)
    checkpoint()


def _validateStoppedRun(
    run: PcrRun, checkCompleteness: bool, checkpoint: Callable[[], None],
) -> None:
    if run.status in ("canceled", "failed"):
        return
    try:
        _checkApplicability(run.template, run.forwardPrimer, run.reversePrimer, run.target, run.settings)
        if run.status == "capped":
            if not checkCompleteness:
                return
            _searchEvidence(
                run.template, run.template.sequence, run.forwardPrimer, run.reversePrimer,
                run.settings, checkpoint,
            )
    except _SearchStopped as error:
        if error.status == run.status:
            return
    raise ValueError("PCR completion status disagrees with the recorded inputs or limits.")


def _validateCompleteSearch(
    run: PcrRun, sourceSequence: str, checkpoint: Callable[[], None],
) -> None:
    try:
        bindings, pairings = _searchEvidence(
            run.template, sourceSequence, run.forwardPrimer, run.reversePrimer, run.settings,
            checkpoint, engineVersion=run.engineVersion,
        )
    except _SearchStopped as error:
        raise ValueError("A complete PCR run exceeds the recorded search limits.") from error
    if bindings != run.bindings or pairings != tuple(
        (product.forwardBinding, product.reverseBinding, product.sourceSegments)
        for product in run.products
    ):
        raise ValueError("PCR run is missing expected bindings or products.")
    if run.warnings != _expectedRunWarnings(
        sourceSequence, run.forwardPrimer, run.reversePrimer, run.products, run.engineVersion,
    ):
        raise ValueError("PCR run warnings do not match its template.")
    if run.products:
        source = run.template.toSeqRecord(
            preserveTraversalEvidence=run.engineVersion != "1",
            resolveSnapgeneDirection="recorded" if run.engineVersion not in ("1", "2", "3", "4", "5") else False,
        )
        for product in run.products:
            checkpoint()
            _validateProductAnnotations(
                run.template, source, product, checkpoint, engineVersion=run.engineVersion,
                forward=run.forwardPrimer, reverse=run.reversePrimer,
                annotatePrimers=run.settings.annotatePrimers,
                endMode=run.settings.endMode,
            )


def _validateProductAnnotations(
    template: SequenceRevision, source: SeqRecord, product: PcrProduct, checkpoint: Callable[[], None],
    *, engineVersion: str, forward: PrimerRevision | None = None, reverse: PrimerRevision | None = None,
    annotatePrimers: bool = False, endMode: PcrEndMode = "unknown",
) -> None:
    expected = _productRecord(product.revision.sequence, template.name, engineVersion)
    links, warnings = projectPcrAnnotations(
        source, template, expected, product.sourceMappings[:-2], checkpoint,
        engineVersion=engineVersion,
    )
    if forward is not None and reverse is not None:
        leftPrimer, rightPrimer, singlePrimer = _resolvePairPrimers(
            forward, reverse, product.forwardBinding, product.reverseBinding,
        )
        if engineVersion not in _LEGACY_NO_SINGLE_PRIMER_VERSIONS and singlePrimer:
            warnings = (*warnings, _singlePrimerProductWarning(leftPrimer))
        if annotatePrimers:
            _appendPrimerBindFeatures(
                expected, leftPrimer, rightPrimer, product.forwardBinding, product.reverseBinding,
                extraA=1 if endMode == "taq_3prime_a" else 0,
            )
    actual = product.revision.toSeqRecord()
    if (
        actual.features != expected.features or actual.annotations != expected.annotations
        or (actual.id, actual.name, actual.description) != (
            expected.id, expected.name, expected.description,
        )
        or actual.dbxrefs or product.revision.sourceArtifactId is not None
        or tuple((item.sourceFeatureId, item.partial) for item in product.featureMappings) != links
        or product.warnings != warnings
    ):
        raise ValueError("PCR product annotations do not match the recorded source mapping.")
    if engineVersion not in ("1", "2", "3", "4", "5", "6") and product.revision.methylation != UNMETHYLATED_DNA:
        raise ValueError("PCR product methylation does not match unmethylated in vitro synthesis.")


def _validateProduct(
    run: PcrRun, product: PcrProduct, bindings: set[PrimerBinding], sourceSequence: str,
    templateFeatures: set[str],
) -> None:
    forward, reverse = run.forwardPrimer, run.reversePrimer
    first, second = product.forwardBinding, product.reverseBinding
    validPair = (
        first.primerRevisionId == forward.revisionId and second.primerRevisionId == reverse.revisionId
    ) or (
        run.engineVersion not in _LEGACY_NO_SINGLE_PRIMER_VERSIONS
        and first.primerRevisionId == second.primerRevisionId
        and first.primerRevisionId in (forward.revisionId, reverse.revisionId)
        and first.strand == 1
        and second.strand == -1
    )
    if (
        first not in bindings or second not in bindings or first.strand == second.strand
        or not validPair
        or type(product.orientation) is not int or product.orientation != first.strand
        or product.operationId != run.operationId
        or product.outputKey != _outputKey(first, second, forwardPrimer=forward, reversePrimer=reverse)
        or product.revision.outputReference != OutputReference(run.operationId, product.outputKey)
    ):
        raise ValueError("PCR product has an invalid input or output identity.")
    leftPrimer, rightPrimer, _ = _resolvePairPrimers(forward, reverse, first, second)
    segments = _pairSegments(
        first, second, run.template, allowOverlapping=run.settings.allowOverlappingProducts,
    )
    geometry = _pcrProductGeometry(len(product.revision), run.settings.endMode, leftPrimer, rightPrimer)
    extraA = 1 if run.settings.endMode == "taq_3prime_a" else 0
    expectedSeq = _matureSequence(
        sourceSequence, leftPrimer, rightPrimer, segments, first.strand,
        forwardAnnealingLen=len(first.annealingSequence),
        reverseAnnealingLen=len(second.annealingSequence),
    )
    if run.settings.endMode == "taq_3prime_a":
        expectedSeq = "T" + expectedSeq + "A"
    if (
        not segments or segments != product.sourceSegments
        or product.revision.topology != "linear" or product.revision.duplexGeometry != geometry
        or product.revision.methylation not in (None, UNMETHYLATED_DNA)
        or not run.settings.minProductBp <= (product.sizeBp - 2 * extraA) <= run.settings.maxProductBp
        or product.sourceMappings != _sourceMappings(
            run.template.revisionId, leftPrimer, rightPrimer, segments, first.strand,
            forwardTailLen=len(first.tailSequence) + extraA,
            reverseTailLen=len(second.tailSequence) + extraA,
            extraA=extraA,
        )
        or product.revision.sequence != expectedSeq
    ):
        raise ValueError("PCR product does not match its recorded geometry, mappings or bases.")
    expectedMappedFeatures = (
        product.revision.features[:-2]
        if run.settings.annotatePrimers and len(product.revision.features) >= 2
        else product.revision.features
    )
    if (
        type(product.featureMappings) is not tuple
        or type(product.warnings) is not tuple
        or any(type(warning) is not str for warning in product.warnings)
        or tuple(item.featureId for item in product.featureMappings)
        != tuple(feature.featureId for feature in expectedMappedFeatures)
        or any(item.sourceFeatureId not in templateFeatures for item in product.featureMappings)
    ):
        raise ValueError("PCR product has an invalid feature mapping.")
