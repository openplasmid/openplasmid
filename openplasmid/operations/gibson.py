"""Offline multi-mode Gibson / HiFi assembly, primer design, and verification engine."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from datetime import datetime, timezone
from itertools import groupby
import json
from math import ceil
from typing import Literal
from uuid import NAMESPACE_URL, uuid4, uuid5

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.catalogues import RestrictionCatalogueReader
from openplasmid.domain.fragment_annotations import (
    AssemblyOccurrencePlacement,
    mapAssemblyAnnotations,
    mapDigestAnnotations,
)
from openplasmid.domain.fragments import DNAFragment, DuplexGeometry, FragmentEnd, FragmentSpan
from openplasmid.domain.primers import (
    POLYMERASE_PRESETS,
    PrimerChemistry,
    PrimerEntry,
    PrimerRevision,
    recommendedAnnealingC,
)
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.domain.validation import (
    DEFINITE_DNA_BASES,
    isValidIdentity,
    sanitizeAsciiRecordIdentifier,
)
from openplasmid.operations.conversion import reverseComplementBases
from openplasmid.operations.frame_check import (
    JunctionFrameStatus,
    checkJunctionReadingFrame,
    extractCircularSlice as _extractCircularSlice,
)
from openplasmid.operations.gibson_stoichiometry import (
    GibsonKit,
    GibsonPartMode,
    GibsonPartRole,
)
from openplasmid.operations.pcr import PcrSettings, findNearMatchOffTargetSites, previewPrimerBindings
from openplasmid.operations.primer_structures import (
    ISOTHERMAL_GIBSON_CHEMISTRY,
    NEB_OVERLAP_REFERENCE_CHEMISTRY,
    SANGER_SEQUENCING_CHEMISTRY,
    assessIsothermalCrossHybridization,
    assessIsothermalHairpin,
    assessIsothermalOverlap,
    assessPrimerStructures,
    assessSinglePrimerStructures,
    estimateFullPrimerMelting,
    estimatePrimerMelting,
)
from openplasmid.operations.restriction import digestRestriction


GibsonSitePolicy = Literal["regenerate", "remove"]
GibsonDsDnaHomologyMode = Literal["existing", "append_for_synthesis"]
GibsonTargetTopology = Literal["circular", "linear"]
GibsonOrientation = Literal["forward", "reverse"]
GibsonJunctionStatus = Literal["compatible", "incompatible"]
GibsonAssemblyStatus = Literal["completed", "incompatible", "incomplete"]


def sanitizeGibsonDisplayName(raw: str, fallback: str = "Gibson construct") -> str:
    """Collapse control, NUL, and newline characters from display labels and construct names."""
    cleaned = " ".join(str(raw or "").replace("\x00", "").split())
    return cleaned or fallback


def sanitizeGibsonIdentifier(raw: str, fallback: str = "Gibson_construct", *, maxLength: int = 24) -> str:
    """Normalize a label or construct name into a GenBank-safe ASCII record identifier."""
    return sanitizeAsciiRecordIdentifier(raw, fallback, maxLength=maxLength)


GibsonOligoRole = Literal[
    "forward_primer",
    "reverse_primer",
    "ssdna_bridge",
    "dsdna_synthesis",
    "sanger_verification",
]
GibsonFrameStatus = JunctionFrameStatus

GIBSON_ENGINE_VERSION = 1
MIN_EXISTING_OVERLAP_BP = 15
MAX_EXISTING_OVERLAP_BP = 80
SHORT_DSDNA_CHEWBACK_BP = 200
MAX_SSDNA_BRIDGE_NT = 200
_RESISTANCE_KEYWORDS = (
    "ampr", "kanr", "cmr", "cat", "specr", "tetr", "hygr", "zeor", "bla", "aph(",
    "ampicillin", "kanamycin", "chloramphenicol", "spectinomycin", "tetracycline",
)


def _derivedId(*parts: str) -> str:
    return str(uuid5(NAMESPACE_URL, json.dumps(["openplasmid.gibson", *parts], ensure_ascii=True)))


def _cleanDna(text: str) -> str:
    return "".join(text.split()).upper()


def _validateDefiniteDna(text: str, label: str) -> str:
    cleaned = _cleanDna(text)
    if set(cleaned) - DEFINITE_DNA_BASES:
        raise ValueError(f"{label} must contain only A, C, G, and T bases.")
    return cleaned


def _extractSpan(sequence: str, start: int, end: int, *, circular: bool) -> str:
    length = len(sequence)
    if length == 0:
        raise ValueError("Source DNA sequence cannot be empty.")
    if not circular:
        if not 0 <= start < end <= length:
            raise ValueError("Linear PCR bounds must satisfy 0 <= start < end <= sequence length.")
        return sequence[start:end]
    start %= length
    end %= length
    if start == end:
        return sequence[start:] + sequence[:start]
    if start < end:
        return sequence[start:end]
    return sequence[start:] + sequence[:end]


def _purificationTier(lengthNt: int, *, isDsDna: bool = False) -> str:
    if isDsDna:
        return "dsDNA Gene Fragment"
    if lengthNt <= 60:
        return "Standard Desalt"
    if lengthNt <= 100:
        return "PAGE"
    return "Long-oligo / PAGE"


def _extensionSecondsForLength(lengthBp: int, chemistry: PrimerChemistry) -> int:
    """Estimate polymerase extension duration in seconds (Q5/Phusion ~30 s/kb; Taq ~60 s/kb)."""
    secPerKb = 60.0 if chemistry.polymerasePreset == "taq" else 30.0
    return max(15, int(ceil((lengthBp / 1000.0) * secPerKb)))


def _hasAntibioticResistanceMarker(revision: SequenceRevision) -> bool:
    for feature in revision.features:
        haystack = " ".join((feature.displayLabel, feature.type, *feature.qualifierValues("note"))).lower()
        if any(token in haystack for token in _RESISTANCE_KEYWORDS):
            return True
    return False


@dataclass(frozen=True, slots=True)
class GibsonPartSpec:
    """User-configured DNA component in a step-by-step Gibson / HiFi assembly plan."""

    partId: str
    role: GibsonPartRole
    mode: GibsonPartMode
    label: str
    sourceRevision: SequenceRevision | None = None
    orientation: GibsonOrientation = "forward"
    enzymeNames: tuple[str, ...] = ()
    digestFragmentIndex: int = 0
    sitePolicy: GibsonSitePolicy = "regenerate"
    targetStart: int | None = None
    targetEnd: int | None = None
    homologyMode: GibsonDsDnaHomologyMode = "append_for_synthesis"
    bridgePayload: str = ""

    def __post_init__(self) -> None:
        if not isValidIdentity(self.partId) or not isinstance(self.label, str):
            raise ValueError("A Gibson part requires nonblank partId and label.")
        cleanLabel = " ".join(self.label.replace("\x00", "").split())
        if not cleanLabel:
            raise ValueError("A Gibson part requires nonblank partId and label.")
        object.__setattr__(self, "label", cleanLabel)
        if self.role not in ("backbone", "insert"):
            raise ValueError(f"Unsupported Gibson part role: {self.role!r}.")
        if self.mode not in ("digest", "pcr", "dsdna_fragment", "ssdna_bridge"):
            raise ValueError(f"Unsupported Gibson part mode: {self.mode!r}.")
        if self.orientation not in ("forward", "reverse"):
            raise ValueError(f"Unsupported Gibson part orientation: {self.orientation!r}.")
        if self.sitePolicy not in ("regenerate", "remove"):
            raise ValueError(f"Unsupported restriction site policy: {self.sitePolicy!r}.")
        if self.homologyMode not in ("existing", "append_for_synthesis"):
            raise ValueError(f"Unsupported dsDNA homology mode: {self.homologyMode!r}.")
        if type(self.digestFragmentIndex) is not int or self.digestFragmentIndex < 0:
            raise ValueError("digestFragmentIndex must be a non-negative integer.")
        if type(self.enzymeNames) is not tuple or any(not isValidIdentity(name) for name in self.enzymeNames):
            raise ValueError("enzymeNames must be a tuple of nonblank enzyme names.")
        if self.mode == "ssdna_bridge":
            cleaned = _validateDefiniteDna(self.bridgePayload, "ssDNA bridge payload")
            object.__setattr__(self, "bridgePayload", cleaned)
        else:
            if not isinstance(self.sourceRevision, SequenceRevision):
                raise ValueError(f"Part mode {self.mode!r} requires a DNA SequenceRevision source.")
            if self.sourceRevision.moleculeType != "DNA":
                raise ValueError("Gibson assembly parts require DNA sequences.")
        for name in ("targetStart", "targetEnd"):
            value = getattr(self, name)
            if value is not None and (type(value) is not int or value < 0):
                raise ValueError(f"{name} must be a non-negative integer or None.")


@dataclass(frozen=True, slots=True)
class GibsonJunctionSpec:
    """Optional user customization on one seam (1-based index) between adjacent parts."""

    junctionIndex: int
    spacerBases: str = ""

    def __post_init__(self) -> None:
        if type(self.junctionIndex) is not int or self.junctionIndex < 1:
            raise ValueError("junctionIndex must be a positive 1-based integer.")
        cleaned = _validateDefiniteDna(self.spacerBases, "Junction spacer")
        object.__setattr__(self, "spacerBases", cleaned)


@dataclass(frozen=True, slots=True)
class GibsonDesignSettings:
    """Global biophysical and synthesis settings for a Gibson / HiFi assembly plan."""

    targetTopology: GibsonTargetTopology = "circular"
    kit: GibsonKit = "nebuilder_hifi"
    chemistry: PrimerChemistry = POLYMERASE_PRESETS["neb_q5"]
    minOverlapBp: int = 20
    maxOverlapBp: int = 40
    targetOverlapTmC: float = 50.0
    designSangerPrimers: bool = True
    annotateJunctions: bool = True

    def __post_init__(self) -> None:
        if self.targetTopology not in ("circular", "linear"):
            raise ValueError(f"Unsupported target topology: {self.targetTopology!r}.")
        if self.kit not in ("nebuilder_hifi", "classic_gibson"):
            raise ValueError(f"Unsupported Gibson kit: {self.kit!r}.")
        if not isinstance(self.chemistry, PrimerChemistry):
            raise ValueError("chemistry must be a PrimerChemistry instance.")
        if type(self.minOverlapBp) is not int or type(self.maxOverlapBp) is not int:
            raise ValueError("Overlap bounds must be integers.")
        if not 15 <= self.minOverlapBp <= self.maxOverlapBp <= 60:
            raise ValueError("Overlap bounds must satisfy 15 <= minOverlapBp <= maxOverlapBp <= 60.")
        if type(self.targetOverlapTmC) not in (int, float) or not 40.0 <= float(self.targetOverlapTmC) <= 75.0:
            raise ValueError("targetOverlapTmC must lie within 40–75 °C.")
        object.__setattr__(self, "targetOverlapTmC", float(self.targetOverlapTmC))


@dataclass(frozen=True, slots=True)
class GibsonOligoOrderItem:
    """One oligo, synthetic dsDNA fragment, or Sanger sequencing primer to order."""

    name: str
    role: GibsonOligoRole
    partId: str
    partLabel: str
    tailSequence: str
    annealingSequence: str
    sequence: str
    lengthNt: int
    coreTmC: float | None = None
    fullTmC: float | None = None
    recommendedTaC: float | None = None
    purification: str = "Standard Desalt"
    notes: str = ""
    warnings: tuple[str, ...] = ()

    def toPrimerRevision(self) -> PrimerRevision:
        """Convert a PCR or Sanger primer item into an immutable PrimerRevision."""
        hasDegenerate = bool(set(self.sequence.upper()) - DEFINITE_DNA_BASES)
        return PrimerRevision(
            name=self.name,
            sequence=self.sequence,
            tailLength=len(self.tailSequence),
            allowDegenerate=hasDegenerate,
        )


@dataclass(frozen=True, slots=True)
class GibsonPreparedPart:
    """Resolved DNA fragment prepared for the Gibson / HiFi reaction tube."""

    partId: str
    role: GibsonPartRole
    mode: GibsonPartMode
    label: str
    sourceRevision: SequenceRevision | None
    orientation: GibsonOrientation
    coreSequence: str
    preparedSequence: str
    preparedLengthBp: int
    leftOverlapBp: int
    rightOverlapBp: int
    digestEnzymes: tuple[str, ...] = ()
    digestFragmentCount: int = 0
    leftEndKind: str = "blunt"
    rightEndKind: str = "blunt"
    forwardPrimer: GibsonOligoOrderItem | None = None
    reversePrimer: GibsonOligoOrderItem | None = None
    recommendedTaC: float | None = None
    extensionSeconds: int | None = None
    needsDpnI: bool = False
    sourceSpanSummary: str = ""
    warnings: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class GibsonJunctionResult:
    """Homology, 50 °C thermodynamics, and CDS reading-frame analysis for one assembly seam."""

    index: int
    leftPartId: str
    rightPartId: str
    leftPartLabel: str
    rightPartLabel: str
    closesCircle: bool
    status: GibsonJunctionStatus
    overlapSequence: str
    spacerBases: str
    overlapLengthBp: int
    leftTailLengthBp: int
    rightTailLengthBp: int
    standardTmC: float | None
    tubeTmC: float | None
    dg50Kcal: float | None
    hairpinPredicted: bool
    hairpinTmC: float | None
    hairpinDg50: float | None
    productStart: int | None
    productEnd: int | None
    frameStatus: GibsonFrameStatus
    frameTranslation: str
    reason: str
    warnings: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class GibsonDesignResult:
    """Complete immutable output of a multi-mode Gibson / HiFi design run."""

    operationId: str
    status: GibsonAssemblyStatus
    settings: GibsonDesignSettings
    parts: tuple[GibsonPartSpec, ...]
    preparedParts: tuple[GibsonPreparedPart, ...]
    junctions: tuple[GibsonJunctionResult, ...]
    oligos: tuple[GibsonOligoOrderItem, ...]
    sangerPrimers: tuple[GibsonOligoOrderItem, ...]
    product: SequenceRevision | None
    productPartSpans: tuple[tuple[str, int, int], ...]
    warnings: tuple[str, ...]
    createdAt: str
    engineVersion: int = GIBSON_ENGINE_VERSION

    @property
    def isReady(self) -> bool:
        return self.status == "completed" and self.product is not None


@dataclass(slots=True)
class _ResolvedCore:
    spec: GibsonPartSpec
    coreSequence: str
    sourceSnapshot: SequenceRevision | None
    leftEndKind: str = "blunt"
    rightEndKind: str = "blunt"
    digestEnzymes: tuple[str, ...] = ()
    digestFragmentCount: int = 0
    leftFivePrimeOverhangBp: int = 0
    rightFivePrimeOverhangBp: int = 0
    needsDpnI: bool = False
    sourceSpanSummary: str = ""
    warnings: list[str] | None = None


def _growHomologyArm(
    bases5to3: str,
    *,
    fromEnd: bool,
    minOverlap: int,
    maxOverlap: int,
    targetTmC: float,
    chewBackBp: int = 0,
) -> str:
    """Grow a homology arm from the junction boundary, compensating for 5' restriction chew-back."""
    if not bases5to3:
        return ""
    chew = max(0, chewBackBp)
    if chew >= len(bases5to3):
        return bases5to3
    effectiveLimit = min(maxOverlap + chew, len(bases5to3))
    effectiveStart = min(minOverlap + chew, effectiveLimit)
    chosen = bases5to3[-effectiveStart:] if fromEnd else bases5to3[:effectiveStart]
    for size in range(effectiveStart, effectiveLimit + 1):
        cand = bases5to3[-size:] if fromEnd else bases5to3[:size]
        # Score annealing on the physically surviving paired duplex bases (excluding T5-chewed 5' overhang).
        pairedCand = (cand[:-chew] if fromEnd else cand[chew:]) if chew > 0 else cand
        metrics = assessIsothermalOverlap(pairedCand if len(pairedCand) >= 2 else cand)
        chosen = cand
        if metrics.standardTmC is not None and metrics.standardTmC >= targetTmC:
            break
    return chosen


def _splitSpacerArms(
    spacer: str,
    minOverlap: int,
    maxOverlap: int = 40,
    targetTmC: float = 50.0,
) -> tuple[str, str]:
    """Split a long spacer (>= minOverlap) across opposing PCR tails, growing central overlap to target Tm."""
    if not spacer:
        return "", ""
    start = min(len(spacer), max(1, minOverlap))
    limit = max(start, min(len(spacer), maxOverlap))
    chosen = (spacer[:start], spacer)
    for targetCentral in range(start, limit + 1):
        offset = (len(spacer) - targetCentral) // 2
        rightTailOfLeftPart = spacer[: offset + targetCentral]
        leftTailOfRightPart = spacer[offset:]
        centralOverlap = spacer[offset : offset + targetCentral]
        chosen = (rightTailOfLeftPart, leftTailOfRightPart)
        metrics = assessIsothermalOverlap(centralOverlap)
        if metrics.standardTmC is not None and metrics.standardTmC >= targetTmC:
            break
    return chosen


def _growSplitOverlap(
    leftCore: str,
    rightCore: str,
    spacer: str,
    *,
    minOverlap: int,
    maxOverlap: int,
    targetTmC: float,
) -> tuple[str, str]:
    """Grow balanced left and right homology arms around an optional spacer between two PCR parts."""
    leftLen = 0
    rightLen = 0
    maxLeft = min(maxOverlap, len(leftCore))
    maxRight = min(maxOverlap, len(rightCore))
    while (leftLen + len(spacer) + rightLen) < maxOverlap:
        overlap = (leftCore[-leftLen:] if leftLen else "") + spacer + (rightCore[:rightLen] if rightLen else "")
        if len(overlap) >= minOverlap and (leftLen >= 4 or maxLeft < 4) and (rightLen >= 4 or maxRight < 4):
            metrics = assessIsothermalOverlap(overlap)
            if metrics.standardTmC is not None and metrics.standardTmC >= targetTmC:
                break
        canLeft = leftLen < maxLeft
        canRight = rightLen < maxRight
        if not canLeft and not canRight:
            break
        if canLeft and (leftLen <= rightLen or not canRight):
            leftLen += 1
        else:
            rightLen += 1
    return (leftCore[-leftLen:] if leftLen else ""), (rightCore[:rightLen] if rightLen else "")


def _findExistingTerminalOverlap(
    leftSeq: str,
    rightSeq: str,
    *,
    maxOverlapBp: int | None = None,
) -> str:
    """Return the longest exact terminal overlap (>=15 bp) where leftSeq suffix matches rightSeq prefix in O(L)."""
    window = min(len(leftSeq), len(rightSeq)) if maxOverlapBp is None else min(maxOverlapBp, len(leftSeq), len(rightSeq))
    if window < MIN_EXISTING_OVERLAP_BP:
        return ""
    leftSuffix = leftSeq[-window:].upper()
    rightPrefix = rightSeq[:window].upper()
    pi = [0] * window
    k = 0
    for i in range(1, window):
        ch = rightPrefix[i]
        while k > 0 and rightPrefix[k] != ch:
            k = pi[k - 1]
        if rightPrefix[k] == ch:
            k += 1
        pi[i] = k
    k = 0
    for ch in leftSuffix:
        while k > 0 and rightPrefix[k] != ch:
            k = pi[k - 1]
        if rightPrefix[k] == ch:
            k += 1
    if k < MIN_EXISTING_OVERLAP_BP:
        return ""
    return leftSeq[-k:]


def _pickBindingCore(
    coreRegion: str,
    *,
    isReverse: bool,
    tail5to3: str,
    chemistry: PrimerChemistry,
    template: SequenceRevision | None,
    minLen: int = 18,
    maxLen: int = 30,
    isCanceled: Callable[[], bool] | None = None,
) -> tuple[str, float, float | None, tuple[str, ...]]:
    """Select an optimal 3′ annealing core (18–30 nt) while screening full tailed primer structures."""
    targetTm = 63.0 if chemistry.polymerasePreset == "neb_q5" else 60.0
    maxAllowed = min(maxLen, len(coreRegion))
    minAllowed = min(minLen, maxAllowed)
    best: tuple[float, str, float, float | None, tuple[str, ...]] | None = None

    for length in range(minAllowed, maxAllowed + 1):
        if isCanceled is not None and isCanceled():
            break
        core = reverseComplementBases(coreRegion[-length:], "DNA") if isReverse else coreRegion[:length]
        if set(core) - DEFINITE_DNA_BASES:
            continue
        entry = PrimerEntry("Reverse" if isReverse else "Forward", core, tail5to3)
        coreEst = estimatePrimerMelting(entry, chemistry)
        if coreEst.tmC is None:
            continue
        tmC = coreEst.tmC
        fullEst = estimateFullPrimerMelting(entry, chemistry)
        fullTmC = fullEst.tmC
        gc = 100.0 * (core.count("G") + core.count("C")) / len(core)
        longestRun = max(sum(1 for _ in g) for _, g in groupby(core))

        penalty = abs(tmC - targetTm) * 2.0
        warnings: list[str] = []
        if tmC < 55.0:
            penalty += (55.0 - tmC) * 4.0
            warnings.append(f"3′ annealing core Tm ({tmC:.1f} °C) is below 55 °C.")
        elif tmC > 70.0:
            penalty += (tmC - 70.0) * 3.5
            warnings.append(f"3′ annealing core Tm ({tmC:.1f} °C) is above 70 °C.")
        if gc < 35.0 or gc > 65.0:
            penalty += 3.0
        if longestRun > 4:
            penalty += 3.0 * (longestRun - 4)
            warnings.append(f"3′ annealing core has a {longestRun}-nt homopolymer run.")
        if entry.hasThreePrimeGcClamp:
            penalty -= 1.0

        # Screen single tailed primer (5′ overlap + 3′ core) without wasted dummy partner checks.
        hp, sd = assessSinglePrimerStructures(entry, chemistry)
        if hp.predicted:
            penalty += 8.0
            warnings.append(f"Full primer hairpin ({hp.tmC:.1f} °C).")
        if sd.predicted:
            penalty += 18.0 if sd.threePrimeExtendable else 7.0
            warnings.append(
                f"Full primer {'3′ extendable ' if sd.threePrimeExtendable else ''}self-dimer ({sd.tmC:.1f} °C)."
            )

        if template is not None:
            rev = PrimerRevision("Core", core)
            preview = previewPrimerBindings(
                template,
                rev,
                PcrSettings(
                    chemistry=chemistry,
                    allowStickyTemplate=(template.duplexGeometry is not None),
                    maxTemplateBp=min(8_000_000, max(1_000_000, len(template))),
                ),
            )
            if len(preview.sites) > 1:
                penalty += 20.0 * (len(preview.sites) - 1)
                warnings.append(f"3′ annealing core binds {len(preview.sites)} exact sites on template.")

        candidate = (penalty, core, tmC, fullTmC, tuple(dict.fromkeys(warnings)))
        if best is None or candidate[0] < best[0]:
            best = candidate

    if best is None:
        fallback = reverseComplementBases(coreRegion[-minAllowed:], "DNA") if isReverse else coreRegion[:minAllowed]
        return fallback, 55.0, None, ("Could not optimize 3′ annealing core; using minimum-length binding sequence.",)
    _, core, tmC, fullTmC, warnings = best
    extraWarns = list(warnings)
    if template is not None and (isCanceled is None or not isCanceled()):
        nearHits = findNearMatchOffTargetSites(
            template,
            PrimerRevision("Core", core),
            PcrSettings(
                chemistry=chemistry,
                allowStickyTemplate=(template.duplexGeometry is not None),
                maxTemplateBp=min(8_000_000, max(1_000_000, len(template))),
            ),
            maxMismatches=2,
            minSeedBp=10,
            isCanceled=isCanceled if isCanceled is not None else (lambda: False),
        )
        if nearHits:
            extraWarns.append(
                f"3′ annealing core has {len(nearHits)} near-match off-target binding site(s) "
                f"(≥10 nt 3′ seed with ≤2 mismatches)."
            )
    return core, tmC, fullTmC, tuple(dict.fromkeys(extraWarns))


def _coalesceOriginBridgedLinearParts(parts: list[SimpleLocation]) -> list[SimpleLocation]:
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


def _sliceRevisionWithFeatures(
    source: SequenceRevision,
    start: int,
    end: int,
    *,
    circular: bool,
    label: str,
) -> SequenceRevision:
    """Create a linear sub-revision carrying surviving annotations for mapAssemblyAnnotations."""
    seq = source.sequence.upper()
    length = len(seq)
    subSeq = _extractSpan(seq, start, end, circular=circular)
    subLen = len(subSeq)

    # Build source coordinate -> subSeq offset mapping intervals.
    if not circular:
        segments = ((start, end),)
    else:
        s0, e0 = start % length, end % length
        if s0 == e0:
            segments = ((s0, length), (0, s0)) if s0 > 0 else ((0, length),)
        elif s0 < e0:
            segments = ((s0, e0),)
        else:
            segments = ((s0, length), (0, e0))

    sourceSpans = tuple(
        FragmentSpan(segStart, segEnd)
        for segStart, segEnd in segments
        if segStart < segEnd
    )

    cleanPartName = sanitizeGibsonDisplayName(label, "part")
    partId = sanitizeGibsonIdentifier(cleanPartName, "part")
    record = SeqRecord(
        Seq(subSeq),
        id=partId,
        name=cleanPartName,
        description=source.description,
        annotations={"molecule_type": "DNA", "topology": "linear"},
    )
    span = FragmentSpan(0, subLen)
    bluntEnd = FragmentEnd("blunt", "", None, "unknown", "unknown")
    geometry = DuplexGeometry(span, span, bluntEnd, bluntEnd)
    isUncut = not circular and source.topology != "circular" and start == 0 and end == length
    mappings, _ = mapDigestAnnotations(
        source,
        record,
        sourceSpans,
        geometry,
        isUncut=isUncut,
        makeFeatureId=lambda fid, idx: f"{fid}_{idx}",
    )

    if circular or source.topology == "circular":
        for feat, mapping in zip(record.features, mappings, strict=True):
            srcFeat = source.findFeature(mapping.sourceFeatureId)
            if (
                srcFeat is not None
                and not source.hasUnverifiedFeatureTraversal(srcFeat)
                and any(p.start == 0 for p in srcFeat.parts)
                and any(p.end == length for p in srcFeat.parts)
                and isinstance(feat.location, CompoundLocation)
                and feat.location.operator == "join"
            ):
                mergedParts = _coalesceOriginBridgedLinearParts(list(feat.location.parts))
                if len(mergedParts) < len(feat.location.parts):
                    feat.location = (
                        mergedParts[0]
                        if len(mergedParts) == 1
                        else CompoundLocation(mergedParts, operator="join")
                    )

    return SequenceRevision.fromSeqRecord(record, moleculeType="DNA", duplexGeometry=geometry)


def _resolveDigestCore(
    spec: GibsonPartSpec,
    catalogue: RestrictionCatalogueReader | None,
    kit: GibsonKit,
) -> _ResolvedCore:
    assert spec.sourceRevision is not None
    warnings: list[str] = []
    if not spec.enzymeNames:
        raise ValueError(f"{spec.label}: select 1 or 2 restriction enzymes to linearize this fragment.")
    if catalogue is None:
        raise ValueError("Restriction enzyme catalogue is unavailable.")
    digest = digestRestriction(spec.sourceRevision, catalogue, spec.enzymeNames)
    if (
        digest.status != "completed"
        or not digest.fragments
        or not digest.cuts
    ):
        detail = digest.warnings[0] if digest.warnings else "0 cut sites found"
        raise ValueError(
            f"{spec.label}: {', '.join(spec.enzymeNames)} did not cut this DNA sequence ({detail})."
        )
    if spec.digestFragmentIndex < 0 or spec.digestFragmentIndex >= len(digest.fragments):
        raise ValueError(
            f"{spec.label}: digest fragment index {spec.digestFragmentIndex + 1} is out of range "
            f"for {len(digest.fragments)} digest fragment(s)."
        )
    idx = spec.digestFragmentIndex
    fragment: DNAFragment = digest.fragments[idx]
    if fragment.revision.topology != "linear":
        raise ValueError(
            f"{spec.label}: {', '.join(spec.enzymeNames)} left {spec.label} uncut/circular (0 cuts); "
            "pick a cutting restriction enzyme."
        )
    if digest.warnings:
        warnings.extend(f"{spec.label}: {w}" for w in digest.warnings)
    geom = fragment.geometry
    leftEnd = geom.leftEnd
    rightEnd = geom.rightEnd
    leftKind = leftEnd.kind if leftEnd else "blunt"
    rightKind = rightEnd.kind if rightEnd else "blunt"
    leftFivePrimeOv = 0
    rightFivePrimeOv = 0

    if spec.sitePolicy == "remove":
        # Remove protruding restriction overhangs by keeping only the paired duplex span.
        coreStart, coreEnd = geom.pairedSpan.start, geom.pairedSpan.end
        coreSeq = fragment.referenceSequence[coreStart:coreEnd].upper()
        for sideLabel, endObj in (("left", leftEnd), ("right", rightEnd)):
            if endObj is not None and endObj.kind == "3-prime-overhang":
                ovLen = len(endObj.overhangSequence)
                if kit == "classic_gibson":
                    warnings.append(
                        f"{spec.label} ({sideLabel} {ovLen}-nt 3′ overhang): Classic Gibson Master Mix "
                        "cannot efficiently chew or clip unmatched 3′ restriction overhangs; switch to "
                        "HiFi 2X or set site policy to Regenerate."
                    )
                elif ovLen > 6:
                    warnings.append(
                        f"{spec.label} ({sideLabel} {ovLen}-nt 3′ overhang): long 3′ flaps (>6 nt) may reduce "
                        "HiFi 2X efficiency when removing the restriction site."
                    )
                else:
                    warnings.append(
                        f"{spec.label} ({sideLabel} {ovLen}-nt 3′ overhang): HiFi 2X 3′→5′ proofreading "
                        "will clip the short unmatched 3′ restriction overhang."
                    )
    else:
        coreStart, coreEnd = 0, len(fragment.referenceSequence)
        coreSeq = fragment.referenceSequence.upper()
        if leftEnd is not None and leftEnd.kind == "5-prime-overhang":
            leftFivePrimeOv = len(leftEnd.overhangSequence)
        if rightEnd is not None and rightEnd.kind == "5-prime-overhang":
            rightFivePrimeOv = len(rightEnd.overhangSequence)

    if spec.orientation == "reverse":
        coreSeq = reverseComplementBases(coreSeq, "DNA")
        leftKind, rightKind = rightKind, leftKind
        leftFivePrimeOv, rightFivePrimeOv = rightFivePrimeOv, leftFivePrimeOv

    # Build sub-snapshot for accurate annotation remapping.
    subSnapshot = _sliceRevisionWithFeatures(
        fragment.revision, coreStart, coreEnd, circular=False, label=spec.label,
    )
    if len(coreSeq) < SHORT_DSDNA_CHEWBACK_BP:
        warnings.append(
            f"{spec.label} ({len(coreSeq)} bp) is shorter than {SHORT_DSDNA_CHEWBACK_BP} bp and risks "
            "complete 5′→3′ T5 exonuclease chew-back at 50 °C."
        )
    spanSummary = f"{' + '.join(spec.enzymeNames)} · fragment {idx + 1}/{len(digest.fragments)} ({len(coreSeq):,} bp)"
    return _ResolvedCore(
        spec=spec,
        coreSequence=coreSeq,
        sourceSnapshot=subSnapshot,
        leftEndKind=leftKind,
        rightEndKind=rightKind,
        digestEnzymes=spec.enzymeNames,
        digestFragmentCount=len(digest.fragments),
        leftFivePrimeOverhangBp=leftFivePrimeOv,
        rightFivePrimeOverhangBp=rightFivePrimeOv,
        needsDpnI=False,
        sourceSpanSummary=spanSummary,
        warnings=warnings,
    )


def _resolvePartCore(
    spec: GibsonPartSpec,
    catalogue: RestrictionCatalogueReader | None,
    kit: GibsonKit,
) -> _ResolvedCore:
    if spec.mode == "digest":
        return _resolveDigestCore(spec, catalogue, kit)

    if spec.mode == "ssdna_bridge":
        payload = (
            reverseComplementBases(spec.bridgePayload, "DNA")
            if spec.orientation == "reverse"
            else spec.bridgePayload
        )
        rcTag = " (reverse complement)" if spec.orientation == "reverse" else ""
        return _ResolvedCore(
            spec=spec,
            coreSequence=payload,
            sourceSnapshot=None,
            leftEndKind="ssDNA",
            rightEndKind="ssDNA",
            sourceSpanSummary=f"ssDNA bridge payload ({len(payload)} nt){rcTag}",
            warnings=[],
        )

    assert spec.sourceRevision is not None
    source = spec.sourceRevision
    seq = source.sequence.upper()
    circular = source.topology == "circular"
    warnings: list[str] = []

    if spec.mode == "pcr":
        start = 0 if spec.targetStart is None else spec.targetStart
        end = len(seq) if spec.targetEnd is None else spec.targetEnd
        coreSeq = _extractSpan(seq, start, end, circular=circular)
        subSnapshot = _sliceRevisionWithFeatures(
            source, start, end, circular=circular, label=spec.label,
        )
        if spec.orientation == "reverse":
            coreSeq = reverseComplementBases(coreSeq, "DNA")
        needsDpnI = circular
        if needsDpnI:
            markerNote = " (carries an antibiotic resistance marker)" if _hasAntibioticResistanceMarker(source) else ""
            warnings.append(
                f"{spec.label}: treat PCR product with DpnI before cleanup to digest circular parental plasmid template{markerNote}."
            )
        if len(coreSeq) < SHORT_DSDNA_CHEWBACK_BP:
            warnings.append(
                f"{spec.label} ({len(coreSeq)} bp) is shorter than {SHORT_DSDNA_CHEWBACK_BP} bp and risks "
                "complete 5′→3′ T5 exonuclease chew-back at 50 °C; consider an ssDNA bridging oligo."
            )
        dispStart = (start % len(seq)) + 1
        dispEnd = len(seq) if (end == len(seq) or end % len(seq) == 0) else (end % len(seq))
        wrapTag = " (wraps origin)" if circular and start > end and end > 0 else ""
        spanSummary = f"PCR {dispStart:,}..{dispEnd:,}{wrapTag} ({len(coreSeq):,} bp)"
        return _ResolvedCore(
            spec=spec,
            coreSequence=coreSeq,
            sourceSnapshot=subSnapshot,
            leftEndKind="blunt",
            rightEndKind="blunt",
            needsDpnI=needsDpnI,
            sourceSpanSummary=spanSummary,
            warnings=warnings,
        )

    # mode == "dsdna_fragment" (pre-made linear dsDNA / synthetic Block)
    coreSeq = reverseComplementBases(seq, "DNA") if spec.orientation == "reverse" else seq
    if len(coreSeq) < SHORT_DSDNA_CHEWBACK_BP:
        warnings.append(
            f"{spec.label} ({len(coreSeq)} bp) is shorter than {SHORT_DSDNA_CHEWBACK_BP} bp and risks "
            "complete 5′→3′ T5 exonuclease chew-back at 50 °C; consider an ssDNA bridging oligo."
        )
    if spec.homologyMode == "append_for_synthesis" and len(coreSeq) > 3000:
        warnings.append(
            f"{spec.label} ({len(coreSeq):,} bp) exceeds typical 3 kb single-piece dsDNA block synthesis limits."
        )
    subSnapshot = _sliceRevisionWithFeatures(
        source, 0, len(seq), circular=False, label=spec.label,
    )
    modeNote = "existing homology" if spec.homologyMode == "existing" else "append synthesis homology arms"
    return _ResolvedCore(
        spec=spec,
        coreSequence=coreSeq,
        sourceSnapshot=subSnapshot,
        leftEndKind="blunt",
        rightEndKind="blunt",
        sourceSpanSummary=f"dsDNA fragment · {modeNote} ({len(coreSeq):,} bp)",
        warnings=warnings,
    )


def _extractCodingBases(sequence: str, feat) -> str:
    """Extract concatenated 5'->3' coding bases for a multi-part or origin-wrapping CDS."""
    chunks: list[str] = []
    for part in feat.parts:
        assert part.start is not None and part.end is not None
        sub = sequence[part.start : part.end]
        chunks.append(reverseComplementBases(sub, "DNA") if part.strand == -1 else sub)
    return "".join(chunks)


def _parseIntQualifier(feat, key: str, default: int, *, validValues: tuple[int, ...] | None = None) -> int:
    raw = next(iter(feat.qualifierValues(key)), "").strip()
    if not raw:
        return default
    try:
        value = int(raw)
    except ValueError:
        return default
    if validValues is not None and value not in validValues:
        return default
    return value if value >= 1 else default


def _checkJunctionReadingFrame(
    product: SequenceRevision,
    junctionStart: int,
    junctionEnd: int,
) -> tuple[GibsonFrameStatus, str, tuple[str, ...]]:
    """Inspect whether two CDS annotations fuse across a junction in-frame, inverted, or with frameshift/stop."""
    return checkJunctionReadingFrame(product, junctionStart, junctionEnd, maxGapBp=150)


def _assessDnaFragmentSynthesis(label: str, sequence: str) -> list[str]:
    """Screen synthetic dsDNA blocks/gene fragments (post-arm append) for common synthesis risks."""
    warnings: list[str] = []
    n = len(sequence)
    if n < 125:
        warnings.append(
            f"{label}: total synthetic fragment length ({n} bp) is below 125 bp minimum for standard dsDNA blocks; "
            "consider an ssDNA bridging oligo."
        )
    elif n > 3000:
        warnings.append(
            f"{label}: total synthetic fragment length ({n:,} bp including homology arms) exceeds 3,000 bp dsDNA block limit."
        )
    if n > 0:
        gc = 100.0 * (sequence.count("G") + sequence.count("C")) / n
        if gc < 25.0 or gc > 65.0:
            warnings.append(f"{label}: overall GC content ({gc:.1f}%) is outside typical 25–65% dsDNA block synthesis guidelines.")
        if n >= 50:
            worstSpike = max(
                100.0 * (sequence[i : i + 50].count("G") + sequence[i : i + 50].count("C")) / 50.0
                for i in range(0, n - 49, 10)
            )
            lowestSpike = min(
                100.0 * (sequence[i : i + 50].count("G") + sequence[i : i + 50].count("C")) / 50.0
                for i in range(0, n - 49, 10)
            )
            if worstSpike > 80.0 or lowestSpike < 20.0:
                warnings.append(
                    f"{label}: extreme 50 bp local GC window ({lowestSpike:.0f}%–{worstSpike:.0f}%) may delay or block gene synthesis."
                )
        for ch, g in groupby(sequence):
            runLen = sum(1 for _ in g)
            if ch in ("G", "C") and runLen >= 6:
                warnings.append(f"{label}: contains {runLen}-bp poly-{ch} homopolymer (risk of synthesis failure).")
                break
            if ch in ("A", "T") and runLen >= 10:
                warnings.append(f"{label}: contains {runLen}-bp poly-{ch} homopolymer (risk of synthesis failure).")
                break
        if n >= 60:
            endWin = sequence[:50]
            tailWin = sequence[-50:]
            for kStart in range(len(endWin) - 17):
                kmer = endWin[kStart : kStart + 18]
                if kmer in tailWin or reverseComplementBases(kmer, "DNA") in tailWin:
                    warnings.append(f"{label}: ≥18 bp terminal repeat/inverted repeat near fragment ends may impair synthesis.")
                    break
    return warnings


def _designSangerVerificationPrimers(
    product: SequenceRevision,
    junctionBounds: Sequence[tuple[int, int, int]],
    chemistry: PrimerChemistry,
    *,
    isCanceled: Callable[[], bool] | None = None,
) -> tuple[GibsonOligoOrderItem, ...]:
    """Design unique Sanger verification primers positioned 80–150 bp outside each Gibson seam."""
    _ = chemistry
    sangerChem = SANGER_SEQUENCING_CHEMISTRY
    seq = product.sequence.upper()
    totalLen = len(seq)
    if totalLen < 160 or not junctionBounds:
        return ()
    circular = product.topology == "circular"
    primers: list[GibsonOligoOrderItem] = []
    covered: set[int] = set()

    for jIdx, jStart, jEnd in junctionBounds:
        if isCanceled is not None and isCanceled():
            break
        if jIdx in covered:
            continue
        best: tuple[float, str, float, int, str, tuple[str, ...]] | None = None
        # Prefer forward primer 80–150 bp upstream of jStart so clean Sanger trace (70..650 bp) spans junction.
        for offset in range(95, 155, 5):
            if not circular and jStart - offset < 0:
                continue
            startPos = (jStart - offset) % totalLen if circular else (jStart - offset)
            for length in (20, 21, 19, 22, 18, 23, 24):
                cand = _extractCircularSlice(seq, startPos, length)
                if len(cand) != length or set(cand) - DEFINITE_DNA_BASES:
                    continue
                est = estimatePrimerMelting(PrimerEntry("Forward", cand, ""), sangerChem)
                if est.tmC is None or not 54.0 <= est.tmC <= 64.0:
                    continue
                if any(sum(1 for _ in g) > 4 for _, g in groupby(cand)):
                    continue
                hp, sd = assessSinglePrimerStructures(PrimerEntry("Forward", cand, ""), sangerChem)
                if hp.predicted or sd.threePrimeExtendable:
                    continue
                rev = PrimerRevision(f"Seq_J{jIdx}", cand)
                preview = previewPrimerBindings(
                    product,
                    rev,
                    PcrSettings(
                        chemistry=sangerChem,
                        allowStickyTemplate=(product.duplexGeometry is not None),
                        maxTemplateBp=min(8_000_000, max(1_000_000, len(product))),
                    ),
                )
                if len(preview.sites) != 1:
                    continue
                score = abs(est.tmC - 58.0) + abs(offset - 115) * 0.05
                if sd.predicted:
                    score += 4.0
                if cand[-1] in ("G", "C"):
                    score -= 0.5
                pWarns: tuple[str, ...] = ()
                if sd.predicted:
                    pWarns = (f"Self-dimer predicted ({sd.tmC:.1f} °C).",)
                if best is None or score < best[0]:
                    best = (score, cand, est.tmC, startPos, "fwd", pWarns)
            if best is not None and best[0] < 2.0:
                break

        # Fallback: reverse primer 80–150 bp downstream of jEnd (critical near linear 5′ ends).
        if best is None:
            for offset in range(95, 155, 5):
                if not circular and jEnd + offset + 24 > totalLen:
                    continue
                endPos = (jEnd + offset) % totalLen if circular else (jEnd + offset)
                for length in (20, 21, 19, 22, 18, 23, 24):
                    raw = _extractCircularSlice(seq, endPos, length)
                    cand = reverseComplementBases(raw, "DNA")
                    if len(cand) != length or set(cand) - DEFINITE_DNA_BASES:
                        continue
                    est = estimatePrimerMelting(PrimerEntry("Reverse", cand, ""), sangerChem)
                    if est.tmC is None or not 54.0 <= est.tmC <= 64.0:
                        continue
                    if any(sum(1 for _ in g) > 4 for _, g in groupby(cand)):
                        continue
                    hp, sd = assessSinglePrimerStructures(PrimerEntry("Reverse", cand, ""), sangerChem)
                    if hp.predicted or sd.threePrimeExtendable:
                        continue
                    rev = PrimerRevision(f"Seq_J{jIdx}_R", cand)
                    preview = previewPrimerBindings(
                        product,
                        rev,
                        PcrSettings(
                            chemistry=sangerChem,
                            allowStickyTemplate=(product.duplexGeometry is not None),
                            maxTemplateBp=min(8_000_000, max(1_000_000, len(product))),
                        ),
                    )
                    if len(preview.sites) != 1:
                        continue
                    score = abs(est.tmC - 58.0) + abs(offset - 115) * 0.05
                    if sd.predicted:
                        score += 4.0
                    if cand[-1] in ("G", "C"):
                        score -= 0.5
                    pWarns = (f"Self-dimer predicted ({sd.tmC:.1f} °C).",) if sd.predicted else ()
                    if best is None or score < best[0]:
                        best = (score, cand, est.tmC, endPos, "rev", pWarns)
                if best is not None and best[0] < 2.0:
                    break

        if best is None:
            continue
        _, oligoSeq, tmC, anchorPos, direction, sangerWarns = best
        nearHits = findNearMatchOffTargetSites(
            product,
            PrimerRevision(f"Seq_J{jIdx}", oligoSeq),
            PcrSettings(
                chemistry=sangerChem,
                allowStickyTemplate=(product.duplexGeometry is not None),
                maxTemplateBp=min(8_000_000, max(1_000_000, len(product))),
            ),
            maxMismatches=2,
            minSeedBp=10,
            isCanceled=isCanceled if isCanceled is not None else (lambda: False),
        )
        if nearHits:
            sangerWarns = (*sangerWarns, f"{len(nearHits)} near-match off-target binding site(s) on construct.")

        # Track additional nearby junctions also covered within a 550 bp clean Sanger read window.
        coveredHere = [jIdx]
        for otherIdx, oStart, oEnd in junctionBounds:
            if otherIdx == jIdx:
                continue
            if direction == "fwd":
                dist = (oStart - anchorPos) % totalLen if circular else (oStart - anchorPos)
            else:
                dist = (anchorPos - oEnd) % totalLen if circular else (anchorPos - oEnd)
            if 65 <= dist <= 550:
                coveredHere.append(otherIdx)
        for item in coveredHere:
            covered.add(item)
        covLabel = ", ".join(f"J{num}" for num in coveredHere)
        suffix = "F" if direction == "fwd" else "R"
        primers.append(GibsonOligoOrderItem(
            name=f"Seq_J{jIdx}_{suffix}",
            role="sanger_verification",
            partId=f"junction-{jIdx}",
            partLabel=f"Verify {covLabel}",
            tailSequence="",
            annealingSequence=oligoSeq,
            sequence=oligoSeq,
            lengthNt=len(oligoSeq),
            coreTmC=tmC,
            fullTmC=tmC,
            recommendedTaC=None,
            purification=_purificationTier(len(oligoSeq)),
            notes=f"Sanger sequencing primer covering {covLabel} (binds at {anchorPos + 1:,} bp)",
            warnings=sangerWarns,
        ))
    return tuple(primers)


def _isTailCapablePart(spec: GibsonPartSpec) -> bool:
    return spec.mode == "pcr" or (spec.mode == "dsdna_fragment" and spec.homologyMode == "append_for_synthesis")


def _validateGibsonParts(
    partTuple: tuple[GibsonPartSpec, ...],
    opts: GibsonDesignSettings,
) -> tuple[GibsonAssemblyStatus, str] | None:
    minParts = 1 if opts.targetTopology == "circular" else 2
    if len(partTuple) < minParts:
        need = "at least 1 backbone sequence" if opts.targetTopology == "circular" else "at least 2 DNA fragments"
        return "incomplete", f"Add {need} to design a {opts.targetTopology} Gibson assembly."
    if partTuple[0].mode == "ssdna_bridge":
        return "incompatible", "The first part (backbone) must be double-stranded DNA (digest, PCR, or linear dsDNA fragment)."
    partCount = len(partTuple)
    for idx, spec in enumerate(partTuple):
        if spec.mode != "ssdna_bridge":
            continue
        prevSpec = partTuple[(idx - 1) % partCount]
        nextSpec = partTuple[(idx + 1) % partCount]
        if prevSpec.mode == "ssdna_bridge" or nextSpec.mode == "ssdna_bridge":
            return "incompatible", f"{spec.label}: an ssDNA bridging oligo must sit between two double-stranded DNA parts."
        if opts.targetTopology == "linear" and idx in (0, partCount - 1):
            return "incompatible", f"{spec.label}: in a linear assembly, an ssDNA bridge must sit between two internal dsDNA parts."
    return None


def _planGibsonJunctions(
    cores: Sequence[_ResolvedCore],
    spacerMap: dict[int, str],
    opts: GibsonDesignSettings,
    canceled: Callable[[], bool],
    allWarnings: list[str],
) -> tuple[list[str], list[str], list[int], list[dict[str, object]], bool] | None:
    partCount = len(cores)
    junctionCount = partCount if opts.targetTopology == "circular" else (partCount - 1)
    leftExt: list[str] = ["" for _ in range(partCount)]
    rightExt: list[str] = ["" for _ in range(partCount)]
    existingTrim: list[int] = [0 for _ in range(junctionCount)]
    junctionMeta: list[dict[str, object]] = []
    anyIncompatible = False

    for j in range(junctionCount):
        if canceled():
            return None
        leftIdx = j
        rightIdx = (j + 1) % partCount
        leftCore = cores[leftIdx]
        rightCore = cores[rightIdx]
        spacer = spacerMap.get(j + 1, "")
        closesCircle = opts.targetTopology == "circular" and j == junctionCount - 1
        jWarnings: list[str] = []

        if leftCore.spec.mode == "ssdna_bridge":
            arm = _growHomologyArm(
                rightCore.coreSequence,
                fromEnd=False,
                minOverlap=max(opts.minOverlapBp, 25),
                maxOverlap=max(opts.maxOverlapBp, 30),
                targetTmC=opts.targetOverlapTmC,
                chewBackBp=rightCore.leftFivePrimeOverhangBp,
            )
            rightExt[leftIdx] = spacer + arm
            overlapSeq = arm
            leftTailLen, rightTailLen = len(spacer) + len(arm), 0
            status: GibsonJunctionStatus = "compatible" if len(arm) >= MIN_EXISTING_OVERLAP_BP else "incompatible"
            reason = f"ssDNA bridge 3′ arm ({len(arm)} bp homology to {rightCore.spec.label})"
        elif rightCore.spec.mode == "ssdna_bridge":
            arm = _growHomologyArm(
                leftCore.coreSequence,
                fromEnd=True,
                minOverlap=max(opts.minOverlapBp, 25),
                maxOverlap=max(opts.maxOverlapBp, 30),
                targetTmC=opts.targetOverlapTmC,
                chewBackBp=leftCore.rightFivePrimeOverhangBp,
            )
            leftExt[rightIdx] = arm + spacer
            overlapSeq = arm
            leftTailLen, rightTailLen = 0, len(arm) + len(spacer)
            status = "compatible" if len(arm) >= MIN_EXISTING_OVERLAP_BP else "incompatible"
            reason = f"ssDNA bridge 5′ arm ({len(arm)} bp homology to {leftCore.spec.label})"
        else:
            leftCanTail = _isTailCapablePart(leftCore.spec)
            rightCanTail = _isTailCapablePart(rightCore.spec)
            if leftCanTail and rightCanTail:
                if len(spacer) >= opts.minOverlapBp:
                    rightTailOfLeft, leftTailOfRight = _splitSpacerArms(
                        spacer,
                        opts.minOverlapBp,
                        maxOverlap=opts.maxOverlapBp,
                        targetTmC=opts.targetOverlapTmC,
                    )
                    rightExt[leftIdx] = rightTailOfLeft
                    leftExt[rightIdx] = leftTailOfRight
                    sharedLen = len(rightTailOfLeft) + len(leftTailOfRight) - len(spacer)
                    overlapSeq = rightTailOfLeft[-sharedLen:] if sharedLen > 0 else spacer
                    leftTailLen = len(rightTailOfLeft)
                    rightTailLen = len(leftTailOfRight)
                    status = "compatible" if len(overlapSeq) >= MIN_EXISTING_OVERLAP_BP else "incompatible"
                    reason = f"Split long spacer ({len(spacer)} bp spacer shared across {len(overlapSeq)} bp central overlap)"
                else:
                    existing = (
                        _findExistingTerminalOverlap(leftCore.coreSequence, rightCore.coreSequence)
                        if (not spacer and not (partCount == 1 and leftIdx == rightIdx))
                        else ""
                    )
                    if (
                        len(existing) >= opts.minOverlapBp
                        and not (set(existing) - DEFINITE_DNA_BASES)
                        and len(set(existing)) >= 2
                    ):
                        overlapSeq = existing
                        existingTrim[j] = len(existing)
                        leftTailLen, rightTailLen = 0, 0
                        status = "compatible"
                        reason = f"Reused existing terminal homology ({len(existing)} bp)"
                        jWarnings.append(
                            f"J{j + 1}: reused {len(existing)} bp existing terminal homology between "
                            f"{leftCore.spec.label} and {rightCore.spec.label} without duplicating primer tails."
                        )
                    else:
                        leftArm, rightArm = _growSplitOverlap(
                            leftCore.coreSequence,
                            rightCore.coreSequence,
                            spacer,
                            minOverlap=opts.minOverlapBp,
                            maxOverlap=opts.maxOverlapBp,
                            targetTmC=opts.targetOverlapTmC,
                        )
                        rightExt[leftIdx] = spacer + rightArm
                        leftExt[rightIdx] = leftArm + spacer
                        overlapSeq = leftArm + spacer + rightArm
                        leftTailLen = len(rightExt[leftIdx])
                        rightTailLen = len(leftExt[rightIdx])
                        status = "compatible" if len(overlapSeq) >= MIN_EXISTING_OVERLAP_BP else "incompatible"
                        reason = f"Split overlap ({len(leftArm)} bp left + {len(spacer)} bp spacer + {len(rightArm)} bp right)"
            elif leftCanTail and not rightCanTail:
                chewBp = rightCore.leftFivePrimeOverhangBp
                arm = _growHomologyArm(
                    rightCore.coreSequence,
                    fromEnd=False,
                    minOverlap=opts.minOverlapBp,
                    maxOverlap=opts.maxOverlapBp,
                    targetTmC=opts.targetOverlapTmC,
                    chewBackBp=chewBp,
                )
                rightExt[leftIdx] = spacer + arm
                overlapSeq = arm
                leftTailLen, rightTailLen = len(rightExt[leftIdx]), 0
                effectiveArmLen = len(arm) - chewBp if chewBp > 0 else len(arm)
                status = "compatible" if effectiveArmLen >= MIN_EXISTING_OVERLAP_BP else "incompatible"
                chewNote = f" (+{chewBp} bp compensating T5 5′ chew-back)" if chewBp > 0 else ""
                reason = f"Unilateral overlap on {leftCore.spec.label} ({len(arm)} bp matching {rightCore.spec.label}{chewNote})"
            elif rightCanTail and not leftCanTail:
                chewBp = leftCore.rightFivePrimeOverhangBp
                arm = _growHomologyArm(
                    leftCore.coreSequence,
                    fromEnd=True,
                    minOverlap=opts.minOverlapBp,
                    maxOverlap=opts.maxOverlapBp,
                    targetTmC=opts.targetOverlapTmC,
                    chewBackBp=chewBp,
                )
                leftExt[rightIdx] = arm + spacer
                overlapSeq = arm
                leftTailLen, rightTailLen = 0, len(leftExt[rightIdx])
                effectiveArmLen = len(arm) - chewBp if chewBp > 0 else len(arm)
                status = "compatible" if effectiveArmLen >= MIN_EXISTING_OVERLAP_BP else "incompatible"
                chewNote = f" (+{chewBp} bp compensating T5 5′ chew-back)" if chewBp > 0 else ""
                reason = f"Unilateral overlap on {rightCore.spec.label} ({len(arm)} bp matching {leftCore.spec.label}{chewNote})"
            elif spacer:
                overlapSeq = ""
                leftTailLen, rightTailLen = 0, 0
                status = "incompatible"
                reason = (
                    "Cannot insert custom spacer bases between two fixed dsDNA fragments without PCR, "
                    "synthesis homology arms, or an ssDNA bridge."
                )
            else:
                maxExisting = (
                    max(0, len(leftCore.coreSequence) - 1)
                    if (partCount == 1 and leftIdx == rightIdx)
                    else None
                )
                found = _findExistingTerminalOverlap(
                    leftCore.coreSequence,
                    rightCore.coreSequence,
                    maxOverlapBp=maxExisting,
                )
                overlapSeq = found
                existingTrim[j] = len(found)
                leftTailLen, rightTailLen = 0, 0
                if found:
                    status = "compatible"
                    reason = f"Existing terminal homology ({len(found)} bp)"
                else:
                    status = "incompatible"
                    reason = (
                        f"No ≥{MIN_EXISTING_OVERLAP_BP} bp terminal overlap between fixed parts "
                        f"{leftCore.spec.label} and {rightCore.spec.label}. Switch one part to PCR, "
                        "append synthesis arms, or insert an ssDNA bridge."
                    )

        if status != "compatible":
            anyIncompatible = True

        scoreSeq = overlapSeq
        if leftCanTailOrBridge := (
            leftCore.spec.mode == "digest"
            and rightCore.spec.mode != "digest"
            and leftCore.rightFivePrimeOverhangBp > 0
            and len(overlapSeq) > leftCore.rightFivePrimeOverhangBp
        ):
            scoreSeq = overlapSeq[:-leftCore.rightFivePrimeOverhangBp]
        elif (
            rightCore.spec.mode == "digest"
            and leftCore.spec.mode != "digest"
            and rightCore.leftFivePrimeOverhangBp > 0
            and len(overlapSeq) > rightCore.leftFivePrimeOverhangBp
        ):
            scoreSeq = overlapSeq[rightCore.leftFivePrimeOverhangBp:]
        _ = leftCanTailOrBridge

        metrics = assessIsothermalOverlap(
            scoreSeq if len(scoreSeq) >= 2 else overlapSeq,
            temperatureC=50.0,
            tubeChemistry=ISOTHERMAL_GIBSON_CHEMISTRY,
            referenceChemistry=NEB_OVERLAP_REFERENCE_CHEMISTRY,
        )
        if status == "compatible":
            if partCount >= 4 and len(overlapSeq) < 20:
                jWarnings.append(
                    f"J{j + 1}: {len(overlapSeq)} bp overlap is below NEB's 20 bp minimum "
                    f"recommendation for {partCount}-fragment assemblies (recommended 20–30 bp)."
                )
            if metrics.standardTmC is not None and metrics.standardTmC < 48.0:
                jWarnings.append(
                    f"J{j + 1}: overlap Tm ({metrics.standardTmC:.1f} °C) is below NEB's 48 °C minimum."
                )
            if metrics.dgAtTempKcal is not None and metrics.dgAtTempKcal > -8.0:
                jWarnings.append(
                    f"J{j + 1}: weak 50 °C overlap stability (ΔG°50 = {metrics.dgAtTempKcal:.1f} kcal/mol)."
                )

        exposedTopWindow = (leftCore.coreSequence[-40:] + rightExt[leftIdx])[-60:]
        exposedBottomWindow = reverseComplementBases((leftExt[rightIdx] + rightCore.coreSequence[:40])[:60], "DNA")
        hpTop = assessIsothermalHairpin(exposedTopWindow, temperatureC=50.0, name=f"J{j + 1} 3′ top overhang hairpin")
        hpBot = assessIsothermalHairpin(exposedBottomWindow, temperatureC=50.0, name=f"J{j + 1} 3′ bottom overhang hairpin")
        hpCheck = hpTop
        if hpBot.predicted and (not hpTop.predicted or (hpBot.dg37 is not None and (hpTop.dg37 is None or hpBot.dg37 < hpTop.dg37))):
            hpCheck = hpBot
        if hpCheck.predicted and hpCheck.dg37 is not None and hpCheck.dg37 <= -2.5:
            jWarnings.append(
                f"J{j + 1}: stable 50 °C hairpin in exposed 3′ overhang "
                f"(Tm {hpCheck.tmC:.1f} °C, ΔG°50 {hpCheck.dg37:.1f} kcal/mol)."
            )

        allWarnings.extend(jWarnings)
        junctionMeta.append({
            "index": j + 1,
            "leftIdx": leftIdx,
            "rightIdx": rightIdx,
            "closesCircle": closesCircle,
            "status": status,
            "overlapSequence": overlapSeq,
            "spacerBases": spacer,
            "leftTailLengthBp": leftTailLen,
            "rightTailLengthBp": rightTailLen,
            "metrics": metrics,
            "hpCheck": hpCheck,
            "reason": reason,
            "warnings": jWarnings,
            "exposedWindow": exposedTopWindow,
            "exposedBottomWindow": exposedBottomWindow,
        })

    return leftExt, rightExt, existingTrim, junctionMeta, anyIncompatible


def _designPartOligos(
    cores: Sequence[_ResolvedCore],
    leftExt: Sequence[str],
    rightExt: Sequence[str],
    opts: GibsonDesignSettings,
    canceled: Callable[[], bool],
    allWarnings: list[str],
) -> tuple[list[GibsonPreparedPart], list[GibsonOligoOrderItem]] | None:
    preparedParts: list[GibsonPreparedPart] = []
    oligos: list[GibsonOligoOrderItem] = []
    usedPrefixes: dict[str, int] = {}

    def _uniquePrefix(rawLabel: str, fallback: str) -> str:
        base = "".join(ch if ch.isalnum() or ch in ("_", "-") else "_" for ch in rawLabel).strip("_")[:22] or fallback
        count = usedPrefixes.get(base, 0) + 1
        usedPrefixes[base] = count
        return base if count == 1 else f"{base}_{count}"

    for idx, core in enumerate(cores):
        if canceled():
            return None
        spec = core.spec
        lTail = leftExt[idx]
        rTail = rightExt[idx]
        preparedSeq = lTail + core.coreSequence + rTail
        pWarnings = list(core.warnings or ())
        fwdItem: GibsonOligoOrderItem | None = None
        revItem: GibsonOligoOrderItem | None = None
        taC: float | None = None
        extSec: int | None = None

        if spec.mode == "pcr":
            coreMaxLen = max(15, len(core.coreSequence) // 2) if 30 <= len(core.coreSequence) < 60 else 30
            fwdCore, fwdTm, fwdFullTm, fwdWarn = _pickBindingCore(
                core.coreSequence,
                isReverse=False,
                tail5to3=lTail,
                chemistry=opts.chemistry,
                template=spec.sourceRevision,
                maxLen=coreMaxLen,
                isCanceled=canceled,
            )
            revTail5to3 = reverseComplementBases(rTail, "DNA") if rTail else ""
            revCore, revTm, revFullTm, revWarn = _pickBindingCore(
                core.coreSequence,
                isReverse=True,
                tail5to3=revTail5to3,
                chemistry=opts.chemistry,
                template=spec.sourceRevision,
                maxLen=coreMaxLen,
                isCanceled=canceled,
            )
            taC = recommendedAnnealingC(fwdTm, revTm, opts.chemistry)
            extSec = _extensionSecondsForLength(len(preparedSeq), opts.chemistry)

            pairChecks = assessPrimerStructures(
                PrimerEntry("Forward", fwdCore, lTail),
                PrimerEntry("Reverse", revCore, revTail5to3),
                opts.chemistry,
                isCanceled=canceled,
            )
            het = pairChecks[-1]
            pairWarn: list[str] = []
            if len(fwdCore) + len(revCore) > len(core.coreSequence):
                overlapBp = len(fwdCore) + len(revCore) - len(core.coreSequence)
                pairWarn.append(
                    f"Forward and reverse 3′ annealing cores overlap by {overlapBp} bp on the {len(core.coreSequence)} bp "
                    "template; consider using an ssdna_bridge or dsdna_fragment instead."
                )
            if het.predicted:
                pairWarn.append(
                    f"Primer pair {'3′ extendable ' if het.threePrimeExtendable else ''}heterodimer ({het.tmC:.1f} °C)."
                )
            if abs(fwdTm - revTm) > 5.0:
                pairWarn.append(f"3′ core ΔTm is {abs(fwdTm - revTm):.1f} °C (> 5 °C).")

            safePrefix = _uniquePrefix(spec.label, f"Part{idx + 1}")
            fwdSeq = lTail + fwdCore
            revSeq = revTail5to3 + revCore
            fwdItem = GibsonOligoOrderItem(
                name=f"{safePrefix}_Gib_F",
                role="forward_primer",
                partId=spec.partId,
                partLabel=spec.label,
                tailSequence=lTail,
                annealingSequence=fwdCore,
                sequence=fwdSeq,
                lengthNt=len(fwdSeq),
                coreTmC=fwdTm,
                fullTmC=fwdFullTm,
                recommendedTaC=taC,
                purification=_purificationTier(len(fwdSeq)),
                notes=f"5′ tail {len(lTail)} nt + 3′ core {len(fwdCore)} nt · Ta {taC:.1f} °C",
                warnings=tuple(dict.fromkeys((*fwdWarn, *pairWarn))),
            )
            revItem = GibsonOligoOrderItem(
                name=f"{safePrefix}_Gib_R",
                role="reverse_primer",
                partId=spec.partId,
                partLabel=spec.label,
                tailSequence=revTail5to3,
                annealingSequence=revCore,
                sequence=revSeq,
                lengthNt=len(revSeq),
                coreTmC=revTm,
                fullTmC=revFullTm,
                recommendedTaC=taC,
                purification=_purificationTier(len(revSeq)),
                notes=f"5′ tail {len(revTail5to3)} nt + 3′ core {len(revCore)} nt · Ta {taC:.1f} °C",
                warnings=tuple(dict.fromkeys((*revWarn, *pairWarn))),
            )
            oligos.extend((fwdItem, revItem))
            pWarnings.extend(f"{fwdItem.name}: {w}" for w in fwdWarn)
            pWarnings.extend(f"{revItem.name}: {w}" for w in revWarn)
            pWarnings.extend(pairWarn)
            if len(fwdSeq) > 60 or len(revSeq) > 60:
                pWarnings.append(f"{spec.label}: primer exceeds 60 nt; PAGE or long-oligo purification recommended.")
        elif spec.mode == "ssdna_bridge":
            safePrefix = _uniquePrefix(spec.label, f"Bridge{idx + 1}")
            if len(preparedSeq) > MAX_SSDNA_BRIDGE_NT:
                pWarnings.append(
                    f"{spec.label}: ssDNA bridge oligo ({len(preparedSeq)} nt) exceeds {MAX_SSDNA_BRIDGE_NT} nt; "
                    "consider switching to a dsDNA Block."
                )
            elif len(preparedSeq) > 120:
                pWarnings.append(
                    f"{spec.label}: ssDNA bridge oligo ({len(preparedSeq)} nt) exceeds 120 nt; order as a long synthetic oligo."
                )
            bridgeHp = assessIsothermalHairpin(preparedSeq, temperatureC=50.0, name=f"{spec.label} 50 °C fold")
            if bridgeHp.predicted and bridgeHp.dg37 is not None and bridgeHp.dg37 <= -3.0:
                pWarnings.append(
                    f"{spec.label}: ssDNA bridge forms a 50 °C hairpin (Tm {bridgeHp.tmC:.1f} °C, ΔG°50 {bridgeHp.dg37:.1f} kcal/mol)."
                )
            oligos.append(GibsonOligoOrderItem(
                name=f"{safePrefix}_ssBridge",
                role="ssdna_bridge",
                partId=spec.partId,
                partLabel=spec.label,
                tailSequence=lTail,
                annealingSequence=core.coreSequence + rTail,
                sequence=preparedSeq,
                lengthNt=len(preparedSeq),
                purification=_purificationTier(len(preparedSeq)),
                notes=f"Single-stranded bridging oligo ({len(lTail)} nt left + {len(core.coreSequence)} nt payload + {len(rTail)} nt right)",
                warnings=tuple(dict.fromkeys(pWarnings)),
            ))
        elif spec.mode == "dsdna_fragment" and spec.homologyMode == "append_for_synthesis":
            pWarnings.extend(_assessDnaFragmentSynthesis(spec.label, preparedSeq))
            safePrefix = _uniquePrefix(spec.label, f"Block{idx + 1}")
            oligos.append(GibsonOligoOrderItem(
                name=f"{safePrefix}_Block",
                role="dsdna_synthesis",
                partId=spec.partId,
                partLabel=spec.label,
                tailSequence=lTail,
                annealingSequence=core.coreSequence,
                sequence=preparedSeq,
                lengthNt=len(preparedSeq),
                purification=_purificationTier(len(preparedSeq), isDsDna=True),
                notes=f"Synthetic dsDNA fragment with {len(lTail)} bp 5′ and {len(rTail)} bp 3′ Gibson arms",
                warnings=tuple(dict.fromkeys(pWarnings)),
            ))

        allWarnings.extend(pWarnings)
        preparedParts.append(GibsonPreparedPart(
            partId=spec.partId,
            role=spec.role,
            mode=spec.mode,
            label=spec.label,
            sourceRevision=spec.sourceRevision,
            orientation=spec.orientation,
            coreSequence=core.coreSequence,
            preparedSequence=preparedSeq,
            preparedLengthBp=len(preparedSeq),
            leftOverlapBp=len(lTail),
            rightOverlapBp=len(rTail),
            digestEnzymes=core.digestEnzymes,
            digestFragmentCount=core.digestFragmentCount,
            leftEndKind=core.leftEndKind,
            rightEndKind=core.rightEndKind,
            forwardPrimer=fwdItem,
            reversePrimer=revItem,
            recommendedTaC=taC,
            extensionSeconds=extSec,
            needsDpnI=core.needsDpnI,
            sourceSpanSummary=core.sourceSpanSummary,
            warnings=tuple(dict.fromkeys(pWarnings)),
        ))

    return preparedParts, oligos


def _longestSeedMatchBp(needle: str, haystack: str, seedLen: int) -> int:
    """Return the longest exact substring match length (>= seedLen) of needle in haystack, or 0."""
    if needle in haystack:
        return len(needle)
    best = 0
    nLen = len(needle)
    hLen = len(haystack)
    for start in range(0, nLen - seedLen + 1):
        seed = needle[start : start + seedLen]
        pos = haystack.find(seed)
        while pos >= 0:
            leftExt = 0
            while start - leftExt > 0 and pos - leftExt > 0 and needle[start - leftExt - 1] == haystack[pos - leftExt - 1]:
                leftExt += 1
            rightExt = seedLen
            while start + rightExt < nLen and pos + rightExt < hLen and needle[start + rightExt] == haystack[pos + rightExt]:
                rightExt += 1
            span = leftExt + rightExt
            if span > best:
                best = span
            pos = haystack.find(seed, pos + 1)
    return best


def _screenCrossJunctionSpecificity(
    junctionMeta: list[dict[str, object]],
    cores: Sequence[_ResolvedCore],
    allWarnings: list[str],
    canceled: Callable[[], bool] = lambda: False,
) -> None:
    if len(junctionMeta) >= 2:
        for a in range(len(junctionMeta)):
            if canceled():
                return
            winA = str(junctionMeta[a]["exposedWindow"])
            botA = str(junctionMeta[a].get("exposedBottomWindow") or "")
            for b in range(a + 1, len(junctionMeta)):
                if canceled():
                    return
                winB = str(junctionMeta[b]["exposedWindow"])
                botB = str(junctionMeta[b].get("exposedBottomWindow") or "")
                pairs: list[tuple[str, str, str]] = []
                if botB:
                    pairs.append((winA, botB, "internal part could be skipped"))
                if botA:
                    pairs.append((botA, winB, "reverse-order part skipping"))
                pairs.append((winA, winB, "inverted repeat could cause head-to-head recombination"))
                if botA and botB:
                    pairs.append((botA, botB, "bottom-strand inverted crosstalk"))
                for qLeft, qRight, detail in pairs:
                    cross = assessIsothermalCrossHybridization(qLeft, qRight, temperatureC=50.0)
                    if (
                        cross.predicted
                        and cross.tmC is not None
                        and cross.dg37 is not None
                        and cross.tmC >= 45.0
                        and cross.dg37 <= -6.0
                    ):
                        msg = (
                            f"Cross-junction mis-annealing risk between J{a + 1} and J{b + 1} "
                            f"(Tm {cross.tmC:.1f} °C, ΔG°50 {cross.dg37:.1f} kcal/mol) — {detail}."
                        )
                        allWarnings.append(msg)
                        junctionMeta[a]["warnings"].append(msg)
                        junctionMeta[b]["warnings"].append(msg)
                        break

    for j, meta in enumerate(junctionMeta):
        if canceled():
            return
        ov = str(meta["overlapSequence"]).upper()
        ovLen = len(ov)
        if ovLen < MIN_EXISTING_OVERLAP_BP or set(ov) - DEFINITE_DNA_BASES:
            continue
        rcOv = reverseComplementBases(ov, "DNA")
        leftIdx = int(meta["leftIdx"])
        rightIdx = int(meta["rightIdx"])
        nativeLeftBp = max(0, ovLen - int(meta["leftTailLengthBp"]))
        nativeRightBp = max(0, ovLen - int(meta["rightTailLengthBp"]))
        targets: tuple[tuple[str, str], ...] = (
            (("sense", ov),) if rcOv == ov else (("sense", ov), ("antisense (inverted)", rcOv))
        )
        jWarnings = meta["warnings"]
        for pIdx, core in enumerate(cores):
            if canceled():
                return
            seq = core.coreSequence.upper()
            scanStart = nativeRightBp if pIdx == rightIdx else 0
            scanEnd = len(seq) - nativeLeftBp if pIdx == leftIdx else len(seq)
            if scanEnd - scanStart < MIN_EXISTING_OVERLAP_BP:
                continue
            interior = seq[scanStart:scanEnd]
            for strandLabel, needle in targets:
                matchLen = _longestSeedMatchBp(needle, interior, MIN_EXISTING_OVERLAP_BP)
                if matchLen >= MIN_EXISTING_OVERLAP_BP:
                    msg = (
                        f"J{j + 1} overlap ({ovLen} bp) matches an internal {matchLen}-bp {strandLabel} repeat in "
                        f"{core.spec.label} — risk of off-target mis-priming or recombination."
                    )
                    allWarnings.append(msg)
                    jWarnings.append(msg)


def _assembleGibsonProduct(
    cores: Sequence[_ResolvedCore],
    existingTrim: Sequence[int],
    spacerMap: dict[int, str],
    junctionMeta: list[dict[str, object]],
    opts: GibsonDesignSettings,
    constructName: str,
    operationId: str,
    allWarnings: list[str],
) -> tuple[SequenceRevision | None, list[tuple[str, int, int]], list[tuple[int, int, int]], bool]:
    partCount = len(cores)
    junctionCount = len(existingTrim)
    seqChunks: list[str] = []
    placements: list[AssemblyOccurrencePlacement] = []
    partSpans: list[tuple[str, int, int]] = []
    junctionBounds: list[tuple[int, int, int]] = []
    cursor = 0

    for idx, core in enumerate(cores):
        trimPrefix = existingTrim[idx - 1] if idx > 0 else 0
        trimSuffix = (
            existingTrim[junctionCount - 1]
            if (opts.targetTopology == "circular" and idx == partCount - 1 and junctionCount == partCount)
            else 0
        )
        if partCount == 1 and opts.targetTopology == "circular":
            trimPrefix = 0
            trimSuffix = existingTrim[0]
        if (
            (len(core.coreSequence) == 0 and core.spec.mode != "ssdna_bridge")
            or (len(core.coreSequence) > 0 and trimPrefix + trimSuffix >= len(core.coreSequence))
        ):
            allWarnings.append(
                f"{core.spec.label}: combined terminal overlap trim ({trimPrefix + trimSuffix} bp) "
                f"exceeds fragment length ({len(core.coreSequence)} bp)."
            )
            return None, [], [], True
        contrib = core.coreSequence[trimPrefix : len(core.coreSequence) - trimSuffix if trimSuffix else None]
        partStart = cursor
        seqChunks.append(contrib)
        cursor += len(contrib)
        partSpans.append((core.spec.partId, partStart, cursor))

        if core.sourceSnapshot is not None and len(contrib) > 0:
            if trimPrefix or trimSuffix:
                if core.spec.orientation == "reverse":
                    snapStart = trimSuffix
                    snapEnd = len(core.sourceSnapshot) - trimPrefix
                else:
                    snapStart = trimPrefix
                    snapEnd = len(core.sourceSnapshot) - trimSuffix
                sub = _sliceRevisionWithFeatures(
                    core.sourceSnapshot,
                    snapStart,
                    snapEnd,
                    circular=False,
                    label=core.spec.label,
                )
            else:
                sub = core.sourceSnapshot
            placements.append(AssemblyOccurrencePlacement(
                occurrenceId=core.spec.partId,
                inputRevision=sub,
                orientation=1 if core.spec.orientation == "forward" else -1,
                unrotatedOffset=partStart,
            ))

        if idx < junctionCount:
            spacer = spacerMap.get(idx + 1, "")
            if spacer:
                seqChunks.append(spacer)
                cursor += len(spacer)

    productSeq = "".join(seqChunks)
    if not productSeq:
        allWarnings.append("Assembled sequence would be empty.")
        return None, partSpans, junctionBounds, True

    cleanConstructName = sanitizeGibsonDisplayName(constructName, "Gibson construct")
    constructId = sanitizeGibsonIdentifier(cleanConstructName, "Gibson_construct")
    record = SeqRecord(
        Seq(productSeq),
        id=constructId,
        name=cleanConstructName,
        description=f"Assembled via {'HiFi 2X' if opts.kit == 'nebuilder_hifi' else 'Gibson Assembly'} ({partCount} parts)",
        annotations={"molecule_type": "DNA", "topology": opts.targetTopology},
    )
    if placements:
        _, mapWarnings = mapAssemblyAnnotations(
            tuple(placements),
            record,
            productLength=len(productSeq),
            originOffset=0,
            makeFeatureId=lambda occId, featId, ordinal: _derivedId(operationId, occId, featId, str(ordinal)),
            circular=opts.targetTopology == "circular",
        )
        allWarnings.extend(mapWarnings)

    for core, (_, pStart, pEnd) in zip(cores, partSpans, strict=True):
        if core.spec.mode == "ssdna_bridge" and pEnd > pStart:
            record.features.append(SeqFeature(
                location=SimpleLocation(pStart, pEnd, strand=1),
                type="misc_feature",
                qualifiers={
                    "label": [core.spec.label],
                    "note": [f"Inserted via ssDNA bridging oligo ({pEnd - pStart} bp)"],
                },
            ))

    prodLen = len(productSeq)
    for j, meta in enumerate(junctionMeta):
        leftIdx = int(meta["leftIdx"])
        _, _, boundaryPos = partSpans[leftIdx]
        overlapSeq = str(meta["overlapSequence"])
        ovLen = len(overlapSeq)
        jStart = boundaryPos % prodLen if opts.targetTopology == "circular" else boundaryPos
        if ovLen > 0:
            spacerStr = str(meta["spacerBases"])
            leftTailLen = int(meta["leftTailLengthBp"])
            if cores[leftIdx].spec.mode == "ssdna_bridge" or leftTailLen == ovLen + len(spacerStr):
                candStartRaw = boundaryPos + len(spacerStr)
            else:
                leftArmGuess = max(0, ovLen - leftTailLen)
                candStartRaw = boundaryPos - leftArmGuess
            candStart = candStartRaw % prodLen if opts.targetTopology == "circular" else max(0, candStartRaw)
            if _extractCircularSlice(productSeq, candStart, ovLen) != overlapSeq:
                windowStart = (boundaryPos - ovLen - 20) % prodLen if opts.targetTopology == "circular" else max(0, boundaryPos - ovLen - 20)
                window = _extractCircularSlice(productSeq, windowStart, min(prodLen, ovLen * 2 + 40))
                rel = window.find(overlapSeq)
                if rel >= 0:
                    candStart = (windowStart + rel) % prodLen if opts.targetTopology == "circular" else (windowStart + rel)
            jStart = candStart
            rawEnd = jStart + ovLen
            jEnd = (rawEnd % prodLen) if opts.targetTopology == "circular" else min(prodLen, rawEnd)
        else:
            rawEnd = jStart
            jEnd = jStart
        meta["productStart"] = jStart
        meta["productEnd"] = jEnd
        junctionBounds.append((j + 1, jStart, jEnd))

        if opts.annotateJunctions and ovLen > 0:
            if opts.targetTopology == "circular" and rawEnd > prodLen:
                loc = CompoundLocation([
                    SimpleLocation(jStart, prodLen, strand=1),
                    SimpleLocation(0, jEnd, strand=1),
                ])
            elif opts.targetTopology == "circular" and rawEnd == prodLen:
                loc = SimpleLocation(jStart, prodLen, strand=1)
            else:
                loc = SimpleLocation(jStart, max(jStart + 1, jEnd), strand=1)
            tmStr = f"{meta['metrics'].standardTmC:.1f} °C" if meta["metrics"].standardTmC is not None else "n/a"
            dgStr = f"{meta['metrics'].dgAtTempKcal:.1f} kcal/mol" if meta["metrics"].dgAtTempKcal is not None else "n/a"
            record.features.append(SeqFeature(
                location=loc,
                type="misc_recomb",
                qualifiers={
                    "label": [f"J{j + 1}"],
                    "note": [
                        f"Gibson / HiFi junction J{j + 1} ({ovLen} bp, Tm {tmStr}, ΔG°50 {dgStr})"
                    ],
                },
            ))

    return SequenceRevision.fromSeqRecord(record, moleculeType="DNA"), partSpans, junctionBounds, False


def _finalizeGibsonJunctions(
    cores: Sequence[_ResolvedCore],
    junctionMeta: list[dict[str, object]],
    productRevision: SequenceRevision | None,
    allWarnings: list[str],
) -> tuple[GibsonJunctionResult, ...]:
    junctionResults: list[GibsonJunctionResult] = []
    for meta in junctionMeta:
        leftIdx = int(meta["leftIdx"])
        rightIdx = int(meta["rightIdx"])
        metrics = meta["metrics"]
        hpCheck = meta["hpCheck"]
        jStart = meta.get("productStart")
        jEnd = meta.get("productEnd")
        frameStatus: GibsonFrameStatus = "none"
        frameTranslation = ""
        jWarnings = list(meta["warnings"])
        if productRevision is not None and jStart is not None and jEnd is not None:
            frameStatus, frameTranslation, frameWarns = _checkJunctionReadingFrame(
                productRevision, int(jStart), int(jEnd),
            )
            jWarnings.extend(frameWarns)
            allWarnings.extend(frameWarns)
        junctionResults.append(GibsonJunctionResult(
            index=int(meta["index"]),
            leftPartId=cores[leftIdx].spec.partId,
            rightPartId=cores[rightIdx].spec.partId,
            leftPartLabel=cores[leftIdx].spec.label,
            rightPartLabel=cores[rightIdx].spec.label,
            closesCircle=bool(meta["closesCircle"]),
            status=meta["status"],
            overlapSequence=str(meta["overlapSequence"]),
            spacerBases=str(meta["spacerBases"]),
            overlapLengthBp=len(str(meta["overlapSequence"])),
            leftTailLengthBp=int(meta["leftTailLengthBp"]),
            rightTailLengthBp=int(meta["rightTailLengthBp"]),
            standardTmC=metrics.standardTmC,
            tubeTmC=metrics.tubeTmC,
            dg50Kcal=metrics.dgAtTempKcal,
            hairpinPredicted=bool(hpCheck.predicted),
            hairpinTmC=hpCheck.tmC,
            hairpinDg50=hpCheck.dg37,
            productStart=int(jStart) if jStart is not None else None,
            productEnd=int(jEnd) if jEnd is not None else None,
            frameStatus=frameStatus,
            frameTranslation=frameTranslation,
            reason=str(meta["reason"]),
            warnings=tuple(dict.fromkeys(jWarnings)),
        ))
    return tuple(junctionResults)


def designGibsonAssembly(
    parts: Sequence[GibsonPartSpec],
    *,
    junctionSpecs: Sequence[GibsonJunctionSpec] = (),
    settings: GibsonDesignSettings | None = None,
    catalogue: RestrictionCatalogueReader | None = None,
    constructName: str = "Gibson construct",
    isCanceled: Callable[[], bool] | None = None,
    operationId: str | None = None,
    createdAt: str | None = None,
) -> GibsonDesignResult:
    """Design a complete multi-mode Gibson / HiFi assembly, primers, and verified construct."""
    opts = settings if settings is not None else GibsonDesignSettings()
    resolvedOperationId = operationId if operationId is not None else str(uuid4())
    resolvedCreatedAt = createdAt if createdAt is not None else datetime.now(timezone.utc).isoformat()
    partTuple = tuple(parts)
    canceled = isCanceled if isCanceled is not None else (lambda: False)

    def _emptyResult(status: GibsonAssemblyStatus, warnings: tuple[str, ...]) -> GibsonDesignResult:
        return GibsonDesignResult(
            operationId=resolvedOperationId,
            status=status,
            settings=opts,
            parts=partTuple,
            preparedParts=(),
            junctions=(),
            oligos=(),
            sangerPrimers=(),
            product=None,
            productPartSpans=(),
            warnings=warnings,
            createdAt=resolvedCreatedAt,
        )

    validationError = _validateGibsonParts(partTuple, opts)
    if validationError is not None:
        return _emptyResult(validationError[0], (validationError[1],))

    spacerMap = {spec.junctionIndex: spec.spacerBases for spec in junctionSpecs}
    allWarnings: list[str] = []
    if opts.kit == "classic_gibson" and any(part.mode == "ssdna_bridge" for part in partTuple):
        allWarnings.append(
            "Single-stranded DNA (ssDNA) bridging oligos require HiFi 2X DNA Assembly Master Mix "
            "(with 3′ proofreading); Classic Gibson Master Mix is unsupported for ssDNA bridging."
        )

    cores: list[_ResolvedCore] = []
    for spec in partTuple:
        if canceled():
            return _emptyResult("incomplete", ("Gibson design canceled.",))
        try:
            resolved = _resolvePartCore(spec, catalogue, opts.kit)
        except ValueError as error:
            return _emptyResult("incompatible", (str(error),))
        cores.append(resolved)
        if resolved.warnings:
            allWarnings.extend(resolved.warnings)

    planned = _planGibsonJunctions(cores, spacerMap, opts, canceled, allWarnings)
    if planned is None:
        return _emptyResult("incomplete", ("Gibson design canceled.",))
    leftExt, rightExt, existingTrim, junctionMeta, anyIncompatible = planned

    designed = _designPartOligos(cores, leftExt, rightExt, opts, canceled, allWarnings)
    if designed is None:
        return _emptyResult("incomplete", ("Gibson design canceled.",))
    preparedParts, oligos = designed

    _screenCrossJunctionSpecificity(junctionMeta, cores, allWarnings, canceled)

    productRevision: SequenceRevision | None = None
    partSpans: list[tuple[str, int, int]] = []
    junctionBounds: list[tuple[int, int, int]] = []
    if not anyIncompatible:
        productRevision, partSpans, junctionBounds, overTrimmed = _assembleGibsonProduct(
            cores, existingTrim, spacerMap, junctionMeta, opts, constructName, resolvedOperationId, allWarnings,
        )
        if overTrimmed:
            anyIncompatible = True

    junctionResults = _finalizeGibsonJunctions(cores, junctionMeta, productRevision, allWarnings)
    sangerPrimers: tuple[GibsonOligoOrderItem, ...] = ()
    if productRevision is not None and opts.designSangerPrimers and not canceled():
        sangerPrimers = _designSangerVerificationPrimers(
            productRevision, junctionBounds, opts.chemistry, isCanceled=canceled,
        )

    finalStatus: GibsonAssemblyStatus = "completed" if productRevision is not None and not anyIncompatible else "incompatible"
    return GibsonDesignResult(
        operationId=resolvedOperationId,
        status=finalStatus,
        settings=opts,
        parts=partTuple,
        preparedParts=tuple(preparedParts),
        junctions=junctionResults,
        oligos=tuple(oligos),
        sangerPrimers=sangerPrimers,
        product=productRevision,
        productPartSpans=tuple(partSpans),
        warnings=tuple(dict.fromkeys(allWarnings)),
        createdAt=resolvedCreatedAt,
    )
