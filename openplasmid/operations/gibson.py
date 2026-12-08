"""Offline multi-mode Gibson / NEBuilder HiFi assembly, primer design, and verification engine."""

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
from openplasmid.domain.validation import DEFINITE_DNA_BASES, isValidIdentity
from openplasmid.operations.conversion import reverseComplementBases
from openplasmid.operations.gibson_stoichiometry import (
    GibsonKit,
    GibsonPartMode,
    GibsonPartRole,
)
from openplasmid.operations.pcr import PcrSettings, previewPrimerBindings
from openplasmid.operations.primer_structures import (
    ISOTHERMAL_GIBSON_CHEMISTRY,
    NEB_OVERLAP_REFERENCE_CHEMISTRY,
    assessIsothermalCrossHybridization,
    assessIsothermalHairpin,
    assessIsothermalOverlap,
    assessPrimerStructures,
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
GibsonOligoRole = Literal[
    "forward_primer",
    "reverse_primer",
    "ssdna_bridge",
    "dsdna_synthesis",
    "sanger_verification",
]
GibsonFrameStatus = Literal["none", "in_frame", "frameshift", "internal_stop"]

GIBSON_ENGINE_VERSION = 1
MIN_EXISTING_OVERLAP_BP = 15
MAX_EXISTING_OVERLAP_BP = 80
SHORT_DSDNA_CHEWBACK_BP = 150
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


def _extractCircularSlice(sequence: str, start: int, length: int) -> str:
    total = len(sequence)
    if total == 0 or length <= 0:
        return ""
    start %= total
    if start + length <= total:
        return sequence[start : start + length]
    first = sequence[start:]
    return first + sequence[: length - len(first)]


def _purificationTier(lengthNt: int, *, isDsDna: bool = False) -> str:
    if isDsDna:
        return "dsDNA Gene Fragment"
    if lengthNt <= 60:
        return "Standard Desalt"
    if lengthNt <= 100:
        return "PAGE"
    return "Ultramer / PAGE"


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
        if not isValidIdentity(self.partId) or not isValidIdentity(self.label):
            raise ValueError("A Gibson part requires nonblank partId and label.")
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
        return PrimerRevision(
            name=self.name,
            sequence=self.sequence,
            tailLength=len(self.tailSequence),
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
    """Complete immutable output of a multi-mode Gibson / NEBuilder HiFi design run."""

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
) -> str:
    """Grow a homology arm from the junction boundary until length and overlap Tm targets are met."""
    if not bases5to3:
        return ""
    limit = min(maxOverlap, len(bases5to3))
    startLen = min(minOverlap, limit)
    chosen = bases5to3[-startLen:] if fromEnd else bases5to3[:startLen]
    for size in range(startLen, limit + 1):
        cand = bases5to3[-size:] if fromEnd else bases5to3[:size]
        metrics = assessIsothermalOverlap(cand)
        chosen = cand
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


def _findExistingTerminalOverlap(leftSeq: str, rightSeq: str) -> str:
    """Return the longest exact terminal overlap (15–80 bp) where leftSeq suffix matches rightSeq prefix."""
    maxLen = min(MAX_EXISTING_OVERLAP_BP, len(leftSeq), len(rightSeq))
    for size in range(maxLen, MIN_EXISTING_OVERLAP_BP - 1, -1):
        if leftSeq[-size:] == rightSeq[:size]:
            return leftSeq[-size:]
    return ""


def _pickBindingCore(
    coreRegion: str,
    *,
    isReverse: bool,
    tail5to3: str,
    chemistry: PrimerChemistry,
    template: SequenceRevision | None,
    minLen: int = 18,
    maxLen: int = 30,
) -> tuple[str, float, float | None, tuple[str, ...]]:
    """Select an optimal 3′ annealing core (18–30 nt) while screening full tailed primer structures."""
    targetTm = 63.0 if chemistry.polymerasePreset == "neb_q5" else 60.0
    maxAllowed = min(maxLen, len(coreRegion))
    minAllowed = min(minLen, maxAllowed)
    best: tuple[float, str, float, float | None, tuple[str, ...]] | None = None

    for length in range(minAllowed, maxAllowed + 1):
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

        # Screen full tailed primer (5′ overlap + 3′ core) for hairpins & 3′ extendable self-dimers.
        dummy = PrimerEntry("Forward" if isReverse else "Reverse", "ACGTACGTACGTACGTAC", "")
        checks = assessPrimerStructures(
            dummy if isReverse else entry,
            entry if isReverse else dummy,
            chemistry,
        )
        hp, sd = (checks[2], checks[3]) if isReverse else (checks[0], checks[1])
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
            preview = previewPrimerBindings(template, rev, PcrSettings(chemistry=chemistry))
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
    return core, tmC, fullTmC, warnings


def _sliceRevisionWithFeatures(
    source: SequenceRevision,
    start: int,
    end: int,
    *,
    circular: bool,
    orientation: GibsonOrientation,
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

    projectedFeatures: list[SeqFeature] = []
    for feat in source.features:
        if not feat.parts:
            continue
        mappedParts: list[SimpleLocation] = []
        for part in feat.parts:
            if not part.isSelectable or part.start is None or part.end is None:
                continue
            cursor = 0
            for segStart, segEnd in segments:
                ovStart = max(part.start, segStart)
                ovEnd = min(part.end, segEnd)
                if ovStart < ovEnd:
                    mappedParts.append(
                        SimpleLocation(cursor + (ovStart - segStart), cursor + (ovEnd - segStart), strand=part.strand)
                    )
                cursor += segEnd - segStart
        if not mappedParts:
            continue
        location = mappedParts[0] if len(mappedParts) == 1 else CompoundLocation(mappedParts)
        qualifiers = {key: list(values) for key, values in feat.qualifiers}
        projectedFeatures.append(SeqFeature(location=location, type=feat.type, qualifiers=qualifiers))

    record = SeqRecord(
        Seq(subSeq),
        id=label[:24] or "part",
        name=label[:24] or "part",
        description=source.description,
        annotations={"molecule_type": "DNA", "topology": "linear"},
        features=projectedFeatures,
    )
    span = FragmentSpan(0, subLen)
    bluntEnd = FragmentEnd("blunt", "", None, "unknown", "unknown")
    geometry = DuplexGeometry(span, span, bluntEnd, bluntEnd)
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
    if digest.status != "completed" or not digest.fragments:
        raise ValueError(
            f"{spec.label}: {', '.join(spec.enzymeNames)} did not produce a valid linear digest "
            f"({digest.warnings[0] if digest.warnings else 'no cut sites found'})."
        )
    idx = min(spec.digestFragmentIndex, len(digest.fragments) - 1)
    fragment: DNAFragment = digest.fragments[idx]
    geom = fragment.geometry
    leftEnd = geom.leftEnd
    rightEnd = geom.rightEnd
    leftKind = leftEnd.kind if leftEnd else "blunt"
    rightKind = rightEnd.kind if rightEnd else "blunt"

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
                        "NEBuilder HiFi or set site policy to Regenerate."
                    )
                elif ovLen > 6:
                    warnings.append(
                        f"{spec.label} ({sideLabel} {ovLen}-nt 3′ overhang): long 3′ flaps (>6 nt) may reduce "
                        "NEBuilder HiFi efficiency when removing the restriction site."
                    )
                else:
                    warnings.append(
                        f"{spec.label} ({sideLabel} {ovLen}-nt 3′ overhang): NEBuilder HiFi 3′→5′ proofreading "
                        "will clip the short unmatched 3′ restriction overhang."
                    )
    else:
        coreStart, coreEnd = 0, len(fragment.referenceSequence)
        coreSeq = fragment.referenceSequence.upper()

    if spec.orientation == "reverse":
        coreSeq = reverseComplementBases(coreSeq, "DNA")
        leftKind, rightKind = rightKind, leftKind

    # Build sub-snapshot for accurate annotation remapping.
    subSnapshot = _sliceRevisionWithFeatures(
        fragment.revision, coreStart, coreEnd, circular=False, orientation="forward", label=spec.label,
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
        return _ResolvedCore(
            spec=spec,
            coreSequence=spec.bridgePayload,
            sourceSnapshot=None,
            leftEndKind="ssDNA",
            rightEndKind="ssDNA",
            sourceSpanSummary=f"ssDNA bridge payload ({len(spec.bridgePayload)} nt)",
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
            source, start, end, circular=circular, orientation="forward", label=spec.label,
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

    # mode == "dsdna_fragment" (pre-made linear dsDNA / synthetic gBlock)
    coreSeq = reverseComplementBases(seq, "DNA") if spec.orientation == "reverse" else seq
    if len(coreSeq) < SHORT_DSDNA_CHEWBACK_BP:
        warnings.append(
            f"{spec.label} ({len(coreSeq)} bp) is shorter than {SHORT_DSDNA_CHEWBACK_BP} bp and risks "
            "complete 5′→3′ T5 exonuclease chew-back at 50 °C; consider an ssDNA bridging oligo."
        )
    if spec.homologyMode == "append_for_synthesis" and len(coreSeq) > 3000:
        warnings.append(
            f"{spec.label} ({len(coreSeq):,} bp) exceeds typical 3 kb single-piece gBlock synthesis limits."
        )
    subSnapshot = _sliceRevisionWithFeatures(
        source, 0, len(seq), circular=False, orientation="forward", label=spec.label,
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


def _checkJunctionReadingFrame(
    product: SequenceRevision,
    junctionStart: int,
    junctionEnd: int,
) -> tuple[GibsonFrameStatus, str, tuple[str, ...]]:
    """Inspect whether two CDS annotations fuse across a junction in-frame or with a frameshift/stop."""
    cdsList = [
        feat for feat in product.features
        if feat.type == "CDS" and feat.parts and all(part.isSelectable for part in feat.parts)
    ]
    if len(cdsList) < 2:
        return "none", "", ()
    seqLen = len(product)
    # Find a CDS ending near junctionStart..junctionEnd and a same-strand CDS starting nearby.
    for left in cdsList:
        lStart, lEnd, lStrand = left.parts[0].start, left.parts[-1].end, left.parts[0].strand
        if lStart is None or lEnd is None or lStrand not in (1, -1):
            continue
        for right in cdsList:
            if right.featureId == left.featureId:
                continue
            rStart, rEnd, rStrand = right.parts[0].start, right.parts[-1].end, right.parts[0].strand
            if rStart is None or rEnd is None or rStrand != lStrand:
                continue
            gap = (rStart - lEnd) if lEnd <= rStart else (rStart + seqLen - lEnd if product.topology == "circular" else -1)
            nearJunction = (
                abs(lEnd - junctionStart) <= 45
                or abs(lEnd - junctionEnd) <= 45
                or abs(rStart - junctionStart) <= 45
                or abs(rStart - junctionEnd) <= 45
            )
            if not (nearJunction and 0 <= gap <= 60):
                continue
            # Check phase from left CDS start to right CDS start.
            leftLen = (lEnd - lStart) if lStart < lEnd else (seqLen - lStart + lEnd)
            totalOffset = leftLen + gap
            codonWindowStart = max(0, lEnd - 12)
            windowLen = min(24 + gap, seqLen)
            dnaWindow = _extractCircularSlice(product.sequence.upper(), codonWindowStart, windowLen)
            if lStrand == -1:
                dnaWindow = reverseComplementBases(dnaWindow, "DNA")
            # Align translation start to left CDS reading frame.
            frameTrim = (3 - ((codonWindowStart - lStart) % 3)) % 3
            aligned = dnaWindow[frameTrim:]
            aligned = aligned[: (len(aligned) // 3) * 3]
            aa = str(Seq(aligned).translate()) if len(aligned) >= 3 else ""
            if totalOffset % 3 != 0:
                return (
                    "frameshift",
                    f"{left.displayLabel} → {right.displayLabel}: {aa} (offset +{totalOffset % 3} nt)",
                    (
                        f"CDS fusion frameshift between {left.displayLabel} and {right.displayLabel} "
                        f"({gap} bp between annotations; net offset {totalOffset % 3} nt mod 3).",
                    ),
                )
            if "*" in aa[:-1]:
                return (
                    "internal_stop",
                    f"{left.displayLabel} → {right.displayLabel}: {aa}",
                    (
                        f"Premature stop codon (*) across fusion seam between {left.displayLabel} "
                        f"and {right.displayLabel}.",
                    ),
                )
            return "in_frame", f"{left.displayLabel} → {right.displayLabel}: {aa}", ()
    return "none", "", ()


def _designSangerVerificationPrimers(
    product: SequenceRevision,
    junctionBounds: Sequence[tuple[int, int, int]],
    chemistry: PrimerChemistry,
) -> tuple[GibsonOligoOrderItem, ...]:
    """Design unique Sanger verification primers positioned 80–150 bp upstream of each Gibson seam."""
    seq = product.sequence.upper()
    totalLen = len(seq)
    if totalLen < 160 or not junctionBounds:
        return ()
    circular = product.topology == "circular"
    primers: list[GibsonOligoOrderItem] = []
    covered: set[int] = set()

    for jIdx, jStart, jEnd in junctionBounds:
        if jIdx in covered:
            continue
        best: tuple[float, str, float, int, str] | None = None
        # Prefer forward primer 80–150 bp upstream of jStart so clean Sanger trace (70..650 bp) spans junction.
        for offset in range(95, 155, 5):
            if not circular and jStart - offset < 0:
                continue
            startPos = (jStart - offset) % totalLen if circular else (jStart - offset)
            for length in (20, 21, 19, 22, 18, 23, 24):
                cand = _extractCircularSlice(seq, startPos, length)
                if len(cand) != length or set(cand) - DEFINITE_DNA_BASES:
                    continue
                est = estimatePrimerMelting(PrimerEntry("Forward", cand, ""), chemistry)
                if est.tmC is None or not 54.0 <= est.tmC <= 64.0:
                    continue
                rev = PrimerRevision(f"Seq_J{jIdx}", cand)
                preview = previewPrimerBindings(product, rev, PcrSettings(chemistry=chemistry))
                if len(preview.sites) != 1:
                    continue
                score = abs(est.tmC - 58.0) + abs(offset - 115) * 0.05
                if cand[-1] in ("G", "C"):
                    score -= 0.5
                if best is None or score < best[0]:
                    best = (score, cand, est.tmC, startPos, "fwd")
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
                    est = estimatePrimerMelting(PrimerEntry("Reverse", cand, ""), chemistry)
                    if est.tmC is None or not 54.0 <= est.tmC <= 64.0:
                        continue
                    rev = PrimerRevision(f"Seq_J{jIdx}_R", cand)
                    preview = previewPrimerBindings(product, rev, PcrSettings(chemistry=chemistry))
                    if len(preview.sites) != 1:
                        continue
                    score = abs(est.tmC - 58.0) + abs(offset - 115) * 0.05
                    if best is None or score < best[0]:
                        best = (score, cand, est.tmC, endPos, "rev")
                if best is not None and best[0] < 2.0:
                    break

        if best is None:
            continue
        _, oligoSeq, tmC, anchorPos, direction = best
        # Track additional nearby junctions also covered within a 550 bp clean Sanger read window.
        coveredHere = [jIdx]
        if direction == "fwd":
            for otherIdx, oStart, _ in junctionBounds:
                if otherIdx == jIdx:
                    continue
                dist = (oStart - anchorPos) % totalLen if circular else (oStart - anchorPos)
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
        ))
    return tuple(primers)


def designGibsonAssembly(
    parts: Sequence[GibsonPartSpec],
    *,
    junctionSpecs: Sequence[GibsonJunctionSpec] = (),
    settings: GibsonDesignSettings | None = None,
    catalogue: RestrictionCatalogueReader | None = None,
    constructName: str = "Gibson construct",
    isCanceled: Callable[[], bool] | None = None,
) -> GibsonDesignResult:
    """Design a complete multi-mode Gibson / NEBuilder HiFi assembly, primers, and verified construct."""
    opts = settings if settings is not None else GibsonDesignSettings()
    operationId = str(uuid4())
    createdAt = datetime.now(timezone.utc).isoformat()
    partTuple = tuple(parts)
    canceled = isCanceled if isCanceled is not None else (lambda: False)

    def _emptyResult(status: GibsonAssemblyStatus, warnings: tuple[str, ...]) -> GibsonDesignResult:
        return GibsonDesignResult(
            operationId=operationId,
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
            createdAt=createdAt,
        )

    minParts = 1 if opts.targetTopology == "circular" else 2
    if len(partTuple) < minParts:
        need = "at least 1 backbone sequence" if opts.targetTopology == "circular" else "at least 2 DNA fragments"
        return _emptyResult("incomplete", (f"Add {need} to design a {opts.targetTopology} Gibson assembly.",))

    if partTuple[0].mode == "ssdna_bridge":
        return _emptyResult(
            "incompatible",
            ("The first part (backbone) must be double-stranded DNA (digest, PCR, or linear dsDNA fragment).",),
        )

    partCount = len(partTuple)
    for idx, spec in enumerate(partTuple):
        if spec.mode == "ssdna_bridge":
            prevSpec = partTuple[(idx - 1) % partCount]
            nextSpec = partTuple[(idx + 1) % partCount]
            if prevSpec.mode == "ssdna_bridge" or nextSpec.mode == "ssdna_bridge":
                return _emptyResult(
                    "incompatible",
                    (f"{spec.label}: an ssDNA bridging oligo must sit between two double-stranded DNA parts.",),
                )
            if opts.targetTopology == "linear" and idx in (0, partCount - 1):
                return _emptyResult(
                    "incompatible",
                    (f"{spec.label}: in a linear assembly, an ssDNA bridge must sit between two internal dsDNA parts.",),
                )

    spacerMap = {spec.junctionIndex: spec.spacerBases for spec in junctionSpecs}
    allWarnings: list[str] = []

    # 1. Resolve physical core sequences for every part.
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

    # 2. Plan every junction's overlap & per-part 5'/3' homology extensions.
    junctionCount = partCount if opts.targetTopology == "circular" else (partCount - 1)
    # Extensions applied to each part: leftExt[i] prepended to 5' top strand; rightExt[i] appended to 3' top strand.
    leftExt: list[str] = ["" for _ in range(partCount)]
    rightExt: list[str] = ["" for _ in range(partCount)]
    # How many bases of the shared overlap are already duplicated between adjacent fixed cores (to trim on collapse).
    existingTrim: list[int] = [0 for _ in range(junctionCount)]
    junctionMeta: list[dict[str, object]] = []
    anyIncompatible = False

    def _isTailCapable(spec: GibsonPartSpec) -> bool:
        return spec.mode == "pcr" or (spec.mode == "dsdna_fragment" and spec.homologyMode == "append_for_synthesis")

    for j in range(junctionCount):
        if canceled():
            return _emptyResult("incomplete", ("Gibson design canceled.",))
        leftIdx = j
        rightIdx = (j + 1) % partCount
        leftCore = cores[leftIdx]
        rightCore = cores[rightIdx]
        spacer = spacerMap.get(j + 1, "")
        closesCircle = opts.targetTopology == "circular" and j == junctionCount - 1
        jWarnings: list[str] = []

        if leftCore.spec.mode == "ssdna_bridge":
            # Bridge oligo carries rightArm matching prefix of rightCore.
            arm = _growHomologyArm(
                rightCore.coreSequence,
                fromEnd=False,
                minOverlap=opts.minOverlapBp,
                maxOverlap=opts.maxOverlapBp,
                targetTmC=opts.targetOverlapTmC,
            )
            rightExt[leftIdx] = spacer + arm
            overlapSeq = arm
            leftTailLen, rightTailLen = len(spacer) + len(arm), 0
            status: GibsonJunctionStatus = "compatible" if len(arm) >= MIN_EXISTING_OVERLAP_BP else "incompatible"
            reason = f"ssDNA bridge 3′ arm ({len(arm)} bp homology to {rightCore.spec.label})"
        elif rightCore.spec.mode == "ssdna_bridge":
            # Bridge oligo carries leftArm matching suffix of leftCore.
            arm = _growHomologyArm(
                leftCore.coreSequence,
                fromEnd=True,
                minOverlap=opts.minOverlapBp,
                maxOverlap=opts.maxOverlapBp,
                targetTmC=opts.targetOverlapTmC,
            )
            leftExt[rightIdx] = arm + spacer
            overlapSeq = arm
            leftTailLen, rightTailLen = 0, len(arm) + len(spacer)
            status = "compatible" if len(arm) >= MIN_EXISTING_OVERLAP_BP else "incompatible"
            reason = f"ssDNA bridge 5′ arm ({len(arm)} bp homology to {leftCore.spec.label})"
        else:
            leftCanTail = _isTailCapable(leftCore.spec)
            rightCanTail = _isTailCapable(rightCore.spec)
            if leftCanTail and rightCanTail:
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
                arm = _growHomologyArm(
                    rightCore.coreSequence,
                    fromEnd=False,
                    minOverlap=opts.minOverlapBp,
                    maxOverlap=opts.maxOverlapBp,
                    targetTmC=opts.targetOverlapTmC,
                )
                rightExt[leftIdx] = spacer + arm
                overlapSeq = arm
                leftTailLen, rightTailLen = len(rightExt[leftIdx]), 0
                status = "compatible" if len(arm) >= MIN_EXISTING_OVERLAP_BP else "incompatible"
                reason = f"Unilateral overlap on {leftCore.spec.label} ({len(arm)} bp matching {rightCore.spec.label})"
            elif rightCanTail and not leftCanTail:
                arm = _growHomologyArm(
                    leftCore.coreSequence,
                    fromEnd=True,
                    minOverlap=opts.minOverlapBp,
                    maxOverlap=opts.maxOverlapBp,
                    targetTmC=opts.targetOverlapTmC,
                )
                leftExt[rightIdx] = arm + spacer
                overlapSeq = arm
                leftTailLen, rightTailLen = 0, len(leftExt[rightIdx])
                status = "compatible" if len(arm) >= MIN_EXISTING_OVERLAP_BP else "incompatible"
                reason = f"Unilateral overlap on {rightCore.spec.label} ({len(arm)} bp matching {leftCore.spec.label})"
            else:
                # Both sides are fixed dsDNA (digest or existing-homology gBlock): verify existing terminal homology.
                if spacer:
                    overlapSeq = ""
                    leftTailLen, rightTailLen = 0, 0
                    status = "incompatible"
                    reason = (
                        "Cannot insert custom spacer bases between two fixed dsDNA fragments without PCR, "
                        "synthesis homology arms, or an ssDNA bridge."
                    )
                else:
                    found = _findExistingTerminalOverlap(leftCore.coreSequence, rightCore.coreSequence)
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

        # Evaluate 50 °C overlap duplex thermodynamics & exposed 3′ overhang hairpins.
        metrics = assessIsothermalOverlap(
            overlapSeq,
            temperatureC=50.0,
            tubeChemistry=ISOTHERMAL_GIBSON_CHEMISTRY,
            referenceChemistry=NEB_OVERLAP_REFERENCE_CHEMISTRY,
        )
        if status == "compatible":
            if metrics.standardTmC is not None and metrics.standardTmC < 48.0:
                jWarnings.append(
                    f"J{j + 1}: overlap Tm ({metrics.standardTmC:.1f} °C) is below NEB's 48 °C minimum."
                )
            if metrics.dgAtTempKcal is not None and metrics.dgAtTempKcal > -8.0:
                jWarnings.append(
                    f"J{j + 1}: weak 50 °C overlap stability (ΔG°50 = {metrics.dgAtTempKcal:.1f} kcal/mol)."
                )

        # Exposed 3′ overhang window (~60 nt on right end of left fragment).
        exposedWindow = (leftCore.coreSequence[-40:] + rightExt[leftIdx])[-60:]
        hpCheck = assessIsothermalHairpin(exposedWindow, temperatureC=50.0, name=f"J{j + 1} 3′ overhang hairpin")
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
            "exposedWindow": exposedWindow,
        })

    # 3. Build prepared sequences, PCR primers, ssDNA bridge oligos, and gBlock synthesis items.
    preparedParts: list[GibsonPreparedPart] = []
    oligos: list[GibsonOligoOrderItem] = []

    for idx, core in enumerate(cores):
        if canceled():
            return _emptyResult("incomplete", ("Gibson design canceled.",))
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
            fwdCore, fwdTm, fwdFullTm, fwdWarn = _pickBindingCore(
                core.coreSequence,
                isReverse=False,
                tail5to3=lTail,
                chemistry=opts.chemistry,
                template=spec.sourceRevision,
            )
            revTail5to3 = reverseComplementBases(rTail, "DNA") if rTail else ""
            revCore, revTm, revFullTm, revWarn = _pickBindingCore(
                core.coreSequence,
                isReverse=True,
                tail5to3=revTail5to3,
                chemistry=opts.chemistry,
                template=spec.sourceRevision,
            )
            taC = recommendedAnnealingC(fwdTm, revTm, opts.chemistry)
            extSec = _extensionSecondsForLength(len(preparedSeq), opts.chemistry)

            # Pairwise heterodimer screening on complete tailed oligos.
            pairChecks = assessPrimerStructures(
                PrimerEntry("Forward", fwdCore, lTail),
                PrimerEntry("Reverse", revCore, revTail5to3),
                opts.chemistry,
            )
            het = pairChecks[-1]
            pairWarn: list[str] = []
            if het.predicted:
                pairWarn.append(
                    f"Primer pair {'3′ extendable ' if het.threePrimeExtendable else ''}heterodimer ({het.tmC:.1f} °C)."
                )
            if abs(fwdTm - revTm) > 5.0:
                pairWarn.append(f"3′ core ΔTm is {abs(fwdTm - revTm):.1f} °C (> 5 °C).")

            safePrefix = "".join(ch if ch.isalnum() or ch in ("_", "-") else "_" for ch in spec.label).strip("_")[:24] or f"Part{idx + 1}"
            fwdSeq = lTail + fwdCore
            revSeq = revTail5to3 + revCore
            fwdPur = _purificationTier(len(fwdSeq))
            revPur = _purificationTier(len(revSeq))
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
                purification=fwdPur,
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
                purification=revPur,
                notes=f"5′ tail {len(revTail5to3)} nt + 3′ core {len(revCore)} nt · Ta {taC:.1f} °C",
                warnings=tuple(dict.fromkeys((*revWarn, *pairWarn))),
            )
            oligos.extend((fwdItem, revItem))
            pWarnings.extend(pairWarn)
            if len(fwdSeq) > 60 or len(revSeq) > 60:
                pWarnings.append(f"{spec.label}: primer exceeds 60 nt; PAGE or Ultramer purification recommended.")
        elif spec.mode == "ssdna_bridge":
            safePrefix = "".join(ch if ch.isalnum() or ch in ("_", "-") else "_" for ch in spec.label).strip("_")[:24] or f"Bridge{idx + 1}"
            if len(preparedSeq) > MAX_SSDNA_BRIDGE_NT:
                pWarnings.append(
                    f"{spec.label}: ssDNA bridge oligo ({len(preparedSeq)} nt) exceeds {MAX_SSDNA_BRIDGE_NT} nt; "
                    "consider switching to a dsDNA gBlock."
                )
            elif len(preparedSeq) > 120:
                pWarnings.append(
                    f"{spec.label}: ssDNA bridge oligo ({len(preparedSeq)} nt) exceeds 120 nt; order as Ultramer."
                )
            bridgeHp = assessIsothermalHairpin(preparedSeq, temperatureC=50.0, name=f"{spec.label} 50 °C fold")
            if bridgeHp.predicted and bridgeHp.dg37 is not None and bridgeHp.dg37 <= -3.0:
                pWarnings.append(
                    f"{spec.label}: ssDNA bridge forms a 50 °C hairpin (Tm {bridgeHp.tmC:.1f} °C, ΔG°50 {bridgeHp.dg37:.1f} kcal/mol)."
                )
            bridgeItem = GibsonOligoOrderItem(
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
            )
            oligos.append(bridgeItem)
        elif spec.mode == "dsdna_fragment" and spec.homologyMode == "append_for_synthesis":
            safePrefix = "".join(ch if ch.isalnum() or ch in ("_", "-") else "_" for ch in spec.label).strip("_")[:24] or f"gBlock{idx + 1}"
            oligos.append(GibsonOligoOrderItem(
                name=f"{safePrefix}_gBlock",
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

    # 4. Cross-junction 50 °C mis-annealing specificity matrix (non-cognate exposed 3′ tails).
    if len(junctionMeta) >= 2:
        for a in range(len(junctionMeta)):
            for b in range(a + 1, len(junctionMeta)):
                winA = str(junctionMeta[a]["exposedWindow"])
                winB = str(junctionMeta[b]["exposedWindow"])
                # Compare right 3′ tail of junction A against complementary left 3′ tail of junction B.
                compB = reverseComplementBases(winB, "DNA")
                cross = assessIsothermalCrossHybridization(winA, compB, temperatureC=50.0)
                if (
                    cross.predicted
                    and cross.tmC is not None
                    and cross.dg37 is not None
                    and cross.tmC >= 45.0
                    and cross.dg37 <= -6.0
                ):
                    msg = (
                        f"Cross-junction mis-annealing risk between J{a + 1} and J{b + 1} "
                        f"(Tm {cross.tmC:.1f} °C, ΔG°50 {cross.dg37:.1f} kcal/mol) — internal part could be skipped."
                    )
                    allWarnings.append(msg)
                    junctionMeta[a]["warnings"].append(msg)
                    junctionMeta[b]["warnings"].append(msg)

    # 5. Assemble single-copy collapsed final construct & remap GenBank annotations.
    productRevision: SequenceRevision | None = None
    partSpans: list[tuple[str, int, int]] = []
    junctionBounds: list[tuple[int, int, int]] = []

    if not anyIncompatible:
        seqChunks: list[str] = []
        placements: list[AssemblyOccurrencePlacement] = []
        cursor = 0
        for idx, core in enumerate(cores):
            trimPrefix = existingTrim[idx - 1] if idx > 0 else 0
            trimSuffix = existingTrim[junctionCount - 1] if (opts.targetTopology == "circular" and idx == partCount - 1 and junctionCount == partCount) else 0
            # For circular 1-part self-circularization, existingTrim[0] trims suffix once.
            if partCount == 1 and opts.targetTopology == "circular":
                trimPrefix = 0
                trimSuffix = existingTrim[0]
            contrib = core.coreSequence[trimPrefix : len(core.coreSequence) - trimSuffix if trimSuffix else None]
            partStart = cursor
            seqChunks.append(contrib)
            cursor += len(contrib)
            partSpans.append((core.spec.partId, partStart, cursor))

            if core.sourceSnapshot is not None and len(contrib) > 0:
                if trimPrefix or trimSuffix:
                    sub = _sliceRevisionWithFeatures(
                        core.sourceSnapshot,
                        trimPrefix,
                        len(core.sourceSnapshot) - trimSuffix,
                        circular=False,
                        orientation="forward",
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

            # Append junction spacer once after this part (if this part has a following junction).
            if idx < junctionCount:
                spacer = spacerMap.get(idx + 1, "")
                if spacer:
                    seqChunks.append(spacer)
                    cursor += len(spacer)

        productSeq = "".join(seqChunks)
        if not productSeq:
            anyIncompatible = True
            allWarnings.append("Assembled sequence would be empty.")
        else:
            record = SeqRecord(
                Seq(productSeq),
                id=constructName[:24] or "Gibson_construct",
                name=constructName.strip() or "Gibson construct",
                description=f"Assembled via {'NEBuilder HiFi' if opts.kit == 'nebuilder_hifi' else 'Gibson Assembly'} ({partCount} parts)",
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

            # Locate every junction overlap span on the final assembled construct & optionally annotate it.
            prodLen = len(productSeq)
            for j, meta in enumerate(junctionMeta):
                leftIdx = int(meta["leftIdx"])
                _, _, boundaryPos = partSpans[leftIdx]
                overlapSeq = str(meta["overlapSequence"])
                ovLen = len(overlapSeq)
                jStart = boundaryPos % prodLen if opts.targetTopology == "circular" else boundaryPos
                # Anchor overlap span accurately across boundaryPos by checking productSeq around boundary.
                if ovLen > 0:
                    leftArmGuess = max(0, ovLen - int(meta["leftTailLengthBp"]))
                    candStart = (boundaryPos - leftArmGuess) % prodLen if opts.targetTopology == "circular" else max(0, boundaryPos - leftArmGuess)
                    if _extractCircularSlice(productSeq, candStart, ovLen) != overlapSeq:
                        # Search local neighborhood around boundary for exact single-copy overlap placement.
                        windowStart = (boundaryPos - ovLen - 20) % prodLen if opts.targetTopology == "circular" else max(0, boundaryPos - ovLen - 20)
                        window = _extractCircularSlice(productSeq, windowStart, min(prodLen, ovLen * 2 + 40))
                        rel = window.find(overlapSeq)
                        if rel >= 0:
                            candStart = (windowStart + rel) % prodLen if opts.targetTopology == "circular" else (windowStart + rel)
                    jStart = candStart
                    jEnd = (jStart + ovLen) % prodLen if opts.targetTopology == "circular" else min(prodLen, jStart + ovLen)
                else:
                    jEnd = jStart
                meta["productStart"] = jStart
                meta["productEnd"] = jEnd
                junctionBounds.append((j + 1, jStart, jEnd))

                if opts.annotateJunctions and ovLen > 0:
                    if opts.targetTopology == "circular" and jStart >= jEnd:
                        loc = CompoundLocation([
                            SimpleLocation(jStart, prodLen, strand=1),
                            SimpleLocation(0, jEnd, strand=1),
                        ])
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

            productRevision = SequenceRevision.fromSeqRecord(record, moleculeType="DNA")

    # 6. Finalize GibsonJunctionResult objects (including CDS fusion reading-frame check) + Sanger primers.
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

    sangerPrimers: tuple[GibsonOligoOrderItem, ...] = ()
    if productRevision is not None and opts.designSangerPrimers and not canceled():
        sangerPrimers = _designSangerVerificationPrimers(productRevision, junctionBounds, opts.chemistry)

    finalStatus: GibsonAssemblyStatus = "completed" if productRevision is not None and not anyIncompatible else "incompatible"
    return GibsonDesignResult(
        operationId=operationId,
        status=finalStatus,
        settings=opts,
        parts=partTuple,
        preparedParts=tuple(preparedParts),
        junctions=tuple(junctionResults),
        oligos=tuple(oligos),
        sangerPrimers=sangerPrimers,
        product=productRevision,
        productPartSpans=tuple(partSpans),
        warnings=tuple(dict.fromkeys(allWarnings)),
        createdAt=createdAt,
    )
