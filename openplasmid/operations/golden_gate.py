"""Clean-room Golden Gate / Type IIS one-pot assembly, domestication, and verification engine."""

from __future__ import annotations

from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, replace
from datetime import datetime, timezone
from itertools import product
from typing import Literal
from uuid import uuid4

from Bio.Data import CodonTable
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from openplasmid.data import DATABASE_DIRECTORY
from openplasmid.domain.catalogues import EnzymeRecord, RestrictionCatalogueReader
from openplasmid.domain.fragments import DuplexGeometry, FragmentEnd, FragmentSpan
from openplasmid.domain.primers import (
    POLYMERASE_PRESETS,
    PrimerChemistry,
    PrimerEntry,
    recommendedAnnealingC,
)
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.domain.validation import (
    DEFINITE_DNA_BASES,
    isValidIdentity,
    sanitizeAsciiRecordIdentifier,
)
from openplasmid.operations._cloning_shared import (
    assessDnaFragmentSynthesis,
    coalesceOriginBridgedLinearParts,
    designSangerVerificationPrimers,
    extensionSecondsForLength,
    extractSpan,
    hasAntibioticResistanceMarker,
    hasReplicationOrigin,
    pickBindingCore,
    purificationTier,
    sanitizeDisplayName,
    sliceRevisionWithFeatures,
    validateDefiniteDna,
)
from openplasmid.operations.assembly import (
    ASSEMBLY_MODEL_VERSION,
    ASSEMBLY_ORIGIN_CONVENTION,
    ASSEMBLY_LINEAR_ORIGIN_CONVENTION,
    AssemblyInputSpec,
    AssemblyPlan,
    AssemblyRun,
    assemblePlan,
)
from openplasmid.operations.conversion import reverseComplementBases
from openplasmid.operations.diagnostic_digest import DiagnosticDigestSuggestion, suggestDiagnosticDigests
from openplasmid.operations.frame_check import (
    JunctionFrameStatus,
    checkJunctionReadingFrame,
    extractCodingBases,
    parseIntQualifier,
)
from openplasmid.operations.golden_gate_stoichiometry import (
    DEFAULT_DSDNA_STOCK_NG_PER_UL,
    DEFAULT_GG_REACTION_VOLUME_UL,
    DEFAULT_GG_VECTOR_MASS_NG,
    GoldenGatePartMode,
    GoldenGatePartRole,
    GoldenGateProtocolMode,
    GoldenGateReactionMix,
    GoldenGateStoichiometryInput,
    calculateGoldenGateMix,
)
from openplasmid.operations.ligase_fidelity import (
    AssemblyFidelityReport,
    FIDELITY_METRIC_LABEL,
    JunctionFidelityReport,
    JunctionOverhangSpec,
    LigaseFidelityCatalogue,
    LigaseFidelitySnapshot,
    evaluateAssemblyFidelity,
    resolveEnzymeFidelityMapping,
    selectOptimalOverhang,
)
from openplasmid.operations.primer_structures import assessPrimerStructures
from openplasmid.operations.restriction import digestRestriction
from openplasmid.operations.restriction_requirements import (
    damSensitivityWarning,
    dcmSensitivityWarning,
    cpgSensitivityWarning,
    isCpgBlockedSite,
    isDamBlockedSite,
    isDcmBlockedSite,
)
from openplasmid.storage.catalogues import RestrictionCatalogue

DEFAULT_RESTRICTION_CATALOGUE_PATH = DATABASE_DIRECTORY / "enzymes" / "restriction_enzymes.sqlite3"


GOLDEN_GATE_ENGINE_VERSION = 1
MIN_FLANK_CAP_BP = 4
MAX_FLANK_CAP_BP = 8
DEFAULT_FLANK_CAP_BP = 6
MAX_OLIGO_DUPLEX_PAYLOAD_BP = 120

GoldenGateGrammarPreset = Literal["free_form", "moclo_plant", "moclo_ytk"]
GoldenGatePhosphorylationOption = Literal["auto", "required", "none"]
GoldenGateOverhangFusionMode = Literal["auto", "prepend", "scarless", "start_codon_aatg"]
GoldenGateOrderRole = Literal[
    "forward_primer",
    "reverse_primer",
    "oligo_duplex_top",
    "oligo_duplex_bottom",
    "dsdna_synthesis",
    "sanger_verification",
]
GoldenGateAssemblyStatus = Literal["completed", "blocked", "incomplete"]

_MOCLO_PLANT_STANDARD_SITES = ("GGAG", "TACT", "AATG", "AGGT", "TTCG", "GCTT", "CGCT")
_MOCLO_YTK_STANDARD_SITES = ("CCCT", "AACG", "TATG", "ATCC", "GCTG", "TACA", "GAGT", "CCGA")

GOLDEN_GATE_GRAMMAR_PRESETS: dict[str, dict[str, object]] = {
    "free_form": {
        "label": "Free-form / Custom Scarless",
        "requiredOverhangLength": None,
        "standardOverhangs": (),
        "citation": "Derives scarless junction overhangs from template seams or Pryor et al. (2020) optimization.",
    },
    "moclo_plant": {
        "label": "MoClo / PhytoBricks Plant Syntax (BsaI)",
        "requiredOverhangLength": 4,
        "standardOverhangs": _MOCLO_PLANT_STANDARD_SITES,
        "citation": "Weber et al. (2011) PLOS ONE 10.1371/journal.pone.0016765; Patron et al. (2015) New Phytol 10.1111/nph.13532.",
    },
    "moclo_ytk": {
        "label": "Yeast Toolkit MoClo-YTK (BsaI)",
        "requiredOverhangLength": 4,
        "standardOverhangs": _MOCLO_YTK_STANDARD_SITES,
        "citation": "Lee et al. (2015) ACS Synth. Biol. 10.1021/sb500366v.",
    },
}

_MOCLO_PLANT_BY_JUNCTIONS: dict[int, tuple[str, ...]] = {
    2: ("GGAG", "CGCT"),
    3: ("GGAG", "AATG", "CGCT"),
    4: ("GGAG", "AATG", "GCTT", "CGCT"),
    5: ("GGAG", "AATG", "TTCG", "GCTT", "CGCT"),
    6: ("GGAG", "TACT", "AATG", "TTCG", "GCTT", "CGCT"),
}

_MOCLO_YTK_BY_JUNCTIONS: dict[int, tuple[str, ...]] = {
    2: ("CCCT", "CCGA"),
    3: ("CCCT", "TATG", "CCGA"),
    4: ("CCCT", "TATG", "ATCC", "CCGA"),
    5: ("CCCT", "AACG", "TATG", "ATCC", "CCGA"),
    6: ("CCCT", "AACG", "TATG", "ATCC", "GCTG", "CCGA"),
    7: ("CCCT", "AACG", "TATG", "ATCC", "GCTG", "TACA", "CCGA"),
}

_PROTECTIVE_CAP_TEMPLATES = (
    "GCGATG",
    "GCATCC",
    "CGATGC",
    "TGACGC",
    "AGCTCG",
    "GACTTC",
    "TCAGCG",
    "CTAGGC",
    "ACGTGC",
)

_FRAME_DISPLAY_LABELS: dict[str, str] = {
    "in_frame": "In-frame",
    "frameshift": "Frameshift",
    "internal_stop": "Premature stop",
    "inverted": "Inverted CDS",
    "none": "No adjacent CDS",
}


@dataclass(frozen=True, slots=True)
class TypeIisEnzymeSpec:
    """Resolved Type IIS restriction enzyme geometry and display metadata."""

    requestedName: str
    displayName: str
    canonicalName: str
    recognitionMotif: str
    spacerLength: int
    overhangLength: int
    topOffset: int
    bottomOffset: int
    enzymeRecord: EnzymeRecord


@dataclass(frozen=True, slots=True)
class GoldenGatePartSpec:
    """Input configuration for one ordered Golden Gate slot (Backbone at 0 or Insert)."""

    partId: str
    role: GoldenGatePartRole
    mode: GoldenGatePartMode
    label: str
    revision: SequenceRevision | None = None
    start: int = 0
    end: int | None = None
    reverseComplement: bool = False
    selectedFragmentIndex: int | None = None
    inlineSequence: str = ""
    leftOverhangOverride: str = ""
    rightOverhangOverride: str = ""
    leftFusionMode: GoldenGateOverhangFusionMode = "auto"
    rightFusionMode: GoldenGateOverhangFusionMode = "auto"
    fivePrimePhosphorylated: GoldenGatePhosphorylationOption = "auto"
    stockNgPerUl: float = DEFAULT_DSDNA_STOCK_NG_PER_UL
    molarConcentrationUm: float | None = None
    molarRatioOverride: float | None = None

    def __post_init__(self) -> None:
        if not isValidIdentity(self.partId) or not isValidIdentity(self.label):
            raise ValueError("Golden Gate part requires nonblank partId and label.")
        if self.role not in ("backbone", "insert"):
            raise ValueError(f"Unsupported part role: {self.role!r}.")
        if self.mode not in ("digested_plasmid_or_fragment", "pcr", "dsdna_synthesis", "oligo_duplex"):
            raise ValueError(f"Unsupported Golden Gate part mode: {self.mode!r}.")
        if self.leftFusionMode not in ("auto", "prepend", "scarless", "start_codon_aatg"):
            raise ValueError(f"Unsupported Golden Gate leftFusionMode: {self.leftFusionMode!r}.")
        if self.rightFusionMode not in ("auto", "prepend", "scarless", "start_codon_aatg"):
            raise ValueError(f"Unsupported Golden Gate rightFusionMode: {self.rightFusionMode!r}.")
        if self.mode == "digested_plasmid_or_fragment" and self.revision is None:
            raise ValueError(f"{self.label}: digested_plasmid_or_fragment requires a source SequenceRevision.")
        if self.mode == "pcr" and self.revision is None:
            raise ValueError(f"{self.label}: PCR mode requires a template SequenceRevision.")


@dataclass(frozen=True, slots=True)
class GoldenGateDesignSettings:
    """Global settings controlling a Golden Gate / Type IIS reaction simulation."""

    enzymeName: str = "BsaI"
    protocolMode: GoldenGateProtocolMode = "one_pot"
    grammarPreset: GoldenGateGrammarPreset = "free_form"
    circular: bool = True
    flankCapBp: int = DEFAULT_FLANK_CAP_BP
    primerChemistry: PrimerChemistry = POLYMERASE_PRESETS["neb_q5"]
    autoPhosphorylateAdjacentOligos: bool = True
    vectorMassNg: float = DEFAULT_GG_VECTOR_MASS_NG
    reactionVolumeUl: float = DEFAULT_GG_REACTION_VOLUME_UL
    screenSecondaryEnzymes: tuple[str, ...] = ()
    designSangerPrimers: bool = True
    computeDiagnosticDigests: bool = True
    constructName: str = "GoldenGate_Construct"

    def __post_init__(self) -> None:
        if self.protocolMode not in ("one_pot", "digest_then_heat_kill"):
            raise ValueError(f"Unsupported Golden Gate protocol mode: {self.protocolMode!r}.")
        if self.grammarPreset not in ("free_form", "moclo_plant", "moclo_ytk"):
            raise ValueError(f"Unsupported grammar preset: {self.grammarPreset!r}.")
        if not MIN_FLANK_CAP_BP <= int(self.flankCapBp) <= MAX_FLANK_CAP_BP:
            raise ValueError(f"flankCapBp must be between {MIN_FLANK_CAP_BP} and {MAX_FLANK_CAP_BP}.")


@dataclass(frozen=True, slots=True)
class MotifOccurrence:
    """One strand-specific recognition motif hit on a linear or circular DNA sequence."""

    enzymeName: str
    strand: Literal[1, -1]
    start: int
    end: int
    wrapsOrigin: bool
    matchedSequence: str
    methylationStatus: Literal["unblocked", "blocked", "unspecified"]
    methylationMessage: str | None = None


@dataclass(frozen=True, slots=True)
class DomesticationBaseDiff:
    """Exact single-base substitution proposed for internal Type IIS site removal."""

    position0: int
    originalBase: str
    domesticatedBase: str
    codonBefore: str | None
    codonAfter: str | None
    aminoAcid: str | None
    featureLabel: str | None
    note: str


@dataclass(frozen=True, slots=True)
class DomesticationRemedyOption:
    """One physically valid domestication strategy for an internal Type IIS site."""

    remedyKind: Literal["pcr_subamplicon_split", "synthetic_dsdna_block"]
    partId: str
    partLabel: str
    siteStart0: int
    siteEnd0: int
    siteStrand: Literal[1, -1]
    disclosureLabel: str
    baseDiffs: tuple[DomesticationBaseDiff, ...]
    splitOverhang: str | None
    splitFidelity: float | None
    splitSubParts: tuple[GoldenGatePartSpec, ...]
    syntheticBlockPart: GoldenGatePartSpec | None
    summary: str


@dataclass(frozen=True, slots=True)
class InternalSiteDiagnostic:
    """Internal recognition site audit for a single Golden Gate part payload."""

    partId: str
    partLabel: str
    enzymeName: str
    isReactionEnzyme: bool
    occurrence: MotifOccurrence
    remedies: tuple[DomesticationRemedyOption, ...]
    blockedReason: str | None


@dataclass(frozen=True, slots=True)
class GoldenGateFragmentCandidate:
    """One digest fragment produced from a plasmid, PCR amplicon, or synthetic block."""

    index: int
    lengthBp: int
    isReactive: bool
    leftOverhang: str
    rightOverhang: str
    retainedMotifCount: int
    roleScore: int
    summary: str


@dataclass(frozen=True, slots=True)
class GoldenGateOrderItem:
    """One orderable oligonucleotide, primer, oligo duplex strand, or synthetic dsDNA gene block."""

    name: str
    role: GoldenGateOrderRole
    partId: str
    partLabel: str
    capSequence: str
    recognitionMotif: str
    spacerSequence: str
    overhangSequence: str
    annealingOrBodySequence: str
    sequence: str
    lengthNt: int
    fivePrimePhosphorylated: bool
    coreTmC: float | None
    fullTmC: float | None
    recommendedTaC: float | None
    purification: str
    notes: str
    warnings: tuple[str, ...] = ()

    @property
    def tailSequence(self) -> str:
        return f"{self.capSequence}{self.recognitionMotif}{self.spacerSequence}{self.overhangSequence}"


@dataclass(frozen=True, slots=True)
class GoldenGatePreparedPart:
    """Simulated preparation and digestion breakdown of one Golden Gate assembly slot."""

    partId: str
    role: GoldenGatePartRole
    mode: GoldenGatePartMode
    label: str
    leftOverhang: str
    rightOverhang: str
    payloadLengthBp: int
    substrateLengthBp: int
    fivePrimeLeftPhos: bool
    fivePrimeRightPhos: bool
    candidateFragments: tuple[GoldenGateFragmentCandidate, ...]
    selectedFragmentIndex: int | None
    ambiguousFragmentIndices: tuple[int, ...]
    wasteStufferLengthsBp: tuple[int, ...]
    internalSites: tuple[InternalSiteDiagnostic, ...]
    methylationWarnings: tuple[str, ...]
    orderItems: tuple[GoldenGateOrderItem, ...]
    warnings: tuple[str, ...]
    productSpans: tuple[tuple[int, int], ...] = ()


@dataclass(frozen=True, slots=True)
class GoldenGateJunctionResult:
    """Analyzed junction overhang, Pryor 2020 fidelity, nick status, and CDS reading frame."""

    junctionIndex: int
    leftPartId: str
    leftPartLabel: str
    rightPartId: str
    rightPartLabel: str
    overhang5to3: str
    overhangBottom5to3: str
    productStart: int
    productEnd: int
    fidelity: float | None
    fidelityStatusLabel: str
    frameStatus: JunctionFrameStatus
    frameDisplayLabel: str
    frameDetail: str
    nickStatus: Literal["sealed_both_strands", "single_nick_in_vivo", "dual_5oh_unligatable", "blunt_or_nonsticky"]
    recreatesReactionMotif: bool
    warnings: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class GoldenGateDesignResult:
    """Complete verified Golden Gate / Type IIS reaction design, fidelity report, and simulation."""

    operationId: str
    createdAt: str
    engineVersion: int
    status: GoldenGateAssemblyStatus
    ready: bool
    enzyme: TypeIisEnzymeSpec
    settings: GoldenGateDesignSettings
    preparedParts: tuple[GoldenGatePreparedPart, ...]
    junctions: tuple[GoldenGateJunctionResult, ...]
    fidelityReport: AssemblyFidelityReport
    orderItems: tuple[GoldenGateOrderItem, ...]
    sangerPrimers: tuple[GoldenGateOrderItem, ...]
    stoichiometry: GoldenGateReactionMix | None
    productRevision: SequenceRevision | None
    diagnosticDigests: tuple[DiagnosticDigestSuggestion, ...]
    blockingErrors: tuple[str, ...]
    warnings: tuple[str, ...]
    notes: tuple[str, ...]


def resolveTypeIisEnzyme(
    enzymeName: str,
    catalogue: RestrictionCatalogueReader | None = None,
) -> TypeIisEnzymeSpec:
    """Look up a Type IIS enzyme from RestrictionCatalogue and extract exact 5' overhang cleavage geometry."""
    requested = str(enzymeName or "").strip() or "BsaI"
    owned: RestrictionCatalogue | None = None
    activeCat = catalogue
    if activeCat is None:
        owned = RestrictionCatalogue(DEFAULT_RESTRICTION_CATALOGUE_PATH)
        activeCat = owned
    try:
        try:
            record = activeCat.get(requested)
        except (KeyError, ValueError) as error:
            raise ValueError(f"Unknown restriction enzyme {requested!r} in catalogue.") from error
        if not record.cleavageKnown or len(record.cleavagePairs) != 1:
            raise ValueError(
                f"{record.name} does not have a single defined Type IIS asymmetric cleavage pair."
            )
        pair = record.cleavagePairs[0]
        overhangLen = pair.bottomOffset - pair.topOffset
        if record.overhangType != "5' overhang" or overhangLen not in (3, 4):
            raise ValueError(
                f"{record.name} ({record.recognitionSite}, {record.overhangLength}-bp {record.overhangType}) "
                "is not a supported 3-bp or 4-bp 5'-overhang Type IIS enzyme for Golden Gate assembly."
            )
        motif = record.recognitionSite.upper()
        if motif == reverseComplementBases(motif, "DNA"):
            raise ValueError(f"{record.name} ({motif}) is palindromic rather than directional Type IIS.")
        spacerLen = pair.topOffset - len(motif)
        if spacerLen < 0:
            raise ValueError(
                f"{record.name} cuts inside its recognition motif ({record.cutNotation}); "
                "expected an external Type IIS downstream cleavage site."
            )
        # Preserve alias name when user chose e.g. PaqCI or Esp3I so proxy disclosure is exact.
        display = requested if requested.casefold() != record.name.casefold() else record.name
        return TypeIisEnzymeSpec(
            requestedName=requested,
            displayName=display,
            canonicalName=record.name,
            recognitionMotif=motif,
            spacerLength=spacerLen,
            overhangLength=overhangLen,
            topOffset=pair.topOffset,
            bottomOffset=pair.bottomOffset,
            enzymeRecord=record,
        )
    finally:
        if owned is not None:
            owned.close()


def findEnzymeMotifSpans(
    sequence: str,
    enzyme: TypeIisEnzymeSpec,
    *,
    circular: bool,
    template: SequenceRevision | None = None,
) -> tuple[MotifOccurrence, ...]:
    """Scan both strands for exact Type IIS recognition motifs (including across circular base 0)."""
    seq = sequence.upper()
    n = len(seq)
    motif = enzyme.recognitionMotif
    rcMotif = reverseComplementBases(motif, "DNA")
    mLen = len(motif)
    if n < mLen:
        return ()

    scannedText = (seq + seq[: mLen - 1]) if circular else seq
    limit = n if circular else (n - mLen + 1)
    rawHits: list[tuple[int, Literal[1, -1], str]] = []
    for targetMotif, strand in ((motif, 1), (rcMotif, -1)):
        if strand == -1 and rcMotif == motif:
            continue
        idx = scannedText.find(targetMotif)
        while idx != -1 and idx < limit:
            rawHits.append((idx, strand, scannedText[idx : idx + mLen]))
            idx = scannedText.find(targetMotif, idx + 1)
    rawHits.sort(key=lambda item: item[0])

    hits: list[MotifOccurrence] = []
    for pos, strand, window in rawHits:
        rawEnd = pos + mLen
        wraps = circular and rawEnd > n
        endCoord = (rawEnd % n) if wraps else rawEnd
        methStatus, methMsg = _assessSiteMethylation(enzyme.canonicalName, seq, pos, endCoord, circular, template)
        hits.append(MotifOccurrence(
            enzymeName=enzyme.displayName,
            strand=strand,
            start=pos,
            end=endCoord,
            wrapsOrigin=wraps,
            matchedSequence=window,
            methylationStatus=methStatus,
            methylationMessage=methMsg,
        ))
    return tuple(hits)


def _assessSiteMethylation(
    canonicalEnzyme: str,
    sequence: str,
    start: int,
    end: int,
    isCircular: bool,
    template: SequenceRevision | None,
) -> tuple[Literal["unblocked", "blocked", "unspecified"], str | None]:
    meth = template.methylation if template is not None else None
    notes: list[str] = []
    anyBlocked = False
    anyUnspecified = False

    if isDcmBlockedSite(canonicalEnzyme, sequence, start, end, isCircular):
        if meth is not None and meth.dcm is True:
            anyBlocked = True
            notes.append(dcmSensitivityWarning(canonicalEnzyme) or f"{canonicalEnzyme} blocked by Dcm methylation.")
        elif meth is None or meth.dcm is None:
            anyUnspecified = True
            notes.append("Methylation unspecified (verify Dcm/CpG status for host strain)")

    if isCpgBlockedSite(canonicalEnzyme, sequence, start, end, isCircular):
        if meth is not None and meth.cpg is True:
            anyBlocked = True
            notes.append(cpgSensitivityWarning(canonicalEnzyme) or f"{canonicalEnzyme} blocked by CpG methylation.")
        elif meth is None or meth.cpg is None:
            anyUnspecified = True
            notes.append("Methylation unspecified (verify Dcm/CpG status for host strain)")

    if isDamBlockedSite(canonicalEnzyme, sequence, start, end, isCircular):
        if meth is not None and meth.dam is True:
            anyBlocked = True
            notes.append(damSensitivityWarning(canonicalEnzyme) or f"{canonicalEnzyme} blocked by Dam methylation.")
        elif meth is None or meth.dam is None:
            anyUnspecified = True
            notes.append("Methylation unspecified (verify Dcm/CpG status for host strain)")

    if anyBlocked:
        return "blocked", "; ".join(dict.fromkeys(notes))
    if anyUnspecified:
        return "unspecified", "; ".join(dict.fromkeys(notes))
    return "unblocked", None


def _selectProtectiveCap(
    capBp: int,
    enzyme: TypeIisEnzymeSpec,
    adjacentAfterCap: str,
    *,
    secondaryEnzymes: Sequence[TypeIisEnzymeSpec] = (),
) -> str:
    """Choose a balanced 4-8 bp 5' protective cap introducing zero secondary motifs inside or across the boundary."""
    forbidden = [enzyme.recognitionMotif, reverseComplementBases(enzyme.recognitionMotif, "DNA")]
    for sec in secondaryEnzymes:
        forbidden.append(sec.recognitionMotif)
        forbidden.append(reverseComplementBases(sec.recognitionMotif, "DNA"))
    afterUpper = adjacentAfterCap.upper()

    def _createsExtraMotif(cand: str) -> bool:
        for m in forbidden:
            boundarySlice = cand + afterUpper[: len(m) - 1]
            if m in boundarySlice:
                return True
        return False

    for template in _PROTECTIVE_CAP_TEMPLATES:
        cand = template[:capBp] if len(template) >= capBp else (template * 2)[:capBp]
        if "GGGG" in cand or "CCCC" in cand or _createsExtraMotif(cand):
            continue
        return cand

    for bases in product("GCAT", repeat=capBp):
        cand = "".join(bases)
        gc = cand.count("G") + cand.count("C")
        if not (max(1, capBp // 3) <= gc <= capBp - 1):
            continue
        if _createsExtraMotif(cand):
            continue
        return cand
    return ("GCATGCAT")[:capBp]


def _neutralSpacer(length: int, overhang: str, enzyme: TypeIisEnzymeSpec) -> str:
    """Build a neutral `spacerLength`-bp spacer avoiding homopolymers or secondary motifs."""
    if length == 0:
        return ""
    seed = "ATGCAGTCATGCAGTC"
    for offset in range(len(seed) - length + 1):
        cand = seed[offset : offset + length]
        junction = enzyme.recognitionMotif + cand + overhang
        if enzyme.recognitionMotif not in cand + overhang and junction.count("G") + junction.count("C") >= 0:
            if not (cand and overhang and cand[-1] == overhang[0] and cand.count(cand[-1]) == len(cand) and len(cand) >= 3):
                return cand
    return ("T" * length) if not overhang.startswith("T") else ("A" * length)


def _grammarOverhangDefaults(
    grammarPreset: GoldenGateGrammarPreset,
    enzyme: TypeIisEnzymeSpec,
) -> tuple[tuple[str, ...], str | None]:
    info = GOLDEN_GATE_GRAMMAR_PRESETS[grammarPreset]
    reqLen = info["requiredOverhangLength"]
    if reqLen is not None and enzyme.overhangLength != reqLen:
        return (
            (),
            f"{info['label']} requires 4-bp overhang enzymes (selected enzyme {enzyme.displayName} cuts {enzyme.overhangLength}-bp overhangs).",
        )
    return tuple(info["standardOverhangs"]), None  # type: ignore[arg-type]


def _canonicalGrammarCandidates(
    grammarPreset: GoldenGateGrammarPreset,
    grammarStandard: tuple[str, ...],
    assignedJunctionOh: Sequence[str | None],
    *,
    junctionCount: int,
    circular: bool,
) -> tuple[str, ...]:
    """Order canonical MoClo Plant / YTK overhangs according to junction count and pre-claimed vector seams."""
    if not grammarStandard or junctionCount <= 0:
        return ()
    if (
        len(assignedJunctionOh) >= 2
        and assignedJunctionOh[0] in grammarStandard
        and assignedJunctionOh[-1] in grammarStandard
    ):
        firstIdx = grammarStandard.index(assignedJunctionOh[0])
        lastIdx = grammarStandard.index(assignedJunctionOh[-1])
        if firstIdx < lastIdx:
            span = grammarStandard[firstIdx + 1 : lastIdx]
            missing = sum(1 for oh in assignedJunctionOh if oh is None)
            if grammarPreset == "moclo_plant" and "AATG" in span and missing == 2 and len(span) >= 2:
                aatgIdx = span.index("AATG")
                tailCand = "GCTT" if "GCTT" in span[aatgIdx + 1 :] else span[aatgIdx + 1]
                return ("AATG", tailCand, *span, *grammarStandard)
            if grammarPreset == "moclo_ytk" and "TATG" in span and "ATCC" in span and missing == 2:
                return ("TATG", "ATCC", *span, *grammarStandard)
            if len(span) >= missing:
                return (*span, *grammarStandard)
    if circular:
        if grammarPreset == "moclo_plant":
            base = _MOCLO_PLANT_BY_JUNCTIONS.get(junctionCount, grammarStandard)
            return (*base, *grammarStandard)
        if grammarPreset == "moclo_ytk":
            base = _MOCLO_YTK_BY_JUNCTIONS.get(junctionCount, grammarStandard)
            return (*base, *grammarStandard)
    return grammarStandard


def _mapPayloadSubspanToSource(
    spec: GoldenGatePartSpec,
    payloadLen: int,
    subStart: int,
    subEnd: int,
) -> tuple[int, int]:
    """Map [subStart, subEnd) within an oriented payload back onto spec.revision source coordinates."""
    if spec.revision is None:
        raise ValueError(f"{spec.label}: source revision is required to map payload coordinates.")
    srcLen = len(spec.revision)
    circular = spec.revision.topology == "circular"
    baseStart = int(spec.start)
    if spec.reverseComplement:
        fwdA, fwdB = payloadLen - subEnd, payloadLen - subStart
    else:
        fwdA, fwdB = subStart, subEnd
    if not circular:
        return baseStart + fwdA, baseStart + fwdB
    newStart = (baseStart + fwdA) % srcLen
    rawEnd = (baseStart + fwdB) % srcLen
    newEnd = srcLen if rawEnd == 0 else rawEnd
    return newStart, newEnd


def _extractPartPayloadSequence(spec: GoldenGatePartSpec) -> tuple[SequenceRevision | None, str]:
    """Extract oriented payload revision (for features) and definite ACGT string for a part spec."""
    if spec.mode in ("oligo_duplex", "dsdna_synthesis") and spec.revision is None:
        rawSeq = validateDefiniteDna(spec.inlineSequence, spec.label)
        if spec.reverseComplement:
            rawSeq = reverseComplementBases(rawSeq, "DNA")
        rec = SeqRecord(
            Seq(rawSeq),
            id=sanitizeAsciiRecordIdentifier(spec.label, "part", maxLength=24),
            name=sanitizeDisplayName(spec.label, "Part"),
            annotations={"molecule_type": "DNA", "topology": "linear"},
        )
        rev = SequenceRevision.fromSeqRecord(rec, moleculeType="DNA")
        return rev, rawSeq

    if spec.revision is None:
        raise ValueError(f"{spec.label}: mode {spec.mode!r} requires a source SequenceRevision.")
    src = spec.revision
    seqLen = len(src)
    if seqLen == 0:
        raise ValueError(f"{spec.label}: source sequence cannot be empty.")

    if spec.mode == "digested_plasmid_or_fragment":
        # Digested plasmid uses the entire source revision (or user fragment selection).
        return src, validateDefiniteDna(src.sequence, spec.label)

    endVal = seqLen if spec.end is None else int(spec.end)
    startVal = int(spec.start)
    partialKind = "pcr" if spec.mode == "pcr" else "digest"
    sliced = sliceRevisionWithFeatures(
        src,
        startVal,
        endVal,
        circular=(src.topology == "circular" and not (startVal == 0 and endVal == seqLen)),
        label=spec.label,
        partialValue=partialKind,
    )
    payload = extractSpan(src.sequence.upper(), startVal, endVal, circular=(src.topology == "circular"))
    validateDefiniteDna(payload, spec.label)
    if spec.reverseComplement:
        payload = reverseComplementBases(payload, "DNA")
        rcRec = SeqRecord(
            Seq(payload),
            id=sliced.recordId,
            name=sliced.name,
            description=sliced.description,
            annotations={"molecule_type": "DNA", "topology": "linear"},
        )
        features = []
        for feat in sliced.features:
            if not feat.parts or any(p.start is None or p.end is None for p in feat.parts):
                continue
            orderedParts = reversed(feat.parts) if all(p.strand is None for p in feat.parts) else feat.parts
            newLocs = [
                SimpleLocation(
                    len(payload) - int(p.end),
                    len(payload) - int(p.start),
                    strand=(-1 if p.strand == 1 else (1 if p.strand == -1 else p.strand)),
                )
                for p in orderedParts
            ]
            loc = newLocs[0] if len(newLocs) == 1 else CompoundLocation(newLocs, operator=(feat.operator or "join"))
            features.append(SeqFeature(loc, type=feat.type, qualifiers={k: list(v) for k, v in feat.qualifiers}))
        rcRec.features = features
        sliced = SequenceRevision.fromSeqRecord(rcRec, moleculeType="DNA")
    if spec.mode == "dsdna_synthesis" and spec.inlineSequence.strip():
        domPayload = validateDefiniteDna(spec.inlineSequence, spec.label)
        if len(domPayload) == len(payload):
            domRec = sliced.toSeqRecord()
            domRec.seq = Seq(domPayload)
            return SequenceRevision.fromSeqRecord(domRec, moleculeType="DNA"), domPayload
        domRec = SeqRecord(
            Seq(domPayload),
            id=sliced.recordId,
            name=sliced.name,
            annotations={"molecule_type": "DNA", "topology": "linear"},
        )
        return SequenceRevision.fromSeqRecord(domRec, moleculeType="DNA"), domPayload
    return sliced, payload


def _scoreDigestFragmentRole(
    fragRevision: SequenceRevision,
    role: GoldenGatePartRole,
    *,
    requestedLengthHint: int | None = None,
) -> tuple[int, str]:
    """Score how plausibly a site-cleared digest fragment represents a vector backbone vs insert."""
    hasOri = hasReplicationOrigin(fragRevision)
    hasRes = hasAntibioticResistanceMarker(fragRevision)
    hasCds = any(f.type == "CDS" for f in fragRevision.features)
    score = 0
    reasons: list[str] = []
    if role == "backbone":
        if hasOri:
            score += 4
            reasons.append("origin")
        if hasRes:
            score += 4
            reasons.append("marker")
        if not hasOri and not hasRes and fragRevision.features:
            score -= 1
    else:
        if hasOri or hasRes:
            score -= 5
            reasons.append("vector marker/origin")
        else:
            score += 2
        if hasCds or fragRevision.features:
            score += 2
            reasons.append("annotated payload")
    if requestedLengthHint is not None and abs(len(fragRevision) - requestedLengthHint) <= 12:
        score += 1
    desc = ", ".join(reasons) if reasons else "unannotated fragment"
    return score, desc


def _preDigestPlasmidPart(
    spec: GoldenGatePartSpec,
    enzyme: TypeIisEnzymeSpec,
    catalogue: RestrictionCatalogueReader,
) -> dict[str, object]:
    """Digest a plasmid/linear fragment with digestRestriction and classify site-cleared vs stuffer products."""
    assert spec.revision is not None
    src = spec.revision
    spans = findEnzymeMotifSpans(src.sequence, enzyme, circular=(src.topology == "circular"), template=src)
    methWarns: list[str] = []
    methErrors: list[str] = []
    for hit in spans:
        if hit.methylationStatus == "blocked" and hit.methylationMessage:
            methErrors.append(f"{spec.label} ({hit.start + 1}..{hit.end}): {hit.methylationMessage}")
        elif hit.methylationStatus == "unspecified" and hit.methylationMessage:
            methWarns.append(f"{spec.label}: {hit.methylationMessage}")

    digestResult = digestRestriction(src, catalogue, (enzyme.canonicalName,))
    if digestResult.status != "completed" or not digestResult.fragments:
        raise ValueError(
            f"{spec.label}: {enzyme.displayName} digestion could not produce cleavable fragments "
            f"(found {len(spans)} motif hit(s); status={digestResult.status})."
        )

    candidates: list[GoldenGateFragmentCandidate] = []
    reactiveIndices: list[int] = []
    wasteLengths: list[int] = []

    for idx, frag in enumerate(digestResult.fragments):
        geom = frag.geometry
        leftOh = (
            geom.leftEnd.overhangSequence
            if geom.leftEnd is not None and geom.leftEnd.kind == "5-prime-overhang"
            else ""
        )
        rightOhTop = (
            reverseComplementBases(geom.rightEnd.overhangSequence, "DNA")
            if geom.rightEnd is not None and geom.rightEnd.kind == "5-prime-overhang"
            else ""
        )
        retained = findEnzymeMotifSpans(
            frag.revision.sequence,
            enzyme,
            circular=False,
            template=frag.revision,
        )
        isReactive = len(retained) == 0 and len(leftOh) == enzyme.overhangLength and len(rightOhTop) == enzyme.overhangLength
        roleScore, scoreDesc = _scoreDigestFragmentRole(frag.revision, spec.role)
        if isReactive:
            reactiveIndices.append(idx)
        else:
            wasteLengths.append(len(frag.revision))
        candidates.append(GoldenGateFragmentCandidate(
            index=idx,
            lengthBp=len(frag.revision),
            isReactive=isReactive,
            leftOverhang=leftOh,
            rightOverhang=rightOhTop,
            retainedMotifCount=len(retained),
            roleScore=roleScore,
            summary=f"Frag {idx + 1}: {len(frag.revision):,} bp ({'site-cleared' if isReactive else f'retains {len(retained)} motif(s)'}; {scoreDesc})",
        ))

    ambiguous: list[int] = []
    chosenIdx: int
    if spec.selectedFragmentIndex is not None:
        if not 0 <= spec.selectedFragmentIndex < len(digestResult.fragments):
            raise ValueError(
                f"{spec.label}: selectedFragmentIndex={spec.selectedFragmentIndex} is out of range (0..{len(digestResult.fragments) - 1})."
            )
        chosenIdx = spec.selectedFragmentIndex
    elif len(reactiveIndices) == 1:
        chosenIdx = reactiveIndices[0]
    elif len(reactiveIndices) > 1:
        scored = sorted(
            reactiveIndices,
            key=lambda i: (-candidates[i].roleScore, -candidates[i].lengthBp, i),
        )
        topScore = candidates[scored[0]].roleScore
        tiedTop = [i for i in scored if candidates[i].roleScore == topScore]
        # Disambiguate strictly by biological landmarks (origin/marker) rather than silently trusting length on unannotated/tied donors!
        if len(tiedTop) > 1 or topScore <= 0:
            ambiguous = list(reactiveIndices)
        chosenIdx = scored[0]
    else:
        # All fragments retained an enzyme motif (e.g. single site or uncut internal motif).
        chosenIdx = max(range(len(candidates)), key=lambda i: (candidates[i].roleScore, candidates[i].lengthBp))

    chosenFrag = digestResult.fragments[chosenIdx]
    return {
        "digestResult": digestResult,
        "fragments": digestResult.fragments,
        "candidates": tuple(candidates),
        "chosenIdx": chosenIdx,
        "chosenFrag": chosenFrag,
        "ambiguous": tuple(ambiguous),
        "wasteLengths": tuple(wasteLengths),
        "methWarnings": tuple(dict.fromkeys(methWarns)),
        "methErrors": tuple(dict.fromkeys(methErrors)),
    }


def _computeBodySliceAfterOverhangFusion(
    payload: str,
    leftOverhang: str,
    rightOverhang: str,
    leftFusionMode: GoldenGateOverhangFusionMode,
    rightFusionMode: GoldenGateOverhangFusionMode,
) -> tuple[str, str, str]:
    """Return (bodySequence, resolvedLeftMode, resolvedRightMode) handling AATG/ATG without greedy truncation."""
    k = len(leftOverhang)
    work = payload
    resolvedLeft = leftFusionMode
    resolvedRight = rightFusionMode

    if not leftOverhang:
        resolvedLeft = "scarless"
    elif leftFusionMode == "scarless" or (
        leftFusionMode == "auto" and len(work) > k and work[:k] == leftOverhang
    ):
        if work.startswith(leftOverhang):
            work = work[k:]
            resolvedLeft = "scarless"
        else:
            resolvedLeft = "prepend"
    elif (
        leftFusionMode == "start_codon_aatg"
        or (leftFusionMode == "auto" and leftOverhang in ("AATG", "TATG") and work.startswith("ATG"))
    ) and leftOverhang.endswith("ATG") and work.startswith("ATG"):
        work = work[3:]
        resolvedLeft = "start_codon_aatg"
    else:
        resolvedLeft = "prepend"

    if not rightOverhang:
        resolvedRight = "scarless"
    elif rightFusionMode == "scarless" or (
        rightFusionMode == "auto" and len(work) > len(rightOverhang) and work[-len(rightOverhang):] == rightOverhang
    ):
        if work.endswith(rightOverhang):
            work = work[:-len(rightOverhang)]
            resolvedRight = "scarless"
        else:
            resolvedRight = "prepend"
    else:
        resolvedRight = "prepend"

    return work, resolvedLeft, resolvedRight


def _buildOligoDuplexRevision(
    spec: GoldenGatePartSpec,
    payloadRev: SequenceRevision,
    leftOh: str,
    rightOh: str,
    *,
    leftPhos: bool,
    rightPhos: bool,
) -> tuple[SequenceRevision, str, str]:
    """Construct physical 5'-staggered SequenceRevision + top/bottom ssDNA oligos for an annealed duplex."""
    coreSeq = payloadRev.sequence.upper()
    if len(coreSeq) > MAX_OLIGO_DUPLEX_PAYLOAD_BP:
        raise ValueError(
            f"{spec.label}: annealed oligo duplex payload ({len(coreSeq)} bp) exceeds {MAX_OLIGO_DUPLEX_PAYLOAD_BP} bp maximum; "
            "use dsdna_synthesis or pcr mode."
        )
    refSeq = f"{leftOh}{coreSeq}{rightOh}"
    kLeft = len(leftOh)
    fwdSpan = FragmentSpan(0, kLeft + len(coreSeq))
    revSpan = FragmentSpan(kLeft, len(refSeq))
    leftEnd = (
        FragmentEnd("5-prime-overhang", leftOh, 1, "phosphate" if leftPhos else "hydroxyl", "hydroxyl")
        if leftOh
        else FragmentEnd("blunt", "", None, "phosphate" if leftPhos else "hydroxyl", "hydroxyl")
    )
    rightEnd = (
        FragmentEnd(
            "5-prime-overhang",
            reverseComplementBases(rightOh, "DNA"),
            -1,
            "phosphate" if rightPhos else "hydroxyl",
            "hydroxyl",
        )
        if rightOh
        else FragmentEnd("blunt", "", None, "phosphate" if rightPhos else "hydroxyl", "hydroxyl")
    )
    geom = DuplexGeometry(fwdSpan, revSpan, leftEnd, rightEnd)
    cleanName = sanitizeDisplayName(spec.label, "OligoDuplex")
    recId = sanitizeAsciiRecordIdentifier(cleanName, "oligo", maxLength=24)
    rec = SeqRecord(
        Seq(refSeq),
        id=recId,
        name=cleanName,
        annotations={"molecule_type": "DNA", "topology": "linear"},
    )
    # Shift any user annotations by kLeft into refSeq coordinates.
    from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
    for feat in payloadRev.features:
        shifted = [
            SimpleLocation(int(p.start) + kLeft, int(p.end) + kLeft, strand=p.strand)
            for p in feat.parts
            if p.start is not None and p.end is not None
        ]
        if shifted:
            loc = shifted[0] if len(shifted) == 1 else CompoundLocation(shifted, operator="join")
            rec.features.append(SeqFeature(loc, type=feat.type, qualifiers={k: list(v) for k, v in feat.qualifiers}))

    duplexRev = SequenceRevision.fromSeqRecord(rec, moleculeType="DNA", duplexGeometry=geom)
    topOligo = f"{leftOh}{coreSeq}"
    bottomOligo = f"{reverseComplementBases(rightOh, 'DNA')}{reverseComplementBases(coreSeq, 'DNA')}"
    return duplexRev, topOligo, bottomOligo


def _orientedCandidateOverhangs(cand: GoldenGateFragmentCandidate, reverse: bool) -> tuple[str, str]:
    """Return physical 5' overhangs (left5to3, right5to3) in forward (+1) or 180-deg rotated (-1) orientation."""
    leftOh = cand.leftOverhang.upper()
    rightOh = cand.rightOverhang.upper()
    if not reverse:
        return leftOh, rightOh
    rotatedLeft = reverseComplementBases(rightOh, "DNA") if rightOh else ""
    rotatedRight = reverseComplementBases(leftOh, "DNA") if leftOh else ""
    return rotatedLeft, rotatedRight


def _localWindowContainsForbidden(
    sequence: str,
    pos: int,
    altBase: str,
    forbidden: Sequence[str],
    *,
    circular: bool,
) -> bool:
    """Check whether mutating `sequence[pos] = altBase` leaves/creates any forbidden motif near `pos`."""
    seqChars = list(sequence.upper())
    seqChars[pos] = altBase
    mutSeq = "".join(seqChars)
    seqLen = len(mutSeq)
    if not circular or seqLen <= 17:
        if circular:
            doubled = mutSeq + mutSeq
            return any(m in doubled for m in forbidden)
        localWin = mutSeq[max(0, pos - 8) : min(seqLen, pos + 9)]
        return any(m in localWin for m in forbidden)
    doubled = mutSeq + mutSeq
    start = pos - 8 + seqLen
    end = pos + 9 + seqLen
    localWin = doubled[start:end]
    return any(m in localWin for m in forbidden)


def _buildSubstrateRevisionWithCaps(
    label: str,
    fullAmpliconOrBlockSeq: str,
    innerPayloadRev: SequenceRevision | None,
    payloadOffset: int,
    payloadLen: int,
) -> SequenceRevision:
    """Wrap an amplicon or synthetic block in a linear SequenceRevision so digestRestriction cuts it cleanly."""
    cleanName = sanitizeDisplayName(label, "Substrate")
    recId = sanitizeAsciiRecordIdentifier(cleanName, "sub", maxLength=24)
    rec = SeqRecord(
        Seq(fullAmpliconOrBlockSeq),
        id=recId,
        name=cleanName,
        annotations={"molecule_type": "DNA", "topology": "linear"},
    )
    if innerPayloadRev is not None and payloadLen > 0:
        from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
        for feat in innerPayloadRev.features:
            locs = []
            for p in feat.parts:
                if p.start is None or p.end is None:
                    continue
                s = max(0, min(payloadLen, int(p.start))) + payloadOffset
                e = max(0, min(payloadLen, int(p.end))) + payloadOffset
                if s < e:
                    locs.append(SimpleLocation(s, e, strand=p.strand))
            if locs:
                loc = locs[0] if len(locs) == 1 else CompoundLocation(locs, operator="join")
                rec.features.append(SeqFeature(loc, type=feat.type, qualifiers={k: list(v) for k, v in feat.qualifiers}))
    return SequenceRevision.fromSeqRecord(rec, moleculeType="DNA")


def _coveringCdsFeatures(revision: SequenceRevision, siteStart: int, siteEnd: int, motifWraps: bool) -> list:
    """Return CDS features overlapping [siteStart, siteEnd) on `revision`."""
    seqLen = len(revision)
    if seqLen == 0:
        return []
    if not motifWraps:
        siteRange = range(siteStart, siteEnd)
    else:
        siteRange = tuple(range(siteStart, seqLen)) + tuple(range(0, siteEnd))
    siteSet = set(siteRange)
    covering = []
    for feat in revision.features:
        if feat.type != "CDS" or not feat.parts:
            continue
        if revision.hasUnverifiedFeatureTraversal(feat):
            covering.append(feat)
            continue
        featPositions: set[int] = set()
        for p in feat.parts:
            if p.start is None or p.end is None:
                continue
            featPositions.update(range(int(p.start), int(p.end)))
        if featPositions & siteSet:
            covering.append(feat)
    return covering


def _mapPositionInCds(feat, targetPos: int) -> tuple[int, int] | None:
    """Return (codingBaseIndex, strand) for genomic 0-based `targetPos` inside a single-frame CDS."""
    if not feat.parts:
        return None
    strands = {p.strand if p.strand in (1, -1) else feat.strand for p in feat.parts}
    if len(strands) != 1:
        return None
    strand = next(iter(strands))
    if strand not in (1, -1):
        return None
    codonStart = parseIntQualifier(feat, "codon_start", 1, validValues=(1, 2, 3))
    codingOffset = 0
    for part in feat.parts:
        if part.start is None or part.end is None:
            return None
        s, e = int(part.start), int(part.end)
        if s <= targetPos < e:
            rel = (targetPos - s) if strand == 1 else (e - 1 - targetPos)
            return (codingOffset + rel - (codonStart - 1)), strand
        codingOffset += (e - s)
    return None


def _translateCdsSequence(sequence: str, cdsFeat, codonStart: int, translTableId: int) -> str | None:
    """Translate a verified single-frame CDS using `codon_start` and `transl_table`."""
    if not cdsFeat.parts or any(p.start is None or p.end is None for p in cdsFeat.parts):
        return None
    coding = extractCodingBases(sequence, cdsFeat)[codonStart - 1 :]
    usableLen = (len(coding) // 3) * 3
    if usableLen <= 0:
        return None
    try:
        return str(Seq(coding[:usableLen]).translate(table=translTableId))
    except Exception:
        return None


def _enumerateSynonymousSingleEdits(
    payloadRev: SequenceRevision,
    sequence: str,
    hit: MotifOccurrence,
    cdsFeat,
    enzyme: TypeIisEnzymeSpec,
    secondarySpecs: Sequence[TypeIisEnzymeSpec],
) -> tuple[list[DomesticationBaseDiff], str | None]:
    """Enumerate strictly synonymous codon edits removing an internal Type IIS site without side effects."""
    if cdsFeat.operator not in (None, "join"):
        return [], (
            f"Automatic codon domestication blocked: unsupported compound operator {cdsFeat.operator!r} "
            f"on {cdsFeat.displayLabel}."
        )
    if any(p.start is None or p.end is None for p in cdsFeat.parts):
        return [], (
            f"Automatic codon domestication blocked: uncertain or remote location parts on {cdsFeat.displayLabel}."
        )
    rawCodonStart = [v.strip() for v in cdsFeat.qualifierValues("codon_start")]
    if len(rawCodonStart) > 1:
        return [], (
            f"Automatic codon domestication blocked: conflicting /codon_start qualifiers "
            f"({rawCodonStart!r}) on {cdsFeat.displayLabel}."
        )
    if rawCodonStart:
        if not rawCodonStart[0]:
            return [], f"Automatic codon domestication blocked: blank /codon_start on {cdsFeat.displayLabel}."
        try:
            csVal = int(rawCodonStart[0])
        except ValueError:
            return [], f"Automatic codon domestication blocked: invalid /codon_start={rawCodonStart[0]!r} on {cdsFeat.displayLabel}."
        if csVal not in (1, 2, 3):
            return [], f"Automatic codon domestication blocked: unsupported /codon_start={csVal} on {cdsFeat.displayLabel}."
    else:
        totalSpanBp = sum(
            int(p.end) - int(p.start)
            for p in cdsFeat.parts
            if p.start is not None and p.end is not None
        )
        hasPartialOrUnverified = payloadRev.hasUnverifiedFeatureTraversal(cdsFeat) or any(
            not p.isSelectable for p in cdsFeat.parts
        )
        if hasPartialOrUnverified or totalSpanBp % 3 != 0:
            return [], (
                f"Automatic codon domestication blocked: partial/truncated CDS {cdsFeat.displayLabel} "
                f"({totalSpanBp} bp) lacks explicit /codon_start phase qualifier."
            )

    seqLen = len(sequence)
    if seqLen == 0:
        return [], "Empty sequence."
    if cdsFeat.strand not in (1, -1) and all(p.strand not in (1, -1) for p in cdsFeat.parts):
        return [], f"Automatic codon domestication blocked: ambiguous strand on CDS {cdsFeat.displayLabel}."

    translTableId = parseIntQualifier(cdsFeat, "transl_table", 11)
    table = CodonTable.unambiguous_dna_by_id.get(translTableId)
    if table is None:
        return [], (
            f"Automatic codon domestication blocked: unsupported /transl_table={translTableId} on {cdsFeat.displayLabel}."
        )
    forwardTable = table.forward_table
    stopCodons = set(table.stop_codons)
    startCodons = set(table.start_codons)
    cs = parseIntQualifier(cdsFeat, "codon_start", 1, validValues=(1, 2, 3))
    seqUpper = sequence.upper()
    origTranslation = _translateCdsSequence(seqUpper, cdsFeat, cs, translTableId)
    if origTranslation is None:
        return [], f"Automatic codon domestication blocked: unable to verify CDS translation on {cdsFeat.displayLabel}."

    forbidden = [enzyme.recognitionMotif, reverseComplementBases(enzyme.recognitionMotif, "DNA")]
    for sec in secondarySpecs:
        forbidden.append(sec.recognitionMotif)
        forbidden.append(reverseComplementBases(sec.recognitionMotif, "DNA"))

    positions = (
        list(range(hit.start, hit.end))
        if not hit.wrapsOrigin
        else (list(range(hit.start, seqLen)) + list(range(0, hit.end)))
    )
    seqChars = list(seqUpper)
    edits: list[DomesticationBaseDiff] = []
    isCircularPayload = payloadRev.topology == "circular"

    for pos in positions:
        mapped = _mapPositionInCds(cdsFeat, pos)
        if mapped is None:
            return [], f"Automatic codon domestication blocked: discontinuous/ambiguous reading frame on {cdsFeat.displayLabel}."
        codingIdx, strand = mapped
        if codingIdx < 0:
            continue
        codonBaseIdx = codingIdx % 3
        # Reconstruct genomic positions of the 3 bases in this codon (supporting contiguous CDS parts).
        codonPosMap: dict[int, int] = {}
        codonStartCoding = codingIdx - codonBaseIdx
        codonOffset = 0
        targetBaseIndices = {codonStartCoding: 0, codonStartCoding + 1: 1, codonStartCoding + 2: 2}
        for part in cdsFeat.parts:
            assert part.start is not None and part.end is not None
            s, e = int(part.start), int(part.end)
            pLen = e - s
            for local in range(pLen):
                cPos = (codonOffset + local) - (cs - 1)
                if cPos in targetBaseIndices:
                    gPos = (s + local) if strand == 1 else (e - 1 - local)
                    codonPosMap[targetBaseIndices[cPos]] = gPos
            codonOffset += pLen
        if len(codonPosMap) != 3:
            continue

        origCodon = "".join(
            seqChars[codonPosMap[k]]
            if strand == 1
            else reverseComplementBases(seqChars[codonPosMap[k]], "DNA")
            for k in (0, 1, 2)
        )
        if origCodon in stopCodons:
            origAa = "*"
        elif origCodon in forwardTable:
            origAa = forwardTable[origCodon]
        else:
            continue
        origCodingBase = origCodon[codonBaseIdx]

        for altCodingBase in ("A", "C", "G", "T"):
            if altCodingBase == origCodingBase:
                continue
            candCodon = origCodon[:codonBaseIdx] + altCodingBase + origCodon[codonBaseIdx + 1 :]
            candAa = "*" if candCodon in stopCodons else forwardTable.get(candCodon)
            if candAa != origAa or candAa is None:
                continue
            if codonStartCoding == 0 and origCodon in startCodons and candCodon not in startCodons:
                continue
            altGenomicBase = altCodingBase if strand == 1 else reverseComplementBases(altCodingBase, "DNA")
            # Test local window for removal of target motif and zero newly created Type IIS motifs.
            if _localWindowContainsForbidden(
                seqUpper, pos, altGenomicBase, forbidden, circular=(isCircularPayload or hit.wrapsOrigin),
            ):
                continue
            mutSeq = seqUpper[:pos] + altGenomicBase + seqUpper[pos + 1 :]
            if _translateCdsSequence(mutSeq, cdsFeat, cs, translTableId) != origTranslation:
                continue
            edits.append(DomesticationBaseDiff(
                position0=pos,
                originalBase=seqChars[pos],
                domesticatedBase=altGenomicBase,
                codonBefore=origCodon,
                codonAfter=candCodon,
                aminoAcid=origAa,
                featureLabel=cdsFeat.displayLabel,
                note=f"Synonymous codon domestication (AA sequence preserved; expression effects unassessed): {origCodon}->{candCodon} ({origAa})",
            ))

    if not edits:
        return [], (
            f"No single-base synonymous codon edit within {cdsFeat.displayLabel} eliminates {enzyme.displayName} "
            "without introducing another screened Type IIS site."
        )
    return edits, None


def _singleDomesticationEdit(
    payloadRev: SequenceRevision,
    payloadSeq: str,
    hit: MotifOccurrence,
    enzyme: TypeIisEnzymeSpec,
    secondaryEnzymes: Sequence[TypeIisEnzymeSpec],
) -> tuple[list[DomesticationBaseDiff], str, str | None]:
    """Enumerate valid synonymous or non-coding single-base edits for one internal Type IIS motif."""
    coveringCds = _coveringCdsFeatures(payloadRev, hit.start, hit.end, hit.wrapsOrigin)
    if len(coveringCds) > 1:
        labels = ", ".join(f.displayLabel for f in coveringCds)
        return [], "", (
            f"Automatic codon domestication blocked: overlapping CDS reading frames ({labels}) cover "
            f"{enzyme.displayName} site at {hit.start + 1}..{hit.end}."
        )

    seqUpper = payloadSeq.upper()
    if len(coveringCds) == 1:
        cds = coveringCds[0]
        edits, blockReason = _enumerateSynonymousSingleEdits(payloadRev, seqUpper, hit, cds, enzyme, secondaryEnzymes)
        if blockReason is not None:
            return [], "", blockReason
        return edits, "Synonymous codon domestication (AA sequence preserved; expression effects unassessed)", None

    # Intergenic / non-coding region: propose single-base point edit with clear regulatory warning if overlapping promoter/ori.
    disclosureLabel = "Non-coding point substitution (outside CDS; verify regulatory elements)"
    forbidden = [enzyme.recognitionMotif, reverseComplementBases(enzyme.recognitionMotif, "DNA")]
    for sec in secondaryEnzymes:
        forbidden.extend((sec.recognitionMotif, reverseComplementBases(sec.recognitionMotif, "DNA")))
    ncPositions = (
        list(range(hit.start, hit.end))
        if not hit.wrapsOrigin
        else (list(range(hit.start, len(seqUpper))) + list(range(0, hit.end)))
    )
    isCircularPayload = payloadRev.topology == "circular"
    edits: list[DomesticationBaseDiff] = []
    for pos in ncPositions:
        orig = seqUpper[pos]
        for alt in ("A", "C", "G", "T"):
            if alt == orig:
                continue
            if _localWindowContainsForbidden(
                seqUpper, pos, alt, forbidden, circular=(isCircularPayload or hit.wrapsOrigin),
            ):
                continue
            edits.append(DomesticationBaseDiff(
                position0=pos,
                originalBase=orig,
                domesticatedBase=alt,
                codonBefore=None,
                codonAfter=None,
                aminoAcid=None,
                featureLabel=None,
                note=f"Non-coding base change pos {pos + 1} ({orig}->{alt})",
            ))
    if not edits:
        return [], "", f"Unable to remove non-coding {enzyme.displayName} motif without creating a new site."
    return edits, disclosureLabel, None


def proposeDomesticationRemedies(
    spec: GoldenGatePartSpec,
    payloadRev: SequenceRevision,
    payloadSeq: str,
    hit: MotifOccurrence,
    enzyme: TypeIisEnzymeSpec,
    *,
    existingOverhangs: Iterable[str] = (),
    secondaryEnzymes: Sequence[TypeIisEnzymeSpec] = (),
    leftOverhang: str = "",
    rightOverhang: str = "",
    ligaseCatalogue: LigaseFidelityCatalogue | None = None,
    additionalHits: Sequence[MotifOccurrence] = (),
) -> tuple[tuple[DomesticationRemedyOption, ...], str | None]:
    """Propose non-mutating PCR sub-amplicon split and domesticated synthetic dsDNA block remedies."""
    seqUpper = payloadSeq.upper()
    k = enzyme.overhangLength
    edits, disclosureLabel, blockReason = _singleDomesticationEdit(
        payloadRev, seqUpper, hit, enzyme, secondaryEnzymes,
    )
    if blockReason is not None:
        return (), blockReason

    # Option 1: PCR sub-amplicon split placing the mutated base inside BOTH primers' junction overhang!
    remedies: list[DomesticationRemedyOption] = []
    existingSet = {oh.upper() for oh in existingOverhangs if oh}
    for oh in existingOverhangs:
        if oh:
            existingSet.add(reverseComplementBases(oh.upper(), "DNA"))

    bestSplit: tuple[float, DomesticationBaseDiff, str, int, float | None] | None = None
    for diff in edits:
        mutSeq = seqUpper[: diff.position0] + diff.domesticatedBase + seqUpper[diff.position0 + 1 :]
        # Every k-bp window containing diff.position0 guarantees the mutated base is inside the split junction overhang
        # AND both sub-amplicon PCR primers physically encode the domesticated base right in their 5' overhangs!
        wMin = max(18, diff.position0 - (k - 1))
        wMax = min(len(mutSeq) - k - 18, diff.position0)
        for wStart in range(wMin, wMax + 1):
            splitOh = mutSeq[wStart : wStart + k]
            if len(splitOh) != k or set(splitOh) - DEFINITE_DNA_BASES:
                continue
            if splitOh == reverseComplementBases(splitOh, "DNA"):
                continue
            if splitOh in existingSet or reverseComplementBases(splitOh, "DNA") in existingSet:
                continue
            # Rank candidate split overhang using Pryor 2020 when available.
            _, predF = selectOptimalOverhang(
                tuple(existingOverhangs),
                enzyme.displayName,
                candidates=(splitOh,),
                catalogue=ligaseCatalogue,
            )
            score = -(predF if predF is not None else 0.5)
            if bestSplit is None or score < bestSplit[0]:
                bestSplit = (score, diff, splitOh, wStart, predF)

    if bestSplit is not None and spec.mode in ("pcr", "digested_plasmid_or_fragment", "dsdna_synthesis"):
        _, splitDiff, splitOh, wStart, predF = bestSplit
        if spec.revision is not None and not spec.inlineSequence.strip():
            s1, e1 = _mapPayloadSubspanToSource(spec, len(seqUpper), 0, wStart)
            s2, e2 = _mapPayloadSubspanToSource(spec, len(seqUpper), wStart + k, len(seqUpper))
            revLeft: SequenceRevision = spec.revision
            revRight: SequenceRevision = spec.revision
            rcFlag = spec.reverseComplement
        else:
            revLeft = sliceRevisionWithFeatures(
                payloadRev,
                0,
                wStart,
                circular=False,
                label=f"{spec.label}_dom1",
                partialValue="pcr",
            )
            revRight = sliceRevisionWithFeatures(
                payloadRev,
                wStart + k,
                len(seqUpper),
                circular=False,
                label=f"{spec.label}_dom2",
                partialValue="pcr",
            )
            s1, e1 = 0, len(revLeft)
            s2, e2 = 0, len(revRight)
            rcFlag = False
        part1 = GoldenGatePartSpec(
            partId=f"{spec.partId}_dom1",
            role=spec.role,
            mode="pcr",
            label=f"{spec.label} (Domesticated 1/2)",
            revision=revLeft,
            start=s1,
            end=e1,
            reverseComplement=rcFlag,
            leftOverhangOverride=leftOverhang,
            rightOverhangOverride=splitOh,
            leftFusionMode=spec.leftFusionMode,
            rightFusionMode="prepend",
            stockNgPerUl=spec.stockNgPerUl,
            molarRatioOverride=spec.molarRatioOverride,
        )
        part2 = GoldenGatePartSpec(
            partId=f"{spec.partId}_dom2",
            role="insert",
            mode="pcr",
            label=f"{spec.label} (Domesticated 2/2)",
            revision=revRight,
            start=s2,
            end=e2,
            reverseComplement=rcFlag,
            leftOverhangOverride=splitOh,
            rightOverhangOverride=rightOverhang,
            leftFusionMode="prepend",
            rightFusionMode=spec.rightFusionMode,
            stockNgPerUl=spec.stockNgPerUl,
            molarRatioOverride=spec.molarRatioOverride,
        )
        remedies.append(DomesticationRemedyOption(
            remedyKind="pcr_subamplicon_split",
            partId=spec.partId,
            partLabel=spec.label,
            siteStart0=hit.start,
            siteEnd0=hit.end,
            siteStrand=hit.strand,
            disclosureLabel=disclosureLabel,
            baseDiffs=(splitDiff,),
            splitOverhang=splitOh,
            splitFidelity=predF,
            splitSubParts=(part1, part2),
            syntheticBlockPart=None,
            summary=(
                f"Split {spec.label} at {hit.start + 1}..{hit.end} via 2 one-pot PCR sub-amplicons "
                f"joined by {splitOh} ({splitDiff.note})"
                + (f"; Pryor 2020 F≈{predF * 100:.1f}%" if predF is not None else "")
            ),
        ))

    # Option 2: Domesticated synthetic dsDNA gene block (combined across additionalHits when valid).
    blockDiff = bestSplit[1] if bestSplit is not None else edits[0]
    blockDiffs: list[DomesticationBaseDiff] = [blockDiff]
    blockPayload = seqUpper[: blockDiff.position0] + blockDiff.domesticatedBase + seqUpper[blockDiff.position0 + 1 :]
    blockCanCombine = True
    for extraHit in additionalHits:
        if extraHit.start == hit.start and extraHit.end == hit.end and extraHit.strand == hit.strand:
            continue
        extraEdits, _extraDesc, extraBlock = _singleDomesticationEdit(
            payloadRev, blockPayload, extraHit, enzyme, secondaryEnzymes,
        )
        if extraBlock is not None or not extraEdits:
            blockCanCombine = False
            break
        extraDiff = extraEdits[0]
        blockPayload = blockPayload[: extraDiff.position0] + extraDiff.domesticatedBase + blockPayload[extraDiff.position0 + 1 :]
        blockDiffs.append(extraDiff)
    if blockCanCombine:
        synthSpec = GoldenGatePartSpec(
            partId=f"{spec.partId}_synth",
            role=spec.role,
            mode="dsdna_synthesis",
            label=f"{spec.label} (Domesticated Gene Block)",
            revision=spec.revision,
            start=spec.start,
            end=spec.end,
            reverseComplement=spec.reverseComplement,
            inlineSequence=blockPayload,
            leftOverhangOverride=leftOverhang,
            rightOverhangOverride=rightOverhang,
            leftFusionMode=spec.leftFusionMode,
            rightFusionMode=spec.rightFusionMode,
            stockNgPerUl=spec.stockNgPerUl,
            molarRatioOverride=spec.molarRatioOverride,
        )
        siteCountNote = f" · {len(blockDiffs)} sites combined" if len(blockDiffs) > 1 else ""
        remedies.append(DomesticationRemedyOption(
            remedyKind="synthetic_dsdna_block",
            partId=spec.partId,
            partLabel=spec.label,
            siteStart0=hit.start,
            siteEnd0=hit.end,
            siteStrand=hit.strand,
            disclosureLabel=disclosureLabel,
            baseDiffs=tuple(blockDiffs),
            splitOverhang=None,
            splitFidelity=None,
            splitSubParts=(),
            syntheticBlockPart=synthSpec,
            summary=(
                f"Replace {spec.label} with a domesticated synthetic dsDNA block ({len(blockPayload):,} bp payload{siteCountNote}; {blockDiff.note})."
            ),
        ))

    return tuple(remedies), None


def applyDomesticationSplit(
    parts: Sequence[GoldenGatePartSpec],
    partId: str,
    remedy: DomesticationRemedyOption,
) -> tuple[GoldenGatePartSpec, ...]:
    """Return an updated non-mutating part list applying a chosen PCR split or synthetic block remedy."""
    updated: list[GoldenGatePartSpec] = []
    replaced = False
    for spec in parts:
        if spec.partId == partId and not replaced:
            replaced = True
            if remedy.remedyKind == "pcr_subamplicon_split" and remedy.splitSubParts:
                updated.extend(remedy.splitSubParts)
            elif remedy.remedyKind == "synthetic_dsdna_block" and remedy.syntheticBlockPart is not None:
                updated.append(remedy.syntheticBlockPart)
            else:
                raise ValueError(f"Unsupported or empty domestication remedy: {remedy.remedyKind!r}")
        else:
            updated.append(spec)
    if not replaced:
        raise KeyError(f"Part {partId!r} not found in assembly plan.")
    return tuple(updated)


def designGoldenGateAssembly(
    parts: Sequence[GoldenGatePartSpec],
    settings: GoldenGateDesignSettings | None = None,
    *,
    catalogue: RestrictionCatalogueReader | None = None,
    ligaseCatalogue: LigaseFidelityCatalogue | LigaseFidelitySnapshot | None = None,
    ligaseCataloguePath: str | None = None,
    operationId: str | None = None,
    createdAt: str | None = None,
    isCanceled: Callable[[], bool] | None = None,
) -> GoldenGateDesignResult:
    """Design primers/blocks/duplexes and simulate complete Golden Gate digestion, ligation, and verification."""
    if not parts:
        raise ValueError("Golden Gate assembly requires at least one part.")
    opts = settings if settings is not None else GoldenGateDesignSettings()
    opId = operationId or str(uuid4())
    timestamp = createdAt or datetime.now(timezone.utc).isoformat()

    ownedRestriction: RestrictionCatalogue | None = None
    activeRestriction = catalogue
    if activeRestriction is None:
        ownedRestriction = RestrictionCatalogue(DEFAULT_RESTRICTION_CATALOGUE_PATH)
        activeRestriction = ownedRestriction

    ownedLigase: LigaseFidelityCatalogue | None = None
    activeLigase = ligaseCatalogue
    if activeLigase is None:
        from openplasmid.operations.ligase_fidelity import tryOpenLigaseFidelityCatalogue
        ownedLigase, _ = tryOpenLigaseFidelityCatalogue(ligaseCataloguePath)
        activeLigase = ownedLigase

    try:
        enzyme = resolveTypeIisEnzyme(opts.enzymeName, activeRestriction)
        secondarySpecs: list[TypeIisEnzymeSpec] = []
        for secName in opts.screenSecondaryEnzymes:
            if secName.strip() and secName.strip().casefold() != enzyme.canonicalName.casefold():
                try:
                    secondarySpecs.append(resolveTypeIisEnzyme(secName, activeRestriction))
                except ValueError:
                    pass

        grammarStandard, grammarErr = _grammarOverhangDefaults(opts.grammarPreset, enzyme)
        blockingErrors: list[str] = []
        allWarnings: list[str] = []
        allNotes: list[str] = []
        if grammarErr:
            blockingErrors.append(grammarErr)

        partCount = len(parts)
        junctionCount = partCount if opts.circular else max(0, partCount - 1)
        backboneIndices = [i for i, spec in enumerate(parts) if spec.role == "backbone"]
        if not opts.circular and partCount < 2:
            blockingErrors.append("Linear Golden Gate assembly requires at least 2 parts.")
        if opts.circular:
            if len(backboneIndices) == 0:
                blockingErrors.append(
                    "Circular Golden Gate assembly requires a Backbone part; add a backbone or set one part's Role to Backbone."
                )
            elif len(backboneIndices) > 1:
                blockingErrors.append(
                    "Circular Golden Gate assembly allows only one Backbone part; set extra backbones to Insert."
                )

        # 1. Pre-resolve digested plasmid/fragment parts and extracted payloads.
        rawPayloads: list[tuple[SequenceRevision | None, str, dict[str, object] | None]] = []
        for spec in parts:
            if isCanceled is not None and isCanceled():
                raise InterruptedError("Golden Gate calculation canceled.")
            if spec.mode == "digested_plasmid_or_fragment":
                digestInfo = _preDigestPlasmidPart(spec, enzyme, activeRestriction)
                frag = digestInfo["chosenFrag"]  # type: ignore[assignment]
                rawPayloads.append((frag.revision, frag.revision.sequence.upper(), digestInfo))
            else:
                rev, seq = _extractPartPayloadSequence(spec)
                rawPayloads.append((rev, seq, None))

        partOrientations: list[Literal["forward", "reverse"]] = [
            "reverse" if (spec.mode == "digested_plasmid_or_fragment" and spec.reverseComplement) else "forward"
            for spec in parts
        ]

        # Auto-orient minus-strand entry plasmids / digested fragments when 180-deg rotation matches constrained neighbors.
        if junctionCount > 0:
            for idx, spec in enumerate(parts):
                info = rawPayloads[idx][2]
                if spec.mode != "digested_plasmid_or_fragment" or info is None or spec.role == "backbone" or spec.reverseComplement:
                    continue
                cands = info["candidates"]  # type: ignore[index]
                chosenIdx = int(info["chosenIdx"])  # type: ignore[index]
                cand = cands[chosenIdx]
                fLeft, fRight = _orientedCandidateOverhangs(cand, reverse=False)
                rLeft, rRight = _orientedCandidateOverhangs(cand, reverse=True)
                if (fLeft, fRight) == (rLeft, rRight):
                    continue

                expectedLeft = spec.leftOverhangOverride.strip().upper()
                if not expectedLeft and (idx > 0 or opts.circular):
                    leftNeighborIdx = (idx - 1) % partCount
                    leftNeighbor = parts[leftNeighborIdx]
                    expectedLeft = leftNeighbor.rightOverhangOverride.strip().upper()
                    nInfo = rawPayloads[leftNeighborIdx][2]
                    if not expectedLeft and nInfo is not None:
                        nCands = nInfo["candidates"]  # type: ignore[index]
                        nIdx = int(nInfo["chosenIdx"])  # type: ignore[index]
                        _, expectedLeft = _orientedCandidateOverhangs(nCands[nIdx], partOrientations[leftNeighborIdx] == "reverse")

                expectedRight = spec.rightOverhangOverride.strip().upper()
                if not expectedRight and (idx < partCount - 1 or opts.circular):
                    rightNeighborIdx = (idx + 1) % partCount
                    rightNeighbor = parts[rightNeighborIdx]
                    expectedRight = rightNeighbor.leftOverhangOverride.strip().upper()
                    nInfo = rawPayloads[rightNeighborIdx][2]
                    if not expectedRight and nInfo is not None:
                        nCands = nInfo["candidates"]  # type: ignore[index]
                        nIdx = int(nInfo["chosenIdx"])  # type: ignore[index]
                        expectedRight, _ = _orientedCandidateOverhangs(nCands[nIdx], partOrientations[rightNeighborIdx] == "reverse")

                fMatches = int(bool(expectedLeft and fLeft == expectedLeft)) + int(bool(expectedRight and fRight == expectedRight))
                rMatches = int(bool(expectedLeft and rLeft == expectedLeft)) + int(bool(expectedRight and rRight == expectedRight))
                fMismatches = int(bool(expectedLeft and fLeft != expectedLeft)) + int(bool(expectedRight and fRight != expectedRight))
                rMismatches = int(bool(expectedLeft and rLeft != expectedLeft)) + int(bool(expectedRight and rRight != expectedRight))
                if (rMismatches == 0 and rMatches > fMatches) or (rMismatches < fMismatches and rMatches >= fMatches):
                    partOrientations[idx] = "reverse"
                    allNotes.append(
                        f"Auto-oriented digested fragment {spec.label} (reverse strand) to match adjacent junction overhang."
                    )

        # 2. Resolve overhangs for every junction 0 .. junctionCount-1.
        #    Junction j connects right(part[j]) -> left(part[(j + 1) % partCount]).
        k = enzyme.overhangLength
        assignedJunctionOh: list[str | None] = [None] * junctionCount
        usedOhAndRc: set[str] = set()

        def _claimOverhang(oh: str) -> str:
            clean = oh.strip().upper()
            usedOhAndRc.add(clean)
            usedOhAndRc.add(reverseComplementBases(clean, "DNA"))
            return clean

        # First honor explicit user overrides and fixed overhangs from pre-digested plasmids.
        for j in range(junctionCount):
            leftIdx = j
            rightIdx = (j + 1) % partCount
            leftPart = parts[leftIdx]
            rightPart = parts[rightIdx]
            leftInfo = rawPayloads[leftIdx][2]
            rightInfo = rawPayloads[rightIdx][2]

            candLeftSide = leftPart.rightOverhangOverride.strip().upper()
            candRightSide = rightPart.leftOverhangOverride.strip().upper()

            if not candLeftSide and leftInfo is not None:
                cands = leftInfo["candidates"]  # type: ignore[index]
                chosenIdx = int(leftInfo["chosenIdx"])  # type: ignore[index]
                _, candLeftSide = _orientedCandidateOverhangs(cands[chosenIdx], partOrientations[leftIdx] == "reverse")
            if not candRightSide and rightInfo is not None:
                cands = rightInfo["candidates"]  # type: ignore[index]
                chosenIdx = int(rightInfo["chosenIdx"])  # type: ignore[index]
                candRightSide, _ = _orientedCandidateOverhangs(cands[chosenIdx], partOrientations[rightIdx] == "reverse")

            if candLeftSide and candRightSide and candLeftSide != candRightSide:
                blockingErrors.append(
                    f"Junction J{j + 1} ({leftPart.label} → {rightPart.label}) overhang mismatch: "
                    f"left provides {candLeftSide} while right expects {candRightSide}."
                )
                assignedJunctionOh[j] = _claimOverhang(candLeftSide)
            elif candLeftSide:
                assignedJunctionOh[j] = _claimOverhang(candLeftSide)
            elif candRightSide:
                assignedJunctionOh[j] = _claimOverhang(candRightSide)

        # Fill remaining unassigned junctions according to grammar preset or scarless/Pryor optimization.
        grammarCandidates = _canonicalGrammarCandidates(
            opts.grammarPreset,
            grammarStandard,
            assignedJunctionOh,
            junctionCount=junctionCount,
            circular=opts.circular,
        )
        grammarIdx = 0
        for j in range(junctionCount):
            if assignedJunctionOh[j] is not None:
                continue
            leftPart = parts[j]
            rightPart = parts[(j + 1) % partCount]
            rightSeq = rawPayloads[(j + 1) % partCount][1]
            leftSeq = rawPayloads[j][1]

            chosen: str | None = None
            if grammarCandidates:
                while grammarIdx < len(grammarCandidates):
                    cand = grammarCandidates[grammarIdx]
                    grammarIdx += 1
                    if cand not in usedOhAndRc:
                        chosen = cand
                        break
            else:
                # Free-form scarless: prefer clean first k bases of right part (or last k bases of left part) if non-palindromic & non-colliding.
                if rightPart.mode in ("pcr", "dsdna_synthesis") and len(rightSeq) > k + 18:
                    seamCand = rightSeq[:k]
                    if (
                        len(seamCand) == k
                        and set(seamCand) <= DEFINITE_DNA_BASES
                        and seamCand != reverseComplementBases(seamCand, "DNA")
                        and seamCand not in usedOhAndRc
                    ):
                        chosen = seamCand
                if chosen is None and leftPart.mode in ("pcr", "dsdna_synthesis") and len(leftSeq) > k + 18:
                    seamCand = leftSeq[-k:]
                    if (
                        len(seamCand) == k
                        and set(seamCand) <= DEFINITE_DNA_BASES
                        and seamCand != reverseComplementBases(seamCand, "DNA")
                        and seamCand not in usedOhAndRc
                    ):
                        chosen = seamCand

            if chosen is None:
                chosen, _ = selectOptimalOverhang(
                    [oh for oh in assignedJunctionOh if oh],
                    enzyme.displayName,
                    catalogue=activeLigase,
                )
            assignedJunctionOh[j] = _claimOverhang(chosen)

        # Resolve per-part (leftOh, rightOh).
        partOverhangs: list[tuple[str, str]] = []
        for idx in range(partCount):
            spec = parts[idx]
            info = rawPayloads[idx][2]
            if opts.circular:
                lOh = assignedJunctionOh[(idx - 1) % partCount] or ""
                rOh = assignedJunctionOh[idx] or ""
            else:
                if info is not None:
                    cands = info["candidates"]  # type: ignore[index]
                    cIdx = int(info["chosenIdx"])  # type: ignore[index]
                    defaultLeft, defaultRight = _orientedCandidateOverhangs(
                        cands[cIdx],
                        partOrientations[idx] == "reverse",
                    )
                else:
                    defaultLeft = (assignedJunctionOh[idx - 1] or "") if idx > 0 else ""
                    defaultRight = (assignedJunctionOh[idx] or "") if idx < junctionCount else ""
                lOh = spec.leftOverhangOverride.strip().upper() or defaultLeft
                rOh = spec.rightOverhangOverride.strip().upper() or defaultRight
            partOverhangs.append((lOh, rOh))

        # Prevent silent 4-bp deletion when both adjacent ends would absorb the same auto-fusion overhang.
        effectiveLeftModes = [spec.leftFusionMode for spec in parts]
        effectiveRightModes = [spec.rightFusionMode for spec in parts]
        for j in range(junctionCount):
            lIdx = j
            rIdx = (j + 1) % partCount
            oh = assignedJunctionOh[j] or ""
            if oh and parts[lIdx].mode in ("pcr", "dsdna_synthesis") and parts[rIdx].mode in ("pcr", "dsdna_synthesis"):
                lSeq = rawPayloads[lIdx][1]
                rSeq = rawPayloads[rIdx][1]
                leftWouldAbsorb = (effectiveRightModes[lIdx] == "auto" and len(lSeq) > len(oh) and lSeq.endswith(oh))
                rightWouldAbsorb = (effectiveLeftModes[rIdx] == "auto" and len(rSeq) > len(oh) and rSeq.startswith(oh))
                if leftWouldAbsorb and rightWouldAbsorb:
                    effectiveRightModes[lIdx] = "prepend"

        # Validate overhang lengths on every synthesized/digested junction end.
        for idx, spec in enumerate(parts):
            lOh, rOh = partOverhangs[idx]
            if (idx > 0 or opts.circular) and len(lOh) != k and spec.mode != "digested_plasmid_or_fragment":
                blockingErrors.append(f"{spec.label}: left overhang {lOh!r} must be {k} bp for {enzyme.displayName}.")
            if (idx < partCount - 1 or opts.circular) and len(rOh) != k and spec.mode != "digested_plasmid_or_fragment":
                blockingErrors.append(f"{spec.label}: right overhang {rOh!r} must be {k} bp for {enzyme.displayName}.")

        # Determine oligo duplex phosphorylation (auto-enable /5Phos/ on adjacent oligo_duplex junctions!).
        leftPhosFlags: list[bool] = [True] * partCount
        rightPhosFlags: list[bool] = [True] * partCount
        for idx, spec in enumerate(parts):
            if spec.mode != "oligo_duplex":
                continue
            lOpt = spec.fivePrimePhosphorylated
            if lOpt == "required":
                leftPhosFlags[idx] = True
                rightPhosFlags[idx] = True
            elif lOpt == "none":
                leftPhosFlags[idx] = False
                rightPhosFlags[idx] = False
            else:
                leftPhosFlags[idx] = False
                rightPhosFlags[idx] = False

        if junctionCount > 0:
            for j in range(junctionCount):
                lIdx = j
                rIdx = (j + 1) % partCount
                lSpec = parts[lIdx]
                rSpec = parts[rIdx]
                if not rightPhosFlags[lIdx] and not leftPhosFlags[rIdx]:
                    if opts.autoPhosphorylateAdjacentOligos and (
                        lSpec.fivePrimePhosphorylated == "auto" or rSpec.fivePrimePhosphorylated == "auto"
                    ):
                        if rSpec.fivePrimePhosphorylated == "auto":
                            leftPhosFlags[rIdx] = True
                            allNotes.append(
                                f"Auto-enabled 5' /5Phos/ on {rSpec.label} (top strand) to prevent dual-5'-OH nick at J{j + 1}."
                            )
                        else:
                            rightPhosFlags[lIdx] = True
                            allNotes.append(
                                f"Auto-enabled 5' /5Phos/ on {lSpec.label} (bottom strand) to prevent dual-5'-OH nick at J{j + 1}."
                            )
                    else:
                        blockingErrors.append(
                            f"J{j + 1} ({lSpec.label} → {rSpec.label}): adjacent unphosphorylated oligo duplexes create "
                            "an unligatable dual-5'-OH gap; enable /5Phos/ phosphorylation."
                        )

        # 3. Prepare fragments, primers/blocks/duplexes, and simulate in-silico digestRestriction per part.
        preparedParts: list[GoldenGatePreparedPart] = []
        reactiveRevisions: list[SequenceRevision] = []
        assemblyInputs: list[AssemblyInputSpec] = []
        allOrderItems: list[GoldenGateOrderItem] = []
        deferredPayloadFeatures: list[tuple[int, SequenceRevision, str, str]] = []

        for idx, spec in enumerate(parts):
            payloadRev, payloadSeq, digestInfo = rawPayloads[idx]
            lOh, rOh = partOverhangs[idx]
            partWarns: list[str] = []
            partOrders: list[GoldenGateOrderItem] = []
            internalDiags: list[InternalSiteDiagnostic] = []
            methWarns: list[str] = []

            # Build/digest substrate depending on part mode.
            if spec.mode == "digested_plasmid_or_fragment":
                assert digestInfo is not None
                chosenFrag = digestInfo["chosenFrag"]  # type: ignore[assignment]
                cands = digestInfo["candidates"]  # type: ignore[assignment]
                ambiguous = tuple(digestInfo["ambiguous"])  # type: ignore[assignment]
                wasteLengths = tuple(digestInfo["wasteLengths"])  # type: ignore[assignment]
                chosenIdx = int(digestInfo["chosenIdx"])  # type: ignore[assignment]
                methWarns.extend(digestInfo["methWarnings"])  # type: ignore[arg-type]
                for mErr in digestInfo["methErrors"]:  # type: ignore[attr-defined]
                    blockingErrors.append(str(mErr))
                if ambiguous:
                    blockingErrors.append(
                        f"{spec.label}: multiple site-cleared digest fragments exist ({', '.join(f'Frag {i + 1}' for i in ambiguous)}); "
                        "select the intended reactive fragment explicitly."
                    )
                if not cands[chosenIdx].isReactive:
                    blockingErrors.append(
                        f"{spec.label}: selected digest fragment ({cands[chosenIdx].lengthBp:,} bp) still retains "
                        f"{cands[chosenIdx].retainedMotifCount} active {enzyme.displayName} motif(s)."
                    )
                reactiveRev = chosenFrag.revision
                substrateLen = len(spec.revision) if spec.revision is not None else len(reactiveRev)
                payloadLen = len(reactiveRev)

            elif spec.mode == "oligo_duplex":
                assert payloadRev is not None
                reactiveRev, topOligo, bottomOligo = _buildOligoDuplexRevision(
                    spec,
                    payloadRev,
                    lOh,
                    rOh,
                    leftPhos=leftPhosFlags[idx],
                    rightPhos=rightPhosFlags[idx],
                )
                substrateLen = len(reactiveRev)
                payloadLen = len(payloadSeq)
                cands = (
                    GoldenGateFragmentCandidate(
                        index=0,
                        lengthBp=len(reactiveRev),
                        isReactive=True,
                        leftOverhang=lOh,
                        rightOverhang=rOh,
                        retainedMotifCount=0,
                        roleScore=2,
                        summary=f"Annealed oligo duplex ({payloadLen} bp core, {lOh}/{rOh} overhangs)",
                    ),
                )
                chosenIdx = 0
                ambiguous = ()
                wasteLengths = ()
                partOrders.append(GoldenGateOrderItem(
                    name=f"{sanitizeAsciiRecordIdentifier(spec.label, 'Oligo', maxLength=16)}_Top",
                    role="oligo_duplex_top",
                    partId=spec.partId,
                    partLabel=spec.label,
                    capSequence="",
                    recognitionMotif="",
                    spacerSequence="",
                    overhangSequence=lOh,
                    annealingOrBodySequence=payloadSeq,
                    sequence=topOligo,
                    lengthNt=len(topOligo),
                    fivePrimePhosphorylated=leftPhosFlags[idx],
                    coreTmC=None,
                    fullTmC=None,
                    recommendedTaC=None,
                    purification=purificationTier(len(topOligo)),
                    notes=f"Annealed oligo duplex sense strand ({'5-Phos' if leftPhosFlags[idx] else '5-OH'}; 0.1–0.2 µM duplex)",
                    warnings=(),
                ))
                partOrders.append(GoldenGateOrderItem(
                    name=f"{sanitizeAsciiRecordIdentifier(spec.label, 'Oligo', maxLength=16)}_Bottom",
                    role="oligo_duplex_bottom",
                    partId=spec.partId,
                    partLabel=spec.label,
                    capSequence="",
                    recognitionMotif="",
                    spacerSequence="",
                    overhangSequence=reverseComplementBases(rOh, "DNA"),
                    annealingOrBodySequence=reverseComplementBases(payloadSeq, "DNA"),
                    sequence=bottomOligo,
                    lengthNt=len(bottomOligo),
                    fivePrimePhosphorylated=rightPhosFlags[idx],
                    coreTmC=None,
                    fullTmC=None,
                    recommendedTaC=None,
                    purification=purificationTier(len(bottomOligo)),
                    notes=f"Annealed oligo duplex antisense strand ({'5-Phos' if rightPhosFlags[idx] else '5-OH'}; 0.1–0.2 µM duplex)",
                    warnings=(),
                ))

            elif spec.mode == "pcr":
                assert payloadRev is not None
                bodySeq, resolvedLMode, _rMode = _computeBodySliceAfterOverhangFusion(
                    payloadSeq, lOh, rOh, effectiveLeftModes[idx], effectiveRightModes[idx],
                )
                if len(bodySeq) < 18:
                    blockingErrors.append(
                        f"{spec.label}: PCR core region ({len(bodySeq)} bp after overhang alignment) is shorter than 18 bp minimum; "
                        "switch to oligo_duplex or dsdna_synthesis."
                    )
                ampliconBody = f"{lOh}{bodySeq}{rOh}" if (lOh or rOh) else payloadSeq
                if lOh:
                    lSpacer = _neutralSpacer(enzyme.spacerLength, lOh, enzyme)
                    lTailNoCap = f"{enzyme.recognitionMotif}{lSpacer}{lOh}"
                    lCap = _selectProtectiveCap(
                        opts.flankCapBp,
                        enzyme,
                        lTailNoCap + ampliconBody,
                        secondaryEnzymes=secondarySpecs,
                    )
                    lCassette = f"{lCap}{enzyme.recognitionMotif}{lSpacer}"
                else:
                    lSpacer = ""
                    lTailNoCap = ""
                    lCap = ""
                    lCassette = ""

                if rOh:
                    rSpacerFwd = _neutralSpacer(enzyme.spacerLength, reverseComplementBases(rOh, "DNA"), enzyme)
                    rTailRevNoCap = f"{enzyme.recognitionMotif}{rSpacerFwd}{reverseComplementBases(rOh, 'DNA')}"
                    rCapRev = _selectProtectiveCap(
                        opts.flankCapBp,
                        enzyme,
                        rTailRevNoCap + reverseComplementBases(ampliconBody, "DNA"),
                        secondaryEnzymes=secondarySpecs,
                    )
                    rCassetteTop = reverseComplementBases(f"{rCapRev}{enzyme.recognitionMotif}{rSpacerFwd}", "DNA")
                else:
                    rSpacerFwd = ""
                    rCapRev = ""
                    rCassetteTop = ""

                # Select template-annealing cores matching exact amplicon template coordinates.
                coreRegion = bodySeq
                if lOh:
                    fTail = f"{lCap}{enzyme.recognitionMotif}{lSpacer}{lOh}"
                    fCore, fCoreTm, fFullTm, fWarns = pickBindingCore(
                        coreRegion,
                        isReverse=False,
                        tail5to3=fTail,
                        chemistry=opts.primerChemistry,
                        template=spec.revision,
                        minLen=min(18, len(coreRegion)),
                        maxLen=30,
                        isCanceled=isCanceled,
                    )
                else:
                    fTail = ""
                    fCore, fCoreTm, fFullTm, fWarns = pickBindingCore(
                        coreRegion,
                        isReverse=False,
                        tail5to3="",
                        chemistry=opts.primerChemistry,
                        template=spec.revision,
                        minLen=min(18, len(coreRegion)),
                        maxLen=30,
                        isCanceled=isCanceled,
                    )
                if rOh:
                    rTail = f"{rCapRev}{enzyme.recognitionMotif}{rSpacerFwd}{reverseComplementBases(rOh, 'DNA')}"
                else:
                    rTail = ""
                rCore, rCoreTm, rFullTm, rWarns = pickBindingCore(
                    coreRegion,
                    isReverse=True,
                    tail5to3=rTail,
                    chemistry=opts.primerChemistry,
                    template=spec.revision,
                    minLen=min(18, len(coreRegion)),
                    maxLen=30,
                    isCanceled=isCanceled,
                )

                # Screen final primer pair once using full assessPrimerStructures().
                fEntry = PrimerEntry(f"{spec.label}_F", fCore, fTail)
                rEntry = PrimerEntry(f"{spec.label}_R", rCore, rTail)
                pairStruct = assessPrimerStructures(fEntry, rEntry, opts.primerChemistry)
                pairWarns: list[str] = []
                if pairStruct:
                    hetero = pairStruct[-1]
                    if hetero.predicted:
                        pairWarns.append(
                            f"Forward/reverse heterodimer ({hetero.tmC:.1f} °C"
                            + (", 3' extendable" if hetero.threePrimeExtendable else "")
                            + ")."
                        )
                taC = recommendedAnnealingC(fCoreTm, rCoreTm, opts.primerChemistry)

                fullAmpliconSeq = f"{lCassette}{lOh}{bodySeq}{rOh}{rCassetteTop}"
                bodyStartInFull = len(lCassette) + len(lOh)
                ampRev = _buildSubstrateRevisionWithCaps(spec.label, fullAmpliconSeq, None, bodyStartInFull, len(bodySeq))
                if payloadRev.features:
                    deferredPayloadFeatures.append((idx, payloadRev, resolvedLMode, lOh))
                substrateLen = len(ampRev)
                payloadLen = len(ampliconBody)

                if lOh or rOh:
                    ampDigest = digestRestriction(ampRev, activeRestriction, (enzyme.canonicalName,))
                    if ampDigest.status != "completed" or not ampDigest.fragments:
                        blockingErrors.append(
                            f"{spec.label}: simulated {enzyme.displayName} cleavage of PCR amplicon failed."
                        )
                        reactiveRev = ampRev
                        cands = ()
                        chosenIdx = 0
                        ambiguous = ()
                        wasteLengths = ()
                    else:
                        candsList: list[GoldenGateFragmentCandidate] = []
                        reactiveIdxs: list[int] = []
                        wLens: list[int] = []
                        for fIdx, frag in enumerate(ampDigest.fragments):
                            geom = frag.geometry
                            fl = geom.leftEnd.overhangSequence if geom.leftEnd and geom.leftEnd.kind == "5-prime-overhang" else ""
                            fr = reverseComplementBases(geom.rightEnd.overhangSequence, "DNA") if geom.rightEnd and geom.rightEnd.kind == "5-prime-overhang" else ""
                            ret = findEnzymeMotifSpans(frag.revision.sequence, enzyme, circular=False, template=frag.revision)
                            isR = len(ret) == 0 and fl == lOh and fr == rOh
                            if isR:
                                reactiveIdxs.append(fIdx)
                            else:
                                wLens.append(len(frag.revision))
                            candsList.append(GoldenGateFragmentCandidate(
                                index=fIdx,
                                lengthBp=len(frag.revision),
                                isReactive=isR,
                                leftOverhang=fl,
                                rightOverhang=fr,
                                retainedMotifCount=len(ret),
                                roleScore=2 if isR else 0,
                                summary=f"Frag {fIdx + 1}: {len(frag.revision):,} bp ({'site-cleared payload' if isR else 'cleaved cap stub'})",
                            ))
                        cands = tuple(candsList)
                        ambiguous = ()
                        wasteLengths = tuple(wLens)
                        if reactiveIdxs:
                            chosenIdx = max(reactiveIdxs, key=lambda i: cands[i].lengthBp)
                        else:
                            chosenIdx = max(range(len(cands)), key=lambda i: cands[i].lengthBp)
                            blockingErrors.append(
                                f"{spec.label}: PCR amplicon contains an internal {enzyme.displayName} site and fragments during one-pot digestion."
                            )
                        reactiveRev = ampDigest.fragments[chosenIdx].revision
                else:
                    reactiveRev = ampRev
                    cands = (
                        GoldenGateFragmentCandidate(0, len(ampRev), True, lOh, rOh, 0, 2, f"Linear amplicon ({len(ampRev):,} bp)"),
                    )
                    chosenIdx = 0
                    ambiguous = ()
                    wasteLengths = ()

                extSec = extensionSecondsForLength(substrateLen, opts.primerChemistry)
                fSeq = f"{fTail}{fCore}"
                rSeq = f"{rTail}{rCore}"
                partOrders.append(GoldenGateOrderItem(
                    name=f"{sanitizeAsciiRecordIdentifier(spec.label, 'Part', maxLength=18)}_F",
                    role="forward_primer",
                    partId=spec.partId,
                    partLabel=spec.label,
                    capSequence=lCap,
                    recognitionMotif=enzyme.recognitionMotif if lOh else "",
                    spacerSequence=lSpacer,
                    overhangSequence=lOh,
                    annealingOrBodySequence=fCore,
                    sequence=fSeq,
                    lengthNt=len(fSeq),
                    fivePrimePhosphorylated=False,
                    coreTmC=fCoreTm,
                    fullTmC=fFullTm,
                    recommendedTaC=taC,
                    purification=purificationTier(len(fSeq)),
                    notes=f"Golden Gate PCR Forward primer (~{substrateLen:,} bp amplicon; ext ~{extSec} s)",
                    warnings=tuple(dict.fromkeys((*fWarns, *pairWarns))),
                ))
                partOrders.append(GoldenGateOrderItem(
                    name=f"{sanitizeAsciiRecordIdentifier(spec.label, 'Part', maxLength=18)}_R",
                    role="reverse_primer",
                    partId=spec.partId,
                    partLabel=spec.label,
                    capSequence=rCapRev,
                    recognitionMotif=enzyme.recognitionMotif if rOh else "",
                    spacerSequence=rSpacerFwd,
                    overhangSequence=reverseComplementBases(rOh, "DNA") if rOh else "",
                    annealingOrBodySequence=rCore,
                    sequence=rSeq,
                    lengthNt=len(rSeq),
                    fivePrimePhosphorylated=False,
                    coreTmC=rCoreTm,
                    fullTmC=rFullTm,
                    recommendedTaC=taC,
                    purification=purificationTier(len(rSeq)),
                    notes=f"Golden Gate PCR Reverse primer (~{substrateLen:,} bp amplicon; ext ~{extSec} s)",
                    warnings=tuple(dict.fromkeys((*rWarns, *pairWarns))),
                ))

            else:  # dsdna_synthesis
                assert payloadRev is not None
                bodySeq, resolvedLMode, _rMode = _computeBodySliceAfterOverhangFusion(
                    payloadSeq, lOh, rOh, effectiveLeftModes[idx], effectiveRightModes[idx],
                )
                ampliconBody = f"{lOh}{bodySeq}{rOh}" if (lOh or rOh) else payloadSeq
                if lOh:
                    lSpacer = _neutralSpacer(enzyme.spacerLength, lOh, enzyme)
                    lCap = _selectProtectiveCap(
                        opts.flankCapBp,
                        enzyme,
                        f"{enzyme.recognitionMotif}{lSpacer}{ampliconBody}",
                        secondaryEnzymes=secondarySpecs,
                    )
                    lCassette = f"{lCap}{enzyme.recognitionMotif}{lSpacer}"
                else:
                    lSpacer, lCap, lCassette = "", "", ""
                if rOh:
                    rSpacerFwd = _neutralSpacer(enzyme.spacerLength, reverseComplementBases(rOh, "DNA"), enzyme)
                    rCapRev = _selectProtectiveCap(
                        opts.flankCapBp,
                        enzyme,
                        f"{enzyme.recognitionMotif}{rSpacerFwd}{reverseComplementBases(ampliconBody, 'DNA')}",
                        secondaryEnzymes=secondarySpecs,
                    )
                    rCassetteTop = reverseComplementBases(f"{rCapRev}{enzyme.recognitionMotif}{rSpacerFwd}", "DNA")
                else:
                    rSpacerFwd, rCapRev, rCassetteTop = "", "", ""

                fullBlockSeq = f"{lCassette}{lOh}{bodySeq}{rOh}{rCassetteTop}"
                synthWarns = assessDnaFragmentSynthesis(spec.label, fullBlockSeq)
                partWarns.extend(synthWarns)
                bodyStartInFull = len(lCassette) + len(lOh)
                blockRev = _buildSubstrateRevisionWithCaps(spec.label, fullBlockSeq, None, bodyStartInFull, len(bodySeq))
                if payloadRev.features:
                    deferredPayloadFeatures.append((idx, payloadRev, resolvedLMode, lOh))
                substrateLen = len(blockRev)
                payloadLen = len(ampliconBody)

                if lOh or rOh:
                    blkDigest = digestRestriction(blockRev, activeRestriction, (enzyme.canonicalName,))
                    if blkDigest.status != "completed" or not blkDigest.fragments:
                        blockingErrors.append(
                            f"{spec.label}: simulated {enzyme.displayName} cleavage of synthetic block failed."
                        )
                        reactiveRev = blockRev
                        cands = ()
                        chosenIdx = 0
                        ambiguous = ()
                        wasteLengths = ()
                    else:
                        candsList = []
                        reactiveIdxs = []
                        wLens = []
                        for fIdx, frag in enumerate(blkDigest.fragments):
                            geom = frag.geometry
                            fl = geom.leftEnd.overhangSequence if geom.leftEnd and geom.leftEnd.kind == "5-prime-overhang" else ""
                            fr = reverseComplementBases(geom.rightEnd.overhangSequence, "DNA") if geom.rightEnd and geom.rightEnd.kind == "5-prime-overhang" else ""
                            ret = findEnzymeMotifSpans(frag.revision.sequence, enzyme, circular=False, template=frag.revision)
                            isR = len(ret) == 0 and fl == lOh and fr == rOh
                            if isR:
                                reactiveIdxs.append(fIdx)
                            else:
                                wLens.append(len(frag.revision))
                            candsList.append(GoldenGateFragmentCandidate(
                                index=fIdx,
                                lengthBp=len(frag.revision),
                                isReactive=isR,
                                leftOverhang=fl,
                                rightOverhang=fr,
                                retainedMotifCount=len(ret),
                                roleScore=2 if isR else 0,
                                summary=f"Frag {fIdx + 1}: {len(frag.revision):,} bp ({'site-cleared payload' if isR else 'cleaved cap stub'})",
                            ))
                        cands = tuple(candsList)
                        ambiguous = ()
                        wasteLengths = tuple(wLens)
                        if reactiveIdxs:
                            chosenIdx = max(reactiveIdxs, key=lambda i: cands[i].lengthBp)
                        else:
                            chosenIdx = max(range(len(cands)), key=lambda i: cands[i].lengthBp)
                            blockingErrors.append(
                                f"{spec.label}: synthetic block retains an internal {enzyme.displayName} site and fragments during digestion."
                            )
                        reactiveRev = blkDigest.fragments[chosenIdx].revision
                else:
                    reactiveRev = blockRev
                    cands = (
                        GoldenGateFragmentCandidate(0, len(blockRev), True, lOh, rOh, 0, 2, f"Synthetic block ({len(blockRev):,} bp)"),
                    )
                    chosenIdx = 0
                    ambiguous = ()
                    wasteLengths = ()

                partOrders.append(GoldenGateOrderItem(
                    name=f"{sanitizeAsciiRecordIdentifier(spec.label, 'Block', maxLength=20)}_gBlock",
                    role="dsdna_synthesis",
                    partId=spec.partId,
                    partLabel=spec.label,
                    capSequence=lCap,
                    recognitionMotif=enzyme.recognitionMotif,
                    spacerSequence=lSpacer,
                    overhangSequence=lOh,
                    annealingOrBodySequence=bodySeq,
                    sequence=fullBlockSeq,
                    lengthNt=len(fullBlockSeq),
                    fivePrimePhosphorylated=False,
                    coreTmC=None,
                    fullTmC=None,
                    recommendedTaC=None,
                    purification=purificationTier(len(fullBlockSeq), isDsDna=True),
                    notes=(
                        f"Synthetic dsDNA block with {opts.flankCapBp}-bp protective caps & {enzyme.displayName} sites ({len(fullBlockSeq):,} bp)"
                    ),
                    warnings=tuple(synthWarns),
                ))

            # Scan retained payload on both strands for primary reaction enzyme and optional multi-level secondary enzymes.
            if payloadRev is not None:
                primaryHits = findEnzymeMotifSpans(payloadSeq, enzyme, circular=False, template=spec.revision or payloadRev)
                for hit in primaryHits:
                    if spec.mode == "digested_plasmid_or_fragment":
                        # Only report hits present inside the selected reactive fragment, OR if selected fragment had retained motifs.
                        fragHits = findEnzymeMotifSpans(reactiveRev.sequence, enzyme, circular=False, template=spec.revision)
                        if not fragHits:
                            continue
                    remedies, domBlockReason = proposeDomesticationRemedies(
                        spec,
                        payloadRev,
                        payloadSeq,
                        hit,
                        enzyme,
                        existingOverhangs=tuple(oh for oh in assignedJunctionOh if oh),
                        secondaryEnzymes=secondarySpecs,
                        leftOverhang=lOh,
                        rightOverhang=rOh,
                        ligaseCatalogue=activeLigase,
                        additionalHits=tuple(h for h in primaryHits if h != hit),
                    )
                    internalDiags.append(InternalSiteDiagnostic(
                        partId=spec.partId,
                        partLabel=spec.label,
                        enzymeName=enzyme.displayName,
                        isReactionEnzyme=True,
                        occurrence=hit,
                        remedies=remedies,
                        blockedReason=domBlockReason,
                    ))
                    if domBlockReason:
                        blockingErrors.append(domBlockReason)
                    else:
                        blockingErrors.append(
                            f"{spec.label}: contains internal {enzyme.displayName} motif at {hit.start + 1}..{hit.end} ({'sense' if hit.strand == 1 else 'antisense'}); domesticate via PCR split or gene block."
                        )

                for sec in secondarySpecs:
                    secHits = findEnzymeMotifSpans(reactiveRev.sequence, sec, circular=False, template=spec.revision or reactiveRev)
                    for sHit in secHits:
                        remedies, domBlockReason = proposeDomesticationRemedies(
                            spec,
                            reactiveRev,
                            reactiveRev.sequence,
                            sHit,
                            sec,
                            existingOverhangs=tuple(oh for oh in assignedJunctionOh if oh),
                            secondaryEnzymes=(enzyme,),
                            leftOverhang=lOh,
                            rightOverhang=rOh,
                            ligaseCatalogue=activeLigase,
                        )
                        internalDiags.append(InternalSiteDiagnostic(
                            partId=spec.partId,
                            partLabel=spec.label,
                            enzymeName=sec.displayName,
                            isReactionEnzyme=False,
                            occurrence=sHit,
                            remedies=remedies,
                            blockedReason=domBlockReason,
                        ))
                        partWarns.append(
                            f"{spec.label}: contains internal multi-level {sec.displayName} site at {sHit.start + 1}..{sHit.end}."
                        )

            preparedParts.append(GoldenGatePreparedPart(
                partId=spec.partId,
                role=spec.role,
                mode=spec.mode,
                label=spec.label,
                leftOverhang=lOh,
                rightOverhang=rOh,
                payloadLengthBp=payloadLen,
                substrateLengthBp=substrateLen,
                fivePrimeLeftPhos=leftPhosFlags[idx],
                fivePrimeRightPhos=rightPhosFlags[idx],
                candidateFragments=cands,
                selectedFragmentIndex=chosenIdx,
                ambiguousFragmentIndices=ambiguous,
                wasteStufferLengthsBp=wasteLengths,
                internalSites=tuple(internalDiags),
                methylationWarnings=tuple(dict.fromkeys(methWarns)),
                orderItems=tuple(partOrders),
                warnings=tuple(dict.fromkeys(partWarns)),
            ))
            reactiveRevisions.append(reactiveRev)
            originOffsets: tuple[int, ...] = ()
            if (
                spec.mode == "digested_plasmid_or_fragment"
                and spec.revision is not None
                and spec.revision.topology == "circular"
                and digestInfo is not None
            ):
                chosenForOrigin = digestInfo["chosenFrag"]  # type: ignore[assignment]
                originOffsets = chosenForOrigin.sourceOriginOffsets
            elif (
                spec.mode == "pcr"
                and spec.role == "backbone"
                and spec.revision is not None
                and spec.revision.topology == "circular"
            ):
                srcLen = len(spec.revision)
                sVal = int(spec.start) % srcLen
                eVal = srcLen if spec.end is None else int(spec.end)
                eMod = eVal % srcLen
                rawOrig: int | None = None
                if sVal == 0:
                    rawOrig = 0
                elif spec.end is not None and sVal > eMod and eMod > 0:
                    rawOrig = srcLen - sVal
                if rawOrig is not None:
                    if spec.reverseComplement:
                        rawOrig = payloadLen - rawOrig
                    offInFrag = (
                        0
                        if resolvedLMode == "scarless"
                        else (len(lOh) - 3 if resolvedLMode == "start_codon_aatg" else len(lOh))
                    )
                    candOrig = offInFrag + rawOrig
                    if 0 <= candOrig < len(reactiveRev):
                        originOffsets = (candOrig,)
            assemblyInputs.append(AssemblyInputSpec(
                occurrenceId=f"slot_{idx}_{spec.partId}",
                role="backbone" if idx == 0 else "insert",
                orientation=partOrientations[idx],
                inputRevision=reactiveRev,
                sourceRevisionId=reactiveRev.revisionId,
                sourceOriginOffsets=originOffsets,
            ))
            allOrderItems.extend(partOrders)
            allWarnings.extend(methWarns)
            allWarnings.extend(partWarns)

        # 4. Evaluate Pryor 2020 overhang fidelity & hazard guardrails (including free linear terminal ends).
        extraCompetitors: tuple[str, ...] = ()
        if not opts.circular and partOverhangs:
            freeEnds = [partOverhangs[0][0], partOverhangs[-1][1]]
            extraCompetitors = tuple(oh for oh in freeEnds if oh)
        junctionSpecs = tuple(
            JunctionOverhangSpec(
                junctionIndex=j + 1,
                leftPartLabel=parts[j].label,
                rightPartLabel=parts[(j + 1) % partCount].label,
                overhang5to3=assignedJunctionOh[j] or "",
            )
            for j in range(junctionCount)
        )
        allValidOverhangs = (
            all(
                len(spec.overhang5to3.strip()) == k and not (set(spec.overhang5to3.strip().upper()) - DEFINITE_DNA_BASES)
                for spec in junctionSpecs
            )
            and all(
                len(oh.strip()) == k and not (set(oh.strip().upper()) - DEFINITE_DNA_BASES)
                for oh in extraCompetitors
            )
        )
        if not allValidOverhangs:
            fidMap = resolveEnzymeFidelityMapping(enzyme.displayName)
            jReportsFallback = tuple(
                JunctionFidelityReport(
                    junctionIndex=js.junctionIndex,
                    overhang=js.overhang5to3.strip().upper(),
                    reverseComplement="",
                    isPalindromic=False,
                    collides=False,
                    fidelity=None,
                    topOffTarget=None,
                    statusLabel="Invalid overhang",
                )
                for js in junctionSpecs
            )
            fidelityReport = AssemblyFidelityReport(
                metricLabel=FIDELITY_METRIC_LABEL,
                enzymeName=fidMap.displayName,
                conditionId=fidMap.conditionId,
                isProxy=fidMap.isProxy,
                proxyDisclosure=fidMap.proxyDisclosure,
                overallFidelity=None,
                statusKind="empty",
                statusMessage=f"{FIDELITY_METRIC_LABEL}: — (fix invalid or incomplete overhangs)",
                palindromicJunctions=(),
                collisions=(),
                junctionReports=jReportsFallback,
                crossLigationWarnings=(),
            )
        else:
            fidelityReport = evaluateAssemblyFidelity(
                enzyme.displayName,
                junctionSpecs,
                partLabels=tuple(p.label for p in parts),
                extraCompetitorOverhangs=extraCompetitors,
                catalogue=activeLigase,
                cataloguePath=ligaseCataloguePath,
            )
        if fidelityReport.statusKind == "palindromic_hazard":
            palLabels = ", ".join(
                ("free terminal end" if j == 0 else f"J{j}")
                for j in fidelityReport.palindromicJunctions
            )
            blockingErrors.append(
                f"Palindromic overhang hazard on junction(s) {palLabels} — "
                "self-complementary overhangs cause dimerization/inversion."
            )
        elif fidelityReport.statusKind == "colliding_overhangs":
            for coll in fidelityReport.collisions:
                blockingErrors.append(f"Colliding overhangs: {coll.summary}")
        if fidelityReport.isProxy and fidelityReport.proxyDisclosure:
            allNotes.append(fidelityReport.proxyDisclosure)
        elif fidelityReport.statusKind == "missing_matrix":
            allNotes.append(fidelityReport.statusMessage)
        for cw in fidelityReport.crossLigationWarnings:
            allWarnings.append(
                f"Cross-ligation risk at J{cw.junctionA} ({cw.overhangA}) with {cw.overhangB}: "
                f"{cw.relativeRate * 100:.1f}% ({cw.eventCount} Pryor events)."
            )

        # 5. Simulate ligation via assemblePlan & inspect final product across circular base 0.
        productRev: SequenceRevision | None = None
        junctionResults: list[GoldenGateJunctionResult] = []
        sangerPrimers: tuple[GoldenGateOrderItem, ...] = ()
        diagnosticDigests: tuple[DiagnosticDigestSuggestion, ...] = ()

        if (
            junctionCount > 0
            and len(reactiveRevisions) == partCount
            and all(
                len(rev.sequence) > 0 and rev.topology == "linear"
                for rev in reactiveRevisions
            )
        ):
            targetTop: Literal["circular", "linear"] = "circular" if opts.circular else "linear"
            orderedInputs = tuple(assemblyInputs)
            if opts.circular and len(backboneIndices) == 1:
                bbIdx = backboneIndices[0]
                rotated = (*assemblyInputs[bbIdx:], *assemblyInputs[:bbIdx])
                orderedInputs = tuple(
                    replace(inp, role="backbone" if rIdx == 0 else "insert")
                    for rIdx, inp in enumerate(rotated)
                )
            plan = AssemblyPlan(
                occurrences=orderedInputs,
                targetTopology=targetTop,
                originConvention=ASSEMBLY_ORIGIN_CONVENTION if opts.circular else ASSEMBLY_LINEAR_ORIGIN_CONVENTION,
                modelVersion=ASSEMBLY_MODEL_VERSION,
            )
            asmRun = assemblePlan(
                plan,
                name=sanitizeDisplayName(opts.constructName, "GoldenGate_Construct"),
                operationId=opId,
                createdAt=timestamp,
            )
            if asmRun.status != "completed" or asmRun.product is None:
                for jEval in asmRun.junctions:
                    if jEval.status != "compatible":
                        blockingErrors.append(
                            f"Junction J{jEval.index} ({jEval.reason})"
                        )
            else:
                productRev = asmRun.product
                if deferredPayloadFeatures:
                    prodRecord = productRev.toSeqRecord()
                    prodLen = len(prodRecord)
                    segsByOcc: dict[str, list] = {}
                    for seg in asmRun.segmentMappings:
                        segsByOcc.setdefault(seg.occurrenceId, []).append(seg)
                    for idx, pRev, lMode, lOhStr in deferredPayloadFeatures:
                        occId = f"slot_{idx}_{parts[idx].partId}"
                        occSegs = segsByOcc.get(occId, [])
                        seg0 = next((s for s in occSegs if s.sourceSpan[0] == 0), occSegs[0] if occSegs else None)
                        if seg0 is None:
                            continue
                        offsetInFrag = (
                            0
                            if lMode == "scarless"
                            else (len(lOhStr) - 3 if lMode == "start_codon_aatg" else len(lOhStr))
                        )
                        payloadOffset = (
                            (seg0.productSpan[0] + offsetInFrag) % prodLen
                            if opts.circular
                            else (seg0.productSpan[0] + offsetInFrag)
                        )
                        _appendPayloadFeaturesToProduct(
                            prodRecord,
                            pRev,
                            payloadOffset,
                            prodLen,
                            circular=opts.circular,
                        )
                    _coalesceDomesticatedSplitFeatures(
                        prodRecord,
                        parts,
                        assignedJunctionOh,
                        asmRun,
                        circular=opts.circular,
                    )
                    productRev = SequenceRevision.fromSeqRecord(
                        prodRecord,
                        moleculeType="DNA",
                        duplexGeometry=productRev.duplexGeometry,
                        outputReference=productRev.outputReference,
                        methylation=productRev.methylation,
                    )
                # Rescan final product (including across circular index 0!) for any active reaction enzyme site.
                productHits = findEnzymeMotifSpans(
                    productRev.sequence,
                    enzyme,
                    circular=(productRev.topology == "circular"),
                    template=productRev,
                )
                if productHits:
                    hitCoords = ", ".join(
                        f"{h.start + 1}..{h.end}" + (" [wraps origin 0]" if h.wrapsOrigin else "")
                        for h in productHits
                    )
                    if opts.protocolMode == "one_pot":
                        blockingErrors.append(
                            f"Poisoned one-pot product: final construct retains/recreates {len(productHits)} {enzyme.displayName} "
                            f"recognition motif(s) ({hitCoords}) and will be continuously re-cleaved."
                        )
                    else:
                        allWarnings.append(
                            f"Two-step digest mode permits {len(productHits)} {enzyme.displayName} motif(s) in final product ({hitCoords}) "
                            "after heat-inactivation."
                        )

                for idx in range(partCount):
                    occId = f"slot_{idx}_{parts[idx].partId}"
                    spans = tuple(seg.productSpan for seg in asmRun.segmentMappings if seg.occurrenceId == occId)
                    if spans:
                        preparedParts[idx] = replace(preparedParts[idx], productSpans=spans)

                fByIdx = {jr.junctionIndex: jr for jr in fidelityReport.junctionReports}
                jBounds: list[tuple[int, int, int]] = []
                for jIdx in range(junctionCount):
                    jEval = asmRun.junctions[jIdx]
                    oh = assignedJunctionOh[jIdx] or ""
                    ohBottom = reverseComplementBases(oh, "DNA")
                    leftOccId = f"slot_{jIdx}_{parts[jIdx].partId}"
                    seg = next((s for s in reversed(asmRun.segmentMappings) if s.occurrenceId == leftOccId), asmRun.segmentMappings[jIdx])
                    rawBound = jEval.junctionBoundary if jEval.junctionBoundary is not None else seg.productSpan[1]
                    jPos = rawBound % len(productRev) if opts.circular else rawBound
                    jEndPos = (jPos + len(oh)) % len(productRev) if opts.circular else min(len(productRev), jPos + len(oh))
                    jBounds.append((jIdx + 1, jPos, jEndPos))

                    frameStatus, frameDetail, frameWarns = checkJunctionReadingFrame(
                        productRev,
                        jPos,
                        jEndPos,
                    )
                    allWarnings.extend(f"J{jIdx + 1}: {w}" for w in frameWarns)
                    frameDisplay = _FRAME_DISPLAY_LABELS.get(frameStatus, frameStatus)
                    recreatesMotif = any(
                        _spanOverlapsJunction(h, jPos, max(1, len(oh)), len(productRev), opts.circular)
                        for h in productHits
                    )
                    nickStatus: Literal["sealed_both_strands", "single_nick_in_vivo", "dual_5oh_unligatable", "blunt_or_nonsticky"]
                    lPhos = rightPhosFlags[jIdx]
                    rPhos = leftPhosFlags[(jIdx + 1) % partCount]
                    if lPhos and rPhos:
                        nickStatus = "sealed_both_strands"
                    elif lPhos or rPhos:
                        nickStatus = "single_nick_in_vivo"
                    else:
                        nickStatus = "dual_5oh_unligatable"

                    jf = fByIdx.get(jIdx + 1)
                    jWarns = list(frameWarns)
                    if nickStatus == "single_nick_in_vivo":
                        jWarns.append("Single-strand 5'-OH nick sealed in vivo after transformation.")
                    if recreatesMotif:
                        jWarns.append(f"Recreates {enzyme.displayName} recognition motif across junction.")

                    junctionResults.append(GoldenGateJunctionResult(
                        junctionIndex=jIdx + 1,
                        leftPartId=parts[jIdx].partId,
                        leftPartLabel=parts[jIdx].label,
                        rightPartId=parts[(jIdx + 1) % partCount].partId,
                        rightPartLabel=parts[(jIdx + 1) % partCount].label,
                        overhang5to3=oh,
                        overhangBottom5to3=ohBottom,
                        productStart=jPos,
                        productEnd=jEndPos,
                        fidelity=jf.fidelity if jf is not None else None,
                        fidelityStatusLabel=jf.statusLabel if jf is not None else "Unscored",
                        frameStatus=frameStatus,
                        frameDisplayLabel=frameDisplay,
                        frameDetail=frameDetail or frameDisplay,
                        nickStatus=nickStatus,
                        recreatesReactionMotif=recreatesMotif,
                        warnings=tuple(dict.fromkeys(jWarns)),
                    ))

                if opts.designSangerPrimers:
                    rawSanger = designSangerVerificationPrimers(
                        productRev,
                        jBounds,
                        opts.primerChemistry,
                        isCanceled=isCanceled,
                    )
                    sangerPrimers = tuple(
                        GoldenGateOrderItem(
                            name=sp.name,
                            role="sanger_verification",
                            partId=sp.partId,
                            partLabel=sp.partLabel,
                            capSequence="",
                            recognitionMotif="",
                            spacerSequence="",
                            overhangSequence="",
                            annealingOrBodySequence=sp.sequence,
                            sequence=sp.sequence,
                            lengthNt=sp.lengthNt,
                            fivePrimePhosphorylated=False,
                            coreTmC=sp.tmC,
                            fullTmC=sp.tmC,
                            recommendedTaC=None,
                            purification=sp.purification,
                            notes=sp.notes,
                            warnings=sp.warnings,
                        )
                        for sp in rawSanger
                    )
                if opts.computeDiagnosticDigests:
                    refIdx = backboneIndices[0] if (opts.circular and len(backboneIndices) == 1) else 0
                    refBackbone = parts[refIdx].revision
                    diagnosticDigests = suggestDiagnosticDigests(
                        productRev,
                        refBackbone,
                        activeRestriction,
                    )

        # 6. Stoichiometry & thermocycling protocol calculation.
        stoichInputs = tuple(
            GoldenGateStoichiometryInput(
                partId=spec.partId,
                label=spec.label,
                role=spec.role,
                mode=spec.mode,
                lengthBp=max(1, prep.substrateLengthBp),
                sequence=reactiveRevisions[idx].sequence,
                stockNgPerUl=spec.stockNgPerUl,
                molarConcentrationUm=spec.molarConcentrationUm,
                molarRatioOverride=spec.molarRatioOverride,
            )
            for idx, (spec, prep) in enumerate(zip(parts, preparedParts, strict=True))
        )
        stoichiometry = calculateGoldenGateMix(
            stoichInputs,
            canonicalEnzyme=enzyme.canonicalName,
            displayEnzyme=enzyme.displayName,
            protocolMode=opts.protocolMode,
            vectorMassNg=opts.vectorMassNg,
            reactionVolumeUl=opts.reactionVolumeUl,
        )
        allWarnings.extend(stoichiometry.warnings)
        if stoichiometry.protocol.activatorNote:
            allNotes.append(stoichiometry.protocol.activatorNote)

        uniqueBlocking = tuple(dict.fromkeys(blockingErrors))
        ready = productRev is not None and len(uniqueBlocking) == 0
        status: GoldenGateAssemblyStatus = "completed" if ready else "blocked"

        return GoldenGateDesignResult(
            operationId=opId,
            createdAt=timestamp,
            engineVersion=GOLDEN_GATE_ENGINE_VERSION,
            status=status,
            ready=ready,
            enzyme=enzyme,
            settings=opts,
            preparedParts=tuple(preparedParts),
            junctions=tuple(junctionResults),
            fidelityReport=fidelityReport,
            orderItems=tuple(allOrderItems),
            sangerPrimers=sangerPrimers,
            stoichiometry=stoichiometry,
            productRevision=productRev,
            diagnosticDigests=diagnosticDigests,
            blockingErrors=uniqueBlocking,
            warnings=tuple(dict.fromkeys(allWarnings)),
            notes=tuple(dict.fromkeys(allNotes)),
        )
    finally:
        if ownedRestriction is not None:
            ownedRestriction.close()
        if ownedLigase is not None:
            ownedLigase.close()


def _appendPayloadFeaturesToProduct(
    prodRecord: SeqRecord,
    payloadRev: SequenceRevision,
    payloadOffset: int,
    productLength: int,
    *,
    circular: bool,
) -> None:
    """Append full untrimmed annotations from a PCR/synthetic payload onto the assembled product."""
    if productLength <= 0:
        return
    for feat in payloadRev.features:
        if not feat.parts or any(p.start is None or p.end is None for p in feat.parts):
            continue
        mappedParts: list[SimpleLocation] = []
        featStrand = feat.strand if feat.strand in (1, -1) else None
        for p in feat.parts:
            s0 = int(p.start)
            e0 = int(p.end)
            if e0 <= s0:
                continue
            pStrand = p.strand if p.strand in (1, -1) else featStrand
            spanLen = e0 - s0
            rawStart = (payloadOffset + s0) % productLength if circular else (payloadOffset + s0)
            rawEnd = rawStart + spanLen
            if not circular or rawEnd <= productLength:
                mappedParts.append(SimpleLocation(rawStart, min(productLength, rawEnd), strand=pStrand))
            else:
                wrapEnd = rawEnd - productLength
                if wrapEnd >= productLength:
                    mappedParts.append(SimpleLocation(0, productLength, strand=pStrand))
                elif pStrand == -1:
                    mappedParts.append(SimpleLocation(0, wrapEnd, strand=-1))
                    mappedParts.append(SimpleLocation(rawStart, productLength, strand=-1))
                else:
                    mappedParts.append(SimpleLocation(rawStart, productLength, strand=pStrand))
                    mappedParts.append(SimpleLocation(0, wrapEnd, strand=pStrand))
        if not mappedParts:
            continue
        if circular and len(mappedParts) > 1:
            mappedParts = coalesceOriginBridgedLinearParts(mappedParts)
        loc = (
            mappedParts[0]
            if len(mappedParts) == 1
            else CompoundLocation(mappedParts, operator=(feat.operator or "join"))
        )
        prodRecord.features.append(
            SeqFeature(loc, type=feat.type, qualifiers={k: list(v) for k, v in feat.qualifiers})
        )


def _coalesceDomesticatedSplitFeatures(
    prodRecord: SeqRecord,
    parts: tuple[GoldenGatePartSpec, ...],
    assignedJunctionOh: list[str | None],
    asmRun: AssemblyRun,
    *,
    circular: bool,
) -> None:
    """Reconstitute clipped features across a 4-bp PCR sub-amplicon domestication split junction."""
    prodLen = len(prodRecord)
    if prodLen <= 0 or len(parts) < 2:
        return
    segsByOcc: dict[str, list] = {}
    for seg in asmRun.segmentMappings:
        segsByOcc.setdefault(seg.occurrenceId, []).append(seg)

    for jIdx in range(len(parts) - 1):
        leftPart = parts[jIdx]
        rightPart = parts[jIdx + 1]
        if not (
            leftPart.partId.endswith("_dom1")
            and rightPart.partId.startswith(leftPart.partId[:-5] + "_dom2")
        ):
            continue
        oh = assignedJunctionOh[jIdx] or ""
        k = len(oh)
        if k <= 0:
            continue
        leftOccId = f"slot_{jIdx}_{leftPart.partId}"
        leftSegs = segsByOcc.get(leftOccId, [])
        if not leftSegs:
            continue
        lastSeg = max(leftSegs, key=lambda s: s.sourceSpan[1])
        jPos = lastSeg.productSpan[1] % prodLen if circular else lastSeg.productSpan[1]
        jEndPos = (jPos + k) % prodLen if circular else min(prodLen, jPos + k)

        from openplasmid.domain.cds_annotations import (
            CDS_ENDS, CUT_SPLIT_ORIGIN, PARTIAL_ENDS, PARTIAL_QUALIFIER,
        )
        from openplasmid.domain.fragment_annotations import _coalesceParts

        features = list(prodRecord.features)
        consumed: set[int] = set()
        additions: list[SeqFeature] = []
        for idxA, featA in enumerate(features):
            if idxA in consumed or featA.location is None:
                continue
            strand = featA.location.strand
            if strand not in (1, -1):
                continue
            aParts = list(featA.location.parts)
            aTouches = (
                (strand == 1 and int(aParts[-1].end) == jPos)
                or (strand == -1 and int(aParts[0].end) == jPos)
            )
            if not aTouches:
                continue
            aOrigin = featA.qualifiers.get(CUT_SPLIT_ORIGIN)
            aLabels = featA.qualifiers.get("label")
            for idxB, featB in enumerate(features):
                if idxB == idxA or idxB in consumed or featB.location is None:
                    continue
                if featB.type != featA.type or featB.location.strand != strand:
                    continue
                bOrigin = featB.qualifiers.get(CUT_SPLIT_ORIGIN)
                if (aOrigin or bOrigin) and aOrigin != bOrigin:
                    continue
                if not aOrigin and featB.qualifiers.get("label") != aLabels:
                    continue
                bParts = list(featB.location.parts)
                bTouches = (
                    (strand == 1 and int(bParts[0].start) == jEndPos)
                    or (strand == -1 and int(bParts[-1].start) == jEndPos)
                )
                if not bTouches:
                    continue
                if jPos + k <= prodLen:
                    bridgeParts = [SimpleLocation(jPos, jPos + k, strand=strand)]
                else:
                    tailLen = prodLen - jPos
                    headLen = k - tailLen
                    if strand == 1:
                        bridgeParts = [
                            SimpleLocation(jPos, prodLen, strand=1),
                            SimpleLocation(0, headLen, strand=1),
                        ]
                    else:
                        bridgeParts = [
                            SimpleLocation(0, headLen, strand=-1),
                            SimpleLocation(jPos, prodLen, strand=-1),
                        ]
                if strand == 1:
                    combined = _coalesceParts([*aParts, *bridgeParts, *bParts], 1)
                    headFeat, tailFeat = featA, featB
                else:
                    combined = _coalesceParts([*bParts, *bridgeParts, *aParts], -1)
                    headFeat, tailFeat = featB, featA
                loc = (
                    combined[0]
                    if len(combined) == 1
                    else CompoundLocation(combined, operator="join")
                )
                mergedQuals = {key: list(vals) for key, vals in headFeat.qualifiers.items()}
                for endsKey in (CDS_ENDS, PARTIAL_ENDS):
                    hEnds = {str(v) for v in headFeat.qualifiers.get(endsKey, ())}
                    tEnds = {str(v) for v in tailFeat.qualifiers.get(endsKey, ())}
                    rem = [
                        tag
                        for tag in ("5prime", "3prime")
                        if (tag == "5prime" and "5prime" in hEnds)
                        or (tag == "3prime" and "3prime" in tEnds)
                    ]
                    if rem:
                        mergedQuals[endsKey] = rem
                    else:
                        mergedQuals.pop(endsKey, None)
                if not mergedQuals.get(CDS_ENDS) and not mergedQuals.get(PARTIAL_ENDS):
                    mergedQuals.pop(PARTIAL_QUALIFIER, None)
                    mergedQuals.pop(CUT_SPLIT_ORIGIN, None)
                consumed.add(idxA)
                consumed.add(idxB)
                additions.append(SeqFeature(loc, type=featA.type, qualifiers=mergedQuals))
                break
        if consumed:
            prodRecord.features = [
                f for idxF, f in enumerate(features) if idxF not in consumed
            ] + additions


def _spanOverlapsJunction(
    hit: MotifOccurrence,
    jStart: int,
    ohLen: int,
    seqLen: int,
    isCircular: bool,
) -> bool:
    if seqLen == 0:
        return False
    hitSet = (
        set(range(hit.start, hit.end))
        if not hit.wrapsOrigin
        else set(range(hit.start, seqLen)) | set(range(0, hit.end))
    )
    jPositions = {((jStart + delta) % seqLen) if isCircular else (jStart + delta) for delta in range(max(1, ohLen))}
    return bool(hitSet & jPositions)
