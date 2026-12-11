"""Local SantaLucia nearest-neighbor checks on complete DNA oligos without external GPL bindings."""

from collections.abc import Callable
from dataclasses import dataclass
from itertools import product as cartesianProduct
from math import isfinite, log, log10, sqrt

from Bio.Data.IUPACData import ambiguous_dna_values
from Bio.Seq import reverse_complement
from Bio.SeqUtils import MeltingTemp

from openplasmid.domain.primers import IUPAC_DNA_BASES, PrimerChemistry, PrimerEntry


_NN_TM_MAX_NT = 60
_MAX_STRUCTURE_NT = 120
_MIN_HAIRPIN_LOOP = 3
_STRUCTURE_TEMPERATURE_C = 37.0
_STRUCTURE_TEMPERATURE_K = _STRUCTURE_TEMPERATURE_C + 273.15
_STRUCTURE_MAX_LOOP = 30
_GAS_CONSTANT_CAL = 1.987
_HAIRPIN_MIN_TM_C = 37.0
_DIMER_MIN_TM_C = 30.0
_THREE_PRIME_DIMER_MAX_DG37 = -5.0
_THREE_PRIME_DIMER_MIN_TM_C = 15.0
_INTERNAL_DIMER_MIN_BP = 8
_INTERNAL_DIMER_MAX_DG37 = -7.0
_INTERNAL_DIMER_MIN_TM_C = 15.0
_DEFAULT_CHEMISTRY = PrimerChemistry()
ISOTHERMAL_GIBSON_CHEMISTRY = PrimerChemistry(
    monovalentMm=50.0,
    magnesiumMm=10.0,
    dntpMm=0.8,
    primerNm=2.5,
    saltModel="owczarzy_2008",
    polymerasePreset="custom",
)
NEB_OVERLAP_REFERENCE_CHEMISTRY = PrimerChemistry(
    monovalentMm=50.0,
    magnesiumMm=0.0,
    dntpMm=0.0,
    primerNm=50.0,
    saltModel="santalucia_von_ahsen",
    polymerasePreset="custom",
)
SANGER_SEQUENCING_CHEMISTRY = PrimerChemistry(
    monovalentMm=50.0,
    magnesiumMm=1.5,
    dntpMm=0.2,
    primerNm=250.0,
    polymerasePreset="standard",
    saltModel="santalucia_von_ahsen",
)
_NN_MODEL = "nearest-neighbor"
_LONG_MODEL = "long-oligo approximation"
_IUPAC_RANGE_MODEL = "IUPAC nearest-neighbor range"
_STRUCTURE_ENGINE_VERSION = "1.2"

_COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
_WOBBLE_PAIRS = frozenset({("G", "T"), ("T", "G")})

# SantaLucia & Hicks (2004) Table 4 DNA hairpin loop initiation ΔG°37 (kcal/mol)
# + Eq. 7 Jacobson-Stockmayer scaling for uncatalogued loop sizes 11–30 nt.
_HAIRPIN_LOOP_DG37: dict[int, float] = {
    3: 3.5,
    4: 3.5,
    5: 3.3,
    6: 4.0,
    7: 4.2,
    8: 4.3,
    9: 4.5,
    10: 4.6,
    12: 5.0,
    14: 5.1,
}
for _loopN in range(3, _STRUCTURE_MAX_LOOP + 1):
    if _loopN not in _HAIRPIN_LOOP_DG37:
        _anchor = 14 if _loopN > 14 else 9
        _HAIRPIN_LOOP_DG37[_loopN] = (
            _HAIRPIN_LOOP_DG37[_anchor]
            + 2.44 * _GAS_CONSTANT_CAL * _STRUCTURE_TEMPERATURE_K * log(_loopN / float(_anchor)) / 1000.0
        )

# SantaLucia & Hicks (2004) Table 4 stabilizing triloop and tetraloop ΔG°37 bonuses (kcal/mol),
# keyed by 5'-closingBase + loop + 3'-closingBase.
_TRILOOP_BONUSES_DG37: dict[str, float] = {
    "CGAAG": -2.1,
    "CGATG": -1.5,
    "CGTAG": -1.5,
    "CGCAG": -1.5,
}
_TETRALOOP_BONUSES_DG37: dict[str, float] = {
    "CGAAAG": -1.5,
    "CGAGAG": -1.5,
    "CGCAAG": -1.6,
    "CGTAAG": -1.5,
    "CGTTAG": -1.5,
    "GGAAAC": -1.0,
    "GGAGAC": -1.0,
    "GGCAAC": -1.0,
    "GGTAAC": -1.0,
    "GGTTAC": -1.0,
}

# SantaLucia & Hicks (2004) Table 3 bulge loop initiation ΔG°37 (kcal/mol) for 1–3 nt bulges.
_BULGE_LOOP_DG37: dict[int, float] = {
    1: 4.0,
    2: 4.8,
    3: 5.5,
}

# Average internal 1x1 mismatch enthalpy/entropy penalty (SantaLucia & Hicks 2004)
# used only when bridging two flanking stems lowers overall ΔG°37.
_INTERNAL_MISMATCH_DH = 2.0
_INTERNAL_MISMATCH_DS = 3.5


def structureEngineVersion() -> str:
    """Report the built-in SantaLucia secondary-structure model version."""
    return _STRUCTURE_ENGINE_VERSION


_SALT_CORR_CODE = {
    "santalucia_von_ahsen": 5,
    "owczarzy_2004": 6,
    "owczarzy_2008": 7,
}


def _chemistrySummary(chemistry: PrimerChemistry) -> str:
    saltLabel = {
        "santalucia_von_ahsen": "SantaLucia/von Ahsen",
        "owczarzy_2004": "Owczarzy 2004",
        "owczarzy_2008": "Owczarzy 2008",
    }.get(chemistry.saltModel, chemistry.saltModel)
    presetSuffix = f" · preset {chemistry.polymerasePreset}" if chemistry.polymerasePreset != "standard" else ""
    saltSuffix = f" · {saltLabel}" if chemistry.saltModel != "santalucia_von_ahsen" else ""
    return (f"{chemistry.monovalentMm:g} mM monovalent ions · {chemistry.magnesiumMm:g} mM Mg²⁺ · "
            f"{chemistry.dntpMm:g} mM dNTPs · {chemistry.primerNm:g} nM primer{saltSuffix}{presetSuffix}")


def _monovalentEquivalentM(chemistry: PrimerChemistry) -> float:
    """Return effective monovalent Na+ molarity using von Ahsen et al. (2001) or pure Na+ for Owczarzy 2004."""
    if chemistry.saltModel == "owczarzy_2004":
        return chemistry.monovalentMm / 1000.0
    freeMgMm = max(0.0, chemistry.magnesiumMm - chemistry.dntpMm)
    return (chemistry.monovalentMm / 1000.0) + 0.120 * sqrt(freeMgMm)


def _saltEntropyCorrection(
    gcReferenceSeq: str,
    phosphateSteps: int,
    totalDh: float,
    chemistry: PrimerChemistry,
    *,
    lnNaEq: float | None = None,
) -> float:
    """Return salt entropy correction (cal/mol/K) consistent with the active saltModel."""
    saltcorr = _SALT_CORR_CODE.get(chemistry.saltModel, 5)
    if saltcorr in (6, 7) and gcReferenceSeq:
        mgMm = 0.0 if chemistry.saltModel == "owczarzy_2004" else chemistry.magnesiumMm
        dntpMm = 0.0 if chemistry.saltModel == "owczarzy_2004" else chemistry.dntpMm
        corr = MeltingTemp.salt_correction(
            Na=chemistry.monovalentMm,
            K=0,
            Tris=0,
            Mg=mgMm,
            dNTPs=dntpMm,
            method=saltcorr,
            seq=gcReferenceSeq,
        )
        return 1000.0 * totalDh * corr
    lnVal = lnNaEq if lnNaEq is not None else log(_monovalentEquivalentM(chemistry))
    return 0.368 * phosphateSteps * lnVal


def _estimateLongOligoTm(bases: str, chemistry: PrimerChemistry) -> float:
    """Estimate 61–80 nt duplex Tm via Schildkraut-Lifson / Howley GC-length formula."""
    naEqM = _monovalentEquivalentM(chemistry)
    gcFraction = (bases.count("G") + bases.count("C")) / len(bases)
    return 81.5 + 16.6 * log10(naEqM) + 41.0 * gcFraction - 600.0 / len(bases)


def duplexModelDescription(chemistry: PrimerChemistry | None = None) -> str:
    """Describe the method and input conditions for reported duplex temperatures."""
    conditions = chemistry if chemistry is not None else _DEFAULT_CHEMISTRY
    return (
        "Perfect-complement DNA Tm uses the binding sequence only "
        "(SantaLucia nearest-neighbor for 2–60 nt; GC/length estimate for 61–80 nt).\n"
        f"Conditions: {_chemistrySummary(conditions)}."
    )


def structureModelDescription(chemistry: PrimerChemistry | None = None) -> str:
    """Describe the method and input conditions for full-oligo structures."""
    conditions = chemistry if chemistry is not None else _DEFAULT_CHEMISTRY
    return (
        f"SantaLucia nearest-neighbor folding ({structureEngineVersion()}) at "
        f"{_STRUCTURE_TEMPERATURE_C:g} °C (max oligo {_MAX_STRUCTURE_NT} nt; max loop {_STRUCTURE_MAX_LOOP} nt; "
        f"hairpin ΔG°37 < 0 and Tm ≥ {_HAIRPIN_MIN_TM_C:g} °C; "
        f"dimer ΔG°37 < 0 and Tm ≥ {_DIMER_MIN_TM_C:g} °C; "
        f"3′ extendable dimer ΔG°37 ≤ {_THREE_PRIME_DIMER_MAX_DG37:g} kcal/mol and Tm ≥ {_THREE_PRIME_DIMER_MIN_TM_C:g} °C)\n"
        f"Conditions: {_chemistrySummary(conditions)}."
    )


def _isWcPair(leftBase: str, rightBase: str) -> bool:
    return _COMPLEMENT.get(leftBase) == rightBase


def _isPaired(leftBase: str, rightBase: str) -> bool:
    """Return whether two bases form a Watson-Crick or G·T wobble pair."""
    return _COMPLEMENT.get(leftBase) == rightBase or (leftBase, rightBase) in _WOBBLE_PAIRS


def _nnStep(topLeft: str, topRight: str, bottomLeft: str, bottomRight: str) -> tuple[float, float]:
    """Return (ΔH kcal/mol, ΔS cal/mol/K) for a Watson-Crick or G·T wobble nearest-neighbor step."""
    key = f"{topLeft}{topRight}/{bottomLeft}{bottomRight}"
    revKey = f"{bottomRight}{bottomLeft}/{topRight}{topLeft}"
    if _isWcPair(topLeft, bottomLeft) and _isWcPair(topRight, bottomRight):
        if key in MeltingTemp.DNA_NN3:
            return MeltingTemp.DNA_NN3[key]
        return MeltingTemp.DNA_NN3[revKey]
    if key in MeltingTemp.DNA_IMM1:
        return MeltingTemp.DNA_IMM1[key]
    return MeltingTemp.DNA_IMM1[revKey]


def _stemThermodynamics(topStrand: str, bottomStrand: str) -> tuple[float, float]:
    """Sum SantaLucia nearest-neighbor ΔH and ΔS for a Watson-Crick / G·T wobble stem."""
    dh = 0.0
    ds = 0.0
    for idx in range(len(topStrand) - 1):
        stepDh, stepDs = _nnStep(
            topStrand[idx], topStrand[idx + 1], bottomStrand[idx], bottomStrand[idx + 1],
        )
        dh += stepDh
        ds += stepDs
    return dh, ds


def _terminalInit(base: str, mateBase: str = "") -> tuple[float, float]:
    if base in ("A", "T") or mateBase in ("A", "T"):
        return MeltingTemp.DNA_NN3["init_A/T"]
    return MeltingTemp.DNA_NN3["init_G/C"]


def _mismatchPenalty(
    leftTop: str, mmTop: str, rightTop: str,
    leftBot: str, mmBot: str, rightBot: str,
) -> tuple[float, float]:
    """Look up SantaLucia DNA_IMM1 internal 1x1 mismatch enthalpy/entropy for two flanking pairs."""
    k1 = f"{leftTop}{mmTop}/{leftBot}{mmBot}"
    k2 = f"{mmTop}{rightTop}/{mmBot}{rightBot}"
    r1 = f"{mmBot}{leftBot}/{mmTop}{leftTop}"
    r2 = f"{rightBot}{mmBot}/{rightTop}{mmTop}"
    imm = MeltingTemp.DNA_IMM1
    p1 = imm.get(k1) or imm.get(r1)
    p2 = imm.get(k2) or imm.get(r2)
    if p1 is not None and p2 is not None:
        return p1[0] + p2[0], p1[1] + p2[1]
    return _INTERNAL_MISMATCH_DH, _INTERNAL_MISMATCH_DS


def _hairpinLoopPenalty(loopLength: int) -> tuple[float, float]:
    """Return (ΔH kcal/mol, ΔS cal/mol/K) for closing a DNA hairpin loop of loopLength nt."""
    if loopLength in _HAIRPIN_LOOP_DG37:
        dg37 = _HAIRPIN_LOOP_DG37[loopLength]
    else:
        dg37 = (
            _HAIRPIN_LOOP_DG37[14]
            + 2.44 * _GAS_CONSTANT_CAL * _STRUCTURE_TEMPERATURE_K * log(loopLength / 14.0) / 1000.0
        )
    # Loop initiation is entropically driven (ΔH = 0, ΔS = -ΔG37 / T_ref).
    return 0.0, -(dg37 * 1000.0) / _STRUCTURE_TEMPERATURE_K


def _bulgeLoopPenalty(bulgeLength: int) -> tuple[float, float]:
    """Return entropic (ΔH kcal/mol, ΔS cal/mol/K) initiation penalty for a 1–3 nt bulge loop."""
    dg37 = _BULGE_LOOP_DG37[bulgeLength]
    return 0.0, -(dg37 * 1000.0) / _STRUCTURE_TEMPERATURE_K


@dataclass(frozen=True, slots=True)
class _RawStructure:
    structureFound: bool
    tmC: float | None = None
    dg37: float | None = None
    threePrimeExtendable: bool = False
    threePrimeTmC: float | None = None
    threePrimeDg37: float | None = None


class _SantaLuciaStructureEngine:
    """Pure-Python SantaLucia 1998/2004 secondary structure evaluator for DNA oligos."""

    def __init__(self, chemistry: PrimerChemistry, *, temperatureC: float = _STRUCTURE_TEMPERATURE_C) -> None:
        self._chemistry = chemistry
        self._temperatureC = float(temperatureC)
        self._temperatureK = self._temperatureC + 273.15
        self._naEqM = _monovalentEquivalentM(chemistry)
        self._lnNaEq = log(self._naEqM)
        self._dnaM = chemistry.primerNm * 1e-9

    def _hairpinStructure(self, sequence: str) -> _RawStructure:
        length = len(sequence)
        best: _RawStructure | None = None
        minTm = max(_HAIRPIN_MIN_TM_C, self._temperatureC)

        def evaluateStem(
            leftIdx: int,
            rightIdx: int,
            stemLength: int,
            stemDh: float,
            stemDs: float,
            prevTop: str,
            prevBot: str,
            defectUsed: bool,
            phosphateSteps: int,
            loopClosingTop: str,
            loopClosingBot: str,
            loopStart: int,
            loopEnd: int,
            gcBases: str,
        ) -> None:
            nonlocal best
            if stemLength >= 2:
                # Unimolecular hairpin uses loop initiation plus terminal A-T end penalty if outer pair has A/T.
                endDh, endDs = (2.2, 6.9) if (prevTop in ("A", "T") or prevBot in ("A", "T")) else (0.0, 0.0)
                loopLength = loopEnd - loopStart
                loopDh, loopDs = _hairpinLoopPenalty(loopLength)
                closeDh, closeDs = 0.0, 0.0
                if loopLength == 3:
                    # SantaLucia & Hicks (2004) Eq. 8: +0.5 kcal/mol penalty only for 3-nt loop A-T / G-T closure.
                    if loopClosingTop + loopClosingBot in ("AT", "TA", "GT", "TG"):
                        closeDh += 0.5
                    motif = loopClosingTop + sequence[loopStart:loopEnd] + loopClosingBot
                    if motif in _TRILOOP_BONUSES_DG37:
                        closeDh += _TRILOOP_BONUSES_DG37[motif]
                else:
                    tmmKey = f"{loopClosingTop}{sequence[loopStart]}/{loopClosingBot}{sequence[loopEnd - 1]}"
                    tmm = MeltingTemp.DNA_TMM1.get(tmmKey)
                    if tmm is not None:
                        closeDh += tmm[0]
                        closeDs += tmm[1]
                    if loopLength == 4:
                        motif = loopClosingTop + sequence[loopStart:loopEnd] + loopClosingBot
                        if motif in _TETRALOOP_BONUSES_DG37:
                            closeDh += _TETRALOOP_BONUSES_DG37[motif]
                totalDh = stemDh + endDh + loopDh + closeDh
                saltDs = _saltEntropyCorrection(
                    gcBases,
                    phosphateSteps,
                    totalDh,
                    self._chemistry,
                    lnNaEq=self._lnNaEq,
                )
                totalDs = stemDs + endDs + loopDs + closeDs + saltDs
                if totalDh < 0.0 and totalDs < 0.0:
                    dgT = totalDh - self._temperatureK * totalDs / 1000.0
                    tmC = (totalDh * 1000.0) / totalDs - 273.15
                    if dgT < 0.0 and tmC >= minTm:
                        if best is None or (best.dg37 is not None and dgT < best.dg37):
                            best = _RawStructure(True, tmC, dgT)

            if leftIdx < 0 or rightIdx >= length:
                return
            outerTop = sequence[leftIdx]
            outerBot = sequence[rightIdx]
            if _isPaired(outerTop, outerBot):
                if stemLength == 0:
                    evaluateStem(
                        leftIdx - 1, rightIdx + 1, 1, 0.0, 0.0, outerTop, outerBot,
                        defectUsed, 0, outerTop, outerBot, loopStart, loopEnd,
                        outerTop + outerBot,
                    )
                else:
                    stepDh, stepDs = _nnStep(outerTop, prevTop, outerBot, prevBot)
                    evaluateStem(
                        leftIdx - 1, rightIdx + 1, stemLength + 1,
                        stemDh + stepDh, stemDs + stepDs, outerTop, outerBot,
                        defectUsed, phosphateSteps + 1, loopClosingTop, loopClosingBot,
                        loopStart, loopEnd, gcBases + outerTop + outerBot,
                    )
                return

            if defectUsed or stemLength < 2:
                return

            # Bridge a single 1x1 internal mismatch when >= 2 paired bases flank both sides.
            if (
                leftIdx >= 2
                and rightIdx + 2 < length
                and _isPaired(sequence[leftIdx - 1], sequence[rightIdx + 1])
                and _isPaired(sequence[leftIdx - 2], sequence[rightIdx + 2])
            ):
                nextTop = sequence[leftIdx - 1]
                nextBot = sequence[rightIdx + 1]
                mmDh, mmDs = _mismatchPenalty(
                    nextTop, outerTop, prevTop, nextBot, outerBot, prevBot,
                )
                evaluateStem(
                    leftIdx - 2, rightIdx + 2, stemLength + 2,
                    stemDh + mmDh, stemDs + mmDs, nextTop, nextBot,
                    True, phosphateSteps + 2, loopClosingTop, loopClosingBot,
                    loopStart, loopEnd, gcBases + outerTop + outerBot + nextTop + nextBot,
                )

            # Bridge a 1–3 nt 5' or 3' bulge loop when >= 2 paired bases flank both sides.
            for bulgeLen in (1, 2, 3):
                if (
                    leftIdx - bulgeLen >= 1
                    and rightIdx + 1 < length
                    and _isPaired(sequence[leftIdx - bulgeLen], outerBot)
                    and _isPaired(sequence[leftIdx - bulgeLen - 1], sequence[rightIdx + 1])
                ):
                    nextTop = sequence[leftIdx - bulgeLen]
                    bDh, bDs = _bulgeLoopPenalty(bulgeLen)
                    extraSteps = 0
                    if bulgeLen == 1:
                        stackDh, stackDs = _nnStep(nextTop, prevTop, outerBot, prevBot)
                        bDh += stackDh
                        bDs += stackDs
                        extraSteps = 1
                    evaluateStem(
                        leftIdx - bulgeLen - 1, rightIdx + 1, stemLength + 1,
                        stemDh + bDh, stemDs + bDs, nextTop, outerBot,
                        True, phosphateSteps + extraSteps, loopClosingTop, loopClosingBot,
                        loopStart, loopEnd, gcBases + nextTop + outerBot,
                    )
                if (
                    leftIdx >= 1
                    and rightIdx + bulgeLen + 1 < length
                    and _isPaired(outerTop, sequence[rightIdx + bulgeLen])
                    and _isPaired(sequence[leftIdx - 1], sequence[rightIdx + bulgeLen + 1])
                ):
                    nextBot = sequence[rightIdx + bulgeLen]
                    bDh, bDs = _bulgeLoopPenalty(bulgeLen)
                    extraSteps = 0
                    if bulgeLen == 1:
                        stackDh, stackDs = _nnStep(outerTop, prevTop, nextBot, prevBot)
                        bDh += stackDh
                        bDs += stackDs
                        extraSteps = 1
                    evaluateStem(
                        leftIdx - 1, rightIdx + bulgeLen + 1, stemLength + 1,
                        stemDh + bDh, stemDs + bDs, outerTop, nextBot,
                        True, phosphateSteps + extraSteps, loopClosingTop, loopClosingBot,
                        loopStart, loopEnd, gcBases + outerTop + nextBot,
                    )

        for loopStart in range(2, length - _MIN_HAIRPIN_LOOP - 1):
            maxLoopEnd = min(length - 2, loopStart + _STRUCTURE_MAX_LOOP)
            for loopEnd in range(loopStart + _MIN_HAIRPIN_LOOP, maxLoopEnd + 1):
                evaluateStem(
                    loopStart - 1, loopEnd, 0, 0.0, 0.0, "", "",
                    False, 0, "", "", loopStart, loopEnd, "",
                )
        if best is None:
            return _RawStructure(False)
        return best

    def _dimerStructure(self, seqA: str, seqB: str, *, homodimer: bool) -> _RawStructure:
        lenA = len(seqA)
        revB = seqB[::-1]
        lenB = len(revB)
        best: _RawStructure | None = None
        bestThreePrime: _RawStructure | None = None
        bestInternal: _RawStructure | None = None
        concFactor = self._dnaM if homodimer else (self._dnaM / 4.0)
        concEntropy = _GAS_CONSTANT_CAL * log(concFactor)

        runsByOffset: dict[int, list[tuple[int, int, int, int]]] = {}
        for offset in range(-(lenB - 1), lenA):
            startA = max(0, offset)
            startB = max(0, -offset)
            overlap = min(lenA - startA, lenB - startB)
            if overlap < 2:
                continue
            matches = [
                _isPaired(seqA[startA + k], revB[startB + k])
                for k in range(overlap)
            ]
            # Extract contiguous paired (Watson-Crick / G·T wobble) runs of length >= 2.
            runs: list[tuple[int, int, int, int]] = []
            idx = 0
            while idx < overlap:
                if matches[idx]:
                    runStart = idx
                    while idx < overlap and matches[idx]:
                        idx += 1
                    if idx - runStart >= 2:
                        runs.append((startA + runStart, startA + idx, startB + runStart, startB + idx))
                else:
                    idx += 1
            if runs:
                runsByOffset[offset] = runs

        if not runsByOffset:
            return _RawStructure(False)

        # Evaluate contiguous runs, 1x1 internal mismatches, and 1–3 nt bulges across offsets.
        candidates: list[tuple[list[tuple[int, int, int, int]], int, int]] = []
        for offset, runs in runsByOffset.items():
            for run in runs:
                candidates.append(([run], 0, 0))
            for rIdx in range(len(runs) - 1):
                if runs[rIdx + 1][0] - runs[rIdx][1] == 1:
                    candidates.append(([runs[rIdx], runs[rIdx + 1]], 1, 0))
            for run1 in runs:
                for bulgeLen in (1, 2, 3):
                    for run2 in runsByOffset.get(offset + bulgeLen, ()):
                        if run2[2] == run1[3] and run2[0] == run1[1] + bulgeLen:
                            candidates.append(([run1, run2], 0, bulgeLen))
                    for run2 in runsByOffset.get(offset - bulgeLen, ()):
                        if run2[0] == run1[1] and run2[2] == run1[3] + bulgeLen:
                            candidates.append(([run1, run2], 0, bulgeLen))

        for segmentList, mismatchCount, bulgeLength in candidates:
            totalDh = 0.0
            totalDs = 0.0
            phosphateSteps = 0
            for segStartA, segEndA, segStartB, segEndB in segmentList:
                topSeg = seqA[segStartA:segEndA]
                botSeg = revB[segStartB:segEndB]
                segDh, segDs = _stemThermodynamics(topSeg, botSeg)
                totalDh += segDh
                totalDs += segDs
                phosphateSteps += (segEndA - segStartA) - 1
            firstSegStartA, _, firstSegStartB, _ = segmentList[0]
            _, lastSegEndA, _, lastSegEndB = segmentList[-1]
            init1Dh, init1Ds = _terminalInit(seqA[firstSegStartA], revB[firstSegStartB])
            init2Dh, init2Ds = _terminalInit(seqA[lastSegEndA - 1], revB[lastSegEndB - 1])
            totalDh += init1Dh + init2Dh
            totalDs += init1Ds + init2Ds
            if mismatchCount == 1 and len(segmentList) == 2:
                mmPosA = segmentList[0][1]
                mmPosB = segmentList[0][3]
                mmDh, mmDs = _mismatchPenalty(
                    seqA[mmPosA - 1], seqA[mmPosA], seqA[mmPosA + 1],
                    revB[mmPosB - 1], revB[mmPosB], revB[mmPosB + 1],
                )
                totalDh += mmDh
                totalDs += mmDs
                phosphateSteps += 2
            elif bulgeLength > 0 and len(segmentList) == 2:
                run1, run2 = segmentList
                bDh, bDs = _bulgeLoopPenalty(bulgeLength)
                totalDh += bDh
                totalDs += bDs
                if bulgeLength == 1:
                    stackDh, stackDs = _nnStep(
                        seqA[run1[1] - 1], seqA[run2[0]], revB[run1[3] - 1], revB[run2[2]],
                    )
                    totalDh += stackDh
                    totalDs += stackDs
                    phosphateSteps += 1
            # Symmetry entropy correction for self-complementary homodimer stems.
            if homodimer and mismatchCount == 0 and bulgeLength == 0 and len(segmentList) == 1:
                segStartA, segEndA, segStartB, segEndB = segmentList[0]
                topSeg = seqA[segStartA:segEndA]
                if reverse_complement(topSeg) == topSeg and topSeg == revB[segStartB:segEndB][::-1]:
                    totalDs -= 1.4
            saltDs = _saltEntropyCorrection(
                seqA[firstSegStartA:lastSegEndA],
                phosphateSteps,
                totalDh,
                self._chemistry,
                lnNaEq=self._lnNaEq,
            )
            effDs = totalDs + saltDs
            denom = effDs + concEntropy
            if totalDh >= 0.0 or denom >= 0.0:
                continue
            dgT = totalDh - self._temperatureK * effDs / 1000.0
            tmC = (totalDh * 1000.0) / denom - 273.15

            # Check polymerase-extendable 3'-anchored duplex geometry:
            # seqA's 3' base (lenA - 1) is paired AND seqB provides >= 1 template base beyond it,
            # OR seqB's 3' base (revB index 0) is paired AND seqA provides >= 1 template base beyond it.
            a3Extendable = (lastSegEndA == lenA) and (lastSegEndB < lenB)
            b3Extendable = (firstSegStartB == 0) and (firstSegStartA > 0)
            threePrimeExtendable = a3Extendable or b3Extendable

            isThreePrime = (
                threePrimeExtendable
                and dgT <= _THREE_PRIME_DIMER_MAX_DG37
                and tmC >= _THREE_PRIME_DIMER_MIN_TM_C
            )
            if isThreePrime:
                if bestThreePrime is None or (bestThreePrime.dg37 is not None and dgT < bestThreePrime.dg37):
                    bestThreePrime = _RawStructure(True, tmC, dgT, True, tmC, dgT)

            pairedBp = sum(segEndA - segStartA for segStartA, segEndA, _, _ in segmentList)
            if (
                firstSegStartA > 0
                and lastSegEndA < lenA
                and firstSegStartB > 0
                and lastSegEndB < lenB
                and pairedBp >= _INTERNAL_DIMER_MIN_BP
                and dgT <= _INTERNAL_DIMER_MAX_DG37
                and tmC >= _INTERNAL_DIMER_MIN_TM_C
            ):
                if bestInternal is None or (bestInternal.dg37 is not None and dgT < bestInternal.dg37):
                    bestInternal = _RawStructure(True, tmC, dgT, False, None, None)

            if dgT < 0.0 and tmC >= _DIMER_MIN_TM_C:
                if best is None or (best.dg37 is not None and dgT < best.dg37):
                    best = _RawStructure(
                        True, tmC, dgT, isThreePrime,
                        tmC if isThreePrime else None,
                        dgT if isThreePrime else None,
                    )

        if best is None:
            if bestThreePrime is not None:
                return bestThreePrime
            return bestInternal if bestInternal is not None else _RawStructure(False)
        if bestThreePrime is not None:
            if best.threePrimeExtendable or (
                bestThreePrime.dg37 is not None and best.dg37 is not None
                and bestThreePrime.dg37 <= best.dg37
            ):
                return bestThreePrime
            return _RawStructure(
                True, best.tmC, best.dg37, True, bestThreePrime.tmC, bestThreePrime.dg37,
            )
        return best

    def calcHairpin(self, sequence: str) -> _RawStructure:
        return self._hairpinStructure(sequence)

    def calcHomodimer(self, sequence: str) -> _RawStructure:
        return self._dimerStructure(sequence, sequence, homodimer=True)

    def calcHeterodimer(self, seqA: str, seqB: str) -> _RawStructure:
        return self._dimerStructure(seqA, seqB, homodimer=False)


def _thermoEngine(chemistry: PrimerChemistry) -> _SantaLuciaStructureEngine:
    installed = structureEngineVersion()
    if not installed.startswith("1."):
        raise ValueError(f"Requires OpenPlasmid SantaLucia-NN 1.x. Found {installed}.")
    return _SantaLuciaStructureEngine(chemistry)


@dataclass(frozen=True, slots=True)
class PrimerMeltingEstimate:
    """Tm of the supplied annealing segment against its ideal complement."""

    tmC: float | None = None
    model: str = ""
    reason: str = ""
    minTmC: float | None = None
    maxTmC: float | None = None

    @property
    def approximate(self) -> bool:
        return self.model == _LONG_MODEL

    @property
    def isRange(self) -> bool:
        return self.minTmC is not None and self.maxTmC is not None


_INTERNAL_LOOP_DG37: dict[int, float] = {
    4: 3.6,
    6: 4.4,
    8: 4.8,
}


def _internalLoopPenalty(unpairedCount: int, closingPairs: tuple[tuple[str, str], tuple[str, str]]) -> tuple[float, float]:
    """Return SantaLucia & Hicks (2004) Table 3 internal-loop initiation + closing A·T penalties."""
    if unpairedCount in _INTERNAL_LOOP_DG37:
        dg37 = _INTERNAL_LOOP_DG37[unpairedCount]
    else:
        dg37 = (
            _INTERNAL_LOOP_DG37[8]
            + 2.44 * _GAS_CONSTANT_CAL * _STRUCTURE_TEMPERATURE_K * log(unpairedCount / 8.0) / 1000.0
        )
    for topBase, botBase in closingPairs:
        if (topBase, botBase) in (("A", "T"), ("T", "A")):
            dg37 += 0.5
    return 0.0, -(dg37 * 1000.0) / _STRUCTURE_TEMPERATURE_K


def _terminalMismatchOrDanglingPenalty(
    wcTop: str, wcBot: str, extTop: str, extBot: str, *, fivePrimeEnd: bool,
) -> tuple[float, float]:
    """Return SantaLucia DNA_TMM1 or Bommarito (2000) DNA_DE1 contribution at a mismatched/dangling end."""
    tmmKey = (
        f"{wcBot}{extBot}/{wcTop}{extTop}"
        if fivePrimeEnd
        else f"{wcTop}{extTop}/{wcBot}{extBot}"
    )
    tmm = MeltingTemp.DNA_TMM1.get(tmmKey)
    if tmm is not None:
        return tmm
    if fivePrimeEnd:
        deKeys = (f".{wcTop}/{extBot}{wcBot}", f"{extTop}{wcTop}/.{wcBot}")
    else:
        deKeys = (f"{wcTop}{extTop}/{wcBot}.", f"{wcTop}./{wcBot}{extBot}")
    for key in deKeys:
        if key in MeltingTemp.DNA_DE1:
            return MeltingTemp.DNA_DE1[key]
    return 0.0, 0.0


def _hasConsecutiveMismatch(top: str, bot: str) -> bool:
    consecutive = 0
    for topBase, botBase in zip(top, bot, strict=True):
        if _isWcPair(topBase, botBase):
            consecutive = 0
        else:
            consecutive += 1
            if consecutive >= 2:
                return True
    return False


def _computeCleanRoomMismatchTm(
    top: str,
    bot: str,
    conditions: PrimerChemistry,
    *,
    dnac1: float,
    dnac2: float,
    mgMm: float,
    dntpMm: float,
    saltcorr: int,
) -> float:
    """Compute SantaLucia & Hicks (2004) duplex Tm supporting tandem internal and terminal mismatches."""
    wcIndices = [idx for idx, (tBase, bBase) in enumerate(zip(top, bot, strict=True)) if _isWcPair(tBase, bBase)]
    if len(wcIndices) < 2:
        return 0.0

    leftWc, rightWc = wcIndices[0], wcIndices[-1]
    totalDh, totalDs = 0.0, 0.0

    initLeftDh, initLeftDs = _terminalInit(top[leftWc], bot[leftWc])
    initRightDh, initRightDs = _terminalInit(top[rightWc], bot[rightWc])
    totalDh += initLeftDh + initRightDh
    totalDs += initLeftDs + initRightDs

    if leftWc > 0:
        tDh, tDs = _terminalMismatchOrDanglingPenalty(
            top[leftWc], bot[leftWc], top[leftWc - 1], bot[leftWc - 1], fivePrimeEnd=True,
        )
        totalDh += tDh
        totalDs += tDs
    if rightWc < len(top) - 1:
        tDh, tDs = _terminalMismatchOrDanglingPenalty(
            top[rightWc], bot[rightWc], top[rightWc + 1], bot[rightWc + 1], fivePrimeEnd=False,
        )
        totalDh += tDh
        totalDs += tDs

    idx = leftWc
    while idx < rightWc:
        if _isWcPair(top[idx + 1], bot[idx + 1]):
            stepDh, stepDs = _nnStep(top[idx], top[idx + 1], bot[idx], bot[idx + 1])
            totalDh += stepDh
            totalDs += stepDs
            idx += 1
            continue
        mmStart = idx + 1
        mmEnd = mmStart
        while mmEnd + 1 < rightWc and not _isWcPair(top[mmEnd + 1], bot[mmEnd + 1]):
            mmEnd += 1
        mmCount = mmEnd - mmStart + 1
        rightClosing = mmEnd + 1
        if mmCount == 1:
            mmDh, mmDs = _mismatchPenalty(
                top[idx], top[mmStart], top[rightClosing],
                bot[idx], bot[mmStart], bot[rightClosing],
            )
            totalDh += mmDh
            totalDs += mmDs
        else:
            loopDh, loopDs = _internalLoopPenalty(
                2 * mmCount,
                ((top[idx], bot[idx]), (top[rightClosing], bot[rightClosing])),
            )
            totalDh += loopDh
            totalDs += loopDs
        idx = rightClosing

    kConc = (max(dnac1, dnac2) - min(dnac1, dnac2) / 2.0) * 1e-9
    dsWithConc = totalDs + _GAS_CONSTANT_CAL * log(kConc)
    if totalDh >= 0.0 or dsWithConc >= 0.0:
        return 0.0

    saltStart = max(0, leftWc - 1)
    saltEnd = min(len(top), rightWc + 2)
    saltSeq = top[saltStart:saltEnd]
    if saltcorr == 5:
        dsCorr = MeltingTemp.salt_correction(
            Na=conditions.monovalentMm, K=0, Tris=0, Mg=mgMm, dNTPs=dntpMm, method=5, seq=saltSeq,
        )
        denom = dsWithConc + dsCorr
        if denom >= 0.0:
            return 0.0
        tmC = (totalDh * 1000.0) / denom - 273.15
    elif saltcorr in (6, 7):
        invT = MeltingTemp.salt_correction(
            Na=conditions.monovalentMm, K=0, Tris=0, Mg=mgMm, dNTPs=dntpMm, method=saltcorr, seq=saltSeq,
        )
        tmBaseK = (totalDh * 1000.0) / dsWithConc
        invTmK = (1.0 / tmBaseK) + invT
        if invTmK <= 0.0:
            return 0.0
        tmC = (1.0 / invTmK) - 273.15
    else:
        dt = MeltingTemp.salt_correction(
            Na=conditions.monovalentMm, K=0, Tris=0, Mg=mgMm, dNTPs=dntpMm, method=1, seq=saltSeq,
        )
        tmC = (totalDh * 1000.0) / dsWithConc + dt - 273.15
    return 0.0 if tmC < -273.15 else tmC


def _computeDuplexTm(
    bases: str,
    conditions: PrimerChemistry,
    *,
    templateComplement: str | None = None,
    selfcomp: bool = False,
    maxNnNt: int = _NN_TM_MAX_NT,
) -> tuple[float, str]:
    if len(bases) <= maxNnNt or templateComplement is not None:
        model = _NN_MODEL
        if conditions.polymerasePreset == "phusion_hf":
            halfConcentration = conditions.primerNm / 2.0
            dnac1 = halfConcentration
            dnac2 = halfConcentration
            mgMm = 0.0
            dntpMm = 0.0
            saltcorr = 1
        else:
            if conditions.polymerasePreset in ("neb_q5", "taq"):
                dnac1 = conditions.primerNm
                dnac2 = 0.0
            else:
                halfConcentration = conditions.primerNm / 2.0
                dnac1 = halfConcentration
                dnac2 = halfConcentration
            saltcorr = _SALT_CORR_CODE.get(conditions.saltModel, 5)
            if conditions.saltModel == "owczarzy_2004":
                mgMm = 0.0
                dntpMm = 0.0
            else:
                mgMm = conditions.magnesiumMm
                dntpMm = conditions.dntpMm
        kwargs = dict(
            nn_table=MeltingTemp.DNA_NN3, strict=True, selfcomp=selfcomp,
            dnac1=dnac1,
            dnac2=dnac2,
            Na=conditions.monovalentMm, K=0, Tris=0, Mg=mgMm,
            dNTPs=dntpMm, saltcorr=saltcorr,
        )
        if templateComplement is not None:
            if _hasConsecutiveMismatch(bases, templateComplement):
                return (
                    _computeCleanRoomMismatchTm(
                        bases, templateComplement, conditions,
                        dnac1=dnac1, dnac2=dnac2, mgMm=mgMm, dntpMm=dntpMm, saltcorr=saltcorr,
                    ),
                    model,
                )
            kwargs["c_seq"] = templateComplement
            kwargs["imm_table"] = MeltingTemp.DNA_IMM1
            kwargs["tmm_table"] = MeltingTemp.DNA_TMM1
            try:
                return MeltingTemp.Tm_NN(bases, **kwargs), model
            except ValueError:
                return (
                    _computeCleanRoomMismatchTm(
                        bases, templateComplement, conditions,
                        dnac1=dnac1, dnac2=dnac2, mgMm=mgMm, dntpMm=dntpMm, saltcorr=saltcorr,
                    ),
                    model,
                )
        return MeltingTemp.Tm_NN(bases, **kwargs), model
    return _estimateLongOligoTm(bases, conditions), _LONG_MODEL


def estimatePrimerMelting(
    entry: PrimerEntry, chemistry: PrimerChemistry | None = None, *,
    templateComplement: str | None = None,
) -> PrimerMeltingEstimate:
    """Report a sequence-only (or mismatch-penalized) duplex Tm estimate under the supplied conditions."""
    annealingOnly = PrimerEntry(
        entry.role, entry.annealing, "", entry.modifications, allowDegenerate=entry.allowDegenerate,
    )
    problem = annealingOnly.problem
    if problem:
        return PrimerMeltingEstimate(reason=problem)
    bases = entry.annealing
    if not 2 <= len(bases) <= 80:
        return PrimerMeltingEstimate(reason="The duplex Tm estimate covers 2–80 annealing bases.")
    if templateComplement is not None:
        comp = templateComplement.strip().upper()
        if len(comp) != len(bases):
            return PrimerMeltingEstimate(reason="Template complement must match the annealing length.")
        if set(comp) - frozenset("ACGT"):
            return PrimerMeltingEstimate(reason="Template complement must contain only unambiguous A/C/G/T bases.")
        templateComplement = comp
    conditions = chemistry if chemistry is not None else _DEFAULT_CHEMISTRY
    if annealingOnly.hasDegenerateBases:
        if templateComplement is not None:
            return PrimerMeltingEstimate(reason="Mismatch-penalized Tm requires unambiguous A/C/G/T bases.")
        try:
            bounds = estimateDegeneratePrimerMelting(bases, conditions)
        except (ImportError, OSError, RuntimeError, ValueError, ArithmeticError) as error:
            return PrimerMeltingEstimate(reason=f"Degenerate duplex Tm unavailable. {error}")
        if bounds is None:
            return PrimerMeltingEstimate(
                reason="Degenerate duplex Tm range unavailable (exceeds exact expansion limit).",
            )
        low, high = bounds
        return PrimerMeltingEstimate(
            (low + high) / 2.0, _IUPAC_RANGE_MODEL, minTmC=low, maxTmC=high,
        )
    try:
        tmC, model = _computeDuplexTm(bases, conditions, templateComplement=templateComplement)
        if not isfinite(tmC):
            return PrimerMeltingEstimate(reason="The model returned a nonfinite melting temperature.")
        if len(bases) < 6 and tmC < 0.0:
            tmC = 0.0
        return PrimerMeltingEstimate(tmC, model)
    except (ImportError, OSError, RuntimeError, ValueError, ArithmeticError) as error:
        return PrimerMeltingEstimate(reason=f"Duplex Tm unavailable. {error}")


def estimateFullPrimerMelting(
    entry: PrimerEntry, chemistry: PrimerChemistry | None = None,
) -> PrimerMeltingEstimate:
    """Estimate Cycle 3+ full-primer duplex Tm including any 5′ tail (2–120 nt)."""
    problem = entry.problem
    if problem:
        return PrimerMeltingEstimate(reason=problem)
    bases = entry.sequence
    if not 2 <= len(bases) <= _MAX_STRUCTURE_NT:
        return PrimerMeltingEstimate(
            reason=f"The full-primer Tm estimate covers 2–{_MAX_STRUCTURE_NT} nt including tails.",
        )
    conditions = chemistry if chemistry is not None else _DEFAULT_CHEMISTRY
    if entry.hasDegenerateBases:
        if len(bases) > 80:
            return PrimerMeltingEstimate(
                reason="Degenerate IUPAC full-primer Tm covers up to 80 nt including tails.",
            )
        try:
            bounds = estimateDegeneratePrimerMelting(bases, conditions)
        except (ImportError, OSError, RuntimeError, ValueError, ArithmeticError) as error:
            return PrimerMeltingEstimate(reason=f"Full-primer degenerate Tm unavailable. {error}")
        if bounds is None:
            return PrimerMeltingEstimate(
                reason="Full-primer degenerate Tm range unavailable (exceeds exact expansion limit).",
            )
        low, high = bounds
        return PrimerMeltingEstimate(
            (low + high) / 2.0, _IUPAC_RANGE_MODEL, minTmC=low, maxTmC=high,
        )
    try:
        tmC, model = _computeDuplexTm(bases, conditions, maxNnNt=_MAX_STRUCTURE_NT)
        if not isfinite(tmC):
            return PrimerMeltingEstimate(reason="The model returned a nonfinite melting temperature.")
        if len(bases) < 6 and tmC < 0.0:
            tmC = 0.0
        return PrimerMeltingEstimate(tmC, model)
    except (ImportError, OSError, RuntimeError, ValueError, ArithmeticError) as error:
        return PrimerMeltingEstimate(reason=f"Full-primer Tm unavailable. {error}")


def estimateDegeneratePrimerMelting(
    sequence: str, chemistry: PrimerChemistry | None = None, *, maxExpansions: int = 256,
) -> tuple[float, float] | None:
    """Return (minTmC, maxTmC) across concrete IUPAC expansions without falling back to Wallace."""
    bases = sequence.strip().upper()
    if not 2 <= len(bases) <= 80 or set(bases) - IUPAC_DNA_BASES:
        return None
    conditions = chemistry if chemistry is not None else _DEFAULT_CHEMISTRY
    choices = [ambiguous_dna_values[symbol] for symbol in bases]
    total = 1
    for group in choices:
        total *= len(group)
        if total > maxExpansions:
            return None
    tms = [_computeDuplexTm("".join(variant), conditions)[0] for variant in cartesianProduct(*choices)]
    return (min(tms), max(tms)) if tms else None


@dataclass(frozen=True, slots=True)
class PrimerStructureResult:
    """A structure check with predicted set to True, False or None if it could not be assessed."""

    name: str
    predicted: bool | None
    tmC: float | None = None
    reason: str = ""
    dg37: float | None = None
    threePrimeExtendable: bool = False
    threePrimeTmC: float | None = None
    threePrimeDg37: float | None = None


def _validateEntriesForStructure(entries: tuple[PrimerEntry, ...]) -> str:
    for entry in entries:
        reason = entry.problem
        if not reason and len(entry.sequence) > _MAX_STRUCTURE_NT:
            reason = f"The structure model covers complete oligos up to {_MAX_STRUCTURE_NT} nt including tails."
        if not reason and entry.hasDegenerateBases:
            reason = "Secondary-structure checks require unambiguous A/C/G/T bases (degenerate IUPAC oligo unassessed)."
        if reason:
            return reason
    return ""


def _evaluateStructure(
    name: str, calcFn: Callable[[], _RawStructure],
) -> PrimerStructureResult:
    try:
        result = calcFn()
        predicted = result.structureFound
        tmC = result.tmC if predicted else None
        dg37 = result.dg37 if predicted else None
        threePrimeExtendable = bool(getattr(result, "threePrimeExtendable", False)) if predicted else False
        threePrimeTmC = getattr(result, "threePrimeTmC", None) if threePrimeExtendable else None
        threePrimeDg37 = getattr(result, "threePrimeDg37", None) if threePrimeExtendable else None
        if tmC is not None and not isfinite(tmC):
            raise ValueError("The model returned a nonfinite melting temperature.")
        if tmC is not None and tmC < -273.15:
            raise ValueError("The model returned a melting temperature below absolute zero.")
        if dg37 is not None and not isfinite(dg37):
            raise ValueError("The model returned a nonfinite free energy.")
        return PrimerStructureResult(
            name, predicted, tmC, dg37=dg37,
            threePrimeExtendable=threePrimeExtendable,
            threePrimeTmC=threePrimeTmC,
            threePrimeDg37=threePrimeDg37,
        )
    except (ValueError, RuntimeError, OverflowError) as error:
        return PrimerStructureResult(name, None, reason=f"Calculation unavailable. {error}")


def assessSinglePrimerStructures(
    primer: PrimerEntry,
    chemistry: PrimerChemistry | None = None,
    *,
    isCanceled: Callable[[], bool] | None = None,
) -> tuple[PrimerStructureResult, ...]:
    """Screen one primer for hairpin and homodimer without computing an unused heterodimer."""
    if isCanceled is not None and isCanceled():
        return ()
    try:
        engine = _thermoEngine(chemistry if chemistry is not None else _DEFAULT_CHEMISTRY)
    except (RuntimeError, ValueError) as error:
        return (
            PrimerStructureResult(f"{primer.role} hairpin", None, reason=f"Structure engine unavailable. {error}"),
            PrimerStructureResult(f"{primer.role} self-dimer", None, reason=f"Structure engine unavailable. {error}"),
        )

    problem = _validateEntriesForStructure((primer,))
    if problem:
        return (
            PrimerStructureResult(f"{primer.role} hairpin", None, reason=problem),
            PrimerStructureResult(f"{primer.role} self-dimer", None, reason=problem),
        )

    out: list[PrimerStructureResult] = []
    for title, calcFn in (
        (f"{primer.role} hairpin", lambda: engine.calcHairpin(primer.sequence)),
        (f"{primer.role} self-dimer", lambda: engine.calcHomodimer(primer.sequence)),
    ):
        if isCanceled is not None and isCanceled():
            return ()
        out.append(_evaluateStructure(title, calcFn))
    return out[0], out[1]


def assessHeterodimer(
    forward: PrimerEntry,
    reverse: PrimerEntry,
    chemistry: PrimerChemistry | None = None,
    *,
    isCanceled: Callable[[], bool] | None = None,
) -> PrimerStructureResult | None:
    """Assess forward–reverse heterodimer formation without computing single-primer structures."""
    name = "Forward–reverse dimer"
    if isCanceled is not None and isCanceled():
        return None
    try:
        engine = _thermoEngine(chemistry if chemistry is not None else _DEFAULT_CHEMISTRY)
    except (RuntimeError, ValueError) as error:
        return PrimerStructureResult(name, None, reason=f"Structure engine unavailable. {error}")

    reason = _validateEntriesForStructure((forward, reverse))
    if reason:
        return PrimerStructureResult(name, None, reason=reason)
    if isCanceled is not None and isCanceled():
        return None
    return _evaluateStructure(name, lambda: engine.calcHeterodimer(forward.sequence, reverse.sequence))


def assessPrimerStructures(
    forward: PrimerEntry, reverse: PrimerEntry, chemistry: PrimerChemistry | None = None,
    *, isCanceled: Callable[[], bool] | None = None,
) -> tuple[PrimerStructureResult, ...]:
    """Check complete oligos in input orientation, without reading a template or changing either input."""
    checks = (
        ("Forward hairpin", "calcHairpin", (forward,)),
        ("Forward self-dimer", "calcHomodimer", (forward,)),
        ("Reverse hairpin", "calcHairpin", (reverse,)),
        ("Reverse self-dimer", "calcHomodimer", (reverse,)),
        ("Forward–reverse dimer", "calcHeterodimer", (forward, reverse)),
    )
    if isCanceled is not None and isCanceled():
        return ()
    try:
        engine = _thermoEngine(chemistry if chemistry is not None else _DEFAULT_CHEMISTRY)
    except (RuntimeError, ValueError) as error:
        return tuple(PrimerStructureResult(name, None, reason=f"Structure engine unavailable. {error}")
                     for name, _, _ in checks)

    methodCalls: dict[str, Callable[..., _RawStructure]] = {
        "calcHairpin": lambda entry: engine.calcHairpin(entry.sequence),
        "calcHomodimer": lambda entry: engine.calcHomodimer(entry.sequence),
        "calcHeterodimer": lambda left, right: engine.calcHeterodimer(left.sequence, right.sequence),
    }
    results = []
    for name, method, entries in checks:
        if isCanceled is not None and isCanceled():
            return ()
        reason = _validateEntriesForStructure(entries)
        if reason:
            results.append(PrimerStructureResult(name, None, reason=reason))
            continue
        results.append(_evaluateStructure(name, lambda m=method, es=entries: methodCalls[m](*es)))
    return tuple(results)


@dataclass(frozen=True, slots=True)
class IsothermalDuplexMetrics:
    """Thermal stability of a Gibson / HiFi overlap duplex at isothermal reaction conditions."""

    lengthBp: int
    gcPercent: float
    standardTmC: float | None
    tubeTmC: float | None
    dgAtTempKcal: float | None
    temperatureC: float = 50.0
    reason: str = ""


def assessIsothermalOverlap(
    sequence: str,
    *,
    temperatureC: float = 50.0,
    tubeChemistry: PrimerChemistry = ISOTHERMAL_GIBSON_CHEMISTRY,
    referenceChemistry: PrimerChemistry = NEB_OVERLAP_REFERENCE_CHEMISTRY,
) -> IsothermalDuplexMetrics:
    """Evaluate a DNA overlap duplex under standard NEB reference and 50°C isothermal tube conditions."""
    if type(temperatureC) not in (int, float) or not isfinite(temperatureC):
        return IsothermalDuplexMetrics(
            lengthBp=0,
            gcPercent=0.0,
            standardTmC=None,
            tubeTmC=None,
            dgAtTempKcal=None,
            temperatureC=50.0,
            reason="Reaction temperature must be a finite number.",
        )
    bases = sequence.strip().upper()
    if len(bases) < 2 or set(bases) - frozenset("ACGT"):
        return IsothermalDuplexMetrics(
            lengthBp=len(bases),
            gcPercent=0.0,
            standardTmC=None,
            tubeTmC=None,
            dgAtTempKcal=None,
            temperatureC=float(temperatureC),
            reason="Overlap thermodynamics require at least 2 definite DNA bases (A, C, G, T).",
        )
    gc = 100.0 * (bases.count("G") + bases.count("C")) / len(bases)
    isSelfComp = bases == reverse_complement(bases)
    try:
        refTm, _ = _computeDuplexTm(bases, referenceChemistry, selfcomp=isSelfComp)
        tubeTm, _ = _computeDuplexTm(bases, tubeChemistry, selfcomp=isSelfComp)

        # Exact SantaLucia nearest-neighbor ΔG°(T) for the paired overlap duplex at tube salt conditions.
        comp = "".join(_COMPLEMENT[b] for b in bases)
        dh, ds = _stemThermodynamics(bases, comp)
        i1Dh, i1Ds = _terminalInit(bases[0])
        i2Dh, i2Ds = _terminalInit(bases[-1])
        totalDh = dh + i1Dh + i2Dh
        totalDs = ds + i1Ds + i2Ds
        if isSelfComp:
            totalDs -= 1.4
        saltDs = _saltEntropyCorrection(bases, len(bases) - 1, totalDh, tubeChemistry)
        tempK = float(temperatureC) + 273.15
        dgAtTemp = totalDh - tempK * (totalDs + saltDs) / 1000.0
    except (ValueError, RuntimeError, OverflowError, KeyError) as error:
        return IsothermalDuplexMetrics(
            lengthBp=len(bases),
            gcPercent=gc,
            standardTmC=None,
            tubeTmC=None,
            dgAtTempKcal=None,
            temperatureC=float(temperatureC),
            reason=f"Overlap calculation unavailable. {error}",
        )
    return IsothermalDuplexMetrics(
        lengthBp=len(bases),
        gcPercent=gc,
        standardTmC=refTm if isfinite(refTm) else None,
        tubeTmC=tubeTm if isfinite(tubeTm) else None,
        dgAtTempKcal=dgAtTemp if isfinite(dgAtTemp) else None,
        temperatureC=float(temperatureC),
    )


def assessIsothermalHairpin(
    sequence: str,
    *,
    temperatureC: float = 50.0,
    chemistry: PrimerChemistry = ISOTHERMAL_GIBSON_CHEMISTRY,
    name: str = "Exposed 3′ overhang hairpin",
) -> PrimerStructureResult:
    """Fold an exposed single-stranded 3′ overhang window at isothermal assembly temperature."""
    bases = sequence.strip().upper()
    if len(bases) < 6 or set(bases) - frozenset("ACGT"):
        return PrimerStructureResult(name, False)
    engine = _SantaLuciaStructureEngine(chemistry, temperatureC=temperatureC)
    windows = (bases[:_MAX_STRUCTURE_NT], bases[-_MAX_STRUCTURE_NT:]) if len(bases) > _MAX_STRUCTURE_NT else (bases,)
    worst: PrimerStructureResult | None = None
    for window in windows:
        raw = engine.calcHairpin(window)
        candidate = PrimerStructureResult(
            name=name,
            predicted=raw.structureFound,
            tmC=raw.tmC if raw.structureFound else None,
            dg37=raw.dg37 if raw.structureFound else None,
        )
        if worst is None or (
            candidate.predicted
            and (
                not worst.predicted
                or (candidate.dg37 is not None and (worst.dg37 is None or candidate.dg37 < worst.dg37))
            )
        ):
            worst = candidate
    return worst if worst is not None else PrimerStructureResult(name, False)


def assessIsothermalCrossHybridization(
    seqA: str,
    seqB: str,
    *,
    temperatureC: float = 50.0,
    chemistry: PrimerChemistry = ISOTHERMAL_GIBSON_CHEMISTRY,
    name: str = "Cross-junction mis-annealing",
) -> PrimerStructureResult:
    """Screen two non-cognate exposed 3′ DNA tails for stable off-target duplexing at 50°C."""
    a = seqA.strip().upper()[-_MAX_STRUCTURE_NT:]
    b = seqB.strip().upper()[-_MAX_STRUCTURE_NT:]
    if len(a) < 6 or len(b) < 6 or (set(a) | set(b)) - frozenset("ACGT"):
        return PrimerStructureResult(name, False)
    engine = _SantaLuciaStructureEngine(chemistry, temperatureC=temperatureC)
    raw = engine.calcHeterodimer(a, b)
    return PrimerStructureResult(
        name=name,
        predicted=raw.structureFound,
        tmC=raw.tmC if raw.structureFound else None,
        dg37=raw.dg37 if raw.structureFound else None,
        threePrimeExtendable=raw.threePrimeExtendable,
        threePrimeTmC=raw.threePrimeTmC,
        threePrimeDg37=raw.threePrimeDg37,
    )
