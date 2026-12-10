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
_STRUCTURE_ENGINE_VERSION = "1.1"

_COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}

# SantaLucia & Hicks (2004) DNA hairpin loop initiation ΔG°37 (kcal/mol) for 3–9 nt loops.
_HAIRPIN_LOOP_DG37 = {
    3: 3.5,
    4: 3.5,
    5: 3.3,
    6: 4.0,
    7: 4.2,
    8: 4.3,
    9: 4.5,
}
# Average internal 1x1 mismatch enthalpy/entropy penalty (SantaLucia & Hicks 2004)
# used only when bridging two flanking Watson-Crick stems lowers overall ΔG°37.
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
    """Return effective monovalent Na+ molarity using von Ahsen et al. (2001)."""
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
        corr = MeltingTemp.salt_correction(
            Na=chemistry.monovalentMm,
            K=0,
            Tris=0,
            Mg=chemistry.magnesiumMm,
            dNTPs=chemistry.dntpMm,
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


def _wcStack(topLeft: str, topRight: str, bottomLeft: str, bottomRight: str) -> tuple[float, float]:
    """Return (ΔH kcal/mol, ΔS cal/mol/K) for a Watson-Crick nearest-neighbor step."""
    key = f"{topLeft}{topRight}/{bottomLeft}{bottomRight}"
    if key in MeltingTemp.DNA_NN3:
        return MeltingTemp.DNA_NN3[key]
    revKey = f"{bottomRight}{bottomLeft}/{topRight}{topLeft}"
    return MeltingTemp.DNA_NN3[revKey]


def _stemThermodynamics(topStrand: str, bottomStrand: str) -> tuple[float, float]:
    """Sum SantaLucia DNA_NN3 nearest-neighbor ΔH and ΔS for a Watson-Crick stem."""
    dh = 0.0
    ds = 0.0
    for idx in range(len(topStrand) - 1):
        stepDh, stepDs = _wcStack(
            topStrand[idx], topStrand[idx + 1], bottomStrand[idx], bottomStrand[idx + 1],
        )
        dh += stepDh
        ds += stepDs
    return dh, ds


def _terminalInit(base: str) -> tuple[float, float]:
    return MeltingTemp.DNA_NN3["init_A/T"] if base in ("A", "T") else MeltingTemp.DNA_NN3["init_G/C"]


def _mismatchPenalty(
    leftTop: str, mmTop: str, rightTop: str,
    leftBot: str, mmBot: str, rightBot: str,
) -> tuple[float, float]:
    """Look up SantaLucia DNA_IMM1 internal 1x1 mismatch enthalpy/entropy for two flanking WC pairs."""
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
            _HAIRPIN_LOOP_DG37[9]
            + 2.44 * _GAS_CONSTANT_CAL * _STRUCTURE_TEMPERATURE_K * log(loopLength / 9.0) / 1000.0
        )
    # Loop initiation is entropically driven (ΔH = 0, ΔS = -ΔG37 / T_ref).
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
        for loopStart in range(2, length - _MIN_HAIRPIN_LOOP - 1):
            maxLoopEnd = min(length - 2, loopStart + _STRUCTURE_MAX_LOOP)
            for loopEnd in range(loopStart + _MIN_HAIRPIN_LOOP, maxLoopEnd + 1):
                loopLength = loopEnd - loopStart
                leftIdx = loopStart - 1
                rightIdx = loopEnd
                stemLength = 0
                stemDh = 0.0
                stemDs = 0.0
                prevTop = ""
                prevBot = ""
                loopClosingTop = ""
                mismatchUsed = False
                while leftIdx >= 0 and rightIdx < length:
                    outerTop = sequence[leftIdx]
                    outerBot = sequence[rightIdx]
                    if _COMPLEMENT[outerTop] == outerBot:
                        if stemLength == 0:
                            loopClosingTop = outerTop
                        else:
                            stepDh, stepDs = _wcStack(outerTop, prevTop, outerBot, prevBot)
                            stemDh += stepDh
                            stemDs += stepDs
                        prevTop = outerTop
                        prevBot = outerBot
                        leftIdx -= 1
                        rightIdx += 1
                        stemLength += 1
                    elif (
                        not mismatchUsed
                        and stemLength >= 2
                        and leftIdx >= 2
                        and rightIdx + 2 < length
                        and _COMPLEMENT[sequence[leftIdx - 1]] == sequence[rightIdx + 1]
                        and _COMPLEMENT[sequence[leftIdx - 2]] == sequence[rightIdx + 2]
                    ):
                        # Bridge a single 1x1 internal mismatch when >= 2 WC pairs flank both sides.
                        nextTop = sequence[leftIdx - 1]
                        nextBot = sequence[rightIdx + 1]
                        mmDh, mmDs = _mismatchPenalty(
                            nextTop, outerTop, prevTop, nextBot, outerBot, prevBot,
                        )
                        stemDh += mmDh
                        stemDs += mmDs
                        prevTop = nextTop
                        prevBot = nextBot
                        leftIdx -= 2
                        rightIdx += 2
                        stemLength += 2
                        mismatchUsed = True
                        outerTop = nextTop
                    else:
                        break
                    if stemLength < 2:
                        continue
                    # Unimolecular hairpin uses loop initiation (not bimolecular strand initiation),
                    # plus the SantaLucia terminal A-T end penalty if the outer closing pair is A/T.
                    endDh, endDs = (2.2, 6.9) if outerTop in ("A", "T") else (0.0, 0.0)
                    loopDh, loopDs = _hairpinLoopPenalty(loopLength)
                    # Closing A-T pair adjacent to the hairpin loop carries a slight penalty.
                    closeDh, closeDs = (0.5, 0.0) if loopClosingTop in ("A", "T") else (0.0, 0.0)
                    totalDh = stemDh + endDh + loopDh + closeDh
                    saltDs = _saltEntropyCorrection(
                        sequence[leftIdx + 1 : loopStart] + sequence[loopEnd : rightIdx],
                        stemLength - 1,
                        totalDh,
                        self._chemistry,
                        lnNaEq=self._lnNaEq,
                    )
                    totalDs = stemDs + endDs + loopDs + closeDs + saltDs
                    if totalDh >= 0.0 or totalDs >= 0.0:
                        continue
                    dgT = totalDh - self._temperatureK * totalDs / 1000.0
                    tmC = (totalDh * 1000.0) / totalDs - 273.15
                    minTm = max(_HAIRPIN_MIN_TM_C, self._temperatureC)
                    if not (dgT < 0.0 and tmC >= minTm):
                        continue
                    if best is None or (best.dg37 is not None and dgT < best.dg37):
                        best = _RawStructure(True, tmC, dgT)
        if best is None:
            return _RawStructure(False)
        return best

    def _dimerStructure(self, seqA: str, seqB: str, *, homodimer: bool) -> _RawStructure:
        lenA = len(seqA)
        revB = seqB[::-1]
        lenB = len(revB)
        best: _RawStructure | None = None
        bestThreePrime: _RawStructure | None = None
        concFactor = self._dnaM if homodimer else (self._dnaM / 4.0)
        concEntropy = _GAS_CONSTANT_CAL * log(concFactor)

        for offset in range(-(lenB - 1), lenA):
            startA = max(0, offset)
            startB = max(0, -offset)
            overlap = min(lenA - startA, lenB - startB)
            if overlap < 2:
                continue
            matches = [
                _COMPLEMENT[seqA[startA + k]] == revB[startB + k]
                for k in range(overlap)
            ]
            # Extract contiguous Watson-Crick runs of length >= 2.
            runs: list[tuple[int, int]] = []
            idx = 0
            while idx < overlap:
                if matches[idx]:
                    runStart = idx
                    while idx < overlap and matches[idx]:
                        idx += 1
                    if idx - runStart >= 2:
                        runs.append((runStart, idx))
                else:
                    idx += 1
            if not runs:
                continue

            # Evaluate individual contiguous runs and pairs bridged by a single 1x1 mismatch.
            candidates: list[tuple[list[tuple[int, int]], int]] = [([run], 0) for run in runs]
            for rIdx in range(len(runs) - 1):
                if runs[rIdx + 1][0] - runs[rIdx][1] == 1:
                    candidates.append(([runs[rIdx], runs[rIdx + 1]], 1))

            for segmentList, mismatchCount in candidates:
                totalDh = 0.0
                totalDs = 0.0
                for segStart, segEnd in segmentList:
                    topSeg = seqA[startA + segStart : startA + segEnd]
                    botSeg = revB[startB + segStart : startB + segEnd]
                    segDh, segDs = _stemThermodynamics(topSeg, botSeg)
                    totalDh += segDh
                    totalDs += segDs
                firstSegStart = segmentList[0][0]
                lastSegEnd = segmentList[-1][1]
                firstTop = seqA[startA + firstSegStart]
                lastTop = seqA[startA + lastSegEnd - 1]
                init1Dh, init1Ds = _terminalInit(firstTop)
                init2Dh, init2Ds = _terminalInit(lastTop)
                if mismatchCount == 1 and len(segmentList) == 2:
                    mmPos = segmentList[0][1]
                    mmDh, mmDs = _mismatchPenalty(
                        seqA[startA + mmPos - 1], seqA[startA + mmPos], seqA[startA + mmPos + 1],
                        revB[startB + mmPos - 1], revB[startB + mmPos], revB[startB + mmPos + 1],
                    )
                    totalDh += init1Dh + init2Dh + mmDh
                    totalDs += init1Ds + init2Ds + mmDs
                else:
                    totalDh += init1Dh + init2Dh + mismatchCount * _INTERNAL_MISMATCH_DH
                    totalDs += init1Ds + init2Ds + mismatchCount * _INTERNAL_MISMATCH_DS
                # Symmetry entropy correction for self-complementary homodimer stems.
                if homodimer and mismatchCount == 0 and len(segmentList) == 1:
                    segStart, segEnd = segmentList[0]
                    topSeg = seqA[startA + segStart : startA + segEnd]
                    if reverse_complement(topSeg) == topSeg:
                        totalDs -= 1.4
                spanLength = lastSegEnd - firstSegStart
                saltDs = _saltEntropyCorrection(
                    seqA[startA + firstSegStart : startA + lastSegEnd],
                    spanLength - 1,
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
                a3Extendable = (startA + lastSegEnd == lenA) and (startB + lastSegEnd < lenB)
                b3Extendable = (startB + firstSegStart == 0) and (startA + firstSegStart > 0)
                threePrimeExtendable = a3Extendable or b3Extendable

                isThreePrime = (
                    threePrimeExtendable
                    and dgT <= _THREE_PRIME_DIMER_MAX_DG37
                    and tmC >= _THREE_PRIME_DIMER_MIN_TM_C
                )
                if isThreePrime:
                    if bestThreePrime is None or (bestThreePrime.dg37 is not None and dgT < bestThreePrime.dg37):
                        bestThreePrime = _RawStructure(True, tmC, dgT, True, tmC, dgT)

                if dgT < 0.0 and tmC >= _DIMER_MIN_TM_C:
                    if best is None or (best.dg37 is not None and dgT < best.dg37):
                        best = _RawStructure(
                            True, tmC, dgT, isThreePrime,
                            tmC if isThreePrime else None,
                            dgT if isThreePrime else None,
                        )

        if best is None:
            return bestThreePrime if bestThreePrime is not None else _RawStructure(False)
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


def _computeDuplexTm(
    bases: str, conditions: PrimerChemistry, *, templateComplement: str | None = None,
) -> tuple[float, str]:
    saltcorr = _SALT_CORR_CODE.get(conditions.saltModel, 5)
    if len(bases) <= _NN_TM_MAX_NT:
        model = _NN_MODEL
        halfConcentration = conditions.primerNm / 2
        kwargs = dict(
            nn_table=MeltingTemp.DNA_NN3, strict=True, selfcomp=False,
            dnac1=halfConcentration,
            dnac2=halfConcentration,
            Na=conditions.monovalentMm, K=0, Tris=0, Mg=conditions.magnesiumMm,
            dNTPs=conditions.dntpMm, saltcorr=saltcorr,
        )
        if templateComplement is not None:
            kwargs["c_seq"] = templateComplement
            kwargs["imm_table"] = MeltingTemp.DNA_IMM1
            kwargs["tmm_table"] = MeltingTemp.DNA_TMM1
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
    if templateComplement is not None and len(templateComplement) != len(bases):
        return PrimerMeltingEstimate(reason="Template complement must match the annealing length.")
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
        tmC, model = _computeDuplexTm(bases, conditions)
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
    try:
        refTm, _ = _computeDuplexTm(bases, referenceChemistry)
        tubeTm, _ = _computeDuplexTm(bases, tubeChemistry)

        # Exact SantaLucia nearest-neighbor ΔG°(T) for the paired overlap duplex at tube salt conditions.
        comp = "".join(_COMPLEMENT[b] for b in bases)
        dh, ds = _stemThermodynamics(bases, comp)
        i1Dh, i1Ds = _terminalInit(bases[0])
        i2Dh, i2Ds = _terminalInit(bases[-1])
        totalDh = dh + i1Dh + i2Dh
        totalDs = ds + i1Ds + i2Ds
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
