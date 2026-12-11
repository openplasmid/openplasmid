"""Offline NEBioCalculator-compatible molar ratio and pipetting stoichiometry for Gibson / HiFi."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from math import isfinite
from typing import Literal

from openplasmid.domain.validation import isValidIdentity


GibsonKit = Literal["nebuilder_hifi", "classic_gibson"]
GibsonPartMode = Literal["digest", "pcr", "dsdna_fragment", "ssdna_bridge"]
GibsonPartRole = Literal["backbone", "insert"]

# NEB anhydrous sodium-free average dsDNA base-pair mass (matching NEBioCalculator v1.15+).
_NEB_DSDNA_BP_DA = 617.96
_NEB_DSDNA_END_DA = 36.04

# Exact anhydrous single-stranded DNA nucleotide residue weights (g/mol).
_SSDNA_BASE_DA = {
    "A": 313.21,
    "T": 304.20,
    "C": 289.18,
    "G": 329.21,
}
_SSDNA_AVG_NT_DA = 308.95
_SSDNA_END_OFFSET_DA = 61.96

DEFAULT_VECTOR_MASS_NG = 50.0
DEFAULT_REACTION_VOLUME_UL = 20.0
DEFAULT_DSDNA_STOCK_NG_PER_UL = 25.0
DEFAULT_SSDNA_STOCK_NG_PER_UL = 50.0
MIN_ACCURATE_PIPETTE_UL = 0.5


def dsDnaMolecularWeight(lengthBp: int, *, sequence: str = "") -> float:
    """Return dsDNA molecular weight in Da (NEBioCalculator formula, or exact base sum if provided)."""
    if type(lengthBp) is not int or lengthBp < 1:
        raise ValueError("dsDNA length must be a positive integer.")
    if sequence:
        seq = sequence.strip().upper()
        if len(seq) == lengthBp and set(seq).issubset({"A", "C", "G", "T"}):
            # Each A-T pair sums to 313.21 + 304.20 = 617.41 Da; G-C sums to 329.21 + 289.18 = 618.39 Da.
            gcCount = seq.count("G") + seq.count("C")
            atCount = lengthBp - gcCount
            return atCount * 617.41 + gcCount * 618.39 + _NEB_DSDNA_END_DA
    return lengthBp * _NEB_DSDNA_BP_DA + _NEB_DSDNA_END_DA


def ssDnaMolecularWeight(lengthNt: int, *, sequence: str = "") -> float:
    """Return single-stranded DNA oligo molecular weight in Da."""
    if type(lengthNt) is not int or lengthNt < 1:
        raise ValueError("ssDNA length must be a positive integer.")
    if sequence:
        seq = sequence.strip().upper()
        if len(seq) == lengthNt and set(seq).issubset(_SSDNA_BASE_DA):
            return max(100.0, sum(_SSDNA_BASE_DA[base] for base in seq) - _SSDNA_END_OFFSET_DA)
    return max(100.0, lengthNt * _SSDNA_AVG_NT_DA - _SSDNA_END_OFFSET_DA)


def defaultMolarRatio(
    role: GibsonPartRole,
    mode: GibsonPartMode,
    *,
    totalPartCount: int,
    lengthNt: int | None = None,
) -> float:
    """Return NEB-recommended insert:vector molar ratio for a Gibson / HiFi assembly part."""
    if role == "backbone":
        return 1.0
    if mode == "ssdna_bridge":
        return 5.0
    if lengthNt is not None and lengthNt < 200:
        return 5.0
    if totalPartCount >= 4:
        return 1.0
    return 2.0


def recommendedIncubationMinutes(
    totalPartCount: int,
    *,
    hasSsDnaBridge: bool = False,
    maxProductBp: int = 0,
) -> int:
    """Return NEB-recommended 50 °C incubation duration in minutes."""
    if totalPartCount >= 4 or hasSsDnaBridge or maxProductBp > 10_000:
        return 60
    return 15


@dataclass(frozen=True, slots=True)
class GibsonStoichiometryPartInput:
    """One prepared DNA fragment entering a wet-lab Gibson / HiFi reaction."""

    partId: str
    label: str
    role: GibsonPartRole
    mode: GibsonPartMode
    lengthNt: int
    sequence: str = ""
    stockNgPerUl: float = DEFAULT_DSDNA_STOCK_NG_PER_UL
    molarRatioOverride: float | None = None

    def __post_init__(self) -> None:
        if not isValidIdentity(self.partId) or not isValidIdentity(self.label):
            raise ValueError("Stoichiometry part requires nonblank partId and label.")
        if self.role not in ("backbone", "insert"):
            raise ValueError(f"Unsupported part role: {self.role!r}.")
        if self.mode not in ("digest", "pcr", "dsdna_fragment", "ssdna_bridge"):
            raise ValueError(f"Unsupported part mode: {self.mode!r}.")
        if type(self.lengthNt) is not int or self.lengthNt < 1:
            raise ValueError("Part length must be a positive integer.")
        if type(self.stockNgPerUl) not in (int, float) or not isfinite(self.stockNgPerUl) or self.stockNgPerUl <= 0:
            raise ValueError("Stock DNA concentration must be a positive finite number (ng/µL).")
        object.__setattr__(self, "stockNgPerUl", float(self.stockNgPerUl))
        if self.molarRatioOverride is not None:
            if (
                type(self.molarRatioOverride) not in (int, float)
                or not isfinite(self.molarRatioOverride)
                or self.molarRatioOverride <= 0
            ):
                raise ValueError("Molar ratio override must be a positive finite number.")
            object.__setattr__(self, "molarRatioOverride", float(self.molarRatioOverride))


@dataclass(frozen=True, slots=True)
class GibsonStoichiometryPartRow:
    """Calculated molar mass, target ng, and pipetting µL for one reaction tube component."""

    partId: str
    label: str
    role: GibsonPartRole
    mode: GibsonPartMode
    lengthNt: int
    molecularWeightDa: float
    molarRatio: float
    targetPmol: float
    targetMassNg: float
    stockNgPerUl: float
    volumeUl: float
    warnings: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class GibsonReactionMix:
    """Complete wet-lab Gibson / HiFi 2X reaction pipetting sheet."""

    kit: GibsonKit
    vectorMassNg: float
    reactionVolumeUl: float
    masterMixVolumeUl: float
    totalDnaVolumeUl: float
    waterVolumeUl: float
    totalDnaPmol: float
    incubationTempC: float
    incubationMinutes: int
    rows: tuple[GibsonStoichiometryPartRow, ...]
    warnings: tuple[str, ...] = ()

    @property
    def hasVolumeOverflow(self) -> bool:
        return self.waterVolumeUl < -1e-9


def calculateGibsonStoichiometry(
    parts: Sequence[GibsonStoichiometryPartInput],
    *,
    vectorMassNg: float = DEFAULT_VECTOR_MASS_NG,
    reactionVolumeUl: float = DEFAULT_REACTION_VOLUME_UL,
    kit: GibsonKit = "nebuilder_hifi",
    globalInsertRatio: float | None = None,
) -> GibsonReactionMix:
    """Compute NEBioCalculator-grade pmol, ng, µL DNA, 2X Master Mix, and water volumes."""
    if not parts:
        raise ValueError("Gibson stoichiometry requires at least one DNA part.")
    if type(vectorMassNg) not in (int, float) or not isfinite(vectorMassNg) or vectorMassNg <= 0:
        raise ValueError("Vector mass must be a positive finite value in ng.")
    if type(reactionVolumeUl) not in (int, float) or not isfinite(reactionVolumeUl) or reactionVolumeUl < 4.0:
        raise ValueError("Reaction volume must be at least 4.0 µL.")
    if kit not in ("nebuilder_hifi", "classic_gibson"):
        raise ValueError(f"Unsupported Gibson kit: {kit!r}.")
    if globalInsertRatio is not None and (
        type(globalInsertRatio) not in (int, float) or not isfinite(globalInsertRatio) or globalInsertRatio <= 0
    ):
        raise ValueError("Global insert ratio must be a positive finite number.")

    partList = tuple(parts)
    backbone = next((item for item in partList if item.role == "backbone"), partList[0])
    backboneMw = (
        ssDnaMolecularWeight(backbone.lengthNt, sequence=backbone.sequence)
        if backbone.mode == "ssdna_bridge"
        else dsDnaMolecularWeight(backbone.lengthNt, sequence=backbone.sequence)
    )
    vectorPmol = (float(vectorMassNg) * 1000.0) / backboneMw

    totalCount = len(partList)
    masterMixUl = float(reactionVolumeUl) / 2.0
    rows: list[GibsonStoichiometryPartRow] = []
    mixWarnings: list[str] = []

    scale = float(reactionVolumeUl) / DEFAULT_REACTION_VOLUME_UL
    scaledLowVecNg = 50.0 * scale
    scaledHighVecNg = 100.0 * scale
    if vectorMassNg < scaledLowVecNg - 1e-9 or vectorMassNg > scaledHighVecNg + 1e-9:
        if abs(scale - 1.0) < 1e-6:
            mixWarnings.append(
                f"Vector input ({vectorMassNg:.1f} ng) is outside NEB's typical 50–100 ng recommendation."
            )
        else:
            mixWarnings.append(
                f"Vector input ({vectorMassNg:.1f} ng) is outside NEB's volume-scaled "
                f"{scaledLowVecNg:.0f}–{scaledHighVecNg:.0f} ng (50–100 ng per 20 µL) recommendation."
            )

    totalDnaUl = 0.0
    totalPmol = 0.0
    dsDnaPmol = 0.0
    dsDnaCount = 0
    hasSsDnaBridge = False
    for item in partList:
        mw = (
            ssDnaMolecularWeight(item.lengthNt, sequence=item.sequence)
            if item.mode == "ssdna_bridge"
            else dsDnaMolecularWeight(item.lengthNt, sequence=item.sequence)
        )
        if item.mode == "ssdna_bridge":
            hasSsDnaBridge = True
        else:
            dsDnaCount += 1
        if item is backbone or item.role == "backbone":
            ratio = 1.0
        elif item.molarRatioOverride is not None:
            ratio = item.molarRatioOverride
        elif item.mode == "ssdna_bridge":
            ratio = 5.0
        elif globalInsertRatio is not None:
            ratio = float(globalInsertRatio)
        else:
            ratio = defaultMolarRatio(
                item.role, item.mode, totalPartCount=totalCount, lengthNt=item.lengthNt,
            )

        targetPmol = vectorPmol * ratio
        targetNg = (targetPmol * mw) / 1000.0
        volumeUl = targetNg / item.stockNgPerUl
        rowWarnings: list[str] = []
        if volumeUl < MIN_ACCURATE_PIPETTE_UL:
            diluted10 = volumeUl * 10.0
            diluted5 = volumeUl * 5.0
            if MIN_ACCURATE_PIPETTE_UL - 1e-9 <= diluted10 <= masterMixUl + 1e-9:
                msg = (
                    f"{item.label}: required volume ({volumeUl:.2f} µL) is below 0.5 µL; "
                    f"prepare a 1:10 working dilution (1 µL stock + 9 µL H₂O) and pipette {diluted10:.2f} µL."
                )
            elif diluted10 > masterMixUl + 1e-9:
                if MIN_ACCURATE_PIPETTE_UL - 1e-9 <= diluted5 <= masterMixUl + 1e-9:
                    msg = (
                        f"{item.label}: required volume ({volumeUl:.2f} µL) is below 0.5 µL; "
                        f"prepare a 1:5 working dilution (1 µL stock + 4 µL H₂O) and pipette {diluted5:.2f} µL "
                        f"(a 1:10 dilution would require {diluted10:.2f} µL, which exceeds {masterMixUl:.2f} µL DNA allowance)."
                    )
                else:
                    msg = (
                        f"{item.label}: required volume ({volumeUl:.2f} µL) is below 0.5 µL; "
                        f"prepare a 1:10 working dilution ({diluted10:.2f} µL) exceeds {masterMixUl:.2f} µL DNA allowance; "
                        "increase reaction volume or adjust stock concentration."
                    )
            else:
                diluted100 = volumeUl * 100.0
                if MIN_ACCURATE_PIPETTE_UL - 1e-9 <= diluted100 <= masterMixUl + 1e-9:
                    msg = (
                        f"{item.label}: required volume ({volumeUl:.2f} µL) is below 0.5 µL; "
                        f"prepare a 1:100 working dilution (1 µL stock + 99 µL H₂O) and pipette {diluted100:.2f} µL."
                    )
                else:
                    msg = (
                        f"{item.label}: required volume ({volumeUl:.2f} µL) is below 0.5 µL; "
                        f"prepare a 1:10 working dilution (1 µL stock + 9 µL H₂O) -> {diluted10:.2f} µL "
                        "(still below 0.5 µL; dilute stock further)."
                    )
            rowWarnings.append(msg)
            mixWarnings.append(msg)
        rows.append(GibsonStoichiometryPartRow(
            partId=item.partId,
            label=item.label,
            role=item.role,
            mode=item.mode,
            lengthNt=item.lengthNt,
            molecularWeightDa=mw,
            molarRatio=ratio,
            targetPmol=targetPmol,
            targetMassNg=targetNg,
            stockNgPerUl=item.stockNgPerUl,
            volumeUl=volumeUl,
            warnings=tuple(rowWarnings),
        ))
        totalDnaUl += volumeUl
        totalPmol += targetPmol
        if item.mode != "ssdna_bridge":
            dsDnaPmol += targetPmol

    waterUl = float(reactionVolumeUl) - masterMixUl - totalDnaUl
    if waterUl < -1e-9:
        mixWarnings.append(
            f"Total DNA volume ({totalDnaUl:.2f} µL) exceeds the {masterMixUl:.1f} µL DNA allowance "
            f"for a {reactionVolumeUl:.1f} µL reaction; concentrate DNA stocks or increase reaction volume."
        )
    elif waterUl < 0.0:
        waterUl = 0.0

    # Normalize NEB dsDNA pmol bounds (0.03–0.20 for 2–3 fragments, 0.20–0.50 for 4+ fragments;
    # 0.02 overall floor) to a 20 µL reaction equivalent, excluding ssDNA bridge oligos.
    checkedPmol = dsDnaPmol if dsDnaCount > 0 else totalPmol
    lowPmol = 0.02 * scale
    highPmol = (0.50 if dsDnaCount >= 4 else 0.25) * scale
    if dsDnaCount >= 4 and checkedPmol < 0.20 * scale and checkedPmol >= lowPmol:
        mixWarnings.append(
            f"Total dsDNA ({checkedPmol:.3f} pmol) is below NEB's 4+ fragment optimum ({0.20 * scale:.2f}–{0.50 * scale:.2f} pmol)."
        )
    if checkedPmol < lowPmol:
        mixWarnings.append(
            f"Total DNA ({checkedPmol:.3f} pmol) is below NEB's recommended minimum ({lowPmol:.2f} pmol)."
        )
    elif checkedPmol > highPmol:
        mixWarnings.append(
            f"Total DNA ({checkedPmol:.3f} pmol) exceeds NEB's recommended maximum ({highPmol:.2f} pmol); "
            "excess DNA can reduce assembly efficiency."
        )

    approxProductBp = sum(item.lengthNt for item in partList)
    return GibsonReactionMix(
        kit=kit,
        vectorMassNg=float(vectorMassNg),
        reactionVolumeUl=float(reactionVolumeUl),
        masterMixVolumeUl=masterMixUl,
        totalDnaVolumeUl=totalDnaUl,
        waterVolumeUl=waterUl,
        totalDnaPmol=totalPmol,
        incubationTempC=50.0,
        incubationMinutes=recommendedIncubationMinutes(
            totalCount, hasSsDnaBridge=hasSsDnaBridge, maxProductBp=approxProductBp,
        ),
        rows=tuple(rows),
        warnings=tuple(dict.fromkeys(mixWarnings)),
    )
