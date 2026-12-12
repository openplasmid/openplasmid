"""NEB Golden Gate stoichiometry, pipette dilution guidance, and thermocycling schedules."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from math import isfinite
from typing import Literal

from openplasmid.domain.validation import isValidIdentity
from openplasmid.operations.gibson_stoichiometry import (
    DEFAULT_DSDNA_STOCK_NG_PER_UL,
    MIN_ACCURATE_PIPETTE_UL,
    dsDnaMolecularWeight,
)


GoldenGatePartMode = Literal[
    "digested_plasmid_or_fragment",
    "pcr",
    "dsdna_synthesis",
    "oligo_duplex",
]
GoldenGatePartRole = Literal["backbone", "insert"]
GoldenGateProtocolMode = Literal["one_pot", "digest_then_heat_kill"]

DEFAULT_GG_VECTOR_MASS_NG = 75.0
DEFAULT_GG_REACTION_VOLUME_UL = 20.0
DEFAULT_OLIGO_DUPLEX_UM = 0.15  # 150 nM (recommended 0.1-0.2 uM annealed working stock)
DEFAULT_T4_BUFFER_10X_UL = 2.0
DEFAULT_ENZYME_MIX_UL = 1.0
DEFAULT_PAQCI_ACTIVATOR_UL = 0.5


@dataclass(frozen=True, slots=True)
class GoldenGateThermocycleStep:
    """One step or repeating cycle in a Golden Gate thermal protocol."""

    phase: str
    cycles: int
    temperatureC: float
    durationText: str
    notes: str = ""


@dataclass(frozen=True, slots=True)
class GoldenGateProtocolSchedule:
    """Enzyme- and insert-count-specific bench thermocycling protocol."""

    enzymeName: str
    canonicalEnzyme: str
    protocolMode: GoldenGateProtocolMode
    insertCount: int
    digestTempC: float
    ligationTempC: float
    finalHoldTempC: float
    steps: tuple[GoldenGateThermocycleStep, ...]
    activatorNote: str | None
    heatInactivationNote: str | None
    summary: str


@dataclass(frozen=True, slots=True)
class GoldenGateStoichiometryInput:
    """DNA stock & ratio configuration for one Golden Gate assembly substrate."""

    partId: str
    label: str
    role: GoldenGatePartRole
    mode: GoldenGatePartMode
    lengthBp: int
    sequence: str = ""
    stockNgPerUl: float = DEFAULT_DSDNA_STOCK_NG_PER_UL
    molarConcentrationUm: float | None = None
    molarRatioOverride: float | None = None

    def __post_init__(self) -> None:
        if not isValidIdentity(self.partId) or not isValidIdentity(self.label):
            raise ValueError("Golden Gate stoichiometry part requires nonblank partId and label.")
        if self.role not in ("backbone", "insert"):
            raise ValueError(f"Unsupported part role: {self.role!r}.")
        if self.mode not in ("digested_plasmid_or_fragment", "pcr", "dsdna_synthesis", "oligo_duplex"):
            raise ValueError(f"Unsupported part mode: {self.mode!r}.")
        if type(self.lengthBp) is not int or self.lengthBp < 1:
            raise ValueError("Part lengthBp must be a positive integer.")
        if type(self.stockNgPerUl) not in (int, float) or not isfinite(self.stockNgPerUl) or self.stockNgPerUl <= 0:
            raise ValueError("Stock ng/uL must be positive and finite.")
        object.__setattr__(self, "stockNgPerUl", float(self.stockNgPerUl))
        if self.molarConcentrationUm is not None:
            if (
                type(self.molarConcentrationUm) not in (int, float)
                or not isfinite(self.molarConcentrationUm)
                or self.molarConcentrationUm <= 0
            ):
                raise ValueError("Molar concentration (uM) must be positive and finite.")
            object.__setattr__(self, "molarConcentrationUm", float(self.molarConcentrationUm))
        if self.molarRatioOverride is not None:
            if (
                type(self.molarRatioOverride) not in (int, float)
                or not isfinite(self.molarRatioOverride)
                or self.molarRatioOverride <= 0
            ):
                raise ValueError("Molar ratio override must be positive and finite.")
            object.__setattr__(self, "molarRatioOverride", float(self.molarRatioOverride))


@dataclass(frozen=True, slots=True)
class GoldenGateStoichiometryRow:
    """Calculated molar target and pipette volume for one tube component."""

    partId: str
    label: str
    role: GoldenGatePartRole
    mode: GoldenGatePartMode
    lengthBp: int
    molecularWeightDa: float
    molarRatio: float
    targetPmol: float
    targetMassNg: float
    stockDisplay: str
    volumeUl: float
    dilutionAdvice: str | None = None
    warnings: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class GoldenGateReactionMix:
    """Complete Golden Gate bench setup sheet."""

    enzymeName: str
    protocolMode: GoldenGateProtocolMode
    vectorMassNg: float
    vectorFmol: float
    reactionVolumeUl: float
    bufferVolumeUl: float
    enzymeVolumeUl: float
    activatorVolumeUl: float
    totalDnaVolumeUl: float
    waterVolumeUl: float
    rows: tuple[GoldenGateStoichiometryRow, ...]
    protocol: GoldenGateProtocolSchedule
    warnings: tuple[str, ...] = ()


def defaultGoldenGateRatio(role: GoldenGatePartRole, mode: GoldenGatePartMode) -> float:
    """Return NEB-aligned molar ratio relative to destination backbone (1.0x)."""
    if role == "backbone":
        return 1.0
    if mode == "digested_plasmid_or_fragment":
        return 1.0
    if mode in ("pcr", "dsdna_synthesis"):
        return 2.0
    return 3.0  # annealed oligo_duplex (2:1 - 5:1 range)


def buildGoldenGateProtocol(
    canonicalEnzyme: str,
    *,
    displayEnzyme: str = "",
    protocolMode: GoldenGateProtocolMode = "one_pot",
    insertCount: int = 1,
) -> GoldenGateProtocolSchedule:
    """Build exact NEB-aligned Golden Gate thermocycling protocol and enzyme-specific notices."""
    canonical = canonicalEnzyme.strip()
    shown = displayEnzyme.strip() or canonical
    canonKey = canonical.casefold()
    digestTemp = 42.0 if canonKey in ("bsmbi", "bfuai", "bsmai") else 37.0
    inactTemp = 60.0
    needs80CHeatKill = canonKey in ("bsmbi", "bfuai", "bsmai", "btgzi", "aari")
    nonHeatInactivatableNote = (
        f"{shown} is only partially or non-heat-inactivated; in two-step digest mode, perform DNA spin-column cleanup before T4 ligation."
        if canonKey in ("bfuai", "btgzi", "bsmbi")
        else f"Heat-inactivate at {'80 °C for 20 min' if needs80CHeatKill else '65 °C for 20 min'} before cooling to 16 °C ligation."
    )
    activatorNote = (
        "Include NEB PaqCI Activator oligonucleotide equimolar to PaqCI (AarI) enzyme per manufacturer instructions for complete cleavage."
        if canonKey == "aari"
        else None
    )

    nInserts = max(1, int(insertCount))
    steps: list[GoldenGateThermocycleStep] = []
    if protocolMode == "digest_then_heat_kill":
        steps.append(GoldenGateThermocycleStep(
            phase="Step 1: Type IIS Digestion",
            cycles=1,
            temperatureC=digestTemp,
            durationText="60 min",
            notes="Digest parts completely before enzyme inactivation (required when recreated/retained site cannot remain one-pot).",
        ))
        steps.append(GoldenGateThermocycleStep(
            phase="Step 1b: Heat-Inactivation / Cleanup",
            cycles=1,
            temperatureC=80.0 if needs80CHeatKill else 65.0,
            durationText="20 min",
            notes=nonHeatInactivatableNote,
        ))
        steps.append(GoldenGateThermocycleStep(
            phase="Step 2: Ligation (add T4 DNA Ligase + ATP buffer after cool-down)",
            cycles=1,
            temperatureC=16.0,
            durationText="60 min",
            notes="Final inactivation 65 °C 10 min before transformation.",
        ))
        summary = f"Two-step digest ({digestTemp:.0f} °C 60 min -> inactivate) + T4 ligation (16 °C 60 min)"
    else:
        if nInserts == 1:
            steps.append(GoldenGateThermocycleStep(
                phase="Isothermal or Rapid Cycling Assembly (1 insert)",
                cycles=1,
                temperatureC=digestTemp,
                durationText="15–60 min" if digestTemp == 37.0 else "60 min",
                notes="Single-insert reactions assemble cleanly in 5–15 min (or 30 cycles x [digest 1 min / 16 °C 1 min] for low-concentration fragments).",
            ))
            tierLabel = f"Single-insert one-pot ({digestTemp:.0f} °C 15–60 min -> 60 °C 5 min)"
        elif nInserts <= 4:
            steps.append(GoldenGateThermocycleStep(
                phase="Cycling Digest",
                cycles=30,
                temperatureC=digestTemp,
                durationText="1 min",
                notes="Repeated cleavage clears empty vector and recreates compatible 5' overhangs.",
            ))
            steps.append(GoldenGateThermocycleStep(
                phase="Cycling Ligation",
                cycles=30,
                temperatureC=16.0,
                durationText="1 min",
                notes="T4 DNA Ligase joins desired scarless product.",
            ))
            tierLabel = f"30 cycles x ({digestTemp:.0f} °C 1 min / 16 °C 1 min) -> 60 °C 5 min"
        elif nInserts <= 10:
            steps.append(GoldenGateThermocycleStep(
                phase="Cycling Digest",
                cycles=30,
                temperatureC=digestTemp,
                durationText="5 min",
                notes="5 min steps recommended for 5–10 inserts (1 min steps suffice for high-concentration 5–6 part builds).",
            ))
            steps.append(GoldenGateThermocycleStep(
                phase="Cycling Ligation",
                cycles=30,
                temperatureC=16.0,
                durationText="5 min",
                notes="Extended 16 °C dwell maximizes yield across 5–10 junctions.",
            ))
            tierLabel = f"30 cycles x ({digestTemp:.0f} °C 5 min / 16 °C 5 min) -> 60 °C 5 min"
        else:
            steps.append(GoldenGateThermocycleStep(
                phase="High-Complexity Cycling Digest",
                cycles=60,
                temperatureC=digestTemp,
                durationText="5 min",
                notes="60-cycle extended schedule for 11+ inserts.",
            ))
            steps.append(GoldenGateThermocycleStep(
                phase="High-Complexity Cycling Ligation",
                cycles=60,
                temperatureC=16.0,
                durationText="5 min",
                notes="Extended ligation cycle for complex multi-part assembly.",
            ))
            tierLabel = f"60 cycles x ({digestTemp:.0f} °C 5 min / 16 °C 5 min) -> 60 °C 5 min"

        steps.append(GoldenGateThermocycleStep(
            phase="Final Site-Clearing / Inactivation",
            cycles=1,
            temperatureC=inactTemp,
            durationText="5 min",
            notes="Cleaves residual unreacted enzyme sites and heat-inactivates T4 DNA Ligase."
            + (f" Optional 80 °C 20 min step if {shown} removal is desired." if needs80CHeatKill else ""),
        ))
        steps.append(GoldenGateThermocycleStep(
            phase="Hold",
            cycles=1,
            temperatureC=4.0,
            durationText="forever",
            notes="Store at 4 °C or -20 °C prior to transformation.",
        ))
        summary = tierLabel

    return GoldenGateProtocolSchedule(
        enzymeName=shown,
        canonicalEnzyme=canonical,
        protocolMode=protocolMode,
        insertCount=nInserts,
        digestTempC=digestTemp,
        ligationTempC=16.0,
        finalHoldTempC=inactTemp,
        steps=tuple(steps),
        activatorNote=activatorNote,
        heatInactivationNote=nonHeatInactivatableNote if protocolMode == "digest_then_heat_kill" else None,
        summary=summary,
    )


def calculateGoldenGateMix(
    parts: Sequence[GoldenGateStoichiometryInput],
    *,
    canonicalEnzyme: str,
    displayEnzyme: str = "",
    protocolMode: GoldenGateProtocolMode = "one_pot",
    vectorMassNg: float = DEFAULT_GG_VECTOR_MASS_NG,
    reactionVolumeUl: float = DEFAULT_GG_REACTION_VOLUME_UL,
) -> GoldenGateReactionMix:
    """Compute NEB Golden Gate molar ratios (75 ng / ~0.05 pmol vector), pipetting volumes, and protocol."""
    if not parts:
        raise ValueError("Golden Gate stoichiometry calculation requires at least one part.")
    if type(vectorMassNg) not in (int, float) or not isfinite(vectorMassNg) or vectorMassNg <= 0:
        raise ValueError("Destination vector mass must be a positive finite number (ng).")
    if type(reactionVolumeUl) not in (int, float) or not isfinite(reactionVolumeUl) or reactionVolumeUl < 5.0:
        raise ValueError("Reaction volume must be at least 5.0 uL.")

    vectorMass = float(vectorMassNg)
    rxnVol = float(reactionVolumeUl)

    backbone = next((part for part in parts if part.role == "backbone"), parts[0])
    vectorMw = dsDnaMolecularWeight(backbone.lengthBp, sequence=backbone.sequence)
    vectorPmol = (vectorMass * 1e-9 / vectorMw) * 1e12
    vectorFmol = vectorPmol * 1000.0

    rows: list[GoldenGateStoichiometryRow] = []
    warnings: list[str] = []
    totalDnaUl = 0.0

    for part in parts:
        ratio = (
            part.molarRatioOverride
            if part.molarRatioOverride is not None
            else defaultGoldenGateRatio(part.role, part.mode)
        )
        mwDa = dsDnaMolecularWeight(part.lengthBp, sequence=part.sequence)
        targetPmol = vectorPmol * ratio
        targetMassNg = vectorMass if (part.partId == backbone.partId and ratio == 1.0) else (targetPmol * mwDa / 1000.0)

        rowWarns: list[str] = []
        dilutionAdvice: str | None = None
        if part.mode == "oligo_duplex":
            # Default oligo duplex concentration is in uM (0.15 uM = 0.15 pmol/uL) unless ng/uL stock provided.
            uM = part.molarConcentrationUm if part.molarConcentrationUm is not None else DEFAULT_OLIGO_DUPLEX_UM
            # 1 uM = 1 pmol/uL
            volUl = targetPmol / uM
            stockDisplay = f"{uM:.2f} µM ({uM * 1000.0:.0f} nM)"
            if not 0.1 <= uM <= 0.25:
                rowWarns.append(
                    f"Pre-anneal sense/antisense oligos to 0.1–0.2 µM duplex working stock "
                    f"(currently {uM:.2f} µM)."
                )
        else:
            volUl = targetMassNg / part.stockNgPerUl
            stockDisplay = f"{part.stockNgPerUl:.1f} ng/µL"

        if volUl < MIN_ACCURATE_PIPETTE_UL:
            factor = 10 if volUl < 0.2 else 5
            dilutedVol = volUl * factor
            if part.mode == "oligo_duplex":
                uM = part.molarConcentrationUm if part.molarConcentrationUm is not None else DEFAULT_OLIGO_DUPLEX_UM
                advice = f"Dilute {uM:.2f} µM stock 1:{factor} to {uM / factor:.3f} µM and pipette {dilutedVol:.2f} µL."
            else:
                advice = (
                    f"Dilute {part.stockNgPerUl:.1f} ng/µL stock 1:{factor} to "
                    f"{part.stockNgPerUl / factor:.1f} ng/µL and pipette {dilutedVol:.2f} µL."
                )
            dilutionAdvice = advice
            rowWarns.append(
                f"{part.label}: calculated volume ({volUl:.2f} µL) is below 0.5 µL; {advice}"
            )
            warnings.append(rowWarns[-1])

        totalDnaUl += volUl
        rows.append(GoldenGateStoichiometryRow(
            partId=part.partId,
            label=part.label,
            role=part.role,
            mode=part.mode,
            lengthBp=part.lengthBp,
            molecularWeightDa=mwDa,
            molarRatio=ratio,
            targetPmol=targetPmol,
            targetMassNg=targetMassNg,
            stockDisplay=stockDisplay,
            volumeUl=volUl,
            dilutionAdvice=dilutionAdvice,
            warnings=tuple(rowWarns),
        ))

    bufferUl = DEFAULT_T4_BUFFER_10X_UL * (rxnVol / DEFAULT_GG_REACTION_VOLUME_UL)
    enzymeUl = DEFAULT_ENZYME_MIX_UL * (rxnVol / DEFAULT_GG_REACTION_VOLUME_UL)
    activatorUl = (
        DEFAULT_PAQCI_ACTIVATOR_UL * (rxnVol / DEFAULT_GG_REACTION_VOLUME_UL)
        if canonicalEnzyme.strip().casefold() == "aari"
        else 0.0
    )
    waterUl = rxnVol - bufferUl - enzymeUl - activatorUl - totalDnaUl
    if waterUl < -1e-9:
        warnings.append(
            f"Total DNA + reagent volume exceeds {rxnVol:.1f} µL by {-waterUl:.2f} µL; "
            "concentrate DNA stocks or scale reaction volume to 25–30 µL."
        )

    insertCount = sum(1 for p in parts if p.role == "insert")
    schedule = buildGoldenGateProtocol(
        canonicalEnzyme,
        displayEnzyme=displayEnzyme,
        protocolMode=protocolMode,
        insertCount=max(1, insertCount),
    )
    return GoldenGateReactionMix(
        enzymeName=displayEnzyme or canonicalEnzyme,
        protocolMode=protocolMode,
        vectorMassNg=vectorMass,
        vectorFmol=vectorFmol,
        reactionVolumeUl=rxnVol,
        bufferVolumeUl=bufferUl,
        enzymeVolumeUl=enzymeUl,
        activatorVolumeUl=activatorUl,
        totalDnaVolumeUl=totalDnaUl,
        waterVolumeUl=waterUl,
        rows=tuple(rows),
        protocol=schedule,
        warnings=tuple(warnings),
    )
