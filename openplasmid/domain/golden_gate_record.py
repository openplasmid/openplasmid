"""User-documented provenance and reconstructable design snapshots for saved Golden Gate constructs."""

from __future__ import annotations

from collections.abc import Set as AbstractSet
from dataclasses import dataclass
import math
from typing import Literal

from openplasmid.domain.validation import isValidIdentity


GoldenGateSnapshotPartRole = Literal["backbone", "insert"]


@dataclass(frozen=True, slots=True)
class GoldenGateRecordParent:
    """One parent slot entry on a saved Golden Gate construct preserving slot_ordinal and part_role."""

    slotOrdinal: int
    partRole: GoldenGateSnapshotPartRole
    parentRevisionId: str

    def __post_init__(self) -> None:
        if type(self.slotOrdinal) is not int or self.slotOrdinal < 0:
            raise ValueError("GoldenGateRecordParent slotOrdinal must be a non-negative integer.")
        if self.partRole not in ("backbone", "insert"):
            raise ValueError(f"Unsupported Golden Gate part role: {self.partRole!r}.")
        if not isValidIdentity(self.parentRevisionId):
            raise ValueError("GoldenGateRecordParent requires a valid parentRevisionId.")


@dataclass(frozen=True, slots=True)
class GoldenGateRecord:
    """Identify a Golden Gate product revision and its ordered parent slots with explicit roles."""

    revisionId: str
    parents: tuple[GoldenGateRecordParent, ...] = ()

    def __post_init__(self) -> None:
        if not isValidIdentity(self.revisionId):
            raise ValueError("A Golden Gate record requires a valid product revisionId.")
        if type(self.parents) is not tuple or any(
            type(parent) is not GoldenGateRecordParent for parent in self.parents
        ):
            raise ValueError("Golden Gate record parents must be a tuple of GoldenGateRecordParent.")
        seenSlots: set[int] = set()
        lastOrdinal = -1
        for parent in self.parents:
            if parent.parentRevisionId == self.revisionId:
                raise ValueError("A Golden Gate record cannot list its product as a parent.")
            if parent.slotOrdinal in seenSlots or parent.slotOrdinal <= lastOrdinal:
                raise ValueError("Golden Gate parent slotOrdinal values must be strictly ascending and unique.")
            seenSlots.add(parent.slotOrdinal)
            lastOrdinal = parent.slotOrdinal

    @property
    def parentRevisionIds(self) -> tuple[str, ...]:
        return tuple(parent.parentRevisionId for parent in self.parents)


@dataclass(frozen=True, slots=True)
class GoldenGateDesignPartSnapshot:
    """One serialized input slot inside a saved reconstructable Golden Gate design recipe."""

    slotOrdinal: int
    partId: str
    partRole: GoldenGateSnapshotPartRole
    mode: str
    label: str
    sourceRevisionId: str | None = None
    circularSource: bool = False
    start: int = 0
    end: int | None = None
    reverseComplement: bool = False
    selectedFragmentIndex: int | None = None
    inlineSequence: str = ""
    leftOverhangOverride: str = ""
    rightOverhangOverride: str = ""
    leftFusionMode: str = "auto"
    rightFusionMode: str = "auto"
    fivePrimePhosphorylated: str = "auto"
    stockNgPerUl: float = 25.0
    molarConcentrationUm: float | None = None
    molarRatioOverride: float | None = None

    def __post_init__(self) -> None:
        if type(self.slotOrdinal) is not int or self.slotOrdinal < 0:
            raise ValueError("GoldenGateDesignPartSnapshot slotOrdinal must be non-negative.")
        if not isValidIdentity(self.partId):
            raise ValueError("A Golden Gate part snapshot requires a valid partId.")
        if self.partRole not in ("backbone", "insert"):
            raise ValueError(f"Unsupported Golden Gate part role: {self.partRole!r}.")
        if self.mode not in ("digested_plasmid_or_fragment", "pcr", "dsdna_synthesis", "oligo_duplex"):
            raise ValueError(f"Unsupported Golden Gate part mode: {self.mode!r}.")
        if type(self.label) is not str or not self.label.strip():
            raise ValueError("A Golden Gate part snapshot requires a nonblank label.")
        if self.sourceRevisionId is not None and not isValidIdentity(self.sourceRevisionId):
            raise ValueError("Golden Gate part snapshot sourceRevisionId must be a valid identity or None.")
        for boolField in ("circularSource", "reverseComplement"):
            if type(getattr(self, boolField)) is not bool:
                raise ValueError(f"Golden Gate part snapshot {boolField} must be a boolean.")
        if type(self.start) is not int:
            raise ValueError("Golden Gate part snapshot start must be an integer.")
        for optIntField in ("end", "selectedFragmentIndex"):
            val = getattr(self, optIntField)
            if val is not None and type(val) is not int:
                raise ValueError(f"Golden Gate part snapshot {optIntField} must be an integer or None.")
        for textField in (
            "inlineSequence",
            "leftOverhangOverride",
            "rightOverhangOverride",
            "leftFusionMode",
            "rightFusionMode",
            "fivePrimePhosphorylated",
        ):
            if type(getattr(self, textField)) is not str:
                raise ValueError(f"Golden Gate part snapshot {textField} must be a string.")
        if self.leftFusionMode not in ("auto", "prepend", "scarless", "start_codon_aatg"):
            raise ValueError(f"Unsupported Golden Gate leftFusionMode: {self.leftFusionMode!r}.")
        if self.rightFusionMode not in ("auto", "prepend", "scarless", "start_codon_aatg"):
            raise ValueError(f"Unsupported Golden Gate rightFusionMode: {self.rightFusionMode!r}.")
        if type(self.stockNgPerUl) not in (int, float) or not math.isfinite(float(self.stockNgPerUl)):
            raise ValueError("Golden Gate part snapshot stockNgPerUl must be a finite number.")
        object.__setattr__(self, "stockNgPerUl", float(self.stockNgPerUl))
        for optFloatField in ("molarConcentrationUm", "molarRatioOverride"):
            val = getattr(self, optFloatField)
            if val is not None:
                if type(val) not in (int, float) or not math.isfinite(float(val)):
                    raise ValueError(f"Golden Gate part snapshot {optFloatField} must be a finite number or None.")
                object.__setattr__(self, optFloatField, float(val))


@dataclass(frozen=True, slots=True)
class GoldenGateDesignSnapshot:
    """Full reconstructable Golden Gate bench design recipe linked to a saved construct revision."""

    designId: str
    productRevisionId: str
    snapshotVersion: int
    constructName: str
    createdAt: str
    enzymeName: str
    protocolMode: str
    grammarPreset: str
    circular: bool
    flankCapBp: int
    polymerasePreset: str
    autoPhosphorylateAdjacentOligos: bool
    vectorMassNg: float
    reactionVolumeUl: float
    screenSecondaryEnzymes: tuple[str, ...]
    parts: tuple[GoldenGateDesignPartSnapshot, ...]
    warnings: tuple[str, ...] = ()
    orderItemCount: int = 0
    junctionCount: int = 0
    engineVersion: int | None = None
    fidelityDatasetRelease: str | None = None
    fidelityDatasetSha256: str | None = None
    historicalOverallFidelity: float | None = None

    def __post_init__(self) -> None:
        if not isValidIdentity(self.designId):
            raise ValueError("Golden Gate design snapshot requires a valid designId.")
        if not isValidIdentity(self.productRevisionId):
            raise ValueError("Golden Gate design snapshot requires a valid productRevisionId.")
        if type(self.snapshotVersion) is not int or self.snapshotVersion < 1:
            raise ValueError("Golden Gate design snapshotVersion must be an integer >= 1.")
        if type(self.constructName) is not str or not self.constructName.strip():
            raise ValueError("Golden Gate design snapshot requires a construct name.")
        if type(self.createdAt) is not str or not self.createdAt.strip():
            raise ValueError("Golden Gate design snapshot requires createdAt timestamp.")
        for textField in ("enzymeName", "protocolMode", "grammarPreset", "polymerasePreset"):
            if type(getattr(self, textField)) is not str:
                raise ValueError(f"Golden Gate design snapshot {textField} must be a string.")
        for boolField in ("circular", "autoPhosphorylateAdjacentOligos"):
            if type(getattr(self, boolField)) is not bool:
                raise ValueError(f"Golden Gate design snapshot {boolField} must be a boolean.")
        for intField in ("flankCapBp", "orderItemCount", "junctionCount"):
            if type(getattr(self, intField)) is not int:
                raise ValueError(f"Golden Gate design snapshot {intField} must be an integer.")
        for floatField in ("vectorMassNg", "reactionVolumeUl"):
            val = getattr(self, floatField)
            if type(val) not in (int, float) or not math.isfinite(float(val)):
                raise ValueError(f"Golden Gate design snapshot {floatField} must be a finite number.")
            object.__setattr__(self, floatField, float(val))
        if (
            type(self.screenSecondaryEnzymes) is not tuple
            or any(type(name) is not str for name in self.screenSecondaryEnzymes)
        ):
            raise ValueError("Golden Gate design screenSecondaryEnzymes must be a tuple of strings.")
        if (
            type(self.parts) is not tuple
            or any(type(p) is not GoldenGateDesignPartSnapshot for p in self.parts)
        ):
            raise ValueError("Golden Gate design parts must be a tuple of GoldenGateDesignPartSnapshot.")
        if len({p.partId for p in self.parts}) != len(self.parts):
            raise ValueError("Golden Gate design part IDs must be unique.")
        expectedOrdinals = [p.slotOrdinal for p in self.parts]
        if expectedOrdinals != sorted(expectedOrdinals) or len(set(expectedOrdinals)) != len(expectedOrdinals):
            raise ValueError("Golden Gate design part slotOrdinals must be strictly ascending and unique.")
        if type(self.warnings) is not tuple or any(type(w) is not str for w in self.warnings):
            raise ValueError("Golden Gate design warnings must be a tuple of strings.")
        if self.engineVersion is not None and (type(self.engineVersion) is not int or self.engineVersion < 1):
            raise ValueError("Golden Gate design engineVersion must be a positive integer.")
        for optTextField in ("fidelityDatasetRelease", "fidelityDatasetSha256"):
            val = getattr(self, optTextField)
            if val is not None and type(val) is not str:
                raise ValueError(f"Golden Gate design {optTextField} must be a string or None.")
        if self.historicalOverallFidelity is not None:
            if (
                type(self.historicalOverallFidelity) not in (int, float)
                or not math.isfinite(self.historicalOverallFidelity)
                or not 0.0 <= float(self.historicalOverallFidelity) <= 1.0
            ):
                raise ValueError("Golden Gate design historicalOverallFidelity must be between 0.0 and 1.0.")
            object.__setattr__(self, "historicalOverallFidelity", float(self.historicalOverallFidelity))


def reconcileGoldenGateDesignLineage(
    record: GoldenGateRecord | None,
    snapshot: GoldenGateDesignSnapshot | None,
    *,
    knownRevisionIds: AbstractSet[str] | None = None,
) -> tuple[str, ...]:
    """Compare stored Golden Gate lineage parents against saved design snapshot slots."""
    if snapshot is None:
        return ()
    if record is None:
        return ("Saved Golden Gate design has no corresponding lineage record.",)
    if record.revisionId != snapshot.productRevisionId:
        return (
            f"Saved Golden Gate design references product {snapshot.productRevisionId!r} "
            f"instead of {record.revisionId!r}.",
        )
    partsBySlot = {part.slotOrdinal: part for part in snapshot.parts}
    parentsBySlot = {parent.slotOrdinal: parent for parent in record.parents}
    discrepancies: list[str] = []
    for parent in record.parents:
        part = partsBySlot.get(parent.slotOrdinal)
        if part is None:
            discrepancies.append(
                f"Reported slot {parent.slotOrdinal} ({parent.partRole}) is absent from the saved Golden Gate design."
            )
        elif part.partRole != parent.partRole or part.sourceRevisionId != parent.parentRevisionId:
            discrepancies.append(
                f"Slot {parent.slotOrdinal} differs between reported lineage "
                f"({parent.partRole} {parent.parentRevisionId}) and saved design "
                f"({part.partRole} {part.sourceRevisionId or 'inline'})."
            )
    if knownRevisionIds is not None:
        for part in snapshot.parts:
            if (
                part.sourceRevisionId is not None
                and part.sourceRevisionId != record.revisionId
                and part.sourceRevisionId in knownRevisionIds
                and part.slotOrdinal not in parentsBySlot
            ):
                discrepancies.append(
                    f"Saved design slot {part.slotOrdinal} references named project revision "
                    f"{part.sourceRevisionId!r} omitted from reported lineage."
                )
    return tuple(discrepancies)


def unrecordedGoldenGateDraftSlots(
    record: GoldenGateRecord,
    snapshot: GoldenGateDesignSnapshot | None,
    *,
    knownRevisionIds: AbstractSet[str] | None = None,
) -> tuple[str, ...]:
    """List saved design slots whose sourceRevisionId was an unsaved draft omitted from lineage."""
    if snapshot is None:
        return ()
    parentsBySlot = {parent.slotOrdinal for parent in record.parents}
    omitted: list[str] = []
    for part in snapshot.parts:
        if (
            part.sourceRevisionId is not None
            and part.sourceRevisionId != record.revisionId
            and part.slotOrdinal not in parentsBySlot
            and (knownRevisionIds is None or part.sourceRevisionId not in knownRevisionIds)
        ):
            omitted.append(f"slot {part.slotOrdinal} ({part.label})")
    return tuple(omitted)
