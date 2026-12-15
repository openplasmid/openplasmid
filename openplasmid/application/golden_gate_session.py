"""Mutable workspace session state for step-by-step Golden Gate / Type IIS assembly."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, replace
import math
from uuid import uuid4

from openplasmid.domain.golden_gate_record import (
    GoldenGateDesignPartSnapshot,
    GoldenGateDesignSnapshot,
    GoldenGateSnapshotPartRole,
)
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.domain.validation import isValidIdentity
from openplasmid.operations.golden_gate import (
    GoldenGateDesignResult,
    GoldenGateDesignSettings,
    GoldenGateOverhangFusionMode,
    GoldenGatePartSpec,
    GoldenGatePhosphorylationOption,
    MAX_FLANK_CAP_BP,
    MIN_FLANK_CAP_BP,
)
from openplasmid.operations.golden_gate_stoichiometry import (
    DEFAULT_DSDNA_STOCK_NG_PER_UL,
    DEFAULT_GG_REACTION_VOLUME_UL,
    DEFAULT_GG_VECTOR_MASS_NG,
    DEFAULT_OLIGO_DUPLEX_UM,
    GoldenGatePartMode,
)


@dataclass(frozen=True, slots=True)
class GoldenGatePartDraft:
    """Mutable session entry for one ordered Golden Gate slot (preserving explicit role and unresolved state)."""

    partId: str
    partRole: GoldenGateSnapshotPartRole
    mode: GoldenGatePartMode
    label: str
    sourceRevision: SequenceRevision | None = None
    sourceRevisionId: str | None = None
    sourceDocumentId: str | None = None
    sourceDocumentGeneration: int | None = None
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
    unresolvedRevisionId: str | None = None
    unresolvedReason: str | None = None

    def __post_init__(self) -> None:
        if self.leftFusionMode not in ("auto", "prepend", "scarless", "start_codon_aatg"):
            raise ValueError(f"Unsupported Golden Gate leftFusionMode: {self.leftFusionMode!r}.")
        if self.rightFusionMode not in ("auto", "prepend", "scarless", "start_codon_aatg"):
            raise ValueError(f"Unsupported Golden Gate rightFusionMode: {self.rightFusionMode!r}.")

    @property
    def isUnresolved(self) -> bool:
        return self.unresolvedReason is not None

    def toPartSpec(self) -> GoldenGatePartSpec:
        if self.unresolvedReason is not None:
            raise ValueError(self.unresolvedReason)
        return GoldenGatePartSpec(
            partId=self.partId,
            role=self.partRole,
            mode=self.mode,
            label=self.label,
            revision=self.sourceRevision,
            start=self.start,
            end=self.end,
            reverseComplement=self.reverseComplement,
            selectedFragmentIndex=self.selectedFragmentIndex,
            inlineSequence=self.inlineSequence,
            leftOverhangOverride=self.leftOverhangOverride,
            rightOverhangOverride=self.rightOverhangOverride,
            leftFusionMode=self.leftFusionMode,
            rightFusionMode=self.rightFusionMode,
            fivePrimePhosphorylated=self.fivePrimePhosphorylated,
            stockNgPerUl=self.stockNgPerUl,
            molarConcentrationUm=self.molarConcentrationUm,
            molarRatioOverride=self.molarRatioOverride,
        )


class GoldenGateSession:
    """Track ordered Golden Gate slots, enzyme/grammar settings, stoichiometry, and snapshot restore state."""

    def __init__(self) -> None:
        self._parts: list[GoldenGatePartDraft] = []
        self.settings: GoldenGateDesignSettings = GoldenGateDesignSettings()
        self._unsupportedSettingReasons: dict[str, str] = {}
        self.rawUnsupportedSettings: dict[str, object] = {}
        self.historicalProvenanceNote: str | None = None
        self.loadedDesignId: str | None = None
        self.loadedSnapshotVersion: int | None = None
        self.loadedProductRevisionId: str | None = None
        self.lastResult: GoldenGateDesignResult | None = None

    @property
    def unsupportedSettingsReason(self) -> str | None:
        if not self._unsupportedSettingReasons:
            return None
        return "; ".join(self._unsupportedSettingReasons.values())

    @property
    def parts(self) -> tuple[GoldenGatePartDraft, ...]:
        return tuple(self._parts)

    @property
    def hasUnresolvedState(self) -> bool:
        return (
            bool(self._unsupportedSettingReasons)
            or any(part.isUnresolved for part in self._parts)
        )

    def inputFingerprint(self) -> tuple[object, ...]:
        """Return a canonical value snapshot of current Golden Gate design inputs."""
        partKeys = tuple(
            (
                part.partId,
                part.partRole,
                part.mode,
                part.label,
                part.sourceRevision.revisionId if part.sourceRevision is not None else None,
                part.sourceRevisionId,
                part.start,
                part.end,
                part.reverseComplement,
                part.selectedFragmentIndex,
                part.inlineSequence,
                part.leftOverhangOverride,
                part.rightOverhangOverride,
                part.leftFusionMode,
                part.rightFusionMode,
                part.fivePrimePhosphorylated,
                part.stockNgPerUl,
                part.molarConcentrationUm,
                part.molarRatioOverride,
                part.unresolvedRevisionId,
                part.unresolvedReason,
            )
            for part in self._parts
        )
        return (
            partKeys,
            self.settings,
            tuple(sorted(self._unsupportedSettingReasons.items())),
            tuple(sorted((k, repr(v)) for k, v in self.rawUnsupportedSettings.items())),
        )

    def clear(self) -> None:
        self._parts.clear()
        self.settings = GoldenGateDesignSettings()
        self._unsupportedSettingReasons.clear()
        self.rawUnsupportedSettings.clear()
        self.historicalProvenanceNote = None
        self.loadedDesignId = None
        self.loadedSnapshotVersion = None
        self.loadedProductRevisionId = None
        self.lastResult = None

    def updateSettings(self, **changes: object) -> None:
        """Update settings selectively and clear unsupported flags ONLY for explicitly updated keys."""
        if not changes:
            return
        from openplasmid.domain.primers import POLYMERASE_PRESETS

        applied = dict(changes)
        keysToClear: set[str] = set()
        if "polymerasePreset" in applied:
            preset = str(applied.pop("polymerasePreset"))
            if preset not in POLYMERASE_PRESETS:
                raise ValueError(f"Unsupported polymerase preset: {preset!r}")
            applied["primerChemistry"] = POLYMERASE_PRESETS[preset]
            keysToClear.add("polymerasePreset")
        if "primerChemistry" in applied:
            keysToClear.add("polymerasePreset")
        keysToClear.update(applied.keys())

        newSettings = replace(self.settings, **applied)
        self.settings = newSettings
        for key in keysToClear:
            self._unsupportedSettingReasons.pop(key, None)
            self.rawUnsupportedSettings.pop(key, None)
        if set(applied) - {"vectorMassNg", "reactionVolumeUl"}:
            self.lastResult = None

    def part(self, partId: str) -> GoldenGatePartDraft:
        for item in self._parts:
            if item.partId == partId:
                return item
        raise KeyError(f"Unknown Golden Gate partId: {partId!r}.")

    def _indexOf(self, partId: str) -> int:
        for idx, item in enumerate(self._parts):
            if item.partId == partId:
                return idx
        raise KeyError(f"Unknown Golden Gate partId: {partId!r}.")

    def addPart(
        self,
        *,
        mode: GoldenGatePartMode,
        label: str,
        partRole: GoldenGateSnapshotPartRole | None = None,
        sourceRevision: SequenceRevision | None = None,
        sourceDocumentId: str | None = None,
        sourceDocumentGeneration: int | None = None,
        start: int = 0,
        end: int | None = None,
        inlineSequence: str = "",
        leftOverhangOverride: str = "",
        rightOverhangOverride: str = "",
        leftFusionMode: GoldenGateOverhangFusionMode = "auto",
        rightFusionMode: GoldenGateOverhangFusionMode = "auto",
    ) -> GoldenGatePartDraft:
        role: GoldenGateSnapshotPartRole = (
            partRole if partRole is not None else ("backbone" if not self._parts else "insert")
        )
        effectiveEnd = (
            end
            if end is not None
            else (len(sourceRevision) if sourceRevision is not None else None)
        )
        existingIds = {p.partId for p in self._parts}
        newPartId = str(uuid4())[:12]
        while newPartId in existingIds:
            newPartId = str(uuid4())[:12]
        draft = GoldenGatePartDraft(
            partId=newPartId,
            partRole=role,
            mode=mode,
            label=label.strip() or ("Backbone" if role == "backbone" else f"Insert {len(self._parts)}"),
            sourceRevision=sourceRevision,
            sourceRevisionId=sourceRevision.revisionId if sourceRevision is not None else None,
            sourceDocumentId=sourceDocumentId,
            sourceDocumentGeneration=sourceDocumentGeneration,
            start=start,
            end=effectiveEnd,
            inlineSequence=inlineSequence,
            leftOverhangOverride=leftOverhangOverride,
            rightOverhangOverride=rightOverhangOverride,
            leftFusionMode=leftFusionMode,
            rightFusionMode=rightFusionMode,
            molarConcentrationUm=DEFAULT_OLIGO_DUPLEX_UM if mode == "oligo_duplex" else None,
        )
        self._parts.append(draft)
        self.lastResult = None
        return draft

    def replaceParts(self, newSpecs: Iterable[GoldenGatePartSpec]) -> None:
        specList = list(newSpecs)
        if len({spec.partId for spec in specList}) != len(specList):
            raise ValueError("Golden Gate partId values must be unique.")
        existingById = {p.partId: p for p in self._parts}
        existingByRevId: dict[str, GoldenGatePartDraft] = {}
        ambiguousRevIds: set[str] = set()
        for p in self._parts:
            if p.sourceRevision is None or p.sourceDocumentId is None:
                continue
            rid = p.sourceRevision.revisionId
            if rid in ambiguousRevIds:
                continue
            if rid in existingByRevId and existingByRevId[rid].sourceDocumentId != p.sourceDocumentId:
                ambiguousRevIds.add(rid)
                existingByRevId.pop(rid, None)
            else:
                existingByRevId[rid] = p
        rebuilt: list[GoldenGatePartDraft] = []
        for spec in specList:
            old = existingById.get(spec.partId) or (
                existingByRevId.get(spec.revision.revisionId) if spec.revision is not None else None
            )
            rebuilt.append(GoldenGatePartDraft(
                partId=spec.partId,
                partRole=spec.role,
                mode=spec.mode,
                label=spec.label,
                sourceRevision=spec.revision,
                sourceRevisionId=spec.revision.revisionId if spec.revision is not None else None,
                sourceDocumentId=old.sourceDocumentId if old is not None else None,
                sourceDocumentGeneration=old.sourceDocumentGeneration if old is not None else None,
                start=spec.start,
                end=spec.end,
                reverseComplement=spec.reverseComplement,
                selectedFragmentIndex=spec.selectedFragmentIndex,
                inlineSequence=spec.inlineSequence,
                leftOverhangOverride=spec.leftOverhangOverride,
                rightOverhangOverride=spec.rightOverhangOverride,
                leftFusionMode=spec.leftFusionMode,
                rightFusionMode=spec.rightFusionMode,
                fivePrimePhosphorylated=spec.fivePrimePhosphorylated,
                stockNgPerUl=spec.stockNgPerUl,
                molarConcentrationUm=spec.molarConcentrationUm,
                molarRatioOverride=spec.molarRatioOverride,
            ))
        self._parts = rebuilt
        self.lastResult = None

    def updatePart(self, partId: str, **changes) -> GoldenGatePartDraft:
        idx = self._indexOf(partId)
        current = self._parts[idx]
        applied = dict(changes)
        if "partId" in applied and applied["partId"] != partId:
            newId = applied["partId"]
            if not isValidIdentity(newId):
                raise ValueError("Golden Gate partId must be a valid nonblank identifier.")
            if any(i != idx and p.partId == newId for i, p in enumerate(self._parts)):
                raise ValueError(f"Duplicate Golden Gate partId: {newId!r}.")
        if "sourceRevision" in applied:
            newRev = applied["sourceRevision"]
            if newRev is not None:
                if "sourceRevisionId" in applied and applied["sourceRevisionId"] not in (None, newRev.revisionId):
                    raise ValueError("sourceRevisionId must match the supplied sourceRevision.")
                applied["sourceRevisionId"] = newRev.revisionId
                applied.setdefault("unresolvedRevisionId", None)
                applied.setdefault("unresolvedReason", None)
            else:
                applied.setdefault("sourceRevisionId", None)
        updated = replace(current, **applied)
        self._parts[idx] = updated
        if set(applied) - {"stockNgPerUl", "molarConcentrationUm", "molarRatioOverride"}:
            self.lastResult = None
        return updated

    def removePart(self, partId: str) -> None:
        idx = self._indexOf(partId)
        self._parts.pop(idx)
        self.lastResult = None

    def movePart(self, partId: str, delta: int) -> None:
        idx = self._indexOf(partId)
        target = max(0, min(len(self._parts) - 1, idx + delta))
        if idx == target:
            return
        item = self._parts.pop(idx)
        self._parts.insert(target, item)
        self.lastResult = None

    def buildPartSpecs(self) -> tuple[GoldenGatePartSpec, ...]:
        if self.hasUnresolvedState:
            raise ValueError("Resolve missing snapshot sources or unsupported settings before simulating assembly.")
        return tuple(part.toPartSpec() for part in self._parts)

    def buildDesignSnapshot(
        self,
        *,
        productRevisionId: str,
        constructName: str,
        createdAt: str,
        designId: str | None = None,
        snapshotVersion: int = 1,
        warnings: tuple[str, ...] = (),
        orderItemCount: int = 0,
        junctionCount: int = 0,
        engineVersion: int | None = None,
        fidelityDatasetRelease: str | None = None,
        fidelityDatasetSha256: str | None = None,
        historicalOverallFidelity: float | None = None,
    ) -> GoldenGateDesignSnapshot:
        snapParts = tuple(
            GoldenGateDesignPartSnapshot(
                slotOrdinal=idx,
                partId=part.partId,
                partRole=part.partRole,
                mode=part.mode,
                label=part.label,
                sourceRevisionId=(
                    part.sourceRevision.revisionId
                    if part.sourceRevision is not None
                    else (part.unresolvedRevisionId if part.isUnresolved else None)
                ),
                circularSource=(
                    part.sourceRevision.topology == "circular"
                    if part.sourceRevision is not None
                    else False
                ),
                start=part.start,
                end=part.end,
                reverseComplement=part.reverseComplement,
                selectedFragmentIndex=part.selectedFragmentIndex,
                inlineSequence=part.inlineSequence,
                leftOverhangOverride=part.leftOverhangOverride,
                rightOverhangOverride=part.rightOverhangOverride,
                leftFusionMode=part.leftFusionMode,
                rightFusionMode=part.rightFusionMode,
                fivePrimePhosphorylated=part.fivePrimePhosphorylated,
                stockNgPerUl=part.stockNgPerUl,
                molarConcentrationUm=part.molarConcentrationUm,
                molarRatioOverride=part.molarRatioOverride,
            )
            for idx, part in enumerate(self._parts)
        )
        return GoldenGateDesignSnapshot(
            designId=designId or str(uuid4()),
            productRevisionId=productRevisionId,
            snapshotVersion=snapshotVersion,
            constructName=constructName.strip() or "GoldenGate_Construct",
            createdAt=createdAt,
            enzymeName=self.settings.enzymeName,
            protocolMode=self.settings.protocolMode,
            grammarPreset=self.settings.grammarPreset,
            circular=self.settings.circular,
            flankCapBp=self.settings.flankCapBp,
            polymerasePreset=self.settings.primerChemistry.polymerasePreset,
            autoPhosphorylateAdjacentOligos=self.settings.autoPhosphorylateAdjacentOligos,
            vectorMassNg=self.settings.vectorMassNg,
            reactionVolumeUl=self.settings.reactionVolumeUl,
            screenSecondaryEnzymes=self.settings.screenSecondaryEnzymes,
            parts=snapParts,
            warnings=warnings,
            orderItemCount=orderItemCount,
            junctionCount=junctionCount,
            engineVersion=engineVersion,
            fidelityDatasetRelease=fidelityDatasetRelease,
            fidelityDatasetSha256=fidelityDatasetSha256,
            historicalOverallFidelity=historicalOverallFidelity,
        )

    def restoreSnapshot(
        self,
        snapshot: GoldenGateDesignSnapshot,
        revisionsById: Mapping[str, SequenceRevision],
        *,
        supportedEnzymes: Iterable[str] | None = None,
    ) -> None:
        """Non-lossy atomic restore: validates candidate before replacing draft and preserves raw unknown settings."""
        from openplasmid.domain.primers import POLYMERASE_PRESETS

        unsupportedReasons: dict[str, str] = {}
        rawUnsupported: dict[str, object] = {}

        enzymeValue = snapshot.enzymeName
        if supportedEnzymes is not None:
            knownLower = {name.casefold() for name in supportedEnzymes}
            if snapshot.enzymeName.casefold() not in knownLower:
                unsupportedReasons["enzymeName"] = f"Unsupported Type IIS enzyme in snapshot: {snapshot.enzymeName!r}"
                rawUnsupported["enzymeName"] = snapshot.enzymeName
                enzymeValue = "BsaI"

        protocolValue = snapshot.protocolMode
        if protocolValue not in ("one_pot", "digest_then_heat_kill"):
            unsupportedReasons["protocolMode"] = f"Unsupported protocol mode: {snapshot.protocolMode!r}"
            rawUnsupported["protocolMode"] = snapshot.protocolMode
            protocolValue = "one_pot"

        grammarValue = snapshot.grammarPreset
        if grammarValue not in ("free_form", "moclo_plant", "moclo_ytk"):
            unsupportedReasons["grammarPreset"] = f"Unsupported grammar preset: {snapshot.grammarPreset!r}"
            rawUnsupported["grammarPreset"] = snapshot.grammarPreset
            grammarValue = "free_form"

        chem = POLYMERASE_PRESETS.get(snapshot.polymerasePreset)
        if chem is None:
            unsupportedReasons["polymerasePreset"] = f"Unsupported polymerase preset in snapshot: {snapshot.polymerasePreset!r}"
            rawUnsupported["polymerasePreset"] = snapshot.polymerasePreset
            chem = POLYMERASE_PRESETS["neb_q5"]

        if type(snapshot.flankCapBp) is not int or not (MIN_FLANK_CAP_BP <= snapshot.flankCapBp <= MAX_FLANK_CAP_BP):
            unsupportedReasons["flankCapBp"] = (
                f"Unsupported 5' protective cap length in snapshot: {snapshot.flankCapBp!r} bp"
            )
            rawUnsupported["flankCapBp"] = snapshot.flankCapBp
            flankCapValue = 6
        else:
            flankCapValue = snapshot.flankCapBp

        if not (math.isfinite(snapshot.vectorMassNg) and snapshot.vectorMassNg > 0):
            unsupportedReasons["vectorMassNg"] = f"Invalid vector mass in snapshot: {snapshot.vectorMassNg!r} ng"
            rawUnsupported["vectorMassNg"] = snapshot.vectorMassNg
            vectorMassValue = DEFAULT_GG_VECTOR_MASS_NG
        else:
            vectorMassValue = snapshot.vectorMassNg

        if not (math.isfinite(snapshot.reactionVolumeUl) and snapshot.reactionVolumeUl >= 5.0):
            unsupportedReasons["reactionVolumeUl"] = (
                f"Invalid reaction volume in snapshot: {snapshot.reactionVolumeUl!r} uL"
            )
            rawUnsupported["reactionVolumeUl"] = snapshot.reactionVolumeUl
            reactionVolValue = DEFAULT_GG_REACTION_VOLUME_UL
        else:
            reactionVolValue = snapshot.reactionVolumeUl

        candidateSettings = GoldenGateDesignSettings(
            enzymeName=enzymeValue,
            protocolMode=protocolValue,  # type: ignore[arg-type]
            grammarPreset=grammarValue,  # type: ignore[arg-type]
            circular=snapshot.circular,
            flankCapBp=flankCapValue,
            primerChemistry=chem,
            autoPhosphorylateAdjacentOligos=snapshot.autoPhosphorylateAdjacentOligos,
            vectorMassNg=vectorMassValue,
            reactionVolumeUl=reactionVolValue,
            screenSecondaryEnzymes=snapshot.screenSecondaryEnzymes,
            constructName=snapshot.constructName,
        )

        if len({p.partId for p in snapshot.parts}) != len(snapshot.parts):
            raise ValueError("Golden Gate snapshot contains duplicate part IDs.")
        restored: list[GoldenGatePartDraft] = []
        for snapPart in sorted(snapshot.parts, key=lambda p: p.slotOrdinal):
            rev: SequenceRevision | None = None
            unresolvedId: str | None = None
            unresolvedReason: str | None = None
            if snapPart.sourceRevisionId is not None:
                rev = revisionsById.get(snapPart.sourceRevisionId)
                if rev is None:
                    unresolvedId = snapPart.sourceRevisionId
                    unresolvedReason = (
                        f"Missing source revision {snapPart.sourceRevisionId!r} ({snapPart.label}). "
                        "Select a replacement sequence before saving or simulating."
                    )
            elif snapPart.mode in ("digested_plasmid_or_fragment", "pcr") and not snapPart.inlineSequence.strip():
                unresolvedReason = f"Slot {snapPart.slotOrdinal + 1} ({snapPart.label}) lacks a source sequence."

            restored.append(GoldenGatePartDraft(
                partId=snapPart.partId,
                partRole=snapPart.partRole,
                mode=snapPart.mode,  # type: ignore[arg-type]
                label=snapPart.label,
                sourceRevision=rev,
                sourceRevisionId=rev.revisionId if rev is not None else None,
                start=snapPart.start,
                end=snapPart.end,
                reverseComplement=snapPart.reverseComplement,
                selectedFragmentIndex=snapPart.selectedFragmentIndex,
                inlineSequence=snapPart.inlineSequence,
                leftOverhangOverride=snapPart.leftOverhangOverride,
                rightOverhangOverride=snapPart.rightOverhangOverride,
                leftFusionMode=snapPart.leftFusionMode,  # type: ignore[arg-type]
                rightFusionMode=snapPart.rightFusionMode,  # type: ignore[arg-type]
                fivePrimePhosphorylated=snapPart.fivePrimePhosphorylated,  # type: ignore[arg-type]
                stockNgPerUl=snapPart.stockNgPerUl,
                molarConcentrationUm=snapPart.molarConcentrationUm,
                molarRatioOverride=snapPart.molarRatioOverride,
                unresolvedRevisionId=unresolvedId,
                unresolvedReason=unresolvedReason,
            ))

        provTokens: list[str] = []
        if snapshot.engineVersion is not None:
            provTokens.append(f"engine v{snapshot.engineVersion}")
        if snapshot.fidelityDatasetRelease:
            provTokens.append(f"dataset {snapshot.fidelityDatasetRelease}")
        elif snapshot.fidelityDatasetSha256:
            provTokens.append(f"dataset {snapshot.fidelityDatasetSha256[:12]}")
        if snapshot.historicalOverallFidelity is not None:
            provTokens.append(f"saved predicted fidelity {snapshot.historicalOverallFidelity * 100.0:.1f}%")
        provenanceNote = (
            f"Historical snapshot ({', '.join(provTokens)}; loaded values are recalculated under current engine/dataset)."
            if provTokens
            else "Historical snapshot (legacy v1 metadata lacked engine/dataset stamps; loaded values are recalculated)."
        )

        # Commit atomically only after full snapshot validation succeeds.
        self._parts = restored
        self.settings = candidateSettings
        self._unsupportedSettingReasons = unsupportedReasons
        self.rawUnsupportedSettings = rawUnsupported
        self.historicalProvenanceNote = provenanceNote
        self.loadedDesignId = snapshot.designId
        self.loadedSnapshotVersion = snapshot.snapshotVersion
        self.loadedProductRevisionId = snapshot.productRevisionId
        self.lastResult = None
