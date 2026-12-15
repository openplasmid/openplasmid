"""Mutable workspace session state for step-by-step Gibson / HiFi assembly."""

from __future__ import annotations

from dataclasses import replace
import math
from uuid import uuid4

from openplasmid.domain.sequence import SequenceRevision
from openplasmid.domain.validation import DEFINITE_DNA_BASES
from openplasmid.operations.gibson import (
    GibsonDesignResult,
    GibsonDesignSettings,
    GibsonDsDnaHomologyMode,
    GibsonJunctionSpec,
    GibsonOrientation,
    GibsonPartSpec,
    sanitizeGibsonDisplayName,
)
from openplasmid.operations.gibson_stoichiometry import (
    DEFAULT_DSDNA_STOCK_NG_PER_UL,
    DEFAULT_REACTION_VOLUME_UL,
    DEFAULT_SSDNA_STOCK_NG_PER_UL,
    DEFAULT_VECTOR_MASS_NG,
    GibsonPartMode,
    GibsonReactionMix,
    GibsonStoichiometryPartInput,
    calculateGibsonStoichiometry,
)


MAX_GIBSON_SPACER_BP = 200


class GibsonSession:
    """Track ordered Gibson parts, spacers, design settings, and NanoDrop reaction stocks."""

    def __init__(self) -> None:
        self._parts: list[GibsonPartSpec] = []
        self._sourceDocIds: dict[str, str | None] = {}
        self._sourceDocGenerations: dict[str, int] = {}
        self._unresolvedReasons: dict[str, str] = {}
        self._spacers: dict[tuple[str, str], str] = {}
        self._stocks: dict[str, float] = {}
        self._ratioOverrides: dict[str, float | None] = {}
        self.settings: GibsonDesignSettings = GibsonDesignSettings()
        self.constructName: str = "Gibson construct"
        self.loadedDesignId: str | None = None
        self.vectorMassNg: float = DEFAULT_VECTOR_MASS_NG
        self.reactionVolumeUl: float = DEFAULT_REACTION_VOLUME_UL
        self.globalInsertRatio: float | None = None
        self.lastResult: GibsonDesignResult | None = None

    @property
    def parts(self) -> tuple[GibsonPartSpec, ...]:
        return tuple(self._parts)

    def sourceDocumentId(self, partId: str) -> str | None:
        return self._sourceDocIds.get(partId)

    def sourceDocumentGeneration(self, partId: str) -> int | None:
        return self._sourceDocGenerations.get(partId)

    def documentPartIds(self, documentId: str) -> tuple[str, ...]:
        return tuple(partId for partId, docId in self._sourceDocIds.items() if docId == documentId)

    def _junctionPairFor(self, junctionIndex: int) -> tuple[str, str] | None:
        n = len(self._parts)
        maxJunction = n if self.settings.targetTopology == "circular" else max(0, n - 1)
        if type(junctionIndex) is not int or not 1 <= junctionIndex <= maxJunction:
            return None
        leftIdx = junctionIndex - 1
        rightIdx = (leftIdx + 1) % n
        return (self._parts[leftIdx].partId, self._parts[rightIdx].partId)

    def _activeJunctionPairs(self) -> tuple[tuple[int, tuple[str, str]], ...]:
        n = len(self._parts)
        maxJunction = n if self.settings.targetTopology == "circular" else max(0, n - 1)
        return tuple(
            (idx + 1, (self._parts[idx].partId, self._parts[(idx + 1) % n].partId))
            for idx in range(maxJunction)
        )

    def _pruneStaleSpacers(self) -> None:
        validPairs = {pair for _, pair in self._activeJunctionPairs()}
        for key in tuple(self._spacers):
            if key not in validPairs:
                del self._spacers[key]

    def spacerFor(self, junctionIndex: int) -> str:
        pair = self._junctionPairFor(junctionIndex)
        return self._spacers.get(pair, "") if pair is not None else ""

    def setSpacer(self, junctionIndex: int, bases: str) -> None:
        maxJunction = (
            len(self._parts)
            if self.settings.targetTopology == "circular"
            else max(0, len(self._parts) - 1)
        )
        pair = self._junctionPairFor(junctionIndex)
        if pair is None:
            raise ValueError(f"Junction index {junctionIndex!r} is out of range (expected 1..{maxJunction}).")
        if not isinstance(bases, str):
            raise TypeError("Spacer bases must be text.")
        cleaned = "".join(bases.split()).upper()
        if set(cleaned) - DEFINITE_DNA_BASES:
            raise ValueError("Junction spacer must contain only A, C, G, and T bases.")
        if len(cleaned) > MAX_GIBSON_SPACER_BP:
            raise ValueError(f"Junction spacer exceeds the {MAX_GIBSON_SPACER_BP:,} bp limit.")
        if cleaned:
            self._spacers[pair] = cleaned
        else:
            self._spacers.pop(pair, None)
        self.lastResult = None

    def junctionSpecs(self) -> tuple[GibsonJunctionSpec, ...]:
        return tuple(
            GibsonJunctionSpec(index, self._spacers[pair])
            for index, pair in self._activeJunctionPairs()
            if self._spacers.get(pair)
        )

    def stockFor(self, partId: str, mode: GibsonPartMode) -> float:
        defaultStock = DEFAULT_SSDNA_STOCK_NG_PER_UL if mode == "ssdna_bridge" else DEFAULT_DSDNA_STOCK_NG_PER_UL
        return self._stocks.get(partId, defaultStock)

    def _requirePartId(self, partId: str) -> None:
        if not any(item.partId == partId for item in self._parts):
            raise KeyError(f"Unknown Gibson partId: {partId!r}.")

    def setStock(self, partId: str, ngPerUl: float) -> None:
        self._requirePartId(partId)
        if isinstance(ngPerUl, bool):
            raise ValueError("Stock concentration must be a finite positive number.")
        value = float(ngPerUl)
        if not math.isfinite(value) or value <= 0.0:
            raise ValueError("Stock concentration must be a finite positive number.")
        self._stocks[partId] = value

    def ratioOverrideFor(self, partId: str) -> float | None:
        return self._ratioOverrides.get(partId)

    def setRatioOverride(self, partId: str, ratio: float | None) -> None:
        self._requirePartId(partId)
        if ratio is None:
            self._ratioOverrides[partId] = None
            return
        if isinstance(ratio, bool):
            raise ValueError("Molar ratio override must be a finite positive number.")
        value = float(ratio)
        if not math.isfinite(value) or value <= 0.0:
            raise ValueError("Molar ratio override must be a finite positive number.")
        self._ratioOverrides[partId] = value

    def addPart(
        self,
        *,
        mode: GibsonPartMode,
        label: str,
        sourceRevision: SequenceRevision | None = None,
        sourceDocumentId: str | None = None,
        sourceDocumentGeneration: int | None = None,
        orientation: GibsonOrientation = "forward",
        enzymeNames: tuple[str, ...] = (),
        digestFragmentIndex: int = 0,
        targetStart: int | None = None,
        targetEnd: int | None = None,
        homologyMode: GibsonDsDnaHomologyMode = "append_for_synthesis",
        bridgePayload: str = "",
    ) -> GibsonPartSpec:
        partId = f"gibson-part-{uuid4().hex[:8]}"
        role = "backbone" if not self._parts else "insert"
        fallbackLabel = "Backbone" if role == "backbone" else f"Insert {len(self._parts)}"
        spec = GibsonPartSpec(
            partId=partId,
            role=role,
            mode=mode,
            label=sanitizeGibsonDisplayName(label, fallbackLabel),
            sourceRevision=sourceRevision,
            orientation=orientation,
            enzymeNames=enzymeNames,
            digestFragmentIndex=digestFragmentIndex,
            targetStart=targetStart,
            targetEnd=targetEnd,
            homologyMode=homologyMode,
            bridgePayload=bridgePayload,
        )
        useAutoName = self.constructName == self._defaultConstructName()
        self._parts.append(spec)
        self._sourceDocIds[partId] = sourceDocumentId
        if sourceDocumentGeneration is not None:
            self._sourceDocGenerations[partId] = sourceDocumentGeneration
        self.lastResult = None
        if useAutoName:
            self._refreshDefaultConstructName()
        return spec

    def updatePart(self, partId: str, updated: GibsonPartSpec) -> None:
        useAutoName = self.constructName == self._defaultConstructName()
        for idx, item in enumerate(self._parts):
            if item.partId == partId:
                role = "backbone" if idx == 0 else "insert"
                self._parts[idx] = replace(updated, partId=partId, role=role)
                self.lastResult = None
                if useAutoName:
                    self._refreshDefaultConstructName()
                return
        raise KeyError(f"Unknown Gibson partId: {partId!r}.")

    def removePart(self, partId: str) -> None:
        useAutoName = self.constructName == self._defaultConstructName()
        self._parts = [item for item in self._parts if item.partId != partId]
        self._sourceDocIds.pop(partId, None)
        self._sourceDocGenerations.pop(partId, None)
        self._unresolvedReasons.pop(partId, None)
        self._stocks.pop(partId, None)
        self._ratioOverrides.pop(partId, None)
        self._normalizeRoles()
        self._pruneStaleSpacers()
        self.lastResult = None
        if useAutoName:
            self._refreshDefaultConstructName()

    def movePart(self, partId: str, offset: int) -> bool:
        index = next((i for i, item in enumerate(self._parts) if item.partId == partId), -1)
        target = index + offset
        if index < 0 or not 0 <= target < len(self._parts):
            return False
        useAutoName = self.constructName == self._defaultConstructName()
        self._parts[index], self._parts[target] = self._parts[target], self._parts[index]
        self._normalizeRoles()
        self._pruneStaleSpacers()
        self.lastResult = None
        if useAutoName:
            self._refreshDefaultConstructName()
        return True

    def flipPart(self, partId: str) -> None:
        for idx, item in enumerate(self._parts):
            if item.partId == partId:
                newOrientation: GibsonOrientation = "reverse" if item.orientation == "forward" else "forward"
                self._parts[idx] = replace(item, orientation=newOrientation)
                self.lastResult = None
                return

    def bindSourceDocument(self, partId: str, documentId: str | None, sourceGeneration: int | None) -> None:
        self._requirePartId(partId)
        self._sourceDocIds[partId] = documentId
        if sourceGeneration is not None:
            self._sourceDocGenerations[partId] = sourceGeneration
        else:
            self._sourceDocGenerations.pop(partId, None)

    def clear(self) -> None:
        self._parts.clear()
        self._sourceDocIds.clear()
        self._sourceDocGenerations.clear()
        self._unresolvedReasons.clear()
        self._spacers.clear()
        self._stocks.clear()
        self._ratioOverrides.clear()
        self.constructName = "Gibson construct"
        self.loadedDesignId = None
        self.lastResult = None

    @property
    def hasUnresolvedState(self) -> bool:
        return bool(self._unresolvedReasons)

    def unresolvedReason(self, partId: str) -> str | None:
        return self._unresolvedReasons.get(partId)

    def setUnresolvedReason(self, partId: str, reason: str | None) -> None:
        self._requirePartId(partId)
        if reason is None:
            self._unresolvedReasons.pop(partId, None)
        else:
            self._unresolvedReasons[partId] = reason

    def inputFingerprint(self) -> tuple[object, ...]:
        """Return a canonical value snapshot of current Gibson design inputs."""
        partKeys = tuple(
            (
                part.partId,
                part.role,
                part.mode,
                part.label,
                part.sourceRevision.revisionId if part.sourceRevision is not None else None,
                part.orientation,
                part.enzymeNames,
                part.digestFragmentIndex,
                part.sitePolicy,
                part.targetStart,
                part.targetEnd,
                part.homologyMode,
                part.bridgePayload,
                self._unresolvedReasons.get(part.partId),
                self._stocks.get(part.partId),
                self._ratioOverrides.get(part.partId),
            )
            for part in self._parts
        )
        spacers = tuple(sorted(self._spacers.items()))
        return (
            self.constructName,
            partKeys,
            spacers,
            self.settings,
            self.vectorMassNg,
            self.reactionVolumeUl,
            self.globalInsertRatio,
        )

    def computeStoichiometry(self, result: GibsonDesignResult | None = None) -> GibsonReactionMix | None:
        active = result if result is not None else self.lastResult
        if active is None or not active.preparedParts:
            return None
        inputs = tuple(
            GibsonStoichiometryPartInput(
                partId=part.partId,
                label=part.label,
                role=part.role,
                mode=part.mode,
                lengthNt=max(1, part.preparedLengthBp),
                sequence=part.preparedSequence,
                stockNgPerUl=self.stockFor(part.partId, part.mode),
                molarRatioOverride=self.ratioOverrideFor(part.partId),
            )
            for part in active.preparedParts
        )
        return calculateGibsonStoichiometry(
            inputs,
            vectorMassNg=self.vectorMassNg,
            reactionVolumeUl=self.reactionVolumeUl,
            kit=active.settings.kit,
            globalInsertRatio=self.globalInsertRatio,
        )

    def _normalizeRoles(self) -> None:
        for idx, item in enumerate(self._parts):
            role = "backbone" if idx == 0 else "insert"
            if item.role != role:
                self._parts[idx] = replace(item, role=role)

    def _defaultConstructName(self) -> str:
        if not self._parts:
            return "Gibson construct"
        if len(self._parts) == 1:
            return f"{self._parts[0].label}_Gibson"
        return f"{self._parts[0].label}+{self._parts[1].label}"

    def _refreshDefaultConstructName(self) -> None:
        self.constructName = self._defaultConstructName()
