"""Mutable workspace session state for step-by-step Gibson / NEBuilder HiFi assembly."""

from __future__ import annotations

from dataclasses import replace
from uuid import uuid4

from openplasmid.domain.sequence import SequenceRevision
from openplasmid.operations.gibson import (
    GibsonDesignResult,
    GibsonDesignSettings,
    GibsonJunctionSpec,
    GibsonOrientation,
    GibsonPartSpec,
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


class GibsonSession:
    """Track ordered Gibson parts, spacers, design settings, and NanoDrop reaction stocks."""

    def __init__(self) -> None:
        self._parts: list[GibsonPartSpec] = []
        self._sourceDocIds: dict[str, str | None] = {}
        self._spacers: dict[int, str] = {}
        self._stocks: dict[str, float] = {}
        self._ratioOverrides: dict[str, float | None] = {}
        self.settings: GibsonDesignSettings = GibsonDesignSettings()
        self.constructName: str = "Gibson construct"
        self.vectorMassNg: float = DEFAULT_VECTOR_MASS_NG
        self.reactionVolumeUl: float = DEFAULT_REACTION_VOLUME_UL
        self.globalInsertRatio: float | None = None
        self.lastResult: GibsonDesignResult | None = None

    @property
    def parts(self) -> tuple[GibsonPartSpec, ...]:
        return tuple(self._parts)

    def sourceDocumentId(self, partId: str) -> str | None:
        return self._sourceDocIds.get(partId)

    def documentPartIds(self, documentId: str) -> tuple[str, ...]:
        return tuple(partId for partId, docId in self._sourceDocIds.items() if docId == documentId)

    def spacerFor(self, junctionIndex: int) -> str:
        return self._spacers.get(junctionIndex, "")

    def setSpacer(self, junctionIndex: int, bases: str) -> None:
        cleaned = "".join(bases.split()).upper()
        if cleaned:
            self._spacers[junctionIndex] = cleaned
        else:
            self._spacers.pop(junctionIndex, None)
        self.lastResult = None

    def junctionSpecs(self) -> tuple[GibsonJunctionSpec, ...]:
        return tuple(
            GibsonJunctionSpec(index, bases)
            for index, bases in sorted(self._spacers.items())
            if bases
        )

    def stockFor(self, partId: str, mode: GibsonPartMode) -> float:
        defaultStock = DEFAULT_SSDNA_STOCK_NG_PER_UL if mode == "ssdna_bridge" else DEFAULT_DSDNA_STOCK_NG_PER_UL
        return self._stocks.get(partId, defaultStock)

    def setStock(self, partId: str, ngPerUl: float) -> None:
        self._stocks[partId] = max(0.1, float(ngPerUl))

    def ratioOverrideFor(self, partId: str) -> float | None:
        return self._ratioOverrides.get(partId)

    def setRatioOverride(self, partId: str, ratio: float | None) -> None:
        self._ratioOverrides[partId] = None if ratio is None else max(0.1, float(ratio))

    def addPart(
        self,
        *,
        mode: GibsonPartMode,
        label: str,
        sourceRevision: SequenceRevision | None = None,
        sourceDocumentId: str | None = None,
        orientation: GibsonOrientation = "forward",
        enzymeNames: tuple[str, ...] = (),
        digestFragmentIndex: int = 0,
        targetStart: int | None = None,
        targetEnd: int | None = None,
        bridgePayload: str = "",
    ) -> GibsonPartSpec:
        partId = f"gibson-part-{uuid4().hex[:8]}"
        role = "backbone" if not self._parts else "insert"
        spec = GibsonPartSpec(
            partId=partId,
            role=role,
            mode=mode,
            label=label.strip() or ("Backbone" if role == "backbone" else f"Insert {len(self._parts)}"),
            sourceRevision=sourceRevision,
            orientation=orientation,
            enzymeNames=enzymeNames,
            digestFragmentIndex=digestFragmentIndex,
            targetStart=targetStart,
            targetEnd=targetEnd,
            bridgePayload=bridgePayload,
        )
        self._parts.append(spec)
        self._sourceDocIds[partId] = sourceDocumentId
        self.lastResult = None
        self._refreshDefaultConstructName()
        return spec

    def updatePart(self, partId: str, updated: GibsonPartSpec) -> None:
        for idx, item in enumerate(self._parts):
            if item.partId == partId:
                role = "backbone" if idx == 0 else "insert"
                self._parts[idx] = replace(updated, partId=partId, role=role)
                self.lastResult = None
                return
        raise KeyError(f"Unknown Gibson partId: {partId!r}.")

    def removePart(self, partId: str) -> None:
        self._parts = [item for item in self._parts if item.partId != partId]
        self._sourceDocIds.pop(partId, None)
        self._stocks.pop(partId, None)
        self._ratioOverrides.pop(partId, None)
        self._normalizeRoles()
        self._spacers.clear()
        self.lastResult = None
        self._refreshDefaultConstructName()

    def movePart(self, partId: str, offset: int) -> bool:
        index = next((i for i, item in enumerate(self._parts) if item.partId == partId), -1)
        target = index + offset
        if index < 0 or not 0 <= target < len(self._parts):
            return False
        self._parts[index], self._parts[target] = self._parts[target], self._parts[index]
        self._normalizeRoles()
        self._spacers.clear()
        self.lastResult = None
        return True

    def flipPart(self, partId: str) -> None:
        for idx, item in enumerate(self._parts):
            if item.partId == partId:
                newOrientation: GibsonOrientation = "reverse" if item.orientation == "forward" else "forward"
                self._parts[idx] = replace(item, orientation=newOrientation)
                self.lastResult = None
                return

    def clear(self) -> None:
        self._parts.clear()
        self._sourceDocIds.clear()
        self._spacers.clear()
        self._stocks.clear()
        self._ratioOverrides.clear()
        self.constructName = "Gibson construct"
        self.lastResult = None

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

    def _refreshDefaultConstructName(self) -> None:
        if not self._parts:
            self.constructName = "Gibson construct"
            return
        if len(self._parts) == 1:
            self.constructName = f"{self._parts[0].label}_Gibson"
        else:
            self.constructName = f"{self._parts[0].label}+{self._parts[1].label}"
