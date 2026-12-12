"""User-documented provenance and reconstructable design snapshots for saved Gibson assemblies."""

from dataclasses import dataclass
import math

from openplasmid.domain.validation import isValidIdentity


@dataclass(frozen=True, slots=True)
class GibsonRecord:
    """Identify a product revision and its reported backbone and inserts in order.

    When sources are available, the first parent is the reported backbone and
    each following parent is a reported insert. An empty tuple means the sources
    were not recorded.
    """

    revisionId: str
    parentRevisionIds: tuple[str, ...]

    def __post_init__(self) -> None:
        if not isValidIdentity(self.revisionId):
            raise ValueError("A Gibson record requires a product revision ID.")
        if type(self.parentRevisionIds) is not tuple or not all(
            isValidIdentity(parentId) for parentId in self.parentRevisionIds
        ):
            raise ValueError("Gibson parent revision IDs must be an ordered tuple of valid IDs.")
        if self.revisionId in self.parentRevisionIds:
            raise ValueError("A Gibson record cannot list its product as a parent.")


@dataclass(frozen=True, slots=True)
class GibsonDesignPartSnapshot:
    """One serialized input part entry inside a saved Gibson design recipe."""

    partId: str
    mode: str
    label: str
    sourceRevisionId: str | None = None
    orientation: str = "forward"
    enzymeNames: tuple[str, ...] = ()
    digestFragmentIndex: int = 0
    sitePolicy: str = "regenerate"
    targetStart: int | None = None
    targetEnd: int | None = None
    homologyMode: str = "append_for_synthesis"
    bridgePayload: str = ""

    def __post_init__(self) -> None:
        if not isValidIdentity(self.partId):
            raise ValueError("A Gibson part snapshot requires a valid part ID.")
        if self.mode not in ("digest", "pcr", "dsdna_fragment", "ssdna_bridge"):
            raise ValueError(f"Unsupported Gibson part mode: {self.mode!r}.")
        if self.orientation not in ("forward", "reverse"):
            raise ValueError(f"Invalid Gibson part orientation: {self.orientation!r}.")
        if type(self.label) is not str:
            raise ValueError("Gibson part label must be a string.")
        if self.sourceRevisionId is not None and not isValidIdentity(self.sourceRevisionId):
            raise ValueError("Gibson part sourceRevisionId must be a valid identity or None.")
        if type(self.enzymeNames) is not tuple or any(type(name) is not str for name in self.enzymeNames):
            raise ValueError("Gibson part enzymeNames must be a tuple of strings.")
        if type(self.digestFragmentIndex) is not int:
            raise ValueError("Gibson part digestFragmentIndex must be an integer.")
        if type(self.sitePolicy) is not str:
            raise ValueError("Gibson part sitePolicy must be a string.")
        if self.targetStart is not None and type(self.targetStart) is not int:
            raise ValueError("Gibson part targetStart must be an integer or None.")
        if self.targetEnd is not None and type(self.targetEnd) is not int:
            raise ValueError("Gibson part targetEnd must be an integer or None.")
        if type(self.homologyMode) is not str:
            raise ValueError("Gibson part homologyMode must be a string.")
        if type(self.bridgePayload) is not str:
            raise ValueError("Gibson part bridgePayload must be a string.")


@dataclass(frozen=True, slots=True)
class GibsonDesignSnapshot:
    """Full reconstructable bench design recipe linked to a saved construct revision."""

    designId: str
    productRevisionId: str
    constructName: str
    createdAt: str
    targetTopology: str
    kit: str
    polymerasePreset: str
    minOverlapBp: int
    maxOverlapBp: int
    targetOverlapTmC: float
    designSangerPrimers: bool
    annotateJunctions: bool
    vectorMassNg: float
    reactionVolumeUl: float
    globalInsertRatio: float | None
    parts: tuple[GibsonDesignPartSnapshot, ...]
    spacers: tuple[tuple[str, str, str], ...] = ()
    partStocks: tuple[tuple[str, float], ...] = ()
    partRatios: tuple[tuple[str, float], ...] = ()
    warnings: tuple[str, ...] = ()
    primerCount: int = 0
    junctionCount: int = 0

    def __post_init__(self) -> None:
        if not isValidIdentity(self.designId):
            raise ValueError("Gibson design snapshot requires a valid designId.")
        if not isValidIdentity(self.productRevisionId):
            raise ValueError("Gibson design snapshot requires a valid productRevisionId.")
        if type(self.constructName) is not str or not self.constructName.strip():
            raise ValueError("Gibson design snapshot requires a construct name.")
        if type(self.createdAt) is not str or not self.createdAt.strip():
            raise ValueError("Gibson design snapshot requires createdAt timestamp.")
        for textField in ("targetTopology", "kit", "polymerasePreset"):
            if type(getattr(self, textField)) is not str:
                raise ValueError(f"Gibson design snapshot {textField} must be a string.")
        for intField in ("minOverlapBp", "maxOverlapBp", "primerCount", "junctionCount"):
            if type(getattr(self, intField)) is not int:
                raise ValueError(f"Gibson design snapshot {intField} must be an integer.")
        for boolField in ("designSangerPrimers", "annotateJunctions"):
            if type(getattr(self, boolField)) is not bool:
                raise ValueError(f"Gibson design snapshot {boolField} must be a boolean.")
        for floatField in ("targetOverlapTmC", "vectorMassNg", "reactionVolumeUl"):
            val = getattr(self, floatField)
            if type(val) not in (int, float) or not math.isfinite(float(val)):
                raise ValueError(f"Gibson design snapshot {floatField} must be a finite number.")
            object.__setattr__(self, floatField, float(val))
        if self.globalInsertRatio is not None:
            if type(self.globalInsertRatio) not in (int, float) or not math.isfinite(float(self.globalInsertRatio)):
                raise ValueError("Gibson design snapshot globalInsertRatio must be a finite number or None.")
            object.__setattr__(self, "globalInsertRatio", float(self.globalInsertRatio))
        if type(self.parts) is not tuple or any(type(p) is not GibsonDesignPartSnapshot for p in self.parts):
            raise ValueError("Gibson design snapshot parts must be a tuple of GibsonDesignPartSnapshot.")
        if len({p.partId for p in self.parts}) != len(self.parts):
            raise ValueError("Gibson design snapshot part IDs must be unique.")
        if type(self.spacers) is not tuple:
            raise ValueError("Gibson design snapshot spacers must be a tuple.")
        for spacer in self.spacers:
            if (
                type(spacer) is not tuple
                or len(spacer) != 3
                or not isValidIdentity(spacer[0])
                or not isValidIdentity(spacer[1])
                or type(spacer[2]) is not str
            ):
                raise ValueError("Invalid spacer entry in Gibson design snapshot.")
        for pairField in ("partStocks", "partRatios"):
            entries = getattr(self, pairField)
            if type(entries) is not tuple:
                raise ValueError(f"Gibson design snapshot {pairField} must be a tuple.")
            normalized: list[tuple[str, float]] = []
            for item in entries:
                if (
                    type(item) is not tuple
                    or len(item) != 2
                    or not isValidIdentity(item[0])
                    or type(item[1]) not in (int, float)
                    or not math.isfinite(float(item[1]))
                ):
                    raise ValueError(f"Invalid entry in Gibson design snapshot {pairField}.")
                normalized.append((item[0], float(item[1])))
            object.__setattr__(self, pairField, tuple(normalized))
        if type(self.warnings) is not tuple or any(type(w) is not str for w in self.warnings):
            raise ValueError("Gibson design snapshot warnings must be a tuple of strings.")
