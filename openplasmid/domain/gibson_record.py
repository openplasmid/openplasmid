"""User-documented provenance and reconstructable design snapshots for saved Gibson assemblies."""

from dataclasses import dataclass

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
        if not self.constructName.strip():
            raise ValueError("Gibson design snapshot requires a construct name.")
        if not self.createdAt.strip():
            raise ValueError("Gibson design snapshot requires createdAt timestamp.")
