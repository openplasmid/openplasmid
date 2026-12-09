"""Pure value types and read-only reader contracts for restriction, ladder, and feature catalogues."""

from collections.abc import Callable
from dataclasses import dataclass
from math import isfinite
from typing import Literal, Protocol

from openplasmid.domain.validation import isSha256Hex, isValidIdentity, isValidSpan


DEFAULT_LADDER_ID = "psu-1kb-extended"
LadderUnit = Literal["bp", "kDa"]
FeatureTopology = Literal["linear", "circular"]
MatchStrand = Literal[1, -1] | None


@dataclass(frozen=True, slots=True)
class CatalogueRelease:
    """Identify the SQLite snapshot and its captured upstream dictionary.

    The snapshot checksum identifies the database image used for reads. The
    dictionary checksum identifies the captured source, which may have produced
    more than one database build.
    """

    source: str
    biopythonVersion: str
    sourceReleaseDescription: str
    sourceDictionarySha256: str
    snapshotSha256: str
    schemaVersion: int
    createdUtc: str


@dataclass(frozen=True, slots=True)
class CleavagePair:
    """Keep source cut offsets relative to the forward motif, not a user sequence.

    Offsets are zero-based interbase positions. Negative and out-of-motif values
    are valid. The original bottom-from-end offset remains available for audit.
    """

    pairNumber: int
    topOffset: int
    bottomOffset: int
    biopythonBottomFromEnd: int


@dataclass(frozen=True, slots=True)
class EnzymeSupplier:
    """Describe a supplier recorded by this snapshot, not current availability."""

    code: str
    name: str


@dataclass(frozen=True, slots=True)
class CatalogueIssue:
    """Retain a source-quality warning without correcting the source values."""

    code: str
    detail: str


AliasKind = Literal["isoschizomer", "discontinued"]


@dataclass(frozen=True, slots=True)
class EnzymeAlias:
    """Alternative name (active vendor isoschizomer or discontinued name) mapped to a canonical enzyme."""

    name: str
    kind: AliasKind


@dataclass(frozen=True, slots=True)
class EnzymeRecord:
    """Expose one catalogue entry without claiming that digestion is supported.

    Recognition text may include IUPAC ambiguity and alternative motifs separated
    by ``|``. Unknown cuts have an empty cleavagePairs tuple; other unknown source
    values remain None. A motif or known offset is not a simulation-support flag.
    """

    name: str
    rebaseId: int | None
    sourceUrl: str | None
    recognitionSite: str
    recognitionLength: int
    cutNotation: str | None
    cleavageKnown: bool
    overhangType: str
    overhangLength: int | None
    overhangPattern: str | None
    commercialInSnapshot: bool
    cleavagePairs: tuple[CleavagePair, ...]
    suppliers: tuple[EnzymeSupplier, ...]
    issues: tuple[CatalogueIssue, ...]
    aliases: tuple[EnzymeAlias, ...] = ()


@dataclass(frozen=True, slots=True)
class LadderRelease:
    """Identify the released SQLite image used for a size-marker profile."""

    name: str
    snapshotSha256: str
    schemaVersion: int
    biopythonVersion: str
    reviewed: str

    def __post_init__(self) -> None:
        if any(not isValidIdentity(value) for value in (
            self.name, self.biopythonVersion, self.reviewed,
        )):
            raise ValueError("A ladder release requires a name, review date and Biopython version.")
        if not isSha256Hex(self.snapshotSha256):
            raise ValueError("Invalid SHA-256 for the ladder snapshot.")
        if type(self.schemaVersion) is not int or self.schemaVersion != 1:
            raise ValueError("Expected ladder catalogue schema version 1.")


@dataclass(frozen=True, slots=True)
class LadderComponent:
    """A marker component identified by preparation and ordinal, with size in profile units.

    A nominal size is an optional DNA label in bp. Loading mass is unknown in
    this catalogue and cannot be inferred from repeated components.
    """

    preparation: int
    ordinal: int
    size: int | float
    nominalSize: int | None
    sourceId: str

    def __post_init__(self) -> None:
        if any(type(value) is not int or value < 1 for value in (self.preparation, self.ordinal)):
            raise ValueError("Ladder preparations and component ordinals must be positive integers.")
        if (type(self.size) not in (int, float) or self.size <= 0
                or (type(self.size) is float and not isfinite(self.size))):
            raise ValueError("A ladder component requires a finite positive exact size.")
        if self.nominalSize is not None and (
            type(self.nominalSize) is not int or self.nominalSize <= 0
        ):
            raise ValueError("A nominal bp label must be a positive integer.")
        if not isValidIdentity(self.sourceId):
            raise ValueError("A ladder component requires its source identity.")


@dataclass(frozen=True, slots=True)
class LadderProfile:
    """Preserve ordered marker components, release and attribution for offline display."""

    ladderId: str
    name: str
    unit: LadderUnit
    release: LadderRelease
    components: tuple[LadderComponent, ...]
    attributions: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if any(not isValidIdentity(value) for value in (
            self.ladderId, self.name,
        )):
            raise ValueError("A ladder profile requires a valid ID and name.")
        if self.unit not in ("bp", "kDa") or not isinstance(self.release, LadderRelease):
            raise ValueError("A ladder profile requires a supported unit and release.")
        if (type(self.components) is not tuple or not self.components
                or any(not isinstance(component, LadderComponent) for component in self.components)):
            raise ValueError("A ladder profile requires immutable component records.")
        if self.unit == "bp" and any(type(component.size) is not int for component in self.components):
            raise ValueError("DNA marker sizes must be integer bp values.")
        if self.unit == "kDa" and any(component.nominalSize is not None for component in self.components):
            raise ValueError("Protein marker sizes cannot have nominal bp labels.")
        identities = [(component.preparation, component.ordinal) for component in self.components]
        if len(set(identities)) != len(identities):
            raise ValueError("A ladder profile contains duplicate component identities.")
        if type(self.attributions) is not tuple or any(
            not isValidIdentity(text) for text in self.attributions
        ):
            raise ValueError("Ladder attributions must be immutable nonblank text values.")

    @property
    def range(self) -> tuple[int | float, int | float]:
        """Return shortest and longest actual sizes in the profile's own unit."""
        sizes = tuple(component.size for component in self.components)
        return min(sizes), max(sizes)


@dataclass(frozen=True, slots=True)
class FeatureSource:
    """Provenance and reuse terms recorded by the catalogue."""

    id: str
    title: str
    url: str
    license: str
    licenseUrl: str
    attribution: str


@dataclass(frozen=True, slots=True)
class FeatureRecord:
    """One reference identity and its recorded sequence fingerprint."""

    id: str
    label: str
    kind: str
    source: FeatureSource
    sourceRecord: str
    lengthBp: int
    sequenceSha256: str
    topology: FeatureTopology
    aliases: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class FeatureMatch:
    """An exact match spanning the supplied interval or entire circular molecule.

    Strand is +1 or -1 relative to the stored linear reference or the canonical
    circular sequence. None means the two orientations are indistinguishable.
    """

    record: FeatureRecord
    strand: MatchStrand


@dataclass(frozen=True, slots=True)
class FeatureHit:
    """One exact reference and locus in a scanned DNA sequence.

    Segments are zero-based, end-exclusive intervals in the supplied sequence's
    forward order, with a second interval starting at zero for a wrapped hit.
    Strand is +1 for the stored reference orientation, -1 for its reverse
    complement, or None if both orientations match the same locus.
    """

    record: FeatureRecord
    segments: tuple[tuple[int, int], ...]
    strand: MatchStrand

    def __post_init__(self) -> None:
        if (
            type(self.segments) is not tuple
            or not self.segments
            or any(not isValidSpan(segment) for segment in self.segments)
        ):
            raise ValueError("FeatureHit requires at least one valid half-open segment.")
        if self.strand is not None and (type(self.strand) is not int or self.strand not in (1, -1)):
            raise ValueError("FeatureHit strand must be 1, -1, or None.")

    @property
    def start0(self) -> int:
        """Return the zero-based start in the supplied sequence's forward order."""
        return self.segments[0][0]

    @property
    def lengthBp(self) -> int:
        """Return the full matched length in base pairs."""
        return self.record.lengthBp


class RestrictionCatalogueReader(Protocol):
    """Read-only restriction catalogue contract consumed by restriction operations."""

    @property
    def release(self) -> CatalogueRelease:
        """Return the immutable provenance of the snapshot supplying the definitions."""
        ...

    @property
    def metadata(self) -> dict[str, str]:
        """Return a fresh metadata dictionary, preserving source notices and limitations."""
        ...

    def get(self, name: str) -> EnzymeRecord:
        """Look up an exact enzyme name case-insensitively."""
        ...


class FeatureCatalogueReader(Protocol):
    """Read-only feature catalogue contract consumed by exact label detection."""

    @property
    def release(self) -> str:
        """SHA-256 of the SQLite snapshot supplying this reader's exact matches."""
        ...

    def identify(self, sequence: str, *, circular: bool = False) -> tuple[FeatureMatch, ...]:
        """Identify exactly the supplied DNA by reference length and fingerprint."""
        ...

    def scan(
        self, sequence: str, *, circular: bool = False,
        isCanceled: Callable[[], bool] | None = None,
    ) -> tuple[FeatureHit, ...]:
        """Find exact linear-reference windows on either strand of the supplied DNA."""
        ...
