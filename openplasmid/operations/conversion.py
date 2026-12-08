"""Convert sequence selections for copying and map translated codons to their source positions."""

from collections.abc import Callable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field, replace
from itertools import islice
import re
from typing import Literal

from Bio.Data import CodonTable
from Bio.Seq import Seq

from openplasmid.domain.cds_annotations import (
    CDS_ENDS,
    CDS_INTERPRETATION_FLAGS,
    CDS_REVIEW,
    PARTIAL_QUALIFIER,
    partialOperations,
)
from openplasmid.domain.coordinates import SelectionSegment, SequenceSelection
from openplasmid.domain.features import SequenceFeature
from openplasmid.domain.sequence import UNVERIFIED_TRAVERSAL_WARNING, MoleculeType, SequenceRevision
from openplasmid.domain.validation import DEFINITE_DNA_BASES, DNA_ALPHABET, RNA_ALPHABET


_DNA_COMPLEMENT_MAP = str.maketrans(
    "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
    "TGCAYRSWMKVHDBNtgcayrswmkvhdbn",
)
_RNA_COMPLEMENT_MAP = str.maketrans(
    "ACGURYSWKMBDHVNacguryswkmbdhvn",
    "UGCAYRSWMKVHDBNugcayrswmkvhdbn",
)
_TRANSCRIBE = str.maketrans("Tt", "Uu")
_BACK_TRANSCRIBE = str.maketrans("Uu", "Tt")
_CODE_DISPLAY_NAMES = {
    4: "Mold/Protozoan/Coelenterate Mitochondrial and Mycoplasma/Spiroplasma",
    11: "Bacterial, Archaeal and Plant Plastid",
}
_CODE_SEARCH_ALIASES = {
    3: ("Fungal mitochondrial",),
    4: ("Fungal mitochondrial",),
    11: ("Archaea", "Chloroplast"),
    12: ("Fungal nuclear",),
}

CopyFormat = Literal["stored", "complement", "reverse", "rna", "dna", "protein"]
TableSource = Literal["annotation", "standard", "document", "override"]
MAX_CDS_CODING_BASES = 150_000
MAX_TOTAL_CDS_CODING_BASES = 600_000


@dataclass(frozen=True, slots=True)
class GeneticCodePreference:
    """Choose a document preview table and whether it applies to annotated CDSs.

    An omitted table defaults to standard code 1 where a CDS has no explicit
    table. Retain unknown positive IDs so the preview can report their status.
    """

    tableId: int | None = None
    overrideAnnotated: bool = False

    def __post_init__(self) -> None:
        if self.tableId is not None and (type(self.tableId) is not int or self.tableId < 1):
            raise ValueError("A genetic code ID must be a positive integer.")
        if type(self.overrideAnnotated) is not bool:
            raise ValueError("The annotated CDS preview setting must be a boolean.")
        if self.overrideAnnotated and self.tableId is None:
            raise ValueError("Choose a genetic code before overriding annotated CDSs.")


DEFAULT_GENETIC_CODE = GeneticCodePreference()


@dataclass(frozen=True, slots=True)
class CdsTranslationSettings:
    """Translation settings from CDS qualifiers and document preferences."""

    codonStart: int | None
    tableId: int | None
    annotatedTable: int | None
    tableSource: TableSource
    problem: str | None


@dataclass(frozen=True, slots=True)
class GeneticCodeOption:
    """Describe an offline NCBI table and any implementation limit."""

    tableId: int
    name: str
    aliases: tuple[str, ...]
    unavailableReason: str | None


@dataclass(frozen=True, slots=True)
class CodonPlacement:
    """Map one translated codon to its exact three stored sequence positions."""

    codonIndex: int
    aminoAcid: str
    positions: tuple[int, int, int]
    centerPosition: int
    strand: int


def translatedResidueCount(text: str) -> int:
    """Count amino-acid symbols in a translation, excluding stop markers."""
    return len(text) - text.count("*")


@dataclass(frozen=True, slots=True)
class CdsTranslation:
    """Codon translation tied to a specific snapshot and feature ID.

    isValid means supported inputs produced at least one mapped codon. Warnings
    report incomplete codons, internal stops, ambiguity and imported-protein
    differences; this flag does not establish that the CDS is complete.
    """

    featureId: str
    label: str
    revisionId: str
    codonStart: int | None
    translTable: int | None
    strand: int | None
    proteinSequence: str
    codons: tuple[CodonPlacement, ...]
    trailingBases: int
    importedTranslation: str | None
    matchesImported: bool | None
    isValid: bool
    warnings: tuple[str, ...]
    annotatedTable: int | None
    tableSource: TableSource

    # matchesImported compares the computed CDS translation (with complete-CDS initiation) allowing an omitted terminal stop.
    completeCdsMatchesImported: bool | None = None
    comparisonNote: str = ""

    @property
    def lengthAa(self) -> int:
        """Return the number of amino acids represented in the translation."""
        return translatedResidueCount(self.proteinSequence)


@dataclass(frozen=True, slots=True)
class _FrameCodons(Sequence[CodonPlacement]):
    letters: str = field(repr=False)
    start: int
    size: int
    strand: int
    tableId: int
    moleculeType: MoleculeType

    def __len__(self) -> int:
        return self.size

    def __getitem__(self, index: int | slice) -> CodonPlacement | tuple[CodonPlacement, ...]:
        if isinstance(index, slice):
            return tuple(self.codonAt(position) for position in range(self.size)[index])
        return self.codonAt(range(self.size)[index])

    def codonAt(self, index: int) -> CodonPlacement:
        first = self.start + self.strand * 3 * index
        center = first + self.strand
        last = center + self.strand
        codon = self.letters[first] + self.letters[center] + self.letters[last]
        if self.strand == -1:
            codon = codon.translate(
                _DNA_COMPLEMENT_MAP if self.moleculeType == "DNA" else _RNA_COMPLEMENT_MAP,
            )
        table = CodonTable.unambiguous_dna_by_id[self.tableId]
        return CodonPlacement(
            index, translateCodon(codon, table, self.tableId),
            (first, center, last), center, self.strand,
        )

    def indicesInRange(self, start: int, end: int, *, offset: int) -> range:
        origin = self.start + offset * self.strand
        if self.strand == 1:
            first, stop = start - origin, end - origin
        else:
            first, stop = origin - end + 1, origin - start + 1
        # Round each boundary up to the next codon index and clip to this frame.
        return range(max(0, (first + 2) // 3), min(self.size, (stop + 2) // 3))


@dataclass(frozen=True, slots=True)
class FrameTranslation:
    """Map an ordinary whole-record reading frame to stored sequence positions.

    Signed frames ±1 to ±3 start at the physical 5′ end of the strand with offsets 0–2.
    Circular records use the stored linearization for full-record frames.
    """

    revisionId: str
    frame: int
    strand: int
    translTable: int
    tableSource: TableSource
    trailingBases: int
    warnings: tuple[str, ...]
    _codons: _FrameCodons | None = field(default=None, repr=False)

    @property
    def codons(self) -> Sequence[CodonPlacement]:
        """Return a lazily indexed, immutable sequence of mapped codons."""
        return self._codons if self._codons is not None else ()

    @property
    def proteinSequence(self) -> str:
        """Materialize the entire frame; use codonsInRange for bounded display."""
        return "".join(codon.aminoAcid for codon in self.codons)

    @property
    def isValid(self) -> bool:
        """Report whether this frame can produce at least one mapped codon."""
        return bool(self.codons)

    def codonsInRange(self, start: int, end: int) -> tuple[CodonPlacement, ...]:
        """Return placements centered in the stored half-open interval."""
        codons = self._codons
        if codons is None:
            return ()
        return tuple(codons.codonAt(index) for index in codons.indicesInRange(start, end, offset=1))

    def selectedCodons(self, selection: SequenceSelection) -> Iterator[CodonPlacement]:
        """Yield complete codons contained in the selected segment set."""
        codons = self._codons
        if codons is None:
            return
        if not selection.isCompound:
            # Both endpoints (and hence the middle) must fall inside the interval.
            start, end = selection.segments[0]
            start, end = (start, end - 2) if self.strand == 1 else (start + 2, end)
            for index in codons.indicesInRange(start, end, offset=0):
                yield codons.codonAt(index)
            return
        seen: set[int] = set()
        for start, end in _segmentsForStrand(selection, self.strand):
            for index in codons.indicesInRange(start, end, offset=0):
                if index in seen:
                    continue
                codon = codons.codonAt(index)
                if all(selection.contains(position) for position in codon.positions):
                    seen.add(index)
                    yield codon


@dataclass(frozen=True, slots=True)
class ConversionPreview:
    """Carry text, output orientation and any translation used for copy."""

    text: str
    moleculeType: MoleculeType
    orientation: str
    translation: CdsTranslation | FrameTranslation | None = None
    codons: tuple[CodonPlacement, ...] = ()
    excludedBases: int = 0
    warnings: tuple[str, ...] = ()

    @property
    def isAvailable(self) -> bool:
        """Report whether this preview has text that can be copied."""
        return bool(self.text)


def geneticCodeProblem(tableId: int) -> str | None:
    """Report whether a table supports translation with unambiguous stops."""
    table = CodonTable.unambiguous_dna_by_id.get(tableId)
    if table is None:
        return f"Unsupported genetic code {tableId}."
    if set(table.stop_codons).intersection(table.forward_table):
        return f"Genetic code {tableId} has context-dependent stop codons and is unsupported."
    return None


def geneticCodeOptions() -> tuple[GeneticCodeOption, ...]:
    """List NCBI tables by ID from the installed Biopython data."""
    options = []
    for tableId, table in sorted(CodonTable.unambiguous_dna_by_id.items()):
        names = tuple(name for name in table.names if name)
        displayName = _CODE_DISPLAY_NAMES.get(
            tableId, ", ".join(name for name in names if not name.startswith("SGC")),
        )
        options.append(GeneticCodeOption(
            tableId, displayName, names + _CODE_SEARCH_ALIASES.get(tableId, ()),
            geneticCodeProblem(tableId),
        ))
    return tuple(options)


def complementBases(sequence: str, moleculeType: MoleculeType) -> str:
    """Return the base-for-base complement in the same orientation and case.

    Args:
        sequence: Nucleic-acid string in stored 5'->3' order.
        moleculeType: Must be 'DNA' or 'RNA'; protein has no complement.

    Raises:
        ValueError: Protein input or unexpected sequence characters.
    """
    if moleculeType == "protein":
        raise ValueError("Protein sequences have no complementary strand.")
    if moleculeType == "DNA":
        invalid = set(sequence.upper()) - DNA_ALPHABET
        if invalid:
            raise ValueError(f"Unsupported DNA symbols for complement: {sorted(invalid)!r}.")
        return sequence.translate(_DNA_COMPLEMENT_MAP)
    if moleculeType == "RNA":
        invalid = set(sequence.upper()) - RNA_ALPHABET
        if invalid:
            raise ValueError(f"Unsupported RNA symbols for complement: {sorted(invalid)!r}.")
        return sequence.translate(_RNA_COMPLEMENT_MAP)
    raise ValueError(f"Unsupported molecule type: {moleculeType!r}.")


def reverseComplementBases(sequence: str, moleculeType: MoleculeType) -> str:
    """Return the 5'->3' reverse complement, preserving original letter case."""
    return complementBases(sequence, moleculeType)[::-1]


def extractSegmentsSequence(
    sequence: str | SequenceRevision,
    segments: Sequence[tuple[int, int]],
    *,
    strand: int = 1,
    moleculeType: MoleculeType | None = None,
) -> str:
    """Extract and join half-open segments in order, defaulting to the revision's alphabet."""
    if strand not in (1, -1):
        raise ValueError("Strand must be 1 or -1 for biological extraction.")
    if moleculeType is None:
        moleculeType = sequence.moleculeType if isinstance(sequence, SequenceRevision) else "DNA"
    length = len(sequence)
    chunks: list[str] = []
    for start, end in segments:
        if not 0 <= start <= end <= length:
            raise ValueError("Segment interval lies outside the sequence.")
        if isinstance(sequence, SequenceRevision):
            chunk = sequence.sequenceSlice(start, end)
        else:
            chunk = sequence[start:end]
        if strand == -1:
            chunk = reverseComplementBases(chunk, moleculeType)
        chunks.append(chunk)
    return "".join(chunks)


def _qualifierInt(
    qualifiers: dict[str, tuple[str, ...]],
    key: str,
    default: int | None,
) -> tuple[int | None, str | None]:
    if key not in qualifiers:
        return default, None
    values = qualifiers[key]
    if not values:
        return None, f"Invalid {key} qualifier: no value was supplied."
    numbers: set[int] = set()
    for value in values:
        text = value.strip()
        try:
            if re.fullmatch(r"[+-]?[0-9]+", text) is None:
                raise ValueError
            numbers.add(int(text))
        except ValueError:
            return None, f"Invalid {key} qualifier value: {value!r}."
    if len(numbers) != 1:
        return None, f"Conflicting {key} qualifier values: {', '.join(map(repr, values))}."
    return numbers.pop(), None


def _documentCode(preference: GeneticCodePreference) -> tuple[int, TableSource]:
    if preference.tableId is None:
        return 1, "standard"
    return preference.tableId, "document"


def _cdsCode(
    qualifiers: dict[str, tuple[str, ...]], preference: GeneticCodePreference,
) -> tuple[int | None, int | None, TableSource, str | None]:
    annotated, error = _qualifierInt(qualifiers, "transl_table", None)
    if error is not None:
        return None, None, "annotation", error
    if annotated is None:
        tableId, source = _documentCode(preference)
        return tableId, None, source, geneticCodeProblem(tableId)
    error = geneticCodeProblem(annotated)
    if error is not None:
        return annotated, annotated, "annotation", error
    preview = preference.tableId
    if preference.overrideAnnotated and preview is not None and preview != annotated:
        return preview, annotated, "override", geneticCodeProblem(preview)
    return annotated, annotated, "annotation", None


def cdsTranslationSettings(
    qualifiers: dict[str, tuple[str, ...]], preference: GeneticCodePreference = DEFAULT_GENETIC_CODE,
    *, allowPartial: bool = False,
) -> CdsTranslationSettings:
    """Resolve the coding offset, table, and any qualifier that prevents interpretation."""
    phaseRequired = allowPartial and (
        CDS_ENDS in qualifiers or "partial" in qualifiers or bool(partialOperations(qualifiers))
    )
    codonStart, startProblem = _qualifierInt(qualifiers, "codon_start", None if phaseRequired else 1)
    tableId, annotated, source, problem = _cdsCode(qualifiers, preference)
    if startProblem is not None or (codonStart is not None and codonStart not in (1, 2, 3)):
        problem = startProblem or f"Unsupported codon_start={codonStart!r}. Expected 1, 2, or 3."
    elif problem is None:
        problem = _cdsQualifierProblem(qualifiers, allowPartial=allowPartial)
        if problem is None and codonStart is None:
            problem = "Partial CDS coding phase is unresolved. An explicit codon_start is required."
    return CdsTranslationSettings(codonStart, tableId, annotated, source, problem)


def translateCodon(codon: str, table: CodonTable.CodonTable, translTable: int) -> str:
    """Translate a three-base codon using its NCBI table or Biopython IUPAC fallback."""
    dnaCodon = codon.upper().replace("U", "T")
    if dnaCodon in table.forward_table:
        return table.forward_table[dnaCodon]
    if dnaCodon in table.stop_codons:
        return "*"
    return str(Seq(dnaCodon).translate(table=translTable))


def _translatePositions(
    letters: str, positions: Sequence[int], strand: int, tableId: int,
) -> tuple[str, tuple[CodonPlacement, ...], int]:
    """Use already strand-oriented letters indexed by stored reference positions."""
    table = CodonTable.unambiguous_dna_by_id[tableId]
    codons: list[CodonPlacement] = []
    trailing = len(positions) % 3
    for index, offset in enumerate(range(0, len(positions) - trailing, 3)):
        first, center, last = positions[offset:offset + 3]
        codon = letters[first] + letters[center] + letters[last]
        codons.append(CodonPlacement(
            index, translateCodon(codon, table, tableId), (first, center, last), center, strand,
        ))
    return "".join(codon.aminoAcid for codon in codons), tuple(codons), trailing


def _residueWarnings(protein: str) -> list[str]:
    warnings: list[str] = []
    if "*" in protein[:-1]:
        warnings.append("Translation contains an internal stop codon (*).")
    ambiguous = ", ".join(symbol for symbol in "BZJX" if symbol in protein)
    if ambiguous:
        warnings.append(f"Translation contains ambiguous codons ({ambiguous}).")
    return warnings


def _trailingWarning(trailing: int) -> str:
    return f"Incomplete trailing codon ({trailing} base(s) excluded)."


def cdsOccupancyProblem(revision: SequenceRevision, feature: SequenceFeature, strand: int) -> str | None:
    """Check an already resolved CDS against physical strand occupancy."""
    if (strand == -1 and revision.strandState == "single") or (
        revision.duplexGeometry is not None and not revision.containsStrandParts(
            tuple((part.start, part.end) for part in feature.parts), strand,
        )
    ):
        return "CDS includes positions without bases on its coding strand."
    return None


def _codingPositions(
    feature: SequenceFeature,
    *,
    maxCodingBases: int | None = None,
) -> tuple[list[int], int | None, str | None]:
    if not feature.parts:
        return [], feature.strand, "Feature has no location parts."
    if feature.operator not in (None, "join"):
        return (
            [], feature.strand,
            f"CDS compound location operator {feature.operator!r} is unsupported; expected 'join'.",
        )
    partSpans: list[tuple[int, int, int]] = []
    strandsSeen: set[int] = set()
    totalBases = 0
    for part in feature.parts:
        if not part.isSelectable or part.start is None or part.end is None:
            return [], feature.strand, "CDS contains uncertain or remote location parts."
        partStrand = part.strand if part.strand in (1, -1) else feature.strand
        if partStrand not in (1, -1):
            return [], feature.strand, "CDS strand must be +1 or -1 to align codons."
        strandsSeen.add(partStrand)
        if len(strandsSeen) > 1:
            return [], None, "CDS mixed strands are unsupported; joined parts must share a strand."
        partSpans.append((part.start, part.end, partStrand))
        totalBases += part.end - part.start
    effectiveStrand = next(iter(strandsSeen))
    if maxCodingBases is not None and totalBases > maxCodingBases:
        return (
            [],
            effectiveStrand,
            f"CDS coding span exceeds the maximum supported translation length ({maxCodingBases:,} bases).",
        )
    positions: list[int] = []
    for start, end, partStrand in partSpans:
        if partStrand == 1:
            positions.extend(range(start, end))
        else:
            positions.extend(range(end - 1, start - 1, -1))
    return positions, effectiveStrand, None


def _resolvedCodingPositions(
    revision: SequenceRevision, feature: SequenceFeature, maxCodingBases: int | None = None,
) -> tuple[list[int], int | None, str | None]:
    if revision.hasUnverifiedFeatureTraversal(feature):
        return [], feature.strand, UNVERIFIED_TRAVERSAL_WARNING
    recordLimit = min(max(len(revision) * 2, 30_000), MAX_CDS_CODING_BASES)
    effectiveLimit = recordLimit if maxCodingBases is None else min(maxCodingBases, recordLimit)
    positions, strand, problem = _codingPositions(feature, maxCodingBases=effectiveLimit)
    if problem is None and strand is not None:
        problem = cdsOccupancyProblem(revision, feature, strand)
    return positions, strand, problem


def translateCdsFeature(
    revision: SequenceRevision,
    feature: SequenceFeature,
    preference: GeneticCodePreference = DEFAULT_GENETIC_CODE,
) -> CdsTranslation:
    """Compute a codon-aligned translation for an annotated CDS feature.

    The feature must come from this revision's immutable feature projections.
    Imported /translation qualifiers are retained for comparison only and never
    substituted for the recomputed sequence translation. A terminal stop remains
    in the codon mapping but may be omitted from the imported protein qualifier.
    Exact local parts joined with 'join' are supported; other compound operators
    and transl_except recoding return an invalid result with an explicit warning.
    Joined parts must share one known strand and follow a verified order.
    CDS fragments marked partial by digestion or PCR, or using positions absent
    from the physical coding strand, cannot be translated.
    Tables with context-dependent dual-coded stop codons are also unsupported.
    Eligible complete CDSs translate codon 0 as Met using the selected table's
    start codons; internal codons and free frames use ordinary codon assignments.
    For an eligible complete CDS with an imported protein, comparison reflects
    those start-codon initiation rules.
    The preference normally applies only when /transl_table is absent. An
    explicit override applies to a supported annotated code without editing it.

    Raises:
        ValueError: The feature is not a CDS belonging to the supplied revision.
    """
    if feature not in revision.features or feature.type != "CDS":
        raise ValueError("Choose a CDS feature belonging to the supplied sequence revision.")
    return _translateCdsFeature(revision, feature, preference)


def cdsInitiationIneligibilityReason(
    coding: str,
    ordinaryProtein: str | None,
    qualifiers: Mapping[str, object],
    settings: CdsTranslationSettings,
    *,
    exactBounds: bool = True,
    feature: SequenceFeature | None = None,
) -> str | None:
    """Return why a CDS cannot initiate as Met at codon 0, or None when eligible.

    Complete-CDS initiation requires exact local join/single bounds on strand +1 or -1,
    codon_start == 1, no /pseudo or partial/exception qualifiers, an unambiguous ACGT
    coding span ending in an in-frame terminal stop with no internal stop codons, and
    a valid start codon in the resolved genetic code table.
    """
    if settings.problem is not None:
        return settings.problem.rstrip(".")
    if settings.tableId is None:
        return "no genetic code table is resolved"
    tableProblem = geneticCodeProblem(settings.tableId)
    if tableProblem is not None:
        return tableProblem.rstrip(".")
    if not exactBounds:
        return "the CDS has uncertain or remote bounds"
    if feature is not None and (
        feature.operator not in (None, "join")
        or not feature.parts
        or any(not part.isSelectable or part.start is None or part.end is None for part in feature.parts)
        or feature.strand not in (1, -1)
        or any(
            (part.strand if part.strand in (1, -1) else feature.strand) != feature.strand
            for part in feature.parts
        )
    ):
        return "the CDS has uncertain, remote, or unsupported location bounds"
    flags = [key for key in (*CDS_INTERPRETATION_FLAGS, "transl_except") if key in qualifiers]
    if flags:
        return "the annotation carries " + ", ".join("/" + key for key in flags)
    if PARTIAL_QUALIFIER in qualifiers or CDS_ENDS in qualifiers or CDS_REVIEW in qualifiers:
        return "the annotation is marked as partial or requires review"
    if settings.codonStart != 1:
        return f"codon_start is {settings.codonStart}"
    normalized = coding.upper().replace("U", "T")
    if not normalized:
        return "the CDS contains no coding bases"
    if set(normalized) - DEFINITE_DNA_BASES:
        return "the CDS contains ambiguous bases"
    if len(normalized) < 3:
        return "the CDS has fewer than three coding bases"
    table = CodonTable.unambiguous_dna_by_id[settings.tableId]
    if normalized[:3] not in table.start_codons:
        return f"the first triplet is not a start codon in table {settings.tableId}"
    if len(normalized) < 6 or len(normalized) % 3 or normalized[-3:] not in table.stop_codons:
        return "the CDS lacks an in-frame terminal stop"
    if ordinaryProtein is not None and len(ordinaryProtein) == len(normalized) // 3:
        hasInternalStop = "*" in ordinaryProtein[:-1]
    else:
        hasInternalStop = any(
            normalized[offset:offset + 3] in table.stop_codons
            for offset in range(0, len(normalized) - 3, 3)
        )
    if hasInternalStop:
        return "the CDS contains an internal stop"
    return None


def isCompleteCdsInitiator(
    coding: str,
    ordinaryProtein: str | None,
    qualifiers: Mapping[str, object],
    settings: CdsTranslationSettings,
    *,
    exactBounds: bool = True,
    feature: SequenceFeature | None = None,
) -> bool:
    """Return whether codon 0 of this CDS initiates as Met under complete-CDS rules."""
    return (
        cdsInitiationIneligibilityReason(
            coding,
            ordinaryProtein,
            qualifiers,
            settings,
            exactBounds=exactBounds,
            feature=feature,
        )
        is None
    )


def _completeCdsComparison(
    coding: str,
    ordinaryProtein: str,
    completeProtein: str,
    imported: str,
    settings: CdsTranslationSettings,
    ineligibleReason: str | None,
) -> tuple[bool | None, str]:
    if ineligibleReason is not None:
        return None, f"Complete-CDS comparison unavailable because {ineligibleReason}."
    matches = imported in (completeProtein, completeProtein.removesuffix("*"))
    if not matches:
        if ordinaryProtein[0] != "M":
            return (
                False,
                f"Initiation at {coding[:3]} gives Met under table {settings.tableId}; "
                "complete-CDS translation differs from imported /translation.",
            )
        return False, f"Complete-CDS translation differs from imported /translation under table {settings.tableId}."
    if ordinaryProtein[0] != "M":
        return (
            True,
            f"Initiation at {coding[:3]} gives Met under table {settings.tableId}, "
            "explaining the imported /translation.",
        )
    return True, "Ordinary and complete-CDS translations agree with imported /translation."


def _translateCdsFeature(
    revision: SequenceRevision,
    feature: SequenceFeature,
    preference: GeneticCodePreference,
    *,
    getComplement: Callable[[], str] | None = None,
    maxCodingBases: int | None = None,
) -> CdsTranslation:
    """Translate an owned CDS; bulk callers may share a lazily computed complement."""
    qualifiers = dict(feature.qualifiers)
    rawImported = qualifiers.get("translation", ())
    imported = ("".join(rawImported[0].split()).upper() or None) if rawImported else None
    settings = cdsTranslationSettings(qualifiers, preference)
    codonStart, tableId, problem = settings.codonStart, settings.tableId, settings.problem
    strand = feature.strand
    if revision.moleculeType == "protein":
        problem = "Protein records cannot be translated as CDS features."
    positions: list[int] = []
    if problem is None:
        positions, strand, problem = _resolvedCodingPositions(revision, feature, maxCodingBases)
    if problem is not None:
        return CdsTranslation(
            feature.featureId, feature.label, revision.revisionId, codonStart,
            tableId, strand, "", (), 0, imported, None, False, (problem,),
            settings.annotatedTable, settings.tableSource,
            comparisonNote=f"Complete-CDS comparison unavailable. {problem}" if imported else "",
        )

    if codonStart is None or tableId is None or strand is None:
        raise ValueError("CDS translation requires resolved codon_start, transl_table, and strand.")
    letters = revision.sequence
    if strand == -1:
        letters = (
            getComplement()
            if getComplement is not None
            else complementBases(letters, revision.moleculeType)
        )
    ordinaryProtein, codons, trailing = _translatePositions(
        letters, positions[codonStart - 1:], strand, tableId,
    )
    coding = "".join(
        letters[position] for position in positions[codonStart - 1:]
    ).upper().replace("U", "T")
    ineligibleReason = cdsInitiationIneligibilityReason(
        coding, ordinaryProtein, qualifiers, settings, feature=feature,
    )
    protein = ordinaryProtein
    if ineligibleReason is None and codons and ordinaryProtein[0] != "M":
        codons = (replace(codons[0], aminoAcid="M"), *codons[1:])
        protein = "M" + ordinaryProtein[1:]

    warnings: list[str] = []
    if trailing:
        warnings.append(_trailingWarning(trailing))
    if not codons:
        warnings.append("CDS has fewer than three coding bases after codon_start.")
    warnings.extend(_residueWarnings(protein))

    matchesImported: bool | None = None
    completeMatch: bool | None = None
    comparisonNote = ""
    if imported is not None:
        completeMatch, comparisonNote = _completeCdsComparison(
            coding, ordinaryProtein, protein, imported, settings, ineligibleReason,
        )
        matchesImported = protein == imported or protein.removesuffix("*") == imported
        if not matchesImported:
            warnings.append("Computed translation differs from imported /translation qualifier.")
    elif ineligibleReason is None and ordinaryProtein[0] != "M":
        comparisonNote = f"Initiation at {coding[:3]} gives Met under table {tableId}."

    return CdsTranslation(
        featureId=feature.featureId,
        label=feature.label,
        revisionId=revision.revisionId,
        codonStart=codonStart,
        translTable=tableId,
        strand=strand,
        proteinSequence=protein,
        codons=codons,
        trailingBases=trailing,
        importedTranslation=imported,
        matchesImported=matchesImported,
        isValid=bool(codons),
        warnings=tuple(warnings),
        annotatedTable=settings.annotatedTable,
        tableSource=settings.tableSource,
        completeCdsMatchesImported=completeMatch,
        comparisonNote=comparisonNote,
    )


def _cdsQualifierProblem(
    qualifiers: dict[str, tuple[str, ...]], *, allowPartial: bool,
) -> str | None:
    if CDS_REVIEW in qualifiers:
        return "CDS projection needs review: " + "; ".join(qualifiers[CDS_REVIEW])
    if "transl_except" in qualifiers:
        return "CDS transl_except recoding is unsupported."
    if allowPartial:
        for key in CDS_INTERPRETATION_FLAGS:
            if key != "partial" and key in qualifiers:
                return f"Partial CDS preview is unavailable for an annotation with /{key}."
        return None
    operations = partialOperations(qualifiers)
    for key, label in (("pcr", "PCR"), ("digest", "Digestion"), ("assembly", "Assembly")):
        if key in operations:
            return f"{label} retained only part of this CDS. Translation is unavailable."
    return None


def previewPartialCdsTranslation(
    revision: SequenceRevision, feature: SequenceFeature,
    preference: GeneticCodePreference = DEFAULT_GENETIC_CODE,
) -> tuple[str, int | None, tuple[str, ...]]:
    """Preview the annotated reading frame when its phase, traversal, and bases are resolved."""
    if revision.moleculeType == "protein":
        raise ValueError("Cannot translate a protein revision.")
    if feature not in revision.features or feature.type != "CDS":
        raise ValueError("Choose a CDS feature belonging to the supplied sequence revision.")
    settings = cdsTranslationSettings(dict(feature.qualifiers), preference, allowPartial=True)
    codonStart = settings.codonStart if settings.codonStart in (1, 2, 3) else None
    if settings.problem is not None:
        return "", codonStart, (settings.problem,)
    positions, strand, problem = _resolvedCodingPositions(revision, feature)
    if problem is not None:
        return "", codonStart, (problem,)
    assert codonStart is not None and settings.tableId is not None and strand is not None
    letters = revision.sequence
    if strand == -1:
        letters = complementBases(letters, revision.moleculeType)
    protein, codons, _ = _translatePositions(letters, positions[codonStart - 1:], strand, settings.tableId)
    if not codons:
        return "", codonStart, ("Surviving partial CDS contains fewer than one complete codon.",)
    warnings = (f"Partial CDS preview translated in frame /codon_start={codonStart} ({len(codons) * 3} coding nt).",)
    return protein, codonStart, warnings


def translateAllCds(
    revision: SequenceRevision, preference: GeneticCodePreference = DEFAULT_GENETIC_CODE,
) -> tuple[CdsTranslation, ...]:
    """Translate every CDS in the snapshot and return its result, including any warnings."""
    if revision.moleculeType == "protein":
        return ()
    cdsFeatures = [feature for feature in revision.features if feature.type == "CDS"]
    if not cdsFeatures:
        return ()
    complement: str | None = None

    def getComplement() -> str:
        nonlocal complement
        if complement is None:
            complement = complementBases(revision.sequence, revision.moleculeType)
        return complement

    remainingBudget = MAX_TOTAL_CDS_CODING_BASES
    translations: list[CdsTranslation] = []
    for feature in cdsFeatures:
        if remainingBudget == 0:
            settings = cdsTranslationSettings(dict(feature.qualifiers), preference)
            rawImported = feature.qualifierValues("translation")
            imported = ("".join(rawImported[0].split()).upper() or None) if rawImported else None
            budgetWarning = (
                f"Record CDS translation budget ({MAX_TOTAL_CDS_CODING_BASES:,} coding bases) reached."
            )
            translations.append(CdsTranslation(
                feature.featureId, feature.label, revision.revisionId, settings.codonStart,
                settings.tableId, feature.strand, "", (), 0, imported, None, False,
                (budgetWarning,), settings.annotatedTable, settings.tableSource,
                comparisonNote=f"Complete-CDS comparison unavailable. {budgetWarning}" if imported else "",
            ))
            continue
        translation = _translateCdsFeature(
            revision, feature, preference, getComplement=getComplement, maxCodingBases=remainingBudget,
        )
        translations.append(translation)
        consumed = len(translation.codons) * 3 + translation.trailingBases
        remainingBudget = max(0, remainingBudget - consumed)
    return tuple(translations)


def translateFrame(
    revision: SequenceRevision, frame: int, preference: GeneticCodePreference = DEFAULT_GENETIC_CODE,
) -> FrameTranslation:
    """Resolve a whole-record frame and calculate residues as positions are requested.

    Raises:
        ValueError: The signed frame is outside ±1 to ±3.
    """
    if type(frame) is not int or frame not in (-3, -2, -1, 1, 2, 3):
        raise ValueError("Choose a reading frame from +1 to +3 or −1 to −3.")
    strand = 1 if frame > 0 else -1
    tableId, source = _documentCode(preference)
    if revision.moleculeType == "protein":
        return FrameTranslation(revision.revisionId, frame, strand, tableId, source, 0,
                                ("Protein records cannot be translated as reading frames.",))
    problem = geneticCodeProblem(tableId)
    if problem is not None:
        return FrameTranslation(revision.revisionId, frame, strand, tableId, source, 0, (problem,))

    offset = abs(frame) - 1
    letters = revision.sequence
    lower, upper = revision.strandBounds(strand)
    start = lower + offset if strand == 1 else upper - 1 - offset
    complete, trailing = divmod(max(0, upper - lower - offset), 3)
    warnings: list[str] = []
    if trailing:
        warnings.append(_trailingWarning(trailing))
    if not complete:
        warnings.append("The frame contains no complete codons.")
    codons = _FrameCodons(letters, start, complete, strand, tableId, revision.moleculeType)
    return FrameTranslation(revision.revisionId, frame, strand, tableId, source, trailing,
                            tuple(warnings), codons)


def _segmentsForStrand(
    selection: SequenceSelection, strand: int, *, reverseOrdered: bool | None = None,
) -> tuple[SelectionSegment, ...]:
    # Verified reverse features and detached reverse copies already follow reverse-strand order.
    if reverseOrdered is None:
        reverseOrdered = selection.retainsReverseTraversal or (
            selection.featureId is not None
            and selection.strand == -1
            and not selection.unverifiedTraversal
        )
    if (strand == -1) != reverseOrdered:
        return selection.segments[::-1]
    return selection.segments


def storedSelectionSegments(
    revision: SequenceRevision, selection: SequenceSelection,
) -> tuple[SelectionSegment, ...]:
    """Order selected intervals as they appear on the stored strand."""
    feature = revision.findFeature(selection.featureId)
    unverified = selection.unverifiedTraversal or (
        feature is not None and revision.hasUnverifiedFeatureTraversal(feature)
    )
    reverseOrdered = selection.retainsReverseTraversal or (
        selection.featureId is not None and selection.strand == -1 and not unverified
    )
    return _segmentsForStrand(selection, 1, reverseOrdered=reverseOrdered)


def selectedTranslationCodons(
    translation: CdsTranslation | FrameTranslation, selection: SequenceSelection,
    *, limit: int | None = None,
) -> tuple[CodonPlacement, ...]:
    """Return complete selected codons, optionally taking only the first `limit`."""
    if translation.revisionId != selection.revisionId:
        raise ValueError("The translation does not belong to the selected revision.")
    if isinstance(translation, FrameTranslation):
        matches = translation.selectedCodons(selection)
    else:
        matches = (
            codon for codon in translation.codons
            if all(selection.contains(position) for position in codon.positions)
        )
    return tuple(matches if limit is None else islice(matches, limit))


def _proteinPreview(
    revision: SequenceRevision, selection: SequenceSelection,
    translation: CdsTranslation | FrameTranslation | None,
    feature: SequenceFeature | None,
) -> ConversionPreview:
    if revision.moleculeType == "protein":
        return ConversionPreview("", "protein", "N → C", warnings=("Copy protein as stored.",))
    if translation is None:
        if feature is not None and feature.type == "CDS":
            translation = translateCdsFeature(revision, feature)
        else:
            translation = translateFrame(revision, 1)
    if translation.revisionId != revision.revisionId:
        raise ValueError("The translation does not belong to the selected revision.")
    if not translation.isValid:
        return ConversionPreview(
            "", "protein", "N → C", translation,
            excludedBases=len(selection), warnings=translation.warnings,
        )

    effectiveSelection = selection
    if (isinstance(translation, FrameTranslation) and feature is not None
            and not selection.unverifiedTraversal and revision.hasUnverifiedFeatureTraversal(feature)):
        effectiveSelection = replace(selection, unverifiedTraversal=True)
    codons = selectedTranslationCodons(translation, effectiveSelection)
    if isinstance(translation, FrameTranslation) and not selection.isCompound:
        covered = 3 * len(codons)
    else:
        coveredPositions = {position for codon in codons for position in codon.positions}
        covered = sum(
            start <= position < end
            for start, end in selection.segments for position in coveredPositions
        )
    excluded = len(selection) - covered
    protein = "".join(codon.aminoAcid for codon in codons)
    warnings = _residueWarnings(protein)
    if excluded:
        warnings.append(
            f"Excluded {excluded:,} selected nt in partial codons or outside the coding region."
        )
    if not codons:
        warnings.append("The selection contains no complete codons in this translation.")
    return ConversionPreview(
        protein, "protein", "N → C", translation, codons, excluded, tuple(warnings),
    )


def previewConversion(
    revision: SequenceRevision, selection: SequenceSelection | None, copyFormat: CopyFormat,
    *, translation: CdsTranslation | FrameTranslation | None = None,
) -> ConversionPreview:
    """Project selected stored intervals as copy text without changing the revision.

    DNA↔RNA copy swaps T/U in stored order, retaining case and ambiguity. With
    known duplex geometry, nucleotide copy includes only occupied positions on
    the requested strand.
    Protein copy uses the supplied revision-bound trace, or the linked CDS
    or default +1 frame, retaining only complete selected codons and stops.
    Reverse-complement copy of a whole feature requires verified part order.

    Raises:
        ValueError: The requested format is unknown, or selection/translation
            coordinates do not belong to the supplied revision.
    """
    if copyFormat not in ("stored", "complement", "reverse", "rna", "dna", "protein"):
        raise ValueError(f"Unknown sequence copy format: {copyFormat!r}.")
    moleculeType = revision.moleculeType
    if copyFormat == "rna":
        moleculeType = "RNA"
    elif copyFormat == "dna":
        moleculeType = "DNA"
    elif copyFormat == "protein":
        moleculeType = "protein"
    orientation = "N → C" if moleculeType == "protein" else "5′ → 3′"
    if copyFormat == "complement" and moleculeType != "protein":
        orientation = "3′ → 5′"
    if selection is not None and (
        selection.revisionId != revision.revisionId
        or any(end > len(revision) for _, end in selection.segments)
    ):
        raise ValueError("The selection does not belong to the supplied sequence revision.")
    if selection is None or not len(selection):
        return ConversionPreview(
            "", moleculeType, orientation, warnings=("Select a region to preview it.",),
        )
    feature = None
    if copyFormat in ("reverse", "protein") and selection.featureId is not None:
        feature = revision.findFeature(selection.featureId)
        if feature is None:
            return ConversionPreview(
                "", moleculeType, orientation,
                warnings=("The selected feature is unavailable in this revision.",),
            )
        if feature.snapgeneDirection is not None and feature.strand not in (-1, 1):
            return ConversionPreview(
                "", moleculeType, orientation,
                warnings=(f"SnapGene direction is {feature.snapgeneDirection}. "
                          "Choose a coordinate range or assign a strand to this annotation.",),
            )
    if copyFormat == "protein":
        return _proteinPreview(revision, selection, translation, feature)
    if copyFormat != "stored" and revision.moleculeType == "protein":
        return ConversionPreview(
            "", moleculeType, orientation, warnings=("This format requires DNA or RNA.",),
        )
    if (copyFormat == "reverse" and selection.wholeFeature and feature is not None
            and revision.hasUnverifiedFeatureTraversal(feature)):
        return ConversionPreview(
            "", moleculeType, orientation, warnings=(UNVERIFIED_TRAVERSAL_WARNING,),
        )
    strand = -1 if copyFormat == "reverse" else 1
    segments = storedSelectionSegments(revision, selection)
    if strand == -1:
        segments = segments[::-1]
    warnings = ()
    geometry = revision.duplexGeometry
    if geometry is not None:
        span = geometry.reverseSpan if copyFormat in ("complement", "reverse") else geometry.forwardSpan
        segments = tuple(
            (max(start, span.start), min(end, span.end))
            for start, end in segments if max(start, span.start) < min(end, span.end)
        )
        omittedBases = len(selection) - sum(end - start for start, end in segments)
        if omittedBases:
            warnings = (f"Excluded {omittedBases:,} selected positions without bases on this strand.",)
    text = extractSegmentsSequence(revision, segments, strand=strand)
    if strand == 1:
        if copyFormat == "complement":
            text = complementBases(text, revision.moleculeType)
        elif copyFormat == "rna":
            text = text.translate(_TRANSCRIBE)
        elif copyFormat == "dna":
            text = text.translate(_BACK_TRANSCRIBE)
    return ConversionPreview(text, moleculeType, orientation, warnings=warnings)
