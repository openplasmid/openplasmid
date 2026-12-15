"""Preserve coding traversal, partial ends and accession evidence on derived annotations."""

from collections.abc import Iterable, Mapping, Sequence
from copy import deepcopy
from dataclasses import dataclass
from itertools import accumulate, pairwise
import re
from typing import TYPE_CHECKING

from Bio.Data import CodonTable
from Bio.Seq import Seq
from Bio.SeqFeature import (
    AfterPosition, BeforePosition, CompoundLocation, ExactPosition, Location,
    LocationParserError, SeqFeature, SimpleLocation,
)
from Bio.SeqRecord import SeqRecord

if TYPE_CHECKING:
    from openplasmid.domain.sequence import SequenceRevision


CDS_ENDS = "vibegene_cds_ends"
PARTIAL_ENDS = "vibegene_partial_ends"
CUT_SPLIT_ORIGIN = "vibegene_split_origin"
CDS_REVIEW = "vibegene_cds_review"
PARTIAL_QUALIFIER = "vibegene_partial"
PARTIAL_OPERATIONS = ("digest", "pcr", "assembly", "selection")
CDS_INTERPRETATION_FLAGS = ("pseudo", "pseudogene", "ribosomal_slippage", "exception", "partial")
CDS_EXCEPTION_MAP = "vibegene_except_map"
MISSING_PARENT_END = "the parent does not identify its missing coding end"
MISSING_EXCEPTION_MAP = "translation exception coordinates require the recorded parent mapping"
_FIVE = "5prime"
_THREE = "3prime"
_EXCEPTION = re.compile(r"\(pos:(.+),\s*aa:([^(),\s]+)\)")
_PHASES = {"1", "2", "3"}
_TABLE_IDS = {str(tableId) for tableId in CodonTable.unambiguous_dna_by_id}


@dataclass(frozen=True, slots=True)
class AnnotationPlacement:
    """One source interval and its occupied interval on a projected molecule."""

    sourcePart: int
    sourceStart: int
    sourceEnd: int
    location: SimpleLocation


def exactLocalParts(
    location: Location | None, *, requireNonempty: bool = True,
) -> tuple[SimpleLocation, ...] | None:
    """Return local exact parts for a location, or None when any bound is fuzzy or remote."""
    if location is None:
        return None
    parts = tuple(location.parts)
    if not parts or any(
        type(part.start) is not ExactPosition
        or type(part.end) is not ExactPosition
        or bool(part.ref)
        or bool(part.ref_db)
        or (requireNonempty and part.start >= part.end)
        for part in parts
    ):
        return None
    return parts


def hasSourceMetadata(record: SeqRecord) -> bool:
    """Return whether a record carries annotations or dbxrefs beyond type and topology."""
    return bool(set(record.annotations) - {"molecule_type", "topology"} or record.dbxrefs)


def shouldReverseUnstrandedJoin(
    parts: Sequence[SimpleLocation], operator: str, orientation: int,
) -> bool:
    """Return whether a multi-part unstranded join reverses order under reverse orientation."""
    return (
        orientation == -1
        and operator == "join"
        and len(parts) > 1
        and all(part.strand in (None, 0) for part in parts)
    )


def _values(value: object) -> list[str]:
    return [str(item) for item in (value if isinstance(value, (list, tuple)) else [value])]


def partialOperations(qualifiers: Mapping[str, object]) -> tuple[str, ...]:
    """Return recorded partial-projection operation tags from feature qualifiers."""
    value = qualifiers.get(PARTIAL_QUALIFIER)
    return () if value is None else tuple(_values(value))


def appendQualifierValues(feature: SeqFeature, key: str, values: Iterable[str]) -> None:
    """Append unique qualifier values to a SeqFeature while preserving order."""
    existing = feature.qualifiers.get(key)
    prior = [] if existing is None else _values(existing)
    feature.qualifiers[key] = list(dict.fromkeys([*prior, *values]))


def hasUnmappedProductException(feature: SeqFeature) -> bool:
    qualifiers = feature.qualifiers
    return (feature.type == "CDS" and "transl_except" in qualifiers
            and qualifiers.get(CDS_EXCEPTION_MAP) != qualifiers["transl_except"])


def protectProductException(feature: SeqFeature) -> SeqFeature:
    """Withhold active recoding inherited from product bytes without a coordinate witness."""
    if not hasUnmappedProductException(feature):
        return feature
    protected = deepcopy(feature)
    appendQualifierValues(protected, "vibegene_lost_except", _values(protected.qualifiers.pop("transl_except")))
    appendQualifierValues(protected, CDS_REVIEW, [MISSING_EXCEPTION_MAP])
    protected.qualifiers.pop(CDS_EXCEPTION_MAP, None)
    protected.qualifiers.pop("translation", None)
    retireProteinIdentity(protected, MISSING_EXCEPTION_MAP, sameLocus=True)
    return protected


def protectInheritedProductExceptions(
    source: "SequenceRevision", identities: Iterable[str], features: list[SeqFeature],
) -> None:
    """Keep the uncertainty of an inherited product exception when a later edit drops its output link."""
    if not any(hasUnmappedProductException(feature) for feature in features):
        return
    sourceFeatures = {view.featureId: feature for view, feature in
                      zip(source.features, source.toSeqRecord().features, strict=True)}
    for i, (identity, feature) in enumerate(zip(identities, features, strict=True)):
        prior = sourceFeatures.get(identity)
        if (prior is not None and prior.location == feature.location
                and prior.qualifiers.get("transl_except") == feature.qualifiers.get("transl_except")):
            features[i] = protectProductException(feature)


def retireProteinIdentity(
    feature: SeqFeature, reason: str, *, sameLocus: bool, previous: SeqFeature | None = None,
) -> tuple[str, ...]:
    """Retain invalidated accession and cross-reference values as attributed source evidence."""
    qualifiers = feature.qualifiers
    retired = []
    prior = previous.qualifiers if previous is not None else {}
    accessions = [*_values(prior.get("protein_id", [])), *_values(qualifiers.pop("protein_id", []))]
    if accessions:
        appendQualifierValues(feature, "vibegene_source_id", accessions)
        retired.append("protein_id")
    assigned = _values(qualifiers.get("db_xref", []))
    review = []
    for item in (*_values(prior.get("db_xref", [])), *assigned):
        database = item.partition(":")[0].casefold()
        if database != "taxon" and not (sameLocus and database == "geneid"):
            review.append(item)
    if review:
        appendQualifierValues(feature, "vibegene_source_xref", review)
        inapplicable = set(review)
        kept = [item for item in assigned if item not in inapplicable]
        if kept:
            qualifiers["db_xref"] = kept
        else:
            qualifiers.pop("db_xref", None)
        retired.append("db_xref")
    if not retired:
        return ()
    message = f"Retired inherited {' and '.join(retired)}: {reason}."
    appendQualifierValues(feature, "vibegene_source_note", [message])
    return (message,)


def _setting(feature: SeqFeature, key: str) -> int | None:
    values = _values(feature.qualifiers.get(key, ["1"]))
    allowed = _PHASES if key == "codon_start" else _TABLE_IDS
    return int(values[0]) if len(values) == 1 and values[0] in allowed else None


def supportedPeptide(feature: SeqFeature, sequence: Seq) -> str | None:
    """Compare interpretable peptide sequences across edits to a known, exact CDS."""
    location = feature.location
    if (feature.type != "CDS" or location is None or location.strand not in (1, -1)
            or getattr(location, "operator", "join") != "join"
            or exactLocalParts(location, requireNonempty=False) is None
            or {"transl_except", PARTIAL_QUALIFIER, CDS_REVIEW, *CDS_INTERPRETATION_FLAGS}.intersection(feature.qualifiers)):
        return None
    phase, tableId = _setting(feature, "codon_start"), _setting(feature, "transl_table")
    if phase is None or tableId is None:
        return None
    bases = str(feature.extract(sequence)).upper().replace("U", "T")[phase - 1:]
    if not bases or set(bases) - set("ACGT") or len(bases) % 3:
        return None
    table = CodonTable.unambiguous_dna_by_id[tableId]
    if set(table.stop_codons).intersection(table.forward_table):
        return None
    peptide = str(Seq(bases).translate(table=tableId))
    if (phase == 1 and bases[:3] in table.start_codons and peptide.endswith("*")
            and "*" not in peptide[:-1]):
        return "M" + peptide[1:]
    return peptide


class CdsProjection:
    """Map an ordered piece of a source CDS into the exact positions retained by a product."""

    def __init__(self, source: SeqFeature, placements: list["AnnotationPlacement"]) -> None:
        self.source = source
        self.offsets = tuple(accumulate(map(len, source.location.parts), initial=0))
        # Equal-valued, overlapping joined parts still have distinct source-part identities.
        self.byPart = {id(piece.location): piece for piece in placements}

    def apply(
        self, child: SeqFeature, *, partial: bool, unverifiedTraversal: bool, label: str,
    ) -> tuple[str, ...]:
        source = self.source
        pieces = [self.byPart[id(part)] for part in child.location.parts]
        warnings = []
        reason = None
        if partial:
            reason = f"only part of CDS {label!r} is retained"
            parentEnds = _values(source.qualifiers.get(CDS_ENDS, []))
            hasPriorPartial = bool(set(partialOperations(source.qualifiers)) & set(PARTIAL_OPERATIONS))
            if unverifiedTraversal or source.location.strand not in (1, -1) or (
                getattr(source.location, "operator", "join") != "join"
            ):
                problem = "coding traversal is uncertain"
            elif (hasPriorPartial and not parentEnds) or set(parentEnds) - {_FIVE, _THREE}:
                problem = MISSING_PARENT_END
            else:
                problem = self._setEndsAndPhase(child, pieces, parentEnds)
            if problem:
                child.qualifiers.pop(CDS_ENDS, None)
                child.qualifiers.pop("codon_start", None)
                appendQualifierValues(child, CDS_REVIEW, [problem])
                warnings.append(f"CDS {label!r}: {problem}.")
        if "transl_except" in source.qualifiers:
            problem = self._projectExceptions(child, pieces, unverifiedTraversal)
            if problem:
                warnings.append(f"CDS {label!r}: {problem}.")
                reason = f"the translation exception for CDS {label!r} cannot be resolved"
                child.qualifiers.pop("translation", None)
        if reason:
            warnings.extend(retireProteinIdentity(child, reason, sameLocus=True))
        return tuple(warnings)

    def _setEndsAndPhase(
        self, child: SeqFeature, pieces: list["AnnotationPlacement"], parentEnds: list[str],
    ) -> str | None:
        intervals = []
        for piece in pieces:
            part = self.source.location.parts[piece.sourcePart]
            withinPart = (piece.sourceStart - int(part.start) if part.strand == 1
                          else int(part.end) - piece.sourceEnd)
            first = self.offsets[piece.sourcePart] + withinPart
            intervals.append((first, first + len(piece.location)))
        if any(a[1] != b[0] for a, b in pairwise(intervals)):
            return "the retained CDS has an internal break in its coding traversal"
        first, last = intervals[0][0], intervals[-1][1]
        ends = set(parentEnds)
        if first:
            ends.add(_FIVE)
        if last < self.offsets[-1]:
            ends.add(_THREE)
        if not ends:
            return "the source mapping does not establish which coding end was lost"
        phase = _setting(self.source, "codon_start")
        if phase is None:
            return "the parent has an invalid coding phase"
        child.qualifiers[CDS_ENDS] = sorted(ends, reverse=True)
        child.qualifiers["codon_start"] = [str(1 + (phase - 1 - first) % 3)]
        return None

    def _projectExceptions(
        self, child: SeqFeature, pieces: list["AnnotationPlacement"], unverified: bool,
    ) -> str | None:
        retained, lost = [], []
        problem = None
        for value in _values(self.source.qualifiers["transl_except"]):
            match = _EXCEPTION.fullmatch(value.strip())
            coordinates = None
            if match and not unverified:
                try:
                    loc = Location.fromstring(match[1])
                except (ValueError, LocationParserError, OverflowError):
                    loc = None
                if loc is not None:
                    coordinates = self._exceptionPositions(loc, pieces)
            if coordinates is None:
                problem = "translation exception positions cannot be mapped uniquely"
            if coordinates:
                location = self._exceptionLocation(coordinates, child.location.strand)
                retained.append(f"(pos:{location},aa:{match[2]})")
            else:
                lost.append(value)
        if lost:
            appendQualifierValues(child, "vibegene_lost_except", lost)
        if retained:
            child.qualifiers["transl_except"] = retained
            child.qualifiers[CDS_EXCEPTION_MAP] = list(retained)
        else:
            child.qualifiers.pop("transl_except", None)
            child.qualifiers.pop(CDS_EXCEPTION_MAP, None)
        if problem:
            appendQualifierValues(child, CDS_REVIEW, [problem])
        return problem

    def _exceptionPositions(
        self, location: Location, pieces: list["AnnotationPlacement"],
    ) -> list[int] | None:
        sourceStrand = self.source.location.strand
        parts = exactLocalParts(location, requireNonempty=False)
        if (location.strand != sourceStrand or sourceStrand not in (-1, 1)
                or getattr(location, "operator", "join") != "join" or parts is None):
            return None
        totalLength = sum(int(part.end) - int(part.start) for part in parts)
        if not 1 <= totalLength <= 3:
            return None
        mapped = []
        for position in location:
            if not any(position in part for part in self.source.location.parts):
                return None
            choices = set()
            for piece in pieces:
                if piece.sourceStart <= position < piece.sourceEnd:
                    offset = position - piece.sourceStart
                    if sourceStrand == piece.location.strand:
                        choices.add(int(piece.location.start) + offset)
                    else:
                        choices.add(int(piece.location.end) - 1 - offset)
            if len(choices) > 1:
                return None
            mapped.extend(choices)
        return mapped if len(mapped) in (0, totalLength) else None

    @staticmethod
    def _exceptionLocation(positions: list[int], strand: int) -> str:
        if strand == -1:
            positions = positions[::-1]
        ranges = [[positions[0], positions[0]]]
        for position in positions[1:]:
            if position == ranges[-1][1] + 1:
                ranges[-1][1] = position
            else:
                ranges.append([position, position])
        parts = [str(a + 1) if a == b else f"{a + 1}..{b + 1}" for a, b in ranges]
        location = parts[0] if len(parts) == 1 else f"join({','.join(parts)})"
        return f"complement({location})" if strand == -1 else location


def setExchangeCdsLocation(feature: SeqFeature, label: str, *, isProduct: bool) -> None:
    """Project retained biological ends onto a GenBank copy of an annotated record."""
    qualifiers = feature.qualifiers
    if feature.type != "CDS":
        if PARTIAL_ENDS not in qualifiers:
            return
        ends = set(_values(qualifiers.get(PARTIAL_ENDS, [])))
        location = feature.location
        if (not ends or ends - {_FIVE, _THREE} or location is None or location.strand not in (-1, 1)
                or getattr(location, "operator", "join") != "join"):
            return
        parts = list(location.parts)
        for side in ends:
            index = 0 if side == _FIVE else -1
            part = parts[index]
            low = (side == _FIVE) == (location.strand == 1)
            bound = part.start if low else part.end
            if type(bound) not in (ExactPosition, BeforePosition if low else AfterPosition):
                continue
            start = BeforePosition(int(part.start)) if low else part.start
            end = part.end if low else AfterPosition(int(part.end))
            parts[index] = SimpleLocation(start, end, strand=part.strand, ref=part.ref, ref_db=part.ref_db)
        feature.location = parts[0] if len(parts) == 1 else CompoundLocation(parts, location.operator)
        return
    if CDS_REVIEW in qualifiers:
        raise ValueError(f"Cannot export CDS {label!r}: {'; '.join(_values(qualifiers[CDS_REVIEW]))}.")
    if isProduct and hasUnmappedProductException(feature):
        raise ValueError(f"Cannot export CDS {label!r}: {MISSING_EXCEPTION_MAP}.")
    if not set(partialOperations(qualifiers)).intersection(PARTIAL_OPERATIONS):
        return
    ends = set(_values(qualifiers.get(CDS_ENDS, [])))
    location = feature.location
    if (not ends or ends - {_FIVE, _THREE} or location is None or location.strand not in (-1, 1)
            or _setting(feature, "codon_start") is None or getattr(location, "operator", "join") != "join"):
        raise ValueError(f"Cannot export partial CDS {label!r}: its missing coding ends are unresolved.")
    parts = list(location.parts)
    for side in ends:
        index = 0 if side == _FIVE else -1
        part = parts[index]
        low = (side == _FIVE) == (location.strand == 1)
        bound = part.start if low else part.end
        if type(bound) not in (ExactPosition, BeforePosition if low else AfterPosition):
            raise ValueError(f"Cannot export partial CDS {label!r}: its stored boundary disagrees with "
                             "the retained coding-end evidence.")
        start = BeforePosition(int(part.start)) if low else part.start
        end = part.end if low else AfterPosition(int(part.end))
        parts[index] = SimpleLocation(start, end, strand=part.strand, ref=part.ref, ref_db=part.ref_db)
    feature.location = parts[0] if len(parts) == 1 else CompoundLocation(parts, location.operator)
