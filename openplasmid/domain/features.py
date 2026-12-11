"""Immutable feature projections and deterministic annotation fingerprints."""

import base64
from dataclasses import dataclass, field
from datetime import date, datetime, timezone
import json
import math
import re
from zoneinfo import ZoneInfo, ZoneInfoNotFoundError

from Bio.SeqFeature import (
    AfterPosition,
    BeforePosition,
    BetweenPosition,
    CompoundLocation,
    ExactPosition,
    OneOfPosition,
    Position,
    Reference,
    SeqFeature,
    SimpleLocation,
    UncertainPosition,
    UnknownPosition,
    WithinPosition,
)

from openplasmid.domain.coordinates import SelectionSegment
from openplasmid.domain.validation import isSha256Hex, isValidIdentity, isValidSpan


FEATURE_LABEL_QUALIFIERS = (
    "label", "ApEinfo_label", "gene", "product", "bound_moiety", "name", "locus_tag", "standard_name",
)
FEATURE_COLOR_QUALIFIER = "vibegene_color"
LABEL_EVIDENCE_QUALIFIER = "vibegene_match"
ANNOTATION_DECISIONS_KEY = "vibegene_label_decisions"
ANNOTATION_CURATION_QUALIFIER = "vibegene_curation"
SNAPGENE_DIRECTION = "vibegene_direction"
SNAPGENE_STRAND_EDIT = "vibegene_strand_edit"

ORF_PREDICTION_CURATION = "orf_prediction"
OFFLINE_MOTIF_CURATION = "offline_motif"
_FEATURE_COLOR = re.compile(r"#[A-Fa-f0-9]{6}")


@dataclass(frozen=True, slots=True)
class SnapgeneFeatureEvidence:
    """Recovered interpretation of an immutable pre-direction-evidence feature."""

    direction: str
    strand: int | None
    flags: tuple[str, ...] = ()
    assigned: bool = False

    def apply(self, feature: SeqFeature) -> None:
        """Apply the interpretation to a detached copy only."""
        if feature.location is not None:
            feature.location.strand = self.strand
        feature.qualifiers[SNAPGENE_DIRECTION] = [self.direction]
        if self.assigned:
            feature.qualifiers[SNAPGENE_STRAND_EDIT] = ["user assigned"]
        for flag in self.flags:
            feature.qualifiers.setdefault(flag, None)


@dataclass(frozen=True, slots=True)
class LabelEvidence:
    """An exact full-reference DNA match, with parts in feature traversal order."""

    catalogueRelease: str
    referenceId: str
    referenceSourceId: str
    referenceSourceRecord: str
    referenceSequenceSha256: str
    parts: tuple[SelectionSegment, ...]
    strand: int | None

    def __post_init__(self) -> None:
        identifiers = (self.referenceId, self.referenceSourceId, self.referenceSourceRecord)
        hashes = (self.catalogueRelease, self.referenceSequenceSha256)
        if (
            any(not isValidIdentity(value) for value in identifiers)
            or any(not isSha256Hex(value) for value in hashes)
            or type(self.parts) is not tuple
            or not self.parts
            or any(not isValidSpan(part) for part in self.parts)
            or (
                self.strand is not None
                and (type(self.strand) is not int or self.strand not in (1, -1))
            )
        ):
            raise ValueError("Invalid exact catalogue match evidence.")

    def qualifierValues(self) -> tuple[str, ...]:
        """Serialize evidence into short textual qualifier values for native and GenBank storage."""
        payload = (
            self.catalogueRelease, self.referenceId, self.referenceSourceId,
            self.referenceSourceRecord, self.referenceSequenceSha256, self.parts, self.strand,
        )
        serialized = json.dumps(payload, ensure_ascii=True, separators=(",", ":")).encode("ascii")
        encoded = base64.urlsafe_b64encode(serialized).decode("ascii")
        # Each value stays on one GenBank feature qualifier line.
        return ("1", *(encoded[start:start + 38] for start in range(0, len(encoded), 38)))


def _projectLabelEvidence(values: tuple[str, ...]) -> LabelEvidence | None:
    if len(values) < 2 or values[0] != "1":
        return None
    try:
        encoded = base64.b64decode("".join(values[1:]), altchars=b"-_", validate=True)
        release, reference, source, sourceRecord, sequenceHash, parts, strand = json.loads(encoded)
        return LabelEvidence(
            release, reference, source, sourceRecord, sequenceHash,
            tuple(tuple(part) for part in parts), strand,
        )
    except (TypeError, ValueError):
        # An imported record can contain an unrelated or malformed qualifier of this name.
        return None


def isFeatureColor(value: object) -> bool:
    """Return whether a color is an explicit six-digit RGB label color."""
    return bool(type(value) is str and _FEATURE_COLOR.fullmatch(value))


@dataclass(frozen=True, slots=True)
class FeaturePart:
    """One part of an annotation location, which may have uncertain bounds.

    Coordinates are zero-based, half-open, and remain in the source's part order.
    Only nonempty intervals with exact local coordinates are selectable.
    """

    start: int | None
    end: int | None
    strand: int | None
    locationText: str
    isSelectable: bool
    _recordedLocationText: str | None = field(default=None, compare=False, repr=False, kw_only=True)

    @property
    def recordedLocationText(self) -> str:
        """Retain uncertainty markers and remote references in source location text."""
        return self._recordedLocationText or self.locationText


@dataclass(frozen=True, slots=True)
class SequenceFeature:
    """Immutable feature data for display.

    featureId is an opaque identity retained when naming the record; sourceId
    retains the imported identifier, including missing or duplicate source IDs.
    label retains the name used to verify recorded operations. displayLabel
    includes repeated qualifier values when naming features in the UI.
    Qualifiers here contain only the text of valued tokens. Flag positions
    retain their order for display. toSeqRecord() preserves original types.
    """

    featureId: str
    type: str
    label: str
    parts: tuple[FeaturePart, ...]
    strand: int | None
    operator: str | None
    qualifiers: tuple[tuple[str, tuple[str, ...]], ...]
    sourceId: str
    labelSource: str | None = None
    color: str | None = None
    labelEvidence: LabelEvidence | None = None
    presenceOnlyQualifiers: frozenset[str] = frozenset()
    qualifierFlagPositions: tuple[tuple[str, tuple[int, ...]], ...] = ()
    _repeatedLabel: tuple[str, str] | None = None

    def __post_init__(self) -> None:
        if self.color is not None and not isFeatureColor(self.color):
            raise ValueError(f"Invalid feature color: {self.color!r}. Expected '#RRGGBB'.")

    @property
    def displayLabel(self) -> str:
        """Prefer the first nonblank name, including later values of a repeated qualifier."""
        return self._repeatedLabel[1] if self._repeatedLabel else self.label

    @property
    def displayLabelSource(self) -> str | None:
        return self._repeatedLabel[0] if self._repeatedLabel else self.labelSource

    def qualifierValues(self, key: str) -> tuple[str, ...]:
        """Return stored display values for a qualifier key without allocating a dict."""
        for existingKey, values in self.qualifiers:
            if existingKey == key:
                return values
        return ()

    def hasQualifier(self, key: str) -> bool:
        """Return whether a qualifier key is present on this feature."""
        return any(existingKey == key for existingKey, _values in self.qualifiers)

    def qualifierDisplayItems(self) -> tuple[tuple[str, str], ...]:
        """Format annotations for inspection while preserving literal values."""
        flags = {key: frozenset(positions) for key, positions in self.qualifierFlagPositions}
        displayed = []
        for key, values in self.qualifiers:
            positions = flags.get(key, ())
            texts = iter(values)
            if not positions and key in self.presenceOnlyQualifiers:
                displayed.append((key, "present"))
                continue
            tokens: list[str] = []
            for index in range(len(values) + len(positions)):
                if index in positions:
                    tokens.append("present")
                else:
                    value = next(texts, None)
                    if value is None:
                        break
                    tokens.append(value or '""')
            for value in texts:
                tokens.append(value or '""')
            displayed.append((key, "; ".join(tokens)))
        return tuple(displayed)


    @property
    def recordedLabelEvidence(self) -> LabelEvidence | None:
        """Read the imported catalogue claim, including evidence stale for this snapshot."""
        if self.labelEvidence is not None:
            return self.labelEvidence
        return _projectLabelEvidence(self.qualifierValues(LABEL_EVIDENCE_QUALIFIER))

    @property
    def snapgeneDirection(self) -> str | None:
        """Source direction declaration, including one recovered from an older capture."""
        return next(iter(self.qualifierValues(SNAPGENE_DIRECTION)), None)

    @property
    def snapgeneDirectionDescription(self) -> str:
        if self.snapgeneDirection is None:
            return ""
        current = {1: "forward", -1: "reverse"}.get(self.strand, "unresolved")
        assigned = " (user assigned)" if self.hasQualifier(SNAPGENE_STRAND_EDIT) else ""
        return f"SnapGene source direction: {self.snapgeneDirection}. Current strand: {current}{assigned}."


@dataclass(frozen=True, slots=True)
class ReferenceRange:
    """A zero-based, half-open range on the referenced record."""

    start: int
    end: int


@dataclass(frozen=True, slots=True)
class PublicationReference:
    """An imported citation with ordered ranges, empty when unspecified."""

    authors: str
    consortium: str
    title: str
    journal: str
    pubmedId: str
    medlineId: str
    comment: str
    ranges: tuple[ReferenceRange, ...]


def projectReference(reference: object, sequenceLength: int) -> PublicationReference:
    """Validate and isolate a Biopython publication reference."""
    if type(reference) is not Reference:
        raise ValueError("Record references must be Biopython Reference values.")
    citation = (
        reference.authors, reference.consrtm, reference.title, reference.journal,
        reference.pubmed_id, reference.medline_id, reference.comment,
    )
    if any(type(value) is not str for value in citation):
        raise ValueError("Publication reference fields must be strings.")
    if type(reference.location) not in (list, tuple):
        raise ValueError("Publication reference ranges must be an ordered list or tuple.")
    ranges = []
    for location in reference.location:
        if (
            type(location) is not SimpleLocation
            or type(location.start) is not ExactPosition
            or type(location.end) is not ExactPosition
            or location.strand is not None
            or location.ref is not None
            or location.ref_db is not None
        ):
            raise ValueError("Publication reference ranges must be exact, unstranded and local.")
        start, end = int(location.start), int(location.end)
        if not 0 <= start < end <= sequenceLength:
            raise ValueError("A publication reference range is empty or outside the sequence.")
        ranges.append(ReferenceRange(start, end))
    return PublicationReference(*citation, ranges=tuple(ranges))


def _nativeDatetime(value: datetime) -> list:
    zone = value.tzinfo
    if zone is None:
        encodedZone = None
    elif type(zone) is timezone:
        encodedZone = ["fixed", value.tzname()]
    elif type(zone) is ZoneInfo and zone.key is not None:
        try:
            standard = value.replace(tzinfo=ZoneInfo(zone.key))
        except ZoneInfoNotFoundError as error:
            raise ValueError(
                f"Native revision datetime timezone {zone.key!r} is unavailable."
            ) from error
        if (standard.utcoffset(), standard.tzname()) != (value.utcoffset(), value.tzname()):
            raise ValueError(f"Native datetime timezone {zone.key!r} conflicts with IANA data.")
        encodedZone = ["zoneinfo", zone.key]
    else:
        raise ValueError("Native revision datetimes require a fixed-offset or named IANA timezone.")
    return ["datetime", value.isoformat(), value.fold, encodedZone]


def canonicalMetadata(
    value: object, _activeContainers: set[int] | None = None, *, native: bool = False,
) -> object:
    """Encode supported metadata deterministically, preserving value/container types.

    Unsupported objects, nonfinite numbers and cyclic containers are rejected.
    Fingerprints sort dictionary keys and use ISO datetimes. Native snapshots
    preserve dictionary order and include the datetime timezone and fold.
    """
    if value is None:
        return ["none"]
    if type(value) in (str, bool, int):
        return [type(value).__name__, value]
    if type(value) is float:
        if not math.isfinite(value):
            raise ValueError("Metadata numbers must be finite.")
        return ["float", value]
    if type(value) in (datetime, date):
        if type(value) is datetime and native:
            return _nativeDatetime(value)
        return [type(value).__name__, value.isoformat()]
    if type(value) not in (dict, list, tuple):
        raise ValueError(f"Unsupported metadata type: {type(value).__name__}.")
    activeContainers = set() if _activeContainers is None else _activeContainers
    if id(value) in activeContainers:
        raise ValueError("Cyclic metadata cannot be preserved in a content fingerprint.")
    activeContainers.add(id(value))
    try:
        if isinstance(value, dict):
            if not all(isinstance(key, str) for key in value):
                raise ValueError("Annotation and qualifier keys must be strings.")
            keys = value if native else sorted(value)
            entries = [
                [key, canonicalMetadata(value[key], activeContainers, native=native)]
                for key in keys
            ]
        else:
            entries = [
                canonicalMetadata(item, activeContainers, native=native)
                for item in value
            ]
        return [type(value).__name__, entries]
    finally:
        activeContainers.remove(id(value))


def _fuzzyPositionBounds(position: WithinPosition | BetweenPosition) -> tuple[int, int]:
    # Biopython 1.88 exposes fuzzy bounds on WithinPosition/BetweenPosition only via _left/_right.
    return position._left, position._right


def _canonicalPosition(position: object, *, native: bool) -> dict[str, object]:
    """Encode Biopython positions with their type and any uncertainty."""
    if type(position) is UnknownPosition:
        return {"type": "UnknownPosition"}
    allowed = (ExactPosition, BeforePosition, AfterPosition, WithinPosition,
               BetweenPosition, OneOfPosition, UncertainPosition)
    if type(position) not in allowed:
        raise ValueError(f"Unsupported feature position: {type(position).__name__}.")
    result = {"type": type(position).__name__, "value": int(position)}
    if type(position) in (WithinPosition, BetweenPosition):
        left, right = _fuzzyPositionBounds(position)
        if native and (
            type(left) is not int or type(right) is not int or left > right
            or int(position) not in (left, right)
        ):
            raise ValueError("Native fuzzy positions require ordered integer bounds and a default.")
        result.update(left=left, right=right)
    elif type(position) is OneOfPosition:
        choices = position.position_choices
        if native:
            if type(choices) not in (list, tuple) or int(position) not in choices:
                raise ValueError("Native fuzzy positions require ordered choices and a default.")
            result["choice_container"] = type(choices).__name__
        result["choices"] = [_canonicalPosition(choice, native=native) for choice in choices]
    return result


def positionBounds(position: Position, *, validateOrder: bool = False) -> tuple[int, ...]:
    """Return concrete zero-based bounds or choices without guessing an unknown coordinate."""
    if isinstance(position, UnknownPosition):
        return ()
    if isinstance(position, OneOfPosition):
        return (
            int(position),
            *(
                bound for choice in position.position_choices
                for bound in positionBounds(choice, validateOrder=validateOrder)
            ),
        )
    if isinstance(position, (BetweenPosition, WithinPosition)):
        left, right = _fuzzyPositionBounds(position)
        if validateOrder and left > right:
            raise ValueError(f"Reversed uncertain location bounds {position}.")
        return (left, right)
    return (int(position),)


def _canonicalPart(
    part: SimpleLocation, sequenceLength: int, *, native: bool, validateFuzzyBounds: bool,
) -> dict[str, object]:
    if type(part) is not SimpleLocation:
        raise ValueError("Only Biopython SimpleLocation parts are supported.")
    if part.ref is not None and not isinstance(part.ref, str):
        raise ValueError("Remote feature references must be strings.")
    if part.ref_db is not None and not isinstance(part.ref_db, str):
        raise ValueError("Remote feature reference databases must be strings.")
    strand = part.strand
    if native:
        if strand is not None and (type(strand) is not int or strand not in (-1, 0, 1)):
            raise ValueError("Native feature strand must be -1, 0, 1 or unspecified.")
        if isinstance(part.start, int) and isinstance(part.end, int) and part.start > part.end:
            raise ValueError("A native feature end cannot precede its start.")
    local = part.ref is None and part.ref_db is None
    exact = type(part.start) is ExactPosition and type(part.end) is ExactPosition
    if local and exact and not 0 <= int(part.start) <= int(part.end) <= sequenceLength:
        raise ValueError("An exact local feature location lies outside the sequence.")
    start = _canonicalPosition(part.start, native=native)
    end = _canonicalPosition(part.end, native=native)
    if local and not exact and validateFuzzyBounds and any(
        not 0 <= bound <= sequenceLength
        for position in (part.start, part.end) for bound in positionBounds(position)
    ):
        raise ValueError("A fuzzy local feature location lies outside the sequence.")
    return {
        "start": start, "end": end,
        "strand": strand, "ref": part.ref, "ref_db": part.ref_db,
    }


def canonicalFeature(
    feature: SeqFeature, sequenceLength: int, *, native: bool = False,
    validateFuzzyBounds: bool = False,
) -> dict[str, object]:
    """Validate and encode a feature's preserved biological content, excluding internal IDs."""
    if type(feature) is not SeqFeature:
        raise ValueError("Only standard Biopython SeqFeature values are supported.")
    if not isinstance(feature.type, str) or not isinstance(feature.id, str):
        raise ValueError("Feature type and imported ID must be strings.")
    if not isinstance(feature.qualifiers, dict):
        raise ValueError("Feature qualifiers must be a dictionary.")
    location = feature.location
    if location is None:
        encodedLocation = None
    elif type(location) in (SimpleLocation, CompoundLocation):
        if type(location) is CompoundLocation and not isinstance(location.operator, str):
            raise ValueError("Compound-location operators must be strings.")
        encodedLocation = {
            "type": type(location).__name__,
            "operator": location.operator if type(location) is CompoundLocation else None,
            "parts": [
                _canonicalPart(
                    part, sequenceLength, native=native, validateFuzzyBounds=validateFuzzyBounds,
                )
                for part in location.parts
            ],
        }
        if native and type(location) is CompoundLocation:
            if type(location.parts) not in (list, tuple) or len(location.parts) < 2:
                raise ValueError("Native compound locations require at least two ordered parts.")
            encodedLocation["part_container"] = type(location.parts).__name__
    else:
        raise ValueError("Unsupported Biopython feature location type.")
    return {
        "type": feature.type, "source_id": feature.id, "location": encodedLocation,
        "qualifiers": canonicalMetadata(feature.qualifiers, native=native),
    }


def _recordedPositionText(position: Position) -> str:
    if type(position) is UnknownPosition:
        return "?"
    if type(position) is UncertainPosition:
        return f"?{int(position)}"
    if type(position) is OneOfPosition:
        return f"one-of({','.join(map(_recordedPositionText, position.position_choices))})"
    return str(position)


def _recordedPartText(part: SimpleLocation) -> str:
    references = ":".join(value for value in (part.ref_db, part.ref) if value)
    if type(part.start) is ExactPosition and type(part.end) is ExactPosition and part.start == part.end:
        interval = f"after base {part.start}" if part.start else "before base 1"
    else:
        start = part.start if type(part.start) is UnknownPosition else part.start + 1
        interval = f"{_recordedPositionText(start)}..{_recordedPositionText(part.end)}"
    if references:
        prefix = references if part.ref else f"database {references} (record unspecified)"
        interval = f"{prefix}:{interval}"
    return f"complement({interval})" if part.strand == -1 else interval


def _projectPart(part: SimpleLocation) -> FeaturePart:
    start = None if type(part.start) is UnknownPosition else int(part.start)
    end = None if type(part.end) is UnknownPosition else int(part.end)
    isSelectable = (
        part.ref is None and part.ref_db is None
        and type(part.start) is ExactPosition and type(part.end) is ExactPosition
        and start < end
    )
    locationText = str(part)
    recordedText = locationText
    if not isSelectable:
        rangePositions = (ExactPosition, BeforePosition, AfterPosition, WithinPosition, OneOfPosition)
        if (part.ref is None and part.ref_db is None
                and type(part.start) in rangePositions and type(part.end) in rangePositions and start < end):
            # Biopython offsets preserve the inequality and the alternatives of a fuzzy position.
            interval = f"{part.start + 1}..{part.end}"
            locationText = f"complement({interval})" if part.strand == -1 else interval
        else:
            locationText += " (0-based, half-open)"
        recordedText = _recordedPartText(part)
    return FeaturePart(
        start, end, part.strand, locationText, isSelectable,
        _recordedLocationText=recordedText if recordedText != locationText else None,
    )


def projectFeature(feature: SeqFeature, featureId: str) -> SequenceFeature:
    """Project an already validated feature without exposing mutable payload values."""
    qualifiers = []
    presenceOnly = set()
    flagPositions = []
    for key, value in sorted(feature.qualifiers.items()):
        values = value if isinstance(value, (list, tuple)) else (value,)
        flags = tuple(index for index, item in enumerate(values) if item is None)
        if flags:
            flagPositions.append((key, flags))
            if len(flags) == len(values):
                presenceOnly.add(key)
        qualifiers.append((key, tuple(str(item) for item in values if item is not None)))
    displayValues = dict(qualifiers)
    label = ""
    labelSource = None
    repeatedLabel = None
    for key in FEATURE_LABEL_QUALIFIERS:
        values = displayValues.get(key, ())
        if values and values[0].strip():
            label = values[0]
            labelSource = key
            break
        # Recorded diagnostics use the first token of each qualifier. A later
        # nonblank token can still supply the displayed name.
        if repeatedLabel is None and len(values) > 1:
            repeatedLabel = next(((key, value) for value in values[1:] if value.strip()), None)
    if not label:
        label = feature.id if feature.id not in ("", "<unknown id>") else feature.type or "Feature"
    location = feature.location
    parts = tuple(_projectPart(part) for part in location.parts) if location is not None else ()
    strand = location.strand if location is not None else None
    color = next(iter(displayValues.get(FEATURE_COLOR_QUALIFIER, ())), None)
    evidence = _projectLabelEvidence(displayValues.get(LABEL_EVIDENCE_QUALIFIER, ()))
    if evidence is not None and (
        strand != evidence.strand or any(not part.isSelectable for part in parts)
        or tuple((part.start, part.end) for part in parts) != evidence.parts
        or any(part.strand != strand for part in parts)
    ):
        evidence = None
    return SequenceFeature(
        featureId=featureId, type=feature.type, label=label,
        parts=parts, strand=strand,
        operator=location.operator if type(location) is CompoundLocation else None,
        qualifiers=tuple(qualifiers), sourceId=feature.id, labelSource=labelSource,
        color=color if isFeatureColor(color) else None, labelEvidence=evidence,
        presenceOnlyQualifiers=frozenset(presenceOnly),
        qualifierFlagPositions=tuple(flagPositions), _repeatedLabel=repeatedLabel,
    )
