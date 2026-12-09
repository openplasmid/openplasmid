"""Inspect junction annotations recorded on an existing Gibson or HiFi construct."""

from itertools import pairwise
import re

from openplasmid.domain.features import SequenceFeature
from openplasmid.domain.sequence import SequenceRevision


_JUNCTION_FEATURE_TYPES = frozenset({"misc_recomb", "misc_feature"})
_NUMBERED_JUNCTION = re.compile(r"J[1-9][0-9]*", re.IGNORECASE)
_SEPARATOR = r"[\s:/–—-]+"
_HIFI = r"hi[ -]?fi"
_METHOD = (
    rf"(?:gibson(?:\s*/\s*{_HIFI})?|(?:(?:neb|nebuilder){_SEPARATOR})?{_HIFI})"
    rf"(?:{_SEPARATOR}(?:dna{_SEPARATOR})?assembly)?"
)
_JUNCTION = r"(?:junctions?|overlaps?|spacers?|j[1-9][0-9]*)\b"
_EXPLICIT_JUNCTION = re.compile(
    rf"^(?:{_METHOD}{_SEPARATOR}{_JUNCTION}|"
    rf"{_JUNCTION}(?:{_SEPARATOR}#?[1-9][0-9]*)?"
    rf"(?:{_SEPARATOR}{_METHOD}\b|\s*\({_METHOD}\)))",
    re.IGNORECASE,
)


def _isRecordedJunction(feature: SequenceFeature) -> bool:
    if feature.type not in _JUNCTION_FEATURE_TYPES:
        return False
    label = feature.displayLabel.strip()
    return (
        (feature.type == "misc_recomb" and _NUMBERED_JUNCTION.fullmatch(label) is not None)
        or any(
            _EXPLICIT_JUNCTION.match(value.replace("_", " ").strip())
            for value in (label, *feature.qualifierValues("note"))
        )
    )


def recordedGibsonJunctions(revision: SequenceRevision) -> tuple[SequenceFeature, ...]:
    """Read existing DNA annotations in stored order.

    A misc_feature or misc_recomb label or note can explicitly name a Gibson
    or HiFi junction, overlap, or spacer. For records whose junctions are
    numbered J1, J2, and so on, a bare name of that form counts on misc_recomb.
    The feature objects belong to the supplied revision.
    """
    if not isinstance(revision, SequenceRevision):
        raise TypeError("Expected a SequenceRevision.")
    if revision.moleculeType != "DNA":
        raise ValueError("Gibson junction annotations require a DNA revision.")
    return tuple(feature for feature in revision.features if _isRecordedJunction(feature))


def _joinsAcrossOrigin(feature: SequenceFeature, revision: SequenceRevision) -> bool:
    if (
        revision.topology != "circular" or feature.operator != "join"
        or revision.hasUnverifiedFeatureTraversal(feature)
    ):
        return False
    length = len(revision)
    return any(
        left.isSelectable and right.isSelectable and left.strand == right.strand
        and (
            (left.strand == 1 and left.end == length and right.start == 0)
            or (left.strand == -1 and left.start == 0 and right.end == length)
        )
        for left, right in pairwise(feature.parts)
    )


def referenceFeatureLocation(feature: SequenceFeature, *, revision: SequenceRevision | None = None) -> str:
    """Display stored parts in order and with their recorded coordinate precision.

    Bases use one-based inclusive coordinates, including remote and fuzzy positions.
    An empty exact interval identifies a boundary before or after a base.
    Passing the owning revision allows exact circular origin joins to be marked.
    """
    if not isinstance(feature, SequenceFeature):
        raise TypeError("Expected a SequenceFeature.")
    if revision is not None:
        if not isinstance(revision, SequenceRevision):
            raise TypeError("Expected a SequenceRevision.")
        if revision.findFeature(feature.featureId) is not feature:
            raise ValueError("The supplied revision does not own this feature.")
    if not feature.parts:
        return "No recorded location"

    intervals = []
    for part in feature.parts:
        if part.isSelectable:
            start, end = part.start + 1, part.end
            text = str(start) if start == end else f"{start}..{end}"
            if part.strand == -1:
                text = f"complement({text})"
        else:
            text = part.recordedLocationText
        if part.strand == 0:
            text += " (unstranded)"
        elif part.strand is None:
            text += " (strand unspecified)"
        intervals.append(text)

    text = ", ".join(intervals)
    if feature.operator:
        text = f"{feature.operator}({text})"
    if revision is not None and _joinsAcrossOrigin(feature, revision):
        text += " (wraps origin)"
    return text
