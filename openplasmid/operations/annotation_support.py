"""Shared annotation edit result, location validation, and revision-finalization helpers."""

from collections.abc import Sequence
from dataclasses import dataclass
from itertools import pairwise
import re
from uuid import uuid4

from Bio.SeqFeature import CompoundLocation, SimpleLocation
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.cds_annotations import protectInheritedProductExceptions
from openplasmid.domain.coordinates import SelectionSegment
from openplasmid.domain.features import SequenceFeature
from openplasmid.domain.sequence import SequenceRevision


FeatureLocus = tuple[tuple[SelectionSegment, ...], int | None]
ALIAS_QUALIFIER = "vibegene_alias"
ANNOTATION_NAME_PATTERN = re.compile(r"(?=[^A-Za-z]*[A-Za-z])[A-Za-z0-9_'*-]+")


@dataclass(frozen=True, slots=True)
class AnnotationEdit:
    """A changed immutable draft or the original revision for a no-op."""

    revision: SequenceRevision
    featureId: str | None = None
    warnings: tuple[str, ...] = ()


def isReferenceOnlyStrand(revision: SequenceRevision, strand: int | None) -> bool:
    """A reverse reference match on declared ssDNA has no corresponding physical strand."""
    return revision.strandState == "single" and strand == -1


def validateLabel(value: str) -> str:
    """Validate and strip a single-line nonblank annotation label."""
    if type(value) is not str or not value.strip() or any(char in value for char in "\r\n\0"):
        raise ValueError("Enter a nonblank label on one line.")
    return value.strip()


def validateFeatureType(value: str) -> str:
    """Validate and strip an INSDC-compatible annotation feature type."""
    if type(value) is not str or not ANNOTATION_NAME_PATTERN.fullmatch(value.strip()):
        raise ValueError("Enter a feature type such as misc_feature, CDS or promoter.")
    return value.strip()


def buildFeatureLocation(
    revision: SequenceRevision, parts: tuple[SelectionSegment, ...], strand: int | None,
) -> SimpleLocation | CompoundLocation:
    """Construct a validated SimpleLocation or CompoundLocation from strand-ordered parts."""
    if strand is not None and (type(strand) is not int or strand not in (1, -1, 0)):
        raise ValueError("Choose forward, reverse, unstranded or unspecified strand.")
    if revision.moleculeType == "protein" and strand in (1, -1):
        raise ValueError("Protein annotations have no forward or reverse strand.")
    if type(parts) is not tuple or not parts:
        raise ValueError("Enter one or more ordered annotation parts.")
    for part in parts:
        if (
            type(part) is not tuple or len(part) != 2
            or any(type(boundary) is not int for boundary in part)
            or not 0 <= part[0] < part[1] <= len(revision)
        ):
            raise ValueError("Each annotation part needs a nonempty range within the sequence.")
    ascending = tuple(sorted(parts))
    if any(previous[1] > current[0] for previous, current in pairwise(ascending)):
        raise ValueError("Parts of one annotation cannot overlap.")
    ordered = ascending[::-1] if strand == -1 else ascending
    firstIndex = ordered.index(parts[0])
    if parts != ordered and (
        revision.topology != "circular"
        or parts != ordered[firstIndex:] + ordered[:firstIndex]
    ):
        raise ValueError("Enter annotation parts in strand order with at most one circular wrap.")
    locations = [SimpleLocation(start, end, strand=strand) for start, end in parts]
    return locations[0] if len(locations) == 1 else CompoundLocation(locations, operator="join")


def featureLocus(feature: SequenceFeature) -> FeatureLocus | None:
    """Project an annotation with exact selectable parts onto a (parts, strand) locus."""
    if feature.operator not in (None, "join") or not feature.parts:
        return None
    parts = []
    for part in feature.parts:
        if not part.isSelectable or part.strand != feature.strand:
            return None
        parts.append((part.start, part.end))
    return tuple(parts), feature.strand


def qualifierStrings(value: object) -> tuple[str, ...]:
    """Return nonblank string entries from a scalar or sequence qualifier value."""
    values = value if isinstance(value, (tuple, list)) else (value,)
    return tuple(item for item in values if isinstance(item, str) and item.strip())


def revisionFeatureIds(revision: SequenceRevision) -> list[str]:
    """Return ordered feature IDs for all annotations on a revision."""
    return [feature.featureId for feature in revision.features]


def finishAnnotationEdit(
    revision: SequenceRevision, payload: SeqRecord, featureIds: Sequence[str], *,
    recordId: str | None, featureId: str | None = None, warnings: tuple[str, ...] = (),
) -> AnnotationEdit:
    """Materialize a new immutable SequenceRevision after editing a mutable SeqRecord payload."""
    if revision.outputReference is not None:
        protectInheritedProductExceptions(revision, featureIds, payload.features)
    if revision.moleculeDeclaration is None:
        payload.annotations.pop("molecule_type", None)
    edited = SequenceRevision.fromStoredRecord(
        payload, moleculeType=revision.moleculeType,
        recordId=revision.recordId if recordId is None else recordId,
        revisionId=str(uuid4()), featureIds=tuple(featureIds),
        sourceArtifactId=revision.sourceArtifactId, sourceOrdinal=revision.sourceOrdinal,
        sourcePath=revision.sourcePath, sourceFormat=revision.sourceFormat,
        duplexGeometry=revision.duplexGeometry,
        methylation=revision.methylation,
    )
    return AnnotationEdit(edited, featureId, warnings)
