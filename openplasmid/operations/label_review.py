"""Catalogue exact-match scanning, decision tracking, and label review acceptance."""

from collections import Counter
from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace
from hashlib import sha256
import json
from typing import Literal
from uuid import uuid4

from Bio.SeqFeature import SeqFeature
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.catalogues import FeatureCatalogueReader, FeatureHit, FeatureMatch
from openplasmid.domain.coordinates import SelectionSegment
from openplasmid.domain.features import (
    ANNOTATION_CURATION_QUALIFIER,
    ANNOTATION_DECISIONS_KEY,
    FEATURE_LABEL_QUALIFIERS,
    LABEL_EVIDENCE_QUALIFIER,
    LabelEvidence,
    SequenceFeature,
)
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.operations.annotation_support import (
    ALIAS_QUALIFIER,
    AnnotationEdit,
    isReferenceOnlyStrand,
    FeatureLocus,
    buildFeatureLocation,
    featureLocus,
    finishAnnotationEdit,
    revisionFeatureIds,
    validateFeatureType,
    validateLabel,
)


LabelStatus = Literal["new", "already_annotated", "overlap", "ambiguous", "dismissed", "reference_only"]
_KIND_TO_TYPE = {
    "replication_origin": "rep_origin",
    "selection_marker": "CDS",
    "reporter": "CDS",
}


@dataclass(frozen=True, slots=True)
class LabelSuggestion:
    """An exact catalogue match, its location in the sequence and its review status."""

    suggestionId: str
    label: str
    featureType: str
    aliases: tuple[str, ...]
    evidence: LabelEvidence
    status: LabelStatus = "new"
    matchedFeatureIds: tuple[str, ...] = ()
    overlappingFeatureIds: tuple[str, ...] = ()
    equivalentReferenceIds: tuple[str, ...] = ()
    uniqueNames: frozenset[str] = frozenset()

    @property
    def parts(self) -> tuple[SelectionSegment, ...]:
        return self.evidence.parts

    @property
    def strand(self) -> int | None:
        return self.evidence.strand


@dataclass(frozen=True, slots=True)
class LabelReview:
    """Label suggestions for a specific sequence revision and catalogue release."""

    revisionId: str
    catalogueRelease: str
    suggestions: tuple[LabelSuggestion, ...]
    wholePlasmids: tuple[FeatureMatch, ...] = ()


def normalizeNames(values: Sequence[str]) -> frozenset[str]:
    """Return casefolded, trimmed nonblank names."""
    return frozenset(value.strip().casefold() for value in values if value.strip())


def extractFeatureNames(feature: SequenceFeature) -> frozenset[str]:
    """Collect normalized identifier, label, synonym, and alias names for one feature."""
    names = [feature.sourceId] if feature.sourceId not in ("", "<unknown id>") else []
    for key in (*FEATURE_LABEL_QUALIFIERS, ALIAS_QUALIFIER):
        names.extend(feature.qualifierValues(key))
    for value in feature.qualifierValues("gene_synonym"):
        names.extend(value.split(";"))
    return normalizeNames(names)


def referenceDecision(evidence: LabelEvidence) -> tuple:
    """Build the stored decision key for one catalogue reference match."""
    return ("reference", evidence.referenceId, evidence.referenceSequenceSha256,
            evidence.parts, evidence.strand)


def _equivalentReference(
    suggestion: LabelSuggestion, referenceId: str, referenceHash: str,
) -> bool:
    return referenceHash == suggestion.evidence.referenceSequenceSha256 and (
        referenceId == suggestion.evidence.referenceId
        or referenceId in suggestion.equivalentReferenceIds
    )


def storedDecisions(payload: SeqRecord | SequenceRevision) -> tuple[tuple, ...]:
    """Read normalized five-tuple curation suppression decisions from a record or revision."""
    entries = payload.annotations.get(ANNOTATION_DECISIONS_KEY, ())
    if not isinstance(entries, (tuple, list)):
        return ()
    return tuple(entry for entry in entries if type(entry) is tuple and len(entry) == 5)


def _isSuppressed(
    decision: tuple, suggestion: LabelSuggestion, suggestionNames: frozenset[str],
) -> bool:
    kind, identity, signature, parts, strand = decision
    if (parts, strand) != (suggestion.parts, suggestion.strand):
        return False
    if kind == "reference":
        return _equivalentReference(suggestion, identity, signature)
    return (
        kind == "annotation" and identity == suggestion.featureType.casefold()
        and type(signature) is tuple
        and any(type(name) is str and name in suggestionNames for name in signature)
    )


def storeDecisions(payload: SeqRecord, decisions: Sequence[tuple]) -> None:
    """Persist or clear curation suppression decisions on a SeqRecord."""
    if decisions:
        payload.annotations[ANNOTATION_DECISIONS_KEY] = tuple(decisions)
    else:
        payload.annotations.pop(ANNOTATION_DECISIONS_KEY, None)


def _suggestion(hit: FeatureHit, release: str) -> LabelSuggestion:
    record = hit.record
    parts = hit.segments[::-1] if hit.strand == -1 else hit.segments
    evidence = LabelEvidence(
        release, record.id, record.source.id, record.sourceRecord, record.sequenceSha256,
        parts, hit.strand,
    )
    key = json.dumps(referenceDecision(evidence), separators=(",", ":"))
    return LabelSuggestion(
        sha256(key.encode("utf-8")).hexdigest(), record.label,
        _KIND_TO_TYPE.get(record.kind, record.kind), record.aliases, evidence,
    )


def _groupSuggestions(
    hits: Sequence[FeatureHit], release: str, isCanceled: Callable[[], bool] | None,
) -> dict[tuple[FeatureLocus, str], list[LabelSuggestion]]:
    groups: dict[tuple[FeatureLocus, str], list[LabelSuggestion]] = {}
    for index, hit in enumerate(hits):
        if isCanceled is not None and index % 256 == 0 and isCanceled():
            raise InterruptedError("Label detection was canceled.")
        item = _suggestion(hit, release)
        group = groups.setdefault(((item.parts, item.strand), item.featureType.casefold()), [])
        equivalent = [
            previous for previous in group
            if previous.evidence.referenceSequenceSha256 == item.evidence.referenceSequenceSha256
            and (
                item.label.casefold() in normalizeNames((previous.label, *previous.aliases))
                or previous.label.casefold() in normalizeNames(item.aliases)
            )
        ]
        if not equivalent:
            group.append(item)
            continue
        # A reviewed synonym links a canonical name. Shared family aliases alone
        # cannot distinguish different references matching the same bases.
        primary, *others = [*equivalent, item]
        aliases = list(primary.aliases)
        referenceIds = list(primary.equivalentReferenceIds)
        for synonym in others:
            aliases.extend((synonym.label, *synonym.aliases))
            referenceIds.extend((synonym.evidence.referenceId, *synonym.equivalentReferenceIds))
        primaryIndex = group.index(primary)
        group[:] = [previous for previous in group if previous not in equivalent]
        group.insert(primaryIndex, replace(
            primary, aliases=tuple(dict.fromkeys(aliases)),
            equivalentReferenceIds=tuple(dict.fromkeys(referenceIds)),
        ))
    return groups


def _reviewSuggestion(
    suggestion: LabelSuggestion,
    features: Sequence[tuple[SequenceFeature, FeatureLocus | None, frozenset[str]]],
    decisions: Sequence[tuple], uniqueNames: frozenset[str], hasVariants: bool,
) -> LabelSuggestion:
    matched, overlapping = [], []
    for feature, locus, featureNames in features:
        exact = locus == (suggestion.parts, suggestion.strand)
        evidence = feature.labelEvidence
        if evidence is None:
            matches = (
                feature.type.casefold() == suggestion.featureType.casefold()
                and bool(uniqueNames & featureNames)
            )
        else:
            matches = _equivalentReference(
                suggestion, evidence.referenceId, evidence.referenceSequenceSha256,
            )
        if exact and matches:
            matched.append(feature.featureId)
        elif feature.type.casefold() != "source" and any(
            part.isSelectable and start < part.end and part.start < end
            for part in feature.parts for start, end in suggestion.parts
        ):
            overlapping.append(feature.featureId)

    status: LabelStatus = "new"
    if matched:
        status = "already_annotated"
    elif any(_isSuppressed(decision, suggestion, uniqueNames) for decision in decisions):
        status = "dismissed"
    elif hasVariants:
        status = "ambiguous"
    elif overlapping:
        status = "overlap"
    return replace(
        suggestion, status=status, matchedFeatureIds=tuple(matched),
        overlappingFeatureIds=tuple(overlapping), uniqueNames=uniqueNames,
    )


def scanLabels(
    revision: SequenceRevision, catalogue: FeatureCatalogueReader, *,
    isCanceled: Callable[[], bool] | None = None,
) -> LabelReview:
    """Read the catalogue for exact matches, leaving sequence and curation unchanged."""
    if revision.moleculeType != "DNA":
        raise ValueError("Catalogue label detection requires a DNA record.")
    circular = revision.topology == "circular"
    release = catalogue.release
    hits = catalogue.scan(revision.sequence, circular=circular, isCanceled=isCanceled)
    if revision.duplexGeometry is not None:
        hits = tuple(
            hit for hit in hits
            if (
                revision.containsStrandParts(hit.segments, 1)
                and revision.containsStrandParts(hit.segments, -1)
                if hit.strand is None
                else revision.containsStrandParts(
                    hit.segments[::-1] if hit.strand == -1 else hit.segments, hit.strand,
                )
            )
        )
    suggestions = _groupSuggestions(hits, release, isCanceled)
    features = [
        (
            feature,
            None if revision.hasUnverifiedFeatureTraversal(feature) else featureLocus(feature),
            extractFeatureNames(feature),
        )
        for feature in revision.features
    ]
    decisions = storedDecisions(revision)
    reviewed = []
    for group in suggestions.values():
        namesBySuggestion = [normalizeNames((item.label, *item.aliases)) for item in group]
        nameCounts = Counter(name for names in namesBySuggestion for name in names)
        for item, names in zip(group, namesBySuggestion, strict=True):
            if isCanceled is not None and isCanceled():
                raise InterruptedError("Label detection was canceled.")
            uniqueNames = frozenset(name for name in names if nameCounts[name] == 1)
            if isReferenceOnlyStrand(revision, item.strand):
                reviewed.append(replace(item, status="reference_only"))
            else:
                reviewed.append(_reviewSuggestion(item, features, decisions, uniqueNames, len(group) > 1))
    wholePlasmids = catalogue.identify(revision.sequence, circular=True) if circular else ()
    if isCanceled is not None and isCanceled():
        raise InterruptedError("Label detection was canceled.")
    return LabelReview(revision.revisionId, release, tuple(reviewed), wholePlasmids)


def _reviewSelection(
    revision: SequenceRevision, review: LabelReview, suggestionIds: tuple[str, ...] | None,
) -> tuple[LabelSuggestion, ...]:
    if review.revisionId != revision.revisionId:
        raise ValueError("Run label detection again for the current revision.")
    if suggestionIds is None:
        return tuple(item for item in review.suggestions if item.status == "new")
    available = {item.suggestionId: item for item in review.suggestions}
    if any(suggestionId not in available for suggestionId in suggestionIds):
        raise ValueError("Choose suggestions from this label review.")
    return tuple(available[suggestionId] for suggestionId in dict.fromkeys(suggestionIds))


def acceptLabels(
    revision: SequenceRevision, review: LabelReview, *,
    suggestionIds: tuple[str, ...] | None = None, recordId: str | None = None,
) -> AnnotationEdit:
    """Adopt explicit suggestions, or all new unambiguous matches when IDs are omitted."""
    selected = tuple(
        item for item in _reviewSelection(revision, review, suggestionIds)
        if item.status != "already_annotated"
    )
    if not selected:
        return AnnotationEdit(revision)
    for item in selected:
        if isReferenceOnlyStrand(revision, item.strand):
            raise ValueError("A reverse reference-only match on single-stranded DNA cannot be adopted.")
        if item.strand is None:
            if not (revision.containsStrandParts(item.parts, 1)
                    and revision.containsStrandParts(item.parts, -1)):
                raise ValueError("A label includes positions without bases on its duplex strands.")
        elif not revision.containsStrandParts(item.parts, item.strand):
            raise ValueError("A label includes positions without bases on its coding strand.")
    payload = revision.toSeqRecord(resolveSnapgeneDirection=True)
    featureIds = revisionFeatureIds(revision)
    decisions = storedDecisions(payload)
    for item in selected:
        featureType = validateFeatureType(item.featureType)
        qualifiers = {
            "label": [validateLabel(item.label)],
            ANNOTATION_CURATION_QUALIFIER: ["catalogue"],
            LABEL_EVIDENCE_QUALIFIER: item.evidence.qualifierValues(),
        }
        if featureType == "CDS":
            qualifiers["codon_start"] = ["1"]
        feature = SeqFeature(
            buildFeatureLocation(revision, item.parts, item.strand),
            type=featureType,
            qualifiers=qualifiers,
        )
        if item.aliases:
            feature.qualifiers[ALIAS_QUALIFIER] = list(item.aliases)
        payload.features.append(feature)
        featureIds.append(str(uuid4()))
        decisions = tuple(
            decision for decision in decisions
            if not _isSuppressed(decision, item, item.uniqueNames)
        )
    storeDecisions(payload, decisions)
    return finishAnnotationEdit(
        revision, payload, featureIds, recordId=recordId, featureId=featureIds[-1],
    )


def dismissLabels(
    revision: SequenceRevision, review: LabelReview, *,
    suggestionIds: tuple[str, ...], recordId: str | None = None,
) -> AnnotationEdit:
    """Record dismissed suggestions in the sequence revision history alongside feature edits."""
    selected = _reviewSelection(revision, review, suggestionIds)
    added = tuple(
        referenceDecision(item.evidence) for item in selected
        if item.status not in ("already_annotated", "dismissed")
    )
    if not added:
        return AnnotationEdit(revision)
    payload = revision.toSeqRecord(resolveSnapgeneDirection=True)
    storeDecisions(payload, (*storedDecisions(payload), *added))
    return finishAnnotationEdit(revision, payload, revisionFeatureIds(revision), recordId=recordId)
