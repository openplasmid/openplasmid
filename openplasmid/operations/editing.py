"""Edit annotations, adopt ORF candidates and review exact catalogue matches."""

from copy import deepcopy
from uuid import uuid4

from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature

from openplasmid.domain.cds_annotations import (
    CDS_ENDS,
    CDS_EXCEPTION_MAP,
    CDS_INTERPRETATION_FLAGS,
    CDS_REVIEW,
    appendQualifierValues,
    retireProteinIdentity,
    supportedPeptide,
)
from openplasmid.domain.coordinates import SelectionSegment
from openplasmid.domain.features import (
    ANNOTATION_CURATION_QUALIFIER,
    FEATURE_COLOR_QUALIFIER,
    FEATURE_LABEL_QUALIFIERS,
    LABEL_EVIDENCE_QUALIFIER,
    ORF_PREDICTION_CURATION,
    SNAPGENE_STRAND_EDIT,
    SequenceFeature,
    canonicalFeature,
    canonicalMetadata,
    isFeatureColor,
    projectFeature,
)
from openplasmid.domain.sequence import (
    ANNOTATION_TRAVERSAL_QUALIFIER,
    VALIDATED_ANNOTATION_TRAVERSAL,
    SequenceRevision,
)
from openplasmid.operations.annotation_support import (
    ALIAS_QUALIFIER,
    ANNOTATION_NAME_PATTERN,
    AnnotationEdit,
    buildFeatureLocation,
    featureLocus,
    finishAnnotationEdit,
    qualifierStrings,
    revisionFeatureIds,
    validateFeatureType,
    validateLabel,
)
from openplasmid.operations.label_review import (
    LabelReview,
    LabelStatus,
    LabelSuggestion,
    acceptLabels,
    dismissLabels,
    extractFeatureNames,
    referenceDecision,
    scanLabels,
    storeDecisions,
    storedDecisions,
)
from openplasmid.operations.orfs import OrfCandidate, OrfReview


__all__ = [
    "LabelReview",
    "LabelStatus",
    "LabelSuggestion",
    "acceptLabels",
    "acceptOrfs",
    "addAnnotation",
    "canEditAnnotationLocation",
    "dismissLabels",
    "editAnnotation",
    "extractFeatureNames",
    "referenceDecision",
    "removeAnnotation",
    "scanLabels",
    "storeDecisions",
    "storedDecisions",
]


_TRANSLATION_SETTINGS = ("codon_start", "transl_table", "transl_except")


def canEditAnnotationLocation(revision: SequenceRevision, featureId: str) -> bool:
    """Allow coordinate edits for validated exact local locations with verified traversal."""
    feature = revision.getFeature(featureId)
    locus = featureLocus(feature)
    if locus is None or revision.hasUnverifiedFeatureTraversal(feature):
        return False
    try:
        buildFeatureLocation(revision, *locus)
    except ValueError:
        return False
    return True


def _containsNullChar(value: object) -> bool:
    stack = [value]
    while stack:
        current = stack.pop()
        if type(current) is str:
            if "\x00" in current:
                return True
        elif type(current) in (list, tuple):
            stack.extend(current)
    return False


def _changeQualifiers(feature: SeqFeature, qualifiers: dict[str, object] | None) -> None:
    if qualifiers is None:
        return
    if type(qualifiers) is not dict:
        raise ValueError("Annotation qualifiers must be a dictionary.")
    for key, value in qualifiers.items():
        if (
            type(key) is not str or not ANNOTATION_NAME_PATTERN.fullmatch(key)
            or key in FEATURE_LABEL_QUALIFIERS or key.startswith("vibegene_")
        ):
            raise ValueError(f"Qualifier {key!r} is reserved or invalid for annotation editing.")
        canonical = canonicalMetadata(value, native=True)
        if _containsNullChar(canonical):
            raise ValueError("Qualifier values cannot contain null characters.")
        feature.qualifiers[key] = deepcopy(value)


def _changeColor(feature: SeqFeature, color: str | None) -> None:
    if color is None:
        return
    if color == "":
        feature.qualifiers.pop(FEATURE_COLOR_QUALIFIER, None)
    elif isFeatureColor(color):
        current = qualifierStrings(feature.qualifiers.get(FEATURE_COLOR_QUALIFIER))
        if not current or current[0].casefold() != color.casefold():
            feature.qualifiers[FEATURE_COLOR_QUALIFIER] = [color.upper()]
    else:
        raise ValueError("Enter a six-digit color such as #2266AA.")


def _recordValidatedTraversal(
    revision: SequenceRevision, feature: SeqFeature, featureId: str,
) -> None:
    # Record the result of location validation only for features the SnapGene check would block.
    if (
        revision.sourceFormat == "snapgene"
        and revision.hasUnverifiedFeatureTraversal(projectFeature(feature, featureId))
    ):
        prior = qualifierStrings(feature.qualifiers.get(ANNOTATION_TRAVERSAL_QUALIFIER))
        feature.qualifiers[ANNOTATION_TRAVERSAL_QUALIFIER] = [*prior, VALIDATED_ANNOTATION_TRAVERSAL]


def addAnnotation(
    revision: SequenceRevision, *, label: str, featureType: str,
    parts: tuple[SelectionSegment, ...], strand: int | None = None, color: str | None = None,
    qualifiers: dict[str, object] | None = None, recordId: str | None = None,
) -> AnnotationEdit:
    """Add a manual annotation on exact zero-based, half-open parts in strand order."""
    feature = SeqFeature(
        buildFeatureLocation(revision, parts, strand), type=validateFeatureType(featureType),
        qualifiers={"label": [validateLabel(label)], ANNOTATION_CURATION_QUALIFIER: ["manual"]},
    )
    _changeQualifiers(feature, qualifiers)
    _changeColor(feature, color)
    payload = revision.toSeqRecord(resolveSnapgeneDirection=True)
    payload.features.append(feature)
    featureId = str(uuid4())
    return finishAnnotationEdit(
        revision, payload, (*revisionFeatureIds(revision), featureId), recordId=recordId,
        featureId=featureId,
    )


def acceptOrfs(
    revision: SequenceRevision, review: OrfReview, selected: frozenset[OrfCandidate], *,
    recordId: str | None = None,
) -> AnnotationEdit:
    """Apply the selected candidates as a single annotation edit on the reviewed revision."""
    if revision.revisionId != review.revisionId:
        raise ValueError("The sequence changed. Scan for ORFs again.")
    if not selected:
        return AnnotationEdit(revision)
    if not selected.issubset(review.candidates):
        raise ValueError("Choose ORFs from the current review.")
    if any(not revision.containsStrandParts(item.parts, item.strand) for item in selected):
        raise ValueError("An ORF includes positions without bases on its coding strand.")
    payload = revision.toSeqRecord(resolveSnapgeneDirection=True)
    featureIds = revisionFeatureIds(revision)
    firstId = None
    for candidate in review.candidates:
        if candidate not in selected:
            continue
        start, end = candidate.parts[0]
        fivePrime = start + 1 if candidate.strand == 1 else end
        direction = "+" if candidate.strand == 1 else "-"
        qualifiers = {
            "label": [f"ORF {direction}{fivePrime}"],
            ANNOTATION_CURATION_QUALIFIER: [ORF_PREDICTION_CURATION],
        }
        if candidate.hasStop:
            qualifiers["codon_start"] = ["1"]
            qualifiers["transl_table"] = [str(review.tableId)]
            note = f"Originally selected from OpenPlasmid's {candidate.startCodon}-to-stop ORF scan."
        else:
            note = (
                f"Originally selected as a predicted {candidate.startCodon} ORF "
                "without a stop at the sequence end."
            )
        qualifiers["note"] = [f"{note} NCBI genetic code {review.tableId}."]
        feature = SeqFeature(
            buildFeatureLocation(revision, candidate.parts, candidate.strand),
            type="CDS" if candidate.hasStop else "misc_feature", qualifiers=qualifiers,
        )
        featureId = str(uuid4())
        _recordValidatedTraversal(revision, feature, featureId)
        payload.features.append(feature)
        featureIds.append(featureId)
        if firstId is None:
            firstId = featureId
    return finishAnnotationEdit(
        revision, payload, featureIds, recordId=recordId, featureId=firstId,
    )


def _renameFeature(feature: SeqFeature, projection: SequenceFeature, label: str) -> None:
    name = validateLabel(label)
    if name == projection.label:
        return
    priorLabels = feature.qualifiers.get("label")
    aliases = qualifierStrings(feature.qualifiers.get(ALIAS_QUALIFIER))
    if projection.labelSource == "label" and projection.label not in aliases:
        feature.qualifiers[ALIAS_QUALIFIER] = [*aliases, projection.label]
    if type(priorLabels) in (tuple, list):
        feature.qualifiers["label"] = type(priorLabels)((name, *priorLabels[1:]))
    else:
        feature.qualifiers["label"] = [name]


def _removeStaleTranslation(
    previous: SeqFeature, current: SeqFeature, sequence: Seq, label: str, *, isRna: bool,
) -> tuple[str, ...]:
    if previous.type != "CDS" or "translation" not in previous.qualifiers:
        return ()

    def codingBases(feature: SeqFeature) -> Seq:
        bases = feature.extract(sequence).upper()
        # SeqFeature.extract uses a DNA complement on negative-strand RNA parts.
        return bases.transcribe() if isRna else bases

    if (
        current.type == "CDS"
        and all(
            canonicalMetadata(previous.qualifiers.get(key))
            == canonicalMetadata(current.qualifiers.get(key))
            for key in _TRANSLATION_SETTINGS
        )
        and (previous.location == current.location
             or codingBases(previous) == codingBases(current))
    ):
        return ()
    current.qualifiers.pop("translation", None)
    return (f"Removed the stale translation of CDS {label!r}.",)


def _reconcileCdsIdentity(
    revision: SequenceRevision,
    projection: SequenceFeature,
    original: SeqFeature,
    feature: SeqFeature,
    sequence: Seq,
    qualifiers: dict[str, object] | None,
) -> tuple[str, ...]:
    locusChanged = original.location != feature.location
    changedSettings = any(
        original.qualifiers.get(key) != feature.qualifiers.get(key)
        for key in (*_TRANSLATION_SETTINGS, *CDS_INTERPRETATION_FLAGS)
    )
    reason = None
    if feature.type != "CDS" or locusChanged:
        reason = "the coding locus or feature type changed"
    elif changedSettings:
        before = supportedPeptide(original, sequence)
        if (revision.hasUnverifiedFeatureTraversal(projection) or before is None
                or before != supportedPeptide(feature, sequence)):
            reason = "edited coding settings changed or obscured the peptide"
    if (reason is None and "translation" in (qualifiers or {})
            and feature.qualifiers["translation"] != original.qualifiers.get("translation")):
        peptide = supportedPeptide(feature, sequence)
        supplied = qualifierStrings(feature.qualifiers["translation"])
        if (revision.hasUnverifiedFeatureTraversal(projection) or peptide is None or len(supplied) != 1
                or "".join(supplied[0].split()).upper() not in (peptide, peptide.removesuffix("*"))):
            reason = "the replacement translation cannot support the inherited protein identity"
    warnings: tuple[str, ...] = ()
    if reason:
        warnings = retireProteinIdentity(feature, reason, sameLocus=not locusChanged, previous=original)
    if locusChanged and "transl_except" in original.qualifiers and "transl_except" not in (qualifiers or {}):
        lost = feature.qualifiers.pop("transl_except")
        lostValues = [str(item) for item in (lost if isinstance(lost, (list, tuple)) else [lost])]
        appendQualifierValues(feature, "vibegene_lost_except", lostValues)
        feature.qualifiers.pop(CDS_EXCEPTION_MAP, None)
        appendQualifierValues(
            feature, CDS_REVIEW, ["translation exception positions need review after the locus edit"],
        )
    if locusChanged and CDS_ENDS in original.qualifiers:
        feature.qualifiers.pop(CDS_ENDS)
        appendQualifierValues(
            feature, CDS_REVIEW, ["clipping evidence refers to the previous coding locus"],
        )
    return warnings


def editAnnotation(
    revision: SequenceRevision, featureId: str, *, label: str | None = None,
    featureType: str | None = None, parts: tuple[SelectionSegment, ...] | None = None,
    strand: int | None = None, color: str | None = None,
    qualifiers: dict[str, object] | None = None, recordId: str | None = None,
) -> AnnotationEdit:
    """Edit one annotation by ID, preserving untouched location and qualifier values.

    Supply explicit parts to change the location or strand. Omitted color preserves
    it and empty color clears it. Unsupported imported locations allow metadata edits.
    An explicitly supplied CDS translation replaces the previous qualifier.
    """
    projection = revision.getFeature(featureId)
    featureIds = revisionFeatureIds(revision)
    payload = revision.toSeqRecord(resolveSnapgeneDirection=True)
    index = featureIds.index(featureId)
    original = payload.features[index]
    feature = deepcopy(original)
    if label is not None:
        _renameFeature(feature, projection, label)
    if featureType is not None:
        feature.type = validateFeatureType(featureType)
    if parts is not None:
        if not canEditAnnotationLocation(revision, featureId):
            raise ValueError("This imported annotation supports metadata editing only.")
        feature.location = buildFeatureLocation(revision, parts, strand)
        if projection.snapgeneDirection is not None and strand != projection.strand:
            feature.qualifiers[SNAPGENE_STRAND_EDIT] = ["user assigned"]
    elif strand is not None:
        raise ValueError("Supply ordered parts to change an annotation strand.")
    _changeColor(feature, color)
    _changeQualifiers(feature, qualifiers)
    warnings = ()
    if feature.type != "CDS" or "translation" not in (qualifiers or {}):
        warnings = _removeStaleTranslation(
            original, feature, payload.seq, projection.label, isRna=revision.moleculeType == "RNA",
        )
    if original.type == "CDS":
        warnings += _reconcileCdsIdentity(
            revision, projection, original, feature, payload.seq, qualifiers,
        )
    if canonicalFeature(original, len(revision)) == canonicalFeature(feature, len(revision)):
        return AnnotationEdit(revision, featureId)
    if original.location != feature.location or original.type != feature.type:
        feature.qualifiers.pop(LABEL_EVIDENCE_QUALIFIER, None)
    if original.location != feature.location:
        _recordValidatedTraversal(revision, feature, featureId)
    feature.qualifiers.setdefault(ANNOTATION_CURATION_QUALIFIER, ["edited"])
    payload.features[index] = feature
    return finishAnnotationEdit(
        revision, payload, featureIds, recordId=recordId, featureId=featureId, warnings=warnings,
    )


def removeAnnotation(
    revision: SequenceRevision, featureId: str, *, recordId: str | None = None,
) -> AnnotationEdit:
    """Remove one annotation and retain its catalogue/removal decision at that locus."""
    feature = revision.getFeature(featureId)
    featureIds = revisionFeatureIds(revision)
    index = featureIds.index(featureId)
    payload = revision.toSeqRecord(resolveSnapgeneDirection=True)
    del payload.features[index]
    del featureIds[index]
    locus = featureLocus(feature)
    decisions = list(storedDecisions(payload))
    if feature.labelEvidence is not None:
        decisions.append(referenceDecision(feature.labelEvidence))
    elif locus is not None:
        decisions.append(("annotation", feature.type.casefold(),
                          tuple(sorted(extractFeatureNames(feature))), *locus))
    if decisions:
        storeDecisions(payload, decisions)
    return finishAnnotationEdit(revision, payload, featureIds, recordId=recordId)
