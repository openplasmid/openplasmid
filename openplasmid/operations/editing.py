"""Edit annotations, adopt ORF candidates and review exact catalogue matches."""

from copy import deepcopy
from itertools import pairwise
from typing import Literal
from uuid import uuid4

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.cds_annotations import (
    CDS_ENDS,
    CDS_EXCEPTION_MAP,
    CDS_INTERPRETATION_FLAGS,
    CDS_REVIEW,
    PARTIAL_QUALIFIER,
    appendQualifierValues,
    exactLocalParts,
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
from openplasmid.domain.fragment_annotations import mapDigestAnnotations
from openplasmid.domain.geometry import DuplexGeometry, FragmentEnd, FragmentSpan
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
from openplasmid.operations.conversion import cdsOccupancyProblem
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
    "changeSequenceTopology",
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


def _validateEditableQualifier(key: str) -> None:
    if (
        type(key) is not str or not ANNOTATION_NAME_PATTERN.fullmatch(key)
        or key in FEATURE_LABEL_QUALIFIERS or key.startswith("vibegene_")
    ):
        raise ValueError(f"Qualifier {key!r} is reserved or invalid for annotation editing.")


def _changeQualifiers(feature: SeqFeature, qualifiers: dict[str, object] | None) -> None:
    if qualifiers is None:
        return
    if type(qualifiers) is not dict:
        raise ValueError("Annotation qualifiers must be a dictionary.")
    for key, value in qualifiers.items():
        _validateEditableQualifier(key)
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
    revLen = len(revision)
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
        totalCandidateSpan = sum(pe - ps for ps, pe in candidate.parts)
        isMultiLap = totalCandidateSpan > revLen
        if isMultiLap:
            # Collapse >1 circular lap to a single non-overlapping plasmid turn so buildFeatureLocation stays valid.
            if candidate.strand == 1:
                partsToUse: tuple[SelectionSegment, ...] = (
                    ((start, revLen), (0, start)) if start > 0 else ((0, revLen),)
                )
            else:
                partsToUse = (
                    ((0, end), (end, revLen)) if 0 < end < revLen else ((0, revLen),)
                )
            qualifiers["note"] = [
                f"Multi-lap circular {candidate.startCodon} ORF ({candidate.lengthAa:,} aa, "
                f"frame {candidate.frame:+d}, code {review.tableId}); wraps plasmid {len(candidate.parts)}x "
                f"because circle length ({revLen:,} bp) is not divisible by 3."
            ]
            featureType = "misc_feature"
        else:
            partsToUse = candidate.parts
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
            featureType = "CDS" if candidate.hasStop else "misc_feature"
        feature = SeqFeature(
            buildFeatureLocation(revision, partsToUse, candidate.strand),
            type=featureType, qualifiers=qualifiers,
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
    if name == projection.displayLabel:
        return
    priorLabels = feature.qualifiers.get("label")
    aliases = qualifierStrings(feature.qualifiers.get(ALIAS_QUALIFIER))
    if projection.displayLabelSource == "label" and projection.displayLabel not in aliases:
        feature.qualifiers[ALIAS_QUALIFIER] = [*aliases, projection.displayLabel]
    if isinstance(priorLabels, (tuple, list)):
        labels = list(priorLabels)
        index = next(
            (i for i, value in enumerate(labels) if value is not None and str(value).strip()),
            len(labels),
        )
        labels[index:index + 1] = [name]
        feature.qualifiers["label"] = type(priorLabels)(labels)
    elif "label" in feature.qualifiers and priorLabels is None:
        feature.qualifiers["label"] = [None, name]
    else:
        feature.qualifiers["label"] = [name]


def _qualifierChanged(previous: SeqFeature, current: SeqFeature, key: str) -> bool:
    if (key in previous.qualifiers) != (key in current.qualifiers):
        return True
    if key not in previous.qualifiers:
        return False

    def values(feature: SeqFeature) -> tuple[object, ...]:
        value = feature.qualifiers[key]
        entries = value if isinstance(value, (list, tuple)) else (value,)
        return tuple(canonicalMetadata(entry) for entry in entries)

    return values(previous) != values(current)


def _codingLocusIsOccupied(revision: SequenceRevision, feature: SequenceFeature) -> bool:
    return (
        feature.strand in (1, -1) and featureLocus(feature) is not None
        and not revision.hasUnverifiedFeatureTraversal(feature)
        and cdsOccupancyProblem(revision, feature, feature.strand) is None
    )


def _removeStaleTranslation(
    previous: SeqFeature, current: SeqFeature, sequence: Seq, label: str, *,
    isRna: bool, locusIsOccupied: bool, changedSettings: bool,
) -> tuple[str, ...]:
    if "translation" not in previous.qualifiers or "translation" not in current.qualifiers:
        return ()

    def codingBases(feature: SeqFeature) -> Seq:
        bases = feature.extract(sequence).upper()
        # SeqFeature.extract uses a DNA complement on negative-strand RNA parts.
        return bases.transcribe() if isRna else bases

    isPseudo = "pseudo" in current.qualifiers or "pseudogene" in current.qualifiers
    if (
        current.type == "CDS"
        and not isPseudo and not changedSettings
        and (previous.location == current.location
             or (locusIsOccupied and codingBases(previous) == codingBases(current)))
    ):
        return ()
    retired = current.qualifiers.pop("translation")
    appendQualifierValues(current, "vibegene_source_translation", qualifierStrings(retired))
    return (f"Removed the stale translation of CDS {label!r}.",)


def _reconcileCdsIdentity(
    original: SeqFeature,
    feature: SeqFeature,
    sequence: Seq,
    qualifiers: dict[str, object] | None,
    *, changedSettings: bool, locusIsOccupied: bool,
) -> tuple[str, ...]:
    locusChanged = original.location != feature.location
    reason = None
    if feature.type != "CDS" or locusChanged:
        reason = "the coding locus or feature type changed"
    elif changedSettings:
        before = supportedPeptide(original, sequence)
        if (not locusIsOccupied or before is None or before != supportedPeptide(feature, sequence)):
            reason = "edited coding settings changed or obscured the peptide"
    if (reason is None and "translation" in (qualifiers or {})
            and _qualifierChanged(original, feature, "translation")):
        peptide = supportedPeptide(feature, sequence)
        supplied = qualifierStrings(feature.qualifiers["translation"])
        if (not locusIsOccupied or peptide is None or len(supplied) != 1
                or "".join(supplied[0].split()).upper() not in (peptide, peptide.removesuffix("*"))):
            reason = "the replacement translation cannot support the inherited protein identity"
    warnings: tuple[str, ...] = ()
    if reason:
        warnings = retireProteinIdentity(feature, reason, sameLocus=not locusChanged, previous=original)
    if locusChanged and "transl_except" in original.qualifiers and "transl_except" not in (qualifiers or {}):
        lost = feature.qualifiers.pop("transl_except", original.qualifiers["transl_except"])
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
    qualifiers: dict[str, object] | None = None, removeQualifiers: tuple[str, ...] = (),
    clearCdsReview: bool = False, codonStart: int | None = None,
    recordId: str | None = None,
) -> AnnotationEdit:
    """Edit one annotation by ID, preserving untouched location and qualifier values.

    Supply explicit parts to change the location or strand. Omitted color preserves
    it and empty color clears it. Unsupported imported locations allow metadata edits.
    An explicitly supplied CDS translation replaces the previous qualifier.
    Use removeQualifiers to delete keys, including native presence-only flags.
    """
    if codonStart is not None and (type(codonStart) is not int or codonStart not in (1, 2, 3)):
        raise ValueError("Choose a codon_start phase of 1, 2, or 3.")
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
    for key in removeQualifiers:
        _validateEditableQualifier(key)
        feature.qualifiers.pop(key, None)
    _changeQualifiers(feature, qualifiers)
    if codonStart is not None and feature.type == "CDS":
        feature.qualifiers["codon_start"] = [str(codonStart)]
    warnings: tuple[str, ...] = ()
    if original.type == "CDS":
        occupied = _codingLocusIsOccupied(revision, projectFeature(feature, featureId))
        changedSettings = any(
            _qualifierChanged(original, feature, key)
            for key in (*_TRANSLATION_SETTINGS, *CDS_INTERPRETATION_FLAGS)
        )
        warnings = _reconcileCdsIdentity(
            original, feature, payload.seq, qualifiers,
            changedSettings=changedSettings, locusIsOccupied=occupied,
        )
        replacementTranslation = "translation" in (qualifiers or {}) and _qualifierChanged(
            original, feature, "translation",
        )
        if feature.type != "CDS" or not replacementTranslation:
            warnings += _removeStaleTranslation(
                original, feature, payload.seq, projection.label, isRna=revision.moleculeType == "RNA",
                locusIsOccupied=occupied, changedSettings=changedSettings,
            )
    if clearCdsReview and feature.type == "CDS":
        feature.qualifiers.pop(CDS_REVIEW, None)
        feature.qualifiers.pop("vibegene_lost_except", None)
        feature.qualifiers.pop(CDS_EXCEPTION_MAP, None)
        phaseVals = qualifierStrings(feature.qualifiers.get("codon_start"))
        if not phaseVals or phaseVals[0] not in ("1", "2", "3"):
            feature.qualifiers["codon_start"] = ["1"]
        occupied = _codingLocusIsOccupied(revision, projectFeature(feature, featureId))
        if occupied and qualifierStrings(feature.qualifiers.get("codon_start")) == ("1",):
            bases = str(feature.extract(payload.seq)).upper().replace("U", "T")
            if (
                len(bases) >= 6
                and len(bases) % 3 == 0
                and bases[:3] in ("ATG", "GTG", "TTG")
                and bases[-3:] in ("TAA", "TAG", "TGA")
                and not any(
                    bases[pos : pos + 3] in ("TAA", "TAG", "TGA")
                    for pos in range(3, len(bases) - 3, 3)
                )
            ):
                feature.qualifiers.pop(PARTIAL_QUALIFIER, None)
                feature.qualifiers.pop(CDS_ENDS, None)
                feature.qualifiers.pop("vibegene_partial_ends", None)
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


def _isOriginWrappingFeature(feature: SeqFeature, seqLen: int) -> bool:
    loc = feature.location
    if not isinstance(loc, CompoundLocation) or len(loc.parts) < 2:
        return False
    parts = exactLocalParts(loc)
    if parts is None:
        return False
    for prev, curr in pairwise(parts):
        if prev.strand == 1 and int(curr.start) < int(prev.end):
            return True
        if prev.strand == -1 and int(curr.end) > int(prev.start):
            return True
        if prev.strand in (None, 0) and curr.strand in (None, 0) and (
            (int(prev.end) == seqLen and int(curr.start) == 0)
            or (int(curr.end) == seqLen and int(prev.start) == 0)
        ):
            return True
    return False


def changeSequenceTopology(
    revision: SequenceRevision,
    topology: Literal["linear", "circular"],
    *,
    recordId: str | None = None,
) -> SequenceRevision:
    """Convert a DNA revision between linear and circular topology safely."""
    if revision.moleculeType != "DNA":
        raise ValueError("Only DNA sequences support linear/circular topology switching.")
    if topology not in ("linear", "circular"):
        raise ValueError("Topology must be 'linear' or 'circular'.")
    if revision.topology == topology:
        return revision

    seqLen = len(revision)
    if topology == "circular":
        if revision.duplexGeometry is not None:
            geom = revision.duplexGeometry
            if geom.forwardSpan != geom.reverseSpan or any(
                end is not None and end.kind not in ("blunt", "unknown")
                for end in (geom.leftEnd, geom.rightEnd)
            ):
                raise ValueError(
                    "Cannot circularize a linear fragment with unpaired sticky overhangs directly; "
                    "use Assembly to ligate or fill in ends."
                )
        payload = revision.toSeqRecord(preserveTraversalEvidence=True, resolveSnapgeneDirection=True)
        payload.annotations["topology"] = "circular"
        if revision.moleculeDeclaration is None:
            payload.annotations.pop("molecule_type", None)
        if recordId is not None:
            return SequenceRevision.fromStoredRecord(
                payload,
                moleculeType="DNA",
                recordId=recordId,
                revisionId=str(uuid4()),
                featureIds=tuple(revisionFeatureIds(revision)),
                duplexGeometry=None,
                methylation=revision.methylation,
            )
        return SequenceRevision.fromSeqRecord(
            payload,
            moleculeType="DNA",
            duplexGeometry=None,
            methylation=revision.methylation,
        )

    # Converting circular (or unspecified) -> linear: split any origin-wrapping features cleanly at index 0.
    payload = revision.toSeqRecord(preserveTraversalEvidence=True, resolveSnapgeneDirection=True)
    wasCircular = revision.topology == "circular"
    nextDuplex = None if wasCircular else revision.duplexGeometry
    if wasCircular and any(_isOriginWrappingFeature(f, seqLen) for f in payload.features):
        blunt = FragmentEnd("blunt", "", None, "unknown", "unknown")
        fullSpan = FragmentSpan(0, seqLen)
        bluntGeom = DuplexGeometry(fullSpan, fullSpan, blunt, blunt)
        splitFeatures: list[SeqFeature] = []
        splitIds: list[str] = []
        for projection, feat in zip(revision.features, payload.features, strict=True):
            if _isOriginWrappingFeature(feat, seqLen):
                dummyOut = SeqRecord(
                    Seq(revision.sequence),
                    id=payload.id,
                    name=payload.name,
                    annotations={"molecule_type": "DNA", "topology": "linear"},
                )
                mappings, _ = mapDigestAnnotations(
                    revision,
                    dummyOut,
                    (fullSpan,),
                    bluntGeom,
                    isUncut=False,
                    preserveCircularAnnotationContinuity=False,
                    featurePairs=((projection, feat),),
                    makeFeatureId=lambda _fid, _idx: str(uuid4()),
                    partialValue="selection",
                    trackCutSplitOrigin=True,
                )
                for mapping, childFeat in zip(mappings, dummyOut.features, strict=True):
                    splitFeatures.append(childFeat)
                    splitIds.append(mapping.featureId)
            else:
                splitFeatures.append(feat)
                splitIds.append(projection.featureId)
        payload.features = splitFeatures
    else:
        splitIds = revisionFeatureIds(revision)

    payload.annotations["topology"] = "linear"
    if revision.moleculeDeclaration is None:
        payload.annotations.pop("molecule_type", None)
    if recordId is not None:
        return SequenceRevision.fromStoredRecord(
            payload,
            moleculeType="DNA",
            recordId=recordId,
            revisionId=str(uuid4()),
            featureIds=tuple(splitIds),
            duplexGeometry=nextDuplex,
            methylation=revision.methylation,
        )
    return SequenceRevision.fromSeqRecord(
        payload,
        moleculeType="DNA",
        duplexGeometry=nextDuplex,
        methylation=revision.methylation,
    )
