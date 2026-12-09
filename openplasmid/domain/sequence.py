"""Isolated sequence snapshots with immutable views of imported annotations."""

from copy import copy, deepcopy
from dataclasses import asdict, dataclass, replace
from hashlib import sha256
import json
from pathlib import Path
from typing import Literal
from uuid import uuid4

from Bio.Seq import Seq, UndefinedSequenceError
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.features import (
    ANNOTATION_CURATION_QUALIFIER,
    OFFLINE_MOTIF_CURATION,
    ORF_PREDICTION_CURATION,
    SNAPGENE_DIRECTION,
    SnapgeneFeatureEvidence,
    PublicationReference,
    SequenceFeature,
    canonicalFeature,
    canonicalMetadata,
    projectFeature,
    projectReference,
)
from openplasmid.domain.geometry import DuplexGeometry
from openplasmid.domain.provenance import IllustrationAttribution, OutputReference
from openplasmid.domain.validation import SEQUENCE_ALPHABETS, isValidIdentity, parseStoredPath


MoleculeType = Literal["DNA", "RNA", "protein"]
StrandState = Literal["duplex", "single", "unknown", "not_applicable"]
_DNA_MOLECULE_DECLARATIONS = frozenset(("DNA", "ds-DNA", "ss-DNA", "ms-DNA"))


@dataclass(frozen=True, slots=True)
class MethylationState:
    """Known methylation status for a DNA revision (None means unknown/unspecified)."""

    dam: bool | None = None
    dcm: bool | None = None
    cpg: bool | None = None

    def __post_init__(self) -> None:
        for fieldName in ("dam", "dcm", "cpg"):
            value = getattr(self, fieldName)
            if value is not None and type(value) is not bool:
                raise ValueError(f"MethylationState.{fieldName} must be True, False, or None.")


UNMETHYLATED_DNA = MethylationState(dam=False, dcm=False, cpg=False)
ECOLI_DAM_DCM_METHYLATED = MethylationState(dam=True, dcm=True, cpg=False)


def sequenceUnit(moleculeType: MoleculeType) -> str:
    """Return the sequence length unit ('nt' or 'aa') without inferring duplex base pairs."""
    return "aa" if moleculeType == "protein" else "nt"


_CONTENT_SCHEMA = "vibegene.sequence.v3"
ANNOTATION_TRAVERSAL_QUALIFIER = "vibegene_traversal"
VALIDATED_ANNOTATION_TRAVERSAL = "validated OpenPlasmid location"
_UNVERIFIED_ORIGIN = "unverified SnapGene reverse-origin part order"
UNVERIFIED_TRAVERSAL_WARNING = (
    "The source SnapGene annotation has unverified part order across the circular origin."
)


def _validateIdentities(
    recordId: str, revisionId: str, featureIds: tuple[str, ...], featureCount: int,
) -> None:
    if not isValidIdentity(recordId) or not isValidIdentity(revisionId):
        raise ValueError("Stored record and revision identities must be nonblank strings.")
    if (
        type(featureIds) is not tuple
        or len(featureIds) != featureCount
        or any(not isValidIdentity(value) for value in featureIds)
        or len(set(featureIds)) != len(featureIds)
    ):
        raise ValueError("Stored features must each have a unique nonblank identity.")


def _validateRecord(record: SeqRecord, moleculeType: MoleculeType) -> str:
    """Validate the sequence letters and record metadata supported by a snapshot."""
    if not isinstance(record, SeqRecord):
        raise TypeError("record must be a Biopython SeqRecord.")
    if not isinstance(moleculeType, str) or moleculeType not in SEQUENCE_ALPHABETS:
        raise ValueError("Choose moleculeType='DNA', 'RNA', or 'protein' explicitly.")
    if record.letter_annotations:
        raise ValueError("Per-letter annotations are not supported yet.")
    if type(record.dbxrefs) not in (list, tuple) or any(
        type(value) is not str or not value.strip() for value in record.dbxrefs
    ):
        raise ValueError("Record cross-references must be an ordered collection of nonblank strings.")
    if not isinstance(record.annotations, dict):
        raise ValueError("Record annotations must be a dictionary.")
    declaration = record.annotations.get("molecule_type", moleculeType)
    if declaration != moleculeType and not (
        moleculeType == "DNA" and declaration in _DNA_MOLECULE_DECLARATIONS
    ):
        raise ValueError("The supplied molecule type conflicts with the record metadata.")
    if record.annotations.get("topology") not in (None, "linear", "circular"):
        raise ValueError("Record topology must be 'linear', 'circular', or unspecified.")
    if not isValidIdentity(record.id) or not isValidIdentity(record.name):
        raise ValueError("Record ID and name cannot be blank or contain null characters.")
    if not isinstance(record.description, str):
        raise ValueError("Record ID, name and description must be strings.")
    if record.seq is None:
        raise ValueError("A record must contain a defined, nonempty sequence.")
    try:
        sequence = str(record.seq)
    except UndefinedSequenceError as error:
        raise ValueError("Partially or wholly undefined sequence content is unsupported.") from error
    if not sequence:
        raise ValueError("A record must contain a defined, nonempty sequence.")
    invalid = set(sequence.upper()) - SEQUENCE_ALPHABETS[moleculeType]
    if invalid:
        raise ValueError(f"Invalid {moleculeType} sequence symbols: {sorted(invalid)!r}.")
    return sequence


def _fingerprint(
    record: SeqRecord, moleculeType: MoleculeType, moleculeDeclaration: str | None,
    strandState: StrandState, references: tuple[PublicationReference, ...],
    duplexGeometry: DuplexGeometry | None, *, validateFuzzyBounds: bool = False,
    methylation: MethylationState | None = None,
) -> str:
    canonical = {
        "schema": _CONTENT_SCHEMA,
        "source_id": record.id,
        "name": record.name,
        "description": record.description,
        "sequence": str(record.seq),
        "molecule_type": moleculeType,
        "molecule_declaration": moleculeDeclaration,
        "strand_state": strandState,
        "annotations": canonicalMetadata({
            key: value for key, value in record.annotations.items() if key != "references"
        }),
        "references": [asdict(reference) for reference in references],
        "dbxrefs": list(record.dbxrefs),
        "features": [
            canonicalFeature(feature, len(record), validateFuzzyBounds=validateFuzzyBounds)
            for feature in record.features
        ],
    }
    if duplexGeometry is not None:
        canonical["schema"] = "vibegene.sequence.v4"
        canonical["duplex_geometry"] = asdict(duplexGeometry)
    if methylation is not None:
        canonical["schema"] = "vibegene.sequence.v5"
        canonical["methylation"] = asdict(methylation)
    encoded = json.dumps(canonical, sort_keys=True, ensure_ascii=True).encode("utf-8")
    return sha256(encoded).hexdigest()


@dataclass(frozen=True, slots=True, weakref_slot=True, init=False, repr=False, eq=False)
class SequenceRevision:
    """Own one sequence snapshot; mutable Biopython values stay private.

    Use fromSeqRecord() to capture a record and toSeqRecord() for an isolated
    external copy. Features expose immutable display projections; the complete
    supported source annotations and locations remain in the private payload.
    moleculeType is the alphabet interpretation; moleculeDeclaration retains
    the supplied declaration, when present. references and dbxrefs follow
    their separate source orders.
    Separate IDs identify the record and its exact revision. The content digest
    excludes internal IDs and provenance identifying where it was captured.
    """

    _record: SeqRecord
    _features: tuple[SequenceFeature, ...]
    _featuresById: dict[str, SequenceFeature]
    _snapgeneEvidence: dict[str, SnapgeneFeatureEvidence]
    recordId: str
    revisionId: str
    sourceArtifactId: str | None
    sourceOrdinal: int | None
    sourcePath: Path | None
    sourceFormat: str | None
    moleculeType: MoleculeType
    moleculeDeclaration: str | None
    strandState: StrandState
    duplexGeometry: DuplexGeometry | None
    outputReference: OutputReference | None
    methylation: MethylationState | None
    references: tuple[PublicationReference, ...]
    dbxrefs: tuple[str, ...]
    contentDigest: str

    def __init__(
        self,
        record: SeqRecord,
        *,
        moleculeType: MoleculeType,
        sourceArtifactId: str | None = None,
        sourceOrdinal: int | None = None,
        sourcePath: str | Path | None = None,
        sourceFormat: str | None = None,
        duplexGeometry: DuplexGeometry | None = None,
        outputReference: OutputReference | None = None,
        methylation: MethylationState | None = None,
    ) -> None:
        """Capture a defensive copy after validating the supported record subset."""
        self._initialize(
            record, moleculeType=moleculeType, sourceArtifactId=sourceArtifactId,
            sourceOrdinal=sourceOrdinal, sourcePath=sourcePath, sourceFormat=sourceFormat,
            duplexGeometry=duplexGeometry, outputReference=outputReference,
            methylation=methylation,
        )

    def _initialize(
        self,
        record: SeqRecord,
        *,
        moleculeType: MoleculeType,
        sourceArtifactId: str | None,
        sourceOrdinal: int | None,
        sourcePath: str | Path | None,
        sourceFormat: str | None,
        duplexGeometry: DuplexGeometry | None,
        outputReference: OutputReference | None,
        methylation: MethylationState | None = None,
        identities: tuple[str, str, tuple[str, ...]] | None = None,
    ) -> None:
        if sourceOrdinal is not None and (type(sourceOrdinal) is not int or sourceOrdinal < 1):
            raise ValueError("A source record ordinal must be a positive one-based integer.")
        if outputReference is not None and type(outputReference) is not OutputReference:
            raise ValueError("A product revision needs a typed generating output reference.")
        if methylation is not None:
            if type(methylation) is not MethylationState or moleculeType != "DNA":
                raise ValueError("DNA methylation state requires DNA and a MethylationState value.")
        sequence = _validateRecord(record, moleculeType)
        payload = deepcopy(record)
        payload.seq = Seq(sequence)
        moleculeDeclaration = payload.annotations.get("molecule_type")
        payload.annotations.setdefault("molecule_type", moleculeType)
        strandState: StrandState = "unknown"
        if moleculeType == "protein":
            strandState = "not_applicable"
        elif moleculeDeclaration == "ds-DNA":
            strandState = "duplex"
        elif moleculeDeclaration == "ss-DNA":
            strandState = "single"
        if duplexGeometry is not None:
            if type(duplexGeometry) is not DuplexGeometry or moleculeType != "DNA":
                raise ValueError("Physical duplex geometry requires DNA and a DuplexGeometry value.")
            if strandState == "single":
                raise ValueError("Single-stranded DNA (ss-DNA) cannot carry physical duplex geometry.")
            duplexGeometry.validateAgainst(sequence, payload.annotations.get("topology"))
            strandState = "duplex"
        sourceReferences = payload.annotations.get("references", [])
        if type(sourceReferences) not in (list, tuple):
            raise ValueError("Record references must be an ordered list or tuple.")
        references = tuple(projectReference(item, len(payload)) for item in sourceReferences)
        digest = _fingerprint(
            payload, moleculeType, moleculeDeclaration, strandState, references, duplexGeometry,
            validateFuzzyBounds=identities is None, methylation=methylation,
        )
        if identities is None:
            recordId = str(uuid4())
            revisionId = str(uuid4())
            featureIds = tuple(str(uuid4()) for _ in payload.features)
        else:
            recordId, revisionId, featureIds = identities
            _validateIdentities(recordId, revisionId, featureIds, len(payload.features))
        object.__setattr__(self, "_record", payload)
        evidence = {}
        if sourceFormat == "snapgene":
            for feature, featureId in zip(payload.features, featureIds, strict=True):
                curation = feature.qualifiers.get(ANNOTATION_CURATION_QUALIFIER, ())
                nativeFeature = (
                    isinstance(curation, (list, tuple))
                    and len(curation) == 1
                    and curation[0] in ("manual", "catalogue", ORF_PREDICTION_CURATION, OFFLINE_MOTIF_CURATION)
                )
                if SNAPGENE_DIRECTION not in feature.qualifiers and feature.location is not None and not nativeFeature:
                    # The old reader projected unknown declarations to +1. Its -1 was explicit.
                    strand = feature.location.strand
                    evidence[featureId] = SnapgeneFeatureEvidence(
                        "legacy unverified", None if strand == 1 else strand,
                    )
        object.__setattr__(self, "recordId", recordId)
        object.__setattr__(self, "revisionId", revisionId)
        object.__setattr__(self, "sourceArtifactId", sourceArtifactId)
        object.__setattr__(self, "sourceOrdinal", sourceOrdinal)
        object.__setattr__(self, "sourcePath", parseStoredPath(sourcePath) if sourcePath is not None else None)
        object.__setattr__(self, "sourceFormat", sourceFormat)
        object.__setattr__(self, "moleculeType", moleculeType)
        object.__setattr__(self, "moleculeDeclaration", moleculeDeclaration)
        object.__setattr__(self, "strandState", strandState)
        object.__setattr__(self, "duplexGeometry", duplexGeometry)
        object.__setattr__(self, "outputReference", outputReference)
        object.__setattr__(self, "methylation", methylation)
        object.__setattr__(self, "references", references)
        object.__setattr__(self, "dbxrefs", tuple(payload.dbxrefs))
        object.__setattr__(self, "contentDigest", digest)
        self._projectFeatures(featureIds, evidence)

    @classmethod
    def fromSeqRecord(
        cls,
        record: SeqRecord,
        *,
        moleculeType: MoleculeType,
        sourceArtifactId: str | None = None,
        sourceOrdinal: int | None = None,
        sourcePath: str | Path | None = None,
        sourceFormat: str | None = None,
        duplexGeometry: DuplexGeometry | None = None,
        outputReference: OutputReference | None = None,
        methylation: MethylationState | None = None,
    ) -> "SequenceRevision":
        """Create a snapshot without modifying the supplied record.

        Args:
            record: Fully specified Biopython record with supported annotations.
            moleculeType: Explicit alphabet interpretation; never guessed.
            sourceArtifactId: Optional link to the captured original-byte descriptor.
            sourceOrdinal: Optional one-based record position in the source capture.
            sourcePath: Optional advisory path to the supplied file.
            sourceFormat: Optional format of the supplied record.
            duplexGeometry: Physical strand spans and ends on the aligned DNA reference, if known.
            outputReference: Generating operation and output key for a derived candidate.
            methylation: Optional known DNA methylation state (Dam, Dcm, CpG).

        Returns:
            A new snapshot with independent record/revision identities.

        Raises:
            TypeError: The input is not a SeqRecord.
            ValueError: Content or metadata is outside the supported subset.
        """
        return cls(
            record, moleculeType=moleculeType, sourceArtifactId=sourceArtifactId,
            sourceOrdinal=sourceOrdinal, sourcePath=sourcePath, sourceFormat=sourceFormat,
            duplexGeometry=duplexGeometry, outputReference=outputReference,
            methylation=methylation,
        )

    @classmethod
    def fromStoredRecord(
        cls,
        record: SeqRecord,
        *,
        moleculeType: MoleculeType,
        recordId: str,
        revisionId: str,
        featureIds: tuple[str, ...],
        sourceArtifactId: str | None = None,
        sourceOrdinal: int | None = None,
        sourcePath: str | Path | None = None,
        sourceFormat: str | None = None,
        duplexGeometry: DuplexGeometry | None = None,
        outputReference: OutputReference | None = None,
        methylation: MethylationState | None = None,
    ) -> "SequenceRevision":
        """Restore a snapshot using its stored record, revision, and feature IDs.

        Supply the original molecule declaration, leaving it absent when undeclared.
        Feature identities follow the record's feature order and must be unique.
        """
        revision = cls.__new__(cls)
        revision._initialize(
            record, moleculeType=moleculeType, sourceArtifactId=sourceArtifactId,
            sourceOrdinal=sourceOrdinal, sourcePath=sourcePath, sourceFormat=sourceFormat,
            duplexGeometry=duplexGeometry, outputReference=outputReference,
            methylation=methylation, identities=(recordId, revisionId, featureIds),
        )
        return revision

    def withName(self, name: str) -> "SequenceRevision":
        """Return the named snapshot of this record, preserving its origin and feature IDs.

        Trim the chosen name and reject an empty name. Reuse this snapshot if the
        trimmed name is unchanged.
        """
        if not isValidIdentity(name):
            raise ValueError("A saved record name must be a nonblank string.")
        name = name.strip()
        if name == self.name:
            return self
        named = copy(self)
        # Only the name changes. Both snapshots expose their shared payload through copies.
        payload = copy(self._record)
        payload.name = name
        digest = _fingerprint(
            payload, self.moleculeType, self.moleculeDeclaration, self.strandState, self.references,
            self.duplexGeometry, methylation=self.methylation,
        )
        object.__setattr__(named, "_record", payload)
        object.__setattr__(named, "revisionId", str(uuid4()))
        object.__setattr__(named, "contentDigest", digest)
        return named

    def _projectFeatures(
        self, featureIds: tuple[str, ...], evidence: dict[str, SnapgeneFeatureEvidence],
    ) -> None:
        projections = []
        for rawFeature, featureId in zip(self._record.features, featureIds, strict=True):
            if item := evidence.get(featureId):
                feature = deepcopy(rawFeature)
                item.apply(feature)
            else:
                feature = rawFeature
            projection = projectFeature(feature, featureId)
            claim = projection.labelEvidence
            if claim is not None:
                matches = False
                if (
                    self.moleculeType == "DNA"
                    and projection.operator in (None, "join")
                    and not self.hasUnverifiedFeatureTraversal(projection)
                ):
                    letters = feature.extract(self._record.seq).upper()
                    matches = sha256(bytes(letters)).hexdigest() == claim.referenceSequenceSha256
                    if claim.strand is None:
                        matches = matches and letters == letters.reverse_complement()
                if not matches:
                    projection = replace(projection, labelEvidence=None)
            projections.append(projection)
        object.__setattr__(self, "_snapgeneEvidence", evidence)
        object.__setattr__(self, "_features", tuple(projections))
        object.__setattr__(
            self, "_featuresById", {feature.featureId: feature for feature in projections},
        )

    @property
    def hasLegacySnapgeneFeatures(self) -> bool:
        return bool(self._snapgeneEvidence)

    def withSnapgeneEvidence(self, evidence: dict[str, SnapgeneFeatureEvidence]) -> "SequenceRevision":
        """Interpret legacy capture bytes without modifying the stored payload or its identities."""
        if not evidence:
            return self
        reviewed = copy(self)
        reviewed._projectFeatures(
            tuple(f.featureId for f in self.features), {**self._snapgeneEvidence, **evidence},
        )
        return reviewed

    def sameStoredFeatureProjections(self, other: "SequenceRevision") -> bool:
        """Compare hydrated projections with the same interpretation of legacy source bytes."""
        return (self.features == other.features
                or self.features == other.withSnapgeneEvidence(self._snapgeneEvidence).features)

    def toSeqRecord(
        self, *, preserveTraversalEvidence: bool = False,
        resolveSnapgeneDirection: bool | Literal["recorded"] = False,
    ) -> SeqRecord:
        """Return an independent copy with molecule metadata for Biopython.

        A missing source declaration uses the normalized molecule type in the copy.
        Set preserveTraversalEvidence when moving features outside the snapshot.
        It marks uncertain traversal on the copied feature, leaving the source intact.
        Set resolveSnapgeneDirection for a new edit or exchange copy. A replayable engine
        uses "recorded" to rely solely on evidence carried in its immutable input.
        """
        record = deepcopy(self._record)
        if resolveSnapgeneDirection and self._snapgeneEvidence:
            for feature, view in zip(record.features, self.features, strict=True):
                if item := self._snapgeneEvidence.get(view.featureId):
                    if resolveSnapgeneDirection == "recorded":
                        if feature.location is None:
                            continue
                        strand = feature.location.strand
                        item = SnapgeneFeatureEvidence("legacy unverified", None if strand == 1 else strand)
                    item.apply(feature)
        if (preserveTraversalEvidence and self.sourceFormat == "snapgene"
                and self.topology == "circular"):
            # A projected or exported copy loses the source format and may change topology.
            # Keep the ordinary snapshot copy exact for revision hashing and historical replay.
            for feature, view in zip(record.features, self.features, strict=True):
                if not self.hasUnverifiedFeatureTraversal(view):
                    continue
                prior = feature.qualifiers.get(ANNOTATION_TRAVERSAL_QUALIFIER, ())
                values = prior if isinstance(prior, (list, tuple)) else (prior,)
                if _UNVERIFIED_ORIGIN not in values:
                    feature.qualifiers[ANNOTATION_TRAVERSAL_QUALIFIER] = [*values, _UNVERIFIED_ORIGIN]
        return record

    @property
    def features(self) -> tuple[SequenceFeature, ...]:
        """Return stable immutable feature projections in imported feature order."""
        return self._features

    def getFeature(self, featureId: str) -> SequenceFeature:
        """Look up an imported feature by its snapshot-local opaque identifier.

        Args:
            featureId: An identifier from this snapshot's features.

        Returns:
            The immutable feature projection.

        Raises:
            KeyError: The identifier does not belong to this snapshot.
        """
        feature = self.findFeature(featureId)
        if feature is None:
            raise KeyError(featureId)
        return feature

    def findFeature(self, featureId: str | None) -> SequenceFeature | None:
        """Resolve an optional feature link, including one that no longer exists."""
        if featureId is None:
            return None
        return self._featuresById.get(featureId)

    def hasUnverifiedFeatureTraversal(self, feature: SequenceFeature) -> bool:
        """Identify unverified SnapGene part order on original or projected annotations."""
        traversal = feature.qualifierValues(ANNOTATION_TRAVERSAL_QUALIFIER)
        if _UNVERIFIED_ORIGIN in traversal:
            return True
        return (
            self.sourceFormat == "snapgene"
            and self.topology == "circular"
            and feature.strand == -1
            and len(feature.parts) > 1
            and VALIDATED_ANNOTATION_TRAVERSAL not in traversal
            and feature.qualifierValues(ANNOTATION_CURATION_QUALIFIER) not in (
                ("manual",), ("catalogue",), (OFFLINE_MOTIF_CURATION,),
            )
            and any(part.start == 0 for part in feature.parts)
            and any(part.end == len(self) for part in feature.parts)
        )

    @property
    def annotations(self) -> dict[str, object]:
        """Return a defensive copy of record metadata, preserving its original types."""
        return deepcopy(self._record.annotations)

    @property
    def illustrationAttribution(self) -> IllustrationAttribution | None:
        """Read file-supplied illustration labels retained by this snapshot."""
        return IllustrationAttribution.fromAnnotations(self._record.annotations)

    @property
    def sequence(self) -> str:
        """Return letters in their supplied case and stored orientation."""
        return str(self._record.seq)

    def strandBounds(self, strand: int) -> tuple[int, int]:
        """Return the stored half-open span, using the reference when occupancy is unknown."""
        if strand not in (1, -1):
            raise ValueError("Choose a forward or reverse strand.")
        if self.duplexGeometry is None:
            return 0, len(self)
        span = self.duplexGeometry.forwardSpan if strand == 1 else self.duplexGeometry.reverseSpan
        return span.start, span.end

    def containsStrandParts(self, parts: tuple[tuple[int, int], ...], strand: int) -> bool:
        """Check that every exact, nonempty part lies on the specified strand."""
        lower, upper = self.strandBounds(strand)
        return bool(parts) and all(lower <= start < end <= upper for start, end in parts)

    def sequenceSlice(self, start: int, end: int) -> str:
        """Return a stored half-open slice without decoding the rest of the record."""
        return str(self._record.seq[start:end])

    @property
    def name(self) -> str:
        """Return the snapshot's imported or saved name, independent of internal identity."""
        return self._record.name

    @property
    def sourceId(self) -> str:
        """Return the original external identifier; duplicates are allowed."""
        return self._record.id

    @property
    def description(self) -> str:
        """Return the imported description, including the full header for FASTA."""
        return self._record.description

    @property
    def topology(self) -> Literal["linear", "circular"] | None:
        """Return declared topology; never infer it from unannotated sequence text."""
        return self._record.annotations.get("topology")

    def __len__(self) -> int:
        """Return nucleotide or amino-acid count, not inferred duplex base pairs."""
        return len(self._record)

    def __repr__(self) -> str:
        return (
            f"SequenceRevision(name={self.name!r}, moleculeType={self.moleculeType!r}, "
            f"length={len(self)})"
        )
