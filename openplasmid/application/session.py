"""Revision, selection and presentation state shared by notebooks and Qt."""

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import TYPE_CHECKING, Literal
from uuid import uuid4

from openplasmid.domain.coordinates import SelectionSegment, SequenceSelection
from openplasmid.domain.map_features import LANDMARK_TYPES
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.domain.trace_evidence import (
    MAX_ATTACHED_TRACES, MAX_DECODED_TRACE_BYTES, MAX_TRACE_SOURCE_BYTES, TraceAttachment,
)
from openplasmid.domain.trace_placement import AlignedTracePlacement
from openplasmid.operations.conversion import (
    CdsTranslation,
    DEFAULT_GENETIC_CODE,
    FrameTranslation,
    GeneticCodePreference,
    buildDisplayCdsTranslations,
    previewConversion,
    translateAllCds,
    translateFrame,
)
from openplasmid.operations.orfs import OrfOptions
from openplasmid.operations.search import StrandFilter

if TYPE_CHECKING:
    from openplasmid.operations.editing import AnnotationEdit


@dataclass(frozen=True, slots=True)
class SessionHistorySnapshot:
    """Opaque snapshot of DocumentSession edit history for cross-topology undo."""

    history: tuple[tuple[SequenceRevision, SequenceSelection | None], ...]
    historyIndex: int
    draftRecordId: str | None
    currentSelection: SequenceSelection | None
    previousSelection: SequenceSelection | None
    translationPreference: GeneticCodePreference
    traceAttachments: tuple[TraceAttachment, ...]
    attachedTraces: tuple[AlignedTracePlacement, ...]
    companionPaths: tuple[Path, ...]
    storedTraceKeys: tuple[tuple[str, frozenset[tuple[str, int]]], ...]


@dataclass(slots=True)
class DocumentViewState:
    """Per-document presentation settings, independent of its revision."""

    sequenceTopBase: int = 0
    sequenceTopOffset: int = 0
    pcrTopBase: int = 0
    pcrTopOffset: int = 0
    pcrTarget: SequenceSelection | None = None
    mapZoom: float = 1.0
    mapPanX: float = 0.0
    mapPanY: float = 0.0
    mapRotationDeg: float = 0.0
    mapDenseLabels: bool = False
    mapFeatureTypes: frozenset[str] | None = LANDMARK_TYPES
    mapRepresentation: Literal["auto", "linear"] = "auto"
    featureSearch: str = ""
    featureKeyOnly: bool = False
    featurePage: int = 0
    featureScroll: int = 0
    expandedFeatureIds: set[str] = field(default_factory=set)
    digestEnzymes: tuple[str, ...] = ()
    damMethylationRevisionId: str | None = None
    restrictionOverlayNames: tuple[str, ...] | None = None
    translationFrame: int | None = None
    searchMotif: str = ""
    searchMismatches: int = 0
    searchStrand: StrandFilter = "both"
    orfOptions: OrfOptions = OrfOptions()
    selectedDigestEnzyme: str | None = None


class DocumentSession:
    """Manage the current revision, its selection, and its annotation edit history."""

    def __init__(self, revision: SequenceRevision | None = None) -> None:
        self._current = None
        self._sequence = ""
        self._selection = None
        self._revisionVersion = 0
        self._history: list[tuple[SequenceRevision, SequenceSelection | None]] = []
        self._historyIndex = 0
        self._draftRecordId: str | None = None
        self._translationPreference = DEFAULT_GENETIC_CODE
        self._cdsTranslations: tuple[CdsTranslation, ...] | None = None
        self._displayCdsTranslations: tuple[CdsTranslation, ...] | None = None
        self._frameTranslation: FrameTranslation | None = None
        self.traceAttachments: tuple[TraceAttachment, ...] = ()
        # Edits and verified save rebindings retain the same tab source.
        self.sourceGeneration = 0
        self._storedTraceKeys: dict[str, set[tuple[str, int]]] = {}
        self.attachedTraces: tuple[AlignedTracePlacement, ...] = ()
        self.companionPaths: tuple[Path, ...] = ()
        self.openRevision(revision)

    def addTraceAttachments(self, attachments: tuple[TraceAttachment, ...]) -> None:
        """Publish a validated batch once, retaining the original capture of every read."""
        if not attachments:
            return
        revision = self._current
        if revision is None or revision.moleculeType != "DNA":
            raise ValueError("Open a DNA record before attaching chromatograms.")
        merged = {item.source.key: item for item in self.traceAttachments}
        for item in attachments:
            if (not isinstance(item, TraceAttachment) or item.placement.referenceLength != len(revision)
                    or item.placement.circular != (revision.topology == "circular")
                    or revision.strandState == "single" and item.placement.strand == -1):
                raise ValueError("The chromatogram placement is incompatible with this reference.")
            previous = merged.setdefault(item.source.key, item)
            if previous.placement != item.placement:
                raise ValueError("This captured chromatogram already has a different placement.")
        sources = {item.source.digest: len(item.source.raw) for item in merged.values()}
        if (len(merged) > MAX_ATTACHED_TRACES or sum(sources.values()) > MAX_TRACE_SOURCE_BYTES
                or sum(item.decodedSize for item in merged.values()) > MAX_DECODED_TRACE_BYTES):
            raise ValueError("The attached reads exceed the document's chromatogram limit.")
        self.traceAttachments = tuple(merged.values())
        self.attachedTraces = tuple(item.placement for item in self.traceAttachments)

    @property
    def unsavedTraceKeys(self) -> tuple[tuple[str, int], ...]:
        if self._current is None:
            return ()
        stored = self._storedTraceKeys.get(self._current.revisionId, ())
        return tuple(item.source.key for item in self.traceAttachments if item.source.key not in stored)

    def markTracesStored(self, revisionId: str, attachments: tuple[TraceAttachment, ...]) -> None:
        """Acknowledge only the reads included in a completed write or restore."""
        if attachments:
            self._storedTraceKeys.setdefault(revisionId, set()).update(item.source.key for item in attachments)

    @property
    def current(self) -> SequenceRevision | None:
        return self._current

    @property
    def revisionVersion(self) -> int:
        """Return the version counter, which advances even when undo restores an older revision."""
        return self._revisionVersion

    @property
    def sequence(self) -> str:
        """Return an immutable display projection captured once on opening."""
        return self._sequence

    @property
    def selection(self) -> SequenceSelection | None:
        return self._selection

    @property
    def selectedText(self) -> str:
        """Return original-case letters on the physical forward strand in selected part order."""
        if self._current is None:
            return ""
        return previewConversion(self._current, self._selection, "stored").text

    def cdsTranslationsFor(self, preference: GeneticCodePreference) -> tuple[CdsTranslation, ...]:
        """Return the mapped CDS interpretations shared by each view of this revision."""
        self._setTranslationPreference(preference)
        if self._current is None:
            return ()
        if self._cdsTranslations is None:
            self._cdsTranslations = translateAllCds(self._current, preference=preference)
        return self._cdsTranslations

    def displayCdsTranslationsFor(self, preference: GeneticCodePreference) -> tuple[CdsTranslation, ...]:
        """Return SequenceView CDS translation tracks, resolving valid partial fusion phases."""
        base = self.cdsTranslationsFor(preference)
        if self._current is None:
            return ()
        if self._displayCdsTranslations is None:
            self._displayCdsTranslations = buildDisplayCdsTranslations(
                self._current, base, preference=preference,
            )
        return self._displayCdsTranslations

    def frameTranslationFor(self, frame: int, preference: GeneticCodePreference) -> FrameTranslation:
        """Return a mapped free frame, retaining the most recent request for this revision."""
        self._setTranslationPreference(preference)
        if self._current is None:
            raise ValueError("Open a sequence before translating a frame.")
        if self._frameTranslation is None or self._frameTranslation.frame != frame:
            self._frameTranslation = translateFrame(self._current, frame, preference=preference)
        return self._frameTranslation

    def _setTranslationPreference(self, preference: GeneticCodePreference) -> None:
        if preference != self._translationPreference:
            self._translationPreference = preference
            self._cdsTranslations = None
            self._displayCdsTranslations = None
            self._frameTranslation = None

    @property
    def annotationDraftRecordId(self) -> str | None:
        """Return the reserved draft ID, including during undo before a redo."""
        return self._draftRecordId

    @property
    def baseRevision(self) -> SequenceRevision | None:
        """Return the starting snapshot for a new draft or the current edit history."""
        return self._history[0][0] if self._history else None

    @property
    def hasEdits(self) -> bool:
        """Report whether the current revision has applied annotation edits."""
        return self._historyIndex > 0

    @property
    def canUndo(self) -> bool:
        return self.hasEdits

    @property
    def canRedo(self) -> bool:
        return self._historyIndex + 1 < len(self._history)

    def openRevision(self, revision: SequenceRevision | None) -> None:
        """Replace the snapshot and reset selection and history. None closes it."""
        if revision is not None and not isinstance(revision, SequenceRevision):
            raise TypeError("Expected a SequenceRevision or None.")
        if revision is None or revision is not self._current:
            self.sourceGeneration += 1
            self.traceAttachments = ()
            self.attachedTraces = ()
            self.companionPaths = ()
            self._storedTraceKeys.clear()
        self._resetHistory(revision)

    def _resetHistory(self, revision: SequenceRevision | None) -> None:
        self._setRevision(revision)
        self._history = [(revision, self._selection)] if revision is not None else []
        self._historyIndex = 0
        self._draftRecordId = None

    def _setRevision(self, revision: SequenceRevision | None) -> None:
        previous = self._current
        if (revision is None or previous is None or revision.sequence != self._sequence
                or revision.topology != previous.topology or revision.moleculeType != previous.moleculeType
                or revision.strandState != previous.strandState):
            self.traceAttachments = ()
            self.attachedTraces = ()
            self.companionPaths = ()
        self._revisionVersion += 1
        self._current = revision
        self._sequence = revision.sequence if revision is not None else ""
        self._cdsTranslations = None
        self._displayCdsTranslations = None
        self._frameTranslation = None
        self._previousSelection: SequenceSelection | None = None
        self._selection = (
            SequenceSelection(revision.revisionId, 0, 0) if revision is not None else None
        )

    def adoptEquivalentRevision(self, revision: SequenceRevision) -> None:
        """Rebind selection when a named or registered copy has the same coordinates."""
        previous = self._current
        selection = self._selection
        if previous is revision and not self.hasEdits and not self.canRedo:
            return
        self._resetHistory(revision)
        if (previous is None or selection is None or previous.sequence != revision.sequence
                or previous.topology != revision.topology):
            return
        featureId = selection.featureId
        unverifiedTraversal = selection.unverifiedTraversal
        if featureId is not None:
            if len(previous.features) != len(revision.features):
                return
            for old, new in zip(previous.features, revision.features, strict=True):
                if old.featureId == featureId:
                    if replace(old, featureId=new.featureId) != new:
                        return
                    featureId = new.featureId
                    unverifiedTraversal = (
                        selection.wholeFeature and revision.hasUnverifiedFeatureTraversal(new)
                    )
                    break
            else:
                return
        self._selection = replace(
            selection, revisionId=revision.revisionId, featureId=featureId,
            unverifiedTraversal=unverifiedTraversal,
        )

    def applyAnnotationEdit(
        self, edit: Callable[[SequenceRevision, str], "AnnotationEdit"], *, hasUnsavedRoot: bool,
    ) -> "AnnotationEdit":
        """Apply an annotation command and reserve the draft's record ID on its first edit."""
        previous = self._current
        if previous is None:
            raise ValueError("Open a sequence before editing annotations.")
        recordId = self._draftRecordId
        if recordId is None:
            recordId = previous.recordId if hasUnsavedRoot else str(uuid4())
        result = edit(previous, recordId)
        revision = result.revision
        if revision is previous:
            return result
        if (revision.recordId != recordId or revision.revisionId == previous.revisionId
                or any(item.revisionId == revision.revisionId for item, _ in self._history)
                or revision.sequence != previous.sequence or revision.topology != previous.topology):
            raise ValueError("An annotation edit must return a new revision of the active draft.")
        self._draftRecordId = recordId
        selection = self._selection
        self._history[self._historyIndex] = (previous, selection)
        del self._history[self._historyIndex + 1:]
        self._setRevision(revision)
        if selection is not None:
            retainsReverseTraversal = selection.retainsReverseTraversal
            if selection.isCompound and selection.strand == -1 and not selection.unverifiedTraversal:
                feature = previous.findFeature(selection.featureId)
                if feature is not None and not previous.hasUnverifiedFeatureTraversal(feature):
                    retainsReverseTraversal = True
            self._selection = replace(
                selection, revisionId=revision.revisionId, featureId=None, partIndex=None,
                wholeFeature=False, strand=None,
                retainsReverseTraversal=retainsReverseTraversal,
                unverifiedTraversal=False,
            )
            self._restoreFeatureSelection(selection.featureId, selection)
        if result.featureId is not None and (
            selection is None or result.featureId != selection.featureId
        ):
            self._restoreFeatureSelection(result.featureId)
        self._history.append((revision, self._selection))
        self._historyIndex += 1
        return result

    def _restoreFeatureSelection(
        self, featureId: str | None, previous: SequenceSelection | None = None,
    ) -> None:
        if featureId is None or self._current is None:
            return
        try:
            partIndex = previous.partIndex if previous is not None else None
            if partIndex is not None:
                feature = self._current.getFeature(featureId)
                matchingParts = [
                    index for index, part in enumerate(feature.parts)
                    if part.isSelectable and (part.start, part.end) == previous.segments[0]
                ]
                if partIndex not in matchingParts:
                    # Follow a surviving interval, or select the feature's new full location.
                    partIndex = next(iter(matchingParts), None)
            self.selectFeature(featureId, partIndex)
        except (KeyError, ValueError):
            # Removed and nonselectable source features leave the exact bases selected.
            pass

    def undoAnnotationEdit(self) -> bool:
        """Restore the previous immutable snapshot and its selection."""
        return self._moveEditHistory(self._historyIndex - 1) if self.canUndo else False

    def redoAnnotationEdit(self) -> bool:
        """Restore the next immutable snapshot from the current edit branch."""
        return self._moveEditHistory(self._historyIndex + 1) if self.canRedo else False

    def _moveEditHistory(self, index: int) -> bool:
        revision = self._current
        assert revision is not None
        self._history[self._historyIndex] = (revision, self._selection)
        self._historyIndex = index
        revision, selection = self._history[index]
        self._setRevision(revision)
        self._selection = selection
        return True

    def discardAnnotationEdits(self) -> bool:
        """Drop every edit and restore the base revision and its selection."""
        if not (self.hasEdits or self.canRedo):
            return False
        origin, selection = self._history[0]
        self._resetHistory(origin)
        self._selection = selection
        return True

    def captureHistorySnapshot(self) -> SessionHistorySnapshot:
        """Capture current session revisions, selection, and attached traces for undo/redo."""
        history = list(self._history)
        if history and self._current is not None:
            history[self._historyIndex] = (self._current, self._selection)
        return SessionHistorySnapshot(
            history=tuple(history),
            historyIndex=self._historyIndex,
            draftRecordId=self._draftRecordId,
            currentSelection=self._selection,
            previousSelection=self._previousSelection,
            translationPreference=self._translationPreference,
            traceAttachments=self.traceAttachments,
            attachedTraces=self.attachedTraces,
            companionPaths=self.companionPaths,
            storedTraceKeys=tuple((k, frozenset(v)) for k, v in self._storedTraceKeys.items()),
        )

    def restoreHistorySnapshot(self, snapshot: SessionHistorySnapshot) -> None:
        """Restore a previously captured DocumentSession history and selection."""
        self.sourceGeneration += 1
        self._history = list(snapshot.history)
        self._historyIndex = snapshot.historyIndex
        revision = self._history[self._historyIndex][0] if self._history else None
        self._draftRecordId = snapshot.draftRecordId
        self._translationPreference = snapshot.translationPreference
        self._revisionVersion += 1
        self._current = revision
        self._sequence = revision.sequence if revision is not None else ""
        self._cdsTranslations = None
        self._displayCdsTranslations = None
        self._frameTranslation = None
        self._selection = snapshot.currentSelection
        self._previousSelection = snapshot.previousSelection
        self.traceAttachments = snapshot.traceAttachments
        self.attachedTraces = snapshot.attachedTraces
        self.companionPaths = snapshot.companionPaths
        self._storedTraceKeys = {k: set(v) for k, v in snapshot.storedTraceKeys}

    def select(self, anchor: int, caret: int) -> bool:
        """Select exact contiguous boundaries, returning whether state changed.

        Raises:
            ValueError: No document is open or a boundary is outside [0, length].
        """
        if self._current is None:
            raise ValueError("Open a sequence before selecting bases.")
        selection = SequenceSelection(self._current.revisionId, anchor, caret)
        if selection.end > len(self._sequence):
            raise ValueError("Selection exceeds the sequence length.")
        return self._replaceSelection(selection)

    def _replaceSelection(self, selection: SequenceSelection) -> bool:
        if selection == self._selection:
            return False
        self._previousSelection = self._selection
        self._selection = selection
        return True

    @property
    def canReturnToSelection(self) -> bool:
        """Whether the active revision has a previous selection."""
        return self._previousSelection is not None

    def returnToPreviousSelection(self) -> bool:
        """Restore the previous selection on this revision."""
        if self._previousSelection is None:
            return False
        return self._replaceSelection(self._previousSelection)

    def selectSegments(
        self,
        segments: Sequence[SelectionSegment],
        *,
        anchor: int | None = None,
        caret: int | None = None,
        featureId: str | None = None,
        partIndex: int | None = None,
        wholeFeature: bool = False,
        strand: int | None = None,
        retainsReverseTraversal: bool = False,
        unverifiedTraversal: bool | None = None,
    ) -> bool:
        """Select explicit ordered intervals on the current revision without filling gaps."""
        if self._current is None:
            raise ValueError("Open a sequence before selecting bases.")
        segmentTuple = tuple(segments)
        if not segmentTuple:
            raise ValueError("At least one selection segment is required.")
        length = len(self._sequence)
        for segStart, segEnd in segmentTuple:
            if type(segStart) is not int or type(segEnd) is not int:
                raise ValueError("Selection segment boundaries must be integers.")
            if not 0 <= segStart <= segEnd <= length:
                raise ValueError("Selection exceeds the sequence length.")
        if unverifiedTraversal is not None and type(unverifiedTraversal) is not bool:
            raise ValueError("Unverified traversal flag must be a boolean.")
        feature = self._current.findFeature(featureId) if featureId is not None else None
        if unverifiedTraversal is None:
            resolvedUnverified = (
                (wholeFeature or len(segmentTuple) > 1)
                and feature is not None
                and self._current.hasUnverifiedFeatureTraversal(feature)
            )
        else:
            resolvedUnverified = unverifiedTraversal
        resolvedStrand = feature.strand if strand is None and feature is not None else strand
        isReverse = (
            resolvedStrand == -1
            and not resolvedUnverified
            and (wholeFeature or len(segmentTuple) > 1)
        )
        resolvedAnchor = (
            (segmentTuple[0][1] if isReverse else segmentTuple[0][0]) if anchor is None else anchor
        )
        resolvedCaret = (
            (segmentTuple[-1][0] if isReverse else segmentTuple[-1][1]) if caret is None else caret
        )
        if (
            type(resolvedAnchor) is not int
            or type(resolvedCaret) is not int
            or not 0 <= resolvedAnchor <= length
            or not 0 <= resolvedCaret <= length
        ):
            raise ValueError("Selection boundaries must lie within the sequence.")
        selection = SequenceSelection(
            self._current.revisionId,
            resolvedAnchor,
            resolvedCaret,
            featureId=featureId,
            partIndex=partIndex,
            segments=segmentTuple,
            wholeFeature=wholeFeature,
            strand=resolvedStrand,
            retainsReverseTraversal=retainsReverseTraversal,
            unverifiedTraversal=resolvedUnverified,
        )
        return self._replaceSelection(selection)

    def selectCircular(self, anchor: int, caret: int) -> bool:
        """Select forward along the molecule, wrapping across the origin when anchor > caret."""
        if self._current is None:
            raise ValueError("Open a sequence before selecting bases.")
        length = len(self._sequence)
        if (
            type(anchor) is not int
            or type(caret) is not int
            or not 0 <= anchor <= length
            or not 0 <= caret <= length
        ):
            raise ValueError("Selection boundaries must lie within the sequence.")
        if anchor <= caret:
            return self.select(anchor, caret)
        if self._current.topology != "circular":
            raise ValueError("Origin-wrapping selection requires circular topology.")
        if anchor == length and caret == 0:
            segments: tuple[SelectionSegment, ...] = ((0, 0),)
        else:
            parts: list[SelectionSegment] = []
            if anchor < length:
                parts.append((anchor, length))
            if caret > 0:
                parts.append((0, caret))
            segments = tuple(parts)
        return self.selectSegments(segments, anchor=anchor, caret=caret)

    def selectWholeFeature(self, featureId: str) -> bool:
        """Select every exact local segment of a feature in part order, excluding gaps."""
        if self._current is None:
            raise ValueError("Open a sequence before selecting a feature.")
        feature = self._current.getFeature(featureId)
        if not feature.parts or any(not part.isSelectable for part in feature.parts):
            raise ValueError(
                "This feature contains uncertain or remote segments and cannot be selected exactly."
            )
        segments = tuple((part.start, part.end) for part in feature.parts)
        if len(segments) == 1:
            return self.selectFeature(featureId, 0)
        unverified = self._current.hasUnverifiedFeatureTraversal(feature)
        isReverse = feature.strand == -1 and not unverified
        return self.selectSegments(
            segments,
            anchor=segments[0][1] if isReverse else segments[0][0],
            caret=segments[-1][0] if isReverse else segments[-1][1],
            featureId=featureId,
            partIndex=None,
            wholeFeature=True,
            strand=feature.strand,
            unverifiedTraversal=unverified,
        )

    def selectFeature(self, featureId: str, partIndex: int | None = 0) -> bool:
        """Select one exact local feature segment (or the whole feature when partIndex is None).

        Compound features are never flattened to their bounding range. Arbitrary
        select() clears this feature link.

        Raises:
            KeyError: The feature does not belong to the current snapshot.
            ValueError: No document is open, or the requested segment is unsupported.
        """
        if self._current is None:
            raise ValueError("Open a sequence before selecting a feature.")
        if partIndex is None:
            return self.selectWholeFeature(featureId)
        feature = self._current.getFeature(featureId)
        if type(partIndex) is not int or not 0 <= partIndex < len(feature.parts):
            raise ValueError("Choose an existing feature segment.")
        part = feature.parts[partIndex]
        if not part.isSelectable:
            raise ValueError("This feature segment has no exact local selectable interval.")
        selection = SequenceSelection(
            self._current.revisionId,
            part.start,
            part.end,
            featureId,
            partIndex,
            segments=((part.start, part.end),),
            wholeFeature=False,
            strand=part.strand,
        )
        return self._replaceSelection(selection)
