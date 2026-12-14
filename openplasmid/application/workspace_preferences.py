"""In-memory and project-backed per-record display names and genetic code preferences."""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Generic, TypeVar
import unicodedata

from openplasmid.io.formats import SequenceImportResult
from openplasmid.operations.conversion import DEFAULT_GENETIC_CODE, GeneticCodePreference
from openplasmid.storage.projects import ProjectRepository

if TYPE_CHECKING:
    from openplasmid.application.workspace import WorkspaceDocument


@dataclass(frozen=True, slots=True)
class RecordPreferences:
    """Registered preferred display name and genetic code preference for one record."""

    preferredName: str | None = None
    geneticCode: GeneticCodePreference = DEFAULT_GENETIC_CODE


_Value = TypeVar("_Value")


@dataclass(frozen=True, slots=True)
class PreferenceEdit(Generic[_Value]):
    """A local or persisted edit, ordered independently of the document revision."""

    value: _Value
    version: int
    pending: bool


class RecordPreferenceStore:
    """Manage local draft preferences and project-backed per-record preferences."""

    def __init__(self) -> None:
        self.projectRecordIds: set[str] = set()
        self.preferredNames: dict[str, str] = {}
        self.geneticCodePreferences: dict[str, GeneticCodePreference] = {}
        self._nameEdits: dict[str, PreferenceEdit[str | None]] = {}
        self._codeEdits: dict[str, PreferenceEdit[GeneticCodePreference]] = {}
        self.version = 0

    def clear(self) -> None:
        """Reset all stored and local draft preferences when switching projects."""
        self.projectRecordIds.clear()
        self.preferredNames.clear()
        self.geneticCodePreferences.clear()
        self._nameEdits.clear()
        self._codeEdits.clear()

    @staticmethod
    def setName(names: dict[str, str], recordId: str, name: str | None) -> None:
        if name:
            names[recordId] = name
        else:
            names.pop(recordId, None)

    @staticmethod
    def readFromProject(project: ProjectRepository, recordId: str) -> RecordPreferences:
        preferredName, geneticCode = project.getRecordPreferences(recordId)
        return RecordPreferences(preferredName, geneticCode)

    def store(self, recordId: str, preferences: RecordPreferences) -> None:
        """Cache registered project preferences for one record ID."""
        self.projectRecordIds.add(recordId)
        self.setName(self.preferredNames, recordId, preferences.preferredName)
        self.geneticCodePreferences[recordId] = preferences.geneticCode

    def refreshRecordIdFor(self, document: WorkspaceDocument) -> str | None:
        """Return the registered record ID to refresh for this document, or None."""
        recordId = document.revision.recordId
        if recordId in self.projectRecordIds:
            return recordId
        base = document.session.baseRevision
        if base is not None and base.recordId in self.projectRecordIds:
            return base.recordId
        return None

    def applyRefreshed(
        self, document: WorkspaceDocument, recordId: str, values: RecordPreferences,
    ) -> tuple[bool, bool]:
        """Store refreshed preferences and report whether name or genetic code changed."""
        beforeName = self.preferredName(document)
        beforeCode = self.geneticCodePreference(document)
        self.store(recordId, values)
        return beforeName != self.preferredName(document), beforeCode != self.geneticCodePreference(document)

    def refreshForDocument(
        self, project: ProjectRepository | None, document: WorkspaceDocument,
    ) -> tuple[bool, bool]:
        """Refresh registered settings on focus, preserving any draft-local preferences."""
        if project is None:
            return False, False
        recordId = self.refreshRecordIdFor(document)
        if recordId is None:
            return False, False
        values = self.readFromProject(project, recordId)
        return self.applyRefreshed(document, recordId, values)

    def editVersionFor(self, recordId: str) -> int:
        """Return the newest acknowledged change to either setting for this record."""
        name = self._nameEdits.get(recordId)
        code = self._codeEdits.get(recordId)
        return max(name.version if name is not None else 0, code.version if code is not None else 0)

    def pendingName(self, recordId: str) -> PreferenceEdit[str | None] | None:
        edit = self._nameEdits.get(recordId)
        return edit if edit is not None and edit.pending else None

    def pendingCodeEdit(self, recordId: str) -> PreferenceEdit[GeneticCodePreference] | None:
        edit = self._codeEdits.get(recordId)
        return edit if edit is not None and edit.pending else None

    def pendingCode(self, recordId: str) -> GeneticCodePreference | None:
        edit = self.pendingCodeEdit(recordId)
        return edit.value if edit is not None else None

    def preferredName(self, document: WorkspaceDocument) -> str | None:
        """Return display metadata shared by every open revision of the record."""
        recordId = document.revision.recordId
        pending = self.pendingName(recordId)
        return pending.value if pending is not None else self.preferredNames.get(recordId)

    def displayName(self, document: WorkspaceDocument) -> str:
        """Resolve the full label used across workspace, map and figure output."""
        return self.preferredName(document) or document.revision.name

    def documentDisplayNames(
        self, documents: Iterable[WorkspaceDocument],
    ) -> dict[str, tuple[str, str]]:
        """Resolve each open document's display name and any needed disambiguator."""
        activeDocs = tuple(doc for doc in documents if doc.session.current is not None)
        names = tuple(self.displayName(doc) for doc in activeDocs)
        normNames = tuple(unicodedata.normalize("NFC", name) for name in names)
        nameCounts = Counter(normNames)
        sourceCounts = Counter(
            (normName, unicodedata.normalize("NFC", doc.disambiguator))
            for doc, normName in zip(activeDocs, normNames, strict=True)
        )
        labels: dict[str, tuple[str, str]] = {}
        for document, name, normName in zip(activeDocs, names, normNames, strict=True):
            source = ""
            if nameCounts[normName] > 1:
                source = document.disambiguator
                if sourceCounts[normName, unicodedata.normalize("NFC", source)] > 1:
                    source += f" · {document.documentId[:8]}"
            labels[document.documentId] = (name, source)
        return labels

    def setPreferredName(
        self,
        project: ProjectRepository | None,
        recordId: str,
        document: WorkspaceDocument,
        name: str,
        *,
        expectedName: str | None = None,
    ) -> bool:
        """Update one record's display label without changing its revision or selection."""
        if not isinstance(name, str):
            raise TypeError("The preferred name must be text.")
        if "\x00" in name:
            raise ValueError("A preferred name cannot contain a null character.")
        trimmed = name.strip() or None
        canPersist = project is not None and recordId in self.projectRecordIds
        pending = self.pendingName(recordId)
        if trimmed == self.preferredName(document) and (not canPersist or pending is None):
            return False
        if canPersist:
            assert project is not None
            if expectedName is None or pending is not None:
                expectedName = self.preferredNames.get(recordId, "")
            project.setPreferredName(recordId, trimmed, expectedName=expectedName)
            self.setName(self.preferredNames, recordId, trimmed)
        self.version += 1
        self._nameEdits[recordId] = PreferenceEdit(trimmed, self.version, pending=not canPersist)
        return True

    def geneticCodePreference(self, document: WorkspaceDocument) -> GeneticCodePreference:
        """Resolve local and stored preview settings for the current record or draft."""
        recordId = document.revision.recordId
        base = document.session.baseRevision
        if base is not None and base.recordId != recordId:
            inherited = self.pendingCode(base.recordId) or self.geneticCodePreferences.get(
                base.recordId, DEFAULT_GENETIC_CODE,
            )
        else:
            inherited = DEFAULT_GENETIC_CODE
        return self.pendingCode(recordId) or self.geneticCodePreferences.get(recordId, inherited)

    def setGeneticCodePreference(
        self,
        project: ProjectRepository | None,
        recordId: str,
        document: WorkspaceDocument,
        preference: GeneticCodePreference,
    ) -> bool:
        """Change a nucleotide record's preview, persisting it if already registered."""
        if not isinstance(preference, GeneticCodePreference):
            raise ValueError("Expected a genetic code preference.")
        if document.revision.moleculeType == "protein":
            raise ValueError("Genetic codes apply to DNA and RNA records.")
        canPersist = project is not None and recordId in self.projectRecordIds
        if preference == self.geneticCodePreference(document) and (
            not canPersist or self.pendingCode(recordId) is None
        ):
            return False
        if canPersist:
            assert project is not None
            project.setGeneticCodePreference(
                recordId, preference,
                expected=self.geneticCodePreferences.get(recordId, DEFAULT_GENETIC_CODE),
            )
            self.geneticCodePreferences[recordId] = preference
        self.version += 1
        self._codeEdits[recordId] = PreferenceEdit(preference, self.version, pending=not canPersist)
        return True

    def intakeGeneticCodePreferences(
        self, capture: SequenceImportResult | None,
    ) -> dict[int, GeneticCodePreference]:
        """Collect local genetic code preferences keyed by one-based capture ordinal."""
        if capture is None:
            return {}
        return {
            ordinal: code
            for ordinal, revision in enumerate(capture.records, start=1)
            if (code := self.pendingCode(revision.recordId)) is not None
        }

    @staticmethod
    def _settleEdit(edits: dict[str, PreferenceEdit[_Value]], recordId: str, version: int | None) -> None:
        edit = edits.get(recordId)
        if edit is not None and edit.pending and edit.version == version:
            edits[recordId] = replace(edit, pending=False)

    def adoptIntakeGeneticCodePreferences(
        self, capture: SequenceImportResult, preferences: Mapping[int, GeneticCodePreference],
        *, committedVersions: Mapping[int, int] | None = None,
    ) -> None:
        """Cache the code values committed by intake ordinal and settle their pending edits."""
        self.projectRecordIds.update(revision.recordId for revision in capture.records)
        for ordinal, preference in preferences.items():
            recordId = capture.records[ordinal - 1].recordId
            self.geneticCodePreferences[recordId] = preference
            if committedVersions is None:
                edit = self.pendingCodeEdit(recordId)
                version = edit.version if edit is not None else None
            else:
                version = committedVersions.get(ordinal)
            self._settleEdit(self._codeEdits, recordId, version)

    @staticmethod
    def _moveEdit(edits: dict[str, PreferenceEdit[_Value]], oldId: str, newId: str) -> None:
        old = edits.get(oldId)
        if old is None or not old.pending:
            return
        edits.pop(oldId)
        new = edits.get(newId)
        if new is None or old.version > new.version:
            edits[newId] = old

    def rebindLocalPreferences(self, oldRecordId: str, newRecordId: str) -> None:
        """Move pending draft preferences to their stored identity, including a name clear."""
        if oldRecordId != newRecordId:
            self._moveEdit(self._nameEdits, oldRecordId, newRecordId)
            self._moveEdit(self._codeEdits, oldRecordId, newRecordId)

    def adoptNamedPreferences(
        self, recordId: str, committed: RecordPreferences,
        nameVersion: int | None, codeVersion: int | None,
    ) -> None:
        """Cache preferences from the named save and settle only its captured edits."""
        self.store(recordId, committed)
        self._settleEdit(self._nameEdits, recordId, nameVersion)
        self._settleEdit(self._codeEdits, recordId, codeVersion)

    def persistEditsAfter(
        self, project: ProjectRepository, recordIds: set[str], version: int,
    ) -> None:
        """Make newer preferences durable after a save and retain them locally on failure."""
        names: dict[str, str | None] = {}
        codes: dict[str, GeneticCodePreference] = {}
        capturedNameVersions: dict[str, int] = {}
        capturedCodeVersions: dict[str, int] = {}
        for recordId in recordIds:
            nameEdit = self._nameEdits.get(recordId)
            if nameEdit is not None and nameEdit.version > version:
                names[recordId] = nameEdit.value
                capturedNameVersions[recordId] = nameEdit.version
                self._nameEdits[recordId] = replace(nameEdit, pending=True)
            codeEdit = self._codeEdits.get(recordId)
            if codeEdit is not None and codeEdit.version > version:
                codes[recordId] = codeEdit.value
                capturedCodeVersions[recordId] = codeEdit.version
                self._codeEdits[recordId] = replace(codeEdit, pending=True)
        if not names and not codes:
            return
        project.setRecordPreferenceChanges(names, codes)
        for recordId, name in names.items():
            self.setName(self.preferredNames, recordId, name)
            self._settleEdit(self._nameEdits, recordId, capturedNameVersions[recordId])
        for recordId, code in codes.items():
            self.geneticCodePreferences[recordId] = code
            self._settleEdit(self._codeEdits, recordId, capturedCodeVersions[recordId])

    def discardPendingCode(self, recordId: str) -> None:
        if self.pendingCode(recordId) is not None:
            self._codeEdits.pop(recordId)

    def discardPendingName(self, recordId: str) -> None:
        if self.pendingName(recordId) is not None:
            self._nameEdits.pop(recordId)

    def cleanupClosedRecord(
        self, recordId: str, remainingDocuments: Iterable[WorkspaceDocument],
    ) -> None:
        """Drop edit tracking once the last open tab referencing a record closes."""
        if all(item.revision.recordId != recordId for item in remainingDocuments):
            self._nameEdits.pop(recordId, None)
            self._codeEdits.pop(recordId, None)
