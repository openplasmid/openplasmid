"""In-memory and project-backed per-record display names and genetic code preferences."""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from typing import TYPE_CHECKING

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


class RecordPreferenceStore:
    """Manage local draft preferences and project-backed per-record preferences."""

    def __init__(self) -> None:
        self.projectRecordIds: set[str] = set()
        self.preferredNames: dict[str, str] = {}
        self.localPreferredNames: dict[str, str] = {}
        self.geneticCodePreferences: dict[str, GeneticCodePreference] = {}
        self.localGeneticCodePreferences: dict[str, GeneticCodePreference] = {}

    def clear(self) -> None:
        """Reset all stored and local draft preferences when switching projects."""
        self.projectRecordIds.clear()
        self.preferredNames.clear()
        self.localPreferredNames.clear()
        self.geneticCodePreferences.clear()
        self.localGeneticCodePreferences.clear()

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
        beforeName = self.preferredNames.get(recordId)
        beforeCode = self.geneticCodePreference(document)
        self.store(recordId, values)
        return beforeName != values.preferredName, beforeCode != self.geneticCodePreference(document)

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

    def preferredName(self, document: WorkspaceDocument) -> str | None:
        """Return display metadata shared by every open revision of the record."""
        recordId = document.revision.recordId
        return self.localPreferredNames.get(recordId) or self.preferredNames.get(recordId)

    def displayName(self, document: WorkspaceDocument) -> str:
        """Resolve the full label used across workspace, map and figure output."""
        return self.preferredName(document) or document.revision.name

    def documentDisplayNames(
        self, documents: Iterable[WorkspaceDocument],
    ) -> dict[str, tuple[str, str]]:
        """Resolve each open document's display name and any needed disambiguator."""
        activeDocs = tuple(doc for doc in documents if doc.session.current is not None)
        names = tuple(self.displayName(doc) for doc in activeDocs)
        nameCounts = Counter(names)
        sourceCounts = Counter((name, doc.disambiguator) for doc, name in zip(activeDocs, names))
        labels: dict[str, tuple[str, str]] = {}
        for document, name in zip(activeDocs, names):
            source = ""
            if nameCounts[name] > 1:
                source = document.disambiguator
                if sourceCounts[name, source] > 1:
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
        if trimmed == self.preferredName(document):
            return False
        if project is not None and recordId in self.projectRecordIds:
            if expectedName is None or recordId in self.localPreferredNames:
                expectedName = self.preferredNames.get(recordId, "")
            project.setPreferredName(recordId, trimmed, expectedName=expectedName)
            self.setName(self.preferredNames, recordId, trimmed)
            self.localPreferredNames.pop(recordId, None)
        else:
            self.setName(self.localPreferredNames, recordId, trimmed)
        return True

    def geneticCodePreference(self, document: WorkspaceDocument) -> GeneticCodePreference:
        """Resolve local and stored preview settings for the current record or draft."""
        recordId = document.revision.recordId
        base = document.session.baseRevision
        if base is not None and base.recordId != recordId:
            inherited = self.localGeneticCodePreferences.get(
                base.recordId, self.geneticCodePreferences.get(base.recordId, DEFAULT_GENETIC_CODE),
            )
        else:
            inherited = DEFAULT_GENETIC_CODE
        return self.localGeneticCodePreferences.get(
            recordId, self.geneticCodePreferences.get(recordId, inherited),
        )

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
            not canPersist or recordId not in self.localGeneticCodePreferences
        ):
            return False
        if canPersist:
            assert project is not None
            project.setGeneticCodePreference(
                recordId, preference,
                expected=self.geneticCodePreferences.get(recordId, DEFAULT_GENETIC_CODE),
            )
            self.geneticCodePreferences[recordId] = preference
            self.localGeneticCodePreferences.pop(recordId, None)
        else:
            self.localGeneticCodePreferences[recordId] = preference
        return True

    def intakeGeneticCodePreferences(
        self, capture: SequenceImportResult | None,
    ) -> dict[int, GeneticCodePreference]:
        """Collect local genetic code preferences keyed by one-based capture ordinal."""
        if capture is None:
            return {}
        return {
            ordinal: self.localGeneticCodePreferences[revision.recordId]
            for ordinal, revision in enumerate(capture.records, start=1)
            if revision.recordId in self.localGeneticCodePreferences
        }

    def adoptIntakeGeneticCodePreferences(
        self, capture: SequenceImportResult, preferences: Mapping[int, GeneticCodePreference],
    ) -> None:
        """Promote committed intake genetic code preferences from local to project cache."""
        self.projectRecordIds.update(revision.recordId for revision in capture.records)
        for ordinal, preference in preferences.items():
            recordId = capture.records[ordinal - 1].recordId
            self.geneticCodePreferences[recordId] = preference
            self.localGeneticCodePreferences.pop(recordId, None)

    def rebindLocalPreferences(self, oldRecordId: str, newRecordId: str) -> None:
        """Move any local draft preferences from a temporary intake record ID to the stored ID."""
        localPreference = self.localPreferredNames.pop(oldRecordId, None)
        if localPreference is not None:
            self.setName(self.localPreferredNames, newRecordId, localPreference)
        localCode = self.localGeneticCodePreferences.pop(oldRecordId, None)
        if localCode is not None:
            self.localGeneticCodePreferences[newRecordId] = localCode

    def cleanupClosedRecord(
        self, recordId: str, remainingDocuments: Iterable[WorkspaceDocument],
    ) -> None:
        """Drop local preferences once the last open tab referencing a record closes."""
        if all(item.revision.recordId != recordId for item in remainingDocuments):
            self.localPreferredNames.pop(recordId, None)
            self.localGeneticCodePreferences.pop(recordId, None)
