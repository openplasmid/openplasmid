"""Commit and reopen circular and linear DNA assembly runs with atomic multi-parent provenance."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import sqlite3
import threading
from typing import TYPE_CHECKING, Literal

from openplasmid.domain.provenance import OutputReference
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.io.digestion import SavedDigestion
from openplasmid.io.formats import SequenceImportResult
from openplasmid.operations.assembly import AssemblyRun, rebuildAssemblyRun
from openplasmid.operations.gel import GelViewSettings
from openplasmid.operations.pcr import PcrRun
from openplasmid.operations.restriction import RestrictionDigest
from openplasmid.storage.assembly_codec import StoredAssemblyInput, decodeAssemblyRun, encodeAssemblyRun
from openplasmid.storage.project_analysis import (
    AncestorStorageCallbacks,
    anySnapshotMatchesCapture,
    buildAncestorCallbacks,
    indexAncestorGraph,
    orderReachableAncestors,
    storeStagedRunItem,
    validateStagedViewsAndCerts,
)
from openplasmid.storage.project_core import (
    ProjectConnection,
    ProjectError,
    ProjectStoreProtocol,
    annotationProductBase,
    canonicalKey,
    checkedEncoding,
    encodeCanonicalJson,
    firstRecordRevision,
    hasEndModificationTable,
    loadAnnotationStep,
    loadEndModificationStep,
    loadOperationOutputs,
    loadOutputOrigin,
    loadRevision,
    operationKind,
    payloadChecksum,
    projectHeader,
    requireAssemblyReader,
    validateCapture,
    verifyRunInput,
)
from openplasmid.storage.project_edits import AnnotationEvidence
from openplasmid.storage.project_pcr import CertifiedPcrRun
from openplasmid.storage.project_runs import CertifiedRestrictionRun
from openplasmid.storage.project_schema import END_MODIFICATION_SCHEMA
from openplasmid.storage.revision_codec import (
    matchesRecordedProduct,
    renamedRevisionPayload,
    sameRevisionSnapshot,
)

if TYPE_CHECKING:
    from openplasmid.domain.features import SnapgeneFeatureEvidence


def verifyAssemblyRunEvidence(result: AssemblyRun, *, requireCompleted: bool = True) -> None:
    """Rebuild an assembly run from its pinned inputs and verify exact consistency."""
    if not isinstance(result, AssemblyRun):
        raise ValueError("Expected an AssemblyRun.")
    if requireCompleted and result.status != "completed":
        raise ValueError(
            f"An assembly run must be completed to be certified (got {result.status!r})."
        )
    expected = rebuildAssemblyRun(result)
    if result.status != expected.status:
        raise ValueError("The recorded assembly status differs from the modeled outcome.")
    if result.junctions != expected.junctions:
        raise ValueError("The recorded assembly junctions differ from the modeled junctions.")
    if result.originOffset != expected.originOffset:
        raise ValueError("The recorded assembly origin offset differs from the modeled origin offset.")
    if result.segmentMappings != expected.segmentMappings:
        raise ValueError("The recorded assembly segment mappings differ from the modeled mappings.")
    if result.featureMappings != expected.featureMappings:
        raise ValueError("The recorded assembly feature mappings differ from the modeled mappings.")
    if not set(expected.warnings).issubset(result.warnings):
        raise ValueError("The recorded assembly run omits model diagnostics.")
    if result.product is None or expected.product is None:
        if result.product is not expected.product:
            raise ValueError("The recorded assembly product differs from the modeled outcome.")
    elif not sameRevisionSnapshot(result.product, expected.product):
        raise ValueError("The recorded assembly product differs from the modeled revision.")


@dataclass(frozen=True, slots=True, init=False)
class CertifiedAssemblyRun:
    """A completed assembly run verified offline with rebuildAssemblyRun."""

    result: AssemblyRun

    def __init__(self, result: AssemblyRun) -> None:
        verifyAssemblyRunEvidence(result, requireCompleted=True)
        object.__setattr__(self, "result", result)


def certifyAssemblyRun(result: AssemblyRun) -> CertifiedAssemblyRun:
    """Verify a completed assembly run offline before committing it to a project."""
    return CertifiedAssemblyRun(result)


def _assemblyInputBase(
    connection: sqlite3.Connection,
    root: Path,
    revision: SequenceRevision,
    *,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> SequenceRevision:
    """Walk recorded annotation and end-modification steps back to the underlying snapshot."""
    hasAnnotations = projectHeader(connection) >= 6
    hasEndMods = hasEndModificationTable(connection)
    if not hasAnnotations and not hasEndMods:
        return revision
    seen = {revision.revisionId}
    while True:
        step = loadAnnotationStep(connection, revision.revisionId) if hasAnnotations else None
        if step is not None:
            parentId = step[0]
        elif hasEndMods and (endStep := loadEndModificationStep(connection, revision.revisionId)) is not None:
            parentId = endStep[0]
        else:
            break
        if parentId in seen:
            raise ProjectError(f"Circular input ancestry at revision {parentId!r}.")
        seen.add(parentId)
        revision = loadRevision(
            connection, root, parentId,
            snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
    return revision


@dataclass(frozen=True, slots=True)
class EndModificationStep:
    """One recorded CIP/PNK/Blunt end-modification link from parent fragment to modified revision."""

    child: SequenceRevision
    parent: SequenceRevision
    kind: Literal["CIP", "PNK", "Blunt"]
    retainedStart: int
    retainedEnd: int


def verifyEndModificationSteps(
    connection: sqlite3.Connection,
    root: Path,
    *,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> None:
    """Verify every recorded row in ``end_modification_steps`` against stored snapshots."""
    if not hasEndModificationTable(connection):
        return
    for row in connection.execute(
        "SELECT child_revision_id, parent_revision_id, modification_kind, retained_start, retained_end "
        "FROM end_modification_steps"
    ):
        childId = row["child_revision_id"]
        parentId = row["parent_revision_id"]
        kind = row["modification_kind"]
        start = row["retained_start"]
        end = row["retained_end"]
        child = loadRevision(connection, root, childId, snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock)
        parent = loadRevision(connection, root, parentId, snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock)
        if kind not in ("CIP", "PNK", "Blunt") or child.outputReference is not None:
            raise ProjectError(f"Invalid end-modification step for revision {childId!r}.")
        if (
            type(start) is not int
            or type(end) is not int
            or not 0 <= start < end <= len(parent)
            or end - start != len(child)
            or child.sequence != parent.sequence[start:end]
        ):
            raise ProjectError(f"End-modification coordinates conflict with snapshots for {childId!r}.")


def loadAssemblyRun(
    connection: sqlite3.Connection,
    root: Path,
    operationId: str,
    *,
    verifyModel: bool = False,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> AssemblyRun:
    """Load and decode a stored assembly run without instantiating a repository."""
    if projectHeader(connection) < 12:
        raise KeyError(operationId)
    row = connection.execute(
        "SELECT payload, payload_sha256 FROM assembly_runs WHERE operation_id = ?",
        (operationId,),
    ).fetchone()
    if row is None:
        raise KeyError(operationId)
    try:
        payload = row["payload"]
        if payloadChecksum(payload) != row["payload_sha256"]:
            raise ValueError("Stored assembly payload checksum differs.")
        inputRows = connection.execute(
            "SELECT input_ordinal, occurrence_id, role, input_revision_id, orientation, "
            "preparation_operation_id, preparation_output_key "
            "FROM assembly_inputs WHERE operation_id = ? ORDER BY input_ordinal",
            (operationId,),
        )
        storedInputs: list[StoredAssemblyInput] = []
        for ordinal, inputRow in enumerate(inputRows, start=1):
            if inputRow["input_ordinal"] != ordinal:
                raise ValueError("Invalid assembly input order.")
            orientation = inputRow["orientation"]
            if type(orientation) is not int or orientation not in (1, -1):
                raise ValueError("Invalid assembly input orientation.")
            prepOp = inputRow["preparation_operation_id"]
            prepKey = inputRow["preparation_output_key"]
            if (prepOp is None) != (prepKey is None):
                raise ValueError("Incomplete assembly input preparation reference.")
            prepRef = OutputReference(prepOp, prepKey) if prepOp is not None else None
            inputRevision = loadRevision(
                connection, root, inputRow["input_revision_id"],
                snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
            )
            storedInputs.append(StoredAssemblyInput(
                inputOrdinal=ordinal,
                occurrenceId=inputRow["occurrence_id"],
                role=inputRow["role"],
                inputRevision=inputRevision,
                orientation=orientation,  # type: ignore[arg-type]
                preparationReference=prepRef,
            ))
        outputs = loadOperationOutputs(
            connection, root, "assembly_outputs", operationId,
            label="assembly", snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
        run = decodeAssemblyRun(payload, tuple(storedInputs), outputs)
        if run.operationId != operationId:
            raise ValueError("Stored assembly operation identity differs.")
        if verifyModel:
            verifyAssemblyRunEvidence(run, requireCompleted=(run.status == "completed"))
        return run
    except (ValueError, TypeError, KeyError, AttributeError, OverflowError, RecursionError) as error:
        raise ProjectError(f"Invalid stored assembly run {operationId!r}: {error}") from error


def verifyAssemblyRuns(
    connection: sqlite3.Connection,
    root: Path,
    *,
    snapgeneSources: dict[str, dict[str, SnapgeneFeatureEvidence]] | None = None,
    snapgeneLock: threading.Lock | None = None,
) -> dict[str, tuple[str, ...]]:
    """Verify stored assembly runs, inputs, outputs, named links, and model consistency."""
    if projectHeader(connection) < 12:
        return {}
    named = dict(connection.execute("SELECT record_id, revision_id FROM named_records"))
    parents: dict[str, tuple[str, ...]] = {}
    for operationId, in connection.execute("SELECT operation_id FROM assembly_runs"):
        run = loadAssemblyRun(
            connection, root, operationId, verifyModel=True,
            snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
        )
        parentOps: list[str] = []
        for spec in run.plan.occurrences:
            base = _assemblyInputBase(
                connection, root, spec.inputRevision,
                snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
            )
            reference = base.outputReference
            if reference is not None:
                parentOps.append(reference.operationId)
                verifyRunInput(
                    connection, root, base,
                    snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
                )
        parents[operationId] = tuple(parentOps)
        if run.product is not None:
            namedId = named.get(run.product.recordId)
            if namedId is not None:
                revision = loadRevision(
                    connection, root, namedId,
                    snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
                )
                base = annotationProductBase(
                    connection, root, revision,
                    snapgeneSources=snapgeneSources, snapgeneLock=snapgeneLock,
                )
                if not matchesRecordedProduct(base, run.product):
                    raise ProjectError(f"Invalid named assembly product {namedId!r}.")
    return parents


@dataclass(frozen=True, slots=True)
class _CertifiedAssemblySave:
    result: AssemblyRun
    cleanName: str
    nameKey: str
    payload: str
    runChecksum: str
    requestPayload: str | None


class ProjectAssemblyMixin:
    """Persist and reopen DNA assembly runs and their multi-parent provenance."""

    def registerAssemblyRun(
        self: ProjectStoreProtocol,
        result: AssemblyRun,
        name: str,
        *,
        requestId: str | None = None,
        certification: CertifiedAssemblyRun | None = None,
        ancestors: tuple[RestrictionDigest | PcrRun | SavedDigestion, ...] = (),
        ancestorCaptures: tuple[tuple[SequenceImportResult, bool], ...] = (),
        ancestorCertifications: tuple[CertifiedPcrRun | CertifiedRestrictionRun, ...] = (),
        ancestorViews: tuple[tuple[str, GelViewSettings], ...] = (),
        ancestorAnnotations: tuple[AnnotationEvidence, ...] = (),
        directInputs: tuple[SequenceRevision, ...] = (),
        endModifications: tuple[EndModificationStep, ...] = (),
        timeout: float = 30.0,
    ) -> AssemblyRun:
        """Atomically commit a certified assembly run and its exact named product.

        Every pinned input revision (and its generating preparation run, if any) must
        already exist in the project with an identical snapshot, or be supplied via
        ``ancestors``, ``ancestorCaptures``, ``ancestorAnnotations``, ``directInputs``,
        or ``endModifications``. Each capture is paired with its independent-intake flag.
        All evidence is registered in the same transaction. The same ``requestId`` with
        the identical run and name returns the committed run.
        """
        certified = self._certifyAssemblyForSave(
            result, name, requestId=requestId, certification=certification,
        )
        preparedAncestors = self._prepareAssemblyAncestors(
            certified.result, ancestors, ancestorCaptures,
            annotations=ancestorAnnotations, directInputs=directInputs,
            endModifications=endModifications,
        )

        with self._write(timeout=timeout) as connection:
            existing = self._checkExistingAssembly(connection, certified, requestId=requestId)
            if existing is not None:
                return existing

            requireAssemblyReader(connection)
            self._storeAssemblyAncestors(
                connection,
                preparedAncestors,
                ancestorCaptures,
                certified.result,
                certifications=ancestorCertifications,
                views=ancestorViews,
                annotations=ancestorAnnotations,
                directInputs=directInputs,
                endModifications=endModifications,
            )
            self._verifyAssemblyPinnedInputs(connection, certified.result)
            return self._insertAssemblyRows(connection, certified, requestId=requestId)

    def getEndModificationStep(
        self: ProjectStoreProtocol, revisionId: str,
    ) -> tuple[SequenceRevision, str, int, int] | None:
        """Load the predecessor, modification kind, and retained bounds if stored."""
        with self._read() as connection:
            step = loadEndModificationStep(connection, revisionId)
            if step is None:
                return None
            return (
                self._loadRevision(connection, step[0]),
                str(step[1]),
                int(step[2]),
                int(step[3]),
            )

    def _certifyAssemblyForSave(
        self,
        result: AssemblyRun,
        name: str,
        *,
        requestId: str | None,
        certification: CertifiedAssemblyRun | None,
    ) -> _CertifiedAssemblySave:
        """Validate, certify or rebuild, and round-trip encode an assembly run before writing."""
        if not isinstance(result, AssemblyRun):
            raise ProjectError("Expected an AssemblyRun.")
        if type(name) is not str or not name.strip() or "\x00" in name:
            raise ProjectError("An assembled construct requires a nonblank name.")
        cleanName = name.strip()
        nameKey = cleanName.casefold()
        if requestId is not None:
            self._validateRequestId(requestId)
        if result.status != "completed" or result.product is None:
            raise ProjectError("Only completed assembly runs with an assembled product can be saved.")

        if certification is not None:
            if type(certification) is not CertifiedAssemblyRun or certification.result is not result:
                raise ProjectError("Assembly certification belongs to another result.")
            if result.product.name != cleanName:
                raise ProjectError("Assembly certification belongs to a differently named product.")
        else:
            try:
                verifyAssemblyRunEvidence(result, requireCompleted=True)
                if result.product.name != cleanName:
                    result = rebuildAssemblyRun(result, name=cleanName)
                    verifyAssemblyRunEvidence(result, requireCompleted=True)
            except (ValueError, TypeError) as error:
                raise ProjectError(f"Cannot certify assembly run: {error}") from error

        product = result.product
        assert product is not None
        expectedReference = OutputReference(result.operationId, result.outputKey)
        if product.outputReference != expectedReference or product.topology != result.plan.targetTopology:
            raise ProjectError("The assembled product must match the plan topology with its exact output reference.")

        try:
            payload = encodeAssemblyRun(result)
            encodedProduct = checkedEncoding(product)
            storedInputs = tuple(
                StoredAssemblyInput(
                    inputOrdinal=ordinal,
                    occurrenceId=spec.occurrenceId,
                    role=spec.role,
                    inputRevision=spec.inputRevision,
                    orientation=1 if spec.orientation == "forward" else -1,
                    preparationReference=spec.outputReference,
                )
                for ordinal, spec in enumerate(result.plan.occurrences, start=1)
            )
            decodeAssemblyRun(payload, storedInputs, ((result.outputKey, product),))
        except (ValueError, TypeError, AttributeError) as error:
            raise ProjectError(f"Invalid assembly run: {error}") from error

        runChecksum = payloadChecksum(payload)
        requestPayload = (
            encodeCanonicalJson({
                "capture": None,
                "name": cleanName,
                "revision": payloadChecksum(encodedProduct, encoding="utf-8"),
                "assembly_operation_id": result.operationId,
                "assembly_output_key": result.outputKey,
                "assembly_payload_sha256": runChecksum,
            })
            if requestId is not None
            else None
        )
        return _CertifiedAssemblySave(
            result=result,
            cleanName=cleanName,
            nameKey=nameKey,
            payload=payload,
            runChecksum=runChecksum,
            requestPayload=requestPayload,
        )

    def _checkExistingAssembly(
        self,
        connection: ProjectConnection,
        certified: _CertifiedAssemblySave,
        *,
        requestId: str | None,
    ) -> AssemblyRun | None:
        """Handle idempotent replays and detect conflicting operation or construct names."""
        result = certified.result
        product = result.product
        assert product is not None
        if requestId is not None:
            assert certified.requestPayload is not None
            previousId = self._checkRequest(connection, requestId, "save", certified.requestPayload)
            if previousId is not None:
                if previousId != product.revisionId:
                    raise ProjectError(
                        f"Request ID {requestId!r} already names a different revision."
                    )
                return self._loadAssemblyRun(connection, result.operationId)

        kind = operationKind(connection, result.operationId)
        if kind in ("restriction", "pcr"):
            raise ProjectError(f"Conflicting operation ID {result.operationId!r}.")
        if kind == "assembly":
            existingRow = connection.execute(
                "SELECT payload FROM assembly_runs WHERE operation_id = ?",
                (result.operationId,),
            ).fetchone()
            if existingRow is None or existingRow["payload"] != certified.payload:
                raise ProjectError(f"Conflicting assembly operation ID {result.operationId!r}.")
            namedRow = connection.execute(
                "SELECT record_id, revision_id, name FROM named_records WHERE record_id = ?",
                (product.recordId,),
            ).fetchone()
            if namedRow is None or tuple(namedRow) != (
                product.recordId, product.revisionId, certified.cleanName,
            ):
                raise ProjectError(f"Conflicting named assembly product for {result.operationId!r}.")
            if requestId is not None:
                assert certified.requestPayload is not None
                self._recordRequest(
                    connection, requestId, "save", certified.requestPayload, product.revisionId,
                )
            return self._loadAssemblyRun(connection, result.operationId)

        existingName = connection.execute(
            "SELECT record_id, revision_id, name FROM named_records WHERE name_key = ?",
            (certified.nameKey,),
        ).fetchone()
        if existingName is not None:
            raise ProjectError(f"Saved name {certified.cleanName!r} is already in use.")
        if connection.execute(
            "SELECT 1 FROM named_records WHERE record_id = ?", (product.recordId,),
        ).fetchone() is not None:
            raise ProjectError(f"Record ID {product.recordId!r} already has a named revision.")
        return None

    def _verifyAssemblyPinnedInputs(
        self,
        connection: ProjectConnection,
        result: AssemblyRun,
    ) -> None:
        """Verify every pinned assembly input revision and generating run in the project."""
        for spec in result.plan.occurrences:
            try:
                stored = self._loadRevision(connection, spec.inputRevision.revisionId)
            except KeyError as error:
                raise ProjectError(
                    f"Pinned assembly input revision {spec.inputRevision.revisionId!r} "
                    "is not stored in the project."
                ) from error
            if not sameRevisionSnapshot(stored, spec.inputRevision):
                raise ProjectError(
                    f"Pinned assembly input revision {spec.inputRevision.revisionId!r} "
                    "differs from its stored snapshot."
                )
            if spec.outputReference != spec.inputRevision.outputReference:
                raise ProjectError(
                    f"Pinned assembly occurrence {spec.occurrenceId!r} conflicts with its "
                    "input output reference."
                )
            self._verifyRunInput(connection, self._assemblyInputBase(connection, stored))

    def _insertAssemblyRows(
        self,
        connection: ProjectConnection,
        certified: _CertifiedAssemblySave,
        *,
        requestId: str | None,
    ) -> AssemblyRun:
        """Insert the assembly product, named construct, run, input, and output rows."""
        result = certified.result
        product = result.product
        assert product is not None
        closesGap = self._hasAncestryGap(connection, result.operationId)
        existingRecord = firstRecordRevision(connection, product.recordId)
        if existingRecord is None:
            self._storeRevision(connection, product, isOperationOutput=True)
            connection.execute(
                "INSERT INTO restriction_origins VALUES (?, ?, ?, 0)",
                (product.recordId, result.operationId, result.outputKey),
            )
        else:
            origin = loadOutputOrigin(connection, product.recordId)
            if (
                origin is None
                or not origin["was_gap"]
                or (origin["operation_id"], origin["output_key"])
                != (result.operationId, result.outputKey)
                or renamedRevisionPayload(existingRecord) != renamedRevisionPayload(product)
            ):
                raise ProjectError(f"Conflicting output record ID {product.recordId!r}.")
            self._storeRevision(connection, product, isPortableEvidence=True)

        connection.execute(
            "INSERT INTO named_records VALUES (?, ?, ?, ?)",
            (product.recordId, product.revisionId, certified.cleanName, certified.nameKey),
        )
        connection.execute(
            "INSERT INTO assembly_runs VALUES (?, ?, ?)",
            (result.operationId, certified.payload, certified.runChecksum),
        )
        for ordinal, spec in enumerate(result.plan.occurrences, start=1):
            orientationInt = 1 if spec.orientation == "forward" else -1
            prepOp = spec.outputReference.operationId if spec.outputReference is not None else None
            prepKey = spec.outputReference.outputKey if spec.outputReference is not None else None
            connection.execute(
                "INSERT INTO assembly_inputs VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                (
                    result.operationId,
                    ordinal,
                    spec.occurrenceId,
                    spec.role,
                    spec.inputRevision.revisionId,
                    orientationInt,
                    prepOp,
                    prepKey,
                ),
            )
        connection.execute(
            "INSERT INTO assembly_outputs VALUES (?, ?, ?, ?)",
            (result.operationId, result.outputKey, product.revisionId, 1),
        )
        if requestId is not None:
            assert certified.requestPayload is not None
            self._recordRequest(
                connection, requestId, "save", certified.requestPayload, product.revisionId,
            )

        retained = self._loadAssemblyRun(connection, result.operationId)
        if closesGap:
            self._closeAncestryGap(connection, result.operationId)
        return retained

    def _prepareAssemblyAncestors(
        self,
        result: AssemblyRun,
        ancestors: tuple[RestrictionDigest | PcrRun | SavedDigestion, ...],
        captures: tuple[tuple[SequenceImportResult, bool], ...],
        *,
        annotations: tuple[AnnotationEvidence, ...] = (),
        directInputs: tuple[SequenceRevision, ...] = (),
        endModifications: tuple[EndModificationStep, ...] = (),
    ) -> tuple[RestrictionDigest | PcrRun | SavedDigestion, ...]:
        """Validate and topologically order staged multi-parent ancestor runs."""
        inputIds = {spec.inputRevision.revisionId for spec in result.plan.occurrences}
        endModByChild: dict[str, EndModificationStep] = {}
        endModParents: set[str] = set()
        for step in endModifications:
            if not isinstance(step, EndModificationStep):
                raise ProjectError("End-modification steps must be EndModificationStep entries.")
            if (
                step.kind not in ("CIP", "PNK", "Blunt")
                or step.child.outputReference is not None
                or not 0 <= step.retainedStart < step.retainedEnd <= len(step.parent)
                or step.retainedEnd - step.retainedStart != len(step.child)
                or step.child.sequence != step.parent.sequence[step.retainedStart:step.retainedEnd]
            ):
                raise ProjectError(f"Invalid end-modification step for revision {step.child.revisionId!r}.")
            prior = endModByChild.get(step.child.revisionId)
            if prior is not None:
                if (
                    not sameRevisionSnapshot(prior.child, step.child)
                    or not sameRevisionSnapshot(prior.parent, step.parent)
                    or (prior.kind, prior.retainedStart, prior.retainedEnd)
                    != (step.kind, step.retainedStart, step.retainedEnd)
                ):
                    raise ProjectError(f"Conflicting end-modification steps for {step.child.revisionId!r}.")
            else:
                endModByChild[step.child.revisionId] = step
            endModParents.add(step.parent.revisionId)

        allowedDirectIds = inputIds | endModParents
        for rev in directInputs:
            if not isinstance(rev, SequenceRevision):
                raise ProjectError("Direct assembly inputs must be SequenceRevision snapshots.")
            if (
                rev.outputReference is not None
                or rev.sourceArtifactId is not None
                or rev.revisionId not in allowedDirectIds
            ):
                raise ProjectError(
                    "Direct assembly inputs must be unanchored revisions used by the assembly plan."
                )

        bases: dict[str, SequenceRevision] = {}
        for evidence in annotations:
            if not evidence.history:
                raise ProjectError("Annotation evidence does not match the requested revision.")
            self._validateAnnotationEvidence(evidence, evidence.history[-1])
            bases[evidence.history[-1].revisionId] = evidence.history[0]

        def peelInputBase(rev: SequenceRevision) -> SequenceRevision:
            seen: set[str] = set()
            while rev.revisionId not in seen:
                seen.add(rev.revisionId)
                if rev.revisionId in endModByChild:
                    rev = endModByChild[rev.revisionId].parent
                elif rev.revisionId in bases:
                    rev = bases[rev.revisionId]
                else:
                    return rev
            raise ProjectError(f"Circular staged ancestry at revision {rev.revisionId!r}.")

        normalized, byOpId, opParents, snapshots = indexAncestorGraph(
            ancestors, bases, checkDigestion=self._checkedDigestion,
        )
        inputBases = (peelInputBase(spec.inputRevision) for spec in result.plan.occurrences)
        entryOperationIds = [
            base.outputReference.operationId
            for base in inputBases
            if base.outputReference is not None
        ]
        ordered = orderReachableAncestors(
            normalized,
            byOpId,
            opParents,
            entryOperationIds,
            unreachableMessage="Staged ancestors must belong to the assembly inputs' ancestry.",
            cycleMessage="Staged assembly ancestors form an ancestry cycle.",
        )

        matchTargets = [
            *(spec.inputRevision for spec in result.plan.occurrences),
            *snapshots,
            *bases.values(),
            *(step.parent for step in endModByChild.values()),
            *(step.child for step in endModByChild.values()),
        ]
        for capture, independent in captures:
            if type(independent) is not bool:
                raise TypeError("independent must be a boolean.")
            validateCapture(capture)
            if not anySnapshotMatchesCapture(capture, matchTargets, exactEncoding=True):
                raise ProjectError("No assembly ancestor input matches the supplied source capture.")

        return ordered

    def _assemblyAncestorCallbacks(self) -> AncestorStorageCallbacks:
        return buildAncestorCallbacks(self)

    def _storeAssemblyAncestors(
        self,
        connection: ProjectConnection,
        ancestors: tuple[RestrictionDigest | PcrRun | SavedDigestion, ...],
        captures: tuple[tuple[SequenceImportResult, bool], ...],
        result: AssemblyRun,
        *,
        certifications: tuple[CertifiedPcrRun | CertifiedRestrictionRun, ...] = (),
        views: tuple[tuple[str, GelViewSettings], ...] = (),
        annotations: tuple[AnnotationEvidence, ...] = (),
        directInputs: tuple[SequenceRevision, ...] = (),
        endModifications: tuple[EndModificationStep, ...] = (),
    ) -> None:
        certified, stagedViews = validateStagedViewsAndCerts(
            ancestors,
            certifications,
            views,
            allowedCertTypes=(CertifiedPcrRun, CertifiedRestrictionRun),
            certError="Invalid ancestor certification.",
            viewError="Staged ancestor views require unique IDs of staged ancestor runs.",
        )

        stagingId = f"assembly-ancestor-{canonicalKey(result.operationId)}"
        for capture, independent in captures:
            known = self._findAnnotationIntake(connection, capture)
            hasDifferentOccurrence = (
                known is not None and known.source.artifactId != capture.source.artifactId
            )
            registered, isNew = self._registerCapture(
                connection, capture, independent=independent or hasDifferentOccurrence,
                preserveCaptureIdentity=True,
            )
            if registered.source.artifactId != capture.source.artifactId:
                raise ProjectError("The assembly ancestor input differs from the registered intake.")
            if isNew:
                self._preserveArtifact(
                    registered.source, registered.captureBytes, stagingId,
                    promotedPaths=connection.newManagedArtifacts,
                )

        callbacks = self._assemblyAncestorCallbacks()
        for item in ancestors:
            storeStagedRunItem(
                callbacks, connection, item, annotations, certified, stagedViews,
            )
        inputIds = {spec.inputRevision.revisionId for spec in result.plan.occurrences}
        neededRevIds = inputIds | {step.parent.revisionId for step in endModifications}
        for evidence in annotations:
            if evidence.history and evidence.history[-1].revisionId in neededRevIds:
                self._storeAnnotationEvidence(connection, evidence, stagingId)
        for rev in directInputs:
            if (
                rev.outputReference is None
                and rev.sourceArtifactId is None
                and rev.revisionId in neededRevIds
                and connection.execute(
                    "SELECT 1 FROM revisions WHERE revision_id = ?", (rev.revisionId,),
                ).fetchone() is None
            ):
                self._storeRevision(connection, rev, isPortableEvidence=True)

        if endModifications:
            connection.execute(END_MODIFICATION_SCHEMA)
            byChild = {step.child.revisionId: step for step in endModifications}
            orderedSteps: list[EndModificationStep] = []
            visited: set[str] = set()

            def _visitStep(step: EndModificationStep) -> None:
                if step.child.revisionId in visited:
                    return
                if step.parent.revisionId in byChild:
                    _visitStep(byChild[step.parent.revisionId])
                visited.add(step.child.revisionId)
                orderedSteps.append(step)

            for step in endModifications:
                _visitStep(step)

            for step in orderedSteps:
                if step.parent.outputReference is not None:
                    self._storeOutputAdoptionCandidate(connection, step.parent)
                elif (
                    connection.execute(
                        "SELECT 1 FROM revisions WHERE revision_id = ?", (step.parent.revisionId,),
                    ).fetchone() is None
                ):
                    self._storeRevision(connection, step.parent, isPortableEvidence=True)
                self._storeRevision(connection, step.child, isPortableEvidence=True)
                existing = loadEndModificationStep(connection, step.child.revisionId)
                expectedRow = (step.parent.revisionId, step.kind, step.retainedStart, step.retainedEnd)
                if existing is not None:
                    if tuple(existing) != expectedRow:
                        raise ProjectError(f"Conflicting end-modification ancestry for {step.child.revisionId!r}.")
                else:
                    connection.execute(
                        "INSERT INTO end_modification_steps VALUES (?, ?, ?, ?, ?)",
                        (step.child.revisionId, *expectedRow),
                    )

    def _assemblyInputBase(
        self, connection: sqlite3.Connection, revision: SequenceRevision,
    ) -> SequenceRevision:
        return _assemblyInputBase(
            connection, self.path, revision,
            snapgeneSources=self._snapgeneSources, snapgeneLock=self._snapgeneSourcesLock,
        )

    def _loadAssemblyRun(
        self,
        connection: sqlite3.Connection,
        operationId: str,
        *,
        verifyModel: bool = False,
    ) -> AssemblyRun:
        return loadAssemblyRun(
            connection, self.path, operationId,
            verifyModel=verifyModel,
            snapgeneSources=self._snapgeneSources,
            snapgeneLock=self._snapgeneSourcesLock,
        )

    def assemblyRun(self, operationId: str) -> AssemblyRun:
        """Reopen one recorded assembly run from its operation ID."""
        with self._read() as connection:
            return self._loadAssemblyRun(connection, operationId)

    def assemblyRunForOutput(self, revisionId: str) -> AssemblyRun | None:
        """Return the assembly run that produced this exact output revision, or None."""
        with self._read() as connection:
            if projectHeader(connection) < 12:
                return None
            row = connection.execute(
                "SELECT operation_id FROM assembly_outputs WHERE revision_id = ?",
                (revisionId,),
            ).fetchone()
            if row is None:
                return None
            return self._loadAssemblyRun(connection, row["operation_id"])

    def listAssemblyRuns(
        self, revisionId: str | None = None, *, includeOutput: bool = False,
    ) -> tuple[AssemblyRun, ...]:
        """List stored runs, optionally matching a pinned input or its exact output revision."""
        with self._read() as connection:
            if projectHeader(connection) < 12:
                return ()
            if revisionId is None:
                rows = connection.execute(
                    "SELECT operation_id FROM assembly_runs ORDER BY rowid DESC",
                )
            elif not includeOutput:
                rows = connection.execute(
                    "SELECT DISTINCT r.operation_id FROM assembly_runs r "
                    "JOIN assembly_inputs i USING (operation_id) "
                    "WHERE i.input_revision_id = ? ORDER BY r.rowid DESC",
                    (revisionId,),
                )
            else:
                rows = connection.execute(
                    "SELECT r.operation_id FROM assembly_runs r WHERE r.operation_id IN ("
                    "SELECT operation_id FROM assembly_inputs WHERE input_revision_id = ? "
                    "UNION "
                    "SELECT operation_id FROM assembly_outputs WHERE revision_id = ?"
                    ") ORDER BY r.rowid DESC",
                    (revisionId, revisionId),
                )
            return tuple(self._loadAssemblyRun(connection, row[0]) for row in rows)
