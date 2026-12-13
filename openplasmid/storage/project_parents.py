"""Store user-reported parentage separately from immutable snapshots and computed operations."""

from collections.abc import Callable, Iterable
from contextlib import AbstractContextManager
from graphlib import CycleError, TopologicalSorter
import sqlite3

from openplasmid.domain.provenance import DeclaredParent
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.storage.project_core import ProjectError, projectHeader


def _namedLength(connection: sqlite3.Connection, revisionId: str, lengths: dict[str, int]) -> int:
    """Read the coordinates of the named snapshot without loading its annotations."""
    if revisionId not in lengths:
        row = connection.execute(
            "SELECT json_extract(payload, '$.revision_id'), length(json_extract(payload, '$.sequence')) "
            "FROM named_records JOIN revisions USING (revision_id) WHERE revision_id = ?",
            (revisionId,),
        ).fetchone()
        if row is None:
            raise KeyError(f"No named project revision {revisionId!r}.")
        if row[0] != revisionId or type(row[1]) is not int:
            raise ProjectError(f"Inconsistent stored revision {revisionId!r}.")
        lengths[revisionId] = row[1]
    return lengths[revisionId]


def _validateBounds(
    connection: sqlite3.Connection, childId: str, parents: tuple[DeclaredParent, ...],
    lengths: dict[str, int],
) -> None:
    childSize = _namedLength(connection, childId, lengths)
    for parent in parents:
        if parent.revisionId == childId:
            raise ProjectError("A revision cannot be its own reported parent.")
        parentSize = _namedLength(connection, parent.revisionId, lengths)
        if parent.sourceSpan is not None and (
            parent.sourceSpan[1] > parentSize or parent.productSpan[1] > childSize
        ):
            raise ProjectError("A reported interval lies outside its saved revision.")


def _readParents(connection: sqlite3.Connection, childId: str) -> tuple[DeclaredParent, ...]:
    rows = connection.execute(
        "SELECT ordinal, parent_revision_id, source_start, source_end, product_start, "
        "product_end, orientation FROM declared_parents WHERE child_revision_id = ? ORDER BY ordinal",
        (childId,),
    )
    parents = []
    for index, (ordinal, parentId, start, end, targetStart, targetEnd, orientation) in enumerate(rows):
        if index != ordinal:
            raise ProjectError(f"Invalid reported parent ordering on {childId!r}.")
        source = None if start is None and end is None else (start, end)
        product = None if targetStart is None and targetEnd is None else (targetStart, targetEnd)
        parents.append(DeclaredParent(parentId, source, product, orientation))
    return tuple(parents)


def _readParentGraph(
    connection: sqlite3.Connection, revisionIds: Iterable[str],
) -> dict[str, tuple[DeclaredParent, ...]]:
    graph = {}
    pending = list(revisionIds)
    seen = set()
    lengths = {}
    while pending:
        childId = pending.pop()
        if childId in seen:
            continue
        seen.add(childId)
        parents = _readParents(connection, childId)
        if parents:
            _validateBounds(connection, childId, parents, lengths)
            graph[childId] = parents
            pending.extend(parent.revisionId for parent in parents)
    dependencies = {child: tuple(parent.revisionId for parent in parents)
                    for child, parents in graph.items()}
    try:
        TopologicalSorter(dependencies).prepare()
    except CycleError as error:
        raise ProjectError("Reported parent links would form a cycle.") from error
    return graph


def _tableExists(connection: sqlite3.Connection, tableName: str) -> bool:
    return (
        connection.execute(
            "SELECT 1 FROM sqlite_schema WHERE type = 'table' AND name = ?",
            (tableName,),
        ).fetchone()
        is not None
    )


def verifyCrossTableLineageAcyclic(
    connection: sqlite3.Connection,
    *,
    errorMessage: str = "Parent lineage would form an ancestry cycle.",
) -> None:
    """Reject ancestry cycles across declared, Gibson, Golden Gate, and recorded operation tables."""
    edges: dict[str, list[str]] = {}

    def _addEdge(child: str, parent: str) -> None:
        edges.setdefault(child, []).append(parent)

    if _tableExists(connection, "golden_gate_record_parents"):
        for childId, parentId in connection.execute(
            "SELECT revision_id, parent_revision_id FROM golden_gate_record_parents"
        ):
            _addEdge(childId, parentId)
    if _tableExists(connection, "gibson_record_parents"):
        for childId, parentId in connection.execute(
            "SELECT revision_id, parent_revision_id FROM gibson_record_parents"
        ):
            _addEdge(childId, parentId)
    if _tableExists(connection, "declared_parents"):
        for childId, parentId in connection.execute(
            "SELECT child_revision_id, parent_revision_id FROM declared_parents"
        ):
            _addEdge(childId, parentId)
    if _tableExists(connection, "restriction_outputs") and _tableExists(connection, "restriction_runs"):
        for childId, parentId in connection.execute(
            "SELECT o.revision_id, r.template_revision_id FROM restriction_outputs o "
            "JOIN restriction_runs r USING (operation_id)"
        ):
            _addEdge(childId, parentId)
    if _tableExists(connection, "pcr_outputs") and _tableExists(connection, "pcr_runs"):
        for childId, parentId in connection.execute(
            "SELECT o.revision_id, r.template_revision_id FROM pcr_outputs o "
            "JOIN pcr_runs r USING (operation_id)"
        ):
            _addEdge(childId, parentId)
    if _tableExists(connection, "assembly_outputs") and _tableExists(connection, "assembly_inputs"):
        for childId, parentId in connection.execute(
            "SELECT o.revision_id, i.input_revision_id FROM assembly_outputs o "
            "JOIN assembly_inputs i USING (operation_id)"
        ):
            _addEdge(childId, parentId)
    if _tableExists(connection, "annotation_steps"):
        for childId, parentId in connection.execute(
            "SELECT child_revision_id, parent_revision_id FROM annotation_steps"
        ):
            _addEdge(childId, parentId)
    if _tableExists(connection, "end_modification_steps"):
        for childId, parentId in connection.execute(
            "SELECT child_revision_id, parent_revision_id FROM end_modification_steps"
        ):
            _addEdge(childId, parentId)

    try:
        TopologicalSorter(edges).prepare()
    except CycleError as error:
        raise ProjectError(errorMessage) from error


def verifyDeclaredParents(connection: sqlite3.Connection) -> None:
    """Check all reported links during project open and independent backup verification."""
    children = connection.execute("SELECT DISTINCT child_revision_id FROM declared_parents")
    _readParentGraph(connection, (row[0] for row in children))


def getDeclaredParents(
    openRead: Callable[[], AbstractContextManager[sqlite3.Connection]],
    childRevisionId: str,
) -> tuple[DeclaredParent, ...]:
    """Return direct reported parents in order. An unnamed child raises KeyError."""
    with openRead() as connection:
        parents = _readParents(connection, childRevisionId) if projectHeader(connection) >= 8 else ()
        _validateBounds(connection, childRevisionId, parents, {})
        return parents


def getDeclaredParentGraph(
    openRead: Callable[[], AbstractContextManager[sqlite3.Connection]],
    revisionIds: Iterable[str],
) -> dict[str, tuple[DeclaredParent, ...]]:
    """Read reachable reported links in one snapshot, skipping roots without declarations."""
    with openRead() as connection:
        return _readParentGraph(connection, revisionIds) if projectHeader(connection) >= 8 else {}


def resolveDeclaredParent(
    openRead: Callable[[], AbstractContextManager[sqlite3.Connection]],
    loadRevisionFn: Callable[[sqlite3.Connection, str], SequenceRevision],
    childRevisionId: str,
    index: int,
    *,
    expected: tuple[DeclaredParent, ...],
) -> SequenceRevision:
    """Confirm the reported occurrence and load its named revision in one read."""
    with openRead() as connection:
        parents = _readParents(connection, childRevisionId) if projectHeader(connection) >= 8 else ()
        _validateBounds(connection, childRevisionId, parents, {})
        if parents != expected or not 0 <= index < len(parents):
            raise ProjectError("Reported parents have changed. Reload before opening a parent.")
        return loadRevisionFn(connection, parents[index].revisionId)


def saveDeclaredParents(
    openWrite: Callable[..., AbstractContextManager[sqlite3.Connection]],
    childRevisionId: str,
    parents: tuple[DeclaredParent, ...],
    *,
    expected: tuple[DeclaredParent, ...],
    timeout: float = 30.0,
) -> None:
    """Replace the reported parents if the stored version matches the caller's version.

    Repeating an already committed change succeeds. Missing named snapshots
    raise KeyError. Stale edits, invalid mappings and cycles abort the transaction.
    """
    for entries in (parents, expected):
        if type(entries) is not tuple or any(type(entry) is not DeclaredParent for entry in entries):
            raise ProjectError("Reported parents must be an ordered tuple of DeclaredParent entries.")
    with openWrite(timeout=timeout) as connection:
        _validateBounds(connection, childRevisionId, parents, {})
        current = _readParents(connection, childRevisionId)
        if current == parents:
            # The write context may have staged a schema upgrade for this no-op.
            connection.rollback()
            return
        if current != expected:
            raise ProjectError("Reported parents have changed. Reopen them before saving.")
        connection.execute(
            "DELETE FROM declared_parents WHERE child_revision_id = ?", (childRevisionId,),
        )
        for index, parent in enumerate(parents):
            connection.execute(
                "INSERT INTO declared_parents VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                (childRevisionId, index, parent.revisionId, *(parent.sourceSpan or (None, None)),
                 *(parent.productSpan or (None, None)), parent.orientation),
            )
        _readParentGraph(connection, (childRevisionId,))
        verifyCrossTableLineageAcyclic(
            connection,
            errorMessage="Reported parent links would form an ancestry cycle.",
        )
