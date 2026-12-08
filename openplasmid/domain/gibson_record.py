"""User-documented provenance for a saved Gibson assembly product."""

from dataclasses import dataclass

from openplasmid.domain.validation import isValidIdentity


@dataclass(frozen=True, slots=True)
class GibsonRecord:
    """Identify a product revision and its reported backbone and inserts in order.

    When sources are available, the first parent is the reported backbone and
    each following parent is a reported insert. An empty tuple means the sources
    were not recorded.
    """

    revisionId: str
    parentRevisionIds: tuple[str, ...]

    def __post_init__(self) -> None:
        if not isValidIdentity(self.revisionId):
            raise ValueError("A Gibson record requires a product revision ID.")
        if type(self.parentRevisionIds) is not tuple or not all(
            isValidIdentity(parentId) for parentId in self.parentRevisionIds
        ):
            raise ValueError("Gibson parent revision IDs must be an ordered tuple of valid IDs.")
        if self.revisionId in self.parentRevisionIds:
            raise ValueError("A Gibson record cannot list its product as a parent.")
