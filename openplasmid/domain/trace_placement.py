"""Reference coordinates for viewing an immutable measured chromatogram."""

from dataclasses import dataclass

from openplasmid.domain.chromatogram import ChromatogramTrace


@dataclass(frozen=True, slots=True)
class AlignedTracePlacement:
    """A measured trace oriented left to right in reference traversal order.

    Positions are zero-based and indexed by oriented base call. An insertion,
    clipped call or unplaced call has position None. Trim bounds are half-open
    indexes into the oriented trace and represent the retained quality interval.
    An ambiguous placement carries the original orientation and no coordinates.
    """

    trace: ChromatogramTrace
    strand: int
    referenceLength: int
    referencePositions: tuple[int | None, ...]
    trimmedStart: int
    trimmedEnd: int
    ambiguous: bool = False
    circular: bool = False

    def __post_init__(self) -> None:
        if not isinstance(self.trace, ChromatogramTrace):
            raise ValueError("A placement requires a measured chromatogram.")
        if type(self.strand) is not int or self.strand not in (1, -1):
            raise ValueError("A placement strand must be +1 or -1.")
        if type(self.referenceLength) is not int or self.referenceLength < 1:
            raise ValueError("A placement requires a positive reference length.")
        if type(self.ambiguous) is not bool or type(self.circular) is not bool:
            raise ValueError("Placement ambiguity and circular topology must be boolean.")
        length = len(self.trace.sequence)
        if type(self.referencePositions) is not tuple or len(self.referencePositions) != length:
            raise ValueError("A placement requires one reference position per oriented base call.")
        if (
            type(self.trimmedStart) is not int or type(self.trimmedEnd) is not int
            or not 0 <= self.trimmedStart <= self.trimmedEnd <= length
        ):
            raise ValueError("The trim interval must lie within the oriented base calls.")

        first = None
        previousOffset = -1
        for index, position in enumerate(self.referencePositions):
            if position is None:
                continue
            if type(position) is not int or not 0 <= position < self.referenceLength:
                raise ValueError("A mapped position must be a zero-based coordinate in the reference.")
            if not self.trimmedStart <= index < self.trimmedEnd:
                raise ValueError("Mapped positions must lie within the trim interval.")
            if first is None:
                first = position
            offset = position - first
            if self.circular:
                offset %= self.referenceLength
            if offset <= previousOffset:
                raise ValueError("Mapped positions must progress once through the reference.")
            previousOffset = offset

        if self.ambiguous and first is not None:
            raise ValueError("An ambiguous placement cannot contain mapped positions.")
        if first is None and self.strand != 1:
            raise ValueError("An unplaced trace must retain its acquisition orientation.")
