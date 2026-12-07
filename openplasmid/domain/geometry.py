"""Pure duplex geometry, strand span, and physical terminus models."""

from dataclasses import dataclass
from typing import Literal

from Bio.Seq import reverse_complement


FragmentTopology = Literal["linear", "circular"]
EndKind = Literal["unknown", "blunt", "5-prime-overhang", "3-prime-overhang"]
FivePrimeChemistry = Literal["unknown", "phosphate", "hydroxyl"]
ThreePrimeChemistry = Literal["unknown", "hydroxyl"]


class UnsupportedFragmentGeometry(ValueError):
    """The proposed strand cuts cannot be represented as complementary duplexes."""


@dataclass(frozen=True, slots=True)
class FragmentSpan:
    """A nonempty, zero-based half-open nucleotide or alignment interval."""

    start: int
    end: int

    def __post_init__(self) -> None:
        if (type(self.start) is not int or type(self.end) is not int
                or not 0 <= self.start < self.end):
            raise ValueError("A fragment span requires nonnegative, increasing integer boundaries.")

    def __len__(self) -> int:
        return self.end - self.start


@dataclass(frozen=True, slots=True)
class FragmentEnd:
    """A terminus with a physical overhang in its own strand's 5′→3′ order."""

    kind: EndKind
    overhangSequence: str = ""
    protrudingStrand: int | None = None
    fivePrimeChemistry: FivePrimeChemistry = "unknown"
    threePrimeChemistry: ThreePrimeChemistry = "unknown"

    def __post_init__(self) -> None:
        if self.kind not in ("unknown", "blunt", "5-prime-overhang", "3-prime-overhang"):
            raise ValueError("Unknown fragment end kind.")
        if type(self.overhangSequence) is not str:
            raise ValueError("An overhang sequence must be a string.")
        if self.kind in ("unknown", "blunt"):
            if self.overhangSequence or self.protrudingStrand is not None:
                raise ValueError("A blunt or unknown end has no modeled protruding strand.")
        elif (
            not self.overhangSequence
            or type(self.protrudingStrand) is not int
            or self.protrudingStrand not in (1, -1)
        ):
            raise ValueError("A sticky end requires physical bases and a strand of +1 or -1.")
        if self.fivePrimeChemistry not in ("unknown", "phosphate", "hydroxyl"):
            raise ValueError("Unsupported 5′ end chemistry.")
        if self.threePrimeChemistry not in ("unknown", "hydroxyl"):
            raise ValueError("Unsupported 3′ end chemistry.")


def endForSpans(
    sequence: str, forward: FragmentSpan, reverse: FragmentSpan, *, isLeft: bool,
) -> FragmentEnd:
    """Compute physical overhang and idealized 5′-phosphate / 3′-hydroxyl chemistry from strand spans."""
    forwardBoundary, reverseBoundary = (
        (forward.start, reverse.start) if isLeft else (forward.end, reverse.end)
    )
    if forwardBoundary == reverseBoundary:
        return FragmentEnd("blunt", fivePrimeChemistry="phosphate", threePrimeChemistry="hydroxyl")
    lower, upper = sorted((forwardBoundary, reverseBoundary))
    protrudingStrand = 1 if (forwardBoundary < reverseBoundary) == isLeft else -1
    kind: EndKind = "5-prime-overhang" if (protrudingStrand == 1) == isLeft else "3-prime-overhang"
    bases = sequence[lower:upper]
    if protrudingStrand == -1:
        bases = reverse_complement(bases)
    return FragmentEnd(kind, bases, protrudingStrand, "phosphate", "hydroxyl")


@dataclass(frozen=True, slots=True)
class DuplexGeometry:
    """Occupancy in a full forward-oriented aligned reference.

    Each strand is contiguous and their intersection must contain paired bases.
    End values describe linear termini. A circular geometry has no termini.
    """

    forwardSpan: FragmentSpan
    reverseSpan: FragmentSpan
    leftEnd: FragmentEnd | None
    rightEnd: FragmentEnd | None

    def __post_init__(self) -> None:
        if not all(isinstance(span, FragmentSpan) for span in (self.forwardSpan, self.reverseSpan)):
            raise ValueError("Duplex geometry requires a span for each physical strand.")
        if min(self.forwardSpan.start, self.reverseSpan.start) != 0:
            raise ValueError("Duplex geometry starts at the first occupied reference column.")
        if max(self.forwardSpan.start, self.reverseSpan.start) >= min(
            self.forwardSpan.end, self.reverseSpan.end,
        ):
            raise ValueError("Duplex strands must share at least one paired reference column.")
        if any(end is not None and not isinstance(end, FragmentEnd)
               for end in (self.leftEnd, self.rightEnd)):
            raise ValueError("Each duplex terminus must be a fragment end.")

    @property
    def pairedSpan(self) -> FragmentSpan:
        """Return the intersection of the two physical strands in reference columns."""
        return FragmentSpan(
            max(self.forwardSpan.start, self.reverseSpan.start),
            min(self.forwardSpan.end, self.reverseSpan.end),
        )

    def validateAgainst(self, referenceSequence: str, topology: str | None) -> None:
        """Reject ends, topology or strand occupancy inconsistent with the reference."""
        if max(self.forwardSpan.end, self.reverseSpan.end) != len(referenceSequence):
            raise ValueError("Duplex geometry must cover the aligned reference exactly.")
        if topology == "circular":
            if (self.forwardSpan != self.reverseSpan or self.leftEnd is not None
                    or self.rightEnd is not None):
                raise ValueError("A circular duplex must be fully paired and have no termini.")
        elif topology == "linear":
            self._validateEnd(referenceSequence, self.leftEnd, isLeft=True)
            self._validateEnd(referenceSequence, self.rightEnd, isLeft=False)
        else:
            raise ValueError("Duplex geometry requires explicit linear or circular topology.")

    def _validateEnd(
        self, referenceSequence: str, end: FragmentEnd | None, *, isLeft: bool,
    ) -> None:
        if end is None:
            raise ValueError("A linear duplex requires both termini, including unknown ends.")
        expected = endForSpans(
            referenceSequence, self.forwardSpan, self.reverseSpan, isLeft=isLeft,
        )
        if end.kind == "unknown" and expected.kind == "blunt":
            return
        if (end.kind, end.overhangSequence, end.protrudingStrand) != (
            expected.kind, expected.overhangSequence, expected.protrudingStrand,
        ):
            raise ValueError("The end does not match the physical strand occupancy and bases.")
