"""Measured Sanger calls and fluorescence in acquisition order."""

from collections.abc import Iterator
from dataclasses import dataclass, field
from itertools import pairwise
from struct import unpack_from
from typing import Literal

from openplasmid.domain.validation import DNA_ALPHABET


TraceOrigin = Literal["unknown", "measured", "synthetic_pileup"]
_VALID_TRACE_ORIGINS = frozenset(("unknown", "measured", "synthetic_pileup"))


@dataclass(frozen=True, slots=True)
class TraceChannelBuffers:
    """Four equal-length waveforms as little-endian signed 32-bit samples."""

    a: bytes
    c: bytes
    g: bytes
    t: bytes

    def __post_init__(self) -> None:
        buffers = (self.a, self.c, self.g, self.t)
        if any(type(buffer) is not bytes for buffer in buffers):
            raise ValueError("Trace channels must be immutable byte buffers.")
        size = len(self.a)
        if not size or size % 4 or any(len(buffer) != size for buffer in buffers):
            raise ValueError("Trace channels must have equal, nonzero counts of 32-bit samples.")

    @property
    def scanCount(self) -> int:
        return len(self.a) // 4


@dataclass(frozen=True, slots=True)
class ChromatogramTrace:
    """Keep measured calls, optional quality bytes and zero-based peak locations together."""

    sampleName: str
    sequence: str
    qualities: bytes
    peakLocations: tuple[int, ...]
    channels: TraceChannelBuffers
    warnings: tuple[str, ...] = ()
    origin: TraceOrigin = "unknown"
    callSourceTags: tuple[str, ...] = field(default=(), compare=False)

    def __post_init__(self) -> None:
        if (type(self.sampleName) is not str or not self.sampleName.strip()
                or self.sampleName.splitlines() != [self.sampleName] or "\x00" in self.sampleName):
            raise ValueError("A chromatogram requires a nonempty, single-line sample name.")
        if (type(self.sequence) is not str or not self.sequence or not self.sequence.isascii()
                or not DNA_ALPHABET.issuperset(self.sequence.upper())):
            raise ValueError("A chromatogram requires nonempty IUPAC DNA base calls.")
        if type(self.qualities) is not bytes or len(self.qualities) not in (0, len(self.sequence)):
            raise ValueError("Trace quality bytes must be absent or match the number of base calls.")
        if not isinstance(self.channels, TraceChannelBuffers):
            raise ValueError("A chromatogram requires four measured trace channels.")
        scanCount = self.channels.scanCount
        if (type(self.peakLocations) is not tuple or len(self.peakLocations) != len(self.sequence)
                or any(type(peak) is not int or not 0 <= peak < scanCount for peak in self.peakLocations)):
            raise ValueError("Each base call must have an integer peak location within the waveform.")
        if any(left >= right for left, right in pairwise(self.peakLocations)):
            raise ValueError("Trace peak locations must be strictly increasing.")
        if type(self.warnings) is not tuple or any(type(warning) is not str for warning in self.warnings):
            raise ValueError("Trace warnings must be an immutable tuple of strings.")
        if self.origin not in _VALID_TRACE_ORIGINS:
            raise ValueError(f"Unsupported chromatogram origin: {self.origin!r}.")
        if (
            type(self.callSourceTags) is not tuple
            or any(type(tag) is not str or not tag for tag in self.callSourceTags)
        ):
            raise ValueError("Trace callSourceTags must be an immutable tuple of tag names.")

    @property
    def scanCount(self) -> int:
        return self.channels.scanCount

    def _peakAmplitudes(self, *, halfWindow: int = 2) -> Iterator[tuple[int, int]]:
        if halfWindow < 0:
            raise ValueError("Half-window must be non-negative.")
        scanCount = self.scanCount
        buffers = (self.channels.a, self.channels.c, self.channels.g, self.channels.t)
        for peak in self.peakLocations:
            start = max(0, peak - halfWindow)
            stop = min(scanCount, peak + halfWindow + 1)
            fmt = f"<{stop - start}i"
            offset = start * 4
            amplitudes = sorted(
                (max(0, max(unpack_from(fmt, buffer, offset))) for buffer in buffers),
                reverse=True,
            )
            yield amplitudes[0], amplitudes[1]

    def peakSecondaryRatios(self, *, halfWindow: int = 2) -> tuple[float, ...]:
        """Return secondary/primary local channel peak ratios for each base call."""
        return tuple(
            secondary / primary if primary > 0 else 0.0
            for primary, secondary in self._peakAmplitudes(halfWindow=halfWindow)
        )

    def mixedPeakIndices(
        self, *, minRatio: float = 0.25, minPrimaryAmplitude: int = 50, halfWindow: int = 2,
    ) -> tuple[int, ...]:
        """Return 0-based call indices whose secondary/primary local peak ratio reaches minRatio."""
        return tuple(
            index
            for index, (primary, secondary) in enumerate(self._peakAmplitudes(halfWindow=halfWindow))
            if primary > 0 and primary >= minPrimaryAmplitude and (secondary / primary) >= minRatio
        )


@dataclass(frozen=True, slots=True)
class PileupBaseStats:
    """Per-base read pileup counts, strand depth, and calibrated Phred quality at one consensus locus."""

    position: int
    consensusBase: str
    countA: int
    countC: int
    countG: int
    countT: int
    countIns: int = 0
    countDel: int = 0
    forwardDepth: int = 0
    reverseDepth: int = 0
    phred: int = 40

    def __post_init__(self) -> None:
        if type(self.position) is not int or self.position < 0:
            raise ValueError("Pileup position must be a non-negative integer.")
        if type(self.consensusBase) is not str:
            raise ValueError(f"Unsupported consensus base: {self.consensusBase!r}.")
        base = self.consensusBase.upper()
        if base not in ("A", "C", "G", "T", "N"):
            raise ValueError(f"Unsupported consensus base: {self.consensusBase!r}.")
        object.__setattr__(self, "consensusBase", base)
        for fieldName in (
            "countA", "countC", "countG", "countT", "countIns", "countDel",
            "forwardDepth", "reverseDepth", "phred",
        ):
            value = getattr(self, fieldName)
            if type(value) is not int or value < 0:
                raise ValueError(f"Pileup {fieldName} must be a non-negative integer.")
        if self.phred > 93:
            raise ValueError("Pileup Phred quality must lie within 0–93.")

    @property
    def acgtTotal(self) -> int:
        return self.countA + self.countC + self.countG + self.countT

    @property
    def depth(self) -> int:
        return max(self.acgtTotal + self.countDel, self.forwardDepth + self.reverseDepth)

    @property
    def minorAlleleFraction(self) -> float:
        total = self.acgtTotal
        if total <= 0:
            return 0.0
        counts = sorted((self.countA, self.countC, self.countG, self.countT), reverse=True)
        return counts[1] / total

    @property
    def isMixedPeak(self) -> bool:
        return self.acgtTotal >= 4 and self.minorAlleleFraction >= 0.10

    @property
    def isStrandBiased(self) -> bool:
        total = self.forwardDepth + self.reverseDepth
        if total < 6:
            return False
        minor = min(self.forwardDepth, self.reverseDepth)
        return (minor / total) < 0.10
