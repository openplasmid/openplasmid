"""Source evidence retained alongside one read's display placement."""

from dataclasses import dataclass
from hashlib import sha256
from pathlib import PurePath
from typing import Literal

from openplasmid.domain.trace_placement import AlignedTracePlacement


MAX_ATTACHED_TRACES = 32
MAX_TRACE_SOURCE_BYTES = 64 * 1024 * 1024
MAX_DECODED_TRACE_BYTES = 128 * 1024 * 1024


@dataclass(frozen=True, slots=True)
class TraceSource:
    filename: str
    formatName: Literal["abif", "snapgene"]
    raw: bytes
    digest: str
    traceIndex: int = 0

    def __post_init__(self) -> None:
        if (type(self.filename) is not str or not self.filename.strip()
                or any(char in self.filename for char in "\r\n\0")
                or self.formatName not in ("abif", "snapgene")
                or type(self.traceIndex) is not int or self.traceIndex < 0
                or self.formatName == "abif" and self.traceIndex != 0
                or type(self.raw) is not bytes or not 0 < len(self.raw) <= MAX_TRACE_SOURCE_BYTES
                or sha256(self.raw).hexdigest() != self.digest):
            raise ValueError("Invalid captured chromatogram source.")

    @property
    def key(self) -> tuple[str, int]:
        return self.digest, self.traceIndex


@dataclass(frozen=True, slots=True)
class TraceAttachment:
    source: TraceSource
    placement: AlignedTracePlacement
    sourcePath: PurePath | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.source, TraceSource) or not isinstance(self.placement, AlignedTracePlacement):
            raise ValueError("A trace attachment needs captured evidence and a placement.")
        if self.sourcePath is not None and (
            not isinstance(self.sourcePath, PurePath) or not self.sourcePath.is_absolute()
        ):
            raise ValueError("A trace source path must be absolute.")

    @property
    def decodedSize(self) -> int:
        """Budget channel bytes and the two indexed coordinate tuples for every call."""
        trace = self.placement.trace
        return 16 * trace.scanCount + 80 * len(trace.sequence)
