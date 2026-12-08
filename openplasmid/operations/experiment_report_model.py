"""Immutable content shared by the report builders and print renderer."""

from dataclasses import asdict, dataclass, field
from datetime import UTC, datetime
from hashlib import sha256
from itertools import chain
import json
from math import isfinite


@dataclass(frozen=True, slots=True)
class ReportCard:
    title: str
    fields: tuple[tuple[str, str], ...]


@dataclass(frozen=True, slots=True)
class ReportText:
    title: str
    text: str


@dataclass(frozen=True, slots=True)
class ReportTable:
    title: str
    columns: tuple[str, ...]
    rows: tuple[tuple[str, ...], ...]
    widths: tuple[float, ...] = ()
    monoColumns: tuple[int, ...] = ()

    def __post_init__(self) -> None:
        if not self.columns or any(len(row) != len(self.columns) for row in self.rows):
            raise ValueError("A report table needs one cell per column in every row.")
        if self.widths and (len(self.widths) != len(self.columns)
                            or any(not isfinite(width) or width <= 0 for width in self.widths)):
            raise ValueError("Table widths must have a positive weight for each column.")
        if any(type(index) is not int or not 0 <= index < len(self.columns) for index in self.monoColumns):
            raise ValueError("A monospaced table column must have a valid column index.")


@dataclass(frozen=True, slots=True)
class ReportFigure:
    title: str
    svg: str
    caption: str = ""
    maxHeight: float = 260


ReportBlock = ReportCard | ReportText | ReportTable | ReportFigure


def _exportTime() -> str:
    return datetime.now(UTC).isoformat(timespec="seconds")


@dataclass(frozen=True, slots=True)
class ExperimentReport:
    category: str
    title: str
    subtitle: str
    blocks: tuple[ReportBlock, ...]
    exportedAt: str = field(default_factory=_exportTime)

    @property
    def contentDigest(self) -> str:
        """Identify the printable evidence independently of when the PDF was exported."""
        digest = sha256()
        for entry in chain((self.category, self.title, self.subtitle), map(asdict, self.blocks)):
            digest.update(json.dumps(entry, ensure_ascii=False, sort_keys=True).encode("utf-8"))
            digest.update(b"\x00")
        return digest.hexdigest()
