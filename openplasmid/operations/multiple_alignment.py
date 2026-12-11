"""Run global multiple sequence alignments with Kalign and map columns to source coordinates."""

from collections.abc import Callable
from dataclasses import dataclass, field
from importlib.metadata import PackageNotFoundError, version
from itertools import combinations
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from openplasmid.domain.validation import DNA_ALPHABET, RNA_ALPHABET
from openplasmid.operations.alignment import (
    AlignmentCanceled, AlignmentInput,
    alignedFastaText, alignmentSourcePositions, rotateCircularQueryInput, runAlignmentWorker,
)
from openplasmid.runtime import isCompiledBundle


MAX_MULTIPLE_ALIGNMENT_ROWS = 9
MAX_MULTIPLE_ALIGNMENT_LENGTH = 20_000
MAX_MULTIPLE_ALIGNMENT_SYMBOLS = 80_000
MAX_MULTIPLE_ALIGNMENT_WORK = 2_000_000_000
MULTIPLE_ALIGNMENT_TIMEOUT_SECONDS = 30
_ALPHABETS = {
    "DNA": DNA_ALPHABET,
    "RNA": RNA_ALPHABET,
    "protein": frozenset("ACDEFGHIKLMNPQRSTVWYBZX*"),
}


def findKalignExecutable() -> Path | None:
    """Locate a bundled or system native Kalign executable (used on Windows where kalign-python is unavailable)."""
    if not isCompiledBundle():
        override = os.environ.get("OPENPLASMID_KALIGN_BIN", "").strip()
        if override:
            candidate = Path(override)
            if candidate.is_file():
                return candidate
    binaryName = "kalign.exe" if sys.platform == "win32" else "kalign"
    candidates = [
        Path(__file__).resolve().parents[1] / "data" / "bin" / binaryName,
    ]
    if isCompiledBundle():
        rawExecutable = Path(sys.executable)
        executablePath = rawExecutable.resolve() if rawExecutable.is_symlink() else rawExecutable
        candidates = [
            executablePath.with_name(binaryName),
            executablePath.parent.parent / binaryName,
            *candidates,
        ]
    else:
        candidates.append(
            Path(__file__).resolve().parents[2]
            / "software_distribution"
            / "windows"
            / "vendor"
            / "kalign-bin"
            / binaryName
        )
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    onPath = shutil.which(binaryName) or shutil.which("kalign")
    return Path(onPath) if onPath else None


def _engineVersion() -> str:
    try:
        installed = version("kalign-python")
    except PackageNotFoundError:
        installed = "native" if findKalignExecutable() is not None else "unavailable"
    return f"Kalign {installed} · fast preset · 1 thread"


def _rowId(row: int) -> str:
    return "ref" if row == 0 else f"query{row}"


def _validateInputs(inputs: tuple[AlignmentInput, ...]) -> None:
    if not 3 <= len(inputs) <= MAX_MULTIPLE_ALIGNMENT_ROWS:
        raise ValueError("Choose one reference and 2–8 queries for a shared-column alignment.")
    if any(not isinstance(source, AlignmentInput) for source in inputs):
        raise ValueError("Shared-column alignment requires revision-bound sequence inputs.")
    moleculeType = inputs[0].moleculeType
    if moleculeType not in _ALPHABETS or any(source.moleculeType != moleculeType for source in inputs):
        raise ValueError("Choose shared-column inputs of the same molecule type (DNA, RNA or protein).")
    for row, source in enumerate(inputs):
        if not 1 <= len(source) <= MAX_MULTIPLE_ALIGNMENT_LENGTH:
            raise ValueError(
                f"Each shared-column input must contain 1–{MAX_MULTIPLE_ALIGNMENT_LENGTH:,} symbols."
            )
        if len(source.selection) != len(source) or any(
            start < 0 or end > source.sourceLength for start, end in source.selection.segments
        ):
            raise ValueError(f"The source coordinates of {_rowId(row)} do not match its sequence.")
        unsupported = set(source.sequence) - _ALPHABETS[moleculeType]
        if unsupported:
            symbols = ", ".join(sorted(unsupported))
            raise ValueError(
                f"Shared-column {moleculeType} row {_rowId(row)} contains unsupported symbols ({symbols})."
            )
    if sum(map(len, inputs)) > MAX_MULTIPLE_ALIGNMENT_SYMBOLS:
        raise ValueError(f"Select at most {MAX_MULTIPLE_ALIGNMENT_SYMBOLS:,} symbols across all rows.")
    rawPairwiseWork = sum((len(left) + 1) * (len(right) + 1) for left, right in combinations(inputs, 2))
    work = min(rawPairwiseWork, (rawPairwiseWork * 4) // len(inputs))
    if work > MAX_MULTIPLE_ALIGNMENT_WORK:
        raise ValueError(
            f"These rows exceed the shared-column work limit of {MAX_MULTIPLE_ALIGNMENT_WORK:,} "
            "summed pairwise matrix cells. Choose shorter regions or fewer queries."
        )


@dataclass(frozen=True, slots=True)
class MultipleAlignmentResult:
    """The global alignment matrix and its mappings to the selected source revisions."""

    inputs: tuple[AlignmentInput, ...]
    alignedRows: tuple[str, ...]
    engineVersion: str = field(default_factory=_engineVersion)
    _positions: tuple[tuple[int | None, ...], ...] = field(init=False, repr=False)

    def __post_init__(self) -> None:
        if not self.inputs or len(self.alignedRows) != len(self.inputs):
            raise ValueError("The shared-column matrix has the wrong number of rows.")
        width = self.columnCount
        if not 0 < width <= sum(map(len, self.inputs)) or any(len(row) != width for row in self.alignedRows):
            raise ValueError("The shared-column matrix has invalid row widths.")
        positions = []
        for source, aligned in zip(self.inputs, self.alignedRows, strict=True):
            if aligned.replace("-", "") != source.sequence:
                raise ValueError("A shared-column row does not recover its original ungapped symbols.")
            offsets = iter(alignmentSourcePositions(source))
            positions.append(tuple(None if symbol == "-" else next(offsets) for symbol in aligned))
        if any(all(symbol == "-" for symbol in col) for col in zip(*self.alignedRows, strict=True)):
            raise ValueError("The shared-column matrix contains an all-gap column.")
        object.__setattr__(self, "_positions", tuple(positions))

    @property
    def columnCount(self) -> int:
        """Number of shared columns, including columns that contain gaps in some rows."""
        return len(self.alignedRows[0])

    def sourcePosition(self, row: int, column: int) -> int | None:
        """Return the zero-based original source position, or None at a gap."""
        if not 0 <= row < len(self.inputs) or not 0 <= column < self.columnCount:
            raise IndexError("Choose a cell in the shared-column alignment.")
        return self._positions[row][column]

    def rowId(self, row: int) -> str:
        """Stable identifier used by the table and the corresponding aligned FASTA record."""
        if not 0 <= row < len(self.inputs):
            raise IndexError("Choose a row in the shared-column alignment.")
        return _rowId(row)

    def fastaText(self) -> str:
        """Return wrapped aligned FASTA with row IDs and source revision and feature metadata."""
        return alignedFastaText(tuple(
            (self.rowId(index), row, symbols, (0, len(row)))
            for index, (row, symbols) in enumerate(zip(self.inputs, self.alignedRows, strict=True))
        ))


def _parseFastaRows(fastaText: str) -> list[list[str]]:
    """Parse aligned FASTA output from a native Kalign executable into [id, sequence] pairs."""
    rows: list[list[str]] = []
    currentId: str | None = None
    chunks: list[str] = []
    for rawLine in fastaText.splitlines():
        line = rawLine.strip()
        if not line:
            continue
        if line.startswith(">"):
            if currentId is not None:
                rows.append([currentId, "".join(chunks)])
            headerParts = line[1:].split()
            currentId = headerParts[0] if headerParts else ""
            chunks = []
        elif currentId is not None:
            chunks.append(line.upper())
    if currentId is not None:
        rows.append([currentId, "".join(chunks)])
    return rows


def _runKalignCli(executable: Path, filename: str, sequenceType: str) -> list[list[str]]:
    """Execute the native Apache-2.0 Kalign binary and return [id, sequence] pairs."""
    typeFlag = {"dna": "dna", "rna": "rna", "protein": "protein"}.get(sequenceType.lower(), "dna")
    inputPath = Path(filename)
    if inputPath.name.startswith("-") or inputPath.name != Path(inputPath.name).name:
        raise ValueError(f"Invalid Kalign input filename: {inputPath.name!r}")
    command = [
        str(executable),
        "-i", inputPath.name,
        "--type", typeFlag,
        "-n", "1",
        "--format", "fasta",
    ]
    runKwargs: dict[str, object] = {
        "cwd": str(inputPath.parent),
        "stdin": subprocess.DEVNULL,
        "capture_output": True,
        "text": True,
        "encoding": "utf-8",
        "errors": "replace",
        "timeout": MULTIPLE_ALIGNMENT_TIMEOUT_SECONDS,
    }
    if sys.platform == "win32" and hasattr(subprocess, "CREATE_NO_WINDOW"):
        runKwargs["creationflags"] = subprocess.CREATE_NO_WINDOW
    completed = subprocess.run(command, check=False, **runKwargs)
    if completed.returncode != 0:
        detail = (completed.stderr or completed.stdout or "").strip().splitlines()
        message = detail[-1] if detail else f"exit status {completed.returncode}"
        raise RuntimeError(f"Native Kalign executable failed: {message}")
    rows = _parseFastaRows(completed.stdout)
    if not rows:
        raise RuntimeError("Native Kalign executable returned empty FASTA output.")
    return rows


def runMultipleWorkerStdio() -> None:
    """Run the native extension or bundled Kalign binary in its worker process."""
    filename, sequenceType = json.load(sys.stdin)
    try:
        import kalign
    except ImportError as exc:
        executable = findKalignExecutable()
        if executable is None:
            raise RuntimeError(
                "Install kalign-python>=4.0.0,<5 or bundle the native Kalign 4 executable "
                "to enable shared-column alignment."
            ) from exc
        rows = _runKalignCli(executable, filename, sequenceType)
        json.dump(rows, sys.stdout)
        return
    matrix = kalign.align_from_file(filename, seq_type=sequenceType, mode="fast", n_threads=1)
    json.dump(
        [(name, sequence.upper()) for name, sequence in zip(matrix.names, matrix.sequences, strict=True)],
        sys.stdout,
    )


def alignMultiple(
    inputs: tuple[AlignmentInput, ...],
    isCanceled: Callable[[], bool] | None = None,
    *,
    circular: bool = False,
) -> MultipleAlignmentResult:
    """Align 3–9 oriented DNA, RNA or protein rows and map gaps and residues to original positions.

    Kalign uses its fast preset for the explicit alphabet and one thread. Each
    input and the sum of pairwise matrix sizes are bounded before launching.
    Cancellation raises AlignmentCanceled. An invalid selection raises
    ValueError. A failed engine or unverifiable matrix raises RuntimeError.
    """
    inputs = tuple(inputs)
    if isCanceled is not None and isCanceled():
        raise AlignmentCanceled()
    if type(circular) is not bool:
        raise ValueError("Circular alignment flag must be a boolean.")
    _validateInputs(inputs)
    if circular:
        referenceSequence = inputs[0].sequence
        inputs = (
            inputs[0],
            *(rotateCircularQueryInput(referenceSequence, source) for source in inputs[1:]),
        )
    # The file API returns native row names. They distinguish even identical input
    # sequences. The parent owns the temporary input and removes it after a child is killed.
    with TemporaryDirectory(
        prefix="openplasmid-kalign-",
        ignore_cleanup_errors=(sys.platform == "win32"),
    ) as directory:
        fastaPath = Path(directory) / "inputs.fa"
        # Kalign discards literal stops, so score them as unknown residues and
        # restore their exact positions after checking every returned row.
        engineSequences = tuple(source.sequence.replace("*", "X") for source in inputs)
        fastaPath.write_text("".join(
            f">{_rowId(row)}\n{sequence}\n" for row, sequence in enumerate(engineSequences)
        ), encoding="ascii")
        output = runAlignmentWorker(
            "shared-columns",
            (str(fastaPath), inputs[0].moleculeType.lower()), isCanceled,
            engineName="Kalign", timeoutSeconds=MULTIPLE_ALIGNMENT_TIMEOUT_SECONDS,
        )
    ids = tuple(_rowId(i) for i in range(len(inputs)))
    if not isinstance(output, list) or any(
        not isinstance(pair, list) or len(pair) != 2 or not all(isinstance(s, str) for s in pair)
        for pair in output
    ):
        raise RuntimeError("Kalign returned invalid row data.")
    byId = dict(output)
    if len(output) != len(inputs) or set(byId) != set(ids):
        raise RuntimeError("Kalign returned missing, duplicate or unknown row identifiers.")
    rows = tuple(byId[key] for key in ids)
    if any(row.replace("-", "") != sequence for row, sequence in zip(rows, engineSequences, strict=True)):
        raise RuntimeError("Kalign changed the original ungapped row symbols.")
    hasStops = any("*" in source.sequence for source in inputs)
    if hasStops:
        restored = []
        for row, source in zip(rows, inputs, strict=True):
            symbols = iter(source.sequence)
            restored.append("".join("-" if symbol == "-" else next(symbols) for symbol in row))
        rows = tuple(restored)
    engine = _engineVersion() + (" · stops scored as X" if hasStops else "")
    try:
        result = MultipleAlignmentResult(inputs, rows, engine)
    except ValueError as error:
        raise RuntimeError(f"Kalign returned an invalid alignment. {error}") from error
    if isCanceled is not None and isCanceled():
        raise AlignmentCanceled()
    return result
