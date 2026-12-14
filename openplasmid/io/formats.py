"""Read and write sequence files, dispatching across GenBank, SnapGene, FASTA, and text."""

from collections import Counter
from collections.abc import Callable, Iterable, Iterator
from contextlib import contextmanager
import errno
from io import StringIO
from pathlib import Path

import Bio  # Preserved for test seams patching openplasmid.io.formats.Bio.__version__.
from Bio import SeqIO
from Bio.Data.IUPACData import ambiguous_dna_letters, ambiguous_rna_letters
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.features import SNAPGENE_DIRECTION
from openplasmid.domain.provenance import SourceArtifact
from openplasmid.domain.sequence import MoleculeType, SequenceRevision
from openplasmid.io.abif import readAbifBytes
# Explicit aliases preserve the established public exchange API.
from openplasmid.io.atomic_io import (
    BIO_WARNING_LOCK as BIO_WARNING_LOCK,
    GENBANK_EXTENSIONS as GENBANK_EXTENSIONS,
    TEXT_EXTENSIONS as TEXT_EXTENSIONS,
    ExportDestinationChangedError as ExportDestinationChangedError,
    checkExportDestination as checkExportDestination,
    checkExportDestinationVersion as checkExportDestinationVersion,
    exportDestinationVersion as exportDestinationVersion,
    fileStatVersion as fileStatVersion,
    openRegularInput as openRegularInput,
    ABIF_EXTENSIONS, FASTA_EXTENSIONS, GENBANK_IMPORT_EXTENSIONS, MAX_FILE_BYTES, MAX_RECORDS,
    SNAPGENE_EXTENSIONS, SUPPORTED_SEQUENCE_FORMATS,
    ExportFormat, SequenceExportResult, SequenceFormat, SequenceImportResult, StagedSequenceExport,
    captureBoundedFile, captureSourcePaths, decodeFormatText, publishStagedExport,
    resolveExportDestination, resolveExportFormat,
    singleStagedRecord, stageSequenceExport, validateRecordLimit,
)
from openplasmid.io.file_sync import syncDescriptor, syncDirectory
from openplasmid.io.genbank import (
    buildGenbankExchangeRecord, readGenbank as readGenbank, readGenbankBytes,
    validateStagedGenbank, writeGenbankRecord,
)
from openplasmid.io.snapgene import (
    expectedSnapgeneFeatureDirections,
    expectedSnapgeneFeatureSpans,
    missingLiteralAngleBracketTokens,
    readSnapgene as readSnapgene,
    readSnapgeneRecord1,
    snapgeneHtmlStrippedTextWarnings,
    writeSnapgeneRecord,
)
from openplasmid.io.text_intake import (
    PlainTextSource, TextNormalization, capturePastedText as capturePastedText, detectSequenceFormat,
    readPastedText as readPastedText, readText as readText, readTextBytes, requireTextSource,
)


_FASTA_MOLECULE_HINTS: dict[str, MoleculeType] = {".faa": "protein", ".frn": "RNA"}
_NONFATAL_DIR_SYNC_ERRNOS = frozenset((
    errno.EACCES,
    errno.EPERM,
    errno.EROFS,
    errno.EINVAL,
    errno.EBADF,
))

# Test mock seam retained on openplasmid.io.formats.
_readGenbankBytes = readGenbankBytes


def _validateFastaStructure(
    text: str,
    maxRecords: int,
    *,
    stripWhitespace: bool = False,
    allowComments: bool = False,
    stripGaps: bool = False,
) -> tuple[tuple[str, ...], str, tuple[str, ...]]:
    """Check plain FASTA framing before a permissive parser can discard content."""
    headers: list[str] = []
    normalizedLines: list[str] = []
    hasSequence = False
    trimmedTrailing = False
    strippedWhitespace = False
    ignoredComments = False
    strippedGaps = False
    for lineNumber, rawLine in enumerate(StringIO(text, newline=None), start=1):
        line = rawLine.removesuffix("\n")
        if not line.strip():
            continue
        if allowComments and line.lstrip(" \t").startswith(";"):
            ignoredComments = True
            continue
        if line.startswith(">"):
            if headers and not hasSequence:
                raise ValueError(f"Empty FASTA record {len(headers)} before line {lineNumber}.")
            ordinal = len(headers) + 1
            if ordinal > maxRecords:
                raise ValueError(f"FASTA record {ordinal} exceeds the limit of {maxRecords} records.")
            if not line[1:].strip():
                raise ValueError(f"Blank FASTA record {ordinal} header at line {lineNumber}.")
            if "\x00" in line:
                raise ValueError(f"FASTA record {ordinal} header contains a NUL at line {lineNumber}.")
            headers.append(line[1:])
            normalizedLines.append(line)
            hasSequence = False
        else:
            if not headers:
                raise ValueError(f"Expected a FASTA header starting with > at line {lineNumber}.")
            cleaned = line.rstrip(" \t")
            if len(cleaned) != len(line):
                trimmedTrailing = True
            if any(character.isspace() for character in cleaned):
                if not stripWhitespace:
                    raise ValueError(
                        f"FASTA record {len(headers)} has whitespace inside sequence line {lineNumber}."
                    )
                cleaned = "".join(cleaned.split())
                strippedWhitespace = True
            if "-" in cleaned:
                if not stripGaps:
                    raise ValueError(
                        f"FASTA record {len(headers)} has an invalid sequence line at line {lineNumber}."
                    )
                cleaned = cleaned.replace("-", "")
                strippedGaps = True
            if not cleaned.isascii() or not all(
                character.isalpha() or character == "*" for character in cleaned
            ):
                raise ValueError(
                    f"FASTA record {len(headers)} has an invalid sequence line at line {lineNumber}."
                )
            if cleaned:
                normalizedLines.append(cleaned)
                hasSequence = True
    if not headers:
        raise ValueError("The file contains no FASTA records.")
    if not hasSequence:
        raise ValueError(f"The final FASTA record {len(headers)} has no sequence.")
    warnings: list[str] = []
    if trimmedTrailing:
        warnings.append("Trimmed trailing whitespace from FASTA sequence line(s).")
    if strippedWhitespace:
        warnings.append("Stripped whitespace from FASTA sequence line(s).")
    if ignoredComments:
        warnings.append("Ignored ';' comment line(s) in FASTA input.")
    if strippedGaps:
        warnings.append("Stripped '-' alignment gap character(s) from FASTA sequence(s).")
    normalizedText = "\n".join(normalizedLines) + "\n"
    return tuple(headers), normalizedText, tuple(warnings)


def _inferFastaMoleculeType(sequence: str) -> MoleculeType:
    """Choose a display interpretation; nucleotide-compatible letters remain ambiguous."""
    symbols = set(sequence.upper())
    if symbols.issubset(ambiguous_dna_letters):
        return "DNA"
    if symbols.issubset(ambiguous_rna_letters):
        return "RNA"
    if symbols.issubset(ambiguous_dna_letters + ambiguous_rna_letters):
        raise ValueError(
            "Cannot infer a molecule type for nucleotide-only FASTA containing both T and U."
        )
    return "protein"


def readFastaBytes(
    sourcePath: Path, resolvedPath: Path, raw: bytes, moleculeType: MoleculeType | None,
    maxRecords: int = MAX_RECORDS,
    *,
    stripWhitespace: bool = False,
    allowComments: bool = False,
    stripGaps: bool = False,
) -> SequenceImportResult:
    """Parse the already captured source bytes without reopening the file."""
    validateRecordLimit(maxRecords)
    text = decodeFormatText(raw, "plain FASTA")
    headers, normalizedText, structureWarnings = _validateFastaStructure(
        text,
        maxRecords,
        stripWhitespace=stripWhitespace,
        allowComments=allowComments,
        stripGaps=stripGaps,
    )
    source = SourceArtifact.fromCapture(sourcePath.name, raw)
    suffix = sourcePath.suffix.lower()
    hintedType = _FASTA_MOLECULE_HINTS.get(suffix)
    records = []
    suspectProteinWarnings: list[str] = []
    for index, record in enumerate(SeqIO.parse(StringIO(normalizedText, newline=None), "fasta")):
        if index >= len(headers):
            raise ValueError("The FASTA parser changed the validated record count.")
        # SeqIO trims trailing header whitespace; the captured header is authoritative here.
        record.description = headers[index]
        seqUpper = str(record.seq).upper()
        try:
            recordType = moleculeType or hintedType or _inferFastaMoleculeType(seqUpper)
            if moleculeType is None and suffix == ".fna" and recordType == "protein":
                bad = sorted(
                    set(seqUpper) - set(ambiguous_dna_letters) - set(ambiguous_rna_letters)
                )
                raise ValueError(
                    f"'.fna' files require DNA or RNA sequences; found non-nucleotide symbols: {bad!r}."
                )
            records.append(SequenceRevision.fromSeqRecord(
                record, moleculeType=recordType, sourceArtifactId=source.artifactId,
                sourceOrdinal=index + 1, sourcePath=resolvedPath, sourceFormat="fasta",
            ))
        except ValueError as error:
            raise ValueError(f"FASTA record {index + 1}: {error}") from error
        if (
            moleculeType is None
            and hintedType is None
            and recordType == "protein"
            and len(seqUpper) >= 20
        ):
            isRnaLike = "U" in seqUpper and "T" not in seqUpper
            definiteSet = "ACGU" if isRnaLike else "ACGT"
            definiteCount = sum(1 for ch in seqUpper if ch in definiteSet)
            if definiteCount / len(seqUpper) >= 0.85:
                bad = sorted(
                    set(seqUpper) - set(ambiguous_dna_letters) - set(ambiguous_rna_letters)
                )
                pct = round(100 * definiteCount / len(seqUpper))
                nucLabel = "U" if isRnaLike else "T"
                suspectProteinWarnings.append(
                    f"FASTA record {index + 1} was inferred as protein due to non-nucleotide symbol(s) "
                    f"{bad!r} even though {pct}% of letters are A/C/G/{nucLabel}; "
                    "check for typos if this is a nucleotide sequence."
                )
    if len(records) != len(headers):
        raise ValueError("The FASTA parser did not preserve the validated record count.")
    hasNucleicRecords = any(record.moleculeType != "protein" for record in records)
    warnings = ["FASTA contains no structured features or construct history."]
    if moleculeType is None:
        if hintedType is not None:
            warnings.append(
                f"FASTA has no declared molecule type; {hintedType} was inferred "
                f"from the {suffix} filename hint."
            )
        else:
            warnings.append(
                "FASTA has no declared molecule type; types were inferred per record "
                "from sequence letters."
            )
            warnings.extend(suspectProteinWarnings)
        if hasNucleicRecords:
            warnings.append(
                "Nucleotide-compatible FASTA letters are ambiguous and may also represent proteins."
            )
    else:
        warnings.append(f"Caller-selected {moleculeType} interpretation applies to every FASTA record.")
    if hasNucleicRecords:
        warnings.append("Topology and single/duplex strand state remain unknown.")
    if any(count > 1 for count in Counter(record.sourceId for record in records).values()):
        warnings.append("Repeated external identifiers were kept as distinct internal records.")
    if suffix not in FASTA_EXTENSIONS:
        warnings.append("FASTA content was read from a nonstandard filename extension.")
    warnings.extend(structureWarnings)
    interpretation = "automatic" if moleculeType is None else f"chosen:{moleculeType}"
    return SequenceImportResult(
        tuple(records), source, resolvedPath, tuple(warnings), Bio.__version__, "fasta", raw,
        sourcePath, interpretation,
    )


def readFasta(
    path: str | Path, *, moleculeType: MoleculeType | None = None,
    maxBytes: int = MAX_FILE_BYTES, maxRecords: int = MAX_RECORDS,
    stripWhitespace: bool = False, allowComments: bool = False, stripGaps: bool = False,
) -> SequenceImportResult:
    """Read one or more plain, unaligned FASTA records through Biopython SeqIO.

    Args:
        path: UTF-8 FASTA file. Extensions are hints; content is validated.
        moleculeType: Optional DNA/RNA/protein interpretation for every record.
            Otherwise .faa hints protein and .frn hints RNA; generic FASTA records
            are inferred independently from their letters. DNA-compatible letters
            default to DNA, U without T indicates RNA, and other supported letters
            indicate protein. Nucleotide-compatible inferences remain ambiguous.

    Returns:
        Isolated snapshots, original bytes and SHA-256, and missing-metadata warnings.
        Full headers, record order and letter case are retained. The source file
        is not changed, archived or registered in a project database.

    Raises:
        OSError: The input cannot be read.
        ValueError: Encoding, FASTA structure or chosen alphabet is invalid,
            or automatic interpretation encounters nucleotide-only mixed T/U.
            Blank records, comments, aligned gaps and internal sequence-line
            whitespace are unsupported unless opted in. No partial result is
            returned on invalid input.
    """
    return readFastaBytes(
        *captureSourcePaths(path, maxBytes),
        moleculeType,
        maxRecords,
        stripWhitespace=stripWhitespace,
        allowComments=allowComments,
        stripGaps=stripGaps,
    )


def captureTextFile(
    path: Path, *, allowStructured: bool = False, moleculeType: MoleculeType | None = None,
    allowGenbankRecovery: bool = False,
) -> PlainTextSource | SequenceImportResult:
    """Read the input once and select its parser as the desktop Open action does."""
    sourcePath, resolvedPath, raw = captureSourcePaths(path, MAX_FILE_BYTES)
    detected = detectSequenceFormat(
        raw,
        literalProtein=not allowStructured and moleculeType in (None, "protein"),
        allowGenbankPreamble=allowGenbankRecovery,
    )
    if allowStructured and detected is not None:
        return _readStructuredBytes(
            sourcePath, resolvedPath, raw, detected, moleculeType, None, MAX_RECORDS,
            allowGenbankRecovery=allowGenbankRecovery,
        )
    requireTextSource(sourcePath, detected)
    return PlainTextSource(sourcePath, resolvedPath, raw)


def readSequence(
    path: str | Path, *, moleculeType: MoleculeType | None = None,
    formatName: SequenceFormat | None = None,
    confirmNormalization: Callable[[TextNormalization], bool] | None = None,
    maxBytes: int = MAX_FILE_BYTES, maxRecords: int = MAX_RECORDS,
    stripWhitespace: bool = False, allowComments: bool = False, stripGaps: bool = False,
    allowGenbankRecovery: bool = False,
) -> SequenceImportResult:
    """Open a sequence exchange file with one bounded byte capture.

    Args:
        path: Input filename. Content markers pick a structured parser, except a
            .dna suffix without a GenBank marker selects binary SnapGene.
        moleculeType: Explicit choice for text, or optional override for FASTA.
        formatName: Structured format hint when neither content nor .dna applies,
            or "text" to request literal text explicitly.
        confirmNormalization: Required to accept text with grouping or line breaks.
        maxBytes: Maximum source byte count, including metadata.
        maxRecords: Maximum number of records in the captured file.

    Returns:
        A validated batch and its exact captured bytes.

    Raises:
        OSError: The source cannot be read.
        ValueError: The input is unsupported, invalid or exceeds a limit.
    """
    if formatName is not None and formatName not in SUPPORTED_SEQUENCE_FORMATS:
        raise ValueError(f"Unsupported input format {formatName!r}.")
    validateRecordLimit(maxRecords)
    sourcePath, resolvedPath, raw = captureSourcePaths(path, maxBytes)
    if formatName == "text":
        return readTextBytes(sourcePath, resolvedPath, raw, moleculeType, confirmNormalization)
    return _readStructuredBytes(
        sourcePath, resolvedPath, raw,
        detectSequenceFormat(raw, allowGenbankPreamble=allowGenbankRecovery),
        moleculeType, formatName, maxRecords,
        stripWhitespace=stripWhitespace, allowComments=allowComments, stripGaps=stripGaps,
        allowGenbankRecovery=allowGenbankRecovery,
    )


def _readStructuredBytes(
    sourcePath: Path, resolvedPath: Path, raw: bytes, detected: SequenceFormat | None,
    moleculeType: MoleculeType | None, formatName: SequenceFormat | None, maxRecords: int,
    *, stripWhitespace: bool = False, allowComments: bool = False, stripGaps: bool = False,
    allowGenbankRecovery: bool = False,
) -> SequenceImportResult:
    suffix = sourcePath.suffix.lower()
    if detected == "abif" or detected is None and (suffix in ABIF_EXTENSIONS or formatName == "abif"):
        trace = readAbifBytes(raw)
        name = trace.sampleName or sourcePath.stem or "Chromatogram"
        source = SourceArtifact.fromCapture(sourcePath.name, raw)
        record = SeqRecord(Seq(trace.sequence), id=name, name=name, description="")
        revision = SequenceRevision.fromSeqRecord(
            record, moleculeType="DNA", sourceArtifactId=source.artifactId, sourceOrdinal=1,
            sourcePath=resolvedPath, sourceFormat="abif",
        )
        return SequenceImportResult(
            (revision,), source, resolvedPath, trace.warnings, Bio.__version__, "abif",
            raw, sourcePath, "declared", (trace,),
        )
    if detected == "genbank":
        return readGenbankBytes(
            sourcePath, resolvedPath, raw, maxRecords, allowRecovery=allowGenbankRecovery,
        )
    if detected == "snapgene" or (suffix in SNAPGENE_EXTENSIONS and formatName is None):
        return readSnapgeneRecord1(sourcePath, resolvedPath, raw)
    if detected == "fasta" or formatName == "fasta":
        return readFastaBytes(
            sourcePath, resolvedPath, raw, moleculeType, maxRecords,
            stripWhitespace=stripWhitespace, allowComments=allowComments, stripGaps=stripGaps,
        )
    if formatName == "genbank" or suffix in GENBANK_IMPORT_EXTENSIONS and formatName is None:
        return readGenbankBytes(
            sourcePath, resolvedPath, raw, maxRecords, allowRecovery=allowGenbankRecovery,
        )
    if formatName == "snapgene":
        return readSnapgeneRecord1(sourcePath, resolvedPath, raw)
    if suffix in FASTA_EXTENSIONS:
        return readFastaBytes(
            sourcePath, resolvedPath, raw, moleculeType, maxRecords,
            stripWhitespace=stripWhitespace, allowComments=allowComments, stripGaps=stripGaps,
        )
    raise ValueError(
        "No supported sequence format was detected. Headerless text requires explicit text intake "
        "and a molecule type."
    )


def _exportHeader(
    revision: SequenceRevision, header: str | None, *, includeDescription: bool = False,
) -> str:
    if header is None:
        originalHeader = (revision.sourceFormat == "fasta" and revision.name == revision.sourceId
                          and not revision.features)
        if originalHeader:
            header = revision.description
        elif includeDescription:
            desc = " ".join(revision.description.splitlines()).strip()
            header = f"{revision.name} {desc}" if desc and desc != revision.name else revision.name
        else:
            header = revision.name
    if (
        not isinstance(header, str) or not header.strip()
        or header.splitlines() != [header] or "\x00" in header
    ):
        raise ValueError("FASTA export requires a nonempty, single-line header.")
    return header


def _writeStagedSequence(
    stagedPath: Path, revision: SequenceRevision, formatName: ExportFormat, header: str | None,
    exchangeRecord: SeqRecord | None,
) -> tuple[str | None, tuple[str, ...]]:
    if formatName == "snapgene":
        with stagedPath.open("wb") as binHandle:
            emittedName, warnings = writeSnapgeneRecord(binHandle, revision)
            binHandle.flush()
            syncDescriptor(binHandle.fileno())
        return emittedName, warnings
    with stagedPath.open("w", encoding="utf-8", newline="\n") as handle:
        if formatName == "genbank":
            if exchangeRecord is None:
                raise ValueError("GenBank export requires a prepared exchange record.")
            try:
                emittedName, warnings = writeGenbankRecord(handle, revision, exchangeRecord)
            except (AttributeError, TypeError) as error:
                raise ValueError(f"GenBank metadata cannot be serialized: {error}") from error
        elif formatName == "fasta":
            emittedName = _exportHeader(revision, header)
            warnings = ()
            handle.write(f">{emittedName}\n")
            sequence = revision.sequence
            for offset in range(0, len(sequence), 60):
                handle.write(sequence[offset:offset + 60] + "\n")
        else:
            emittedName, warnings = None, ()
            handle.write(revision.sequence)
        handle.flush()
        syncDescriptor(handle.fileno())
    return emittedName, warnings


def _sequenceOnlyWarnings(
    revision: SequenceRevision, path: Path, formatName: ExportFormat,
) -> list[str]:
    label = "FASTA" if formatName == "fasta" else "Plain text"
    warnings = [
        f"{label} omits molecule declaration, topology, strand state, annotated features, "
        "publication references, record cross-references, complete primer records, "
        "physical ends and project history."
    ]
    if revision.methylation is not None and (
        revision.methylation.dam is not None
        or revision.methylation.dcm is not None
        or revision.methylation.cpg is not None
    ):
        warnings.append(f"{label} omits DNA methylation metadata (Dam, Dcm, CpG).")
    if formatName == "text":
        warnings.append("Plain text omits the record name and header.")
        return warnings
    try:
        inferredType = _FASTA_MOLECULE_HINTS.get(path.suffix.lower()) or _inferFastaMoleculeType(
            revision.sequence
        )
    except ValueError as error:
        warnings.append(f"Ordinary Open would reject this FASTA: {error}")
    else:
        if inferredType != revision.moleculeType:
            warnings.append(
                f"Ordinary Open would infer {inferredType} from this FASTA. "
                f"Use an explicit {revision.moleculeType} interpretation to recover the selected type."
            )
    return warnings


def _validateStagedExport(
    revision: SequenceRevision, destinationPath: Path, stagedPath: Path, raw: bytes,
    formatName: ExportFormat, emittedName: str | None, writerWarnings: tuple[str, ...],
    exchangeRecord: SeqRecord | None,
) -> SequenceExportResult:
    warnings = list(writerWarnings)
    details: list[str] = []
    if revision.duplexGeometry is not None:
        warnings.append(
            "Fragment export writes the full aligned reference in forward orientation, "
            "with coordinates on that reference. Strand spans, physical ends and terminal "
            "chemistry are omitted."
        )
    if formatName == "genbank":
        if exchangeRecord is None:
            raise ValueError("GenBank validation requires a prepared exchange record.")
        validateStagedGenbank(
            revision, stagedPath, raw, emittedName, warnings, details, exchangeRecord,
            readGenbankBytesFn=_readGenbankBytes,
        )
    elif formatName == "snapgene":
        result = readSnapgeneRecord1(destinationPath, stagedPath, raw)
        reopened = singleStagedRecord(result, "SnapGene")
        if reopened.sequence != revision.sequence:
            raise ValueError("Staged SnapGene export changed the stored sequence.")
        expectedTopology = "circular" if revision.topology == "circular" else "linear"
        if reopened.topology != expectedTopology:
            raise ValueError("Staged SnapGene export changed the record topology.")
        expectedFeatures = expectedSnapgeneFeatureSpans(revision)
        actualFeatures = [
            (feature.type, tuple((part.start, part.end) for part in feature.parts))
            for feature in reopened.features
        ]
        if len(reopened.features) != len(expectedFeatures) or actualFeatures != expectedFeatures:
            raise ValueError("Staged SnapGene export changed feature count or coordinates.")
        expectedDirs = expectedSnapgeneFeatureDirections(revision)
        actualDirs = [
            (
                feature.strand,
                next(iter(feature.qualifierValues(SNAPGENE_DIRECTION)), ""),
            )
            for feature in reopened.features
        ]
        if actualDirs != expectedDirs:
            raise ValueError("Staged SnapGene export changed feature directionality.")
        if reopened.methylation != revision.methylation and not any("methylation" in w.lower() for w in warnings):
            raise ValueError("Staged SnapGene export changed DNA methylation metadata without disclosure.")
        if missingLiteralAngleBracketTokens(revision.description, reopened.description):
            raise ValueError("Staged SnapGene export changed literal angle-bracket description text.")
        warnings.extend(snapgeneHtmlStrippedTextWarnings(revision, reopened))
    else:
        if formatName == "fasta":
            result = readFastaBytes(stagedPath, stagedPath, raw, revision.moleculeType)
            reopened = singleStagedRecord(result, "FASTA")
            if reopened.description != emittedName:
                raise ValueError("Staged FASTA export changed the requested header.")
        else:
            result = readTextBytes(stagedPath, stagedPath, raw, revision.moleculeType)
            if raw != revision.sequence.encode("ascii"):
                raise ValueError("Staged plain-text export must contain only the stored sequence.")
            reopened = singleStagedRecord(result, formatName)
        if reopened.sequence != revision.sequence:
            raise ValueError(f"Staged {formatName} export changed the stored sequence.")
        warnings.extend(_sequenceOnlyWarnings(revision, destinationPath, formatName))
    return SequenceExportResult(
        destinationPath, formatName, emittedName, tuple(warnings), tuple(details),
    )


def validateFastaSuffix(destinationPath: Path, moleculeType: MoleculeType) -> None:
    """Reject an alphabet-specific filename that conflicts with the exported rows."""
    suffix = destinationPath.suffix.lower()
    if suffix == ".fna" and moleculeType == "protein":
        raise ValueError(f"FASTA suffix {destinationPath.suffix!r} requires DNA or RNA.")
    hintedType = _FASTA_MOLECULE_HINTS.get(suffix)
    if hintedType is not None and hintedType != moleculeType:
        raise ValueError(f"FASTA suffix {destinationPath.suffix!r} requires {hintedType}.")


@contextmanager
def stageFormattedSequenceExport(
    revision: SequenceRevision,
    path: str | Path,
    *,
    formatName: ExportFormat | None = None,
    header: str | None = None,
    confirm: Callable[[SequenceExportResult], bool] | None = None,
    protectedPaths: Iterable[str | Path] = (),
    recoverCds: Callable[[SequenceRevision, SeqRecord], None] | None = None,
    omitUnstrandedFeatures: bool = False,
    includeDescription: bool = False,
) -> Iterator[StagedSequenceExport | None]:
    """Stage bytes for a file or project export, and ask for approval when required."""
    destinationPath = resolveExportDestination(path)
    selectedFormat = resolveExportFormat(destinationPath, formatName)
    if header is not None and selectedFormat != "fasta":
        raise ValueError("An explicit export header applies only to FASTA.")
    if selectedFormat in ("genbank", "snapgene") and revision.moleculeType != "DNA":
        label = "GenBank" if selectedFormat == "genbank" else "SnapGene"
        raise ValueError(f"{label} export requires a defined DNA revision.")
    validateFastaSuffix(destinationPath, revision.moleculeType)
    protected = tuple(Path(item) for item in protectedPaths)
    if revision.sourcePath is not None:
        protected += (Path(revision.sourcePath),)

    expected: SeqRecord | None = None
    strandWarnings: tuple[str, ...] = ()

    effectiveHeader = header
    if selectedFormat == "fasta" and header is None and includeDescription:
        effectiveHeader = _exportHeader(revision, None, includeDescription=True)

    def writeStaged(stagedPath: Path) -> tuple[str | None, tuple[str, ...]]:
        nonlocal expected, strandWarnings
        if selectedFormat == "genbank":
            expected, strandWarnings = buildGenbankExchangeRecord(
                revision, recoverCds, omitUnstrandedFeatures=omitUnstrandedFeatures,
            )
        return _writeStagedSequence(stagedPath, revision, selectedFormat, effectiveHeader, expected)

    def validateStaged(
        stagedPath: Path, raw: bytes, emittedName: str | None, writerWarnings: tuple[str, ...],
    ) -> SequenceExportResult:
        return _validateStagedExport(
            revision, destinationPath, stagedPath, raw, selectedFormat, emittedName,
            (*strandWarnings, *writerWarnings), expected,
        )

    with stageSequenceExport(
        destinationPath,
        protectedPaths=protected,
        confirm=confirm,
        writeStaged=writeStaged,
        validateStaged=validateStaged,
        captureFile=captureBoundedFile,
    ) as staged:
        yield staged


def writeSequence(
    revision: SequenceRevision,
    path: str | Path,
    *,
    formatName: ExportFormat | None = None,
    header: str | None = None,
    confirm: Callable[[SequenceExportResult], bool] | None = None,
    protectedPaths: Iterable[str | Path] = (),
    omitUnstrandedFeatures: bool = False,
    includeDescription: bool = False,
) -> SequenceExportResult | None:
    """Validate and publish one exchange file without mutating the input revision.

    The destination suffix selects GenBank, FASTA or text unless formatName is
    supplied, in which case they must agree. A supplied header applies to FASTA.
    The source path and any caller-supplied managed paths are protected from export.
    The confirmation callback sees the staged fidelity report. Returning False
    cancels and returns None. A callback is required when the report lists losses
    or serialization details. Cancellation and errors before replacement preserve
    prior destination bytes.
    For GenBank, omitUnstrandedFeatures lists each omitted feature in the report.
    """
    with stageFormattedSequenceExport(
        revision, path, formatName=formatName, header=header, confirm=confirm,
        protectedPaths=protectedPaths, omitUnstrandedFeatures=omitUnstrandedFeatures,
        includeDescription=includeDescription,
    ) as staged:
        if staged is None:
            return None
        destinationPath = staged.report.destinationPath
        publishStagedExport(staged.path, destinationPath, staged.destinationVersion)
        try:
            syncDirectory(destinationPath.parent)
        except OSError as error:
            if error.errno not in _NONFATAL_DIR_SYNC_ERRNOS:
                detail = error.strerror or str(error)
                message = (
                    f"Wrote {destinationPath}, but directory sync failed for "
                    f"{destinationPath.parent}: {detail}"
                )
                if error.errno is not None:
                    raise OSError(
                        error.errno,
                        message,
                        error.filename or str(destinationPath.parent),
                    ) from error
                raise OSError(message) from error
        return staged.report
