"""Validate, transform, and convert manually entered sequences into GenBank-backed records."""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timezone
from io import StringIO
from pathlib import Path
from typing import Literal

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.sequence import MoleculeType, SequenceRevision
from openplasmid.domain.validation import (
    DNA_ALPHABET,
    PROTEIN_ALPHABET,
    RNA_ALPHABET,
    SEQUENCE_ALPHABETS,
    sanitizeAsciiRecordIdentifier,
)
from openplasmid.io.genbank import readGenbankBytes, writeGenbankRecord
from openplasmid.io.text_intake import CLIPBOARD_INVISIBLE_SPACE_CHARS
from openplasmid.operations.conversion import complementBases, reverseComplementBases
from openplasmid.operations.plasmid_annotation import annotatePlasmid


ManualTopology = Literal["linear", "circular"]
ManualTransform = Literal[
    "none",
    "reverse_complement",
    "complement",
    "reverse",
    "transcribe",
    "back_transcribe",
]

MAX_MANUAL_SEQUENCE_LETTERS = 2_000_000

_DNA_DEFINITE = frozenset("ACGT")
_RNA_DEFINITE = frozenset("ACGU")
_NUCLEIC_AMBIGUOUS_NON_N = frozenset("RYSWKMBDHV")
_PROTEIN_ONLY_LETTERS = frozenset("EFILPQXZJO*")
_GENBANK_DATE_MONTHS = (
    "JAN", "FEB", "MAR", "APR", "MAY", "JUN",
    "JUL", "AUG", "SEP", "OCT", "NOV", "DEC",
)
_TRANSCRIBE_MAP = str.maketrans("Tt", "Uu")
_BACK_TRANSCRIBE_MAP = str.maketrans("Uu", "Tt")
_WHITESPACE_STRIP = str.maketrans("", "", " \t\r\n")
_INVISIBLE_SPACE_CHARS = (*CLIPBOARD_INVISIBLE_SPACE_CHARS, "\ufeff", "\v", "\f")
_INVISIBLE_SPACE_TABLE = str.maketrans("", "", "".join(_INVISIBLE_SPACE_CHARS))
_PROTEIN_RARE_NON_BLOSUM62 = frozenset("OUJ")


@dataclass(frozen=True, slots=True)
class ManualSequenceValidation:
    """Live validation, FASTA header detection, and mismatch guidance for manual entry."""

    cleanedSequence: str
    fastaHeaderName: str | None
    fastaHeaderDescription: str | None
    fastaRecordCount: int
    errors: tuple[str, ...]
    warnings: tuple[str, ...]
    notices: tuple[str, ...]
    invalidCharacters: tuple[str, ...]
    suggestedMoleculeType: MoleculeType | None
    canStripInvalid: bool

    @property
    def isValid(self) -> bool:
        return not self.errors and bool(self.cleanedSequence)


@dataclass(frozen=True, slots=True)
class ManualSequenceBuild:
    """Validated record, effective properties, and optional GenBank serialization bytes."""

    revision: SequenceRevision
    effectiveMoleculeType: MoleculeType
    effectiveTopology: ManualTopology
    genbankBytes: bytes | None
    locusName: str


def sanitizeGenbankLocusName(raw: str, fallback: str = "Manual_sequence") -> str:
    """Normalize a user-supplied name into a valid, single-token ASCII GenBank LOCUS identifier."""
    return sanitizeAsciiRecordIdentifier(raw, fallback, maxLength=64)


def sanitizeGenbankDescription(raw: str) -> str:
    """Collapse a user-supplied definition into a safe single-line ASCII string."""
    collapsed = " ".join((raw or "").replace("\x00", "").split())
    asciiOnly = collapsed.encode("ascii", errors="ignore").decode("ascii").strip()
    return asciiOnly[:240]


def allowedTransformsFor(moleculeType: MoleculeType) -> tuple[tuple[ManualTransform, str], ...]:
    """Return biologically valid sequence modification choices for the selected molecule type."""
    if moleculeType not in SEQUENCE_ALPHABETS:
        raise ValueError(f"Unsupported molecule type: {moleculeType!r}.")
    if moleculeType == "DNA":
        return (
            ("none", "None (keep as entered)"),
            ("reverse_complement", "Reverse complement (5′→3′)"),
            ("complement", "Complement (base-for-base)"),
            ("reverse", "Reverse (3′→5′)"),
            ("transcribe", "Transcribe to RNA (T → U)"),
        )
    if moleculeType == "RNA":
        return (
            ("none", "None (keep as entered)"),
            ("reverse_complement", "Reverse complement (5′→3′)"),
            ("complement", "Complement (base-for-base)"),
            ("reverse", "Reverse (3′→5′)"),
            ("back_transcribe", "Back-transcribe to DNA (U → T)"),
        )
    return (
        ("none", "None (keep as entered)"),
        ("reverse", "Reverse (C-term → N-term)"),
    )


def _extractFastaBodyWithCount(rawText: str) -> tuple[str, str | None, str | None, int, int, bool]:
    """Strip a single leading FASTA header, whitespace, NUL bytes, and invisible paste chars."""
    text = (rawText or "").replace("\x00", "")
    headerCount = 0
    headerName: str | None = None
    headerDescription: str | None = None
    bodyLines: list[str] = []
    invisibleRemoved = 0
    seenBodyLine = False
    misplacedHeader = False

    for lineIdx, rawLine in enumerate(text.splitlines()):
        checkLine = rawLine.lstrip("\ufeff") if lineIdx == 0 else rawLine
        invisibleRemoved += len(rawLine) - len(checkLine)
        noInvisible = checkLine.translate(_INVISIBLE_SPACE_TABLE)
        invisibleRemoved += len(checkLine) - len(noInvisible)
        stripped = noInvisible.strip()
        if not stripped:
            continue
        if stripped.startswith(">"):
            headerCount += 1
            if seenBodyLine:
                misplacedHeader = True
            elif headerCount == 1:
                headerPayload = stripped[1:].strip()
                if headerPayload:
                    parts = headerPayload.split(None, 1)
                    headerName = parts[0] or None
                    headerDescription = (parts[1].strip() if len(parts) > 1 else None) or None
            continue
        seenBodyLine = True
        bodyLines.append(noInvisible)

    cleaned = "".join(bodyLines).translate(_WHITESPACE_STRIP)
    return cleaned, headerName, headerDescription, headerCount, invisibleRemoved, misplacedHeader


def _extractFastaAndBody(rawText: str) -> tuple[str, str | None, str | None, int]:
    """Strip a single leading FASTA header (>name description) and count FASTA headers."""
    cleaned, headerName, headerDescription, headerCount, _, _ = _extractFastaBodyWithCount(rawText)
    return cleaned, headerName, headerDescription, headerCount


def _formatCharSample(chars: list[str], limit: int = 8) -> str:
    sample = ", ".join(repr(ch) for ch in chars[:limit])
    if len(chars) > limit:
        sample += f", … (+{len(chars) - limit} more)"
    return sample


def stripInvalidManualCharacters(rawText: str, moleculeType: MoleculeType) -> str:
    """Remove FASTA header lines, whitespace, invisible chars, NULs, and symbols outside the alphabet."""
    alphabet = SEQUENCE_ALPHABETS.get(moleculeType)
    if alphabet is None:
        raise ValueError(f"Unsupported molecule type: {moleculeType!r}.")
    cleaned, _, _, headerCount, _, misplacedHeader = _extractFastaBodyWithCount(rawText)
    if headerCount > 1 or misplacedHeader:
        # Keep only the first sequence block before any embedded or second FASTA header.
        lines: list[str] = []
        seenHeader = False
        seenBody = False
        for lineIdx, rawLine in enumerate((rawText or "").replace("\x00", "").splitlines()):
            checkLine = rawLine.lstrip("\ufeff") if lineIdx == 0 else rawLine
            noInvisible = checkLine.translate(_INVISIBLE_SPACE_TABLE)
            stripped = noInvisible.strip()
            if not stripped:
                continue
            if stripped.startswith(">"):
                if seenHeader or seenBody:
                    break
                seenHeader = True
                continue
            seenBody = True
            lines.append(noInvisible)
        cleaned = "".join(lines).translate(_WHITESPACE_STRIP)
    return "".join(ch for ch in cleaned if ch.isascii() and ch != "\x00" and ch.upper() in alphabet)


def validateManualSequenceInput(
    rawText: str,
    moleculeType: MoleculeType,
    *,
    maxLetters: int = MAX_MANUAL_SEQUENCE_LETTERS,
) -> ManualSequenceValidation:
    """Validate manual sequence text without raising, returning clear errors and smart quick-fixes."""
    alphabet = SEQUENCE_ALPHABETS.get(moleculeType)
    if alphabet is None:
        raise ValueError(f"Unsupported molecule type: {moleculeType!r}.")
    cleaned, headerName, headerDescription, headerCount, invisibleRemoved, misplacedHeader = (
        _extractFastaBodyWithCount(rawText)
    )
    errors: list[str] = []
    warnings: list[str] = []
    notices: list[str] = []
    suggested: MoleculeType | None = None

    if invisibleRemoved:
        notices.append(
            f"Removed {invisibleRemoved:,} invisible or non-breaking space "
            f"character{'s' if invisibleRemoved != 1 else ''}."
        )
    if headerCount > 1:
        errors.append(
            f"Detected {headerCount} FASTA headers ('>'). Enter one sequence at a time, "
            "or open a multi-record FASTA file with Open…."
        )
    elif misplacedHeader:
        errors.append(
            "FASTA header ('>') must appear on the first non-empty line, not inside or after sequence letters."
        )
    elif headerCount == 1:
        label = f"'>{headerName}'" if headerName else "'>'"
        notices.append(f"Detected FASTA header {label} — stripped header line from the sequence.")

    if not cleaned:
        errors.append("Enter or paste a sequence to continue.")
        return ManualSequenceValidation(
            cleanedSequence="",
            fastaHeaderName=headerName,
            fastaHeaderDescription=headerDescription,
            fastaRecordCount=headerCount,
            errors=tuple(errors),
            warnings=tuple(warnings),
            notices=tuple(notices),
            invalidCharacters=(),
            suggestedMoleculeType=None,
            canStripInvalid=False,
        )

    if len(cleaned) > maxLetters:
        errors.append(
            f"Sequence length ({len(cleaned):,}) exceeds the manual entry limit of {maxLetters:,} characters."
        )

    def _validSymbol(ch: str) -> bool:
        return ch.isascii() and ch.upper() in alphabet

    def _displayUpper(ch: str) -> str:
        return ch.upper() if ch.isascii() else ch

    invalidRaw = [ch for ch in cleaned if not _validSymbol(ch)]
    invalidSet = {_displayUpper(ch) for ch in invalidRaw}
    invalidSorted = sorted(invalidSet)
    uniqueChars = {_displayUpper(ch) for ch in cleaned}
    upper = "".join(_displayUpper(ch) for ch in cleaned)
    canStripInvalid = bool(misplacedHeader)

    if invalidSorted:
        nonAscii = [ch for ch in invalidSorted if not ch.isascii()]
        digits = [ch for ch in invalidSorted if ch.isdigit()]
        controls = [ch for ch in invalidSorted if ord(ch) < 32 or ord(ch) == 127]
        proteinOnly = sorted(invalidSet & _PROTEIN_ONLY_LETTERS)
        allAscii = all(ch.isascii() for ch in cleaned)
        allValidProtein = allAscii and uniqueChars.issubset(PROTEIN_ALPHABET)
        allValidRna = allAscii and uniqueChars.issubset(RNA_ALPHABET)
        allValidDna = allAscii and uniqueChars.issubset(DNA_ALPHABET)

        if moleculeType in ("DNA", "RNA") and proteinOnly and allValidProtein:
            suggested = "protein"
            errors.append(
                f"This looks like a Protein sequence (contains amino-acid symbols: "
                f"{_formatCharSample(proteinOnly)}). Switch Molecule type to Protein to load it."
            )
        elif moleculeType == "DNA" and "U" in invalidSet and allValidRna:
            suggested = "RNA"
            errors.append(
                "Invalid DNA symbol 'U' (uracil). This looks like an RNA sequence — "
                "switch Molecule type to RNA."
            )
        elif moleculeType == "DNA" and allAscii and "U" in invalidSet and "T" in uniqueChars and (uniqueChars - (DNA_ALPHABET | {"U"})) == set():
            errors.append(
                "Sequence mixes DNA ('T') and RNA ('U') bases. Remove or replace one before loading."
            )
            canStripInvalid = True
        elif moleculeType == "RNA" and "T" in invalidSet and allValidDna:
            suggested = "DNA"
            errors.append(
                "Invalid RNA symbol 'T' (thymine). This looks like a DNA sequence — "
                "switch Molecule type to DNA."
            )
        elif moleculeType == "RNA" and allAscii and "T" in invalidSet and "U" in uniqueChars and (uniqueChars - (RNA_ALPHABET | {"T"})) == set():
            errors.append(
                "Sequence mixes RNA ('U') and DNA ('T') bases. Remove or replace one before loading."
            )
            canStripInvalid = True
        else:
            invalidCount = len(invalidRaw)
            detailParts: list[str] = []
            if controls:
                detailParts.append("control characters")
            if nonAscii:
                detailParts.append("non-ASCII characters")
            if digits:
                detailParts.append("digits")
            hint = f" (includes {' and '.join(detailParts)})" if detailParts else ""
            errors.append(
                f"Invalid {moleculeType} symbols: {_formatCharSample(invalidSorted)} "
                f"({invalidCount:,} character{'s' if invalidCount != 1 else ''}{hint})."
            )
            canStripInvalid = any(_validSymbol(ch) for ch in cleaned)
    else:
        # Alphabet is technically valid — check for likely biological mismatches.
        if moleculeType in ("DNA", "RNA"):
            definite = _DNA_DEFINITE if moleculeType == "DNA" else _RNA_DEFINITE
            ambiguousNonN = sum(1 for ch in upper if ch in _NUCLEIC_AMBIGUOUS_NON_N)
            definiteCount = sum(1 for ch in upper if ch in definite)
            if len(upper) >= 6 and (ambiguousNonN / len(upper)) >= 0.25 and definiteCount < len(upper) * 0.7:
                suggested = "protein"
                ambigChars = sorted(uniqueChars & _NUCLEIC_AMBIGUOUS_NON_N)
                pct = round(100 * ambiguousNonN / len(upper))
                warnings.append(
                    f"{pct}% of letters are IUPAC ambiguity codes ({_formatCharSample(ambigChars)}) — "
                    "this may actually be a Protein sequence."
                )
        elif moleculeType == "protein":
            rareCodes = sorted(uniqueChars & _PROTEIN_RARE_NON_BLOSUM62)
            if rareCodes:
                warnings.append(
                    f"Contains uncommon amino-acid code(s) ({_formatCharSample(rareCodes)}) "
                    "not scored by BLOSUM62 protein alignment."
                )
            if "*" in upper[:-1]:
                warnings.append(
                    "Contains internal stop codon ('*') — verify this is an intended protein sequence."
                )
            if len(upper) >= 15:
                if uniqueChars.issubset(_DNA_DEFINITE):
                    suggested = "DNA"
                    warnings.append(
                        "Sequence contains only A, C, G, T — double-check if this should be DNA instead of Protein."
                    )
                elif uniqueChars.issubset(_RNA_DEFINITE) and "U" in uniqueChars:
                    suggested = "RNA"
                    warnings.append(
                        "Sequence contains only A, C, G, U — double-check if this should be RNA instead of Protein."
                    )

    return ManualSequenceValidation(
        cleanedSequence=cleaned,
        fastaHeaderName=headerName,
        fastaHeaderDescription=headerDescription,
        fastaRecordCount=headerCount,
        errors=tuple(errors),
        warnings=tuple(warnings),
        notices=tuple(notices),
        invalidCharacters=tuple(invalidSorted),
        suggestedMoleculeType=suggested,
        canStripInvalid=canStripInvalid,
    )


def applyManualTransform(
    sequence: str,
    moleculeType: MoleculeType,
    transform: ManualTransform,
) -> tuple[str, MoleculeType]:
    """Apply the requested biological modification and return (sequence, effectiveMoleculeType)."""
    if moleculeType not in SEQUENCE_ALPHABETS:
        raise ValueError(f"Unsupported molecule type: {moleculeType!r}.")
    if transform == "none":
        return sequence, moleculeType
    if transform == "reverse":
        return sequence[::-1], moleculeType
    if transform == "complement":
        return complementBases(sequence, moleculeType), moleculeType
    if transform == "reverse_complement":
        return reverseComplementBases(sequence, moleculeType), moleculeType
    if transform == "transcribe":
        if moleculeType != "DNA":
            raise ValueError("Only DNA sequences can be transcribed (T → U).")
        return sequence.translate(_TRANSCRIBE_MAP), "RNA"
    if transform == "back_transcribe":
        if moleculeType != "RNA":
            raise ValueError("Only RNA sequences can be back-transcribed (U → T).")
        return sequence.translate(_BACK_TRANSCRIBE_MAP), "DNA"
    raise ValueError(f"Unsupported sequence modification: {transform!r}.")


def _todayGenbankDate() -> str:
    today = datetime.now(timezone.utc).date()
    return f"{today.day:02d}-{_GENBANK_DATE_MONTHS[today.month - 1]}-{today.year:04d}"


def buildManualSequence(
    rawText: str,
    *,
    moleculeType: MoleculeType,
    topology: ManualTopology = "linear",
    transform: ManualTransform = "none",
    name: str = "",
    description: str = "",
    autoAnnotate: bool = True,
) -> ManualSequenceBuild:
    """Validate, transform, and construct a GenBank-verified SequenceRevision from manual text."""
    validation = validateManualSequenceInput(rawText, moleculeType)
    if not validation.isValid:
        raise ValueError(validation.errors[0] if validation.errors else "Invalid sequence input.")

    transformedSeq, effectiveType = applyManualTransform(
        validation.cleanedSequence, moleculeType, transform,
    )
    effectiveTopology: ManualTopology = "linear" if effectiveType == "protein" else topology
    if effectiveTopology not in ("linear", "circular"):
        raise ValueError("Topology must be 'linear' or 'circular'.")

    cleanName = (name or "").strip()
    cleanDesc = (description or "").strip()
    resolvedName = sanitizeGenbankLocusName(cleanName or validation.fastaHeaderName or "Manual_sequence")
    resolvedDescription = sanitizeGenbankDescription(
        cleanDesc or validation.fastaHeaderDescription or f"Manually entered {effectiveType} sequence"
    )
    today = _todayGenbankDate()

    record = SeqRecord(
        Seq(transformedSeq.upper()),
        id=resolvedName,
        name=resolvedName,
        description=resolvedDescription,
        annotations={
            "molecule_type": effectiveType,
            "topology": effectiveTopology,
            "data_file_division": "SYN",
            "date": today,
            "accessions": [resolvedName],
            "sequence_version": 1,
        },
    )

    if effectiveType == "DNA":
        draftRevision = SequenceRevision.fromSeqRecord(record, moleculeType="DNA")
        if autoAnnotate and 15 <= len(draftRevision) <= 250_000:
            draftRevision = annotatePlasmid(draftRevision, includeOrfs=False).annotatedRevision
        buffer = StringIO()
        locusName, _ = writeGenbankRecord(buffer, draftRevision, draftRevision.toSeqRecord())
        genbankBytes = buffer.getvalue().encode("utf-8")
        # Round-trip through OpenPlasmid's strict GenBank parser so the loaded DNA record
        # is guaranteed to be a valid GenBank record.
        virtualPath = Path(f"{locusName}.gb")
        reopened = readGenbankBytes(virtualPath, virtualPath, genbankBytes).records[0]
        # Re-capture without a fake filesystem path so in-memory draft saves cleanly.
        cleanRecord = reopened.toSeqRecord()
        revision = SequenceRevision.fromSeqRecord(cleanRecord, moleculeType="DNA")
        return ManualSequenceBuild(
            revision=revision,
            effectiveMoleculeType="DNA",
            effectiveTopology=effectiveTopology,
            genbankBytes=genbankBytes,
            locusName=locusName,
        )

    revision = SequenceRevision.fromSeqRecord(record, moleculeType=effectiveType)
    return ManualSequenceBuild(
        revision=revision,
        effectiveMoleculeType=effectiveType,
        effectiveTopology=effectiveTopology,
        genbankBytes=None,
        locusName=resolvedName,
    )
