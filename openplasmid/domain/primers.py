"""Immutable DNA oligos and exact template-bound footprints."""

from dataclasses import dataclass, field
from itertools import groupby
import re
from string import ascii_lowercase, ascii_uppercase
from typing import Literal
from uuid import uuid4

from openplasmid.domain.coordinates import SelectionSegment
from openplasmid.domain.validation import DEFINITE_DNA_BASES, isValidIdentity, isValidSpan


PrimerStrand = Literal[1, -1]
SaltCorrectionModel = Literal["santalucia_von_ahsen", "owczarzy_2004", "owczarzy_2008"]
PolymerasePreset = Literal["standard", "neb_q5", "phusion_hf", "taq", "primer3", "custom"]
IUPAC_DNA_BASES = frozenset("ACGTRYSWKMBDHVN")
FIVE_PRIME_PHOSPHATE_MODS = frozenset({"/5phos/", "5phos", "5'-phosphate", "5-phosphate"})
MAX_OLIGO_BP = 4096
# Keep non-ASCII symbols intact so validation can identify the original position.
_ASCII_UPPERCASE = str.maketrans(ascii_lowercase, ascii_uppercase)


def isSupportedPrimerModification(mod: str) -> bool:
    """Return whether a declared oligo modification is modeled by PCR end chemistry."""
    return isinstance(mod, str) and mod.strip().lower() in FIVE_PRIME_PHOSPHATE_MODS

_IDT_MOD_TOKEN = re.compile(r"/[^/\s]+/")
_PRIME_PREFIX = re.compile(r"^\s*5\s*['′]?\s*-?\s*", re.IGNORECASE)
_INVISIBLE_PRIMER_CHARS = re.compile(r"[\ufeff\u00a0\u200b\u200c\u200d\u2060]")


def _stripThreePrimeSuffix(text: str) -> str:
    """Remove an optional trailing '-3' / \"3'\" / '3′' polarity marker in O(N) time."""
    trimmed = text.rstrip()
    if trimmed.endswith(("'", "′")):
        candidate = trimmed[:-1].rstrip()
    else:
        candidate = trimmed
    if not candidate.endswith("3"):
        return text
    before = candidate[:-1].rstrip()
    if before.endswith("-"):
        before = before[:-1].rstrip()
    return before


def normalizePrimerPaste(rawText: str) -> tuple[str, str | None, tuple[str, ...], tuple[str, ...]]:
    """Sanitize pasted lab oligos (FASTA headers, 5'-3' wrappers, spaces, IDT tokens, RNA U).

    Returns ``(bases, parsedName, modifications, notices)``.
    """
    if not isinstance(rawText, str):
        return "", None, (), ()
    notices: list[str] = []
    invisibleRemoved = _INVISIBLE_PRIMER_CHARS.sub("", rawText)
    if invisibleRemoved != rawText:
        notices.append("Removed invisible/non-breaking space character(s).")
    text = invisibleRemoved.strip()
    if not text:
        return "", None, (), tuple(notices)
    parsedName: str | None = None
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if lines and lines[0].startswith(">"):
        header = lines[0][1:].strip()
        if header:
            parsedName = header.split()[0]
            notices.append(f"Extracted primer name '{parsedName}' from FASTA header.")
        text = "".join(lines[1:])
    else:
        text = "".join(lines)

    stripped = _PRIME_PREFIX.sub("", text)
    stripped = _stripThreePrimeSuffix(stripped)
    if stripped != text:
        notices.append("Removed 5′/3′ polarity markers.")
        text = stripped

    modifications: list[str] = []
    for match in _IDT_MOD_TOKEN.finditer(text):
        modifications.append(match.group(0))
    if modifications:
        text = _IDT_MOD_TOKEN.sub("", text)
        notices.append(f"Extracted modification token(s): {', '.join(modifications)}.")
    if "*" in text:
        count = text.count("*")
        modifications.append(f"phosphorothioate(*x{count})")
        text = text.replace("*", "")
        notices.append("Extracted phosphorothioate (*) bond marker(s).")

    cleaned = re.sub(r"[\s\-_]+", "", text).translate(_ASCII_UPPERCASE)
    if "U" in cleaned:
        cleaned = cleaned.replace("U", "T")
        notices.append("Converted RNA U bases to DNA T.")
    return cleaned, parsedName, tuple(modifications), tuple(notices)


@dataclass(frozen=True, slots=True)
class PrimerChemistry:
    """Ion, combined oligo concentrations, and salt-correction model for thermal estimates."""

    monovalentMm: float = 50.0
    magnesiumMm: float = 1.5
    dntpMm: float = 0.8
    primerNm: float = 500.0
    saltModel: SaltCorrectionModel = "santalucia_von_ahsen"
    polymerasePreset: PolymerasePreset = "standard"

    def __post_init__(self) -> None:
        for fieldName, minimum, maximum in (
            ("monovalentMm", 0.01, 1000), ("magnesiumMm", 0.0, 100),
            ("dntpMm", 0.0, 100), ("primerNm", 0.01, 100_000),
        ):
            value = getattr(self, fieldName)
            if type(value) not in (int, float) or not minimum <= value <= maximum:
                raise ValueError("Primer chemistry requires finite concentrations in the supported range.")
            object.__setattr__(self, fieldName, float(value))
        if self.saltModel not in ("santalucia_von_ahsen", "owczarzy_2004", "owczarzy_2008"):
            raise ValueError(f"Unsupported salt correction model: {self.saltModel!r}.")
        if self.polymerasePreset not in ("standard", "neb_q5", "phusion_hf", "taq", "primer3", "custom"):
            raise ValueError(f"Unsupported polymerase preset: {self.polymerasePreset!r}.")


HISTORICAL_PRIMER_CHEMISTRY = PrimerChemistry(50.0, 0.0, 0.0, 50.0)

POLYMERASE_PRESETS: dict[PolymerasePreset, PrimerChemistry] = {
    "standard": PrimerChemistry(50.0, 1.5, 0.8, 500.0, "santalucia_von_ahsen", "standard"),
    "neb_q5": PrimerChemistry(150.0, 2.0, 0.8, 500.0, "owczarzy_2004", "neb_q5"),
    "phusion_hf": PrimerChemistry(222.0, 1.5, 0.8, 500.0, "owczarzy_2004", "phusion_hf"),
    "taq": PrimerChemistry(50.0, 1.5, 0.8, 200.0, "owczarzy_2004", "taq"),
    "primer3": PrimerChemistry(50.0, 1.5, 0.6, 50.0, "santalucia_von_ahsen", "primer3"),
}


def recommendedAnnealingC(
    forwardTmC: float, reverseTmC: float, chemistry: PrimerChemistry | None = None,
) -> float:
    """Compute recommended thermocycler annealing temperature (Ta) for the active polymerase preset."""
    preset = chemistry.polymerasePreset if chemistry is not None else "standard"
    lower = min(forwardTmC, reverseTmC)
    if preset == "neb_q5":
        return min(lower + 1.0, 72.0)
    if preset == "phusion_hf":
        return min(lower + 3.0, 72.0)
    if preset == "taq":
        return min(max(0.0, lower - 5.0), 68.0)
    if chemistry is not None and chemistry.saltModel in ("owczarzy_2004", "owczarzy_2008"):
        return min(lower + 1.0, 72.0)
    return max(0.0, lower - 2.0)


@dataclass(frozen=True, slots=True)
class PrimerEntry:
    """Review one existing oligo before assigning a primer revision to it."""

    role: str
    annealing: str
    tail: str
    modifications: tuple[str, ...] = ()
    allowDegenerate: bool = False

    @classmethod
    def fromRevision(cls, role: str, primer: "PrimerRevision") -> "PrimerEntry":
        return cls(
            role, primer.annealingSequence, primer.tailSequence, primer.modifications,
            allowDegenerate=primer.allowDegenerate,
        )

    def __post_init__(self) -> None:
        if not isinstance(self.role, str) or not self.role.strip():
            raise ValueError("Primer role must be a nonblank string.")
        if not isinstance(self.annealing, str) or not isinstance(self.tail, str):
            raise ValueError("Primer annealing and tail sequences must be strings.")
        if type(self.modifications) is not tuple or any(
            not isinstance(item, str) for item in self.modifications
        ):
            raise ValueError("Primer modifications must be an immutable tuple of strings.")
        object.__setattr__(self, "annealing", self.annealing.strip().translate(_ASCII_UPPERCASE))
        object.__setattr__(self, "tail", self.tail.strip().translate(_ASCII_UPPERCASE))

    @property
    def sequence(self) -> str:
        """The complete oligo in its own 5′→3′ order."""
        return self.tail + self.annealing

    def toRevision(self, name: str, previous: "PrimerRevision | None" = None) -> "PrimerRevision":
        """Retain the immutable revision for an unchanged entry or create an edited revision."""
        sequence, tailLength = self.sequence, len(self.tail)
        if previous is None:
            return PrimerRevision(
                name, sequence, tailLength, self.modifications, allowDegenerate=self.allowDegenerate,
            )
        if previous.modifications and self.modifications != previous.modifications:
            raise ValueError("Editing this primer requires preserving its declared modifications.")
        if (type(name) is str and previous.name == name.strip() and previous.sequence == sequence
                and previous.tailLength == tailLength and previous.modifications == self.modifications
                and previous.allowDegenerate == self.allowDegenerate):
            return previous
        return PrimerRevision(
            name, sequence, tailLength, self.modifications,
            primerId=previous.primerId, allowDegenerate=self.allowDegenerate,
        )

    @property
    def threePrimeGcCount(self) -> int:
        """Count G/C bases in the last 5 nt at the 3′ end (0 if sequence is invalid)."""
        if self.problem:
            return 0
        tail5 = self.sequence[-5:]
        return tail5.count("G") + tail5.count("C")

    @property
    def hasThreePrimeGcClamp(self) -> bool:
        """Return whether the 3′-terminal base is G or C with 1–3 G/C in the final 5 nt."""
        if self.problem:
            return False
        return self.sequence[-1] in ("G", "C") and 1 <= self.threePrimeGcCount <= 3

    @property
    def composition(self) -> str:
        """Describe base composition of the complete, valid oligo without an assay-risk cutoff."""
        if self.problem:
            return "Composition unavailable"
        bases = self.sequence
        if self.hasDegenerateBases:
            ambiguous = sum(base not in DEFINITE_DNA_BASES for base in bases)
            noun = "base" if ambiguous == 1 else "bases"
            return f"Degenerate IUPAC ({ambiguous:,} ambiguous {noun})"
        gc = 100 * (bases.count("G") + bases.count("C")) / len(bases)
        longest = max(sum(1 for _ in group) for _, group in groupby(bases))
        clamp = self.threePrimeGcCount
        return f"GC {gc:.1f}% · 3′ GC clamp {clamp}/5 · longest single-base run {longest} nt"

    @property
    def hasDegenerateBases(self) -> bool:
        """Return whether annealing or tail contains valid IUPAC ambiguity codes outside A/C/G/T."""
        symbols = set(self.sequence)
        return bool(symbols - DEFINITE_DNA_BASES) and symbols.issubset(IUPAC_DNA_BASES)

    @property
    def degenerateProblem(self) -> str:
        """Validate oligo allowing IUPAC degenerate DNA bases."""
        if len(self.annealing) + len(self.tail) > MAX_OLIGO_BP:
            return f"{self.role} primer exceeds {MAX_OLIGO_BP:,} nt including its 5′ tail."
        for label, text in (("annealing sequence", self.annealing), ("5′ tail", self.tail)):
            for position, symbol in enumerate(text, start=1):
                if symbol not in IUPAC_DNA_BASES:
                    return (f"{self.role} {label} has an unsupported character at position {position:,}. "
                            "Enter DNA or IUPAC ambiguity bases.")
        if not self.annealing:
            return f"Enter the {self.role.lower()} primer's annealing sequence."
        return ""

    @property
    def problem(self) -> str:
        """Identify the first field that cannot be represented by exact DNA PCR."""
        if any(not isSupportedPrimerModification(mod) for mod in self.modifications):
            return f"{self.role} primer has declared chemical modifications outside the DNA model."
        if self.allowDegenerate:
            return self.degenerateProblem
        if len(self.annealing) + len(self.tail) > MAX_OLIGO_BP:
            return f"{self.role} primer exceeds {MAX_OLIGO_BP:,} nt including its 5′ tail."
        for label, text in (("annealing sequence", self.annealing), ("5′ tail", self.tail)):
            for position, symbol in enumerate(text, start=1):
                if symbol not in DEFINITE_DNA_BASES:
                    return (f"{self.role} {label} has an unsupported character at position {position:,}. "
                            "Exact PCR accepts only A, C, G and T.")
        if not self.annealing:
            return f"Enter the {self.role.lower()} primer's annealing sequence."
        return ""


@dataclass(frozen=True, slots=True)
class PrimerRevision:
    """A complete 5′→3′ oligo and its declared non-annealing 5′ prefix.

    Supply the same primer ID and leave the revision ID unset to represent a
    later revision of an oligo. Declared modifications are retained as labels.
    """

    name: str
    sequence: str
    tailLength: int = 0
    modifications: tuple[str, ...] = ()
    primerId: str = field(default_factory=lambda: str(uuid4()))
    revisionId: str = field(default_factory=lambda: str(uuid4()))
    allowDegenerate: bool = False

    def __post_init__(self) -> None:
        if any(not isValidIdentity(value)
               for value in (self.name, self.primerId, self.revisionId)):
            raise ValueError("A primer needs a nonblank name and immutable identities.")
        if type(self.sequence) is not str:
            raise ValueError("A primer sequence must be a DNA string in 5′→3′ order.")
        bases = self.sequence.strip().translate(_ASCII_UPPERCASE)
        allowed = IUPAC_DNA_BASES if self.allowDegenerate else DEFINITE_DNA_BASES
        if not 1 <= len(bases) <= MAX_OLIGO_BP or set(bases) - allowed:
            if self.allowDegenerate:
                raise ValueError(f"Enter 1–{MAX_OLIGO_BP} primer bases using DNA or IUPAC symbols.")
            raise ValueError(f"Enter 1–{MAX_OLIGO_BP} primer bases using only A, C, G and T.")
        if type(self.tailLength) is not int or not 0 <= self.tailLength < len(bases):
            raise ValueError("A 5′ tail must leave at least one 3′ annealing base.")
        if type(self.modifications) is not tuple or any(
            not isValidIdentity(value)
            for value in self.modifications
        ):
            raise ValueError("Primer modifications must be an immutable tuple of names.")
        object.__setattr__(self, "name", self.name.strip())
        object.__setattr__(self, "sequence", bases)

    @property
    def annealingSequence(self) -> str:
        """The declared 3′ annealing segment in primer 5′→3′ order."""
        return self.sequence[self.tailLength:]

    @property
    def tailSequence(self) -> str:
        """The declared non-annealing prefix in primer 5′→3′ order."""
        return self.sequence[:self.tailLength]


@dataclass(frozen=True, slots=True)
class SavedPrimerPair:
    """A named library entry with ordered, immutable primer revisions."""

    name: str
    forward: PrimerRevision
    reverse: PrimerRevision
    pairId: str = field(default_factory=lambda: str(uuid4()))

    def __post_init__(self) -> None:
        if type(self.name) is not str or not self.name.strip() or not self.name.strip().isprintable():
            raise ValueError("Give the primer pair a printable, nonblank name.")
        if not isValidIdentity(self.pairId):
            raise ValueError("A saved primer pair needs an identity.")
        if type(self.forward) is not PrimerRevision or type(self.reverse) is not PrimerRevision:
            raise ValueError("A saved pair requires both primer revisions.")
        if self.forward.revisionId == self.reverse.revisionId and self.forward != self.reverse:
            raise ValueError("The same primer revision has conflicting contents.")
        object.__setattr__(self, "name", self.name.strip())


@dataclass(frozen=True, slots=True)
class PrimerBinding:
    """An exact footprint on the template's stored forward reference.

    Half-open source segments follow the oligo's 5′→3′ path. Each interval
    uses increasing reference coordinates. Strand is the extension direction.
    """

    templateRevisionId: str
    primerRevisionId: str
    strand: PrimerStrand
    sourceSegments: tuple[SelectionSegment, ...]
    annealingSequence: str
    tailSequence: str
    mismatches: int = 0

    def __post_init__(self) -> None:
        if not isValidIdentity(self.templateRevisionId) or not isValidIdentity(self.primerRevisionId):
            raise ValueError("A binding must identify the template and primer revisions.")
        if type(self.strand) is not int or self.strand not in (1, -1):
            raise ValueError("A binding strand must be +1 or -1.")
        if type(self.sourceSegments) is not tuple or not 1 <= len(self.sourceSegments) <= 2:
            raise ValueError("A binding needs one or two ordered source segments.")
        for segment in self.sourceSegments:
            if not isValidSpan(segment):
                raise ValueError("A binding segment must be a nonempty reference interval.")
        if any(type(bases) is not str or set(bases) - IUPAC_DNA_BASES
               for bases in (self.annealingSequence, self.tailSequence)):
            raise ValueError("Binding evidence must carry valid DNA/IUPAC sequences.")
        if sum(end - start for start, end in self.sourceSegments) != len(self.annealingSequence):
            raise ValueError("The annealing sequence must cover the entire binding footprint.")
        if type(self.mismatches) is not int or self.mismatches < 0:
            raise ValueError("Binding mismatch count must be a non-negative integer.")

    @property
    def referenceStart(self) -> int:
        """First coordinate of the footprint when traversed in stored strand order."""
        return self.sourceSegments[0 if self.strand == 1 else -1][0]
