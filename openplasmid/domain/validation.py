"""Shared validation predicates and canonical sequence alphabets."""

import os
from pathlib import Path, PurePath, PurePosixPath, PureWindowsPath
import re


DEFINITE_DNA_BASES: frozenset[str] = frozenset("ACGT")
DNA_ALPHABET: frozenset[str] = frozenset("ACGTRYSWKMBDHVN")
RNA_ALPHABET: frozenset[str] = frozenset("ACGURYSWKMBDHVN")
PROTEIN_ALPHABET: frozenset[str] = frozenset("ACDEFGHIKLMNPQRSTVWYBXZJUO*")

SEQUENCE_ALPHABETS: dict[str, frozenset[str]] = {
    "DNA": DNA_ALPHABET,
    "RNA": RNA_ALPHABET,
    "protein": PROTEIN_ALPHABET,
}

_SHA256_RE = re.compile(r"[0-9a-f]{64}\Z")
_NON_RECORD_ID_CHARS = re.compile(r"[^A-Za-z0-9_.\-]+")


def isValidIdentity(value: object) -> bool:
    """Return whether value is a nonblank NUL-free identifier string."""
    return type(value) is str and bool(value.strip()) and "\x00" not in value


def isValidSpan(value: object) -> bool:
    """Return whether value is a nonempty non-negative half-open (start, end) int tuple."""
    return (
        type(value) is tuple
        and len(value) == 2
        and type(value[0]) is int
        and type(value[1]) is int
        and 0 <= value[0] < value[1]
    )


def validateSpan(value: object, message: str) -> tuple[int, int]:
    """Return a validated half-open (start, end) tuple or raise ValueError(message)."""
    if not isValidSpan(value):
        raise ValueError(message)
    return value  # type: ignore[return-value]


def isSha256Hex(value: object) -> bool:
    """Return whether value is a lowercase 64-character SHA-256 hex digest."""
    return type(value) is str and bool(_SHA256_RE.fullmatch(value))


def parseStoredPath(raw: str | PurePath) -> PurePath:
    """Rehydrate a stored POSIX or Windows path without mangling foreign separators."""
    if isinstance(raw, PurePath):
        return raw
    # POSIX absolute paths can contain literal backslashes in any component.
    if raw.startswith("/"):
        return Path(raw) if os.name != "nt" else PurePosixPath(raw)
    if "\\" in raw or (len(raw) >= 2 and raw[1] == ":" and raw[0].isalpha()):
        return Path(raw) if os.name == "nt" else PureWindowsPath(raw)
    return Path(raw)


def sanitizeAsciiRecordIdentifier(
    raw: str,
    fallback: str = "Construct",
    *,
    maxLength: int = 64,
) -> str:
    """Normalize arbitrary user text into a single-token ASCII record/LOCUS identifier."""
    collapsed = " ".join(str(raw or "").replace("\x00", "").split())
    asciiOnly = collapsed.encode("ascii", errors="ignore").decode("ascii")
    cleaned = _NON_RECORD_ID_CHARS.sub("_", asciiOnly).strip("._-")
    if not cleaned or not any(ch.isalnum() for ch in cleaned):
        cleaned = fallback
    if len(cleaned) > maxLength:
        cleaned = cleaned[:maxLength].rstrip("._-") or fallback
    return cleaned
