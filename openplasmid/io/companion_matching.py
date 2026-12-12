"""Find explicitly selected sequencing companions and suggest local siblings."""

from collections.abc import Iterable
from dataclasses import dataclass
import os
from pathlib import Path
import re
from unicodedata import normalize

from openplasmid.io.atomic_io import ABIF_EXTENSIONS, GENBANK_IMPORT_EXTENSIONS


_REFERENCE_RANK = {
    **dict.fromkeys(GENBANK_IMPORT_EXTENSIONS, 0), ".dna": 1,
    **dict.fromkeys((".fa", ".fasta", ".fna", ".fas"), 2),
}
_COMPANION_EXTENSIONS = frozenset((*_REFERENCE_RANK, *ABIF_EXTENSIONS))
_REFERENCE_SUFFIX = re.compile(r"[-_. ]consensus$", re.IGNORECASE)
_READ_SUFFIX = re.compile(
    r"(?:[-_. ](?:synthetic(?:[-_. ]?pileup)?))?[-_. ](?:fwd|forward|rev|reverse|read[-_ ]?\d+)$"
    r"|[-_. ]synthetic(?:[-_. ]?pileup)?$",
    re.IGNORECASE,
)
_MAX_FOLDER_ENTRIES = 8192


@dataclass(frozen=True, slots=True)
class CompanionGroup:
    """One primary intake, its selected reads, and alternative reference files."""

    primary: Path
    traces: tuple[Path, ...] = ()
    alternatives: tuple[Path, ...] = ()


def _sample(path: Path) -> str:
    stem = normalize("NFC", path.stem).casefold()
    if path.suffix.casefold() in ABIF_EXTENSIONS:
        stem = _READ_SUFFIX.sub("", stem)
    return _REFERENCE_SUFFIX.sub("", stem)


def groupCompanionFiles(paths: Iterable[Path]) -> tuple[CompanionGroup, ...]:
    """Group same-directory companions when the best annotated reference is unique."""
    paths = tuple(dict.fromkeys(paths))
    groups: dict[tuple[Path, str], list[Path]] = {}
    for path in paths:
        if path.suffix.casefold() in _COMPANION_EXTENSIONS and _sample(path):
            groups.setdefault((path.parent.absolute(), _sample(path)), []).append(path)
    selected: dict[Path, CompanionGroup] = {}
    consumed: set[Path] = set()
    for members in groups.values():
        reads = tuple(p for p in members if p.suffix.casefold() in ABIF_EXTENSIONS)
        refs = sorted((p for p in members if p.suffix.casefold() in _REFERENCE_RANK),
                      key=lambda p: _REFERENCE_RANK[p.suffix.casefold()])
        if not reads or not refs:
            continue
        if len(refs) > 1 and _REFERENCE_RANK[refs[0].suffix.casefold()] == _REFERENCE_RANK[refs[1].suffix.casefold()]:
            continue
        selected[members[0]] = CompanionGroup(refs[0], reads, tuple(refs[1:]))
        consumed.update(members[1:])
    return tuple(selected.get(p, CompanionGroup(p)) for p in paths if p not in consumed)


def findSiblingCompanions(path: Path) -> tuple[Path, ...]:
    """Suggest unambiguous opposite-format siblings without opening them or following links."""
    ext = path.suffix.casefold()
    sample = _sample(path)
    if ext not in _COMPANION_EXTENSIONS or not sample:
        return ()
    candidates = []
    try:
        with os.scandir(path.parent) as entries:
            for index, entry in enumerate(entries):
                if index >= _MAX_FOLDER_ENTRIES:
                    return ()
                sibling = Path(entry.path)
                if (not entry.name.startswith(".") and sibling.name != path.name
                        and sibling.suffix.casefold() in _COMPANION_EXTENSIONS
                        and _sample(sibling) == sample
                        and entry.is_file(follow_symlinks=False)):
                    candidates.append(sibling)
    except OSError:
        return ()
    if ext in _REFERENCE_RANK:
        return tuple(sorted(p for p in candidates if p.suffix.casefold() in ABIF_EXTENSIONS))
    for group in groupCompanionFiles((path, *sorted(candidates))):
        if path in group.traces:
            return (group.primary,)
    return ()
