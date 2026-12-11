"""Mismatch-tolerant, IUPAC-aware, circular sequence search across both strands."""

from __future__ import annotations

from collections.abc import Callable, Iterator
from dataclasses import dataclass
from heapq import merge
import re
from typing import Literal

from Bio.Data import IUPACData

from openplasmid.domain.sequence import MoleculeType
from openplasmid.domain.validation import DEFINITE_DNA_BASES, PROTEIN_ALPHABET, SEQUENCE_ALPHABETS
from openplasmid.operations.conversion import reverseComplementBases


MAX_SEARCH_MISMATCHES = 5
MIN_MISMATCH_QUERY_LENGTH = 4
MAX_SEARCH_HITS = 5_000
MAX_SEARCH_QUERY_LENGTH = 10_000

StrandFilter = Literal["both", "forward", "reverse"]

_BASE_BITS = {"A": 1, "C": 2, "G": 4, "T": 8, "U": 8}


def _buildMasks(mapping: dict[str, str]) -> dict[str, int]:
    table: dict[str, int] = {}
    for symbol, bases in mapping.items():
        if symbol == "X":
            continue
        mask = 0
        for base in bases:
            mask |= _BASE_BITS[base]
        table[symbol] = mask
    return table


_DNA_MASKS = _buildMasks(IUPACData.ambiguous_dna_values)
_RNA_MASKS = _buildMasks(IUPACData.ambiguous_rna_values)
_CONCRETE_RNA = frozenset("ACGU")


def _buildProteinMasks() -> dict[str, int]:
    definite = sorted(ch for ch in PROTEIN_ALPHABET if ch not in {"X", "B", "Z", "J"})
    masks = {ch: 1 << index for index, ch in enumerate(definite)}
    masks["B"] = masks["D"] | masks["N"]
    masks["Z"] = masks["E"] | masks["Q"]
    masks["J"] = masks["I"] | masks["L"]
    anyAminoAcid = 0
    for ch in definite:
        if ch != "*":
            anyAminoAcid |= masks[ch]
    masks["X"] = anyAminoAcid
    return masks


_PROTEIN_MASKS = _buildProteinMasks()
_PROTEIN_AMBIGUOUS = frozenset("XBZJ")


@dataclass(frozen=True, slots=True)
class SequenceSearchHit:
    """One sequence search match in strand traversal coordinates."""

    start: int
    length: int
    segments: tuple[tuple[int, int], ...]
    strand: Literal[1, -1]
    mismatches: int
    mismatchOffsets: tuple[int, ...] = ()
    certainty: Literal["definite", "possible"] = "definite"


@dataclass(frozen=True, slots=True)
class SequenceSearchResult:
    """Validated query, ordered hits, truncation state, and optional validation message."""

    query: str
    hits: tuple[SequenceSearchHit, ...]
    truncated: bool = False
    effectiveMaxMismatches: int = 0
    error: str = ""


def maxAllowedMismatches(queryLength: int) -> int:
    """Return the biological upper bound on substitution mismatches for ``queryLength``."""
    if queryLength < MIN_MISMATCH_QUERY_LENGTH:
        return 0
    return min(MAX_SEARCH_MISMATCHES, (queryLength - 1) // 2)


def normalizeSearchQuery(rawQuery: str, moleculeType: MoleculeType) -> tuple[str, str]:
    """Strip whitespace, convert U/T for DNA/RNA, uppercase, and validate against ``moleculeType``."""
    query = "".join(rawQuery.split())
    if not query:
        return "", ""
    if len(query) > MAX_SEARCH_QUERY_LENGTH:
        return "", f"Search query exceeds the {MAX_SEARCH_QUERY_LENGTH:,}-character limit."
    if moleculeType == "DNA":
        query = query.replace("U", "T").replace("u", "t")
    elif moleculeType == "RNA":
        query = query.replace("T", "U").replace("t", "u")
    alphabet = SEQUENCE_ALPHABETS[moleculeType]
    # Validate the original symbols before a Unicode case conversion can expand them.
    invalid = sorted({ch for ch in query if not ch.isascii() or ch.upper() not in alphabet})
    if invalid:
        listed = ", ".join(invalid[:4])
        if moleculeType == "DNA":
            return "", f"Invalid DNA symbol ({listed}). Supports A–Z IUPAC DNA bases."
        if moleculeType == "RNA":
            return "", f"Invalid RNA symbol ({listed}). Supports IUPAC RNA bases."
        return "", f"Invalid amino acid symbol ({listed})."
    return query.upper(), ""


def _hitSegments(start: int, length: int, seqLength: int, strand: Literal[1, -1]) -> tuple[tuple[int, int], ...]:
    end = start + length
    if end <= seqLength:
        return ((start, end),)
    if strand == 1:
        return ((start, seqLength), (0, end - seqLength))
    return ((0, end - seqLength), (start, seqLength))


def _seedPatternRegex(seed: str, moleculeType: MoleculeType) -> re.Pattern[str]:
    if moleculeType == "protein":
        classes = []
        for ch in seed:
            qMask = _PROTEIN_MASKS[ch]
            matching = "".join(
                sym for sym, symMask in _PROTEIN_MASKS.items() if (qMask & symMask) != 0
            )
            classes.append(re.escape(matching[0]) if len(matching) == 1 else f"[{re.escape(matching)}]")
        return re.compile(f"(?=({''.join(classes)}))")
    mapping = IUPACData.ambiguous_dna_values if moleculeType == "DNA" else IUPACData.ambiguous_rna_values
    masks = _DNA_MASKS if moleculeType == "DNA" else _RNA_MASKS
    classes = []
    for ch in seed:
        qMask = masks[ch]
        matching = "".join(
            sym for sym, symMask in masks.items() if (qMask & symMask) != 0
        )
        if not matching:
            matching = mapping.get(ch, ch)
        classes.append(re.escape(matching[0]) if len(matching) == 1 else f"[{matching}]")
    return re.compile(f"(?=({''.join(classes)}))")


_SEARCH_CHUNK_SIZE = 16_384


def iterExactDnaHits(
    sequence: str, pattern: str, *, circular: bool, isCanceled: Callable[[], bool],
) -> Iterator[SequenceSearchHit]:
    """Yield literal matches of a definite DNA pattern on the uppercase reference."""
    if not pattern or len(pattern) > len(sequence) or not set(pattern) <= DEFINITE_DNA_BASES:
        return
    length = len(pattern)
    window = sequence + sequence[:length - 1] if circular else sequence
    stop = len(window) - length + 1

    def oriented(query: str, strand: Literal[1, -1]) -> Iterator[SequenceSearchHit]:
        for start in range(0, stop, _SEARCH_CHUNK_SIZE):
            if isCanceled():
                raise InterruptedError("Motif scan was canceled.")
            end = min(start + _SEARCH_CHUNK_SIZE, stop) + length - 1
            position = window.find(query, start, end)
            while position >= 0:
                yield SequenceSearchHit(
                    position, length, _hitSegments(position, length, len(sequence), strand), strand, 0,
                )
                position = window.find(query, position + 1, end)

    forward = oriented(pattern, 1)
    reverse = reverseComplementBases(pattern, "DNA")
    if reverse == pattern:
        yield from forward
    else:
        yield from merge(forward, oriented(reverse, -1), key=lambda hit: (hit.start, -hit.strand))


def _findConcreteStarts(
    window: str,
    seed: str,
    maxStart: int,
    *,
    limit: int | None = None,
) -> list[int]:
    starts: list[int] = []
    pos = window.find(seed)
    while pos != -1 and pos < maxStart:
        starts.append(pos)
        if limit is not None and len(starts) >= limit:
            break
        pos = window.find(seed, pos + 1)
    return starts


def _candidateStarts(
    window: str,
    pattern: str,
    limitStart: int,
    moleculeType: MoleculeType,
    k: int,
    isCanceled: Callable[[], bool] | None,
    *,
    windowIsConcrete: bool,
) -> list[int]:
    m = len(pattern)
    concrete = DEFINITE_DNA_BASES if moleculeType == "DNA" else (_CONCRETE_RNA if moleculeType == "RNA" else None)
    seedCount = min(m, k + 1)
    q, rem = divmod(m, seedCount)
    offset = 0
    seen: set[int] = set()
    for index in range(seedCount):
        if isCanceled is not None and isCanceled():
            raise InterruptedError("Sequence search was canceled.")
        seedLen = q + (1 if index < rem else 0)
        seed = pattern[offset:offset + seedLen]
        maxSeedPos = limitStart + offset
        isConcrete = (
            (set(seed).isdisjoint(_PROTEIN_AMBIGUOUS)) if concrete is None else (set(seed) <= concrete)
        )
        if isConcrete and windowIsConcrete:
            positions = _findConcreteStarts(window, seed, maxSeedPos)
        else:
            compiled = _seedPatternRegex(seed, moleculeType)
            positions = [
                match.start()
                for match in compiled.finditer(window, 0, maxSeedPos + seedLen - 1)
                if match.start() < maxSeedPos
            ]
        for pos in positions:
            candidate = pos - offset
            if 0 <= candidate < limitStart:
                seen.add(candidate)
        offset += seedLen
    return sorted(seen)


def _matchNucleic(
    window: str,
    pattern: str,
    seqLength: int,
    rangeStart: int,
    rangeEnd: int,
    strand: Literal[1, -1],
    moleculeType: MoleculeType,
    maxMismatches: int,
    maxToCollect: int,
    isCanceled: Callable[[], bool] | None,
    *,
    definiteOnly: bool = False,
) -> list[SequenceSearchHit]:
    m = len(pattern)
    localLimit = rangeEnd - rangeStart
    chunkWindow = window[rangeStart:rangeEnd + m - 1]
    masks = _DNA_MASKS if moleculeType == "DNA" else _RNA_MASKS
    concrete = DEFINITE_DNA_BASES if moleculeType == "DNA" else _CONCRETE_RNA
    patIsConcrete = set(pattern) <= concrete
    chunkIsConcrete = set(chunkWindow) <= concrete
    if maxMismatches == 0 and patIsConcrete and chunkIsConcrete:
        return [
            SequenceSearchHit(
                start=rangeStart + localStart,
                length=m,
                segments=_hitSegments(rangeStart + localStart, m, seqLength, strand),
                strand=strand,
                mismatches=0,
            )
            for localStart in _findConcreteStarts(chunkWindow, pattern, localLimit, limit=maxToCollect)
        ]

    patMasks = [masks[ch] for ch in pattern]
    chunkMasks = [masks.get(ch, 0) for ch in chunkWindow]
    candidates = _candidateStarts(
        chunkWindow, pattern, localLimit, moleculeType, maxMismatches, isCanceled,
        windowIsConcrete=chunkIsConcrete,
    )
    hits: list[SequenceSearchHit] = []
    for localStart in candidates:
        if isCanceled is not None and isCanceled():
            raise InterruptedError("Sequence search was canceled.")
        mismatches = 0
        offsets: list[int] = []
        certainty: Literal["definite", "possible"] = "definite"
        rejected = False
        for idx in range(m):
            targetMask = chunkMasks[localStart + idx]
            patMask = patMasks[idx]
            if (targetMask & patMask) == 0:
                mismatches += 1
                if mismatches > maxMismatches:
                    break
                offsets.append(idx)
            elif (targetMask & ~patMask) != 0:
                if definiteOnly:
                    rejected = True
                    break
                certainty = "possible"
        if not rejected and mismatches <= maxMismatches:
            absStart = rangeStart + localStart
            hits.append(SequenceSearchHit(
                start=absStart,
                length=m,
                segments=_hitSegments(absStart, m, seqLength, strand),
                strand=strand,
                mismatches=mismatches,
                mismatchOffsets=tuple(offsets),
                certainty=certainty,
            ))
            if len(hits) >= maxToCollect:
                break
    return hits


def _matchProtein(
    window: str,
    pattern: str,
    seqLength: int,
    rangeStart: int,
    rangeEnd: int,
    maxMismatches: int,
    maxToCollect: int,
    isCanceled: Callable[[], bool] | None,
    *,
    definiteOnly: bool = False,
) -> list[SequenceSearchHit]:
    m = len(pattern)
    localLimit = rangeEnd - rangeStart
    chunkWindow = window[rangeStart:rangeEnd + m - 1]
    patIsConcrete = set(pattern).isdisjoint(_PROTEIN_AMBIGUOUS)
    chunkIsConcrete = set(chunkWindow).isdisjoint(_PROTEIN_AMBIGUOUS)
    if maxMismatches == 0 and patIsConcrete and chunkIsConcrete:
        return [
            SequenceSearchHit(
                start=rangeStart + localStart,
                length=m,
                segments=_hitSegments(rangeStart + localStart, m, seqLength, 1),
                strand=1,
                mismatches=0,
            )
            for localStart in _findConcreteStarts(chunkWindow, pattern, localLimit, limit=maxToCollect)
        ]

    candidates = _candidateStarts(
        chunkWindow, pattern, localLimit, "protein", maxMismatches, isCanceled,
        windowIsConcrete=chunkIsConcrete,
    )
    hits: list[SequenceSearchHit] = []
    for localStart in candidates:
        if isCanceled is not None and isCanceled():
            raise InterruptedError("Sequence search was canceled.")
        mismatches = 0
        offsets: list[int] = []
        certainty: Literal["definite", "possible"] = "definite"
        rejected = False
        for idx in range(m):
            targetCh = chunkWindow[localStart + idx]
            patCh = pattern[idx]
            targetMask = _PROTEIN_MASKS.get(targetCh, 0)
            patMask = _PROTEIN_MASKS.get(patCh, 0)
            if patMask and targetMask:
                if (patMask & targetMask) == 0:
                    mismatches += 1
                    if mismatches > maxMismatches:
                        break
                    offsets.append(idx)
                elif (targetMask & ~patMask) != 0:
                    if definiteOnly:
                        rejected = True
                        break
                    certainty = "possible"
            elif patCh != targetCh:
                mismatches += 1
                if mismatches > maxMismatches:
                    break
                offsets.append(idx)
        if not rejected and mismatches <= maxMismatches:
            absStart = rangeStart + localStart
            hits.append(SequenceSearchHit(
                start=absStart,
                length=m,
                segments=_hitSegments(absStart, m, seqLength, 1),
                strand=1,
                mismatches=mismatches,
                mismatchOffsets=tuple(offsets),
                certainty=certainty,
            ))
            if len(hits) >= maxToCollect:
                break
    return hits


def searchSequence(
    sequence: str,
    rawQuery: str,
    moleculeType: MoleculeType,
    *,
    circular: bool = False,
    maxMismatches: int = 0,
    strandFilter: StrandFilter = "both",
    maxHits: int = MAX_SEARCH_HITS,
    isCanceled: Callable[[], bool] | None = None,
    definiteOnly: bool = False,
) -> SequenceSearchResult:
    """Search ``sequence`` for ``rawQuery`` allowing optional substitution mismatches."""
    if strandFilter not in ("both", "forward", "reverse"):
        raise ValueError(f"Unsupported strandFilter: {strandFilter!r}.")
    if isCanceled is not None and isCanceled():
        raise InterruptedError("Sequence search was canceled.")
    query, error = normalizeSearchQuery(rawQuery, moleculeType)
    if error or not query:
        return SequenceSearchResult(query, (), False, 0, error)
    if maxMismatches < 0 or maxMismatches > MAX_SEARCH_MISMATCHES:
        raise ValueError(f"Mismatches must be between 0 and {MAX_SEARCH_MISMATCHES}.")
    seqLength = len(sequence)
    effectiveMax = min(maxMismatches, maxAllowedMismatches(len(query))) if maxMismatches > 0 else 0
    if not seqLength or len(query) > seqLength:
        return SequenceSearchResult(query, (), False, effectiveMax, "")

    seqUpper = sequence.upper()
    window = seqUpper + seqUpper[:len(query) - 1] if circular and len(query) > 1 else seqUpper
    limitStart = seqLength if circular else seqLength - len(query) + 1
    hits: list[SequenceSearchHit] = []
    rcQuery = "" if moleculeType == "protein" else reverseComplementBases(query, moleculeType)
    searchForward = moleculeType == "protein" or strandFilter in ("both", "forward")
    # Skip reverse pass if querying an exact palindrome on both strands.
    searchReverse = moleculeType != "protein" and (
        strandFilter == "reverse" or (strandFilter == "both" and rcQuery != query)
    )

    for chunkStart in range(0, limitStart, _SEARCH_CHUNK_SIZE):
        if isCanceled is not None and isCanceled():
            raise InterruptedError("Sequence search was canceled.")
        chunkEnd = min(limitStart, chunkStart + _SEARCH_CHUNK_SIZE)
        remaining = maxHits + 1 - len(hits)
        if remaining <= 0:
            break
        if moleculeType == "protein":
            hits.extend(_matchProtein(
                window, query, seqLength, chunkStart, chunkEnd, effectiveMax, remaining, isCanceled,
                definiteOnly=definiteOnly,
            ))
        else:
            chunkHits: list[SequenceSearchHit] = []
            if searchForward:
                chunkHits.extend(_matchNucleic(
                    window, query, seqLength, chunkStart, chunkEnd,
                    1, moleculeType, effectiveMax, remaining, isCanceled,
                    definiteOnly=definiteOnly,
                ))
            if searchReverse:
                chunkHits.extend(_matchNucleic(
                    window, rcQuery, seqLength, chunkStart, chunkEnd,
                    -1, moleculeType, effectiveMax, remaining, isCanceled,
                    definiteOnly=definiteOnly,
                ))
            if len(chunkHits) > 1 and searchForward and searchReverse:
                chunkHits.sort(key=lambda hit: (hit.start, 0 if hit.strand == 1 else 1))
            hits.extend(chunkHits[:remaining])
        if len(hits) > maxHits:
            break

    truncated = len(hits) > maxHits
    if truncated:
        hits = hits[:maxHits]
    return SequenceSearchResult(query, tuple(hits), truncated, effectiveMax, "")


__all__ = (
    "MAX_SEARCH_HITS",
    "MAX_SEARCH_MISMATCHES",
    "MIN_MISMATCH_QUERY_LENGTH",
    "SequenceSearchHit",
    "SequenceSearchResult",
    "StrandFilter",
    "maxAllowedMismatches",
    "normalizeSearchQuery",
    "searchSequence",
)
