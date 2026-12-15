"""Offline circular-aware plasmid auto-annotation with optional pLannotate CLI hook."""

from __future__ import annotations

from collections import OrderedDict
from collections.abc import Callable, Sequence
from contextlib import closing
from dataclasses import dataclass
import logging
from math import isfinite
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys
from tempfile import TemporaryDirectory
from threading import RLock
from uuid import uuid4

from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Data import CodonTable
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation, UnknownPosition

from openplasmid.data import DATABASE_DIRECTORY
from openplasmid.domain.cds_annotations import CDS_ENDS
from openplasmid.domain.features import (
    ANNOTATION_CURATION_QUALIFIER,
    OFFLINE_MOTIF_CURATION,
    ORF_PREDICTION_CURATION,
)
from openplasmid.domain.primers import SavedPrimerPair
from openplasmid.domain.sequence import (
    ANNOTATION_TRAVERSAL_QUALIFIER,
    VALIDATED_ANNOTATION_TRAVERSAL,
    SequenceRevision,
)
from openplasmid.io.atomic_io import MAX_FILE_BYTES
from openplasmid.operations.alignment import runCancellableCommand
from openplasmid.operations.annotation_support import (
    AnnotationEdit,
    buildFeatureLocation,
    finishAnnotationEdit,
    revisionFeatureIds,
    validateFeatureType,
    validateLabel,
)
from openplasmid.operations.conversion import reverseComplementBases
from openplasmid.operations.offline_motifs import scanOfflineMotifs
from openplasmid.operations.orfs import OrfOptions, scanOrfs
from openplasmid.storage.sqlite_uri import checkSqliteSidecars, sqliteFileUri


DEFAULT_PLASMID_FEATURE_LIBRARY = DATABASE_DIRECTORY / "plasmid_features" / "plasmid_features.sqlite3"
_SHORT_KMER_SIZE = 9
_HOMOLOG_KMER_SIZE = 11
_AA_KMER_SIZE = 5
_MAX_SHORT_PROBES_PER_ENTRY = 16
_MAX_LONG_PROBES_PER_ENTRY = 24
_MAX_AA_PROBES_PER_ENTRY = 20
_COMPILED_CACHE_LIMIT = 4
_STANDARD_CODON_TO_AA: dict[str, str] = {
    **{codon.upper(): aa for codon, aa in CodonTable.unambiguous_dna_by_id[11].forward_table.items()},
    **{codon.upper(): "*" for codon in CodonTable.unambiguous_dna_by_id[11].stop_codons},
}


def _translateFrameFast(dna: str, offset: int = 0) -> str:
    """Translate one DNA reading frame quickly using sense codons without Seq allocations."""
    limit = len(dna) - 2
    if offset >= limit:
        return ""
    table = _STANDARD_CODON_TO_AA
    return "".join(table.get(dna[pos : pos + 3], "X") for pos in range(offset, limit, 3))


@dataclass(frozen=True, slots=True)
class PlasmidFeatureEntry:
    """One curated sequence-bearing reference feature from the offline plasmid library."""

    featureKey: str
    name: str
    featureType: str
    category: str
    sequence: str
    license: str
    sourceAttribution: str
    family: str = ""
    matchMode: str = "homolog"
    minIdentity: float = 0.90


@dataclass(frozen=True, slots=True)
class PlasmidFeatureHit:
    """One discovered feature match on a linear or circular DNA plasmid."""

    name: str
    featureType: str
    category: str
    start: int
    end: int
    strand: int
    identity: float
    wrapsOrigin: bool
    source: str
    note: str
    parts: tuple[tuple[int, int], ...] = ()
    family: str = ""
    extraQualifiers: tuple[tuple[str, tuple[str, ...]], ...] = ()


@dataclass(frozen=True, slots=True)
class PlasmidAnnotationResult:
    """Annotated SequenceRevision together with hit summary and engine notes."""

    annotatedRevision: SequenceRevision
    hits: tuple[PlasmidFeatureHit, ...]
    engine: str
    warnings: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class _CompiledEntry:
    entry: PlasmidFeatureEntry
    fwdSeq: str
    rcSeq: str
    qLen: int
    fwdExactAnchor: str
    rcExactAnchor: str
    anchorSize: int
    fwdProbes: tuple[tuple[int, str], ...]
    rcProbes: tuple[tuple[int, str], ...]
    aaSeq: str = ""
    aaLen: int = 0
    aaHasTerminalStop: bool = False
    aaProbes: tuple[tuple[int, str], ...] = ()


@dataclass(frozen=True, slots=True)
class _CompiledLibrary:
    entries: tuple[_CompiledEntry, ...]
    maxEntryLen: int
    shortAnchors9: frozenset[str]
    kmers11: frozenset[str]
    aaKmers5: frozenset[str] = frozenset()


_COMPILED_LIBRARY_CACHE: OrderedDict[tuple[str, int, int], _CompiledLibrary] = OrderedDict()
_COMPILED_CACHE_LOCK = RLock()


def _sampleProbes(seq: str, k: int = _HOMOLOG_KMER_SIZE, maxProbes: int = _MAX_SHORT_PROBES_PER_ENTRY) -> tuple[tuple[int, str], ...]:
    maxStart = len(seq) - k
    if maxStart < 0:
        return ()
    count = min(maxProbes, maxStart + 1)
    if count == 1:
        return ((0, seq[:k]),)
    positions = sorted({round(i * maxStart / (count - 1)) for i in range(count)})
    return tuple((pos, seq[pos : pos + k]) for pos in positions)


def loadPlasmidFeatureLibrary(path: Path = DEFAULT_PLASMID_FEATURE_LIBRARY) -> tuple[PlasmidFeatureEntry, ...]:
    """Read curated permissive plasmid features from SQLite."""
    sourcePath = Path(path).resolve()
    if not sourcePath.exists():
        return ()
    if not sourcePath.is_file():
        raise ValueError("The plasmid feature library path must identify a file.")
    if sourcePath.stat().st_size > MAX_FILE_BYTES:
        raise ValueError(f"The plasmid feature library exceeds the {MAX_FILE_BYTES // (1024 * 1024)} MiB file limit.")
    checkSqliteSidecars(sourcePath)
    try:
        with closing(sqlite3.connect(sqliteFileUri(sourcePath, "ro"), uri=True)) as conn:
            conn.execute("PRAGMA trusted_schema = OFF")
            conn.execute("PRAGMA query_only = ON")
            conn.execute("BEGIN")
            userVersion = int(conn.execute("PRAGMA user_version").fetchone()[0])
            if userVersion not in (0, 1):
                raise ValueError(f"Unsupported plasmid feature library schema version {userVersion}.")
            for objType, objName, rootpage in conn.execute("SELECT type, name, rootpage FROM sqlite_master"):
                if objType in ("table", "index") and not (
                    objType == "table" and (rootpage is None or rootpage == 0)
                ):
                    continue
                raise ValueError(f"Unsupported plasmid feature library schema object ({objType} {objName!r}).")
            pageCount = int(conn.execute("PRAGMA page_count").fetchone()[0])
            pageSize = int(conn.execute("PRAGMA page_size").fetchone()[0])
            if pageCount * pageSize > MAX_FILE_BYTES:
                raise ValueError(
                    f"The plasmid feature library exceeds the {MAX_FILE_BYTES // (1024 * 1024)} MiB database limit."
                )
            cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(plasmid_features)").fetchall()}
            hasExpanded = {"family", "match_mode", "min_identity"}.issubset(cols)
            if hasExpanded:
                rows = conn.execute(
                    "SELECT feature_key, name, feature_type, category, sequence, license, source_attribution, "
                    "family, match_mode, min_identity "
                    "FROM plasmid_features ORDER BY length_bp DESC, feature_key"
                ).fetchall()
                return tuple(
                    PlasmidFeatureEntry(
                        featureKey=str(r[0]),
                        name=str(r[1]),
                        featureType=str(r[2]),
                        category=str(r[3]),
                        sequence=str(r[4]).upper(),
                        license=str(r[5]),
                        sourceAttribution=str(r[6]),
                        family=str(r[7] or ""),
                        matchMode=str(r[8] or "homolog"),
                        minIdentity=float(r[9]) if r[9] is not None else 0.90,
                    )
                    for r in rows
                )
            rows = conn.execute(
                "SELECT feature_key, name, feature_type, category, sequence, license, source_attribution "
                "FROM plasmid_features ORDER BY length_bp DESC, feature_key"
            ).fetchall()
    except (sqlite3.Error, ValueError) as error:
        raise ValueError(f"Invalid plasmid feature library: {error}") from error
    return tuple(
        PlasmidFeatureEntry(
            featureKey=str(r[0]),
            name=str(r[1]),
            featureType=str(r[2]),
            category=str(r[3]),
            sequence=str(r[4]).upper(),
            license=str(r[5]),
            sourceAttribution=str(r[6]),
        )
        for r in rows
    )


def _getCompiledLibrary(path: Path) -> _CompiledLibrary:
    resolved = Path(path).resolve()
    if not resolved.is_file():
        return _CompiledLibrary((), 0, frozenset(), frozenset())
    stat = resolved.stat()
    cacheKey = (str(resolved), stat.st_mtime_ns, stat.st_size)
    with _COMPILED_CACHE_LOCK:
        cached = _COMPILED_LIBRARY_CACHE.get(cacheKey)
        if cached is not None:
            _COMPILED_LIBRARY_CACHE.move_to_end(cacheKey)
            return cached

    entries = loadPlasmidFeatureLibrary(resolved)
    compiledList: list[_CompiledEntry] = []
    shortSet9: set[str] = set()
    kmerSet11: set[str] = set()
    aaKmerSet5: set[str] = set()
    maxLen = 0
    for entry in entries:
        fwdSeq = entry.sequence.upper()
        rcSeq = reverseComplementBases(fwdSeq, "DNA")
        qLen = len(fwdSeq)
        if qLen > maxLen:
            maxLen = qLen
        if qLen >= 25:
            anchorSize = _HOMOLOG_KMER_SIZE
            fwdExactAnchor = fwdSeq[:anchorSize]
            rcExactAnchor = rcSeq[:anchorSize]
            kmerSet11.add(fwdExactAnchor)
            kmerSet11.add(rcExactAnchor)
        elif qLen >= _SHORT_KMER_SIZE:
            anchorSize = _SHORT_KMER_SIZE
            fwdExactAnchor = fwdSeq[:anchorSize]
            rcExactAnchor = rcSeq[:anchorSize]
            shortSet9.add(fwdExactAnchor)
            shortSet9.add(rcExactAnchor)
        else:
            anchorSize = 0
            fwdExactAnchor = ""
            rcExactAnchor = ""
        if entry.matchMode != "exact" and qLen >= 25:
            maxProbes = _MAX_LONG_PROBES_PER_ENTRY if qLen >= 240 else _MAX_SHORT_PROBES_PER_ENTRY
            fwdProbes = _sampleProbes(fwdSeq, _HOMOLOG_KMER_SIZE, maxProbes)
            rcProbes = _sampleProbes(rcSeq, _HOMOLOG_KMER_SIZE, maxProbes)
            for _qPos, kmer in fwdProbes:
                kmerSet11.add(kmer)
            for _qPos, kmer in rcProbes:
                kmerSet11.add(kmer)
        else:
            fwdProbes = ()
            rcProbes = ()
        aaSeq = ""
        aaLen = 0
        aaHasTerminalStop = False
        aaProbes: tuple[tuple[int, str], ...] = ()
        if entry.featureType == "CDS" and entry.matchMode != "exact" and qLen >= 90 and qLen % 3 == 0:
            rawAa = _translateFrameFast(fwdSeq, 0)
            aaHasTerminalStop = rawAa.endswith("*")
            aaCandidate = rawAa[:-1] if aaHasTerminalStop else rawAa
            if len(aaCandidate) >= 30 and "*" not in aaCandidate and "X" not in aaCandidate:
                aaSeq = aaCandidate
                aaLen = len(aaCandidate)
                aaProbes = _sampleProbes(aaSeq, _AA_KMER_SIZE, _MAX_AA_PROBES_PER_ENTRY)
                for _qPos, aaKmer in aaProbes:
                    aaKmerSet5.add(aaKmer)
        compiledList.append(_CompiledEntry(
            entry=entry,
            fwdSeq=fwdSeq,
            rcSeq=rcSeq,
            qLen=qLen,
            fwdExactAnchor=fwdExactAnchor,
            rcExactAnchor=rcExactAnchor,
            anchorSize=anchorSize,
            fwdProbes=fwdProbes,
            rcProbes=rcProbes,
            aaSeq=aaSeq,
            aaLen=aaLen,
            aaHasTerminalStop=aaHasTerminalStop,
            aaProbes=aaProbes,
        ))
    compiled = _CompiledLibrary(
        tuple(compiledList), maxLen, frozenset(shortSet9), frozenset(kmerSet11), frozenset(aaKmerSet5),
    )
    with _COMPILED_CACHE_LOCK:
        _COMPILED_LIBRARY_CACHE[cacheKey] = compiled
        _COMPILED_LIBRARY_CACHE.move_to_end(cacheKey)
        while len(_COMPILED_LIBRARY_CACHE) > _COMPILED_CACHE_LIMIT:
            _COMPILED_LIBRARY_CACHE.popitem(last=False)
    return compiled


def _buildKmerIndex(
    searchSeq: str,
    shortAnchors9: frozenset[str],
    kmers11: frozenset[str],
) -> tuple[dict[str, list[int]], dict[str, list[int]]]:
    kmerPositions9: dict[str, list[int]] = {}
    kmerPositions11: dict[str, list[int]] = {}
    seqLen = len(searchSeq)
    check9 = bool(shortAnchors9)
    check11 = bool(kmers11)
    if not (check9 or check11) or seqLen < _SHORT_KMER_SIZE:
        return kmerPositions9, kmerPositions11
    limit9 = seqLen - _SHORT_KMER_SIZE + 1
    limit11 = seqLen - _HOMOLOG_KMER_SIZE + 1
    for i in range(limit9):
        if check9:
            k9 = searchSeq[i : i + _SHORT_KMER_SIZE]
            if k9 in shortAnchors9:
                bucket9 = kmerPositions9.get(k9)
                if bucket9 is None:
                    kmerPositions9[k9] = [i]
                else:
                    bucket9.append(i)
        if check11 and i < limit11:
            k11 = searchSeq[i : i + _HOMOLOG_KMER_SIZE]
            if k11 in kmers11:
                bucket11 = kmerPositions11.get(k11)
                if bucket11 is None:
                    kmerPositions11[k11] = [i]
                else:
                    bucket11.append(i)
    return kmerPositions9, kmerPositions11


def _hitIntervals(
    start: int,
    end: int,
    wrap: bool,
    length: int,
    parts: tuple[tuple[int, int], ...] = (),
) -> tuple[tuple[int, int], ...]:
    if len(parts) >= 2:
        return parts
    if wrap or (end <= start and (start != 0 or end != 0)):
        segs: list[tuple[int, int]] = []
        if start < length:
            segs.append((start, length))
        if end > 0:
            segs.append((0, end))
        return tuple(segs)
    if start < end:
        return ((start, end),)
    return ()


def _hitSpanLength(hit: PlasmidFeatureHit, origLen: int) -> int:
    if len(hit.parts) >= 2:
        return sum(pe - ps for ps, pe in hit.parts)
    if hit.wrapsOrigin or (hit.end <= hit.start and (hit.start != 0 or hit.end != 0)):
        return max(0, origLen - hit.start) + hit.end
    return max(0, hit.end - hit.start)


def _overlapsSignificantly(
    aStart: int, aEnd: int, aWrap: bool,
    bStart: int, bEnd: int, bWrap: bool,
    length: int,
    *,
    aParts: tuple[tuple[int, int], ...] = (),
    bParts: tuple[tuple[int, int], ...] = (),
    threshold: float = 0.70,
) -> bool:
    ivA = _hitIntervals(aStart, aEnd, aWrap, length, aParts)
    ivB = _hitIntervals(bStart, bEnd, bWrap, length, bParts)
    if not ivA or not ivB:
        return False
    lenA = sum(pe - ps for ps, pe in ivA)
    lenB = sum(qe - qs for qs, qe in ivB)
    if lenA <= 0 or lenB <= 0:
        return False
    inter = 0
    for ps, pe in ivA:
        for qs, qe in ivB:
            ov = min(pe, qe) - max(ps, qs)
            if ov > 0:
                inter += ov
    return (inter / min(lenA, lenB)) >= threshold


def _scanExactEntryStrandHits(
    searchSeq: str,
    origLen: int,
    compiledEntry: _CompiledEntry,
    kmerPositions9: dict[str, list[int]],
    kmerPositions11: dict[str, list[int]],
    *,
    strand: int,
) -> tuple[list[PlasmidFeatureHit], list[tuple[int, int]]]:
    entry = compiledEntry.entry
    query = compiledEntry.fwdSeq if strand == 1 else compiledEntry.rcSeq
    qLen = compiledEntry.qLen
    if qLen == 0 or qLen > origLen:
        return [], []

    hits: list[PlasmidFeatureHit] = []
    exactRanges: list[tuple[int, int]] = []

    if compiledEntry.anchorSize == 0:
        pos = 0
        while True:
            found = searchSeq.find(query, pos)
            if found < 0 or found >= origLen:
                break
            wraps = found + qLen > origLen
            endPos = (found + qLen) % origLen if wraps else (found + qLen)
            if not any(
                _overlapsSignificantly(
                    exS, exE % origLen if exE > origLen else exE, exE > origLen,
                    found, endPos, wraps, origLen, threshold=0.01,
                )
                for exS, exE in exactRanges
            ):
                exactRanges.append((found, found + qLen))
                hits.append(PlasmidFeatureHit(
                    name=entry.name,
                    featureType=entry.featureType,
                    category=entry.category,
                    start=found,
                    end=endPos,
                    strand=strand,
                    identity=1.0,
                    wrapsOrigin=wraps,
                    source=entry.sourceAttribution,
                    note=f"Auto-annotated ({entry.category}; 100.0% identity; {entry.license})",
                    family=entry.family,
                ))
            pos = found + qLen
    else:
        anchor = compiledEntry.fwdExactAnchor if strand == 1 else compiledEntry.rcExactAnchor
        posIndex = kmerPositions11 if compiledEntry.anchorSize == _HOMOLOG_KMER_SIZE else kmerPositions9
        for found in posIndex.get(anchor, ()):
            if found >= origLen:
                break
            if not searchSeq.startswith(query, found):
                continue
            wraps = found + qLen > origLen
            endPos = (found + qLen) % origLen if wraps else (found + qLen)
            if any(
                _overlapsSignificantly(
                    exS, exE % origLen if exE > origLen else exE, exE > origLen,
                    found, endPos, wraps, origLen, threshold=0.01,
                )
                for exS, exE in exactRanges
            ):
                continue
            exactRanges.append((found, found + qLen))
            hits.append(PlasmidFeatureHit(
                name=entry.name,
                featureType=entry.featureType,
                category=entry.category,
                start=found,
                end=endPos,
                strand=strand,
                identity=1.0,
                wrapsOrigin=wraps,
                source=entry.sourceAttribution,
                note=f"Auto-annotated ({entry.category}; 100.0% identity; {entry.license})",
                family=entry.family,
            ))
    return hits, exactRanges


def _isCoveredByExactSpan(
    candStart: int,
    candEnd: int,
    qLen: int,
    spans: Sequence[tuple[int, int, int]],
) -> bool:
    for fStart, fEnd, fSpan in spans:
        if qLen <= fSpan / 0.65:
            ov = min(fEnd, candEnd) - max(fStart, candStart)
            if ov >= 0.65 * min(fSpan, qLen):
                return True
    return False


def _scanHomologEntryStrandHits(
    searchSeq: str,
    origLen: int,
    compiledEntry: _CompiledEntry,
    kmerPositions11: dict[str, list[int]],
    exactRanges: Sequence[tuple[int, int]],
    exactSpansByGroup: dict[str, list[tuple[int, int, int]]],
    *,
    strand: int,
    minIdentity: float,
    aligner: PairwiseAligner,
) -> list[PlasmidFeatureHit]:
    entry = compiledEntry.entry
    query = compiledEntry.fwdSeq if strand == 1 else compiledEntry.rcSeq
    qLen = compiledEntry.qLen
    if qLen < 25 or qLen > origLen or entry.matchMode == "exact":
        return []

    effectiveMinId = max(minIdentity, entry.minIdentity)
    probes = compiledEntry.fwdProbes if strand == 1 else compiledEntry.rcProbes
    rawSeeds: list[tuple[int, int]] = []
    for qPos, kmer in probes:
        positions = kmerPositions11.get(kmer)
        if not positions:
            continue
        for hitPos in positions:
            rawSeeds.append((hitPos - qPos, qPos))
    if not rawSeeds:
        return []

    maxDrift = max(24, int(qLen * 0.05))
    circularSearch = len(searchSeq) > origLen
    if circularSearch:
        rawSeeds = [((off % origLen), qp) for off, qp in rawSeeds]
    rawSeeds.sort()
    clusters: list[tuple[int, int, int]] = []  # (count, modalOffset, qSpan)
    cStart = 0
    rawLen = len(rawSeeds)
    while cStart < rawLen:
        anchorOff = rawSeeds[cStart][0]
        cEnd = cStart + 1
        while cEnd < rawLen and rawSeeds[cEnd][0] - anchorOff <= maxDrift:
            cEnd += 1
        cCount = cEnd - cStart
        minQ = rawSeeds[cStart][1]
        maxQ = minQ
        diagCounts: dict[int, int] = {}
        for idx in range(cStart, cEnd):
            off, qp = rawSeeds[idx]
            diagCounts[off] = diagCounts.get(off, 0) + 1
            if qp < minQ:
                minQ = qp
            if qp > maxQ:
                maxQ = qp
        modalOffset = max(diagCounts.items(), key=lambda kv: kv[1])[0]
        clusters.append((cCount, modalOffset, maxQ - minQ))
        cStart = cEnd

    minBucketSeeds = 3 if qLen >= 240 else (2 if qLen >= 45 else 1)
    if qLen >= 240:
        minProbeSpan = int(qLen * 0.72)
    elif qLen >= 120:
        minProbeSpan = int(qLen * 0.55)
    elif qLen >= 70:
        minProbeSpan = int(qLen * 0.45)
    else:
        minProbeSpan = 0
    strongClusterSpan = int(qLen * 0.35)
    ranked: list[tuple[int, int]] = []
    for cCount, modalOffset, qSpan in sorted(clusters, key=lambda item: item[0], reverse=True):
        if cCount < minBucketSeeds:
            continue
        if qSpan < minProbeSpan and not (cCount >= 4 and qSpan >= strongClusterSpan):
            continue
        # Wrap circular boundary neighbors near 0 / origLen into one candidate cluster.
        if circularSearch and any(
            min(abs(modalOffset - prevOff), origLen - abs(modalOffset - prevOff)) <= maxDrift
            for prevOff, _ in ranked
        ):
            continue
        ranked.append((modalOffset, cCount))
        if len(ranked) >= 64:
            break
    if not ranked:
        return []

    pruningSpans: list[tuple[int, int, int]] = []
    if entry.family:
        pruningSpans.extend(exactSpansByGroup.get(f"fam:{entry.family}", ()))
    if not (
        entry.featureType == "primer_bind"
        or (entry.featureType in ("regulatory", "protein_bind", "RBS") and qLen < 80)
        or ((entry.category == "tag" or entry.featureType == "sig_peptide") and qLen < 150)
    ):
        pruningSpans.extend(exactSpansByGroup.get(f"cat:{entry.category}", ()))
        if entry.featureType == "CDS" and qLen >= 150:
            pruningSpans.extend(exactSpansByGroup.get("cds", ()))

    margin = max(20, int(qLen * 0.08))
    minScoreFloor = (2.0 * effectiveMinId - 3.5 * (1.0 - effectiveMinId)) * qLen * 0.88
    homologHits: list[PlasmidFeatureHit] = []
    searchLen = len(searchSeq)
    for exactOffset, _count in ranked:
        if exactOffset >= origLen:
            continue
        candEnd = exactOffset + qLen
        if exactRanges and any(
            min(exE, candEnd) - max(exS, exactOffset) >= int(qLen * 0.50)
            for exS, exE in exactRanges
        ):
            continue
        if pruningSpans and _isCoveredByExactSpan(exactOffset, candEnd, qLen, pruningSpans):
            continue

        # Fast ungapped SNP path when direct slice meets effectiveMinId cleanly with anchored ends.
        if qLen >= 30 and 0 <= exactOffset < origLen and candEnd <= searchLen:
            windowSlice = searchSeq[exactOffset:candEnd]
            ungappedMatches = sum(map(str.__eq__, windowSlice, query))
            ungappedId = ungappedMatches / qLen
            if ungappedId >= effectiveMinId:
                edgeLeft = sum(map(str.__eq__, windowSlice[:6], query[:6]))
                edgeRight = sum(map(str.__eq__, windowSlice[-6:], query[-6:]))
                if edgeLeft >= 4 and edgeRight >= 4:
                    wraps = candEnd > origLen
                    endNorm = candEnd % origLen if wraps else candEnd
                    cand = PlasmidFeatureHit(
                        name=entry.name,
                        featureType=entry.featureType,
                        category=entry.category,
                        start=exactOffset,
                        end=endNorm,
                        strand=strand,
                        identity=ungappedId,
                        wrapsOrigin=wraps,
                        source=entry.sourceAttribution,
                        note=f"Auto-annotated ({entry.category}; {ungappedId * 100.0:.1f}% identity; {entry.license})",
                        family=entry.family,
                    )
                    if not any(
                        _overlapsSignificantly(
                            prev.start, prev.end, prev.wrapsOrigin,
                            cand.start, cand.end, cand.wrapsOrigin, origLen, threshold=0.50,
                        )
                        for prev in homologHits
                    ):
                        homologHits.append(cand)
                    continue

        winStart = max(0, exactOffset - margin)
        winEnd = min(searchLen, candEnd + margin)
        if winEnd - winStart < int(qLen * 0.85):
            continue
        window = searchSeq[winStart:winEnd]
        if aligner.score(window, query) < minScoreFloor:
            continue
        aln = next(iter(aligner.align(window, query)), None)
        if aln is None:
            continue
        alignedRef, alignedQry = aln.aligned
        if len(alignedRef) == 0:
            continue
        rStart = int(alignedRef[0][0])
        rEnd = int(alignedRef[-1][1])
        qStart = int(alignedQry[0][0])
        qEnd = int(alignedQry[-1][1])
        qCov = (qEnd - qStart) / qLen
        if qCov < 0.88:
            continue
        matches = 0
        for (rs, re), (qs, qe) in zip(alignedRef, alignedQry, strict=True):
            segLen = min(re - rs, qe - qs)
            matches += sum(1 for k in range(segLen) if window[rs + k] == query[qs + k])
        identity = matches / max(qLen, rEnd - rStart)
        if identity < effectiveMinId:
            continue
        absStart = winStart + rStart
        absEnd = winStart + rEnd
        extraQuals: tuple[tuple[str, tuple[str, ...]], ...] = ()
        if entry.featureType == "CDS" and (qStart > 0 or qEnd < qLen):
            qRightClip = qLen - qEnd
            extendedFull = False
            if qStart <= 15 and qRightClip <= 15:
                fullStart = absStart - qStart
                fullEnd = absEnd + qRightClip
                if circularSearch and fullStart < 0:
                    fullStart %= origLen
                    fullEnd = fullStart + (fullEnd - (absStart - qStart))
                if (
                    0 <= fullStart < origLen
                    and fullEnd <= searchLen
                    and fullStart + qStart >= 0
                ):
                    extLeft = (
                        searchSeq[fullStart : fullStart + qStart]
                        if qStart > 0
                        else ""
                    )
                    extRight = (
                        searchSeq[absEnd : absEnd + qRightClip]
                        if qRightClip > 0
                        else ""
                    )
                    if len(extLeft) == qStart and len(extRight) == qRightClip:
                        fullSlice = searchSeq[fullStart:fullEnd]
                        leftMatches = sum(map(str.__eq__, extLeft, query[:qStart]))
                        rightMatches = sum(map(str.__eq__, extRight, query[qEnd:]))
                        extDenom = max(qLen, (rEnd - rStart) + qStart + qRightClip)
                        extIdentity = (leftMatches + matches + rightMatches) / extDenom
                        coding = fullSlice if strand == 1 else reverseComplementBases(fullSlice, "DNA")
                        if (
                            extIdentity >= effectiveMinId
                            and len(coding) >= 6
                            and len(coding) % 3 == 0
                            and coding[:3] in ("ATG", "GTG", "TTG")
                            and coding[-3:] in ("TAA", "TAG", "TGA")
                            and not any(
                                coding[pos : pos + 3] in ("TAA", "TAG", "TGA")
                                for pos in range(3, len(coding) - 3, 3)
                            )
                        ):
                            absStart = fullStart
                            absEnd = fullEnd
                            identity = extIdentity
                            extendedFull = True
            if not extendedFull:
                clipped5 = qStart if strand == 1 else qRightClip
                clipped3 = qRightClip if strand == 1 else qStart
                ends: list[str] = []
                if clipped5 > 0:
                    ends.append("5prime")
                if clipped3 > 0:
                    ends.append("3prime")
                codonStart = ((3 - (clipped5 % 3)) % 3) + 1
                qualList: list[tuple[str, tuple[str, ...]]] = [("codon_start", (str(codonStart),))]
                if ends:
                    qualList.append((CDS_ENDS, tuple(ends)))
                extraQuals = tuple(qualList)
        if absStart >= origLen:
            continue
        wraps = absEnd > origLen
        endNorm = absEnd % origLen if wraps else absEnd
        if any(
            _overlapsSignificantly(
                exS, exE % origLen if exE > origLen else exE, exE > origLen,
                absStart, endNorm, wraps, origLen, threshold=0.50,
            )
            for exS, exE in exactRanges
        ):
            continue
        cand = PlasmidFeatureHit(
            name=entry.name,
            featureType=entry.featureType,
            category=entry.category,
            start=absStart,
            end=endNorm,
            strand=strand,
            identity=identity,
            wrapsOrigin=wraps,
            source=entry.sourceAttribution,
            note=f"Auto-annotated ({entry.category}; {identity * 100.0:.1f}% identity; {entry.license})",
            family=entry.family,
            extraQualifiers=extraQuals,
        )
        replaced = False
        keep = True
        for idx, prev in enumerate(homologHits):
            if _overlapsSignificantly(
                prev.start, prev.end, prev.wrapsOrigin,
                cand.start, cand.end, cand.wrapsOrigin, origLen, threshold=0.50,
            ):
                if cand.identity > prev.identity:
                    homologHits[idx] = cand
                    replaced = True
                else:
                    keep = False
                break
        if keep and not replaced:
            homologHits.append(cand)
    return homologHits


def _buildAaKmerIndex(frameAa: str, aaKmers5: frozenset[str]) -> dict[str, list[int]]:
    positions: dict[str, list[int]] = {}
    if not aaKmers5 or len(frameAa) < _AA_KMER_SIZE:
        return positions
    limit = len(frameAa) - _AA_KMER_SIZE + 1
    for i in range(limit):
        kmer = frameAa[i : i + _AA_KMER_SIZE]
        if kmer in aaKmers5:
            bucket = positions.get(kmer)
            if bucket is None:
                positions[kmer] = [i]
            elif len(bucket) < 128:
                bucket.append(i)
    return positions


def _aaDiagonalClusters(
    probes: tuple[tuple[int, str], ...],
    kmerIndex: dict[str, list[int]],
    minSupport: int,
) -> list[tuple[int, int]]:
    offsetCounts: dict[int, int] = {}
    for qPos, kmer in probes:
        hits = kmerIndex.get(kmer)
        if not hits:
            continue
        for rPos in hits:
            offset = rPos - qPos
            offsetCounts[offset] = offsetCounts.get(offset, 0) + 1
    if not offsetCounts:
        return []
    clusters: list[tuple[int, int]] = []
    used: set[int] = set()
    for offset, _count in sorted(offsetCounts.items(), key=lambda kv: kv[1], reverse=True):
        if offset in used:
            continue
        bestOffset = offset
        bestScore = 0
        total = 0
        for delta in range(-3, 4):
            candOff = offset + delta
            if candOff in offsetCounts:
                used.add(candOff)
                cnt = offsetCounts[candOff]
                total += cnt
                if cnt > bestScore:
                    bestScore = cnt
                    bestOffset = candOff
        if total >= minSupport and all(abs(bestOffset - prevOff) > 10 for prevOff, _ in clusters):
            clusters.append((bestOffset, total))
            if len(clusters) >= 16:
                break
    return clusters


def _scanProteinHomologHits(
    searchSeq: str,
    origLen: int,
    compiled: _CompiledLibrary,
    rawLibraryHits: Sequence[PlasmidFeatureHit],
    *,
    strands: tuple[int, ...],
    minIdentity: float,
    isCanceled: Callable[[], bool],
) -> list[PlasmidFeatureHit]:
    """Fallback translated protein homology search for codon-optimized CDS entries."""
    if not compiled.aaKmers5:
        return []
    searchLen = len(searchSeq)
    if searchLen < 90:
        return []

    coveredCdsByStrand: dict[int, list[tuple[int, int, bool]]] = {1: [], -1: []}
    for existing in rawLibraryHits:
        if existing.featureType == "CDS" and existing.strand in coveredCdsByStrand:
            coveredCdsByStrand[existing.strand].append(
                (existing.start, existing.end, existing.wrapsOrigin)
            )

    def _isCdsCoveredOnStrand(strand: int, start: int, endNorm: int, wraps: bool) -> bool:
        return any(
            _overlapsSignificantly(
                exS, exE, exW, start, endNorm, wraps, origLen, threshold=0.50,
            )
            for exS, exE, exW in coveredCdsByStrand[strand]
        )

    rcSearchSeq = reverseComplementBases(searchSeq, "DNA") if -1 in strands else ""
    frames: list[tuple[int, int, str, str, dict[str, list[int]]]] = []
    for strand in strands:
        strandDna = searchSeq if strand == 1 else rcSearchSeq
        for offset in (0, 1, 2):
            frameAa = _translateFrameFast(strandDna, offset)
            if len(frameAa) < _AA_KMER_SIZE:
                continue
            aaIdx = _buildAaKmerIndex(frameAa, compiled.aaKmers5)
            if aaIdx:
                frames.append((strand, offset, strandDna, frameAa, aaIdx))
    if not frames:
        return []

    aaAligner = PairwiseAligner()
    aaAligner.mode = "local"
    aaAligner.match_score = 2.0
    aaAligner.mismatch_score = -1.0
    aaAligner.open_gap_score = -4.0
    aaAligner.extend_gap_score = -1.0

    proteinHits: list[PlasmidFeatureHit] = []
    for compiledEntry in compiled.entries:
        if isCanceled():
            raise InterruptedError("Plasmid annotation canceled.")
        aaSeq = compiledEntry.aaSeq
        aaLen = compiledEntry.aaLen
        if aaLen < 30 or not compiledEntry.aaProbes:
            continue
        entry = compiledEntry.entry
        baseThreshold = min(minIdentity, entry.minIdentity)
        minAaId = max(0.85, min(0.90, baseThreshold - 0.05))
        minAaSupport = 1 if aaLen < 60 else 2
        marginAa = max(8, int(aaLen * 0.08))
        minScoreFloor = (2.0 * minAaId - 1.5 * (1.0 - minAaId)) * aaLen * 0.85
        entryHits: list[PlasmidFeatureHit] = []

        for strand, frameOffset, strandDna, frameAa, aaIdx in frames:
            frameAaLen = len(frameAa)
            if frameAaLen < int(aaLen * 0.85):
                continue
            clusters = _aaDiagonalClusters(compiledEntry.aaProbes, aaIdx, minAaSupport)
            if not clusters:
                continue
            for offsetAa, _support in clusters:
                estStartDna = frameOffset + 3 * max(0, offsetAa)
                estEndDna = frameOffset + 3 * min(frameAaLen, offsetAa + aaLen)
                if strand == 1:
                    estAbsStart, estAbsEnd = estStartDna, estEndDna
                else:
                    estAbsStart = searchLen - estEndDna
                    estAbsEnd = searchLen - estStartDna
                if estAbsStart >= origLen or estAbsEnd - estAbsStart > origLen:
                    continue
                estWraps = estAbsEnd > origLen
                estEndNorm = estAbsEnd % origLen if estWraps else estAbsEnd
                if _isCdsCoveredOnStrand(strand, estAbsStart, estEndNorm, estWraps):
                    continue

                absRStartAa: int | None = None
                absREndAa: int | None = None
                qStartAa = 0
                qEndAa = aaLen
                aaIdentity = 0.0

                # Fast ungapped protein identity path.
                if 0 <= offsetAa and offsetAa + aaLen <= frameAaLen:
                    sliceAa = frameAa[offsetAa : offsetAa + aaLen]
                    if "*" not in sliceAa and "X" not in sliceAa:
                        matches = sum(map(str.__eq__, sliceAa, aaSeq))
                        if (
                            aaSeq[0] == "M"
                            and sliceAa[0] in ("V", "L")
                            and strandDna[frameOffset + 3 * offsetAa : frameOffset + 3 * offsetAa + 3] in ("GTG", "TTG")
                        ):
                            matches += 1
                        ungappedId = matches / aaLen
                        if ungappedId >= minAaId:
                            absRStartAa = offsetAa
                            absREndAa = offsetAa + aaLen
                            aaIdentity = ungappedId

                if absRStartAa is None:
                    winStartAa = max(0, offsetAa - marginAa)
                    winEndAa = min(frameAaLen, offsetAa + aaLen + marginAa)
                    if winEndAa - winStartAa < int(aaLen * 0.85):
                        continue
                    windowAa = frameAa[winStartAa:winEndAa]
                    if aaAligner.score(windowAa, aaSeq) < minScoreFloor:
                        continue
                    aln = next(iter(aaAligner.align(windowAa, aaSeq)), None)
                    if aln is None:
                        continue
                    alignedRef, alignedQry = aln.aligned
                    if len(alignedRef) == 0:
                        continue
                    rStart = int(alignedRef[0][0])
                    rEnd = int(alignedRef[-1][1])
                    qStart = int(alignedQry[0][0])
                    qEnd = int(alignedQry[-1][1])
                    if (qEnd - qStart) / aaLen < 0.85:
                        continue
                    alignedWindowSlice = windowAa[rStart:rEnd]
                    if "*" in alignedWindowSlice or "X" in alignedWindowSlice:
                        continue
                    matches = 0
                    for (rs, re), (qs, qe) in zip(alignedRef, alignedQry, strict=True):
                        segLen = min(re - rs, qe - qs)
                        matches += sum(1 for k in range(segLen) if windowAa[rs + k] == aaSeq[qs + k])
                    candId = matches / max(aaLen, rEnd - rStart)
                    if candId < minAaId:
                        continue
                    absRStartAa = winStartAa + rStart
                    absREndAa = winStartAa + rEnd
                    qStartAa = qStart
                    qEndAa = qEnd
                    aaIdentity = candId
                    # Extend cleanly by up to 5 terminal codons when flush and free of stops.
                    qRightClip = aaLen - qEndAa
                    if 0 < qStartAa <= 5 and absRStartAa >= qStartAa:
                        extLeft = frameAa[absRStartAa - qStartAa : absRStartAa]
                        if "*" not in extLeft and "X" not in extLeft:
                            extMatches = sum(map(str.__eq__, extLeft, aaSeq[:qStartAa]))
                            if (
                                aaSeq[0] == "M"
                                and extLeft[0] in ("V", "L")
                                and strandDna[
                                    frameOffset + 3 * (absRStartAa - qStartAa)
                                    : frameOffset + 3 * (absRStartAa - qStartAa) + 3
                                ] in ("GTG", "TTG")
                            ):
                                extMatches += 1
                            extDenom = max(aaLen, (absREndAa - absRStartAa) + qStartAa)
                            if (matches + extMatches) / extDenom >= minAaId:
                                matches += extMatches
                                absRStartAa -= qStartAa
                                qStartAa = 0
                                aaIdentity = matches / extDenom
                    if 0 < qRightClip <= 5 and absREndAa + qRightClip <= frameAaLen:
                        extRight = frameAa[absREndAa : absREndAa + qRightClip]
                        if "*" not in extRight and "X" not in extRight:
                            extMatches = sum(map(str.__eq__, extRight, aaSeq[qEndAa:]))
                            extDenom = max(aaLen, (absREndAa - absRStartAa) + qRightClip)
                            if (matches + extMatches) / extDenom >= minAaId:
                                matches += extMatches
                                absREndAa += qRightClip
                                qEndAa = aaLen
                                aaIdentity = matches / extDenom

                assert absRStartAa is not None and absREndAa is not None
                dnaLocalStart = frameOffset + 3 * absRStartAa
                dnaLocalEnd = frameOffset + 3 * absREndAa
                if (
                    compiledEntry.aaHasTerminalStop
                    and qEndAa == aaLen
                    and dnaLocalEnd + 3 <= searchLen
                    and strandDna[dnaLocalEnd : dnaLocalEnd + 3] in ("TAA", "TAG", "TGA")
                ):
                    dnaLocalEnd += 3

                if strand == 1:
                    absStart, absEnd = dnaLocalStart, dnaLocalEnd
                else:
                    absStart = searchLen - dnaLocalEnd
                    absEnd = searchLen - dnaLocalStart

                if absStart < 0 or absStart >= origLen or absEnd - absStart > origLen:
                    continue
                wraps = absEnd > origLen
                endNorm = absEnd % origLen if wraps else absEnd
                if _isCdsCoveredOnStrand(strand, absStart, endNorm, wraps):
                    continue

                extraQuals: tuple[tuple[str, tuple[str, ...]], ...] = ()
                if qStartAa > 0 or qEndAa < aaLen:
                    ends: list[str] = []
                    if qStartAa > 0:
                        ends.append("5prime")
                    if qEndAa < aaLen:
                        ends.append("3prime")
                    extraQuals = (("codon_start", ("1",)), (CDS_ENDS, tuple(ends)))

                cand = PlasmidFeatureHit(
                    name=entry.name,
                    featureType="CDS",
                    category=entry.category,
                    start=absStart,
                    end=endNorm,
                    strand=strand,
                    identity=aaIdentity,
                    wrapsOrigin=wraps,
                    source=entry.sourceAttribution,
                    note=f"Auto-annotated by protein homology ({entry.category}; {aaIdentity * 100.0:.1f}% AA identity; {entry.license})",
                    family=entry.family,
                    extraQualifiers=extraQuals,
                )
                replaced = False
                keep = True
                for idx, prev in enumerate(entryHits):
                    if (
                        prev.strand == strand
                        and _overlapsSignificantly(
                            prev.start, prev.end, prev.wrapsOrigin,
                            absStart, endNorm, wraps, origLen, threshold=0.50,
                        )
                    ):
                        if cand.identity > prev.identity:
                            entryHits[idx] = cand
                            replaced = True
                        else:
                            keep = False
                        break
                if keep and not replaced:
                    entryHits.append(cand)
        proteinHits.extend(entryHits)
    return proteinHits


def _isShortTagOrSignal(hit: PlasmidFeatureHit, span: int) -> bool:
    return (hit.category == "tag" or hit.featureType == "sig_peptide") and span < 150


def _isShortRegulatoryElement(hit: PlasmidFeatureHit, span: int) -> bool:
    return hit.featureType in ("regulatory", "protein_bind", "RBS") and span < 80


def _libraryHitsCompete(
    a: PlasmidFeatureHit, b: PlasmidFeatureHit, origLen: int,
) -> tuple[bool, float]:
    spanA = _hitSpanLength(a, origLen)
    spanB = _hitSpanLength(b, origLen)
    if a.featureType == "primer_bind" or b.featureType == "primer_bind":
        return (a.featureType == "primer_bind" and b.featureType == "primer_bind" and a.strand == b.strand), 0.70
    if _isShortRegulatoryElement(a, spanA) or _isShortRegulatoryElement(b, spanB):
        return (_isShortRegulatoryElement(a, spanA) and _isShortRegulatoryElement(b, spanB)), 0.60
    if _isShortTagOrSignal(a, spanA) or _isShortTagOrSignal(b, spanB):
        return (_isShortTagOrSignal(a, spanA) and _isShortTagOrSignal(b, spanB)), 0.60
    competes = (
        (bool(a.family) and a.family == b.family)
        or a.category == b.category
        or (a.featureType == "CDS" and b.featureType == "CDS" and spanA >= 150 and spanB >= 150)
    )
    return competes, 0.60


def _deduplicateLibraryHits(
    rawHits: Sequence[PlasmidFeatureHit], origLen: int,
) -> list[PlasmidFeatureHit]:
    ranked = sorted(
        rawHits,
        key=lambda h: (_hitSpanLength(h, origLen), round(h.identity, 6), h.name),
        reverse=True,
    )
    accepted: list[PlasmidFeatureHit] = []
    for cand in ranked:
        candSpan = _hitSpanLength(cand, origLen)
        competingIndices: list[int] = []
        subsumed = False
        for idx, existing in enumerate(accepted):
            competes, threshold = _libraryHitsCompete(existing, cand, origLen)
            if not competes:
                continue
            if not _overlapsSignificantly(
                existing.start, existing.end, existing.wrapsOrigin,
                cand.start, cand.end, cand.wrapsOrigin, origLen,
                aParts=existing.parts, bParts=cand.parts, threshold=threshold,
            ):
                continue
            exSpan = _hitSpanLength(existing, origLen)
            shorter = min(candSpan, exSpan)
            longer = max(candSpan, exSpan)
            if shorter >= 0.65 * longer and cand.identity > existing.identity + 1e-6:
                competingIndices.append(idx)
            else:
                subsumed = True
                break
        if subsumed:
            continue
        for idx in reversed(competingIndices):
            del accepted[idx]
        accepted.append(cand)
    return accepted


def _normalizePartsSpan(parts: Sequence[tuple[int, int]], origLen: int) -> tuple[int, int, bool]:
    """Normalize multi-part span endpoints into (start, end, wrapsOrigin) for both +1 and -1 strands."""
    if len(parts) == 1:
        return parts[0][0], parts[0][1], False
    if len(parts) == 2:
        if parts[0][0] == 0 and parts[1][1] == origLen:
            return parts[1][0], parts[0][1], True
        if parts[0][1] == origLen and parts[1][0] == 0:
            return parts[0][0], parts[1][1], True
    return min(s for s, _ in parts), max(e for _, e in parts), False


def _exactLocationKey(
    featureType: str,
    location,
) -> tuple[str, tuple[tuple[int, int], ...], int | None] | None:
    """Return a hashable exact coordinate key for deduplication, or None for unresolved bounds."""
    if location is None:
        return None
    coords: list[tuple[int, int]] = []
    for part in location.parts:
        if isinstance(part.start, UnknownPosition) or isinstance(part.end, UnknownPosition):
            return None
        try:
            coords.append((int(part.start), int(part.end)))
        except TypeError:
            return None
    return (featureType, tuple(coords), location.strand)


def _normalizeAnnotationLabel(label: str) -> str:
    return "".join(ch for ch in label.casefold() if ch.isalnum())


def _isDuplicateOfExistingAnnotation(
    hit: PlasmidFeatureHit,
    revision: SequenceRevision,
    origLen: int,
) -> bool:
    """Return True if a candidate hit substantially duplicates an existing non-source feature."""
    hitIntervals = _hitIntervals(hit.start, hit.end, hit.wrapsOrigin, origLen, hit.parts)
    if not hitIntervals:
        return False
    hitLen = sum(pe - ps for ps, pe in hitIntervals)
    if hitLen <= 0:
        return False
    hitLabelNorm = _normalizeAnnotationLabel(hit.name)
    for feat in revision.features:
        if feat.type.casefold() == "source":
            continue
        if revision.hasUnverifiedFeatureTraversal(feat):
            continue
        if (
            hit.strand in (1, -1)
            and feat.strand in (1, -1)
            and hit.strand != feat.strand
        ):
            continue
        featParts = [
            (int(p.start), int(p.end))
            for p in feat.parts
            if p.isSelectable and p.start is not None and p.end is not None
        ]
        if not featParts:
            continue
        featLen = sum(pe - ps for ps, pe in featParts)
        if featLen <= 0:
            continue
        inter = 0
        for ps, pe in hitIntervals:
            for qs, qe in featParts:
                ov = min(pe, qe) - max(ps, qs)
                if ov > 0:
                    inter += ov
        if inter <= 0:
            continue
        featLabelNorm = _normalizeAnnotationLabel(feat.displayLabel)
        sameLabel = bool(hitLabelNorm and hitLabelNorm == featLabelNorm)
        compatibleType = (
            hit.featureType == feat.type
            or {hit.featureType, feat.type} <= {"CDS", "gene"}
            or sameLabel
        )
        if not compatibleType:
            continue
        if hit.category == "orf" and feat.type in ("CDS", "gene") and (inter / hitLen) >= 0.70:
            return True
        if (inter / max(hitLen, featLen)) >= 0.80:
            return True
    return False


def _tryPlannotateCli(
    revision: SequenceRevision,
    timeoutSeconds: float = 120.0,
    *,
    isCanceled: Callable[[], bool] | None = None,
    warningsOut: list[str] | None = None,
) -> SequenceRevision | None:
    """Optionally run external pLannotate CLI if installed on PATH and explicitly requested."""
    if isCanceled is not None and isCanceled():
        raise InterruptedError("Plasmid annotation canceled.")
    exe = shutil.which("plannotate")
    if not exe:
        if warningsOut is not None:
            warningsOut.append("pLannotate CLI not found on PATH; using built-in offline plasmid feature library.")
        return None
    try:
        with TemporaryDirectory(
            prefix="openplasmid-plannotate-",
            ignore_cleanup_errors=(sys.platform == "win32"),
        ) as tmpDir:
            tmp = Path(tmpDir)
            inFasta = tmp / "input.fasta"
            inFasta.write_text(f">input\n{revision.sequence}\n", encoding="utf-8")
            cmd = [exe, "batch", "-i", str(inFasta), "-o", str(tmp), "-f", "annotated"]
            if revision.topology == "linear":
                cmd.append("--linear")
            proc = runCancellableCommand(
                cmd,
                timeoutSeconds=timeoutSeconds,
                isCanceled=isCanceled,
                cancelMessage="Plasmid annotation canceled.",
            )
            if proc.returncode != 0:
                if warningsOut is not None:
                    warningsOut.append(
                        f"pLannotate CLI failed (exit {proc.returncode}); using built-in offline plasmid feature library."
                    )
                return None
            gbFiles = list(tmp.glob("*.gbk")) + list(tmp.glob("*.gb"))
            if not gbFiles:
                if warningsOut is not None:
                    warningsOut.append(
                        "pLannotate CLI produced no GenBank output; using built-in offline plasmid feature library."
                    )
                return None
            if gbFiles[0].stat().st_size > MAX_FILE_BYTES:
                if warningsOut is not None:
                    warningsOut.append(
                        "pLannotate CLI output exceeded the file size limit; using built-in offline plasmid feature library."
                    )
                return None
            with gbFiles[0].open("r", encoding="utf-8", errors="replace") as handle:
                rec = SeqIO.read(handle, "genbank")
            if str(rec.seq).upper() != revision.sequence.upper():
                if warningsOut is not None:
                    warningsOut.append(
                        "pLannotate CLI returned a modified sequence; using built-in offline plasmid feature library."
                    )
                return None
            rec.name = revision.name
            rec.id = revision.recordId
            rec.annotations["topology"] = revision.topology or "circular"
            if revision.moleculeDeclaration is None:
                rec.annotations.pop("molecule_type", None)
            else:
                rec.annotations["molecule_type"] = revision.moleculeDeclaration
            if revision.duplexGeometry is not None:
                filteredFeatures = []
                for feat in rec.features:
                    loc = feat.location
                    if loc is None:
                        filteredFeatures.append(feat)
                        continue
                    parts = []
                    validBounds = True
                    for part in loc.parts:
                        if isinstance(part.start, UnknownPosition) or isinstance(part.end, UnknownPosition):
                            validBounds = False
                            break
                        try:
                            parts.append((int(part.start), int(part.end)))
                        except TypeError:
                            validBounds = False
                            break
                    if not validBounds or loc.strand not in (1, -1) or revision.containsStrandParts(tuple(parts), loc.strand):
                        filteredFeatures.append(feat)
                rec.features = filteredFeatures
            existingRec = revision.toSeqRecord(preserveTraversalEvidence=True, resolveSnapgeneDirection=True)
            if existingRec.features:
                extKeys = {
                    k for f in rec.features
                    if (k := _exactLocationKey(f.type, f.location)) is not None
                }
                preserved = [
                    f for f in existingRec.features
                    if (k := _exactLocationKey(f.type, f.location)) is None or k not in extKeys
                ]
                if preserved:
                    rec.features = [*preserved, *rec.features]
            if isCanceled is not None and isCanceled():
                raise InterruptedError("Plasmid annotation canceled.")
            return SequenceRevision.fromSeqRecord(
                rec,
                moleculeType="DNA",
                sourceArtifactId=revision.sourceArtifactId,
                sourceOrdinal=revision.sourceOrdinal,
                sourcePath=revision.sourcePath,
                sourceFormat=revision.sourceFormat,
                duplexGeometry=revision.duplexGeometry,
                methylation=revision.methylation,
            )
    except InterruptedError:
        raise
    except subprocess.TimeoutExpired:
        if warningsOut is not None:
            warningsOut.append(
                f"pLannotate CLI timed out after {timeoutSeconds:.0f} s; using built-in offline plasmid feature library."
            )
        return None
    except OSError as error:
        if warningsOut is not None:
            warningsOut.append(
                f"pLannotate CLI execution failed ({error}); using built-in offline plasmid feature library."
            )
        return None
    except ValueError as error:
        if warningsOut is not None:
            warningsOut.append(
                f"pLannotate CLI returned invalid GenBank output ({error}); using built-in offline plasmid feature library."
            )
        return None


def annotatePlasmid(
    revision: SequenceRevision,
    *,
    libraryPath: Path = DEFAULT_PLASMID_FEATURE_LIBRARY,
    savedPrimers: Sequence[SavedPrimerPair] = (),
    minIdentity: float = 0.90,
    includeLibrary: bool = True,
    includeMotifs: bool = True,
    includeOrfs: bool = True,
    usePlannotate: bool = False,
    isCanceled: Callable[[], bool] | None = None,
) -> PlasmidAnnotationResult:
    """Auto-annotate common plasmid features (origins, resistance, promoters, terminators, reporters, ORFs)."""
    if revision.moleculeType != "DNA":
        raise ValueError("Plasmid auto-annotation requires a DNA sequence.")
    if type(minIdentity) not in (int, float) or not isfinite(minIdentity) or not 0.0 < float(minIdentity) <= 1.0:
        raise ValueError("minIdentity must be a finite number in (0.0, 1.0].")
    minIdentity = float(minIdentity)
    canceled = isCanceled if isCanceled is not None else (lambda: False)
    warnings: list[str] = []

    if usePlannotate:
        if canceled():
            raise InterruptedError("Plasmid annotation canceled.")
        cliWarnings: list[str] = []
        extAnnotated = _tryPlannotateCli(revision, isCanceled=canceled, warningsOut=cliWarnings)
        if extAnnotated is not None:
            return PlasmidAnnotationResult(
                annotatedRevision=extAnnotated,
                hits=(),
                engine="pLannotate CLI",
                warnings=(),
            )
        warnings.append(
            cliWarnings[0]
            if cliWarnings
            else "pLannotate CLI did not return annotations; using built-in offline plasmid feature library."
        )

    seq = revision.sequence.upper()
    origLen = len(seq)
    circular = revision.topology == "circular"
    isSingleStrand = revision.strandState == "single"
    strands = (1,) if isSingleStrand else (1, -1)

    rawLibraryHits: list[PlasmidFeatureHit] = []
    if includeLibrary:
        compiled = _getCompiledLibrary(libraryPath)
        maxEntryLen = compiled.maxEntryLen
        searchSeq = (seq + seq[: min(origLen, maxEntryLen)]) if circular else seq
        kmerPositions9, kmerPositions11 = _buildKmerIndex(
            searchSeq, compiled.shortAnchors9, compiled.kmers11,
        )

        aligner = PairwiseAligner()
        aligner.mode = "local"
        aligner.match_score = 2.0
        aligner.mismatch_score = -2.0
        aligner.open_gap_score = -4.0
        aligner.extend_gap_score = -1.0

        exactRangesByKey: dict[tuple[str, int], list[tuple[int, int]]] = {}
        exactSpansByGroup: dict[str, list[tuple[int, int, int]]] = {}
        for compiledEntry in compiled.entries:
            if canceled():
                raise InterruptedError("Plasmid annotation canceled.")
            entry = compiledEntry.entry
            qLen = compiledEntry.qLen
            isLayerIsolated = (
                entry.featureType == "primer_bind"
                or (entry.featureType in ("regulatory", "protein_bind", "RBS") and qLen < 80)
                or ((entry.category == "tag" or entry.featureType == "sig_peptide") and qLen < 150)
            )
            for strand in strands:
                exHits, exRanges = _scanExactEntryStrandHits(
                    searchSeq,
                    origLen,
                    compiledEntry,
                    kmerPositions9,
                    kmerPositions11,
                    strand=strand,
                )
                if exHits:
                    rawLibraryHits.extend(exHits)
                    exactRangesByKey[(entry.featureKey, strand)] = exRanges
                    for exS, exE in exRanges:
                        spanTuple = (exS, exE, exE - exS)
                        if entry.family:
                            exactSpansByGroup.setdefault(f"fam:{entry.family}", []).append(spanTuple)
                        if not isLayerIsolated:
                            exactSpansByGroup.setdefault(f"cat:{entry.category}", []).append(spanTuple)
                            if entry.featureType == "CDS" and qLen >= 150:
                                exactSpansByGroup.setdefault("cds", []).append(spanTuple)

        for compiledEntry in compiled.entries:
            if canceled():
                raise InterruptedError("Plasmid annotation canceled.")
            if compiledEntry.entry.matchMode == "exact" or compiledEntry.qLen < 25:
                continue
            for strand in strands:
                rawLibraryHits.extend(_scanHomologEntryStrandHits(
                    searchSeq,
                    origLen,
                    compiledEntry,
                    kmerPositions11,
                    exactRangesByKey.get((compiledEntry.entry.featureKey, strand), ()),
                    exactSpansByGroup,
                    strand=strand,
                    minIdentity=minIdentity,
                    aligner=aligner,
                ))

        rawLibraryHits.extend(_scanProteinHomologHits(
            searchSeq,
            origLen,
            compiled,
            rawLibraryHits,
            strands=strands,
            minIdentity=minIdentity,
            isCanceled=canceled,
        ))

    acceptedHits = _deduplicateLibraryHits(rawLibraryHits, origLen)

    if canceled():
        raise InterruptedError("Plasmid annotation canceled.")
    precomputedOrfs: tuple = ()
    if includeMotifs or includeOrfs:
        try:
            precomputedOrfs = scanOrfs(
                revision,
                options=OrfOptions(minimumAa=20, includeNoStop=True),
                isCanceled=canceled,
            ).candidates
        except (ValueError, RuntimeError) as error:
            logging.getLogger("openplasmid").warning("ORF scan skipped during plasmid annotation: %s", error)
            warnings.append(f"ORF scan skipped: {error}")

    # Supplement with offline motif scanner (epitope tags, recombination sites, saved primers, DNA motifs).
    if includeMotifs:
        if canceled():
            raise InterruptedError("Plasmid annotation canceled.")
        try:
            motifHits = scanOfflineMotifs(
                revision,
                savedPrimerPairs=tuple(savedPrimers),
                includeDnaMotifs=True,
                precomputedOrfs=precomputedOrfs,
                isCanceled=canceled,
            ).hits
        except (ValueError, RuntimeError) as error:
            logging.getLogger("openplasmid").warning("Offline motif scan skipped during plasmid annotation: %s", error)
            warnings.append(f"Offline motif scan skipped: {error}")
            motifHits = ()
        for mHit in motifHits:
            if not mHit.parts:
                continue
            mStart, mEnd, mWrap = _normalizePartsSpan(mHit.parts, origLen)
            mStrand = mHit.strand if mHit.strand in (1, -1) else 1
            if isSingleStrand and mStrand == -1:
                continue
            mParts = tuple(mHit.parts) if len(mHit.parts) > 2 or (len(mHit.parts) == 2 and not mWrap) else ()
            if mHit.category == "peptide_tag" or mHit.featureType == "sig_peptide":
                overlapsExisting = any(
                    (
                        ex.category == "peptide_tag"
                        or ex.featureType == "sig_peptide"
                        or (ex.category == "tag" and _hitSpanLength(ex, origLen) < 150)
                    )
                    and _overlapsSignificantly(
                        ex.start, ex.end, ex.wrapsOrigin, mStart, mEnd, mWrap, origLen,
                        aParts=ex.parts, bParts=tuple(mHit.parts), threshold=0.60,
                    )
                    for ex in acceptedHits
                )
            elif mHit.featureType == "primer_bind":
                overlapsExisting = any(
                    ex.featureType == "primer_bind"
                    and ex.strand == mStrand
                    and _overlapsSignificantly(
                        ex.start, ex.end, ex.wrapsOrigin, mStart, mEnd, mWrap, origLen,
                        aParts=ex.parts, bParts=tuple(mHit.parts), threshold=0.70,
                    )
                    for ex in acceptedHits
                )
            elif mHit.category == "dna_motif":
                overlapsExisting = any(
                    (
                        ex.strand == mStrand
                        or ex.strand not in (1, -1)
                        or mStrand not in (1, -1)
                    )
                    and (
                        ex.featureType == mHit.featureType
                        or {ex.featureType, mHit.featureType} <= {
                            "promoter", "regulatory", "protein_bind", "misc_recomb", "polyA_signal",
                        }
                    )
                    and _overlapsSignificantly(
                        ex.start, ex.end, ex.wrapsOrigin, mStart, mEnd, mWrap, origLen,
                        aParts=ex.parts, bParts=tuple(mHit.parts), threshold=0.70,
                    )
                    for ex in acceptedHits
                )
            else:
                overlapsExisting = any(
                    _overlapsSignificantly(
                        ex.start, ex.end, ex.wrapsOrigin, mStart, mEnd, mWrap, origLen,
                        aParts=ex.parts, bParts=tuple(mHit.parts), threshold=0.70,
                    )
                    for ex in acceptedHits
                )
            if not overlapsExisting:
                acceptedHits.append(PlasmidFeatureHit(
                    name=mHit.label,
                    featureType=mHit.featureType,
                    category=mHit.category,
                    start=mStart,
                    end=mEnd,
                    strand=mStrand,
                    identity=1.0,
                    wrapsOrigin=mWrap,
                    source="OpenPlasmid offline motifs",
                    note=f"Offline motif match ({mHit.category})",
                    parts=mParts,
                    extraQualifiers=mHit.extraQualifiers,
                ))

    # Fallback: add non-overlapping single-lap coding ORFs >= 300 bp (>= 100 aa).
    if canceled():
        raise InterruptedError("Plasmid annotation canceled.")
    if includeOrfs:
        orfs = tuple(orf for orf in precomputedOrfs if orf.lengthAa >= 100)
        for orfIdx, orf in enumerate(orfs, 1):
            if isSingleStrand and orf.strand == -1:
                continue
            if sum(pe - ps for ps, pe in orf.parts) > origLen:
                continue
            oStart, oEnd, oWrap = _normalizePartsSpan(orf.parts, origLen)
            if any(
                ex.featureType == "CDS"
                and _overlapsSignificantly(
                    ex.start, ex.end, ex.wrapsOrigin, oStart, oEnd, oWrap, origLen,
                    aParts=ex.parts, bParts=tuple(orf.parts),
                )
                for ex in acceptedHits
            ):
                continue
            acceptedHits.append(PlasmidFeatureHit(
                name=f"ORF_{orfIdx} ({orf.lengthAa} aa)",
                featureType="CDS",
                category="orf",
                start=oStart,
                end=oEnd,
                strand=orf.strand,
                identity=1.0,
                wrapsOrigin=oWrap,
                source="OpenPlasmid ORF scan",
                note=f"Predicted open reading frame ({orf.lengthAa} aa)",
                parts=tuple(orf.parts) if len(orf.parts) > 2 or (len(orf.parts) == 2 and not oWrap) else (),
            ))

    if revision.features:
        acceptedHits = [
            hit
            for hit in acceptedHits
            if not _isDuplicateOfExistingAnnotation(hit, revision, origLen)
        ]

    if canceled():
        raise InterruptedError("Plasmid annotation canceled.")

    # Build annotated SeqRecord preserving existing metadata, traversal safeguards, and physical geometry.
    baseRec = revision.toSeqRecord(preserveTraversalEvidence=True, resolveSnapgeneDirection=True)
    if revision.moleculeDeclaration is None:
        baseRec.annotations.pop("molecule_type", None)
    existingKeys = {
        key
        for f in baseRec.features
        if (key := _exactLocationKey(f.type, f.location)) is not None
    }
    for hit in sorted(acceptedHits, key=lambda h: (h.start, h.name)):
        if len(hit.parts) >= 2:
            hitParts = tuple((pStart, max(pStart + 1, pEnd)) for pStart, pEnd in hit.parts)
            loc = CompoundLocation([
                SimpleLocation(pStart, pEnd, strand=hit.strand)
                for pStart, pEnd in hitParts
            ])
        elif hit.wrapsOrigin and circular:
            if hit.strand == -1:
                hitParts = ((0, hit.end), (hit.start, origLen))
            else:
                hitParts = ((hit.start, origLen), (0, hit.end))
            loc = CompoundLocation([
                SimpleLocation(pStart, pEnd, strand=hit.strand)
                for pStart, pEnd in hitParts
            ])
        else:
            hitParts = ((hit.start, max(hit.start + 1, hit.end)),)
            loc = SimpleLocation(hitParts[0][0], hitParts[0][1], strand=hit.strand)
        if hit.strand in (1, -1) and not revision.containsStrandParts(hitParts, hit.strand):
            continue
        key = _exactLocationKey(hit.featureType, loc)
        assert key is not None
        if key in existingKeys:
            continue
        existingKeys.add(key)
        curationKind = ORF_PREDICTION_CURATION if hit.category == "orf" else OFFLINE_MOTIF_CURATION
        qualifiers: dict[str, list[str]] = {
            "label": [hit.name],
            ANNOTATION_CURATION_QUALIFIER: [curationKind],
            "note": [hit.note],
        }
        for qKey, qValues in hit.extraQualifiers:
            qualifiers[qKey] = list(qValues)
        if circular and hit.strand == -1 and len(loc.parts) > 1:
            qualifiers[ANNOTATION_TRAVERSAL_QUALIFIER] = [VALIDATED_ANNOTATION_TRAVERSAL]
        baseRec.features.append(SeqFeature(
            location=loc,
            type=hit.featureType,
            qualifiers=qualifiers,
        ))

    if canceled():
        raise InterruptedError("Plasmid annotation canceled.")

    annotated = SequenceRevision.fromSeqRecord(
        baseRec,
        moleculeType="DNA",
        sourceArtifactId=revision.sourceArtifactId,
        sourceOrdinal=revision.sourceOrdinal,
        sourcePath=revision.sourcePath,
        sourceFormat=revision.sourceFormat,
        duplexGeometry=revision.duplexGeometry,
        methylation=revision.methylation,
    )
    return PlasmidAnnotationResult(
        annotatedRevision=annotated,
        hits=tuple(acceptedHits),
        engine="OpenPlasmid Offline Library",
        warnings=tuple(warnings),
    )


def acceptPlasmidFeatureHits(
    revision: SequenceRevision,
    expectedRevisionId: str,
    hits: Sequence[PlasmidFeatureHit],
    selectedIndices: frozenset[int],
    *,
    recordId: str | None = None,
    warnings: tuple[str, ...] = (),
) -> AnnotationEdit:
    """Apply selected PlasmidFeatureHit entries as one undoable AnnotationEdit."""
    if revision.revisionId != expectedRevisionId:
        raise ValueError("The sequence changed. Scan for features again.")
    if not selectedIndices:
        return AnnotationEdit(revision)
    if any(type(index) is not int or not 0 <= index < len(hits) for index in selectedIndices):
        raise ValueError("Choose plasmid features from the current scan.")

    origLen = len(revision)
    circular = revision.topology == "circular"
    payload = revision.toSeqRecord(preserveTraversalEvidence=True, resolveSnapgeneDirection=True)
    existingKeys = {
        key
        for f in payload.features
        if (key := _exactLocationKey(f.type, f.location)) is not None
    }
    featureIds = revisionFeatureIds(revision)
    firstId: str | None = None

    chosen = sorted((hits[index] for index in selectedIndices), key=lambda h: (h.start, h.name))
    for hit in chosen:
        if len(hit.parts) >= 2:
            parts = hit.parts
        elif hit.wrapsOrigin and circular:
            if hit.strand == -1:
                parts = ((0, hit.end), (hit.start, origLen))
            else:
                parts = ((hit.start, origLen), (0, hit.end))
        else:
            parts = ((hit.start, max(hit.start + 1, hit.end)),)

        if not revision.containsStrandParts(parts, hit.strand):
            continue
        validatedType = validateFeatureType(hit.featureType)
        validatedLabel = validateLabel(hit.name)
        loc = buildFeatureLocation(revision, parts, hit.strand)
        key = (validatedType, tuple((int(p.start), int(p.end)) for p in loc.parts), loc.strand)
        if key in existingKeys:
            continue
        existingKeys.add(key)

        featureId = str(uuid4())
        editQualifiers: dict[str, list[str]] = {
            "label": [validatedLabel],
            ANNOTATION_CURATION_QUALIFIER: [
                ORF_PREDICTION_CURATION if hit.category == "orf" else OFFLINE_MOTIF_CURATION
            ],
            "note": [hit.note],
        }
        for qKey, qValues in hit.extraQualifiers:
            editQualifiers[qKey] = list(qValues)
        payload.features.append(SeqFeature(
            location=loc,
            type=validatedType,
            qualifiers=editQualifiers,
        ))
        featureIds.append(featureId)
        if firstId is None:
            firstId = featureId

    if firstId is None:
        return AnnotationEdit(revision)
    return finishAnnotationEdit(
        revision,
        payload,
        featureIds,
        recordId=recordId,
        featureId=firstId,
        warnings=warnings,
    )


def autoAnnotatePlasmidEdit(
    revision: SequenceRevision,
    *,
    recordId: str | None = None,
    libraryPath: Path = DEFAULT_PLASMID_FEATURE_LIBRARY,
    savedPrimers: Sequence[SavedPrimerPair] = (),
    includeOrfs: bool = False,
    isCanceled: Callable[[], bool] | None = None,
) -> AnnotationEdit:
    """Compute an undoable AnnotationEdit adding newly discovered offline plasmid features."""
    result = annotatePlasmid(
        revision,
        libraryPath=libraryPath,
        savedPrimers=savedPrimers,
        includeOrfs=includeOrfs,
        isCanceled=isCanceled,
    )
    if not result.hits:
        return AnnotationEdit(revision)
    return acceptPlasmidFeatureHits(
        revision,
        revision.revisionId,
        result.hits,
        frozenset(range(len(result.hits))),
        recordId=recordId,
        warnings=result.warnings,
    )
