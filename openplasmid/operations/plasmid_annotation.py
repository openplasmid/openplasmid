"""Offline circular-aware plasmid auto-annotation with optional pLannotate CLI hook."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path
import shutil
import sqlite3
import subprocess
from tempfile import TemporaryDirectory

from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation

from openplasmid.data import DATABASE_DIRECTORY
from openplasmid.domain.primers import SavedPrimerPair
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.operations.conversion import reverseComplementBases
from openplasmid.operations.offline_motifs import scanOfflineMotifs
from openplasmid.operations.orfs import scanOrfs


DEFAULT_PLASMID_FEATURE_LIBRARY = DATABASE_DIRECTORY / "plasmid_features" / "plasmid_features.sqlite3"
_KMER_SIZE = 12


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


@dataclass(frozen=True, slots=True)
class PlasmidAnnotationResult:
    """Annotated SequenceRevision together with hit summary and engine notes."""

    annotatedRevision: SequenceRevision
    hits: tuple[PlasmidFeatureHit, ...]
    engine: str
    warnings: tuple[str, ...] = ()


def loadPlasmidFeatureLibrary(path: Path = DEFAULT_PLASMID_FEATURE_LIBRARY) -> tuple[PlasmidFeatureEntry, ...]:
    """Read curated permissive plasmid features from SQLite."""
    resolved = Path(path)
    if not resolved.is_file():
        return ()
    uri = f"file:{resolved.resolve()}?mode=ro"
    with closing(sqlite3.connect(uri, uri=True)) as conn:
        rows = conn.execute(
            "SELECT feature_key, name, feature_type, category, sequence, license, source_attribution "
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
        )
        for r in rows
    )


def _kmerSeedOffsets(reference: str, query: str, k: int = _KMER_SIZE) -> list[int]:
    """Find candidate alignment start offsets in reference where query shares >=1 exact k-mer."""
    if len(query) < k:
        pos = reference.find(query)
        return [pos] if pos >= 0 else []
    step = max(1, len(query) // 16)
    seedOffsets: dict[int, int] = {}
    for qPos in range(0, len(query) - k + 1, step):
        kmer = query[qPos : qPos + k]
        start = 0
        while True:
            hit = reference.find(kmer, start)
            if hit < 0:
                break
            offset = hit - qPos
            bucket = (offset // 10) * 10
            seedOffsets[bucket] = seedOffsets.get(bucket, 0) + 1
            start = hit + 1
    if not seedOffsets:
        return []
    ranked = sorted(seedOffsets.items(), key=lambda kv: kv[1], reverse=True)
    return [offset for offset, _ in ranked[:4]]


def _alignEntryToReference(
    searchSeq: str,
    origLen: int,
    entry: PlasmidFeatureEntry,
    *,
    strand: int,
    minIdentity: float,
    aligner: PairwiseAligner,
) -> PlasmidFeatureHit | None:
    query = entry.sequence if strand == 1 else reverseComplementBases(entry.sequence, "DNA")
    qLen = len(query)
    if qLen > origLen:
        return None
    # Fast exact match check first.
    exactPos = searchSeq.find(query)
    if exactPos >= 0 and exactPos < origLen:
        endPos = (exactPos + qLen) % origLen if exactPos + qLen > origLen else (exactPos + qLen)
        wraps = exactPos + qLen > origLen
        return PlasmidFeatureHit(
            name=entry.name,
            featureType=entry.featureType,
            category=entry.category,
            start=exactPos,
            end=endPos,
            strand=strand,
            identity=1.0,
            wrapsOrigin=wraps,
            source=entry.sourceAttribution,
            note=f"Auto-annotated ({entry.category}; 100.0% identity; {entry.license})",
        )

    # K-mer seeded local alignment for >=minIdentity variants (e.g. SNP/indel consensus calls).
    if qLen < 18:
        return None
    offsets = _kmerSeedOffsets(searchSeq, query)
    if not offsets:
        return None
    margin = max(20, int(qLen * 0.08))
    bestHit: PlasmidFeatureHit | None = None
    for estOffset in offsets:
        winStart = max(0, estOffset - margin)
        winEnd = min(len(searchSeq), estOffset + qLen + margin)
        if winEnd - winStart < int(qLen * 0.85):
            continue
        window = searchSeq[winStart:winEnd]
        aln = aligner.align(window, query)[0]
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
        for (rs, re), (qs, qe) in zip(alignedRef, alignedQry):
            segLen = min(re - rs, qe - qs)
            matches += sum(1 for k in range(segLen) if window[rs + k] == query[qs + k])
        identity = matches / max(qLen, rEnd - rStart)
        if identity < minIdentity:
            continue
        absStart = winStart + rStart
        absEnd = winStart + rEnd
        if absStart >= origLen:
            continue
        wraps = absEnd > origLen
        endNorm = absEnd % origLen if wraps else absEnd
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
        )
        if bestHit is None or cand.identity > bestHit.identity:
            bestHit = cand
    return bestHit


def _overlapsSignificantly(aStart: int, aEnd: int, aWrap: bool, bStart: int, bEnd: int, bWrap: bool, length: int) -> bool:
    def _bases(s: int, e: int, wrap: bool) -> set[int]:
        if wrap or e <= s:
            return set(range(s, length)) | set(range(0, e))
        return set(range(s, e))

    setA = _bases(aStart, aEnd, aWrap)
    setB = _bases(bStart, bEnd, bWrap)
    if not setA or not setB:
        return False
    inter = len(setA & setB)
    return (inter / min(len(setA), len(setB))) >= 0.70


def _tryPlannotateCli(revision: SequenceRevision, timeoutSeconds: float = 120.0) -> SequenceRevision | None:
    """Optionally run external pLannotate CLI if installed on PATH and explicitly requested."""
    exe = shutil.which("plannotate")
    if not exe:
        return None
    with TemporaryDirectory(prefix="openplasmid-plannotate-") as tmpDir:
        tmp = Path(tmpDir)
        inFasta = tmp / "input.fasta"
        inFasta.write_text(f">{revision.name}\n{revision.sequence}\n", encoding="utf-8")
        cmd = [exe, "batch", "-i", str(inFasta), "-o", str(tmp), "-f", "annotated"]
        if revision.topology == "linear":
            cmd.append("--linear")
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeoutSeconds, check=False)
        if proc.returncode != 0:
            return None
        gbFiles = list(tmp.glob("*.gbk")) + list(tmp.glob("*.gb"))
        if not gbFiles:
            return None
        rec = SeqIO.read(gbFiles[0], "genbank")
        rec.annotations["topology"] = revision.topology or "circular"
        rec.annotations["molecule_type"] = "DNA"
        return SequenceRevision.fromSeqRecord(rec, moleculeType="DNA")


def annotatePlasmid(
    revision: SequenceRevision,
    *,
    libraryPath: Path = DEFAULT_PLASMID_FEATURE_LIBRARY,
    savedPrimers: Sequence[SavedPrimerPair] = (),
    minIdentity: float = 0.90,
    includeOrfs: bool = True,
    usePlannotate: bool = False,
    isCanceled: Callable[[], bool] | None = None,
) -> PlasmidAnnotationResult:
    """Auto-annotate common plasmid features (origins, resistance, promoters, terminators, reporters, ORFs)."""
    if revision.moleculeType != "DNA":
        raise ValueError("Plasmid auto-annotation requires a DNA sequence.")
    canceled = isCanceled if isCanceled is not None else (lambda: False)
    warnings: list[str] = []

    if usePlannotate:
        extAnnotated = _tryPlannotateCli(revision)
        if extAnnotated is not None:
            return PlasmidAnnotationResult(
                annotatedRevision=extAnnotated,
                hits=(),
                engine="pLannotate CLI",
                warnings=(),
            )
        warnings.append("pLannotate CLI not found on PATH; using built-in offline plasmid feature library.")

    seq = revision.sequence.upper()
    origLen = len(seq)
    circular = revision.topology == "circular"
    isSingleStrand = revision.strandState == "single"
    strands = (1,) if isSingleStrand else (1, -1)

    entries = loadPlasmidFeatureLibrary(libraryPath)
    maxEntryLen = max((len(e.sequence) for e in entries), default=0)
    searchSeq = (seq + seq[: min(origLen, maxEntryLen)]) if circular else seq

    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2.0
    aligner.mismatch_score = -2.0
    aligner.open_gap_score = -4.0
    aligner.extend_gap_score = -1.0

    acceptedHits: list[PlasmidFeatureHit] = []
    for entry in entries:
        if canceled():
            raise InterruptedError("Plasmid annotation canceled.")
        bestForEntry: PlasmidFeatureHit | None = None
        for strand in strands:
            hit = _alignEntryToReference(
                searchSeq, origLen, entry, strand=strand, minIdentity=minIdentity, aligner=aligner,
            )
            if hit is not None and (bestForEntry is None or hit.identity > bestForEntry.identity):
                bestForEntry = hit
        if bestForEntry is None:
            continue
        # Deduplicate overlapping hits of the same category (e.g. ColE1 vs pUC ori or AmpR variants).
        duplicate = any(
            existing.category == bestForEntry.category
            and _overlapsSignificantly(
                existing.start, existing.end, existing.wrapsOrigin,
                bestForEntry.start, bestForEntry.end, bestForEntry.wrapsOrigin, origLen,
            )
            for existing in acceptedHits
        )
        if not duplicate:
            acceptedHits.append(bestForEntry)

    # Supplement with offline motif scanner (epitope tags, recombination sites, saved primers).
    if not canceled():
        try:
            motifHits = scanOfflineMotifs(revision, savedPrimers=tuple(savedPrimers))
        except Exception:
            motifHits = ()
        for mHit in motifHits:
            if not mHit.parts:
                continue
            mStart = mHit.parts[0][0]
            mEnd = mHit.parts[-1][1]
            mWrap = len(mHit.parts) > 1 and mStart > mEnd
            mStrand = mHit.strand if mHit.strand in (1, -1) else 1
            if isSingleStrand and mStrand == -1:
                continue
            if not any(
                _overlapsSignificantly(
                    ex.start, ex.end, ex.wrapsOrigin, mStart, mEnd, mWrap, origLen,
                )
                for ex in acceptedHits
            ):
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
                ))

    # Fallback: add non-overlapping coding ORFs >= 300 bp (>= 100 aa).
    if includeOrfs and not canceled():
        try:
            orfs = scanOrfs(revision, minAminoAcids=100)
        except Exception:
            orfs = ()
        for orfIdx, orf in enumerate(orfs, 1):
            if isSingleStrand and orf.strand == -1:
                continue
            oStart = orf.parts[0][0]
            oEnd = orf.parts[-1][1]
            oWrap = len(orf.parts) > 1 and oStart > oEnd
            if any(
                ex.featureType == "CDS"
                and _overlapsSignificantly(
                    ex.start, ex.end, ex.wrapsOrigin, oStart, oEnd, oWrap, origLen,
                )
                for ex in acceptedHits
            ):
                continue
            acceptedHits.append(PlasmidFeatureHit(
                name=f"ORF_{orfIdx} ({orf.aminoAcidLength} aa)",
                featureType="CDS",
                category="orf",
                start=oStart,
                end=oEnd,
                strand=orf.strand,
                identity=1.0,
                wrapsOrigin=oWrap,
                source="OpenPlasmid ORF scan",
                note=f"Predicted open reading frame ({orf.aminoAcidLength} aa)",
            ))

    # Build annotated SeqRecord preserving existing metadata and appending discovered features.
    baseRec = revision.toSeqRecord()
    existingKeys = {
        (f.type, int(f.location.start), int(f.location.end), f.location.strand)
        for f in baseRec.features
        if f.location is not None
    }
    for hit in sorted(acceptedHits, key=lambda h: (h.start, h.name)):
        if hit.wrapsOrigin and circular:
            loc = CompoundLocation([
                SimpleLocation(hit.start, origLen, strand=hit.strand),
                SimpleLocation(0, hit.end, strand=hit.strand),
            ])
        else:
            loc = SimpleLocation(hit.start, max(hit.start + 1, hit.end), strand=hit.strand)
        key = (hit.featureType, int(loc.start), int(loc.end), loc.strand)
        if key in existingKeys:
            continue
        existingKeys.add(key)
        baseRec.features.append(SeqFeature(
            location=loc,
            type=hit.featureType,
            qualifiers={"label": [hit.name], "note": [hit.note]},
        ))

    annotated = SequenceRevision.fromSeqRecord(baseRec, moleculeType="DNA")
    return PlasmidAnnotationResult(
        annotatedRevision=annotated,
        hits=tuple(acceptedHits),
        engine="OpenPlasmid Offline Library",
        warnings=tuple(warnings),
    )
