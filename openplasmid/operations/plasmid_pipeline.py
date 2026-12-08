"""Offline Whole-Plasmid Nanopore FASTQ assembly, circular pileup, annotation, and synthetic AB1 pipeline."""

from __future__ import annotations

import argparse
from collections import Counter
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
import json
from math import log10
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from typing import Literal

from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import numpy as np

from openplasmid.domain.chromatogram import ChromatogramTrace, PileupBaseStats
from openplasmid.domain.primers import SavedPrimerPair
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.io.abif import synthesizePileupChromatogram, writeAbif
from openplasmid.io.atomic_io import (
    checkExportDestination,
    publishStagedExport,
    resolveExportDestination,
)
from openplasmid.io.fastq import PHRED_OFFSET, iterFastq
from openplasmid.io.file_sync import syncDirectory, syncFile
from openplasmid.io.formats import readSequence, writeSequence
from openplasmid.operations.conversion import reverseComplementBases
from openplasmid.operations.plasmid_annotation import (
    PlasmidFeatureHit,
    annotatePlasmid,
)


PipelineTopology = Literal["circular", "linear"]
PipelineEngineMode = Literal["builtin", "auto_external"]
QcStatus = Literal["verified", "variants_detected", "low_coverage"]
VariantKind = Literal["substitution", "insertion", "deletion"]

_BASE_INDEX = {"A": 0, "C": 1, "G": 2, "T": 3}
_INDEX_BASE = ("A", "C", "G", "T")


@dataclass(frozen=True, slots=True)
class PlasmidPipelineSettings:
    """Configuration for whole-plasmid Nanopore FASTQ processing."""

    sampleName: str = ""
    topology: PipelineTopology = "circular"
    maxCoverage: int = 100
    engine: PipelineEngineMode = "builtin"
    usePlannotate: bool = False
    minReadQuality: float = 7.0

    def __post_init__(self) -> None:
        if self.topology not in ("circular", "linear"):
            raise ValueError(f"Unsupported pipeline topology: {self.topology!r}.")
        if self.engine not in ("builtin", "auto_external"):
            raise ValueError(f"Unsupported pipeline engine: {self.engine!r}.")
        if type(self.maxCoverage) is not int or not 10 <= self.maxCoverage <= 1_000:
            raise ValueError("maxCoverage must be an integer within 10–1,000.")
        if type(self.minReadQuality) not in (int, float) or not 0.0 <= float(self.minReadQuality) <= 40.0:
            raise ValueError("minReadQuality must lie within 0–40.")
        object.__setattr__(self, "minReadQuality", float(self.minReadQuality))


@dataclass(frozen=True, slots=True)
class SequencingVariant:
    """One consensus difference vs. an optional expected reference plasmid."""

    position: int
    kind: VariantKind
    referenceBases: str
    observedBases: str
    depth: int
    alleleFraction: float
    phred: int
    featureImpact: str = "Intergenic"


@dataclass(frozen=True, slots=True)
class SequencingQcReport:
    """Whole-plasmid sequencing QC summary, coverage depth stats, and reference variants."""

    sampleName: str
    sourcePath: Path
    engineUsed: str
    topology: PipelineTopology
    plasmidLengthBp: int
    rawReadCount: int
    filteredReadCount: int
    mappedReadCount: int
    estimatedModalLengthBp: int
    meanCoverage: float
    minCoverage: int
    p10Coverage: float
    meanPhred: float
    lowQualityPositions: tuple[int, ...]
    mixedPeakPositions: tuple[int, ...]
    homopolymerAlertPositions: tuple[int, ...]
    referenceName: str | None
    variants: tuple[SequencingVariant, ...]
    status: QcStatus
    warnings: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class WholePlasmidRunResult:
    """All four deliverables from one whole-plasmid sequencing run."""

    consensusRevision: SequenceRevision
    annotatedRevision: SequenceRevision
    chromatogram: ChromatogramTrace
    pileup: tuple[PileupBaseStats, ...]
    qcReport: SequencingQcReport
    annotationHits: tuple[PlasmidFeatureHit, ...]


def _checkCanceled(isCanceled: Callable[[], bool] | None) -> None:
    if isCanceled is not None and isCanceled():
        raise InterruptedError("Whole-plasmid pipeline canceled.")


def _estimateModalLength(lengths: Sequence[int], *, referenceHint: int | None = None) -> int:
    if not lengths:
        return referenceHint or 0
    if referenceHint is not None and referenceHint > 0:
        nearRef = [ln for ln in lengths if 0.70 * referenceHint <= ln <= 1.30 * referenceHint]
        if len(nearRef) >= max(3, int(len(lengths) * 0.15)):
            return int(np.median(nearRef))
    binWidth = 50
    bins = Counter((ln // binWidth) * binWidth for ln in lengths if ln >= 200)
    if not bins:
        return int(np.median(lengths))
    modalBin, _ = bins.most_common(1)[0]
    inPeak = [ln for ln in lengths if modalBin - binWidth <= ln <= modalBin + 2 * binWidth]
    return int(np.median(inPeak)) if inPeak else modalBin + binWidth // 2


def _buildKmerIndex(seq: str, k: int = 11) -> dict[str, list[int]]:
    index: dict[str, list[int]] = {}
    for pos in range(0, len(seq) - k + 1, 2):
        kmer = seq[pos : pos + k]
        lst = index.get(kmer)
        if lst is None:
            index[kmer] = [pos]
        elif len(lst) < 6:
            lst.append(pos)
    return index


def _anchorReadOnTarget(
    readSeq: str,
    targetLen: int,
    kmerIndex: dict[str, list[int]],
    *,
    k: int = 11,
    circular: bool = True,
) -> tuple[int, int, int] | None:
    """Find best (strand, startOffsetOnTarget, votes) via sparse k-mer offset voting."""
    best: tuple[int, int, int] | None = None
    step = max(4, len(readSeq) // 80)
    for strand, seq in ((1, readSeq), (-1, reverseComplementBases(readSeq, "DNA"))):
        votes: dict[int, int] = {}
        for qPos in range(0, len(seq) - k + 1, step):
            hits = kmerIndex.get(seq[qPos : qPos + k])
            if not hits:
                continue
            for rPos in hits:
                rawOff = rPos - qPos
                if circular:
                    rawOff %= targetLen
                bucket = (rawOff // 12) * 12
                votes[bucket] = votes.get(bucket, 0) + 1
        if not votes:
            continue
        topBucket, count = max(votes.items(), key=lambda kv: kv[1])
        if best is None or count > best[2]:
            best = (strand, topBucket, count)
    if best is None or best[2] < 3:
        return None
    return best


def _makeGlobalAligner() -> PairwiseAligner:
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -2.0
    aligner.open_gap_score = -3.5
    aligner.extend_gap_score = -1.0
    # Free end gaps on query ends so partial reads align cleanly inside their anchored window.
    aligner.open_left_deletion_score = 0.0
    aligner.extend_left_deletion_score = 0.0
    aligner.open_right_deletion_score = 0.0
    aligner.extend_right_deletion_score = 0.0
    return aligner


def _alignWindowedReadToDraft(
    draft: str,
    readSeq: str,
    startOffset: int,
    *,
    circular: bool,
    aligner: PairwiseAligner,
    chunkBp: int = 400,
) -> tuple[list[tuple[int, str]], list[tuple[int, str]], list[int]]:
    """Align readSeq onto draft using anchored sub-windows, returning (substs, ins_after, dels).

    Returns coordinates modulo len(draft) when circular is True.
    """
    draftLen = len(draft)
    rLen = len(readSeq)
    doubled = (draft + draft) if circular else draft
    mappedBases: list[tuple[int, str]] = []
    insertions: list[tuple[int, str]] = []
    deletions: list[int] = []

    qCursor = 0
    rCursor = startOffset if circular else max(0, startOffset)
    while qCursor < rLen:
        qEnd = min(rLen, qCursor + chunkBp)
        qChunk = readSeq[qCursor:qEnd]
        if len(qChunk) < 20:
            break
        pad = max(25, int(len(qChunk) * 0.14))
        wStart = max(0, rCursor - pad)
        wEnd = min(len(doubled), rCursor + len(qChunk) + pad)
        if wEnd - wStart < 20:
            break
        rChunk = doubled[wStart:wEnd]
        aln = aligner.align(rChunk, qChunk)[0]
        refBlocks, qryBlocks = aln.aligned
        if len(refBlocks) == 0:
            qCursor = qEnd
            rCursor += len(qChunk)
            continue
        prevRefEnd = int(refBlocks[0][0])
        prevQryEnd = int(qryBlocks[0][0])
        for (rs, re), (qs, qe) in zip(refBlocks, qryBlocks):
            rs, re, qs, qe = int(rs), int(re), int(qs), int(qe)
            if rs > prevRefEnd and qs == prevQryEnd:
                # Pure deletion relative to draft.
                for dPos in range(prevRefEnd, rs):
                    pos = (wStart + dPos) % draftLen if circular else (wStart + dPos)
                    if 0 <= pos < draftLen:
                        deletions.append(pos)
            elif qs > prevQryEnd and rs == prevRefEnd:
                # Pure insertion relative to draft right before rs.
                insSeq = qChunk[prevQryEnd:qs]
                if len(insSeq) <= 12:
                    anchor = (wStart + max(0, rs - 1)) % draftLen if circular else (wStart + max(0, rs - 1))
                    if 0 <= anchor < draftLen:
                        insertions.append((anchor, insSeq))
            segLen = min(re - rs, qe - qs)
            for k in range(segLen):
                pos = (wStart + rs + k) % draftLen if circular else (wStart + rs + k)
                if 0 <= pos < draftLen:
                    mappedBases.append((pos, qChunk[qs + k]))
            prevRefEnd, prevQryEnd = re, qe

        # Advance rCursor cleanly from actual aligned end of this chunk.
        rCursor = wStart + int(refBlocks[-1][1])
        if circular and rCursor >= draftLen:
            rCursor %= draftLen
        qCursor = qEnd

    return mappedBases, insertions, deletions


def _polishConsensusPass(
    draft: str,
    reads: Sequence[str],
    *,
    circular: bool,
    applyIndels: bool,
    isCanceled: Callable[[], bool] | None = None,
) -> tuple[str, tuple[PileupBaseStats, ...], int]:
    """Run one full circular/linear pileup alignment pass and return (polished, pileup, mappedCount)."""
    draftLen = len(draft)
    doubled = (draft + draft) if circular else draft
    kmerIndex = _buildKmerIndex(doubled, k=11)
    aligner = _makeGlobalAligner()

    counts = np.zeros((draftLen, 4), dtype=np.int32)
    delCounts = np.zeros(draftLen, dtype=np.int32)
    insCounts = np.zeros(draftLen, dtype=np.int32)
    fwdDepth = np.zeros(draftLen, dtype=np.int32)
    revDepth = np.zeros(draftLen, dtype=np.int32)
    insStrings: dict[int, Counter[str]] = {}
    mappedReads = 0

    for readSeq in reads:
        _checkCanceled(isCanceled)
        anchor = _anchorReadOnTarget(readSeq, draftLen, kmerIndex, circular=circular)
        if anchor is None:
            continue
        strand, startOffset, _votes = anchor
        oriented = readSeq if strand == 1 else reverseComplementBases(readSeq, "DNA")
        mappedBases, insertions, deletions = _alignWindowedReadToDraft(
            draft, oriented, startOffset, circular=circular, aligner=aligner,
        )
        if len(mappedBases) < max(50, int(len(oriented) * 0.45)):
            continue
        mappedReads += 1
        seenPos: set[int] = set()
        for pos, base in mappedBases:
            bIdx = _BASE_INDEX.get(base)
            if bIdx is not None:
                counts[pos, bIdx] += 1
            if pos not in seenPos:
                seenPos.add(pos)
                if strand == 1:
                    fwdDepth[pos] += 1
                else:
                    revDepth[pos] += 1
        for dPos in deletions:
            delCounts[dPos] += 1
        for iPos, insSeq in insertions:
            insCounts[iPos] += 1
            bucket = insStrings.get(iPos)
            if bucket is None:
                insStrings[iPos] = Counter({insSeq: 1})
            else:
                bucket[insSeq] += 1

    outBases: list[str] = []
    pileupRows: list[PileupBaseStats] = []
    for pos in range(draftLen):
        cA, cC, cG, cT = int(counts[pos, 0]), int(counts[pos, 1]), int(counts[pos, 2]), int(counts[pos, 3])
        cDel = int(delCounts[pos])
        cIns = int(insCounts[pos])
        acgt = cA + cC + cG + cT
        tot = acgt + cDel
        if acgt > 0:
            bestIdx = int(np.argmax(counts[pos]))
            called = _INDEX_BASE[bestIdx]
            bestCount = int(counts[pos, bestIdx])
        else:
            called = draft[pos]
            bestCount = 0

        # Empirical calibrated Phred quality score from read pileup agreement & depth.
        if tot == 0:
            phred = 2
        else:
            errors = max(0, tot - bestCount)
            errRate = (errors + 0.25) / (tot + 1.0)
            phred = int(round(max(2.0, min(60.0, -10.0 * log10(errRate)))))

        pileupRows.append(PileupBaseStats(
            position=pos,
            consensusBase=called,
            countA=cA,
            countC=cC,
            countG=cG,
            countT=cT,
            countIns=cIns,
            countDel=cDel,
            forwardDepth=int(fwdDepth[pos]),
            reverseDepth=int(revDepth[pos]),
            phred=phred,
        ))

        if applyIndels:
            if tot >= 5 and (cDel / tot) > 0.55:
                continue
            outBases.append(called)
            if tot >= 5 and (cIns / tot) > 0.55 and pos in insStrings:
                topIns, topCnt = insStrings[pos].most_common(1)[0]
                if topCnt >= max(3, int(tot * 0.40)):
                    outBases.append(topIns)
        else:
            outBases.append(called)

    return "".join(outBases), tuple(pileupRows), mappedReads


def _trimCircularSelfOverlap(seq: str, expectedLength: int) -> str:
    """Trim terminal direct overlap if a raw circular read slightly wraps past one full circle."""
    if len(seq) <= expectedLength + 20:
        return seq
    maxOv = min(len(seq) - 200, len(seq) - expectedLength + 120)
    minOv = max(30, len(seq) - expectedLength - 80)
    prefix = seq[:40]
    for ov in range(maxOv, minOv - 1, -1):
        start = len(seq) - ov
        if seq[start : start + 40] == prefix:
            return seq[:start]
    return seq[:expectedLength]


def _rotateAndOrientToReference(consensus: str, reference: SequenceRevision, *, circular: bool) -> str:
    """Rotate and orient a circular consensus so position 1 and strand match the reference plasmid."""
    refSeq = reference.sequence.upper()
    cLen = len(consensus)
    if not circular or cLen < 30:
        # Still orient linear consensus to match reference strand.
        idxFwd = _buildKmerIndex(consensus, k=11)
        aFwd = _anchorReadOnTarget(refSeq[: min(len(refSeq), 800)], cLen, idxFwd, circular=False)
        if aFwd is not None and aFwd[0] == -1:
            return reverseComplementBases(consensus, "DNA")
        return consensus

    bestOrient: tuple[int, int, int] | None = None
    probe = refSeq[: min(len(refSeq), 600)]
    for strand, seq in ((1, consensus), (-1, reverseComplementBases(consensus, "DNA"))):
        doubled = seq + seq
        kIdx = _buildKmerIndex(doubled, k=11)
        anchor = _anchorReadOnTarget(probe, cLen, kIdx, circular=True)
        if anchor is not None and anchor[0] == 1:
            if bestOrient is None or anchor[2] > bestOrient[2]:
                bestOrient = (strand, anchor[1] % cLen, anchor[2])
    if bestOrient is None:
        return consensus
    strand, approxStart, _ = bestOrient
    oriented = consensus if strand == 1 else reverseComplementBases(consensus, "DNA")
    # Refine exact 0-based shift around approxStart via exact 24-bp probe match if possible.
    doubled = oriented + oriented
    for probeOff in (0, 24, 60, 120):
        if probeOff + 24 > len(refSeq):
            break
        seed = refSeq[probeOff : probeOff + 24]
        winStart = max(0, approxStart + probeOff - 40)
        winEnd = min(len(doubled), approxStart + probeOff + 64)
        hit = doubled.find(seed, winStart, winEnd)
        if hit >= 0:
            exactStart = (hit - probeOff) % cLen
            return oriented[exactStart:] + oriented[:exactStart]
    return oriented[approxStart:] + oriented[:approxStart]


def _tryExternalFlyeConsensus(
    fastqPath: Path, expectedLengthBp: int, *, circular: bool, timeoutSeconds: float = 300.0,
) -> str | None:
    """Optional external Flye assembler hook when engine='auto_external' and flye is installed."""
    flyeExe = shutil.which("flye")
    if not flyeExe:
        return None
    with TemporaryDirectory(prefix="openplasmid-flye-") as tmpDir:
        outDir = Path(tmpDir) / "flye_out"
        cmd = [
            flyeExe, "--nano-hq", str(fastqPath), "--out-dir", str(outDir),
            "--genome-size", f"{max(1, expectedLengthBp)}", "--plasmid", "--threads", "4",
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeoutSeconds, check=False)
        assemblyFasta = outDir / "assembly.fasta"
        if proc.returncode != 0 or not assemblyFasta.is_file():
            return None
        records = list(SeqIO.parse(assemblyFasta, "fasta"))
        if not records:
            return None
        bestRec = max(records, key=lambda r: len(r.seq))
        return str(bestRec.seq).upper()


def _cdsVariantImpact(
    reference: SequenceRevision, pos0: int, kind: VariantKind, refBases: str, obsBases: str,
) -> str:
    """Compute human-readable CDS codon/amino-acid impact for a variant at 0-based ref coordinate pos0."""
    for feat in reference.features:
        if feat.type != "CDS" or not feat.parts or not all(p.isSelectable for p in feat.parts):
            continue
        fStart, fEnd, strand = feat.parts[0].start, feat.parts[-1].end, feat.parts[0].strand
        if fStart is None or fEnd is None or strand not in (1, -1):
            continue
        if not (fStart <= pos0 < fEnd):
            continue
        if kind in ("insertion", "deletion") and abs(len(obsBases) - len(refBases)) % 3 != 0:
            return f"{feat.displayLabel}: frameshift ({kind})"
        if kind == "substitution" and len(refBases) == 1 and len(obsBases) == 1:
            cdsSeq = reference.sequence[fStart:fEnd].upper()
            rel = pos0 - fStart
            mutSeq = cdsSeq[:rel] + obsBases + cdsSeq[rel + 1 :]
            if strand == -1:
                cdsSeq = reverseComplementBases(cdsSeq, "DNA")
                mutSeq = reverseComplementBases(mutSeq, "DNA")
                codonIdx = (len(cdsSeq) - 1 - rel) // 3
            else:
                codonIdx = rel // 3
            if codonIdx * 3 + 3 <= len(cdsSeq):
                refCodon = cdsSeq[codonIdx * 3 : codonIdx * 3 + 3]
                obsCodon = mutSeq[codonIdx * 3 : codonIdx * 3 + 3]
                refAa = str(Seq(refCodon).translate())
                obsAa = str(Seq(obsCodon).translate())
                if refAa == obsAa:
                    return f"{feat.displayLabel}: p.{refAa}{codonIdx + 1}= (synonymous)"
                if obsAa == "*":
                    return f"{feat.displayLabel}: p.{refAa}{codonIdx + 1}* (nonsense)"
                return f"{feat.displayLabel}: p.{refAa}{codonIdx + 1}{obsAa} (missense)"
        return f"{feat.displayLabel}: in-frame {kind}"
    for feat in reference.features:
        if feat.parts and feat.parts[0].isSelectable and feat.parts[-1].isSelectable:
            fStart, fEnd = feat.parts[0].start, feat.parts[-1].end
            if fStart is not None and fEnd is not None and fStart <= pos0 < fEnd:
                return f"{feat.displayLabel} ({feat.type})"
    return "Intergenic"


def _callVariantsAgainstReference(
    reference: SequenceRevision,
    consensus: str,
    pileup: Sequence[PileupBaseStats],
) -> tuple[SequencingVariant, ...]:
    """Compare polished consensus against expected reference and annotate CDS impacts."""
    refSeq = reference.sequence.upper()
    if refSeq == consensus:
        return ()
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -2.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -1.0
    aln = aligner.align(refSeq, consensus)[0]
    refBlocks, obsBlocks = aln.aligned
    variants: list[SequencingVariant] = []

    prevRef = 0
    prevObs = 0
    for (rs, re), (os_, oe) in zip(refBlocks, obsBlocks):
        rs, re, os_, oe = int(rs), int(re), int(os_), int(oe)
        if rs > prevRef or os_ > prevObs:
            rSlice = refSeq[prevRef:rs]
            oSlice = consensus[prevObs:os_]
            if rSlice and oSlice:
                for k in range(min(len(rSlice), len(oSlice))):
                    if rSlice[k] != oSlice[k]:
                        pIdx = min(len(pileup) - 1, prevObs + k)
                        st = pileup[pIdx]
                        af = (getattr(st, f"count{oSlice[k]}", 0) / st.acgtTotal) if st.acgtTotal else 1.0
                        variants.append(SequencingVariant(
                            position=prevRef + k + 1,
                            kind="substitution",
                            referenceBases=rSlice[k],
                            observedBases=oSlice[k],
                            depth=st.depth,
                            alleleFraction=af,
                            phred=st.phred,
                            featureImpact=_cdsVariantImpact(reference, prevRef + k, "substitution", rSlice[k], oSlice[k]),
                        ))
                if len(rSlice) > len(oSlice):
                    delBases = rSlice[len(oSlice) :]
                    st = pileup[min(len(pileup) - 1, prevObs + len(oSlice))]
                    variants.append(SequencingVariant(
                        position=prevRef + len(oSlice) + 1,
                        kind="deletion",
                        referenceBases=delBases,
                        observedBases="-",
                        depth=st.depth,
                        alleleFraction=1.0,
                        phred=st.phred,
                        featureImpact=_cdsVariantImpact(reference, prevRef + len(oSlice), "deletion", delBases, ""),
                    ))
                elif len(oSlice) > len(rSlice):
                    insBases = oSlice[len(rSlice) :]
                    st = pileup[min(len(pileup) - 1, prevObs + len(rSlice))]
                    variants.append(SequencingVariant(
                        position=prevRef + len(rSlice) + 1,
                        kind="insertion",
                        referenceBases="-",
                        observedBases=insBases,
                        depth=st.depth,
                        alleleFraction=1.0,
                        phred=st.phred,
                        featureImpact=_cdsVariantImpact(reference, prevRef + len(rSlice), "insertion", "", insBases),
                    ))
            elif rSlice:
                st = pileup[min(len(pileup) - 1, max(0, prevObs - 1))]
                variants.append(SequencingVariant(
                    position=prevRef + 1,
                    kind="deletion",
                    referenceBases=rSlice,
                    observedBases="-",
                    depth=st.depth,
                    alleleFraction=1.0,
                    phred=st.phred,
                    featureImpact=_cdsVariantImpact(reference, prevRef, "deletion", rSlice, ""),
                ))
            elif oSlice:
                st = pileup[min(len(pileup) - 1, prevObs)]
                variants.append(SequencingVariant(
                    position=prevRef + 1,
                    kind="insertion",
                    referenceBases="-",
                    observedBases=oSlice,
                    depth=st.depth,
                    alleleFraction=1.0,
                    phred=st.phred,
                    featureImpact=_cdsVariantImpact(reference, prevRef, "insertion", "", oSlice),
                ))

        # Check substitutions inside aligned blocks.
        segLen = min(re - rs, oe - os_)
        for k in range(segLen):
            rb = refSeq[rs + k]
            ob = consensus[os_ + k]
            if rb != ob:
                pIdx = min(len(pileup) - 1, os_ + k)
                st = pileup[pIdx]
                af = (getattr(st, f"count{ob}", 0) / st.acgtTotal) if st.acgtTotal else 1.0
                variants.append(SequencingVariant(
                    position=rs + k + 1,
                    kind="substitution",
                    referenceBases=rb,
                    observedBases=ob,
                    depth=st.depth,
                    alleleFraction=af,
                    phred=st.phred,
                    featureImpact=_cdsVariantImpact(reference, rs + k, "substitution", rb, ob),
                ))
        prevRef, prevObs = re, oe

    return tuple(variants)


def _findHomopolymerAlerts(consensus: str, pileup: Sequence[PileupBaseStats]) -> tuple[int, ...]:
    """Flag 1-based positions inside >=6 bp homopolymer runs showing low Q or elevated indels."""
    alerts: list[int] = []
    n = len(consensus)
    i = 0
    while i < n:
        j = i + 1
        while j < n and consensus[j] == consensus[i]:
            j += 1
        if j - i >= 6:
            flagged = any(
                pileup[pos].phred < 20
                or (pileup[pos].depth >= 5 and (pileup[pos].countDel + pileup[pos].countIns) / pileup[pos].depth >= 0.15)
                for pos in range(i, j)
            )
            if flagged:
                alerts.append(i + 1)
        i = j
    return tuple(alerts)


def runWholePlasmidPipeline(
    fastqPath: str | Path,
    *,
    reference: SequenceRevision | None = None,
    settings: PlasmidPipelineSettings | None = None,
    savedPrimers: Sequence[SavedPrimerPair] = (),
    isCanceled: Callable[[], bool] | None = None,
) -> WholePlasmidRunResult:
    """Process Nanopore FASTQ reads into polished FASTA, annotated GBK, synthetic AB1, and QC report."""
    opts = settings if settings is not None else PlasmidPipelineSettings()
    sourcePath = Path(fastqPath).resolve()
    rawStem = sourcePath.name
    for suffix in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
        if rawStem.lower().endswith(suffix):
            rawStem = rawStem[: -len(suffix)]
            break
    sampleName = opts.sampleName.strip() or rawStem or "plasmid_consensus"
    circular = opts.topology == "circular"

    # 1. Stream FASTQ reads and compute per-read mean Phred & length.
    rawReads: list[tuple[float, int, str]] = []
    rawCount = 0
    for rec in iterFastq(sourcePath, isCanceled=isCanceled):
        rawCount += 1
        seq = rec.sequence.decode("ascii").upper().replace("U", "T")
        meanQ = (sum(rec.quality) - PHRED_OFFSET * len(rec.quality)) / len(rec.quality)
        if meanQ >= opts.minReadQuality and len(seq) >= 150:
            rawReads.append((meanQ, len(seq), seq))
    if not rawReads:
        raise ValueError("No reads passed minimum length (>=150 bp) and quality filters.")

    refHint = len(reference) if reference is not None else None
    modalLen = _estimateModalLength([ln for _, ln, _ in rawReads], referenceHint=refHint)

    # Filter concatemers (>1.35x modal) and short fragments (<0.55x modal), then sort by quality.
    minKeep = max(150, int(modalLen * 0.55))
    maxKeep = int(modalLen * 1.35)
    filtered = [item for item in rawReads if minKeep <= item[1] <= maxKeep]
    if len(filtered) < 3:
        filtered = rawReads
    filtered.sort(key=lambda item: (item[0], -abs(item[1] - modalLen)), reverse=True)
    selectedReads = [seq for _, _, seq in filtered[: opts.maxCoverage]]

    # 2. Construct initial draft backbone (external Flye if requested & available, else built-in offline).
    engineUsed = "OpenPlasmid Built-in Offline Polisher"
    draftSeq: str | None = None
    if opts.engine == "auto_external":
        draftSeq = _tryExternalFlyeConsensus(sourcePath, modalLen, circular=circular)
        if draftSeq is not None:
            engineUsed = "Flye + OpenPlasmid Circular Pileup"
    if draftSeq is None:
        if reference is not None and 0.80 * len(reference) <= modalLen <= 1.20 * len(reference):
            # Start from highest-Q modal read (still strictly read-derived, never copying reference bases blindly!).
            seedRead = selectedReads[0]
            draftSeq = _trimCircularSelfOverlap(seedRead, modalLen) if circular else seedRead
        else:
            seedRead = selectedReads[0]
            draftSeq = _trimCircularSelfOverlap(seedRead, modalLen) if circular else seedRead

    # 3. Iterative multi-pass circular pileup polishing (fixes indels + substitutions from raw Nanopore reads).
    polished1, _, _ = _polishConsensusPass(
        draftSeq, selectedReads, circular=circular, applyIndels=True, isCanceled=isCanceled,
    )
    polished2, _, _ = _polishConsensusPass(
        polished1, selectedReads, circular=circular, applyIndels=True, isCanceled=isCanceled,
    )

    # 4. Canonical origin rotation & orientation.
    if reference is not None:
        rotated = _rotateAndOrientToReference(polished2, reference, circular=circular)
    else:
        rotated = polished2

    # 5. Final doubled-origin circular pileup pass (no indel edits, exact per-base A/C/G/T/Indel & Phred stats).
    finalConsensus, pileup, mappedCount = _polishConsensusPass(
        rotated, selectedReads, circular=circular, applyIndels=False, isCanceled=isCanceled,
    )

    consensusRec = SeqRecord(
        Seq(finalConsensus),
        id=sampleName[:24] or "consensus",
        name=sampleName,
        description=f"Whole-plasmid consensus ({len(finalConsensus):,} bp, {opts.topology})",
        annotations={"molecule_type": "DNA", "topology": opts.topology},
    )
    consensusRev = SequenceRevision.fromSeqRecord(consensusRec, moleculeType="DNA")

    # 6. Auto-annotate consensus -> annotated GenBank revision.
    annResult = annotatePlasmid(
        consensusRev,
        savedPrimers=savedPrimers,
        usePlannotate=opts.usePlannotate,
        isCanceled=isCanceled,
    )

    # 7. Synthesize SnapGene-compatible .ab1 chromatogram from final pileup.
    chromatogram = synthesizePileupChromatogram(sampleName, pileup)

    # 8. Call variants vs. optional expected reference + assemble QC summary report.
    variants = (
        _callVariantsAgainstReference(reference, finalConsensus, pileup)
        if reference is not None
        else ()
    )
    depths = np.fromiter((st.depth for st in pileup), dtype=np.int32, count=len(pileup))
    phreds = np.fromiter((st.phred for st in pileup), dtype=np.float64, count=len(pileup))
    meanCov = float(depths.mean()) if len(depths) else 0.0
    minCov = int(depths.min()) if len(depths) else 0
    p10Cov = float(np.percentile(depths, 10)) if len(depths) else 0.0
    meanQ = float(phreds.mean()) if len(phreds) else 0.0
    lowQ = tuple(st.position + 1 for st in pileup if st.phred < 20)
    mixed = tuple(st.position + 1 for st in pileup if st.isMixedPeak)
    homopolymers = _findHomopolymerAlerts(finalConsensus, pileup)

    warnings: list[str] = [*chromatogram.warnings, *annResult.warnings]
    if minCov < 15:
        warnings.append(f"Minimum coverage depth ({minCov}×) is below 15×; verify low-depth regions.")
    if mixed:
        warnings.append(
            f"{len(mixed)} mixed-peak position(s) detected (minor allele >= 10%; e.g. pos {', '.join(map(str, mixed[:5]))})."
        )
    if homopolymers:
        warnings.append(
            f"{len(homopolymers)} homopolymer run(s) (>=6 bp) with elevated indel or low-Q noise."
        )

    if minCov < 10 or meanCov < 20.0:
        status: QcStatus = "low_coverage"
    elif variants or mixed:
        status = "variants_detected"
    else:
        status = "verified"

    qc = SequencingQcReport(
        sampleName=sampleName,
        sourcePath=sourcePath,
        engineUsed=engineUsed,
        topology=opts.topology,
        plasmidLengthBp=len(finalConsensus),
        rawReadCount=rawCount,
        filteredReadCount=len(filtered),
        mappedReadCount=mappedCount,
        estimatedModalLengthBp=modalLen,
        meanCoverage=meanCov,
        minCoverage=minCov,
        p10Coverage=p10Cov,
        meanPhred=meanQ,
        lowQualityPositions=lowQ,
        mixedPeakPositions=mixed,
        homopolymerAlertPositions=homopolymers,
        referenceName=reference.name if reference is not None else None,
        variants=variants,
        status=status,
        warnings=tuple(dict.fromkeys(warnings)),
    )
    return WholePlasmidRunResult(
        consensusRevision=consensusRev,
        annotatedRevision=annResult.annotatedRevision,
        chromatogram=chromatogram,
        pileup=pileup,
        qcReport=qc,
        annotationHits=annResult.hits,
    )


def formatQcReportJson(report: SequencingQcReport) -> str:
    """Serialize SequencingQcReport to formatted JSON."""
    payload = {
        "schema_version": 1,
        "sample_name": report.sampleName,
        "source_file": report.sourcePath.name,
        "engine": report.engineUsed,
        "status": report.status,
        "topology": report.topology,
        "plasmid_length_bp": report.plasmidLengthBp,
        "raw_read_count": report.rawReadCount,
        "filtered_read_count": report.filteredReadCount,
        "mapped_read_count": report.mappedReadCount,
        "estimated_modal_length_bp": report.estimatedModalLengthBp,
        "mean_coverage": round(report.meanCoverage, 2),
        "min_coverage": report.minCoverage,
        "p10_coverage": round(report.p10Coverage, 2),
        "mean_phred": round(report.meanPhred, 2),
        "low_quality_positions": list(report.lowQualityPositions),
        "mixed_peak_positions": list(report.mixedPeakPositions),
        "homopolymer_alert_positions": list(report.homopolymerAlertPositions),
        "reference_name": report.referenceName,
        "variants": [
            {
                "position": v.position,
                "kind": v.kind,
                "reference": v.referenceBases,
                "observed": v.observedBases,
                "depth": v.depth,
                "allele_fraction": round(v.alleleFraction, 4),
                "phred": v.phred,
                "feature_impact": v.featureImpact,
            }
            for v in report.variants
        ],
        "warnings": list(report.warnings),
    }
    return json.dumps(payload, indent=2, allow_nan=False) + "\n"


def formatQcReportMarkdown(report: SequencingQcReport) -> str:
    """Render SequencingQcReport as a clean Markdown summary."""
    lines = [
        f"# Whole-Plasmid Sequencing QC — {report.sampleName}",
        "",
        f"- **Status**: `{report.status}`",
        f"- **Engine**: {report.engineUsed}",
        f"- **Consensus length**: {report.plasmidLengthBp:,} bp ({report.topology})",
        f"- **Reads**: {report.rawReadCount:,} raw · {report.filteredReadCount:,} filtered · {report.mappedReadCount:,} mapped",
        f"- **Coverage depth**: mean {report.meanCoverage:.1f}× · P10 {report.p10Coverage:.1f}× · min {report.minCoverage}×",
        f"- **Mean Phred quality**: Q{report.meanPhred:.1f}",
        f"- **Mixed-peak loci (>=10% minor allele)**: {len(report.mixedPeakPositions)}",
        f"- **Low-quality loci (Q < 20)**: {len(report.lowQualityPositions)}",
    ]
    if report.referenceName:
        lines.append(f"- **Expected reference**: {report.referenceName}")
    lines.append("")
    if report.variants:
        lines.extend([
            "## Variants vs. Reference",
            "",
            "| Position | Kind | Ref | Obs | Depth | Allele Freq | Phred | Impact |",
            "| ---: | --- | --- | --- | ---: | ---: | ---: | --- |",
        ])
        for v in report.variants:
            lines.append(
                f"| {v.position:,} | {v.kind} | `{v.referenceBases}` | `{v.observedBases}` "
                f"| {v.depth}× | {v.alleleFraction:.1%} | Q{v.phred} | {v.featureImpact} |"
            )
        lines.append("")
    elif report.referenceName:
        lines.extend(["## Variants vs. Reference", "", "No mismatches or indels detected (100% match).", ""])
    if report.warnings:
        lines.extend(["## QC Warnings", ""])
        lines.extend(f"- {w}" for w in report.warnings)
        lines.append("")
    return "\n".join(lines)


def _atomicWriteText(destination: Path, text: str, *, protectedPaths: Sequence[Path]) -> Path:
    resolved = resolveExportDestination(destination)
    checkExportDestination(resolved, protectedPaths)
    payload = text.encode("utf-8")
    with TemporaryDirectory(
        prefix=".openplasmid-wps-", dir=resolved.parent, ignore_cleanup_errors=(sys.platform == "win32"),
    ) as tmpDir:
        staged = Path(tmpDir) / resolved.name
        with staged.open("xb") as handle:
            handle.write(payload)
            syncFile(handle)
        publishStagedExport(staged, resolved, None, requireAtomic=True)
    syncDirectory(resolved.parent)
    return resolved


def writeWholePlasmidDeliverables(
    result: WholePlasmidRunResult,
    outputDirectory: str | Path,
    *,
    stem: str | None = None,
    protectedPaths: Iterable[str | Path] = (),
) -> dict[str, Path]:
    """Atomically write .fasta, .gbk, .ab1, _qc.json, and _qc.md deliverables to outputDirectory."""
    outDir = Path(outputDirectory).resolve()
    outDir.mkdir(parents=True, exist_ok=True)
    baseStem = stem or "".join(
        ch if ch.isalnum() or ch in ("_", "-") else "_" for ch in result.qcReport.sampleName
    ).strip("_") or "plasmid_consensus"
    protected = (result.qcReport.sourcePath, *(Path(p) for p in protectedPaths))

    fastaPath = outDir / f"{baseStem}.fasta"
    gbkPath = outDir / f"{baseStem}.gbk"
    ab1Path = outDir / f"{baseStem}.ab1"
    jsonPath = outDir / f"{baseStem}_qc.json"
    mdPath = outDir / f"{baseStem}_qc.md"

    writeSequence(
        result.consensusRevision, fastaPath, formatName="fasta",
        protectedPaths=protected, confirm=lambda _report: True,
    )
    writeSequence(
        result.annotatedRevision, gbkPath, formatName="genbank",
        protectedPaths=protected, confirm=lambda _report: True,
    )
    writeAbif(result.chromatogram, ab1Path, protectedPaths=protected)
    _atomicWriteText(jsonPath, formatQcReportJson(result.qcReport), protectedPaths=protected)
    _atomicWriteText(mdPath, formatQcReportMarkdown(result.qcReport), protectedPaths=protected)
    return {
        "fasta": fastaPath,
        "gbk": gbkPath,
        "ab1": ab1Path,
        "qc_json": jsonPath,
        "qc_md": mdPath,
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="OpenPlasmid Whole-Plasmid Nanopore FASTQ pipeline.")
    parser.add_argument("--fastq", type=Path, required=True, help="Input .fastq or .fastq.gz file.")
    parser.add_argument("--reference", type=Path, default=None, help="Optional expected reference (.gbk, .dna, .fasta).")
    parser.add_argument("--outdir", type=Path, required=True, help="Output directory for deliverables.")
    parser.add_argument("--name", type=str, default="", help="Optional sample/construct name.")
    parser.add_argument("--topology", choices=("circular", "linear"), default="circular")
    parser.add_argument("--engine", choices=("builtin", "auto_external"), default="builtin")
    parser.add_argument("--max-coverage", type=int, default=100)
    args = parser.parse_args(argv)

    refRev = None
    if args.reference is not None:
        imported = readSequence(args.reference)
        refRev = imported.records[0] if hasattr(imported, "records") else imported.revision

    settings = PlasmidPipelineSettings(
        sampleName=args.name,
        topology=args.topology,
        maxCoverage=args.max_coverage,
        engine=args.engine,
    )
    result = runWholePlasmidPipeline(args.fastq, reference=refRev, settings=settings)
    outputs = writeWholePlasmidDeliverables(result, args.outdir)
    print(f"Completed WPS pipeline ({result.qcReport.status}): {result.qcReport.plasmidLengthBp:,} bp")
    for kind, path in outputs.items():
        print(f"  {kind}: {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
