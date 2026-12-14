"""Offline Whole-Plasmid Nanopore FASTQ assembly, circular pileup, annotation, and synthetic AB1 pipeline."""

from __future__ import annotations

import argparse
from bisect import bisect_left
from collections import Counter
from collections.abc import Callable, Sequence
from dataclasses import dataclass
import heapq
import logging
from math import isfinite, log10
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from typing import Literal

from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Data.CodonTable import TranslationError
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import numpy as np

from openplasmid.domain.chromatogram import ChromatogramTrace, PileupBaseStats
from openplasmid.domain.primers import SavedPrimerPair
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.domain.validation import DNA_ALPHABET, sanitizeAsciiRecordIdentifier
from openplasmid.io.abif import synthesizePileupChromatogram
from openplasmid.io.atomic_io import (
    MAX_FILE_BYTES,
    checkExportDestination,
    resolveExportDestination,
)
from openplasmid.io.fastq import PHRED_OFFSET, iterFastq
from openplasmid.io.formats import readSequence
from openplasmid.io.markdown_text import singleLineText
from openplasmid.io.wps_exports import (
    formatQcReportJson as formatQcReportJson,
    formatQcReportMarkdown as formatQcReportMarkdown,
    sanitizeWpsDeliverableStem as sanitizeWpsDeliverableStem,
    wpsDeliverablePaths as wpsDeliverablePaths,
    writeWholePlasmidDeliverables as writeWholePlasmidDeliverables,
)
from openplasmid.operations.alignment import runCancellableCommand
from openplasmid.operations.conversion import reverseComplementBases
from openplasmid.operations.plasmid_annotation import (
    PlasmidFeatureHit,
    annotatePlasmid,
)


PipelineTopology = Literal["circular", "linear"]
PipelineEngineMode = Literal["builtin", "auto_external"]
QcStatus = Literal["verified", "assembled_no_reference", "variants_detected", "low_coverage"]
ReferenceComparisonStatus = Literal["absent", "matched", "variants_detected"]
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
        if type(self.minReadQuality) not in (int, float) or not isfinite(self.minReadQuality) or not 0.0 <= float(self.minReadQuality) <= 40.0:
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
    referenceStatus: ReferenceComparisonStatus | None = None
    referenceRevisionId: str | None = None
    referenceContentSha256: str | None = None
    referencePath: Path | None = None
    sourceSha256: str | None = None

    def __post_init__(self) -> None:
        if self.referenceStatus is None:
            inferred: ReferenceComparisonStatus = (
                "absent"
                if self.referenceName is None
                else ("variants_detected" if self.variants else "matched")
            )
            object.__setattr__(self, "referenceStatus", inferred)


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


def _reanchorForwardOffset(
    chunk: str,
    targetLen: int,
    kmerIndex: dict[str, list[int]],
    *,
    k: int = 11,
    circular: bool = True,
) -> int | None:
    """Estimate forward target offset for one chunk via sparse k-mer offset voting."""
    step = max(2, len(chunk) // 40)
    votes: dict[int, int] = {}
    for qPos in range(0, len(chunk) - k + 1, step):
        hits = kmerIndex.get(chunk[qPos : qPos + k])
        if not hits:
            continue
        for rPos in hits:
            rawOff = rPos - qPos
            if circular:
                rawOff %= targetLen
            elif rawOff < 0:
                rawOff = 0
            bucket = (rawOff // 12) * 12
            votes[bucket] = votes.get(bucket, 0) + 1
    if not votes:
        return None
    topBucket, count = max(votes.items(), key=lambda kv: kv[1])
    return topBucket if count >= 3 else None


def _alignWindowedReadToDraft(
    draft: str,
    readSeq: str,
    startOffset: int,
    *,
    circular: bool,
    aligner: PairwiseAligner,
    chunkBp: int = 400,
    kmerIndex: dict[str, list[int]] | None = None,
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
        alignments = aligner.align(doubled[wStart:wEnd], qChunk)
        bestAln = alignments[0] if alignments else None
        bestWStart = wStart
        matchedSpan = (
            sum(int(qe - qs) for qs, qe in bestAln.aligned[1])
            if bestAln is not None and len(bestAln.aligned[0]) > 0
            else 0
        )

        # Widen window pad when a structural indel (>56 bp) clips or misses the chunk.
        if matchedSpan < 0.45 * len(qChunk):
            widePad = max(120, int(len(qChunk) * 0.35))
            if widePad > pad:
                wideStart = max(0, rCursor - widePad)
                wideEnd = min(len(doubled), rCursor + len(qChunk) + widePad)
                if wideEnd - wideStart >= 20:
                    wideAlns = aligner.align(doubled[wideStart:wideEnd], qChunk)
                    wideBest = wideAlns[0] if wideAlns else None
                    wideSpan = (
                        sum(int(qe - qs) for qs, qe in wideBest.aligned[1])
                        if wideBest is not None and len(wideBest.aligned[0]) > 0
                        else 0
                    )
                    if wideBest is not None and wideSpan > matchedSpan:
                        bestAln = wideBest
                        bestWStart = wideStart
                        matchedSpan = wideSpan

        if bestAln is None or len(bestAln.aligned[0]) == 0:
            nextCursor = None
            if kmerIndex is not None and qEnd < rLen:
                nextChunk = readSeq[qEnd : min(rLen, qEnd + chunkBp)]
                if len(nextChunk) >= 20:
                    nextCursor = _reanchorForwardOffset(nextChunk, draftLen, kmerIndex, circular=circular)
            qCursor = qEnd
            rCursor = nextCursor if nextCursor is not None else (rCursor + len(qChunk))
            if circular and rCursor >= draftLen:
                rCursor %= draftLen
            continue

        refBlocks, qryBlocks = bestAln.aligned
        prevRefEnd = int(refBlocks[0][0])
        prevQryEnd = int(qryBlocks[0][0])
        for (rawRs, rawRe), (rawQs, rawQe) in zip(refBlocks, qryBlocks, strict=True):
            rs, re, qs, qe = int(rawRs), int(rawRe), int(rawQs), int(rawQe)
            if rs > prevRefEnd and qs == prevQryEnd:
                # Pure deletion relative to draft.
                for dPos in range(prevRefEnd, rs):
                    pos = (bestWStart + dPos) % draftLen if circular else (bestWStart + dPos)
                    if 0 <= pos < draftLen:
                        deletions.append(pos)
            elif qs > prevQryEnd and rs == prevRefEnd:
                # Pure insertion relative to draft right before rs.
                insSeq = qChunk[prevQryEnd:qs]
                if len(insSeq) <= 64:
                    anchor = (bestWStart + max(0, rs - 1)) % draftLen if circular else (bestWStart + max(0, rs - 1))
                    if 0 <= anchor < draftLen:
                        insertions.append((anchor, insSeq))
            segLen = min(re - rs, qe - qs)
            for k in range(segLen):
                pos = (bestWStart + rs + k) % draftLen if circular else (bestWStart + rs + k)
                if 0 <= pos < draftLen:
                    mappedBases.append((pos, qChunk[qs + k]))
            prevRefEnd, prevQryEnd = re, qe

        # Advance rCursor cleanly from actual aligned end of this chunk, or re-anchor across large indels.
        rCursor = bestWStart + int(refBlocks[-1][1])
        if matchedSpan < 0.45 * len(qChunk) and kmerIndex is not None and qEnd < rLen:
            nextChunk = readSeq[qEnd : min(rLen, qEnd + chunkBp)]
            if len(nextChunk) >= 20:
                reanchored = _reanchorForwardOffset(nextChunk, draftLen, kmerIndex, circular=circular)
                if reanchored is not None:
                    rCursor = reanchored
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
            draft, oriented, startOffset, circular=circular, aligner=aligner, kmerIndex=kmerIndex,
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

    probeLen = min(180, max(60, expectedLength // 12))
    tailStart = max(probeLen, expectedLength - max(120, int(expectedLength * 0.08)))
    probe = seq[:probeLen]
    tail = seq[tailStart:]
    if probe and tail:
        aligner = PairwiseAligner()
        aligner.mode = "local"
        aligner.match_score = 2.0
        aligner.mismatch_score = -2.0
        aligner.open_gap_score = -3.5
        aligner.extend_gap_score = -1.0
        best = next(iter(aligner.align(probe, tail)), None)
        if best is not None:
            if best.score >= probeLen * 0.75:
                refBlocks, obsBlocks = best.aligned
                if len(refBlocks) > 0 and len(obsBlocks) > 0:
                    cut = tailStart + int(obsBlocks[0][0]) - int(refBlocks[0][0])
                    if 0 < cut <= len(seq) and abs(cut - expectedLength) <= max(200, int(expectedLength * 0.12)):
                        return seq[:cut]
    return seq[:expectedLength]


def _rotateAndOrientToReference(consensus: str, reference: SequenceRevision, *, circular: bool) -> str:
    """Rotate and orient a circular consensus so position 1 and strand match the reference plasmid."""
    refSeq = reference.sequence.upper()
    rLen = len(refSeq)
    cLen = len(consensus)
    if not circular or cLen < 30 or rLen < 30:
        # Still orient linear consensus to match reference strand.
        idxFwd = _buildKmerIndex(consensus, k=11)
        aFwd = _anchorReadOnTarget(refSeq[: min(rLen, 800)], cLen, idxFwd, circular=False)
        if aFwd is not None and aFwd[0] == -1:
            return reverseComplementBases(consensus, "DNA")
        return consensus

    bestOrient: tuple[int, int, int] | None = None
    leftFlank = min(rLen // 2, 400)
    rightFlank = min(rLen - leftFlank, 400)
    originProbe = refSeq[rLen - leftFlank :] + refSeq[:rightFlank]
    for strand, seq in ((1, consensus), (-1, reverseComplementBases(consensus, "DNA"))):
        doubled = seq + seq
        kIdx = _buildKmerIndex(doubled, k=11)
        anchor = _anchorReadOnTarget(originProbe, cLen, kIdx, circular=True)
        if anchor is not None and anchor[0] == 1:
            approxOrig = (anchor[1] + leftFlank) % cLen
            if bestOrient is None or anchor[2] > bestOrient[2]:
                bestOrient = (strand, approxOrig, anchor[2])
    if bestOrient is None:
        # Fallback probes across the plasmid in case a large deletion/replacement spans the origin.
        for offset in (rLen // 4, rLen // 2, (3 * rLen) // 4):
            fbProbe = refSeq[offset : min(rLen, offset + 600)]
            if len(fbProbe) < 30:
                continue
            for strand, seq in ((1, consensus), (-1, reverseComplementBases(consensus, "DNA"))):
                doubled = seq + seq
                kIdx = _buildKmerIndex(doubled, k=11)
                anchor = _anchorReadOnTarget(fbProbe, cLen, kIdx, circular=True)
                if anchor is not None and anchor[0] == 1:
                    approxOrig = (anchor[1] - offset) % cLen
                    if bestOrient is None or anchor[2] > bestOrient[2]:
                        bestOrient = (strand, approxOrig, anchor[2])
    if bestOrient is None:
        return consensus
    strand, approxStart, _ = bestOrient
    oriented = consensus if strand == 1 else reverseComplementBases(consensus, "DNA")
    tripled = oriented + oriented + oriented
    center = cLen + approxStart

    # Fast exact match across BOTH sides of the circular origin seam (immune to post-origin indel offsets).
    seamL = min(24, rLen // 2)
    seamR = min(24, rLen - seamL)
    seam = refSeq[rLen - seamL :] + refSeq[:seamR]
    searchRadius = min(cLen // 2, max(80, abs(cLen - rLen) + 40))
    hit = tripled.find(
        seam,
        max(0, center - seamL - searchRadius),
        min(len(tripled), center + seamR + searchRadius),
    )
    if hit >= 0:
        exactStart = (hit + seamL) % cLen
        return oriented[exactStart:] + oriented[:exactStart]

    # Semi-global alignment of an origin-straddling reference probe against a local consensus window.
    flankSpan = max(250, min(600, abs(cLen - rLen) // 2 + 200))
    alL = min(flankSpan, rLen // 2)
    alR = min(flankSpan, rLen - alL)
    alProbe = refSeq[rLen - alL :] + refSeq[:alR]
    margin = min(cLen // 2, 600, max(120, abs(cLen - rLen) + 80))
    winStart = max(0, center - alL - margin)
    winEnd = min(len(tripled), center + alR + margin)
    window = tripled[winStart:winEnd]
    if alProbe and window:
        aligner = PairwiseAligner()
        aligner.mode = "global"
        aligner.match_score = 2.0
        aligner.mismatch_score = -3.0
        aligner.open_gap_score = -6.0
        aligner.extend_gap_score = -0.5
        aligner.end_deletion_score = 0.0
        best = next(iter(aligner.align(window, alProbe)), None)
        if best is not None and best.score > 0:
            winBlocks, probeBlocks = best.aligned
            if len(probeBlocks) > 0:
                originIdx = alL
                winIdx: int | None = None
                for (pS, pE), (wS, wE) in zip(probeBlocks, winBlocks, strict=True):
                    pSi, pEi, wSi, _wEi = int(pS), int(pE), int(wS), int(wE)
                    if pSi <= originIdx <= pEi:
                        winIdx = wSi + (originIdx - pSi)
                        break
                if winIdx is None:
                    firstPS, firstWS = int(probeBlocks[0][0]), int(winBlocks[0][0])
                    lastPE, lastWE = int(probeBlocks[-1][1]), int(winBlocks[-1][1])
                    if originIdx < firstPS:
                        winIdx = firstWS - (firstPS - originIdx)
                    elif originIdx > lastPE:
                        winIdx = lastWE + (originIdx - lastPE)
                    else:
                        for idx in range(len(probeBlocks) - 1):
                            prevPE = int(probeBlocks[idx][1])
                            nextPS = int(probeBlocks[idx + 1][0])
                            if prevPE < originIdx < nextPS:
                                prevWE = int(winBlocks[idx][1])
                                nextWS = int(winBlocks[idx + 1][0])
                                if prevWE == nextWS:
                                    winIdx = prevWE
                                else:
                                    winIdx = prevWE + round(
                                        (originIdx - prevPE) * (nextWS - prevWE) / (nextPS - prevPE)
                                    )
                                break
                if winIdx is not None:
                    exactStart = (winStart + winIdx) % cLen
                    return oriented[exactStart:] + oriented[:exactStart]
    return oriented[approxStart:] + oriented[:approxStart]


_MAX_VARIANT_ALIGN_CELLS = 100_000_000
_MAX_BUFFERED_PIPELINE_READS = 50_000
_MAX_RECORDED_READ_LENGTHS = 200_000


def _tryExternalFlyeConsensus(
    fastqPath: Path,
    expectedLengthBp: int,
    circular: bool = True,
    *,
    timeoutSeconds: float = 300.0,
    isCanceled: Callable[[], bool] | None = None,
) -> str | None:
    """Optional external Flye assembler hook when engine='auto_external' and flye is installed."""
    _checkCanceled(isCanceled)
    flyeExe = shutil.which("flye")
    if not flyeExe:
        return None
    resolvedFastq = Path(fastqPath).resolve()
    try:
        with TemporaryDirectory(
            prefix="openplasmid-flye-",
            ignore_cleanup_errors=(sys.platform == "win32"),
        ) as tmpDir:
            outDir = Path(tmpDir) / "flye_out"
            cmd = [
                flyeExe, "--nano-hq", str(resolvedFastq), "--out-dir", str(outDir),
                "--genome-size", f"{max(1, expectedLengthBp)}", "--threads", "4",
            ]
            if circular:
                cmd.append("--plasmid")
            proc = runCancellableCommand(
                cmd,
                timeoutSeconds=timeoutSeconds,
                isCanceled=isCanceled,
                cancelMessage="Whole-plasmid pipeline canceled.",
            )
            _checkCanceled(isCanceled)
            assemblyFasta = outDir / "assembly.fasta"
            if proc.returncode != 0 or not assemblyFasta.is_file():
                return None
            if assemblyFasta.stat().st_size > MAX_FILE_BYTES:
                return None
            with assemblyFasta.open("r", encoding="utf-8", errors="replace") as handle:
                records = list(SeqIO.parse(handle, "fasta"))
            if not records:
                return None
            bestRec = max(records, key=lambda r: len(r.seq))
            bestSeq = str(bestRec.seq).upper()
            if not bestSeq or not set(bestSeq) <= DNA_ALPHABET:
                return None
            return bestSeq
    except InterruptedError:
        raise
    except (subprocess.TimeoutExpired, OSError, ValueError) as error:
        logging.getLogger("openplasmid").warning("External Flye consensus skipped: %s", error)
        return None


def _parsePositiveIntQualifier(feat, key: str, default: int, *, validValues: tuple[int, ...] | None = None) -> int:
    raw = next(iter(feat.qualifierValues(key)), "").strip()
    if not raw:
        return default
    try:
        value = int(raw)
    except ValueError:
        return default
    if validValues is not None and value not in validValues:
        return default
    return value if value >= 1 else default


def _cdsVariantImpact(
    reference: SequenceRevision, pos0: int, kind: VariantKind, refBases: str, obsBases: str,
) -> str:
    """Compute human-readable CDS codon/amino-acid impact for a variant at 0-based ref coordinate pos0."""
    seqUpper = reference.sequence.upper()
    for feat in reference.features:
        if feat.type != "CDS" or not feat.parts or not all(p.isSelectable for p in feat.parts):
            continue
        if not any(p.start is not None and p.end is not None and p.start <= pos0 < p.end for p in feat.parts):
            continue
        if kind in ("insertion", "deletion") and abs(len(obsBases) - len(refBases)) % 3 != 0:
            return f"{feat.displayLabel}: frameshift ({kind})"
        if kind == "substitution" and len(refBases) == 1 and len(obsBases) == 1:
            codingCoords: list[tuple[int, int]] = []
            for part in feat.parts:
                assert part.start is not None and part.end is not None
                pStrand = part.strand if part.strand in (1, -1) else (feat.strand if feat.strand in (1, -1) else 1)
                if pStrand == -1:
                    codingCoords.extend((idx, -1) for idx in range(part.end - 1, part.start - 1, -1))
                else:
                    codingCoords.extend((idx, 1) for idx in range(part.start, part.end))
            codonStart = _parsePositiveIntQualifier(feat, "codon_start", 1, validValues=(1, 2, 3))
            translTable = _parsePositiveIntQualifier(feat, "transl_table", 1)
            codingCoords = codingCoords[codonStart - 1 :]
            cdsOffset = next((i for i, (idx, _) in enumerate(codingCoords) if idx == pos0), None)
            if cdsOffset is not None:
                codonIdx = cdsOffset // 3
                if codonIdx * 3 + 3 <= len(codingCoords):
                    refTriplet = []
                    obsTriplet = []
                    for offset in range(codonIdx * 3, codonIdx * 3 + 3):
                        gIdx, pStrand = codingCoords[offset]
                        base = seqUpper[gIdx]
                        refTriplet.append(reverseComplementBases(base, "DNA") if pStrand == -1 else base)
                        if offset == cdsOffset:
                            mutBase = reverseComplementBases(obsBases.upper(), "DNA") if pStrand == -1 else obsBases.upper()
                            obsTriplet.append(mutBase)
                        else:
                            obsTriplet.append(refTriplet[-1])
                    refCodon = "".join(refTriplet)
                    obsCodon = "".join(obsTriplet)
                    try:
                        refAa = str(Seq(refCodon).translate(table=translTable))
                        obsAa = str(Seq(obsCodon).translate(table=translTable))
                    except (TranslationError, KeyError, ValueError):
                        refAa = str(Seq(refCodon).translate(table=1))
                        obsAa = str(Seq(obsCodon).translate(table=1))
                    if refAa == obsAa:
                        return f"{feat.displayLabel}: p.{refAa}{codonIdx + 1}= (synonymous)"
                    if obsAa == "*":
                        return f"{feat.displayLabel}: p.{refAa}{codonIdx + 1}* (nonsense)"
                    return f"{feat.displayLabel}: p.{refAa}{codonIdx + 1}{obsAa} (missense)"
        return f"{feat.displayLabel}: in-frame {kind}"
    for feat in reference.features:
        if feat.type.casefold() == "source":
            continue
        if any(p.isSelectable and p.start is not None and p.end is not None and p.start <= pos0 < p.end for p in feat.parts):
            return f"{feat.displayLabel} ({feat.type})"
    return "Intergenic"


def _pileupStatAt(pileup: Sequence[PileupBaseStats], index: int, positionHint: int) -> PileupBaseStats:
    if not pileup:
        return PileupBaseStats(
            position=max(0, positionHint),
            consensusBase="N",
            countA=0,
            countC=0,
            countG=0,
            countT=0,
            phred=0,
        )
    clamped = max(0, min(len(pileup) - 1, index))
    return pileup[clamped]


def _emitUnalignedRegion(
    variants: list[SequencingVariant],
    reference: SequenceRevision,
    refSeq: str,
    consensus: str,
    pileup: Sequence[PileupBaseStats],
    prevRef: int,
    rs: int,
    prevObs: int,
    os_: int,
    *,
    refShift: int = 0,
    refLen: int = 0,
) -> None:
    if rs <= prevRef and os_ <= prevObs:
        return

    def _origPos0(rotPos0: int) -> int:
        if refShift == 0 or refLen <= 0:
            return rotPos0
        return (refShift + rotPos0) % refLen

    rSlice = refSeq[prevRef:rs]
    oSlice = consensus[prevObs:os_]
    if rSlice and oSlice:
        for k in range(min(len(rSlice), len(oSlice))):
            if rSlice[k] != oSlice[k]:
                pos0 = _origPos0(prevRef + k)
                st = _pileupStatAt(pileup, prevObs + k, prevObs + k)
                af = (getattr(st, f"count{oSlice[k]}", 0) / st.acgtTotal) if st.acgtTotal else 1.0
                variants.append(SequencingVariant(
                    position=pos0 + 1,
                    kind="substitution",
                    referenceBases=rSlice[k],
                    observedBases=oSlice[k],
                    depth=st.depth,
                    alleleFraction=af,
                    phred=st.phred,
                    featureImpact=_cdsVariantImpact(reference, pos0, "substitution", rSlice[k], oSlice[k]),
                ))
        if len(rSlice) > len(oSlice):
            delBases = rSlice[len(oSlice) :]
            pos0 = _origPos0(prevRef + len(oSlice))
            st = _pileupStatAt(pileup, prevObs + len(oSlice), prevObs + len(oSlice))
            variants.append(SequencingVariant(
                position=pos0 + 1,
                kind="deletion",
                referenceBases=delBases,
                observedBases="-",
                depth=st.depth,
                alleleFraction=1.0,
                phred=st.phred,
                featureImpact=_cdsVariantImpact(reference, pos0, "deletion", delBases, ""),
            ))
        elif len(oSlice) > len(rSlice):
            insBases = oSlice[len(rSlice) :]
            pos0 = _origPos0(prevRef + len(rSlice))
            st = _pileupStatAt(pileup, prevObs + len(rSlice), prevObs + len(rSlice))
            variants.append(SequencingVariant(
                position=pos0 + 1,
                kind="insertion",
                referenceBases="-",
                observedBases=insBases,
                depth=st.depth,
                alleleFraction=1.0,
                phred=st.phred,
                featureImpact=_cdsVariantImpact(reference, pos0, "insertion", "", insBases),
            ))
    elif rSlice:
        pos0 = _origPos0(prevRef)
        st = _pileupStatAt(pileup, max(0, prevObs - 1), max(0, prevObs - 1))
        variants.append(SequencingVariant(
            position=pos0 + 1,
            kind="deletion",
            referenceBases=rSlice,
            observedBases="-",
            depth=st.depth,
            alleleFraction=1.0,
            phred=st.phred,
            featureImpact=_cdsVariantImpact(reference, pos0, "deletion", rSlice, ""),
        ))
    elif oSlice:
        pos0 = _origPos0(prevRef)
        st = _pileupStatAt(pileup, prevObs, prevObs)
        variants.append(SequencingVariant(
            position=pos0 + 1,
            kind="insertion",
            referenceBases="-",
            observedBases=oSlice,
            depth=st.depth,
            alleleFraction=1.0,
            phred=st.phred,
            featureImpact=_cdsVariantImpact(reference, pos0, "insertion", "", oSlice),
        ))


_DIRECT_VARIANT_ALIGN_CELLS = 4_000_000


def _uniqueKmerPositions(seq: str, k: int) -> dict[str, int]:
    seen: dict[str, int] = {}
    for pos in range(len(seq) - k + 1):
        kmer = seq[pos : pos + k]
        seen[kmer] = -1 if kmer in seen else pos
    return {kmer: pos for kmer, pos in seen.items() if pos >= 0}


def _colinearAnchorRuns(refSeq: str, consensus: str) -> list[tuple[int, int, int]]:
    """Build merged, safety-trimmed exact anchor runs (rStart, oStart, runLen) via O(A log A) chaining."""
    chosenK = 0
    rawAnchors: list[tuple[int, int]] = []
    for k in (15, 11):
        if min(len(refSeq), len(consensus)) < k:
            continue
        refUnique = _uniqueKmerPositions(refSeq, k)
        obsUnique = _uniqueKmerPositions(consensus, k)
        anchors = sorted((rPos, obsUnique[kmer]) for kmer, rPos in refUnique.items() if kmer in obsUnique)
        if len(anchors) >= 2:
            chosenK = k
            rawAnchors = anchors
            break
    if chosenK == 0 or len(rawAnchors) < 2:
        return []

    n = len(rawAnchors)
    dpLen = [1] * n
    parent = [-1] * n
    tails: list[int] = []
    tailIdx: list[int] = []
    eligible = 0
    for idx, (rPos, oPos) in enumerate(rawAnchors):
        while eligible < idx and rawAnchors[eligible][0] + chosenK <= rPos:
            elLen = dpLen[eligible]
            elObs = rawAnchors[eligible][1]
            if elLen > len(tails):
                tails.append(elObs)
                tailIdx.append(eligible)
            elif elObs < tails[elLen - 1]:
                tails[elLen - 1] = elObs
                tailIdx[elLen - 1] = eligible
            eligible += 1
        # bisect_left(..., oPos - chosenK + 1) finds chains ending with obsPos <= oPos - chosenK.
        pos = bisect_left(tails, oPos - chosenK + 1)
        if pos > 0:
            dpLen[idx] = pos + 1
            parent[idx] = tailIdx[pos - 1]

    bestIdx = max(range(n), key=dpLen.__getitem__)
    if dpLen[bestIdx] < 2:
        return []
    chain: list[tuple[int, int]] = []
    cur = bestIdx
    while cur >= 0:
        chain.append(rawAnchors[cur])
        cur = parent[cur]
    chain.reverse()

    mergedRuns: list[tuple[int, int, int]] = []
    for rPos, oPos in chain:
        if mergedRuns:
            prevR, prevO, prevLen = mergedRuns[-1]
            gapR = rPos - (prevR + prevLen)
            gapO = oPos - (prevO + prevLen)
            if gapR == 0 and gapO == 0:
                mergedRuns[-1] = (prevR, prevO, prevLen + chosenK)
                continue
            if 0 < gapR == gapO <= chosenK and refSeq[prevR + prevLen : rPos] == consensus[prevO + prevLen : oPos]:
                mergedRuns[-1] = (prevR, prevO, (rPos + chosenK) - prevR)
                continue
        mergedRuns.append((rPos, oPos, chosenK))

    trimmedRuns: list[tuple[int, int, int]] = []
    for rStart, oStart, runLen in mergedRuns:
        if runLen >= 16:
            trimmedRuns.append((rStart + 4, oStart + 4, runLen - 8))
        else:
            trimmedRuns.append((rStart, oStart, runLen))
    return trimmedRuns


def _makeVariantGlobalAligner() -> PairwiseAligner:
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -2.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -1.0
    return aligner


def _callVariantsAgainstReference(
    reference: SequenceRevision,
    consensus: str,
    pileup: Sequence[PileupBaseStats],
    *,
    isCanceled: Callable[[], bool] | None = None,
) -> tuple[SequencingVariant, ...]:
    """Compare polished consensus against expected reference and annotate CDS impacts."""
    _checkCanceled(isCanceled)
    refSeq = reference.sequence.upper()
    if refSeq == consensus:
        return ()

    origRefLen = len(refSeq)
    refShift = 0
    if reference.topology == "circular" and origRefLen >= 64 and len(consensus) >= 64:
        # If an edit sits near or spans circular position 0, move the linear alignment seam
        # to a matching interior point so origin-spanning indels remain a single contiguous variant.
        if refSeq[:32] != consensus[:32] or refSeq[-32:] != consensus[-32:]:
            interiorRuns = _colinearAnchorRuns(refSeq, consensus)
            midTarget = origRefLen // 2
            bestCut: tuple[int, int, int] | None = None
            for rStart, oStart, runLen in interiorRuns:
                if runLen < 24:
                    continue
                lo = max(12, 32 - rStart, 16 - oStart)
                hi = min(runLen - 12, (origRefLen - 32) - rStart, (len(consensus) - 16) - oStart)
                if lo <= hi:
                    off = min(max(midTarget - rStart, lo), hi)
                    rCut = rStart + off
                    oCut = oStart + off
                    dist = abs(rCut - midTarget)
                    if bestCut is None or dist < bestCut[0]:
                        bestCut = (dist, rCut, oCut)
            if bestCut is not None:
                _, rCut, oCut = bestCut
                refShift = rCut
                refSeq = refSeq[rCut:] + refSeq[:rCut]
                consensus = consensus[oCut:] + consensus[:oCut]
                if len(pileup) == len(consensus):
                    pileup = tuple(pileup[oCut:]) + tuple(pileup[:oCut])

    rawCells = len(refSeq) * len(consensus)
    alignedBlocks: list[tuple[int, int, int, int]] = []
    anchorRuns = [] if rawCells <= _DIRECT_VARIANT_ALIGN_CELLS else _colinearAnchorRuns(refSeq, consensus)
    if len(anchorRuns) < 2:
        if rawCells > _MAX_VARIANT_ALIGN_CELLS:
            raise ValueError("Reference and consensus sequences are too large for global variant alignment.")
        aligner = _makeVariantGlobalAligner()
        best = next(iter(aligner.align(refSeq, consensus)), None)
        _checkCanceled(isCanceled)
        if best is None:
            return ()
        refBlocks, obsBlocks = best.aligned
        for (rawRs, rawRe), (rawOs, rawOe) in zip(refBlocks, obsBlocks, strict=True):
            alignedBlocks.append((int(rawRs), int(rawRe), int(rawOs), int(rawOe)))
    else:
        gaps: list[tuple[int, int, int, int]] = []
        prevR = prevO = 0
        for rStart, oStart, runLen in anchorRuns:
            gaps.append((prevR, rStart, prevO, oStart))
            prevR = rStart + runLen
            prevO = oStart + runLen
        gaps.append((prevR, len(refSeq), prevO, len(consensus)))

        totalGapCells = sum(
            (gREnd - gRStart) * (gOEnd - gOStart)
            for gRStart, gREnd, gOStart, gOEnd in gaps
            if refSeq[gRStart:gREnd] != consensus[gOStart:gOEnd]
        )
        if totalGapCells > _MAX_VARIANT_ALIGN_CELLS:
            raise ValueError("Reference and consensus sequences are too large for global variant alignment.")

        aligner = _makeVariantGlobalAligner()
        for idx, (gRStart, gREnd, gOStart, gOEnd) in enumerate(gaps):
            rGap = refSeq[gRStart:gREnd]
            oGap = consensus[gOStart:gOEnd]
            if rGap or oGap:
                if rGap == oGap:
                    alignedBlocks.append((gRStart, gREnd, gOStart, gOEnd))
                elif rGap and oGap:
                    _checkCanceled(isCanceled)
                    best = next(iter(aligner.align(rGap, oGap)), None)
                    if best is not None:
                        refBlocks, obsBlocks = best.aligned
                        for (rawRs, rawRe), (rawOs, rawOe) in zip(refBlocks, obsBlocks, strict=True):
                            alignedBlocks.append((
                                gRStart + int(rawRs),
                                gRStart + int(rawRe),
                                gOStart + int(rawOs),
                                gOStart + int(rawOe),
                            ))
            if idx < len(anchorRuns):
                rStart, oStart, runLen = anchorRuns[idx]
                alignedBlocks.append((rStart, rStart + runLen, oStart, oStart + runLen))

    variants: list[SequencingVariant] = []
    prevRef = 0
    prevObs = 0
    for rs, re, os_, oe in alignedBlocks:
        _emitUnalignedRegion(
            variants, reference, refSeq, consensus, pileup, prevRef, rs, prevObs, os_,
            refShift=refShift, refLen=origRefLen,
        )

        # Check substitutions inside aligned blocks.
        segLen = min(re - rs, oe - os_)
        for k in range(segLen):
            rb = refSeq[rs + k]
            ob = consensus[os_ + k]
            if rb != ob:
                pos0 = (refShift + rs + k) % origRefLen if refShift else (rs + k)
                st = _pileupStatAt(pileup, os_ + k, os_ + k)
                af = (getattr(st, f"count{ob}", 0) / st.acgtTotal) if st.acgtTotal else 1.0
                variants.append(SequencingVariant(
                    position=pos0 + 1,
                    kind="substitution",
                    referenceBases=rb,
                    observedBases=ob,
                    depth=st.depth,
                    alleleFraction=af,
                    phred=st.phred,
                    featureImpact=_cdsVariantImpact(reference, pos0, "substitution", rb, ob),
                ))
        prevRef, prevObs = re, oe

    # Emit any trailing 3'-terminal mismatch/indel tail after the final aligned block.
    _emitUnalignedRegion(
        variants, reference, refSeq, consensus, pileup,
        prevRef, len(refSeq), prevObs, len(consensus),
        refShift=refShift, refLen=origRefLen,
    )
    if refShift:
        variants.sort(key=lambda v: v.position)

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


def _stripFastqStem(sourcePath: Path) -> str:
    rawStem = sourcePath.name
    for suffix in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
        if rawStem.lower().endswith(suffix):
            return rawStem[: -len(suffix)]
    return rawStem


def _deriveSampleName(explicitName: str, sourcePath: Path) -> str:
    rawSample = singleLineText(explicitName).strip()
    return rawSample or singleLineText(_stripFastqStem(sourcePath)).strip() or "plasmid_consensus"


def runWholePlasmidPipeline(
    fastqPath: str | Path,
    *,
    reference: SequenceRevision | None = None,
    settings: PlasmidPipelineSettings | None = None,
    savedPrimers: Sequence[SavedPrimerPair] = (),
    isCanceled: Callable[[], bool] | None = None,
    externalAssembler: Callable[[Path, int, bool], str | None] | None = None,
) -> WholePlasmidRunResult:
    """Process Nanopore FASTQ reads into polished FASTA, annotated GBK, synthetic AB1, and QC report."""
    opts = settings if settings is not None else PlasmidPipelineSettings()
    sourcePath = Path(fastqPath).resolve()
    sampleName = _deriveSampleName(opts.sampleName, sourcePath)
    circular = opts.topology == "circular"

    # 1. Stream FASTQ reads and raw-byte SHA-256 from one pinned fd into a bounded quality heap.
    maxBufferedReads = max(_MAX_BUFFERED_PIPELINE_READS, opts.maxCoverage * 50)
    rawReadsHeap: list[tuple[float, int, str]] = []
    passingLengths: list[int] = []
    sourceDigests: list[str] = []
    rawCount = 0
    for rec in iterFastq(sourcePath, isCanceled=isCanceled, onSha256=sourceDigests.append):
        rawCount += 1
        seq = rec.sequence.decode("ascii").upper().replace("U", "T")
        meanQ = (sum(rec.quality) - PHRED_OFFSET * len(rec.quality)) / len(rec.quality)
        if meanQ >= opts.minReadQuality and len(seq) >= 150:
            if len(passingLengths) < _MAX_RECORDED_READ_LENGTHS:
                passingLengths.append(len(seq))
            entry = (meanQ, len(seq), seq)
            if len(rawReadsHeap) < maxBufferedReads:
                heapq.heappush(rawReadsHeap, entry)
            elif entry > rawReadsHeap[0]:
                heapq.heapreplace(rawReadsHeap, entry)
    if not sourceDigests:
        raise ValueError("FASTQ input did not complete checksum verification.")
    sourceSha256 = sourceDigests[0]
    if not rawReadsHeap:
        raise ValueError("No reads passed minimum length (>=150 bp) and quality filters.")

    refHint = len(reference) if reference is not None else None
    modalLen = _estimateModalLength(passingLengths, referenceHint=refHint)

    # Filter concatemers (>1.35x modal) and short fragments (<0.55x modal), then sort by quality.
    minKeep = max(150, int(modalLen * 0.55))
    maxKeep = int(modalLen * 1.35)
    filtered = [item for item in rawReadsHeap if minKeep <= item[1] <= maxKeep]
    if len(filtered) < 3:
        filtered = rawReadsHeap
    filtered.sort(key=lambda item: (item[0], -abs(item[1] - modalLen)), reverse=True)
    selectedReads = [seq for _, _, seq in filtered[: opts.maxCoverage]]

    # 2. Construct initial draft backbone (external Flye if requested & available, else built-in offline).
    engineUsed = "OpenPlasmid Built-in Offline Polisher"
    draftSeq: str | None = None
    if opts.engine == "auto_external":
        if externalAssembler is not None:
            draftSeq = externalAssembler(sourcePath, modalLen, circular)
        else:
            draftSeq = _tryExternalFlyeConsensus(sourcePath, modalLen, circular, isCanceled=isCanceled)
        if draftSeq is not None:
            engineUsed = "Flye + OpenPlasmid Circular Pileup"
    if draftSeq is None:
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
        id=sanitizeAsciiRecordIdentifier(sampleName, "consensus", maxLength=24),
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
        _callVariantsAgainstReference(reference, finalConsensus, pileup, isCanceled=isCanceled)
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
    elif reference is None:
        status = "assembled_no_reference"
    else:
        status = "verified"

    referenceStatus: ReferenceComparisonStatus = (
        "absent"
        if reference is None
        else ("variants_detected" if variants else "matched")
    )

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
        referenceStatus=referenceStatus,
        referenceRevisionId=reference.revisionId if reference is not None else None,
        referenceContentSha256=reference.contentDigest if reference is not None else None,
        referencePath=reference.sourcePath if reference is not None else None,
        sourceSha256=sourceSha256,
    )
    return WholePlasmidRunResult(
        consensusRevision=consensusRev,
        annotatedRevision=annResult.annotatedRevision,
        chromatogram=chromatogram,
        pileup=pileup,
        qcReport=qc,
        annotationHits=annResult.hits,
    )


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
    protectedList: list[Path] = [args.fastq]
    if args.reference is not None:
        imported = readSequence(args.reference)
        if len(imported.records) != 1:
            raise ValueError(
                f"Expected a single reference record in {args.reference}, found {len(imported.records)}."
            )
        refRev = imported.records[0]
        if refRev.moleculeType != "DNA":
            raise ValueError(
                f"Expected a DNA reference record in {args.reference}, got {refRev.moleculeType}."
            )
        for path in (args.reference, imported.sourcePath, imported.sourceOrigin):
            if path is not None:
                protectedList.append(path)
    protected = tuple(dict.fromkeys(protectedList))

    rawOutdir = Path(args.outdir)
    if rawOutdir.is_symlink() or (rawOutdir.exists() and not rawOutdir.is_dir()):
        raise ValueError(f"Output directory must be a regular directory: {rawOutdir}")
    resolvedOutdir = rawOutdir.resolve() if rawOutdir.exists() else resolveExportDestination(rawOutdir / "probe").parent
    predictedSample = _deriveSampleName(args.name, Path(args.fastq).resolve())
    for target in wpsDeliverablePaths(resolvedOutdir, predictedSample).values():
        checkExportDestination(resolveExportDestination(target), protected)

    settings = PlasmidPipelineSettings(
        sampleName=args.name,
        topology=args.topology,
        maxCoverage=args.max_coverage,
        engine=args.engine,
    )
    result = runWholePlasmidPipeline(args.fastq, reference=refRev, settings=settings)
    outputs = writeWholePlasmidDeliverables(result, args.outdir, protectedPaths=protected)
    print(f"Completed WPS pipeline ({result.qcReport.status}): {result.qcReport.plasmidLengthBp:,} bp")
    for kind, path in outputs.items():
        print(f"  {kind}: {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
