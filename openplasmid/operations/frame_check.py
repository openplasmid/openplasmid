"""Shared CDS reading-frame and codon translation analysis across ligation/Gibson junctions."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

from Bio.Data import CodonTable
from Bio.Data.CodonTable import TranslationError
from Bio.Seq import Seq

from openplasmid.domain.sequence import SequenceRevision
from openplasmid.operations.conversion import reverseComplementBases


JunctionFrameStatus = Literal["none", "in_frame", "frameshift", "internal_stop", "inverted"]


@dataclass(frozen=True, slots=True)
class JunctionCodonSpan:
    """Aligned reading-frame context around an assembled junction seam."""

    strand: int
    leftCdsLabel: str
    rightCdsLabel: str
    codingSequence: str
    aminoAcids: str
    status: JunctionFrameStatus
    summary: str


def extractCircularSlice(sequence: str, start: int, length: int) -> str:
    """Return ``length`` bases starting at ``start`` (wrapping modulo ``len(sequence)``)."""
    total = len(sequence)
    if total == 0 or length <= 0:
        return ""
    start %= total
    if start + length <= total:
        return sequence[start : start + length]
    first = sequence[start:]
    remaining = length - len(first)
    fullTurns, tail = divmod(remaining, total)
    return first + (sequence * fullTurns) + sequence[:tail]


def extractCodingBases(sequence: str, feat, *, defaultStrand: int | None = None) -> str:
    """Extract concatenated 5'->3' coding bases for a multi-part or origin-wrapping CDS."""
    chunks: list[str] = []
    for part in feat.parts:
        assert part.start is not None and part.end is not None
        partStrand = (
            part.strand
            if part.strand in (1, -1)
            else (feat.strand if feat.strand in (1, -1) else defaultStrand)
        )
        sub = sequence[part.start : part.end]
        chunks.append(reverseComplementBases(sub, "DNA") if partStrand == -1 else sub)
    return "".join(chunks)


def _resolvedCdsStrand(feat) -> int | None:
    """Resolve one consistent coding strand across a CDS's parts with feature-level fallback."""
    strands = {part.strand if part.strand in (1, -1) else feat.strand for part in feat.parts}
    if len(strands) != 1:
        return None
    strand = next(iter(strands))
    return strand if strand in (1, -1) else None


def parseIntQualifier(feat, key: str, default: int, *, validValues: tuple[int, ...] | None = None) -> int:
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


def checkJunctionReadingFrame(
    product: SequenceRevision,
    junctionStart: int,
    junctionEnd: int,
    *,
    maxGapBp: int = 150,
    maxJunctionDistBp: int = 90,
) -> tuple[JunctionFrameStatus, str, tuple[str, ...]]:
    """Inspect whether two CDS annotations fuse across a junction in-frame, inverted, or with frameshift/stop."""
    cdsList = [
        feat for feat in product.features
        if (
            feat.type == "CDS"
            and feat.parts
            and all(part.isSelectable for part in feat.parts)
            and not product.hasUnverifiedFeatureTraversal(feat)
        )
    ]
    if len(cdsList) < 2:
        return "none", "", ()
    seqLen = len(product)
    if seqLen == 0:
        return "none", "", ()
    seqUpper = product.sequence.upper()
    isCircular = product.topology == "circular"

    def _circDist(a: int, b: int) -> int:
        dist = abs(a - b)
        return min(dist, seqLen - dist) if isCircular else dist

    def _pointInSpan(pt: int, spanStart: int, spanLen: int) -> bool:
        if spanLen < 0:
            return False
        if isCircular:
            return 0 <= ((pt - spanStart) % seqLen) <= spanLen
        return spanStart <= pt <= spanStart + spanLen

    def _seamPointDist(pt: int) -> int:
        if isCircular:
            seamLen = (junctionEnd - junctionStart) % seqLen
            if seamLen > 0 and _pointInSpan(pt, junctionStart, seamLen):
                return 0
        else:
            lo, hi = (junctionStart, junctionEnd) if junctionStart <= junctionEnd else (junctionEnd, junctionStart)
            if lo <= pt <= hi:
                return 0
        return min(_circDist(pt, junctionStart), _circDist(pt, junctionEnd))

    def _signedGap(leftThreePrime: int, rightFivePrime: int, strand: int) -> int | None:
        direct = (rightFivePrime - leftThreePrime) if strand == 1 else (leftThreePrime - rightFivePrime)
        candidates = [direct]
        if isCircular:
            candidates.extend((direct + seqLen, direct - seqLen))
        valid = [g for g in candidates if -4 <= g <= maxGapBp]
        if not valid:
            return None
        return min(valid, key=lambda g: (abs(g), 0 if g >= 0 else 1))

    sameStrandCandidates: list[tuple[tuple[int, int, int], tuple[JunctionFrameStatus, str, tuple[str, ...]]]] = []
    invertedCandidates: list[tuple[tuple[int, int], tuple[JunctionFrameStatus, str, tuple[str, ...]]]] = []

    for left in cdsList:
        lStrand = _resolvedCdsStrand(left)
        if lStrand is None:
            continue
        lFirst, lLast = left.parts[0], left.parts[-1]
        if lFirst.start is None or lFirst.end is None or lLast.start is None or lLast.end is None:
            continue
        leftThreePrime = lLast.end if lStrand == 1 else lLast.start
        for right in cdsList:
            if right.featureId == left.featureId:
                continue
            rStrand = _resolvedCdsStrand(right)
            if rStrand is None:
                continue
            rFirst, rLast = right.parts[0], right.parts[-1]
            if rFirst.start is None or rFirst.end is None or rLast.start is None or rLast.end is None:
                continue

            if rStrand != lStrand:
                # Detect convergent or divergent opposite-strand CDS annotations near the seam.
                rEndpoints = (rFirst.start, rFirst.end, rLast.start, rLast.end)
                rDists = [_seamPointDist(pt) for pt in rEndpoints]
                minRDist = min(rDists)
                lDist = _seamPointDist(leftThreePrime)
                if lDist <= maxJunctionDistBp and minRDist <= maxJunctionDistBp:
                    lDir = "+" if lStrand == 1 else "-"
                    rDir = "+" if rStrand == 1 else "-"
                    invertedCandidates.append((
                        (lDist + minRDist, min(lDist, minRDist)),
                        (
                            "inverted",
                            f"{left.displayLabel} ({lDir}) ↔ {right.displayLabel} ({rDir}): opposite strands",
                            (
                                f"Adjacent CDSs {left.displayLabel} ({lDir}) and {right.displayLabel} ({rDir}) are on "
                                "opposite strands across this junction — verify whether an insert needs flipping.",
                            ),
                        ),
                    ))
                continue

            rightFivePrime = rFirst.start if lStrand == 1 else rFirst.end
            gap = _signedGap(leftThreePrime, rightFivePrime, lStrand)
            if gap is None:
                continue

            if gap >= 0:
                spanStart = leftThreePrime if lStrand == 1 else rightFivePrime
                spanLen = gap
            else:
                spanStart = rightFivePrime if lStrand == 1 else leftThreePrime
                spanLen = -gap
            seamInSpan = _pointInSpan(junctionStart, spanStart, spanLen) or _pointInSpan(
                junctionEnd, spanStart, spanLen,
            )
            dLeft = _seamPointDist(leftThreePrime)
            dRight = _seamPointDist(rightFivePrime)
            nearJunction = seamInSpan or dLeft <= maxJunctionDistBp or dRight <= maxJunctionDistBp
            if not nearJunction:
                continue

            leftCodonStart = parseIntQualifier(left, "codon_start", 1, validValues=(1, 2, 3))
            rightCodonStart = parseIntQualifier(right, "codon_start", 1, validValues=(1, 2, 3))
            leftCoding = extractCodingBases(seqUpper, left, defaultStrand=lStrand)[leftCodonStart - 1 :]
            rightFull = extractCodingBases(seqUpper, right, defaultStrand=rStrand)
            rightPrefix = rightFull[: rightCodonStart - 1]
            rightCoding = rightFull[rightCodonStart - 1 :]
            totalOffset = len(leftCoding) + gap + (rightCodonStart - 1)
            if gap > 0:
                if lStrand == 1:
                    intergenic = (
                        extractCircularSlice(seqUpper, leftThreePrime, gap)
                        if isCircular
                        else seqUpper[leftThreePrime : leftThreePrime + gap]
                    )
                else:
                    gapStart = (leftThreePrime - gap) % seqLen if isCircular else max(0, leftThreePrime - gap)
                    rawGap = (
                        extractCircularSlice(seqUpper, gapStart, gap)
                        if isCircular
                        else seqUpper[gapStart:leftThreePrime]
                    )
                    intergenic = reverseComplementBases(rawGap, "DNA")
            else:
                intergenic = ""
            tailStart = max(0, len(leftCoding) - 12)
            tailStart -= tailStart % 3
            if gap < 0:
                rightTailAfterOverlap = rightFull[-gap:]
                aligned = leftCoding[tailStart:] + rightTailAfterOverlap[:12]
                reachesRightEnd = len(rightTailAfterOverlap) <= 12 and len(rightCoding) % 3 == 0
            else:
                aligned = leftCoding[tailStart:] + intergenic + rightPrefix + rightCoding[:12]
                reachesRightEnd = len(rightCoding) <= 12 and len(rightCoding) % 3 == 0
            aligned = aligned[: (len(aligned) // 3) * 3]
            translTable = parseIntQualifier(left, "transl_table", 1)
            if translTable == 1:
                translTable = parseIntQualifier(right, "transl_table", 1)
            if translTable not in CodonTable.unambiguous_dna_by_id:
                translTable = 1
            if len(aligned) >= 3:
                try:
                    aa = str(Seq(aligned).translate(table=translTable))
                except (TranslationError, KeyError, ValueError):
                    aa = str(Seq(aligned).translate(table=1))
            else:
                aa = ""

            seamSpanDist = 0 if seamInSpan else min(dLeft, dRight)
            rank = (seamSpanDist, dLeft + dRight, abs(gap))

            if len(leftCoding) >= 3 and len(leftCoding) % 3 == 0:
                lastCodon = leftCoding[-3:]
                try:
                    leftLastAa = str(Seq(lastCodon).translate(table=translTable))
                except (TranslationError, KeyError, ValueError):
                    leftLastAa = str(Seq(lastCodon).translate(table=1))
                if leftLastAa == "*":
                    sameStrandCandidates.append((
                        rank,
                        (
                            "internal_stop",
                            f"{left.displayLabel} → {right.displayLabel}: {aa}",
                            (
                                f"Upstream CDS {left.displayLabel} retains its terminal stop codon (*) — "
                                f"remove it if a translational fusion with {right.displayLabel} is intended "
                                "(ignore for independent cistrons).",
                            ),
                        ),
                    ))
                    continue
            preRightPrefix = leftCoding[tailStart:] + intergenic
            preRightAligned = preRightPrefix[: (len(preRightPrefix) // 3) * 3]
            if len(preRightAligned) >= 3:
                try:
                    preRightAa = str(Seq(preRightAligned).translate(table=translTable))
                except (TranslationError, KeyError, ValueError):
                    preRightAa = str(Seq(preRightAligned).translate(table=1))
                if "*" in preRightAa:
                    sameStrandCandidates.append((
                        rank,
                        (
                            "internal_stop",
                            f"{left.displayLabel} → {right.displayLabel}: {aa}",
                            (
                                f"Premature stop codon (*) across fusion seam between {left.displayLabel} "
                                f"and {right.displayLabel}.",
                            ),
                        ),
                    ))
                    continue
            if totalOffset % 3 != 0:
                sameStrandCandidates.append((
                    rank,
                    (
                        "frameshift",
                        f"{left.displayLabel} → {right.displayLabel}: {aa} (offset +{totalOffset % 3} nt)",
                        (
                            f"CDS fusion frameshift between {left.displayLabel} and {right.displayLabel} "
                            f"({gap} bp between annotations; net offset {totalOffset % 3} nt mod 3).",
                        ),
                    ),
                ))
                continue
            internalAa = aa[:-1] if reachesRightEnd else aa
            if "*" in internalAa:
                sameStrandCandidates.append((
                    rank,
                    (
                        "internal_stop",
                        f"{left.displayLabel} → {right.displayLabel}: {aa}",
                        (
                            f"Premature stop codon (*) across fusion seam between {left.displayLabel} "
                            f"and {right.displayLabel}.",
                        ),
                    ),
                ))
                continue
            sameStrandCandidates.append((
                rank,
                ("in_frame", f"{left.displayLabel} → {right.displayLabel}: {aa}", ()),
            ))

    if sameStrandCandidates:
        sameStrandCandidates.sort(key=lambda item: item[0])
        return sameStrandCandidates[0][1]
    if invertedCandidates:
        invertedCandidates.sort(key=lambda item: item[0])
        return invertedCandidates[0][1]
    return "none", "", ()
