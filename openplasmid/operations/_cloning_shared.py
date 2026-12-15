"""Shared clean-room cloning helpers for Gibson / HiFi and Golden Gate workflows."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from itertools import groupby
import json
from math import ceil
import re
from uuid import NAMESPACE_URL, uuid5

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SimpleLocation
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.fragment_annotations import mapDigestAnnotations
from openplasmid.domain.fragments import DuplexGeometry, FragmentEnd, FragmentSpan
from openplasmid.domain.primers import PrimerChemistry, PrimerEntry, PrimerRevision
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.domain.validation import DEFINITE_DNA_BASES, sanitizeAsciiRecordIdentifier
from openplasmid.operations.conversion import reverseComplementBases
from openplasmid.operations.frame_check import extractCircularSlice
from openplasmid.operations.pcr import PcrSettings, findNearMatchOffTargetSites, previewPrimerBindings
from openplasmid.operations.primer_structures import (
    SANGER_SEQUENCING_CHEMISTRY,
    assessSinglePrimerStructures,
    estimateFullPrimerMelting,
    estimatePrimerMelting,
)


RESISTANCE_KEYWORDS = (
    "amp", "ampr", "bla", "kan", "kanr", "neo", "cam", "cat", "cmr", "spec",
    "aad", "tet", "zeo", "hyg", "puro", "blast", "gent", "aac", "aph",
    "ampicillin", "kanamycin", "chloramphenicol", "spectinomycin", "tetracycline",
)

ORIGIN_KEYWORDS = (
    "ori", "rep_origin", "colE1", "p15a", "pmb1", "puc", "psc101", "clodf13",
    "f1_ori", "sv40", "2mu", "ars", "cen", "replic",
)


@dataclass(frozen=True, slots=True)
class SangerVerificationPrimer:
    """Junction-spanning Sanger sequencing primer specification."""

    name: str
    partId: str
    partLabel: str
    sequence: str
    lengthNt: int
    tmC: float
    purification: str
    notes: str
    warnings: tuple[str, ...] = ()


def derivedOperationId(namespacePrefix: str, *parts: str) -> str:
    return str(uuid5(NAMESPACE_URL, json.dumps([namespacePrefix, *parts], ensure_ascii=True)))


def cleanDnaText(text: str) -> str:
    return "".join(str(text or "").split()).upper()


def validateDefiniteDna(text: str, label: str) -> str:
    cleaned = cleanDnaText(text)
    if set(cleaned) - DEFINITE_DNA_BASES:
        raise ValueError(f"{label} must contain only A, C, G, and T bases.")
    return cleaned


def sanitizeDisplayName(raw: str, fallback: str) -> str:
    cleaned = " ".join(str(raw or "").replace("\x00", "").split())
    return cleaned or fallback


def extractSpan(sequence: str, start: int, end: int, *, circular: bool) -> str:
    """Slice 0-based half-open [start, end) DNA bases, supporting circular wrap-around."""
    length = len(sequence)
    if length == 0:
        raise ValueError("Source DNA sequence cannot be empty.")
    if not circular:
        if not 0 <= start < end <= length:
            raise ValueError("Linear bounds must satisfy 0 <= start < end <= sequence length.")
        return sequence[start:end]
    start %= length
    end %= length
    if start == end:
        return sequence[start:] + sequence[:start]
    if start < end:
        return sequence[start:end]
    return sequence[start:] + sequence[:end]


def purificationTier(lengthNt: int, *, isDsDna: bool = False) -> str:
    if isDsDna:
        return "dsDNA Gene Fragment"
    if lengthNt <= 60:
        return "Standard Desalt"
    if lengthNt <= 100:
        return "PAGE"
    return "Long-oligo / PAGE"


def extensionSecondsForLength(lengthBp: int, chemistry: PrimerChemistry) -> int:
    """Estimate polymerase extension duration in seconds (Q5/Phusion ~30 s/kb; Taq ~60 s/kb)."""
    secPerKb = 60.0 if chemistry.polymerasePreset == "taq" else 30.0
    return max(15, int(ceil((lengthBp / 1000.0) * secPerKb)))


def hasAntibioticResistanceMarker(revision: SequenceRevision) -> bool:
    for feature in revision.features:
        haystack = " ".join((feature.displayLabel, feature.type, *feature.qualifierValues("note"))).lower()
        if any(token in haystack for token in RESISTANCE_KEYWORDS):
            return True
    return False


def hasReplicationOrigin(revision: SequenceRevision) -> bool:
    for feature in revision.features:
        if feature.type == "rep_origin":
            return True
        haystack = " ".join((feature.displayLabel, feature.type, *feature.qualifierValues("note"))).lower()
        if any(token in haystack for token in ORIGIN_KEYWORDS):
            return True
    return False


def coalesceOriginBridgedLinearParts(parts: list[SimpleLocation]) -> list[SimpleLocation]:
    """Merge physically contiguous parts that only split because the parent feature crossed origin."""
    if len(parts) < 2:
        return parts
    merged: list[SimpleLocation] = [parts[0]]
    for loc in parts[1:]:
        prev = merged[-1]
        if prev.strand in (1, -1) and prev.strand == loc.strand:
            if loc.strand == 1 and int(prev.end) == int(loc.start):
                merged[-1] = SimpleLocation(prev.start, loc.end, strand=1)
                continue
            if loc.strand == -1 and int(loc.end) == int(prev.start):
                merged[-1] = SimpleLocation(loc.start, prev.end, strand=-1)
                continue
        merged.append(loc)
    return merged


def sliceRevisionWithFeatures(
    source: SequenceRevision,
    start: int,
    end: int,
    *,
    circular: bool,
    label: str,
    partialValue: str = "digest",
) -> SequenceRevision:
    """Create a linear sub-revision carrying surviving annotations for mapAssemblyAnnotations."""
    seq = source.sequence.upper()
    length = len(seq)
    subSeq = extractSpan(seq, start, end, circular=circular)
    subLen = len(subSeq)

    if not circular:
        segments = ((start, end),)
    else:
        s0, e0 = start % length, end % length
        if s0 == e0:
            segments = ((s0, length), (0, s0)) if s0 > 0 else ((0, length),)
        elif s0 < e0:
            segments = ((s0, e0),)
        else:
            segments = ((s0, length), (0, e0))

    sourceSpans = tuple(
        FragmentSpan(segStart, segEnd)
        for segStart, segEnd in segments
        if segStart < segEnd
    )

    cleanPartName = sanitizeDisplayName(label, "part")
    partId = sanitizeAsciiRecordIdentifier(cleanPartName, "part", maxLength=24)
    record = SeqRecord(
        Seq(subSeq),
        id=partId,
        name=cleanPartName,
        description=source.description,
        annotations={"molecule_type": "DNA", "topology": "linear"},
    )
    span = FragmentSpan(0, subLen)
    bluntEnd = FragmentEnd("blunt", "", None, "unknown", "unknown")
    geometry = DuplexGeometry(span, span, bluntEnd, bluntEnd)
    isUncut = not circular and source.topology != "circular" and start == 0 and end == length
    mappings, _ = mapDigestAnnotations(
        source,
        record,
        sourceSpans,
        geometry,
        isUncut=isUncut,
        makeFeatureId=lambda fid, idx: f"{fid}_{idx}",
        partialValue=partialValue,
        trackCutSplitOrigin=True,
    )

    if circular or source.topology == "circular":
        for feat, mapping in zip(record.features, mappings, strict=True):
            srcFeat = source.findFeature(mapping.sourceFeatureId)
            if (
                srcFeat is not None
                and not source.hasUnverifiedFeatureTraversal(srcFeat)
                and any(p.start == 0 for p in srcFeat.parts)
                and any(p.end == length for p in srcFeat.parts)
                and isinstance(feat.location, CompoundLocation)
                and feat.location.operator == "join"
            ):
                mergedParts = coalesceOriginBridgedLinearParts(list(feat.location.parts))
                if len(mergedParts) < len(feat.location.parts):
                    feat.location = (
                        mergedParts[0]
                        if len(mergedParts) == 1
                        else CompoundLocation(mergedParts, operator="join")
                    )

    return SequenceRevision.fromSeqRecord(record, moleculeType="DNA", duplexGeometry=geometry)


def pickBindingCore(
    coreRegion: str,
    *,
    isReverse: bool,
    tail5to3: str,
    chemistry: PrimerChemistry,
    template: SequenceRevision | None,
    minLen: int = 18,
    maxLen: int = 30,
    isCanceled: Callable[[], bool] | None = None,
) -> tuple[str, float, float | None, tuple[str, ...]]:
    """Select an optimal 3' annealing core (18-30 nt) while screening single tailed primer structures."""
    targetTm = 63.0 if chemistry.polymerasePreset == "neb_q5" else 60.0
    maxAllowed = min(maxLen, len(coreRegion))
    minAllowed = min(minLen, maxAllowed)
    best: tuple[float, str, float, float | None, tuple[str, ...]] | None = None

    for length in range(minAllowed, maxAllowed + 1):
        if isCanceled is not None and isCanceled():
            break
        core = reverseComplementBases(coreRegion[-length:], "DNA") if isReverse else coreRegion[:length]
        if set(core) - DEFINITE_DNA_BASES:
            continue
        entry = PrimerEntry("Reverse" if isReverse else "Forward", core, tail5to3)
        coreEst = estimatePrimerMelting(entry, chemistry)
        if coreEst.tmC is None:
            continue
        tmC = coreEst.tmC
        fullEst = estimateFullPrimerMelting(entry, chemistry)
        fullTmC = fullEst.tmC
        gc = 100.0 * (core.count("G") + core.count("C")) / len(core)
        longestRun = max(sum(1 for _ in g) for _, g in groupby(core))

        penalty = abs(tmC - targetTm) * 2.0
        warnings: list[str] = []
        if tmC < 55.0:
            penalty += (55.0 - tmC) * 4.0
            warnings.append(f"3′ annealing core Tm ({tmC:.1f} °C) is below 55 °C.")
        elif tmC > 70.0:
            penalty += (tmC - 70.0) * 3.5
            warnings.append(f"3′ annealing core Tm ({tmC:.1f} °C) is above 70 °C.")
        if gc < 35.0 or gc > 65.0:
            penalty += 3.0
        if longestRun > 4:
            penalty += 3.0 * (longestRun - 4)
            warnings.append(f"3′ annealing core has a {longestRun}-nt homopolymer run.")
        if entry.hasThreePrimeGcClamp:
            penalty -= 1.0

        hp, sd = assessSinglePrimerStructures(entry, chemistry)
        if hp.predicted:
            penalty += 8.0
            warnings.append(f"Full primer hairpin ({hp.tmC:.1f} °C).")
        if sd.predicted:
            penalty += 18.0 if sd.threePrimeExtendable else 7.0
            warnings.append(
                f"Full primer {'3′ extendable ' if sd.threePrimeExtendable else ''}self-dimer ({sd.tmC:.1f} °C)."
            )

        if template is not None:
            rev = PrimerRevision("Core", core)
            preview = previewPrimerBindings(
                template,
                rev,
                PcrSettings(
                    chemistry=chemistry,
                    allowStickyTemplate=(template.duplexGeometry is not None),
                    maxTemplateBp=min(8_000_000, max(1_000_000, len(template))),
                ),
            )
            if len(preview.sites) > 1:
                penalty += 20.0 * (len(preview.sites) - 1)
                warnings.append(f"3′ annealing core binds {len(preview.sites)} exact sites on template.")

        candidate = (penalty, core, tmC, fullTmC, tuple(dict.fromkeys(warnings)))
        if best is None or candidate[0] < best[0]:
            best = candidate

    if best is None:
        fallback = reverseComplementBases(coreRegion[-minAllowed:], "DNA") if isReverse else coreRegion[:minAllowed]
        return fallback, 55.0, None, ("Could not optimize 3′ annealing core; using minimum-length binding sequence.",)
    _, core, tmC, fullTmC, warnings = best
    extraWarns = list(warnings)
    if template is not None and (isCanceled is None or not isCanceled()):
        nearHits = findNearMatchOffTargetSites(
            template,
            PrimerRevision("Core", core),
            PcrSettings(
                chemistry=chemistry,
                allowStickyTemplate=(template.duplexGeometry is not None),
                maxTemplateBp=min(8_000_000, max(1_000_000, len(template))),
            ),
            maxMismatches=2,
            minSeedBp=10,
            isCanceled=isCanceled if isCanceled is not None else (lambda: False),
        )
        if nearHits:
            extraWarns.append(
                f"3′ annealing core has {len(nearHits)} near-match off-target binding site(s) "
                f"(≥10 nt 3′ seed with ≤2 mismatches)."
            )
    return core, tmC, fullTmC, tuple(dict.fromkeys(extraWarns))


_HOMOPOLYMER_RE = re.compile(r"G{6,}|C{6,}|A{10,}|T{10,}")


def assessDnaFragmentSynthesis(label: str, sequence: str) -> list[str]:
    """Screen synthetic dsDNA blocks/gene fragments against vendor length & complexity limits."""
    warnings: list[str] = []
    n = len(sequence)
    if n < 125:
        warnings.append(
            f"{label}: total synthetic fragment length ({n} bp) is below 125 bp minimum for IDT gBlocks; "
            "consider an annealed ssDNA oligo duplex or PCR amplicon."
        )
    elif n > 5000:
        warnings.append(
            f"{label}: total synthetic fragment length ({n:,} bp) exceeds 5,000 bp Twist Gene Fragment limit."
        )
    elif n > 3000:
        warnings.append(
            f"{label}: total synthetic fragment length ({n:,} bp) exceeds 3,000 bp IDT gBlocks limit "
            "(compatible with Twist Gene Fragments up to 5,000 bp)."
        )
    elif n < 300:
        warnings.append(
            f"{label}: length ({n} bp) supports IDT gBlocks (125–3,000 bp) but is below 300 bp minimum for "
            "IDT eBlocks and Twist Gene Fragments (300–5,000 bp)."
        )
    elif n > 1500:
        warnings.append(
            f"{label}: length ({n:,} bp) supports IDT gBlocks (≤3,000 bp) and Twist Gene Fragments (≤5,000 bp), "
            "above 1,500 bp IDT eBlocks limit."
        )
    if n > 0:
        gc = 100.0 * (sequence.count("G") + sequence.count("C")) / n
        if gc < 25.0 or gc > 65.0:
            warnings.append(f"{label}: overall GC content ({gc:.1f}%) is outside typical 25–65% dsDNA block synthesis guidelines.")
        if n >= 50:
            gcWindows = [
                100.0 * (sequence[i : i + 50].count("G") + sequence[i : i + 50].count("C")) / 50.0
                for i in range(0, n - 49, 10)
            ]
            worstSpike = max(gcWindows)
            lowestSpike = min(gcWindows)
            if worstSpike > 80.0 or lowestSpike < 20.0:
                warnings.append(
                    f"{label}: extreme 50 bp local GC window ({lowestSpike:.0f}%–{worstSpike:.0f}%) may delay or block gene synthesis."
                )
        homopolymerMatch = _HOMOPOLYMER_RE.search(sequence)
        if homopolymerMatch is not None:
            matched = homopolymerMatch.group(0)
            warnings.append(f"{label}: contains {len(matched)}-bp poly-{matched[0]} homopolymer (risk of synthesis failure).")
        if n >= 60:
            endWin = sequence[:50]
            tailWin = sequence[-50:]
            for kStart in range(len(endWin) - 17):
                kmer = endWin[kStart : kStart + 18]
                if kmer in tailWin or reverseComplementBases(kmer, "DNA") in tailWin:
                    warnings.append(f"{label}: ≥18 bp terminal repeat/inverted repeat near fragment ends may impair synthesis.")
                    break
    return warnings


def designSangerVerificationPrimers(
    product: SequenceRevision,
    junctionBounds: Sequence[tuple[int, int, int]],
    chemistry: PrimerChemistry,
    *,
    isCanceled: Callable[[], bool] | None = None,
) -> tuple[SangerVerificationPrimer, ...]:
    """Design unique Sanger verification primers positioned 80-150 bp outside each junction."""
    _ = chemistry
    sangerChem = SANGER_SEQUENCING_CHEMISTRY
    seq = product.sequence.upper()
    totalLen = len(seq)
    if totalLen < 160 or not junctionBounds:
        return ()
    circular = product.topology == "circular"
    primers: list[SangerVerificationPrimer] = []
    covered: set[int] = set()

    for jIdx, jStart, jEnd in junctionBounds:
        if isCanceled is not None and isCanceled():
            break
        if jIdx in covered:
            continue
        best: tuple[float, str, float, int, str, tuple[str, ...]] | None = None
        for offset in range(95, 155, 5):
            if not circular and jStart - offset < 0:
                continue
            startPos = (jStart - offset) % totalLen if circular else (jStart - offset)
            for length in (20, 21, 19, 22, 18, 23, 24):
                cand = extractCircularSlice(seq, startPos, length)
                if len(cand) != length or set(cand) - DEFINITE_DNA_BASES:
                    continue
                est = estimatePrimerMelting(PrimerEntry("Forward", cand, ""), sangerChem)
                if est.tmC is None or not 54.0 <= est.tmC <= 64.0:
                    continue
                if any(sum(1 for _ in g) > 4 for _, g in groupby(cand)):
                    continue
                hp, sd = assessSinglePrimerStructures(PrimerEntry("Forward", cand, ""), sangerChem)
                if hp.predicted or sd.threePrimeExtendable:
                    continue
                rev = PrimerRevision(f"Seq_J{jIdx}", cand)
                preview = previewPrimerBindings(
                    product,
                    rev,
                    PcrSettings(
                        chemistry=sangerChem,
                        allowStickyTemplate=(product.duplexGeometry is not None),
                        maxTemplateBp=min(8_000_000, max(1_000_000, len(product))),
                    ),
                )
                if len(preview.sites) != 1:
                    continue
                score = abs(est.tmC - 58.0) + abs(offset - 115) * 0.05
                if sd.predicted:
                    score += 4.0
                if cand[-1] in ("G", "C"):
                    score -= 0.5
                pWarns: tuple[str, ...] = (f"Self-dimer predicted ({sd.tmC:.1f} °C).",) if sd.predicted else ()
                if best is None or score < best[0]:
                    best = (score, cand, est.tmC, startPos, "fwd", pWarns)
            if best is not None and best[0] < 2.0:
                break

        if best is None:
            for offset in range(95, 155, 5):
                if not circular and jEnd + offset + 24 > totalLen:
                    continue
                endPos = (jEnd + offset) % totalLen if circular else (jEnd + offset)
                for length in (20, 21, 19, 22, 18, 23, 24):
                    raw = extractCircularSlice(seq, endPos, length)
                    cand = reverseComplementBases(raw, "DNA")
                    if len(cand) != length or set(cand) - DEFINITE_DNA_BASES:
                        continue
                    est = estimatePrimerMelting(PrimerEntry("Reverse", cand, ""), sangerChem)
                    if est.tmC is None or not 54.0 <= est.tmC <= 64.0:
                        continue
                    if any(sum(1 for _ in g) > 4 for _, g in groupby(cand)):
                        continue
                    hp, sd = assessSinglePrimerStructures(PrimerEntry("Reverse", cand, ""), sangerChem)
                    if hp.predicted or sd.threePrimeExtendable:
                        continue
                    rev = PrimerRevision(f"Seq_J{jIdx}_R", cand)
                    preview = previewPrimerBindings(
                        product,
                        rev,
                        PcrSettings(
                            chemistry=sangerChem,
                            allowStickyTemplate=(product.duplexGeometry is not None),
                            maxTemplateBp=min(8_000_000, max(1_000_000, len(product))),
                        ),
                    )
                    if len(preview.sites) != 1:
                        continue
                    score = abs(est.tmC - 58.0) + abs(offset - 115) * 0.05
                    if sd.predicted:
                        score += 4.0
                    if cand[-1] in ("G", "C"):
                        score -= 0.5
                    pWarns = (f"Self-dimer predicted ({sd.tmC:.1f} °C).",) if sd.predicted else ()
                    if best is None or score < best[0]:
                        best = (score, cand, est.tmC, endPos, "rev", pWarns)
                if best is not None and best[0] < 2.0:
                    break

        if best is None:
            continue
        _, oligoSeq, tmC, anchorPos, direction, sangerWarns = best
        nearHits = findNearMatchOffTargetSites(
            product,
            PrimerRevision(f"Seq_J{jIdx}", oligoSeq),
            PcrSettings(
                chemistry=sangerChem,
                allowStickyTemplate=(product.duplexGeometry is not None),
                maxTemplateBp=min(8_000_000, max(1_000_000, len(product))),
            ),
            maxMismatches=2,
            minSeedBp=10,
            isCanceled=isCanceled if isCanceled is not None else (lambda: False),
        )
        if nearHits:
            sangerWarns = (*sangerWarns, f"{len(nearHits)} near-match off-target binding site(s) on construct.")

        coveredHere = [jIdx]
        for otherIdx, oStart, oEnd in junctionBounds:
            if otherIdx == jIdx:
                continue
            if direction == "fwd":
                dist = (oStart - anchorPos) % totalLen if circular else (oStart - anchorPos)
            else:
                dist = (anchorPos - oEnd) % totalLen if circular else (anchorPos - oEnd)
            if 65 <= dist <= 550:
                coveredHere.append(otherIdx)
        for item in coveredHere:
            covered.add(item)
        covLabel = ", ".join(f"J{num}" for num in coveredHere)
        suffix = "F" if direction == "fwd" else "R"
        primers.append(SangerVerificationPrimer(
            name=f"Seq_J{jIdx}_{suffix}",
            partId=f"junction-{jIdx}",
            partLabel=f"Verify {covLabel}",
            sequence=oligoSeq,
            lengthNt=len(oligoSeq),
            tmC=tmC,
            purification=purificationTier(len(oligoSeq)),
            notes=f"Sanger sequencing primer covering {covLabel} (binds at {anchorPos + 1:,} bp)",
            warnings=sangerWarns,
        ))
    return tuple(primers)
