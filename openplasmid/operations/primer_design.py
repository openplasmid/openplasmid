"""Automated PCR primer pair design and 5′-tail builders (Restriction, Gibson, Golden Gate)."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from functools import lru_cache
from itertools import groupby
from math import isfinite
import re

from Bio.Data.IUPACData import ambiguous_dna_values

from openplasmid.domain.catalogues import EnzymeRecord
from openplasmid.domain.primers import (
    PrimerChemistry, PrimerEntry, PrimerRevision, recommendedAnnealingC,
)
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.domain.validation import DEFINITE_DNA_BASES
from openplasmid.operations.conversion import reverseComplementBases
from openplasmid.operations.pcr import (
    PcrSettings, findNearMatchOffTargetSites, previewPrimerBindings,
)
from openplasmid.operations.primer_structures import (
    NEB_OVERLAP_REFERENCE_CHEMISTRY,
    assessHeterodimer, assessSinglePrimerStructures, estimatePrimerMelting,
)


_CONCRETE_PREFERENCE = "GCAT"


@dataclass(frozen=True, slots=True)
class PrimerDesignOptions:
    """Constraints and target chemistry for automated PCR primer pair selection."""

    targetTmC: float = 60.0
    minTmC: float = 55.0
    maxTmC: float = 68.0
    maxTmDiffC: float = 3.0
    minLength: int = 18
    maxLength: int = 30
    minGcPercent: float = 35.0
    maxGcPercent: float = 65.0
    requireThreePrimeGcClamp: bool = False
    maxHomopolymer: int = 4
    chemistry: PrimerChemistry = PrimerChemistry()
    maxCandidates: int = 5
    flankToleranceBp: int = 0

    def __post_init__(self) -> None:
        if (
            type(self.minLength) is not int
            or type(self.maxLength) is not int
            or not 10 <= self.minLength <= self.maxLength <= 60
        ):
            raise ValueError("Primer length bounds must lie within 10–60 nt.")
        for fieldName in ("minTmC", "targetTmC", "maxTmC", "maxTmDiffC", "minGcPercent", "maxGcPercent"):
            val = getattr(self, fieldName)
            if type(val) not in (int, float) or not isfinite(val):
                raise ValueError(f"{fieldName} must be a finite number.")
        if not 0.0 <= self.minTmC <= self.targetTmC <= self.maxTmC <= 95.0:
            raise ValueError("Primer Tm bounds must satisfy minTmC <= targetTmC <= maxTmC.")
        if not 0.0 <= self.maxTmDiffC <= 50.0:
            raise ValueError("maxTmDiffC must lie within 0–50 °C.")
        if not 0.0 <= self.minGcPercent <= self.maxGcPercent <= 100.0:
            raise ValueError("Primer GC bounds must satisfy 0 <= minGcPercent <= maxGcPercent <= 100.")
        if type(self.maxHomopolymer) is not int or self.maxHomopolymer < 1:
            raise ValueError("maxHomopolymer must be a positive integer.")
        if not isinstance(self.chemistry, PrimerChemistry):
            raise ValueError("chemistry must be a PrimerChemistry instance.")
        if type(self.maxCandidates) is not int or self.maxCandidates < 1:
            raise ValueError("maxCandidates must be at least 1.")
        if type(self.flankToleranceBp) is not int or not 0 <= self.flankToleranceBp <= 500:
            raise ValueError("flankToleranceBp must lie within 0–500 bp.")


@dataclass(frozen=True, slots=True)
class DesignedPrimerPair:
    """One ranked candidate primer pair with thermal, structure, and uniqueness metrics."""

    forward: PrimerRevision
    reverse: PrimerRevision
    forwardTmC: float
    reverseTmC: float
    recommendedTaC: float
    productSizeBp: int
    score: float
    warnings: tuple[str, ...] = ()


def _extractRegion(sequence: str, start: int, end: int, *, circular: bool, fullCircle: bool = False) -> str:
    length = len(sequence)
    if length == 0:
        raise ValueError("Template sequence must not be empty.")
    if not circular:
        if not 0 <= start < end <= length:
            raise ValueError("Target bounds must lie inside the linear template.")
        return sequence[start:end]
    if start == end and not fullCircle:
        raise ValueError("Target bounds must span at least one base.")
    start %= length
    end %= length
    if end <= start:
        return sequence[start:] + sequence[:end]
    return sequence[start:end]


def _cheapPrimerScore(
    sequence: str, options: PrimerDesignOptions, *, role: str, shift: int = 0,
) -> tuple[float, float, tuple[str, ...], PrimerEntry] | None:
    if set(sequence) - DEFINITE_DNA_BASES:
        return None
    entry = PrimerEntry(role, sequence, "")
    est = estimatePrimerMelting(entry, options.chemistry)
    if est.tmC is None:
        return None
    tmC = est.tmC
    gc = 100.0 * (sequence.count("G") + sequence.count("C")) / len(sequence)
    longestRun = max(sum(1 for _ in g) for _, g in groupby(sequence))

    penalty = abs(tmC - options.targetTmC) * 2.0 + 0.15 * shift
    warnings: list[str] = []
    if tmC < options.minTmC:
        penalty += (options.minTmC - tmC) * 4.0
        warnings.append(f"{role} Tm ({tmC:.1f} °C) is below {options.minTmC:.1f} °C.")
    elif tmC > options.maxTmC:
        penalty += (tmC - options.maxTmC) * 4.0
        warnings.append(f"{role} Tm ({tmC:.1f} °C) is above {options.maxTmC:.1f} °C.")
    if gc < options.minGcPercent or gc > options.maxGcPercent:
        penalty += 3.0
        warnings.append(f"{role} GC ({gc:.1f}%) outside {options.minGcPercent:.0f}–{options.maxGcPercent:.0f}%.")
    if longestRun > options.maxHomopolymer:
        penalty += 4.0 * (longestRun - options.maxHomopolymer)
        warnings.append(f"{role} has a {longestRun}-nt homopolymer run.")
    if options.requireThreePrimeGcClamp and not entry.hasThreePrimeGcClamp:
        penalty += 5.0
        warnings.append(f"{role} lacks a 3′ GC clamp.")
    return penalty, tmC, tuple(warnings), entry


def _finishSinglePrimerScore(
    entry: PrimerEntry,
    cheapPenalty: float,
    tmC: float,
    cheapWarnings: tuple[str, ...],
    options: PrimerDesignOptions,
    template: SequenceRevision,
    *,
    role: str,
    isCanceled: Callable[[], bool] | None = None,
) -> tuple[float, float, tuple[str, ...]] | None:
    canceled = isCanceled if isCanceled is not None else (lambda: False)
    if canceled():
        return None
    penalty = cheapPenalty
    warnings = list(cheapWarnings)

    # Evaluate hairpin and self-dimer on the candidate oligo.
    checks = assessSinglePrimerStructures(entry, options.chemistry, isCanceled=canceled)
    if canceled() or len(checks) != 2:
        return None
    hp, sd = checks
    if hp.predicted:
        penalty += 8.0
        warnings.append(f"{role} hairpin ({hp.tmC:.1f} °C).")
    if sd.predicted:
        penalty += 15.0 if sd.threePrimeExtendable else 8.0
        warnings.append(
            f"{role} {'3′ extendable ' if sd.threePrimeExtendable else ''}self-dimer ({sd.tmC:.1f} °C)."
        )

    # Check whole-template uniqueness (exact + near-match off-target binding).
    rev = PrimerRevision(role, entry.sequence)
    pcrSettings = PcrSettings(
        chemistry=options.chemistry,
        allowStickyTemplate=(template.duplexGeometry is not None),
        maxTemplateBp=min(8_000_000, max(1_000_000, len(template))),
    )
    exactPreview = previewPrimerBindings(template, rev, pcrSettings, isCanceled=canceled)
    if canceled():
        return None
    if len(exactPreview.sites) != 1:
        penalty += 25.0 * abs(len(exactPreview.sites) - 1)
        warnings.append(f"{role} has {len(exactPreview.sites)} exact template sites.")
    nearSites = findNearMatchOffTargetSites(
        template, rev, pcrSettings, isCanceled=canceled,
    )
    if canceled():
        return None
    if nearSites:
        penalty += 5.0 * min(len(nearSites), 4)
        warnings.append(f"{role} has {len(nearSites)} near-match off-target site(s).")

    return penalty, tmC, tuple(warnings)


def _singlePrimerScore(
    sequence: str, options: PrimerDesignOptions, template: SequenceRevision, *,
    role: str, isCanceled: Callable[[], bool] | None = None,
) -> tuple[float, float, tuple[str, ...]] | None:
    canceled = isCanceled if isCanceled is not None else (lambda: False)
    if canceled():
        return None
    cheap = _cheapPrimerScore(sequence, options, role=role)
    if cheap is None:
        return None
    cheapPenalty, tmC, cheapWarnings, entry = cheap
    return _finishSinglePrimerScore(
        entry, cheapPenalty, tmC, cheapWarnings, options, template, role=role, isCanceled=canceled,
    )


def _selectPreFilteredCandidates(
    cheapList: list[tuple[float, float, tuple[str, ...], PrimerEntry, int]],
    minKeep: int,
    maxKeep: int,
) -> list[tuple[float, float, tuple[str, ...], PrimerEntry, int]]:
    if not cheapList:
        return []
    ordered = sorted(cheapList, key=lambda item: item[0])
    promising = [item for item in ordered if not item[2]][:maxKeep]
    if len(promising) < minKeep:
        seen = {(item[3].sequence, item[4]) for item in promising}
        for item in ordered:
            key = (item[3].sequence, item[4])
            if key not in seen:
                promising.append(item)
                seen.add(key)
                if len(promising) >= minKeep:
                    break
    return promising


def designPcrPrimers(
    template: SequenceRevision, targetStart: int, targetEnd: int, *,
    options: PrimerDesignOptions | None = None,
    forwardName: str = "Forward", reverseName: str = "Reverse",
    fullCircle: bool = False,
    isCanceled: Callable[[], bool] | None = None,
) -> tuple[DesignedPrimerPair, ...]:
    """Design ranked forward/reverse PCR primer pairs flanking ``[targetStart, targetEnd)``."""
    opts = options if options is not None else PrimerDesignOptions()
    if template.moleculeType != "DNA" or template.topology not in ("linear", "circular"):
        raise ValueError("Primer design requires DNA with linear or circular topology.")
    templateSeq = template.sequence.upper()
    circular = template.topology == "circular"
    region = _extractRegion(
        templateSeq, targetStart, targetEnd,
        circular=circular, fullCircle=fullCircle,
    )
    if len(region) < opts.minLength:
        raise ValueError(f"Target region ({len(region)} bp) is shorter than minLength ({opts.minLength} nt).")

    canceled = isCanceled if isCanceled is not None else (lambda: False)
    tmplLen = len(templateSeq)
    maxLen = min(opts.maxLength, len(region))
    maxShift = 0 if fullCircle else opts.flankToleranceBp

    fwdCheap: list[tuple[float, float, tuple[str, ...], PrimerEntry, int]] = []
    revCheap: list[tuple[float, float, tuple[str, ...], PrimerEntry, int]] = []

    for shift in range(0, maxShift + 1):
        if circular:
            if len(region) + shift > tmplLen:
                continue
            fwdFlank = _extractRegion(
                templateSeq, (targetStart - shift) % tmplLen, targetEnd,
                circular=True, fullCircle=(len(region) + shift == tmplLen),
            )
            revFlank = _extractRegion(
                templateSeq, targetStart, (targetEnd + shift) % tmplLen,
                circular=True, fullCircle=(len(region) + shift == tmplLen),
            )
        else:
            fwdFlank = templateSeq[targetStart - shift : targetEnd] if targetStart - shift >= 0 else ""
            revFlank = templateSeq[targetStart : targetEnd + shift] if targetEnd + shift <= tmplLen else ""

        for length in range(opts.minLength, min(maxLen, len(fwdFlank)) + 1) if fwdFlank else ():
            if canceled():
                return ()
            fwdSeq = fwdFlank[:length]
            cheapFwd = _cheapPrimerScore(fwdSeq, opts, role="Forward", shift=shift)
            if cheapFwd is not None:
                fwdCheap.append((*cheapFwd, shift))

        for length in range(opts.minLength, min(maxLen, len(revFlank)) + 1) if revFlank else ():
            if canceled():
                return ()
            revSeq = reverseComplementBases(revFlank[-length:], "DNA")
            cheapRev = _cheapPrimerScore(revSeq, opts, role="Reverse", shift=shift)
            if cheapRev is not None:
                revCheap.append((*cheapRev, shift))

    minKeep = max(8, opts.maxCandidates)
    maxKeep = max(16, opts.maxCandidates * 3) if maxShift > 0 else max(len(fwdCheap), len(revCheap))
    preFwd = _selectPreFilteredCandidates(fwdCheap, minKeep, maxKeep)
    preRev = _selectPreFilteredCandidates(revCheap, minKeep, maxKeep)

    fwdCandidates: list[tuple[float, str, float, tuple[str, ...], int]] = []
    for cheapPen, tmC, cheapWarn, entry, shift in preFwd:
        scoredFwd = _finishSinglePrimerScore(
            entry, cheapPen, tmC, cheapWarn, opts, template, role="Forward", isCanceled=canceled,
        )
        if canceled():
            return ()
        if scoredFwd is not None:
            fwdCandidates.append((scoredFwd[0], entry.sequence, scoredFwd[1], scoredFwd[2], shift))

    revCandidates: list[tuple[float, str, float, tuple[str, ...], int]] = []
    for cheapPen, tmC, cheapWarn, entry, shift in preRev:
        scoredRev = _finishSinglePrimerScore(
            entry, cheapPen, tmC, cheapWarn, opts, template, role="Reverse", isCanceled=canceled,
        )
        if canceled():
            return ()
        if scoredRev is not None:
            revCandidates.append((scoredRev[0], entry.sequence, scoredRev[1], scoredRev[2], shift))

    fwdCandidates.sort(key=lambda item: item[0])
    revCandidates.sort(key=lambda item: item[0])
    topFwd = fwdCandidates[:8]
    topRev = revCandidates[:8]

    pairs: list[DesignedPrimerPair] = []
    for fPen, fSeq, fTm, fWarn, fShift in topFwd:
        for rPen, rSeq, rTm, rWarn, rShift in topRev:
            if canceled():
                return ()
            if circular and not fullCircle and len(region) + fShift + rShift > tmplLen:
                continue
            tmDiff = abs(fTm - rTm)
            pairPenalty = fPen + rPen + tmDiff * 2.5
            warnings = list(fWarn) + list(rWarn)
            if tmDiff > opts.maxTmDiffC:
                pairPenalty += (tmDiff - opts.maxTmDiffC) * 5.0
                warnings.append(f"Primer ΔTm ({tmDiff:.1f} °C) exceeds {opts.maxTmDiffC:.1f} °C.")
            het = assessHeterodimer(
                PrimerEntry("Forward", fSeq, ""), PrimerEntry("Reverse", rSeq, ""), opts.chemistry,
                isCanceled=canceled,
            )
            if canceled() or het is None:
                return ()
            if het.predicted:
                pairPenalty += 18.0 if het.threePrimeExtendable else 9.0
                warnings.append(
                    f"Pair {'3′ extendable ' if het.threePrimeExtendable else ''}dimer ({het.tmC:.1f} °C)."
                )
            taC = recommendedAnnealingC(fTm, rTm, opts.chemistry)
            pairs.append(DesignedPrimerPair(
                forward=PrimerRevision(forwardName, fSeq),
                reverse=PrimerRevision(reverseName, rSeq),
                forwardTmC=fTm,
                reverseTmC=rTm,
                recommendedTaC=taC,
                productSizeBp=len(region) + fShift + rShift,
                score=pairPenalty,
                warnings=tuple(dict.fromkeys(warnings)),
            ))
    pairs.sort(key=lambda item: item.score)
    return tuple(pairs[:opts.maxCandidates])


def _concreteMotif(motif: str) -> str:
    """Resolve IUPAC recognition motif to a concrete DNA string preferring G > C > A > T."""
    resolved = []
    for symbol in motif.upper():
        options = ambiguous_dna_values.get(symbol, symbol)
        chosen = next((base for base in _CONCRETE_PREFERENCE if base in options), options[0])
        resolved.append(chosen)
    return "".join(resolved)


@lru_cache(maxsize=256)
def _degenerateMotifRegex(motif: str) -> re.Pattern[str]:
    parts = []
    for ch in motif:
        letters = ambiguous_dna_values[ch]
        parts.append(letters if len(letters) == 1 else f"[{letters}]")
    return re.compile(f"(?={''.join(parts)})")


def _motifMatchesRegion(motif: str, sequence: str) -> int:
    """Count overlapping occurrences of an IUPAC motif on either strand of an unmethylated dsDNA amplicon."""
    seq = sequence.upper()
    m = motif.upper()
    mLen = len(m)
    if mLen == 0 or "|" in m or len(seq) < mLen:
        return 0
    if any(ch not in ambiguous_dna_values for ch in m):
        return 0
    palindromic = reverseComplementBases(m, "DNA") == m
    strands = (seq,) if palindromic else (seq, reverseComplementBases(seq, "DNA"))
    hits = 0
    if set(m) <= DEFINITE_DNA_BASES:
        for strandSeq in strands:
            pos = strandSeq.find(m)
            while pos != -1:
                hits += 1
                pos = strandSeq.find(m, pos + 1)
    else:
        pattern = _degenerateMotifRegex(m)
        for strandSeq in strands:
            hits += sum(1 for _ in pattern.finditer(strandSeq))
    return hits


def buildRestrictionTail(
    enzyme: EnzymeRecord, *, clampBases: str = "TAAGCA", ampliconSequence: str = "",
    isReverse: bool = False,
) -> tuple[str, tuple[str, ...]]:
    """Build a 5′ restriction-site tail (clamp + site) and screen the unmethylated amplicon."""
    motif = enzyme.recognitionSite.upper()
    if "|" in motif or not motif or any(ch not in ambiguous_dna_values for ch in motif):
        raise ValueError(
            f"{enzyme.name} has an unsupported or bipartite recognition site ({enzyme.recognitionSite}) for 5′ restriction tails."
        )
    tail = clampBases.upper() + _concreteMotif(motif)
    warnings: list[str] = []
    if ampliconSequence:
        seqUpper = ampliconSequence.upper()
        synthesized = (
            seqUpper + reverseComplementBases(tail, "DNA")
            if isReverse
            else tail + seqUpper
        )
        tailHits = _motifMatchesRegion(motif, tail)
        internalHits = max(0, _motifMatchesRegion(motif, synthesized) - tailHits)
        if internalHits > 0:
            warnings.append(
                f"{enzyme.name} ({motif}) cuts internally {internalHits} time(s) inside the "
                "unmethylated PCR amplicon."
            )
    return tail, tuple(warnings)


def buildGibsonTails(
    vectorSequence: str, cutIndex: int, *, circular: bool = True,
    targetOverlapTmC: float = 60.0, minOverlap: int = 15, maxOverlap: int = 40,
    chemistry: PrimerChemistry | None = None,
) -> tuple[str, str]:
    """Build 5′ Gibson/NEB HiFi homology tails (forwardTail, reverseTail) around a vector cut site."""
    seq = vectorSequence.upper()
    length = len(seq)
    if minOverlap < 1 or minOverlap > maxOverlap:
        raise ValueError("Overlap limits must satisfy 1 <= minOverlap <= maxOverlap.")
    if length < minOverlap:
        raise ValueError("Vector sequence is shorter than minOverlap.")
    if not circular and not (minOverlap <= cutIndex <= length - minOverlap):
        raise ValueError("Linear cutIndex must leave at least minOverlap bases on both flanking arms.")
    armLimit = min(maxOverlap, length)
    conditions = chemistry if chemistry is not None else NEB_OVERLAP_REFERENCE_CHEMISTRY

    def growArm(bases5to3: str, *, fromEnd: bool = False) -> str:
        chosen = bases5to3[-minOverlap:] if fromEnd else bases5to3[:minOverlap]
        for size in range(minOverlap, min(armLimit, len(bases5to3)) + 1):
            cand = bases5to3[-size:] if fromEnd else bases5to3[:size]
            est = estimatePrimerMelting(PrimerEntry("Overlap", cand, ""), conditions)
            chosen = cand
            if est.tmC is not None and est.tmC >= targetOverlapTmC:
                break
        return chosen

    # Left flank ends at cutIndex -> forward 5' tail matches top strand immediately upstream of cutIndex.
    if circular:
        leftRaw = "".join(seq[(cutIndex - armLimit + k) % length] for k in range(armLimit))
        rightRaw = "".join(seq[(cutIndex + k) % length] for k in range(armLimit))
    else:
        leftRaw = seq[max(0, cutIndex - armLimit):cutIndex]
        rightRaw = seq[cutIndex:min(length, cutIndex + armLimit)]
    # Grow left flank outward from cutIndex (suffix of leftRaw) and right flank from cutIndex (prefix of rightRaw).
    fwdTail = growArm(leftRaw, fromEnd=True)
    revTail = reverseComplementBases(growArm(rightRaw), "DNA")
    return fwdTail, revTail


def buildGoldenGateTails(
    enzyme: EnzymeRecord, leftOverhang: str, rightOverhang: str, *,
    clampBases: str = "TAAGCA", ampliconSequence: str = "",
) -> tuple[str, str, tuple[str, ...]]:
    """Build inward-facing Type IIS Golden Gate 5′ tails exposing leftOverhang and rightOverhang."""
    motif = enzyme.recognitionSite.upper()
    if "|" in motif:
        raise ValueError(f"{enzyme.name} uses a bipartite recognition motif unsupported by Golden Gate tails.")
    concrete = _concreteMotif(motif)
    leftOh = leftOverhang.upper()
    rightOh = rightOverhang.upper()
    validBases = frozenset("ACGT")
    if not leftOh or not rightOh or (set(leftOh) - validBases) or (set(rightOh) - validBases):
        raise ValueError("Golden Gate overhangs must use nonempty definite DNA bases (A, C, G, T).")
    if enzyme.overhangLength and (
        len(leftOh) != enzyme.overhangLength or len(rightOh) != enzyme.overhangLength
    ):
        raise ValueError(
            f"{enzyme.name} expects {enzyme.overhangLength}-nt overhangs "
            f"(got {len(leftOh)} and {len(rightOh)})."
        )
    # Determine spacer length downstream of recognition motif from the closer strand cut.
    spacerLen = 1
    if enzyme.cleavagePairs:
        if len(enzyme.cleavagePairs) != 1:
            raise ValueError(f"{enzyme.name} uses multiple cleavage pairs incompatible with single-cut Golden Gate tails.")
        firstPair = enzyme.cleavagePairs[0]
        if firstPair.topOffset >= firstPair.bottomOffset:
            raise ValueError(
                f"{enzyme.name} leaves a 3′ or blunt cut; Golden Gate 5′-tail design requires a 5′-overhang Type IIS enzyme."
            )
        minCut = min(firstPair.topOffset, firstPair.bottomOffset)
        if minCut < len(motif):
            raise ValueError(
                f"{enzyme.name} cuts inside or upstream of its recognition motif and cannot expose a downstream overhang."
            )
        spacerLen = minCut - len(motif)
    spacer = "A" * spacerLen
    fwdTail = clampBases.upper() + concrete + spacer + leftOh
    revTail = clampBases.upper() + concrete + spacer + reverseComplementBases(rightOh, "DNA")
    warnings: list[str] = []
    if ampliconSequence:
        fullAmplicon = fwdTail + ampliconSequence.upper() + reverseComplementBases(revTail, "DNA")
        designedHits = _motifMatchesRegion(motif, fwdTail) + _motifMatchesRegion(motif, revTail)
        internalHits = max(0, _motifMatchesRegion(motif, fullAmplicon) - designedHits)
        if internalHits > 0:
            warnings.append(
                f"Type IIS enzyme {enzyme.name} ({motif}) cuts internally {internalHits} time(s) "
                "inside the unmethylated PCR amplicon."
            )
    return fwdTail, revTail, tuple(warnings)
