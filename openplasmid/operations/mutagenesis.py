"""Site-directed mutagenesis primer design (Q5 back-to-back & Overlapping SDM)."""

from __future__ import annotations

from dataclasses import dataclass
from math import isfinite
from typing import Literal

from openplasmid.domain.primers import (
    PrimerChemistry, PrimerEntry, PrimerRevision, recommendedAnnealingC,
)
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.domain.validation import DEFINITE_DNA_BASES
from openplasmid.operations.conversion import reverseComplementBases
from openplasmid.operations.pcr import PcrSettings, findNearMatchOffTargetSites, previewPrimerBindings
from openplasmid.operations.primer_structures import (
    assessHeterodimer, assessSinglePrimerStructures, estimatePrimerMelting,
)


MutagenesisMode = Literal["q5_back_to_back", "quikchange_overlapping"]


@dataclass(frozen=True, slots=True)
class MutagenesisDesign:
    """Designed mutagenesis primer pair, thermal targets, and expected circular mutant sequence."""

    forward: PrimerRevision
    reverse: PrimerRevision
    mode: MutagenesisMode
    forwardBindingTmC: float
    reverseBindingTmC: float
    recommendedTaC: float
    mutantSequence: str
    warnings: tuple[str, ...] = ()
    editLength: int = 1
    minFlankLength: int = 0


def _circularSlice(sequence: str, start: int, length: int) -> str:
    n = len(sequence)
    return "".join(sequence[(start + k) % n] for k in range(length))


def _growFlankToTm(
    bases5to3: str, targetTmC: float, chemistry: PrimerChemistry, *,
    minLen: int = 15, maxLen: int = 35,
) -> tuple[str, float]:
    bestSeq = bases5to3[:minLen]
    if set(bestSeq) - DEFINITE_DNA_BASES:
        raise ValueError("Flanking template sequence must contain only definite A, C, G, and T bases.")
    bestEst = estimatePrimerMelting(PrimerEntry("Flank", bestSeq, ""), chemistry)
    if bestEst.tmC is None:
        raise ValueError(bestEst.reason or "Could not estimate flanking primer Tm.")
    bestTm = bestEst.tmC
    for size in range(minLen, min(maxLen, len(bases5to3)) + 1):
        cand = bases5to3[:size]
        if set(cand) - DEFINITE_DNA_BASES:
            break
        est = estimatePrimerMelting(PrimerEntry("Flank", cand, ""), chemistry)
        if est.tmC is None:
            continue
        bestSeq, bestTm = cand, est.tmC
        if est.tmC >= targetTmC:
            break
    return bestSeq, bestTm


def _appendCandidateQcWarnings(
    warnings: list[str],
    template: SequenceRevision,
    forward: PrimerRevision,
    reverse: PrimerRevision,
    fwdTm: float,
    revTm: float,
    targetTmC: float,
    conditions: PrimerChemistry,
    checkSettings: PcrSettings,
    *,
    checkHeterodimer: bool,
    nearMatchProbes: tuple[tuple[str, PrimerRevision], ...],
) -> None:
    """Append flank Tm saturation, secondary structure, and near-match off-target QC warnings."""
    if fwdTm < targetTmC - 0.5:
        warnings.append(
            f"Forward annealing flank saturated at {fwdTm:.1f} °C below target {targetTmC:.1f} °C."
        )
    if revTm < targetTmC - 0.5:
        warnings.append(
            f"Reverse annealing flank saturated at {revTm:.1f} °C below target {targetTmC:.1f} °C."
        )
    fwdEntry = PrimerEntry.fromRevision("Forward", forward)
    revEntry = PrimerEntry.fromRevision("Reverse", reverse)
    structures = [
        *assessSinglePrimerStructures(fwdEntry, conditions),
        *assessSinglePrimerStructures(revEntry, conditions),
    ]
    if checkHeterodimer:
        het = assessHeterodimer(fwdEntry, revEntry, conditions)
        if het is not None:
            structures.append(het)
    for item in structures:
        if item.predicted:
            ext = " (3′-extendable)" if item.threePrimeExtendable else ""
            tmText = f" (Tm {item.tmC:.1f} °C" if item.tmC is not None else ""
            dgText = (
                f", ΔG°37 {item.dg37:.1f} kcal/mol)"
                if item.dg37 is not None and tmText
                else (")" if tmText else "")
            )
            warnings.append(f"Predicted {item.name.lower()}{ext}{tmText}{dgText}.")
    for role, probe in nearMatchProbes:
        nearSites = findNearMatchOffTargetSites(
            template, probe, checkSettings, maxMismatches=2, minSeedBp=10,
        )
        if nearSites:
            warnings.append(
                f"{role} has {len(nearSites)} near-match off-target site(s) on the wild-type template "
                f"(1–2 mismatches)."
            )


def designSiteDirectedMutagenesis(
    template: SequenceRevision, start: int, end: int, replacement: str, *,
    mode: MutagenesisMode = "q5_back_to_back",
    targetTmC: float = 60.0,
    chemistry: PrimerChemistry | None = None,
    forwardName: str = "SDM_F",
    reverseName: str = "SDM_R",
) -> MutagenesisDesign:
    """Design Q5 back-to-back or Overlapping SDM primers for substitution, insertion, or deletion.

    Checks off-target binding strictly against the wild-type ``template`` (Cycle 1 substrate),
    never stitching separated flanks across a substitution.
    """
    if template.moleculeType != "DNA" or template.topology != "circular":
        raise ValueError("Whole-plasmid site-directed mutagenesis requires a circular DNA template.")
    if type(targetTmC) not in (int, float) or not isfinite(targetTmC) or not 20.0 <= float(targetTmC) <= 95.0:
        raise ValueError("targetTmC must be a finite temperature between 20 and 95 °C.")
    targetTmC = float(targetTmC)
    rawSeq = template.sequence
    seq = rawSeq.upper()
    n = len(seq)
    if not (0 <= start <= n and 0 <= end <= n):
        raise ValueError("Edit coordinates must lie within [0, len(template)].")
    rep = replacement.strip().upper()
    if set(rep) - frozenset("ACGT"):
        raise ValueError("Replacement sequence must contain only A, C, G, and T.")
    if start <= end:
        editedLen = end - start
        mutantSequence = rawSeq[:start] + rep + rawSeq[end:]
    else:
        editedLen = (n - start) + end
        mutantSequence = rep + rawSeq[end:start]
    if editedLen == 0 and not rep:
        raise ValueError("Specify either a nonempty span to delete/substitute or a nonempty insertion.")
    remaining = n - editedLen
    if remaining <= 0:
        raise ValueError("Cannot delete the entire circular plasmid.")

    conditions = chemistry if chemistry is not None else PrimerChemistry()
    warnings: list[str] = []

    if mode == "q5_back_to_back":
        if remaining < 15:
            raise ValueError("At least 15 bp of unaltered plasmid backbone is required to anchor Q5 primers.")
        # Forward primer binds immediately at `end` (3' annealing core) and carries mutation as 5' tail.
        # Reverse primer sits flush back-to-back immediately upstream of `start`.
        # Split long insertions (> 20 bp) evenly across both primers' 5' tails.
        if len(rep) > 20:
            split = len(rep) // 2
            revTail = reverseComplementBases(rep[:split], "DNA")
            fwdTail = rep[split:]
        else:
            fwdTail = rep
            revTail = ""
        flankLen = min(40, remaining)
        rightWindow = _circularSlice(seq, end, flankLen)
        leftWindow = _circularSlice(seq, (start - flankLen) % n, flankLen)
        fwdAnneal, fwdTm = _growFlankToTm(rightWindow, targetTmC, conditions)
        revAnneal, revTm = _growFlankToTm(reverseComplementBases(leftWindow, "DNA"), targetTmC, conditions)
        forward = PrimerRevision(forwardName, fwdTail + fwdAnneal, tailLength=len(fwdTail))
        reverse = PrimerRevision(reverseName, revTail + revAnneal, tailLength=len(revTail))
        # Verify wild-type template specificity on Cycle 1 template!
        checkSettings = PcrSettings(chemistry=conditions)
        for role, primer in (("Forward", forward), ("Reverse", reverse)):
            sites = previewPrimerBindings(template, primer, checkSettings).sites
            if len(sites) != 1:
                warnings.append(f"{role} primer has {len(sites)} exact binding sites on the wild-type template.")
        _appendCandidateQcWarnings(
            warnings, template, forward, reverse, fwdTm, revTm, targetTmC, conditions, checkSettings,
            checkHeterodimer=True,
            nearMatchProbes=(("Forward primer", forward), ("Reverse primer", reverse)),
        )
        taC = recommendedAnnealingC(fwdTm, revTm, conditions)
        return MutagenesisDesign(
            forward=forward, reverse=reverse, mode=mode,
            forwardBindingTmC=fwdTm, reverseBindingTmC=revTm,
            recommendedTaC=taC, mutantSequence=mutantSequence, warnings=tuple(warnings),
            editLength=max(1, len(rep), editedLen),
            minFlankLength=min(len(fwdAnneal), len(revAnneal)),
        )

    if mode == "quikchange_overlapping":
        if remaining < 12:
            raise ValueError("At least 12 bp of unaltered plasmid backbone is required to anchor overlapping SDM primers.")
        # Complementary overlapping primers centered on the edit with Tm-targeted wild-type arms.
        maxFlank = min(25, remaining)
        minFlank = min(12, maxFlank)
        rightArm, fwdTm = _growFlankToTm(
            _circularSlice(seq, end, maxFlank), targetTmC, conditions,
            minLen=minFlank, maxLen=maxFlank,
        )
        leftWindowRc = reverseComplementBases(
            _circularSlice(seq, (start - maxFlank) % n, maxFlank), "DNA",
        )
        leftArmRc, revTm = _growFlankToTm(
            leftWindowRc, targetTmC, conditions, minLen=minFlank, maxLen=maxFlank,
        )
        leftArm = reverseComplementBases(leftArmRc, "DNA")
        fwdSeq = leftArm + rep + rightArm
        revSeq = reverseComplementBases(fwdSeq, "DNA")
        forward = PrimerRevision(forwardName, fwdSeq, tailLength=0)
        reverse = PrimerRevision(reverseName, revSeq, tailLength=0)
        checkSettings = PcrSettings(chemistry=conditions)
        rightArmRev = PrimerRevision(forwardName, rightArm, tailLength=0)
        leftArmRev = PrimerRevision(reverseName, leftArmRc, tailLength=0)
        for role, armPrimer in (
            ("Forward", rightArmRev),
            ("Reverse", leftArmRev),
        ):
            sites = previewPrimerBindings(template, armPrimer, checkSettings).sites
            if len(sites) != 1:
                warnings.append(
                    f"{role} 3′ flanking arm has {len(sites)} exact binding sites on the wild-type template."
                )
        origSegment = _circularSlice(seq, start, editedLen) if editedLen > 0 else ""
        mismatchCount = sum(1 for a, b in zip(origSegment, rep, strict=False) if a != b) + abs(len(rep) - editedLen)
        pctGc = 100.0 * (fwdSeq.count("G") + fwdSeq.count("C")) / len(fwdSeq)
        pctMismatch = 100.0 * mismatchCount / len(fwdSeq)
        agilentTmC = 81.5 + 0.41 * pctGc - 675.0 / len(fwdSeq) - pctMismatch
        if agilentTmC < 78.0:
            warnings.append(
                f"QuikChange mutagenic duplex Tm ({agilentTmC:.1f} °C) is below the 78.0 °C Agilent target."
            )
        if fwdSeq[-1] not in ("G", "C") or revSeq[-1] not in ("G", "C"):
            warnings.append(
                "QuikChange overlapping primer lacks a 3′ G/C clamp (Agilent recommends G/C termination on both ends)."
            )
        if len(rep) != editedLen:
            warnings.append(
                "Overlapping SDM primers span an insertion/deletion bulge; enable mismatch-tolerant "
                "PCR with overlapping products to simulate binding, or consider Q5 back-to-back primers for indels."
            )
        if len(rep) > 12:
            warnings.append(
                "Large edits (> 12 bp) are usually higher-efficiency with Q5 back-to-back primers."
            )
        _appendCandidateQcWarnings(
            warnings, template, forward, reverse, fwdTm, revTm, targetTmC, conditions, checkSettings,
            checkHeterodimer=False,
            nearMatchProbes=(("Forward 3′ flanking arm", rightArmRev), ("Reverse 3′ flanking arm", leftArmRev)),
        )
        taC = recommendedAnnealingC(fwdTm, revTm, conditions)
        return MutagenesisDesign(
            forward=forward, reverse=reverse, mode=mode,
            forwardBindingTmC=fwdTm, reverseBindingTmC=revTm,
            recommendedTaC=taC, mutantSequence=mutantSequence, warnings=tuple(warnings),
            editLength=max(1, len(rep), editedLen),
            minFlankLength=min(len(rightArm), len(leftArmRc)),
        )

    raise ValueError(f"Unsupported mutagenesis mode: {mode!r}.")
