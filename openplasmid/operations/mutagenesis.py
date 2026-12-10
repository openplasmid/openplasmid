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
from openplasmid.operations.pcr import PcrSettings, previewPrimerBindings
from openplasmid.operations.primer_structures import estimatePrimerMelting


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
        for role, armName, armSeq in (
            ("Forward", forwardName, rightArm),
            ("Reverse", reverseName, leftArmRc),
        ):
            sites = previewPrimerBindings(
                template, PrimerRevision(armName, armSeq, tailLength=0), checkSettings,
            ).sites
            if len(sites) != 1:
                warnings.append(
                    f"{role} 3′ flanking arm has {len(sites)} exact binding sites on the wild-type template."
                )
        if len(rep) != editedLen:
            warnings.append(
                "Overlapping SDM primers span an insertion/deletion bulge; gapless PCR mismatch simulation "
                "cannot bind both arms simultaneously — consider Q5 back-to-back primers for indels."
            )
        if len(rep) > 12:
            warnings.append(
                "Large edits (> 12 bp) are usually higher-efficiency with Q5 back-to-back primers."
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
