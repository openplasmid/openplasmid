"""Diagnostic restriction digest advisor for verifying assembled plasmid constructs."""

from __future__ import annotations

from dataclasses import dataclass

from openplasmid.domain.catalogues import RestrictionCatalogueReader
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.operations.restriction import (
    DEFAULT_RESTRICTION_DIGEST_MODEL,
    HOST_METHYLATION_DIGEST_MODEL,
    RestrictionScan,
    digestRestriction,
    predictDigestFragmentLengths,
    scanRestrictionSites,
)


_DIAGNOSTIC_ENZYMES = (
    "EcoRI", "BamHI", "HindIII", "XhoI", "SalI", "XbaI", "SpeI", "NheI",
    "BglII", "KpnI", "SacI", "SmaI", "EcoRV", "PstI", "NcoI", "NdeI",
    "NotI", "ScaI", "PvuII", "ApaI", "BspHI", "AgeI", "ClaI", "MluI",
    "SphI", "SacII", "BglI", "DraI", "HpaI", "NruI", "PacI", "PmeI",
    "SnaBI", "StuI", "AatII", "AflII", "AscI", "AvrII", "BsiWI", "BspEI",
    "BstBI", "BstZ17I", "EagI", "FseI", "MfeI", "NsiI", "PmlI", "PvuI",
    "SbfI", "SwaI", "XmaI",
)


@dataclass(frozen=True, slots=True)
class DiagnosticDigestSuggestion:
    """One ranked diagnostic enzyme (or double-digest) distinguishing construct vs vector."""

    enzymeNames: tuple[str, ...]
    constructBandsBp: tuple[int, ...]
    referenceBandsBp: tuple[int, ...]
    score: float
    summary: str

    @property
    def recipeLabel(self) -> str:
        return " + ".join(self.enzymeNames)


def _fragmentLengths(revision: SequenceRevision, catalogue: RestrictionCatalogueReader, enzymes: tuple[str, ...]) -> tuple[int, ...] | None:
    digestModel = (
        HOST_METHYLATION_DIGEST_MODEL
        if revision.methylation is not None
        else DEFAULT_RESTRICTION_DIGEST_MODEL
    )
    try:
        digest = digestRestriction(revision, catalogue, enzymes, digestModel=digestModel)
    except (ValueError, KeyError):
        return None
    if digest.status != "completed" or not digest.cuts or not digest.fragments:
        return None
    if any(frag.revision.topology != "linear" for frag in digest.fragments):
        return None
    return tuple(sorted((frag.forwardLength for frag in digest.fragments), reverse=True))


def _scanFragmentLengths(
    scan: RestrictionScan | None,
    revision: SequenceRevision,
    catalogue: RestrictionCatalogueReader,
    enzymes: tuple[str, ...],
) -> tuple[int, ...] | None:
    if scan is not None and scan.status == "completed":
        lengths = predictDigestFragmentLengths(
            scan, enzymes, metric="forward", respectMethylation=True,
        )
        return tuple(sorted(lengths, reverse=True)) if lengths is not None else None
    return _fragmentLengths(revision, catalogue, enzymes)


def _scoreDiagnosticPattern(
    constructBands: tuple[int, ...],
    referenceBands: tuple[int, ...],
    *,
    referenceUncutCircular: bool = False,
) -> tuple[float, str] | None:
    n = len(constructBands)
    if n == 0 or n > 6:
        return None
    # Penalize unreadable bands (< 200 bp or > 15,000 bp) and crowded doublets.
    readable = sum(1 for b in constructBands if 250 <= b <= 12_000)
    if readable == 0:
        return None
    score = readable * 12.0
    if 2 <= n <= 4:
        score += 18.0
    elif n == 1:
        score -= 4.0
    else:
        score -= (n - 4) * 5.0

    # Reject construct patterns where no neighboring band pair is resolvable (< 1.10x),
    # and penalize individual crowded doublets while rewarding well-resolved pairs.
    pairRatios = [
        constructBands[i] / max(1, constructBands[i + 1])
        for i in range(n - 1)
    ]
    if pairRatios and all(ratio < 1.10 for ratio in pairRatios):
        return None
    for ratio in pairRatios:
        if ratio < 1.10:
            score -= 18.0
        elif ratio < 1.12:
            score -= 10.0
        elif ratio >= 1.35:
            score += 4.0

    shiftSummary = f"{n} band(s): {', '.join(f'{b:,}' for b in constructBands)} bp"
    if referenceUncutCircular:
        score += 20.0 + min(30.0, len(constructBands) * 6.0)
        shiftSummary = (
            f"Construct: {', '.join(f'{b:,}' for b in constructBands)} bp "
            "(vs Vector: uncut circular)"
        )
    elif referenceBands:
        if constructBands == referenceBands:
            return None
        diffCount = len(set(constructBands).symmetric_difference(set(referenceBands)))
        if len(constructBands) != len(referenceBands):
            score += 20.0
        score += min(30.0, diffCount * 6.0)
        # Check minimum band size shift vs empty backbone.
        refSorted = sorted(referenceBands)
        conSorted = sorted(constructBands)
        if len(refSorted) == len(conSorted):
            maxRatio = max(
                max(a, b) / max(1, min(a, b))
                for a, b in zip(refSorted, conSorted, strict=True)
            )
            if maxRatio < 1.10:
                return None
            maxDelta = max(abs(a - b) for a, b in zip(refSorted, conSorted, strict=True))
            if maxDelta < 120:
                score -= 22.0
            else:
                score += min(20.0, maxDelta / 100.0)
        shiftSummary = (
            f"Construct: {', '.join(f'{b:,}' for b in constructBands)} bp "
            f"(vs Vector: {', '.join(f'{b:,}' for b in referenceBands)} bp)"
        )
    return score, shiftSummary


def suggestDiagnosticDigests(
    construct: SequenceRevision,
    referenceBackbone: SequenceRevision | None,
    catalogue: RestrictionCatalogueReader,
    *,
    maxSuggestions: int = 3,
    candidateEnzymes: tuple[str, ...] | None = None,
) -> tuple[DiagnosticDigestSuggestion, ...]:
    """Recommend top restriction enzymes that cleanly confirm an assembled construct on agarose gel."""
    if construct.moleculeType != "DNA" or len(construct) < 80:
        return ()

    seenNames: set[str] = set()
    availableNames: list[str] = []
    for name in (_DIAGNOSTIC_ENZYMES if candidateEnzymes is None else candidateEnzymes):
        try:
            canonical = catalogue.get(name).name
        except (KeyError, ValueError):
            continue
        if canonical not in seenNames:
            seenNames.add(canonical)
            availableNames.append(canonical)
    if not availableNames:
        return ()

    conScan = scanRestrictionSites(construct, catalogue, availableNames)
    hasRef = referenceBackbone is not None and referenceBackbone.moleculeType == "DNA"
    refScan = scanRestrictionSites(referenceBackbone, catalogue, availableNames) if hasRef and referenceBackbone is not None else None

    candidates: list[DiagnosticDigestSuggestion] = []
    singleCutters: list[str] = []

    for name in availableNames:
        conBands = _scanFragmentLengths(conScan, construct, catalogue, (name,))
        if conBands is None:
            continue
        if len(conBands) <= 2:
            singleCutters.append(name)
        refBands: tuple[int, ...] = ()
        refUncutCircular = False
        if hasRef and referenceBackbone is not None:
            rawRefBands = _scanFragmentLengths(refScan, referenceBackbone, catalogue, (name,))
            if rawRefBands is not None:
                refBands = rawRefBands
            elif referenceBackbone.topology == "circular":
                refUncutCircular = True
            else:
                refBands = (len(referenceBackbone),)
        scored = _scoreDiagnosticPattern(
            conBands,
            refBands,
            referenceUncutCircular=refUncutCircular,
        )
        if scored is not None:
            score, summary = scored
            candidates.append(DiagnosticDigestSuggestion(
                enzymeNames=(name,),
                constructBandsBp=conBands,
                referenceBandsBp=refBands,
                score=score + 4.0,  # Prefer single-enzyme digests when equally informative.
                summary=summary,
            ))

    # Also test top double-digest pairs if we have few strong multi-band single digests.
    if len([c for c in candidates if len(c.constructBandsBp) >= 2]) < maxSuggestions:
        pairPool = singleCutters[:24]
        for i, e1 in enumerate(pairPool):
            for e2 in pairPool[i + 1 :]:
                conBands = _scanFragmentLengths(conScan, construct, catalogue, (e1, e2))
                if conBands is None or len(conBands) < 2:
                    continue
                refBands = ()
                refUncutCircular = False
                if hasRef and referenceBackbone is not None:
                    rawRefBands = _scanFragmentLengths(refScan, referenceBackbone, catalogue, (e1, e2))
                    if rawRefBands is not None:
                        refBands = rawRefBands
                    elif referenceBackbone.topology == "circular":
                        refUncutCircular = True
                    else:
                        refBands = (len(referenceBackbone),)
                scored = _scoreDiagnosticPattern(
                    conBands,
                    refBands,
                    referenceUncutCircular=refUncutCircular,
                )
                if scored is not None:
                    score, summary = scored
                    candidates.append(DiagnosticDigestSuggestion(
                        enzymeNames=(e1, e2),
                        constructBandsBp=conBands,
                        referenceBandsBp=refBands,
                        score=score,
                        summary=summary,
                    ))

    candidates.sort(key=lambda item: (-item.score, len(item.enzymeNames), item.recipeLabel))
    return tuple(candidates[:max(1, maxSuggestions)])
