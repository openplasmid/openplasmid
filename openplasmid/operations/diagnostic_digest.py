"""Diagnostic restriction digest advisor for verifying assembled plasmid constructs."""

from __future__ import annotations

from dataclasses import dataclass

from openplasmid.domain.catalogues import RestrictionCatalogueReader
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.operations.restriction import (
    RestrictionScan,
    digestRestriction,
    predictDigestFragmentLengths,
    scanRestrictionSites,
)


_DIAGNOSTIC_ENZYMES = (
    "EcoRI", "BamHI", "HindIII", "XhoI", "SalI", "XbaI", "SpeI", "NheI",
    "BglII", "KpnI", "SacI", "SmaI", "EcoRV", "PstI", "NcoI", "NdeI",
    "NotI", "ScaI", "PvuII", "ApaI", "BspHI", "AgeI", "ClaI", "MluI",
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
    try:
        digest = digestRestriction(revision, catalogue, enzymes)
    except (ValueError, KeyError):
        return None
    if digest.status != "completed" or not digest.cuts or not digest.fragments:
        return None
    if any(frag.revision.topology != "linear" for frag in digest.fragments):
        return None
    return tuple(sorted((len(frag.referenceSequence) for frag in digest.fragments), reverse=True))


def _scanFragmentLengths(
    scan: RestrictionScan | None,
    revision: SequenceRevision,
    catalogue: RestrictionCatalogueReader,
    enzymes: tuple[str, ...],
) -> tuple[int, ...] | None:
    if scan is not None and scan.status == "completed":
        lengths = predictDigestFragmentLengths(scan, enzymes)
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

    # Reward well-resolved separation ratios between neighboring bands.
    for i in range(n - 1):
        ratio = constructBands[i] / max(1, constructBands[i + 1])
        if ratio < 1.12:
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
) -> tuple[DiagnosticDigestSuggestion, ...]:
    """Recommend top restriction enzymes that cleanly confirm an assembled construct on agarose gel."""
    if construct.moleculeType != "DNA" or len(construct) < 80:
        return ()

    availableNames: list[str] = []
    for name in _DIAGNOSTIC_ENZYMES:
        try:
            availableNames.append(catalogue.get(name).name)
        except (KeyError, ValueError):
            continue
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
        pairPool = singleCutters[:8]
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
