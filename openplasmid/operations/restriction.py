"""Find restriction motifs and simulate bounded ideal complete DNA digestion."""

from bisect import bisect_left, bisect_right
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from datetime import datetime, timezone
from functools import lru_cache
from itertools import zip_longest
import re
from typing import Literal
from uuid import uuid4

from Bio.Data.IUPACData import ambiguous_dna_values

from openplasmid.domain.catalogues import (
    CatalogueRelease,
    CleavagePair,
    EnzymeRecord,
    RestrictionCatalogueReader,
)
from openplasmid.domain.coordinates import SelectionSegment
from openplasmid.domain.fragments import (
    DNAFragment,
    UnsupportedFragmentGeometry,
    buildDigestFragments,
    digestFragmentLengths,
    validateDigestFragmentGeometry,
)
from openplasmid.domain.sequence import MethylationState, SequenceRevision
from openplasmid.domain.validation import DEFINITE_DNA_BASES, isValidIdentity
from openplasmid.operations._restriction_definitions import matchesReviewedCleavageDefinition
from openplasmid.operations.conversion import reverseComplementBases
from openplasmid.operations.restriction_requirements import (
    cpgSensitivityWarning,
    damSensitivityWarning,
    dcmSensitivityWarning,
    isCpgBlockedSite,
    isDamBlockedSite,
    isDcmBlockedSite,
    modificationRequirement,
    reviewedOverhangLength,
)


_IUPAC_BASES = {
    symbol: frozenset(letters)
    for symbol, letters in ambiguous_dna_values.items() if symbol != "X"
}
_MATCHING_POLICY = "iupac-definite-only"
# Version 2 splits unstranded annotations that cross a newly opened circular end.
# Version 3 preserves uncertain source annotation order on projected features.
# Version 4 checks the physical continuity of uncertain joins and retains PCR partiality.
# Version 5 distinguishes circular end breaks from retained overlaps in projected annotations.
# Version 6 preserves verified coding annotation evidence.
# Version 7 uses reviewed catalogue definitions and all pairs at a recognition site.
# Version 8 rejects ss-DNA, checks overlapping cleavage conflicts, and warns on Dam-blocked sites.
# Version 9 propagates template methylation, rejects linear terminal cuts, and checks Dcm/CpG on definite sites.
# Version 10 emits symmetric Dcm warnings when methylation is unknown and supports host-methylation blocking.
RESTRICTION_ENGINE_VERSION = "10"
_LEGACY_ENGINE_VERSIONS = ("1", "2", "3", "4", "5", "6")
_REVIEWED_ENGINE_VERSIONS = ("7", "8", "9", "10")
_SUPPORTED_ENGINE_VERSIONS = (*_LEGACY_ENGINE_VERSIONS, *_REVIEWED_ENGINE_VERSIONS)
DEFAULT_RESTRICTION_DIGEST_MODEL = "ideal-complete-double-strand"
DAM_METHYLATED_GATC_MODEL = "ideal-complete-dam-methylated-gatc"
HOST_METHYLATION_DIGEST_MODEL = "ideal-complete-host-methylation"
_DAM_METHYLATED_GATC_ENZYMES = frozenset(("DpnI", "MalI"))
_DAM_METHYLATED_GATC_WARNING = (
    "Assumed fully Dam-methylated GATC sites without other base modifications. "
    "The sequence and products record base identities only."
)
_DUPLEX_POLICY = "assume-duplex-when-unknown"
_COORDINATE_CONVENTION = "zero-based-half-open-interbase"

# Versions 1 through 6 used these definitions, including on older catalogue snapshots.
_LEGACY_DEFINITIONS = {
    "ApoI": ("RAATTY", 1, 5),
    "BamHI": ("GGATCC", 1, 5),
    "BsaI": ("GGTCTC", 7, 11),
    "EcoRI": ("GAATTC", 1, 5),
    "EcoRV": ("GATATC", 3, 3),
    "HindIII": ("AAGCTT", 1, 5),
    "KpnI": ("GGTACC", 5, 1),
    "MfeI": ("CAATTG", 1, 5),
    "MspI": ("CCGG", 1, 3),
    "SacI": ("GAGCTC", 5, 1),
    "SmaI": ("CCCGGG", 3, 3),
    "XhoI": ("CTCGAG", 1, 5),
    "XmaI": ("CCCGGG", 1, 5),
}

SiteCertainty = Literal["definite", "possible"]
OccurrenceCertainty = Literal["definite", "possible", "all"]
OccurrenceFilter = Literal["all", "one", "two", "multiple", "none"]
RestrictionStatus = Literal["completed", "unsupported"]


@dataclass(frozen=True, slots=True)
class RecognitionSite:
    """Evidence for a motif orientation on the stored forward reference.

    ``motif`` is the uppercase catalogue spelling. A palindromic motif is represented once
    with orientation +1. Zero-based ``start`` is canonical. ``end`` is unwrapped
    for circular evidence, and ``sourceParts`` contains the ordered exact segments.
    A definite hit matches every possible concrete spelling of the template window.
    """

    enzymeName: str
    motif: str
    start: int
    end: int
    orientation: Literal[1, -1]
    certainty: SiteCertainty
    sourceParts: tuple[SelectionSegment, ...]


@dataclass(frozen=True, slots=True)
class RestrictionCut:
    """A paired break with all contributing sites in deterministic source order.

    Both boundaries are zero-based interbase positions. On a circle they are
    normalized individually. Signed ``bottomOffset`` retains the physical distance
    from top to bottom through the chosen traversal even when it crosses origin.
    """

    topBoundary: int
    bottomBoundary: int
    bottomOffset: int
    sites: tuple[RecognitionSite, ...]


@dataclass(frozen=True, slots=True)
class RestrictionScan:
    """Restriction site matches for a specific template revision and selected catalogue definitions."""

    template: SequenceRevision
    catalogueRelease: CatalogueRelease
    catalogueMetadata: tuple[tuple[str, str], ...]
    enzymes: tuple[EnzymeRecord, ...]
    sites: tuple[RecognitionSite, ...]
    warnings: tuple[str, ...]
    matchingPolicy: str = _MATCHING_POLICY
    status: RestrictionStatus = "completed"

    def occurrenceCount(
        self, enzymeName: str, *, certainty: OccurrenceCertainty = "definite",
    ) -> int:
        """Count distinct motif spans, merging alternatives or orientations at one span.

        A span qualifies as definite when one motif and its orientation are definite.
        ``possible`` counts spans with possible evidence only. Browsing filters use
        definite occurrences, matching the cleavage policy.
        """
        if certainty not in ("definite", "possible", "all"):
            raise ValueError(f"Unknown recognition certainty: {certainty!r}.")
        if self.status == "unsupported":
            raise ValueError("Occurrence counts require a completed restriction scan.")
        name = enzymeName.casefold()
        if not any(enzyme.name.casefold() == name for enzyme in self.enzymes):
            raise KeyError(enzymeName)
        definite = set()
        possible = set()
        for site in self.sites:
            if site.enzymeName.casefold() == name:
                spans = definite if site.certainty == "definite" else possible
                spans.add((site.start, site.end))
        if certainty == "definite":
            return len(definite)
        if certainty == "possible":
            return len(possible - definite)
        return len(definite | possible)

    def filteredEnzymes(self, occurrenceFilter: OccurrenceFilter) -> tuple[EnzymeRecord, ...]:
        """Filter by definite recognition occurrences, independent of supported cleavage."""
        if occurrenceFilter == "all":
            return self.enzymes
        if occurrenceFilter not in ("one", "two", "multiple", "none"):
            raise ValueError(f"Unknown occurrence filter: {occurrenceFilter!r}.")
        if self.status == "unsupported":
            raise ValueError("Occurrence filters require a completed restriction scan.")
        counts = {"none": 0, "one": 1, "two": 2}
        definiteCounts = self.definiteOccurrenceCounts()
        selected = []
        for enzyme in self.enzymes:
            count = definiteCounts[enzyme.name]
            if occurrenceFilter == "multiple":
                matches = count > 1
            else:
                matches = count == counts[occurrenceFilter]
            if matches:
                selected.append(enzyme)
        return tuple(selected)

    def definiteOccurrenceCounts(self) -> dict[str, int]:
        """Count distinct definite spans for every selected enzyme in one pass."""
        if self.status != "completed":
            raise ValueError("Occurrence counts require a completed restriction scan.")
        spans: dict[str, set[tuple[int, int]]] = {}
        for site in self.sites:
            if site.certainty == "definite":
                spans.setdefault(site.enzymeName.casefold(), set()).add((site.start, site.end))
        return {enzyme.name: len(spans.get(enzyme.name.casefold(), ())) for enzyme in self.enzymes}


@dataclass(frozen=True, slots=True)
class RestrictionDigest:
    """A recorded digest with its site scan, predicted cuts, and products identified by output key.

    An unsupported reaction yields no products. It can retain valid predicted cuts
    for inspection. A supported zero-cut reaction has one uncut product.
    """

    operationId: str
    createdAt: str
    scan: RestrictionScan
    status: RestrictionStatus
    cuts: tuple[RestrictionCut, ...]
    fragments: tuple[DNAFragment, ...]
    warnings: tuple[str, ...]
    engineVersion: str = RESTRICTION_ENGINE_VERSION
    digestModel: str = DEFAULT_RESTRICTION_DIGEST_MODEL
    duplexPolicy: str = _DUPLEX_POLICY
    coordinateConvention: str = _COORDINATE_CONVENTION

    @property
    def template(self) -> SequenceRevision:
        return self.scan.template

    @property
    def catalogueRelease(self) -> CatalogueRelease:
        return self.scan.catalogueRelease

    @property
    def catalogueMetadata(self) -> tuple[tuple[str, str], ...]:
        return self.scan.catalogueMetadata

    @property
    def enzymes(self) -> tuple[EnzymeRecord, ...]:
        return self.scan.enzymes

    @property
    def sites(self) -> tuple[RecognitionSite, ...]:
        return self.scan.sites

    @property
    def matchingPolicy(self) -> str:
        return self.scan.matchingPolicy


def _checkScanCanceled(isCanceled: Callable[[], bool] | None) -> None:
    if isCanceled is not None and isCanceled():
        raise InterruptedError("Restriction site scan canceled.")


def _readEnzymes(
    catalogue: RestrictionCatalogueReader, names: Iterable[str],
    isCanceled: Callable[[], bool] | None = None,
) -> tuple[EnzymeRecord, ...]:
    if isinstance(names, str):
        raise TypeError("Supply enzyme names as a collection, such as ('EcoRI',).")
    enzymes = {}
    for name in names:
        _checkScanCanceled(isCanceled)
        if type(name) is not str or not name.strip():
            raise ValueError("Each selected enzyme needs a nonempty catalogue name.")
        record = catalogue.get(name)
        foldedName = record.name.casefold()
        if foldedName not in enzymes:
            enzymes[foldedName] = record
    return tuple(enzymes.values())


def _pairedSpan(template: SequenceRevision) -> SelectionSegment:
    geometry = template.duplexGeometry
    if geometry is None:
        return 0, len(template)
    return geometry.pairedSpan.start, geometry.pairedSpan.end


def _motifs(enzyme: EnzymeRecord) -> tuple[str, ...]:
    return tuple(dict.fromkeys(enzyme.recognitionSite.upper().split("|")))


def _isIupacMotif(motif: str) -> bool:
    return bool(motif) and set(motif) <= _IUPAC_BASES.keys()


def _motifExpression(motif: str, *, definite: bool) -> str:
    classes = []
    for letter in motif:
        allowed = _IUPAC_BASES[letter]
        matches = [
            symbol for symbol, bases in _IUPAC_BASES.items()
            if (bases <= allowed if definite else bool(bases & allowed))
        ]
        classes.append(f"[{''.join(matches)}]")
    return "".join(classes)


def _orientedMotifs(motif: str) -> tuple[tuple[Literal[1, -1], str], ...]:
    reverse = reverseComplementBases(motif, "DNA")
    return ((1, motif),) if motif == reverse else ((1, motif), (-1, reverse))


def _siteParts(start: int, end: int, sequenceLength: int) -> tuple[SelectionSegment, ...]:
    if end > sequenceLength:
        return (start, sequenceLength), (0, end - sequenceLength)
    return ((start, end),)


@lru_cache(maxsize=2048)
def _compiledMotif(orientedMotif: str) -> tuple[re.Pattern[str], re.Pattern[str]]:
    # A lookahead reports overlapping occurrences, including tandem repeats.
    definite = re.compile(_motifExpression(orientedMotif, definite=True))
    possible = re.compile(f"(?=({_motifExpression(orientedMotif, definite=False)}))")
    return definite, possible


@lru_cache(maxsize=2048)
def _compiledFullmatch(orientedMotif: str) -> tuple[re.Pattern[str], re.Pattern[str]]:
    # Non-lookahead patterns for exact recorded-site window verification.
    possible = re.compile(_motifExpression(orientedMotif, definite=False))
    definite = re.compile(_motifExpression(orientedMotif, definite=True))
    return possible, definite


@lru_cache(maxsize=2048)
def _compiledDefiniteLookahead(orientedMotif: str) -> re.Pattern[str]:
    return re.compile(f"(?=({_motifExpression(orientedMotif, definite=True)}))")


MAX_POSSIBLE_HITS_PER_MOTIF = 500
MAX_RESTRICTION_SCAN_SITES = 250_000

_SiteTuple = tuple[int, int, Literal[1, -1], SiteCertainty, tuple[SelectionSegment, ...]]


def _appendDefiniteHits(
    hits: list[_SiteTuple],
    window: str,
    orientedMotif: str,
    orientation: Literal[1, -1],
    pairedStart: int,
    length: int,
    sequenceLength: int,
    isCanceled: Callable[[], bool] | None,
    *,
    startOffset: int = 0,
    maxHits: int | None = None,
) -> bool:
    if set(orientedMotif) <= DEFINITE_DNA_BASES:
        position = window.find(orientedMotif, startOffset)
        while position != -1:
            if len(hits) % 1024 == 0:
                _checkScanCanceled(isCanceled)
            if maxHits is not None and len(hits) >= maxHits:
                return True
            start = pairedStart + position
            end = start + length
            hits.append((start, end, orientation, "definite", _siteParts(start, end, sequenceLength)))
            position = window.find(orientedMotif, position + 1)
        return False
    for match in _compiledDefiniteLookahead(orientedMotif).finditer(window, startOffset):
        if len(hits) % 1024 == 0:
            _checkScanCanceled(isCanceled)
        if maxHits is not None and len(hits) >= maxHits:
            return True
        start = pairedStart + match.start()
        end = start + length
        hits.append((start, end, orientation, "definite", _siteParts(start, end, sequenceLength)))
    return False


def _motifHits(
    motif: str, sequence: str, pairedSpan: SelectionSegment, isCircular: bool,
    *, hasAmbiguousTemplate: bool, isCanceled: Callable[[], bool] | None = None,
    maxPossibleHits: int = MAX_POSSIBLE_HITS_PER_MOTIF,
    maxHits: int | None = None,
) -> tuple[tuple[_SiteTuple, ...], bool, bool]:
    length = len(motif)
    sequenceLength = len(sequence)
    pairedStart, pairedEnd = pairedSpan
    if length > pairedEnd - pairedStart:
        return (), False, False
    window = sequence[pairedStart:pairedEnd]
    if isCircular:
        # Read the origin once to consider every distinct start on the stored circle.
        window += window[:length - 1]
    hits: list[_SiteTuple] = []
    possibleCount = 0
    possibleTruncated = False
    for orientation, orientedMotif in _orientedMotifs(motif):
        _checkScanCanceled(isCanceled)
        if not hasAmbiguousTemplate or possibleTruncated:
            if _appendDefiniteHits(
                hits, window, orientedMotif, orientation, pairedStart, length,
                sequenceLength, isCanceled, maxHits=maxHits,
            ):
                return (), possibleTruncated, True
            continue
        definite, possible = _compiledMotif(orientedMotif)
        for match in possible.finditer(window):
            if len(hits) % 1024 == 0:
                _checkScanCanceled(isCanceled)
            if maxHits is not None and len(hits) >= maxHits:
                return (), possibleTruncated, True
            start = pairedStart + match.start()
            end = start + length
            if definite.fullmatch(match[1]):
                hits.append((start, end, orientation, "definite", _siteParts(start, end, sequenceLength)))
                continue
            if possibleCount < maxPossibleHits:
                possibleCount += 1
                hits.append((start, end, orientation, "possible", _siteParts(start, end, sequenceLength)))
                continue
            possibleTruncated = True
            if _appendDefiniteHits(
                hits, window, orientedMotif, orientation, pairedStart, length,
                sequenceLength, isCanceled, startOffset=match.start() + 1, maxHits=maxHits,
            ):
                return (), possibleTruncated, True
            break
    return tuple(hits), possibleTruncated, False


def isRecognitionSiteDamBlocked(site: RecognitionSite, template: SequenceRevision) -> bool:
    """Return whether a definite recognition site is blocked by full Dam (Gm6ATC) methylation."""
    if site.certainty != "definite":
        return False
    return isDamBlockedSite(
        site.enzymeName,
        template.sequence,
        site.start,
        site.end,
        template.topology == "circular",
    )


def _siteOrder(site: RecognitionSite) -> tuple[int, int, str, int, str]:
    return site.start, site.end, site.enzymeName, -site.orientation, site.motif


def scanRestrictionSites(
    template: SequenceRevision, catalogue: RestrictionCatalogueReader, enzymeNames: Iterable[str],
    *, isCanceled: Callable[[], bool] | None = None,
    maxSites: int | None = MAX_RESTRICTION_SCAN_SITES,
    maxPossibleHits: int = MAX_POSSIBLE_HITS_PER_MOTIF,
) -> RestrictionScan:
    """Find definite and possible IUPAC motif evidence without predicting cleavage.

    Search both orientations, including circular origin crossings, case-insensitively.
    Recognition requires paired DNA. A template without stored physical geometry
    uses its entire reference as paired and reports any unknown-strand assumption.
    Enzyme names resolve through the supplied open catalogue; the first selection of
    each name fixes recipe order. A missing catalogue entry raises KeyError.
    A true cancellation callback raises InterruptedError.
    """
    release = catalogue.release
    metadata = tuple(sorted(catalogue.metadata.items()))
    enzymes = _readEnzymes(catalogue, enzymeNames, isCanceled)
    return _scanDefinitions(
        template, release, metadata, enzymes, isCanceled=isCanceled,
        maxSites=maxSites, maxPossibleHits=maxPossibleHits,
    )


def _scanDefinitions(
    template: SequenceRevision, release: CatalogueRelease,
    metadata: tuple[tuple[str, str], ...], enzymes: tuple[EnzymeRecord, ...],
    *, isCanceled: Callable[[], bool] | None = None,
    maxSites: int | None = MAX_RESTRICTION_SCAN_SITES,
    maxPossibleHits: int = MAX_POSSIBLE_HITS_PER_MOTIF,
) -> RestrictionScan:
    warnings = []
    if template.moleculeType != "DNA":
        warnings.append("Restriction recognition requires DNA.")
    elif template.strandState == "single":
        warnings.append(
            "Restriction recognition requires double-stranded DNA; single-stranded DNA is unsupported."
        )
    if template.topology is None:
        warnings.append("Restriction recognition requires explicit linear or circular topology.")
    if warnings:
        return RestrictionScan(
            template, release, metadata, enzymes, (), tuple(warnings), status="unsupported",
        )

    if template.strandState == "unknown" and template.duplexGeometry is None:
        warnings.append("The template has unknown strand state. This model assumes paired DNA.")
    sequence = template.sequence.upper()
    pairedSpan = _pairedSpan(template)
    isCircular = template.topology == "circular"
    hasAmbiguousTemplate = bool(set(sequence[pairedSpan[0]:pairedSpan[1]]) - DEFINITE_DNA_BASES)
    status: RestrictionStatus = "completed"
    sites: list[RecognitionSite] = []
    hitsByMotif: dict[str, tuple[tuple[_SiteTuple, ...], bool]] = {}
    possibleTruncated = False
    siteLimitReached = False
    for enzyme in enzymes:
        _checkScanCanceled(isCanceled)
        for motif in _motifs(enzyme):
            if not _isIupacMotif(motif):
                warnings.append(f"{enzyme.name} has an unsupported recognition motif {motif!r}.")
                status = "unsupported"
                continue
            if isCircular and len(motif) > len(sequence):
                warnings.append(
                    f"{enzyme.name} motif {motif} is longer than the circular template. "
                    "Recognition requires one physical traversal."
                )
                continue
            if motif not in hitsByMotif:
                remaining = None if maxSites is None else maxSites - len(sites)
                motifHits, motifTruncated, limitExceeded = _motifHits(
                    motif, sequence, pairedSpan, isCircular,
                    hasAmbiguousTemplate=hasAmbiguousTemplate, isCanceled=isCanceled,
                    maxPossibleHits=maxPossibleHits, maxHits=remaining,
                )
                if limitExceeded:
                    if motifTruncated:
                        possibleTruncated = True
                    siteLimitReached = True
                    status = "unsupported"
                    break
                hitsByMotif[motif] = (motifHits, motifTruncated)
            motifHits, motifTruncated = hitsByMotif[motif]
            if motifTruncated:
                possibleTruncated = True
            if maxSites is not None and len(sites) + len(motifHits) > maxSites:
                siteLimitReached = True
                status = "unsupported"
                break
            sites.extend(
                RecognitionSite(enzyme.name, motif, start, end, orientation, certainty, parts)
                for start, end, orientation, certainty, parts in motifHits
            )
        if siteLimitReached:
            break
    if siteLimitReached:
        sites.clear()
    if any(site.certainty == "possible" for site in sites):
        warnings.append(
            "Possible recognition matches remain inspectable. Cleavage uses definite hits only."
        )
    if possibleTruncated:
        warnings.append(
            f"Ambiguous template regions exceeded the per-motif possible-site limit "
            f"({maxPossibleHits}); definite recognition sites remain complete."
        )
    if siteLimitReached and maxSites is not None:
        warnings.append(
            f"Restriction scan exceeded the {maxSites:,}-site limit; narrow the enzyme "
            "selection for complete recognition and cleavage analysis."
        )
    return RestrictionScan(
        template, release, metadata, enzymes, tuple(sorted(sites, key=_siteOrder)),
        tuple(warnings), status=status,
    )


def _unsupportedLegacyDefinition(enzyme: EnzymeRecord) -> str | None:
    if enzyme.issues:
        issueCodes = ", ".join(issue.code for issue in enzyme.issues)
        return f"{enzyme.name} has a flagged catalogue definition ({issueCodes})."
    if not enzyme.cleavageKnown or not enzyme.cleavagePairs:
        return f"{enzyme.name} has unknown cleavage geometry."
    if len(enzyme.cleavagePairs) != 1:
        return f"{enzyme.name} has multiple cut pairs, which this digest model does not support."
    expected = _LEGACY_DEFINITIONS.get(enzyme.name)
    if expected is None:
        return f"{enzyme.name} cleavage is outside the validated restriction panel."

    motif = enzyme.recognitionSite.upper()
    pair = enzyme.cleavagePairs[0]
    if (len(motif) != enzyme.recognitionLength
            or (motif, pair.topOffset, pair.bottomOffset) != expected):
        return f"{enzyme.name} motif or cut offsets differ from the validated definition."
    offset = pair.bottomOffset - pair.topOffset
    expectedType = {1: "5' overhang", 0: "blunt", -1: "3' overhang"}
    polarity = (offset > 0) - (offset < 0)
    if (pair.pairNumber != 1 or pair.biopythonBottomFromEnd != pair.bottomOffset - len(motif)
            or enzyme.overhangLength != abs(offset)
            or enzyme.overhangType != expectedType[polarity]):
        return f"{enzyme.name} has inconsistent cut positions or overhang notation."
    return None


def _validateDigestModel(digestModel: str, *, engineVersion: str) -> None:
    if digestModel == DEFAULT_RESTRICTION_DIGEST_MODEL:
        return
    if engineVersion in _REVIEWED_ENGINE_VERSIONS and digestModel == DAM_METHYLATED_GATC_MODEL:
        return
    if (
        engineVersion in _REVIEWED_ENGINE_VERSIONS
        and int(engineVersion) >= 10
        and digestModel == HOST_METHYLATION_DIGEST_MODEL
    ):
        return
    raise ValueError("Unsupported restriction digest model for this engine version.")


def _hostMethylationFlags(methylation: MethylationState | None) -> tuple[bool, bool, bool]:
    """Return active (dam, dcm, cpg) blocking flags for host-methylation digests."""
    if methylation is None:
        return True, True, False
    return methylation.dam is not False, methylation.dcm is not False, methylation.cpg is True


def restrictionDigestIssue(
    enzyme: EnzymeRecord, *, digestModel: str = DEFAULT_RESTRICTION_DIGEST_MODEL,
) -> str | None:
    """Return why this definition is recognition-only, or None for ideal cleavage.

    Eligibility uses the copied definition. Actual breaks also require definite
    recognition and sufficient paired geometry on the selected template.
    """
    _validateDigestModel(digestModel, engineVersion=RESTRICTION_ENGINE_VERSION)
    issue, _ = _assessDefinition(enzyme, digestModel)
    return issue


def restrictionRecipeIssue(
    enzyme: EnzymeRecord, scan: RestrictionScan | None = None,
    *, digestModel: str = DEFAULT_RESTRICTION_DIGEST_MODEL,
) -> str | None:
    """Return a definition issue unless a complete scan rules out its recognition sites.

    The scan must cover this exact enzyme definition. An occurrence with possible
    recognition is enough to retain a recognition-only definition's restriction.
    """
    _validateDigestModel(digestModel, engineVersion=RESTRICTION_ENGINE_VERSION)
    conclusiveAbsence = (
        scan is not None and scan.status == "completed" and enzyme in scan.enzymes
        and not any(site.enzymeName == enzyme.name for site in scan.sites)
    )
    return _recipeDefinitionIssue(enzyme, digestModel, conclusiveAbsence=conclusiveAbsence)


def _recipeDefinitionIssue(
    enzyme: EnzymeRecord, digestModel: str, *, conclusiveAbsence: bool,
) -> str | None:
    issue, canExcludeByRecognition = _assessDefinition(enzyme, digestModel)
    return None if canExcludeByRecognition and conclusiveAbsence else issue


def _assessDefinition(enzyme: EnzymeRecord, digestModel: str) -> tuple[str | None, bool]:
    """Return a definition issue and whether a complete scan can rule out recognition."""
    if not matchesReviewedCleavageDefinition(enzyme):
        return f"{enzyme.name} differs from or is absent from the reviewed enzyme definitions.", False
    motifs = _motifs(enzyme)
    if any(not _isIupacMotif(motif) or len(motif) != enzyme.recognitionLength for motif in motifs):
        return f"{enzyme.name} has an inconsistent recognition motif.", False

    reviewedLength = reviewedOverhangLength(enzyme)
    if enzyme.issues and (reviewedLength is None or any(
        issue.code != "overhang_mismatch" for issue in enzyme.issues
    )):
        issueCodes = ", ".join(issue.code for issue in enzyme.issues)
        return f"{enzyme.name} has a flagged catalogue definition ({issueCodes}).", False

    assumesDamMethylation = digestModel == DAM_METHYLATED_GATC_MODEL
    if assumesDamMethylation and enzyme.name not in _DAM_METHYLATED_GATC_ENZYMES:
        return f"{enzyme.name} is outside the Dam-methylated GATC model for DpnI and MalI.", True

    requirement = modificationRequirement(enzyme.name)
    supportsDamDependent = (
        digestModel in (DAM_METHYLATED_GATC_MODEL, HOST_METHYLATION_DIGEST_MODEL)
        and enzyme.name in _DAM_METHYLATED_GATC_ENZYMES
    )
    if requirement is not None and not supportsDamDependent:
        return requirement, True
    if enzyme.name == "PabI":
        return ("PabI excises bases at its sites. Its abasic products and ends are outside the "
                "duplex fragment model."), True
    if not enzyme.cleavageKnown or not enzyme.cleavagePairs:
        return f"{enzyme.name} has unknown cleavage geometry.", True

    if len(motifs) != 1:
        return f"{enzyme.name} lacks a single IUPAC motif with assigned cleavage pairs.", False
    motif, = motifs
    pairs = enzyme.cleavagePairs
    if (tuple(pair.pairNumber for pair in pairs) != tuple(range(1, len(pairs) + 1))
            or any(pair.bottomOffset != len(motif) + pair.biopythonBottomFromEnd for pair in pairs)):
        return f"{enzyme.name} has inconsistent motif or strand cut positions.", False

    expectedType = {1: "5' overhang", 0: "blunt", -1: "3' overhang"}
    overhangLength = enzyme.overhangLength if reviewedLength is None else reviewedLength
    geometry = {(pair.topOffset, pair.bottomOffset) for pair in pairs}
    for top, bottom in geometry:
        polarity = (bottom > top) - (bottom < top)
        if abs(bottom - top) != overhangLength or enzyme.overhangType != expectedType[polarity]:
            return f"{enzyme.name} has inconsistent cut positions or overhang notation.", False

    reverseGeometry = {(len(motif) - bottom, len(motif) - top) for top, bottom in geometry}
    if geometry != reverseGeometry:
        reverseMotif = reverseComplementBases(motif, "DNA")
        if all(_IUPAC_BASES[a] & _IUPAC_BASES[b] for a, b in zip(motif, reverseMotif, strict=True)):
            return f"{enzyme.name} has asymmetric cleavage without a unique motif orientation.", True
    return None, False


def _orientedPositions(site: RecognitionSite, pair: CleavagePair) -> tuple[int, int]:
    if site.orientation == 1:
        return site.start + pair.topOffset, site.start + pair.bottomOffset
    return site.end - pair.bottomOffset, site.end - pair.topOffset


def _siteBoundaries(
    site: RecognitionSite, pairs: tuple[CleavagePair, ...], template: SequenceRevision,
    *, engineVersion: str = RESTRICTION_ENGINE_VERSION,
) -> tuple[tuple[int, int], ...]:
    positions = tuple(_orientedPositions(site, pair) for pair in pairs)
    left = min(min(pair) for pair in positions)
    right = max(max(pair) for pair in positions)
    if template.topology == "circular":
        length = len(template)
        # All breaks from the same occurrence must fit with its motif on one turn.
        if max(site.end, right) - min(site.start, left) <= length:
            return tuple((top % length, bottom - top) for top, bottom in positions)
    else:
        pairedStart, pairedEnd = _pairedSpan(template)
        inBounds = (
            pairedStart < left and right < pairedEnd
            if int(engineVersion) >= 9
            else pairedStart <= left and right <= pairedEnd
        )
        if inBounds:
            return tuple((top, bottom - top) for top, bottom in positions)
    cutDescription = f"a cut pair {positions[0]}" if len(positions) == 1 else f"cut pairs {positions}"
    raise UnsupportedFragmentGeometry(
        f"{site.enzymeName} occurrence at [{site.start}, {site.end}) has {cutDescription} "
        "outside the supported paired template geometry."
    )


def _predictBreaks(
    scan: RestrictionScan, *, engineVersion: str, digestModel: str,
    isCanceled: Callable[[], bool] | None = None,
) -> tuple[tuple[RestrictionCut, ...], tuple[str, ...], dict[str, str]]:
    if engineVersion not in _SUPPORTED_ENGINE_VERSIONS:
        raise ValueError("Unsupported restriction engine version.")
    _validateDigestModel(digestModel, engineVersion=engineVersion)
    enzymePairs = {}
    problems = []
    if digestModel == DAM_METHYLATED_GATC_MODEL and not any(
        enzyme.name in _DAM_METHYLATED_GATC_ENZYMES for enzyme in scan.enzymes
    ):
        problems.append("The Dam-methylated GATC model requires DpnI or MalI in the recipe.")
    unmethylatedDamModel = (
        digestModel == DAM_METHYLATED_GATC_MODEL
        and scan.template.methylation is not None
        and scan.template.methylation.dam is False
    )
    if unmethylatedDamModel:
        problems.append(
            "This template is unmethylated (Dam-negative, such as an in vitro PCR product); "
            "Dam-dependent enzymes (DpnI/MalI) do not cleave unmethylated GATC sites."
        )
    hostModel = digestModel == HOST_METHYLATION_DIGEST_MODEL
    damActive, dcmActive, cpgActive = (
        _hostMethylationFlags(scan.template.methylation) if hostModel else (False, False, False)
    )
    enzymesWithSites = {site.enzymeName for site in scan.sites}
    for enzyme in scan.enzymes:
        if engineVersion in _REVIEWED_ENGINE_VERSIONS:
            issue = _recipeDefinitionIssue(
                enzyme, digestModel, conclusiveAbsence=scan.status == "completed"
                and enzyme.name not in enzymesWithSites,
            )
        else:
            issue = _unsupportedLegacyDefinition(enzyme)
        if issue is not None:
            problems.append(issue)
        elif unmethylatedDamModel and enzyme.name in _DAM_METHYLATED_GATC_ENZYMES:
            continue
        elif hostModel and not damActive and enzyme.name in _DAM_METHYLATED_GATC_ENZYMES:
            continue
        else:
            enzymePairs[enzyme.name] = enzyme.cleavagePairs
    byCut: dict[tuple[int, int], list[RecognitionSite]] = {}
    geometryIssues: dict[str, str] = {}
    isCircular = scan.template.topology == "circular"
    for index, site in enumerate(scan.sites):
        if index % 1024 == 0:
            _checkScanCanceled(isCanceled)
        if site.certainty != "definite" or site.enzymeName not in enzymePairs:
            continue
        if hostModel and (
            (damActive and isRecognitionSiteDamBlocked(site, scan.template))
            or (
                dcmActive
                and isDcmBlockedSite(
                    site.enzymeName,
                    scan.template.sequence,
                    site.start,
                    site.end,
                    isCircular,
                    legacySet=False,
                )
            )
            or (
                cpgActive
                and isCpgBlockedSite(
                    site.enzymeName,
                    scan.template.sequence,
                    site.start,
                    site.end,
                    isCircular,
                )
            )
        ):
            continue
        try:
            siteBreaks = _siteBoundaries(
                site, enzymePairs[site.enzymeName], scan.template, engineVersion=engineVersion,
            )
        except UnsupportedFragmentGeometry as error:
            detail = str(error)
            problems.append(detail)
            geometryIssues.setdefault(site.enzymeName, detail)
        else:
            for boundaries in dict.fromkeys(siteBreaks):
                byCut.setdefault(boundaries, []).append(site)

    cuts = []
    for (top, offset), sites in sorted(byCut.items()):
        bottom = top + offset
        if isCircular:
            bottom %= len(scan.template)
        cuts.append(RestrictionCut(top, bottom, offset, tuple(sites)))
    return tuple(cuts), tuple(problems), geometryIssues


def predictRestrictionCuts(
    scan: RestrictionScan, *, engineVersion: str = RESTRICTION_ENGINE_VERSION,
    digestModel: str = DEFAULT_RESTRICTION_DIGEST_MODEL,
) -> tuple[tuple[RestrictionCut, ...], tuple[str, ...]]:
    """Return predicted breaks and blocking diagnostics without making products.

    A scan can contain recognition evidence from outside the cleavage model.
    Only definite, supported occurrences contribute breaks. Select an earlier
    engine version to reproduce its definition eligibility.
    """
    cuts, problems, _geometryIssues = _predictBreaks(
        scan, engineVersion=engineVersion, digestModel=digestModel,
    )
    return cuts, problems


def predictRestrictionOverlay(
    scan: RestrictionScan, *, digestModel: str = DEFAULT_RESTRICTION_DIGEST_MODEL,
    isCanceled: Callable[[], bool] | None = None,
) -> tuple[tuple[RestrictionCut, ...], dict[str, str]]:
    """Return predicted breaks and per-enzyme template geometry issues for GUI previews."""
    cuts, _problems, geometryIssues = _predictBreaks(
        scan, engineVersion=RESTRICTION_ENGINE_VERSION, digestModel=digestModel,
        isCanceled=isCanceled,
    )
    return cuts, geometryIssues


def predictDigestFragmentLengths(
    scan: RestrictionScan,
    enzymeNames: Iterable[str] | None = None,
    *,
    digestModel: str = DEFAULT_RESTRICTION_DIGEST_MODEL,
    metric: Literal["reference", "forward"] = "reference",
    isCanceled: Callable[[], bool] | None = None,
    respectMethylation: bool = False,
) -> tuple[int, ...] | None:
    """Compute cut fragment lengths in bp directly from a completed ``RestrictionScan``.

    Returns ``None`` when the scan is incomplete, a requested enzyme is absent,
    no cuts are produced, or cleavage-conflict / paired-geometry invariants reject
    the digest. Skips ``SeqRecord`` conversion and annotation projection.
    When ``respectMethylation`` is True and the template declares a
    ``methylation`` state, uses ``HOST_METHYLATION_DIGEST_MODEL`` unless an
    explicit non-default ``digestModel`` is supplied.
    """
    if metric not in ("reference", "forward"):
        raise ValueError(f"Unsupported fragment length metric: {metric!r}.")
    if scan.status != "completed":
        return None
    effectiveDigestModel = (
        HOST_METHYLATION_DIGEST_MODEL
        if (
            respectMethylation
            and scan.template.methylation is not None
            and digestModel == DEFAULT_RESTRICTION_DIGEST_MODEL
        )
        else digestModel
    )
    targetScan = scan
    if enzymeNames is not None:
        byName = {enzyme.name.casefold(): enzyme for enzyme in scan.enzymes}
        selected: dict[str, EnzymeRecord] = {}
        for name in enzymeNames:
            record = byName.get(name.casefold())
            if record is None:
                return None
            selected[record.name] = record
        if not selected:
            return None
        selectedTuple = tuple(selected.values())
        selectedNames = frozenset(selected)
        slicedSites = tuple(site for site in scan.sites if site.enzymeName in selectedNames)
        targetScan = RestrictionScan(
            scan.template,
            scan.catalogueRelease,
            scan.catalogueMetadata,
            selectedTuple,
            slicedSites,
            (),
            status="completed",
        )
    cuts, problems, _geometryIssues = _predictBreaks(
        targetScan,
        engineVersion=RESTRICTION_ENGINE_VERSION,
        digestModel=effectiveDigestModel,
        isCanceled=isCanceled,
    )
    if problems or not cuts:
        return None
    conflicts = _siteCleavageConflicts(
        cuts,
        isCircular=targetScan.template.topology == "circular",
        length=len(targetScan.template),
    )
    if conflicts:
        return None
    breakPairs = tuple((cut.topBoundary, cut.topBoundary + cut.bottomOffset) for cut in cuts)
    try:
        return digestFragmentLengths(targetScan.template, breakPairs, metric=metric)
    except UnsupportedFragmentGeometry:
        return None


def digestRestriction(
    template: SequenceRevision, catalogue: RestrictionCatalogueReader, enzymeNames: Iterable[str],
    *, operationId: str | None = None, digestModel: str = DEFAULT_RESTRICTION_DIGEST_MODEL,
    isCanceled: Callable[[], bool] | None = None,
) -> RestrictionDigest:
    """Predict ideal complete products for selected reviewed cleavage definitions.

    Requires at least one enzyme. Records the exact template, definitions, release,
    policy, attributable breaks, and any products. Cleavage uses definite recognition
    evidence and the paired template geometry. Reaction efficiency and external
    reaction conditions are outside the ideal model. Definitions without modeled
    cleavage and unrepresentable cuts return an unsupported result.
    Pass DAM_METHYLATED_GATC_MODEL to assume fully Dam-methylated GATC sites in
    a recipe containing DpnI or MalI. Any other selected enzyme must have no
    definite or possible recognition sites. The default model uses the supplied
    sequence as-is. A true cancellation callback raises InterruptedError.
    """
    if operationId is None:
        operationId = str(uuid4())
    elif not isValidIdentity(operationId):
        raise ValueError("A restriction operation needs a nonblank identity.")
    createdAt = datetime.now(timezone.utc).isoformat()
    scan = scanRestrictionSites(template, catalogue, enzymeNames, isCanceled=isCanceled)
    return _digestScan(
        scan, operationId, createdAt, engineVersion=RESTRICTION_ENGINE_VERSION, digestModel=digestModel,
        isCanceled=isCanceled,
    )


def rerunRestriction(
    result: RestrictionDigest, *, isCanceled: Callable[[], bool] | None = None,
) -> RestrictionDigest:
    """Calculate a new run from the exact recorded source and enzyme definitions."""
    scan = _scanDefinitions(
        result.template, result.catalogueRelease, result.catalogueMetadata, result.enzymes,
        isCanceled=isCanceled,
    )
    return _digestScan(
        scan, str(uuid4()), datetime.now(timezone.utc).isoformat(),
        engineVersion=RESTRICTION_ENGINE_VERSION, digestModel=result.digestModel,
        isCanceled=isCanceled,
    )


@dataclass(frozen=True, slots=True)
class DigestVerification:
    """Session evidence for one complete recorded run and its revision snapshots."""

    status: Literal["unverified", "verified", "failed"] = "unverified"
    detail: str = ""

    @property
    def label(self) -> str:
        if self.status == "failed":
            return f"Verification failed · {self.detail}"
        if self.status == "verified":
            return "Verified with recorded inputs"
        return "Recorded, unverified"


def rebuildRestrictionRun(result: RestrictionDigest) -> RestrictionDigest:
    """Rebuild the expected run using its captured inputs and recorded engine version."""
    if result.engineVersion not in _SUPPORTED_ENGINE_VERSIONS:
        raise ValueError("Unsupported recorded restriction engine version.")
    scan = _scanDefinitions(
        result.template, result.catalogueRelease, result.catalogueMetadata, result.enzymes,
    )
    for recorded, modeled in zip_longest(result.sites, scan.sites):
        if recorded != modeled:
            descriptions = tuple(
                f"{site.enzymeName} [{site.start}, {site.end}) {site.certainty} strand {site.orientation:+d}"
                if site is not None else "none" for site in (modeled, recorded)
            )
            raise ValueError(
                "Recorded restriction sites differ from the complete template scan. "
                f"Expected {descriptions[0]}, recorded {descriptions[1]}."
            )
    return _digestScan(
        scan, result.operationId, result.createdAt, engineVersion=result.engineVersion,
        digestModel=result.digestModel,
    )


def _formatSiteSpan(site: RecognitionSite) -> str:
    return " → ".join(f"{start + 1:,}–{end:,}" for start, end in site.sourceParts)


def _siteCleavageConflicts(
    cuts: tuple[RestrictionCut, ...], *, isCircular: bool, length: int,
) -> tuple[str, ...]:
    """Detect overlapping cuts that destroy or depend on another active site in O((C + S) log S)."""
    if len(cuts) < 2 or length <= 0:
        return ()
    activeSites = tuple(sorted(
        {site for cut in cuts for site in cut.sites},
        key=_siteOrder,
    ))
    if len(activeSites) < 2:
        return ()
    starts = [site.start for site in activeSites]
    maxWidth = max(site.end - site.start for site in activeSites)
    prefixMaxEnd: list[int] = []
    runningMax = 0
    for site in activeSites:
        if site.end > runningMax:
            runningMax = site.end
        prefixMaxEnd.append(runningMax)

    shifts = (-length, 0, length) if isCircular else (0,)
    edges: dict[tuple[RecognitionSite, RecognitionSite], None] = {}
    for cut in cuts:
        top = cut.topBoundary
        bottom = top + cut.bottomOffset
        lo, hi = (top, bottom) if top <= bottom else (bottom, top)
        contributors = frozenset(cut.sites)
        for shift in shifts:
            loShifted = lo + shift
            hiShifted = hi + shift
            right = bisect_left(starts, hiShifted)
            if right == 0:
                continue
            left = max(
                bisect_left(starts, loShifted - maxWidth + 1),
                bisect_right(prefixMaxEnd, loShifted, 0, right),
            )
            for index in range(left, right):
                target = activeSites[index]
                if target in contributors:
                    continue
                if loShifted < target.end and target.start < hiShifted:
                    for cutter in cut.sites:
                        edges[(cutter, target)] = None

    if not edges:
        return ()
    warnings: list[str] = []
    seenMutual: set[tuple[RecognitionSite, RecognitionSite]] = set()
    for cutter, target in edges:
        if (target, cutter) in edges:
            first, second = tuple(sorted((cutter, target), key=_siteOrder))
            if (first, second) in seenMutual:
                continue
            seenMutual.add((first, second))
            warnings.append(
                f"Mutually destructive cleavage: {first.enzymeName} ({_formatSiteSpan(first)}) "
                f"and {second.enzymeName} ({_formatSiteSpan(second)}) cleave inside each other's "
                "recognition sites; complete double digestion is physically impossible."
            )
        else:
            warnings.append(
                f"Order-dependent cleavage: {cutter.enzymeName} ({_formatSiteSpan(cutter)}) "
                f"cleaves inside {target.enzymeName} ({_formatSiteSpan(target)}); "
                "outcome depends on cleavage order."
            )
    return tuple(warnings)


def _damSensitivityWarnings(
    scan: RestrictionScan, digestModel: str, *, engineVersion: str = RESTRICTION_ENGINE_VERSION,
) -> tuple[str, ...]:
    if digestModel not in (DEFAULT_RESTRICTION_DIGEST_MODEL, HOST_METHYLATION_DIGEST_MODEL) or scan.status != "completed":
        return ()
    methylation = scan.template.methylation
    engineNumber = int(engineVersion)
    requireDefinite = engineNumber >= 9
    legacyDcm = engineNumber < 9
    warnings: list[str] = []
    if digestModel == HOST_METHYLATION_DIGEST_MODEL:
        damCheck, dcmCheck, cpgCheck = _hostMethylationFlags(methylation)
        if not damCheck and any(enzyme.name in _DAM_METHYLATED_GATC_ENZYMES for enzyme in scan.enzymes):
            warnings.append(
                "This template is unmethylated (Dam-negative, such as an in vitro PCR product); "
                "Dam-dependent enzymes (DpnI/MalI) do not cleave unmethylated GATC sites."
            )
    else:
        damCheck = methylation is None or methylation.dam is not False
        dcmCheck = (
            methylation is None or methylation.dcm is not False
            if engineNumber >= 10
            else methylation is not None and methylation.dcm is True
        )
        cpgCheck = methylation is not None and methylation.cpg is True
    if damCheck:
        seenDam: set[str] = set()
        for site in scan.sites:
            if site.enzymeName in seenDam or not isRecognitionSiteDamBlocked(site, scan.template):
                continue
            if warning := damSensitivityWarning(site.enzymeName):
                seenDam.add(site.enzymeName)
                warnings.append(warning)
    if dcmCheck:
        seenDcm: set[str] = set()
        for site in scan.sites:
            if requireDefinite and site.certainty != "definite":
                continue
            if site.enzymeName in seenDcm or not isDcmBlockedSite(
                site.enzymeName, scan.template.sequence, site.start, site.end,
                scan.template.topology == "circular", legacySet=legacyDcm,
            ):
                continue
            if warning := dcmSensitivityWarning(site.enzymeName, legacySet=legacyDcm):
                seenDcm.add(site.enzymeName)
                warnings.append(warning)
    if cpgCheck:
        seenCpg: set[str] = set()
        for site in scan.sites:
            if requireDefinite and site.certainty != "definite":
                continue
            if site.enzymeName in seenCpg or not isCpgBlockedSite(
                site.enzymeName, scan.template.sequence, site.start, site.end,
                scan.template.topology == "circular",
            ):
                continue
            if warning := cpgSensitivityWarning(site.enzymeName):
                seenCpg.add(site.enzymeName)
                warnings.append(warning)
    return tuple(warnings)


def _digestScan(
    scan: RestrictionScan, operationId: str, createdAt: str, *, engineVersion: str,
    digestModel: str = DEFAULT_RESTRICTION_DIGEST_MODEL,
    isCanceled: Callable[[], bool] | None = None,
) -> RestrictionDigest:
    if not scan.enzymes:
        raise ValueError("A restriction digest needs at least one selected enzyme.")
    cuts, problems, _geometryIssues = _predictBreaks(
        scan, engineVersion=engineVersion, digestModel=digestModel, isCanceled=isCanceled,
    )
    _checkScanCanceled(isCanceled)
    conflicts: tuple[str, ...] = ()
    damWarnings: tuple[str, ...] = ()
    if engineVersion not in (*_LEGACY_ENGINE_VERSIONS, "7") and scan.status == "completed":
        conflicts = _siteCleavageConflicts(
            cuts,
            isCircular=scan.template.topology == "circular",
            length=len(scan.template),
        )
        damWarnings = _damSensitivityWarnings(scan, digestModel, engineVersion=engineVersion)
    warnings = scan.warnings + problems + conflicts
    if engineVersion in _REVIEWED_ENGINE_VERSIONS:
        warnings += _reviewedDefinitionWarnings(scan.enzymes, digestModel)
    if digestModel == DAM_METHYLATED_GATC_MODEL:
        warnings += (_DAM_METHYLATED_GATC_WARNING,)
    warnings += damWarnings
    fragments: tuple[DNAFragment, ...] = ()
    status: RestrictionStatus = "unsupported"
    if scan.status == "completed" and not problems and not conflicts:
        breakPairs = tuple((cut.topBoundary, cut.topBoundary + cut.bottomOffset) for cut in cuts)
        try:
            fragments = buildDigestFragments(
                scan.template, breakPairs, operationId=operationId,
                splitUnstrandedCircularJoins=engineVersion != "1",
                preserveTraversalEvidence=engineVersion not in ("1", "2"),
                preserveCdsEvidence=engineVersion in ("6", *_REVIEWED_ENGINE_VERSIONS),
                preserveAnnotationIntegrity=engineVersion not in ("1", "2", "3"),
                preserveCircularAnnotationContinuity=engineVersion not in ("1", "2", "3", "4"),
                propagateMethylation=int(engineVersion) >= 9,
                trackCutSplitOrigin=int(engineVersion) >= 10,
                isCanceled=isCanceled, cancelError=InterruptedError,
            )
        except UnsupportedFragmentGeometry as error:
            warnings += (str(error),)
        else:
            status = "completed"
            warnings += tuple(warning for fragment in fragments for warning in fragment.warnings)
    return RestrictionDigest(
        operationId, createdAt, scan, status, cuts, fragments, tuple(dict.fromkeys(warnings)),
        engineVersion=engineVersion, digestModel=digestModel,
    )


def _reviewedDefinitionWarnings(
    enzymes: tuple[EnzymeRecord, ...], digestModel: str,
) -> tuple[str, ...]:
    warnings = []
    for enzyme in enzymes:
        reviewedLength = reviewedOverhangLength(enzyme)
        if reviewedLength is not None and _assessDefinition(enzyme, digestModel)[0] is None:
            warnings.append(
                f"{enzyme.name} uses the reviewed {reviewedLength}-nt overhang from its paired cut "
                f"positions. The catalogue retains the original {enzyme.overhangLength}-nt value."
            )
    return tuple(warnings)


def _validateRecordedSites(scan: RestrictionScan) -> None:
    template = scan.template
    motifs = {enzyme.name: _motifs(enzyme) for enzyme in scan.enzymes}
    if not motifs or len({name.casefold() for name in motifs}) != len(scan.enzymes):
        raise ValueError("A restriction run requires distinct enzyme definitions.")
    hasPairedTemplate = (
        template.moleculeType == "DNA"
        and template.strandState != "single"
        and template.topology is not None
    )
    hasValidMotifs = all(_isIupacMotif(motif) for choices in motifs.values() for motif in choices)
    siteLimitTruncated = (
        hasPairedTemplate
        and hasValidMotifs
        and scan.status == "unsupported"
        and not scan.sites
        and any("exceeded the" in warning and "-site limit;" in warning for warning in scan.warnings)
    )
    expectedStatus = "completed" if hasPairedTemplate and hasValidMotifs else "unsupported"
    if not siteLimitTruncated and (scan.status != expectedStatus or (not hasPairedTemplate and scan.sites)):
        raise ValueError("Restriction scan status conflicts with its input or definitions.")
    if not scan.sites:
        return

    sequence = template.sequence
    pairedStart, pairedEnd = _pairedSpan(template)
    isCircular = template.topology == "circular"
    previousKey = None
    for site in scan.sites:
        key = _siteOrder(site)
        if previousKey is not None and key <= previousKey:
            raise ValueError("Recorded restriction sites must be distinct and in source order.")
        previousKey = key
        width = len(site.motif)
        if (site.motif not in motifs.get(site.enzymeName, ()) or not _isIupacMotif(site.motif)
                or not pairedStart <= site.start < pairedEnd or site.end != site.start + width
                or width > pairedEnd - pairedStart or (not isCircular and site.end > pairedEnd)
                or site.sourceParts != _siteParts(site.start, site.end, len(sequence))):
            raise ValueError("Recorded restriction site conflicts with its motif or source span.")

        oriented = dict(_orientedMotifs(site.motif)).get(site.orientation)
        if oriented is None:
            raise ValueError("Recorded restriction site has an invalid motif orientation.")
        possible, definite = _compiledFullmatch(oriented)
        window = "".join(sequence[start:end] for start, end in site.sourceParts).upper()
        certainty = "definite" if definite.fullmatch(window) else "possible"
        if not possible.fullmatch(window) or site.certainty != certainty:
            raise ValueError("Recorded recognition certainty conflicts with the template bases.")


def validateRestrictionEvidence(result: RestrictionDigest) -> None:
    """Validate stored occurrences and their cut attribution against recorded inputs.

    Inspect the captured motif windows, definitions and strand boundaries to verify
    the persisted cuts and completion status without consulting a live catalogue
    or rebuilding products. When a definition outside the recorded model has no
    recorded matches, verify its absence against the paired template.
    """
    policies = (
        result.matchingPolicy, result.duplexPolicy, result.coordinateConvention,
    )
    expected = (_MATCHING_POLICY, _DUPLEX_POLICY, _COORDINATE_CONVENTION)
    if result.engineVersion not in _SUPPORTED_ENGINE_VERSIONS or policies != expected:
        raise ValueError("Unsupported recorded restriction engine version or policy.")
    _validateDigestModel(result.digestModel, engineVersion=result.engineVersion)
    _validateRecordedSites(result.scan)
    if result.engineVersion in _REVIEWED_ENGINE_VERSIONS:
        _validateRecordedRecognitionAbsence(result.scan, result.digestModel)
    cuts, problems = predictRestrictionCuts(
        result.scan, engineVersion=result.engineVersion, digestModel=result.digestModel,
    )
    if result.cuts != cuts:
        raise ValueError("Recorded restriction cuts differ from their recognition evidence.")
    if result.engineVersion in _REVIEWED_ENGINE_VERSIONS and any(
        warning not in result.warnings
        for warning in _reviewedDefinitionWarnings(result.enzymes, result.digestModel)
    ):
        raise ValueError("A restriction run omits a reviewed cleavage definition diagnostic.")
    if (result.digestModel == DAM_METHYLATED_GATC_MODEL
            and _DAM_METHYLATED_GATC_WARNING not in result.warnings):
        raise ValueError("A restriction run omits its Dam-methylated GATC assumption.")
    conflicts: tuple[str, ...] = ()
    if result.engineVersion not in (*_LEGACY_ENGINE_VERSIONS, "7") and result.scan.status == "completed":
        conflicts = _siteCleavageConflicts(
            cuts,
            isCircular=result.template.topology == "circular",
            length=len(result.template),
        )
        if any(warning not in result.warnings for warning in conflicts):
            raise ValueError("A restriction run omits an overlapping cleavage conflict diagnostic.")
        missingSensitivity = [
            warning for warning in _damSensitivityWarnings(
                result.scan, result.digestModel, engineVersion=result.engineVersion,
            )
            if warning not in result.warnings
        ]
        if missingSensitivity:
            if any("Dam" in warning for warning in missingSensitivity):
                raise ValueError("A restriction run omits a Dam methylation sensitivity diagnostic.")
            raise ValueError("A restriction run omits a methylation sensitivity diagnostic.")
    canDigest = result.scan.status == "completed" and not problems and not conflicts
    if canDigest:
        breakPairs = tuple((cut.topBoundary, cut.topBoundary + cut.bottomOffset) for cut in cuts)
        try:
            validateDigestFragmentGeometry(result.template, breakPairs)
        except UnsupportedFragmentGeometry:
            canDigest = False
    if result.status == "completed" and not canDigest:
        raise ValueError("A completed restriction run contains unsupported site or cut evidence.")
    if result.status == "unsupported" and canDigest:
        if not cuts:
            raise ValueError("A supported zero-cut restriction run must retain the uncut output.")
        raise ValueError("A supported restriction run must retain its cleavage products.")


def _validateRecordedRecognitionAbsence(scan: RestrictionScan, digestModel: str) -> None:
    if scan.status != "completed":
        return
    enzymesWithSites = {site.enzymeName for site in scan.sites}
    absentDefinitions = tuple(
        enzyme for enzyme in scan.enzymes
        if enzyme.name not in enzymesWithSites and _assessDefinition(enzyme, digestModel)[1]
    )
    if absentDefinitions:
        actual = _scanDefinitions(
            scan.template, scan.catalogueRelease, scan.catalogueMetadata, absentDefinitions,
        )
        if actual.sites:
            raise ValueError("An enzyme outside the cleavage model has unrecorded recognition evidence.")
