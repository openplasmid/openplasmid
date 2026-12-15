"""Empirical T4 DNA Ligase overhang fidelity scoring & Golden Gate overhang optimization."""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from itertools import product
from pathlib import Path
import sqlite3
import struct
from typing import Literal

from openplasmid.data import DATABASE_DIRECTORY
from openplasmid.domain.validation import DEFINITE_DNA_BASES
from openplasmid.operations.conversion import reverseComplementBases
from openplasmid.storage.catalogues import openReadOnlyCatalogue


DEFAULT_LIGASE_FIDELITY_CATALOGUE_PATH = DATABASE_DIRECTORY / "ligase_fidelity" / "ligase_fidelity.sqlite3"
FIDELITY_METRIC_LABEL = "Predicted Ligation Fidelity (Pryor 2020 model)"
MAX_IUPAC_OVERHANG_LENGTH = 6

_REQUIRED_COLUMNS = {
    "metadata": ("key", "value"),
    "conditions": (
        "condition_id",
        "canonical_enzyme",
        "overhang_length",
        "cycling_protocol",
        "source_table",
        "source_url",
        "source_sha256",
        "total_events",
        "matrix_u32_le",
    ),
    "condition_enzymes": ("enzyme_name", "condition_id", "mapping_kind"),
}

_BASE_TO_DIGIT = {"A": 0, "C": 1, "G": 2, "T": 3}

_IUPAC_EXPANSION: dict[str, tuple[str, ...]] = {
    "A": ("A",),
    "C": ("C",),
    "G": ("G",),
    "T": ("T",),
    "R": ("A", "G"),
    "Y": ("C", "T"),
    "S": ("G", "C"),
    "W": ("A", "T"),
    "K": ("G", "T"),
    "M": ("A", "C"),
    "B": ("C", "G", "T"),
    "D": ("A", "G", "T"),
    "H": ("A", "C", "T"),
    "V": ("A", "C", "G"),
    "N": ("A", "C", "G", "T"),
}


@dataclass(frozen=True, slots=True)
class FidelityConditionInfo:
    """Metadata for one bundled Pryor et al. (2020) cycling ligation dataset."""

    conditionId: str
    canonicalEnzyme: str
    overhangLength: int
    cyclingProtocol: str
    sourceTable: str
    sourceUrl: str
    sourceSha256: str
    totalEvents: int


@dataclass(frozen=True, slots=True)
class EnzymeFidelityMapping:
    """Resolved mapping from a Type IIS enzyme name/alias to a Pryor 2020 condition or uncovered state."""

    requestedName: str
    displayName: str
    canonicalName: str
    conditionId: str | None
    isProxy: bool
    proxyDisclosure: str | None
    statusMessage: str


# Exact canonical + cleavage-identical isoschizomer mappings to bundled Pryor 2020 CC BY 4.0 datasets.
_EXACT_ENZYME_CONDITIONS: dict[str, str] = {
    "bsai": "BsaI-HFv2",
    "bsmbi": "BsmBI-v2",
    "bbsi": "BbsI-HF",
    "sapi": "SapI",
}

_ISOSCHIZOMER_PROXIES: dict[str, tuple[str, str]] = {
    "eco31i": ("BsaI", "BsaI-HFv2"),
    "bso31i": ("BsaI", "BsaI-HFv2"),
    "esp3i": ("BsmBI", "BsmBI-v2"),
    "bpii": ("BbsI", "BbsI-HF"),
    "lgui": ("SapI", "SapI"),
    "bspqi": ("SapI", "SapI"),
}

_UNCOVERED_CANONICAL_BY_ALIAS: dict[str, str] = {
    "aari": "AarI",
    "paqci": "AarI",
    "bfuai": "BfuAI",
    "bvei": "BfuAI",
    "bspmi": "BfuAI",
    "btgzi": "BtgZI",
    "bsmai": "BsmAI",
    "bcodi": "BsmAI",
    "eari": "EarI",
    "eam1104i": "EarI",
}


def resolveEnzymeFidelityMapping(enzymeName: str) -> EnzymeFidelityMapping:
    """Resolve enzyme name or alias honestly: exact Pryor matrix, isoschizomer proxy, or uncovered."""
    requested = str(enzymeName or "").strip()
    key = requested.casefold()
    if key in _EXACT_ENZYME_CONDITIONS:
        conditionId = _EXACT_ENZYME_CONDITIONS[key]
        canonical = {"bsai": "BsaI", "bsmbi": "BsmBI", "bbsi": "BbsI", "sapi": "SapI"}[key]
        return EnzymeFidelityMapping(
            requestedName=requested,
            displayName=canonical,
            canonicalName=canonical,
            conditionId=conditionId,
            isProxy=False,
            proxyDisclosure=None,
            statusMessage=f"Empirical matrix: {conditionId} (Pryor et al. 2020)",
        )
    if key in _ISOSCHIZOMER_PROXIES:
        canonical, conditionId = _ISOSCHIZOMER_PROXIES[key]
        disclosure = f"Proxy matrix: {conditionId} (isoschizomer)"
        return EnzymeFidelityMapping(
            requestedName=requested,
            displayName=requested,
            canonicalName=canonical,
            conditionId=conditionId,
            isProxy=True,
            proxyDisclosure=disclosure,
            statusMessage=disclosure,
        )
    canonical = _UNCOVERED_CANONICAL_BY_ALIAS.get(key, requested or "Unknown")
    display = requested or canonical
    return EnzymeFidelityMapping(
        requestedName=requested,
        displayName=display,
        canonicalName=canonical,
        conditionId=None,
        isProxy=False,
        proxyDisclosure=None,
        statusMessage=f"No empirical fidelity matrix for {display}",
    )


def _overhangToIndex(overhang: str) -> int:
    idx = 0
    for ch in overhang:
        digit = _BASE_TO_DIGIT.get(ch)
        if digit is None:
            raise ValueError(f"Non-ACGT base in concrete overhang: {overhang!r}")
        idx = (idx << 2) + digit
    return idx


def _indexToOverhang(index: int, length: int) -> str:
    chars = ["A"] * length
    cur = index
    for pos in range(length - 1, -1, -1):
        chars[pos] = "ACGT"[cur & 3]
        cur >>= 2
    return "".join(chars)


def expandIupacOverhang(overhang: str) -> frozenset[str]:
    """Expand a short overhang (up to 6 bp, supporting IUPAC ambiguity) into concrete A/C/G/T overhangs."""
    text = str(overhang or "").strip().upper()
    if not text:
        return frozenset()
    if len(text) > MAX_IUPAC_OVERHANG_LENGTH:
        raise ValueError(
            f"Overhang {overhang!r} exceeds the {MAX_IUPAC_OVERHANG_LENGTH}-bp maximum supported length."
        )
    pools: list[tuple[str, ...]] = []
    for ch in text:
        choices = _IUPAC_EXPANSION.get(ch)
        if choices is None:
            raise ValueError(f"Unsupported nucleotide symbol {ch!r} in overhang {overhang!r}")
        pools.append(choices)
    return frozenset("".join(item) for item in product(*pools))


def isPalindromicOverhang(overhang: str) -> bool:
    """Return True if an overhang is self-complementary (or expands to any self-complementary overhang)."""
    expanded = expandIupacOverhang(overhang)
    return any(item == reverseComplementBases(item, "DNA") for item in expanded)


@dataclass(frozen=True, slots=True)
class JunctionOverhangSpec:
    """One assembled junction overhang in 5'->3' biological strand notation."""

    junctionIndex: int
    leftPartLabel: str
    rightPartLabel: str
    overhang5to3: str


@dataclass(frozen=True, slots=True)
class CrossLigationRisk:
    """Empirical off-target ligation pair observed within the active overhang pool."""

    junctionA: int
    overhangA: str
    junctionB: int | None
    overhangB: str
    eventCount: int
    relativeRate: float


@dataclass(frozen=True, slots=True)
class OverhangCollisionHazard:
    """Pair of junctions whose overhangs collide identically, by RC, or by IUPAC ambiguity."""

    junctionA: int
    junctionB: int
    overhangA: str
    overhangB: str
    kind: Literal["duplicate", "reverse_complement", "ambiguous_overlap"]
    omittedPartLabels: tuple[str, ...]
    summary: str


@dataclass(frozen=True, slots=True)
class JunctionFidelityReport:
    """Per-junction overhang analysis and Pryor 2020 correct-ligation probability F(o)."""

    junctionIndex: int
    overhang: str
    reverseComplement: str
    isPalindromic: bool
    collides: bool
    fidelity: float | None
    topOffTarget: CrossLigationRisk | None
    statusLabel: str


FidelityStatusKind = Literal[
    "scored",
    "proxy_scored",
    "palindromic_hazard",
    "colliding_overhangs",
    "missing_matrix",
    "catalogue_unavailable",
    "empty",
]


@dataclass(frozen=True, slots=True)
class AssemblyFidelityReport:
    """Complete Golden Gate overhang fidelity & cross-ligation report."""

    metricLabel: str
    enzymeName: str
    conditionId: str | None
    isProxy: bool
    proxyDisclosure: str | None
    overallFidelity: float | None
    statusKind: FidelityStatusKind
    statusMessage: str
    palindromicJunctions: tuple[int, ...]
    collisions: tuple[OverhangCollisionHazard, ...]
    junctionReports: tuple[JunctionFidelityReport, ...]
    crossLigationWarnings: tuple[CrossLigationRisk, ...]
    sourceCitation: str | None = None
    sourceDoi: str | None = None
    datasetRelease: str | None = None
    datasetSha256: str | None = None


@dataclass(frozen=True, slots=True)
class LigaseFidelitySnapshot:
    """Thread-safe pure-Python snapshot of verified Pryor et al. (2020) ligase fidelity matrices."""

    sha256: str
    citation: str
    doi: str
    release: str
    _conditions: dict[str, FidelityConditionInfo]
    _matrices: dict[str, tuple[int, tuple[int, ...]]]

    def close(self) -> None:
        return None

    def conditions(self) -> tuple[FidelityConditionInfo, ...]:
        return tuple(self._conditions.values())

    def conditionInfo(self, conditionId: str) -> FidelityConditionInfo:
        if conditionId not in self._conditions:
            raise KeyError(f"Unknown ligase fidelity condition: {conditionId!r}")
        return self._conditions[conditionId]

    def matrixForCondition(self, conditionId: str) -> tuple[int, tuple[int, ...]]:
        if conditionId not in self._matrices:
            raise KeyError(f"Unknown ligase fidelity condition: {conditionId!r}")
        return self._matrices[conditionId]

    def count(self, conditionId: str, overhangA: str, overhangB: str) -> int:
        ohA = str(overhangA).strip().upper()
        ohB = str(overhangB).strip().upper()
        k, counts = self.matrixForCondition(conditionId)
        if len(ohA) != k or len(ohB) != k:
            raise ValueError(f"Expected {k}-bp overhangs for {conditionId}, got {ohA!r}, {ohB!r}")
        dim = 1 << (2 * k)
        return counts[_overhangToIndex(ohA) * dim + _overhangToIndex(ohB)]


class LigaseFidelityCatalogue:
    """Thread-owned read-only reader for OpenPlasmid's Pryor et al. (2020) ligase fidelity catalogue."""

    def __init__(self, path: str | Path = DEFAULT_LIGASE_FIDELITY_CATALOGUE_PATH) -> None:
        self._path = Path(path).resolve()
        self._conn, self.sha256 = openReadOnlyCatalogue(
            self._path,
            requiredColumns=_REQUIRED_COLUMNS,
            label="ligase fidelity catalogue",
        )
        self._matrices: dict[str, tuple[int, tuple[int, ...]]] = {}
        self._conditions: dict[str, FidelityConditionInfo] = {}
        self._metadata: dict[str, str] = {}
        try:
            self._loadMetadata()
        except (sqlite3.Error, ValueError, TypeError, KeyError) as error:
            self.close()
            raise ValueError(f"Invalid ligase fidelity catalogue: {error}") from error
        except BaseException:
            self.close()
            raise

    def _loadMetadata(self) -> None:
        self._metadata = {
            str(row["key"]): str(row["value"])
            for row in self._conn.execute("SELECT key, value FROM metadata")
        }
        for row in self._conn.execute(
            """
            SELECT condition_id, canonical_enzyme, overhang_length, cycling_protocol,
                   source_table, source_url, source_sha256, total_events
            FROM conditions
            ORDER BY condition_id
            """
        ):
            info = FidelityConditionInfo(
                conditionId=str(row["condition_id"]),
                canonicalEnzyme=str(row["canonical_enzyme"]),
                overhangLength=int(row["overhang_length"]),
                cyclingProtocol=str(row["cycling_protocol"]),
                sourceTable=str(row["source_table"]),
                sourceUrl=str(row["source_url"]),
                sourceSha256=str(row["source_sha256"]),
                totalEvents=int(row["total_events"]),
            )
            self._conditions[info.conditionId] = info

    def close(self) -> None:
        if self._conn is not None:
            self._conn.close()
            self._conn = None  # type: ignore[assignment]

    def __enter__(self) -> LigaseFidelityCatalogue:
        return self

    def __exit__(self, *_args) -> None:
        self.close()

    @property
    def path(self) -> Path:
        return self._path

    @property
    def citation(self) -> str:
        return self._metadata.get("citation", "")

    @property
    def doi(self) -> str:
        return self._metadata.get("doi", "")

    @property
    def release(self) -> str:
        return self._metadata.get("release", "")

    def snapshot(self) -> LigaseFidelitySnapshot:
        """Materialize all verified matrices into a thread-safe in-memory snapshot."""
        matrices = {
            condId: self.matrixForCondition(condId)
            for condId in self._conditions
        }
        return LigaseFidelitySnapshot(
            sha256=self.sha256,
            citation=self.citation,
            doi=self.doi,
            release=self.release,
            _conditions=dict(self._conditions),
            _matrices=matrices,
        )

    def conditions(self) -> tuple[FidelityConditionInfo, ...]:
        return tuple(self._conditions.values())

    def conditionInfo(self, conditionId: str) -> FidelityConditionInfo:
        if conditionId not in self._conditions:
            raise KeyError(f"Unknown ligase fidelity condition: {conditionId!r}")
        return self._conditions[conditionId]

    def matrixForCondition(self, conditionId: str) -> tuple[int, tuple[int, ...]]:
        """Return (overhangLength, flat_row_major_counts) cached for fast evaluation."""
        cached = self._matrices.get(conditionId)
        if cached is not None:
            return cached
        info = self.conditionInfo(conditionId)
        row = self._conn.execute(
            "SELECT matrix_u32_le FROM conditions WHERE condition_id = ?",
            (conditionId,),
        ).fetchone()
        if row is None:
            raise KeyError(f"Missing matrix BLOB for {conditionId!r}")
        blob = bytes(row["matrix_u32_le"])
        dim = 1 << (2 * info.overhangLength)
        expectedCount = dim * dim
        if len(blob) != expectedCount * 4:
            raise ValueError(f"Corrupt matrix size for {conditionId!r}")
        counts = struct.unpack(f"<{expectedCount}I", blob)
        result = (info.overhangLength, counts)
        self._matrices[conditionId] = result
        return result

    def count(self, conditionId: str, overhangA: str, overhangB: str) -> int:
        """Return raw empirical Pryor 2020 count M(overhangA, overhangB)."""
        ohA = str(overhangA).strip().upper()
        ohB = str(overhangB).strip().upper()
        k, counts = self.matrixForCondition(conditionId)
        if len(ohA) != k or len(ohB) != k:
            raise ValueError(f"Expected {k}-bp overhangs for {conditionId}, got {ohA!r}, {ohB!r}")
        dim = 1 << (2 * k)
        return counts[_overhangToIndex(ohA) * dim + _overhangToIndex(ohB)]


def tryOpenLigaseFidelityCatalogue(
    path: str | Path | None = None,
) -> tuple[LigaseFidelityCatalogue | None, str | None]:
    """Open the ligase fidelity catalogue cleanly or return (None, diagnostic_message) on error."""
    target = DEFAULT_LIGASE_FIDELITY_CATALOGUE_PATH if path is None else Path(path)
    try:
        return LigaseFidelityCatalogue(target), None
    except (FileNotFoundError, sqlite3.Error, ValueError, OSError) as error:
        return None, f"Ligase fidelity catalogue unavailable ({error})."


def _omittedSubcircleLabels(
    partLabels: Sequence[str],
    jA: int,
    jB: int,
) -> tuple[str, ...]:
    """Identify the excised sub-circle / swapped fragment witness parts between junctions jA < jB."""
    n = len(partLabels)
    if n < 2 or not (0 <= jA < jB < n):
        return ()
    # Junction j connects right(part[j]) to left(part[(j + 1) % n]).
    innerIndices = list(range(jA + 1, jB + 1))
    outerIndices = [idx for idx in range(n) if idx not in innerIndices]
    # Prefer reporting non-slot-0 (insert) arc, or the shorter arc when equal.
    if 0 in innerIndices and 0 not in outerIndices:
        chosen = outerIndices
    elif 0 in outerIndices and 0 not in innerIndices:
        chosen = innerIndices
    else:
        chosen = innerIndices if len(innerIndices) <= len(outerIndices) else outerIndices
    return tuple(partLabels[idx] for idx in chosen)


def _detectHazards(
    specs: Sequence[JunctionOverhangSpec],
    partLabels: Sequence[str],
) -> tuple[tuple[int, ...], tuple[OverhangCollisionHazard, ...], set[int]]:
    palindromic: list[int] = []
    collisions: list[OverhangCollisionHazard] = []
    collidingJunctions: set[int] = set()
    expandedList: list[frozenset[str]] = []

    for spec in specs:
        oh = spec.overhang5to3.strip().upper()
        expanded = expandIupacOverhang(oh)
        expandedList.append(expanded)
        if any(item == reverseComplementBases(item, "DNA") for item in expanded):
            palindromic.append(spec.junctionIndex)

    for aIdx in range(len(specs)):
        specA = specs[aIdx]
        ohA = specA.overhang5to3.strip().upper()
        expA = expandedList[aIdx]
        rcExpA = frozenset(reverseComplementBases(item, "DNA") for item in expA)
        for bIdx in range(aIdx + 1, len(specs)):
            specB = specs[bIdx]
            ohB = specB.overhang5to3.strip().upper()
            expB = expandedList[bIdx]
            rcOhA = (
                reverseComplementBases(ohA, "DNA")
                if set(ohA) <= DEFINITE_DNA_BASES
                else ""
            )
            kind: Literal["duplicate", "reverse_complement", "ambiguous_overlap"] | None = None
            if ohA == ohB:
                kind = "duplicate"
            elif rcOhA and ohB == rcOhA:
                kind = "reverse_complement"
            elif expA & expB or rcExpA & expB:
                kind = "ambiguous_overlap"
            if kind is None:
                continue
            collidingJunctions.add(specA.junctionIndex)
            collidingJunctions.add(specB.junctionIndex)
            omitted = _omittedSubcircleLabels(partLabels, aIdx, bIdx)
            omittedText = (
                f" — may drop out {', '.join(omitted)}"
                if omitted
                else ""
            )
            collisions.append(OverhangCollisionHazard(
                junctionA=specA.junctionIndex,
                junctionB=specB.junctionIndex,
                overhangA=ohA,
                overhangB=ohB,
                kind=kind,
                omittedPartLabels=omitted,
                summary=(
                    f"J{specA.junctionIndex} ({ohA}) collides with J{specB.junctionIndex} ({ohB}) "
                    f"[{kind.replace('_', ' ')}]{omittedText}."
                ),
            ))
    return tuple(palindromic), tuple(collisions), collidingJunctions


def evaluateAssemblyFidelity(
    enzymeName: str,
    junctions: Sequence[JunctionOverhangSpec],
    *,
    partLabels: Sequence[str] = (),
    extraCompetitorOverhangs: Sequence[str] = (),
    catalogue: LigaseFidelityCatalogue | LigaseFidelitySnapshot | None = None,
    cataloguePath: str | Path | None = None,
) -> AssemblyFidelityReport:
    """Evaluate empirical Pryor et al. (2020) assembly fidelity and hazard guardrails."""
    mapping = resolveEnzymeFidelityMapping(enzymeName)
    ordered = tuple(junctions)
    if not ordered:
        return AssemblyFidelityReport(
            metricLabel=FIDELITY_METRIC_LABEL,
            enzymeName=mapping.displayName,
            conditionId=mapping.conditionId,
            isProxy=mapping.isProxy,
            proxyDisclosure=mapping.proxyDisclosure,
            overallFidelity=None,
            statusKind="empty",
            statusMessage="No Golden Gate overhangs to score.",
            palindromicJunctions=(),
            collisions=(),
            junctionReports=(),
            crossLigationWarnings=(),
        )

    palindromic, collisions, collidingIndices = _detectHazards(ordered, partLabels)
    palindromicSet = set(palindromic)
    competitors = tuple(
        str(item).strip().upper()
        for item in extraCompetitorOverhangs
        if str(item).strip()
    )
    if competitors:
        palindromicList = list(palindromic)
        extraCollisions = list(collisions)
        seenJunctionPairs: set[tuple[int, str, str]] = set()
        for compOh in competitors:
            compExp = expandIupacOverhang(compOh)
            compRcExp = frozenset(reverseComplementBases(item, "DNA") for item in compExp)
            rcComp = (
                reverseComplementBases(compOh, "DNA")
                if set(compOh) <= DEFINITE_DNA_BASES
                else ""
            )
            if any(item == reverseComplementBases(item, "DNA") for item in compExp):
                if 0 not in palindromicList:
                    palindromicList.append(0)
            for spec in ordered:
                oh = spec.overhang5to3.strip().upper()
                pairKey = (spec.junctionIndex, oh, compOh)
                if pairKey in seenJunctionPairs:
                    continue
                ohExp = expandIupacOverhang(oh)
                kind: Literal["duplicate", "reverse_complement", "ambiguous_overlap"] | None = None
                if compOh == oh:
                    kind = "duplicate"
                elif rcComp and rcComp == oh:
                    kind = "reverse_complement"
                elif (compExp & ohExp) or (compRcExp & ohExp):
                    kind = "ambiguous_overlap"
                if kind is not None:
                    seenJunctionPairs.add(pairKey)
                    collidingIndices.add(spec.junctionIndex)
                    extraCollisions.append(OverhangCollisionHazard(
                        junctionA=spec.junctionIndex,
                        junctionB=0,
                        overhangA=oh,
                        overhangB=compOh,
                        kind=kind,
                        omittedPartLabels=(),
                        summary=(
                            f"J{spec.junctionIndex} ({oh}) collides with free terminal overhang "
                            f"({compOh}) [{kind.replace('_', ' ')}]."
                        ),
                    ))
        for idxA in range(len(competitors)):
            compA = competitors[idxA]
            expA = expandIupacOverhang(compA)
            rcExpA = frozenset(reverseComplementBases(item, "DNA") for item in expA)
            rcA = reverseComplementBases(compA, "DNA") if set(compA) <= DEFINITE_DNA_BASES else ""
            for idxB in range(idxA + 1, len(competitors)):
                compB = competitors[idxB]
                expB = expandIupacOverhang(compB)
                pairKind: Literal["duplicate", "reverse_complement", "ambiguous_overlap"] | None = None
                if compA == compB:
                    pairKind = "duplicate"
                elif rcA and rcA == compB:
                    pairKind = "reverse_complement"
                elif (expA & expB) or (rcExpA & expB):
                    pairKind = "ambiguous_overlap"
                if pairKind is not None:
                    extraCollisions.append(OverhangCollisionHazard(
                        junctionA=0,
                        junctionB=0,
                        overhangA=compA,
                        overhangB=compB,
                        kind=pairKind,
                        omittedPartLabels=(),
                        summary=(
                            f"Free linear terminal overhangs ({compA} and {compB}) collide "
                            f"[{pairKind.replace('_', ' ')}] and can self-circularize or dimerize."
                        ),
                    ))
        palindromic = tuple(palindromicList)
        palindromicSet = set(palindromic)
        collisions = tuple(extraCollisions)

    # Suppress numeric fidelity unconditionally on palindromes or colliding overhangs.
    if palindromic or collisions:
        if palindromic and collisions:
            statusKind: FidelityStatusKind = "palindromic_hazard"
            msg = "Palindromic overhang hazard & colliding overhangs"
        elif palindromic:
            statusKind = "palindromic_hazard"
            msg = "Palindromic overhang hazard"
        else:
            statusKind = "colliding_overhangs"
            msg = "Colliding overhangs"
        jReports = tuple(
            JunctionFidelityReport(
                junctionIndex=spec.junctionIndex,
                overhang=spec.overhang5to3.upper(),
                reverseComplement=(
                    reverseComplementBases(spec.overhang5to3.upper(), "DNA")
                    if set(spec.overhang5to3.upper()) <= DEFINITE_DNA_BASES
                    else "degenerate"
                ),
                isPalindromic=spec.junctionIndex in palindromicSet,
                collides=spec.junctionIndex in collidingIndices,
                fidelity=None,
                topOffTarget=None,
                statusLabel=(
                    "Palindromic"
                    if spec.junctionIndex in palindromicSet
                    else ("Collides" if spec.junctionIndex in collidingIndices else "Unscored (hazard)")
                ),
            )
            for spec in ordered
        )
        return AssemblyFidelityReport(
            metricLabel=FIDELITY_METRIC_LABEL,
            enzymeName=mapping.displayName,
            conditionId=mapping.conditionId,
            isProxy=mapping.isProxy,
            proxyDisclosure=mapping.proxyDisclosure,
            overallFidelity=None,
            statusKind=statusKind,
            statusMessage=msg,
            palindromicJunctions=palindromic,
            collisions=collisions,
            junctionReports=jReports,
            crossLigationWarnings=(),
        )

    if mapping.conditionId is None:
        jReports = tuple(
            JunctionFidelityReport(
                junctionIndex=spec.junctionIndex,
                overhang=spec.overhang5to3.upper(),
                reverseComplement=reverseComplementBases(spec.overhang5to3.upper(), "DNA"),
                isPalindromic=False,
                collides=False,
                fidelity=None,
                topOffTarget=None,
                statusLabel=mapping.statusMessage,
            )
            for spec in ordered
        )
        return AssemblyFidelityReport(
            metricLabel=FIDELITY_METRIC_LABEL,
            enzymeName=mapping.displayName,
            conditionId=None,
            isProxy=False,
            proxyDisclosure=None,
            overallFidelity=None,
            statusKind="missing_matrix",
            statusMessage=mapping.statusMessage,
            palindromicJunctions=(),
            collisions=(),
            junctionReports=jReports,
            crossLigationWarnings=(),
        )

    ownedCatalogue: LigaseFidelityCatalogue | None = None
    activeCat = catalogue
    catError: str | None = None
    if activeCat is None:
        ownedCatalogue, catError = tryOpenLigaseFidelityCatalogue(cataloguePath)
        activeCat = ownedCatalogue

    try:
        if activeCat is None:
            jReports = tuple(
                JunctionFidelityReport(
                    junctionIndex=spec.junctionIndex,
                    overhang=spec.overhang5to3.upper(),
                    reverseComplement=reverseComplementBases(spec.overhang5to3.upper(), "DNA"),
                    isPalindromic=False,
                    collides=False,
                    fidelity=None,
                    topOffTarget=None,
                    statusLabel=catError or "Fidelity catalogue unavailable",
                )
                for spec in ordered
            )
            return AssemblyFidelityReport(
                metricLabel=FIDELITY_METRIC_LABEL,
                enzymeName=mapping.displayName,
                conditionId=mapping.conditionId,
                isProxy=mapping.isProxy,
                proxyDisclosure=mapping.proxyDisclosure,
                overallFidelity=None,
                statusKind="catalogue_unavailable",
                statusMessage=catError or "Ligase fidelity catalogue unavailable.",
                palindromicJunctions=(),
                collisions=(),
                junctionReports=jReports,
                crossLigationWarnings=(),
            )

        k, counts = activeCat.matrixForCondition(mapping.conditionId)
        dim = 1 << (2 * k)
        for spec in ordered:
            oh = spec.overhang5to3.upper()
            if len(oh) != k or set(oh) - DEFINITE_DNA_BASES:
                raise ValueError(
                    f"Junction J{spec.junctionIndex} overhang {oh!r} is incompatible with "
                    f"{mapping.conditionId} ({k}-bp definite ACGT)."
                )

        # Build pool U = S U rc(S) with provenance mapping to junction index.
        poolItems: list[tuple[int, str, bool]] = []
        poolOverhangs: list[str] = []
        seenPool: set[str] = set()
        for spec in ordered:
            oh = spec.overhang5to3.upper()
            rcOh = reverseComplementBases(oh, "DNA")
            if oh not in seenPool:
                seenPool.add(oh)
                poolOverhangs.append(oh)
                poolItems.append((spec.junctionIndex, oh, False))
            if rcOh not in seenPool:
                seenPool.add(rcOh)
                poolOverhangs.append(rcOh)
                poolItems.append((spec.junctionIndex, rcOh, True))
        for compOh in competitors:
            if len(compOh) != k or set(compOh) - DEFINITE_DNA_BASES:
                continue
            rcComp = reverseComplementBases(compOh, "DNA")
            if compOh not in seenPool:
                seenPool.add(compOh)
                poolOverhangs.append(compOh)
                poolItems.append((None, compOh, False))  # type: ignore[arg-type]
            if rcComp not in seenPool:
                seenPool.add(rcComp)
                poolOverhangs.append(rcComp)
                poolItems.append((None, rcComp, True))  # type: ignore[arg-type]

        junctionReports: list[JunctionFidelityReport] = []
        allCrossWarnings: list[CrossLigationRisk] = []
        overall = 1.0

        for spec in ordered:
            oh = spec.overhang5to3.upper()
            rcOh = reverseComplementBases(oh, "DNA")
            iOh = _overhangToIndex(oh)
            iRc = _overhangToIndex(rcOh)
            rowOffsetOh = iOh * dim
            rowOffsetRc = iRc * dim

            correctEvents = counts[rowOffsetOh + iRc] + counts[rowOffsetRc + iOh]
            totalPoolEvents = 0
            bestOffTarget: CrossLigationRisk | None = None

            offTargetsHere: list[CrossLigationRisk] = []
            for jOther, partnerOh, _isRc in poolItems:
                iP = _overhangToIndex(partnerOh)
                pairEvents = counts[rowOffsetOh + iP] + counts[rowOffsetRc + iP]
                totalPoolEvents += pairEvents
                offEvents = (
                    (0 if partnerOh == rcOh else counts[rowOffsetOh + iP])
                    + (0 if partnerOh == oh else counts[rowOffsetRc + iP])
                )
                if offEvents > 0:
                    offTargetsHere.append(CrossLigationRisk(
                        junctionA=spec.junctionIndex,
                        overhangA=oh,
                        junctionB=jOther,
                        overhangB=partnerOh,
                        eventCount=offEvents,
                        relativeRate=0.0,  # filled after totalPoolEvents known
                    ))

            fJunc = (correctEvents / totalPoolEvents) if totalPoolEvents > 0 else 0.0
            overall *= fJunc

            if totalPoolEvents > 0 and offTargetsHere:
                normalized = [
                    CrossLigationRisk(
                        junctionA=item.junctionA,
                        overhangA=item.overhangA,
                        junctionB=item.junctionB,
                        overhangB=item.overhangB,
                        eventCount=item.eventCount,
                        relativeRate=item.eventCount / totalPoolEvents,
                    )
                    for item in offTargetsHere
                ]
                normalized.sort(key=lambda item: (-item.relativeRate, -item.eventCount, item.overhangB))
                bestOffTarget = normalized[0]
                for item in normalized:
                    if item.relativeRate >= 0.01:
                        allCrossWarnings.append(item)

            junctionReports.append(JunctionFidelityReport(
                junctionIndex=spec.junctionIndex,
                overhang=oh,
                reverseComplement=rcOh,
                isPalindromic=False,
                collides=False,
                fidelity=fJunc,
                topOffTarget=bestOffTarget,
                statusLabel=f"{fJunc * 100.0:.1f}%",
            ))

        allCrossWarnings.sort(key=lambda item: (-item.relativeRate, item.junctionA, item.overhangB))
        pctText = f"{overall * 100.0:.1f}%"
        if mapping.isProxy and mapping.proxyDisclosure:
            statusKindOut: FidelityStatusKind = "proxy_scored"
            statusMessageOut = f"{FIDELITY_METRIC_LABEL}: {pctText} ({mapping.proxyDisclosure})"
        else:
            statusKindOut = "scored"
            statusMessageOut = f"{FIDELITY_METRIC_LABEL}: {pctText}"

        return AssemblyFidelityReport(
            metricLabel=FIDELITY_METRIC_LABEL,
            enzymeName=mapping.displayName,
            conditionId=mapping.conditionId,
            isProxy=mapping.isProxy,
            proxyDisclosure=mapping.proxyDisclosure,
            overallFidelity=overall,
            statusKind=statusKindOut,
            statusMessage=statusMessageOut,
            palindromicJunctions=(),
            collisions=(),
            junctionReports=tuple(junctionReports),
            crossLigationWarnings=tuple(allCrossWarnings),
            sourceCitation=activeCat.citation,
            sourceDoi=activeCat.doi,
            datasetRelease=activeCat.release or None,
            datasetSha256=activeCat.sha256 or None,
        )
    finally:
        if ownedCatalogue is not None:
            ownedCatalogue.close()


def _heuristicOverhangScore(oh: str) -> float:
    gc = oh.count("G") + oh.count("C")
    score = 0.0
    if len(oh) == 4:
        score += 0.0 if gc in (1, 2, 3) else 1.5
        if gc == 2:
            score -= 0.4
    else:
        score += 0.0 if gc in (1, 2) else 1.5
    if len(set(oh)) == 1:
        score += 3.0
    return score


def selectOptimalOverhang(
    existingOverhangs: Iterable[str],
    enzymeName: str,
    *,
    candidates: Iterable[str] | None = None,
    catalogue: LigaseFidelityCatalogue | LigaseFidelitySnapshot | None = None,
    cataloguePath: str | Path | None = None,
) -> tuple[str, float | None]:
    """Deterministically select the highest-fidelity non-palindromic, non-colliding overhang."""
    fixed = [str(oh).strip().upper() for oh in existingOverhangs if str(oh).strip()]
    mapping = resolveEnzymeFidelityMapping(enzymeName)

    ownedCat: LigaseFidelityCatalogue | None = None
    activeCat = catalogue
    if activeCat is None and mapping.conditionId is not None:
        ownedCat, _ = tryOpenLigaseFidelityCatalogue(cataloguePath)
        activeCat = ownedCat

    try:
        k = 3 if mapping.canonicalName in ("SapI", "EarI") else 4
        if activeCat is not None and mapping.conditionId is not None:
            k, counts = activeCat.matrixForCondition(mapping.conditionId)
        else:
            counts = ()

        excluded: set[str] = set()
        for oh in fixed:
            for concrete in expandIupacOverhang(oh):
                excluded.add(concrete)
                excluded.add(reverseComplementBases(concrete, "DNA"))

        if candidates is None:
            pool = tuple("".join(b) for b in product("ACGT", repeat=k))
        else:
            pool = tuple(dict.fromkeys(str(c).strip().upper() for c in candidates))

        filtered = [
            oh for oh in pool
            if len(oh) == k
            and set(oh) <= DEFINITE_DNA_BASES
            and oh not in excluded
            and oh != reverseComplementBases(oh, "DNA")
        ]
        if not filtered:
            raise ValueError("No valid non-palindromic, non-colliding overhangs remain.")

        if counts:
            dim = 1 << (2 * k)
            fixedIndices = []
            for oh in fixed:
                if len(oh) == k and set(oh) <= DEFINITE_DNA_BASES:
                    rc = reverseComplementBases(oh, "DNA")
                    fixedIndices.append((_overhangToIndex(oh), _overhangToIndex(rc)))

            def _scoreWithMatrix(oh: str) -> tuple[float, float, str]:
                rc = reverseComplementBases(oh, "DNA")
                iOh = _overhangToIndex(oh)
                iRc = _overhangToIndex(rc)
                localPool = list(fixedIndices) + [(iOh, iRc)]
                allSingle = [idx for pair in localPool for idx in pair]
                prodF = 1.0
                for pA, pB in localPool:
                    rA = pA * dim
                    rB = pB * dim
                    correct = counts[rA + pB] + counts[rB + pA]
                    denom = sum(counts[rA + q] + counts[rB + q] for q in allSingle)
                    prodF *= (correct / denom) if denom > 0 else 0.0
                return (-prodF, _heuristicOverhangScore(oh), oh)

            bestOh = min(filtered, key=_scoreWithMatrix)
            return bestOh, -_scoreWithMatrix(bestOh)[0]

        bestOh = min(filtered, key=lambda oh: (_heuristicOverhangScore(oh), oh))
        return bestOh, None
    finally:
        if ownedCat is not None:
            ownedCat.close()


def suggestHighFidelityOverhangSet(
    count: int,
    enzymeName: str,
    *,
    fixedOverhangs: Sequence[str] = (),
    catalogue: LigaseFidelityCatalogue | None = None,
    cataloguePath: str | Path | None = None,
) -> tuple[str, ...]:
    """Greedily construct a mutually compatible high-fidelity overhang set of size `count`."""
    if count < 0:
        raise ValueError("Overhang count must be non-negative.")
    chosen: list[str] = [str(oh).strip().upper() for oh in fixedOverhangs if str(oh).strip()]
    ownedCat: LigaseFidelityCatalogue | None = None
    activeCat = catalogue
    mapping = resolveEnzymeFidelityMapping(enzymeName)
    if activeCat is None and mapping.conditionId is not None:
        ownedCat, _ = tryOpenLigaseFidelityCatalogue(cataloguePath)
        activeCat = ownedCat
    try:
        while len(chosen) < count:
            oh, _ = selectOptimalOverhang(chosen, enzymeName, catalogue=activeCat)
            chosen.append(oh)
        return tuple(chosen)
    finally:
        if ownedCat is not None:
            ownedCat.close()
