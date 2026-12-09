"""Source and methylation exceptions for the sequence-only restriction model."""

from openplasmid.domain.catalogues import EnzymeRecord


# Modification-dependent Type IIM / base-modification-requiring enzymes documented in
# open primary literature (Cohen-Karni et al. 2011 PNAS, Borgaro & Zhu 2013 NAR,
# SibEnzyme Type IIM characterizations, and SMRT methylome datasets).
_MODIFICATION_DEPENDENT = frozenset((
    "AbaSI", "AbaUMB2I", "AoxI", "AspBHI", "BisI", "BlsI", "BmeDI", "Dde51507I",
    "DpnI", "EcoBLMcrX", "EcoO157SI", "FspEI", "GlaI", "GluI", "KroI", "LpnPI",
    "MalI", "MspJI", "MteI", "NhoI", "PcsI", "Pfl8569I", "PkrI", "PsuGI", "RlaI",
    "SgeI", "SgrTI", "TagI", "YkrI",
))

# Enzymes whose recognition motif unconditionally embeds GATC and whose cleavage
# is blocked by full E. coli Dam methylation (Gm6ATC on both strands).
_DAM_ALWAYS_BLOCKED = frozenset((
    "AclWI", "AlwI", "Asi256I", "BclI", "BinI", "BspPI", "BssMI", "BstKTI",
    "BstMBI", "ChaI", "DpnII", "FbaI", "Ksp22I", "MboI", "MflI", "NdeII",
))

# Enzymes whose recognition motif does not always contain GATC, so individual
# occurrences overlapping the methylated AT core of GATC are blocked by Dam.
_DAM_OVERLAP_BLOCKED = frozenset((
    "AccIII", "Aor13HI", "AsuHPI", "BcgI", "Bsa29I", "BsaBI", "Bse8I", "BseAI",
    "BseCI", "BseJI", "BshVI", "Bsp13I", "Bsp68I", "BspDI", "BspEI", "BspHI",
    "BspMII", "Bsu15I", "BsuTUI", "BtuMI", "CciI", "ClaI", "EsaBC3I", "HphI",
    "Hpy178III", "Hpy188I", "Hpy188III", "Kpn2I", "MboII", "MroI", "NruI",
    "PagI", "RruI", "SspD5I", "TaqI", "XbaI",
))


def isDamBlockedSite(
    enzymeName: str,
    sequence: str,
    start: int,
    end: int,
    isCircular: bool,
) -> bool:
    """Return whether a motif span is blocked by full E. coli Dam (Gm6ATC) methylation."""
    if enzymeName in _DAM_ALWAYS_BLOCKED:
        return True
    if enzymeName not in _DAM_OVERLAP_BLOCKED:
        return False
    return _overlapsMotif(sequence, start, end, isCircular, ("GATC",), 4)


# Enzymes whose recognition motif embeds CCWGG and whose cleavage is blocked by E. coli Dcm methylation.
_DCM_ALWAYS_BLOCKED = frozenset((
    "AjnI", "BseBI", "BstNI", "EcoRII", "PspGI", "SexAI",
)) - frozenset(("BseBI", "BstNI"))  # BstNI/BseBI are Dcm-insensitive isoschizomers of EcoRII

# Enzymes whose cleavage is blocked when their recognition motif overlaps CCWGG (E. coli Dcm).
_LEGACY_DCM_OVERLAP_BLOCKED = frozenset((
    "Acc65I", "ApaI", "AvrII", "BalI", "BanII", "BsaHI", "EaeI", "Esp3I",
    "MscI", "PflMI", "PpuMI", "Sau96I", "ScrFI", "SfiI", "StuI", "XcmI",
))
_DCM_OVERLAP_BLOCKED = frozenset((
    "Acc65I", "AlwNI", "ApaI", "AvaII", "BsaHI", "BsmFI", "EaeI",
    "MscI", "NlaIV", "PflMI", "PfoI", "PpuMI", "PspOMI", "Sau96I",
    "ScrFI", "SfiI", "StuI", "StyD4I",
))

# Enzymes blocked by mammalian/eukaryotic CpG (5mCG) methylation.
_CPG_BLOCKED = frozenset((
    "AatII", "AgeI", "AscI", "AvaI", "BsaHI", "BsiWI", "BspDI", "BstBI",
    "ClaI", "EagI", "FseI", "HhaI", "HpaII", "MluI", "NaeI", "NarI",
    "NotI", "NruI", "PmlI", "PvuI", "SacII", "SalI", "SmaI", "SnaBI", "XhoI",
))


def _overlapsMotif(
    sequence: str, start: int, end: int, isCircular: bool, motifs: tuple[str, ...], motifLen: int,
    *, padLeft: int | None = None, rightShift: int = 1,
) -> bool:
    length = len(sequence)
    if length < motifLen:
        return False
    if not isCircular and end <= start:
        return False
    if isCircular and start == end:
        return False
    leftOffset = (motifLen - 2) if padLeft is None else padLeft
    if not isCircular:
        first = max(0, start - leftOffset)
        stop = min(length - motifLen + 1, end - rightShift)
        for pos in range(first, stop):
            if sequence[pos:pos + motifLen].upper() in motifs:
                return True
        return False
    effectiveEnd = (end + length) if end < start else end
    for pos in range(start - leftOffset, effectiveEnd - rightShift):
        offset = pos % length
        if offset + motifLen <= length:
            window = sequence[offset:offset + motifLen]
        else:
            tail = length - offset
            window = sequence[offset:] + sequence[:motifLen - tail]
        if window.upper() in motifs:
            return True
    return False


def isDcmBlockedSite(
    enzymeName: str, sequence: str, start: int, end: int, isCircular: bool,
    *, legacySet: bool = False,
) -> bool:
    """Return whether a motif span is blocked by E. coli Dcm (CCWGG) methylation."""
    if enzymeName in _DCM_ALWAYS_BLOCKED:
        return True
    overlapSet = _LEGACY_DCM_OVERLAP_BLOCKED if legacySet else _DCM_OVERLAP_BLOCKED
    if enzymeName not in overlapSet:
        return False
    return _overlapsMotif(sequence, start, end, isCircular, ("CCAGG", "CCTGG"), 5)


def isCpgBlockedSite(
    enzymeName: str, sequence: str, start: int, end: int, isCircular: bool,
) -> bool:
    """Return whether a motif span is blocked by CpG (5mCG) methylation."""
    if enzymeName not in _CPG_BLOCKED:
        return False
    return _overlapsMotif(sequence, start, end, isCircular, ("CG",), 2, padLeft=1, rightShift=0)


def dcmSensitivityWarning(enzymeName: str, *, legacySet: bool = False) -> str | None:
    """Describe E. coli Dcm (CCWGG) methylation blocking for an enzyme, if applicable."""
    if enzymeName in _DCM_ALWAYS_BLOCKED:
        return (
            f"{enzymeName} is blocked by E. coli Dcm methylation (Cm5CWGG). "
            "Complete cleavage assumes unmethylated DNA (for example, PCR product or DNA from a dcm- host)."
        )
    overlapSet = _LEGACY_DCM_OVERLAP_BLOCKED if legacySet else _DCM_OVERLAP_BLOCKED
    if enzymeName in overlapSet:
        return (
            f"{enzymeName} overlaps a Dcm-methylated CCWGG site and is blocked when methylated."
        )
    return None


def cpgSensitivityWarning(enzymeName: str) -> str | None:
    """Describe CpG (5mCG) methylation blocking for an enzyme, if applicable."""
    if enzymeName in _CPG_BLOCKED:
        return f"{enzymeName} is blocked by CpG (5mCG) methylation at overlapping CG dinucleotides."
    return None


def damSensitivityWarning(enzymeName: str) -> str | None:
    """Describe E. coli Dam (Gm6ATC) methylation blocking for an enzyme, if applicable."""
    if enzymeName in _DAM_ALWAYS_BLOCKED:
        return (
            f"{enzymeName} is blocked by E. coli Dam methylation (Gm6ATC). "
            "Complete cleavage assumes unmethylated DNA (for example, PCR product or DNA from a dam- host)."
        )
    if enzymeName in _DAM_OVERLAP_BLOCKED:
        return (
            f"{enzymeName} overlaps a Dam-methylated GATC site (Gm6ATC) and is blocked when methylated. "
            "Complete cleavage at overlapping sites assumes unmethylated DNA."
        )
    return None


def modificationRequirement(enzymeName: str) -> str | None:
    """Explain a substrate requirement that cannot be determined from DNA letters."""
    if enzymeName in _MODIFICATION_DEPENDENT:
        return f"{enzymeName} requires modified DNA bases. The sequence does not specify which sites are modified."
    return None


def reviewedOverhangLength(enzyme: EnzymeRecord) -> int | None:
    """Resolve the two published nine-base overhangs in the TscAI/TspRI records."""
    if (enzyme.name in ("TscAI", "TspRI") and enzyme.recognitionSite == "CASTG"
            and enzyme.recognitionLength == 5 and enzyme.cleavageKnown
            and enzyme.overhangType == "3' overhang" and enzyme.overhangLength == 10
            and tuple(issue.code for issue in enzyme.issues) == ("overhang_mismatch",)
            and tuple((pair.topOffset, pair.bottomOffset) for pair in enzyme.cleavagePairs) == ((7, -2),)):
        return 9
    return None


def liveRecognitionIssue(enzyme: EnzymeRecord) -> str | None:
    """Flag a conflicting published recognition motif without changing snapshot records."""
    if enzyme.name == "SnaI" and enzyme.recognitionSite == "GTATAC" and not enzyme.cleavageKnown:
        return (
            "Recognition unresolved for SnaI. Published primary reports disagree on the "
            "recognition motif (GTATAC vs. GTCTAC). Strand cut positions are unknown."
        )
    return None
