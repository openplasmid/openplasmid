"""Pure enzymatic end-modification operations for linear restriction/PCR DNA fragments."""

from __future__ import annotations

from dataclasses import replace

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.fragment_annotations import mapDigestAnnotations
from openplasmid.domain.fragments import DuplexGeometry, FragmentEnd, FragmentSpan
from openplasmid.domain.sequence import SequenceRevision


def _suffixedName(name: str, nameSuffix: str) -> str:
    if nameSuffix and not name.endswith(nameSuffix):
        return f"{name}{nameSuffix}"
    return name


def _cloneRecordWithEnds(
    revision: SequenceRevision,
    geometry: DuplexGeometry,
    *,
    nameSuffix: str = "",
) -> SequenceRevision:
    record = revision.toSeqRecord(preserveTraversalEvidence=True)
    record.name = _suffixedName(revision.name, nameSuffix)
    record.annotations["molecule_type"] = "DNA"
    record.annotations["topology"] = "linear"
    return SequenceRevision.fromSeqRecord(
        record,
        moleculeType="DNA",
        duplexGeometry=geometry,
        methylation=revision.methylation,
    )


def dephosphorylateEnds(revision: SequenceRevision) -> SequenceRevision:
    """Simulate CIP / rSAP treatment: remove 5' phosphates from both linear DNA ends (leaves 5'-OH)."""
    if revision.moleculeType != "DNA" or revision.topology == "circular":
        raise ValueError("CIP / rSAP dephosphorylation requires a linear DNA fragment.")
    geom = revision.duplexGeometry
    if geom is None:
        raise ValueError("Source fragment lacks recorded end geometry; digest it first.")
    leftEnd = geom.leftEnd
    rightEnd = geom.rightEnd
    if leftEnd is None or rightEnd is None or leftEnd.kind == "unknown" or rightEnd.kind == "unknown":
        raise ValueError("Both fragment ends must have known geometry before enzymatic dephosphorylation.")
    newGeom = DuplexGeometry(
        forwardSpan=geom.forwardSpan,
        reverseSpan=geom.reverseSpan,
        leftEnd=replace(leftEnd, fivePrimeChemistry="hydroxyl"),
        rightEnd=replace(rightEnd, fivePrimeChemistry="hydroxyl"),
    )
    return _cloneRecordWithEnds(revision, newGeom, nameSuffix=" [CIP]")


def phosphorylateEnds(revision: SequenceRevision) -> SequenceRevision:
    """Simulate T4 PNK phosphorylation: add 5' phosphates to both linear DNA ends."""
    if revision.moleculeType != "DNA" or revision.topology == "circular":
        raise ValueError("T4 PNK phosphorylation requires a linear DNA fragment.")
    geom = revision.duplexGeometry
    if geom is None:
        raise ValueError("Source fragment lacks recorded end geometry; digest it first.")
    leftEnd = geom.leftEnd
    rightEnd = geom.rightEnd
    if leftEnd is None or rightEnd is None or leftEnd.kind == "unknown" or rightEnd.kind == "unknown":
        raise ValueError("Both fragment ends must have known geometry before T4 PNK phosphorylation.")
    newGeom = DuplexGeometry(
        forwardSpan=geom.forwardSpan,
        reverseSpan=geom.reverseSpan,
        leftEnd=replace(leftEnd, fivePrimeChemistry="phosphate"),
        rightEnd=replace(rightEnd, fivePrimeChemistry="phosphate"),
    )
    return _cloneRecordWithEnds(revision, newGeom, nameSuffix=" [PNK]")


def retainedBluntBounds(revision: SequenceRevision) -> tuple[int, int]:
    """Return the (start, end) retained coordinates in ``revision`` after Klenow/T4 blunting."""
    if revision.moleculeType != "DNA" or revision.topology == "circular":
        raise ValueError("End blunting requires a linear DNA fragment.")
    geom = revision.duplexGeometry
    if geom is None or geom.leftEnd is None or geom.rightEnd is None:
        raise ValueError("Source fragment lacks recorded end geometry; digest it first.")
    leftEnd = geom.leftEnd
    rightEnd = geom.rightEnd
    if leftEnd.kind == "unknown" or rightEnd.kind == "unknown":
        raise ValueError("Both fragment ends must have known geometry before blunting.")
    # 5' overhangs are filled in by polymerase (all bases in [0, len(revision)) are retained on both strands).
    # 3' overhangs are chewed back by 3'->5' exonuclease down to pairedSpan.
    retainedStart = 0 if leftEnd.kind == "5-prime-overhang" else geom.pairedSpan.start
    retainedEnd = len(revision) if rightEnd.kind == "5-prime-overhang" else geom.pairedSpan.end
    if retainedStart >= retainedEnd:
        raise ValueError("Blunting would leave an empty sequence.")
    return retainedStart, retainedEnd


def bluntEnds(revision: SequenceRevision) -> SequenceRevision:
    """Simulate Klenow / T4 DNA Polymerase blunting: fill in 5' overhangs and chew back 3' overhangs."""
    retainedStart, retainedEnd = retainedBluntBounds(revision)
    geom = revision.duplexGeometry
    assert geom is not None and geom.leftEnd is not None and geom.rightEnd is not None
    leftEnd = geom.leftEnd
    rightEnd = geom.rightEnd

    newSeq = revision.sequence[retainedStart:retainedEnd]
    fullSpan = FragmentSpan(0, len(newSeq))
    bluntLeft = FragmentEnd("blunt", "", None, leftEnd.fivePrimeChemistry, "hydroxyl")
    bluntRight = FragmentEnd("blunt", "", None, rightEnd.fivePrimeChemistry, "hydroxyl")
    newGeom = DuplexGeometry(fullSpan, fullSpan, bluntLeft, bluntRight)

    sourceRecord = revision.toSeqRecord(preserveTraversalEvidence=True)
    record = SeqRecord(
        Seq(newSeq),
        id=revision.sourceId,
        name=_suffixedName(revision.name, " [Blunt]"),
        description=revision.description,
        annotations={
            "molecule_type": "DNA",
            "topology": "linear",
        },
    )
    isUncut = retainedStart == 0 and retainedEnd == len(revision)
    mapDigestAnnotations(
        revision,
        record,
        (FragmentSpan(retainedStart, retainedEnd),),
        newGeom,
        isUncut=isUncut,
        makeFeatureId=lambda fid, idx: f"{fid}_{idx}",
        sourceRecord=sourceRecord,
    )
    return SequenceRevision.fromSeqRecord(
        record,
        moleculeType="DNA",
        duplexGeometry=newGeom,
        methylation=revision.methylation,
    )
