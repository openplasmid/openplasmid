"""Pure enzymatic end-modification operations for linear restriction/PCR DNA fragments."""

from __future__ import annotations

from dataclasses import replace

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.fragments import DuplexGeometry, FragmentEnd, FragmentSpan
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.operations.conversion import reverseComplementBases


def _cloneRecordWithSequence(
    revision: SequenceRevision,
    sequence: str,
    features: list[SeqFeature],
    geometry: DuplexGeometry,
    *,
    nameSuffix: str = "",
) -> SequenceRevision:
    baseName = revision.name
    if nameSuffix and not baseName.endswith(nameSuffix):
        newName = f"{baseName}{nameSuffix}"
    else:
        newName = baseName
    record = SeqRecord(
        Seq(sequence),
        id=revision.recordId,
        name=newName,
        description=revision.description,
        annotations={
            "molecule_type": "DNA",
            "topology": "linear",
        },
        features=features,
    )
    return SequenceRevision.fromSeqRecord(record, moleculeType="DNA", duplexGeometry=geometry)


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
    return _cloneRecordWithSequence(
        revision, revision.sequence, revision.toSeqRecord().features, newGeom, nameSuffix=" [CIP]",
    )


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
    return _cloneRecordWithSequence(
        revision, revision.sequence, revision.toSeqRecord().features, newGeom, nameSuffix=" [PNK]",
    )


def _shiftFeaturesToBlunt(
    revision: SequenceRevision, *, sliceStart: int, sliceEnd: int, leftPrefixLen: int,
) -> list[SeqFeature]:
    """Remap annotations cleanly across blunted terminal overhang trimming/fill-in."""
    kept: list[SeqFeature] = []
    spanLen = max(0, sliceEnd - sliceStart)
    for feat in revision.features:
        mapped: list[SimpleLocation] = []
        for part in feat.parts:
            if not part.isSelectable or part.start is None or part.end is None:
                continue
            ovStart = max(part.start, sliceStart)
            ovEnd = min(part.end, sliceEnd)
            if ovStart < ovEnd:
                mapped.append(SimpleLocation(
                    leftPrefixLen + (ovStart - sliceStart),
                    leftPrefixLen + (ovEnd - sliceStart),
                    strand=part.strand,
                ))
        if not mapped:
            continue
        loc = mapped[0] if len(mapped) == 1 else CompoundLocation(mapped, operator="join")
        qualifiers = {k: list(v) for k, v in feat.qualifiers if not (k == "translation" and len(feat.parts) != len(mapped))}
        if spanLen > 0:
            kept.append(SeqFeature(location=loc, type=feat.type, qualifiers=qualifiers))
    return kept


def bluntEnds(revision: SequenceRevision) -> SequenceRevision:
    """Simulate Klenow / T4 DNA Polymerase blunting: fill in 5' overhangs and chew back 3' overhangs."""
    if revision.moleculeType != "DNA" or revision.topology == "circular":
        raise ValueError("End blunting requires a linear DNA fragment.")
    geom = revision.duplexGeometry
    if geom is None or geom.leftEnd is None or geom.rightEnd is None:
        raise ValueError("Source fragment lacks recorded end geometry; digest it first.")
    leftEnd = geom.leftEnd
    rightEnd = geom.rightEnd
    if leftEnd.kind == "unknown" or rightEnd.kind == "unknown":
        raise ValueError("Both fragment ends must have known geometry before blunting.")

    seq = revision.sequence.upper()
    pairedStart, pairedEnd = geom.pairedSpan.start, geom.pairedSpan.end
    coreSeq = seq[pairedStart:pairedEnd]

    # 5' overhangs are filled in by polymerase (bases retained on both strands).
    # 3' overhangs are chewed back by 3'->5' exonuclease (removed down to paired duplex).
    leftPrefix = ""
    if leftEnd.kind == "5-prime-overhang" and leftEnd.overhangSequence:
        leftPrefix = leftEnd.overhangSequence.upper()
    rightSuffix = ""
    if rightEnd.kind == "5-prime-overhang" and rightEnd.overhangSequence:
        rightSuffix = reverseComplementBases(rightEnd.overhangSequence.upper(), "DNA")

    newSeq = leftPrefix + coreSeq + rightSuffix
    if not newSeq:
        raise ValueError("Blunting would leave an empty sequence.")
    fullSpan = FragmentSpan(0, len(newSeq))
    bluntLeft = FragmentEnd("blunt", "", None, leftEnd.fivePrimeChemistry, "hydroxyl")
    bluntRight = FragmentEnd("blunt", "", None, rightEnd.fivePrimeChemistry, "hydroxyl")
    newGeom = DuplexGeometry(fullSpan, fullSpan, bluntLeft, bluntRight)
    features = _shiftFeaturesToBlunt(
        revision, sliceStart=pairedStart, sliceEnd=pairedEnd, leftPrefixLen=len(leftPrefix),
    )
    return _cloneRecordWithSequence(revision, newSeq, features, newGeom, nameSuffix=" [Blunt]")
