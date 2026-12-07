"""Validate native SnapGene annotation packets before Biopython normalizes their coordinates."""

from collections import Counter
from io import BytesIO
from pathlib import Path
import re
from struct import error as StructError, pack
from xml.etree.ElementTree import Element, ParseError, SubElement, fromstring, tostring
from xml.parsers.expat import ExpatError, ParserCreate

import Bio
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.features import SNAPGENE_DIRECTION, SNAPGENE_STRAND_EDIT, SnapgeneFeatureEvidence
from openplasmid.domain.provenance import SourceArtifact
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.io.atomic_io import (
    MAX_FILE_BYTES,
    SNAPGENE_EXTENSIONS,
    SequenceImportResult,
    captureBioWarnings,
    captureSourcePaths,
)


_SNAPGENE_PARSED_PACKETS = frozenset((0x00, 0x05, 0x06, 0x09, 0x0A))


_DIRECTIONS = {None: "omitted", "0": "nondirectional", "1": "forward", "2": "reverse", "3": "bidirectional"}
_PRESENCE_QUALIFIERS = frozenset(("pseudo", "ribosomal_slippage", "trans_splicing", "partial",
                              "germline", "rearranged", "transgenic", "environmental_sample",
                              "metagenomic", "focus", "proviral", "virion", "macronuclear",
                              # Even malformed exceptions/pseudogenes exclude a complete-CDS claim.
                              "exception", "pseudogene", "transl_except"))
_RANGE = re.compile(r"([0-9]+)-([0-9]+)")
_XML_TAGS = re.compile(r"<[^>]+>")


def _rejectXmlDtd(payload: bytes, *, context: str) -> None:
    """Reject XML DOCTYPE or entity declarations to prevent entity-expansion attacks."""
    def forbid(*_args: object) -> None:
        raise ValueError(f"{context} cannot contain XML DOCTYPE or entity declarations.")

    parser = ParserCreate()
    parser.StartDoctypeDeclHandler = forbid
    parser.EntityDeclHandler = forbid
    parser.UnparsedEntityDeclHandler = forbid
    parser.Parse(payload, True)


def _checkRange(value: str | None, length: int, circular: bool, *, primer: bool, owner: str) -> None:
    match = _RANGE.fullmatch(value or "")
    number = "0x05 primer" if primer else "0x0A feature"
    label = f"SnapGene packet {number} {owner!r} range {value!r}"
    if match is None:
        raise ValueError(f"{label} needs two inclusive integer endpoints.")
    first, last = map(int, match.groups())
    lower = 0 if primer else 1
    if not (lower <= first < length + lower and lower <= last < length + lower):
        raise ValueError(f"{label} lies outside the {length}-base record.")
    if first > last and not circular:
        raise ValueError(f"{label} on a linear record crosses the origin.")


def _prepareFeatures(xml: Element, length: int, circular: bool, warnings: set[str]) -> None:
    for ordinal, feature in enumerate(xml.iter("Feature"), 1):
        owner = feature.get("name") or f"#{ordinal}"
        raw = feature.get("directionality")
        direction = _DIRECTIONS.get(raw.strip() if raw is not None else None)
        if direction is None:
            raise ValueError(f"SnapGene packet 0x0A feature {owner!r} has unknown direction {raw!r}.")
        for segment in feature.iter("Segment"):
            if segment.get("type") != "gap":
                _checkRange(segment.get("range"), length, circular, primer=False, owner=owner)
        names: set[str] = set()
        for qualifier in feature.iter("Q"):
            rawName = qualifier.get("name")
            if rawName is not None:
                names.add(rawName)
                names.add(_XML_TAGS.sub("", rawName))
        for qualifier in feature.iter("Q"):
            rawName = qualifier.get("name")
            name = _XML_TAGS.sub("", rawName) if rawName is not None else None
            if name in (SNAPGENE_DIRECTION, SNAPGENE_STRAND_EDIT):
                # Native directionality governs a new intake. Keep a previous
                # tool's private text as source data, including on a reimport.
                alias = stem = "source_direction" if name == SNAPGENE_DIRECTION else "source_strand_edit"
                suffix = 1
                while alias in names:
                    suffix += 1
                    alias = stem + str(suffix)
                qualifier.set("name", alias)
                names.add(alias)
                warnings.add(f"SnapGene feature {owner!r}: source qualifier {name} retained as {alias}.")
        if any("html" in value.attrib and value.attrib.keys().isdisjoint(("text", "predef", "int"))
               for value in feature.iter("V")):
            warnings.add("SnapGene HTML feature qualifier values remain in the source only.")
        # Carry the association through the format reader, including mixed packet order,
        # named/gap segments, duplicate labels, and features whose type is primer_bind.
        tag = SubElement(feature, "Q", name=SNAPGENE_DIRECTION)
        SubElement(tag, "V", text=direction)


def _preparePrimers(xml: Element, length: int, circular: bool) -> None:
    minMatch = minTemp = 0
    for params in xml.iter("HybridizationParams"):
        minMatch = int(params.get("minContinuousMatchLen", "0"))
        minTemp = int(params.get("minMeltingTemperature", "0"))
    for ordinal, primer in enumerate(xml.iter("Primer"), 1):
        owner = primer.get("name") or f"#{ordinal}"
        for parent in primer.iter():
            for site in list(parent):
                if site.tag != "BindingSite":
                    continue
                annealed = site.get("annealedBases")
                temperature = site.get("meltingTemperature")
                if ((annealed is not None and len(annealed) < minMatch)
                        or (temperature is not None and int(temperature) < minTemp)):
                    parent.remove(site)
                    continue
                _checkRange(site.get("location"), length, circular, primer=True, owner=owner)


def discardEmptyQualifiers(record: SeqRecord) -> list[str]:
    """Retain the presence of INSDC flags, dropping unsupported empty value lists."""
    omitted = set()
    for feature in record.features:
        for key, values in list(feature.qualifiers.items()):
            if isinstance(values, (list, tuple)) and not values:
                if key in _PRESENCE_QUALIFIERS:
                    feature.qualifiers[key] = None
                else:
                    omitted.add(key)
                    del feature.qualifiers[key]
    return sorted(omitted)


def readSnapgeneRecord(raw: bytes) -> tuple[SeqRecord, Counter[int], list[str]]:
    """Read one framed DNA record and preserve native feature/primer direction evidence."""
    packets = []
    counts: Counter[int] = Counter()
    offset = 0
    length = 0
    circular = False
    while offset < len(raw):
        if len(raw) - offset < 5:
            raise ValueError("Invalid SnapGene file: incomplete packet header.")
        kind = raw[offset]
        start = offset + 5
        end = start + int.from_bytes(raw[offset + 1:start], "big")
        if end > len(raw):
            raise ValueError("Invalid SnapGene file: truncated packet payload.")
        counts[kind] += 1
        packets.append((kind, start, end))
        if kind == 0 and end > start:
            length, circular = end - start - 1, bool(raw[start] & 1)
        offset = end
    if counts[9] != 1 or counts[0] != 1:
        raise ValueError("Invalid SnapGene file: expected exactly one cookie and one DNA packet.")
    cookieKind, cookieStart, cookieEnd = packets[0]
    if cookieKind != 9 or cookieEnd - cookieStart < 10 or raw[cookieStart + 8:cookieStart + 10] != b"\x00\x01":
        raise ValueError("Unsupported SnapGene molecule type: this importer supports DNA only.")
    stream = BytesIO()
    # Biopython needs the sequence length while constructing an origin-wrapping
    # location. Keep the relative order of annotation packets even on files that
    # place the DNA later. The original capture remains byte-exact.
    for kind, start, end in packets:
        if kind in (9, 0):
            stream.write(memoryview(raw)[start - 5:end])
    notices = set()
    for kind, start, end in packets:
        if kind in (9, 0):
            continue
        if kind in (5, 10):
            packetLabel = "SnapGene packet 0x05" if kind == 5 else "SnapGene packet 0x0A"
            _rejectXmlDtd(raw[start:end], context=packetLabel)
            xml = fromstring(raw[start:end])
            if kind == 10:
                _prepareFeatures(xml, length, circular, notices)
            else:
                _preparePrimers(xml, length, circular)
            data = tostring(xml, encoding="utf-8")
            stream.write(pack(">BI", kind, len(data)))
            stream.write(data)
        else:
            if kind == 6:
                _rejectXmlDtd(raw[start:end], context="SnapGene packet 0x06")
            stream.write(memoryview(raw)[start - 5:end])
    stream.seek(0)
    record = SeqIO.read(stream, "snapgene")
    unresolved = set()
    for feature in record.features:
        direction, = feature.qualifiers.setdefault(SNAPGENE_DIRECTION, ["primer site"])
        if direction in ("omitted", "nondirectional", "bidirectional"):
            unresolved.add(direction)
            feature.location.strand = 0 if direction == "nondirectional" else None
        if any(not 0 <= part.start < part.end <= length for part in feature.location.parts):
            packet = "0x05 primer" if direction == "primer site" else "0x0A feature"
            owner = feature.qualifiers.get("label", [feature.type])[0]
            raise ValueError(f"SnapGene packet {packet} {owner!r} produced an invalid mapped interval "
                             f"{feature.location} on the {length}-base record.")
    warnings = sorted(notices)
    if unresolved:
        warnings.append("SnapGene features with " + ", ".join(sorted(unresolved))
                        + " direction have no unique coding strand.")
    if omitted := discardEmptyQualifiers(record):
        warnings.append("SnapGene qualifiers without parsed values were omitted: " + ", ".join(omitted) + ".")
    return record, counts, warnings


def recoverSnapgeneEvidence(raw: bytes, root: SequenceRevision) -> dict[str, SnapgeneFeatureEvidence]:
    """Match a legacy intake's ordered parsed features to directions in its verified source bytes."""
    saved = root.toSeqRecord()
    try:
        offset = 0
        while offset < len(raw):
            if len(raw) - offset < 5:
                return {}
            kind = raw[offset]
            start = offset + 5
            end = start + int.from_bytes(raw[offset + 1:start], "big")
            if end > len(raw):
                return {}
            if kind in (5, 6, 10):
                _rejectXmlDtd(raw[start:end], context=f"SnapGene packet 0x{kind:02X}")
            offset = end
        old = SeqIO.read(BytesIO(raw), "snapgene")
        corrected, _, _ = readSnapgeneRecord(raw)
    except (ValueError, UnicodeError, ExpatError, ParseError, StructError, TypeError, AttributeError,
            IndexError, OverflowError, RecursionError):
        # A historical record can have ranges rejected by the new reader. Its stored
        # bytes still round-trip and its unverified features remain inspectable.
        return {}
    if (old.seq != saved.seq or len(old.features) != len(saved.features)
            or len(old.features) != len(corrected.features)):
        return {}
    evidence = {}
    for view, stored, original, feature in zip(
        root.features, saved.features, old.features, corrected.features, strict=True,
    ):
        # Older intakes either retained unsupported empty placeholders or discarded them.
        original.qualifiers = {k: v for k, v in original.qualifiers.items() if v != [] or k in stored.qualifiers}
        if original != stored:
            return {}
        direction, = feature.qualifiers[SNAPGENE_DIRECTION]
        flags = tuple(k for k, value in feature.qualifiers.items() if k in _PRESENCE_QUALIFIERS
                      and value is None and k not in stored.qualifiers)
        evidence[view.featureId] = SnapgeneFeatureEvidence(direction, feature.location.strand, flags)
    return evidence


def normalizeSnapgeneCommentLabels(record: SeqRecord) -> bool:
    """Collapse multiline SnapGene comment fragments stored on record identifiers."""
    fragment = record.description.split(" ", 1)[0]
    words = fragment.split()
    if not words or fragment.splitlines() == [fragment]:
        return False
    changed = False
    for field in ("id", "name"):
        if getattr(record, field) == fragment:
            setattr(record, field, words[0])
            changed = True
    return changed


def _readSnapgeneBytes(sourcePath: Path, resolvedPath: Path, raw: bytes) -> SequenceImportResult:
    """Read the SnapGene record with Biopython and report fields it does not preserve."""
    try:
        with captureBioWarnings(Bio.BiopythonParserWarning) as notices:
            record, packetTypes, featureWarnings = readSnapgeneRecord(raw)
    except (ValueError, UnicodeError, ExpatError, ParseError, StructError, TypeError, AttributeError,
            IndexError, OverflowError, RecursionError) as error:
        raise ValueError(f"Invalid or unsupported SnapGene file: {error}") from error
    if normalizeSnapgeneCommentLabels(record):
        featureWarnings.append("SnapGene generated a single-line label from the multiline comments.")
    generatedLabels = []
    filenameStem = sourcePath.stem
    for field in ("id", "name", "description"):
        value = getattr(record, field)
        if not value.strip() or value.startswith("<unknown"):
            fallback = "Untitled_sequence" if field == "id" else "Untitled sequence"
            setattr(record, field, filenameStem if filenameStem.strip() else fallback)
            generatedLabels.append(field)
    source = SourceArtifact.fromCapture(sourcePath.name, raw)
    revision = SequenceRevision.fromSeqRecord(
        record, moleculeType="DNA", sourceArtifactId=source.artifactId,
        sourceOrdinal=1, sourcePath=resolvedPath, sourceFormat="snapgene",
    )
    warnings = [
        "SnapGene import preserves the sequence, topology and annotations exposed by Biopython; "
        "it is not a lossless SnapGene round trip. Keep the original .dna file.",
        "SnapGene history, colors/display settings, full primer oligos and thermal settings "
        "are not represented by this importer. Primer-binding annotations are not primer records.",
        "Biopython may normalize annotation text, omit feature gap segments, and filter primer-binding sites according to "
        "the stored hybridization settings. Imported translations are annotations, not recalculated results.",
        "Single/duplex strand state and terminal chemistry remain unknown.",
    ]
    if generatedLabels:
        labelSource = "filename-based" if filenameStem.strip() else "default"
        warnings.append(f"Generated {labelSource} SnapGene labels: {', '.join(generatedLabels)}.")
    warnings.extend(str(notice.message) for notice in notices)
    warnings.extend(featureWarnings)
    if any(revision.hasUnverifiedFeatureTraversal(feature) for feature in revision.features):
        warnings.append(
            "Reverse-strand compound features at the circular origin retain Biopython's "
            "part order; verify whole-feature biological extraction before downstream use."
        )
    unknown = sorted(set(packetTypes) - _SNAPGENE_PARSED_PACKETS)
    if unknown:
        summary = ", ".join(f"0x{kind:02X} ({packetTypes[kind]})" for kind in unknown)
        warnings.append(f"Unhandled SnapGene packet types/counts: {summary}. Contents remain in the source file.")
    if sourcePath.suffix.lower() not in SNAPGENE_EXTENSIONS:
        warnings.append("SnapGene content was read from a nonstandard filename extension.")
    return SequenceImportResult(
        (revision,), source, resolvedPath, tuple(warnings), Bio.__version__, "snapgene", raw,
        sourcePath, "declared",
    )


def readSnapgeneRecord1(sourcePath: Path, resolvedPath: Path, raw: bytes) -> SequenceImportResult:
    """Parse captured SnapGene bytes and prefix errors as SnapGene record 1."""
    try:
        return _readSnapgeneBytes(sourcePath, resolvedPath, raw)
    except ValueError as error:
        raise ValueError(f"SnapGene record 1: {error}") from error


def readSnapgene(path: str | Path, *, maxBytes: int = MAX_FILE_BYTES) -> SequenceImportResult:
    """Read supported SnapGene DNA content without modifying or converting the source.

    Args:
        path: Binary SnapGene file; content is validated by Biopython.

    Returns:
        One annotated DNA snapshot, source checksum and explicit fidelity warnings.

    Raises:
        OSError: The source cannot be read.
        ValueError: The source is malformed or contains unsupported record values.
    """
    return _readSnapgeneBytes(*captureSourcePaths(path, maxBytes))
