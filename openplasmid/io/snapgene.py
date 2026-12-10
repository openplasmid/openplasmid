"""Validate native SnapGene annotation packets before Biopython normalizes their coordinates."""

from collections import Counter
from datetime import datetime, timezone
from io import BytesIO
from pathlib import Path
import re
from struct import error as StructError, pack
from xml.etree.ElementTree import Element, ParseError, SubElement, fromstring, tostring
from xml.parsers.expat import ExpatError, ParserCreate
from xml.sax.saxutils import escape as xmlEscape, quoteattr

import Bio
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.chromatogram import ChromatogramTrace
from openplasmid.domain.features import (
    SNAPGENE_DIRECTION,
    SNAPGENE_STRAND_EDIT,
    SnapgeneFeatureEvidence,
    isFeatureColor,
)
from openplasmid.domain.provenance import SourceArtifact
from openplasmid.domain.sequence import (
    ANNOTATION_TRAVERSAL_QUALIFIER,
    VALIDATED_ANNOTATION_TRAVERSAL,
    SequenceRevision,
)
from openplasmid.io.abif import ABIF_MAGIC, readAbifView
from openplasmid.operations.conversion import reverseComplementBases
from openplasmid.io.atomic_io import (
    MAX_FILE_BYTES,
    SNAPGENE_EXTENSIONS,
    SequenceImportResult,
    captureBioWarnings,
    captureSourcePaths,
    checkCaptureSize,
)


_SNAPGENE_PARSED_PACKETS = frozenset((0x00, 0x05, 0x06, 0x09, 0x0A))
_TRACE_CONTAINER = 0x10
_TRACE_PACKET = 0x12
_TRACE_PACKETS = frozenset((_TRACE_CONTAINER, _TRACE_PACKET))
_NON_TRACE_PACKETS = _SNAPGENE_PARSED_PACKETS | frozenset((0x01, 0x07, 0x08, 0x0B, 0x0E, 0x11, 0x13, 0x14))
_ZTR_SIGNATURE = b"\xaeZTR\r\n\x1a\n"
_MAX_PACKET_COUNT = 65_536
_MAX_TRACE_CANDIDATES = 64
_MAX_EMBEDDED_TRACE_BYTES = MAX_FILE_BYTES
_MAX_SNAPGENE_XML_BYTES = 16 * 1024 * 1024
_MAX_SNAPGENE_XML_ELEMENTS = 200_000
_MAX_SNAPGENE_XML_DEPTH = 32
_TRACE_SOURCE_HELP = "Open the corresponding ABIF (.ab1) file to inspect the measured trace."


_DIRECTIONS = {None: "omitted", "0": "nondirectional", "1": "forward", "2": "reverse", "3": "bidirectional"}
_PRESENCE_QUALIFIERS = frozenset(("pseudo", "ribosomal_slippage", "trans_splicing", "partial",
                              "germline", "rearranged", "transgenic", "environmental_sample",
                              "metagenomic", "focus", "proviral", "virion", "macronuclear",
                              # Even malformed exceptions/pseudogenes exclude a complete-CDS claim.
                              "exception", "pseudogene", "transl_except"))
_RANGE = re.compile(r"([0-9]+)-([0-9]+)")
_XML_TAGS = re.compile(r"<[^>]+>")
_QUALIFIER_VALUE_ATTRIBUTES = frozenset(("text", "predef", "int"))


def _rejectXmlDtd(payload: bytes, *, context: str) -> None:
    """Reject XML DOCTYPE/entities, excessive size/depth/element counts, and nested features or primers."""
    if len(payload) > _MAX_SNAPGENE_XML_BYTES:
        raise ValueError(f"{context} exceeds the {_MAX_SNAPGENE_XML_BYTES // (1024 * 1024)} MiB XML limit.")

    elementCount = 0
    depth = 0
    inFeature = 0
    inPrimer = 0

    def forbid(*_args: object) -> None:
        raise ValueError(f"{context} cannot contain XML DOCTYPE or entity declarations.")

    def onStart(name: str, _attrs: dict[str, str]) -> None:
        nonlocal elementCount, depth, inFeature, inPrimer
        elementCount += 1
        depth += 1
        if elementCount > _MAX_SNAPGENE_XML_ELEMENTS:
            raise ValueError(f"{context} exceeds the {_MAX_SNAPGENE_XML_ELEMENTS:,}-element XML limit.")
        if depth > _MAX_SNAPGENE_XML_DEPTH:
            raise ValueError(f"{context} exceeds the {_MAX_SNAPGENE_XML_DEPTH}-level XML nesting limit.")
        if name == "Feature":
            if inFeature > 0:
                raise ValueError(f"{context} cannot contain nested Feature elements.")
            inFeature += 1
        elif name == "Primer":
            if inPrimer > 0:
                raise ValueError(f"{context} cannot contain nested Primer elements.")
            inPrimer += 1

    def onEnd(name: str) -> None:
        nonlocal depth, inFeature, inPrimer
        if name == "Feature" and inFeature > 0:
            inFeature -= 1
        elif name == "Primer" and inPrimer > 0:
            inPrimer -= 1
        depth = max(0, depth - 1)

    parser = ParserCreate()
    parser.StartDoctypeDeclHandler = forbid
    parser.EntityDeclHandler = forbid
    parser.UnparsedEntityDeclHandler = forbid
    parser.StartElementHandler = onStart
    parser.EndElementHandler = onEnd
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


def _unusedQualifierName(stem: str, used: set[str]) -> str:
    alias = stem
    suffix = 1
    while alias in used:
        suffix += 1
        alias = stem + str(suffix)
    return alias


def _mergeFeatureQualifiers(feature: Element, owner: str, warnings: set[str]) -> None:
    """Combine supported values before Biopython's one-entry-per-name normalization."""
    parents = {child: parent for parent in feature.iter() for child in parent}
    entries: dict[str, Element] = {}
    for qualifier in list(feature.iter("Q")):
        raw = qualifier.get("name")
        if raw is None:
            raise ValueError(f"SnapGene feature {owner!r} has a qualifier without a name.")
        name = _XML_TAGS.sub("", raw)
        values = list(qualifier.iter("V"))
        if any(child is not qualifier for child in qualifier.iter("Q")):
            raise ValueError(f"SnapGene feature {owner!r} qualifier {name!r} has a nested qualifier.")
        for value in values:
            attrs = _QUALIFIER_VALUE_ATTRIBUTES.intersection(value.attrib)
            if len(attrs) != 1 or "html" in value.attrib:
                kind = "HTML " if "html" in value.attrib else ""
                warnings.add(
                    f"SnapGene feature {owner!r} qualifier {name!r} has unsupported {kind}value "
                    "attributes. They remain in the source file.",
                )
        first = entries.setdefault(name, qualifier)
        if first is not qualifier:
            if not values or next(first.iter("V"), None) is None:
                warnings.add(
                    f"SnapGene feature {owner!r} qualifier {name!r} has repeated entries without values. "
                    "The source file retains those entries.",
                )
            first.extend(values)
            parents[qualifier].remove(qualifier)

    if {"name", "label"} <= entries.keys() and (nativeName := feature.get("name")):
        # The reader can replace an explicit name qualifier with the XML
        # feature name when an explicit label also exists.
        alias = _unusedQualifierName("source_feature_name", set(entries))
        del feature.attrib["name"]
        SubElement(SubElement(feature, "Q", name=alias), "V", text=nativeName)
        warnings.add(f"SnapGene feature {owner!r} retains its native feature name as {alias}.")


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
                stem = "source_direction" if name == SNAPGENE_DIRECTION else "source_strand_edit"
                alias = _unusedQualifierName(stem, names)
                qualifier.set("name", alias)
                names.add(alias)
                warnings.add(f"SnapGene feature {owner!r} source qualifier {name} retained as {alias}.")
        _mergeFeatureQualifiers(feature, owner, warnings)
        # Carry the association through the format reader, including mixed packet order,
        # named/gap segments, duplicate labels, and features whose type is primer_bind.
        tag = SubElement(feature, "Q", name=SNAPGENE_DIRECTION)
        SubElement(tag, "V", text=direction)


def _preparePrimers(xml: Element, length: int, circular: bool, warnings: set[str]) -> None:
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
                direction = site.get("boundStrand")
                if direction is not None:
                    try:
                        knownDirection = int(_XML_TAGS.sub("", direction)) in (0, 1)
                    except ValueError:
                        knownDirection = False
                    if not knownDirection:
                        warnings.add(
                            f"SnapGene primer {owner!r} binding site {site.get('location')!r} uses "
                            f"unsupported boundStrand {direction!r}. The site remains in the source file.",
                        )
                        parent.remove(site)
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


def _packetRanges(raw: bytes, start: int, end: int) -> list[tuple[int, int, int]]:
    """Validate packet framing and keep payload bounds without copying any data."""
    packets = []
    offset = start
    while offset < end:
        if len(packets) == _MAX_PACKET_COUNT:
            raise ValueError("Invalid SnapGene file: packet count exceeds its limit.")
        if end - offset < 5:
            raise ValueError("Invalid SnapGene file: incomplete packet header.")
        kind = raw[offset]
        payloadStart = offset + 5
        payloadEnd = payloadStart + int.from_bytes(raw[offset + 1:payloadStart], "big")
        if payloadEnd > end:
            raise ValueError("Invalid SnapGene file: truncated packet payload.")
        packets.append((kind, payloadStart, payloadEnd))
        offset = payloadEnd
    return packets


def _traceRegions(raw: bytes, kind: int, start: int, end: int) -> list[tuple[int, int, int]]:
    if kind == _TRACE_CONTAINER and end - start > 4 and not raw.startswith(ABIF_MAGIC, start, end):
        # Trace containers use four orientation bytes and nested SnapGene packets.
        # Inspect only the trace portion so metadata cannot be mistaken for a trace.
        try:
            nested = _packetRanges(raw, start + 4, end)
        except ValueError:
            nested = []
        if traces := [packet for packet in nested if packet[0] == _TRACE_PACKET]:
            return traces
    return [(kind, start, end)]


def _inspectSnapgeneTraces(
    raw: bytes, packets: list[tuple[int, int, int]],
) -> tuple[tuple[ChromatogramTrace, ...], list[str]]:
    traces = []
    warnings = []
    size = 0
    attempts = 0
    tracePackets = 0
    view = memoryview(raw)
    for kind, start, end in packets:
        if kind in _NON_TRACE_PACKETS:
            continue
        for traceKind, traceStart, traceEnd in _traceRegions(raw, kind, start, end):
            label = f"SnapGene trace packet 0x{traceKind:02X}"
            offset = raw.find(ABIF_MAGIC, traceStart, traceEnd)
            if offset < 0 and traceKind not in _TRACE_PACKETS:
                continue
            tracePackets += 1
            if tracePackets > _MAX_TRACE_CANDIDATES:
                warnings.append("SnapGene embedded trace packet count exceeds the inspection limit.")
                return tuple(traces), warnings
            if raw.startswith(_ZTR_SIGNATURE, traceStart, traceEnd):
                warnings.append(f"{label} uses unsupported ZTR encoding. {_TRACE_SOURCE_HELP}")
                continue
            firstError = None
            while offset >= 0:
                attempts += 1
                if attempts > _MAX_TRACE_CANDIDATES:
                    warnings.append("SnapGene embedded ABIF candidate count exceeds the inspection limit.")
                    return tuple(traces), warnings
                try:
                    trace = readAbifView(view[offset:traceEnd])
                except ValueError as error:
                    if firstError is None:
                        firstError = str(error)
                    offset = raw.find(ABIF_MAGIC, offset + len(ABIF_MAGIC), traceEnd)
                    continue
                size += 16 * trace.scanCount + 40 * len(trace.sequence)
                if size > _MAX_EMBEDDED_TRACE_BYTES:
                    warnings.append("SnapGene embedded traces exceed the combined decoded size limit.")
                    return tuple(traces), warnings
                firstError = None
                traces.append(trace)
                warnings.extend(f"SnapGene trace {len(traces)}: {notice}" for notice in trace.warnings)
                break
            if firstError is not None:
                warnings.append(f"{label} contains an unreadable ABIF candidate: {firstError} {_TRACE_SOURCE_HELP}")
            elif offset < 0:
                warnings.append(f"{label} uses an unsupported trace encoding. {_TRACE_SOURCE_HELP}")
    return tuple(traces), warnings


def inspectSnapgeneTraces(raw: bytes) -> tuple[ChromatogramTrace, ...]:
    """Inspect ABIF payloads bounded by SnapGene packet framing in file order.

    The DNA importer exposes reports for unreadable candidates and unsupported
    trace encodings in its normal import warnings.
    """
    checkCaptureSize(len(raw), MAX_FILE_BYTES)
    packets = _packetRanges(raw, 0, len(raw))
    if not packets or packets[0][0] != 9 or not raw.startswith(b"SnapGene", packets[0][1], packets[0][2]):
        raise ValueError("Expected a SnapGene cookie before inspecting embedded traces.")
    traces, _ = _inspectSnapgeneTraces(raw, packets)
    return traces


def readSnapgeneRecord(raw: bytes) -> tuple[SeqRecord, Counter[int], list[str]]:
    """Read one framed DNA record and preserve native feature/primer direction evidence."""
    return _readSnapgeneRecord(raw, _packetRanges(raw, 0, len(raw)))


def _readSnapgeneRecord(
    raw: bytes, packets: list[tuple[int, int, int]],
) -> tuple[SeqRecord, Counter[int], list[str]]:
    counts = Counter(kind for kind, _, _ in packets)
    if counts[9] != 1 or counts[0] != 1:
        raise ValueError("Invalid SnapGene file: expected exactly one cookie and one DNA packet.")
    cookieKind, cookieStart, cookieEnd = packets[0]
    if cookieKind != 9 or cookieEnd - cookieStart < 10 or raw[cookieStart + 8:cookieStart + 10] != b"\x00\x01":
        raise ValueError("Unsupported SnapGene molecule type: this importer supports DNA only.")
    dnaStart, dnaEnd = next((start, end) for kind, start, end in packets if kind == 0)
    length = max(0, dnaEnd - dnaStart - 1)
    circular = dnaStart < dnaEnd and bool(raw[dnaStart] & 1)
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
                _preparePrimers(xml, length, circular, notices)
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
        for kind, start, end in _packetRanges(raw, 0, len(raw)):
            if kind in (5, 6, 10):
                _rejectXmlDtd(raw[start:end], context=f"SnapGene packet 0x{kind:02X}")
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
        packets = _packetRanges(raw, 0, len(raw))
        with captureBioWarnings(Bio.BiopythonParserWarning) as notices:
            record, packetTypes, featureWarnings = _readSnapgeneRecord(raw, packets)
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
    traces, traceWarnings = _inspectSnapgeneTraces(raw, packets)
    warnings.extend(traceWarnings)
    if any(revision.hasUnverifiedFeatureTraversal(feature) for feature in revision.features):
        warnings.append(
            "Reverse-strand compound features at the circular origin retain Biopython's "
            "part order; verify whole-feature biological extraction before downstream use."
        )
    unknown = sorted(set(packetTypes) - _SNAPGENE_PARSED_PACKETS - _TRACE_PACKETS)
    if unknown:
        summary = ", ".join(f"0x{kind:02X} ({packetTypes[kind]})" for kind in unknown)
        warnings.append(f"Unhandled SnapGene packet types/counts: {summary}. Contents remain in the source file.")
    if sourcePath.suffix.lower() not in SNAPGENE_EXTENSIONS:
        warnings.append("SnapGene content was read from a nonstandard filename extension.")
    return SequenceImportResult(
        (revision,), source, resolvedPath, tuple(warnings), Bio.__version__, "snapgene", raw,
        sourcePath, "declared", traces=traces,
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


def _tlvPacket(kind: int, payload: bytes) -> bytes:
    return pack(">BI", kind, len(payload)) + payload


def _isXml10Char(ch: str) -> bool:
    code = ord(ch)
    return (
        code in (0x09, 0x0A, 0x0D)
        or (0x20 <= code <= 0xD7FF)
        or (0xE000 <= code <= 0xFFFD)
        or (0x10000 <= code <= 0x10FFFF)
    )


def _xmlSafe(text: str) -> str:
    return "".join(ch for ch in text if _isXml10Char(ch))


def _isBiologicalReverseOriginWrapPrimer(
    revision: SequenceRevision,
    feat,
    validParts: list,
    seqLen: int,
) -> bool:
    """Route verified circular reverse origin-wrapping primers to packet 0x0A so part order survives roundtrip."""
    if feat.type != "primer_bind" or revision.topology != "circular" or len(validParts) != 2:
        return False
    strand = feat.strand if feat.strand in (1, -1) else (validParts[0].strand or 1)
    if strand != -1 or revision.hasUnverifiedFeatureTraversal(feat):
        return False
    first, second = validParts[0], validParts[1]
    return bool(
        first.start == 0
        and first.end is not None
        and first.end > 0
        and second.end == seqLen
        and second.start is not None
        and second.start > 0
    )


def _representableFeatureParts(feat, rawFeat, seqLen: int) -> tuple[list, bool, bool]:
    """Return (representable FeatureParts, hadFuzzyBounds, hadOmittedParts)."""
    rawLocation = rawFeat.location
    if rawLocation is None:
        return [], False, True
    rawParts = list(rawLocation.parts)
    if len(rawParts) != len(feat.parts):
        return [], False, True
    validParts: list = []
    hadFuzzy = False
    hadOmitted = False
    for part, rawPart in zip(feat.parts, rawParts, strict=True):
        if (
            rawPart.ref is None
            and rawPart.ref_db is None
            and part.start is not None
            and part.end is not None
            and 0 <= part.start < part.end <= seqLen
        ):
            validParts.append(part)
            if not part.isSelectable:
                hadFuzzy = True
        else:
            hadOmitted = True
    return validParts, hadFuzzy, hadOmitted


def _encodeSnapgeneFeaturesXml(
    revision: SequenceRevision,
    sourceRecord: SeqRecord,
    fuzzyLabels: list[str],
    omittedLabels: list[str],
) -> bytes:
    seqLen = len(revision.sequence)
    circular = revision.topology == "circular"
    featureNodes: list[str] = []
    for feat, rawFeat in zip(revision.features, sourceRecord.features, strict=True):
        displayName = _xmlSafe(feat.displayLabel or feat.type or "feature") or "feature"
        validParts, hadFuzzy, hadOmitted = _representableFeatureParts(feat, rawFeat, seqLen)
        if feat.type == "primer_bind" and not _isBiologicalReverseOriginWrapPrimer(
            revision, feat, validParts, seqLen,
        ):
            continue
        if not validParts:
            if hadOmitted:
                omittedLabels.append(displayName)
            continue
        if hadFuzzy:
            fuzzyLabels.append(displayName)
        if hadOmitted:
            omittedLabels.append(displayName)
        strand = feat.strand if feat.strand in (1, -1) else (validParts[0].strand or 0)
        directionality = "1" if strand == 1 else ("2" if strand == -1 else "0")
        orderedParts = list(reversed(validParts)) if (strand == -1 and len(validParts) > 1) else validParts

        rawQualMap = dict(rawFeat.qualifiers)
        color = feat.color if isFeatureColor(feat.color) else "#3b82f6"
        if not isFeatureColor(feat.color):
            for key in ("ApEinfo_fwdcolor", "ApEinfo_revcolor"):
                rawVals = rawQualMap.get(key)
                vals = rawVals if isinstance(rawVals, (list, tuple)) else ([rawVals] if rawVals is not None else ())
                if vals and isinstance(vals[0], str) and isFeatureColor(vals[0].strip()):
                    color = vals[0].strip()
                    break

        segXml: list[str] = []
        for part in orderedParts:
            assert part.start is not None and part.end is not None
            rng = f"1-{seqLen}" if (part.start == 0 and part.end == seqLen) else f"{part.start + 1}-{part.end}"
            nameAttr = f" name={quoteattr(_xmlSafe(part.partName))}" if getattr(part, "partName", None) else ""
            segXml.append(
                f'<Segment range={quoteattr(rng)} color={quoteattr(color)} type="standard"{nameAttr}/>'
            )

        if (
            circular
            and strand == -1
            and len(validParts) > 1
            and any(part.start == 0 for part in validParts)
            and any(part.end == seqLen for part in validParts)
            and not revision.hasUnverifiedFeatureTraversal(feat)
        ):
            prior = rawQualMap.get(ANNOTATION_TRAVERSAL_QUALIFIER)
            priorVals = list(prior) if isinstance(prior, (list, tuple)) else ([prior] if prior is not None else [])
            if VALIDATED_ANNOTATION_TRAVERSAL not in priorVals:
                priorVals.append(VALIDATED_ANNOTATION_TRAVERSAL)
            rawQualMap[ANNOTATION_TRAVERSAL_QUALIFIER] = priorVals

        qualXml: list[str] = []
        emittedKeys: set[str] = set()
        for qKey, rawVal in rawQualMap.items():
            if qKey in ("parts", "snapgene_strand", SNAPGENE_DIRECTION, SNAPGENE_STRAND_EDIT):
                continue
            cleanKey = _xmlSafe(qKey).strip()
            if not cleanKey:
                continue
            qVals = rawVal if isinstance(rawVal, (list, tuple)) else ([rawVal] if rawVal is not None else [])
            if cleanKey == "label" and qVals and qVals[0] == displayName:
                continue
            valsXml: list[str] = []
            for v in qVals:
                if type(v) is int:
                    valsXml.append(f'<V int="{v}"/>')
                elif isinstance(v, str):
                    cleanVal = " ".join(_xmlSafe(v).splitlines()).strip()
                    if cleanVal:
                        valsXml.append(f'<V text={quoteattr(cleanVal)}/>')
            if valsXml:
                qualXml.append(f'<Q name={quoteattr(cleanKey)}>{"".join(valsXml)}</Q>')
                emittedKeys.add(cleanKey)
            elif cleanKey in feat.presenceOnlyQualifiers and cleanKey in _PRESENCE_QUALIFIERS:
                qualXml.append(f'<Q name={quoteattr(cleanKey)}/>')
                emittedKeys.add(cleanKey)
        if hadFuzzy and "partial" not in emittedKeys:
            qualXml.append('<Q name="partial"/>')

        featType = _xmlSafe(feat.type or "misc_feature").strip() or "misc_feature"
        featXml = (
            f'<Feature name={quoteattr(displayName)} type={quoteattr(featType)} '
            f'directionality={quoteattr(directionality)}>{"".join(segXml)}{"".join(qualXml)}</Feature>'
        )
        featureNodes.append(featXml)
    return f"<Features>{''.join(featureNodes)}</Features>".encode("utf-8")


def _primerSiteFootprint(
    seq: str,
    validParts: list,
    strand: int,
    *,
    circular: bool,
) -> list[tuple[str, str]]:
    """Convert feature parts into SnapGene 0-based inclusive primer BindingSite (location, 5'->3' oligo) pairs."""
    seqLen = len(seq)
    if circular and len(validParts) == 2:
        first, second = validParts[0], validParts[1]
        if first.end == seqLen and second.start == 0 and first.start > 0 and second.end > 0:
            topBases = seq[first.start:] + seq[:second.end]
            oligo = reverseComplementBases(topBases, "DNA") if strand == -1 else topBases
            return [(f"{first.start}-{second.end - 1}", oligo)]
        if second.end == seqLen and first.start == 0 and second.start > 0 and first.end > 0:
            topBases = seq[second.start:] + seq[:first.end]
            oligo = reverseComplementBases(topBases, "DNA") if strand == -1 else topBases
            return [(f"{second.start}-{first.end - 1}", oligo)]
    sites: list[tuple[str, str]] = []
    for part in validParts:
        assert part.start is not None and part.end is not None
        if part.start < part.end:
            loc = f"{part.start}-{part.end - 1}"
            topBases = seq[part.start : part.end]
        else:
            loc = f"{part.start}-{max(0, part.end - 1)}"
            topBases = seq[part.start:] + seq[: part.end]
        if not topBases and seqLen:
            topBases = seq[:1]
        oligo = reverseComplementBases(topBases, "DNA") if strand == -1 else topBases
        sites.append((loc, oligo))
    return sites


def _encodeSnapgenePrimersXml(
    revision: SequenceRevision,
    sourceRecord: SeqRecord,
    omittedLabels: list[str],
) -> bytes | None:
    primerNodes: list[str] = []
    seq = revision.sequence
    seqLen = len(seq)
    circular = revision.topology == "circular"
    for feat, rawFeat in zip(revision.features, sourceRecord.features, strict=True):
        if feat.type != "primer_bind":
            continue
        name = _xmlSafe(feat.displayLabel or "primer").strip() or "primer"
        validParts, _hadFuzzy, hadOmitted = _representableFeatureParts(feat, rawFeat, seqLen)
        if _isBiologicalReverseOriginWrapPrimer(revision, feat, validParts, seqLen):
            continue
        if not validParts:
            if hadOmitted:
                omittedLabels.append(name)
            continue
        if hadOmitted:
            omittedLabels.append(name)
        strand = feat.strand if feat.strand in (1, -1) else (validParts[0].strand or 1)
        boundStrand = "1" if strand == -1 else "0"
        footprints = _primerSiteFootprint(seq, validParts, strand, circular=circular)
        sitesXml = [
            f'<BindingSite location={quoteattr(loc)} boundStrand={quoteattr(boundStrand)} '
            f'annealedBases={quoteattr(oligo)} meltingTemperature="55" simplified="0"/>'
            for loc, oligo in footprints
        ]
        primerSeq = footprints[0][1] if len(footprints) == 1 else "".join(oligo for _, oligo in footprints)
        primerNodes.append(
            f'<Primer name={quoteattr(name)} sequence={quoteattr(primerSeq)}>'
            f'{"".join(sitesXml)}</Primer>'
        )
    if not primerNodes:
        return None
    xml = (
        '<Primers><HybridizationParams minContinuousMatchLen="1" minMeltingTemperature="0"/>'
        f'{"".join(primerNodes)}</Primers>'
    )
    return xml.encode("utf-8")


def _encodeSnapgeneNotesXml(revision: SequenceRevision) -> bytes:
    today = datetime.now(timezone.utc).strftime("%Y.%m.%d")
    cleanName = " ".join(_xmlSafe(revision.name or "Construct").split()) or "Construct"
    accToken = cleanName.split(" ", 1)[0][:32]
    desc = " ".join(_xmlSafe(revision.description or "").split())
    if desc and not desc.startswith(accToken):
        comments = f"{accToken} {desc}"
    else:
        comments = desc or cleanName
    xml = (
        "<Notes>"
        "<Type>Synthetic</Type>"
        f"<AccessionNumber>{xmlEscape(accToken)}</AccessionNumber>"
        f"<LastModified>{xmlEscape(today)}</LastModified>"
        f"<Comments>{xmlEscape(comments)}</Comments>"
        "</Notes>"
    )
    return xml.encode("utf-8")


def _buildSnapgeneExportPayload(revision: SequenceRevision) -> tuple[bytes, tuple[str, ...]]:
    if revision.moleculeType != "DNA":
        raise ValueError("SnapGene export requires a defined DNA revision.")
    if not revision.sequence:
        raise ValueError("SnapGene export requires a non-empty DNA sequence.")
    seqBytes = revision.sequence.encode("ascii")
    cookie = pack(">8sHHH", b"SnapGene", 1, 14, 15)
    dnaFlags = 0x03 if revision.topology == "circular" else 0x02
    dnaPayload = bytes((dnaFlags,)) + seqBytes
    sourceRecord = revision.toSeqRecord(preserveTraversalEvidence=True)
    fuzzyLabels: list[str] = []
    omittedLabels: list[str] = []
    chunks = [
        _tlvPacket(0x09, cookie),
        _tlvPacket(0x00, dnaPayload),
        _tlvPacket(0x0A, _encodeSnapgeneFeaturesXml(revision, sourceRecord, fuzzyLabels, omittedLabels)),
    ]
    primersXml = _encodeSnapgenePrimersXml(revision, sourceRecord, omittedLabels)
    if primersXml is not None:
        chunks.append(_tlvPacket(0x05, primersXml))
    chunks.append(_tlvPacket(0x06, _encodeSnapgeneNotesXml(revision)))
    warnings = [
        "SnapGene export preserves DNA sequence, topology, annotated features, and primer binding sites; "
        "OpenPlasmid project history and view settings are omitted.",
    ]
    if revision.topology is None:
        warnings.append("SnapGene requires explicit linear or circular DNA topology; undeclared topology was exported as linear.")
    if fuzzyLabels:
        warnings.append(
            "SnapGene cannot encode fuzzy INSDC endpoint markers (< or >); exported spanned coordinates for: "
            + ", ".join(dict.fromkeys(fuzzyLabels))
            + "."
        )
    if omittedLabels:
        warnings.append(
            "SnapGene omitted unrepresentable zero-width, unknown, or remote feature coordinates for: "
            + ", ".join(dict.fromkeys(omittedLabels))
            + "."
        )
    return b"".join(chunks), tuple(warnings)


def writeSnapgeneBytes(revision: SequenceRevision) -> bytes:
    """Serialize a DNA SequenceRevision into native binary SnapGene (.dna) bytes."""
    payload, _warnings = _buildSnapgeneExportPayload(revision)
    return payload


def writeSnapgeneRecord(handle, revision: SequenceRevision) -> tuple[str | None, tuple[str, ...]]:
    """Write native SnapGene binary bytes to an open binary file handle."""
    payload, warnings = _buildSnapgeneExportPayload(revision)
    handle.write(payload)
    return revision.name or None, warnings
