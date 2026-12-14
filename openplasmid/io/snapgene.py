"""Validate native SnapGene annotation packets before Biopython normalizes their coordinates."""

from collections import Counter
from collections.abc import Iterable
from dataclasses import replace
from datetime import datetime, timezone
import html
from io import BytesIO
import lzma
import math
from pathlib import Path
import re
from struct import error as StructError, pack, unpack_from
from xml.etree.ElementTree import Element, ParseError, SubElement, fromstring, tostring
from xml.parsers.expat import ExpatError, ParserCreate
from xml.sax.saxutils import escape as xmlEscape, quoteattr
import zlib

import Bio
from Bio import SeqIO
from Bio.SeqFeature import CompoundLocation, Reference
from Bio.SeqRecord import SeqRecord

from openplasmid.domain.chromatogram import ChromatogramTrace
from openplasmid.domain.features import (
    FEATURE_COLOR_QUALIFIER,
    SNAPGENE_DIRECTION,
    SNAPGENE_STRAND_EDIT,
    SnapgeneFeatureEvidence,
    isFeatureColor,
)
from openplasmid.domain.geometry import (
    DuplexGeometry,
    FivePrimeChemistry,
    FragmentSpan,
    endForSpans,
)
from openplasmid.domain.primers import IUPAC_DNA_BASES, PrimerEntry
from openplasmid.domain.provenance import SourceArtifact
from openplasmid.domain.sequence import (
    ANNOTATION_TRAVERSAL_QUALIFIER,
    VALIDATED_ANNOTATION_TRAVERSAL,
    MethylationState,
    SequenceRevision,
)
from openplasmid.io.abif import ABIF_MAGIC, readAbifView
from openplasmid.operations.conversion import reverseComplementBases
from openplasmid.operations.primer_structures import estimatePrimerMelting
from openplasmid.io.atomic_io import (
    MAX_FILE_BYTES,
    SNAPGENE_EXTENSIONS,
    SequenceImportResult,
    captureBioWarnings,
    captureSourcePaths,
    checkCaptureSize,
)


_SNAPGENE_PARSED_PACKETS = frozenset((0x00, 0x01, 0x05, 0x06, 0x07, 0x08, 0x09, 0x0A))
_TRACE_CONTAINER = 0x10
_TRACE_PACKET = 0x12
_TRACE_PACKETS = frozenset((_TRACE_CONTAINER, _TRACE_PACKET))
_NON_TRACE_PACKETS = _SNAPGENE_PARSED_PACKETS | frozenset((0x0B, 0x0E, 0x11, 0x13, 0x14))
_PACKET_01_LIMIT_ERROR = "SnapGene packet 0x01 decompressed payload exceeds the source-file limit."
_TWO_BIT_BASES = b"GATC"
_TWO_BIT_QUAD_TABLE = tuple(
    bytes((
        _TWO_BIT_BASES[(byte >> 6) & 3],
        _TWO_BIT_BASES[(byte >> 4) & 3],
        _TWO_BIT_BASES[(byte >> 2) & 3],
        _TWO_BIT_BASES[byte & 3],
    ))
    for byte in range(256)
)
_ZTR_SIGNATURE = b"\xaeZTR\r\n\x1a\n"
_XZ_MAGIC = b"\xfd7zXZ\x00"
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
_SNAPGENE_HTML_TAG = re.compile(
    r"</?(?:b|i|u|s|sub|sup|br|p|div|span|font|html|body|a)(?:(?=[\s/>])[^<>]*)?>",
    re.IGNORECASE,
)
_QUALIFIER_VALUE_ATTRIBUTES = frozenset(("text", "predef", "int"))
_SHORT_HEX_COLOR = re.compile(r"#[A-Fa-f0-9]{3}")


def _normalizeSnapgeneHexColor(raw: str | None) -> str | None:
    """Normalize #RGB or #RRGGBB strings and validate strictly against SVG XSS via isFeatureColor."""
    if not isinstance(raw, str):
        return None
    cleaned = raw.strip()
    if _SHORT_HEX_COLOR.fullmatch(cleaned):
        cleaned = "#" + "".join(ch * 2 for ch in cleaned[1:])
    return cleaned if isFeatureColor(cleaned) else None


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


def _chooseAngleBracketTokens(xmlPayloads: Iterable[bytes]) -> tuple[str, str]:
    """Return private shielding tokens absent from all raw and unescaped XML packet texts."""
    payloadTexts = tuple(
        html.unescape(payload.decode("utf-8", errors="surrogateescape"))
        for payload in xmlPayloads
    )
    counter = 0
    while True:
        suffix = f"_{counter}" if counter else ""
        leftToken = f"[[OP_LT{suffix}]]"
        rightToken = f"[[OP_GT{suffix}]]"
        if not any(leftToken in text or rightToken in text for text in payloadTexts):
            return leftToken, rightToken
        counter += 1


def _shieldLiteralAngleBrackets(text: str, leftToken: str, rightToken: str) -> str:
    """Shield literal < and > outside SnapGene HTML formatting tags before Biopython strips tags."""
    if "<" not in text and ">" not in text:
        return text
    parts: list[str] = []
    pos = 0
    for match in _SNAPGENE_HTML_TAG.finditer(text):
        if match.start() > pos:
            parts.append(text[pos:match.start()].replace("<", leftToken).replace(">", rightToken))
        parts.append(match.group(0))
        pos = match.end()
    if pos < len(text):
        parts.append(text[pos:].replace("<", leftToken).replace(">", rightToken))
    return "".join(parts)


def _restoreAngleBracketText(text: str, leftToken: str, rightToken: str) -> str:
    return text.replace(leftToken, "<").replace(rightToken, ">")


def _restoreLiteralAngleBrackets(record: SeqRecord, leftToken: str, rightToken: str) -> None:
    """Restore shielded literal < and > across record identifiers, annotations, and qualifiers."""
    if isinstance(record.id, str):
        record.id = _restoreAngleBracketText(record.id, leftToken, rightToken)
    if isinstance(record.name, str):
        record.name = _restoreAngleBracketText(record.name, leftToken, rightToken)
    if isinstance(record.description, str):
        record.description = _restoreAngleBracketText(record.description, leftToken, rightToken)
    for key, value in list(record.annotations.items()):
        if isinstance(value, str):
            record.annotations[key] = _restoreAngleBracketText(value, leftToken, rightToken)
        elif isinstance(value, list):
            record.annotations[key] = [
                _restoreAngleBracketText(item, leftToken, rightToken) if isinstance(item, str) else item
                for item in value
            ]
    for feature in record.features:
        restored: dict[str, object] = {}
        for key, values in feature.qualifiers.items():
            newKey = _restoreAngleBracketText(key, leftToken, rightToken) if isinstance(key, str) else key
            if isinstance(values, list):
                newValues: object = [
                    _restoreAngleBracketText(item, leftToken, rightToken) if isinstance(item, str) else item
                    for item in values
                ]
            elif isinstance(values, tuple):
                newValues = tuple(
                    _restoreAngleBracketText(item, leftToken, rightToken) if isinstance(item, str) else item
                    for item in values
                )
            elif isinstance(values, str):
                newValues = _restoreAngleBracketText(values, leftToken, rightToken)
            else:
                newValues = values
            if newKey in restored and isinstance(restored[newKey], list) and isinstance(newValues, list):
                restored[newKey].extend(newValues)
            else:
                restored[newKey] = newValues
        feature.qualifiers = restored


def _shieldFeaturesXml(xml: Element, leftToken: str, rightToken: str) -> None:
    for feature in xml.iter("Feature"):
        if (name := feature.get("name")) is not None:
            feature.set("name", _shieldLiteralAngleBrackets(name, leftToken, rightToken))
    for segment in xml.iter("Segment"):
        if (name := segment.get("name")) is not None:
            segment.set("name", _shieldLiteralAngleBrackets(name, leftToken, rightToken))
    for qualifier in xml.iter("Q"):
        if (name := qualifier.get("name")) is not None:
            qualifier.set("name", _shieldLiteralAngleBrackets(name, leftToken, rightToken))
    for value in xml.iter("V"):
        for attr in ("text", "predef"):
            if (text := value.get(attr)) is not None:
                value.set(attr, _shieldLiteralAngleBrackets(text, leftToken, rightToken))


def _shieldPrimersXml(xml: Element, leftToken: str, rightToken: str) -> None:
    for primer in xml.iter("Primer"):
        if (name := primer.get("name")) is not None:
            primer.set("name", _shieldLiteralAngleBrackets(name, leftToken, rightToken))
    for site in xml.iter("BindingSite"):
        for attr, val in list(site.attrib.items()):
            site.set(attr, _shieldLiteralAngleBrackets(val, leftToken, rightToken))


def _shieldNotesXml(xml: Element, leftToken: str, rightToken: str) -> None:
    for element in xml.iter():
        if element.text is not None:
            element.text = _shieldLiteralAngleBrackets(element.text, leftToken, rightToken)
        if element.tail is not None:
            element.tail = _shieldLiteralAngleBrackets(element.tail, leftToken, rightToken)
    for reference in xml.iter("Reference"):
        for attr, val in list(reference.attrib.items()):
            reference.set(attr, _shieldLiteralAngleBrackets(val, leftToken, rightToken))


def _parseFiniteFloat(raw: str, *, label: str) -> float:
    cleaned = _XML_TAGS.sub("", raw).strip()
    try:
        value = float(cleaned)
    except ValueError as error:
        raise ValueError(f"{label} must be a finite number, got {raw!r}.") from error
    if not math.isfinite(value):
        raise ValueError(f"{label} must be a finite number, got {raw!r}.")
    return value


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
        name = _SNAPGENE_HTML_TAG.sub("", raw)
        values = list(qualifier.iter("V"))
        if any(child is not qualifier for child in qualifier.iter("Q")):
            raise ValueError(f"SnapGene feature {owner!r} qualifier {name!r} has a nested qualifier.")
        for value in values:
            attrs = _QUALIFIER_VALUE_ATTRIBUTES.intersection(value.attrib)
            if attrs == {"predef", "text"} and "html" not in value.attrib:
                predefVal = value.attrib.pop("predef", "")
                textVal = value.attrib.get("text", "")
                combined = f"{predefVal}:{textVal}" if (predefVal and textVal) else (predefVal or textVal)
                value.set("text", combined)
            elif len(attrs) != 1 or "html" in value.attrib:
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


def _prepareFeatures(xml: Element, length: int, circular: bool, warnings: set[str]) -> list[bool]:
    singleSegmentWraps: list[bool] = []
    for ordinal, feature in enumerate(xml.iter("Feature"), 1):
        owner = feature.get("name") or f"#{ordinal}"
        raw = feature.get("directionality")
        direction = _DIRECTIONS.get(raw.strip() if raw is not None else None)
        if direction is None:
            raise ValueError(f"SnapGene packet 0x0A feature {owner!r} has unknown direction {raw!r}.")
        nonGapRanges: list[tuple[int, int]] = []
        segmentColor: str | None = None
        for segment in feature.iter("Segment"):
            if segment.get("type") != "gap":
                rng = segment.get("range")
                _checkRange(rng, length, circular, primer=False, owner=owner)
                match = _RANGE.fullmatch(rng or "")
                assert match is not None
                nonGapRanges.append((int(match.group(1)), int(match.group(2))))
                if segmentColor is None:
                    segmentColor = _normalizeSnapgeneHexColor(segment.get("color"))
        singleSegmentWraps.append(len(nonGapRanges) == 1 and nonGapRanges[0][0] > nonGapRanges[0][1])
        names: set[str] = set()
        for qualifier in feature.iter("Q"):
            rawName = qualifier.get("name")
            if rawName is not None:
                names.add(rawName)
                names.add(_SNAPGENE_HTML_TAG.sub("", rawName))
        for qualifier in feature.iter("Q"):
            rawName = qualifier.get("name")
            name = _SNAPGENE_HTML_TAG.sub("", rawName) if rawName is not None else None
            if name in (SNAPGENE_DIRECTION, SNAPGENE_STRAND_EDIT):
                # Native directionality governs a new intake. Keep a previous
                # tool's private text as source data, including on a reimport.
                stem = "source_direction" if name == SNAPGENE_DIRECTION else "source_strand_edit"
                alias = _unusedQualifierName(stem, names)
                qualifier.set("name", alias)
                names.add(alias)
                warnings.add(f"SnapGene feature {owner!r} source qualifier {name} retained as {alias}.")
        _mergeFeatureQualifiers(feature, owner, warnings)
        if feature.get("visible") == "0" and "vibegene_visible" not in names:
            SubElement(SubElement(feature, "Q", name="vibegene_visible"), "V", text="0")
            names.add("vibegene_visible")
        if segmentColor is not None and FEATURE_COLOR_QUALIFIER not in names:
            SubElement(SubElement(feature, "Q", name=FEATURE_COLOR_QUALIFIER), "V", text=segmentColor)
            names.add(FEATURE_COLOR_QUALIFIER)
        if (rawRf := feature.get("readingFrame")) is not None and "codon_start" not in names:
            try:
                rfVal = int(_XML_TAGS.sub("", rawRf).strip())
            except ValueError:
                rfVal = 0
            if abs(rfVal) in (1, 2, 3):
                SubElement(SubElement(feature, "Q", name="codon_start"), "V", int=str(abs(rfVal)))
                names.add("codon_start")
        # Carry the association through the format reader, including mixed packet order,
        # named/gap segments, duplicate labels, and features whose type is primer_bind.
        tag = SubElement(feature, "Q", name=SNAPGENE_DIRECTION)
        SubElement(tag, "V", text=direction)
    return singleSegmentWraps


def _preparePrimers(xml: Element, length: int, circular: bool, warnings: set[str]) -> None:
    minMatch = 0
    minTemp = 0.0
    for params in xml.iter("HybridizationParams"):
        minMatch = int(params.get("minContinuousMatchLen", "0"))
        rawMinTemp = params.get("minMeltingTemperature")
        if rawMinTemp is not None:
            minTemp = _parseFiniteFloat(
                rawMinTemp, label="SnapGene HybridizationParams minMeltingTemperature",
            )
            params.set("minMeltingTemperature", str(math.floor(minTemp)))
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
                tempFloat: float | None = None
                if temperature is not None:
                    tempFloat = _parseFiniteFloat(
                        temperature,
                        label=f"SnapGene primer {owner!r} binding site {site.get('location')!r} meltingTemperature",
                    )
                if ((annealed is not None and len(annealed) < minMatch)
                        or (tempFloat is not None and tempFloat < minTemp)):
                    parent.remove(site)
                    continue
                _checkRange(site.get("location"), length, circular, primer=True, owner=owner)
                if tempFloat is not None:
                    site.set("meltingTemperature", str(round(tempFloat)))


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


def _notesText(element: Element | None, leftToken: str, rightToken: str) -> str:
    if element is None:
        return ""
    rawText = "".join(element.itertext())
    return _restoreAngleBracketText(_XML_TAGS.sub("", rawText), leftToken, rightToken)


def _notesAttrOrChild(
    element: Element, attrNames: tuple[str, ...], childNames: tuple[str, ...],
    leftToken: str, rightToken: str,
) -> str:
    for attr in attrNames:
        if (val := element.get(attr)) is not None:
            cleaned = _restoreAngleBracketText(_XML_TAGS.sub("", val), leftToken, rightToken).strip()
            if cleaned:
                return cleaned
    for childName in childNames:
        if (child := element.find(childName)) is not None:
            cleaned = _notesText(child, leftToken, rightToken).strip()
            if cleaned:
                return cleaned
    return ""


def _extractNotesMetadata(xml: Element, leftToken: str, rightToken: str) -> dict[str, object]:
    """Extract extended SnapGene 0x06 Notes metadata after shielding literal angle brackets."""
    useCustomRaw = _notesText(xml.find("UseCustomMapLabel"), leftToken, rightToken).strip()
    customLabel = _notesText(xml.find("CustomMapLabel"), leftToken, rightToken).strip()
    if useCustomRaw == "0":
        customLabel = ""
    hasAccession = bool(_notesText(xml.find("AccessionNumber"), leftToken, rightToken).strip())
    comments = _notesText(xml.find("Comments"), leftToken, rightToken)
    description = _notesText(xml.find("Description"), leftToken, rightToken)
    organism = _notesText(xml.find("Organism"), leftToken, rightToken).strip()
    references: list[Reference] = []
    for refEl in xml.findall("./References/Reference"):
        refDesc = _notesAttrOrChild(
            refEl, ("description", "comment"), ("Description", "description", "Comment", "comment"),
            leftToken, rightToken,
        )
        authors = _notesAttrOrChild(refEl, ("authors",), ("Authors", "authors"), leftToken, rightToken)
        title = _notesAttrOrChild(refEl, ("title",), ("Title", "title"), leftToken, rightToken)
        journal = _notesAttrOrChild(refEl, ("journal",), ("Journal", "journal"), leftToken, rightToken)
        pubmed = _notesAttrOrChild(
            refEl, ("pubmed", "pubmed_id"), ("PubMed", "Pubmed", "pubmed", "pubmed_id"),
            leftToken, rightToken,
        )
        if any((refDesc, authors, title, journal, pubmed)):
            ref = Reference()
            ref.authors = authors
            ref.title = title
            ref.journal = journal
            ref.pubmed_id = pubmed
            ref.comment = refDesc
            references.append(ref)
    return {
        "customLabel": customLabel,
        "hasAccession": hasAccession,
        "comments": comments,
        "description": description,
        "organism": organism,
        "references": references,
    }


def _parseStickinessInt(element: Element | None, label: str) -> int:
    if element is None:
        return 0
    rawText = _XML_TAGS.sub("", "".join(element.itertext())).strip()
    if not rawText:
        return 0
    try:
        return int(rawText)
    except ValueError as error:
        raise ValueError(f"SnapGene packet 0x08 {label} must be an integer, got {rawText!r}.") from error


def _parseSnapgeneFivePrimeMod(element: Element | None) -> tuple[FivePrimeChemistry, bool]:
    if element is None:
        return "unknown", False
    rawText = _XML_TAGS.sub("", "".join(element.itertext())).strip().lower()
    if not rawText or rawText in ("unmodified", "unknown", "none"):
        return "unknown", False
    if rawText in ("5'-p", "5'p", "5'-po4", "5'po4", "phosphate", "5-p", "5-phosphate"):
        return "phosphate", True
    if rawText in ("5'-oh", "5'oh", "hydroxyl", "5-oh", "5-hydroxyl"):
        return "hydroxyl", True
    return "unknown", False


def _parseSnapgeneAdditionalProps(
    payload: bytes,
) -> tuple[int, int, FivePrimeChemistry, bool, FivePrimeChemistry, bool]:
    _rejectXmlDtd(payload, context="SnapGene packet 0x08")
    xml = fromstring(payload)
    if xml.tag != "AdditionalSequenceProperties":
        raise ValueError(
            f"SnapGene packet 0x08 root element must be AdditionalSequenceProperties, got {xml.tag!r}."
        )
    upstream = _parseStickinessInt(xml.find("UpstreamStickiness"), "UpstreamStickiness")
    downstream = _parseStickinessInt(xml.find("DownstreamStickiness"), "DownstreamStickiness")
    leftMod, leftExplicit = _parseSnapgeneFivePrimeMod(xml.find("UpstreamModification"))
    rightMod, rightExplicit = _parseSnapgeneFivePrimeMod(xml.find("DownstreamModification"))
    return upstream, downstream, leftMod, leftExplicit, rightMod, rightExplicit


def _buildDuplexGeometryFromSnapgeneProps(
    sequence: str,
    upstream: int,
    downstream: int,
    leftMod: FivePrimeChemistry,
    rightMod: FivePrimeChemistry,
) -> DuplexGeometry:
    seqLen = len(sequence)
    fwdStart = max(0, -upstream)
    revStart = max(0, upstream)
    fwdEnd = seqLen - max(0, downstream)
    revEnd = seqLen - max(0, -downstream)
    if not (0 <= fwdStart < fwdEnd <= seqLen and 0 <= revStart < revEnd <= seqLen):
        raise ValueError("SnapGene packet 0x08 overhang exceeds sequence length.")
    fwdSpan = FragmentSpan(fwdStart, fwdEnd)
    revSpan = FragmentSpan(revStart, revEnd)
    leftEnd = replace(endForSpans(sequence, fwdSpan, revSpan, isLeft=True), fivePrimeChemistry=leftMod)
    rightEnd = replace(endForSpans(sequence, fwdSpan, revSpan, isLeft=False), fivePrimeChemistry=rightMod)
    geometry = DuplexGeometry(fwdSpan, revSpan, leftEnd, rightEnd)
    geometry.validateAgainst(sequence, "linear")
    return geometry


def _decompressSnapgeneHistory(payload: bytes) -> bytes:
    if not payload.startswith(_XZ_MAGIC):
        if len(payload) > _MAX_SNAPGENE_XML_BYTES:
            raise ValueError(
                f"SnapGene packet 0x07 exceeds the {_MAX_SNAPGENE_XML_BYTES // (1024 * 1024)} MiB XML limit."
            )
        return payload
    decompressor = lzma.LZMADecompressor()
    chunks: list[bytes] = []
    total = 0
    view = memoryview(payload)
    offset = 0
    chunkSize = 65_536
    try:
        while not decompressor.eof:
            if decompressor.needs_input:
                if offset >= len(view):
                    raise ValueError("SnapGene packet 0x07 xz stream is truncated.")
                src = view[offset:offset + chunkSize]
                offset += len(src)
            else:
                src = b""
            remaining = _MAX_SNAPGENE_XML_BYTES - total
            piece = decompressor.decompress(src, max_length=remaining + 1)
            if piece:
                total += len(piece)
                if total > _MAX_SNAPGENE_XML_BYTES:
                    raise ValueError(
                        f"SnapGene packet 0x07 decompressed payload exceeds the "
                        f"{_MAX_SNAPGENE_XML_BYTES // (1024 * 1024)} MiB XML limit."
                    )
                chunks.append(piece)
    except lzma.LZMAError as error:
        raise ValueError(f"SnapGene packet 0x07 contains invalid xz data: {error}") from error
    return b"".join(chunks)


def _parseSnapgeneHistory(payload: bytes) -> str | None:
    if not payload.strip():
        return None
    xmlBytes = _decompressSnapgeneHistory(payload)
    _rejectXmlDtd(xmlBytes, context="SnapGene packet 0x07")
    xml = fromstring(xmlBytes)
    if xml.tag != "HistoryTree":
        raise ValueError(f"SnapGene packet 0x07 root element must be HistoryTree, got {xml.tag!r}.")
    nodes = list(xml.iter("Node"))
    labels: list[str] = []
    for node in nodes:
        label = (node.get("name") or node.get("operation") or node.get("type") or "").strip()
        if label and len(labels) < 10:
            labels.append(_XML_TAGS.sub("", label))
    if not nodes:
        return "0 nodes"
    if labels:
        suffix = ", ..." if len(nodes) > len(labels) else ""
        return f"{len(nodes)} node(s): {', '.join(labels)}{suffix}"
    return f"{len(nodes)} node(s)"


def _hasZlibHeader(buf: bytes) -> bool:
    return (
        len(buf) >= 2
        and (buf[0] & 0x0F) == 8
        and (buf[0] >> 4) <= 7
        and ((buf[0] << 8) | buf[1]) % 31 == 0
    )


def _isAsciiLetters(seqBytes: bytes) -> bool:
    return bool(seqBytes) and seqBytes.isascii() and seqBytes.isalpha()


def _decompressBoundedZlib(compressed: bytes, *, maxBytes: int = MAX_FILE_BYTES + 1) -> bytes:
    """Decompress a bounded RFC-1950 zlib stream without exceeding maxBytes."""
    decompressor = zlib.decompressobj()
    chunks: list[bytes] = []
    total = 0
    view = memoryview(compressed)
    offset = 0
    chunkSize = 65_536
    try:
        while not decompressor.eof:
            if decompressor.unconsumed_tail:
                src = decompressor.unconsumed_tail
            elif offset < len(view):
                src = view[offset:offset + chunkSize]
                offset += len(src)
            else:
                raise ValueError("SnapGene packet 0x01 zlib stream is truncated.")
            remaining = maxBytes - total
            piece = decompressor.decompress(src, max_length=remaining + 1)
            if piece:
                total += len(piece)
                if total > maxBytes:
                    raise ValueError(_PACKET_01_LIMIT_ERROR)
                chunks.append(piece)
        tail = decompressor.flush()
        if tail:
            total += len(tail)
            if total > maxBytes:
                raise ValueError(_PACKET_01_LIMIT_ERROR)
            chunks.append(tail)
    except zlib.error as error:
        raise ValueError(f"SnapGene packet 0x01 contains invalid zlib data: {error}") from error
    if not decompressor.eof or decompressor.unused_data or offset < len(view):
        raise ValueError("SnapGene packet 0x01 contains trailing or incomplete zlib data.")
    return b"".join(chunks)


def _decodeSnapgeneTwoBitDna(payload: bytes) -> tuple[int, bytes]:
    """Decode native SnapGene 0x01 2-bit GATC runs and trailing lowercase ranges."""
    if len(payload) < 13:
        raise ValueError("SnapGene packet 0x01 payload is truncated or invalid.")
    totalLen, dnaFlags, runCount, lowercaseCount = unpack_from(">IBII", payload, 0)
    if totalLen == 0:
        raise ValueError("SnapGene packet 0x01 sequence is empty.")
    if totalLen > MAX_FILE_BYTES:
        raise ValueError("SnapGene packet 0x01 sequence length exceeds the source-file limit.")
    if runCount > MAX_FILE_BYTES:
        raise ValueError("SnapGene packet 0x01 run count exceeds the source-file limit.")
    if lowercaseCount > MAX_FILE_BYTES // 8:
        raise ValueError("SnapGene packet 0x01 lowercase range count exceeds the source-file limit.")
    if runCount * 5 + lowercaseCount * 8 > len(payload) - 13:
        raise ValueError("SnapGene packet 0x01 payload is truncated.")

    offset = 13
    decodedLen = 0
    seqBuf = bytearray()
    payloadLen = len(payload)
    for _ in range(runCount):
        if offset + 5 > payloadLen:
            raise ValueError("SnapGene packet 0x01 run header is truncated.")
        runKind = payload[offset]
        runLen = int.from_bytes(payload[offset + 1:offset + 5], "big")
        offset += 5
        if runLen > totalLen - decodedLen:
            raise ValueError("SnapGene packet 0x01 decoded sequence exceeds header totalLen.")
        if runKind == 1:
            byteCount = (runLen + 3) // 4
            if offset + byteCount > payloadLen:
                raise ValueError("SnapGene packet 0x01 2-bit DNA run is truncated.")
            fullBytes = runLen // 4
            rem = runLen % 4
            for b in payload[offset:offset + fullBytes]:
                seqBuf.extend(_TWO_BIT_QUAD_TABLE[b])
            if rem:
                seqBuf.extend(_TWO_BIT_QUAD_TABLE[payload[offset + fullBytes]][:rem])
            offset += byteCount
        elif runKind == 0:
            if offset + runLen > payloadLen:
                raise ValueError("SnapGene packet 0x01 raw ASCII run is truncated.")
            chunk = payload[offset:offset + runLen]
            if chunk and not _isAsciiLetters(chunk):
                raise ValueError("SnapGene packet 0x01 raw ASCII run contains non-letter bytes.")
            seqBuf.extend(chunk)
            offset += runLen
        else:
            raise ValueError(f"SnapGene packet 0x01 uses unsupported run kind {runKind}.")
        decodedLen += runLen

    if decodedLen != totalLen:
        raise ValueError("SnapGene packet 0x01 decoded length does not match header totalLen.")
    if offset + lowercaseCount * 8 != payloadLen:
        raise ValueError("SnapGene packet 0x01 payload length does not match lowercase ranges.")

    for _ in range(lowercaseCount):
        start, endInclusive = unpack_from(">II", payload, offset)
        offset += 8
        if not (0 <= start <= endInclusive < totalLen):
            raise ValueError("SnapGene packet 0x01 lowercase range lies outside sequence bounds.")
        seqBuf[start:endInclusive + 1] = seqBuf[start:endInclusive + 1].lower()

    return dnaFlags, bytes(seqBuf)


def _decodeSnapgeneCompressedDna(payload: bytes) -> tuple[int, bytes]:
    """Decode SnapGene packet 0x01 from zlib/qCompress or native 2-bit GATC packing."""
    lastZlibError: ValueError | None = None

    def tryVariant1() -> tuple[int, bytes] | None:
        if not _hasZlibHeader(payload):
            return None
        rawOut = _decompressBoundedZlib(payload, maxBytes=MAX_FILE_BYTES + 1)
        if len(rawOut) >= 2 and _isAsciiLetters(rawOut[1:]):
            return rawOut[0], rawOut[1:]
        return None

    def tryVariant2() -> tuple[int, bytes] | None:
        if len(payload) < 6 or not _hasZlibHeader(payload[4:]):
            return None
        expectedLen = int.from_bytes(payload[:4], "big")
        if expectedLen > MAX_FILE_BYTES + 1:
            raise ValueError(_PACKET_01_LIMIT_ERROR)
        if expectedLen < 2:
            return None
        rawOut = _decompressBoundedZlib(payload[4:], maxBytes=expectedLen)
        if len(rawOut) == expectedLen and _isAsciiLetters(rawOut[1:]):
            return rawOut[0], rawOut[1:]
        return None

    def tryVariant3() -> tuple[int, bytes] | None:
        if len(payload) < 3 or not _hasZlibHeader(payload[1:]):
            return None
        seqOut = _decompressBoundedZlib(payload[1:], maxBytes=MAX_FILE_BYTES)
        if _isAsciiLetters(seqOut):
            return payload[0], seqOut
        return None

    def tryVariant4() -> tuple[int, bytes] | None:
        if len(payload) < 7 or not _hasZlibHeader(payload[5:]):
            return None
        expectedLen = int.from_bytes(payload[1:5], "big")
        if expectedLen > MAX_FILE_BYTES:
            raise ValueError(_PACKET_01_LIMIT_ERROR)
        if expectedLen < 1:
            return None
        seqOut = _decompressBoundedZlib(payload[5:], maxBytes=expectedLen)
        if len(seqOut) == expectedLen and _isAsciiLetters(seqOut):
            return payload[0], seqOut
        return None

    for attempt in (tryVariant1, tryVariant2, tryVariant3, tryVariant4):
        try:
            decoded = attempt()
        except ValueError as error:
            if str(error) == _PACKET_01_LIMIT_ERROR:
                raise
            lastZlibError = error
            continue
        if decoded is not None:
            return decoded

    try:
        return _decodeSnapgeneTwoBitDna(payload)
    except ValueError as twoBitError:
        if lastZlibError is not None:
            raise lastZlibError from twoBitError
        raise


def _readSnapgeneRecordWithExtras(
    raw: bytes, packets: list[tuple[int, int, int]],
) -> tuple[SeqRecord, Counter[int], list[str], MethylationState | None, DuplexGeometry | None, bool]:
    counts = Counter(kind for kind, _, _ in packets)
    if counts[9] != 1:
        raise ValueError("Invalid SnapGene file: expected exactly one cookie and one DNA packet.")
    cookieKind, cookieStart, cookieEnd = packets[0]
    if cookieKind != 9 or cookieEnd - cookieStart < 10 or raw[cookieStart + 8:cookieStart + 10] != b"\x00\x01":
        raise ValueError("Unsupported SnapGene molecule type: this importer supports DNA only.")
    if (counts[0] + counts[1]) != 1:
        if counts[0] == 0 and counts[1] == 0 and (counts[0x15] or counts[0x20] or counts[0x02]):
            raise ValueError("Unsupported SnapGene molecule type: this importer supports DNA only.")
        raise ValueError("Invalid SnapGene file: expected exactly one cookie and one DNA packet.")
    cookieExportVersion = (
        int.from_bytes(raw[cookieStart + 10:cookieStart + 12], "big")
        if cookieEnd - cookieStart >= 14
        else 1
    )
    dnaKind, dnaStart, dnaEnd = next((kind, start, end) for kind, start, end in packets if kind in (0, 1))
    if dnaKind == 1:
        dnaFlags, seqBytes = _decodeSnapgeneCompressedDna(raw[dnaStart:dnaEnd])
        length = len(seqBytes)
    else:
        dnaFlags = raw[dnaStart] if dnaStart < dnaEnd else 0
        length = max(0, dnaEnd - dnaStart - 1)
        seqBytes = b""
    circular = bool(dnaFlags & 1)
    stream = BytesIO()
    # Biopython needs the sequence length while constructing an origin-wrapping
    # location. Keep the relative order of annotation packets even on files that
    # place the DNA later. The original capture remains byte-exact.
    for kind, start, end in packets:
        if kind in (9, 0):
            stream.write(memoryview(raw)[start - 5:end])
        elif kind == 1:
            stream.write(pack(">BI", 0, 1 + len(seqBytes)))
            stream.write(bytes((dnaFlags & 0xFF,)))
            stream.write(seqBytes)
    xmlPayloads = [raw[start:end] for kind, start, end in packets if kind in (5, 6, 10)]
    leftToken, rightToken = _chooseAngleBracketTokens(xmlPayloads)
    notices: set[str] = set()
    singleSegmentWraps: list[bool] = []
    notesMetadata: dict[str, object] | None = None
    additionalProps: tuple[int, int, FivePrimeChemistry, bool, FivePrimeChemistry, bool] | None = None
    historySummary: str | None = None
    for kind, start, end in packets:
        if kind in (9, 0, 1, 7, 8):
            if kind == 8:
                additionalProps = _parseSnapgeneAdditionalProps(raw[start:end])
            elif kind == 7:
                historySummary = _parseSnapgeneHistory(raw[start:end])
            continue
        if kind in (5, 10):
            packetLabel = "SnapGene packet 0x05" if kind == 5 else "SnapGene packet 0x0A"
            _rejectXmlDtd(raw[start:end], context=packetLabel)
            xml = fromstring(raw[start:end])
            if kind == 10:
                singleSegmentWraps.extend(_prepareFeatures(xml, length, circular, notices))
                _shieldFeaturesXml(xml, leftToken, rightToken)
            else:
                _preparePrimers(xml, length, circular, notices)
                _shieldPrimersXml(xml, leftToken, rightToken)
            data = tostring(xml, encoding="utf-8")
            stream.write(pack(">BI", kind, len(data)))
            stream.write(data)
        elif kind == 6:
            _rejectXmlDtd(raw[start:end], context="SnapGene packet 0x06")
            xml = fromstring(raw[start:end])
            _shieldNotesXml(xml, leftToken, rightToken)
            notesMetadata = _extractNotesMetadata(xml, leftToken, rightToken)
            data = tostring(xml, encoding="utf-8")
            stream.write(pack(">BI", kind, len(data)))
            stream.write(data)
        else:
            stream.write(memoryview(raw)[start - 5:end])
    stream.seek(0)
    record = SeqIO.read(stream, "snapgene")
    _restoreLiteralAngleBrackets(record, leftToken, rightToken)

    hasExplicitDescription = False
    if notesMetadata is not None:
        customLabel = notesMetadata["customLabel"]
        hasAccession = notesMetadata["hasAccession"]
        comments = notesMetadata["comments"]
        description = notesMetadata["description"]
        organism = notesMetadata["organism"]
        references = notesMetadata["references"]
        assert isinstance(customLabel, str)
        assert isinstance(comments, str)
        assert isinstance(description, str)
        assert isinstance(organism, str)
        assert isinstance(references, list)
        if customLabel:
            record.name = customLabel
            if not hasAccession:
                record.id = customLabel.replace(" ", "_")
        if comments.strip():
            hasExplicitDescription = True
            if not record.description.strip():
                record.description = comments
            if description.strip() and description.strip() != record.description.strip():
                record.annotations["comment"] = description.strip()
        elif description.strip():
            hasExplicitDescription = True
            record.description = description.strip()
        if organism:
            record.annotations["organism"] = organism
        if references:
            record.annotations["references"] = references

    has0x08Duplex = False
    duplexGeometry: DuplexGeometry | None = None
    if additionalProps is not None and not circular:
        upstream, downstream, leftMod, leftExplicit, rightMod, rightExplicit = additionalProps
        has0x08Duplex = upstream != 0 or downstream != 0 or leftExplicit or rightExplicit

    if dnaFlags & 0x02:
        record.annotations["molecule_type"] = "ds-DNA"
    elif cookieExportVersion >= 2 and not has0x08Duplex:
        record.annotations["molecule_type"] = "ss-DNA"
    elif has0x08Duplex:
        record.annotations["molecule_type"] = "ds-DNA"

    if has0x08Duplex and additionalProps is not None and record.annotations.get("molecule_type") != "ss-DNA":
        upstream, downstream, leftMod, _leftExplicit, rightMod, _rightExplicit = additionalProps
        duplexGeometry = _buildDuplexGeometryFromSnapgeneProps(
            str(record.seq), upstream, downstream, leftMod, rightMod,
        )
        record.annotations["molecule_type"] = "ds-DNA"

    methylation: MethylationState | None = None
    if dnaFlags & (0x04 | 0x08):
        methylation = MethylationState(dam=bool(dnaFlags & 0x04), dcm=bool(dnaFlags & 0x08), cpg=None)
    if dnaFlags & 0x10:
        notices.add("SnapGene EcoKI methylation flag (0x10) is not modeled in MethylationState.")

    if historySummary is not None:
        record.annotations["snapgene_history_summary"] = historySummary
        notices.add(
            f"SnapGene packet 0x07 history ({historySummary}) imported as a read-only summary "
            "without creating project lineage edges."
        )

    unresolved = set()
    wrapIter = iter(singleSegmentWraps)
    for feature in record.features:
        direction, = feature.qualifiers.setdefault(SNAPGENE_DIRECTION, ["primer site"])
        if direction != "primer site":
            isSingleWrap = next(wrapIter, False)
            if (
                circular
                and isSingleWrap
                and type(feature.location) is CompoundLocation
                and len(feature.location.parts) == 2
            ):
                p0, p1 = feature.location.parts
                traversal = feature.qualifiers.get(ANNOTATION_TRAVERSAL_QUALIFIER, ())
                if (
                    p0.strand == -1
                    and p1.strand == -1
                    and int(p0.end) == length
                    and int(p1.start) == 0
                    and VALIDATED_ANNOTATION_TRAVERSAL in traversal
                ):
                    feature.location = CompoundLocation([p1, p0], operator=feature.location.operator)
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
    return record, counts, warnings, methylation, duplexGeometry, hasExplicitDescription


def readSnapgeneRecord(raw: bytes) -> tuple[SeqRecord, Counter[int], list[str]]:
    """Read one framed DNA record and preserve native feature/primer direction evidence."""
    record, counts, warnings, _methylation, _duplex, _hasDesc = _readSnapgeneRecordWithExtras(
        raw, _packetRanges(raw, 0, len(raw)),
    )
    return record, counts, warnings


def _readSnapgeneRecord(
    raw: bytes, packets: list[tuple[int, int, int]],
) -> tuple[SeqRecord, Counter[int], list[str]]:
    record, counts, warnings, _methylation, _duplex, _hasDesc = _readSnapgeneRecordWithExtras(raw, packets)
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
            record, packetTypes, featureWarnings, methylation, duplexGeometry, hasExplicitDescription = (
                _readSnapgeneRecordWithExtras(raw, packets)
            )
    except (ValueError, UnicodeError, ExpatError, ParseError, StructError, TypeError, AttributeError,
            IndexError, OverflowError, RecursionError) as error:
        raise ValueError(f"Invalid or unsupported SnapGene file: {error}") from error
    if normalizeSnapgeneCommentLabels(record):
        featureWarnings.append("SnapGene generated a single-line label from the multiline comments.")
    generatedLabels = []
    filenameStem = sourcePath.stem
    for field in ("id", "name", "description"):
        if field == "description" and hasExplicitDescription:
            continue
        value = getattr(record, field)
        if not value.strip() or value.startswith("<unknown"):
            fallback = "Untitled_sequence" if field == "id" else "Untitled sequence"
            setattr(record, field, filenameStem if filenameStem.strip() else fallback)
            generatedLabels.append(field)
    source = SourceArtifact.fromCapture(sourcePath.name, raw)
    revision = SequenceRevision.fromSeqRecord(
        record, moleculeType="DNA", sourceArtifactId=source.artifactId,
        sourceOrdinal=1, sourcePath=resolvedPath, sourceFormat="snapgene",
        duplexGeometry=duplexGeometry, methylation=methylation,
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
    mixedStrandLabels: list[str] | None = None,
    unstrandedLabels: list[str] | None = None,
    nonJoinOperatorLabels: list[str] | None = None,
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
        rawOperator = getattr(rawFeat.location, "operator", None)
        if (
            nonJoinOperatorLabels is not None
            and len(validParts) > 1
            and rawOperator is not None
            and rawOperator != "join"
        ):
            nonJoinOperatorLabels.append(f"{displayName} ({rawOperator})")
        rawQualMap = dict(rawFeat.qualifiers)
        partStrands = {p.strand for p in validParts}
        nativeDirections = feat.qualifierValues(SNAPGENE_DIRECTION)
        strandEdited = bool(feat.qualifierValues(SNAPGENE_STRAND_EDIT)) or SNAPGENE_STRAND_EDIT in rawQualMap
        if len(partStrands) > 1:
            if mixedStrandLabels is not None:
                mixedStrandLabels.append(displayName)
            strand = None
            directionality = "3" if {1, -1} <= partStrands else "0"
            orderedParts = validParts
        else:
            onlyStrand = next(iter(partStrands))
            effStrand = feat.strand if feat.strand in (1, -1, 0) else onlyStrand
            if effStrand is None:
                if not strandEdited and nativeDirections == ("bidirectional",):
                    strand = None
                    directionality = "3"
                else:
                    if unstrandedLabels is not None:
                        unstrandedLabels.append(displayName)
                    strand = 0
                    directionality = "0"
            else:
                strand = effStrand
                directionality = "1" if strand == 1 else ("2" if strand == -1 else "0")
            orderedParts = list(reversed(validParts)) if (strand == -1 and len(validParts) > 1) else validParts
        color = _normalizeSnapgeneHexColor(feat.color)
        if color is None:
            colorKeys = (
                ("ApEinfo_revcolor", "ApEinfo_fwdcolor", "color")
                if strand == -1
                else ("ApEinfo_fwdcolor", "ApEinfo_revcolor", "color")
            )
            for key in colorKeys:
                rawVals = rawQualMap.get(key)
                vals = rawVals if isinstance(rawVals, (list, tuple)) else ([rawVals] if rawVals is not None else ())
                if vals and isinstance(vals[0], str):
                    if (candidate := _normalizeSnapgeneHexColor(vals[0])) is not None:
                        color = candidate
                        break
        if color is None:
            color = "#3b82f6"

        isForwardBioWrap = (
            circular
            and strand in (1, 0)
            and len(validParts) == 2
            and not any(getattr(p, "partName", None) for p in validParts)
            and validParts[0].end == seqLen
            and validParts[1].start == 0
            and validParts[0].start is not None
            and validParts[0].start > 0
            and validParts[1].end is not None
            and validParts[1].end > 0
        )
        isReverseBioWrap = (
            circular
            and strand == -1
            and not revision.hasUnverifiedFeatureTraversal(feat)
            and len(validParts) == 2
            and not any(getattr(p, "partName", None) for p in validParts)
            and validParts[0].start == 0
            and validParts[0].end is not None
            and validParts[0].end > 0
            and validParts[1].start is not None
            and validParts[1].start > 0
            and validParts[1].end == seqLen
        )

        segXml: list[str] = []
        if isForwardBioWrap:
            rng = f"{validParts[0].start + 1}-{validParts[1].end}"
            segXml.append(f'<Segment range={quoteattr(rng)} color={quoteattr(color)} type="standard"/>')
        elif isReverseBioWrap:
            rng = f"{validParts[1].start + 1}-{validParts[0].end}"
            segXml.append(f'<Segment range={quoteattr(rng)} color={quoteattr(color)} type="standard"/>')
        else:
            for idx, part in enumerate(orderedParts):
                assert part.start is not None and part.end is not None
                if idx > 0 and strand != -1 and len(orderedParts) > 1:
                    prevEnd = orderedParts[idx - 1].end
                    assert prevEnd is not None
                    if prevEnd < part.start:
                        gapRng = f"{prevEnd + 1}-{part.start}"
                        segXml.append(f'<Segment range={quoteattr(gapRng)} type="gap"/>')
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
            if cleanKey == "label" and len(qVals) == 1 and qVals[0] == displayName:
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

        cdsAttrs = ""
        if feat.type == "CDS":
            rawCodonStart = rawQualMap.get("codon_start")
            csVals = rawCodonStart if isinstance(rawCodonStart, (list, tuple)) else (
                [rawCodonStart] if rawCodonStart is not None else ()
            )
            for csVal in csVals:
                try:
                    csInt = int(csVal)
                except (TypeError, ValueError):
                    continue
                if csInt in (1, 2, 3):
                    cdsAttrs = f' readingFrame="{csInt}" translated="1"'
                    break
        visibleAttr = ' visible="0"' if feat.qualifierValues("vibegene_visible") == ("0",) else ""

        featType = _xmlSafe(feat.type or "misc_feature").strip() or "misc_feature"
        featXml = (
            f'<Feature name={quoteattr(displayName)} type={quoteattr(featType)} '
            f'directionality={quoteattr(directionality)}{cdsAttrs}{visibleAttr}>'
            f'{"".join(segXml)}{"".join(qualXml)}</Feature>'
        )
        featureNodes.append(featXml)
    return f"<Features>{''.join(featureNodes)}</Features>".encode("utf-8")


_PRIMER_INTERNAL_QUALIFIERS = frozenset((
    "label",
    "sequence",
    "primer_sequence",
    "parts",
    "snapgene_strand",
    SNAPGENE_DIRECTION,
    SNAPGENE_STRAND_EDIT,
    FEATURE_COLOR_QUALIFIER,
    "ApEinfo_fwdcolor",
    "ApEinfo_revcolor",
    "color",
    ANNOTATION_TRAVERSAL_QUALIFIER,
))


def _primerSiteFootprint(
    seq: str,
    validParts: list,
    strand: int,
    *,
    circular: bool,
) -> list[tuple[str, str, int]]:
    """Convert feature parts into SnapGene 0-based inclusive (location, 5'->3' oligo, strand) triples."""
    seqLen = len(seq)
    explicitStrands = {p.strand for p in validParts if p.strand in (1, -1)}
    if circular and len(validParts) == 2 and len(explicitStrands) <= 1:
        first, second = validParts[0], validParts[1]
        wrapStrand = next(iter(explicitStrands), strand)
        if first.end == seqLen and second.start == 0 and first.start > 0 and second.end > 0:
            topBases = seq[first.start:] + seq[:second.end]
            oligo = reverseComplementBases(topBases, "DNA") if wrapStrand == -1 else topBases
            return [(f"{first.start}-{second.end - 1}", oligo, wrapStrand)]
        if second.end == seqLen and first.start == 0 and second.start > 0 and first.end > 0:
            topBases = seq[second.start:] + seq[:first.end]
            oligo = reverseComplementBases(topBases, "DNA") if wrapStrand == -1 else topBases
            return [(f"{second.start}-{first.end - 1}", oligo, wrapStrand)]
    sites: list[tuple[str, str, int]] = []
    for part in validParts:
        assert part.start is not None and part.end is not None
        siteStrand = part.strand if part.strand in (1, -1) else strand
        if part.start < part.end:
            loc = f"{part.start}-{part.end - 1}"
            topBases = seq[part.start : part.end]
        else:
            loc = f"{part.start}-{max(0, part.end - 1)}"
            topBases = seq[part.start:] + seq[: part.end]
        if not topBases and seqLen:
            topBases = seq[:1]
        oligo = reverseComplementBases(topBases, "DNA") if siteStrand == -1 else topBases
        sites.append((loc, oligo, siteStrand))
    return sites


def _fullPrimerSequence(feat, footprints: list[tuple[str, str, int]]) -> str:
    defaultPrimerSeq = footprints[0][1] if len(footprints) == 1 else "".join(oligo for _, oligo, _ in footprints)
    if len(footprints) != 1:
        return defaultPrimerSeq
    annealedUpper = footprints[0][1].upper()
    for qualKey in ("sequence", "primer_sequence"):
        for candidate in feat.qualifierValues(qualKey):
            cleaned = candidate.strip()
            if (
                cleaned
                and cleaned.isascii()
                and set(cleaned.upper()) <= IUPAC_DNA_BASES
                and cleaned.upper().endswith(annealedUpper)
            ):
                return cleaned
    return defaultPrimerSeq


def _encodeSnapgenePrimersXml(
    revision: SequenceRevision,
    sourceRecord: SeqRecord,
    omittedLabels: list[str],
    mixedStrandLabels: list[str] | None = None,
    primerDroppedQualLabels: list[str] | None = None,
    primerSplitLabels: list[str] | None = None,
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
        explicitStrands = {p.strand for p in validParts if p.strand in (1, -1)}
        if mixedStrandLabels is not None and len(explicitStrands) > 1:
            mixedStrandLabels.append(name)
        if primerDroppedQualLabels is not None:
            hasDroppedQual = any(
                k not in _PRIMER_INTERNAL_QUALIFIERS and bool(v)
                for k, v in rawFeat.qualifiers.items()
            ) or any(k not in _PRIMER_INTERNAL_QUALIFIERS for k in feat.presenceOnlyQualifiers)
            if hasDroppedQual:
                primerDroppedQualLabels.append(name)
        strand = feat.strand if feat.strand in (1, -1) else (validParts[0].strand or 1)
        footprints = _primerSiteFootprint(seq, validParts, strand, circular=circular)
        if primerSplitLabels is not None and len(footprints) > 1:
            primerSplitLabels.append(name)
        sitesXml: list[str] = []
        for loc, oligo, siteStrand in footprints:
            boundStrand = "1" if siteStrand == -1 else "0"
            est = estimatePrimerMelting(PrimerEntry("Forward", oligo, ""))
            tmText = (
                str(max(0, int(round(est.tmC))))
                if (est.tmC is not None and math.isfinite(est.tmC))
                else "55"
            )
            sitesXml.append(
                f'<BindingSite location={quoteattr(loc)} boundStrand={quoteattr(boundStrand)} '
                f'annealedBases={quoteattr(oligo)} meltingTemperature={quoteattr(tmText)} simplified="0"/>'
            )
        primerSeq = _fullPrimerSequence(feat, footprints)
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


def expectedSnapgeneFeatureSpans(
    revision: SequenceRevision,
) -> list[tuple[str, tuple[tuple[int, int], ...]]]:
    """Return expected (type, ((start, end), ...)) entries for reopened SnapGene features."""
    seqLen = len(revision.sequence)
    circular = revision.topology == "circular"
    sourceRecord = revision.toSeqRecord(preserveTraversalEvidence=True, resolveSnapgeneDirection=True)
    featureSpans: list[tuple[str, tuple[tuple[int, int], ...]]] = []
    primerSpans: list[tuple[str, tuple[tuple[int, int], ...]]] = []
    for feat, rawFeat in zip(revision.features, sourceRecord.features, strict=True):
        validParts, _hadFuzzy, _hadOmitted = _representableFeatureParts(feat, rawFeat, seqLen)
        if not validParts:
            continue
        if feat.type == "primer_bind" and not _isBiologicalReverseOriginWrapPrimer(
            revision, feat, validParts, seqLen,
        ):
            if circular and len(validParts) == 2:
                first, second = validParts[0], validParts[1]
                if first.end == seqLen and second.start == 0 and first.start > 0 and second.end > 0:
                    primerSpans.append(("primer_bind", ((first.start, first.end), (second.start, second.end))))
                    continue
                if second.end == seqLen and first.start == 0 and second.start > 0 and first.end > 0:
                    primerSpans.append(("primer_bind", ((second.start, second.end), (first.start, first.end))))
                    continue
            for part in validParts:
                assert part.start is not None and part.end is not None
                primerSpans.append(("primer_bind", ((part.start, part.end),)))
        else:
            featType = _xmlSafe(feat.type or "misc_feature").strip() or "misc_feature"
            featureSpans.append((
                featType,
                tuple((part.start, part.end) for part in validParts if part.start is not None and part.end is not None),
            ))
    return featureSpans + primerSpans


def expectedSnapgeneFeatureDirections(
    revision: SequenceRevision,
) -> list[tuple[int | None, str]]:
    """Return expected (strand, direction) entries matching expectedSnapgeneFeatureSpans."""
    seq = revision.sequence
    seqLen = len(seq)
    circular = revision.topology == "circular"
    sourceRecord = revision.toSeqRecord(preserveTraversalEvidence=True, resolveSnapgeneDirection=True)
    featureDirs: list[tuple[int | None, str]] = []
    primerDirs: list[tuple[int | None, str]] = []
    for feat, rawFeat in zip(revision.features, sourceRecord.features, strict=True):
        validParts, _hadFuzzy, _hadOmitted = _representableFeatureParts(feat, rawFeat, seqLen)
        if not validParts:
            continue
        if feat.type == "primer_bind" and not _isBiologicalReverseOriginWrapPrimer(
            revision, feat, validParts, seqLen,
        ):
            strand = feat.strand if feat.strand in (1, -1) else (validParts[0].strand or 1)
            footprints = _primerSiteFootprint(seq, validParts, strand, circular=circular)
            for _loc, _oligo, siteStrand in footprints:
                primerDirs.append((siteStrand, "primer site"))
        else:
            partStrands = {p.strand for p in validParts}
            if len(partStrands) > 1:
                expectedDir = "bidirectional" if {1, -1} <= partStrands else "nondirectional"
                featureDirs.append((None, expectedDir))
            else:
                onlyStrand = next(iter(partStrands))
                effStrand = feat.strand if feat.strand in (1, -1, 0) else onlyStrand
                if effStrand is None:
                    rawQualMap = dict(rawFeat.qualifiers)
                    nativeDirections = feat.qualifierValues(SNAPGENE_DIRECTION)
                    strandEdited = (
                        bool(feat.qualifierValues(SNAPGENE_STRAND_EDIT))
                        or SNAPGENE_STRAND_EDIT in rawQualMap
                    )
                    if not strandEdited and nativeDirections == ("bidirectional",):
                        featureDirs.append((None, "bidirectional"))
                    else:
                        featureDirs.append((0, "nondirectional"))
                elif effStrand == 1:
                    featureDirs.append((1, "forward"))
                elif effStrand == -1:
                    featureDirs.append((-1, "reverse"))
                else:
                    featureDirs.append((0, "nondirectional"))
    return featureDirs + primerDirs


def missingLiteralAngleBracketTokens(sourceDescription: str | None, reopenedDescription: str) -> tuple[str, ...]:
    """Return literal non-HTML <...> tokens from sourceDescription absent in reopenedDescription."""
    normalized = " ".join(_xmlSafe(sourceDescription or "").split())
    if not normalized:
        return ()
    missing: list[str] = []
    for match in _XML_TAGS.finditer(normalized):
        token = match.group(0)
        if _SNAPGENE_HTML_TAG.fullmatch(token):
            continue
        if token not in reopenedDescription:
            missing.append(token)
    return tuple(missing)


def _strippedHtmlTagTokens(sourceText: str | None, reopenedText: str | None) -> tuple[str, ...]:
    """Return HTML-tag-shaped tokens present in sourceText that were stripped on SnapGene readback."""
    normalized = " ".join(_xmlSafe(sourceText or "").split())
    if not normalized or "<" not in normalized:
        return ()
    sourceTokens = [m.group(0) for m in _SNAPGENE_HTML_TAG.finditer(normalized)]
    if not sourceTokens:
        return ()
    reopenedCounts = Counter(m.group(0) for m in _SNAPGENE_HTML_TAG.finditer(reopenedText or ""))
    missing: list[str] = []
    seen: set[str] = set()
    for token in sourceTokens:
        if reopenedCounts[token] > 0:
            reopenedCounts[token] -= 1
        elif token not in seen:
            seen.add(token)
            missing.append(token)
    return tuple(missing)


def snapgeneHtmlStrippedTextWarnings(
    revision: SequenceRevision, reopened: SequenceRevision,
) -> tuple[str, ...]:
    """Report specific fields where HTML-like literal tokens (e.g. <A>, <b>) were stripped on readback."""
    findings: list[tuple[str, tuple[str, ...]]] = []

    def check(fieldLabel: str, sourceText: str | None, reopenedText: str | None) -> None:
        stripped = _strippedHtmlTagTokens(sourceText, reopenedText)
        if stripped:
            findings.append((fieldLabel, stripped))

    check("record name", revision.name, reopened.name)
    check("record description", revision.description, reopened.description)
    rawComment = revision.annotations.get("comment")
    if isinstance(rawComment, str):
        cleanComment = " ".join(_xmlSafe(rawComment).split())
        cleanDesc = " ".join(_xmlSafe(revision.description or "").split())
        if cleanComment and cleanComment != cleanDesc:
            reopenedComment = reopened.annotations.get("comment")
            check("record comment", rawComment, reopenedComment if isinstance(reopenedComment, str) else "")
    rawOrganism = revision.annotations.get("organism")
    if isinstance(rawOrganism, str):
        reopenedOrganism = reopened.annotations.get("organism")
        check("record organism", rawOrganism, reopenedOrganism if isinstance(reopenedOrganism, str) else "")

    seq = revision.sequence
    seqLen = len(seq)
    circular = revision.topology == "circular"
    sourceRecord = revision.toSeqRecord(preserveTraversalEvidence=True, resolveSnapgeneDirection=True)
    regularPairs: list[tuple[object, object]] = []
    primerEntries: list[tuple[object, int]] = []
    for feat, rawFeat in zip(revision.features, sourceRecord.features, strict=True):
        validParts, _hadFuzzy, _hadOmitted = _representableFeatureParts(feat, rawFeat, seqLen)
        if not validParts:
            continue
        if feat.type == "primer_bind" and not _isBiologicalReverseOriginWrapPrimer(
            revision, feat, validParts, seqLen,
        ):
            strand = feat.strand if feat.strand in (1, -1) else (validParts[0].strand or 1)
            footprints = _primerSiteFootprint(seq, validParts, strand, circular=circular)
            primerEntries.append((feat, len(footprints)))
        else:
            regularPairs.append((feat, rawFeat))

    for (srcFeat, rawFeat), reopenedFeat in zip(regularPairs, reopened.features[: len(regularPairs)]):
        displayName = " ".join(_xmlSafe(srcFeat.label or srcFeat.type or "Feature").split()) or "Feature"
        check(f"feature {displayName!r} label", displayName, reopenedFeat.label)
        for qKey, rawVal in dict(rawFeat.qualifiers).items():
            if qKey in ("parts", "snapgene_strand", SNAPGENE_DIRECTION, SNAPGENE_STRAND_EDIT):
                continue
            cleanKey = _xmlSafe(qKey).strip()
            if not cleanKey:
                continue
            reopenedKey = _SNAPGENE_HTML_TAG.sub("", cleanKey)
            if reopenedKey != cleanKey:
                check(f"feature {displayName!r} qualifier name {cleanKey!r}", cleanKey, reopenedKey)
            qVals = rawVal if isinstance(rawVal, (list, tuple)) else ([rawVal] if rawVal is not None else [])
            if cleanKey == "label" and len(qVals) == 1 and qVals[0] == displayName:
                continue
            strVals = [" ".join(_xmlSafe(v).splitlines()).strip() for v in qVals if isinstance(v, str)]
            strVals = [v for v in strVals if v]
            if not strVals:
                continue
            reopenedVals = reopenedFeat.qualifierValues(reopenedKey)
            check(
                f"feature {displayName!r} qualifier {cleanKey!r}",
                "\n".join(strVals),
                "\n".join(reopenedVals),
            )

    offset = len(regularPairs)
    for srcFeat, count in primerEntries:
        if count > 0 and offset < len(reopened.features):
            displayName = " ".join(_xmlSafe(srcFeat.label or "Primer").split()) or "Primer"
            check(f"primer {displayName!r} label", displayName, reopened.features[offset].label)
        offset += count

    if not findings:
        return ()
    maxDetailed = 12
    warnings = [
        f"SnapGene (.dna) interprets HTML-like tag token(s) ({', '.join(tokens)}) as formatting "
        f"and strips them on re-import in {fieldLabel}."
        for fieldLabel, tokens in findings[:maxDetailed]
    ]
    if len(findings) > maxDetailed:
        warnings.append(
            f"SnapGene (.dna) also stripped HTML-like tag token(s) from "
            f"{len(findings) - maxDetailed} additional exported field(s)."
        )
    return tuple(warnings)


def _encodeSnapgeneNotesXml(revision: SequenceRevision) -> tuple[bytes, bool]:
    today = datetime.now(timezone.utc).strftime("%Y.%m.%d")
    cleanName = " ".join(_xmlSafe(revision.name or "Construct").split()) or "Construct"
    cleanSourceId = " ".join(_xmlSafe(revision.sourceId or "").split())
    if cleanSourceId and not cleanSourceId.startswith("<unknown"):
        accToken = cleanSourceId
    else:
        accToken = cleanName.split(" ", 1)[0][:32]
    sourceIdChanged = accToken != revision.sourceId
    desc = " ".join(_xmlSafe(revision.description or "").split())
    comments = desc if desc else cleanName
    parts = [
        "<Notes>",
        "<Type>Synthetic</Type>",
        f"<AccessionNumber>{xmlEscape(accToken)}</AccessionNumber>",
        f"<LastModified>{xmlEscape(today)}</LastModified>",
        f"<CustomMapLabel>{xmlEscape(cleanName)}</CustomMapLabel>",
        "<UseCustomMapLabel>1</UseCustomMapLabel>",
        f"<Comments>{xmlEscape(comments)}</Comments>",
    ]
    rawComment = revision.annotations.get("comment")
    if isinstance(rawComment, str):
        cleanComment = " ".join(_xmlSafe(rawComment).split())
        if cleanComment and cleanComment != comments:
            parts.append(f"<Description>{xmlEscape(cleanComment)}</Description>")
    rawOrganism = revision.annotations.get("organism")
    if isinstance(rawOrganism, str):
        cleanOrganism = " ".join(_xmlSafe(rawOrganism).split())
        if cleanOrganism:
            parts.append(f"<Organism>{xmlEscape(cleanOrganism)}</Organism>")
    if revision.references:
        refNodes: list[str] = []
        for ref in revision.references:
            attrs: list[str] = []
            for attrName, value in (
                ("description", ref.comment),
                ("authors", ref.authors),
                ("title", ref.title),
                ("journal", ref.journal),
                ("pubmed", ref.pubmedId),
            ):
                cleaned = " ".join(_xmlSafe(value or "").split())
                if cleaned:
                    attrs.append(f'{attrName}={quoteattr(cleaned)}')
            if attrs:
                refNodes.append(f"<Reference {' '.join(attrs)}/>")
        if refNodes:
            parts.append(f"<References>{''.join(refNodes)}</References>")
    parts.append("</Notes>")
    return "".join(parts).encode("utf-8"), sourceIdChanged


def _encodeSnapgeneAdditionalPropsXml(revision: SequenceRevision) -> bytes | None:
    geom = revision.duplexGeometry
    if revision.topology == "circular" or geom is None:
        return None
    upstream = geom.reverseSpan.start - geom.forwardSpan.start
    downstream = geom.reverseSpan.end - geom.forwardSpan.end
    leftChem = geom.leftEnd.fivePrimeChemistry if geom.leftEnd is not None else "unknown"
    rightChem = geom.rightEnd.fivePrimeChemistry if geom.rightEnd is not None else "unknown"
    if upstream == 0 and downstream == 0 and leftChem == "unknown" and rightChem == "unknown":
        return None
    modText = {"phosphate": "5'-P", "hydroxyl": "5'-OH", "unknown": "Unmodified"}
    parts = [
        "<AdditionalSequenceProperties>",
        f"<UpstreamStickiness>{upstream}</UpstreamStickiness>",
        f"<DownstreamStickiness>{downstream}</DownstreamStickiness>",
        f"<UpstreamModification>{xmlEscape(modText[leftChem])}</UpstreamModification>",
        f"<DownstreamModification>{xmlEscape(modText[rightChem])}</DownstreamModification>",
        "</AdditionalSequenceProperties>",
    ]
    return "".join(parts).encode("utf-8")


def _buildSnapgeneExportPayload(revision: SequenceRevision) -> tuple[bytes, tuple[str, ...]]:
    if revision.moleculeType != "DNA":
        raise ValueError("SnapGene export requires a defined DNA revision.")
    if not revision.sequence:
        raise ValueError("SnapGene export requires a non-empty DNA sequence.")
    seqBytes = revision.sequence.encode("ascii")
    cookie = pack(">8sHHH", b"SnapGene", 1, 15, 19)
    dnaFlags = (0x01 if revision.topology == "circular" else 0x00) | (
        0x00 if revision.strandState == "single" else 0x02
    )
    if revision.methylation is not None:
        if revision.methylation.dam is True:
            dnaFlags |= 0x04
        if revision.methylation.dcm is True:
            dnaFlags |= 0x08
    dnaPayload = bytes((dnaFlags,)) + seqBytes
    sourceRecord = revision.toSeqRecord(preserveTraversalEvidence=True, resolveSnapgeneDirection=True)
    fuzzyLabels: list[str] = []
    omittedLabels: list[str] = []
    mixedStrandLabels: list[str] = []
    unstrandedLabels: list[str] = []
    nonJoinOperatorLabels: list[str] = []
    primerDroppedQualLabels: list[str] = []
    primerSplitLabels: list[str] = []
    notesXml, sourceIdChanged = _encodeSnapgeneNotesXml(revision)
    chunks = [
        _tlvPacket(0x09, cookie),
        _tlvPacket(0x00, dnaPayload),
        _tlvPacket(0x0A, _encodeSnapgeneFeaturesXml(
            revision,
            sourceRecord,
            fuzzyLabels,
            omittedLabels,
            mixedStrandLabels,
            unstrandedLabels,
            nonJoinOperatorLabels,
        )),
    ]
    primersXml = _encodeSnapgenePrimersXml(
        revision,
        sourceRecord,
        omittedLabels,
        mixedStrandLabels,
        primerDroppedQualLabels,
        primerSplitLabels,
    )
    if primersXml is not None:
        chunks.append(_tlvPacket(0x05, primersXml))
    chunks.append(_tlvPacket(0x06, notesXml))
    additionalPropsXml = _encodeSnapgeneAdditionalPropsXml(revision)
    if additionalPropsXml is not None:
        chunks.append(_tlvPacket(0x08, additionalPropsXml))
    warnings = [
        "SnapGene export preserves DNA sequence, topology, annotated features, and primer binding sites; "
        "OpenPlasmid project history and view settings are omitted.",
    ]
    if revision.topology is None:
        warnings.append("SnapGene requires explicit linear or circular DNA topology; undeclared topology was exported as linear.")
    if revision.strandState == "unknown":
        warnings.append("SnapGene binary flags require single- or double-stranded DNA; unknown strand state was exported as double-stranded DNA.")
    if sourceIdChanged:
        warnings.append("SnapGene sanitized or replaced the original record identifier during export.")
    if revision.methylation is not None:
        meth = revision.methylation
        if meth.cpg is not None:
            warnings.append("SnapGene DNA flags only encode Dam and Dcm methylation; CpG methylation state was omitted.")
        if (meth.dam is True or meth.dcm is True) and (meth.dam is None or meth.dcm is None):
            unknownKinds = " and ".join(name for name, value in (("Dam", meth.dam), ("Dcm", meth.dcm)) if value is None)
            warnings.append(
                f"SnapGene DNA flags cannot represent unknown {unknownKinds} state alongside an active methylation flag; "
                f"exported unknown {unknownKinds} state as unmethylated."
            )
        elif not (meth.dam is True or meth.dcm is True) and (meth.dam is False or meth.dcm is False):
            warnings.append(
                "SnapGene DNA flags do not distinguish explicitly unmethylated Dam/Dcm state from unspecified "
                "methylation on re-import."
            )
    if mixedStrandLabels:
        warnings.append(
            "SnapGene cannot encode per-segment mixed strands within one feature; exported unresolved directionality for: "
            + ", ".join(dict.fromkeys(mixedStrandLabels))
            + "."
        )
    if unstrandedLabels:
        warnings.append(
            "SnapGene exported unspecified feature strand as nondirectional for: "
            + ", ".join(dict.fromkeys(unstrandedLabels))
            + "."
        )
    if nonJoinOperatorLabels:
        warnings.append(
            "SnapGene does not distinguish non-join compound location operators; exported joined segments for: "
            + ", ".join(dict.fromkeys(nonJoinOperatorLabels))
            + "."
        )
    if primerDroppedQualLabels:
        warnings.append(
            "SnapGene primer records omit non-sequence feature qualifiers for: "
            + ", ".join(dict.fromkeys(primerDroppedQualLabels))
            + "."
        )
    if primerSplitLabels:
        warnings.append(
            "SnapGene exported multi-part primer locations as separate binding sites for: "
            + ", ".join(dict.fromkeys(primerSplitLabels))
            + "."
        )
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
