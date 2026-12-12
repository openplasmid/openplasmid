"""Read measured Sanger traces and export their supported fields as ABIF 1.01."""

from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from io import BytesIO
from itertools import pairwise
from pathlib import Path, PureWindowsPath
from struct import Struct, error as StructError
import sys
from tempfile import TemporaryDirectory

from Bio import SeqIO
import numpy as np

from openplasmid.domain.chromatogram import (
    ChromatogramTrace,
    PileupBaseStats,
    TraceChannelBuffers,
    TraceOrigin,
)
from openplasmid.io.atomic_io import (
    CAPTURE_EXPORT_VERSION,
    MAX_FILE_BYTES,
    ExpectedExportVersion,
    captureBoundedFile,
    captureExportDestinationVersion,
    checkCaptureSize,
    checkExportDestination,
    publishStagedExport,
    resolveExportDestination,
    validateByteLimit,
)
from openplasmid.io.file_sync import syncDirectory, syncFile


ABIF_MAGIC = b"ABIF"
ABIF_EXPORT_LIMITATIONS = (
    "ABIF export preserves the read's base calls, measured signals, peak locations, sample name and available "
    "qualities. Other original instrument metadata and alternate base-call sets are omitted."
)
_DIRECTORY = Struct(">4sI2H4I")
_VERSION = Struct(">H")
_HEADER_FIELDS_SIZE = 6 + _DIRECTORY.size
_HEADER_SIZE = 128
_MAX_DIRECTORY_ENTRIES = 16_384
_MAX_BASE_CALLS = 100_000
_MAX_SCANS = 1_000_000
_MAX_TEXT_BYTES = 4_096
_BYTE, _CHAR, _WORD, _SHORT, _LONG, _PSTRING, _CSTRING = 1, 2, 3, 4, 5, 18, 19
_NUMERIC_TYPES = {_WORD: ">u2", _SHORT: ">i2", _LONG: ">i4"}
_RAW_WARNING = (
    "ABIF analyzed channels are missing. Displaying measured raw channels, "
    "whose peaks may not align with the base-call locations."
)
_MISSING_QUALITIES = "ABIF per-base quality values are missing."
_SYNTHETIC_CMNT_PREFIX = "OpenPlasmid synthetic chromatogram"
SYNTHETIC_PILEUP_TRACE_WARNING = (
    "OpenPlasmid synthetic chromatogram derived from whole-plasmid read pileup "
    "(not an independent Sanger read)."
)


@dataclass(frozen=True, slots=True)
class _Entry:
    elementType: int
    elementSize: int
    count: int
    data: memoryview

    def checkedData(self, elementSize: int, limit: int, label: str) -> memoryview:
        if self.elementSize != elementSize or len(self.data) != self.count * elementSize:
            raise ValueError(f"ABIF {label} has inconsistent element and payload sizes.")
        if self.count > limit:
            raise ValueError(f"ABIF {label} exceeds the limit of {limit:,} elements.")
        return self.data


def _readDirectory(raw: memoryview) -> dict[tuple[bytes, int], _Entry]:
    if len(raw) < _HEADER_FIELDS_SIZE or raw[:4] != ABIF_MAGIC:
        raise ValueError("Expected an ABIF signature and complete header.")
    version, = _VERSION.unpack_from(raw, 4)
    if version // 100 not in (1, 2, 3):
        raise ValueError(f"Unsupported ABIF version {version}.")
    _, _, _, entrySize, count, directorySize, start, _ = _DIRECTORY.unpack_from(raw, 6)
    end = start + count * _DIRECTORY.size
    if (entrySize != _DIRECTORY.size or not 0 < count <= _MAX_DIRECTORY_ENTRIES
            or directorySize < end - start or start < _HEADER_FIELDS_SIZE or end > len(raw)):
        raise ValueError("ABIF directory is malformed, truncated or exceeds its entry limit.")

    directory = {}
    for offset in range(start, end, _DIRECTORY.size):
        tag, number, code, size, elements, dataSize, dataOffset, _ = _DIRECTORY.unpack_from(raw, offset)
        label = f"{tag.decode('ascii', errors='backslashreplace')}{number}"
        if dataSize <= 4:
            dataOffset = offset + 20
        dataEnd = dataOffset + dataSize
        if (dataSize > 4 and (dataOffset < _HEADER_FIELDS_SIZE or dataEnd > len(raw)
                              or dataOffset < end and dataEnd > start)):
            raise ValueError(f"ABIF {label} has a payload outside the data area.")
        key = tag, number
        if key in directory:
            raise ValueError(f"ABIF contains duplicate tag {label}.")
        directory[key] = _Entry(code, size, elements, raw[dataOffset:dataEnd])
    return directory


def _readText(entry: _Entry, label: str, limit: int) -> bytes:
    if entry.elementType not in (_BYTE, _CHAR, _PSTRING, _CSTRING):
        raise ValueError(f"ABIF {label} has an unsupported text element type.")
    data = bytes(entry.checkedData(1, limit, label))
    if entry.elementType == _PSTRING:
        if not data or data[0] != len(data) - 1:
            raise ValueError(f"ABIF {label} has an invalid Pascal string length.")
        return data[1:]
    if entry.elementType == _CSTRING and not data.endswith(b"\x00"):
        raise ValueError(f"ABIF {label} has an unterminated C string.")
    return data.removesuffix(b"\x00")


def _readIntegers(entry: _Entry, label: str, limit: int) -> np.ndarray:
    encoding = _NUMERIC_TYPES.get(entry.elementType)
    if encoding is None:
        raise ValueError(f"ABIF {label} has an unsupported integer element type.")
    return np.frombuffer(entry.checkedData(int(encoding[-1]), limit, label), dtype=encoding)


def _readCalls(
    directory: dict[tuple[bytes, int], _Entry], warnings: list[str],
) -> tuple[str, bytes, tuple[int, ...], tuple[str, ...]]:
    # The two base-call sets may differ if the instrument calls were edited.
    # Only pair tags across sets if the other base-call string is absent or identical.
    bases = {}
    for number in (2, 1):
        if (entry := directory.get((b"PBAS", number))) is not None and entry.data:
            bases[number] = _readText(entry, f"PBAS{number}", _MAX_BASE_CALLS)
    if not bases:
        raise ValueError("ABIF base calls are missing (PBAS2/PBAS1).")
    for number, rawBases in bases.items():
        other = 3 - number
        candidates = (number, other) if bases.get(other, rawBases) == rawBases else (number,)
        callCount = len(rawBases)
        peakTag = next(
            (
                tag for tag in candidates
                if (entry := directory.get((b"PLOC", tag))) is not None and entry.count == callCount
            ),
            None,
        )
        if peakTag is None:
            continue
        try:
            sequence = rawBases.decode("ascii")
        except UnicodeDecodeError as error:
            raise ValueError("ABIF base calls must be ASCII IUPAC DNA letters.") from error
        plocEntry = directory[b"PLOC", peakTag]
        rawPeaks = _readIntegers(plocEntry, f"PLOC{peakTag}", _MAX_BASE_CALLS)
        if plocEntry.elementType == _SHORT and rawPeaks.size and int(rawPeaks.min()) < 0:
            rawPeaks = np.frombuffer(
                plocEntry.checkedData(2, _MAX_BASE_CALLS, f"PLOC{peakTag}"),
                dtype=">u2",
            )
            warnings.append("ABIF peak locations used unsigned 16-bit offsets in a signed SHORT tag (>32,767 scans).")
        peaks = tuple(rawPeaks.tolist())
        qualities = b""
        usedQualTag: int | None = None
        for qualityTag in candidates:
            entry = directory.get((b"PCON", qualityTag))
            if entry is not None and entry.data:
                label = f"PCON{qualityTag}"
                if entry.elementType not in (_BYTE, _CHAR):
                    raise ValueError(f"ABIF {label} has an unsupported quality element type.")
                data = entry.checkedData(1, _MAX_BASE_CALLS, label)
                if entry.count == callCount:
                    qualities = bytes(data)
                    usedQualTag = qualityTag
                    break
        if number == 1 and 2 in bases:
            if bases[2].upper() != bases[1].upper():
                warnings.append(
                    "ABIF preferred base-call set PBAS2 lacked matching PLOC2 peak locations and differed "
                    "from PBAS1; displaying coherent call set PBAS1/PLOC1."
                )
            elif bases[2] != bases[1]:
                warnings.append(
                    "ABIF preferred base-call set PBAS2 lacked matching PLOC2 peak locations and differed "
                    "in letter case from PBAS1; displaying PBAS1/PLOC1."
                )
        sourceTags = (
            f"PBAS{number}",
            f"PLOC{peakTag}",
            *((f"PCON{usedQualTag}",) if usedQualTag is not None else ()),
        )
        return sequence, qualities, peaks, sourceTags
    raise ValueError("ABIF peak locations matching the base calls are missing (PLOC2/PLOC1).")


def _readChannels(
    directory: dict[tuple[bytes, int], _Entry], warnings: list[str],
) -> TraceChannelBuffers:
    orderEntry = directory.get((b"FWO_", 1))
    if orderEntry is None:
        order = b"GATC"
        warnings.append("ABIF dye channel order (FWO_1) is missing; assuming standard GATC order.")
    else:
        order = _readText(orderEntry, "FWO_1", 8).upper()
        if len(order) != 4 or set(order) != set(b"ACGT"):
            raise ValueError("ABIF dye channel order must contain A, C, G and T exactly once.")

    analyzedTags, rawTags = range(9, 13), range(1, 5)
    analyzedCount = sum((b"DATA", number) in directory for number in analyzedTags)
    tags = analyzedTags
    if analyzedCount < len(analyzedTags) and (
        not analyzedCount or all((b"DATA", number) in directory for number in rawTags)
    ):
        tags = rawTags
        warnings.append(_RAW_WARNING)
    channels = {}
    for base, number in zip(order, tags, strict=True):
        entry = directory.get((b"DATA", number))
        if entry is None:
            raise ValueError(f"ABIF is missing a measured channel (DATA{number}).")
        samples = _readIntegers(entry, f"DATA{number}", _MAX_SCANS)
        channels[chr(base).lower()] = samples.astype("<i4", copy=False).tobytes()
    return TraceChannelBuffers(**channels)


def _resolveEqualPeaks(
    peaks: tuple[int, ...], scanCount: int, warnings: list[str],
) -> tuple[int, ...]:
    """Advance tied non-decreasing peaks by +1 scan where waveform space allows."""
    if len(peaks) < 2 or any(not 0 <= peak < scanCount for peak in peaks):
        return peaks
    if any(left > right for left, right in pairwise(peaks)):
        return peaks
    if not any(left == right for left, right in pairwise(peaks)):
        return peaks
    adjusted = [peaks[0]]
    for peak in peaks[1:]:
        if peak <= adjusted[-1] and adjusted[-1] + 1 < scanCount:
            adjusted.append(adjusted[-1] + 1)
        else:
            adjusted.append(peak)
    if not any(left >= right for left, right in pairwise(adjusted)):
        warnings.append("ABIF peak locations contained tied positions that were advanced by +1 scan.")
        return tuple(adjusted)
    return peaks


def readAbifView(raw: memoryview, *, allowEqualPeaks: bool = False) -> ChromatogramTrace:
    """Read a bounded ABIF byte view, including when contained in another format."""
    checkCaptureSize(len(raw), MAX_FILE_BYTES)
    directory = _readDirectory(raw)
    warnings: list[str] = []
    sequence, qualities, peaks, callSourceTags = _readCalls(directory, warnings)
    if not qualities:
        warnings.append(_MISSING_QUALITIES)
    elif len(qualities) >= 2 and max(qualities) <= 1:
        warnings.append("ABIF per-base quality values contain only 0/1 placeholder bytes and are uncalibrated.")

    sampleName = ""
    for key in ((b"SMPL", 1), (b"SpNm", 1)):
        if (entry := directory.get(key)) is not None:
            data = _readText(entry, key[0].decode("ascii"), _MAX_TEXT_BYTES)
            try:
                sampleName = data.decode("utf-8")
            except UnicodeDecodeError:
                sampleName = data.decode("latin-1")
                warnings.append("ABIF sample name used legacy single-byte text encoding.")
            if sampleName.strip():
                break
    if not sampleName.strip():
        sampleName = "Unnamed sample"
        warnings.append("ABIF sample name is missing.")
    origin: TraceOrigin = "unknown"
    if (commentEntry := directory.get((b"CMNT", 1))) is not None:
        commentData = _readText(commentEntry, "CMNT1", _MAX_TEXT_BYTES)
        commentText = commentData.decode("utf-8", errors="replace")
        if commentText.startswith(_SYNTHETIC_CMNT_PREFIX):
            origin = "synthetic_pileup"
            if SYNTHETIC_PILEUP_TRACE_WARNING not in warnings:
                warnings.append(SYNTHETIC_PILEUP_TRACE_WARNING)
    channels = _readChannels(directory, warnings)
    if allowEqualPeaks:
        peaks = _resolveEqualPeaks(peaks, channels.scanCount, warnings)
    return ChromatogramTrace(
        sampleName,
        sequence,
        qualities,
        peaks,
        channels,
        tuple(warnings),
        origin=origin,
        callSourceTags=callSourceTags,
    )


def readAbifBytes(raw: bytes, *, allowEqualPeaks: bool = False) -> ChromatogramTrace:
    """Decode measured calls, peak locations and waveforms from captured ABIF bytes."""
    if type(raw) is not bytes:
        raise TypeError("ABIF input must be immutable bytes.")
    return readAbifView(memoryview(raw), allowEqualPeaks=allowEqualPeaks)


def readAbif(path: str | Path, *, maxBytes: int = MAX_FILE_BYTES, allowEqualPeaks: bool = False) -> ChromatogramTrace:
    """Read a regular ABIF file within the caller and format size limits."""
    validateByteLimit(maxBytes)
    return readAbifBytes(
        captureBoundedFile(Path(path), min(maxBytes, MAX_FILE_BYTES)),
        allowEqualPeaks=allowEqualPeaks,
    )


def _channelTags(trace: ChromatogramTrace) -> range:
    return range(1, 5) if _RAW_WARNING in trace.warnings else range(9, 13)


def _packIntegers(values: np.ndarray) -> tuple[int, int, bytes]:
    low, high = int(values.min()), int(values.max())
    if low >= -32768 and high <= 32767:
        return _SHORT, 2, values.astype(">i2").tobytes()
    if low >= 0 and high <= 65535:
        return _WORD, 2, values.astype(">u2").tobytes()
    return _LONG, 4, values.astype(">i4").tobytes()


def writeAbifBytes(trace: ChromatogramTrace) -> bytes:
    """Serialize the measured trace fields, omitting instrument metadata outside the trace."""
    if not isinstance(trace, ChromatogramTrace):
        raise TypeError("ABIF export requires a measured chromatogram trace.")
    if trace.scanCount > _MAX_SCANS or len(trace.sequence) > _MAX_BASE_CALLS:
        raise ValueError("The measured trace exceeds the ABIF export element limits.")
    name = trace.sampleName.encode("utf-8")
    if len(name) + 1 > _MAX_TEXT_BYTES:
        raise ValueError("The ABIF sample name exceeds the export text limit.")
    if any(value > 127 for value in trace.qualities):
        # Biopython decodes PCON2 as UTF-8 text. Some byte sequences fail that
        # decode and others collapse multiple scores into one character.
        raise ValueError("ABIF export supports quality scores from 0 through 127 for Biopython compatibility.")

    sampleType, sampleName = (_PSTRING, bytes([len(name)]) + name) if name.isascii() and len(name) <= 255 else (
        _CSTRING, name + b"\x00",
    )
    entries = [
        (b"SMPL", 1, sampleType, 1, sampleName),
        (b"FWO_", 1, _CHAR, 1, b"ACGT"),
    ]
    if trace.origin == "synthetic_pileup":
        entries.append(
            (b"CMNT", 1, _CSTRING, 1, SYNTHETIC_PILEUP_TRACE_WARNING.encode("ascii") + b"\x00")
        )
    sequence = trace.sequence.encode("ascii")
    peakData = _packIntegers(np.asarray(trace.peakLocations, dtype="<i4"))
    for number in (1, 2):
        entries.extend(((b"PBAS", number, _CHAR, 1, sequence), (b"PLOC", number, *peakData)))
        if trace.qualities:
            entries.append((b"PCON", number, _CHAR, 1, trace.qualities))
    for number, buffer in zip(_channelTags(trace), (trace.channels.a, trace.channels.c,
                                                    trace.channels.g, trace.channels.t), strict=True):
        entries.append((b"DATA", number, *_packIntegers(np.frombuffer(buffer, dtype="<i4"))))

    header = b"ABIF" + _VERSION.pack(101) + _DIRECTORY.pack(
        b"tdir", 1, 1023, _DIRECTORY.size, len(entries), len(entries) * _DIRECTORY.size, _HEADER_SIZE, 0,
    )
    output = bytearray(header.ljust(_HEADER_SIZE + len(entries) * _DIRECTORY.size, b"\x00"))
    for index, (tag, number, code, size, data) in enumerate(entries):
        offset = len(output) if len(data) > 4 else int.from_bytes(data.ljust(4, b"\x00"), "big")
        _DIRECTORY.pack_into(output, _HEADER_SIZE + index * _DIRECTORY.size,
                             tag, number, code, size, len(data) // size, len(data), offset, 0)
        if len(data) > 4:
            output.extend(data)
    return bytes(output)


def _checkBiopython(trace: ChromatogramTrace, raw: bytes) -> None:
    try:
        record = SeqIO.read(BytesIO(raw), "abi")
        tags = record.annotations["abif_raw"]
        if ((record.id, str(record.seq)) != (trace.sampleName, trace.sequence)
                or tags.get("FWO_1") != b"ACGT"
                or bytes(record.letter_annotations.get("phred_quality", ())) != trace.qualities):
            raise ValueError("Biopython reopened different base-call data.")
        for number in (1, 2):
            peakData = tags[f"PLOC{number}"]
            peaks = (peakData,) if isinstance(peakData, int) else tuple(peakData)
            if (tags.get(f"PBAS{number}") != trace.sequence.encode("ascii")
                    or tags.get(f"PCON{number}", b"") != trace.qualities or peaks != trace.peakLocations):
                raise ValueError(f"Biopython reopened a different ABIF base-call set {number}.")
        for number, buffer in zip(_channelTags(trace), (trace.channels.a, trace.channels.c,
                                                        trace.channels.g, trace.channels.t), strict=True):
            samples = np.asarray(tags[f"DATA{number}"], dtype="<i4").tobytes()
            if samples != buffer:
                raise ValueError(f"Biopython reopened a different DATA{number} waveform.")
    except (ValueError, TypeError, KeyError, AssertionError, StructError) as error:
        raise ValueError(f"Staged ABIF export failed Biopython validation: {error}") from error


def writeAbif(
    trace: ChromatogramTrace,
    path: str | Path,
    *,
    protectedPaths: Iterable[str | Path] = (),
    maxBytes: int = MAX_FILE_BYTES,
    expectedVersion: ExpectedExportVersion = CAPTURE_EXPORT_VERSION,
) -> Path:
    """Validate and atomically publish a measured trace against an optional approved version."""
    validateByteLimit(maxBytes)
    destination = resolveExportDestination(path)
    protected = tuple(Path(item) for item in protectedPaths)
    checkExportDestination(destination, protected)
    version = captureExportDestinationVersion(destination, expectedVersion)
    encoded = writeAbifBytes(trace)
    checkCaptureSize(len(encoded), maxBytes)
    with TemporaryDirectory(prefix=".openplasmid-abif-", dir=destination.parent,
                            ignore_cleanup_errors=(sys.platform == "win32")) as directory:
        staged = Path(directory) / destination.name
        with staged.open("xb") as handle:
            handle.write(encoded)
            syncFile(handle)
        raw = captureBoundedFile(staged, min(maxBytes, MAX_FILE_BYTES))
        reopened = readAbifBytes(raw)
        if (reopened.sampleName, reopened.sequence, reopened.qualities,
                reopened.peakLocations, reopened.channels, reopened.origin) != (
                    trace.sampleName, trace.sequence, trace.qualities, trace.peakLocations,
                    trace.channels, trace.origin,
                ):
            raise ValueError("Native ABIF validation found different calls or measured samples.")
        _checkBiopython(trace, raw)
        checkExportDestination(destination, protected)
        publishStagedExport(staged, destination, version, requireAtomic=True)
    try:
        syncDirectory(destination.parent)
    except OSError as error:
        raise OSError(f"The ABIF file was written. The destination folder sync failed. {error}") from error
    return destination


def plocDensityForLength(lengthBp: int) -> tuple[int, float, tuple[str, ...]]:
    """Choose scan points per base and Gaussian sigma to prevent 16-bit SnapGene PLOC overflow."""
    if type(lengthBp) is not int or lengthBp < 1:
        raise ValueError("Sequence length must be a positive integer.")
    if lengthBp <= 3_600:
        return 9, 1.6, ()
    if lengthBp <= 6_550:
        return 5, 0.95, ()
    if lengthBp <= 10_900:
        return 3, 0.65, ()
    if lengthBp <= 16_380:
        return (
            4,
            0.85,
            ("Long plasmid (>10.9 kb) uses unsigned 16-bit PLOC encoding; inspect in SnapGene or tile into 5 kb chunks.",),
        )
    return (
        4,
        0.85,
        ("Long plasmid (>16.38 kb) exceeds legacy 16-bit SnapGene PLOC limits; use tiled 5 kb ABIF chunks for legacy SnapGene.",),
    )


_IUPAC_BASES: dict[str, tuple[str, ...]] = {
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


def synthesizePileupChromatogram(
    sampleName: str,
    pileup: Sequence[PileupBaseStats],
    *,
    maxAmplitude: int = 1600,
) -> ChromatogramTrace:
    """Synthesize a SnapGene-compatible 4-channel Gaussian chromatogram from per-base pileup statistics."""
    stats = tuple(pileup)
    if not stats:
        raise ValueError("Pileup synthesis requires at least one consensus position.")
    if type(maxAmplitude) is not int or not 200 <= maxAmplitude <= 16_000:
        raise ValueError("maxAmplitude must be an integer within 200–16,000.")

    length = len(stats)
    pointsPerBase, sigma, warnings = plocDensityForLength(length)
    margin = max(2, pointsPerBase // 2)
    scanCount = length * pointsPerBase + 2 * margin
    peakCenters = np.arange(length, dtype=np.int32) * pointsPerBase + margin

    # Vectorized Gaussian kernel stamped around each base center across all 4 dye channels.
    halfKernel = max(2, int(round(3.0 * sigma)))
    offsets = np.arange(-halfKernel, halfKernel + 1, dtype=np.float64)
    kernel = np.exp(-0.5 * (offsets / sigma) ** 2)

    aCh = np.zeros(scanCount, dtype=np.float64)
    cCh = np.zeros(scanCount, dtype=np.float64)
    gCh = np.zeros(scanCount, dtype=np.float64)
    tCh = np.zeros(scanCount, dtype=np.float64)

    aCounts = np.fromiter((s.countA for s in stats), dtype=np.float64, count=length)
    cCounts = np.fromiter((s.countC for s in stats), dtype=np.float64, count=length)
    gCounts = np.fromiter((s.countG for s in stats), dtype=np.float64, count=length)
    tCounts = np.fromiter((s.countT for s in stats), dtype=np.float64, count=length)
    phreds = np.fromiter((min(60, max(2, s.phred)) for s in stats), dtype=np.float64, count=length)

    totals = aCounts + cCounts + gCounts + tCounts
    # Quality-modulated peak ceiling keeps high-Q peaks crisp and low-Q / zero-depth bases visibly attenuated.
    qScale = (0.35 + 0.65 * np.clip(phreds / 40.0, 0.0, 1.0)) * float(maxAmplitude)
    safeTotals = np.where(totals > 0.0, totals, 1.0)
    aAmp = np.where(totals > 0.0, (aCounts / safeTotals) * qScale, 0.0)
    cAmp = np.where(totals > 0.0, (cCounts / safeTotals) * qScale, 0.0)
    gAmp = np.where(totals > 0.0, (gCounts / safeTotals) * qScale, 0.0)
    tAmp = np.where(totals > 0.0, (tCounts / safeTotals) * qScale, 0.0)

    # For zero-coverage fallback loci, render a low-height indicator peak for the consensus call.
    zeroMask = totals <= 0.0
    if np.any(zeroMask):
        lowAmp = float(maxAmplitude) * 0.20
        channelArrays = {"A": aAmp, "C": cAmp, "G": gAmp, "T": tAmp}
        for idx in np.flatnonzero(zeroMask):
            bases = _IUPAC_BASES.get(stats[int(idx)].consensusBase, ())
            if bases:
                share = lowAmp / len(bases)
                for member in bases:
                    channelArrays[member][idx] = share

    for offset, weight in zip(offsets.astype(np.int32), kernel, strict=True):
        indices = peakCenters + int(offset)
        valid = (indices >= 0) & (indices < scanCount)
        pos = indices[valid]
        aCh[pos] += aAmp[valid] * weight
        cCh[pos] += cAmp[valid] * weight
        gCh[pos] += gAmp[valid] * weight
        tCh[pos] += tAmp[valid] * weight

    cap = float(min(32_000, maxAmplitude * 2))
    channels = TraceChannelBuffers(
        a=np.clip(np.rint(aCh), 0, cap).astype("<i4").tobytes(),
        c=np.clip(np.rint(cCh), 0, cap).astype("<i4").tobytes(),
        g=np.clip(np.rint(gCh), 0, cap).astype("<i4").tobytes(),
        t=np.clip(np.rint(tCh), 0, cap).astype("<i4").tobytes(),
    )
    sequence = "".join(s.consensusBase for s in stats)
    qualities = bytes(min(93, max(0, s.phred)) for s in stats)
    warnings = (*warnings, SYNTHETIC_PILEUP_TRACE_WARNING)
    return ChromatogramTrace(
        sampleName=sampleName.strip() or "consensus",
        sequence=sequence,
        qualities=qualities,
        peakLocations=tuple(int(x) for x in peakCenters.tolist()),
        channels=channels,
        warnings=warnings,
        origin="synthetic_pileup",
    )


def writeTiledAbifChunks(
    sampleName: str,
    pileup: Sequence[PileupBaseStats],
    outputDirectory: str | Path,
    *,
    windowBp: int = 5_000,
    overlapBp: int = 250,
    circular: bool = True,
    protectedPaths: Iterable[str | Path] = (),
) -> tuple[Path, ...]:
    """Write overlapping <=5 kb ABIF chunks guaranteed to fit signed 16-bit SnapGene PLOC limits."""
    stats = tuple(pileup)
    if not stats:
        raise ValueError("Tiled ABIF export requires at least one pileup position.")
    if type(windowBp) is not int or not 500 <= windowBp <= 6_500:
        raise ValueError("windowBp must lie within 500–6,500 bp.")
    if type(overlapBp) is not int or not 0 <= overlapBp < windowBp:
        raise ValueError("overlapBp must satisfy 0 <= overlapBp < windowBp.")
    outDir = Path(outputDirectory)
    if outDir.is_symlink() or (outDir.exists() and not outDir.is_dir()):
        raise ValueError(f"Output directory is not a regular directory: {outDir}")
    rawStem = "".join(
        ch if (ch.isascii() and ch.isalnum()) or ch in ("_", "-") else "_"
        for ch in sampleName
    ).strip("._- ")
    if not rawStem or not any(ch.isalnum() for ch in rawStem):
        rawStem = "consensus"
    stem = f"_{rawStem}" if PureWindowsPath(rawStem).is_reserved() else rawStem
    step = windowBp - overlapBp
    total = len(stats)
    protected = tuple(Path(item) for item in protectedPaths)
    chunks: list[tuple[int, Path, tuple[PileupBaseStats, ...]]] = []
    chunkNum = 1
    start = 0
    while start < total:
        end = start + windowBp
        if end <= total:
            windowStats = stats[start:end]
        elif circular and total > windowBp:
            windowStats = stats[start:] + stats[: end - total]
        else:
            windowStats = stats[start:]
        dest = resolveExportDestination(outDir / f"{stem}_chunk{chunkNum}.ab1")
        checkExportDestination(dest, protected)
        chunks.append((chunkNum, dest, windowStats))
        if start + windowBp >= total:
            break
        start += step
        chunkNum += 1
    outDir.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    for chunkNum, dest, windowStats in chunks:
        trace = synthesizePileupChromatogram(f"{stem}_chunk{chunkNum}", windowStats)
        written.append(writeAbif(trace, dest, protectedPaths=protected))
    return tuple(written)
