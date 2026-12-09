"""Prepare measured trace attachments against an immutable reference snapshot."""

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from openplasmid.domain.chromatogram import ChromatogramTrace
from openplasmid.domain.provenance import SourceArtifact
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.domain.trace_evidence import (
    MAX_ATTACHED_TRACES, MAX_DECODED_TRACE_BYTES, MAX_TRACE_SOURCE_BYTES, TraceAttachment, TraceSource,
)
from openplasmid.domain.trace_placement import AlignedTracePlacement
from openplasmid.io.abif import readAbifBytes
from openplasmid.io.atomic_io import MAX_FILE_BYTES, SequenceImportResult, captureSourcePaths
from openplasmid.io.companion_matching import CompanionGroup, findSiblingCompanions
from openplasmid.io.formats import readSequence
from openplasmid.operations.alignment import AlignmentCanceled
from openplasmid.operations.annotation_support import isReferenceOnlyStrand
from openplasmid.operations.chromatogram_align import TracePlacementLimitError, alignTrace, traceQualityBounds

def placeCapturedTrace(
    source: TraceSource, trace: ChromatogramTrace, revision: SequenceRevision, *,
    ownCalls: bool = False, isCanceled: Callable[[], bool], notice: Callable[[str], None] | None = None,
) -> AlignedTracePlacement:
    if isCanceled():
        raise InterruptedError("Trace attachment canceled.")
    if revision.moleculeType != "DNA":
        raise ValueError("Choose a DNA record for chromatogram attachment.")
    if ownCalls:
        if source.formatName != "abif" or trace.sequence != revision.sequence:
            raise ValueError("Chromatogram calls differ from the open read.")
        length = len(trace.sequence)
        start, end = traceQualityBounds(trace)
        positions = (None,) * start + tuple(range(start, end)) + (None,) * (length - end)
        return AlignedTracePlacement(trace, 1, length, positions, start, end)
    try:
        return alignTrace(trace, revision.sequence, circular=revision.topology == "circular",
                          allowReverse=not isReferenceOnlyStrand(revision, -1), isCanceled=isCanceled)
    except AlignmentCanceled as error:
        raise InterruptedError("Trace attachment canceled.") from error
    except TracePlacementLimitError as error:
        if notice is not None:
            notice(f"{source.filename}: {error} The read is available in its own coordinates.")
        return AlignedTracePlacement(
            trace, 1, len(revision), (None,) * len(trace.sequence), *traceQualityBounds(trace),
            circular=revision.topology == "circular",
        )


def placeImportTraces(
    result: SequenceImportResult, *, isCanceled: Callable[[], bool], notice: Callable[[str], None] | None = None,
) -> tuple[TraceAttachment, ...]:
    if result.formatName not in ("abif", "snapgene") or not result.traces:
        return ()
    if len(result.records) != 1:
        raise ValueError("Choose a single DNA reference for the embedded chromatograms.")
    if len(result.traces) > MAX_ATTACHED_TRACES and notice is not None:
        notice(f"Showing the first {MAX_ATTACHED_TRACES} embedded reads. The original file retains them all.")
    attachments = []
    for index, trace in enumerate(result.traces[:MAX_ATTACHED_TRACES]):
        source = TraceSource(result.source.filename, result.formatName, result.captureBytes,
                             result.source.sha256, index)
        placement = placeCapturedTrace(source, trace, result.records[0],
                                       ownCalls=result.formatName == "abif", isCanceled=isCanceled, notice=notice)
        attachments.append(TraceAttachment(source, placement, result.sourcePath))
    return tuple(attachments)


def placeTraceFile(
    path: Path, revision: SequenceRevision, *, maxBytes: int, isCanceled: Callable[[], bool],
    notice: Callable[[str], None] | None = None,
) -> TraceAttachment:
    if isCanceled():
        raise InterruptedError("Trace attachment canceled.")
    if maxBytes < 1:
        raise ValueError("The combined chromatogram source files exceed the attachment limit.")
    origin, resolved, raw = captureSourcePaths(path, min(maxBytes, MAX_FILE_BYTES))
    trace = readAbifBytes(raw)
    evidence = SourceArtifact.fromCapture(origin.name, raw)
    source = TraceSource(origin.name, "abif", raw, evidence.sha256)
    placement = placeCapturedTrace(source, trace, revision, isCanceled=isCanceled, notice=notice)
    return TraceAttachment(source, placement, resolved)


@dataclass(frozen=True, slots=True)
class PreparedTraceIntake:
    attachments: tuple[TraceAttachment, ...] = ()
    siblings: tuple[Path, ...] = ()
    independentFiles: tuple[Path, ...] = ()
    notices: tuple[str, ...] = ()
    failures: tuple[str, ...] = ()


def prepareTraceIntake(
    capture: SequenceImportResult, group: CompanionGroup | None, *, discover: bool,
    isCanceled: Callable[[], bool],
) -> PreparedTraceIntake:
    """Preserve ambiguous references and differing records as independent tabs."""
    notices: list[str] = []
    attachments = list(placeImportTraces(capture, isCanceled=isCanceled, notice=notices.append))
    suggestions: tuple[Path, ...] = ()
    if discover and capture.sourceOrigin is not None and len(capture.records) == 1:
        suggestions = findSiblingCompanions(capture.sourceOrigin)
    if group is None or (not group.traces and not group.alternatives):
        return PreparedTraceIntake(tuple(attachments), suggestions, notices=tuple(notices))
    if len(capture.records) != 1 or capture.records[0].moleculeType != "DNA":
        return PreparedTraceIntake(tuple(attachments), (), (*group.traces, *group.alternatives),
                                   ("Choose a single DNA record to attach companion reads.",))
    revision = capture.records[0]
    independent: list[Path] = []
    for path in group.alternatives:
        if isCanceled():
            raise InterruptedError("Companion intake canceled.")
        try:
            other = readSequence(path)
            same = (other.formatName == "fasta" and len(other.records) == 1 and other.records[0].moleculeType == "DNA"
                    and other.records[0].sequence.upper() == revision.sequence.upper())
        except (OSError, ValueError):
            same = False
        if not same or other.traces:
            independent.append(path)
        else:
            notices.append(f"{path.name} contains the same base calls. Opened {group.primary.name}.")
    results, failures = (
        placeTraceFiles(
            group.traces, revision, tuple(attachments), isCanceled=isCanceled, notice=notices.append,
        )
        if group.traces else ((), ())
    )
    return PreparedTraceIntake(
        (*attachments, *results), suggestions, independentFiles=tuple(independent),
        notices=tuple(notices), failures=failures,
    )


def placeTraceFiles(
    paths: tuple[Path, ...], revision: SequenceRevision, existing: tuple[TraceAttachment, ...], *,
    isCanceled: Callable[[], bool], notice: Callable[[str], None] | None = None,
) -> tuple[tuple[TraceAttachment, ...], tuple[str, ...]]:
    """Bound the total accepted data and retain successes if another read is invalid."""
    attachments: list[TraceAttachment] = []
    errors: list[str] = []
    reportNotice = errors.append if notice is None else notice
    keys = {item.source.key for item in existing}
    sizes = {item.source.digest: len(item.source.raw) for item in existing}
    remaining = MAX_TRACE_SOURCE_BYTES - sum(sizes.values())
    decodedRemaining = MAX_DECODED_TRACE_BYTES - sum(item.decodedSize for item in existing)
    for index, path in enumerate(paths):
        if isCanceled():
            raise InterruptedError("Trace attachment canceled.")
        if len(keys) >= MAX_ATTACHED_TRACES or remaining <= 0 or decodedRemaining <= 0:
            errors.append(f"Attachment limit reached. {len(paths) - index} file(s) were skipped.")
            break
        try:
            attachment = placeTraceFile(path, revision, maxBytes=remaining, isCanceled=isCanceled, notice=reportNotice)
        except InterruptedError:
            raise
        except (OSError, ValueError) as error:
            errors.append(f"{path.name}: {error}")
            continue
        if attachment.source.key not in keys:
            if attachment.decodedSize > decodedRemaining:
                errors.append(f"{path.name}: the waveforms exceed the combined display memory limit.")
                continue
            keys.add(attachment.source.key)
            remaining -= len(attachment.source.raw)
            decodedRemaining -= attachment.decodedSize
            attachments.append(attachment)
    return tuple(attachments), tuple(errors)
