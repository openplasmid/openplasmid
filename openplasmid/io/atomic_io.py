"""Bounded regular-file capture and atomic export staging/publication helpers."""

from collections.abc import Callable, Iterable, Iterator
from contextlib import AbstractContextManager, contextmanager
import ctypes
from dataclasses import dataclass, replace
import errno
import os
from pathlib import Path, PurePath, PurePosixPath, PureWindowsPath
import shutil
import stat
import sys
from tempfile import TemporaryDirectory
from threading import RLock
import time
from typing import BinaryIO, Literal
import warnings as parserWarnings

if sys.platform == "win32":
    from ctypes import wintypes

    _WIN32_SE_FILE_OBJECT = 1
    _WIN32_DACL_SECURITY_INFORMATION = 0x00000004
    _WIN32_UNPROTECTED_DACL_SECURITY_INFORMATION = 0x20000000
    _WIN32_ACL_REVISION = 2

    class _Win32Acl(ctypes.Structure):
        _fields_ = [
            ("AclRevision", wintypes.BYTE),
            ("Sbz1", wintypes.BYTE),
            ("AclSize", wintypes.WORD),
            ("AceCount", wintypes.WORD),
            ("Sbz2", wintypes.WORD),
        ]

    _win32Advapi32 = ctypes.WinDLL("advapi32", use_last_error=True)
    _win32InitializeAcl = _win32Advapi32.InitializeAcl
    _win32InitializeAcl.argtypes = [ctypes.POINTER(_Win32Acl), wintypes.DWORD, wintypes.DWORD]
    _win32InitializeAcl.restype = wintypes.BOOL
    _win32SetNamedSecurityInfoW = _win32Advapi32.SetNamedSecurityInfoW
    _win32SetNamedSecurityInfoW.argtypes = [
        wintypes.LPWSTR, ctypes.c_int, wintypes.DWORD,
        wintypes.LPVOID, wintypes.LPVOID, ctypes.POINTER(_Win32Acl), wintypes.LPVOID,
    ]
    _win32SetNamedSecurityInfoW.restype = wintypes.DWORD
else:
    _Win32Acl = None


def restoreWindowsInheritedDacl(path: Path) -> None:
    """Restore parent-inherited NTFS DACLs after moving/linking out of a 0o700 TemporaryDirectory."""
    if sys.platform != "win32" or _Win32Acl is None:
        return
    target = Path(path)
    if target.is_symlink() or not target.exists():
        return
    try:
        acl = _Win32Acl()
        if not _win32InitializeAcl(ctypes.byref(acl), ctypes.sizeof(acl), _WIN32_ACL_REVISION):
            return
        _win32SetNamedSecurityInfoW(
            str(target.absolute()),
            _WIN32_SE_FILE_OBJECT,
            _WIN32_DACL_SECURITY_INFORMATION | _WIN32_UNPROTECTED_DACL_SECURITY_INFORMATION,
            None,
            None,
            ctypes.byref(acl),
            None,
        )
    except OSError:
        pass

from openplasmid.domain.chromatogram import ChromatogramTrace
from openplasmid.domain.provenance import SourceArtifact
from openplasmid.domain.sequence import SequenceRevision
from openplasmid.io.file_sync import syncFile


FASTA_EXTENSIONS = (".fasta", ".fa", ".fas", ".fna", ".faa", ".frn")
GENBANK_EXTENSIONS = (".gb", ".gbk", ".gbff", ".genbank")
GENBANK_IMPORT_EXTENSIONS = (*GENBANK_EXTENSIONS, ".ape")
SNAPGENE_EXTENSIONS = (".dna",)
ABIF_EXTENSIONS = (".ab1", ".abi")
TEXT_EXTENSIONS = (".txt",)
MAX_FILE_BYTES = 64 * 1024 * 1024
MAX_RECORDS = 200
BIO_WARNING_LOCK = RLock()

SequenceFormat = Literal["fasta", "genbank", "snapgene", "text", "abif"]
SUPPORTED_SEQUENCE_FORMATS: tuple[SequenceFormat, ...] = ("fasta", "genbank", "snapgene", "text", "abif")
ExportFormat = Literal["genbank", "fasta", "text", "snapgene"]
EXPORT_EXTENSIONS: dict[ExportFormat, tuple[str, ...]] = {
    "genbank": GENBANK_EXTENSIONS,
    "fasta": FASTA_EXTENSIONS,
    "text": TEXT_EXTENSIONS,
    "snapgene": SNAPGENE_EXTENSIONS,
}


@dataclass(frozen=True, slots=True)
class SequenceImportResult:
    """Hold parsed snapshots, original-byte evidence and format-specific limitations.

    sourcePath identifies the supplied file, or is None for pasted text.
    Captured hashes describe this intake; later external file changes cannot alter
    these snapshots. formatName is the parser identifier, not the filename suffix.
    sourceOrigin is the normalized absolute path supplied to the reader, before
    resolving symlinks. interpretation distinguishes declaration, automatic
    selection and an explicitly chosen molecule type.
    """

    records: tuple[SequenceRevision, ...]
    source: SourceArtifact
    sourcePath: Path | None
    warnings: tuple[str, ...]
    biopythonVersion: str
    formatName: SequenceFormat
    captureBytes: bytes
    sourceOrigin: Path | None
    interpretation: str
    traces: tuple[ChromatogramTrace, ...] = ()

    def independentCopy(self) -> "SequenceImportResult":
        """Give the captured file and each parsed record a fresh occurrence identity."""
        source = SourceArtifact.fromCapture(self.source.filename, self.captureBytes)
        records = []
        for revision in self.records:
            # A recapture has the same content and request fingerprint as its input.
            # Rebind source evidence to the fresh identities after registration.
            record = revision.toSeqRecord()
            if revision.moleculeDeclaration is None:
                del record.annotations["molecule_type"]
            records.append(SequenceRevision.fromSeqRecord(
                record, moleculeType=revision.moleculeType, sourceArtifactId=source.artifactId,
                sourceOrdinal=revision.sourceOrdinal, sourcePath=revision.sourcePath,
                sourceFormat=revision.sourceFormat,
            ))
        return replace(self, source=source, records=tuple(records))


@dataclass(frozen=True, slots=True)
class SequenceExportResult:
    """An export report with the destination, format, warnings, and serialization details."""

    destinationPath: Path
    formatName: ExportFormat
    emittedName: str | None
    warnings: tuple[str, ...]
    serializationDetails: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class StagedSequenceExport:
    """A staged export file, its captured bytes, fidelity report, and expected destination state."""

    path: Path
    raw: bytes
    report: SequenceExportResult
    protectedPaths: tuple[Path, ...]
    destinationVersion: tuple[int, ...] | None


class ExportDestinationChangedError(ValueError):
    """The chosen destination appeared, disappeared or changed during export review."""

    def __init__(self, path: Path) -> None:
        super().__init__(f"The export destination changed during review. Choose the file again: {path}")


def validateByteLimit(maxBytes: int) -> None:
    """Ensure the caller supplied a positive integer byte cap."""
    if type(maxBytes) is not int or maxBytes < 1:
        raise ValueError("The source byte limit must be a positive integer.")


def validateRecordLimit(maxRecords: int) -> None:
    """Ensure the caller supplied a positive integer record cap."""
    if type(maxRecords) is not int or maxRecords < 1:
        raise ValueError("The record limit must be a positive integer.")


def decodeFormatText(raw: bytes, formatLabel: str, *, allowBom: bool = True) -> str:
    """Decode raw sequence bytes as UTF-8 or raise a format-specific ValueError."""
    try:
        return raw.decode("utf-8-sig" if allowBom else "utf-8")
    except UnicodeDecodeError as error:
        raise ValueError(f"Expected a UTF-8 {formatLabel} document.") from error


def singleStagedRecord(result: SequenceImportResult, label: str) -> SequenceRevision:
    """Return the single revision reopened from a staged export or raise ValueError."""
    if len(result.records) != 1:
        raise ValueError(f"Staged {label} export must reopen as exactly one record.")
    return result.records[0]


@contextmanager
def captureBioWarnings(category: type[Warning]) -> Iterator[list[parserWarnings.WarningMessage]]:
    """Capture Biopython warnings under a process-wide lock."""
    # CPython 3.12 warning hooks are process-wide, including nested parser checks.
    with BIO_WARNING_LOCK, parserWarnings.catch_warnings(record=True) as notices:
        parserWarnings.simplefilter("always", category)
        yield notices


def checkCaptureSize(size: int, maxBytes: int) -> None:
    """Reject captured or staged payloads that exceed maxBytes."""
    if size > maxBytes:
        limit = "64 MiB" if maxBytes == MAX_FILE_BYTES else f"{maxBytes:,} bytes"
        raise ValueError(f"The source exceeds the {limit} source-file limit.")


@contextmanager
def openRegularInput(path: Path) -> Iterator[BinaryIO]:
    """Follow input aliases and reject pipes and devices before reading any bytes."""
    def openInput(name: str, flags: int) -> int:
        return os.open(name, flags | getattr(os, "O_NONBLOCK", 0))

    with open(path, "rb", opener=openInput) as source:
        if not stat.S_ISREG(os.fstat(source.fileno()).st_mode):
            raise OSError(f"Expected a regular file: {path}")
        yield source


def captureBoundedFile(
    path: Path,
    maxBytes: int,
    *,
    openFile: Callable[[Path], AbstractContextManager[BinaryIO]] | None = None,
) -> bytes:
    """Read at most maxBytes bytes from a regular file and fail if an excess byte exists."""
    validateByteLimit(maxBytes)
    reader = openRegularInput if openFile is None else openFile
    with reader(path) as sourceFile:
        raw = sourceFile.read(maxBytes + 1)
    checkCaptureSize(len(raw), maxBytes)
    return raw


def captureSourcePaths(
    path: str | Path,
    maxBytes: int,
    *,
    capture: Callable[[Path, int], bytes] | None = None,
) -> tuple[Path, Path, bytes]:
    """Record the supplied path and its resolved target before reading up to the byte limit."""
    supplied = Path(path)
    resolved = supplied.resolve()
    origin = Path(os.path.abspath(supplied))
    # A parent step after a symlink can refer to a different actual origin.
    if ".." in supplied.parts and origin.resolve() != resolved:
        origin = supplied.absolute()
    reader = captureBoundedFile if capture is None else capture
    return origin, resolved, reader(resolved, maxBytes)


def fileStatVersion(info: os.stat_result) -> tuple[int, ...]:
    """Identify the observed file and its content/metadata version."""
    # Windows lstat and fstat report different meanings for st_ctime. They
    # both expose creation time as st_birthtime_ns.
    identityTime = info.st_birthtime_ns if sys.platform == "win32" else info.st_ctime_ns
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, identityTime


_WINDOWS_RETRY_DELAYS = (0.02, 0.04, 0.08, 0.12, 0.16)
_WINDOWS_SHARING_WINERRORS = frozenset({5, 32})
_UNSUPPORTED_LINK_ERRNOS = frozenset(
    code
    for code in (
        getattr(errno, "EOPNOTSUPP", None),
        getattr(errno, "ENOTSUP", None),
        getattr(errno, "EXDEV", None),
        getattr(errno, "EPERM", None),
        getattr(errno, "EINVAL", None),
    )
    if code is not None
)
_UNSUPPORTED_LINK_WINERRORS = frozenset({1, 17, 50})


def isUnsupportedLinkError(error: OSError) -> bool:
    """Return True when an os.link failure indicates lack of filesystem hardlink support."""
    winError = getattr(error, "winerror", None)
    return error.errno in _UNSUPPORTED_LINK_ERRNOS or winError in _UNSUPPORTED_LINK_WINERRORS


def retryWindowsReplace(
    source: Path, destination: Path, *, expectedVersion: tuple[int, ...] | None = None,
) -> None:
    """Recheck an approved destination before each attempt to replace a locked file."""
    delays = iter(_WINDOWS_RETRY_DELAYS)
    while True:
        if expectedVersion is not None:
            checkExportDestinationVersion(destination, expectedVersion)
        try:
            os.replace(source, destination)
            restoreWindowsInheritedDacl(destination)
            return
        except PermissionError as error:
            delay = next(delays, None)
            if delay is None or getattr(error, "winerror", None) not in _WINDOWS_SHARING_WINERRORS:
                raise
            time.sleep(delay)


def publishFileNoReplace(
    source: Path,
    destination: Path,
    *,
    link: Callable[[Path | str, Path | str], None] | None = None,
) -> None:
    """Create destination from source without overwriting, falling back when hardlinks fail."""
    linkFn = os.link if link is None else link
    try:
        linkFn(source, destination)
        restoreWindowsInheritedDacl(destination)
        return
    except FileExistsError:
        raise
    except OSError as error:
        if not isUnsupportedLinkError(error):
            raise
    with source.open("rb") as reader, destination.open("xb") as writer:
        try:
            shutil.copyfileobj(reader, writer)
            syncFile(writer)
        except BaseException:
            try:
                partial = os.fstat(writer.fileno())
                try:
                    writer.close()
                finally:
                    if os.path.samestat(partial, destination.lstat()):
                        destination.unlink()
            except OSError:
                pass
            raise


def exportDestinationVersion(path: Path) -> tuple[int, ...] | None:
    """Capture the chosen file's identity or its absence without following symlinks."""
    try:
        return fileStatVersion(path.lstat())
    except FileNotFoundError:
        return None


def checkExportDestinationVersion(path: Path, expected: tuple[int, ...] | None) -> None:
    """Reject replacement of a destination that changed since it was chosen."""
    if exportDestinationVersion(path) != expected:
        raise ExportDestinationChangedError(path)


CAPTURE_EXPORT_VERSION = False
ExpectedExportVersion = tuple[int, ...] | None | Literal[False]


def captureExportDestinationVersion(
    path: Path, expectedVersion: ExpectedExportVersion = CAPTURE_EXPORT_VERSION,
) -> tuple[int, ...] | None:
    """Use the caller's approved version when supplied, including approved absence."""
    currentVersion = exportDestinationVersion(path)
    if expectedVersion is not CAPTURE_EXPORT_VERSION and currentVersion != expectedVersion:
        raise ExportDestinationChangedError(path)
    return currentVersion


def publishStagedExport(
    stagedPath: Path, destination: Path, version: tuple[int, ...] | None, *, requireAtomic: bool = False,
) -> None:
    """Publish a validated file on the same filesystem using the approved destination state."""
    if version is None:
        try:
            if not requireAtomic:
                publishFileNoReplace(stagedPath, destination, link=os.link)
            elif sys.platform == "win32":
                os.rename(stagedPath, destination)
                restoreWindowsInheritedDacl(destination)
            else:
                os.link(stagedPath, destination)
                restoreWindowsInheritedDacl(destination)
        except FileExistsError as error:
            raise ExportDestinationChangedError(destination) from error
        except OSError as error:
            if requireAtomic and isUnsupportedLinkError(error):
                raise OSError(f"The destination filesystem cannot atomically create {destination.name}.") from error
            raise
    else:
        retryWindowsReplace(stagedPath, destination, expectedVersion=version)


def resolveExportDestination(path: str | Path) -> Path:
    """Resolve the parent directory of an export path while keeping the requested leaf name."""
    requestedPath = Path(path)
    return requestedPath.parent.resolve() / requestedPath.name


def resolveExportFormat(path: Path, formatName: ExportFormat | None) -> ExportFormat:
    """Infer or verify the export format from the destination filename suffix."""
    suffix = path.suffix.lower()
    for supported, extensions in EXPORT_EXTENSIONS.items():
        if suffix in extensions and formatName in (None, supported):
            return supported
    raise ValueError(
        f"Export suffix {suffix or '(none)'!r} does not select the requested "
        f"format {formatName or '(automatic)'!r}. Use a GenBank, FASTA or .txt suffix."
    )


def checkExportDestination(destinationPath: Path, protectedPaths: tuple[PurePath, ...]) -> None:
    """Reject direct, symlink and hardlink aliases of protected inputs."""
    resolvedDestination = destinationPath.resolve()
    normalizedDest = os.path.normcase(str(resolvedDestination))
    nativePureType = PureWindowsPath if os.name == "nt" else PurePosixPath
    for rawProtected in protectedPaths:
        if isinstance(rawProtected, Path):
            protectedPath = rawProtected
        elif type(rawProtected) is nativePureType:
            protectedPath = Path(rawProtected)
        else:
            continue
        isProtected = False
        try:
            isProtected = resolvedDestination == protectedPath.resolve()
        except OSError:
            isProtected = normalizedDest == os.path.normcase(str(protectedPath))
        if not isProtected:
            try:
                isProtected = destinationPath.samefile(protectedPath)
            except OSError:
                pass
        if isProtected:
            raise ValueError(
                f"Export destination would overwrite a protected source or artifact: {protectedPath}"
            )
    if destinationPath.is_dir():
        raise IsADirectoryError(f"Export destination is a directory: {destinationPath}")


@contextmanager
def stageSequenceExport(
    destinationPath: Path,
    *,
    protectedPaths: Iterable[str | Path] = (),
    maxBytes: int = MAX_FILE_BYTES,
    confirm: Callable[[SequenceExportResult], bool] | None = None,
    writeStaged: Callable[[Path], tuple[str | None, tuple[str, ...]]],
    validateStaged: Callable[[Path, bytes, str | None, tuple[str, ...]], SequenceExportResult],
    captureFile: Callable[[Path, int], bytes] = captureBoundedFile,
) -> Iterator[StagedSequenceExport | None]:
    """Stage bytes in a temporary directory on the destination filesystem and ask for approval."""
    protected = tuple(Path(item) for item in protectedPaths)
    checkExportDestination(destinationPath, protected)
    destinationVersion = exportDestinationVersion(destinationPath)

    with TemporaryDirectory(
        prefix=".openplasmid-export-",
        dir=destinationPath.parent,
        ignore_cleanup_errors=(sys.platform == "win32"),
    ) as directory:
        stagedPath = Path(directory) / destinationPath.name
        emittedName, writerWarnings = writeStaged(stagedPath)
        raw = captureFile(stagedPath, maxBytes)
        report = validateStaged(stagedPath, raw, emittedName, writerWarnings)
        if confirm is None:
            if report.warnings or report.serializationDetails:
                raise ValueError(
                    "Export requires a confirmation callback to review the staged fidelity report."
                )
        elif confirm(report) is not True:
            yield None
            return
        checkExportDestination(destinationPath, protected)
        yield StagedSequenceExport(stagedPath, raw, report, protected, destinationVersion)
