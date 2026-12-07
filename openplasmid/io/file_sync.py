"""Durably flush files and directory entries."""

import errno
import os
from pathlib import Path
import sys
from typing import BinaryIO

_UNSUPPORTED_SYNC_ERRNOS = frozenset(
    code
    for code in (
        getattr(errno, "ENOTSUP", None),
        getattr(errno, "EOPNOTSUPP", None),
        getattr(errno, "EINVAL", None),
        getattr(errno, "ENOTTY", None),
    )
    if code is not None
)


def _fsyncSupported(descriptor: int) -> None:
    try:
        os.fsync(descriptor)
    except OSError as error:
        if error.errno not in _UNSUPPORTED_SYNC_ERRNOS:
            raise


def syncDescriptor(descriptor: int) -> None:
    """Flush an open descriptor, including the device cache on macOS when supported."""
    if sys.platform == "darwin":
        import fcntl

        try:
            fcntl.fcntl(descriptor, fcntl.F_FULLFSYNC)
            return
        except OSError as error:
            if error.errno not in _UNSUPPORTED_SYNC_ERRNOS:
                raise
    _fsyncSupported(descriptor)


def syncFilePath(path: Path) -> None:
    """Flush an existing closed file by path, using writable access on Windows."""
    if sys.platform == "win32":
        try:
            with path.open("r+b") as handle:
                syncDescriptor(handle.fileno())
        except PermissionError:
            return
        return
    with path.open("rb") as handle:
        syncDescriptor(handle.fileno())


def syncDirectory(path: Path) -> None:
    """Flush changes to directory entries after publication."""
    if sys.platform == "win32" or not hasattr(os, "O_DIRECTORY") or os.O_DIRECTORY is None:
        return
    descriptor = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
    try:
        syncDescriptor(descriptor)
    finally:
        os.close(descriptor)


def syncFile(handle: BinaryIO) -> None:
    """Flush Python buffers and synchronize the underlying file."""
    handle.flush()
    syncDescriptor(handle.fileno())
