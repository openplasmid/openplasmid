"""Normalize local and UNC filesystem paths to SQLite URI strings and verify sidecars."""

from pathlib import Path
import stat


def checkSqliteSidecars(databasePath: Path) -> None:
    """Reject symlinks or special files planted at sibling SQLite sidecar paths."""
    for suffix in ("-wal", "-shm", "-journal"):
        sidecar = Path(f"{databasePath}{suffix}")
        try:
            info = sidecar.lstat()
        except FileNotFoundError:
            continue
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
            raise ValueError(f"Unsupported SQLite sidecar file: {sidecar.name}.")


def sqliteFileUri(path: Path, mode: str) -> str:
    """Return a SQLite file URI with 4 slashes for Windows UNC paths."""
    uri = path.as_uri()
    if uri.startswith("file://") and not uri.startswith("file:///"):
        uri = "file:////" + uri.removeprefix("file://")
    return f"{uri}?mode={mode}"
