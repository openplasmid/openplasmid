"""Runtime environment helpers shared across frozen/compiled desktop bundles and source checkouts."""

import os
from pathlib import Path
import sys


def isCompiledBundle() -> bool:
    """Return True when running inside a compiled Nuitka or frozen desktop bundle."""
    return bool(getattr(sys, "frozen", False)) or "__compiled__" in globals()


def appDataOverride() -> Path | None:
    """Return the optional developer profile shared by OpenPlasmid's writable directories."""
    directory = os.environ.get("OPENPLASMID_APP_DATA_DIR", "").strip()
    return Path(directory) if directory and not isCompiledBundle() else None


def compiledBundleRoot() -> Path:
    """Return the bundle root directory (Contents/ on macOS, executable directory elsewhere)."""
    executable = Path(sys.executable).resolve()
    if sys.platform == "darwin":
        return executable.parents[1]
    return executable.parent


def compiledQtPluginDirectory() -> Path | None:
    """Return the bundled Qt plugin directory inside a compiled bundle, or None."""
    if not isCompiledBundle():
        return None
    base = Path(sys.executable).resolve().parent / "PySide6"
    for candidate in (base / "qt-plugins", base / "plugins"):
        if candidate.is_dir():
            return candidate
    return None
