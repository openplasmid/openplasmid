"""Shared Markdown escaping helpers for lab-notebook and QC report exports."""

from __future__ import annotations

import re


_CONTROL_CHARS = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f\x7f]")
_BACKTICK_RUN = re.compile(r"`+")


def singleLineText(value: str) -> str:
    """Strip control bytes and collapse line breaks/tabs into single spaces."""
    cleaned = _CONTROL_CHARS.sub("", str(value or ""))
    if "\r" in cleaned or "\n" in cleaned or "\t" in cleaned:
        cleaned = re.sub(r"[\r\n\t]+", " ", cleaned)
    return cleaned


def markdownInline(value: str) -> str:
    """Escape raw angle brackets and collapse line breaks for single-line Markdown prose."""
    return singleLineText(value).replace("<", "&lt;").replace(">", "&gt;")


def markdownTableCell(value: str) -> str:
    """Format arbitrary user text safely inside a pipe-delimited Markdown table cell."""
    return markdownInline(value).replace("|", "\\|")


def markdownCodeSpan(value: str, *, inTable: bool = False) -> str:
    """Wrap literal text in a collision-free Markdown backtick code span."""
    text = singleLineText(value)
    if inTable:
        text = text.replace("|", "\\|")
    maxTicks = max((len(match.group(0)) for match in _BACKTICK_RUN.finditer(text)), default=0)
    fence = "`" * (maxTicks + 1)
    if not text or text[0] in ("`", " ") or text[-1] in ("`", " "):
        return f"{fence} {text} {fence}"
    return f"{fence}{text}{fence}"
