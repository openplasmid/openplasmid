"""Shared canonical JSON encoding and strict JSON decoding validators."""

from collections.abc import Callable
import json
from typing import TypeVar

from openplasmid.domain.validation import isValidIdentity


_Item = TypeVar("_Item")


def encodeCanonicalJson(value: object) -> str:
    """Encode deterministic ASCII JSON for recorded evidence and its checksums."""
    return json.dumps(
        value, sort_keys=True, ensure_ascii=True, separators=(",", ":"), allow_nan=False,
    )


def uniqueJsonObject(pairs: list[tuple[str, object]]) -> dict[str, object]:
    """Decode a JSON object while rejecting duplicate keys."""
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("Duplicate JSON field in stored evidence.")
    return result


def jsonText(value: object) -> str:
    """Validate and return a strict JSON string value."""
    if type(value) is not str:
        raise ValueError("Expected text in stored evidence.")
    return value


def jsonOptionalText(value: object) -> str | None:
    """Validate and return an optional JSON string value."""
    return None if value is None else jsonText(value)


def jsonIdentity(value: object) -> str:
    """Validate and return a nonblank, null-free JSON identity string."""
    identifier = jsonText(value)
    if not isValidIdentity(identifier):
        raise ValueError("Expected a nonblank identity in stored evidence.")
    return identifier


def jsonInteger(value: object) -> int:
    """Validate and return a strict JSON integer (rejecting booleans)."""
    if type(value) is not int:
        raise ValueError("Expected an integer in stored evidence.")
    return value


def jsonBoolean(value: object) -> bool:
    """Validate and return a strict JSON boolean."""
    if type(value) is not bool:
        raise ValueError("Expected a boolean in stored evidence.")
    return value


def jsonArray(values: object, decode: Callable[[object], _Item]) -> tuple[_Item, ...]:
    """Validate a JSON array and decode each element into an immutable tuple."""
    if type(values) is not list:
        raise ValueError("Expected an ordered array in stored evidence.")
    return tuple(decode(value) for value in values)


def jsonTexts(values: object) -> tuple[str, ...]:
    """Validate an ordered JSON array of strings."""
    return jsonArray(values, jsonText)


def jsonSpan(encoded: object) -> tuple[int, int]:
    """Validate a two-integer JSON interval."""
    match encoded:
        case [start, end]:
            return jsonInteger(start), jsonInteger(end)
    raise ValueError("Expected two span endpoints in stored evidence.")


def jsonSegments(values: object) -> tuple[tuple[int, int], ...]:
    """Validate an ordered JSON array of two-integer spans."""
    return jsonArray(values, jsonSpan)
