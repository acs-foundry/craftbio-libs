"""Deterministic cross-language canonical JSON serializer and SHA-256 digest.

Produces bit-for-bit identical canonical bytes and SHA-256 hashes as Rust
`craftbio_kb::pnt::canonical_json_bytes` / `canonical_sha256_hex`.
"""

from __future__ import annotations

import hashlib
import math
from typing import Any

_MAX_SAFE_INT_FLOAT = 9_007_199_254_740_991.0  # 2^53 - 1


def _format_canonical_float(raw: float) -> str:
    if not math.isfinite(raw):
        raise ValueError("non-finite float cannot be canonicalized")
    x = 0.0 if raw == 0.0 else raw
    if math.modf(x)[0] == 0.0 and abs(x) <= _MAX_SAFE_INT_FLOAT:
        return str(int(x))
    formatted = f"{x:.12e}"
    mantissa_raw, exp_raw = formatted.split("e", 1)
    trimmed = mantissa_raw.rstrip("0").rstrip(".")
    exp_i = int(exp_raw)
    if exp_i >= 0:
        return f"{trimmed}e+{exp_i}"
    return f"{trimmed}e{exp_i}"


def _encode_canonical_str(value: str) -> str:
    out = ['"']
    for ch in value:
        code = ord(ch)
        if ch == '"':
            out.append('\\"')
        elif ch == "\\":
            out.append("\\\\")
        elif code == 0x08:
            out.append("\\b")
        elif code == 0x0C:
            out.append("\\f")
        elif ch == "\n":
            out.append("\\n")
        elif ch == "\r":
            out.append("\\r")
        elif ch == "\t":
            out.append("\\t")
        elif code < 0x20:
            out.append(f"\\u{code:04x}")
        else:
            out.append(ch)
    out.append('"')
    return "".join(out)


def _encode_canonical_value(value: Any) -> str:
    if value is None:
        return "null"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return _format_canonical_float(value)
    if isinstance(value, str):
        return _encode_canonical_str(value)
    if isinstance(value, (list, tuple)):
        return "[" + ",".join(_encode_canonical_value(item) for item in value) + "]"
    if isinstance(value, dict):
        items = []
        for key in sorted(value.keys()):
            if not isinstance(key, str):
                raise TypeError(f"JSON object key must be str, got {type(key).__name__}")
            items.append(f"{_encode_canonical_str(key)}:{_encode_canonical_value(value[key])}")
        return "{" + ",".join(items) + "}"
    raise TypeError(f"unsupported JSON value type: {type(value).__name__}")


def canonical_json_bytes(value: Any) -> bytes:
    """Return canonical UTF-8 JSON bytes matching Rust `craftbio_kb::pnt::canonical_json_bytes`."""
    return _encode_canonical_value(value).encode("utf-8")


def canonical_sha256_hex(value: Any) -> str:
    """Return lowercase 64-hex SHA-256 of canonical JSON bytes."""
    return hashlib.sha256(canonical_json_bytes(value)).hexdigest()


def sha256_hex_bytes(data: bytes) -> str:
    """Return lowercase 64-hex SHA-256 of raw bytes."""
    return hashlib.sha256(data).hexdigest()
