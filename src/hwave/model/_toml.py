"""A small TOML writer: tables of strings, booleans, integers, floats and
flat arrays of these, which is all an H-wave input needs."""
import math
import re

import numpy as np

_BARE = re.compile(r"[A-Za-z0-9_-]+")
_ESCAPES = {'"': '\\"', "\\": "\\\\", "\b": "\\b", "\t": "\\t", "\n": "\\n",
            "\f": "\\f", "\r": "\\r"}


def _string(text):
    out = []
    for c in text:
        if c in _ESCAPES:
            out.append(_ESCAPES[c])
        elif ord(c) < 0x20 or ord(c) == 0x7f:
            out.append("\\u{:04x}".format(ord(c)))
        else:
            out.append(c)
    return '"' + "".join(out) + '"'


def plain(value):
    """``value`` as a plain Python value that :func:`dumps` can write;
    raises ValueError for anything else."""
    if isinstance(value, (np.generic, np.ndarray)):
        value = value.tolist()
    if isinstance(value, (list, tuple)):
        out = [plain(v) for v in value]
        if any(isinstance(v, list) for v in out):
            raise ValueError("nested arrays cannot be written")
        return out
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError("the value is not finite")
        return value + 0.0
    if isinstance(value, (bool, int, str)):
        return value
    raise ValueError("a string, a boolean, a number or a flat list is needed")


def _scalar(value):
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, str):
        return _string(value)
    if isinstance(value, list):
        return "[" + ", ".join(_scalar(v) for v in value) + "]"
    return repr(value)


def _name(key):
    return key if _BARE.fullmatch(key) else _string(key)


def dumps(tables):
    """The TOML text of ``{dotted table name: {key: value}}``."""
    blocks = []
    for name, table in tables.items():
        lines = ["[{}]".format(name)]
        lines.extend("{} = {}".format(_name(k), _scalar(v)) for k, v in table.items())
        blocks.append("\n".join(lines) + "\n")
    return "\n".join(blocks)


def nested(tables):
    """The value that reading :func:`dumps` of ``tables`` must give."""
    out = {}
    for name, table in tables.items():
        node = out
        for part in name.split("."):
            node = node.setdefault(part, {})
        node.update(table)
    return out
