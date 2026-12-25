# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Type conversion between TOML values and the Python values the code sees (see schema.TYPES)."""
from __future__ import annotations

from ..errors import ConfigError
from .schema import Key


def _bool(key: Key, v):
    if isinstance(v, bool):
        return v
    if isinstance(v, int) and v in (0, 1):  # 0/1 accepted, as in the old .txt files
        return bool(v)
    raise ConfigError(f"{key.path}: expected true/false, got {v!r}")


def _int(key: Key, v):
    if isinstance(v, bool) or not isinstance(v, int):
        raise ConfigError(f"{key.path}: expected an integer, got {v!r}")
    return v


def _float(key: Key, v):
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        raise ConfigError(f"{key.path}: expected a number, got {v!r}")
    return float(v)


def _str(key: Key, v):
    if not isinstance(v, str):
        raise ConfigError(f"{key.path}: expected a string, got {v!r}")
    if key.choices and v not in key.choices:
        raise ConfigError(f"{key.path}: {v!r} is not one of {list(key.choices)}")
    return v


def _list(key: Key, v, item):
    if not isinstance(v, list):
        raise ConfigError(f"{key.path}: expected a list, got {v!r}")
    return [item(key, x) for x in v]


def _table(key: Key, v):
    if not isinstance(v, dict):
        raise ConfigError(f"{key.path}: expected a table, got {v!r}")
    return v


def _intkey(key: Key, k):
    try:
        return int(k)
    except (TypeError, ValueError):
        raise ConfigError(f"{key.path}: table keys must be integers, got {k!r}") from None


def from_toml(key: Key, v):
    """A TOML value -> the Python value of the schema type. None stays None (an optional key left unset)."""
    if v is None:
        return None
    t = key.type
    if t == "bool":
        return _bool(key, v)
    if t == "int":
        return _int(key, v)
    if t == "float":
        return _float(key, v)
    if t == "str":
        return _str(key, v)
    if t == "list[float]":
        return _list(key, v, _float)
    if t == "list[int]":
        return _list(key, v, _int)
    if t == "list[str]":
        return _list(key, v, lambda k, x: _str(Key(k.section, k.name, "str", k.layer), x))
    if t == "range":
        r = _list(key, v, _float)
        if len(r) != 2:
            raise ConfigError(f'{key.name} must be two floats [min, max], got {v!r}')
        if r[0] >= r[1]:
            raise ConfigError(f'{key.name} min must be smaller than max, got {v!r}')
        return r
    if t == "map[str,float]":
        return {str(k): _float(key, x) for k, x in _table(key, v).items()}
    if t == "map[int,float]":
        return {_intkey(key, k): _float(key, x) for k, x in _table(key, v).items()}
    if t == "map[str,pair]":
        out = {}
        for k, x in _table(key, v).items():
            p = _list(key, x, _int)
            if len(p) != 2:
                raise ConfigError(f"{key.path}.{k}: expected [stave, chip], got {x!r}")
            out[str(k)] = (p[0], p[1])
        return out
    if t == "map[int,list[str]]":
        return {_intkey(key, k): [str(s) for s in _list(key, x, lambda kk, s: s)] for k, x in _table(key, v).items()}
    if t == "map[int,list[float]]":
        return {_intkey(key, k): _list(key, x, _float) for k, x in _table(key, v).items()}
    if t == "map[str,list[float]]":
        return {str(k): _list(key, x, _float) for k, x in _table(key, v).items()}
    if t == "map[str,map[str,float]]":
        return {str(k): {str(kk): _float(key, xx) for kk, xx in _table(key, x).items()} for k, x in _table(key, v).items()}
    if t == "material":
        out = []
        for it in _list(key, v, lambda k, x: x):
            if not isinstance(it, dict) or set(it) != {"name", "thickness_mm", "X0_mm"}:
                raise ConfigError(f"{key.path}: each item needs exactly name, thickness_mm, X0_mm; got {it!r}")
            out.append({"name": str(it["name"]), "thickness_mm": _float(key, it["thickness_mm"]), "X0_mm": _float(key, it["X0_mm"])})
        return out
    raise ConfigError(f"{key.path}: unknown type {t}")


def to_toml(key: Key, v):
    """A Python value of the schema type -> a TOML-writable value (string table keys, lists for tuples)."""
    if v is None:
        return None
    t = key.type
    if t.startswith("map[int,"):
        return {str(k): (list(x) if isinstance(x, (list, tuple)) else x) for k, x in v.items()}
    if t == "map[str,pair]":
        return {k: list(x) for k, x in v.items()}
    if t == "material":
        return [dict(it) for it in v]
    return v
