"""A faster ``copy.deepcopy`` for documents parsed from JSON.

EOSMAT documents are nested ``dict`` and ``list`` objects holding strings,
numbers, booleans and ``None``. ``copy.deepcopy`` handles them through its
general dispatch, which dominates loading the catalog. :func:`deep_copy`
copies exactly those plain types directly and hands every other object to
``copy.deepcopy`` with the same memo, so its result is the one
``copy.deepcopy`` returns: equal values, independent containers, and shared
or cyclic references reproduced as shared or cyclic.
"""

from __future__ import annotations

import copy
from typing import Any, TypeVar

_T = TypeVar("_T")

# Immutable values that copy.deepcopy returns unchanged. Exact types only: a
# subclass (numpy.float64, an enum, ...) may define its own copy behaviour.
_ATOMIC = frozenset({str, int, float, bool, type(None)})


def deep_copy(value: _T) -> _T:
    """Return what ``copy.deepcopy(value)`` returns, faster for JSON data."""
    if type(value) in _ATOMIC:
        return value
    return _copy(value, {})


def _copy(value: Any, memo: dict[int, Any]) -> Any:
    kind = type(value)
    if kind in _ATOMIC:
        return value
    if kind is dict:
        key = id(value)
        if key in memo:
            return memo[key]
        result: Any = {}
        memo[key] = result
        for name, item in value.items():
            result[name if type(name) is str else _copy(name, memo)] = _copy(item, memo)
        return result
    if kind is list:
        key = id(value)
        if key in memo:
            return memo[key]
        result = []
        memo[key] = result
        append = result.append
        for item in value:
            append(_copy(item, memo))
        return result
    return copy.deepcopy(value, memo)
