"""SciPy subpackages imported on first use instead of with ``import peritheos``.

``import peritheos`` must not pay for SciPy subpackages that only a few
calculations use. A function that needs one calls :func:`load` where it is
used, and its module registers the name with :func:`defer_attributes`, so the
attribute the module used to hold at import time still resolves and still
appears in ``dir()``.

First imports run one at a time. Concurrent first imports of different SciPy
subpackages from several threads can otherwise stop with a ``_DeadlockError``
on free-threaded Python, as the subpackages import each other's compiled
modules while they initialise.
"""

from __future__ import annotations

import threading
from importlib import import_module
from typing import Any, Mapping, MutableMapping

_lock = threading.RLock()
_imported: set[str] = set()


def load(target: str) -> Any:
    """Return ``"package.module"`` or ``"package.module:attribute"``.

    The module is fully imported before anything is returned.
    """
    source, _, attribute = target.partition(":")
    if source in _imported:
        module = import_module(source)
    else:
        with _lock:
            module = import_module(source)
            _imported.add(source)
    return getattr(module, attribute) if attribute else module


def defer_attributes(
    namespace: MutableMapping[str, Any], targets: Mapping[str, str]
) -> None:
    """Give a module a ``__getattr__`` and ``__dir__`` resolving ``targets``.

    Call it as ``defer_attributes(globals(), {...})`` with targets in the form
    :func:`load` takes. Nothing is stored in the module namespace, so every
    access returns what :func:`load` returns.
    """
    module_name = namespace["__name__"]
    targets = dict(targets)

    def __getattr__(name: str) -> Any:
        try:
            target = targets[name]
        except KeyError:
            raise AttributeError(
                f"module {module_name!r} has no attribute {name!r}"
            ) from None
        return load(target)

    def __dir__() -> list[str]:
        return sorted(set(namespace) | set(targets))

    namespace["__getattr__"] = __getattr__
    namespace["__dir__"] = __dir__
