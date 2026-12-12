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

That lock cannot cover code outside Peritheos that imports SciPy at the same
moment, so on a free-threaded interpreter running without the GIL nothing is
deferred: :func:`defer_attributes` imports its targets when the module that
calls it is imported, as ``import peritheos`` always did before. The deferred
path is used only while the GIL is enabled.

``os.fork`` waits for a first import in progress here to finish, so a forked
child never inherits the lock held or a SciPy subpackage half-imported through
this module. A thread that forks while it is itself importing a module such a
first import needs would wait forever; forking during an import is unsafe in
general and Peritheos does not do it.
"""

from __future__ import annotations

import os
import sys
import threading
from importlib import import_module
from typing import Any, Mapping, MutableMapping

_lock = threading.RLock()
_imported: set[str] = set()

if hasattr(os, "register_at_fork"):
    # A child forked while another thread held the lock would find it held by
    # a thread that does not exist there, and the module that thread was
    # importing half-initialised. Holding the lock across the fork means no
    # first import here is in progress when it happens.
    os.register_at_fork(
        before=_lock.acquire,
        after_in_parent=_lock.release,
        after_in_child=_lock.release,
    )


def _gil_disabled() -> bool:
    """Whether this is a free-threaded interpreter running without the GIL."""
    is_gil_enabled = getattr(sys, "_is_gil_enabled", None)
    return is_gil_enabled is not None and not is_gil_enabled()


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
    access returns what :func:`load` returns. Without the GIL every target is
    imported here, before the calling module finishes importing.
    """
    module_name = namespace["__name__"]
    targets = dict(targets)
    if _gil_disabled():
        for target in targets.values():
            load(target)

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
