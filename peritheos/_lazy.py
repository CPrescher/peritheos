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
moment, so on a free-threaded build nothing is deferred: :func:`defer_attributes`
imports its targets when the module that calls it is imported, as
``import peritheos`` always did before. This depends on the build, not on
whether the GIL is enabled at the moment: a free-threaded build running with
the GIL re-enabled (``PYTHON_GIL=1``, or after importing an extension without
free-threading support) still deadlocks inside SciPy. The deferred path is
used only on regular builds, which always have the GIL.

``os.fork`` waits for a first import in progress here to finish, so a forked
child never inherits the lock held or a SciPy subpackage half-imported through
this module. Other locks that must not be held across a fork, such as the one
building the material catalog, are registered with :func:`hold_across_fork`
and taken by the same hook before the import lock, the order in which a thread
may nest them. A thread that forks while it is itself importing a module such
a first import needs would wait forever; forking during an import is unsafe in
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
# Kept through ``importlib.reload``, which re-runs this file in the same
# namespace, so locks registered by other modules stay registered.
_outer_fork_locks: dict[str, Any] = globals().get("_outer_fork_locks", {})
_held_across_fork: list[Any] = []


def hold_across_fork(name: str, lock: Any) -> None:
    """Hold ``lock`` across ``os.fork``, taking it before the import lock.

    A child forked while another thread held ``lock`` would find it held by a
    thread that does not exist there and wait forever. ``lock`` must be
    reentrant, and a thread holding the import lock here must never wait for
    it. Registering again under the same ``name`` replaces the earlier lock.
    """
    _outer_fork_locks[name] = lock


def _before_fork() -> None:
    held = list(_outer_fork_locks.values())
    for lock in held:
        lock.acquire()
    _lock.acquire()
    _held_across_fork[:] = held


def _after_fork() -> None:
    _lock.release()
    for lock in reversed(_held_across_fork):
        lock.release()
    _held_across_fork.clear()


if hasattr(os, "register_at_fork") and not globals().get("_fork_hooks_registered"):
    # A child forked while another thread held the lock would find it held by
    # a thread that does not exist there, and the module that thread was
    # importing half-initialised. Holding the lock across the fork means no
    # first import here is in progress when it happens. The hooks look up the
    # locks when they run, so a reloaded module keeps the registration.
    os.register_at_fork(
        before=_before_fork,
        after_in_parent=_after_fork,
        after_in_child=_after_fork,
    )
    _fork_hooks_registered = True


def _free_threaded_build() -> bool:
    """Whether this interpreter was built free-threaded, GIL enabled or not."""
    abiflags = getattr(sys, "abiflags", None)
    if abiflags is not None:
        return "t" in abiflags
    # Windows has no sys.abiflags before Python 3.14, and no free-threaded
    # build before 3.13, the first version with sys._is_gil_enabled.
    if not hasattr(sys, "_is_gil_enabled"):
        return False
    import sysconfig

    return bool(sysconfig.get_config_var("Py_GIL_DISABLED"))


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
    access returns what :func:`load` returns. On a free-threaded build every
    target is imported here, before the calling module finishes importing.
    """
    module_name = namespace["__name__"]
    targets = dict(targets)
    if _free_threaded_build():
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
