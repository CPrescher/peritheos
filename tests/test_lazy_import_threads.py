"""Concurrent first use of the deferred SciPy imports.

Each run starts a fresh interpreter, so every thread makes its first call
while nothing has been called before. A thread must only ever see a complete
module or function, and every result must equal the one computed afterwards
in order. On a regular (GIL) build the SciPy subpackages are not imported yet
and each thread hits a lazy path behind the import lock in
``peritheos._lazy``. On a free-threaded build ``import peritheos`` imports
them, as it did before they were deferred, because the lock cannot serialise
imports made by code outside Peritheos; without that, the second test stops
with SciPy's subpackages in a ``_DeadlockError`` on most runs. That holds with
the GIL re-enabled on such a build too, so there the tests also run with
``PYTHON_GIL=1``.
"""

from __future__ import annotations

import os
import subprocess
import sys
import sysconfig

import pytest

FREE_THREADED = bool(sysconfig.get_config_var("Py_GIL_DISABLED"))
# Environments for each run: a free-threaded build also runs with the GIL
# re-enabled, which must not bring back the deferred path.
GIL_MODES = [{}] + ([{"PYTHON_GIL": "1"}] if FREE_THREADED else [])


def run_script(script, *args, gil_mode=None):
    return subprocess.run(
        [sys.executable, "-c", script, *args],
        capture_output=True,
        encoding="utf-8",
        env={**os.environ, **(gil_mode or {})},
        timeout=300,
    )


SCRIPT = r"""
import importlib
import sys
import sysconfig
import threading
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import peritheos
from peritheos.eos.experimental import Maltby2024Published
from peritheos.eos.maltby2024 import Maltby2024
from peritheos.eos.rt import BM3
from peritheos.eos.thermal.mie_gruneisen import _debye_function_3
from peritheos.uncertainty import EOSUncertainty

lazy = ("scipy.optimize", "scipy.integrate", "scipy.stats", "scipy.special")
loaded = [name for name in lazy if name in sys.modules]
free_threaded = bool(sysconfig.get_config_var("Py_GIL_DISABLED"))
assert loaded == (list(lazy) if free_threaded else []), (free_threaded, loaded)

published = Maltby2024Published(12)
uncertainty = EOSUncertainty(
    BM3(74.7, 160.2, 4.03), parameter_errors={"V0": 0.1, "K0": 2.0, "K0_prime": 0.1}
)


def attribute(module, name):
    return lambda: getattr(importlib.import_module(module), name)


tasks = [
    attribute("peritheos.uncertainty", "norm"),
    attribute("peritheos.eos", "optimize"),
    attribute("peritheos.eos.thermal.mie_gruneisen", "brentq"),
    attribute("peritheos.eos.thermal.mie_gruneisen", "quad"),
    attribute("peritheos.eos.finger1981", "quad"),
    attribute("peritheos.materials", "ndtri"),
    lambda: published.sigma_angstrom,
    lambda: float(_debye_function_3(np.float64(7.5))),
    lambda: Maltby2024(12).volume(0.5, 80.0),
    lambda: uncertainty.pressure(np.array([60.0, 70.0]), confidence=0.9).lower.tolist(),
    lambda: peritheos.eos.solve_volume(lambda v: 160.2 * (74.7 / v - 1.0), 20.0, 74.7),
]
workers = 4 * len(tasks)
barrier = threading.Barrier(workers)


def run(index):
    barrier.wait()
    return index % len(tasks), tasks[index % len(tasks)]()


with ThreadPoolExecutor(workers) as pool:
    results = list(pool.map(run, range(workers)))
expected = [task() for task in tasks]
for index, value in results:
    assert value is expected[index] or value == expected[index], (index, value)
print("ok", getattr(sys, "_is_gil_enabled", lambda: True)())
"""


@pytest.mark.parametrize("gil_mode", GIL_MODES, ids=str)
def test_concurrent_first_use_of_deferred_imports(gil_mode):
    for _ in range(3):
        result = run_script(SCRIPT, gil_mode=gil_mode)
        assert result.returncode == 0, result.stderr
        assert result.stdout.startswith("ok"), result.stdout


# Seven threads make their first Peritheos call while one more thread, standing
# for user code, imports SciPy subpackages itself; a barrier releases them
# together. The lock in ``peritheos._lazy`` does not cover the user import.
USER_IMPORT_SCRIPT = r"""
import threading

import numpy as np

import peritheos
import peritheos.eos
import peritheos.eos.thermal.mie_gruneisen as mie_gruneisen
from peritheos.eos.rt import BM3
from peritheos.uncertainty import EOSUncertainty

uncertainty = EOSUncertainty(
    BM3(74.7, 160.2, 4.03), parameter_errors={"V0": 0.1, "K0": 2.0, "K0_prime": 0.1}
)
calls = [
    lambda: uncertainty.pressure(np.array([60.0, 70.0]), confidence=0.9),
    lambda: peritheos.eos.solve_volume(lambda v: 160.2 * (74.7 / v - 1.0), 20.0, 74.7),
    lambda: mie_gruneisen.quad(lambda x: x, 0.0, 1.0),
]
barrier = threading.Barrier(8)
errors = []


def first_call(call):
    barrier.wait()
    try:
        call()
    except BaseException as error:
        errors.append(repr(error))


def user_import():
    barrier.wait()
    try:
        import scipy.integrate
        import scipy.optimize
        import scipy.stats
    except BaseException as error:
        errors.append(repr(error))


threads = [threading.Thread(target=first_call, args=(calls[i % 3],)) for i in range(7)]
threads.append(threading.Thread(target=user_import))
for thread in threads:
    thread.start()
for thread in threads:
    thread.join()
assert not errors, errors
print("ok")
"""


@pytest.mark.parametrize("gil_mode", GIL_MODES, ids=str)
def test_first_use_while_user_code_imports_scipy(gil_mode):
    for _ in range(5):
        result = run_script(USER_IMPORT_SCRIPT, gil_mode=gil_mode)
        assert result.returncode == 0, result.stderr
        assert result.stdout == "ok\n", result.stdout


# A thread holds the first import of a slow module while the main thread forks.
# The fork must wait for that import, so the child can still load through
# ``peritheos._lazy`` instead of waiting forever on a lock held by a thread
# that does not exist there.
FORK_SCRIPT = r"""
import os
import sys
import threading
import time
import warnings

from peritheos import _lazy

# Python 3.12+ warns that forking a multi-threaded process may deadlock.
warnings.simplefilter("ignore", DeprecationWarning)
sys.path.insert(0, sys.argv[1])
started = threading.Event()
sys.modules["builtins"].lazy_import_started = started
loader = threading.Thread(target=_lazy.load, args=("slow_first_import:value",))
loader.start()
assert started.wait(60)
pid = os.fork()
if pid == 0:
    try:
        os._exit(0 if _lazy.load("slow_first_import:value") == 42 else 1)
    except BaseException:
        os._exit(2)
loader.join()
deadline = time.monotonic() + 60
while time.monotonic() < deadline:
    done, status = os.waitpid(pid, os.WNOHANG)
    if done:
        print("child", os.waitstatus_to_exitcode(status))
        break
    time.sleep(0.05)
else:
    os.kill(pid, 9)
    print("child hung")
"""

SLOW_MODULE = """
import builtins
import time

builtins.lazy_import_started.set()
time.sleep(1.0)
value = 42
"""


@pytest.mark.skipif(not hasattr(os, "fork"), reason="needs os.fork")
def test_fork_waits_for_a_first_import_in_progress(tmp_path):
    (tmp_path / "slow_first_import.py").write_bytes(SLOW_MODULE.encode("utf-8"))
    result = run_script(FORK_SCRIPT, str(tmp_path))
    assert result.returncode == 0, result.stderr
    assert result.stdout == "child 0\n", result.stdout
