"""Concurrent first use of the deferred SciPy imports.

Each run starts a fresh interpreter, so every thread hits a lazy path while
nothing behind it has been imported yet. On a free-threaded build the threads
really run in parallel. A thread must only ever see a complete module or
function, and every result must equal the one computed afterwards in order.
Without the import lock in ``peritheos._lazy`` the free-threaded build stops
with SciPy's subpackages in a ``_DeadlockError``.
"""

from __future__ import annotations

import subprocess
import sys

SCRIPT = r"""
import importlib
import sys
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
assert not [name for name in lazy if name in sys.modules]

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


def test_concurrent_first_use_of_deferred_imports():
    for _ in range(3):
        result = subprocess.run(
            [sys.executable, "-c", SCRIPT], capture_output=True, encoding="utf-8"
        )
        assert result.returncode == 0, result.stderr
        assert result.stdout.startswith("ok"), result.stdout
