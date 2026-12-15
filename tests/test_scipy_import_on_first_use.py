"""``import peritheos`` leaves SciPy's solver subpackages for first use."""

from __future__ import annotations

import subprocess
import sys
import textwrap

import numpy as np
from scipy.special import ndtri
from scipy.stats import norm

DEFERRED = (
    "scipy.integrate",
    "scipy.linalg",
    "scipy.optimize",
    "scipy.sparse",
    "scipy.special",
    "scipy.stats",
)


def _run(code: str) -> str:
    completed = subprocess.run(
        [sys.executable, "-c", textwrap.dedent(code)],
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=300,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    return completed.stdout


def test_import_peritheos_does_not_load_scipy_solver_subpackages():
    loaded = _run(
        f"""
        import sys
        import peritheos
        print(sorted(m for m in {DEFERRED!r} if m in sys.modules))
        """
    )
    assert loaded.strip() == "[]"


def test_first_uses_from_several_threads_load_scipy_once_without_error():
    # Separate first imports of scipy.optimize and scipy.integrate from two
    # threads can raise _DeadlockError on Python 3.14; peritheos loads both
    # through one module so concurrent first calls wait for each other.
    output = _run(
        """
        import threading

        from peritheos.eos import solve_volume
        from peritheos.eos.thermal.mie_gruneisen import _debye_function_3

        barrier = threading.Barrier(8)
        errors = []

        def integrate():
            barrier.wait()
            _debye_function_3(2.0)

        def solve():
            barrier.wait()
            solve_volume(lambda volume: 10.0 * (10.0 - volume), 1.0, 10.0)

        def run(task):
            try:
                task()
            except BaseException as error:
                errors.append(repr(error))

        threads = [
            threading.Thread(target=run, args=(integrate if i % 2 else solve,))
            for i in range(8)
        ]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join()
        print(errors)
        """
    )
    assert output.strip() == "[]"


def test_normal_quantile_matches_scipy_stats():
    confidence = np.array([0.5, 0.6827, 0.9, 0.95, 0.99, 0.999999])
    quantile = (1.0 + confidence) / 2.0
    assert np.array_equal(ndtri(quantile), norm.ppf(quantile))
