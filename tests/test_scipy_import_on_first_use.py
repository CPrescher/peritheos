"""``import peritheos`` leaves SciPy's solver subpackages for first use."""

from __future__ import annotations

import ast
import subprocess
import sys
import textwrap
from pathlib import Path

import numpy as np
from scipy.special import ndtri
from scipy.stats import norm

PACKAGE = Path(__file__).resolve().parents[1] / "peritheos"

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


def _scipy_imports(path: Path) -> list[str]:
    """Return each SciPy module an import statement in ``path`` names."""
    tree = ast.parse(path.read_text(encoding="utf-8"), str(path))
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            modules = [alias.name for alias in node.names]
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
            # ``from scipy import constants`` names scipy.constants.
            modules = [
                f"{node.module}.{alias.name}" if node.module == "scipy" else node.module
                for alias in node.names
            ]
        else:
            continue
        found.extend(
            f"{module} (line {node.lineno})"
            for module in modules
            if module == "scipy" or module.startswith("scipy.")
        )
    return found


def test_only_the_solver_module_imports_scipy_beyond_constants():
    # Any other SciPy import, even one inside a function, can deadlock against
    # a first import of _scipy_solvers in another thread on Python 3.14.
    offending = {
        path.relative_to(PACKAGE.parent).as_posix(): [
            name
            for name in _scipy_imports(path)
            if not name.startswith(("scipy.constants ", "scipy.constants."))
        ]
        for path in sorted(PACKAGE.rglob("*.py"))
        if path.name != "_scipy_solvers.py"
    }
    assert {path: names for path, names in offending.items() if names} == {}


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
