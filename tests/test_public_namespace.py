"""The public namespace stays what it was when SciPy imports became lazy.

``fixtures/public-namespace.json`` lists, for ``peritheos`` and every public
submodule, ``__all__`` and the public names of ``dir()``, as the package held
them before any import was deferred. Several modules now import a SciPy helper
where it is called; their module attribute must still resolve, to the same
object, and still be listed. Regenerate the file only for an intended API
change, with the repository-only command::

    python tests/test_public_namespace.py --write
"""

from __future__ import annotations

import importlib
import json
import pickle
import pkgutil
import subprocess
import sys
from pathlib import Path

import pytest

BASELINE = Path(__file__).with_name("fixtures") / "public-namespace.json"

# Module attributes whose import is deferred, and the object each must be.
DEFERRED = {
    "peritheos.eos": {"optimize": "scipy.optimize"},
    "peritheos.eos.experimental.maltby_2024": {
        "quad": "scipy.integrate:quad",
        "brentq": "scipy.optimize:brentq",
    },
    "peritheos.eos.finger1981": {
        "quad": "scipy.integrate:quad",
        "brentq": "scipy.optimize:brentq",
    },
    "peritheos.eos.thermal.asymptotic_tabulated": {"brentq": "scipy.optimize:brentq"},
    "peritheos.eos.thermal.debye_anharmonic": {"quad": "scipy.integrate:quad"},
    "peritheos.eos.thermal.debye_tabulated": {"brentq": "scipy.optimize:brentq"},
    "peritheos.eos.thermal.mie_gruneisen": {
        "quad": "scipy.integrate:quad",
        "brentq": "scipy.optimize:brentq",
    },
    "peritheos.eos.thermal.multi_oscillator": {"quad": "scipy.integrate:quad"},
    "peritheos.eos.thermal.sound_velocity_debye": {
        "quad": "scipy.integrate:quad",
        "brentq": "scipy.optimize:brentq",
    },
    "peritheos.eos.thermal.variable_q": {"quad": "scipy.integrate:quad"},
    "peritheos.materials": {"ndtri": "scipy.special:ndtri"},
    "peritheos.uncertainty": {"norm": "scipy.stats:norm"},
}


def public_namespace() -> dict:
    """``__all__`` and public ``dir()`` names of every public module."""
    import peritheos

    names = sorted(
        info.name
        for info in pkgutil.walk_packages(peritheos.__path__, "peritheos.")
        if not any(part.startswith("_") for part in info.name.split("."))
        and not info.name.startswith("peritheos.data")
    )
    modules = {name: importlib.import_module(name) for name in names}
    modules["peritheos"] = peritheos
    return {
        name: {
            "all": list(module.__all__) if hasattr(module, "__all__") else None,
            "dir": [item for item in dir(module) if not item.startswith("_")],
        }
        for name, module in sorted(modules.items())
    }


def _namespace_in_fresh_interpreter() -> dict:
    # A fresh process, so the names do not depend on what other tests imported.
    output = subprocess.run(
        [sys.executable, __file__, "--print"],
        check=True,
        capture_output=True,
        encoding="utf-8",
    ).stdout
    return json.loads(output)


def test_public_names_match_the_baseline():
    # __all__ is exact; dir() may gain names but must not lose any.
    baseline = json.loads(BASELINE.read_text(encoding="utf-8"))
    current = _namespace_in_fresh_interpreter()
    assert set(baseline) <= set(current)
    for module, expected in baseline.items():
        assert current[module]["all"] == expected["all"], module
        missing = sorted(set(expected["dir"]) - set(current[module]["dir"]))
        assert not missing, (module, missing)


def test_every_public_name_imports_from_the_package():
    import peritheos

    for name in peritheos.__all__:
        exec(f"from peritheos import {name}", {})
        assert getattr(peritheos, name) is not None


def test_deferred_attributes_resolve_to_the_scipy_objects():
    for module_name, targets in DEFERRED.items():
        module = importlib.import_module(module_name)
        for name, target in targets.items():
            source, _, attribute = target.partition(":")
            expected = importlib.import_module(source)
            if attribute:
                expected = getattr(expected, attribute)
            assert getattr(module, name) is expected
            assert name in dir(module)
            namespace: dict = {}
            exec(f"from {module_name} import {name}", namespace)
            assert namespace[name] is expected
        missing = "not_an_attribute_of_this_module"
        try:
            getattr(module, missing)
        except AttributeError as error:
            assert str(error) == (
                f"module {module_name!r} has no attribute {missing!r}"
            )
        else:
            raise AssertionError(f"{module_name}.{missing} resolved")


def test_import_defers_the_scipy_subpackages():
    # Without the GIL nothing is deferred (see peritheos._lazy).
    code = (
        "import sys, peritheos, peritheos.uncertainty, peritheos.eos.thermal\n"
        "print(getattr(sys, '_is_gil_enabled', lambda: True)(), sorted(m for m in "
        "('scipy.optimize', 'scipy.integrate', 'scipy.stats', 'scipy.special') "
        "if m in sys.modules))"
    )
    output = subprocess.run(
        [sys.executable, "-c", code], check=True, capture_output=True, encoding="utf-8"
    ).stdout
    assert output.strip() in (
        "True []",
        "False ['scipy.integrate', 'scipy.optimize', 'scipy.special', 'scipy.stats']",
    )


def test_type_checkers_see_the_deferred_attributes(tmp_path):
    # Each module declares its deferred names under TYPE_CHECKING, so a
    # downstream import of one type-checks as it did when it was imported eagerly.
    mypy = pytest.importorskip("mypy.api")
    lines = [
        f"from {module} import {', '.join(sorted(targets))}"
        for module, targets in DEFERRED.items()
    ]
    snippet = tmp_path / "downstream.py"
    snippet.write_text("\n".join(lines) + "\n", encoding="utf-8")
    config = tmp_path / "mypy.ini"  # not the repository's configuration
    config.write_text("[mypy]\n", encoding="utf-8")
    report, errors, status = mypy.run(
        [
            "--config-file",
            str(config),
            "--cache-dir",
            str(tmp_path / "cache"),
            "--follow-imports",
            "silent",
            str(snippet),
        ]
    )
    assert status == 0, report + errors


def test_picklable_public_objects_round_trip():
    # Objects holding a native Rust EOS (BM3, a fit result, a catalog Material)
    # have never been picklable; these always were and still are.
    import numpy as np

    from peritheos.eos.experimental import Maltby2024Published
    from peritheos.eos.maltby2024 import Maltby2024
    from peritheos.eos.rt import BM3
    from peritheos.fitting import fit_rt_eos

    volumes = np.linspace(52.0, 74.0, 12)
    truth = BM3(74.7, 160.2, 4.03)
    fit = fit_rt_eos(
        BM3,
        volumes,
        truth.pressure(volumes) + 0.05 * np.sin(np.arange(12)),
        initial={"V0": 75.0, "K0": 150.0, "K0_prime": 4.0},
        pressure_sigma=0.05,
        absolute_sigma=True,
    )
    prediction = fit.eos_uncertainty().pressure(volumes[:4], confidence=0.9)
    copy = pickle.loads(pickle.dumps(prediction))
    for name in ("value", "standard_error", "lower", "upper", "covariance"):
        assert np.array_equal(getattr(copy, name), getattr(prediction, name))
    assert copy.assumptions == prediction.assumptions

    model = Maltby2024(12)
    copy = pickle.loads(pickle.dumps(model))
    assert copy.pressure(2.2, 80.0) == model.pressure(2.2, 80.0)
    published = Maltby2024Published(12)
    state = pickle.loads(pickle.dumps(published)).__dict__
    # The derived root travels with the object, as when it was solved eagerly.
    assert list(state) == [
        "shell_cutoff_squared",
        "_shells",
        "_populations",
        "sigma_angstrom",
    ]
    assert state["sigma_angstrom"] == Maltby2024Published(12).sigma_angstrom


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        text = json.dumps(public_namespace(), indent=1, ensure_ascii=False)
        BASELINE.write_bytes((text + "\n").encode("utf-8"))
    elif sys.argv[1:] == ["--print"]:
        print(json.dumps(public_namespace()))
    else:
        raise SystemExit("usage: test_public_namespace.py --write | --print")
