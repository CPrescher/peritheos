"""Time what a user or an interactive application waits for.

Start-up and catalog steps run in fresh interpreters, because their cost is a
first-use cost: importing the package, building the catalog, reading audit
sidecars. Evaluation, fitting and display steps run warm in this process.
Every figure is a median over ``--repeats`` runs; the samples are kept so a
noisy run can be recognised.
"""

from __future__ import annotations

import argparse
import json
import platform
import statistics
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Callable

# Each fresh-interpreter step is ``setup`` (untimed) followed by ``first``
# (timed), then ``first`` again (timed, the warm repeat).
_IMPORT = "import peritheos"
_FRESH_STEPS: dict[str, tuple[str, str]] = {
    "import_peritheos": ("", _IMPORT),
    "list_materials": (_IMPORT, "peritheos.list_materials()"),
    "get_material": (_IMPORT, "peritheos.get_material('gold')"),
    "search_materials_text": (
        _IMPORT + "; peritheos.list_materials()",
        "peritheos.search_materials('MgO')",
    ),
    "search_materials_formula": (
        _IMPORT + "; peritheos.list_materials()",
        "peritheos.search_materials(formula='MgO')",
    ),
    "material_summary_one": (
        _IMPORT + "; m = peritheos.get_material('gold')",
        "m.summary()",
    ),
    "material_summary_all": (
        _IMPORT + "; ms = peritheos.list_materials()",
        "[m.summary() for m in ms]",
    ),
    "material_overviews_all": (
        _IMPORT + "; peritheos.list_materials()",
        "list(peritheos.material_overviews())",
    ),
    "material_overviews_all_with_audit": (
        _IMPORT + "; ms = peritheos.list_materials()",
        "[m.overview(include_audit=True) for m in ms]",
    ),
    "document_one_v3_with_audit": (
        _IMPORT,
        "peritheos.get_material_document('gold')",
    ),
    "document_one_native_without_audit": (
        _IMPORT,
        "peritheos.get_material_document("
        "'gold', format_version=None, include_audit=False)",
    ),
    "documents_all_v3_with_audit": (
        _IMPORT + "; ids = peritheos.list_material_documents()",
        "[peritheos.get_material_document(i) for i in ids]",
    ),
    "documents_all_native_without_audit": (
        _IMPORT + "; ids = peritheos.list_material_documents()",
        "[peritheos.get_material_document("
        "i, format_version=None, include_audit=False) for i in ids]",
    ),
    "list_eos_record_documents": (_IMPORT, "peritheos.list_eos_record_documents()"),
    "get_eos_record_document": (
        _IMPORT,
        "peritheos.get_eos_record_document('gold_fei_2007_vinet_2')",
    ),
    "first_native_pressure": (
        _IMPORT + "; r = peritheos.get_eos_record('gold_fei_2007_vinet_2')",
        "r.pressure(70.0, 1500.0)",
    ),
    "first_native_volume": (
        _IMPORT + "; r = peritheos.get_eos_record('gold_fei_2007_vinet_2')",
        "r.volume(30.0, 1500.0)",
    ),
}

_FRESH_TEMPLATE = """
import json, sys, time
{setup}
started = time.perf_counter()
{first}
middle = time.perf_counter()
{first}
ended = time.perf_counter()
try:
    import resource
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak /= 1024 * 1024 if sys.platform == "darwin" else 1024
except ImportError:  # not on Windows
    peak = None
print(json.dumps({{"first": middle - started, "again": ended - middle,
                  "peak_rss_mib": peak,
                  "modules": len(sys.modules),
                  "scipy_modules": sum(n.split(".")[0] == "scipy" for n in sys.modules)}}))
"""


def _summary(samples: list[float]) -> dict[str, Any]:
    return {
        "median_seconds": statistics.median(samples),
        "minimum_seconds": min(samples),
        "maximum_seconds": max(samples),
        "samples_seconds": samples,
    }


def _fresh(repeats: int, names: list[str] | None) -> dict[str, Any]:
    results: dict[str, Any] = {}
    for name, (setup, first) in _FRESH_STEPS.items():
        if names and name not in names:
            continue
        code = _FRESH_TEMPLATE.format(setup=setup, first=first)
        runs = []
        for _ in range(repeats):
            completed = subprocess.run(
                [sys.executable, "-c", code],
                check=True,
                capture_output=True,
                encoding="utf-8",
            )
            runs.append(json.loads(completed.stdout))
        results[name] = {
            "first": _summary([run["first"] for run in runs]),
            "again": _summary([run["again"] for run in runs]),
            "peak_rss_mib": runs[-1]["peak_rss_mib"],
            "modules": runs[-1]["modules"],
            "scipy_modules": runs[-1]["scipy_modules"],
        }
        print(
            f"{name}: first {results[name]['first']['median_seconds']:.4f} s, "
            f"again {results[name]['again']['median_seconds']:.6f} s",
            file=sys.stderr,
        )
    return results


def _processes(repeats: int) -> dict[str, Any]:
    """Whole-process wall time, interpreter start-up included."""
    commands = {
        "python_pass": ["-c", "pass"],
        "python_import_numpy": ["-c", "import numpy"],
        "python_import_peritheos": ["-c", "import peritheos"],
        "cli_list": ["-m", "peritheos", "list"],
        "cli_show": ["-m", "peritheos", "show", "gold"],
    }
    results = {}
    for name, arguments in commands.items():
        samples = []
        for _ in range(repeats):
            started = time.perf_counter()
            subprocess.run(
                [sys.executable, *arguments],
                check=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
            samples.append(time.perf_counter() - started)
        results[name] = _summary(samples)
        print(f"{name}: {results[name]['median_seconds']:.4f} s", file=sys.stderr)
    return results


def _time(operation: Callable[[], Any], repeats: int) -> dict[str, Any]:
    operation()
    samples = []
    for _ in range(repeats):
        started = time.perf_counter()
        operation()
        samples.append(time.perf_counter() - started)
    return _summary(samples)


def _loop(operation: Callable[[], Any], count: int) -> Callable[[], None]:
    def run() -> None:
        for _ in range(count):
            operation()

    return run


def _evaluation(repeats: int, quick: bool) -> dict[str, Any]:
    """Native and pure-Python paths over scalar calls and array sizes."""
    import numpy as np

    from peritheos.eos.rt import BM3, Holzapfel, Vinet
    from peritheos.eos.thermal import (
        MieGruneisenDebye,
        MieGruneisenEinstein,
        MultiOscillatorGruneisenThermalEOS,
    )

    # A subclass is not an exact native type, so it runs the Python formulas.
    def python_path(model: Any) -> Any:
        subclass = type(f"Python{type(model).__name__}", (type(model),), {})
        return _rebuild(subclass, model)

    def _rebuild(subclass: type, model: Any) -> Any:
        values = model.parameter_values(include_reference=False)
        values.update(model.configuration_values())
        if hasattr(model, "rt_eos"):
            return subclass(model.rt_eos, **values)
        return subclass(**values)

    bm3 = BM3(74.7, 160.2, 4.03)
    vinet = Vinet(74.698, 160.64, 4.221)
    debye = MieGruneisenDebye(bm3, Tr=300.0, theta0=761.0, gamma0=1.431, q=0.29, n=2.0)
    einstein = MieGruneisenEinstein(
        bm3, Tr=300.0, theta0=600.0, gamma0=1.431, q=0.29, n=2.0
    )
    import peritheos

    multi = peritheos.get_eos_record("aluminum_sokolova_2013_holzapfel_2").eos
    assert isinstance(multi, MultiOscillatorGruneisenThermalEOS)
    assert isinstance(multi.rt_eos, Holzapfel)

    isothermal = {"BM3": bm3, "Vinet": vinet}
    thermal = {
        "MieGruneisenDebye": debye,
        "MieGruneisenEinstein": einstein,
        "MultiOscillator": multi,
    }
    sizes = (1, 100, 10_000) if quick else (1, 100, 10_000, 1_000_000)
    scalar_calls = 200 if quick else 2_000
    results: dict[str, Any] = {}

    def record(name: str, operation: Callable[[], Any], size: int) -> None:
        count = max(1, min(repeats, 3)) if size >= 10_000 else repeats
        try:
            results[name] = _time(operation, count)
        except Exception as error:  # a model may not offer a quantity
            results[name] = {"unavailable": f"{type(error).__name__}: {error}"}

    for label, model in isothermal.items():
        for path, instance in (("native", model), ("python", python_path(model))):
            v0 = model.V0
            for quantity in ("pressure", "bulk_modulus", "volume"):
                method = getattr(instance, quantity)
                scalar = 30.0 if quantity == "volume" else 0.85 * v0
                record(
                    f"{label}.{quantity}.{path}.scalar_loop_{scalar_calls}",
                    _loop(lambda m=method, x=scalar: m(x), scalar_calls),
                    1,
                )
                for size in sizes:
                    if quantity == "volume" and (
                        size > 10_000 or (path == "python" and size > 100)
                    ):
                        continue
                    values = (
                        np.linspace(0.0, 150.0, size)
                        if quantity == "volume"
                        else np.linspace(0.6 * v0, v0, size)
                    )
                    record(
                        f"{label}.{quantity}.{path}.array_{size}",
                        lambda m=method, x=values: m(x),
                        size,
                    )

    for label, model in thermal.items():
        slow = label == "MultiOscillator"
        paths = [("native", model)]
        if not slow:
            paths.append(("python", python_path(model)))
        v0 = model.rt_eos.V0
        for path, instance in paths:
            for quantity in ("pressure", "thermal_pressure", "bulk_modulus", "volume"):
                method = getattr(instance, quantity)
                first = 30.0 if quantity == "volume" else 0.85 * v0
                calls = scalar_calls // (20 if slow or path == "python" else 1)
                record(
                    f"{label}.{quantity}.{path}.scalar_loop_{max(calls, 5)}",
                    _loop(lambda m=method, x=first: m(x, 1500.0), max(calls, 5)),
                    1,
                )
                for size in sizes:
                    limit = 100 if (slow or path == "python") else 10_000
                    if quantity == "volume":
                        limit = min(limit, 10_000)
                    elif not slow and path == "native":
                        limit = 1_000_000
                    if size > limit:
                        continue
                    left = (
                        np.linspace(0.0, 150.0, size)
                        if quantity == "volume"
                        else np.linspace(0.6 * v0, v0, size)
                    )
                    right = np.linspace(300.0, 3000.0, size)
                    record(
                        f"{label}.{quantity}.{path}.array_{size}",
                        lambda m=method, x=left, t=right: m(x, t),
                        size,
                    )

    # The interactive-tool pattern: one bundled record, one state at a time.
    for identifier, arguments in (
        ("mgo_b1_tange_2009_vinet", (70.0, 1500.0)),
        ("gold_fei_2007_vinet_2", (60.0, 1500.0)),
    ):
        try:
            bundled = peritheos.get_eos_record(identifier)
        except Exception:
            continue
        record(
            f"record.{identifier}.pressure.scalar_loop_{scalar_calls}",
            _loop(lambda r=bundled, a=arguments: r.pressure(*a), scalar_calls),
            1,
        )
        record(
            f"record.{identifier}.volume.scalar_loop_{scalar_calls}",
            _loop(lambda r=bundled: r.volume(30.0, 1500.0), scalar_calls),
            1,
        )
    for name, result in results.items():
        if "median_seconds" in result:
            print(f"{name}: {result['median_seconds']:.6f} s", file=sys.stderr)
    return results


def _fitting(repeats: int, quick: bool) -> dict[str, Any]:
    import numpy as np

    from peritheos.eos.rt import BM3
    from peritheos.eos.thermal import MieGruneisenDebye
    from peritheos.fitting import fit_rt_eos, fit_thermal_eos

    points = 20 if quick else 60
    truth = BM3(74.7, 160.2, 4.03)
    volumes = np.linspace(52.0, 74.0, points)
    wiggle = 0.05 * np.sin(np.arange(points))
    pressures = truth.pressure(volumes) + wiggle

    thermal_truth = MieGruneisenDebye(
        truth, Tr=300.0, theta0=761.0, gamma0=1.431, q=0.29, n=2.0
    )
    temperatures = np.tile(np.linspace(300.0, 2500.0, 5), points // 5)
    thermal_pressures = thermal_truth.pressure(volumes, temperatures) + wiggle

    fit = fit_rt_eos(
        BM3,
        volumes,
        pressures,
        initial={"V0": 75.0, "K0": 150.0, "K0_prime": 4.0},
        pressure_sigma=0.05,
        absolute_sigma=True,
    )
    uncertainty = fit.eos_uncertainty()
    states = np.linspace(55.0, 74.0, 200)
    samples = 200 if quick else 2_000

    workloads: dict[str, Callable[[], Any]] = {
        f"fit_pv_bm3_{points}_points": lambda: fit_rt_eos(
            BM3,
            volumes,
            pressures,
            initial={"V0": 75.0, "K0": 150.0, "K0_prime": 4.0},
            pressure_sigma=0.05,
            absolute_sigma=True,
        ),
        f"fit_pv_bm3_errors_in_volume_{points}_points": lambda: fit_rt_eos(
            BM3,
            volumes,
            pressures,
            initial={"V0": 75.0, "K0": 150.0, "K0_prime": 4.0},
            pressure_sigma=0.05,
            volume_sigma=0.02,
            absolute_sigma=True,
        ),
        f"fit_pvt_mgd_{points}_points": lambda: fit_thermal_eos(
            MieGruneisenDebye,
            truth,
            volumes,
            temperatures,
            thermal_pressures,
            initial={"gamma0": 1.3, "q": 0.5},
            fixed={"Tr": 300.0, "theta0": 761.0, "n": 2.0},
            pressure_sigma=0.05,
            absolute_sigma=True,
        ),
        "uncertainty_linear_pressure_200_states": lambda: uncertainty.pressure(states),
        f"uncertainty_monte_carlo_pressure_{samples}_samples": lambda: (
            uncertainty.pressure(
                states[:20], method="monte_carlo", sample_count=samples, random_state=7
            )
        ),
    }
    results = {}
    for name, operation in workloads.items():
        try:
            results[name] = _time(operation, repeats)
            print(f"{name}: {results[name]['median_seconds']:.6f} s", file=sys.stderr)
        except Exception as error:
            results[name] = {"unavailable": f"{type(error).__name__}: {error}"}
            print(f"{name}: {results[name]['unavailable']}", file=sys.stderr)
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument(
        "--sections",
        default="processes,fresh,evaluation,fitting",
        help="comma-separated: processes, fresh, evaluation, fitting",
    )
    parser.add_argument("--steps", help="comma-separated fresh-interpreter steps")
    parser.add_argument("--output", type=Path)
    options = parser.parse_args()
    if options.repeats < 1:
        parser.error("--repeats must be positive")
    sections = set(options.sections.split(","))

    import numpy
    import scipy

    import peritheos
    from peritheos import _rust

    payload: dict[str, Any] = {
        "schema_version": 1,
        "quick": options.quick,
        "repeats": options.repeats,
        "environment": {
            "peritheos": peritheos.__version__,
            "peritheos_location": str(Path(peritheos.__file__).parent),
            "python": platform.python_version(),
            "numpy": numpy.__version__,
            "scipy": scipy.__version__,
            "platform": platform.platform(),
            "machine": platform.machine(),
            "native_extension": _rust.__file__,
        },
    }
    if "processes" in sections:
        payload["processes"] = _processes(options.repeats)
    if "fresh" in sections:
        steps = options.steps.split(",") if options.steps else None
        payload["fresh_interpreter"] = _fresh(options.repeats, steps)
    if "evaluation" in sections:
        payload["evaluation"] = _evaluation(options.repeats, options.quick)
    if "fitting" in sections:
        payload["fitting"] = _fitting(options.repeats, options.quick)
    serialized = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    if options.output is not None:
        options.output.parent.mkdir(parents=True, exist_ok=True)
        options.output.write_bytes(serialized.encode("utf-8"))
    else:
        print(serialized, end="")


if __name__ == "__main__":
    main()
