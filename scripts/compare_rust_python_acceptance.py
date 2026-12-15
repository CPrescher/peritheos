#!/usr/bin/env python3
"""List inputs that the Rust crate and the Python package accept differently.

Repository-only maintenance check; it needs a Rust toolchain. For every
bundled material file and a set of small synthetic EOSMAT documents it records
whether each side loads the file, then evaluates every record through a grid
of valid and invalid states with the pure-Python ``EOSRecord`` and with the
Rust ``EosRecord`` (through the ignored test
``crates/peritheos/tests/acceptance_parity_driver.rs``), and reports the calls
where one side raises an error and the other returns a value.

Only acceptance is compared: an outcome is ``ok`` (a finite value),
``nonfinite`` (a NaN or infinite value) or ``error``. Numerical agreement is
outside its scope. The differences named in ``known_load_difference`` and
``known_call_difference`` are listed separately; the exit status is 1 when
any other disagreement is found. The run takes about a minute.

The reduced, always-run cases are ``tests/test_record_input_acceptance.py``
and ``crates/peritheos/tests/record_input_acceptance.rs``.

Usage::

    uv run python scripts/compare_rust_python_acceptance.py [--limit N] [--details]

Pass ``--scratch DIR`` to keep its temporary files (the case and outcome JSON
and the synthetic documents) in another directory while it runs.
"""

from __future__ import annotations

import argparse
import copy
import json
import math
import os
import subprocess
import sys
import tempfile
import time
import warnings
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
MATERIALS = ROOT / "peritheos" / "data" / "materials"

METHODS = (
    "pressure",
    "volume",
    "thermal_pressure_increment",
    "dac_thermal_pressure",
    "volume_with_dac_confinement",
)


def temperature_grid(reference: float) -> list[tuple[str, float]]:
    """Temperatures around a record's ``temperature_ref``."""
    return [
        ("T=ref", reference),
        ("T=ref+1e-9", reference + 1.0e-9),
        ("T=ref+1e-6", reference + 1.0e-6),
        ("T=ref+700", reference + 700.0),
        ("T=0", 0.0),
        ("T=-1", -1.0),
        ("T=nan", math.nan),
        ("T=inf", math.inf),
    ]


def volume_grid(reference: float) -> list[tuple[str, float]]:
    """Cell volumes relative to a record's reference volume."""
    return [
        ("V=0.9V0", 0.9 * reference),
        ("V=V0", reference),
        ("V=0", 0.0),
        ("V=-V0", -reference),
        ("V=nan", math.nan),
        ("V=inf", math.inf),
    ]


PRESSURES = [
    ("P=0", 0.0),
    ("P=10", 10.0),
    ("P=-1", -1.0),
    ("P=nan", math.nan),
    ("P=inf", math.inf),
]
F_DAC = [("f=0.5", 0.5), ("f=-0.1", -0.1), ("f=1", 1.0), ("f=nan", math.nan)]


def record_calls(record: Any) -> list[tuple[str, tuple[str, ...], tuple[float, ...]]]:
    """Grid of ``(method, labels, arguments)`` for one Python record."""
    temperatures = temperature_grid(record.reference_temperature)
    volumes = volume_grid(record.reference_volume)
    calls = []
    for (v_label, v), (t_label, t) in [(v, t) for v in volumes for t in temperatures]:
        calls.append(("pressure", (v_label, t_label), (v, t)))
        calls.append(("thermal_pressure_increment", (v_label, t_label), (v, t)))
    for (p_label, p), (t_label, t) in [(p, t) for p in PRESSURES for t in temperatures]:
        calls.append(("volume", (p_label, t_label), (p, t)))
    for (v_label, v), (t_label, t), (f_label, f) in [
        (v, t, f)
        for v in volumes[:2] + volumes[4:5]
        for t in temperatures[:1] + temperatures[3:5] + temperatures[6:7]
        for f in F_DAC
    ]:
        calls.append(("dac_thermal_pressure", (v_label, t_label, f_label), (v, t, f)))
    for (p_label, p), (t_label, t), (f_label, f) in [
        (p, t, f)
        for p in PRESSURES[:2] + PRESSURES[3:4]
        for t in temperatures[:1] + temperatures[3:5] + temperatures[6:7]
        for f in F_DAC
    ]:
        calls.append(
            ("volume_with_dac_confinement", (p_label, t_label, f_label), (p, t, f))
        )
    return calls


def python_call(record: Any, method: str, args: tuple[float, ...]) -> dict[str, Any]:
    """Evaluate one call with the pure-Python record and classify it."""
    try:
        with warnings.catch_warnings(), np.errstate(all="ignore"):
            warnings.simplefilter("ignore")
            if method in ("dac_thermal_pressure", "volume_with_dac_confinement"):
                value = getattr(record, method)(args[0], args[1], f_dac=args[2])
            else:
                value = getattr(record, method)(*args)
        value = float(np.asarray(value, dtype=float))
    except Exception as error:  # noqa: BLE001 - every rejection counts
        return {"outcome": "error", "detail": f"{type(error).__name__}: {error}"}
    if math.isfinite(value):
        return {"outcome": "ok", "value": value}
    return {"outcome": "nonfinite", "detail": repr(value)}


# -- synthetic documents -------------------------------------------------------

BASE_ISOTHERMAL: dict[str, Any] = {
    "format_version": 5,
    "identifier": "parity_isothermal",
    "formula": "X",
    "eos_records": [
        {
            "identifier": "parity_bm3",
            "model": "BM3",
            "temperature_ref": 300,
            "parameters": {"V0": 74.7, "K0": 160.0, "K0_prime": 4.0},
            "validity": {"pressure_gpa": [0.0, 50.0]},
            "reference": "Synthetic acceptance-comparison case",
        }
    ],
}

BASE_THERMAL: dict[str, Any] = {
    "format_version": 5,
    "identifier": "parity_thermal",
    "formula": "X",
    "formula_units_per_cell": 4,
    "eos_records": [
        {
            "identifier": "parity_mgd",
            "model": "BM3",
            "temperature_ref": 300,
            "parameters": {"V0": 60.0, "K0": 120, "K0_prime": 4.5},
            "thermal": {
                "model": "MieGruneisenDebye",
                "parameters": {
                    "Tr": 300,
                    "theta0": 500,
                    "gamma0": 1.4,
                    "q": 1,
                    "n": 2,
                },
            },
            "validity": {"pressure_gpa": [0, 30], "temperature_k": [300, 2000]},
            "reference": "Synthetic acceptance-comparison case",
        }
    ],
}


def _mutate(base: dict[str, Any], path: tuple[Any, ...], value: Any) -> dict:
    document = copy.deepcopy(base)
    target = document
    for key in path[:-1]:
        target = target[key]
    if value is _DELETE:
        del target[path[-1]]
    else:
        target[path[-1]] = value
    return document


_DELETE = object()
_ISO = ("eos_records", 0)
_TH = ("eos_records", 0, "thermal")

# A Dioptas 0.10.0 format-2 document: no format, identifiers, models or units.
BASE_LEGACY: dict[str, Any] = {
    "format_version": 2,
    "name": "Legacy Acceptance",
    "formula": "MgO",
    "formula_units_per_cell": 4,
    "eos_records": [
        {
            "label": "Legacy MGD",
            "reference": "Synthetic record",
            "parameter_errors": {},
            "fixed_parameters": [],
            "eos": {
                "type": "BM3",
                "parameters": {"V0": 74.7, "K0": 160.0, "K0_prime": 4.0},
            },
            "thermal": {
                "type": "MieGruneisenDebye",
                "parameters": {
                    "Tr": 300.0,
                    "theta0": 770.0,
                    "gamma0": 1.5,
                    "q": 1.0,
                    "n": 2.0,
                },
            },
        }
    ],
}
_LEGACY_UNITS = {
    "pressure": "GPa",
    "temperature": "K",
    "volume": "angstrom^3/conventional_unit_cell",
}


def legacy_documents() -> list[tuple[str, dict[str, Any]]]:
    """Format-2 base document and single-feature mutations of it."""
    legacy = BASE_LEGACY
    second = copy.deepcopy(legacy["eos_records"][0])
    second["label"] = "Legacy-MGD"
    return [
        ("format 2 base", legacy),
        (
            "format 2 AlphaKT",
            _mutate(
                legacy,
                _TH,
                {"type": "AlphaKT", "parameters": {"Tr": 298.0, "alpha0": 4e-5}},
            ),
        ),
        (
            "format 2 model contradicts type",
            _mutate(legacy, (*_ISO, "eos", "model"), "vinet"),
        ),
        ("format 2 legacy units", _mutate(legacy, ("units",), _LEGACY_UNITS)),
        (
            "format 2 other units",
            _mutate(legacy, ("units",), {**_LEGACY_UNITS, "volume": "angstrom^3/atom"}),
        ),
        ("format 2 units null", _mutate(legacy, ("units",), None)),
        (
            "format 2 scientific_validation",
            _mutate(
                legacy,
                (*_ISO, "scientific_validation"),
                {"status": "primary_source_validated"},
            ),
        ),
        (
            "format 2 labels with one identifier",
            _mutate(legacy, ("eos_records",), [legacy["eos_records"][0], second]),
        ),
        ("format 2 empty identifier", _mutate(legacy, ("identifier",), "")),
        ("format 2 without label", _mutate(legacy, (*_ISO, "label"), _DELETE)),
        ("format 2 without q", _mutate(legacy, (*_TH, "parameters", "q"), _DELETE)),
        ("format 2 K0 null", _mutate(legacy, (*_ISO, "eos", "parameters", "K0"), None)),
    ]


def synthetic_documents() -> list[tuple[str, dict[str, Any]]]:
    """Base documents and single-feature mutations of them."""
    iso, th = BASE_ISOTHERMAL, BASE_THERMAL
    return [
        ("isothermal base", iso),
        ("thermal base", th),
        (
            "isothermal without temperature_ref",
            _mutate(iso, (*_ISO, "temperature_ref"), _DELETE),
        ),
        (
            "thermal without temperature_ref",
            _mutate(th, (*_ISO, "temperature_ref"), _DELETE),
        ),
        ("isothermal temperature_ref 0", _mutate(iso, (*_ISO, "temperature_ref"), 0)),
        ("thermal temperature_ref 0", _mutate(th, (*_ISO, "temperature_ref"), 0)),
        ("isothermal temperature_ref -1", _mutate(iso, (*_ISO, "temperature_ref"), -1)),
        (
            "isothermal temperature_ref null",
            _mutate(iso, (*_ISO, "temperature_ref"), None),
        ),
        ("thermal temperature_ref null", _mutate(th, (*_ISO, "temperature_ref"), None)),
        (
            "isothermal temperature_ref string",
            _mutate(iso, (*_ISO, "temperature_ref"), "300"),
        ),
        (
            "thermal Tr differs from temperature_ref",
            _mutate(th, (*_TH, "parameters", "Tr"), 500),
        ),
        ("thermal without Tr", _mutate(th, (*_TH, "parameters", "Tr"), _DELETE)),
        ("unknown model", _mutate(iso, (*_ISO, "model"), "BM9")),
        ("unknown thermal model", _mutate(th, (*_TH, "model"), "NotAModel")),
        (
            "MGD variable_exponent law",
            _mutate(th, (*_TH, "debye_temperature_law"), "variable_exponent"),
        ),
        (
            "MGD unknown law",
            _mutate(th, (*_TH, "debye_temperature_law"), "unknown_law"),
        ),
        (
            "unknown reference parameter",
            _mutate(iso, (*_ISO, "parameters", "K0_double_prime"), -0.03),
        ),
        (
            "missing reference parameter",
            _mutate(iso, (*_ISO, "parameters", "K0_prime"), _DELETE),
        ),
        ("unknown thermal parameter", _mutate(th, (*_TH, "parameters", "extra"), 1.0)),
        (
            "missing thermal parameter",
            _mutate(th, (*_TH, "parameters", "theta0"), _DELETE),
        ),
        ("V0 zero", _mutate(iso, (*_ISO, "parameters", "V0"), 0.0)),
        ("V0 negative", _mutate(iso, (*_ISO, "parameters", "V0"), -74.7)),
        ("K0 negative", _mutate(iso, (*_ISO, "parameters", "K0"), -160.0)),
        ("parameter as string", _mutate(iso, (*_ISO, "parameters", "K0"), "160")),
        ("parameter null", _mutate(iso, (*_ISO, "parameters", "K0"), None)),
        ("theta0 negative", _mutate(th, (*_TH, "parameters", "theta0"), -500)),
        (
            "thermal without formula_units_per_cell",
            _mutate(th, ("formula_units_per_cell",), _DELETE),
        ),
        ("formula_units_per_cell 0", _mutate(th, ("formula_units_per_cell",), 0)),
        ("formula_units_per_cell 2.5", _mutate(th, ("formula_units_per_cell",), 2.5)),
        (
            "units GPa/K/cell",
            _mutate(
                iso,
                ("units",),
                {
                    "pressure": "GPa",
                    "temperature": "K",
                    "volume": "angstrom^3/conventional_unit_cell",
                },
            ),
        ),
        (
            "units kbar",
            _mutate(
                iso,
                ("units",),
                {
                    "pressure": "kbar",
                    "temperature": "K",
                    "volume": "angstrom^3/conventional_unit_cell",
                },
            ),
        ),
        (
            "units cm3/mol",
            _mutate(
                iso,
                ("units",),
                {"pressure": "GPa", "temperature": "K", "volume": "cm^3/mol"},
            ),
        ),
        (
            "units degC",
            _mutate(
                iso,
                ("units",),
                {
                    "pressure": "GPa",
                    "temperature": "C",
                    "volume": "angstrom^3/conventional_unit_cell",
                },
            ),
        ),
        ("units partial", _mutate(iso, ("units",), {"pressure": "GPa"})),
        ("format_version 6", _mutate(iso, ("format_version",), 6)),
        ("format_version 1", _mutate(iso, ("format_version",), 1)),
        ("no eos_records", _mutate(iso, ("eos_records",), [])),
        (
            "duplicate record identifiers",
            _mutate(
                iso, ("eos_records",), [iso["eos_records"][0], iso["eos_records"][0]]
            ),
        ),
        (
            "validity inverted",
            _mutate(iso, (*_ISO, "validity"), {"pressure_gpa": [50.0, 0.0]}),
        ),
        (
            "validity temperature on isothermal",
            _mutate(iso, (*_ISO, "validity"), {"temperature_k": [300, 2000]}),
        ),
        ("validity empty", _mutate(iso, (*_ISO, "validity"), {})),
        (
            "equation_kind thermal on isothermal",
            _mutate(iso, (*_ISO, "equation_kind"), "thermal"),
        ),
        (
            "equation_kind hugoniot on isothermal",
            _mutate(iso, (*_ISO, "equation_kind"), "hugoniot"),
        ),
        (
            "volume scale",
            _mutate(iso, (*_ISO, "volume"), {"public_to_model_scale": 0.5}),
        ),
        (
            "volume scale zero",
            _mutate(iso, (*_ISO, "volume"), {"public_to_model_scale": 0.0}),
        ),
        (
            "volume scale negative",
            _mutate(iso, (*_ISO, "volume"), {"public_to_model_scale": -1.0}),
        ),
        ("unknown extension field", _mutate(iso, (*_ISO, "application_note"), "kept")),
        (
            "parameter_error_confidence 1.5",
            _mutate(iso, (*_ISO, "parameter_error_confidence"), 1.5),
        ),
        *legacy_documents(),
    ]


def python_load(path: Path) -> tuple[dict[str, Any], Any]:
    """Load a file the way a Python user evaluates it."""
    from peritheos.eosmat import load_eosmat
    from peritheos.materials import Material

    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            material = Material.from_eosmat(
                load_eosmat(path), require_primary_validation=False
            )
    except Exception as error:  # noqa: BLE001 - every rejection counts
        return {"outcome": "error", "detail": f"{type(error).__name__}: {error}"}, None
    return {"outcome": "ok"}, material


def known_load_difference(python: dict[str, Any], native: dict[str, Any]) -> str:
    """Name a documented load difference, or return an empty string."""
    if native["outcome"] == "ok" and "requires at least one EOS record" in python.get(
        "detail", ""
    ):
        # Python's document API (load_eosmat, get_material_document) accepts
        # such a material card too; only its executable Material needs a record.
        return "material card without EOS records: Rust Material is empty"
    return ""


def known_call_difference(
    case: dict[str, Any], python: dict[str, Any], native: dict[str, Any]
) -> str:
    """Name a documented call difference, or return an empty string."""
    del case, python, native  # no call difference is currently documented
    return ""


def run_rust(cases: dict[str, Any], scratch: Path) -> dict[str, Any]:
    """Evaluate the cases with the Rust crate."""
    case_path = scratch / "cases.json"
    outcome_path = scratch / "outcomes.json"
    case_path.write_bytes(json.dumps(cases).encode("utf-8"))
    environment = dict(os.environ)
    environment["PERITHEOS_ACCEPTANCE_CASES"] = str(case_path)
    environment["PERITHEOS_ACCEPTANCE_OUTCOMES"] = str(outcome_path)
    completed = subprocess.run(
        [
            "cargo",
            "test",
            "--quiet",
            "--release",
            "-p",
            "peritheos",
            "--test",
            "acceptance_parity_driver",
            "--",
            "--ignored",
        ],
        cwd=ROOT,
        env=environment,
        check=False,
        capture_output=True,
        encoding="utf-8",
    )
    if completed.returncode:
        sys.stderr.write(completed.stdout + completed.stderr)
        raise SystemExit("the Rust acceptance driver failed")
    return json.loads(outcome_path.read_text(encoding="utf-8"))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--limit", type=int, help="only the first N material files")
    parser.add_argument(
        "--details", action="store_true", help="print every disagreeing call"
    )
    parser.add_argument("--scratch", type=Path, help="directory for temporary files")
    parser.add_argument(
        "--progress", action="store_true", help="print the time taken per file"
    )
    arguments = parser.parse_args(argv)

    with tempfile.TemporaryDirectory(dir=arguments.scratch) as directory:
        scratch = Path(directory)
        files = sorted(MATERIALS.glob("*.eosmat"))[: arguments.limit]
        labels = [path.relative_to(ROOT).as_posix() for path in files]
        for index, (label, document) in enumerate(synthetic_documents()):
            path = scratch / f"synthetic_{index:02d}.eosmat"
            path.write_bytes(json.dumps(document).encode("utf-8"))
            files.append(path)
            labels.append(f"synthetic: {label}")

        python_loads = []
        calls: list[dict[str, Any]] = []
        python_outcomes = []
        for path in files:
            started = time.perf_counter()
            loaded, material = python_load(path)
            python_loads.append(loaded)
            if material is None:
                continue
            for record in material.eos_records:
                for method, call_labels, args in record_calls(record):
                    calls.append(
                        {
                            "file": str(path),
                            "record": record.identifier,
                            "method": method,
                            "labels": call_labels,
                            "kind": record.equation_kind,
                            "args": [repr(float(value)) for value in args],
                        }
                    )
                    python_outcomes.append(python_call(record, method, args))
            if arguments.progress:
                elapsed = time.perf_counter() - started
                print(f"{elapsed:7.2f} s  {path.name}", file=sys.stderr, flush=True)

        rust = run_rust(
            {"loads": [str(path) for path in files], "calls": calls}, scratch
        )

    disagreements = 0
    known: Counter[str] = Counter()
    print("Load disagreements:")
    for label, python, native in zip(labels, python_loads, rust["loads"]):
        if python["outcome"] == native["outcome"]:
            continue
        reason = known_load_difference(python, native)
        if reason:
            known[reason] += 1
            continue
        disagreements += 1
        print(f"  {label}: Python {python['outcome']}, Rust {native['outcome']}")
        print(f"    Python: {python.get('detail', '')[:200]}")
        print(f"    Rust:   {native.get('detail', '')[:200]}")
    summary: Counter[tuple[str, ...]] = Counter()
    examples: dict[tuple[str, ...], str] = {}
    for case, python, native in zip(calls, python_outcomes, rust["calls"]):
        if python["outcome"] == native["outcome"] or native["outcome"] == "not loaded":
            # A file only one side loads is reported once, as a load disagreement.
            continue
        reason = known_call_difference(case, python, native)
        if reason:
            known[reason] += 1
            continue
        disagreements += 1
        key = (
            case["kind"],
            case["method"],
            *case["labels"],
            f"Python {python['outcome']}",
            f"Rust {native['outcome']}",
        )
        summary[key] += 1
        example = (
            f"{Path(case['file']).name}:{case['record']}\n"
            f"      Python: {python.get('detail', python.get('value'))!s:.200}\n"
            f"      Rust:   {native.get('detail', native.get('value'))!s:.200}"
        )
        examples.setdefault(key, example)
        if arguments.details:
            print(f"  {' '.join(key)} {example}")
    print(f"\nCall disagreements ({len(calls)} calls compared):")
    for key, count in sorted(summary.items()):
        print(f"  {count:5d}  {' | '.join(key)}")
        print(f"      e.g. {examples[key]}")
    if known:
        print("\nKnown, documented differences (not counted):")
        for reason, count in sorted(known.items()):
            print(f"  {count:5d}  {reason}")
    print(f"\n{disagreements} disagreement(s)")
    return 1 if disagreements else 0


if __name__ == "__main__":
    sys.exit(main())
