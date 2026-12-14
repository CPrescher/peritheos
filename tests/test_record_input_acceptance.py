"""Inputs that the Python and Rust EOSMAT readers and records both reject.

``scripts/compare_rust_python_acceptance.py`` (repository only) compares the
two implementations over every bundled record; these are its reduced cases.
The Rust counterparts are in ``crates/peritheos/tests/record_input_acceptance.rs``.
"""

from __future__ import annotations

import copy
import math
from pathlib import Path
from typing import Any

import pytest

import peritheos
from peritheos.eosmat import load_eosmat, validate_eosmat_document
from peritheos.errors import EosmatError, MaterialError
from peritheos.materials import Material

ISOTHERMAL: dict[str, Any] = {
    "format_version": 5,
    "identifier": "acceptance_isothermal",
    "formula": "X",
    "eos_records": [
        {
            "identifier": "acceptance_bm3",
            "model": "BM3",
            "temperature_ref": 300,
            "parameters": {"V0": 74.7, "K0": 160.0, "K0_prime": 4.0},
            "reference": "Synthetic acceptance case",
        }
    ],
}

THERMAL: dict[str, Any] = {
    "format_version": 5,
    "identifier": "acceptance_thermal",
    "formula": "X",
    "formula_units_per_cell": 4,
    "eos_records": [
        {
            "identifier": "acceptance_mgd",
            "model": "BM3",
            "temperature_ref": 300,
            "parameters": {"V0": 60.0, "K0": 120.0, "K0_prime": 4.5},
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
            "reference": "Synthetic acceptance case",
        }
    ],
}


def _with(base: dict[str, Any], **fields: Any) -> dict[str, Any]:
    document = copy.deepcopy(base)
    document["eos_records"][0].update(fields)
    return document


def _record(document: dict[str, Any]):
    return Material.from_eosmat(document, require_primary_validation=False).eos_records[
        0
    ]


@pytest.mark.parametrize(
    ("base", "value"),
    [
        (ISOTHERMAL, -1.0),
        (ISOTHERMAL, "300"),
        (ISOTHERMAL, None),
        (ISOTHERMAL, True),
        (THERMAL, 0.0),
        (THERMAL, None),
    ],
    ids=[
        "isothermal-negative",
        "isothermal-string",
        "isothermal-null",
        "isothermal-boolean",
        "thermal-zero",
        "thermal-null",
    ],
)
def test_reader_rejects_an_invalid_temperature_ref(base, value):
    document = _with(base, temperature_ref=value)
    with pytest.raises(EosmatError, match="temperature_ref"):
        validate_eosmat_document(document)
    with pytest.raises(EosmatError, match="temperature_ref"):
        Material.from_eosmat(document, require_primary_validation=False)


def test_static_zero_kelvin_isothermal_record_is_accepted():
    record = _record(_with(ISOTHERMAL, temperature_ref=0))
    assert record.reference_temperature == 0.0
    assert math.isfinite(record.pressure(70.0, 0.0))
    with pytest.raises(MaterialError):
        record.pressure(70.0, 300.0)


def test_isothermal_record_rejects_a_temperature_other_than_its_reference():
    record = _record(ISOTHERMAL)
    tolerance = 1.0e-8  # Rust: ISOTHERMAL_TEMPERATURE_TOLERANCE_K
    for temperature in (300.0, 300.0 + 0.5 * tolerance, 300.0 - 0.5 * tolerance):
        pressure = record.pressure(70.0, temperature)
        assert pressure == record.pressure(70.0, 300.0)
        assert record.volume(pressure, temperature) == record.volume(pressure)
    for temperature in (
        300.0 + 2.0 * tolerance,
        1000.0,
        0.0,
        -1.0,
        math.nan,
        math.inf,
        -math.inf,
    ):
        with pytest.raises(MaterialError):
            record.pressure(70.0, temperature)
        with pytest.raises(MaterialError):
            record.volume(10.0, temperature)


@pytest.mark.parametrize(
    ("base", "component", "name"),
    [(ISOTHERMAL, None, "K0_double_prime"), (THERMAL, "thermal", "extra")],
)
def test_reader_rejects_a_parameter_the_model_does_not_take(base, component, name):
    document = copy.deepcopy(base)
    record = document["eos_records"][0]
    target = record[component] if component else record
    target["parameters"][name] = 1.0
    with pytest.raises(MaterialError, match=name):
        Material.from_eosmat(document, require_primary_validation=False)


def _bundled_record(material: str, identifier: str):
    path = Path(peritheos.__file__).parent / "data" / "materials" / f"{material}.eosmat"
    document = load_eosmat(path)
    loaded = Material.from_eosmat(
        document, require_primary_validation=False, record_identifiers=[identifier]
    )
    return loaded.get_eos_record(identifier)


@pytest.mark.parametrize("temperature", [0.0, -1.0, math.nan, math.inf])
def test_thermal_record_rejects_a_temperature_that_is_not_positive(temperature):
    for record in (
        _record(THERMAL),
        _bundled_record("diamond", "diamond_correa_2008_double_debye_log_moment_5"),
    ):
        volume = 0.95 * record.reference_volume
        with pytest.raises(MaterialError):
            record.pressure(volume, temperature)
        with pytest.raises(MaterialError):
            record.thermal_pressure_increment(volume, temperature)
        with pytest.raises(MaterialError):
            record.dac_thermal_pressure(volume, temperature, f_dac=0.5)


def test_zero_kelvin_model_accepts_zero_kelvin():
    record = _bundled_record("gold", "gold_yokoo_2009_pvt_reconstruction")
    assert math.isfinite(record.pressure(0.95 * record.reference_volume, 0.0))


@pytest.mark.parametrize("temperature", [math.inf, math.nan, 300.0])
def test_hugoniot_record_rejects_a_temperature_other_than_its_initial_state(
    temperature,
):
    record = _bundled_record("mgo", "mgo_b1_duffy_ahrens_1995_hugoniot_5")
    volume = 0.9 * record.reference_volume
    assert math.isfinite(record.pressure(volume, record.reference_temperature))
    with pytest.raises(MaterialError):
        record.pressure(volume, temperature)
