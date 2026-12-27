"""Shocked pyrrhotite, liquid FeS and greigite records."""

import hashlib
import math

import numpy as np
import pytest

from peritheos import Material
from scripts import reproduce_fe_s_phases as audit
from scripts.eosmat_io import read_material

NAMES = ("fe09s_liquid", "fes_liquid", "greigite")


def load(name):
    document = read_material(audit.DATA / f"materials/{name}.eosmat")
    return Material.from_eosmat(document), document


def record(name):
    material, document = load(name)
    return material.get_eos_record(document["eos_records"][0]["identifier"])


@pytest.mark.parametrize("name", NAMES)
def test_volume_round_trip_and_zero_pressure(name):
    material, document = load(name)
    source = document["eos_records"][0]
    entry = material.get_eos_record(source["identifier"])
    v0 = source["eos"]["parameters"]["V0"]
    assert entry.eos.pressure(v0) == pytest.approx(0, abs=1e-9)
    for pressure in source["validity"]["pressure_gpa"]:
        volume = entry.volume(pressure)
        assert entry.pressure(volume) == pytest.approx(pressure, abs=1e-6)


def test_table_is_the_checked_transcription():
    assert (
        hashlib.sha256(audit.SHOTS.read_bytes()).hexdigest()
        == "fd3ddb467c73501900acb4d014121878196141d32e9c13351e2adc598fea6e69"
    )
    for branch, count in (("solid", 9), ("liquid", 5)):
        x = audit.shots(branch)
        us, up, rho0 = x["us_km_s"], x["up_km_s"], x["rho0_g_cm3"]
        assert len(us) == count
        np.testing.assert_allclose(rho0 * us * up, x["pressure_gpa"], rtol=0.005)
        np.testing.assert_allclose(rho0 * us / (us - up), x["density_g_cm3"], atol=0.02)


def test_liquid_refit_reproduces_the_printed_digits():
    fit = audit.hugoniot_fit("liquid")
    assert round(fit["c0"], 3) == 3.865
    assert round(fit["s"], 3) == 1.351
    assert round(fit["mean_rho0"], 3) == 4.613


def test_solid_refit_difference_stays_recorded():
    fit = audit.hugoniot_fit("solid")
    assert fit["c0"] == pytest.approx(2.9743, abs=1e-4)
    assert fit["s"] == pytest.approx(1.5611, abs=1e-4)
    up = audit.shots("solid")["up_km_s"]
    line = fit["c0"] + fit["s"] * up - (2.947 + 1.578 * up)
    assert np.abs(line).max() < 0.041


def test_liquid_fes_model_returns_the_source_curves():
    differences = audit.figure_10_differences()
    assert differences["density_kg_m3"] < 1
    assert differences["velocity_m_s"] < 1
    # V0 is per mole of atoms in the source; per FeS the density is 3.72 g/cm3.
    v0 = record("fes_liquid").eos.V0
    assert (55.845 + 32.06) / (v0 * audit.AVOGADRO) == pytest.approx(3.7248, abs=1e-3)


def test_liquid_fes_refit_is_close():
    _, document = load("fes_liquid")
    outcome = audit.ledger_outcome(document["eos_records"][0])
    assert outcome["status"] == "similar"
    refit = {p["parameter"]: p["refit"] for p in outcome["parameters"]}
    assert refit["K0"] == pytest.approx(16.8, abs=0.1)
    assert refit["K0_prime"] == pytest.approx(6.28, abs=0.03)


def test_greigite_plotted_states_and_stored_values():
    _, document = load("greigite")
    outcome = audit.ledger_outcome(document["eos_records"][0])
    assert outcome["status"] == "source_reconstruction"
    fit = outcome["source_equation_check"]["plotted_states"]["parameters"]
    assert fit["V0"] == pytest.approx(966.4, abs=0.1)
    assert fit["K0"] == pytest.approx(56.6, abs=0.3)


def test_greigite_plotted_pressures_follow_the_source_equations():
    phases = audit.greigite_figure_5()
    assert sum(p["observations"] for p in phases.values()) == 36
    for phase in phases.values():
        assert (phase["table_1_difference_gpa"] < phase["rounding_gpa"]).all()
        assert phase["refit_rmse_gpa"] < 0.005


def test_greigite_transitions_and_structure():
    for step, tolerance in zip(audit.greigite_transitions(), (0.05, 0.15, 0.25)):
        assert step["pressure_gpa"] == pytest.approx(
            step["printed_pressure_gpa"], abs=tolerance
        )
        assert step["volume_step_percent"] == pytest.approx(
            step["printed_volume_step_percent"], abs=0.25
        )
    _, document = load("greigite")
    a = document["lattice"]["a"]
    u = document["atom_sites"][2]["x"]
    assert math.sqrt(3) * a * (u - 0.125) == pytest.approx(2.1491, abs=1e-3)
    octahedral = a * math.sqrt((0.5 - u) ** 2 + 2 * (0.25 - u) ** 2)
    assert octahedral == pytest.approx(2.466, abs=0.002)


def test_report_plots_use_stored_coefficients_without_fitting(monkeypatch):
    # A fit while drawing would make the figures depend on platform roundoff.
    from peritheos import get_material_document
    from scripts import reproduce_fe3s_additions as fe3s
    from scripts.reconstruction_diagnostics import diagnostic_comparison

    def no_fit(*args, **kwargs):
        raise AssertionError("a report plot ran a fit")

    monkeypatch.setattr(audit, "least_squares", no_fit)
    monkeypatch.setattr(fe3s, "least_squares", no_fit)
    fe3s.reproduce.cache_clear()
    for material, name, panels in (
        ("fes_liquid", "fes_liquid_morard_2018_1650k_vinet", 2),
        ("fe3s", "fe3s_valencia_2022_static_bm3", 1),
    ):
        document = get_material_document(material)
        stored = next(r for r in document["eos_records"] if r["identifier"] == name)
        assert len(diagnostic_comparison(document, stored).panels) == panels
