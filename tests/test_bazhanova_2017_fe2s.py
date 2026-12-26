"""Published coefficients, structure and 300 GPa checkpoint of static Pnma Fe2S."""

import pytest

from peritheos import Material
from scripts.eosmat_io import read_material
from scripts.reproduce_bazhanova_2017_fe2s import (
    ATOMS_PER_CELL,
    CELL_300_GPA,
    ROOT,
    SITES_300_GPA,
    enthalpy_steps,
    reproduce,
)

CARD = ROOT / "peritheos/data/materials/fe2s_c37.eosmat"
RECORD = "fe2s_c37_bazhanova_2017_bm3_1"


@pytest.fixture(scope="module")
def document():
    return read_material(CARD)


@pytest.fixture(scope="module")
def eos(document):
    return Material.from_eosmat(document).get_eos_record(RECORD)


def test_published_table_values_are_stored_per_cell(document, eos):
    assert eos.eos.V0 / ATOMS_PER_CELL == pytest.approx(10.69, abs=1e-12)
    assert eos.eos.K0 == 210.11
    assert eos.eos.K0_prime == 4.74
    assert document["eos_records"][0]["temperature_ref"] == 0.0
    assert document["formula_units_per_cell"] == 4
    lattice = document["lattice"]
    assert (lattice["a"], lattice["b"], lattice["c"]) == CELL_300_GPA
    stored = [(s["x"], s["y"], s["z"]) for s in document["atom_sites"]]
    assert stored == list(SITES_300_GPA.values())
    assert [s["element"] for s in document["atom_sites"]] == ["Fe", "Fe", "S"]


def test_table_1_cell_checks_the_equation_and_volume_basis(eos):
    result = reproduce()
    volume = result["table_1_volume_a3_per_cell"]
    calculated = result["eos_pressure_at_table_1_volume_gpa"]
    assert abs(calculated - 300.0) < result["pressure_change_from_v0_rounding_gpa"]
    assert eos.pressure(volume) == pytest.approx(calculated, rel=1e-10)
    assert eos.volume(300.0) == pytest.approx(
        result["eos_volume_at_300_gpa_a3_per_cell"], rel=1e-8
    )


def test_formation_enthalpies_return_the_mean_volumes():
    for step in enthalpy_steps():
        assert step["mean_volume_from_enthalpy_a3_per_atom"] == pytest.approx(
            step["mean_volume_from_eos_a3_per_atom"],
            abs=step["reading_error_a3_per_atom"],
        )


@pytest.mark.parametrize("pressure", [100.0, 250.0, 400.0])
def test_inversion_over_the_stated_range(eos, pressure):
    assert eos.pressure(eos.volume(pressure)) == pytest.approx(pressure, rel=1e-9)


def test_structure_contents_and_five_fold_iron_coordination():
    result = reproduce()
    assert set(result["sites_per_cell"].values()) == {4}
    assert set(result["iron_sulfur_coordination"].values()) == {5}
