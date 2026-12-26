"""Static GGA FeS polymorphs: source values, cell bases and printed checks."""

import numpy as np
import pytest

from peritheos import get_material, get_material_document
from scripts.reproduce_fes_ono_2008 import (
    COEFFICIENTS,
    STATES,
    pressure,
    refit,
    reproduce,
)

MATERIAL = {
    "troilite_ono_2008_gga_bm3": "troilite",
    "fes_ii_ono_2008_gga_bm3": "fes_ii",
    "fes_iii_ono_2008_gga_bm3": "fes_iii",
    "fes_vii_pmmn_ono_2008_gga_bm3": "fes_vii_pmmn",
    "fes_vii_pmmn_bazhanova_2017_gga_bm3": "fes_vii_pmmn",
    "fes_b2_ono_2008_gga_bm3": "fes_b2",
    "fes_ono_2008_gga_bm3": "fes",
}


@pytest.mark.parametrize("name", MATERIAL)
def test_record_stores_source_values_and_inverts(name):
    v0, k0, kp, z = COEFFICIENTS[name]
    document = get_material_document(MATERIAL[name], format_version=5)
    assert document["formula_units_per_cell"] == z
    stored = next(r for r in document["eos_records"] if r["identifier"] == name)
    assert stored["model"] == "BM3"
    assert stored["temperature_ref"] == 0.0
    assert stored["determination_method"] == "theoretical"
    values = {k: p["value"] for k, p in stored["parameters"].items()}
    assert values == pytest.approx({"V0": v0, "K0": k0, "K0_prime": kp}, rel=1e-12)
    assert all(p["error"] is None for p in stored["parameters"].values())
    record = get_material(MATERIAL[name]).get_eos_record(name)
    for target in np.linspace(*stored["validity"]["pressure_gpa"], 5):
        volume = float(record.eos.volume(target))
        assert float(pressure(volume, v0, k0, kp)) == pytest.approx(target, abs=1e-6)


@pytest.mark.parametrize("material", sorted(set(MATERIAL.values()) - {"fes"}))
def test_sites_fill_the_stated_cell(material):
    document = get_material_document(material, format_version=5)
    count = {"Fe": 0, "S": 0}
    for site in document["atom_sites"]:
        count[site["element"]] += int(site["wyckoff"][:-1])
    z = document["formula_units_per_cell"]
    assert count == {"Fe": z, "S": z}


def test_printed_cells_and_volume_reductions():
    result = reproduce()
    cells = result["printed_cells"]
    agreeing = [c for c in cells if c["record"] != "fes_ii_ono_2008_gga_bm3"]
    for cell in agreeing:
        assert cell["calculated_gpa"] == pytest.approx(cell["printed_gpa"], rel=0.01)
    reductions = result["printed_volume_reductions"]
    for row in reductions[:3]:
        assert row["calculated_percent"] == pytest.approx(
            row["printed_percent"], abs=0.05
        )
    # Contradictions inside the paper, recorded and not repaired.
    assert cells[0]["printed_gpa"] == 4.0
    assert cells[0]["calculated_gpa"] == pytest.approx(3.17, abs=0.01)
    assert reductions[3]["calculated_percent"] == pytest.approx(2.54, abs=0.01)


@pytest.mark.parametrize(
    "name,count",
    [
        ("fes_ono_2008_gga_bm3", 6),
        ("fes_ii_ono_2008_gga_bm3", 4),
        ("fes_vii_pmmn_bazhanova_2017_gga_bm3", 18),
    ],
)
def test_plotted_states_return_the_published_fits(name, count):
    v0, k0, kp, _ = COEFFICIENTS[name]
    fit = refit(name, "pressure")
    assert fit["observations"] == count
    assert fit["coefficients"]["V0"] == pytest.approx(v0, rel=0.01)
    assert fit["coefficients"]["K0"] == pytest.approx(k0, rel=0.05)
    assert fit["coefficients"]["K0_prime"] == pytest.approx(kp, abs=0.3)


@pytest.mark.parametrize("name", STATES)
def test_ledger_calls_the_refits_close(name):
    assessment = next(
        r["reproduction"]["assessment"]
        for r in get_material_document(MATERIAL[name])["eos_records"]
        if r["identifier"] == name
    )
    assert assessment["status"] == "similar"
    assert len(assessment["parameters"]) == 3
