"""Published values and source checks of the Thompson and Valencia Fe3S records."""

import pytest

from peritheos import get_material, get_material_document
from scripts import reproduce_fe3s_additions as check


@pytest.fixture(scope="module")
def material():
    return get_material("fe3s")


@pytest.mark.parametrize("temperature,pressure,density,volume,bulk", check.TABLE_2)
def test_mgd_returns_thompson_table_2(
    material, temperature, pressure, density, volume, bulk
):
    eos = material.get_eos_record("fe3s_thompson_2020_bm3_mgd")
    calculated = eos.volume(pressure, temperature, check_validity=False)
    assert calculated / 32 == pytest.approx(volume, abs=0.00051)


@pytest.mark.parametrize(
    "identifier,thermal",
    [
        ("fe3s_thompson_2020_combined_300k_bm3", None),
        ("fe3s_thompson_2020_bm3_mgd", check.mgd_thermal),
        ("fe3s_thompson_2020_bm3_linear_thermal", check.linear_thermal),
    ],
)
def test_records_match_independent_equations(material, identifier, thermal):
    eos = material.get_eos_record(identifier)
    for volume in (365.0, 310.0, 260.0):
        for temperature in (300.0,) if thermal is None else (300.0, 1500.0, 2500.0):
            expected = check.bm3(volume)
            if thermal is not None:
                expected += thermal(volume, temperature)
            args = (volume,) if thermal is None else (volume, temperature)
            assert eos.pressure(*args) == pytest.approx(expected, abs=1e-3)


@pytest.fixture(scope="module")
def outcomes():
    document = get_material_document("fe3s")
    return {
        r["identifier"]: check.ledger_outcome(r)
        for r in document["eos_records"]
        if r["identifier"] in check.RECORDS
    }


@pytest.mark.parametrize(
    "identifier,status,count",
    [
        ("fe3s_thompson_2020_combined_300k_bm3", "parity", 117),
        ("fe3s_thompson_2020_bm3_mgd", "parity", 79),
        ("fe3s_thompson_2020_bm3_linear_thermal", "parity", 79),
        ("fe3s_valencia_2022_static_bm3", "similar", 16),
    ],
)
def test_refit_outcomes(outcomes, identifier, status, count):
    assert outcomes[identifier]["status"] == status
    assert outcomes[identifier]["observations"] == count


def test_an_altered_record_is_refused():
    record = next(
        r
        for r in get_material_document("fe3s")["eos_records"]
        if r["identifier"] == "fe3s_valencia_2022_static_bm3"
    )
    record["eos"]["parameters"]["K0"] += 1
    with pytest.raises(ValueError, match="K0 is 176.0"):
        check.ledger_outcome(record)


def test_free_q_fit_agrees_with_the_variant_that_is_not_stored():
    fit = check.reproduce()["mgd_free_q"]["parameters"]
    assert fit["gamma0"] == pytest.approx(0.9, abs=0.1)
    assert fit["q"] == pytest.approx(0.6, abs=0.5)


@pytest.mark.parametrize("kind", ["mgd", "linear"])
def test_heated_points_agree_only_with_the_reversed_figure_5_sign(kind):
    rms = check.reproduce()[kind]["figure_5_percent"]
    assert rms["observed_minus_calculated_rms"] < 0.3
    assert rms["axis_label_calculated_minus_observed_rms"] > 4


def test_only_the_static_states_below_50_gpa_return_the_printed_derivative():
    result = check.reproduce()
    low = result["static_below_50_gpa"]["parameters"]["K0_prime"]
    assert low == pytest.approx(5.1, abs=0.1)
    assert result["static"]["parameters"]["K0_prime"] == pytest.approx(5.74, abs=0.02)
