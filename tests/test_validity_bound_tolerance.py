"""check_validity at stated bounds that are solved from each other."""

import math

import numpy as np
import pytest

from peritheos import get_eos_record
from peritheos.errors import MaterialError
from peritheos.materials import _BOUND_RELATIVE_TOLERANCE, _closed_interval

# Each pressure (or V/V0) bound below was solved from the other bound through
# the record's model and stored to finitely many digits, so the state at the
# exact bound misses the solved one by round-off (at most 7.1e-7 relative).
ROUND_OFF_PRESSURE_ENDPOINTS = [
    ("bridgmanite_akber_knutson_2005_gga_bm3", 0.0, -10.440117),
    ("bridgmanite_akber_knutson_2005_gga_bm3", 0.0, 230.833063),
    ("fesio3_bridgmanite_cohen_lin_2014_vinet_1", 0.0, -10.0),
    ("fesio3_post_perovskite_cohen_lin_2014_vinet_1", 0.0, -10.0),
    ("fesio3_post_perovskite_ii_cohen_lin_2014_vinet_1", 0.0, -10.0),
    ("fesio3_post_perovskite_ii_cohen_lin_2014_vinet_1", 0.0, 150.0),
    ("gold_anderson_1989_bm3_1", 3000.0, 222.44),
    ("mg0215fe0762vac0023o_finkelstein_2017_bm3_neon_cubic_2", 300.0, 19.244),
    (
        "mg09375al0125si09375o3_bridgmanite_akber_knutson_2005_gga_bm3",
        0.0,
        229.07072548,
    ),
    (
        "mg09375al0125si09375o3_post_perovskite_akber_knutson_2005_gga_bm3",
        0.0,
        -9.13242065,
    ),
    (
        "mgal00625h00625si09375o3_post_perovskite_akber_knutson_2005_gga_bm3",
        0.0,
        -10.12429088,
    ),
    ("mgsio3_post_perovskite_akber_knutson_2005_gga_bm3", 0.0, 218.08849812),
    ("namg2al5sio12_cf_kawai_2012_bm3_1", 0.0, 150.0),
]
ROUND_OFF_VOLUME_RATIO_ENDPOINTS = [
    ("al2o3_perovskite_akber_knutson_2005_gga_bm3", 0.0, 0.65),
    ("al2o3_post_perovskite_akber_knutson_2005_gga_bm3", 0.0, 1.05),
    ("fesio3_bridgmanite_cohen_lin_2014_vinet_1", 0.0, 0.718452),
    ("fesio3_post_perovskite_cohen_lin_2014_vinet_1", 0.0, 0.700886),
    ("mg0215fe0762vac0023o_finkelstein_2017_bm3_helium_1", 300.0, 0.792358),
    ("mgal00625h00625si09375o3_bridgmanite_akber_knutson_2005_gga_bm3", 0.0, 0.65),
    ("mgal0125si0875o29375_bridgmanite_akber_knutson_2005_gga_bm3", 0.0, 1.05),
    ("mgal0125si0875o29375_post_perovskite_akber_knutson_2005_gga_bm3", 0.0, 0.65),
    ("mgsio3_post_perovskite_akber_knutson_2005_gga_bm3", 0.0, 1.05),
    ("namg2al5sio12_nal_kawai_2012_bm3_1", 0.0, 0.8485974231),
]
# The model misses these stated bounds by more than their stored precision.
MISMATCHED_PRESSURE_ENDPOINTS = [
    # 262.523 GPa is the source table, 0.017 GPa above the model at V/V0 0.7.
    ("platinum_dorogokupets_oganov_2007_vinet_4", 3000.0, 262.523),
    ("ca0988mg0918fe0078mn0016c2o6_dolomite_mao_2011_bm3_1", 300.0, 17.0),
    ("ca0988mg0918fe0078mn0016c2o6_dolomite_iii_mao_2011_bm3_low_spin_2", 300.0, 84.2),
]


@pytest.mark.parametrize(
    ("identifier", "temperature", "pressure"), ROUND_OFF_PRESSURE_ENDPOINTS
)
def test_a_stated_pressure_endpoint_is_accepted_despite_round_off(
    identifier, temperature, pressure
):
    record = get_eos_record(identifier)
    volume = record.volume(pressure, temperature)
    assert record.volume(pressure, temperature, check_validity=True) == volume
    # The state misses the V/V0 bound by round-off, not by nothing.
    ratio = volume / record.reference_volume
    lower, upper = record.validity.volume_ratio
    assert 0 < max(lower - ratio, ratio - upper) < 1e-6


@pytest.mark.parametrize(
    ("identifier", "temperature", "ratio"), ROUND_OFF_VOLUME_RATIO_ENDPOINTS
)
def test_a_stated_volume_ratio_endpoint_is_accepted_despite_round_off(
    identifier, temperature, ratio
):
    record = get_eos_record(identifier)
    volume = ratio * record.reference_volume
    pressure = record.pressure(volume, temperature)
    assert record.pressure(volume, temperature, check_validity=True) == pressure
    lower, upper = record.validity.pressure_gpa
    excess = max(lower - pressure, pressure - upper)
    assert 0 < excess < 1e-6 * max(1.0, abs(pressure))


@pytest.mark.parametrize(
    ("identifier", "temperature", "pressure"), MISMATCHED_PRESSURE_ENDPOINTS
)
def test_a_mismatch_beyond_the_stated_precision_is_still_refused(
    identifier, temperature, pressure
):
    record = get_eos_record(identifier)
    with pytest.raises(MaterialError, match="V/V0"):
        record.volume(pressure, temperature, check_validity=True)


@pytest.mark.parametrize(
    "identifier",
    sorted({identifier for identifier, _, _ in ROUND_OFF_PRESSURE_ENDPOINTS}),
)
def test_states_just_beyond_the_tolerance_are_refused(identifier):
    record = get_eos_record(identifier)
    lower, upper = record.validity.volume_ratio
    temperature = 3000.0 if record.is_thermal else record.reference_temperature
    for ratio in (lower - 2e-6, upper + 2e-6 * upper):
        with pytest.raises(MaterialError):
            record.pressure(
                ratio * record.reference_volume, temperature, check_validity=True
            )


def test_closed_interval_tolerance_is_relative_to_the_bound():
    assert _BOUND_RELATIVE_TOLERANCE == 1e-6
    bounds = (-10.0, 150.0)
    inside = np.array([-10.0 - 9.9e-6, 150.0 + 1.49e-4, 0.0])
    outside = np.array([-10.0 - 1.1e-5, 150.0 + 1.51e-4])
    assert np.all(_closed_interval(inside, bounds))
    assert not np.any(_closed_interval(outside, bounds))
    # Bounds below one in magnitude use an absolute 1e-6.
    assert _closed_interval(np.array(0.65 - 9e-7), (0.65, 1.05))
    assert not _closed_interval(np.array(0.65 - 1.1e-6), (0.65, 1.05))
    # An open bound needs no tolerance.
    assert np.all(_closed_interval(np.array([-1e300, 1e300]), (-math.inf, math.inf)))
