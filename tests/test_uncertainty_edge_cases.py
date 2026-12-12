"""Published zero errors and state-only Monte Carlo uncertainty."""

import numpy as np
import pytest

from peritheos import get_eos_record
from peritheos.eos.rt import BM3
from peritheos.uncertainty import EOSUncertainty


@pytest.mark.parametrize("material", ["mg075fe025o", "mg0490fe0483ti0027o"])
def test_published_zero_errors_propagate_with_precision_qualification(material):
    record = get_eos_record(f"{material}_solomatova_2016_hs_bm3_reference_1")
    assert record.parameter_errors["V0"] == 0
    result = record.pressure_with_uncertainty(70)
    assert np.isfinite(result.standard_error) and result.standard_error > 0
    assert any("does not establish exactness" in s for s in result.assumptions)


def test_state_only_monte_carlo_matches_independent_local_volume_derivative():
    eos = BM3(10, 100, 4)
    uncertainty = EOSUncertainty.state_only(eos)
    result = uncertainty.pressure(
        9, volume_sigma=0.001, method="monte_carlo", sample_count=4000, random_state=1
    )
    assert result.standard_error == pytest.approx(
        eos.bulk_modulus(9) / 9 * 0.001, rel=0.04
    )
    assert not any("parameter uncertainty sampled" in s for s in result.assumptions)
    assert any("state-variable errors sampled" in s for s in result.assumptions)
    deterministic = uncertainty.pressure(
        9, method="monte_carlo", sample_count=10, random_state=1
    )
    # Nothing is sampled, so the ten samples are one value P. Their mean is
    # rounded (at most nine rounded additions), which leaves a spread of a few
    # ulp of P for most volumes: exactly 0 only where the last bit of P allows.
    assert deterministic.standard_error <= 10 * np.finfo(float).eps * abs(
        deterministic.value
    )


def test_normal_quantile_is_bitwise_the_scipy_stats_one():
    # Linear propagation takes the two-sided quantile from scipy.special.ndtri
    # instead of scipy.stats.norm.ppf, which costs an import of scipy.stats.
    from scipy.special import ndtri
    from scipy.stats import norm

    confidence = np.concatenate(
        [
            np.linspace(1e-12, 1.0 - 1e-12, 100_001),
            np.logspace(-300, -1, 1_000),
            1.0 - np.logspace(-16, -1, 1_000),
            [5e-324, np.nextafter(1.0, 0.0), 0.6827, 0.9, 0.95, 0.99],
        ]
    )
    quantiles = (1.0 + confidence) / 2.0
    expected = norm.ppf(quantiles)
    assert np.array_equal(ndtri(quantiles).view(np.int64), expected.view(np.int64))
    for value in confidence[::997]:
        scalar = (1.0 + float(value)) / 2.0
        assert float(ndtri(scalar)).hex() == float(norm.ppf(scalar)).hex()
    eos = BM3(74.7, 160.2, 4.03)
    uncertainty = EOSUncertainty(eos, parameter_errors={"V0": 0.1, "K0": 2.0})
    volumes = np.array([60.0, 70.0])
    for value in (1e-12, 0.5, 0.9, 1.0 - 1e-12):
        result = uncertainty.pressure(volumes, confidence=value)
        half_width = float(norm.ppf((1.0 + value) / 2.0)) * result.standard_error
        assert np.array_equal(result.upper, result.value + half_width)
        assert np.array_equal(result.lower, result.value - half_width)
