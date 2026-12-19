"""Derivatives of the bounded tabulated thermal models on their closed domains."""

import copy

import numpy as np
import pytest
from scipy.constants import R

from peritheos import get_eos_record
from peritheos.eos import ThermalEOS
from peritheos.eos.thermal.mie_gruneisen import _debye_function_3
from peritheos.errors import EosValidationError

YOKOO = (
    "gold_yokoo_2009_pvt_reconstruction",
    "platinum_yokoo_2009_pvt_reconstruction",
)
MATSUI = "platinum_matsui_2009_vinet_mgd_electronic"


def _generic(model):
    """The same model evaluated with the inherited centred derivatives."""

    class Generic(type(model)):
        bulk_modulus = ThermalEOS.bulk_modulus
        thermal_expansivity = ThermalEOS.thermal_expansivity

    generic = copy.copy(model)
    generic.__class__ = Generic
    return generic


def _analytic_bulk_modulus(model, volume, temperature):
    """K_T from the closed-form volume derivative of the phonon pressure."""
    ratio = volume / model.ambient_reference_volume
    gamma = model.gamma0 * (1 + model.a * (ratio**model.b - 1))
    dgamma = model.gamma0 * model.a * model.b * ratio**model.b / volume
    theta = float(model.characteristic_temperature(volume))
    energy = denergy = 0.0
    if temperature > 0:
        x = theta / temperature
        debye = _debye_function_3(x)
        energy = 3 * model.n * R * temperature * debye
        # dD3/dx = 3/(e^x - 1) - 3 D3/x and dtheta/dV = -gamma theta / V.
        ddebye = 3 / np.expm1(x) - 3 * debye / x
        denergy = 3 * model.n * R * ddebye * (-gamma * theta / volume)
    dthermal = (
        dgamma * energy / volume + gamma * denergy / volume - gamma * energy / volume**2
    ) / 1e4
    return float(model.rt_eos.bulk_modulus(volume)) - volume * dthermal


@pytest.mark.parametrize("identifier", YOKOO)
@pytest.mark.parametrize("ratio", [0.6, 1.0])
@pytest.mark.parametrize("temperature", [0.0, 300.0, 3000.0])
def test_bulk_modulus_is_available_at_the_stated_volume_bounds(
    identifier, ratio, temperature
):
    model = get_eos_record(identifier).eos
    volume = ratio * model.ambient_reference_volume
    # Finite-difference round-off is ~1e-10 here, both at and inside the bound.
    assert model.bulk_modulus(volume, temperature) == pytest.approx(
        _analytic_bulk_modulus(model, volume, temperature), rel=2e-9
    )
    assert model.isothermal_compressibility(volume, temperature) == pytest.approx(
        1 / _analytic_bulk_modulus(model, volume, temperature), rel=2e-9
    )


@pytest.mark.parametrize("identifier", YOKOO)
def test_thermal_expansivity_is_available_at_the_stated_bounds(identifier):
    model = get_eos_record(identifier).eos
    volumes = np.array([0.6, 0.8, 1.0]) * model.ambient_reference_volume
    edge = model.thermal_expansivity(volumes, 3000.0)
    inside = model.thermal_expansivity(volumes, 3000.0 - 0.1)
    assert np.all(np.isfinite(edge))
    # The tables are linear just below 3000 K, so only the phonon term moves.
    assert edge == pytest.approx(inside, rel=1e-5)


@pytest.mark.parametrize("identifier", YOKOO)
def test_interior_derivatives_are_bit_identical_to_the_generic_rule(identifier):
    model = get_eos_record(identifier).eos
    generic = _generic(model)
    volumes = (
        np.linspace(0.6 + 2e-6, 1.0 - 2e-6, 41)[:, None]
        * model.ambient_reference_volume
    )
    temperatures = np.array([1.0, 300.0, 1234.5, 2999.95])[None, :]
    for name in ("bulk_modulus", "thermal_expansivity", "isothermal_compressibility"):
        assert np.array_equal(
            getattr(model, name)(volumes, temperatures),
            getattr(generic, name)(volumes, temperatures),
        )
        assert getattr(model, name)(float(volumes[20, 0]), 1500.0) == getattr(
            generic, name
        )(float(volumes[20, 0]), 1500.0)
    # Interior entries of an array that also contains bound states.
    bounds = np.array([0.6, 1.0]) * model.ambient_reference_volume
    mixed = model.bulk_modulus(np.concatenate([bounds, volumes[:, 0]]), 1500.0)
    assert np.array_equal(mixed[2:], generic.bulk_modulus(volumes[:, 0], 1500.0))


@pytest.mark.parametrize("identifier", YOKOO)
def test_states_outside_the_closed_domain_are_still_refused(identifier):
    model = get_eos_record(identifier).eos
    ambient = model.ambient_reference_volume
    for volume, temperature in [
        (0.6 * ambient * (1 - 1e-9), 300.0),
        (ambient * (1 + 1e-9), 300.0),
        (0.8 * ambient, 3000.1),
        (0.8 * ambient, -1.0),
    ]:
        with pytest.raises(EosValidationError):
            model.bulk_modulus(volume, temperature)
    with pytest.raises(EosValidationError):
        model.thermal_expansivity(0.8 * ambient, 3000.1)
    # The relative temperature step is undefined at 0 K.
    with pytest.raises(EosValidationError):
        model.thermal_expansivity(0.8 * ambient, 0.0)


def test_tabulated_electronic_pressure_has_an_expansivity_at_its_table_end():
    model = get_eos_record(MATSUI).eos
    volume = model.rt_eos.V0
    edge = model.thermal_expansivity(volume, 5000.0)
    assert edge == pytest.approx(model.thermal_expansivity(volume, 4999.9), rel=1e-5)
    with pytest.raises(EosValidationError):
        model.thermal_expansivity(volume, 5000.1)
    temperatures = np.array([300.0, 1500.0, 4999.0])
    assert np.array_equal(
        model.thermal_expansivity(volume, temperatures),
        _generic(model).thermal_expansivity(volume, temperatures),
    )


@pytest.mark.parametrize(
    ("identifier", "ratio", "cold", "hot", "alpha"),
    [
        (YOKOO[0], 0.6, 1742.1895985307856, 1752.786393325323, 4.161430127728264e-06),
        (YOKOO[0], 1.0, 170.23515877034882, 150.30189271492137, 4.8240628131195344e-05),
        (YOKOO[1], 0.6, 2405.046626108742, 2418.795864116419, 3.4759975600023343e-06),
        (YOKOO[1], 1.0, 279.47848364173745, 256.93950238725455, 3.081426046197685e-05),
    ],
)
def test_bound_values_match_the_rust_integration_test(
    identifier, ratio, cold, hot, alpha
):
    # crates/peritheos/tests/eosmat.rs pins the same values against Rust; a
    # 1e-6 relative step amplifies last-bit platform differences to ~1e-9.
    model = get_eos_record(identifier).eos
    volume = ratio * model.ambient_reference_volume
    assert model.bulk_modulus(volume, 0.0) == pytest.approx(cold, rel=1e-8)
    assert model.bulk_modulus(volume, 3000.0) == pytest.approx(hot, rel=1e-8)
    assert model.thermal_expansivity(volume, 3000.0) == pytest.approx(alpha, rel=1e-8)
