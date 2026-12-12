import numpy as np
import pytest

from peritheos import (
    ConfigurationError,
    EosNumericalError,
    EosValidationError,
    UnsupportedOperationError,
    get_eos_record,
)
from peritheos.constants import R
from peritheos.eos import (
    EosBase,
    ThermalEOS,
    _scalar_pressure,
    solve_temperature,
    solve_volume,
)
from peritheos.eos.rt import (
    BM2,
    BM3,
    BM4,
    Holzapfel,
    ModifiedTait,
    Murnaghan,
    NaturalStrain2,
    NaturalStrain3,
    NaturalStrain4,
    Vinet,
)
from peritheos.units import convert_pressure, convert_temperature
from peritheos.utils import (
    compressibility_factor,
    derivative,
)


@pytest.mark.parametrize(
    "eos",
    [
        BM2(10.0, 100.0),
        BM3(10.0, 100.0, 4.0),
        BM4(10.0, 100.0, 4.0, -0.01),
        Murnaghan(10.0, 100.0, 4.0),
        ModifiedTait(10.0, 100.0, 4.0, -0.01),
        NaturalStrain2(10.0, 100.0),
        NaturalStrain3(10.0, 100.0, 4.0),
        NaturalStrain4(10.0, 100.0, 4.0, -0.01),
        Vinet(10.0, 100.0, 4.0),
        Holzapfel(0.3414, 441.5, 3.9, 1, 6),
    ],
)
def test_room_temperature_pressure_volume_round_trip(eos):
    expected_volume = eos.V0 * 0.8
    pressure = eos.pressure(expected_volume)

    assert np.isclose(eos.volume(pressure), expected_volume, rtol=1e-10)


def test_subclass_volume_inversion_honors_overridden_pressure():
    class ShiftedBM3(BM3):
        def pressure(self, V):
            return np.asarray(super().pressure(V)) + 2.0

    eos = ShiftedBM3(10.0, 120.0, 4.0)
    expected_volume = eos.V0
    pressure = eos.pressure(expected_volume)

    recovered = eos.volume(pressure)

    assert recovered == pytest.approx(expected_volume)
    assert eos.pressure(recovered) == pytest.approx(pressure)


def test_volume_solver_rejects_pressure_outside_expansion_branch():
    eos = BM2(10.0, 100.0)

    with pytest.raises(ValueError, match="outside the invertible expansion range"):
        eos.calculate_volume(-100.0)


@pytest.mark.parametrize("volume", [0, -1, np.nan, np.inf])
def test_eos_rejects_invalid_volume(volume):
    with pytest.raises(ValueError):
        BM3(10.0, 100.0, 4.0).pressure(volume)


@pytest.mark.parametrize("V0,K0", [(0, 100), (10, 0), (-1, 100), (10, np.nan)])
def test_eos_rejects_invalid_reference_parameters(V0, K0):
    with pytest.raises(ValueError):
        BM2(V0, K0)


def test_pressure_conversion_supports_eos_units():
    assert convert_pressure(1, "GPa", "kbar") == 10
    assert convert_pressure(10, "kbar", "GPa") == 1


def test_pressure_conversion_reports_unsupported_units():
    with pytest.raises(ValueError, match="Unsupported pressure unit"):
        convert_pressure(1, "bogus", "GPa")
    with pytest.raises(ValueError, match="Unsupported pressure unit"):
        convert_pressure(1, "GPa", "bogus")


@pytest.mark.parametrize(
    "value,source,target,expected",
    [
        (273.15, "K", "C", 0.0),
        (0.0, "C", "K", 273.15),
        (32.0, "F", "C", 0.0),
        (100.0, "C", "F", 212.0),
        (32.0, "F", "K", 273.15),
        (273.15, "K", "F", 32.0),
    ],
)
def test_temperature_conversion(value, source, target, expected):
    assert np.isclose(convert_temperature(value, source, target), expected)


def test_temperature_conversion_rejects_unknown_units():
    with pytest.raises(ValueError, match="Unsupported temperature unit"):
        convert_temperature(1.0, "rankine", "K")
    with pytest.raises(ValueError, match="Unsupported temperature unit"):
        convert_temperature(1.0, "K", "rankine")


def test_general_thermodynamic_utilities():
    assert np.isclose(compressibility_factor(2.0 * R * 300.0, 1.0, 300.0, 2.0), 1.0)
    assert np.isclose(derivative(lambda value: value**2, 3.0), 6.0)


def test_legacy_unit_imports_warn_and_delegate():
    from peritheos import utils

    with pytest.deprecated_call(match="peritheos.units"):
        assert utils.convert_pressure(1.0, "GPa", "kbar") == 10.0
    with pytest.deprecated_call(match="peritheos.units"):
        assert utils.convert_temperature(273.15, "K", "C") == 0.0


def test_scalar_pressure_and_temperature_solver_report_model_contract_failures():
    with pytest.raises(ConfigurationError, match="must return a scalar"):
        _scalar_pressure(lambda _: np.array([1.0, 2.0]), 1.0)
    with pytest.raises(EosNumericalError, match="non-finite pressure"):
        _scalar_pressure(lambda _: np.nan, 1.0)
    with pytest.raises(EosValidationError, match="temperature range"):
        solve_temperature(lambda _: 0.0, pressure=1.0, reference_temperature=300.0)


def _pressure_with_minimum(volume):
    """Fall from V0 = 1 to -5 GPa at V = 1.5, rise to 17.5 at 3, fall beyond."""
    if volume < 3.0:
        return 10.0 * (volume - 1.5) ** 2 - 5.0
    return 17.5 - 30.0 * (volume - 3.0)


def test_volume_inversion_stays_on_the_branch_connected_to_v0():
    # Both roots of P = -4.99999 lie between two expansion search steps
    # (1.05**8 and 1.05**9) whose pressures are above the target. The root on
    # the branch from V0 is below the pressure minimum at 1.5; the falling
    # branch beyond V = 3 is a different branch and is never returned.
    volume = solve_volume(_pressure_with_minimum, -4.99999, 1.0)
    assert volume == pytest.approx(1.5 - np.sqrt(1.0e-6), abs=1e-9)
    with pytest.raises(EosValidationError, match="invertible expansion range"):
        solve_volume(_pressure_with_minimum, -6.0, 1.0)


def test_unevaluable_expansion_state_ends_the_volume_search():
    def pressure(volume):
        if volume > 2.0:
            raise EosValidationError("outside the model")
        return 1.0 - volume

    assert solve_volume(pressure, -0.5, 1.0) == pytest.approx(1.5, abs=1e-12)
    with pytest.raises(EosValidationError, match="invertible expansion range"):
        solve_volume(pressure, -5.0, 1.0)


def test_unevaluable_temperature_in_one_direction_does_not_hide_the_other():
    # The upward search reaches an invalid state after six steps, before the
    # downward search brackets the root at 10 K (sixteen steps).
    def pressure(temperature):
        if temperature > 1000.0:
            raise EosValidationError("outside the model")
        return temperature / 100.0

    assert solve_temperature(pressure, 0.1, 300.0) == pytest.approx(10.0, abs=1e-9)
    with pytest.raises(EosValidationError, match="temperature range"):
        solve_temperature(pressure, 20.0, 300.0)


def test_target_far_below_the_branch_minimum_is_decided_without_full_refinement():
    evaluations = []

    def pressure(volume):
        evaluations.append(volume)
        return _pressure_with_minimum(volume)

    with pytest.raises(EosValidationError, match="invertible expansion range"):
        solve_volume(pressure, -6.0, 1.0)
    # Eleven expansion steps reach the minimum; refining it to a relative
    # width of 1e-12 would take about fifty more evaluations.
    assert len(evaluations) < 25


def _ends_at_two(volume, error=EosValidationError):
    if volume > 2.0:
        raise error("outside the model")
    return 1.0 - volume


def test_volume_root_just_before_an_unevaluable_state_is_found():
    # The search steps 1.05**14 = 1.98 and 1.05**15 = 2.08, which the model
    # cannot evaluate; the root at 1.99 lies between them.
    assert solve_volume(_ends_at_two, -0.99, 1.0) == pytest.approx(1.99, abs=1e-12)


@pytest.mark.parametrize(
    "target,expected", [(-0.9, 1.2 - 0.01 / 0.9), (-2.0, 1.195), (-10.0, 1.199)]
)
def test_volume_root_where_pressure_falls_steeply_towards_the_boundary(
    target, expected
):
    # P = -0.01 / (1.2 - V) cannot be evaluated from 1.2 on and falls ever
    # faster towards it, so no secant from earlier points bounds it.
    def pressure(volume):
        if volume >= 1.2:
            raise EosValidationError("outside the model")
        return -0.01 / (1.2 - volume)

    assert solve_volume(pressure, target, 1.0) == pytest.approx(expected, abs=1e-9)

    class SteepModel(EosBase):
        V0 = 1.0

        def pressure(self, V):
            return pressure(V)

    assert SteepModel().volume(target) == pytest.approx(expected, abs=1e-9)


def test_non_finite_end_of_a_search_stays_a_numerical_error():
    def volume_pressure(volume):
        return _ends_at_two(volume, EosNumericalError)

    with pytest.raises(EosNumericalError):
        solve_volume(volume_pressure, -5.0, 1.0)

    def temperature_pressure(temperature):
        if temperature > 1000.0:
            return np.nan
        return temperature / 100.0

    assert solve_temperature(temperature_pressure, 9.9, 300.0) == pytest.approx(
        990.0, abs=1e-9
    )
    with pytest.raises(EosNumericalError, match="non-finite"):
        solve_temperature(temperature_pressure, 20.0, 300.0)


def test_temperature_root_just_before_an_unevaluable_state_is_found():
    # Upward steps from 300 K reach 915.5 K; 1144 K cannot be evaluated. The
    # root at 990 K is in between and nearer 300 K in log(T) than the root at
    # 20 K, which the downward search would bracket only after thirteen steps.
    def pressure(temperature):
        if temperature > 1000.0:
            raise EosValidationError("outside the model")
        return np.log(temperature / 20.0) * np.log(990.0 / temperature)

    assert solve_temperature(pressure, 0.0, 300.0) == pytest.approx(990.0, abs=1e-9)


def test_catalog_temperature_root_just_below_an_invalid_temperature_is_found():
    # gold_hirose_2008_bm3_fit1 at 0.85 V0: P = 40.878 GPa at about 7.24 K and
    # 5763.27 K; the bulk modulus 167 - 0.028 (T - 300) GPa is non-positive
    # above 6264.29 K. The upward search stepped from 5551 K to 6939 K, could
    # not evaluate there, and returned the low root without examining
    # 5551-6264 K; the low root is farther from 300 K in log(T).
    eos = get_eos_record("gold_hirose_2008_bm3_fit1").eos
    volume = 0.85 * eos.rt_eos.V0
    assert eos.temperature(40.878, volume) == pytest.approx(5763.27, abs=0.01)
    python_search = solve_temperature(
        lambda temperature: eos.pressure(volume, temperature), 40.878, eos.Tr
    )
    assert python_search == pytest.approx(eos.temperature(40.878, volume), rel=1e-9)


def test_catalog_isotherm_near_its_pressure_minimum_inverts_on_the_v0_branch():
    # At 2560 K the kcl_b2_tateno_2019_vinet_4 isotherm has a pressure minimum
    # of about 5.0487 GPa near 1.4957 V0. Just above it the native solver
    # previously returned 9.32 V0, a state on another branch.
    eos = get_eos_record("kcl_b2_tateno_2019_vinet_4").eos
    V0 = eos.rt_eos.V0
    volume = eos.volume(5.0497457, 2560.0)
    assert volume / V0 == pytest.approx(1.47877, abs=1e-5)
    assert eos.pressure(volume, 2560.0) == pytest.approx(5.0497457, abs=1e-9)
    assert eos.bulk_modulus(volume, 2560.0) > 0.0


def test_catalog_temperature_inversion_survives_an_invalid_high_temperature():
    # aragonite_martinez_1996_bm2_2 has a non-positive bulk modulus above
    # about 4300 K at V0, which the upward search reaches before the downward
    # search brackets 14.9 K.
    eos = get_eos_record("aragonite_martinez_1996_bm2_2").eos
    V0 = eos.rt_eos.V0
    pressure = eos.pressure(V0, 14.9)
    assert eos.temperature(pressure, V0) == pytest.approx(14.9, rel=1e-9)


def test_base_class_errors_and_numerical_derivative_guard_are_specific():
    base = EosBase()
    with pytest.raises(UnsupportedOperationError, match="pressure method"):
        base.pressure(1.0)
    with pytest.raises(UnsupportedOperationError, match="bulk_modulus method"):
        base.bulk_modulus(1.0)

    class ConstantEOS(EosBase):
        V0 = 1.0

        def pressure(self, V):
            return np.zeros_like(np.asarray(V, dtype=float))

        def bulk_modulus(self, V):
            return np.ones_like(np.asarray(V, dtype=float))

    constant = ConstantEOS()
    with pytest.raises(EosNumericalError, match="dP/dV is zero"):
        constant.bulk_modulus_derivative(1.0)
    with pytest.raises(EosValidationError, match="Pressure must be finite"):
        constant.calculate_volume(np.nan)

    thermal = ThermalEOS(constant)
    with pytest.raises(UnsupportedOperationError, match="implemented"):
        thermal.thermal_pressure(1.0, 300.0)
    with pytest.raises(UnsupportedOperationError, match="caloric model"):
        thermal.molar_heat_capacity_v(1.0, 300.0)
