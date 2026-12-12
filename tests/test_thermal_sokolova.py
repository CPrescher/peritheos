import copy

import numpy as np
import pytest

import peritheos.eos.thermal.multi_oscillator as multi_oscillator_module
from peritheos.eos.rt.holzapfel import Holzapfel
from peritheos.eos.rt.vinet import Vinet
from peritheos.eos.thermal import MultiOscillatorGruneisenThermalEOS
from peritheos.eos.thermal.sokolova2016 import (
    I_gamV,
    Sokolova2016,
    f_gamV,
)
from peritheos.errors import EosValidationError

# diamond parameters
V0 = 0.3414  # in JBar^-1 (same as [cm^3/mol]/10)
K0 = 441.5  # in GPa
K0_kbar = (
    K0 * 10
)  # in kbar (original code from Sokolova et al. 2016 works in kbar for K0)
K0_prime = 3.9
Theta_1 = 684  # in K
m1 = 0.564
Theta_2 = 1561  # in K
m2 = 2.436
delta = -0.506
t = 1.085
a_0 = 0
m = 0
e_0 = 0
g = 0

n = 1
z = 6
Tr = 298.15  # in K - Reference temperature

V = V0 * 0.9
T = 3000  # in K
x = V / V0


def test_neutral_class_accepts_an_independent_reference_isotherm():
    eos = MultiOscillatorGruneisenThermalEOS(
        Vinet(V0, K0, K0_prime),
        Tr,
        Theta_1,
        m1,
        Theta_2,
        m2,
        delta,
        t,
        a_0,
        m,
        g,
        e_0,
        n=1.0,
    )

    assert eos.pressure(V0, Tr) == pytest.approx(0.0, abs=1.0e-12)
    pressure = eos.pressure(0.9 * V0, 1800.0)
    assert np.isfinite(pressure)
    assert eos.volume(pressure, 1800.0) == pytest.approx(0.9 * V0)


def test_paper_named_class_is_a_compatibility_alias():
    assert Sokolova2016 is MultiOscillatorGruneisenThermalEOS


def test_diamond_thermal_pressure_regression():
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)
    sokolova_eos = Sokolova2016(
        rt_eos, Tr, Theta_1, m1, Theta_2, m2, delta, t, a_0, m, g, e_0
    )

    assert np.isclose(sokolova_eos.thermal_pressure(V, T), 14.860490047369, rtol=1e-4)


def test_native_temperature_inversion_bypasses_python_integral(monkeypatch):
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)
    eos = Sokolova2016(rt_eos, Tr, Theta_1, m1, Theta_2, m2, delta, t, a_0, m, g, e_0)
    expected_temperature = 2500.0
    pressure = eos.pressure(V, expected_temperature)
    original_integral = multi_oscillator_module.I_gamV
    call_count = 0

    def counting_integral(*args, **kwargs):
        nonlocal call_count
        call_count += 1
        return original_integral(*args, **kwargs)

    monkeypatch.setattr(multi_oscillator_module, "I_gamV", counting_integral)

    assert np.isclose(eos.temperature(pressure, V), expected_temperature)
    assert call_count == 0


def test_f_gamV():
    V = V0 * 0.8
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)
    Px = rt_eos.pressure(V)
    KT = rt_eos.bulk_modulus(V)
    kkx = rt_eos.bulk_modulus_derivative(V)

    x = V / V0

    g0 = delta
    gb = t

    assert np.isclose(f_gamV(x, Px, KT, kkx, g0, gb), 0.879820464953846)


def test_I_gamV_compression():
    V = V0 * 0.9
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)

    x = V / V0

    g0 = delta
    gb = t

    integral = I_gamV(x, g0, gb, rt_eos=rt_eos)

    assert np.isclose(np.exp(integral), 1.09427641040855)


def test_I_gamV_expansion():
    V = V0 * 1.1
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)

    x = V / V0

    g0 = delta
    gb = t

    integral = I_gamV(x, g0, gb, rt_eos=rt_eos)

    assert np.isclose(np.exp(integral), 0.910574451622214)


def test_I_gamV_multiple_volumes():
    V = np.linspace(V0 * 0.8, V0 * 0.6, 21)
    x = V / V0

    g0 = delta
    gb = t
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)

    I_gamV_1 = I_gamV(x, g0, gb, rt_eos=rt_eos)

    assert len(I_gamV_1) == len(V)


def test_complete_pressure_terms_regression():
    """Exercise pressure terms that were previously omitted from the class API."""
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)
    parameters = {
        "beta": 0.35,
        "QBo": 480.0,
        "d": 2.4,
        "mb": 0.75,
        "QB1o": 1120.0,
        "d1": 1.6,
        "mb1": 0.4,
        "a_0": 5.2,
        "m": 1.3,
        "g": 0.8,
        "e_0": 2.7,
    }
    eos = Sokolova2016(
        rt_eos,
        Tr,
        Theta_1,
        m1,
        Theta_2,
        m2,
        delta,
        t,
        parameters["a_0"],
        parameters["m"],
        parameters["g"],
        parameters["e_0"],
        beta=parameters["beta"],
        QBo=parameters["QBo"],
        d=parameters["d"],
        mb=parameters["mb"],
        QB1o=parameters["QB1o"],
        d1=parameters["d1"],
        mb1=parameters["mb1"],
    )

    expected_pressures = (
        (0.72, 900.0, 3.097984574947913),
        (0.88, 2400.0, 17.277569642979014),
        (1.05, 700.0, 2.6221802405808816),
    )
    for volume_ratio, temperature, expected_pressure in expected_pressures:
        volume = V0 * volume_ratio

        assert np.isclose(
            eos.thermal_pressure(volume, temperature),
            expected_pressure,
            rtol=1e-4,
            atol=1e-7,
        )


@pytest.mark.parametrize(
    ("keyword", "value"),
    [
        ("QBo", 0),
        ("d", -1),
        ("mb", -0.1),
        ("QB1o", np.nan),
        ("d1", 0),
        ("mb1", -1),
        ("beta", np.inf),
    ],
)
def test_complete_pressure_parameters_are_validated(keyword, value):
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)
    kwargs = {keyword: value}

    with pytest.raises(ValueError):
        Sokolova2016(
            rt_eos,
            Tr,
            Theta_1,
            m1,
            Theta_2,
            m2,
            delta,
            t,
            a_0,
            m,
            g,
            e_0,
            **kwargs,
        )


def test_thermal_pressure_multiple_volumes_single_temperature():
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)
    sokolova_eos = Sokolova2016(
        rt_eos, Tr, Theta_1, m1, Theta_2, m2, delta, t, a_0, m, g, e_0
    )

    V = np.linspace(V0 * 0.8, V0 * 0.7, 11)
    T = 3000

    thermal_pressures = sokolova_eos.thermal_pressure(V, T)
    assert len(thermal_pressures) == len(V)

    expected_thermal_pressures = (
        np.array(
            [
                143576,
                143214,
                142876,
                142564,
                142277,
                142015,
                141778,
                141566,
                141380,
                141219,
                141084,
            ]
        )
        / 10000
    )
    assert np.allclose(thermal_pressures, expected_thermal_pressures, rtol=1e-4)


def test_thermal_pressure_single_volume_multiple_temperatures():
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)
    sokolova_eos = Sokolova2016(
        rt_eos, Tr, Theta_1, m1, Theta_2, m2, delta, t, a_0, m, g, e_0
    )

    V = V0 * 0.8
    T = np.linspace(2000, 4000, 11)

    thermal_pressures = sokolova_eos.thermal_pressure(V, T)
    assert len(thermal_pressures) == len(T)

    expected_thermal_pressures = (
        np.array(
            [
                81856,
                94020,
                106295,
                118658,
                131089,
                143576,
                156108,
                168678,
                181279,
                193906,
                206556,
            ]
        )
        / 10000
    )
    assert np.allclose(thermal_pressures, expected_thermal_pressures, rtol=1e-4)


def test_thermal_pressure_multiple_volumes_multiple_temperature():
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)
    sokolova_eos = Sokolova2016(
        rt_eos, Tr, Theta_1, m1, Theta_2, m2, delta, t, a_0, m, g, e_0
    )

    V = np.linspace(V0 * 0.8, V0 * 0.7, 11)
    T = np.linspace(2000, 4000, 11)

    thermal_pressures = sokolova_eos.thermal_pressure(V, T)

    assert len(thermal_pressures) == len(V)

    expected_thermal_pressures = (
        np.array(
            [
                81856,
                93690,
                105634,
                117674,
                129802,
                142015,
                154312,
                166694,
                179164,
                191726,
                204387,
            ]
        )
        / 10000
    )
    assert np.allclose(thermal_pressures, expected_thermal_pressures, rtol=1e-4)


def test_thermal_pressure_multiple_volumes_multiple_temperatures_different_number():
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)
    sokolova_eos = Sokolova2016(
        rt_eos, Tr, Theta_1, m1, Theta_2, m2, delta, t, a_0, m, g, e_0
    )

    V = np.linspace(V0 * 0.8, V0 * 0.7, 11)
    T = np.linspace(2000, 4000, 21)

    with pytest.raises(ValueError):
        sokolova_eos.thermal_pressure(V, T)


def test_total_pressure_uses_gpa_consistently():
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)
    sokolova_eos = Sokolova2016(
        rt_eos, Tr, Theta_1, m1, Theta_2, m2, delta, t, a_0, m, g, e_0
    )

    thermal_pressure = sokolova_eos.thermal_pressure(V, T)
    expected = rt_eos.pressure(V) + thermal_pressure

    assert np.isclose(sokolova_eos.pressure(V, T), expected)
    assert np.isclose(expected, 71.8816, rtol=1e-5)


def test_thermal_volume_pressure_round_trip():
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)
    sokolova_eos = Sokolova2016(
        rt_eos, Tr, Theta_1, m1, Theta_2, m2, delta, t, a_0, m, g, e_0
    )
    pressure = sokolova_eos.pressure(V, T)

    calculated_volume = sokolova_eos.calculate_volume(pressure, T)

    assert np.isclose(calculated_volume, V, rtol=1e-10)


def test_thermal_volume_pressure_round_trip_arrays():
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)
    sokolova_eos = Sokolova2016(
        rt_eos, Tr, Theta_1, m1, Theta_2, m2, delta, t, a_0, m, g, e_0
    )
    volumes = np.array([0.95, 0.85, 0.75]) * V0
    temperatures = np.array([500.0, 1500.0, 3000.0])
    pressures = sokolova_eos.pressure(volumes, temperatures)

    calculated_volumes = sokolova_eos.volume(pressures, temperatures)

    assert np.allclose(calculated_volumes, volumes, rtol=1e-10)


def test_zero_pressure_volume_expands_above_reference_temperature():
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)
    sokolova_eos = Sokolova2016(
        rt_eos, Tr, Theta_1, m1, Theta_2, m2, delta, t, a_0, m, g, e_0
    )

    expanded_volume = sokolova_eos.volume(0.0, 3000.0)

    assert expanded_volume > V0
    assert np.isclose(sokolova_eos.pressure(expanded_volume, 3000.0), 0.0, atol=1e-8)


@pytest.mark.parametrize("temperature", [0, -1, np.nan, np.inf])
def test_thermal_pressure_rejects_invalid_temperature(temperature):
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)
    sokolova_eos = Sokolova2016(
        rt_eos, Tr, Theta_1, m1, Theta_2, m2, delta, t, a_0, m, g, e_0
    )

    with pytest.raises(ValueError):
        sokolova_eos.thermal_pressure(V, temperature)


def test_thermal_pressure_is_stable_at_low_temperature():
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)
    sokolova_eos = Sokolova2016(
        rt_eos, Tr, Theta_1, m1, Theta_2, m2, delta, t, a_0, m, g, e_0
    )

    assert np.isfinite(sokolova_eos.thermal_pressure(V, 1.0))


# Run in a child process so that a regression to the old behaviour (the
# quadrature halving every panel near the pole for tens of seconds) fails on the
# timeout instead of stalling the suite.
_EXPANDED_STATES = """
import json, time
from peritheos import get_eos_record
from peritheos.errors import EosValidationError

eos = get_eos_record("gold_sokolova_2013_holzapfel_4").eos
V0 = eos.rt_eos.V0
results = {}
for name, call in [
    ("pressure 1.4 V0", lambda: eos.pressure(1.4 * V0, 300.0)),
    ("pressure 1.36 V0", lambda: eos.pressure(1.36 * V0, 300.0)),
    ("volume -30 GPa", lambda: eos.volume(-30.0, 300.0)),
    ("volume 0 GPa 6000 K", lambda: eos.volume(0.0, 6000.0)),
    ("volume -10 GPa", lambda: eos.volume(-10.0, 300.0)),
    ("volume -20 GPa", lambda: eos.volume(-20.0, 298.15)),
]:
    start = time.perf_counter()
    try:
        value = float(call())
        outcome = ["value", value if name.startswith("pressure") else value / V0]
    except EosValidationError as error:
        outcome = ["error", str(error)]
    results[name] = outcome + [time.perf_counter() - start]
print(json.dumps(results))
"""


def test_expanded_states_past_the_reference_spinodal_fail_fast():
    import json
    import subprocess
    import sys

    completed = subprocess.run(
        [sys.executable, "-c", _EXPANDED_STATES],
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=300,
        check=True,
    )
    results = json.loads(completed.stdout)
    # Gold's Holzapfel reference isotherm has K = 0 near 1.376 V0; the old
    # quadrature returned -20.30 GPa at 1.4 V0 after integrating across the
    # pole of the Gruneisen parameter.
    kind, message, _ = results["pressure 1.4 V0"]
    assert kind == "error"
    assert "volume ratio" in message and "spinodal" in message
    # Just before the spinodal the finite-difference integrand is noisier than
    # the quadrature tolerance; its depth-limited estimate is kept, as before.
    kind, pressure, _ = results["pressure 1.36 V0"]
    assert kind == "value" and pressure == pytest.approx(-20.0866461523, rel=1e-9)
    kind, ratio, _ = results["volume -20 GPa"]
    assert kind == "value" and ratio == pytest.approx(1.319286, abs=1e-6)
    # A tensile target below the reachable range, and a high-temperature
    # isotherm that never reaches zero pressure, are outside the range. The
    # former bisects towards the pole through slow evaluations (about 5 s).
    for name in ("volume -30 GPa", "volume 0 GPa 6000 K"):
        kind, message, _ = results[name]
        assert kind == "error" and "invertible" in message, name
    kind, ratio, _ = results["volume -10 GPa"]
    assert kind == "value" and ratio == pytest.approx(1.07778, abs=1e-5)
    # Past the pole the explicit check fails at once.
    assert results["pressure 1.4 V0"][2] < 2.0
    for name, (_, _, seconds) in results.items():
        assert seconds < 60.0, (name, seconds)


def test_python_path_rejects_volumes_past_the_reference_spinodal():
    rt_eos = Holzapfel(V0, K0, K0_prime, n, z)
    # Diamond's reference isotherm reaches K = 0 near 1.5875 V0.
    with pytest.raises(EosValidationError, match="V/V0 = 1.7 .*spinodal"):
        I_gamV(1.7, delta, t, rt_eos=rt_eos)
    model = MultiOscillatorGruneisenThermalEOS(
        rt_eos, Tr, Theta_1, m1, Theta_2, m2, delta, t, a_0, m, g, e_0
    )
    fallback = copy.copy(model)
    del fallback._native
    with pytest.raises(EosValidationError, match="spinodal"):
        fallback.thermal_pressure(1.7 * V0, 300.0)
    with pytest.raises(EosValidationError, match="spinodal"):
        model.thermal_pressure(1.7 * V0, 300.0)
    # Inside the evaluable range both paths agree.
    assert fallback.thermal_pressure(1.2 * V0, 1000.0) == pytest.approx(
        model.thermal_pressure(1.2 * V0, 1000.0), rel=1e-7
    )
