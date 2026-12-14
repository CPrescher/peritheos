"""Composable multi-oscillator Gruneisen thermal-pressure equation."""

from __future__ import annotations

import numpy as np
from scipy.constants import R

from peritheos.errors import EosValidationError

from .. import (
    EosBase,
    NumericType,
    ThermalEOS,
    _native_for_exact_model,
    _native_thermal_evaluate,
    validate_finite_scalar,
    validate_positive_scalar,
    validate_volume,
)
from ._gauss_kronrod import integrate_gauss_kronrod


class MultiOscillatorGruneisenThermalEOS(ThermalEOS):
    """Multi-oscillator Gruneisen thermal pressure on a chosen reference isotherm.

    Two Einstein oscillators, optional Bose modes, intrinsic anharmonicity and
    free-electron terms add a thermal pressure to ``rt_eos``. Volumes are
    molar, in J bar^-1 mol^-1 (cm^3/mol divided by ten), pressures in GPa and
    temperatures in K. The constructor documents each coefficient;
    ``Sokolova2016`` is a compatibility alias of this class.

    On expansion the Gruneisen parameter has a pole where the reference bulk
    modulus or ``3K - 2Pt`` stops being positive; a volume at or beyond that
    point raises ``EosValidationError``. ``K K'`` in the Gruneisen parameter
    is ``-V dK/dV`` of the reference: exact for Holzapfel, the
    Birch-Murnaghan orders, Murnaghan and Vinet, otherwise a fourth-order
    difference of its bulk modulus accurate to about 1e-12. The Python and
    native paths integrate it with the same adaptive Gauss-Kronrod rule.
    """

    def __init__(
        self,
        rt_eos: EosBase,
        Tr: float,
        QE1o: float,
        mE1: float,
        QE2o: float,
        mE2: float,
        delta: float,
        t: float,
        a_0: float,
        m: float,
        g: float,
        e_0: float,
        beta: float = 0.0,
        QBo: float = 1.0,
        d: float = 1.0,
        mb: float = 0.0,
        QB1o: float = 1.0,
        d1: float = 1.0,
        mb1: float = 0.0,
        n: float | None = None,
    ):
        """
        Multi-oscillator Gruneisen thermal-pressure correction.

        The reference isotherm is an independent component and may be any
        :class:`~peritheos.eos.EosBase` that provides pressure and bulk
        modulus. ``K K'`` in the Gruneisen parameter is ``-V dK/dV``: exact for
        a built-in Holzapfel, Birch-Murnaghan, Murnaghan or Vinet reference,
        otherwise a fourth-order difference of the reference's
        ``bulk_modulus``. A ``bulk_modulus_derivative`` override of the
        reference is not used.

        The optional ``beta`` and Bose-mode parameters reproduce the complete
        pressure expression in the original calculation model. Their defaults
        preserve the reduced form used by existing Peritheos releases.

        Parameters
        ----------
        rt_eos : EosBase
            Freely chosen reference-temperature equation of state
        Tr : float
            Reference temperature in [K] for the EOS (typically 298.15 K)
        QE1o : float
            Einstein characteristic temperature, Theta_1 in [K]
        mE1 : float
            The first Einstein number
        QE2o : float
            Einstein characteristic temperature, Theta_02 in [K]
        mE2 : float
            The second Einstein number
        delta : float
            Additive normalizing constant for the Gruneisen parameter
        t : float
            Generalized Gruneisen parameter
        a_0 : float
            Intrinsic anharmonicity parameter in 10^-6 K^-1
        m : float
            Anharmonic analogue of the Grüneisen parameter
        g : float
            Electronic analogue of the Grüneisen parameter
        e_0 : float
            Free-electron parameter in 10^-6 K^-1
        beta : float
            Volume-dependent correction to ``t``. The model uses
            ``t - beta * (V/V0)^(1/3)``.
        QBo, QB1o : float
            Reference characteristic temperatures of the two generalized
            Bose-Einstein modes in [K].
        d, d1 : float
            Positive dispersion parameters for the Bose-Einstein modes.
        mb, mb1 : float
            Non-negative multiplicities of the Bose-Einstein modes.
        n : float, optional
            Number of atoms per chemical formula. This should be supplied for
            new model compositions. If omitted, the value is read from a
            reference EOS that exposes ``n`` for compatibility with earlier
            Holzapfel-based usage.
        """
        super().__init__(rt_eos)
        self.Tr = validate_positive_scalar(Tr, "Tr")
        self.QE1o = validate_positive_scalar(QE1o, "QE1o")
        self.mE1 = validate_finite_scalar(mE1, "mE1")
        self.QE2o = validate_positive_scalar(QE2o, "QE2o")
        self.mE2 = validate_finite_scalar(mE2, "mE2")
        if self.mE1 < 0 or self.mE2 < 0:
            raise EosValidationError("Einstein multiplicities must not be negative")
        self.delta = validate_finite_scalar(delta, "delta")
        self.t = validate_finite_scalar(t, "t")
        self.a_0 = validate_finite_scalar(a_0, "a_0")
        self.m = validate_finite_scalar(m, "m")
        self.g = validate_finite_scalar(g, "g")
        self.e_0 = validate_finite_scalar(e_0, "e_0")
        self.beta = validate_finite_scalar(beta, "beta")
        self.QBo = validate_positive_scalar(QBo, "QBo")
        self.d = validate_positive_scalar(d, "d")
        self.mb = validate_finite_scalar(mb, "mb")
        self.QB1o = validate_positive_scalar(QB1o, "QB1o")
        self.d1 = validate_positive_scalar(d1, "d1")
        self.mb1 = validate_finite_scalar(mb1, "mb1")
        if self.mb < 0 or self.mb1 < 0:
            raise EosValidationError(
                "Bose-Einstein multiplicities must not be negative"
            )
        if n is None:
            n = getattr(rt_eos, "n", None)
        if n is None:
            raise EosValidationError(
                "n must be supplied when the reference isotherm does not expose it"
            )
        self.n = validate_positive_scalar(n, "n")
        reference_native = _native_for_exact_model(rt_eos)
        if (
            reference_native is not None
            and type(self) is MultiOscillatorGruneisenThermalEOS
        ):
            from peritheos import _rust

            self._native = _rust.ThermalEos.multi_oscillator_gruneisen(
                reference_native,
                self.Tr,
                self.QE1o,
                self.mE1,
                self.QE2o,
                self.mE2,
                self.delta,
                self.t,
                self.a_0,
                self.m,
                self.g,
                self.e_0,
                self.beta,
                self.QBo,
                self.d,
                self.mb,
                self.QB1o,
                self.d1,
                self.mb1,
                self.n,
            )

    def _volume_terms(self, V: NumericType) -> tuple[np.ndarray, ...]:
        """Precompute the volume-dependent terms in the pressure expression."""
        volume = np.asarray(validate_volume(V), dtype=float)
        x = volume / self.rt_eos.V0  # fractional volume
        Px = self.rt_eos.pressure(volume)
        KT = self.rt_eos.bulk_modulus(volume)
        # Reject a volume past the spinodal before integrating towards it.
        _check_reference_spinodal(x, x, Px, KT, self.t, self.beta)
        kkx = _bulk_modulus_times_derivative(self.rt_eos, volume)

        # Equation (10), following the original calculation model.
        generalized_t = self.t - self.beta * np.cbrt(x)
        gamV = (-3 * KT + 2 * Px * generalized_t + 9 * kkx - 6 * generalized_t * KT) / (
            6 * (3 * KT - 2 * Px * generalized_t)
        ) + self.delta

        # Exponent in equation (9), obtained by integrating gamma(V) / V.
        expp = np.exp(I_gamV(x, self.delta, self.t, self.rt_eos, self.beta))

        QB = self.QBo * expp
        QB1 = self.QB1o * expp
        QE1 = self.QE1o * expp
        QE2 = self.QE2o * expp
        reference_oscillator_pressure = (
            self.mb * R * (_bose_energy(QB, self.Tr, self.d) * gamV / volume)
            + self.mb1 * R * (_bose_energy(QB1, self.Tr, self.d1) * gamV / volume)
            + self.mE1 * R * (_einstein_energy(QE1, self.Tr) * gamV / volume)
            + self.mE2 * R * (_einstein_energy(QE2, self.Tr) * gamV / volume)
        )
        squared_temperature_coefficient = (
            3
            / 2
            * self.n
            * R
            / 1000000
            / volume
            * (self.a_0 * x**self.m * self.m + self.e_0 * x**self.g * self.g)
        )

        return (
            volume,
            np.asarray(gamV),
            QB,
            QB1,
            QE1,
            QE2,
            np.asarray(reference_oscillator_pressure),
            np.asarray(squared_temperature_coefficient),
        )

    def _thermal_pressure_from_volume_terms(
        self, volume_terms: tuple[np.ndarray, ...], T: NumericType
    ) -> NumericType:
        """Evaluate thermal pressure using prepared fixed-volume terms."""
        temperatures = np.asarray(T, dtype=float)
        if not np.all(np.isfinite(temperatures)) or np.any(temperatures <= 0):
            raise EosValidationError("Temperature must be finite and greater than zero")
        try:
            V, gamV, QB, QB1, QE1, QE2, reference_pressure, t2_coefficient, T = (
                np.broadcast_arrays(*volume_terms, temperatures)
            )
        except ValueError as error:
            raise EosValidationError(
                "V and T must have broadcast-compatible shapes"
            ) from error

        # Equation (12) for the different oscillator contributions at T and Tr.
        PB = self.mb * R * (_bose_energy(QB, T, self.d) * gamV / V)
        PB1 = self.mb1 * R * (_bose_energy(QB1, T, self.d1) * gamV / V)
        PE1 = self.mE1 * R * (_einstein_energy(QE1, T) * gamV / V)
        PE2 = self.mE2 * R * (_einstein_energy(QE2, T) * gamV / V)

        # R [J mol^-1 K^-1] divided by V [J bar^-1 mol^-1] produces bar.
        Pth_bar = (
            PB
            + PB1
            + PE1
            + PE2
            - reference_pressure
            + t2_coefficient * (T**2 - self.Tr**2)
        )
        return self._scalar_or_array(np.asarray(Pth_bar / 10000))

    def _thermal_pressure_function(self, V: float):
        """Prepare the costly volume integral once for temperature inversion."""
        if hasattr(self, "_native"):
            return lambda temperature: _native_thermal_evaluate(
                self._native, "thermal_pressure", V, temperature
            )
        volume_terms = self._volume_terms(V)
        return lambda temperature: self._thermal_pressure_from_volume_terms(
            volume_terms, temperature
        )

    def bulk_modulus(
        self, V: NumericType, T: NumericType, relative_step: float = 1.0e-6
    ) -> NumericType:
        """Return the isothermal bulk modulus ``-V (dP/dV)_T`` in GPa.

        The central difference of :class:`~peritheos.eos.ThermalEOS`, refused
        with ``EosValidationError`` where a pole of the Gruneisen parameter at
        ``3K - 2Pt = 0`` is within 100 steps, so that its truncation error
        ``(h / d)^2`` would exceed about 1e-4. The native model applies the
        same rule.
        """
        relative_step = validate_positive_scalar(relative_step, "relative_step")
        if _native_for_exact_model(self) is None or relative_step != 1.0e-6:
            volumes, _ = self._broadcast_state(V, T)
            _check_difference_distance(
                self.rt_eos, self.t, self.beta, volumes, relative_step * volumes
            )
        return super().bulk_modulus(V, T, relative_step)

    def thermal_pressure(self, V: NumericType, T: NumericType) -> NumericType:
        """Calculate the multi-oscillator thermal pressure.

        Parameters
        ----------
        V : NumericType
            Molar volume in [J bar^-1], equal to [cm^3/mol] / 10
        T : NumericType
            Temperature in [K]

        Returns
        -------
        thermal_pressure : NumericType
            Thermal pressure in [GPa]
        """
        if hasattr(self, "_native"):
            volumes, temperatures = self._broadcast_state(V, T)
            return _native_thermal_evaluate(
                self._native, "thermal_pressure", volumes, temperatures
            )
        return self._thermal_pressure_from_volume_terms(self._volume_terms(V), T)


def _einstein_energy(theta, temperature):
    """Return Einstein oscillator energy in kelvin without exponential overflow."""
    ratio = theta / temperature
    decay = np.exp(-ratio)
    thermal_part = theta * decay / (-np.expm1(-ratio))
    return theta / 2 + thermal_part


def _bose_energy(theta, temperature, dispersion):
    """Return generalized Bose-mode energy in kelvin without overflow."""
    exponent = dispersion * np.log1p(theta / (temperature * dispersion))
    decay = np.exp(-exponent)
    occupation = decay / (-np.expm1(-exponent))
    zero_point = theta * (dispersion - 1) / (2 * dispersion)
    thermal_part = (
        temperature
        * theta
        * dispersion
        * occupation
        / (temperature * dispersion + theta)
    )
    return zero_point + thermal_part


def I_gamV(x, delta, t, rt_eos, beta=0.0):
    """
    Integral of the Gruneisen parameter over the volume ratio (from x to 1).

    Parameters
    ----------
    x : float
        Fractional volume (V/Vo)
    delta : float
        Additive normalizing constant for the Gruneisen parameter
    t : float
        Generalized Gruneisen parameter
    rt_eos : RT_EOS
        room temperature equation of state object used for the calculation
    beta : float
        Volume-dependent correction to ``t``

    Returns
    -------
    I_gamV : float
        Integral of the Gruneisen parameter over the volume ratio (from x to 1)
    """

    V0 = rt_eos.V0
    native = _native_for_exact_model(rt_eos)

    def integral(x_i):
        if np.isclose(x_i, 1.0, rtol=0.0, atol=8 * np.finfo(float).eps):
            return 0.0

        def f_gamV_x(x):
            volume = x * V0
            Px_x, KT_x = _reference_pressure_and_bulk_modulus(rt_eos, native, volume)
            _check_reference_spinodal(x_i, x, Px_x, KT_x, t, beta)
            kkx_x = _bulk_modulus_times_derivative(rt_eos, volume)
            generalized_t = t - beta * np.cbrt(x)
            return (
                delta
                + (
                    -3 * KT_x
                    + 2 * Px_x * generalized_t
                    + 9 * kkx_x
                    - 6 * generalized_t * KT_x
                )
                / (6 * (3 * KT_x - 2 * Px_x * generalized_t))
            ) / x

        return integrate_gauss_kronrod(f_gamV_x, x_i, 1.0)

    x_values = np.asarray(x, dtype=float)
    if not np.all(np.isfinite(x_values)) or np.any(x_values <= 0):
        raise EosValidationError("Volume ratio must be finite and greater than zero")
    integrals = np.array([integral(float(x_i)) for x_i in x_values.flat]).reshape(
        x_values.shape
    )
    if integrals.ndim == 0:
        return float(integrals)
    return integrals


def _reference_pressure_and_bulk_modulus(rt_eos, native, volumes):
    """Reference pressure and bulk modulus at a 1-D array of volumes.

    A Python isotherm without a native model is called one scalar volume at a
    time, so one that accepts only scalars works.
    """
    if native is not None:
        return (
            np.asarray(native.pressure_array(volumes), dtype=float),
            np.asarray(native.bulk_modulus_array(volumes), dtype=float),
        )
    return (
        np.array([_as_scalar(rt_eos.pressure(v)) for v in volumes.tolist()]),
        np.array([_as_scalar(rt_eos.bulk_modulus(v)) for v in volumes.tolist()]),
    )


def _as_scalar(value):
    """Return a one-element result of a user isotherm as a float."""
    return float(np.asarray(value, dtype=float).reshape(()))


def _check_difference_distance(rt_eos, t, beta, volumes, steps):
    """Refuse a bulk-modulus difference within 100 steps of a ``3K - 2Pt`` pole.

    Mirrors ``MultiOscillatorGruneisen::check_difference_distance`` in Rust:
    the thermal pressure grows as ``1 / (x_p - x)`` there, so a central
    difference with step ``h`` at distance ``d`` errs by about ``(h / d)^2``;
    100 steps bounds that near 1e-4. The distance is the secant estimate
    ``h + D(V + h) / |dD/dV|`` from ``D = 3K - 2Pt`` at the two points.
    """
    volumes = np.atleast_1d(np.asarray(volumes, dtype=float)).ravel()
    steps = np.broadcast_to(np.asarray(steps, dtype=float), volumes.shape).ravel()
    native = _native_for_exact_model(rt_eos)

    def denominator(points):
        pressure, bulk_modulus = _reference_pressure_and_bulk_modulus(
            rt_eos, native, points
        )
        generalized_t = t - beta * np.cbrt(points / rt_eos.V0)
        return 3.0 * bulk_modulus - 2.0 * pressure * generalized_t

    upper = denominator(volumes + steps)
    lower = denominator(volumes - steps)
    slope = (upper - lower) / (2.0 * steps)
    with np.errstate(divide="ignore", invalid="ignore"):
        far = (slope >= 0.0) | (steps + upper / -slope >= 100.0 * steps)
    valid = (upper > 0.0) & far
    if not np.all(valid):
        ratio = float(volumes[~valid][0] / rt_eos.V0)
        raise EosValidationError(
            f"Volume ratio V/V0 = {ratio:.6g} is within 100 difference steps of "
            "the pole of the Gruneisen parameter where 3K - 2Pt = 0, where the "
            "finite-difference bulk modulus would be wrong by more than about 1e-4"
        )


def _bulk_modulus_times_derivative(rt_eos, volume):
    """Return ``K dK/dP = -V dK/dV`` of the reference isotherm.

    A built-in isotherm uses the native ``dK/dV``: exact where the model has a
    closed form (Holzapfel, the Birch-Murnaghan orders, Murnaghan, Vinet),
    otherwise the fourth-order difference below. Any other isotherm uses that
    difference of its ``bulk_modulus``, one scalar volume at a time.
    """
    volumes = np.asarray(volume, dtype=float)
    native = _native_for_exact_model(rt_eos)
    if native is not None:
        derivative = np.asarray(
            native.bulk_modulus_volume_derivative_array(np.atleast_1d(volumes)),
            dtype=float,
        ).reshape(volumes.shape)
    else:
        derivative = np.array(
            [_bulk_modulus_volume_difference(rt_eos, v) for v in volumes.flat]
        ).reshape(volumes.shape)
    return -volumes * derivative


def _bulk_modulus_volume_difference(rt_eos, volume):
    """Fourth-order central difference of ``dK/dV`` with step ``2e-4 V``.

    The same stencil as the default ``IsothermalEos::bulk_modulus_volume_derivative``
    in Rust; truncation and rounding are both about 1e-12 relative.
    """
    step = 2.0e-4 * volume
    near = _as_scalar(rt_eos.bulk_modulus(volume + step)) - _as_scalar(
        rt_eos.bulk_modulus(volume - step)
    )
    far = _as_scalar(rt_eos.bulk_modulus(volume + 2.0 * step)) - _as_scalar(
        rt_eos.bulk_modulus(volume - 2.0 * step)
    )
    return (8.0 * near - far) / (12.0 * step)


def _check_reference_spinodal(x_state, x, Px, KT, t, beta):
    """Require a positive bulk modulus and Gruneisen denominator ``3K - 2Pt``.

    Both stop being positive on expansion near the reference isotherm's
    spinodal; beyond that the Gruneisen parameter has a pole and its integral
    from ``x_state`` to 1 is undefined. ``x`` is where the reference curve was
    evaluated: the state itself or a quadrature node between it and 1.
    """
    generalized_t = t - beta * np.cbrt(x)
    valid = (np.asarray(KT) > 0) & (np.asarray(3 * KT - 2 * Px * generalized_t) > 0)
    if not np.all(valid):
        ratios = np.atleast_1d(np.asarray(x_state, dtype=float))
        if ratios.size > 1:
            ratios = ratios[~np.atleast_1d(valid)]
        raise EosValidationError(
            f"Volume ratio V/V0 = {float(ratios.flat[0]):.6g} reaches the reference "
            "isotherm's spinodal between V0 and V, where the bulk modulus or the "
            "Gruneisen denominator 3K - 2Pt is not positive"
        )


def f_gamV(x, Px, KT, kkx, delta, t, beta=0.0):
    """
    Helper function to calculate the Gruneisen parameter at a given temperature and pressure.

    Parameters
    ----------
    x : float
        Fractional volume (V/Vo)
    Px : float
        Pressure in [GPa]
    KT: float
        Bulk modulus at temperature in [GPa]
    kkx: float
        Bulk modulus derivative at temperature
    delta: float
        Additive normalizing constant for the Gruneisen parameter
    t: float
        Generalized Gruneisen parameter
    beta: float
        Volume-dependent correction to ``t``
    """
    generalized_t = t - beta * np.cbrt(x)
    f_gamV_value = (
        delta
        + (-3 * KT + 2 * Px * generalized_t + 9 * KT * kkx - 6 * generalized_t * KT)
        / (6 * (3 * KT - 2 * Px * generalized_t))
    ) / x

    return f_gamV_value
