//! Bounded pressure tables for electronic and derived residual corrections.

use super::{debye_function_3, MieGruneisenDebye, GAS_CONSTANT};
use crate::validation::{finite_result, finite_state, positive_parameter, positive_state};
use crate::{EosError, EosResult, IsothermalEos, ThermalEos};

/// Finite piecewise-linear pressure table with no temperature extrapolation.
#[derive(Clone, Debug, PartialEq)]
pub struct PressureTable {
    temperatures: Vec<f64>,
    pressures: Vec<f64>,
}

impl PressureTable {
    /// Construct a table, optionally requiring nondecreasing pressures.
    ///
    /// # Errors
    /// Rejects mismatched, nonfinite, or unordered coordinates.
    pub fn new(temperatures: Vec<f64>, pressures: Vec<f64>, monotone: bool) -> EosResult<Self> {
        if temperatures.len() < 2
            || temperatures.len() != pressures.len()
            || temperatures
                .iter()
                .chain(&pressures)
                .any(|x| !x.is_finite())
            || temperatures[0] < 0.0
            || temperatures.windows(2).any(|x| x[0] >= x[1])
            || (monotone && pressures.windows(2).any(|x| x[0] > x[1]))
        {
            return Err(EosError::InvalidParameter {
                name: "pressure table",
                reason: "requires matching finite arrays and increasing nonnegative temperatures",
            });
        }
        Ok(Self {
            temperatures,
            pressures,
        })
    }

    fn bounds(&self) -> [f64; 2] {
        [
            self.temperatures[0],
            self.temperatures[self.temperatures.len() - 1],
        ]
    }

    fn contains(&self, temperature: f64) -> bool {
        let [lo, hi] = self.bounds();
        temperature.is_finite() && temperature >= lo && temperature <= hi
    }

    fn pressure(&self, temperature: f64) -> EosResult<f64> {
        if !self.contains(temperature) {
            return Err(EosError::InvalidState {
                name: "temperature",
                reason: "outside pressure table",
            });
        }
        let i = self
            .temperatures
            .partition_point(|t| *t < temperature)
            .clamp(1, self.temperatures.len() - 1);
        let fraction = (temperature - self.temperatures[i - 1])
            / (self.temperatures[i] - self.temperatures[i - 1]);
        finite_result(
            self.pressures[i - 1] + fraction * (self.pressures[i] - self.pressures[i - 1]),
        )
    }
}

/// Reference-temperature Debye pressure plus a bounded electronic table.
#[derive(Clone, Debug, PartialEq)]
pub struct DebyeTabulatedThermalPressure<R> {
    /// Debye model, including its reference isotherm.
    pub debye: MieGruneisenDebye<R>,
    electronic: PressureTable,
}

impl<R: IsothermalEos> DebyeTabulatedThermalPressure<R> {
    /// Compose an integrated Debye model and electronic pressure table.
    ///
    /// # Errors
    /// Rejects a reference temperature outside the table.
    pub fn new(debye: MieGruneisenDebye<R>, electronic: PressureTable) -> EosResult<Self> {
        electronic.pressure(debye.tr)?;
        Ok(Self { debye, electronic })
    }
}

impl<R: IsothermalEos> ThermalEos for DebyeTabulatedThermalPressure<R> {
    type Reference = R;
    fn reference_eos(&self) -> &R {
        &self.debye.rt_eos
    }
    fn reference_temperature(&self) -> f64 {
        self.debye.tr
    }
    fn thermal_pressure(&self, volume: f64, temperature: f64) -> EosResult<f64> {
        finite_result(
            self.debye.thermal_pressure(volume, temperature)?
                + self.electronic.pressure(temperature)?
                - self.electronic.pressure(self.debye.tr)?,
        )
    }
    /// Thermal expansivity up to the table's end points: a one-sided
    /// second-order difference replaces the centred one where the centred
    /// step would extrapolate the table, as in the Python model.
    fn thermal_expansivity(
        &self,
        volume: f64,
        temperature: f64,
        relative_step: f64,
    ) -> EosResult<f64> {
        let volume = positive_state(volume, "volume")?;
        let temperature = positive_state(temperature, "temperature")?;
        let relative_step = positive_state(relative_step, "relative_step")?;
        let step = (relative_step * temperature).min(0.49 * temperature);
        let pressure_derivative = bounded_difference(
            |t| self.pressure(volume, t),
            temperature,
            step,
            |t| t > 0.0 && self.electronic.contains(t),
        )?;
        finite_result(pressure_derivative / self.bulk_modulus(volume, temperature, 1.0e-6)?)
    }
}

/// Absolute phonon pressure with separate cold/ambient volumes and bounded tables.
/// This pressure reconstruction supplies no electronic caloric potential.
#[derive(Clone, Debug, PartialEq)]
pub struct AsymptoticDebyeTabulatedPressure<R> {
    /// Cold 0 K reference curve.
    pub rt_eos: R,
    tr: f64,
    theta0: f64,
    gamma0: f64,
    a: f64,
    b: f64,
    n: f64,
    cold_volume_ratio: f64,
    electronic: PressureTable,
    residual: PressureTable,
    volume_ratio_range: [f64; 2],
    temperature_range: [f64; 2],
}

impl<R: IsothermalEos> AsymptoticDebyeTabulatedPressure<R> {
    /// Construct the bounded absolute pressure surface, in molar J/bar/mol units.
    ///
    /// # Errors
    /// Rejects invalid coefficients, bounds, or incomplete temperature tables.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        rt_eos: R,
        tr: f64,
        theta0: f64,
        gamma0: f64,
        a: f64,
        b: f64,
        n: f64,
        cold_volume_ratio: f64,
        electronic: PressureTable,
        residual: PressureTable,
        volume_ratio_range: [f64; 2],
        temperature_range: [f64; 2],
    ) -> EosResult<Self> {
        for (bounds, positive) in [(volume_ratio_range, true), (temperature_range, false)] {
            if bounds.iter().any(|x| !x.is_finite())
                || bounds[0] < 0.0
                || (positive && bounds[0] <= 0.0)
                || bounds[0] >= bounds[1]
            {
                return Err(EosError::InvalidParameter {
                    name: "reconstruction bounds",
                    reason: "requires ordered finite nonnegative bounds",
                });
            }
        }
        if !a.is_finite()
            || !(0.0..=1.0).contains(&a)
            || tr < temperature_range[0]
            || tr > temperature_range[1]
        {
            return Err(EosError::InvalidParameter {
                name: "a or Tr",
                reason: "outside reconstruction bounds",
            });
        }
        for t in temperature_range {
            electronic.pressure(t)?;
            residual.pressure(t)?;
        }
        Ok(Self {
            rt_eos,
            tr: positive_parameter(tr, "Tr")?,
            theta0: positive_parameter(theta0, "theta0")?,
            gamma0: positive_parameter(gamma0, "gamma0")?,
            a,
            b: positive_parameter(b, "b")?,
            n: positive_parameter(n, "n")?,
            cold_volume_ratio: positive_parameter(cold_volume_ratio, "cold_volume_ratio")?,
            electronic,
            residual,
            volume_ratio_range,
            temperature_range,
        })
    }

    fn ambient_volume(&self) -> f64 {
        self.rt_eos.reference_volume() / self.cold_volume_ratio
    }

    fn contains_volume(&self, volume: f64) -> bool {
        let ratio = volume / self.ambient_volume();
        let [lo, hi] = self.volume_ratio_range;
        ratio >= lo - 16.0 * f64::EPSILON && ratio <= hi + 16.0 * f64::EPSILON
    }

    fn contains_temperature(&self, temperature: f64) -> bool {
        let [lo, hi] = self.temperature_range;
        temperature.is_finite() && temperature >= lo && temperature <= hi
    }

    fn volume_root(&self, pressure: f64, temperature: f64, f_dac: f64) -> EosResult<f64> {
        let target = finite_state(pressure, "pressure")?;
        bounded_root(
            |v| {
                Ok(self.pressure(v, temperature)?
                    - f_dac * self.thermal_pressure_increment(v, temperature)?
                    - target)
            },
            self.volume_ratio_range.map(|x| x * self.ambient_volume()),
        )
    }
}

impl<R: IsothermalEos> ThermalEos for AsymptoticDebyeTabulatedPressure<R> {
    type Reference = R;
    fn reference_eos(&self) -> &R {
        &self.rt_eos
    }
    fn reference_temperature(&self) -> f64 {
        self.tr
    }
    fn thermal_pressure(&self, volume: f64, temperature: f64) -> EosResult<f64> {
        let ratio = positive_state(volume, "volume")? / self.ambient_volume();
        if !self.contains_volume(volume) || !self.contains_temperature(temperature) {
            return Err(EosError::InvalidState {
                name: "volume or temperature",
                reason: "outside reconstruction domain",
            });
        }
        let gamma = self.gamma0 * (1.0 + self.a * (ratio.powf(self.b) - 1.0));
        let theta = self.theta0
            * ratio.powf(-(1.0 - self.a) * self.gamma0)
            * (-(gamma - self.gamma0) / self.b).exp();
        let energy = if temperature == 0.0 {
            0.0
        } else {
            3.0 * self.n * GAS_CONSTANT * temperature * debye_function_3(theta / temperature)?
        };
        finite_result(
            gamma * energy / volume / 1.0e4
                + self.electronic.pressure(temperature)?
                + self.residual.pressure(temperature)?,
        )
    }
    fn thermal_pressure_increment(&self, volume: f64, temperature: f64) -> EosResult<f64> {
        Ok(self.thermal_pressure(volume, temperature)? - self.thermal_pressure(volume, self.tr)?)
    }
    /// Bulk modulus on the closed reconstruction domain, including 0 K: a
    /// one-sided second-order difference replaces the centred one where the
    /// centred step would leave the volume-ratio range, as in the Python model.
    fn bulk_modulus(&self, volume: f64, temperature: f64, relative_step: f64) -> EosResult<f64> {
        let volume = positive_state(volume, "volume")?;
        let temperature = finite_state(temperature, "temperature")?;
        let relative_step = positive_state(relative_step, "relative_step")?;
        let derivative = bounded_difference(
            |v| self.pressure(v, temperature),
            volume,
            relative_step * volume,
            |v| self.contains_volume(v),
        )?;
        finite_result(-volume * derivative)
    }
    /// Thermal expansivity at a positive temperature up to the stated
    /// temperature bound, with the same one-sided rule as
    /// [`Self::bulk_modulus`].
    fn thermal_expansivity(
        &self,
        volume: f64,
        temperature: f64,
        relative_step: f64,
    ) -> EosResult<f64> {
        let volume = positive_state(volume, "volume")?;
        let temperature = positive_state(temperature, "temperature")?;
        let relative_step = positive_state(relative_step, "relative_step")?;
        let step = (relative_step * temperature).min(0.49 * temperature);
        let pressure_derivative = bounded_difference(
            |t| self.pressure(volume, t),
            temperature,
            step,
            |t| self.contains_temperature(t),
        )?;
        finite_result(pressure_derivative / self.bulk_modulus(volume, temperature, 1.0e-6)?)
    }
    fn volume(&self, pressure: f64, temperature: f64) -> EosResult<f64> {
        self.volume_root(pressure, temperature, 0.0)
    }
    fn volume_with_dac_confinement(
        &self,
        pressure: f64,
        temperature: f64,
        f_dac: f64,
    ) -> EosResult<f64> {
        if !f_dac.is_finite() || !(0.0..1.0).contains(&f_dac) {
            return Err(EosError::InvalidState {
                name: "f_dac",
                reason: "must lie in [0, 1)",
            });
        }
        self.volume_root(pressure, temperature, f_dac)
    }
}

/// Second-order first derivative that never evaluates outside `inside`.
///
/// Centred, `(f(x + h) - f(x - h)) / (2 h)`, exactly as the generic
/// [`ThermalEos`] derivatives, where both neighbours lie inside; otherwise the
/// one-sided `(-3 f(x) + 4 f(x + h) - f(x + 2 h)) / (2 h)` with `h` pointing
/// into the domain. Mirrors the Python `bounded_difference`.
fn bounded_difference<F: Fn(f64) -> EosResult<f64>, I: Fn(f64) -> bool>(
    function: F,
    x: f64,
    step: f64,
    inside: I,
) -> EosResult<f64> {
    let h = if !inside(x + step) {
        -step
    } else if !inside(x - step) {
        step
    } else {
        return Ok((function(x + step)? - function(x - step)?) / (2.0 * step));
    };
    Ok((-3.0 * function(x)? + 4.0 * function(x + h)? - function(x + 2.0 * h)?) / (2.0 * h))
}

fn bounded_root<F: Fn(f64) -> EosResult<f64>>(
    function: F,
    [mut lo, mut hi]: [f64; 2],
) -> EosResult<f64> {
    let mut left = function(lo)?;
    let right = function(hi)?;
    if left.abs() <= 1e-10 {
        return Ok(lo);
    }
    if right.abs() <= 1e-10 {
        return Ok(hi);
    }
    if left.signum() == right.signum() {
        return Err(EosError::OutsideInvertibleRange);
    }
    for _ in 0..256 {
        let mid = (lo + hi) / 2.0;
        let value = function(mid)?;
        if value.abs() <= 1e-10 || (hi - lo).abs() <= 1e-13 * mid.abs().max(1.0) {
            return Ok(mid);
        }
        if value.signum() == left.signum() {
            lo = mid;
            left = value;
        } else {
            hi = mid;
        }
    }
    Err(EosError::OutsideInvertibleRange)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::isothermal::BM3;

    #[test]
    fn table_validation_and_interpolation_are_bounded() {
        for (t, p, monotone) in [
            (vec![0.0], vec![0.0], true),
            (vec![0.0, 300.0], vec![0.0], true),
            (vec![300.0, 300.0], vec![0.0, 1.0], true),
            (vec![-1.0, 300.0], vec![0.0, 1.0], true),
            (vec![0.0, f64::NAN], vec![0.0, 1.0], true),
            (vec![0.0, 300.0], vec![1.0, 0.0], true),
        ] {
            assert!(PressureTable::new(t, p, monotone).is_err());
        }
        let table =
            PressureTable::new(vec![0.0, 300.0, 1000.0], vec![0.0, 0.3, 1.0], true).unwrap();
        for (t, p) in [
            (0.0, 0.0),
            (150.0, 0.15),
            (300.0, 0.3),
            (650.0, 0.65),
            (1000.0, 1.0),
        ] {
            assert!((table.pressure(t).unwrap() - p).abs() < 1e-12);
        }
        assert!(table.pressure(-1.0).is_err());
        assert!(table.pressure(1001.0).is_err());
        assert!(table.pressure(f64::NAN).is_err());
        let reference = BM3::new(1.0, 160.0, 4.0).unwrap();
        let debye = MieGruneisenDebye::new(reference, 300.0, 800.0, 1.5, 1.0, 2.0).unwrap();
        let model = DebyeTabulatedThermalPressure::new(debye, table).unwrap();
        assert!(model.thermal_pressure(0.8, 300.0).unwrap().abs() < 1e-12);
        assert!(model.thermal_pressure(0.8, 1001.0).is_err());
    }

    #[test]
    fn derivatives_are_centred_inside_and_one_sided_at_the_bounds() {
        let table = || PressureTable::new(vec![0.0, 3000.0], vec![0.0, 3.0], true).unwrap();
        let model = AsymptoticDebyeTabulatedPressure::new(
            BM3::new(1.0, 160.0, 4.0).unwrap(),
            300.0,
            300.0,
            2.0,
            0.5,
            1.0,
            1.0,
            0.99,
            table(),
            table(),
            [0.6, 1.0],
            [0.0, 3000.0],
        )
        .unwrap();
        let ambient = 1.0 / 0.99;
        let centred = |v: f64, t: f64| {
            let h = 1e-6 * v;
            -v * ((model.pressure(v + h, t).unwrap() - model.pressure(v - h, t).unwrap())
                / (2.0 * h))
        };
        for ratio in [0.6 + 2e-6, 0.8, 1.0 - 2e-6] {
            let v = ratio * ambient;
            // Interior values keep the generic centred rule bit for bit.
            assert_eq!(
                model.bulk_modulus(v, 1500.0, 1e-6).unwrap().to_bits(),
                centred(v, 1500.0).to_bits()
            );
        }
        for (ratio, inward) in [(0.6, 1.0), (1.0, -1.0)] {
            let v = ratio * ambient;
            let edge = model.bulk_modulus(v, 0.0, 1e-6).unwrap();
            let near = centred(v * (1.0 + inward * 1e-5), 0.0);
            assert!((edge / near - 1.0).abs() < 1e-4, "{edge} {near}");
        }
        assert!(model
            .bulk_modulus(0.6 * ambient * (1.0 - 1e-9), 300.0, 1e-6)
            .is_err());
        assert!(model
            .thermal_expansivity(0.8 * ambient, 3000.0, 1e-5)
            .is_ok());
        assert!(model
            .thermal_expansivity(0.8 * ambient, 3000.1, 1e-5)
            .is_err());
        assert!(model.thermal_expansivity(0.8 * ambient, 0.0, 1e-5).is_err());
    }
}
