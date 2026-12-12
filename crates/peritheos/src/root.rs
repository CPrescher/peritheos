use crate::validation::{finite_state, positive_state};
use crate::{EosError, EosResult, IsothermalEos};

const MAX_BRACKET_ITERATIONS: usize = 160;
const MAX_BISECTION_ITERATIONS: usize = 256;
const RELATIVE_ROOT_TOLERANCE: f64 = 1.0e-14;
const RESIDUAL_TOLERANCE: f64 = 1.0e-8;

pub(crate) fn solve_volume<E>(eos: &E, pressure: f64) -> EosResult<f64>
where
    E: IsothermalEos + ?Sized,
{
    solve_volume_function(
        |volume| eos.pressure(volume),
        pressure,
        eos.reference_volume(),
    )
}

#[allow(clippy::similar_names)]
pub(crate) fn solve_volume_function<F>(
    mut pressure_function: F,
    pressure: f64,
    reference_volume: f64,
) -> EosResult<f64>
where
    F: FnMut(f64) -> EosResult<f64>,
{
    let target = finite_state(pressure, "pressure")?;
    let reference_volume = positive_state(reference_volume, "reference volume")?;
    let reference_pressure = pressure_function(reference_volume)?;
    let reference_residual = reference_pressure - target;
    let pressure_tolerance = 1.0e-10 * target.abs().max(reference_pressure.abs()).max(1.0);
    if reference_residual.abs() <= pressure_tolerance {
        return Ok(reference_volume);
    }

    let (lower, lower_residual, upper, upper_residual) = if reference_residual < 0.0 {
        let upper = reference_volume;
        let upper_residual = reference_residual;
        let mut lower = reference_volume;
        let mut lower_residual = reference_residual;
        let minimum_volume = reference_volume * 1.0e-14;

        for _ in 0..MAX_BRACKET_ITERATIONS {
            lower *= 0.8;
            if lower <= minimum_volume {
                break;
            }
            lower_residual = pressure_function(lower)? - target;
            if lower_residual >= 0.0 {
                break;
            }
        }
        if lower_residual < 0.0 {
            return Err(EosError::BracketingFailed);
        }
        (lower, lower_residual, upper, upper_residual)
    } else {
        let lower = reference_volume;
        let lower_residual = reference_residual;
        let mut upper = reference_volume;
        let mut upper_residual = reference_residual;
        let mut previous = reference_volume;
        let maximum_volume = reference_volume * 1.0e4;

        for _ in 0..MAX_BRACKET_ITERATIONS {
            let next = upper * 1.05;
            if next >= maximum_volume {
                break;
            }
            // A state the model cannot evaluate ends the branch.
            let next_residual = branch_value(pressure_function(next))? - target;
            if next_residual > upper_residual {
                // Pressure rose on expansion: the branch that starts at the
                // reference volume ends at a pressure minimum between
                // `previous` and `next`. A volume beyond it belongs to
                // another branch and is never returned.
                (upper, upper_residual) = expansion_branch_end(
                    &mut pressure_function,
                    target,
                    previous,
                    upper,
                    upper_residual,
                    next,
                )?;
                break;
            }
            previous = upper;
            upper = next;
            upper_residual = next_residual;
            if upper_residual <= 0.0 {
                break;
            }
        }
        if upper_residual > 0.0 {
            return Err(EosError::OutsideInvertibleRange);
        }
        (lower, lower_residual, upper, upper_residual)
    };

    let absolute_tolerance = (f64::EPSILON * reference_volume).max(1.0e-14);
    let solver_pressure_tolerance = 8.0 * f64::EPSILON * target.abs().max(1.0);
    let result = bisect_bracket(
        &mut pressure_function,
        target,
        lower,
        lower_residual,
        upper,
        upper_residual,
        absolute_tolerance,
        solver_pressure_tolerance,
    )?;
    check_residual(&mut pressure_function, target, result)
}

/// Report a state the model cannot evaluate as the end of the searched branch.
fn branch_value(value: EosResult<f64>) -> EosResult<f64> {
    match value {
        Err(EosError::InvalidState { .. } | EosError::NonFiniteResult) => {
            Err(EosError::OutsideInvertibleRange)
        }
        other => other,
    }
}

/// Locate the pressure minimum that ends the first expansion branch.
///
/// `middle` has the lowest residual of the three volumes
/// `left <= middle < right`. Returns a volume on the branch whose residual is
/// not positive, with that residual, or the minimum and its positive residual
/// when the branch never reaches the target pressure.
fn expansion_branch_end<F>(
    pressure_function: &mut F,
    target: f64,
    mut left: f64,
    mut middle: f64,
    mut middle_residual: f64,
    mut right: f64,
) -> EosResult<(f64, f64)>
where
    F: FnMut(f64) -> EosResult<f64>,
{
    const SECTION: f64 = 0.381_966_011_250_105_1;
    for _ in 0..MAX_BRACKET_ITERATIONS {
        if middle_residual <= 0.0 || right - left <= 1.0e-12 * middle {
            break;
        }
        let trial = if right - middle > middle - left {
            middle + SECTION * (right - middle)
        } else {
            middle - SECTION * (middle - left)
        };
        let trial_residual = branch_value(pressure_function(trial))? - target;
        if trial_residual < middle_residual {
            if trial > middle {
                left = middle;
            } else {
                right = middle;
            }
            middle = trial;
            middle_residual = trial_residual;
        } else if trial > middle {
            right = trial;
        } else {
            left = trial;
        }
    }
    Ok((middle, middle_residual))
}

#[allow(clippy::similar_names)]
pub(crate) fn solve_temperature_function<F>(
    mut pressure_function: F,
    pressure: f64,
    reference_temperature: f64,
) -> EosResult<f64>
where
    F: FnMut(f64) -> EosResult<f64>,
{
    let target = finite_state(pressure, "pressure")?;
    let reference_temperature = positive_state(reference_temperature, "temperature")?;
    let reference_pressure = pressure_function(reference_temperature)?;
    let reference_residual = reference_pressure - target;
    let pressure_tolerance = 1.0e-10 * target.abs().max(reference_pressure.abs()).max(1.0);
    if reference_residual.abs() <= pressure_tolerance {
        return Ok(reference_temperature);
    }

    let minimum_temperature = reference_temperature * 1.0e-14;
    let maximum_temperature = reference_temperature * 1.0e8;
    let mut lower = reference_temperature;
    let mut upper = reference_temperature;
    let mut lower_residual = reference_residual;
    let mut upper_residual = reference_residual;
    let mut lower_active = true;
    let mut upper_active = true;
    let mut brackets = Vec::with_capacity(2);

    for _ in 0..MAX_BRACKET_ITERATIONS {
        if lower_active {
            let next_lower = (lower * 0.8).max(minimum_temperature);
            // A temperature the model cannot evaluate ends that direction.
            match branch_value(pressure_function(next_lower)) {
                Ok(next_pressure) => {
                    let next_residual = next_pressure - target;
                    if next_residual * lower_residual <= 0.0 {
                        brackets.push((next_lower, next_residual, lower, lower_residual));
                    }
                    lower = next_lower;
                    lower_residual = next_residual;
                    lower_active = lower > minimum_temperature;
                }
                Err(EosError::OutsideInvertibleRange) => lower_active = false,
                Err(error) => return Err(error),
            }
        }

        if upper_active {
            let next_upper = (upper * 1.25).min(maximum_temperature);
            match branch_value(pressure_function(next_upper)) {
                Ok(next_pressure) => {
                    let next_residual = next_pressure - target;
                    if next_residual * upper_residual <= 0.0 {
                        brackets.push((upper, upper_residual, next_upper, next_residual));
                    }
                    upper = next_upper;
                    upper_residual = next_residual;
                    upper_active = upper < maximum_temperature;
                }
                Err(EosError::OutsideInvertibleRange) => upper_active = false,
                Err(error) => return Err(error),
            }
        }

        if !brackets.is_empty() || (!lower_active && !upper_active) {
            break;
        }
    }

    if brackets.is_empty() {
        return Err(EosError::OutsideInvertibleRange);
    }

    let absolute_tolerance = f64::EPSILON * reference_temperature.max(1.0);
    let solver_pressure_tolerance = 8.0 * f64::EPSILON * target.abs().max(1.0);
    let mut roots = Vec::with_capacity(brackets.len());
    for (bracket_lower, lower_value, bracket_upper, upper_value) in brackets {
        roots.push(bisect_bracket(
            &mut pressure_function,
            target,
            bracket_lower,
            lower_value,
            bracket_upper,
            upper_value,
            absolute_tolerance,
            solver_pressure_tolerance,
        )?);
    }
    let result = roots
        .into_iter()
        .min_by(|left, right| {
            (left / reference_temperature)
                .ln()
                .abs()
                .total_cmp(&(right / reference_temperature).ln().abs())
        })
        .ok_or(EosError::ConvergenceFailed)?;
    check_residual(&mut pressure_function, target, result)
}

#[allow(clippy::too_many_arguments, clippy::similar_names)]
fn bisect_bracket<F>(
    pressure_function: &mut F,
    target: f64,
    mut lower: f64,
    mut lower_residual: f64,
    mut upper: f64,
    upper_residual: f64,
    absolute_tolerance: f64,
    pressure_tolerance: f64,
) -> EosResult<f64>
where
    F: FnMut(f64) -> EosResult<f64>,
{
    if lower_residual * upper_residual > 0.0 {
        return Err(EosError::BracketingFailed);
    }
    let lower_is_positive = lower_residual >= 0.0;
    for _ in 0..MAX_BISECTION_ITERATIONS {
        let result = lower + 0.5 * (upper - lower);
        let residual = pressure_function(result)? - target;
        let value_tolerance = absolute_tolerance + RELATIVE_ROOT_TOLERANCE * result.abs();
        if residual.abs() <= pressure_tolerance || 0.5 * (upper - lower) <= value_tolerance {
            return Ok(result);
        }
        if (residual >= 0.0) == lower_is_positive {
            lower = result;
            lower_residual = residual;
        } else {
            upper = result;
        }
    }
    debug_assert!(lower_residual.is_finite());
    Err(EosError::ConvergenceFailed)
}

fn check_residual<F>(pressure_function: &mut F, target: f64, result: f64) -> EosResult<f64>
where
    F: FnMut(f64) -> EosResult<f64>,
{
    let residual = (pressure_function(result)? - target).abs();
    if residual > RESIDUAL_TOLERANCE * target.abs().max(1.0) {
        Err(EosError::ConvergenceFailed)
    } else {
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Pressure falls from the reference volume 1 to a minimum of -5 at 1.5,
    /// rises to 17.5 at 3 and falls again beyond 3.
    fn pressure_with_minimum(volume: f64) -> f64 {
        if volume < 3.0 {
            10.0 * (volume - 1.5).powi(2) - 5.0
        } else {
            17.5 - 30.0 * (volume - 3.0)
        }
    }

    #[test]
    fn expansion_root_between_search_steps_stays_on_the_reference_branch() {
        // Both roots of P = -4.99999 lie near 1.5, between the search volumes
        // 1.05^8 and 1.05^9 whose pressures are above the target. The root
        // connected to the reference volume is below the minimum at 1.5; the
        // decreasing branch beyond V = 3 is a different branch.
        let target = -4.999_99;
        let volume =
            solve_volume_function(|volume| Ok(pressure_with_minimum(volume)), target, 1.0).unwrap();
        let expected = 1.5 - (0.000_01_f64 / 10.0).sqrt();
        assert!((volume - expected).abs() < 1.0e-9, "{volume}");
        assert!(volume < 1.5);
    }

    #[test]
    fn expansion_target_below_the_branch_minimum_is_outside_the_range() {
        assert_eq!(
            solve_volume_function(|volume| Ok(pressure_with_minimum(volume)), -6.0, 1.0),
            Err(EosError::OutsideInvertibleRange)
        );
    }

    #[test]
    fn unevaluable_expansion_state_ends_the_branch() {
        let pressure = |volume: f64| {
            if volume > 2.0 {
                Err(EosError::InvalidState {
                    name: "volume",
                    reason: "outside the model",
                })
            } else {
                Ok(1.0 - volume)
            }
        };
        assert_eq!(
            solve_volume_function(pressure, -5.0, 1.0),
            Err(EosError::OutsideInvertibleRange)
        );
        let volume = solve_volume_function(pressure, -0.5, 1.0).unwrap();
        assert!((volume - 1.5).abs() < 1.0e-12);
    }

    #[test]
    fn unevaluable_temperature_in_one_direction_does_not_hide_a_root_in_the_other() {
        // The upward search reaches an invalid state after six steps, before
        // the downward search brackets the root at 10 K (sixteen steps).
        let pressure = |temperature: f64| {
            if temperature > 1000.0 {
                Err(EosError::InvalidState {
                    name: "temperature",
                    reason: "outside the model",
                })
            } else {
                Ok(temperature / 100.0)
            }
        };
        let temperature = solve_temperature_function(pressure, 0.1, 300.0).unwrap();
        assert!((temperature - 10.0).abs() < 1.0e-9, "{temperature}");
        assert_eq!(
            solve_temperature_function(pressure, 20.0, 300.0),
            Err(EosError::OutsideInvertibleRange)
        );
    }
}
