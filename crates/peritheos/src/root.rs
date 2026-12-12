use crate::validation::{finite_state, positive_state};
use crate::{EosError, EosResult, IsothermalEos};

const MAX_BRACKET_ITERATIONS: usize = 160;
const MAX_BISECTION_ITERATIONS: usize = 256;
const MAX_BOUNDARY_ITERATIONS: usize = 64;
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
        let mut previous_residual = reference_residual;
        let maximum_volume = reference_volume * 1.0e4;

        for _ in 0..MAX_BRACKET_ITERATIONS {
            let next = upper * 1.05;
            if next >= maximum_volume {
                break;
            }
            let next_residual = match evaluable(pressure_function(next))? {
                Ok(next_pressure) => next_pressure - target,
                Err(end) => {
                    // The model cannot be evaluated at `next`: the branch ends
                    // between `upper` and `next`. Search that last interval.
                    (upper, upper_residual) = expansion_to_boundary(
                        &mut pressure_function,
                        target,
                        (previous, previous_residual),
                        (upper, upper_residual),
                        next,
                        end,
                    )?;
                    break;
                }
            };
            if next_residual > upper_residual {
                // Pressure rose on expansion: the branch that starts at the
                // reference volume ends at a pressure minimum between
                // `previous` and `next`. A volume beyond it belongs to
                // another branch and is never returned.
                (upper, upper_residual) = expansion_branch_end(
                    &mut pressure_function,
                    target,
                    (previous, previous_residual),
                    (upper, upper_residual),
                    (next, next_residual),
                )?;
                break;
            }
            previous = upper;
            previous_residual = upper_residual;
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

/// Separate a state the model cannot evaluate from other errors.
///
/// Returns `Ok(Ok(pressure))` for an evaluated state and `Ok(Err(error))` for
/// a state outside the model (an invalid state or a non-finite result), which
/// ends a search direction. `error` is what the search reports if it finds no
/// root: a non-finite result keeps its numerical class, an invalid state is
/// reported as outside the invertible range. Other errors are returned.
fn evaluable(value: EosResult<f64>) -> EosResult<Result<f64, EosError>> {
    match value {
        Ok(pressure) => Ok(Ok(pressure)),
        Err(EosError::InvalidState { .. }) => Ok(Err(EosError::OutsideInvertibleRange)),
        Err(EosError::NonFiniteResult) => Ok(Err(EosError::NonFiniteResult)),
        Err(error) => Err(error),
    }
}

/// Evaluate a state inside an already bracketed interval, where every state
/// the model cannot evaluate ends the search with the error of [`evaluable`].
fn branch_value(value: EosResult<f64>) -> EosResult<f64> {
    evaluable(value)?
}

/// Search the last interval of a temperature direction that ends where the
/// model can no longer be evaluated.
///
/// `evaluated` is the last evaluated point and `end` a point the model cannot
/// evaluate, on either side of it. Bisection moves `evaluated` towards the
/// boundary of the evaluable region and returns the first sign change of the
/// residual as `(evaluated, residual, point, residual)`, or `None` once the
/// boundary is located to a relative width of `1e-12`.
fn search_to_boundary<F>(
    pressure_function: &mut F,
    target: f64,
    evaluated: (f64, f64),
    mut end: f64,
) -> EosResult<Option<(f64, f64, f64, f64)>>
where
    F: FnMut(f64) -> EosResult<f64>,
{
    let (mut point, mut residual) = evaluated;
    for _ in 0..MAX_BOUNDARY_ITERATIONS {
        if (end - point).abs() <= 1.0e-12 * point.abs() {
            break;
        }
        let trial = point + 0.5 * (end - point);
        match evaluable(pressure_function(trial))? {
            Err(_) => end = trial,
            Ok(trial_pressure) => {
                let trial_residual = trial_pressure - target;
                if trial_residual * residual <= 0.0 {
                    return Ok(Some((point, residual, trial, trial_residual)));
                }
                point = trial;
                residual = trial_residual;
            }
        }
    }
    Ok(None)
}

/// Finish an expansion search whose next step cannot be evaluated.
///
/// Bisection moves towards the boundary of the evaluable region. Returns a
/// volume on the branch whose residual is not positive, or the branch's
/// pressure minimum with its positive residual if pressure rises before the
/// boundary. When the model stops being evaluable before the branch reaches
/// the target, returns `end_error`.
///
/// The bisection always runs to the boundary: pressure may fall steeply just
/// before it (towards a pole, for example), so no bound from earlier points
/// can rule out a root there.
fn expansion_to_boundary<F>(
    pressure_function: &mut F,
    target: f64,
    previous: (f64, f64),
    upper: (f64, f64),
    unevaluable: f64,
    end_error: EosError,
) -> EosResult<(f64, f64)>
where
    F: FnMut(f64) -> EosResult<f64>,
{
    let mut previous = previous;
    let mut current = upper;
    let mut end = unevaluable;
    for _ in 0..MAX_BOUNDARY_ITERATIONS {
        if (end - current.0).abs() <= 1.0e-12 * current.0.abs() {
            break;
        }
        let trial = current.0 + 0.5 * (end - current.0);
        match evaluable(pressure_function(trial))? {
            Err(_) => end = trial,
            Ok(trial_pressure) => {
                let trial_residual = trial_pressure - target;
                if trial_residual > current.1 {
                    // Pressure rose before the boundary: the branch ends at a
                    // minimum between `previous` and `trial`.
                    return expansion_branch_end(
                        pressure_function,
                        target,
                        previous,
                        current,
                        (trial, trial_residual),
                    );
                }
                if trial_residual <= 0.0 {
                    return Ok((trial, trial_residual));
                }
                previous = current;
                current = (trial, trial_residual);
            }
        }
    }
    Err(end_error)
}

/// Locate the pressure minimum that ends the first expansion branch.
///
/// The middle of the three `(volume, residual)` points `left <= middle <
/// right` has the lowest residual. Returns a volume on the branch whose
/// residual is not positive, with that residual, or a volume near the minimum
/// with its positive residual when the branch does not reach the target
/// pressure.
///
/// Golden-section refinement stops as soon as the answer is decided: at a
/// residual that is not positive, or when the minimum is clearly above the
/// target. Assuming the isotherm is convex near its minimum, the secants
/// through the three points bound how far the minimum can lie below the
/// middle residual; the target counts as unreachable when the middle residual
/// exceeds four times that bound. Otherwise refinement continues to a
/// relative width of `1e-12`.
fn expansion_branch_end<F>(
    pressure_function: &mut F,
    target: f64,
    left: (f64, f64),
    middle: (f64, f64),
    right: (f64, f64),
) -> EosResult<(f64, f64)>
where
    F: FnMut(f64) -> EosResult<f64>,
{
    const SECTION: f64 = 0.381_966_011_250_105_1;
    let (mut left, mut left_residual) = left;
    let (mut middle, mut middle_residual) = middle;
    let (mut right, mut right_residual) = right;
    for _ in 0..MAX_BRACKET_ITERATIONS {
        if middle_residual <= 0.0 || right - left <= 1.0e-12 * middle {
            break;
        }
        if middle > left {
            let left_slope = (left_residual - middle_residual) / (middle - left);
            let right_slope = (right_residual - middle_residual) / (right - middle);
            let largest_drop = (left_slope * (right - middle)).max(right_slope * (middle - left));
            if middle_residual > 4.0 * largest_drop {
                break;
            }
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
                left_residual = middle_residual;
            } else {
                right = middle;
                right_residual = middle_residual;
            }
            middle = trial;
            middle_residual = trial_residual;
        } else if trial > middle {
            right = trial;
            right_residual = trial_residual;
        } else {
            left = trial;
            left_residual = trial_residual;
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
    let mut lower = Direction {
        point: reference_temperature,
        residual: reference_residual,
        active: true,
    };
    let mut upper = lower;
    let mut brackets = Vec::with_capacity(2);
    // What to report if no root is found: outside the invertible range, or a
    // non-finite result that ended a direction (kept as a numerical error).
    let mut end_error = EosError::OutsideInvertibleRange;

    for _ in 0..MAX_BRACKET_ITERATIONS {
        if lower.active {
            let next = (lower.point * 0.8).max(minimum_temperature);
            advance_direction(
                &mut pressure_function,
                target,
                &mut lower,
                next,
                next > minimum_temperature,
                &mut end_error,
                &mut brackets,
            )?;
        }
        if upper.active {
            let next = (upper.point * 1.25).min(maximum_temperature);
            advance_direction(
                &mut pressure_function,
                target,
                &mut upper,
                next,
                next < maximum_temperature,
                &mut end_error,
                &mut brackets,
            )?;
        }
        if !brackets.is_empty() || (!lower.active && !upper.active) {
            break;
        }
    }

    if brackets.is_empty() {
        return Err(end_error);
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

/// One geometric search direction of the temperature inversion.
#[derive(Clone, Copy)]
struct Direction {
    point: f64,
    residual: f64,
    active: bool,
}

/// Take one step of a temperature search direction to `next`.
///
/// A sign change of the residual adds a bracket. A temperature the model
/// cannot evaluate ends the direction after the interval up to the boundary
/// of the evaluable region has been searched for a sign change; `still_active`
/// says whether the direction may continue after a successful step.
fn advance_direction<F>(
    pressure_function: &mut F,
    target: f64,
    direction: &mut Direction,
    next: f64,
    still_active: bool,
    end_error: &mut EosError,
    brackets: &mut Vec<(f64, f64, f64, f64)>,
) -> EosResult<()>
where
    F: FnMut(f64) -> EosResult<f64>,
{
    let ordered = |a: (f64, f64), b: (f64, f64)| {
        if a.0 <= b.0 {
            (a.0, a.1, b.0, b.1)
        } else {
            (b.0, b.1, a.0, a.1)
        }
    };
    match evaluable(pressure_function(next))? {
        Ok(next_pressure) => {
            let next_residual = next_pressure - target;
            if next_residual * direction.residual <= 0.0 {
                brackets.push(ordered(
                    (direction.point, direction.residual),
                    (next, next_residual),
                ));
            }
            direction.point = next;
            direction.residual = next_residual;
            direction.active = still_active;
        }
        Err(error) => {
            direction.active = false;
            if !matches!(end_error, EosError::NonFiniteResult) {
                *end_error = error;
            }
            if let Some((point, residual, trial, trial_residual)) = search_to_boundary(
                pressure_function,
                target,
                (direction.point, direction.residual),
                next,
            )? {
                brackets.push(ordered((point, residual), (trial, trial_residual)));
            }
        }
    }
    Ok(())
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
    fn target_far_below_the_branch_minimum_is_decided_without_full_refinement() {
        let mut evaluations = 0_u32;
        let result = solve_volume_function(
            |volume| {
                evaluations += 1;
                Ok(pressure_with_minimum(volume))
            },
            -6.0,
            1.0,
        );
        assert_eq!(result, Err(EosError::OutsideInvertibleRange));
        // Eleven expansion steps reach the minimum; refining it to a relative
        // width of 1e-12 would take about fifty more evaluations.
        assert!(evaluations < 25, "{evaluations}");
    }

    #[test]
    fn expansion_root_in_the_last_interval_before_an_unevaluable_state_is_found() {
        // The search steps 1.05^14 = 1.98 and 1.05^15 = 2.08, which the model
        // cannot evaluate; the root at 1.99 lies between them.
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
        let volume = solve_volume_function(pressure, -0.99, 1.0).unwrap();
        assert!((volume - 1.99).abs() < 1.0e-12, "{volume}");
    }

    #[test]
    fn expansion_root_where_pressure_falls_steeply_towards_the_boundary_is_found() {
        // P = -0.01 / (1.2 - V) cannot be evaluated from 1.2 on and falls ever
        // faster towards it, so no secant from earlier points bounds it.
        let pressure = |volume: f64| {
            if volume >= 1.2 {
                Err(EosError::InvalidState {
                    name: "volume",
                    reason: "outside the model",
                })
            } else {
                Ok(-0.01 / (1.2 - volume))
            }
        };
        for (target, expected) in [(-0.9, 1.2 - 0.01 / 0.9), (-2.0, 1.195), (-10.0, 1.199)] {
            let volume = solve_volume_function(pressure, target, 1.0).unwrap();
            assert!((volume - expected).abs() < 1.0e-9, "{target}: {volume}");
        }
    }

    #[test]
    fn non_finite_end_of_the_expansion_branch_stays_a_numerical_error() {
        let pressure = |volume: f64| {
            if volume > 2.0 {
                Err(EosError::NonFiniteResult)
            } else {
                Ok(1.0 - volume)
            }
        };
        assert_eq!(
            solve_volume_function(pressure, -5.0, 1.0),
            Err(EosError::NonFiniteResult)
        );
    }

    #[test]
    fn temperature_root_in_the_last_interval_before_an_unevaluable_state_is_found() {
        // Upward steps from 300 K reach 915.5 K; 1144 K cannot be evaluated.
        // The root at 990 K is in between. The lower root at 20 K would be
        // bracketed only after thirteen downward steps, and is farther from
        // the reference temperature in log(T).
        let pressure = |temperature: f64| {
            if temperature > 1000.0 {
                Err(EosError::InvalidState {
                    name: "temperature",
                    reason: "outside the model",
                })
            } else {
                Ok((temperature / 20.0).ln() * (990.0 / temperature).ln())
            }
        };
        let temperature = solve_temperature_function(pressure, 0.0, 300.0).unwrap();
        assert!((temperature - 990.0).abs() < 1.0e-9, "{temperature}");
        let rising = |temperature: f64| {
            if temperature > 1000.0 {
                Err(EosError::NonFiniteResult)
            } else {
                Ok(temperature / 100.0)
            }
        };
        let temperature = solve_temperature_function(rising, 9.9, 300.0).unwrap();
        assert!((temperature - 990.0).abs() < 1.0e-9, "{temperature}");
        assert_eq!(
            solve_temperature_function(rising, 20.0, 300.0),
            Err(EosError::NonFiniteResult)
        );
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
