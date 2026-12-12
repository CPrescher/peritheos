use crate::{EosError, EosResult};

const INITIAL_PANELS: u32 = 32;
const MAX_DEPTH: usize = 24;
const ABSOLUTE_TOLERANCE: f64 = 1.0e-10;
const RELATIVE_TOLERANCE: f64 = 1.0e-10;

/// What [`integrate_with`] does with a panel that has not met the tolerance
/// after `MAX_DEPTH` halvings.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum DepthLimit {
    /// Report [`EosError::ConvergenceFailed`].
    Error,
    /// Keep the corrected estimate of that panel. For an integrand whose
    /// noise floor (for example from a finite-difference derivative) is above
    /// the tolerance this is accurate to that noise; the caller must exclude
    /// singular integrands itself.
    BestEstimate,
}

/// Integrate `function` from `lower` to `upper` with adaptive Simpson rules.
///
/// # Errors
///
/// Returns the integrand's error, [`EosError::NonFiniteResult`] for a
/// non-finite value, and [`EosError::ConvergenceFailed`] when a panel does not
/// meet the tolerance within `MAX_DEPTH` halvings.
pub(crate) fn integrate<F>(function: F, lower: f64, upper: f64) -> EosResult<f64>
where
    F: FnMut(f64) -> EosResult<f64>,
{
    integrate_with(function, lower, upper, DepthLimit::Error)
}

/// [`integrate`] with an explicit [`DepthLimit`] policy.
///
/// # Errors
///
/// As [`integrate`]; with [`DepthLimit::BestEstimate`] the depth limit is not
/// an error.
#[allow(clippy::float_cmp)]
pub(crate) fn integrate_with<F>(
    mut function: F,
    lower: f64,
    upper: f64,
    depth_limit: DepthLimit,
) -> EosResult<f64>
where
    F: FnMut(f64) -> EosResult<f64>,
{
    if !lower.is_finite() || !upper.is_finite() {
        return Err(EosError::InvalidState {
            name: "integration bounds",
            reason: "must be finite",
        });
    }
    if lower == upper {
        return Ok(0.0);
    }
    if lower > upper {
        return integrate_with(function, upper, lower, depth_limit).map(|value| -value);
    }

    let panel_width = (upper - lower) / f64::from(INITIAL_PANELS);
    let mut total = 0.0;
    for panel in 0..INITIAL_PANELS {
        let a = lower + f64::from(panel) * panel_width;
        let b = if panel + 1 == INITIAL_PANELS {
            upper
        } else {
            a + panel_width
        };
        let midpoint = a + 0.5 * (b - a);
        let fa = finite_integrand(function(a)?)?;
        let fm = finite_integrand(function(midpoint)?)?;
        let fb = finite_integrand(function(b)?)?;
        let whole = simpson(a, b, fa, fm, fb);
        let tolerance =
            (ABSOLUTE_TOLERANCE + RELATIVE_TOLERANCE * whole.abs()) / f64::from(INITIAL_PANELS);
        total += adaptive_simpson(
            &mut function,
            a,
            b,
            fa,
            fm,
            fb,
            whole,
            tolerance,
            MAX_DEPTH,
            depth_limit,
        )?;
    }
    finite_integrand(total)
}

#[allow(clippy::too_many_arguments)]
fn adaptive_simpson<F>(
    function: &mut F,
    a: f64,
    b: f64,
    fa: f64,
    fm: f64,
    fb: f64,
    whole: f64,
    tolerance: f64,
    depth: usize,
    depth_limit: DepthLimit,
) -> EosResult<f64>
where
    F: FnMut(f64) -> EosResult<f64>,
{
    let midpoint = a + 0.5 * (b - a);
    let left_midpoint = a + 0.5 * (midpoint - a);
    let right_midpoint = midpoint + 0.5 * (b - midpoint);
    let f_left_midpoint = finite_integrand(function(left_midpoint)?)?;
    let f_right_midpoint = finite_integrand(function(right_midpoint)?)?;
    let left = simpson(a, midpoint, fa, f_left_midpoint, fm);
    let right = simpson(midpoint, b, fm, f_right_midpoint, fb);
    let correction = left + right - whole;

    if correction.abs() <= 15.0 * tolerance {
        return finite_integrand(left + right + correction / 15.0);
    }
    if depth == 0 {
        // The local error estimate did not meet the tolerance after
        // `MAX_DEPTH` halvings, as for an integrand with a pole or a jump, or
        // one whose noise is above the tolerance.
        return match depth_limit {
            DepthLimit::Error => Err(EosError::ConvergenceFailed),
            DepthLimit::BestEstimate => finite_integrand(left + right + correction / 15.0),
        };
    }

    let left_integral = adaptive_simpson(
        function,
        a,
        midpoint,
        fa,
        f_left_midpoint,
        fm,
        left,
        tolerance / 2.0,
        depth - 1,
        depth_limit,
    )?;
    let right_integral = adaptive_simpson(
        function,
        midpoint,
        b,
        fm,
        f_right_midpoint,
        fb,
        right,
        tolerance / 2.0,
        depth - 1,
        depth_limit,
    )?;
    finite_integrand(left_integral + right_integral)
}

fn simpson(a: f64, b: f64, fa: f64, fm: f64, fb: f64) -> f64 {
    (b - a) * (fa + 4.0 * fm + fb) / 6.0
}

fn finite_integrand(value: f64) -> EosResult<f64> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(EosError::NonFiniteResult)
    }
}

#[cfg(test)]
mod tests {
    use super::{integrate, integrate_with, DepthLimit};

    #[test]
    fn integrates_polynomial_and_reversed_bounds() {
        let forward = integrate(|x| Ok(x * x), 0.0, 1.0).unwrap();
        let reverse = integrate(|x| Ok(x * x), 1.0, 0.0).unwrap();
        assert!((forward - 1.0 / 3.0).abs() < 1.0e-13);
        assert!((reverse + 1.0 / 3.0).abs() < 1.0e-13);
    }

    #[test]
    fn integrand_with_a_pole_reports_non_convergence() {
        let mut evaluations = 0_u32;
        let result = integrate(
            |x: f64| {
                evaluations += 1;
                Ok(1.0 / (x - 0.3))
            },
            0.0,
            1.0,
        );
        assert_eq!(result, Err(crate::EosError::ConvergenceFailed));
        // The first panel that cannot converge ends the integration, rather
        // than every panel near the pole being halved MAX_DEPTH times.
        assert!(evaluations < 100_000, "{evaluations}");
    }

    #[test]
    fn best_estimate_policy_keeps_a_noisy_integrand_value() {
        // Deterministic noise of relative size 1e-6, above the 1e-10
        // tolerance: the error policy reports it, the best-estimate policy
        // returns the integral to the noise level.
        let noisy = |x: f64| {
            let hash = x.to_bits().wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 11;
            #[allow(clippy::cast_precision_loss)]
            let unit = hash as f64 / (1_u64 << 53) as f64 - 0.5;
            Ok(x * (1.0 + 1.0e-6 * unit))
        };
        assert_eq!(
            integrate(noisy, 0.0, 1.0),
            Err(crate::EosError::ConvergenceFailed)
        );
        let value = integrate_with(noisy, 0.0, 1.0, DepthLimit::BestEstimate).unwrap();
        assert!((value - 0.5).abs() < 1.0e-6, "{value}");
    }

    #[test]
    fn initial_panels_find_a_boundary_localized_integrand() {
        let value = integrate(|x| Ok(x * x * (-x).exp()), 0.0, 150.0).unwrap();
        assert!((value - 2.0).abs() < 1.0e-11);
    }
}
