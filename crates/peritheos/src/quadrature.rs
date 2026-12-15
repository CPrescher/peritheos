use crate::{EosError, EosResult};

const INITIAL_PANELS: u32 = 32;
const MAX_DEPTH: usize = 24;
const ABSOLUTE_TOLERANCE: f64 = 1.0e-10;
const RELATIVE_TOLERANCE: f64 = 1.0e-10;

/// Abscissae of the 21-point Kronrod rule on `[-1, 1]`, from the outermost
/// to the centre, with the digits published in QUADPACK `qk21`. Entries with
/// an odd index are the abscissae of the embedded 10-point Gauss rule.
#[allow(clippy::excessive_precision)]
const KRONROD_ABSCISSAE: [f64; 11] = [
    0.995_657_163_025_808_080_735_527_280_689_003,
    0.973_906_528_517_171_720_077_964_012_084_452,
    0.930_157_491_355_708_226_001_207_180_059_508,
    0.865_063_366_688_984_510_732_096_688_423_493,
    0.780_817_726_586_416_897_063_717_578_345_042,
    0.679_409_568_299_024_406_234_327_365_114_874,
    0.562_757_134_668_604_683_339_000_099_272_694,
    0.433_395_394_129_247_190_799_265_943_165_784,
    0.294_392_862_701_460_198_131_126_603_103_866,
    0.148_874_338_981_631_210_884_826_001_129_720,
    0.0,
];
/// Weights of the 21-point Kronrod rule for [`KRONROD_ABSCISSAE`].
#[allow(clippy::excessive_precision)]
const KRONROD_WEIGHTS: [f64; 11] = [
    0.011_694_638_867_371_874_278_064_396_062_192,
    0.032_558_162_307_964_727_478_818_972_459_390,
    0.054_755_896_574_351_996_031_381_300_244_580,
    0.075_039_674_810_919_952_767_043_140_916_190,
    0.093_125_454_583_697_605_535_065_465_083_366,
    0.109_387_158_802_297_641_899_210_590_325_805,
    0.123_491_976_262_065_851_077_208_980_430_834,
    0.134_709_217_311_473_325_928_054_001_771_707,
    0.142_775_938_577_060_080_797_094_273_138_717,
    0.147_739_104_901_338_491_374_841_515_972_068,
    0.149_445_554_002_916_905_664_936_468_389_821,
];
/// Weights of the 10-point Gauss rule for the odd-index Kronrod abscissae.
#[allow(clippy::excessive_precision)]
const GAUSS_WEIGHTS: [f64; 5] = [
    0.066_671_344_308_688_137_593_568_809_893_332,
    0.149_451_349_150_580_593_145_776_339_657_697,
    0.219_086_362_515_982_043_995_534_934_228_163,
    0.269_266_719_309_996_355_091_226_921_569_469,
    0.295_524_224_714_752_870_173_892_994_651_338,
];
const GAUSS_KRONROD_TOLERANCE: f64 = 1.0e-12;
const GAUSS_KRONROD_MAX_INTERVALS: usize = 200;

/// Integrate `function` from `lower` to `upper` with adaptive Simpson rules.
///
/// # Errors
///
/// Returns the integrand's error, [`EosError::NonFiniteResult`] for a
/// non-finite value, and [`EosError::ConvergenceFailed`] when a panel does not
/// meet the tolerance within `MAX_DEPTH` halvings.
#[allow(clippy::float_cmp)]
pub(crate) fn integrate<F>(mut function: F, lower: f64, upper: f64) -> EosResult<f64>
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
        return integrate(function, upper, lower).map(|value| -value);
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
        total += adaptive_simpson(&mut function, a, b, fa, fm, fb, whole, tolerance, MAX_DEPTH)?;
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
        return Err(EosError::ConvergenceFailed);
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
    )?;
    finite_integrand(left_integral + right_integral)
}

/// Integrate `function` from `lower` to `upper` with globally adaptive
/// 21-point Gauss-Kronrod rules.
///
/// The interval with the largest error estimate `|K21 - G10|` is bisected
/// until the summed estimate is at most `1e-12 * max(1, |integral|)`. The
/// estimate after `GAUSS_KRONROD_MAX_INTERVALS` intervals is returned as it
/// is: close to an integrable endpoint singularity the integrand's own
/// rounding, not the rule, then limits the accuracy, and the caller must
/// exclude a non-integrable singularity itself.
/// `peritheos/eos/thermal/_gauss_kronrod.py` implements the same algorithm
/// with the same evaluation and summation order.
///
/// # Errors
///
/// Returns the integrand's error, or [`EosError::NonFiniteResult`] for a
/// non-finite value.
#[allow(clippy::float_cmp)]
pub(crate) fn integrate_gauss_kronrod<F>(mut function: F, lower: f64, upper: f64) -> EosResult<f64>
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
        return integrate_gauss_kronrod(function, upper, lower).map(|value| -value);
    }
    let mut intervals = vec![gauss_kronrod_21(&mut function, lower, upper)?];
    loop {
        let mut value = 0.0;
        let mut error = 0.0;
        let mut worst = 0;
        for (index, interval) in intervals.iter().enumerate() {
            value += interval.value;
            error += interval.error;
            if interval.error > intervals[worst].error {
                worst = index;
            }
        }
        if error <= GAUSS_KRONROD_TOLERANCE * value.abs().max(1.0)
            || intervals.len() >= GAUSS_KRONROD_MAX_INTERVALS
        {
            return finite_integrand(value);
        }
        let GaussKronrodInterval { lower, upper, .. } = intervals[worst];
        let midpoint = lower + 0.5 * (upper - lower);
        if midpoint <= lower || midpoint >= upper {
            return finite_integrand(value);
        }
        intervals[worst] = gauss_kronrod_21(&mut function, lower, midpoint)?;
        intervals.push(gauss_kronrod_21(&mut function, midpoint, upper)?);
    }
}

#[derive(Clone, Copy, Debug)]
struct GaussKronrodInterval {
    lower: f64,
    upper: f64,
    value: f64,
    error: f64,
}

fn gauss_kronrod_21<F>(function: &mut F, lower: f64, upper: f64) -> EosResult<GaussKronrodInterval>
where
    F: FnMut(f64) -> EosResult<f64>,
{
    let center = 0.5 * (lower + upper);
    let half_width = 0.5 * (upper - lower);
    let mut kronrod = KRONROD_WEIGHTS[10] * finite_integrand(function(center)?)?;
    let mut gauss = 0.0;
    for index in 0..10 {
        let offset = half_width * KRONROD_ABSCISSAE[index];
        let pair = finite_integrand(function(center - offset)?)?
            + finite_integrand(function(center + offset)?)?;
        kronrod += KRONROD_WEIGHTS[index] * pair;
        if index % 2 == 1 {
            gauss += GAUSS_WEIGHTS[index / 2] * pair;
        }
    }
    Ok(GaussKronrodInterval {
        lower,
        upper,
        value: kronrod * half_width,
        error: ((kronrod - gauss) * half_width).abs(),
    })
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
    use super::{integrate, integrate_gauss_kronrod};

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
    fn gauss_kronrod_is_exact_for_low_degree_polynomials() {
        let mut evaluations = 0_u32;
        let value = integrate_gauss_kronrod(
            |x: f64| {
                evaluations += 1;
                Ok(x.powi(19) - 3.0 * x.powi(7) + 1.0)
            },
            -1.0,
            2.0,
        )
        .unwrap();
        let exact = (2.0_f64.powi(20) - 1.0) / 20.0 - 3.0 * (2.0_f64.powi(8) - 1.0) / 8.0 + 3.0;
        assert!(
            (value - exact).abs() < 1.0e-13 * exact.abs(),
            "{value} {exact}"
        );
        // Both embedded rules are exact, so no interval is bisected.
        assert_eq!(evaluations, 21);
        let reverse = integrate_gauss_kronrod(|x: f64| Ok(x * x), 1.0, 0.0).unwrap();
        assert!((reverse + 1.0 / 3.0).abs() < 1.0e-15);
        assert_eq!(integrate_gauss_kronrod(|x: f64| Ok(x), 0.5, 0.5), Ok(0.0));
    }

    #[test]
    fn gauss_kronrod_resolves_a_pole_just_outside_the_interval() {
        // 1 / (x + d) on [0, 1] has the integral ln((1 + d) / d); the pole at
        // -d is a relative distance d from the lower bound.
        for distance in [1.0e-3, 1.0e-6, 1.0e-9] {
            let mut evaluations = 0_u32;
            let value = integrate_gauss_kronrod(
                |x: f64| {
                    evaluations += 1;
                    Ok(1.0 / (x + distance))
                },
                0.0,
                1.0,
            )
            .unwrap();
            let exact = ((1.0 + distance) / distance).ln();
            assert!(
                (value - exact).abs() < 1.0e-12 * exact,
                "{distance} {value}"
            );
            assert!(evaluations < 2_000, "{distance} {evaluations}");
        }
    }

    #[test]
    fn gauss_kronrod_returns_the_estimate_at_the_interval_limit() {
        // Deterministic noise of relative size 1e-6, above the 1e-12
        // tolerance: the estimate after the interval limit is kept.
        let mut evaluations = 0_usize;
        let noisy = |x: f64| {
            evaluations += 1;
            let hash = x.to_bits().wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 11;
            #[allow(clippy::cast_precision_loss)]
            let unit = hash as f64 / (1_u64 << 53) as f64 - 0.5;
            Ok(x * (1.0 + 1.0e-6 * unit))
        };
        let value = integrate_gauss_kronrod(noisy, 0.0, 1.0).unwrap();
        assert!((value - 0.5).abs() < 1.0e-6, "{value}");
        assert_eq!(
            evaluations,
            21 + 42 * (super::GAUSS_KRONROD_MAX_INTERVALS - 1)
        );
        assert_eq!(
            integrate_gauss_kronrod(|_| Ok(f64::NAN), 0.0, 1.0),
            Err(crate::EosError::NonFiniteResult)
        );
    }

    #[test]
    fn initial_panels_find_a_boundary_localized_integrand() {
        let value = integrate(|x| Ok(x * x * (-x).exp()), 0.0, 150.0).unwrap();
        assert!((value - 2.0).abs() < 1.0e-11);
    }
}
