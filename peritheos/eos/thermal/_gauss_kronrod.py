"""Globally adaptive 21-point Gauss-Kronrod quadrature.

This is the algorithm of ``integrate_gauss_kronrod`` in
``crates/peritheos/src/quadrature.rs``, with the same abscissae, evaluation
points, bisection order and summation order, so that the Python and native
paths of a model agree to rounding of the integrand.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np

from peritheos.errors import EosNumericalError

# Abscissae of the 21-point Kronrod rule on [-1, 1], from the outermost to the
# centre (QUADPACK qk21). Odd indices are the 10-point Gauss abscissae.
_KRONROD_ABSCISSAE = (
    0.995657163025808080735527280689003,
    0.973906528517171720077964012084452,
    0.930157491355708226001207180059508,
    0.865063366688984510732096688423493,
    0.780817726586416897063717578345042,
    0.679409568299024406234327365114874,
    0.562757134668604683339000099272694,
    0.433395394129247190799265943165784,
    0.294392862701460198131126603103866,
    0.148874338981631210884826001129720,
    0.0,
)
_KRONROD_WEIGHTS = (
    0.011694638867371874278064396062192,
    0.032558162307964727478818972459390,
    0.054755896574351996031381300244580,
    0.075039674810919952767043140916190,
    0.093125454583697605535065465083366,
    0.109387158802297641899210590325805,
    0.123491976262065851077208980430834,
    0.134709217311473325928054001771707,
    0.142775938577060080797094273138717,
    0.147739104901338491374841515972068,
    0.149445554002916905664936468389821,
)
_GAUSS_WEIGHTS = (
    0.066671344308688137593568809893332,
    0.149451349150580593145776339657697,
    0.219086362515982043995534934228163,
    0.269266719309996355091226921569469,
    0.295524224714752870173892994651338,
)
TOLERANCE = 1.0e-12
MAX_INTERVALS = 200

_Interval = tuple[float, float, float, float]


def integrate_gauss_kronrod(
    function: Callable[[np.ndarray], np.ndarray], lower: float, upper: float
) -> float:
    """Integrate ``function`` from ``lower`` to ``upper``.

    ``function`` maps a one-dimensional array of abscissae to the integrand
    values there. The interval with the largest error estimate
    ``|K21 - G10|`` is bisected until the summed estimate is at most
    ``1e-12 * max(1, |integral|)``; the estimate after ``MAX_INTERVALS``
    intervals is returned as it is, so the caller must exclude a
    non-integrable singularity itself.
    """
    lower = float(lower)
    upper = float(upper)
    if lower == upper:
        return 0.0
    if lower > upper:
        return -integrate_gauss_kronrod(function, upper, lower)
    intervals = [_gauss_kronrod_21(function, lower, upper)]
    while True:
        # Plain left-to-right sums, as in Rust; the built-in sum() compensates
        # float rounding from Python 3.12.
        value = 0.0
        error = 0.0
        worst = 0
        for index, interval in enumerate(intervals):
            value += interval[2]
            error += interval[3]
            if interval[3] > intervals[worst][3]:
                worst = index
        if error <= TOLERANCE * max(abs(value), 1.0) or len(intervals) >= MAX_INTERVALS:
            return _finite(value)
        interval_lower, interval_upper = intervals[worst][:2]
        midpoint = interval_lower + 0.5 * (interval_upper - interval_lower)
        if midpoint <= interval_lower or midpoint >= interval_upper:
            return _finite(value)
        intervals[worst] = _gauss_kronrod_21(function, interval_lower, midpoint)
        intervals.append(_gauss_kronrod_21(function, midpoint, interval_upper))


def _gauss_kronrod_21(
    function: Callable[[np.ndarray], np.ndarray], lower: float, upper: float
) -> _Interval:
    center = 0.5 * (lower + upper)
    half_width = 0.5 * (upper - lower)
    # The centre, then each symmetric pair from the outermost inwards.
    points = [center]
    for abscissa in _KRONROD_ABSCISSAE[:10]:
        offset = half_width * abscissa
        points.extend((center - offset, center + offset))
    values = np.asarray(function(np.array(points)), dtype=float)
    if not np.all(np.isfinite(values)):
        raise EosNumericalError("Gruneisen integrand is not finite")
    samples = values.tolist()
    kronrod = _KRONROD_WEIGHTS[10] * samples[0]
    gauss = 0.0
    for index in range(10):
        pair = samples[1 + 2 * index] + samples[2 + 2 * index]
        kronrod += _KRONROD_WEIGHTS[index] * pair
        if index % 2 == 1:
            gauss += _GAUSS_WEIGHTS[index // 2] * pair
    return lower, upper, kronrod * half_width, abs((kronrod - gauss) * half_width)


def _finite(value: float) -> float:
    if not np.isfinite(value):
        raise EosNumericalError("Gruneisen integral is not finite")
    return value
