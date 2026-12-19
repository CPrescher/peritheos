"""Finite differences that stay inside a model's closed evaluation domain."""

from __future__ import annotations

from typing import Any, Callable, Optional

import numpy as np
from numpy.typing import NDArray

FloatArray = NDArray[np.float64]


def bounded_difference(
    function: Callable[[FloatArray, Optional[NDArray[np.bool_]]], Any],
    points: FloatArray,
    steps: FloatArray,
    inside: Callable[[FloatArray], NDArray[np.bool_]],
) -> FloatArray:
    """Return a second-order first derivative that never leaves ``inside``.

    Where both ``points - steps`` and ``points + steps`` lie in the domain this
    is the usual centred difference, evaluated exactly as the generic
    :class:`~peritheos.eos.ThermalEOS` derivatives do. Where one neighbour lies
    outside, the one-sided second-order difference
    ``(-3 f(x) + 4 f(x + h) - f(x + 2 h)) / (2 h)`` (or its mirror) uses the
    same step. ``function(x, mask)`` evaluates at ``x``; ``mask`` is ``None``
    when ``x`` has the full shape of ``points``, otherwise the boolean selection
    of ``points`` that ``x`` corresponds to.
    """
    backward = ~inside(points + steps)
    forward = ~inside(points - steps) & ~backward
    if not np.any(forward | backward):
        return np.asarray(
            (function(points + steps, None) - function(points - steps, None))
            / (2.0 * steps),
            dtype=float,
        )
    central = ~(forward | backward)
    derivative = np.empty(points.shape, dtype=float)
    if np.any(central):
        x, h = points[central], steps[central]
        derivative[central] = (function(x + h, central) - function(x - h, central)) / (
            2.0 * h
        )
    for mask, sign in ((forward, 1.0), (backward, -1.0)):
        if np.any(mask):
            x, h = points[mask], sign * steps[mask]
            derivative[mask] = (
                -3.0 * function(x, mask)
                + 4.0 * function(x + h, mask)
                - function(x + 2.0 * h, mask)
            ) / (2.0 * h)
    return derivative
