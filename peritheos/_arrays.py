"""The scalar-or-array return convention of the numerical functions.

A calculation on a scalar state returns a Python ``float``; a calculation on
an array returns the NumPy array itself.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray


def scalar_or_array(values: NDArray[np.float64]) -> float | NDArray[np.float64]:
    """Return ``float(values)`` for a 0-d result and *values* unchanged otherwise."""
    if values.ndim == 0:
        return float(values)
    return values
