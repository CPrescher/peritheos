"""SciPy solvers and integrators, imported on first use rather than at start-up.

``import peritheos`` loads only ``scipy.constants``. A function that needs one
of the names below imports it from here inside the function body::

    from peritheos._scipy_solvers import brentq

All of them live in this one module on purpose. Two threads importing
different SciPy subpackages for the first time at the same moment can fail
with ``_DeadlockError`` (seen with ``scipy.optimize`` and ``scipy.integrate``
on Python 3.14, with and without the GIL). Importing this module instead
loads them one after another in a single thread; another thread that asks for
it meanwhile waits on Python's own import lock for this module.
"""

from scipy.integrate import quad
from scipy.optimize import brentq, least_squares
from scipy.sparse import csr_matrix, issparse, lil_matrix
from scipy.sparse.linalg import spsolve
from scipy.special import ndtri

__all__ = [
    "brentq",
    "csr_matrix",
    "issparse",
    "lil_matrix",
    "least_squares",
    "ndtri",
    "quad",
    "spsolve",
]
