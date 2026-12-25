"""Compilation policy for the optional shell solver."""

from functools import wraps
from threading import RLock

from numba import njit

_pool = RLock()


def jit(function=None, **options):
    """Keep the order of sums and let invalid trial states reach the solver.

    A singular chart can produce NaN or infinity in just one candidate.
    NumPy division and finite-value checks let the other candidates finish.
    """
    compile_kernel = njit(
        cache=True, error_model="numpy", fastmath={"contract", "nsz", "arcp"}, **options
    )
    return compile_kernel if function is None else compile_kernel(function)


def parallel(function):
    """Admit one caller at a time to Numba's process-wide worker pool.

    Concurrent entries can abort a process using the workqueue backend.
    Launch parallel work only from Python, never inside another kernel.
    """
    kernel = jit(function, parallel=True)

    @wraps(function)
    def run(*args, **kwargs):
        with _pool:
            return kernel(*args, **kwargs)

    return run
