"""SciPy's band LAPACK calls for the inner loop over shell designs.

A C-order (n, width) array here has the storage of a Fortran lower band
(width, n). SciPy's cython_lapack.pxd fixes the integer ABI to C int.
Each process resolves the names when this module loads, so cached code
contains a symbol reference and never a pointer into the last process.
"""

import llvmlite.binding as llvm
import numpy as np
from numba import types
from numba.extending import get_cython_function_address

from tensyl.core.compiled import jit


def _routine(name, count):
    symbol = "tensyl_" + name
    llvm.add_symbol(symbol, get_cython_function_address("scipy.linalg.cython_lapack", name))
    return types.ExternalFunction(symbol, types.void(*[types.voidptr] * count))


_dpbtrf = _routine("dpbtrf", 6)
_zpbtrf = _routine("zpbtrf", 6)
_dpbtrs = _routine("dpbtrs", 9)
_dgbsv = _routine("dgbsv", 10)


@jit(inline="always")
def _storage(ab, dtype):
    n, width = ab.shape
    if not ab.dtype == dtype or not ab.flags.c_contiguous:
        raise ValueError("LAPACK needs a contiguous band of the specified precision.")
    if not (1 <= n < 2**31 and 1 <= width < 2**29):
        raise ValueError("Invalid band dimensions.")


@jit(inline="always")
def _rhs(ab, b):
    _storage(ab, np.dtype(np.float64))
    if not b.dtype == np.dtype(np.float64) or not b.flags.c_contiguous or b.size != len(ab):
        raise ValueError("Supply one contiguous double precision right-hand side.")


@jit(inline="always")
def _factor(ab, routine):
    n, width = ab.shape
    lower = np.array([76], np.uint8)  # ASCII L
    args = np.array([n, width - 1, width, 0], np.int32)
    routine(lower.ctypes, args.ctypes, args[1:].ctypes, ab.ctypes, args[2:].ctypes, args[3:].ctypes)
    return args[3]


@jit
def factor(ab):
    """Factor a real lower band in place. Positive info gives the failed pivot."""
    _storage(ab, np.dtype(np.float64))
    return _factor(ab, _dpbtrf)


@jit
def factor_complex(ab):
    """Factor a complex Hermitian lower band in place."""
    _storage(ab, np.dtype(np.complex128))
    return _factor(ab, _zpbtrf)


@jit
def solve(ab, b):
    """Replace b by the solution using a successful real factor."""
    _rhs(ab, b)
    n, width = ab.shape
    lower = np.array([76], np.uint8)
    args = np.array([n, width - 1, 1, width, 0], np.int32)
    _dpbtrs(
        lower.ctypes,
        args.ctypes,
        args[1:].ctypes,
        args[2:].ctypes,
        ab.ctypes,
        args[3:].ctypes,
        b.ctypes,
        args.ctypes,
        args[4:].ctypes,
    )
    if args[4]:
        raise ValueError("Invalid band solve arguments.")


@jit
def pivoted(ab, b):
    """A Newton iterate can need row exchanges. Keep the unmodified band for this call."""
    _rhs(ab, b)
    n, width = ab.shape
    d = width - 1
    # DGBSV reserves the first d diagonals for fill from pivoting.
    full = np.zeros((n, 3 * d + 1))
    for j in range(n):
        for i in range(min(width, n - j)):
            full[j, 2 * d + i] = ab[j, i]
            full[j + i, 2 * d - i] = ab[j, i]
    pivots = np.empty(n, np.int32)
    args = np.array([n, d, 1, 3 * d + 1, 0], np.int32)
    _dgbsv(
        args.ctypes,
        args[1:].ctypes,
        args[1:].ctypes,
        args[2:].ctypes,
        full.ctypes,
        args[3:].ctypes,
        pivots.ctypes,
        b.ctypes,
        args.ctypes,
        args[4:].ctypes,
    )
    return args[4]
