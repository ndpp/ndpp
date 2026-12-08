# Helpers shared by the bindings (included in each module): convert data to
# contiguous arrays the C++ core can point into. The arrays are returned so
# the caller can keep them alive for as long as the core uses them.

import numpy as _np


def _f64(a):
    return _np.ascontiguousarray(a, dtype=_np.float64)


def _i64(a):
    return _np.ascontiguousarray(a, dtype=_np.int64)


cdef inline const double* _dptr(double[::1] a):
    return &a[0]


cdef inline const long* _lptr(long[::1] a):
    return &a[0]


cdef inline const double* _p1(double[::1] a):
    """Pointer to the data of a 1D array; NULL if it is empty."""
    return &a[0] if a.shape[0] > 0 else NULL


cdef inline const double* _p2(double[:, ::1] a):
    """Pointer to the data of a 2D array; NULL if it is empty."""
    return &a[0, 0] if a.shape[0] > 0 and a.shape[1] > 0 else NULL
