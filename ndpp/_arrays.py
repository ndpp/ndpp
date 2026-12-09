"""Conversion of array arguments to the forms the C++ core accepts."""

import numpy as np


def as_float64(a):
    """A C-contiguous array of doubles with the values of `a` (`a` itself if
    it is one already), as the bindings of :mod:`ndpp._core` require."""
    return np.ascontiguousarray(a, dtype=np.float64)


def as_int64(a):
    """A C-contiguous array of 64-bit integers with the values of `a`."""
    return np.ascontiguousarray(a, dtype=np.int64)
