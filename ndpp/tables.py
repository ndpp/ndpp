"""Energy-dependent distributions in the C++ core.

The classes of ``ndpp._core`` named ``*Table`` hold a secondary distribution
at all of its tabulated incoming energies and do the interpolation to an
incoming energy (``ndpp/core/tables.hpp``) as well as the integration, so
that no Python object is built per incoming energy. This module converts
openmc.data distributions to them and keeps the converted tables for reuse.

Distributions the C++ tables do not represent (for example outgoing energy
distributions with discrete lines) are left to the Python interpolation of
:mod:`ndpp.interpolators`: :func:`compiled_table` returns None for them.

"""

import weakref

import numpy as np

import openmc.data
import openmc.stats

from . import _core
from .distributions import interpolation_code


# Converted tables, by id() of the openmc.data object; a weak reference to
# the object guards against reuse of the id after it is deleted
_CACHE = {}


def tabular_set(dists):
    """Store tabular distributions end to end.

    Parameters
    ----------
    dists : Iterable of openmc.stats.Tabular
        Distributions to store

    Returns
    -------
    ndpp._core.TabularSet
        The distributions, in order

    """
    lengths = [len(d.x) for d in dists]
    offset = np.zeros(len(lengths) + 1, dtype=np.uint64)
    offset[1:] = np.cumsum(lengths)
    x = np.concatenate([np.asarray(d.x, dtype=np.float64) for d in dists])
    p = np.concatenate([np.asarray(d.p, dtype=np.float64) for d in dists])
    interp = np.array([interpolation_code(d.interpolation) for d in dists],
                      dtype=np.int32)
    return _core.TabularSet(offset, x, p, interp)


def tabulated1d_set(funcs):
    """Store tabulated functions end to end.

    Parameters
    ----------
    funcs : Iterable of openmc.data.Tabulated1D
        Functions to store

    Returns
    -------
    ndpp._core.Tabulated1DSet
        The functions, in order

    """
    lengths = [len(f.x) for f in funcs]
    offset = np.zeros(len(lengths) + 1, dtype=np.uint64)
    offset[1:] = np.cumsum(lengths)
    n_regions = [len(f.breakpoints) for f in funcs]
    region_offset = np.zeros(len(n_regions) + 1, dtype=np.uint64)
    region_offset[1:] = np.cumsum(n_regions)
    x = np.concatenate([np.asarray(f.x, dtype=np.float64) for f in funcs])
    y = np.concatenate([np.asarray(f.y, dtype=np.float64) for f in funcs])
    bp = np.concatenate([np.asarray(f.breakpoints, dtype=np.int64)
                         for f in funcs])
    it = np.concatenate([np.asarray(f.interpolation, dtype=np.int64)
                         for f in funcs])
    return _core.Tabulated1DSet(offset, x, y, region_offset, bp, it)


def kalbach_mann_table(dist):
    """Convert Kalbach-Mann data to the C++ core.

    Parameters
    ----------
    dist : openmc.data.KalbachMann
        Distribution to convert

    Returns
    -------
    ndpp._core.KalbachMannTable or None
        The distribution, or None if an outgoing energy distribution is not
        tabular (one with discrete lines is an openmc.stats.Mixture)

    """
    if not all(type(d) is openmc.stats.Tabular for d in dist.energy_out):
        return None
    if any(not np.array_equal(s.x, r.x)
           for s, r in zip(dist.slope, dist.precompound)):
        return None
    return _core.KalbachMannTable(
        np.asarray(dist.energy, dtype=np.float64),
        tabular_set(dist.energy_out), tabulated1d_set(dist.slope),
        tabulated1d_set(dist.precompound))


def compiled_table(dist):
    """C++ table of a distribution, converted on first use.

    Parameters
    ----------
    dist : openmc.data.AngleEnergy
        Distribution

    Returns
    -------
    ndpp._core.KalbachMannTable or None
        The table, or None if the distribution has no C++ table

    """
    key = id(dist)
    entry = _CACHE.get(key)
    if entry is not None and entry[0]() is dist:
        return entry[1]

    if isinstance(dist, openmc.data.KalbachMann):
        table = kalbach_mann_table(dist)
    else:
        table = None

    # Drop entries of deleted distributions before adding this one
    for k in [k for k, (ref, _) in _CACHE.items() if ref() is None]:
        del _CACHE[k]
    _CACHE[key] = (weakref.ref(dist), table)
    return table
