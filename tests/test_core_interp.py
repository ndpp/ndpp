"""Tests that the C++ unit-base interpolation (ndpp/core/unitbase.hpp)
reproduces the Python implementation in ndpp.interpolators bit for bit."""

import numpy as np
import pytest

import openmc.data
import openmc.stats

from ndpp import _core
from ndpp.distributions import interpolation_code
from ndpp.interpolators import _interpolate_Tabular, _interpolate_Tabulated1D


def _random_grid(rng, n, lo, hi, discontinuity):
    x = np.sort(rng.uniform(lo, hi, n))
    x[0], x[-1] = lo, hi
    if discontinuity and n > 3:
        # A repeated point, as tabulated data uses for a discontinuity
        x[n // 2] = x[n // 2 - 1]
    return x


@pytest.mark.parametrize('n_sum', [1, 7, 8, 9, 127, 128, 129, 1000, 4099])
def test_pairwise_sum(n_sum):
    rng = np.random.default_rng(n_sum)
    a = rng.standard_normal(n_sum) * 10.**rng.uniform(-8, 8, n_sum)
    assert _core.pairwise_sum(a) == np.sum(a)


@pytest.mark.parametrize('interpolation', ['histogram', 'linear-linear',
                                           'log-log', 'linear-log'])
def test_tabular_unit_base(interpolation):
    rng = np.random.default_rng(42)
    for trial in range(200):
        n1, n2 = rng.integers(2, 40, 2)
        disc = trial % 3 == 0
        x1 = _random_grid(rng, n1, 1e-5, rng.uniform(1., 3.), disc)
        # Some tables share the lower table's domain exactly
        if trial % 4 == 0:
            x2 = _random_grid(rng, n2, x1[0], x1[-1], disc)
        else:
            x2 = _random_grid(rng, n2, 1e-5, rng.uniform(2., 5.), disc)
        p1 = rng.uniform(0.1, 2., n1)
        p2 = rng.uniform(0.1, 2., n2)
        lo = openmc.stats.Tabular(x1, p1, interpolation, ignore_negative=True)
        hi = openmc.stats.Tabular(x2, p2, interpolation, ignore_negative=True)
        e_lo, e_hi = 1e6, 2e6
        e = rng.uniform(e_lo, e_hi)
        ref = _interpolate_Tabular(lo, hi, e, e_lo, e_hi, 'unit-base')

        code = interpolation_code(interpolation)
        f = (e - e_lo) / (e_hi - e_lo)
        x, p = _core.interpolate_tabular_unit_base(
            _core.Tabular(x1, p1, code), _core.Tabular(x2, p2, code), f)
        np.testing.assert_array_equal(x, ref.x)
        if interpolation in ('histogram', 'linear-linear'):
            np.testing.assert_array_equal(p, ref.p)
        else:
            # NumPy's vectorized log and exp can differ from the C library's
            # in the last bit
            np.testing.assert_allclose(p, ref.p, rtol=1e-14, atol=0.)


def test_tabulated1d_unit_base():
    rng = np.random.default_rng(7)
    for trial in range(200):
        n1, n2 = rng.integers(2, 40, 2)
        disc = trial % 3 == 0
        x1 = _random_grid(rng, n1, 1e3, rng.uniform(2e3, 3e3), disc)
        x2 = _random_grid(rng, n2, 1e3, rng.uniform(2e3, 5e3), disc)
        y1 = rng.uniform(0.1, 2., n1)
        y2 = rng.uniform(0.1, 2., n2)
        # One region, or a histogram region followed by a linear one
        if trial % 2 == 0:
            bp1, it1 = [n1], [2]
            bp2, it2 = [n2], [2]
        else:
            bp1, it1 = [max(n1 // 2, 2), n1], [1, 2]
            bp2, it2 = [max(n2 // 2, 2), n2], [1, 2]
        lo = openmc.data.Tabulated1D(x1, y1, bp1, it1)
        hi = openmc.data.Tabulated1D(x2, y2, bp2, it2)
        e_lo, e_hi = 1e6, 2e6
        e = rng.uniform(e_lo, e_hi)
        ref = _interpolate_Tabulated1D(lo, hi, e, e_lo, e_hi, 'unit-base')

        f = (e - e_lo) / (e_hi - e_lo)
        i64 = lambda a: np.asarray(a, dtype=np.int64)
        x, y = _core.interpolate_tabulated1d_unit_base(
            _core.Tabulated1D(x1, y1, i64(bp1), i64(it1)),
            _core.Tabulated1D(x2, y2, i64(bp2), i64(it2)), f)
        np.testing.assert_array_equal(x, ref.x)
        np.testing.assert_array_equal(y, ref.y)


def test_kalbach_mann_table_matches_python():
    """The C++ Kalbach-Mann table gives the integrals of the Python
    interpolation followed by the single-energy C++ integration."""
    import sys, os
    sys.path.insert(0, os.path.dirname(__file__))
    from synthetic import CASES
    from ndpp.integrators import _preprocess_kalbach
    from ndpp.tables import compiled_table

    lib = CASES['continuum']()
    dist = lib.reactions[91].products[0].distribution[0]
    table = compiled_table(dist)
    assert table is not None
    # Cached on second use
    assert compiled_table(dist) is table

    Eouts = np.array([1e-5, 1e3, 1e5, 5e5, 1e6, 3e6, 2e7])
    mus = np.linspace(-1., 1., 5)
    awr = lib.atomic_weight_ratio
    for Ein in np.concatenate((dist.energy, np.geomspace(dist.energy[0],
                                                         dist.energy[-1],
                                                         17))):
        ref = _preprocess_kalbach(dist, Ein)
        np.testing.assert_array_equal(
            table.integrate_cm_legendre(Ein, Eouts, awr, 3),
            ref.integrate_cm_legendre(Ein, Eouts, awr, 3))
        np.testing.assert_array_equal(
            table.integrate_cm_histogram(Ein, Eouts, awr, mus),
            ref.integrate_cm_histogram(Ein, Eouts, awr, mus))
