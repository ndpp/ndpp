"""Tests that the C++ unit-base interpolation (ndpp/core/unitbase.hpp)
reproduces the Python implementation in ndpp.interpolators bit for bit."""

import numpy as np
import pytest

import openmc.data
import openmc.stats

from ndpp import _core
from ndpp.distributions import interpolation_code
from ndpp.interpolators import _interpolate_Tabular, _interpolate_Tabulated1D


def _i64(a):
    return np.asarray(a, dtype=np.int64)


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
        x, y = _core.interpolate_tabulated1d_unit_base(
            _core.Tabulated1D(x1, y1, _i64(bp1), _i64(it1)),
            _core.Tabulated1D(x2, y2, _i64(bp2), _i64(it2)), f)
        np.testing.assert_array_equal(x, ref.x)
        np.testing.assert_array_equal(y, ref.y)


def test_kalbach_mann_table_matches_python():
    """The C++ Kalbach-Mann table gives the integrals of the Python
    interpolation followed by the single-energy C++ integration."""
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


def _random_correlated(rng, kind):
    """Correlated data with three incoming energies and cosine tables that
    are all tabular, all uniform, or all discrete."""
    energy = np.array([1e6, 5e6, 2e7])
    energy_out, mu = [], []
    for e in energy:
        n = int(rng.integers(3, 9))
        x = np.sort(rng.uniform(0., e / 2, n))
        x[0] = 0.
        p = rng.uniform(0.1, 1., n)
        energy_out.append(openmc.stats.Tabular(x, p, 'linear-linear'))
        tables = []
        for _ in range(n):
            if kind == 'discrete':
                m = int(rng.integers(1, 5))
                xs = np.sort(rng.choice(np.linspace(-1., 1., 9), m,
                                        replace=False))
                ps = rng.uniform(0.1, 1., m)
                tables.append(openmc.stats.Discrete(xs, ps))
            elif kind == 'uniform':
                tables.append(openmc.stats.Uniform(-1., 1.))
            else:
                m = int(rng.integers(2, 12))
                xs = np.sort(rng.uniform(-1., 1., m))
                xs[0], xs[-1] = -1., 1.
                tables.append(openmc.stats.Tabular(
                    xs, rng.uniform(0.1, 1., m), 'histogram'))
        mu.append(tables)
    breakpoints, interpolation = [3], [2]
    return openmc.data.CorrelatedAngleEnergy(breakpoints, interpolation,
                                             energy, energy_out, mu)


@pytest.mark.parametrize('kind', ['tabular', 'uniform', 'discrete'])
def test_correlated_table_matches_python(kind):
    """The C++ correlated table gives the integrals of the Python
    interpolation followed by the single-energy C++ integration."""
    from ndpp.integrators import _preprocess_corr
    from ndpp.tables import compiled_table

    rng = np.random.default_rng(11)
    Eouts = np.array([1e-5, 1e4, 1e5, 5e5, 1e6, 3e6, 2e7])
    mus = np.linspace(-1., 1., 5)
    mus_grid = np.linspace(-1., 1., 33)
    wgts = np.ones((4, 33)) / 33.
    for trial in range(5):
        dist = _random_correlated(rng, kind)
        table = compiled_table(dist)
        assert table is not None
        for Ein in np.concatenate((dist.energy, rng.uniform(1e6, 2e7, 6))):
            ref = _preprocess_corr(dist, Ein)
            np.testing.assert_array_equal(
                table.integrate_lab_histogram(Ein, Eouts, mus),
                ref.integrate_lab_histogram(Eouts, mus))
            np.testing.assert_array_equal(
                table.integrate_lab_legendre(Ein, Eouts, 3, mus_grid, wgts),
                ref.integrate_lab_legendre(Eouts, 3, mus_grid, wgts))
            if kind == 'discrete':
                # Discrete cosines need no quadrature: continuous S(a,b)
                # tables are integrated with mus_grid = wgts = None
                np.testing.assert_array_equal(
                    table.integrate_lab_legendre(Ein, Eouts, 3, None, None),
                    ref.integrate_lab_legendre(Eouts, 3, mus_grid, wgts))
            else:
                with pytest.raises(ValueError):
                    table.integrate_lab_legendre(Ein, Eouts, 3, None, None)
            if kind != 'discrete':
                np.testing.assert_array_equal(
                    table.integrate_cm_legendre(Ein, Eouts, 15.9, 3),
                    ref.integrate_cm_legendre(Ein, Eouts, 15.9, 3))
                np.testing.assert_array_equal(
                    table.integrate_cm_histogram(Ein, Eouts, 15.9, mus),
                    ref.integrate_cm_histogram(Ein, Eouts, 15.9, mus))


@pytest.mark.parametrize('angle', ['isotropic', 'tabular', 'uniform'])
@pytest.mark.parametrize('energy_interp', [1, 2])
def test_uncorrelated_table_matches_python(angle, energy_interp):
    """The C++ uncorrelated table gives the integrals of the Python
    interpolation followed by the single-energy C++ integration."""
    from ndpp.integrators import _preprocess_uncorr
    from ndpp.tables import compiled_table

    rng = np.random.default_rng(5)
    Eouts = np.array([1e-5, 1e4, 1e5, 5e5, 1e6, 3e6, 2e7])
    mus = np.linspace(-1., 1., 5)
    mus_grid = np.linspace(-1., 1., 33)
    wgts = np.ones((4, 33)) / 33.
    for trial in range(4):
        energy = np.array([1e6, 5e6, 2e7])
        energy_out = []
        for e in energy:
            n = int(rng.integers(3, 9))
            x = np.sort(rng.uniform(0., e / 2, n))
            x[0] = 0.
            energy_out.append(openmc.stats.Tabular(
                x, rng.uniform(0.1, 1., n), 'linear-linear'))
        edist = openmc.data.ContinuousTabular([3], [energy_interp], energy,
                                              energy_out)
        if angle == 'isotropic':
            adist = None
        else:
            a_energy = np.array([1e5, 3e6, 8e6, 2e7])
            tables = []
            for _ in a_energy:
                if angle == 'uniform':
                    tables.append(openmc.stats.Uniform(-1., 1.))
                else:
                    m = int(rng.integers(2, 12))
                    xs = np.sort(rng.uniform(-1., 1., m))
                    xs[0], xs[-1] = -1., 1.
                    tables.append(openmc.stats.Tabular(
                        xs, rng.uniform(0.1, 1., m), 'linear-linear'))
            adist = openmc.data.AngleDistribution(a_energy, tables)
        dist = openmc.data.UncorrelatedAngleEnergy(adist, edist)
        table = compiled_table(dist)
        assert table is not None
        for Ein in np.concatenate((energy, rng.uniform(1e6, 2e7, 6))):
            ref = _preprocess_uncorr(dist, Ein)
            np.testing.assert_array_equal(
                table.integrate_lab_histogram(Ein, Eouts, mus),
                ref.integrate_lab_histogram(Eouts, mus))
            np.testing.assert_array_equal(
                table.integrate_lab_legendre(Ein, Eouts, 3, mus_grid, wgts),
                ref.integrate_lab_legendre(Eouts, 3, mus_grid, wgts))
            np.testing.assert_array_equal(
                table.integrate_cm_legendre(Ein, Eouts, 15.9, 3),
                ref.integrate_cm_legendre(Ein, Eouts, 15.9, 3))
            np.testing.assert_array_equal(
                table.integrate_cm_histogram(Ein, Eouts, 15.9, mus),
                ref.integrate_cm_histogram(Ein, Eouts, 15.9, mus))


@pytest.mark.parametrize('angle', ['isotropic', 'tabular', 'uniform'])
@pytest.mark.parametrize('q_value', [0., -2.5e6])
def test_twobody_tar_table_matches_python(angle, q_value):
    """The C++ two-body table gives the integrals of the Python
    interpolation followed by the single-energy C++ integration."""
    from ndpp.interpolators import interpolate_distribution
    from ndpp.twobody_tar import TwoBody_TAR
    from ndpp.tables import compiled_twobody_table

    rng = np.random.default_rng(9)
    awr = 15.86
    Eouts = np.array([1e-5, 1e2, 1e4, 1e5, 5e5, 1e6, 3e6, 2e7])
    mus = np.linspace(-1., 1., 5)
    if angle == 'isotropic':
        adist = None
    else:
        a_energy = np.array([3e6, 5e6, 8e6, 2e7])
        tables = []
        for _ in a_energy:
            if angle == 'uniform':
                tables.append(openmc.stats.Uniform(-1., 1.))
            else:
                m = int(rng.integers(2, 12))
                xs = np.sort(rng.uniform(-1., 1., m))
                xs[0], xs[-1] = -1., 1.
                tables.append(openmc.stats.Tabular(
                    xs, rng.uniform(0.1, 1., m), 'linear-linear'))
        adist = openmc.data.AngleDistribution(a_energy, tables)
    dist = openmc.data.UncorrelatedAngleEnergy(adist)
    table = compiled_twobody_table(dist, awr, q_value)
    assert table is not None
    for Ein in rng.uniform(3e6, 2e7, 10):
        if adist is not None:
            a = interpolate_distribution(adist, Ein)
        else:
            a = openmc.stats.Tabular([-1., 1.], [0.5, 0.5], 'histogram')
        ref = TwoBody_TAR(a, Ein, awr, q_value)
        np.testing.assert_array_equal(
            table.integrate_cm_legendre(Ein, Eouts, 3),
            ref.integrate_cm_legendre(Ein, Eouts, 3))
        np.testing.assert_array_equal(
            table.integrate_cm_histogram(Ein, Eouts, mus),
            ref.integrate_cm_histogram(Ein, Eouts, mus))


def test_continuous_sab_call_without_quadrature():
    """Continuous S(a,b) tables are integrated through integrate() with no
    Legendre quadrature (their cosines are discrete), as ndpp.Ndpp does."""
    from ndpp.integrators import integrate

    rng = np.random.default_rng(3)
    dist = _random_correlated(rng, 'discrete')
    Eouts = np.array([1e-5, 1e4, 1e5, 5e5, 1e6, 3e6, 2e7])
    for E in dist.energy:
        result = integrate(E, dist, Eouts, 'legendre', False, 0.99917, 0.,
                           0.0253, 0., None, 3, None)
        assert result.shape == (len(Eouts) - 1, 4)
        assert result[:, 0].sum() > 0.
