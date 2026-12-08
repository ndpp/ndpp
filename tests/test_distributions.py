"""Unit tests for ndpp.distributions, which evaluates openmc.stats and
openmc.data distributions for the integration routines."""
import numpy as np
import pytest
from scipy.integrate import quad

import openmc.data
import openmc.stats

from ndpp import distributions as dist

INTERPOLATIONS = ['histogram', 'linear-linear', 'linear-log', 'log-linear',
                  'log-log']


def _tabular(interp):
    x = np.array([1., 2., 5., 10.])
    p = np.array([0.3, 0.2, 0.05, 0.01])
    return openmc.stats.Tabular(x, p, interp)


@pytest.mark.parametrize('interp', ['histogram', 'linear-linear'])
def test_tabular_pdf_matches_openmc(interp):
    t = _tabular(interp)
    # OpenMC returns zero exactly on tabulated points, so test between them
    x = np.linspace(1.1, 9.9, 37)
    expected = np.array([t.evaluate(xi) for xi in x])
    assert dist.pdf(t, x) == pytest.approx(expected)


@pytest.mark.parametrize('interp', INTERPOLATIONS)
def test_tabular_pdf_hits_tabulated_points(interp):
    t = _tabular(interp)
    # Every interpolation law reproduces the tabulated values at the left
    # end of each interval
    assert dist.pdf(t, t.x[:-1]) == pytest.approx(t.p[:-1])
    assert dist.pdf(t, 0.5) == 0.
    assert dist.pdf(t, 11.) == 0.


@pytest.mark.parametrize('interp', INTERPOLATIONS)
def test_tabular_integrate_matches_quadrature(interp):
    t = _tabular(interp)
    for lo, hi in [(1., 10.), (1.5, 3.), (0., 4.), (6., 20.)]:
        breaks = [x for x in t.x if lo < x < hi]
        expected = quad(lambda x: dist.pdf(t, x), lo, hi, points=breaks,
                        limit=200)[0]
        assert dist.integrate(t, lo, hi) == pytest.approx(expected, rel=1e-6)


def test_tabular_integral_matches_openmc():
    for interp in INTERPOLATIONS:
        t = _tabular(interp)
        assert dist.integrate(t, t.x[0], t.x[-1]) == pytest.approx(
            t.integral(), rel=1e-6)


def test_discrete_integrate():
    d = openmc.stats.Discrete([1., 2., 3.], [0.2, 0.3, 0.5])
    assert dist.integrate(d, 1.5, 3.5) == pytest.approx(0.8)
    assert dist.integrate(d, 0., 1.) == 0.


def test_angular_tabular_conversions():
    iso = dist.as_angular_tabular(None)
    assert dist.integrate(iso, -1., 1.) == pytest.approx(1.)
    uni = dist.as_angular_tabular(openmc.stats.Uniform(-1., 1.))
    assert dist.pdf(uni, 0.3) == pytest.approx(0.5)
    leg = openmc.stats.Legendre([1., 0.3, 0.1])
    tab = dist.as_angular_tabular(leg)
    mu = np.linspace(-0.99, 0.99, 11)
    assert dist.pdf(tab, mu) == pytest.approx(leg(mu), rel=1e-4)
    assert dist.integrate(tab, -1., 1.) == pytest.approx(1., rel=1e-4)


def _constant(value):
    return openmc.data.Tabulated1D([1e-5, 2e7], [value, value])


@pytest.mark.parametrize('edist', [
    openmc.data.MaxwellEnergy(_constant(1.3e6), -2e7),
    openmc.data.Evaporation(_constant(1.0e6), 1.0e5),
    openmc.data.WattEnergy(_constant(0.988e6), _constant(2.249e-6), -2e7),
])
def test_energy_distribution_normalized(edist):
    Ein = 2.0e6
    lo, hi = dist.energy_domain(edist, Ein)
    total = quad(lambda E: dist.energy_pdf(edist, E, Ein), lo, hi,
                 limit=400)[0]
    assert total == pytest.approx(1., rel=1e-6)
    tab = dist.tabulate_energy_distribution(edist, Ein)
    assert dist.integrate(
        tab, tab.x[0], tab.x[-1]) == pytest.approx(1., rel=1e-3)
    E = np.geomspace(1e3, 0.9 * hi, 7)
    assert dist.pdf(tab, E) == pytest.approx(
        dist.energy_pdf(edist, E, Ein), rel=1e-3)


def test_energy_pdf_zero_outside_domain():
    edist = openmc.data.Evaporation(_constant(1.0e6), 1.0e5)
    assert dist.energy_pdf(edist, 3e6, 2e6) == 0.
