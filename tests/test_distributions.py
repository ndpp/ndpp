"""Unit tests for ndpp.distributions, which evaluates openmc.stats
distributions and converts angular distributions to tabular form."""
import numpy as np
import pytest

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


def test_angular_tabular_conversions():
    iso = dist.as_angular_tabular(None)
    assert iso.integral() == pytest.approx(1.)
    uni = dist.as_angular_tabular(openmc.stats.Uniform(-1., 1.))
    assert dist.pdf(uni, 0.3) == pytest.approx(0.5)
    leg = openmc.stats.Legendre([1., 0.3, 0.1])
    tab = dist.as_angular_tabular(leg)
    mu = np.linspace(-0.99, 0.99, 11)
    assert dist.pdf(tab, mu) == pytest.approx(leg(mu), rel=1e-4)
    assert tab.integral() == pytest.approx(1., rel=1e-4)
