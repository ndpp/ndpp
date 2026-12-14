"""Tests of distributions tabulated at two incoming energies whose outgoing
energy tables differ, at incoming energies between the tables.

OpenMC samples these data (continuous tabular, Kalbach-Mann and correlated
energy-angle distributions) by choosing the lower table with probability
1 - f or the upper one with probability f, sampling from that table, and
mapping the outgoing energy linearly from the table's domain onto the
interpolated domain (ENDF unit-base interpolation). The distribution at an
incoming energy between the tables is therefore the mixture of the two
mapped tables. The references here are built from that definition: closed
form group integrals of the mapped linear-linear densities, and, for
Kalbach-Mann data, the results of each mapped table on its own (a single
table is integrated without any interpolation between tables).

"""

import numpy as np
import pytest

import openmc.data

from kernels import evaluate, tabular

ENERGY = np.array([1e6, 3e6])
EDGES = np.array([0., 1e5, 2e5, 4e5, 7e5, 1e6, 1.5e6, 2e6, 3e6, 2e7])
# Outgoing energy tables of different widths and shapes
LO_X, LO_P = np.array([0., 1e5, 4e5]), np.array([0., 2., 1.])
HI_X, HI_P = np.array([2e5, 1.2e6, 3e6]), np.array([1., 3., 0.])
FACTORS = [0.25, 0.5, 0.8]


def _table(x, p):
    t = tabular(x, p)
    t.normalize()
    return t


LO, HI = _table(LO_X, LO_P), _table(HI_X, HI_P)


def _domain(f):
    """Interpolated outgoing energy domain at interpolation factor f"""
    return ((1. - f) * LO_X[0] + f * HI_X[0],
            (1. - f) * LO_X[-1] + f * HI_X[-1])


def _mapped(t, f):
    """Table t mapped onto the interpolated domain, still normalized"""
    E1, EK = _domain(f)
    scale = (EK - E1) / (t.x[-1] - t.x[0])
    return E1 + (t.x - t.x[0]) * scale, t.p / scale


def _group_probabilities(x, p, edges):
    """Exact integrals of a linear-linear density over each group"""
    def cdf(E):
        total = 0.
        for j in range(len(x) - 1):
            a, b = x[j], min(x[j + 1], E)
            if b <= a:
                break
            total += 0.5 * (p[j] + np.interp(b, x, p)) * (b - a)
        return total
    return np.diff([cdf(E) for E in edges])


def _mixture_probabilities(f):
    """Group probabilities of the mixture of the two mapped tables"""
    return np.array([(1. - f) * _group_probabilities(*_mapped(LO, f), EDGES),
                     f * _group_probabilities(*_mapped(HI, f), EDGES)])


def _uniform_mu(b):
    """Cosine density 0.5 (1 + b mu), whose P1 moment is b / 3"""
    return tabular([-1., 1.], [0.5 * (1. - b), 0.5 * (1. + b)])


@pytest.mark.parametrize('f', FACTORS)
@pytest.mark.parametrize('interpolation', ['linear-linear', 'histogram'])
def test_continuous_tabular(f, interpolation):
    # Group probabilities of an uncorrelated continuous tabular distribution
    # between two tables of different widths: the exact mixture
    if interpolation == 'histogram':
        # Histogram tables: densities constant on each interval
        lo = tabular(LO_X, [1., 3., 3.], 'histogram')
        hi = tabular(HI_X, [2., 1., 1.], 'histogram')
        lo.normalize()
        hi.normalize()

        def probs(t):
            E1, EK = _domain(f)
            scale = (EK - E1) / (t.x[-1] - t.x[0])
            x = E1 + (t.x - t.x[0]) * scale
            cdf = np.concatenate(([0.], np.cumsum(np.diff(x) * t.p[:-1] /
                                                  scale)))
            return np.diff(np.interp(EDGES, x, cdf))
        ref = (1. - f) * probs(lo) + f * probs(hi)
    else:
        lo, hi = LO, HI
        ref = _mixture_probabilities(f).sum(axis=0)
    dist = openmc.data.UncorrelatedAngleEnergy(
        None, openmc.data.ContinuousTabular(
            np.array([2]), np.array([2]), ENERGY, [lo, hi]))
    Ein = ENERGY[0] + f * (ENERGY[1] - ENERGY[0])
    result = evaluate(dist, Ein, EDGES, 1., order=0,
                      center_of_mass=False)[:, 0]
    assert np.allclose(result, ref, rtol=0., atol=1e-13)


@pytest.mark.parametrize('f', FACTORS)
def test_correlated(f):
    # Correlated data whose cosine distribution is the same at every
    # outgoing energy of a table but differs between the tables: in each
    # group, each table's probability carries its own P1 moment
    b_lo, b_hi = 0.6, -0.4
    dist = openmc.data.CorrelatedAngleEnergy(
        np.array([2]), np.array([2]), ENERGY, [LO, HI],
        [[_uniform_mu(b_lo)] * len(LO.x), [_uniform_mu(b_hi)] * len(HI.x)])
    Ein = ENERGY[0] + f * (ENERGY[1] - ENERGY[0])
    result = evaluate(dist, Ein, EDGES, 1., order=2, center_of_mass=False)
    p_lo, p_hi = _mixture_probabilities(f)
    ref = np.column_stack((p_lo + p_hi, (b_lo * p_lo + b_hi * p_hi) / 3.,
                           np.zeros(len(p_lo))))
    assert np.allclose(result, ref, rtol=0., atol=1e-13)


def _kalbach(lo, hi, r, a):
    """Kalbach-Mann data with tables lo and hi, constant precompound
    fractions r and slopes a + (0 .. 1) across each table"""
    def t1(x, y):
        return openmc.data.Tabulated1D(x, y)
    return openmc.data.KalbachMann(
        np.array([2]), np.array([2]), ENERGY, [lo, hi],
        [t1(lo.x, np.full(len(lo.x), r[0])),
         t1(hi.x, np.full(len(hi.x), r[1]))],
        [t1(lo.x, np.linspace(a[0], a[0] + 1., len(lo.x))),
         t1(hi.x, np.linspace(a[1], a[1] + 1., len(hi.x)))])


@pytest.mark.parametrize('f', FACTORS)
def test_kalbach_mann(f):
    # Center-of-mass Kalbach-Mann data: the mixture of two Kalbach-Mann
    # distributions is not one, so the reference integrates each mapped
    # table on its own (as both tables of a distribution, where unit-base
    # interpolation is the identity) and weights them
    awr, r, a = 10., (0.2, 0.7), (0.5, 2.)
    Ein = ENERGY[0] + f * (ENERGY[1] - ENERGY[0])
    result = evaluate(_kalbach(LO, HI, r, a), Ein, EDGES, awr, order=2)
    ref = 0.
    for t, w, k in ((LO, 1. - f, 0), (HI, f, 1)):
        x, p = _mapped(t, f)
        m = tabular(x, p)
        ref = ref + w * evaluate(_kalbach(m, m, (r[k], r[k]), (a[k], a[k])),
                                 Ein, EDGES, awr, order=2)
    assert np.allclose(result, ref, rtol=0., atol=1e-12)
