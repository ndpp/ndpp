"""Tests of the NDPP kernels against independently computed references.

The fast tests use deterministic quadrature references (several were first
derived in the Sage worksheets of the legacy Fortran test suite); the slow
tests compare against exact-kinematics Monte Carlo sampling and a brute-force
double integral of the free-gas kernel.

"""

import numpy as np
import pytest
from scipy import integrate
from scipy.special import eval_legendre

import openmc.data
import openmc.stats

from ndpp.integrators import integrate_generic, integrate_twobody_cm_TAR
from ndpp.interpolators import interpolate_distribution

ORDER = 5


def _tabular(x, p, interpolation='linear-linear'):
    x = np.asarray(x, float)
    p = np.asarray(p, float)
    t = openmc.stats.Tabular(x, p, interpolation)
    t.c = np.concatenate(([0.], np.cumsum(0.5 * (p[:-1] + p[1:]) *
                                          np.diff(x))))
    return t


def _angle(b):
    """Angular distribution 0.5 (1 + b mu) at every incoming energy."""
    mu = np.array([-1., 1.])
    t = _tabular(mu, 0.5 * (1. + b * mu))
    return openmc.data.AngleDistribution(np.array([1e-5, 2e7]), [t, t])


def _normalize(m):
    m = np.asarray(m)
    return m / m[:, 0].sum()


def _tar_reference(Ein, awr, b, edges, order):
    """Legendre moments of target-at-rest elastic scattering, integrated over
    the center-of-mass cosine w (so no lab-frame Jacobian is needed):

    E(w) = Ein (A^2 + 2 A w + 1) / (A + 1)^2,
    mu(w) = (1 + A w) / sqrt(A^2 + 2 A w + 1)
    """
    def E(w):
        return Ein * (awr**2 + 2. * awr * w + 1.) / (awr + 1.)**2

    def mu(w):
        return (1. + awr * w) / np.sqrt(awr**2 + 2. * awr * w + 1.)

    def w_of_E(Eo):
        return ((Eo * (awr + 1.)**2 / Ein) - awr**2 - 1.) / (2. * awr)

    result = np.zeros((len(edges) - 1, order + 1))
    for g in range(len(edges) - 1):
        lo = max(-1., w_of_E(edges[g]))
        hi = min(1., w_of_E(edges[g + 1]))
        if hi <= lo:
            continue
        for l in range(order + 1):
            result[g, l] = integrate.quad(
                lambda w: 0.5 * (1. + b * w) * eval_legendre(l, mu(w)),
                lo, hi, epsabs=1e-15, epsrel=1e-12)[0]
    return _normalize(result)


@pytest.mark.parametrize('awr, Ein, edges', [
    # Sage worksheet test_scatt_reference: A = 100, Ein = 2, one group
    (100., 2., [1., 2., 3.]),
    # Same, with a group boundary inside the outgoing energy range
    (100., 2., [1., 1.95, 3.]),
    # Hydrogen (test_cm2lab worksheet), where the lab Jacobian is singular
    # at mu = 0
    (0.999167, 2., [0., 0.5, 1.5, 3.]),
])
@pytest.mark.parametrize('b', [0., 0.6])
def test_twobody_tar(awr, Ein, edges, b):
    edges = np.array(edges)
    dist = openmc.data.UncorrelatedAngleEnergy(_angle(b))
    result = integrate_twobody_cm_TAR(dist, Ein, edges, awr, 0., ORDER, None)
    ref = _tar_reference(Ein, awr, b, edges, ORDER)
    # For hydrogen the lab-frame density is singular at mu = 0 (E -> 0), which
    # limits the accuracy of the lab-frame quadrature in the lowest group
    atol = 1e-6 if awr > 2. else 2e-5
    assert np.allclose(_normalize(result), ref, rtol=0., atol=atol)


def test_angular_interpolation():
    # Sage worksheet integrate_file6_leg_reference, case 2: isotropic at
    # Ein = 1 and 0.5 (mu + 1) at Ein = 3 give, at Ein = 2, the PDF
    # 0.5 + 0.25 mu, whose Legendre moments are [1, 1/6, 0, ...]
    mu = np.array([-1., 1.])
    adist = openmc.data.AngleDistribution(
        np.array([1., 3.]), [_tabular(mu, [0.5, 0.5]),
                             _tabular(mu, [0., 1.])])
    mid = interpolate_distribution(adist, 2.)
    x, w = np.polynomial.legendre.leggauss(16)
    pdf = np.interp(x, mid.x, mid.p)
    moments = [np.sum(w * pdf * eval_legendre(l, x)) for l in range(ORDER + 1)]
    assert np.allclose(moments, [1., 1. / 6., 0., 0., 0., 0.], atol=1e-14)


def _mc_cm_uncorrelated(awr, Ein, ex, ep, b, edges, order, n, seed=7):
    """Exact-kinematics Monte Carlo of a center-of-mass uncorrelated
    distribution: lin-lin tabular energy PDF and 0.5 (1 + b mu) angular PDF.
    Units with E = v^2."""
    rng = np.random.default_rng(seed)
    xf = np.linspace(ex[0], ex[-1], 100001)
    pf = np.interp(xf, ex, ep)
    cdf = np.concatenate(([0.], np.cumsum(0.5 * (pf[1:] + pf[:-1]) *
                                          np.diff(xf))))
    cdf /= cdf[-1]
    tally = np.zeros((len(edges) - 1, order + 1))
    V = np.sqrt(Ein) / (awr + 1.)
    for _ in range(n // 1_000_000):
        E_cm = np.interp(rng.random(1_000_000), cdf, xf)
        mu = rng.uniform(-1., 1., 1_000_000)
        keep = rng.random(1_000_000) * (1. + abs(b)) < 1. + b * mu
        v, mu = np.sqrt(E_cm[keep]), mu[keep]
        E = V * V + v * v + 2. * V * v * mu
        mu_lab = (V + v * mu) / np.sqrt(E)
        g = np.searchsorted(edges, E) - 1
        ok = (g >= 0) & (g < len(edges) - 1)
        for l in range(order + 1):
            tally[:, l] += np.bincount(
                g[ok], eval_legendre(l, mu_lab[ok]),
                minlength=len(edges) - 1)[:len(edges) - 1]
    return _normalize(tally)


@pytest.mark.slow
@pytest.mark.parametrize('b', [0., 0.6])
def test_cm_uncorrelated_monte_carlo(b):
    awr, Ein = 55.45, 1.5e7
    ex, ep = np.array([0., 1e6, 5e6]), np.array([1., 1., 0.])
    edges = np.array([0., 0.625, 1e3, 1e5, 1e6, 2e7])
    edist = openmc.data.ContinuousTabular(
        np.array([2]), np.array([2]), np.array([1e-5, 2e7]),
        [_tabular(ex, ep), _tabular(ex, ep)])
    dist = openmc.data.UncorrelatedAngleEnergy(_angle(b), edist)
    result = integrate_generic(dist, Ein, edges, awr, 3, None, None, None,
                               True)
    ref = _mc_cm_uncorrelated(awr, Ein, ex, ep, b, edges, 3, 20_000_000)
    # Statistical uncertainty of the reference is about 1e-4
    assert np.allclose(_normalize(result), ref, rtol=0., atol=4e-4)


def test_correlated_lab():
    # Lab-frame correlated data whose cosine PDF at every outgoing energy is
    # linear, 0.5 (1 + b mu), so the Legendre moments are exactly
    # [1, b / 3, 0, 0, ...] times the probability of each outgoing group; the
    # outgoing energy PDF is uniform on [0, 2], so each group's probability is
    # its overlap with [0, 2] divided by 2
    edges = np.array([0., 0.5, 1.5, 3.])
    b = 0.6
    eout = _tabular([0., 1., 2.], [0.5, 0.5, 0.5])
    mu = np.array([-1., 1.])
    mu_tables = [_tabular(mu, 0.5 * (1. + b * mu)) for _ in range(3)]
    dist = openmc.data.CorrelatedAngleEnergy(
        np.array([2]), np.array([2]), np.array([1., 3.]), [eout, eout],
        [mu_tables, mu_tables])
    from ndpp.ndpp import initialize_quadrature
    mus_grid, wgts = initialize_quadrature(ORDER)
    result = integrate_generic(dist, 2., edges, 1., ORDER, None, mus_grid,
                               wgts, False)
    prob = np.array([0.25, 0.5, 0.25])
    ref = np.zeros((3, ORDER + 1))
    ref[:, 0] = prob
    ref[:, 1] = prob * b / 3.
    assert np.allclose(result, ref, rtol=0., atol=1e-12)
