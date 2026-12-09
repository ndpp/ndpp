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


# Atomic weight ratios of H-1 and O-16, and room temperature in eV
AWR_H1 = 0.999167
AWR_O16 = 15.857510
KT = 0.0253


def _freegas_reference(Ein, awr, kT, edges, order):
    """Brute-force double integral of the constant cross section,
    isotropic center-of-mass free-gas kernel,

    M[g, l] = int_g dE' int dmu P_l(mu) sqrt(E'/E) S(alpha, beta),

    directly in the lab cosine (not the s = sqrt(alpha) form used by
    ndpp.freegas_sab), normalized so the P0 moments sum to one."""
    def kernel(mu, Eout, l):
        alpha = max((Ein + Eout - 2. * mu * np.sqrt(Ein * Eout)) /
                    (awr * kT), 1e-300)
        beta = (Eout - Ein) / kT
        return (np.sqrt(Eout / Ein) *
                np.exp(-(alpha + beta)**2 / (4. * alpha)) /
                np.sqrt(4. * np.pi * alpha) * eval_legendre(l, mu))

    def inner(Eout, l):
        # The kernel is sharply peaked near mu = 1 when Eout ~ Ein
        return integrate.quad(kernel, -1., 1., args=(Eout, l), epsabs=0.,
                              epsrel=1e-11, limit=400,
                              points=[0.9, 0.99, 0.999])[0]

    Emax = min((np.sqrt(Ein) + 40. * np.sqrt(kT * (awr + 1.) / awr) + 1.)**2,
               edges[-1])
    result = np.zeros((len(edges) - 1, order + 1))
    for g in range(len(edges) - 1):
        lo, hi = edges[g], min(edges[g + 1], Emax)
        if lo >= hi:
            continue
        points = [p for p in (Ein, 0.5 * Ein, 2. * Ein) if lo < p < hi]
        for l in range(order + 1):
            result[g, l] = integrate.quad(inner, lo, hi, args=(l,),
                                          epsabs=0., epsrel=1e-10, limit=400,
                                          points=points or None)[0]
    return result / result[:, 0].sum()


@pytest.mark.parametrize('awr, Ein, edges, order', [
    (AWR_H1, 1., [0., 0.625, 2e7], 1),
    (AWR_O16, 0.1, [0., 0.1, 0.625, 2e7], 1),
    # Far below kT the higher moments need finer outgoing energy
    # integration than P0 does
    (AWR_H1, 1e-5, [0., 0.625, 2e7], 3),
    (AWR_O16, 1e-5, [0., 0.625, 2e7], 3),
])
def test_freegas_brute_force(awr, Ein, edges, order):
    from ndpp.freegas_sab import freegas_legendre
    edges = np.array(edges)
    result = freegas_legendre(Ein, awr, KT, edges, order, 1e-7)
    ref = _freegas_reference(Ein, awr, KT, edges, order)
    assert np.allclose(result, ref, rtol=0., atol=1e-7)


def _mc_freegas_histogram(awr, Ein, kT, edges, mus, n, seed=7):
    """Exact-kinematics Monte Carlo of constant cross section, isotropic
    center-of-mass free-gas scattering, tallied by outgoing group and lab
    cosine bin (energies in units where E = v^2)."""
    rng = np.random.default_rng(seed)
    result = np.zeros((len(edges) - 1, len(mus) - 1))
    v_n = np.array([0., 0., np.sqrt(Ein)])
    for _ in range(n // 1_000_000):
        m = 1_000_000
        # Target velocities, weighted by the relative speed (the collision
        # rate for a constant cross section)
        V = rng.normal(0., np.sqrt(kT / (2. * awr)), (m, 3))
        weight = np.linalg.norm(v_n - V, axis=1)
        v_cm = (v_n + awr * V) / (1. + awr)
        speed = np.linalg.norm(v_n - v_cm, axis=1)
        mu_cm = rng.uniform(-1., 1., m)
        phi = rng.uniform(0., 2. * np.pi, m)
        sin = np.sqrt(1. - mu_cm**2)
        omega = np.stack([sin * np.cos(phi), sin * np.sin(phi), mu_cm],
                         axis=1)
        v_out = v_cm + speed[:, None] * omega
        Eout = np.einsum('ij,ij->i', v_out, v_out)
        mu = v_out[:, 2] / np.sqrt(Eout)
        g = np.clip(np.searchsorted(edges, Eout) - 1, 0, len(edges) - 2)
        b = np.clip(np.searchsorted(mus, mu) - 1, 0, len(mus) - 2)
        np.add.at(result, (g, b), weight)
    return result / result.sum()


@pytest.mark.slow
@pytest.mark.parametrize('Ein', [0.05, 1.])
def test_freegas_histogram_monte_carlo(Ein):
    from ndpp.freegas_sab import freegas_histogram
    edges = np.array([0., 0.625, 2e7])
    mus = np.linspace(-1., 1., 9)
    result = freegas_histogram(Ein, AWR_H1, KT, edges, mus, 1e-7)
    ref = _mc_freegas_histogram(AWR_H1, Ein, KT, edges, mus, 10_000_000)
    # Statistical uncertainty of the reference is about 1e-4
    assert np.allclose(result, ref, rtol=0., atol=5e-4)


def test_freegas_histogram_consistent_with_legendre():
    # The bins of the histogram sum to the P0 moment of each group
    from ndpp.freegas_sab import freegas_histogram, freegas_legendre
    edges = np.array([0., 0.1, 0.625, 10., 2e7])
    mus = np.linspace(-1., 1., 21)
    for Ein in (0.01, 0.5, 5.):
        hist = freegas_histogram(Ein, AWR_O16, KT, edges, mus, 1e-9)
        leg = freegas_legendre(Ein, AWR_O16, KT, edges, 0, 1e-9)
        assert np.allclose(hist.sum(axis=1), leg[:, 0], rtol=0., atol=1e-8)


def test_freegas_dispatch():
    # Isotropic CM elastic scattering with the constant cross section kernel
    # uses ndpp.freegas_sab
    from ndpp.freegas_sab import freegas_legendre
    from ndpp.integrators import integrate_twobody_cm_freegas
    from ndpp.ndpp import initialize_quadrature
    from ndpp.twobody_fgk import set_freegas_method
    set_freegas_method(True)
    angle = openmc.data.AngleDistribution(
        [1e-5, 2e7], [openmc.stats.Uniform(-1., 1.)] * 2)
    dist = openmc.data.UncorrelatedAngleEnergy(angle, None)
    xs = openmc.data.Tabulated1D([1e-5, 2e7], [20., 20.])
    edges = np.array([0., 0.625, 2e7])
    mus_grid, wgts = initialize_quadrature(2)
    result = integrate_twobody_cm_freegas(dist, 1., edges, 2, None, AWR_H1,
                                          KT, xs, mus_grid, wgts)
    ref = freegas_legendre(1., AWR_H1, KT, edges, 2, 1e-7)
    assert np.array_equal(result, ref)


def _mc_freegas_anisotropic(awr, Ein, kT, edges, order, b, n, seed=3,
                            histogram=None):
    """Exact-kinematics Monte Carlo of constant cross section free-gas
    scattering with center-of-mass cosine PDF 0.5 (1 + b omega), or the
    histogram PDF given as (bin boundaries, bin probabilities), sampled
    independently of the target velocity as OpenMC does; group Legendre
    moments normalized so the P0 moments sum to one (E = v^2 units)."""
    rng = np.random.default_rng(seed)
    result = np.zeros((len(edges) - 1, order + 1))
    v_n = np.array([0., 0., np.sqrt(Ein)])
    for _ in range(n // 1_000_000):
        m = 1_000_000
        V = rng.normal(0., np.sqrt(kT / (2. * awr)), (m, 3))
        weight = np.linalg.norm(v_n - V, axis=1)
        v_cm = (v_n + awr * V) / (1. + awr)
        rel = v_n - v_cm
        speed = np.linalg.norm(rel, axis=1)
        e_z = rel / speed[:, None]
        xi = rng.uniform(size=m)
        if histogram is None:
            # Center-of-mass cosine by inverting the CDF of 0.5 (1 + b omega)
            omega = (-1. + np.sqrt((1. - b)**2 + 4. * b * xi)) / b
        else:
            # A bin by its probability, then uniformly within it
            bounds, prob = histogram
            k = np.searchsorted(np.cumsum(prob), xi * np.sum(prob))
            k = np.minimum(k, len(prob) - 1)
            omega = rng.uniform(bounds[k], bounds[k + 1])
        phi = rng.uniform(0., 2. * np.pi, m)
        # Orthonormal basis around the relative velocity
        t = np.where(np.abs(e_z[:, :1]) < 0.9, [[1., 0., 0.]], [[0., 1., 0.]])
        e_1 = np.cross(e_z, t)
        e_1 /= np.linalg.norm(e_1, axis=1)[:, None]
        e_2 = np.cross(e_z, e_1)
        sin = np.sqrt(1. - omega**2)
        direction = (omega[:, None] * e_z + (sin * np.cos(phi))[:, None] * e_1
                     + (sin * np.sin(phi))[:, None] * e_2)
        v_out = v_cm + speed[:, None] * direction
        Eout = np.einsum('ij,ij->i', v_out, v_out)
        mu = v_out[:, 2] / np.sqrt(Eout)
        g = np.clip(np.searchsorted(edges, Eout) - 1, 0, len(edges) - 2)
        for l in range(order + 1):
            result[:, l] += np.bincount(g, weight * eval_legendre(l, mu),
                                        minlength=len(edges) - 1)
    return result / result[:, 0].sum()


@pytest.mark.slow
@pytest.mark.parametrize('awr, Ein', [(AWR_H1, 0.1), (AWR_H1, 1000.),
                                      (AWR_O16, 1.)])
def test_freegas_anisotropic_monte_carlo(awr, Ein):
    # A strongly anisotropic center-of-mass distribution, through the
    # integrator's dispatch from tabulated angular data
    from ndpp.integrators import integrate_twobody_cm_freegas
    from ndpp.ndpp import initialize_quadrature
    from ndpp.twobody_fgk import set_freegas_method
    set_freegas_method(True)
    b = 0.6
    table = _tabular([-1., 1.], [0.5 * (1. - b), 0.5 * (1. + b)])
    angle = openmc.data.AngleDistribution([1e-5, 2e7], [table, table])
    dist = openmc.data.UncorrelatedAngleEnergy(angle, None)
    xs = openmc.data.Tabulated1D([1e-5, 2e7], [20., 20.])
    edges = Ein * np.array([0., 0.2, 0.5, 0.8, 0.95, 1., 1.2, 3., 1e3])
    mus_grid, wgts = initialize_quadrature(2)
    result = integrate_twobody_cm_freegas(dist, Ein, edges, 2, None, awr, KT,
                                          xs, mus_grid, wgts)
    result /= result[:, 0].sum()
    ref = _mc_freegas_anisotropic(awr, Ein, KT, edges, 2, b, 10_000_000)
    # Statistical uncertainty of the reference is about 1e-4
    assert np.allclose(result, ref, rtol=0., atol=5e-4)


@pytest.mark.slow
def test_freegas_histogram_cm_monte_carlo():
    # A strongly anisotropic center-of-mass histogram, whose jumps the
    # kernel's integral over the target velocity is split at
    from ndpp.freegas_sab import freegas_legendre
    bounds = np.array([-1., -0.5, 0.2, 0.6, 1.])
    prob = np.array([0.05, 0.15, 0.3, 0.5])
    pdf = np.append(prob / np.diff(bounds), 0.)
    Ein = 0.1
    edges = Ein * np.array([0., 0.2, 0.5, 0.8, 0.95, 1., 1.2, 3., 1e3])
    result = freegas_legendre(Ein, AWR_O16, KT, edges, 2, 1e-8, bounds, pdf,
                              'histogram')
    result /= result[:, 0].sum()
    ref = _mc_freegas_anisotropic(AWR_O16, Ein, KT, edges, 2, None,
                                  10_000_000, histogram=(bounds, prob))
    # Statistical uncertainty of the reference is about 1e-4
    assert np.allclose(result, ref, rtol=0., atol=5e-4)


@pytest.mark.parametrize('interpolation', ['linear-linear', 'histogram'])
def test_freegas_kinked_cm_table_converges(interpolation):
    # A center-of-mass PDF with many kinks (as in the elastic data of heavy
    # nuclides such as Pr-141 at thermal energies) meets the requested
    # tolerance: the result agrees with one at a much tighter tolerance
    from ndpp.freegas_sab import freegas_legendre
    cm_mu = np.linspace(-1., 1., 14)
    wiggle = np.where(np.arange(14) % 2 == 1, 0.004, -0.004)
    wiggle[[0, -1]] = 0.
    cm_pdf = 0.5 * (1. + 0.01 * cm_mu + wiggle)
    edges = np.array([0., 0.625, 1e3, 1e5, 1e6, 2e7])
    for Ein in (1e-3, 0.1):
        args = (Ein, 139.7, KT, edges, 3)
        cm = (cm_mu, cm_pdf, interpolation)
        result = freegas_legendre(*args, 1e-7, *cm)
        ref = freegas_legendre(*args, 1e-10, *cm)
        scale = ref[:, 0].sum()
        assert np.allclose(result / scale, ref / scale, rtol=0., atol=1e-7)


def test_freegas_constant_cm_table_is_isotropic():
    # A constant center-of-mass PDF gives a weight of exactly one
    from ndpp.freegas_sab import freegas_legendre
    edges = np.array([0., 0.1, 0.625, 10., 2e7])
    for Ein in (0.05, 3.):
        iso = freegas_legendre(Ein, AWR_O16, KT, edges, 2, 1e-9)
        tab = freegas_legendre(Ein, AWR_O16, KT, edges, 2, 1e-9,
                               np.array([-1., 0., 1.]),
                               np.array([0.5, 0.5, 0.5]))
        assert np.allclose(tab, iso, rtol=0., atol=1e-12)


def _tar_histogram_reference(Ein, awr, b, edges, mus):
    """Target-at-rest elastic scattering tallied by outgoing group and lab
    cosine bin, integrated over the center-of-mass cosine w."""
    def E(w):
        return Ein * (awr**2 + 2. * awr * w + 1.) / (awr + 1.)**2

    def mu(w):
        return (1. + awr * w) / np.sqrt(awr**2 + 2. * awr * w + 1.)

    # Split w at every group and bin boundary (mu(w) is monotonic for A > 1)
    w = np.linspace(-1., 1., 200001)
    result = np.zeros((len(edges) - 1, len(mus) - 1))
    wm = 0.5 * (w[1:] + w[:-1])
    pdf = 0.5 * (1. + b * wm) * np.diff(w)
    g = np.searchsorted(edges, E(wm)) - 1
    k = np.clip(np.searchsorted(mus, mu(wm)) - 1, 0, len(mus) - 2)
    ok = (g >= 0) & (g < len(edges) - 1)
    np.add.at(result, (g[ok], k[ok]), pdf[ok])
    return result / result.sum()


@pytest.mark.parametrize('awr, Ein, edges', [
    (100., 2., [1., 1.95, 3.]),
    (2., 1., [0., 0.3, 0.8, 1.2, 3.]),
])
@pytest.mark.parametrize('b', [0., 0.6])
def test_twobody_tar_histogram(awr, Ein, edges, b):
    # Each group's center-of-mass cosines are binned by their lab cosines
    edges = np.array(edges)
    mus = np.linspace(-1., 1., 9)
    dist = openmc.data.UncorrelatedAngleEnergy(_angle(b))
    result = integrate_twobody_cm_TAR(dist, Ein, edges, awr, 0., None, mus)
    assert np.all(result >= 0.)
    ref = _tar_histogram_reference(Ein, awr, b, edges, mus)
    # The midpoint-rule reference is accurate to about 1e-6
    assert np.allclose(result / result.sum(), ref, rtol=0., atol=1e-5)


@pytest.mark.parametrize('b', [0., 0.6])
def test_uncorrelated_lab_legendre(b):
    # Lab-frame uncorrelated data with cosine PDF 0.5 (1 + b mu) has Legendre
    # moments [1, b / 3, 0, ...] times each group's probability; the outgoing
    # energy PDF is uniform on [0, 2]
    from ndpp.ndpp import initialize_quadrature
    edges = np.array([0., 0.5, 1.5, 3.])
    eout = _tabular([0., 2.], [0.5, 0.5])
    energy = openmc.data.ContinuousTabular(
        np.array([2]), np.array([2]), np.array([1., 3.]), [eout, eout])
    dist = openmc.data.UncorrelatedAngleEnergy(_angle(b), energy)
    mus_grid, wgts = initialize_quadrature(ORDER)
    result = integrate_generic(dist, 2., edges, 1., ORDER, None, mus_grid,
                               wgts, False)
    prob = np.array([0.25, 0.5, 0.25])
    ref = np.zeros((3, ORDER + 1))
    ref[:, 0] = prob
    ref[:, 1] = prob * b / 3.
    assert np.allclose(result, ref, rtol=0., atol=1e-12)


def test_correlated_top_outgoing_energy():
    # At the top tabulated outgoing energy the nearest angular distribution
    # is the last one; looking up its (non-existent) upper neighbor used to
    # read past the end of the outgoing energy grid
    from ndpp.correlated import Correlated
    eout = _tabular([0., 1., 2.], [0.5, 0.5, 0.5])
    mu = np.array([-1., 1.])
    slopes = [0., 0.3, 0.9]
    adists = [_tabular(mu, 0.5 * (1. + b * mu)) for b in slopes]
    dist = Correlated(adists, eout)
    for m in (-0.5, 0., 0.7):
        assert dist(m, 2.) == pytest.approx(0.5 * 0.5 * (1. + 0.9 * m))
        assert dist(m, 0.9) == pytest.approx(0.5 * 0.5 * (1. + 0.3 * m))


def test_chi_hdf5_round_trip():
    # Each spectrum component is written between its own non-zero bounds,
    # which can be narrower than the rows the sparse matrix stores; a
    # component that is all zeros at some incoming energy writes nothing
    from ndpp.ndpp import _sparsify_chi, _unsparsify_chi
    from ndpp.sparsescatter import SparseScatter, SparseScatters
    num_groups, num_delayed = 6, 2
    shape = (num_groups, 2 + num_delayed)
    rng = np.random.default_rng(7)
    dense = []
    for ei in range(3):
        m = np.zeros(shape)
        m[0:6, 0] = rng.random(6)        # total spans every group
        m[2:4, 1] = rng.random(2)        # prompt is narrower
        if ei != 1:
            m[4:5, 2] = rng.random(1)    # delayed group 1 missing at ei=1
        m[1:3, 3] = rng.random(2)
        dense.append(m)
    data = SparseScatters([SparseScatter(m) for m in dense])
    energy = np.arange(3.)

    bounds = []
    flats = []
    for index in range(2 + num_delayed):
        b, f = _sparsify_chi(energy, data, index)
        bounds.append(b - 1)
        flats.append(f)
    result = _unsparsify_chi(
        bounds[0][:, 0], bounds[0][:, 1], flats[0],
        bounds[1][:, 0], bounds[1][:, 1], flats[1],
        [b[:, 0] for b in bounds[2:]], [b[:, 1] for b in bounds[2:]],
        flats[2:], shape)
    for ei in range(3):
        assert np.array_equal(result[ei, :, :], dense[ei])


def test_unit_base_merges_round_off_points():
    # Mapping grids to [0, 1] can give a shared endpoint as two values an
    # ulp apart; kept, they map back to the same outgoing energy and leave a
    # zero-width interval
    from ndpp.interpolators import _merge_close
    ub_x = np.array([0., 0.5, np.nextafter(1., 0.), 1.])
    assert np.array_equal(_merge_close(ub_x), [0., 0.5, 1.])


def test_kalbach_zero_width_interval():
    # A Kalbach-Mann table whose last interval has zero width (a duplicated
    # last point) must evaluate and integrate to finite values everywhere,
    # including at the top outgoing energy
    from ndpp.kalbach import KM
    x = np.array([0., 1., 2., 2.])
    slope = openmc.data.Tabulated1D(x, [0.5, 0.6, 0.7, 0.7])
    precompound = openmc.data.Tabulated1D(x, [0.1, 0.2, 0.3, 0.3])
    edist = _tabular(x, [0.5, 0.5, 0.5, 0.5])
    km = KM(slope, precompound, edist)
    for Eout in (0., 0.5, 1.5, np.nextafter(2., 0.), 2.):
        for mu in (-1., 0., 1.):
            assert np.isfinite(km(mu, Eout))
    # At the top point, a = 0.7 and r = 0.3
    a, r = 0.7, 0.3
    expected = 0.5 * 0.5 * a / np.sinh(a) * (np.cosh(a * 0.4) +
                                             r * np.sinh(a * 0.4))
    assert km(0.4, 2.) == pytest.approx(expected)


def test_correlated_finely_tabulated_outgoing_energy():
    # With many tabulated outgoing energies in one group (as in thermal
    # S(a,b) tables), each point's angular distribution applies to its half
    # of the neighboring intervals; a fixed-point rule over the group aliases
    # badly here, while the piecewise integration is exact
    from ndpp.correlated import Correlated
    n = 601
    x = np.linspace(0., 1., n)
    eout = _tabular(x, np.ones(n))
    mu_points = np.where(np.arange(n) % 2 == 0, 0.5, -0.5)
    adists = [openmc.stats.Discrete([m], [1.]) for m in mu_points]
    dist = Correlated(adists, eout)
    from ndpp.ndpp import initialize_quadrature
    mus_grid, wgts = initialize_quadrature(1)
    result = dist.integrate_lab_legendre(np.array([0., 0.37, 1.]), 1,
                                         mus_grid, wgts)

    # Reference: point j owns [x_j - h/2, x_j + h/2] within [0, 1]
    h = x[1] - x[0]
    lo = np.clip(x - 0.5 * h, 0., 1.)
    hi = np.clip(x + 0.5 * h, 0., 1.)
    ref = np.zeros((2, 2))
    for g, (a, b) in enumerate([(0., 0.37), (0.37, 1.)]):
        width = np.clip(np.minimum(hi, b) - np.maximum(lo, a), 0., None)
        ref[g] = [width.sum(), (width * mu_points).sum()]
    assert np.allclose(result, ref, rtol=0., atol=1e-13)
