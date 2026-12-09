"""Tests of the NDPP kernels against independently computed references.

Each distribution is evaluated by the C++ core at single incoming energies
(see kernels.py). The fast tests use deterministic quadrature references
(several were first derived in the Sage worksheets of the legacy Fortran test
suite); the slow tests compare against exact-kinematics Monte Carlo
sampling.

"""

import numpy as np
import pytest
from scipy import integrate, optimize
from scipy.special import eval_legendre

import openmc.data
import openmc.stats

from kernels import evaluate, linear_angle, normalize as _normalize, \
    tabular

ORDER = 5


def _tabular(x, p, interpolation='linear-linear'):
    return tabular(x, p, interpolation)


def _angle(b):
    """Angular distribution 0.5 (1 + b mu) at every incoming energy."""
    return linear_angle(b)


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
    result = evaluate(dist, Ein, edges, awr, order=ORDER)
    ref = _tar_reference(Ein, awr, b, edges, ORDER)
    # For hydrogen the lab-frame density is singular at mu = 0 (E -> 0), which
    # limits the accuracy of the lab-frame quadrature in the lowest group
    atol = 1e-6 if awr > 2. else 2e-5
    assert np.allclose(_normalize(result), ref, rtol=0., atol=atol)


def test_angular_interpolation():
    # Sage worksheet integrate_file6_leg_reference, case 2: isotropic at
    # Ein = 1 and 0.5 (mu + 1) at Ein = 3 give, at Ein = 2, the PDF
    # 0.5 + 0.25 mu, whose Legendre moments are [1, 1/6, 0, ...]; here as
    # lab-frame data with a single outgoing group
    mu = np.array([-1., 1.])
    adist = openmc.data.AngleDistribution(
        np.array([1., 3.]), [_tabular(mu, [0.5, 0.5]),
                             _tabular(mu, [0., 1.])])
    eout = _tabular([0., 2.], [0.5, 0.5])
    energy = openmc.data.ContinuousTabular(
        np.array([2]), np.array([2]), np.array([1., 3.]), [eout, eout])
    dist = openmc.data.UncorrelatedAngleEnergy(adist, energy)
    result = evaluate(dist, 2., [0., 3.], 1., order=ORDER,
                      center_of_mass=False)
    assert np.allclose(result[0], [1., 1. / 6., 0., 0., 0., 0.], atol=1e-14)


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
    result = evaluate(dist, Ein, edges, awr, order=3)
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
    result = evaluate(dist, 2., edges, 1., order=ORDER, center_of_mass=False)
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
    # Isotropic CM elastic scattering below the free-gas cutoff uses
    # ndpp.freegas_sab
    from ndpp.freegas_sab import freegas_legendre
    angle = openmc.data.AngleDistribution(
        [1e-5, 2e7], [openmc.stats.Uniform(-1., 1.)] * 2)
    dist = openmc.data.UncorrelatedAngleEnergy(angle, None)
    edges = np.array([0., 0.625, 2e7])
    result = evaluate(dist, 1., edges, AWR_H1, order=2, kT=KT,
                      freegas_cutoff=1e3)
    ref = freegas_legendre(1., AWR_H1, KT, edges, 2, 1e-7)
    assert np.allclose(result, ref, rtol=1e-14, atol=0.)
    # Above the cutoff the target is at rest, so there is no upscattering
    edges = np.array([0., 0.625, 1.5, 2e7])
    assert evaluate(dist, 1., edges, AWR_H1, order=2, kT=KT,
                    freegas_cutoff=1e3)[2, 0] > 0.
    assert evaluate(dist, 1., edges, AWR_H1, order=2, kT=KT,
                    freegas_cutoff=0.5)[2, 0] == 0.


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
    # A strongly anisotropic center-of-mass distribution, from tabulated
    # angular data
    b = 0.6
    table = _tabular([-1., 1.], [0.5 * (1. - b), 0.5 * (1. + b)])
    angle = openmc.data.AngleDistribution([1e-5, 2e7], [table, table])
    dist = openmc.data.UncorrelatedAngleEnergy(angle, None)
    edges = Ein * np.array([0., 0.2, 0.5, 0.8, 0.95, 1., 1.2, 3., 1e3])
    result = evaluate(dist, Ein, edges, awr, order=2, kT=KT,
                      freegas_cutoff=1e4)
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
    result = evaluate(dist, Ein, edges, awr, mus=mus)
    assert np.all(result >= 0.)
    ref = _tar_histogram_reference(Ein, awr, b, edges, mus)
    # The midpoint-rule reference is accurate to about 1e-6
    assert np.allclose(result / result.sum(), ref, rtol=0., atol=1e-5)


@pytest.mark.parametrize('b', [0., 0.6])
def test_uncorrelated_lab_legendre(b):
    # Lab-frame uncorrelated data with cosine PDF 0.5 (1 + b mu) has Legendre
    # moments [1, b / 3, 0, ...] times each group's probability; the outgoing
    # energy PDF is uniform on [0, 2]
    edges = np.array([0., 0.5, 1.5, 3.])
    eout = _tabular([0., 2.], [0.5, 0.5])
    energy = openmc.data.ContinuousTabular(
        np.array([2]), np.array([2]), np.array([1., 3.]), [eout, eout])
    dist = openmc.data.UncorrelatedAngleEnergy(_angle(b), energy)
    result = evaluate(dist, 2., edges, 1., order=ORDER, center_of_mass=False)
    prob = np.array([0.25, 0.5, 0.25])
    ref = np.zeros((3, ORDER + 1))
    ref[:, 0] = prob
    ref[:, 1] = prob * b / 3.
    assert np.allclose(result, ref, rtol=0., atol=1e-12)


def test_correlated_nearest_cosine_table():
    # Between two tabulated outgoing energies, the cosine distribution of the
    # nearer one applies, as OpenMC samples correlated data (for a uniform
    # outgoing energy PDF, nearest in the CDF is nearest in energy). This
    # also covers the top tabulated outgoing energy, whose (non-existent)
    # upper neighbor used to be read past the end of the grid
    eout = _tabular([0., 1., 2.], [0.5, 0.5, 0.5])
    mu = np.array([-1., 1.])
    slopes = [0., 0.3, 0.9]
    adists = [_tabular(mu, 0.5 * (1. + b * mu)) for b in slopes]
    dist = openmc.data.CorrelatedAngleEnergy(
        np.array([2]), np.array([2]), np.array([1., 3.]), [eout, eout],
        [adists, adists])
    edges = np.array([0., 0.5, 1., 1.5, 2.])
    result = evaluate(dist, 2., edges, 1., order=1, center_of_mass=False)
    ref = np.array([[0.25, 0.25 * b / 3.] for b in (0., 0.3, 0.3, 0.9)])
    assert np.allclose(result, ref, rtol=0., atol=1e-15)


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


def test_kalbach_zero_width_interval():
    # A Kalbach-Mann table whose last interval has zero width (a duplicated
    # last point) must integrate to finite values; the outgoing energy PDF is
    # uniform on [0, 2], so in a heavy target's center-of-mass frame each
    # group's probability is its overlap with [0, 2] divided by 2
    x = np.array([0., 1., 2., 2.])
    slope = openmc.data.Tabulated1D(x, [0.5, 0.6, 0.7, 0.7])
    precompound = openmc.data.Tabulated1D(x, [0.1, 0.2, 0.3, 0.3])
    edist = _tabular(x, [0.5, 0.5, 0.5, 0.5])
    dist = openmc.data.KalbachMann(
        np.array([2]), np.array([2]), np.array([1., 3.]), [edist, edist],
        [precompound, precompound], [slope, slope])
    edges = np.array([0., 0.5, 2.5])
    result = evaluate(dist, 2., edges, 1e9, order=2)
    assert np.all(np.isfinite(result))
    assert np.allclose(result[:, 0], [0.25, 0.75], rtol=0., atol=1e-8)


def test_correlated_finely_tabulated_outgoing_energy():
    # With many tabulated outgoing energies in one group (as in thermal
    # S(a,b) tables), each point's angular distribution applies to its half
    # of the neighboring intervals; a fixed-point rule over the group aliases
    # badly here, while the piecewise integration is exact
    n = 601
    x = np.linspace(0., 1., n)
    eout = _tabular(x, np.ones(n))
    mu_points = np.where(np.arange(n) % 2 == 0, 0.5, -0.5)
    adists = [openmc.stats.Discrete([m], [1.]) for m in mu_points]
    dist = openmc.data.CorrelatedAngleEnergy(
        np.array([2]), np.array([2]), np.array([1., 3.]), [eout, eout],
        [adists, adists])
    result = evaluate(dist, 2., [0., 0.37, 1.], 1., order=1,
                      center_of_mass=False)

    # Reference: point j owns [x_j - h/2, x_j + h/2] within [0, 1]
    h = x[1] - x[0]
    lo = np.clip(x - 0.5 * h, 0., 1.)
    hi = np.clip(x + 0.5 * h, 0., 1.)
    ref = np.zeros((2, 2))
    for g, (a, b) in enumerate([(0., 0.37), (0.37, 1.)]):
        width = np.clip(np.minimum(hi, b) - np.maximum(lo, a), 0., None)
        ref[g] = [width.sum(), (width * mu_points).sum()]
    assert np.allclose(result, ref, rtol=0., atol=1e-13)


def _cm_reference(Ein, awr, energy_pdf, Emax, angle_pdf, edges, order=None,
                  mus=None, breaks=(), angle_breaks=()):
    """Group Legendre moments (order) or lab cosine bins (mus) of a
    center-of-mass distribution with outgoing energy PDF energy_pdf(E') on
    [0, Emax] and cosine PDF angle_pdf(w, E'), by direct integration over E'
    and the center-of-mass cosine w.

    With a = sqrt(Ein) / (A + 1) and t = sqrt(E'), the lab energy is
    E = t^2 + a^2 + 2 a t w, linear in w, so each group's range of w is found
    exactly; the lab cosine is (t w + a) / sqrt(E). The outer integral is
    adaptive (scipy.integrate.quad_vec) in theta, E' = Emax sin^2(theta),
    on panels between the breakpoints of the distribution (breaks) and the
    E' where a group boundary is reached at w = -1 or +1. The inner integral
    uses a 64-point Gauss-Legendre rule on pieces of w split at the kinks of
    the cosine PDF (angle_breaks) and, for cosine bins, at the w where the
    lab cosine crosses a bin boundary, found numerically by bracketing on a
    grid. Normalized so the P0 moments (or all bins) sum to one."""
    a = np.sqrt(Ein) / (awr + 1.)
    x_gl, wt_gl = np.polynomial.legendre.leggauss(64)
    n_groups = len(edges) - 1
    n_values = order + 1 if mus is None else len(mus) - 1
    w_grid = np.linspace(-1., 1., 4001)

    def inner(theta):
        t = np.sqrt(Emax) * np.sin(theta)
        Ep = t * t
        result = np.zeros((n_groups, n_values))
        if Ep <= 0.:
            return result

        def mu(w):
            return (t * w + a) / np.sqrt(Ep + a * a + 2. * a * t * w)

        cuts = list(angle_breaks)
        if mus is not None:
            # The lab cosine is monotonic on either side of its minimum at
            # w = -t / a (for t < a), so bracketing on a grid that includes
            # it finds both crossings of a bin boundary however close
            grid = np.union1d(w_grid, [-t / a]) if t < a else w_grid
            mu_grid = mu(grid)
            for m in mus[1:-1]:
                d = mu_grid - m
                for i in np.nonzero(np.sign(d[:-1]) * np.sign(d[1:]) < 0)[0]:
                    cuts.append(optimize.brentq(
                        lambda w: mu(w) - m, grid[i], grid[i + 1],
                        xtol=1e-15))
        c = 2. * a * t
        f_E = energy_pdf(Ep)
        for g in range(n_groups):
            lo = max(-1., (edges[g] - Ep - a * a) / c)
            hi = min(1., (edges[g + 1] - Ep - a * a) / c)
            if hi <= lo:
                continue
            points = [lo] + sorted(x for x in cuts if lo < x < hi) + [hi]
            for w0, w1 in zip(points[:-1], points[1:]):
                w = 0.5 * (w1 - w0) * x_gl + 0.5 * (w1 + w0)
                f = 0.5 * (w1 - w0) * wt_gl * angle_pdf(w, Ep) * f_E
                if mus is None:
                    for l in range(n_values):
                        result[g, l] += np.sum(f * eval_legendre(l, mu(w)))
                else:
                    k = np.searchsorted(mus, mu(0.5 * (w0 + w1))) - 1
                    result[g, min(max(k, 0), n_values - 1)] += np.sum(f)
        # dE' = 2 Emax sin(theta) cos(theta) dtheta
        return result * Emax * np.sin(2. * theta)

    points = [p for p in breaks if 0. < p < Emax]
    for edge in edges:
        for s in (np.sqrt(edge) - a, np.sqrt(edge) + a):
            if s * s < Emax:
                points.append(s * s)
    if mus is not None:
        # E' where a group boundary is reached at a bin boundary m, and where
        # the minimum lab cosine (for t < a) reaches m > 0
        for m in mus[1:-1]:
            points.append(a * a * (1. - m * m) if m > 0. else 0.)
            for edge in edges:
                points.append(edge + a * a - 2. * a * np.sqrt(edge) * m)
        points = [p for p in points if 0. <= p < Emax]
    thetas = np.arcsin(np.sqrt(np.array(sorted(set(points + [0., Emax])))
                               / Emax))
    result = np.zeros((n_groups, n_values))
    for th0, th1 in zip(thetas[:-1], thetas[1:]):
        if th1 > th0:
            result += integrate.quad_vec(inner, th0, th1, epsabs=1e-15,
                                         epsrel=1e-12)[0]
    return result / (result[:, 0].sum() if mus is None else result.sum())


def _kalbach_mann(ex, ep, slope, precompound):
    """Kalbach-Mann distribution at every incoming energy, with its cosine
    PDF a / (2 sinh a) (cosh(a w) + r sinh(a w)) for the reference"""
    slope = openmc.data.Tabulated1D(ex, slope)
    precompound = openmc.data.Tabulated1D(ex, precompound)
    edist = _tabular(ex, ep)
    dist = openmc.data.KalbachMann(
        np.array([2]), np.array([2]), np.array([1e6, 2e7]), [edist, edist],
        [precompound, precompound], [slope, slope])

    def angle_pdf(w, Ep):
        a, r = slope(Ep), precompound(Ep)
        return a / (2. * np.sinh(a)) * (np.cosh(a * w) + r * np.sinh(a * w))

    return dist, angle_pdf


# Group structures of the center-of-mass tests: one from zero, and one
# finer one from 1e-5 eV
CM_EDGES = [np.array([0., 1e3, 1e5, 1e6, 3e6, 2e7]),
            np.array([1e-5, 1e2, 1e4, 3e5, 1e6, 2e6, 4e6, 8e6, 2e7])]
CM_MUS = np.linspace(-1., 1., 9)


def _cm_angle(order, mus):
    """Angular arguments of evaluate: lab cosine bins mus if given, else
    Legendre moments to order"""
    return {'order': order} if mus is None else {'mus': mus}


def _check_cm(result, ref, histogram):
    """Compare a center-of-mass result with _cm_reference, which is accurate
    to about 1e-12 (5e-11 for the lowest lab energies of light targets,
    where its fixed inner rule meets the rapid change of the lab cosine)."""
    total = result.sum() if histogram else result[:, 0].sum()
    assert np.allclose(result / total, ref, rtol=0., atol=1e-10)


@pytest.mark.parametrize('awr', [55.45, 1.0])
@pytest.mark.parametrize('edges', CM_EDGES)
@pytest.mark.parametrize('histogram', [False, True])
def test_kalbach_mann(awr, edges, histogram):
    # Kalbach-Mann scattering in the center-of-mass frame, with a slope and
    # precompound fraction that vary with the outgoing energy
    ex = np.array([0., 2e6, 6e6, 1e7])
    ep = np.array([0., 3e-7, 1e-7, 0.])
    ep /= np.sum(0.5 * (ep[1:] + ep[:-1]) * np.diff(ex))
    dist, angle_pdf = _kalbach_mann(ex, ep, [0.2, 0.8, 1.5, 2.5],
                                    [0.0, 0.3, 0.6, 0.9])
    Ein, order = 1.4e7, 3
    mus = CM_MUS if histogram else None
    result = evaluate(dist, Ein, edges, awr, **_cm_angle(order, mus))
    ref = _cm_reference(Ein, awr, lambda Ep: np.interp(Ep, ex, ep), ex[-1],
                        angle_pdf, edges, order, mus, breaks=ex[1:-1])
    _check_cm(result, ref, histogram)


@pytest.mark.parametrize('n_particles', [3, 4, 5])
@pytest.mark.parametrize('awr', [8.93, 1.0])
@pytest.mark.parametrize('histogram', [False, True])
def test_nbody(n_particles, awr, histogram):
    # N-body phase space: isotropic in the center-of-mass frame, with
    # outgoing energy PDF proportional to sqrt(E') (Emax - E')^(3n/2 - 4),
    # Emax = (Ap - 1) / Ap (A / (A + 1) Ein + Q) (ENDF-6 File 6, law 6)
    Ein, q_value, total_mass = 1.4e7, -2.2e6, 3.0
    dist = openmc.data.NBodyPhaseSpace(total_mass, n_particles, awr, q_value)
    edges, order = CM_EDGES[1], 2
    mus = CM_MUS if histogram else None
    result = evaluate(dist, Ein, edges, awr, q_value=q_value,
                      **_cm_angle(order, mus))
    Emax = (total_mass - 1.) / total_mass * (awr / (awr + 1.) * Ein +
                                             q_value)
    exponent = 1.5 * n_particles - 4.
    ref = _cm_reference(
        Ein, awr, lambda Ep: np.sqrt(Ep) * (Emax - Ep)**exponent, Emax,
        lambda w, Ep: np.full_like(w, 0.5), edges, order, mus)
    _check_cm(result, ref, histogram)


@pytest.mark.parametrize('awr', [55.45, 2.0, 0.5])
@pytest.mark.parametrize('histogram', [False, True])
def test_cm_uncorrelated(awr, histogram):
    # Center-of-mass uncorrelated data whose cosine PDF has a kink at
    # w = 0.2; with A = 0.5 the lab cosine has a minimum inside the range of
    # w at low outgoing energies, so a bin boundary is crossed twice
    ex, ep = np.array([0., 1e6, 5e6]), np.array([1., 1., 0.])
    ep /= np.sum(0.5 * (ep[1:] + ep[:-1]) * np.diff(ex))
    edist = openmc.data.ContinuousTabular(
        np.array([2]), np.array([2]), np.array([1e-5, 2e7]),
        [_tabular(ex, ep), _tabular(ex, ep)])
    mx, mp = np.array([-1., 0.2, 1.]), np.array([0.2, 0.9, 0.3])
    mp /= np.sum(0.5 * (mp[1:] + mp[:-1]) * np.diff(mx))
    adist = openmc.data.AngleDistribution(
        [1e-5, 2e7], [_tabular(mx, mp), _tabular(mx, mp)])
    dist = openmc.data.UncorrelatedAngleEnergy(adist, edist)
    Ein, edges, order = 1.5e7, CM_EDGES[0], 3
    mus = CM_MUS if histogram else None
    result = evaluate(dist, Ein, edges, awr, **_cm_angle(order, mus))
    ref = _cm_reference(Ein, awr, lambda Ep: np.interp(Ep, ex, ep), ex[-1],
                        lambda w, Ep: np.interp(w, mx, mp), edges, order,
                        mus, breaks=ex[1:-1], angle_breaks=mx[1:-1])
    _check_cm(result, ref, histogram)


@pytest.mark.parametrize('histogram', [False, True])
def test_cm_correlated(histogram):
    # Center-of-mass correlated data: the cosine PDF of the nearest
    # tabulated outgoing energy applies, so it changes halfway between them
    ex = np.array([0., 1e6, 3e6, 4e6])
    ep = np.array([1., 2., 1., 0.])
    ep /= np.sum(0.5 * (ep[1:] + ep[:-1]) * np.diff(ex))
    mx = np.array([-1., -0.5, 1.])
    tables = [np.array([0.5, 0.5, 0.5]), np.array([0.1, 0.3, 0.7]),
              np.array([0.9, 0.2, 0.6]), np.array([0.2, 0.4, 0.5])]
    tables = [p / np.sum(0.5 * (p[1:] + p[:-1]) * np.diff(mx))
              for p in tables]
    adists = [_tabular(mx, p) for p in tables]
    dist = openmc.data.CorrelatedAngleEnergy(
        np.array([2]), np.array([2]), np.array([1e-5, 2e7]),
        [_tabular(ex, ep), _tabular(ex, ep)], [adists, adists])
    awr, Ein, edges, order = 6.0, 7e6, CM_EDGES[1], 3
    mus = CM_MUS if histogram else None

    def angle_pdf(w, Ep):
        i = np.argmin(np.abs(ex - Ep))
        return np.interp(w, mx, tables[i])

    result = evaluate(dist, Ein, edges, awr, **_cm_angle(order, mus))
    mids = 0.5 * (ex[1:] + ex[:-1])
    ref = _cm_reference(Ein, awr, lambda Ep: np.interp(Ep, ex, ep), ex[-1],
                        angle_pdf, edges, order, mus,
                        breaks=np.concatenate((ex[1:-1], mids)),
                        angle_breaks=mx[1:-1])
    _check_cm(result, ref, histogram)


def _constant(value):
    return openmc.data.Tabulated1D([1e-5, 2e7], [value, value])


GENERAL_EVAPORATION_G = openmc.data.Tabulated1D(
    [0., 0.5, 1.5, 3., 6.], [0., 0.6, 0.4, 0.1, 0.])


@pytest.mark.parametrize('edist, pdf', [
    (openmc.data.MaxwellEnergy(_constant(1.3e6), 1e6),
     lambda E: np.sqrt(E) * np.exp(-E / 1.3e6)),
    (openmc.data.Evaporation(_constant(1.0e6), 1e5),
     lambda E: E * np.exp(-E / 1.0e6)),
    (openmc.data.WattEnergy(_constant(0.988e6), _constant(2.249e-6), 0.),
     lambda E: np.exp(-E / 0.988e6) * np.sinh(np.sqrt(2.249e-6 * E))),
    # g tabulated in E' / theta, with theta = 5e5: g reaches past
    # Ein - U = 2e6 and is cut there
    (openmc.data.GeneralEvaporation(_constant(5e5), GENERAL_EVAPORATION_G,
                                    0.),
     lambda E: np.interp(E / 5e5, GENERAL_EVAPORATION_G.x,
                         GENERAL_EVAPORATION_G.y)),
    # ...and with theta = 2e5, g ends below Ein - U
    (openmc.data.GeneralEvaporation(_constant(2e5), GENERAL_EVAPORATION_G,
                                    0.),
     lambda E: np.interp(E / 2e5, GENERAL_EVAPORATION_G.x,
                         GENERAL_EVAPORATION_G.y, right=0.)),
], ids=['maxwell', 'evaporation', 'watt', 'general-evaporation-cut',
        'general-evaporation'])
def test_analytic_spectra(edist, pdf):
    # Isotropic laboratory-frame spectra (ENDF-6 File 5) on 0 <= E' <= Ein - U:
    # each group's P0 moment is its share of the spectrum, and P1 is zero
    Ein = 2e6
    dist = openmc.data.UncorrelatedAngleEnergy(None, edist)
    edges = np.array([0., 1e4, 2e5, 5e5, 8e5, 1.5e6, 2e7])
    result = evaluate(dist, Ein, edges, 1., order=1, center_of_mass=False)
    hi = Ein - edist.u
    ref = np.array([integrate.quad(pdf, min(lo, hi), min(up, hi),
                                   epsabs=0., epsrel=1e-12, limit=200)[0]
                    for lo, up in zip(edges[:-1], edges[1:])])
    ref /= ref.sum()
    # Analytic spectra are tabulated to a relative tolerance of 1e-5
    assert np.allclose(result[:, 0] / result[:, 0].sum(), ref, rtol=0.,
                       atol=2e-5)
    assert np.allclose(result[:, 1], 0., atol=1e-15)


@pytest.mark.parametrize('angle', [
    openmc.stats.Legendre([1., 0.4, 0.15, -0.05]),
    openmc.stats.Mixture([0.3, 0.7], [openmc.stats.Legendre([1., 0.5]),
                                      openmc.stats.Uniform(-1., 1.)]),
], ids=['legendre', 'mixture'])
def test_legendre_angle_tables(angle):
    # Cosine distributions given as Legendre expansions (or mixtures) are
    # tabulated on a fine cosine grid; in the laboratory frame with a uniform
    # outgoing energy PDF on [0, 2], each group's moments are its
    # probability times the expansion coefficients
    if isinstance(angle, openmc.stats.Legendre):
        coef = np.array(angle.coefficients)
    else:
        coef = np.array([1., 0.3 * 0.5, 0., 0.])
    adist = openmc.data.AngleDistribution(np.array([1., 3.]), [angle, angle])
    eout = _tabular([0., 2.], [0.5, 0.5])
    energy = openmc.data.ContinuousTabular(
        np.array([2]), np.array([2]), np.array([1., 3.]), [eout, eout])
    dist = openmc.data.UncorrelatedAngleEnergy(adist, energy)
    result = evaluate(dist, 2., [0., 0.5, 1.5, 3.], 1., order=3,
                      center_of_mass=False)
    prob = np.array([0.25, 0.5, 0.25])
    # The linear tabulation of the PDF is accurate to about 1e-5
    assert np.allclose(result, np.outer(prob, coef[:4]), rtol=0., atol=2e-5)


@pytest.mark.parametrize('Emax', [1.25e6, 1.3e6, 1.7e6, 1.8e6])
def test_unit_base_histogram(Emax):
    # Histogram outgoing energy tables interpolated between incoming
    # energies: a unit-base point mapped back can land an ulp below a
    # tabulated point (here 0.5 MeV for most Emax), which once took the
    # density of the interval below for the whole interval. With identical
    # tables the interpolated table is the same, so each group's
    # probability is exact
    x = np.array([0., 0.5e6, Emax])
    p = np.array([1., 3., 3.]) / (0.5e6 + 3. * (Emax - 0.5e6))
    table = _tabular(x, p, 'histogram')
    energy = openmc.data.ContinuousTabular(
        np.array([2]), np.array([2]), np.array([1e6, 3e6]), [table, table])
    dist = openmc.data.UncorrelatedAngleEnergy(None, energy)
    edges = np.array([0., 0.5e6, 2e7])
    result = evaluate(dist, 2e6, edges, 1., order=0, center_of_mass=False)
    ref = [0.5e6 * p[0], 1. - 0.5e6 * p[0]]
    assert np.allclose(result[:, 0], ref, rtol=0., atol=1e-14)
