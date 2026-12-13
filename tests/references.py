"""Independent reference solutions for the NDPP tests.

Each function here computes, from the definition of a distribution law,
the group-wise Legendre moments or lab cosine bins that NDPP should
produce. None of them uses NDPP code: they integrate the physics directly
with SciPy's adaptive quadrature (or sum discrete points exactly), in
variables chosen so that the integrands are smooth (the center-of-mass
cosine for two-body kinematics, the outgoing energy and center-of-mass
cosine for continuum data). NDPP instead uses fixed-order Gauss rules on
tabulated intervals, closed-form integrals and adaptive incoming energy
grids, so agreement between the two is a check of the method, not of a
shared implementation.

Unless stated otherwise the results are indexed by [group, order] (Legendre
moments P0..P_order) or [group, bin] (lab cosine bins mus), and are
normalized so that the P0 moments (or all bins) sum to one, as NDPP
normalizes each reaction before weighting it by its cross section.

"""

import numpy as np
from scipy import integrate, optimize
from scipy.special import eval_legendre


def _n_values(order, mus):
    return order + 1 if mus is None else len(mus) - 1


def _normalized(result, mus):
    total = result[:, 0].sum() if mus is None else result.sum()
    return result / total if total > 0. else result


def angular(pdf, order=None, mus=None, breaks=()):
    """Legendre moments or cosine bin probabilities of a cosine PDF on
    [-1, 1].

    Parameters
    ----------
    pdf : callable
        Cosine PDF
    order : int, optional
        Legendre order; give this or mus
    mus : numpy.ndarray, optional
        Cosine bin boundaries
    breaks : Iterable of float, optional
        Cosines where the PDF has a kink

    Returns
    -------
    numpy.ndarray
        Moments or bin probabilities

    """
    pts = sorted(b for b in breaks if -1. < b < 1.)
    if mus is None:
        return np.array([integrate.quad(
            lambda m: pdf(m) * eval_legendre(l, m), -1., 1., points=pts or None,
            epsabs=1e-15, epsrel=1e-13, limit=200)[0]
            for l in range(order + 1)])
    result = np.zeros(len(mus) - 1)
    for k, (lo, hi) in enumerate(zip(mus[:-1], mus[1:])):
        inner = [b for b in pts if lo < b < hi]
        result[k] = integrate.quad(pdf, lo, hi, points=inner or None,
                                   epsabs=1e-15, epsrel=1e-13)[0]
    return result


def discrete(cosines, weights, order=None, mus=None):
    """Legendre moments or cosine bin sums of discrete cosines, each with
    its weight. A cosine on a bin boundary counts in the bin above it (the
    top boundary, 1, in the last bin)."""
    cosines = np.asarray(cosines, float)
    weights = np.broadcast_to(np.asarray(weights, float), cosines.shape)
    if mus is None:
        return np.array([np.sum(weights * eval_legendre(l, cosines))
                         for l in range(order + 1)])
    k = np.clip(np.searchsorted(mus, cosines, side='right') - 1, 0,
                len(mus) - 2)
    return np.bincount(k, weights, minlength=len(mus) - 1)


def smear_widths(cosines):
    """Widths over which OpenMC smears each of a set of equiprobable sorted
    discrete thermal cosines (IncoherentElasticAEDiscrete and
    IncoherentInelasticAE): the smaller of the distances to its neighbors,
    with -1 - (mu_0 + 1) and 1 + (1 - mu_last) standing in for the missing
    neighbors of the first and last cosines"""
    mu = np.asarray(cosines, float)
    left = np.diff(np.concatenate(([-2. - mu[0]], mu)))
    right = np.diff(np.concatenate((mu, [2. - mu[-1]])))
    return np.minimum(left, right)


def smeared(cosines, weights, order=None, mus=None):
    """Legendre moments or cosine bin sums of equiprobable discrete cosines
    each smeared uniformly over [mu - h/2, mu + h/2] (smear_widths), with
    the given weights; integrals of the Legendre polynomials in closed
    form"""
    mu = np.asarray(cosines, float)
    w = np.broadcast_to(np.asarray(weights, float), mu.shape)
    h = smear_widths(mu)
    a, b = mu - 0.5 * h, mu + 0.5 * h
    if mus is None:
        out = np.zeros(order + 1)
        for n in range(order + 1):
            c = np.zeros(n + 1)
            c[n] = 1.
            P = np.polynomial.legendre.legint(c)
            values = np.where(
                h > 0., (np.polynomial.legendre.legval(b, P) -
                         np.polynomial.legendre.legval(a, P)) /
                np.where(h > 0., h, 1.), eval_legendre(n, mu))
            out[n] = np.sum(w * values)
        return out
    mus = np.asarray(mus, float)
    overlap = np.clip(np.minimum(b[:, None], mus[None, 1:]) -
                      np.maximum(a[:, None], mus[None, :-1]), 0., None)
    return np.sum(w[:, None] * overlap / h[:, None], axis=0)


def thermal_continuous(ex, ep, cosines, edges, order=None, mus=None):
    """Continuous S(a,b) inelastic data at one tabulated incoming energy, as
    OpenMC samples it (IncoherentInelasticAE): an outgoing energy from the
    linear-linear density (ex, ep), with f its fraction of the probability
    of its interval [ex_j, ex_j+1]; then one of the equiprobable cosines,
    interpolated between those of ex_j and ex_j+1 (cosines[j], cosines[j +
    1]) with f, and smeared (smeared). Each group is integrated over f with
    SciPy's adaptive quad_vec. Outgoing energies are those of the table
    (callers shift the group edges instead)."""
    ex, ep = np.asarray(ex, float), np.asarray(ep, float)
    n_values = order + 1 if mus is None else len(mus) - 1
    result = np.zeros((len(edges) - 1, n_values))
    for j in range(len(ex) - 1):
        x0, x1, p0, p1 = ex[j], ex[j + 1], ep[j], ep[j + 1]
        dc = 0.5 * (p0 + p1) * (x1 - x0)
        if dc <= 0.:
            continue
        slope = (p1 - p0) / (x1 - x0)
        lo_mu = np.asarray(cosines[j], float)
        hi_mu = np.asarray(cosines[j + 1], float)
        n = len(lo_mu)

        def integrand(f):
            return smeared((1. - f) * lo_mu + f * hi_mu, 1. / n, order, mus)

        def frac(E):
            t = E - x0
            return (p0 * t + 0.5 * slope * t * t) / dc

        for g in range(len(edges) - 1):
            a, b = max(edges[g], x0), min(edges[g + 1], x1)
            if b <= a:
                continue
            value, _ = integrate.quad_vec(integrand, frac(a), frac(b),
                                          epsabs=1e-14, epsrel=1e-12,
                                          limit=5000)
            result[g] += dc * value
    return result


def group_of(E, edges):
    """Index of the group holding energy E"""
    return int(np.clip(np.searchsorted(edges, E, side='right') - 1, 0,
                       len(edges) - 2))


def twobody(Ein, awr, q_value, angle_pdf, edges, order=None, mus=None,
            angle_breaks=()):
    """Two-body scattering on a target at rest (elastic, q_value = 0, or a
    discrete level, q_value < 0), integrated over the center-of-mass cosine
    w with exact kinematics.

    With R = sqrt(1 + (A + 1) Q / (A Ein)) and s = A R, the outgoing energy
    and lab cosine are

        E(w) = Ein (s^2 + 2 s w + 1) / (A + 1)^2,
        mu(w) = (1 + s w) / sqrt(s^2 + 2 s w + 1).

    E is linear in w, so each group's range of w is exact; mu is monotonic
    in w except, for s < 1, at its minimum w = -s, which is used to bracket
    the w where mu crosses a bin boundary.

    Parameters
    ----------
    Ein : float
        Incoming energy in eV
    awr : float
        Atomic weight ratio of the target
    q_value : float
        Reaction Q-value in eV (zero or negative)
    angle_pdf : callable
        Center-of-mass cosine PDF
    edges : numpy.ndarray
        Outgoing group edges in eV
    order : int, optional
        Legendre order; give this or mus
    mus : numpy.ndarray, optional
        Lab cosine bin boundaries
    angle_breaks : Iterable of float, optional
        Center-of-mass cosines where angle_pdf has a kink

    Returns
    -------
    numpy.ndarray
        Normalized results by [group, order or bin]

    """
    n_groups = len(edges) - 1
    result = np.zeros((n_groups, _n_values(order, mus)))
    R2 = 1. + (awr + 1.) * q_value / (awr * Ein)
    if R2 < 0.:
        return result
    s = awr * np.sqrt(R2)

    def E(w):
        return Ein * (s * s + 2. * s * w + 1.) / (awr + 1.)**2

    def mu(w):
        return (1. + s * w) / np.sqrt(s * s + 2. * s * w + 1.)

    def w_of_E(Eo):
        return (Eo * (awr + 1.)**2 / Ein - s * s - 1.) / (2. * s)

    cuts = [b for b in angle_breaks]
    if mus is not None:
        grid = np.linspace(-1., 1., 2001)
        if s < 1.:
            grid = np.union1d(grid, [-s])
        mu_grid = mu(grid)
        for m in mus[1:-1]:
            d = mu_grid - m
            for i in np.nonzero(np.sign(d[:-1]) * np.sign(d[1:]) < 0)[0]:
                cuts.append(optimize.brentq(lambda w: mu(w) - m, grid[i],
                                            grid[i + 1], xtol=1e-15))
    for g in range(n_groups):
        lo = max(-1., w_of_E(edges[g]))
        hi = min(1., w_of_E(edges[g + 1]))
        if hi <= lo:
            continue
        points = [lo] + sorted(c for c in cuts if lo < c < hi) + [hi]
        for w0, w1 in zip(points[:-1], points[1:]):
            if mus is None:
                for l in range(result.shape[1]):
                    result[g, l] += integrate.quad(
                        lambda w: angle_pdf(w) * eval_legendre(l, mu(w)),
                        w0, w1, epsabs=1e-15, epsrel=1e-13)[0]
            else:
                k = np.clip(np.searchsorted(mus, mu(0.5 * (w0 + w1))) - 1,
                            0, len(mus) - 2)
                result[g, k] += integrate.quad(angle_pdf, w0, w1,
                                               epsabs=1e-15, epsrel=1e-13)[0]
    return _normalized(result, mus)


def freegas(Ein, awr, kT, edges, order):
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


def center_of_mass(Ein, awr, energy_pdf, Emax, angle_pdf, edges, order=None,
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


def _energy_integrals(energy_pdf, edges, lo, hi, breaks=()):
    """Integrals of energy_pdf over each group, within [lo, hi]"""
    result = np.zeros(len(edges) - 1)
    for g in range(len(edges) - 1):
        a, b = max(lo, edges[g]), min(hi, edges[g + 1])
        if b <= a:
            continue
        pts = [p for p in breaks if a < p < b]
        result[g] = integrate.quad(energy_pdf, a, b, points=pts or None,
                                   epsabs=0., epsrel=1e-13, limit=400)[0]
    return result


def lab_uncorrelated(energy_pdf, Emax, angle_pdf, edges, order=None,
                     mus=None, energy_breaks=(), angle_breaks=()):
    """Uncorrelated outgoing energy and cosine distributions in the
    laboratory frame: the product of the group integrals of the energy PDF
    on [0, Emax] and the angular integrals of the cosine PDF."""
    eg = _energy_integrals(energy_pdf, edges, 0., Emax, energy_breaks)
    ang = angular(angle_pdf, order, mus, angle_breaks)
    return _normalized(np.outer(eg, ang), mus)


def spectrum(energy_pdf, Emax, edges, breaks=()):
    """Group probabilities of an isotropic laboratory spectrum on
    [0, Emax], normalized to sum to one"""
    eg = _energy_integrals(energy_pdf, edges, 0., Emax, breaks)
    return eg / eg.sum()


def cdf_midpoints(ex, ep):
    """Outgoing energy in each interval of linear-linear data (ex, ep) below
    which half of the interval's probability lies (found by bisection):
    where OpenMC switches from the cosine distribution of the interval's
    lower point to that of its upper point (the one nearer in the CDF)"""
    mids = []
    for j in range(len(ex) - 1):
        x0, x1, p0, p1 = ex[j], ex[j + 1], ep[j], ep[j + 1]

        def below(x):
            return 0.5 * (2. * p0 + (p1 - p0) * (x - x0) / (x1 - x0)) * \
                (x - x0)
        half = 0.5 * below(x1)
        mids.append(optimize.brentq(lambda x: below(x) - half, x0, x1,
                                    xtol=1e-14 * x1) if half > 0.
                    else 0.5 * (x0 + x1))
    return np.array(mids)


def lab_correlated(ex, ep, angle_values, edges, histogram=False):
    """Correlated angle-energy data in the laboratory frame with a linear-
    linear outgoing energy table (ex, ep): between two tabulated outgoing
    energies, the cosine distribution of the one nearer in the CDF applies
    (cdf_midpoints; as OpenMC samples these data).

    Parameters
    ----------
    ex, ep : numpy.ndarray
        Outgoing energies in eV and their PDF values
    angle_values : list of numpy.ndarray
        Moments or bin probabilities of the cosine distribution at each
        outgoing energy (see :func:`angular` and :func:`discrete`)
    edges : numpy.ndarray
        Outgoing group edges in eV
    histogram : bool, optional
        Whether angle_values are bin probabilities rather than moments

    Returns
    -------
    numpy.ndarray
        Normalized results by [group, order or bin]

    """
    def pdf(E):
        return np.interp(E, ex, ep)

    result = np.zeros((len(edges) - 1, len(angle_values[0])))
    mids = cdf_midpoints(ex, ep)
    for j in range(len(ex) - 1):
        mid = mids[j]
        for lo, hi, vals in ((ex[j], mid, angle_values[j]),
                             (mid, ex[j + 1], angle_values[j + 1])):
            result += np.outer(_energy_integrals(pdf, edges, lo, hi), vals)
    return result / (result.sum() if histogram else result[:, 0].sum())
