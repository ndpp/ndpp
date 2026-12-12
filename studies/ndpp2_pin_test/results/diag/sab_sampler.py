"""Python port of OpenMC's IncoherentInelasticAE::sample (secondary_thermal.cpp)
for brute-force reference distributions.

shift=True reproduces OpenMC exactly: nearest tabulated incoming energy E_l,
then outgoing energy translated to E_in (E_out *= 2E_in/E_l - 1 below E_l/2,
else E_out += E_in - E_l). shift=False samples the table at E_l without the
translation, i.e. what a table integrated once at E_l and reused at E_in gives.
"""
import numpy as np
import openmc.data

SAB = '/home/agnelson/xs/endfb71/neutron/c_H_in_H2O.h5'
_cache = {}


def table(T='600K'):
    if T not in _cache:
        t = openmc.data.ThermalScattering.from_hdf5(SAB)
        _cache[T] = (t, t.inelastic.distribution[T], t.inelastic.xs[T])
    return _cache[T]


def nearest_index(energy, E):
    n = len(energy)
    if E < energy[0]:
        return 0, 0.0, 0
    i = np.searchsorted(energy, E, side='right') - 1
    i = min(i, n - 2)
    f = (E - energy[i]) / (energy[i + 1] - energy[i])
    l = i + 1 if f > 0.5 else i
    return i, f, l


def sample(E_in, N, shift=True, seed=1, T='600K', l=None):
    _, d, _ = table(T)
    energy = np.asarray(d.energy)
    if l is None:
        _, _, l = nearest_index(energy, E_in)
    eo = d.energy_out[l]
    e, p, c = np.asarray(eo.x), np.asarray(eo.p), np.asarray(eo.c)
    mus = np.array([m.x for m in d.mu[l]])  # [n_e_out, n_mu]
    n = len(e)
    n_mu = mus.shape[1]
    rng = np.random.default_rng(seed)
    r1 = rng.random(N)
    # j = first index with r1 < c[j+1]; if none, loop ends with j=n-1, c_j=c[n-1]
    j = np.searchsorted(c[1:], r1, side='right')  # number of c[j+1] <= r1
    none = j >= n - 1
    c_j = np.where(none, c[n - 1], c[np.minimum(j, n - 1)])
    c_j1 = np.where(none, c[n - 1], c[np.minimum(j + 1, n - 1)])
    j = np.minimum(j, n - 2)
    E_lj, p_lj = e[j], p[j]
    E_lj1, p_lj1 = e[j + 1], p[j + 1]
    frac = (p_lj1 - p_lj) / (E_lj1 - E_lj)
    with np.errstate(divide='ignore', invalid='ignore'):
        Eq = E_lj + (np.sqrt(np.maximum(0.0, p_lj**2 + 2 * frac * (r1 - c_j))) - p_lj) / frac
        Ec = E_lj + (r1 - c_j) / p_lj
    E_out = np.where(frac == 0.0, Ec, Eq)
    E_l = energy[l]
    if shift:
        E_out = np.where(E_out < 0.5 * E_l, E_out * (2.0 * E_in / E_l - 1.0),
                         E_out + E_in - E_l)
    with np.errstate(divide='ignore', invalid='ignore'):
        f = (r1 - c_j) / (c_j1 - c_j)
    k = (rng.random(N) * n_mu).astype(int)
    mu = mus[j, k] + f * (mus[j + 1, k] - mus[j, k])
    km = np.maximum(k - 1, 0); kp = np.minimum(k + 1, n_mu - 1)
    mu_left = np.where(k == 0, -1.0 - (mu + 1.0), mus[j, km] + f * (mus[j + 1, km] - mus[j, km]))
    mu_right = np.where(k == n_mu - 1, 1.0 + (1.0 - mu), mus[j, kp] + f * (mus[j + 1, kp] - mus[j, kp]))
    mu = mu + np.minimum(mu - mu_left, mu_right - mu) * (rng.random(N) - 0.5)
    return E_out, mu, l, E_l
