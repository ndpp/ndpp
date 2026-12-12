"""Shared helpers for the NDPP diagnostics."""
from pathlib import Path
import h5py
import numpy as np
from numpy.polynomial import legendre as npleg

DIAG = Path(__file__).resolve().parent
LIB = DIAG.parent / 'ndpp_lib.h5'
with h5py.File(LIB, 'r') as _f:
    EDGES = _f['group structure'][()]
NG = len(EDGES) - 1
ORDER = 5
NA = ORDER + 1


def mpact(b):
    """MPACT group number (1 = fastest) of an EnergyoutFilter bin (0 = lowest)."""
    return NG - b


class Matrix:
    """Python twin of openmc::NdppMatrix (same storage and interpolation)."""

    def __init__(self, grp, energy_name, name, n_angle=NA):
        self.E = grp[energy_name][()]
        gmin = grp[name + '_g_min'][()].astype(int)
        gmax = grp[name + '_g_max'][()].astype(int)
        data = grp[name][()]
        self.rows = []
        off = 0
        for a, b in zip(gmin, gmax):
            if a == 0 and b == 0:
                self.rows.append((0, -1, None))
                continue
            a -= 1; b -= 1
            n = (b - a + 1) * n_angle
            self.rows.append((a, b, data[off:off + n].reshape(b - a + 1, n_angle)))
            off += n
        assert off == len(data), (name, off, len(data))
        self.n_angle = n_angle

    def row(self, j):
        out = np.zeros((NG, self.n_angle))
        a, b, r = self.rows[j]
        if r is not None:
            out[a:b + 1] = r
        return out

    def __call__(self, E, threshold=False):
        """Interpolated [group(0=lowest), angle] matrix at E, as accumulate()."""
        En = self.E
        n = len(En)
        if E <= En[0]:
            if threshold:
                return np.zeros((NG, self.n_angle))
            i, f = 0, 0.0
        elif E >= En[-1]:
            i, f = n - 1, 0.0
        else:
            i = np.searchsorted(En, E, side='right') - 1
            f = (E - En[i]) / (En[i + 1] - En[i])
        out = (1 - f) * self.row(i)
        if f > 0 and i + 1 < n:
            out += f * self.row(i + 1)
        return out, i, f


def legendre_table(mu, order=ORDER):
    """P_0..P_order evaluated at mu, shape (order+1, len(mu))."""
    mu = np.asarray(mu)
    P = np.empty((order + 1, mu.size))
    P[0] = 1.0
    if order >= 1:
        P[1] = mu
    for l in range(2, order + 1):
        P[l] = ((2 * l - 1) * mu * P[l - 1] - (l - 1) * P[l - 2]) / l
    return P


def bin_moments(Eout, mu, weights=None, nbatch=20):
    """Group x Legendre histogram of samples, normalised per sample, with
    standard deviations from nbatch independent batches."""
    Eout = np.asarray(Eout); mu = np.asarray(mu)
    N = Eout.size
    g = np.searchsorted(EDGES, Eout, side='right') - 1
    ok = (g >= 0) & (g < NG)
    P = legendre_table(mu)
    w = np.ones(N) if weights is None else weights
    res = np.zeros((nbatch, NG, NA))
    idx = np.arange(N) % nbatch
    for l in range(NA):
        for k in range(nbatch):
            s = ok & (idx == k)
            res[k, :, l] = np.bincount(g[s], weights=(w * P[l])[s], minlength=NG)[:NG] / s.sum()
    mean = res.mean(0)
    std = res.std(0, ddof=1) / np.sqrt(nbatch)
    return mean, std
