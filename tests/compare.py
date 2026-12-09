"""Helpers for comparing NDPP results stored by synthetic.save_results."""
import h5py
import numpy as np


def _shared(Ea, Eb, rtol=1.e-9):
    """Indices of incoming energies present in both sorted grids, allowing
    for round-off differences in how the grids were generated."""
    j = np.clip(np.searchsorted(Eb, Ea), 1, len(Eb) - 1)
    j = np.where(np.abs(Eb[j - 1] - Ea) < np.abs(Eb[j] - Ea), j - 1, j)
    match = np.abs(Eb[j] - Ea) <= rtol * np.abs(Ea)
    ia = np.nonzero(match)[0]
    return Ea[ia], ia, j[ia]


def _datasets(f):
    out = []
    f.visititems(lambda k, v: out.append(k) if isinstance(v, h5py.Dataset)
                 and k.endswith('data') else None)
    return sorted(out)


def _energy_key(key):
    if key.startswith('nu_inelastic'):
        return 'inelastic/energy'
    return key.rsplit('/', 1)[0] + '/energy'


def compare(reference, result, emin=0.):
    """Compare two result files.

    Both runs build their incoming energy grids adaptively, so the grids are
    not identical. Results are compared at the incoming energies the grids
    share, relative to the largest reference value of each dataset.

    Parameters
    ----------
    reference, result : str
        Paths of the files written by synthetic.save_results
    emin : float, optional
        Only incoming energies at or above this, in eV, are compared

    Returns
    -------
    dict
        Maps each dataset name to (maximum relative difference, number of
        shared incoming energies, reference grid size, result grid size)

    """
    out = {}
    with h5py.File(reference, 'r') as a, h5py.File(result, 'r') as b:
        keys = _datasets(a)
        assert keys == _datasets(b), (keys, _datasets(b))
        for key in keys:
            Ea = a[_energy_key(key)][()]
            Eb = b[_energy_key(key)][()]
            x, y = a[key][()], b[key][()]
            common, ia, ib = _shared(Ea, Eb)
            keep = common >= emin
            common, ia, ib = common[keep], ia[keep], ib[keep]
            scale = max(np.abs(x).max(), np.finfo(float).tiny)
            diff = np.abs(x[ia] - y[ib]).max() / scale if len(common) else \
                np.inf
            out[key] = (diff, len(common), len(Ea), len(Eb))
    return out
