"""Compare NDPP results with the reference pyndpp implementation.

The reference results in reference/ were produced by the pyndpp branch of
nelsonag/openmc with the bug fixes in reference/pyndpp_patches applied (see
reference/README.md), from the synthetic cases in synthetic.py.
"""
import os

import pytest

import openmc.data
import openmc.mgxs

import ndpp
import ndpp.evaluators
from ndpp.sparsescatter import SparseScatter
from compare import compare
from fixedgrid import use_fixed_grid
from synthetic import CASES, GROUPS, NTHREADS, ORDER, SCATTER_FORMAT, \
    save_results

REFERENCE_DIR = os.path.join(os.path.dirname(__file__), 'reference')

# Maximum difference relative to the largest reference value
TOLERANCE = 1.e-8

_FAST = ['thermal_coherent', 'thermal_incoherent']
_SLOW = ['mixed', 'continuum']


@pytest.fixture(autouse=True)
def fixed_grid(monkeypatch):
    # Evaluate on the same fixed incoming energy grid as the reference
    # (see fixedgrid.py); monkeypatch restores the adaptive linearizer
    monkeypatch.setattr(ndpp.evaluators, '_linearizer',
                        ndpp.evaluators._linearizer)
    use_fixed_grid(ndpp.evaluators, SparseScatter)


def _run(case, path):
    library = CASES[case]()
    groups = openmc.mgxs.EnergyGroups(GROUPS.copy())
    is_neutron = isinstance(library, openmc.data.IncidentNeutron)
    n = ndpp.Ndpp(library.name, None, is_neutron, groups, SCATTER_FORMAT,
                  ORDER, num_threads=NTHREADS, library=library)
    n.process()
    save_results(n, path)


@pytest.mark.parametrize(
    'case', _FAST + [pytest.param(c, marks=pytest.mark.slow) for c in _SLOW])
def test_matches_reference(case, tmp_path):
    result = tmp_path / f'{case}.h5'
    _run(case, result)
    summary = compare(os.path.join(REFERENCE_DIR, f'{case}.h5'), result)
    for key, (diff, n_common, n_ref, n_new) in summary.items():
        # Both runs use the same fixed subdivision of their initial grids;
        # those differ by a few points that pyndpp places with np.logspace
        # (which drifts by a few ulps) and this package with np.geomspace
        assert n_common >= 0.95 * n_ref, (key, n_common, n_ref, n_new)
        assert diff < TOLERANCE, (key, diff)
