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
from compare import compare
from synthetic import CASES, GROUPS, NTHREADS, ORDER, SCATTER_FORMAT, \
    save_results

REFERENCE_DIR = os.path.join(os.path.dirname(__file__), 'reference')

# Maximum difference relative to the largest reference value, at incoming
# energies both runs evaluate
TOLERANCE = 1.e-8

_FAST = ['thermal_coherent', 'thermal_incoherent']
_SLOW = ['mixed', 'continuum']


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
        # The adaptive grids should mostly coincide
        assert n_common > 0.5 * n_ref, (key, n_common, n_ref, n_new)
        assert diff < TOLERANCE, (key, diff)
