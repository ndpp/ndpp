"""Compare NDPP results on the synthetic cases with golden outputs.

The golden outputs in golden/ were produced by this version of NDPP, whose
kernels are verified against independent references in test_analytic.py
and test_thermal.py; this test guards against unintended changes in the
whole processing chain (adaptive incoming energy grids, the combination of
reactions, thinning, and normalization). Each case is written to an OpenMC
HDF5 file and read back by NDPP, as a user's run reads its data.

To regenerate the golden outputs after an intended change, run this file:

    python tests/test_golden.py

"""
import os
import tempfile

import pytest

import openmc.data
import openmc.mgxs

import ndpp
from compare import compare
from synthetic import CASES, GROUPS, HISTOGRAM_BINS, NTHREADS, ORDER, \
    SCATTER_FORMAT, save_results, write_library

GOLDEN_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                          'golden')

# Formats of the golden outputs, with their order or number of bins
FORMATS = {SCATTER_FORMAT: ORDER, 'histogram': HISTOGRAM_BINS}

# Maximum difference relative to the largest golden value of each dataset.
# The same code gives bit-identical results; this allows for different
# compilers and libraries
TOLERANCE = 1.e-9

_FAST = ['thermal_coherent', 'thermal_incoherent']
_SLOW = ['mixed', 'continuum']


def _run(case, scatter_format, path, compression=None):
    with tempfile.TemporaryDirectory() as tmp:
        write_library(tmp, {case: CASES[case]})
        library = CASES[case]()
        is_neutron = isinstance(library, openmc.data.IncidentNeutron)
        groups = openmc.mgxs.EnergyGroups(GROUPS.copy())
        n = ndpp.Ndpp(case, os.path.join(tmp, f'{case}.h5'), is_neutron,
                      groups, scatter_format, FORMATS[scatter_format],
                      num_threads=NTHREADS)
    n.process()
    save_results(n, path, compression)


@pytest.mark.parametrize('scatter_format', list(FORMATS))
@pytest.mark.parametrize(
    'case', _FAST + [pytest.param(c, marks=pytest.mark.slow) for c in _SLOW])
def test_matches_golden(case, scatter_format, tmp_path):
    result = tmp_path / f'{case}.h5'
    _run(case, scatter_format, result)
    golden = os.path.join(GOLDEN_DIR, f'{case}_{scatter_format}.h5')
    for key, (diff, n_common, n_ref, n_new) in compare(golden,
                                                       result).items():
        # The adaptive grids are the same unless round-off differences move
        # a refinement decision
        assert n_common >= 0.95 * n_ref, (key, n_common, n_ref, n_new)
        assert diff < TOLERANCE, (key, diff)


if __name__ == '__main__':
    os.makedirs(GOLDEN_DIR, exist_ok=True)
    for case in _FAST + _SLOW:
        for scatter_format in FORMATS:
            path = os.path.join(GOLDEN_DIR, f'{case}_{scatter_format}.h5')
            _run(case, scatter_format, path, compression='gzip')
            print('Wrote', path)
