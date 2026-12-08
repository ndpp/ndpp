"""Generate reference NDPP results with the pyndpp branch of nelsonag/openmc.

This script runs under the 2018 environment described in README.md, not under
the current NDPP package. Usage:

    PYTHONPATH=/path/to/pyndpp-openmc python generate_reference.py [case ...]

Results are written next to this file as <case>.h5.
"""
import os
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

import openmc.data  # noqa: E402
import openmc.data.data  # noqa: E402
import openmc.mgxs  # noqa: E402
import openmc.ndpp as ndpp  # noqa: E402  (the pyndpp implementation)
import openmc.ndpp.ndpp  # noqa: E402

# Current OpenMC uses the CODATA 2018 Boltzmann constant; the 2018 code used
# CODATA 2014. Use the current value so the temperature-dependent results
# (free-gas cutoff and kernel) are comparable.
K_BOLTZMANN = 8.617333262e-5
openmc.data.K_BOLTZMANN = K_BOLTZMANN
openmc.data.data.K_BOLTZMANN = K_BOLTZMANN
openmc.ndpp.ndpp.K_BOLTZMANN = K_BOLTZMANN

import openmc.ndpp.evaluators  # noqa: E402
import openmc.ndpp.sparsescatter  # noqa: E402
from fixedgrid import use_fixed_grid  # noqa: E402
from synthetic import (CASES, GROUPS, NTHREADS, ORDER,  # noqa: E402
                       SCATTER_FORMAT, save_results)

# Evaluate on fixed incoming energy grids (see fixedgrid.py)
use_fixed_grid(openmc.ndpp.evaluators,
               openmc.ndpp.sparsescatter.SparseScatter)


def generate(case):
    library = CASES[case]()
    with tempfile.TemporaryDirectory() as tmp:
        # pyndpp only reads libraries from HDF5 files
        lib_path = os.path.join(tmp, 'library.h5')
        library.export_to_hdf5(lib_path, 'w')
        is_neutron = isinstance(library, openmc.data.IncidentNeutron)
        groups = openmc.mgxs.EnergyGroups(GROUPS.copy())
        start = time.time()
        n = ndpp.Ndpp(library.name, lib_path, is_neutron, groups,
                      SCATTER_FORMAT, ORDER, num_threads=NTHREADS)
        n.process()
        print(f'{case}: {time.time() - start:.1f} s')
    save_results(n, os.path.join(HERE, f'{case}.h5'))


if __name__ == '__main__':
    for case in (sys.argv[1:] or sorted(CASES)):
        generate(case)
