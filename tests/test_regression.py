"""Compare NDPP results with the reference pyndpp implementation.

The reference results in reference/ were produced by the pyndpp branch of
nelsonag/openmc with the bug fixes in reference/pyndpp_patches applied (see
reference/README.md), from the synthetic cases in synthetic.py.
"""
import os

import numpy as np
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
# The reference's free-gas elastic data carry two kinds of quadrature error:
# about 1e-8 in anisotropic data (one Gauss-Legendre rule across the kinks of
# the center-of-mass cosine table, where this package integrates between
# them), and up to 2e-5 in the P1 and higher moments far below kT (its
# outgoing energy integration checks convergence on P0 only, where this
# package checks every moment and agrees with brute force to 3e-9). The
# comparison allows for them.
ELASTIC_TOLERANCE = 3.e-8
LOW_ENERGY_ELASTIC_TOLERANCE = 5.e-5
# Incoming energy below which the second allowance applies, in eV
LOW_ENERGY = 1.e-3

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
    reference = os.path.join(REFERENCE_DIR, f'{case}.h5')
    summary = compare(reference, result)
    above = compare(reference, result, emin=LOW_ENERGY)
    for key, (diff, n_common, n_ref, n_new) in summary.items():
        # Both runs use the same fixed subdivision of their initial grids;
        # those differ by a few points that pyndpp places with np.logspace
        # (which drifts by a few ulps) and this package with np.geomspace
        assert n_common >= 0.95 * n_ref, (key, n_common, n_ref, n_new)
        if key.startswith('elastic/'):
            assert diff < LOW_ENERGY_ELASTIC_TOLERANCE, (key, diff)
            assert above[key][0] < ELASTIC_TOLERANCE, (key, above[key][0])
        else:
            assert diff < TOLERANCE, (key, diff)


def _inelastic(library):
    groups = openmc.mgxs.EnergyGroups(GROUPS.copy())
    n = ndpp.Ndpp(library.name, None, True, groups, SCATTER_FORMAT, ORDER,
                  num_threads=0, library=library)
    n._compute_inelastic(0.0253, '294K')
    energy = np.asarray(n.inelastic_energy)
    return (energy, np.array([m.toarray() for m in n.inelastic]),
            np.array([m.toarray() for m in n.nu_inelastic]))


@pytest.mark.slow
def test_inelastic_excludes_multiplicity():
    # The plain inelastic matrix weights each reaction by its cross section
    # only (OpenMC's 'scatter' score), so it must not change when the (n,2n)
    # yield does; with every yield equal to one it equals the nu matrix (to
    # the sparse storage threshold; the old, nu-shaped definition differed
    # by about 0.1)
    from synthetic import T1
    library = CASES['continuum']()
    E2, plain2, nu2 = _inelastic(library)
    library.reactions[16].products[0].yield_ = T1([1e-5, 2e7], [1., 1.])
    E1, plain1, nu1 = _inelastic(library)

    common, i2, i1 = np.intersect1d(E2, E1, return_indices=True)
    above = common > 1.12e7   # (n,2n) open
    assert above.sum() > 5
    scale = np.abs(plain1).max()
    assert np.abs(plain2[i2] - plain1[i1]).max() < 1e-6 * scale
    assert np.abs(nu1 - plain1).max() < 1e-6 * scale
    # ...while the nu matrix does count the second neutron
    assert np.abs(nu2[i2][above] - nu1[i1][above]).max() > 1e-3 * scale


@pytest.mark.slow
def test_delayed_groups_counted_on_partial_fission():
    # As in U-234, U-236 and U-240: the total fission reaction (MT 18) has
    # no neutron products, while the partial reactions carry the delayed
    # groups; the delayed groups must still be counted
    import copy
    from synthetic import T1
    library = CASES['mixed']()
    total = library.reactions[18]
    for lam in (0.0133, 0.0327):
        p = openmc.data.Product('neutron')
        p.emission_mode = 'delayed'
        p.decay_rate = lam
        p.yield_ = T1([1e-5, 2e7], [0.01, 0.012])
        p.distribution = copy.deepcopy(total.products[0].distribution)
        total.products.append(p)
    partial = copy.deepcopy(total)
    partial.mt = 19
    library.reactions[19] = partial
    total.products = [p for p in total.products if p.particle != 'neutron']
    n_delayed = sum(p.emission_mode == 'delayed' for p in partial.products)
    assert n_delayed > 0

    groups = openmc.mgxs.EnergyGroups(GROUPS.copy())
    n = ndpp.Ndpp(library.name, None, True, groups, SCATTER_FORMAT, ORDER,
                  num_threads=0, library=library)
    n._compute_chi(0.0253, '294K')
    assert n.num_delayed_groups == n_delayed
    dense = np.array([m.toarray() for m in n.chi['294K']])
    assert dense.shape[2] == 2 + n_delayed
    # (the first energy is the shared threshold, where nothing is open)
    assert np.all(dense[1:, :, 2:].sum(axis=1) > 0.)
