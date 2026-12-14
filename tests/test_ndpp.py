"""Tests of the Ndpp driver: option checks, unsupported data, and the
definitions of the inelastic and fission results."""
import copy

import numpy as np
import pytest

import openmc.data
import openmc.mgxs
import openmc.stats

import ndpp
from ndpp.tables import UnsupportedDataError, reaction_table
from kernels import reaction, tabular
from synthetic import CASES, GROUPS, ORDER, SCATTER_FORMAT, T1


def _ndpp(library, scatter_format=SCATTER_FORMAT, order=ORDER):
    groups = openmc.mgxs.EnergyGroups(GROUPS.copy())
    return ndpp.Ndpp(library.name, None,
                     isinstance(library, openmc.data.IncidentNeutron),
                     groups, scatter_format, order, num_threads=2,
                     library=library)


@pytest.mark.parametrize('scatter_format, order', [
    ('legendre', 11), ('legendre', -1), ('histogram', 0),
    ('histogram', 33)])
def test_order_limits(scatter_format, order):
    # At most P10, and between 1 and 32 cosine bins (the free-gas kernel
    # carries the moments or bins on the stack)
    with pytest.raises(ValueError):
        _ndpp(CASES['thermal_coherent'](), scatter_format, order)


def test_order_at_limits():
    _ndpp(CASES['thermal_coherent'](), 'legendre', 10)
    _ndpp(CASES['thermal_coherent'](), 'histogram', 32)


def _uniform_energy():
    eout = tabular([0., 2e6], [5e-7, 5e-7])
    return openmc.data.ContinuousTabular(
        np.array([2]), np.array([2]), np.array([1e5, 2e7]), [eout, eout])


def _discrete_line_energy():
    # An outgoing energy distribution with a discrete line, as openmc.data
    # stores it: a mixture of a discrete and a tabular part
    line = openmc.stats.Mixture(
        [0.3, 0.7], [openmc.stats.Discrete([1e6], [1.]),
                     tabular([0., 2e6], [5e-7, 5e-7])])
    return openmc.data.ContinuousTabular(
        np.array([2]), np.array([2]), np.array([1e5, 2e7]), [line, line])


@pytest.mark.parametrize('dist, center_of_mass, message', [
    (openmc.data.UncorrelatedAngleEnergy(None, _discrete_line_energy()),
     False, 'outgoing energy distributions of type Mixture'),
    (openmc.data.KalbachMann(
        np.array([2]), np.array([2]), np.array([1e5, 2e7]),
        [tabular([0., 2e6], [5e-7, 5e-7])] * 2,
        [T1([0., 2e6], [0.1, 0.1])] * 2, [T1([0., 2e6], [1., 1.])] * 2),
     False, 'Kalbach-Mann data in the laboratory frame'),
    (openmc.data.CorrelatedAngleEnergy(
        np.array([2]), np.array([2]), np.array([1e5, 2e7]),
        [tabular([0., 2e6], [5e-7, 5e-7])] * 2,
        [[openmc.stats.Discrete([0.5], [1.])] * 2] * 2),
     True, 'discrete cosines in the center-of-mass frame'),
])
def test_unsupported_data(dist, center_of_mass, message):
    # Data the C++ core cannot represent raises a clear error up front
    rxn = reaction(dist, center_of_mass, q_value=-1e5, mt=91)
    xs = openmc.data.Tabulated1D([1e5, 2e7], [1., 1.])
    with pytest.raises(UnsupportedDataError, match=message):
        reaction_table(rxn, rxn.products[0], xs, 10.)


def test_unsupported_data_names_library():
    # ...and Ndpp names the library it came from
    library = CASES['mixed']()
    rxn = library.reactions[16]
    rxn.products[0].distribution = [
        openmc.data.UncorrelatedAngleEnergy(None, _discrete_line_energy())]
    n = _ndpp(library)
    with pytest.raises(UnsupportedDataError, match='Mixture'):
        n._compute_inelastic(0.0253, '294K')


def test_free_gas_cosine_tables_checked():
    # The free-gas kernel needs histogram or linear-linear cosine tables on
    # [-1, 1]
    library = CASES['mixed']()
    elastic = library.reactions[2].products[0]
    mu = [tabular([-1., 1.], [0.5, 0.5], 'log-linear')] * 2
    elastic.distribution = [openmc.data.UncorrelatedAngleEnergy(
        openmc.data.AngleDistribution(np.array([1e-5, 2e7]), mu))]
    n = _ndpp(library)
    # As Ndpp.process does, from a nonzero lowest group boundary
    n.group_structure.group_edges[0] = 1e-5
    with pytest.raises(UnsupportedDataError, match='free-gas'):
        n._compute_elastic(0.0253, '294K')


def _inelastic(library):
    n = _ndpp(library)
    n._compute_inelastic(0.0253, '294K')
    energy = np.asarray(n.inelastic_energy)
    return (energy, np.array([m.toarray() for m in n.inelastic]),
            np.array([m.toarray() for m in n.nu_inelastic]))


@pytest.mark.slow
def test_inelastic_excludes_multiplicity():
    # The plain inelastic matrix weights each reaction by its cross section
    # only (OpenMC's 'scatter' score), so it must not change when the (n,2n)
    # yield does; with every yield equal to one it equals the nu matrix (to
    # the sparse storage threshold)
    library = CASES['continuum']()
    E2, plain2, nu2 = _inelastic(library)
    library.reactions[16].products[0].yield_ = T1([1e-5, 2e7], [1., 1.])
    E1, plain1, nu1 = _inelastic(library)

    common, i2, i1 = np.intersect1d(E2, E1, return_indices=True)
    above = common > 1.12e7   # (n,2n) open
    assert above.sum() >= 3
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

    n = _ndpp(library)
    n._compute_chi(0.0253, '294K')
    assert n.num_delayed_groups == n_delayed
    dense = np.array([m.toarray() for m in n.chi['294K']])
    assert dense.shape[2] == 2 + n_delayed
    # (the first energy is the shared threshold, where nothing is open)
    assert np.all(dense[1:, :, 2:].sum(axis=1) > 0.)


def test_nu_inelastic_hdf5_round_trip(tmp_path):
    # nu_inelastic can have non-zero outgoing groups that the plain
    # inelastic matrix lacks (or the reverse), so it is written with bounds
    # of its own and must read back unchanged
    import h5py
    from ndpp.sparsescatter import SparseScatter, SparseScatters
    n = _ndpp(CASES['continuum']())
    shape = (n.num_groups, n.num_angle)
    rng = np.random.default_rng(3)
    plain, nu = [], []
    for ei in range(3):
        m = np.zeros(shape)
        m[1:3, :] = rng.random((2, shape[1]))
        plain.append(m)
        m = np.zeros(shape)
        m[0:shape[0] - ei, :] = rng.random((shape[0] - ei, shape[1]))
        nu.append(m)
    n.inelastic_energy = np.array([1e6, 1e7, 2e7])
    n.inelastic = SparseScatters([SparseScatter(m) for m in plain])
    n.nu_inelastic = SparseScatters([SparseScatter(m) for m in nu])
    path = tmp_path / 'ndpp.h5'
    with h5py.File(path, 'w') as f:
        n.to_hdf5(f)
    m = _ndpp(CASES['continuum']())
    with h5py.File(path, 'r') as f:
        m.from_hdf5(f[n.name])
    for ei in range(3):
        assert np.array_equal(m.inelastic[ei].toarray(), plain[ei])
        assert np.array_equal(m.nu_inelastic[ei].toarray(), nu[ei])


def test_chi_hdf5_round_trip(tmp_path):
    # Each fission spectrum is written with bounds named '<x>_chi_g_min' and
    # '<x>_chi_g_max' and must read back unchanged
    import h5py
    from ndpp.sparsescatter import SparseScatter, SparseScatters
    n = _ndpp(CASES['mixed']())
    n.fissionable = True
    n._compute_chi(0.0253, '294K')
    # to_hdf5 writes the spectra in the temperature group of the elastic data
    n.elastic_energy['294K'] = np.array([1., 2.])
    n.elastic['294K'] = SparseScatters(
        [SparseScatter(np.zeros((n.num_groups, n.num_angle)))] * 2)
    path = tmp_path / 'ndpp.h5'
    with h5py.File(path, 'w') as f:
        n.to_hdf5(f)
    with h5py.File(path, 'r') as f:
        names = set(f[n.name]['294K'])
        assert {'total_chi_g_min', 'total_chi_g_max', 'prompt_chi_g_min',
                'prompt_chi_g_max'} <= names
        assert not any('__' in name for name in names)
        m = _ndpp(CASES['mixed']())
        m.from_hdf5(f[n.name])
    assert np.array_equal(m.chi_energy['294K'], n.chi_energy['294K'])
    for a, b in zip(m.chi['294K'], n.chi['294K']):
        assert np.array_equal(a.toarray(), b.toarray())


def _interpolate_rows(energy, data, at):
    # Linear interpolation of the rows of data on energy at the energies at,
    # taking the upper side at a repeated energy
    i = np.clip(np.searchsorted(energy, at, side='right') - 1, 0,
                len(energy) - 2)
    f = (at - energy[i]) / (energy[i + 1] - energy[i])
    f = f.reshape((-1,) + (1,) * (data.ndim - 1))
    return (1. - f) * data[i] + f * data[i + 1]


@pytest.mark.slow
@pytest.mark.parametrize('case', ['mixed', 'continuum'])
def test_grid_meets_tolerance_relative_to_row(case):
    # Every table stored at the default tolerance reproduces a much finer
    # calculation to about the tolerance times the total of the row (summed
    # P0 moments), the bound that the refinement and the thinning both use.
    # They guarantee it at the points computed; between those, the
    # refinement tests only midpoints, so allow half the tolerance more
    library = CASES[case]()
    tables = {}
    for tolerance in (1e-3, 1e-6):
        n = _ndpp(library)
        n.tolerance = tolerance
        # As Ndpp.process does, from a nonzero lowest group boundary
        n.group_structure.group_edges[0] = 1e-5
        n._compute_elastic(0.0253, '294K')
        n._compute_inelastic(0.0253, '294K')
        tables[tolerance] = {
            'elastic': (np.asarray(n.elastic_energy['294K']),
                        np.array([m.toarray() for m in n.elastic['294K']])),
            'inelastic': (np.asarray(n.inelastic_energy),
                          np.array([m.toarray() for m in n.nu_inelastic]))}
    for name, (fine_E, fine) in tables[1e-6].items():
        E, data = tables[1e-3][name]
        assert len(E) < len(fine)
        # Skip the lower side of discontinuities in the fine grid
        upper = np.append(fine_E[1:] != fine_E[:-1], True)
        approx = _interpolate_rows(E, data, fine_E[upper])
        row = np.abs(fine[upper][:, :, 0]).sum(axis=1)
        error = np.abs(approx - fine[upper]).max(axis=(1, 2))
        assert np.all(error <= 1.5e-3 * row + 1e-12 * row.max())
