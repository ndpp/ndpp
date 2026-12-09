"""Tests that the C++ driver (ndpp/core/reaction.hpp) reproduces the Python
driver: do_by_rxn and do_chi at single incoming energies, and complete
adaptive runs of Ndpp.process."""

import numpy as np
import pytest

import openmc
import openmc.data
import openmc.stats

import ndpp
import ndpp.ndpp
from ndpp import _core
from ndpp.evaluators import (do_by_rxn, do_chi, do_sab, sab_elastic_parts,
                             sab_table_results, _sab_table)
from ndpp.integrators import _FREEGAS_TOLERANCE
from ndpp.ndpp import initialize_quadrature
from ndpp.tables import (chi_table, compiled_table, reaction_table,
                         thermal_table)
from ndpp.twobody_fgk import freegas_uses_cxs
from synthetic import CASES, GROUPS, save_results


def _settings(n, fmt, order):
    if fmt == 'legendre':
        mus_grid, wgts = initialize_quadrature(order)
        mu_bins = None
    else:
        mus_grid = wgts = None
        mu_bins = np.linspace(-1, 1, n.num_angle + 1)
    return mu_bins, mus_grid, wgts


def _tabular_fission(lib):
    """Replace the fission spectra of a synthetic library with tabular
    prompt and delayed spectra (the analytic Watt spectrum has no C++
    table)."""
    rxn = lib.reactions[18]
    energy = np.array([1e-5, 1e6, 2e7])

    def spectrum(scale, interp):
        energy_out = []
        for e in energy:
            x = np.array([0., 1e5, 1e6, 3e6, 1e7]) * scale * (1. + e / 2e7)
            p = np.array([0., 1., 0.6, 0.2, 0.])
            energy_out.append(openmc.stats.Tabular(x, p, interp))
        return openmc.data.UncorrelatedAngleEnergy(
            None, openmc.data.ContinuousTabular([3], [2], energy,
                                                energy_out))

    prompt = rxn.products[0]
    prompt.distribution = [spectrum(1., 'linear-linear')]
    for i, lam in enumerate((0.0133, 0.0327)):
        p = openmc.data.Product('neutron')
        p.emission_mode = 'delayed'
        p.decay_rate = lam
        p.yield_ = openmc.data.Tabulated1D([1e-5, 2e7], [0.01, 0.012])
        p.distribution = [spectrum(0.3 + 0.1 * i, 'histogram')]
        rxn.products.append(p)
    return lib


@pytest.mark.parametrize('case', ['mixed', 'continuum'])
@pytest.mark.parametrize('fmt,order', [('legendre', 3), ('histogram', 4)])
def test_reaction_matches_do_by_rxn(case, fmt, order):
    lib = CASES[case]()
    groups = openmc.mgxs.EnergyGroups(GROUPS.copy())
    n = ndpp.Ndpp(lib.name, None, True, groups, fmt, order, library=lib,
                  num_threads=1)
    mu_bins, mus_grid, wgts = _settings(n, fmt, order)
    awr = lib.atomic_weight_ratio
    kT = 0.0253
    n_tables = 0
    for mt, rxn in lib.reactions.items():
        if mt == 18:
            continue
        for p in rxn.products:
            if p.particle != 'neutron':
                continue
            xs = rxn.xs['294K']
            table = reaction_table(rxn, p, xs, awr)
            if table is None:
                continue
            n_tables += 1
            cutoff = 400. * kT if mt == 2 else 0.
            for E in np.geomspace(max(xs.x[0], 1e-5), 2e7, 25):
                ref = do_by_rxn(E, awr, rxn, p, n, kT, mu_bins, xs, cutoff,
                                mus_grid, wgts)
                got = _core.evaluate_reaction(
                    table, E, n.group_edges, fmt == 'legendre', order,
                    mu_bins, mus_grid, wgts, awr, kT, cutoff,
                    freegas_uses_cxs(), _FREEGAS_TOLERANCE)
                np.testing.assert_array_equal(got, ref)
    assert n_tables > 0


def test_chi_matches_do_chi():
    lib = _tabular_fission(CASES['mixed']())
    groups = openmc.mgxs.EnergyGroups(GROUPS.copy())
    n = ndpp.Ndpp(lib.name, None, True, groups, 'legendre', 1, library=lib,
                  num_threads=1)
    rxn = lib.reactions[18]
    awr = lib.atomic_weight_ratio
    table = chi_table(rxn, awr, 2)
    assert table is not None
    for E in np.geomspace(1e-5, 2e7, 40):
        ref = do_chi(E, awr, rxn, n, 0.0253, rxn.xs['294K'], 2)
        got = _core.evaluate_chi(
            table, E, n.group_edges, False, 0, np.array([-1., 1.]), None,
            None, awr, 0.0253, n.freegas_cutoff, freegas_uses_cxs(),
            _FREEGAS_TOLERANCE)
        np.testing.assert_array_equal(got, ref)


def _process(lib, fmt, order, cpp, monkeypatch, path):
    groups = openmc.mgxs.EnergyGroups(GROUPS.copy())
    if not cpp:
        for name in ('reaction_table', 'chi_table', 'thermal_table',
                     'compiled_table'):
            monkeypatch.setattr(ndpp.ndpp, name, lambda *a: None)
    n = ndpp.Ndpp(lib.name, None, True, groups, fmt, order, num_threads=2,
                  library=lib)
    n.process()
    save_results(n, path)
    _save_ranges(n, path)
    monkeypatch.undo()


def _save_ranges(n, path):
    """Add the stored group ranges of each sparse result, which the HDF5
    library output keeps, to a file of save_results."""
    import h5py
    sections = [(f'elastic/{T}', n.elastic[T]) for T in n.elastic]
    sections += [(f'chi/{T}', n.chi[T]) for T in n.chi]
    if n.inelastic is not None:
        sections += [('inelastic', n.inelastic),
                     ('nu_inelastic', n.nu_inelastic)]
    with h5py.File(path, 'a') as f:
        for name, results in sections:
            f[f'{name}/range'] = np.array([(m.gout_min, m.gout_max)
                                           for m in results])


@pytest.mark.slow
@pytest.mark.parametrize('case', ['mixed', 'continuum'])
def test_adaptive_runs_match_python_driver(case, monkeypatch, tmp_path):
    import h5py
    lib = CASES[case]()
    if case == 'mixed':
        lib = _tabular_fission(lib)
    _process(lib, 'legendre', 3, True, monkeypatch, tmp_path / 'cpp.h5')
    _process(lib, 'legendre', 3, False, monkeypatch, tmp_path / 'py.h5')
    with h5py.File(tmp_path / 'cpp.h5') as a, h5py.File(tmp_path / 'py.h5') \
            as b:
        names = []
        a.visit(names.append)
        for name in names:
            if isinstance(a[name], h5py.Dataset):
                np.testing.assert_array_equal(a[name][()], b[name][()],
                                              err_msg=name)


#==============================================================================
# Thermal scattering
#==============================================================================

STR_T = '294K'


def _thermal_inputs(lib, fmt, order):
    """The arguments of do_sab for a synthetic discrete S(a,b) table, as
    Ndpp._compute_thermal builds them, and the matching C++ table."""
    groups = openmc.mgxs.EnergyGroups(GROUPS.copy())
    n = ndpp.Ndpp(lib.name, None, True, groups, fmt, order, library=lib,
                  num_threads=1)
    mu_bins = None if fmt == 'legendre' else \
        np.linspace(-1, 1, n.num_angle + 1)
    parts = sab_elastic_parts(lib.elastic.xs[STR_T],
                              lib.elastic.distribution[STR_T])
    elastic_args = (n.num_groups, n.num_angle, fmt, n.group_edges, parts,
                    mu_bins, lib.energy_max)
    dist = lib.inelastic.distribution[STR_T]
    xs = lib.inelastic.xs[STR_T]
    mu_data = np.asarray(dist.mu_out)
    Eout_data = np.asarray(dist.energy_out)
    wgt = np.ones(mu_data.shape[1])
    wgt[[0, 1, -2, -1]] = [0.1, 0.4, 0.4, 0.1]
    wgt /= np.sum(wgt) * mu_data.shape[2]
    inelastic_args = (n.num_groups, n.num_angle, fmt, n.group_edges,
                      Eout_data, mu_data, mu_bins, wgt, xs)
    table = thermal_table(xs, (Eout_data, mu_data, wgt), False, parts,
                          lib.energy_max)
    return n, mu_bins, elastic_args, inelastic_args, table


def _evaluate_thermal(table, n, E, fmt, order, mu_bins):
    return _core.evaluate_thermal(
        table, E, n.group_edges, fmt == 'legendre',
        order if fmt == 'legendre' else 0, mu_bins, None, None, 11.9, 0.0253,
        0., freegas_uses_cxs(), _FREEGAS_TOLERANCE)


def _thermal_energies(lib):
    xs = lib.inelastic.xs[STR_T]
    # Tabulated points (the first one included), group edges, and between
    return np.unique(np.concatenate((
        xs.x, GROUPS[GROUPS <= 5.], np.geomspace(1e-5, 5., 60))))


@pytest.mark.parametrize('coherent', [True, False])
@pytest.mark.parametrize('fmt,order', [('legendre', 3), ('histogram', 4)])
def test_thermal_matches_do_sab(coherent, fmt, order):
    lib = CASES['thermal_coherent' if coherent else 'thermal_incoherent']()
    n, mu_bins, elastic_args, inelastic_args, table = \
        _thermal_inputs(lib, fmt, order)
    assert table is not None
    for E in _thermal_energies(lib):
        ref = do_sab(E, elastic_args, inelastic_args, False)
        got = _evaluate_thermal(table, n, E, fmt, order, mu_bins)
        np.testing.assert_array_equal(got, ref, err_msg=f'E = {E!r}')


@pytest.mark.parametrize('tabulated_xs', [True, False])
@pytest.mark.parametrize('fmt,order', [('legendre', 3), ('histogram', 4)])
def test_thermal_analytic_incoherent_elastic(tabulated_xs, fmt, order):
    # NumPy's exponential differs from the C library's in the last bit; the
    # cosine bins difference two exponentials near one at low energies,
    # which magnifies that by about 1 / (2 E W)
    lib = CASES['thermal_incoherent']()
    W = 2.5
    xs = openmc.data.IncoherentElastic(20., W)
    if tabulated_xs:
        E = np.geomspace(1e-5, 4., 40)
        xs = openmc.data.Tabulated1D(E, xs(E))
    lib.elastic = openmc.data.ThermalScatteringReaction(
        {STR_T: xs}, {STR_T: openmc.data.IncoherentElasticAE(W)})
    n, mu_bins, elastic_args, inelastic_args, table = \
        _thermal_inputs(lib, fmt, order)
    assert table is not None
    for E in _thermal_energies(lib):
        ref = do_sab(E, elastic_args, inelastic_args, False)
        got = _evaluate_thermal(table, n, E, fmt, order, mu_bins)
        np.testing.assert_allclose(got, ref, rtol=1e-10, atol=1e-300,
                                   err_msg=f'E = {E!r}')


def _continuous_sab():
    """Continuous (correlated) S(a,b) inelastic data with discrete cosines
    at a few incoming energies."""
    rng = np.random.default_rng(5)
    energy = np.array([1e-5, 1e-3, 0.05, 1., 4.])
    energy_out, mu = [], []
    for e in energy:
        m = int(rng.integers(4, 9))
        x = np.sort(rng.uniform(0., 3. * e + 0.1, m))
        energy_out.append(openmc.stats.Tabular(x, rng.uniform(0.1, 1., m),
                                               'linear-linear'))
        mu.append([openmc.stats.Discrete(np.sort(rng.uniform(-1., 1., 4)),
                                         np.full(4, 0.25))
                   for _ in range(m)])
    return openmc.data.IncoherentInelasticAE([len(energy)], [2], energy,
                                             energy_out, mu)


@pytest.mark.parametrize('fmt,order', [('legendre', 3), ('histogram', 4)])
def test_thermal_continuous_tables(fmt, order):
    dist = _continuous_sab()
    Eouts = np.ascontiguousarray(GROUPS, dtype=np.float64)
    mu_bins = None if fmt == 'legendre' else np.linspace(-1, 1, order + 1)
    kT = 0.0253
    table = compiled_table(dist)
    assert table is not None
    got = _core.integrate_tables(
        table, dist.energy, False, 0., 2, Eouts, fmt == 'legendre',
        order if fmt == 'legendre' else 0, mu_bins, None, None, 11.9, kT, 0.,
        freegas_uses_cxs(), _FREEGAS_TOLERANCE)
    ref = np.array([_sab_table((E, dist, Eouts, fmt, False, 11.9, 0., kT, 0.,
                                mu_bins, order, None)) for E in dist.energy])
    np.testing.assert_array_equal(got, ref)

    # Results between the tables, nearest and interpolated
    xs = openmc.data.Tabulated1D([1e-5, 4.], [5., 3.])
    for nearest in (True, False):
        t = thermal_table(xs, (dist.energy, ref, nearest), True, [], 4.)
        for E in np.geomspace(5e-6, 5., 50):
            want = sab_table_results(E, dist.energy, ref, nearest, xs)
            out = _core.evaluate_thermal(
                t, E, Eouts, fmt == 'legendre',
                order if fmt == 'legendre' else 0, mu_bins, None, None, 11.9,
                kT, 0., freegas_uses_cxs(), _FREEGAS_TOLERANCE)
            np.testing.assert_array_equal(out, want)


@pytest.mark.slow
@pytest.mark.parametrize('case', ['thermal_coherent', 'thermal_incoherent'])
@pytest.mark.parametrize('fmt,order', [('legendre', 3), ('histogram', 4)])
def test_thermal_runs_match_python_driver(case, fmt, order, monkeypatch,
                                          tmp_path):
    import h5py
    lib = CASES[case]()
    _process(lib, fmt, order, True, monkeypatch, tmp_path / 'cpp.h5')
    _process(lib, fmt, order, False, monkeypatch, tmp_path / 'py.h5')
    with h5py.File(tmp_path / 'cpp.h5') as a, h5py.File(tmp_path / 'py.h5') \
            as b:
        names = []
        a.visit(names.append)
        assert names
        for name in names:
            if isinstance(a[name], h5py.Dataset):
                np.testing.assert_array_equal(a[name][()], b[name][()],
                                              err_msg=name)


#==============================================================================
# Analytic outgoing energy laws and fission reactions
#==============================================================================

def _analytic_laws():
    T1 = openmc.data.Tabulated1D
    E = np.array([1e5, 1e6, 2e7])
    return {
        'maxwell': openmc.data.MaxwellEnergy(
            T1(E, [1.2e6, 1.3e6, 1.5e6]), -1e7),
        'evaporation': openmc.data.Evaporation(
            T1(E, [2e5, 4e5, 8e5]), 3e5),
        'watt': openmc.data.WattEnergy(
            T1(E, [9.8e5, 1e6, 1.1e6]), T1(E, [2.2e-6, 2.3e-6, 2.5e-6]),
            -1e7)}


@pytest.mark.parametrize('law', ['maxwell', 'evaporation', 'watt'])
@pytest.mark.parametrize('isotropic', [True, False])
def test_analytic_energy_matches_python(law, isotropic, monkeypatch):
    """Analytic laws are linearized in C++ as in Python; the results differ
    only by the last-bit differences of the exponential and error
    functions."""
    import ndpp.integrators as integrators
    from ndpp.integrators import integrate

    E = np.array([1e5, 1e6, 2e7])
    angle = None if isotropic else openmc.data.AngleDistribution(
        E, [openmc.stats.Tabular([-1., 0., 1.], [0.3, 0.5, 0.7],
                                 'linear-linear')] * 3)
    dist = openmc.data.UncorrelatedAngleEnergy(angle, _analytic_laws()[law])
    table = compiled_table(dist)
    assert table is not None and table.analytic
    Eouts = np.array([1e-5, 1e3, 1e5, 5e5, 1e6, 2e6, 5e6, 1e7, 2e7])
    for Ein in np.geomspace(2e5, 2e7, 12):
        for cm in (False, True):
            for fmt in ('legendre', 'histogram'):
                mus = None if fmt == 'legendre' else np.linspace(-1, 1, 5)
                args = (Ein, dist, Eouts, fmt, cm, 10., 0., 0.0253, 0., mus,
                        3, None)
                got = integrate(*args)
                monkeypatch.setattr(integrators, 'compiled_table',
                                    lambda d: None)
                ref = integrate(*args)
                monkeypatch.undo()
                np.testing.assert_allclose(got, ref, rtol=1e-13,
                                           atol=1e-15 * np.abs(ref).max())


def test_watt_chi_matches_do_chi():
    """The synthetic Watt fission spectrum runs in C++."""
    lib = CASES['mixed']()
    groups = openmc.mgxs.EnergyGroups(GROUPS.copy())
    n = ndpp.Ndpp(lib.name, None, True, groups, 'legendre', 1, library=lib,
                  num_threads=1)
    rxn = lib.reactions[18]
    awr = lib.atomic_weight_ratio
    n_delayed = sum(p.emission_mode == 'delayed' for p in rxn.products)
    table = chi_table(rxn, awr, n_delayed)
    assert table is not None
    for E in np.geomspace(1e-5, 2e7, 30):
        ref = do_chi(E, awr, rxn, n, 0.0253, rxn.xs['294K'], n_delayed)
        got = _core.evaluate_chi(
            table, E, n.group_edges, False, 0, np.array([-1., 1.]), None,
            None, awr, 0.0253, n.freegas_cutoff, freegas_uses_cxs(),
            _FREEGAS_TOLERANCE)
        np.testing.assert_allclose(got, ref, rtol=1e-13,
                                   atol=1e-15 * np.abs(ref).max())


def _partial_fission_library():
    """As in U-234: the total fission reaction (MT 18) has no neutron
    products, while a partial reaction carries the delayed groups."""
    import copy
    lib = _tabular_fission(CASES['mixed']())
    total = lib.reactions[18]
    partial = copy.deepcopy(total)
    partial.mt = 19
    lib.reactions[19] = partial
    total.products = [p for p in total.products if p.particle != 'neutron']
    return lib


@pytest.mark.slow
def test_partial_fission_matches_python_driver(monkeypatch, tmp_path):
    """Fission spectra combined over several reactions, in C++ and in
    Python."""
    import h5py
    lib = _partial_fission_library()
    for cpp in (True, False):
        groups = openmc.mgxs.EnergyGroups(GROUPS.copy())
        if not cpp:
            monkeypatch.setattr(ndpp.ndpp, 'chi_table', lambda *a: None)
        n = ndpp.Ndpp(lib.name, None, True, groups, 'legendre', 1,
                      library=lib, num_threads=2)
        n._compute_chi(0.0253, '294K')
        monkeypatch.undo()
        if cpp:
            ref = n
    for a, b in zip(ref.chi['294K'].scatters, n.chi['294K'].scatters):
        assert (a.gout_min, a.gout_max) == (b.gout_min, b.gout_max)
        np.testing.assert_array_equal(a.toarray(), b.toarray())
    np.testing.assert_array_equal(ref.chi_energy['294K'],
                                  n.chi_energy['294K'])


@pytest.mark.slow
def test_delayed_groups_counted_on_partial_fission():
    """As in U-234, the total fission reaction (MT 18) may have no neutron
    products while the partial reactions carry the delayed groups."""
    import copy
    lib = _tabular_fission(CASES['mixed']())
    total = lib.reactions[18]
    partial = copy.deepcopy(total)
    partial.mt = 19
    lib.reactions[19] = partial
    total.products = [p for p in total.products if p.particle != 'neutron']
    groups = openmc.mgxs.EnergyGroups(GROUPS.copy())
    n = ndpp.Ndpp(lib.name, None, True, groups, 'legendre', 1, library=lib,
                  num_threads=1)
    n._compute_chi(0.0253, '294K')
    chi = n.chi['294K']
    # Total, prompt and two delayed spectra, with delayed neutrons present
    dense = chi[len(chi) // 2].toarray()
    assert dense.shape[1] == 4
    assert dense[:, 2:].sum() > 0.
