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
from ndpp.evaluators import do_by_rxn, do_chi
from ndpp.integrators import _FREEGAS_TOLERANCE
from ndpp.ndpp import initialize_quadrature
from ndpp.tables import chi_table, reaction_table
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
        monkeypatch.setattr(ndpp.ndpp, 'reaction_table', lambda *a: None)
        monkeypatch.setattr(ndpp.ndpp, 'chi_table', lambda *a: None)
    n = ndpp.Ndpp(lib.name, None, True, groups, fmt, order, num_threads=2,
                  library=lib)
    n.process()
    save_results(n, path)
    monkeypatch.undo()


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
