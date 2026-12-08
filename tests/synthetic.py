"""Synthetic nuclear data used to compare NDPP against the reference pyndpp
implementation without needing evaluated nuclear data files.

This module must import under both the current openmc.data API and the 2018
openmc.data API of the pyndpp branch, because the same cases are used to
generate the reference results (see reference/README.md).
"""
import numpy as np

import openmc.data
import openmc.mgxs
import openmc.stats
from openmc.data import K_BOLTZMANN


def Tab(x, p, interp='linear-linear'):
    """openmc.stats.Tabular that also carries the CDF the 2018 writer needs"""
    x = np.array(x, float)
    p = np.array(p, float)
    t = openmc.stats.Tabular(x, p, interp)
    dx = np.diff(x)
    if interp == 'histogram':
        c = np.concatenate(([0.], np.cumsum(p[:-1] * dx)))
    else:
        c = np.concatenate(([0.], np.cumsum(0.5 * (p[:-1] + p[1:]) * dx)))
    t.c = c  # needed by the 2018 openmc.data HDF5 writer
    return t


def T1(x, y):
    """openmc.data.Tabulated1D from lists"""
    return openmc.data.Tabulated1D(np.array(x, float), np.array(y, float))


GRID = np.unique(np.concatenate((np.geomspace(1e-5, 2e7, 200),
                                 [4.4e6 * 12.9 / 11.9, 5.4e6])))


def XS(x, y):
    # Cross section on the global grid starting at the first x (threshold)
    i = int(np.searchsorted(GRID, x[0] * (1 - 1e-12)))
    g = GRID[i:]
    xs = T1(g, np.interp(g, x, y))
    xs._threshold_idx = i  # needed by the HDF5 writers
    return xs


def make_nuclide(awr=11.9, T=294, fission=False):
    strT = f"{T}K"
    kT = T * K_BOLTZMANN
    nuc = openmc.data.IncidentNeutron('C12', 6, 12, 0, awr, [kT])
    nuc.energy[strT] = GRID
    E = np.array([1e-5, 1., 1e3, 1e6, 2e7])
    # elastic
    rx = openmc.data.Reaction(2)
    rx.xs[strT] = XS(E, [5., 5., 4.8, 3., 1.5])
    rx.center_of_mass = True
    p = openmc.data.Product('neutron')
    p.yield_ = T1([1e-5, 2e7], [1.0, 1.0])
    mu = [Tab([-1., 1.], [0.5, 0.5], 'histogram'),
          Tab([-1., 0., 1.], [0.3, 0.5, 0.7], 'linear-linear'),
          Tab([-1., 0., 1.], [0.1, 0.4, 0.9], 'linear-linear')]
    adist = openmc.data.AngleDistribution([1e-5, 1e5, 2e7], mu)
    p.distribution = [openmc.data.UncorrelatedAngleEnergy(adist)]
    rx.products = [p]
    nuc.reactions[2] = rx
    # level inelastic
    q = -4.4e6
    thr = 4.4e6 * 12.9 / 11.9
    rx = openmc.data.Reaction(51)
    rx.q_value = q
    rx.xs[strT] = XS([thr, 1e7, 2e7], [0., 0.4, 0.3])
    p = openmc.data.Product('neutron')
    p.yield_ = T1([1e-5, 2e7], [1.0, 1.0])
    iso = openmc.data.AngleDistribution(
        [thr, 2e7], [Tab([-1., 1.], [0.5, 0.5], 'histogram')] * 2)
    p.distribution = [openmc.data.UncorrelatedAngleEnergy(
        iso, openmc.data.LevelInelastic(thr, (awr / (awr + 1))**2))]
    rx.products = [p]
    nuc.reactions[51] = rx
    # (n,2n) style with evaporation, lab frame
    rx = openmc.data.Reaction(16)
    rx.q_value = -4.9e6
    rx.center_of_mass = False
    rx.xs[strT] = XS([5.4e6, 2e7], [0., 0.2])
    p = openmc.data.Product('neutron')
    p.yield_ = T1([1e-5, 2e7], [2.0, 2.0])
    theta = T1([1e-5, 2e7], [1e6, 1.5e6])
    p.distribution = [
        openmc.data.UncorrelatedAngleEnergy(
            None, openmc.data.Evaporation(
                theta, 1.e5))]
    rx.products = [p]
    nuc.reactions[16] = rx
    if fission:
        rx = openmc.data.Reaction(18)
        rx.q_value = 1.9e8
        rx.center_of_mass = False
        rx.xs[strT] = XS(E, [500., 50., 5., 1.2, 1.5])
        p = openmc.data.Product('neutron')
        p.yield_ = T1([1e-5, 2e7], [2.4, 4.4])
        p.emission_mode = 'prompt'
        watt = openmc.data.WattEnergy(T1([1e-5, 2e7], [0.988e6, 1.0e6]),
                                      T1([1e-5, 2e7], [2.249e-6, 2.3e-6]),
                                      -2e7)
        p.distribution = [openmc.data.UncorrelatedAngleEnergy(None, watt)]
        rx.products = [p]
        nuc.reactions[18] = rx
    return nuc


GROUPS = np.array([0., 0.625, 1e3, 1e5, 1e6, 2e7])

# Number of worker processes used when generating results
NTHREADS = 4

# Processing options shared by the reference and the tested runs
SCATTER_FORMAT = 'legendre'
ORDER = 3

CASES = {
    # Elastic (free gas and target at rest), level inelastic, evaporation
    # (n,2n) in the lab frame and a Watt fission spectrum
    'mixed': lambda: make_nuclide(fission=True),
}


def save_results(n, path):
    """Write an Ndpp object's results as dense arrays to an HDF5 file."""
    import h5py
    with h5py.File(path, 'w') as f:
        for T in n.elastic:
            f[f'elastic/{T}/energy'] = np.asarray(n.elastic_energy[T])
            f[f'elastic/{T}/data'] = np.array([m.toarray()
                                              for m in n.elastic[T]])
        if n.inelastic is not None:
            f['inelastic/energy'] = np.asarray(n.inelastic_energy)
            f['inelastic/data'] = np.array([m.toarray() for m in n.inelastic])
            f['nu_inelastic/data'] = np.array([m.toarray()
                                              for m in n.nu_inelastic])
        for T in n.chi:
            f[f'chi/{T}/energy'] = np.asarray(n.chi_energy[T])
            f[f'chi/{T}/data'] = np.array([m.toarray() for m in n.chi[T]])


def _elastic_only(awr, T=294):
    strT = f"{T}K"
    kT = T * K_BOLTZMANN
    nuc = openmc.data.IncidentNeutron('Fe56', 26, 56, 0, awr, [kT])
    nuc.energy[strT] = GRID
    rx = openmc.data.Reaction(2)
    rx.xs[strT] = XS([1e-5, 2e7], [10., 2.])
    p = openmc.data.Product('neutron')
    p.yield_ = T1([1e-5, 2e7], [1.0, 1.0])
    mu = [Tab([-1., 1.], [0.5, 0.5], 'histogram'),
          Tab([-1., 0., 1.], [0.2, 0.5, 0.8])]
    p.distribution = [openmc.data.UncorrelatedAngleEnergy(
        openmc.data.AngleDistribution(np.array([1e-5, 2e7]), mu))]
    rx.products = [p]
    nuc.reactions[2] = rx
    return nuc, strT


def make_continuum(awr=55.45):
    """Elastic plus continuum inelastic channels: Kalbach-Mann (MT91),
    correlated angle-energy (MT16) and N-body phase space (MT22)."""
    nuc, strT = _elastic_only(awr)
    Ein = np.array([1e6, 2e7])
    # Kalbach-Mann continuum, CM frame
    rx = openmc.data.Reaction(91)
    rx.q_value = -9.0e5
    rx.xs[strT] = XS([1e6, 2e7], [0., 0.5])
    p = openmc.data.Product('neutron')
    p.yield_ = T1([1e-5, 2e7], [1., 1.])
    eout = [Tab([0., 2e5, 1e6], [2e-6, 1e-6, 0.]),
            Tab([0., 1e6, 1.9e7], [1e-7, 6e-8, 0.])]
    for t in eout:
        t.p[:] /= np.sum(0.5 * (t.p[:-1] + t.p[1:]) * np.diff(t.x))
        t.c = np.concatenate(
            ([0.], np.cumsum(0.5 * (t.p[:-1] + t.p[1:]) * np.diff(t.x))))
    precomp = [T1(e.x, np.linspace(0.1, 0.3, len(e.x))) for e in eout]
    slope = [T1(e.x, np.linspace(1.0, 2.0, len(e.x))) for e in eout]
    p.distribution = [
        openmc.data.KalbachMann(
            np.array(
                [2]), np.array(
                [2]), Ein, eout, precomp, slope)]
    rx.products = [p]
    nuc.reactions[91] = rx
    # Correlated (n,2n), lab frame
    rx = openmc.data.Reaction(16)
    rx.q_value = -1.1e7
    rx.center_of_mass = False
    rx.xs[strT] = XS([1.12e7, 2e7], [0., 0.4])
    p = openmc.data.Product('neutron')
    p.yield_ = T1([1e-5, 2e7], [2., 2.])
    E16 = np.array([1.12e7, 2e7])
    eout16 = [Tab([0., 1e5, 2e5], [5e-6, 5e-6, 0.]),
              Tab([0., 1e6, 8e6], [2e-7, 1e-7, 0.])]
    for t in eout16:
        t.p[:] /= np.sum(0.5 * (t.p[:-1] + t.p[1:]) * np.diff(t.x))
        t.c = np.concatenate(
            ([0.], np.cumsum(0.5 * (t.p[:-1] + t.p[1:]) * np.diff(t.x))))
    mu16 = [[Tab([-1., 1.], [0.5, 0.5]), Tab([-1., 1.], [0.4, 0.6]),
             Tab([-1., 1.], [0.3, 0.7])],
            [Tab([-1., 1.], [0.45, 0.55]), Tab([-1., 1.], [0.3, 0.7]),
             Tab([-1., 1.], [0.2, 0.8])]]
    p.distribution = [
        openmc.data.CorrelatedAngleEnergy(
            np.array(
                [2]), np.array(
                [2]), E16, eout16, mu16)]
    rx.products = [p]
    nuc.reactions[16] = rx
    # N-body phase space, CM frame
    rx = openmc.data.Reaction(22)
    rx.q_value = -7.0e6
    rx.xs[strT] = XS([7.2e6, 2e7], [0., 0.05])
    p = openmc.data.Product('neutron')
    p.yield_ = T1([1e-5, 2e7], [1., 1.])
    p.distribution = [openmc.data.NBodyPhaseSpace(4.0, 3, awr, -7.0e6)]
    rx.products = [p]
    nuc.reactions[22] = rx
    return nuc


CASES['continuum'] = make_continuum


def make_thermal(coherent=True, T=294):
    """Synthetic S(a,b) table: coherent (graphite-like) or incoherent discrete
    (ZrH-like) elastic, with skewed discrete inelastic data."""
    strT = f"{T}K"
    kT = T * K_BOLTZMANN
    awr = 11.9
    Ein = np.geomspace(1e-5, 4.0, 30)
    n_eout, n_mu = 8, 4
    rng = np.random.default_rng(42)
    frac = np.sort(rng.uniform(0.05, 3.0, n_eout))
    e_out = np.array([E * frac + 0.02 * frac for E in Ein])
    base = np.linspace(-0.9, 0.9, n_mu)
    mu_out = np.array([[np.clip(base + 0.1 * np.sin(i + j), -1, 1)
                        for j in range(n_eout)] for i in range(len(Ein))])
    inel_xs = T1(Ein, 4.0 + 1.0 / np.sqrt(Ein))
    if coherent:
        edges = np.array([2e-3, 5e-3, 1.2e-2, 3e-2, 0.1])
        factors = np.cumsum([0.01, 0.02, 0.015, 0.03, 0.02])
    else:
        el_E = Ein
        el_xs = T1(el_E, 2.0 * np.ones_like(el_E))
        el_mu = np.array([np.linspace(-0.8, 0.95, 6) for _ in el_E])
    if hasattr(openmc.data, 'ThermalScatteringReaction'):
        tsl = openmc.data.ThermalScattering('c_Synth', awr, 4.0, [kT])
        inel = openmc.data.IncoherentInelasticAEDiscrete(
            e_out, mu_out, skewed=True)
        tsl.inelastic = openmc.data.ThermalScatteringReaction(
            {strT: inel_xs}, {strT: inel})
        if coherent:
            xs = openmc.data.CoherentElastic(edges, factors)
            dist = openmc.data.CoherentElasticAE(xs)
        else:
            xs = el_xs
            dist = openmc.data.IncoherentElasticAEDiscrete(el_mu)
        tsl.elastic = openmc.data.ThermalScatteringReaction({strT: xs}, {
                                                            strT: dist})
    else:
        tsl = openmc.data.ThermalScattering('c_Synth', awr, [kT])
        tsl.secondary_mode = 'skewed'
        tsl.inelastic_xs[strT] = inel_xs
        tsl.inelastic_e_out[strT] = e_out
        tsl.inelastic_mu_out[strT] = mu_out
        if coherent:
            tsl.elastic_xs[strT] = openmc.data.CoherentElastic(edges, factors)
        else:
            tsl.elastic_xs[strT] = el_xs
            tsl.elastic_mu_out[strT] = el_mu
    return tsl


CASES['thermal_coherent'] = lambda: make_thermal(True)
CASES['thermal_incoherent'] = lambda: make_thermal(False)
