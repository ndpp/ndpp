"""Synthetic nuclear data covering every kind of data NDPP processes,
without needing evaluated nuclear data files.

The golden outputs in golden/ were produced from these cases (see
test_golden.py); changing a case requires regenerating them.
"""
import numpy as np

import openmc.data
import openmc.mgxs
import openmc.stats
from openmc.data import K_BOLTZMANN


def Tab(x, p, interp='linear-linear', normalize=False):
    """openmc.stats.Tabular from lists, normalized if asked, with the
    cumulative distribution that writing it to HDF5 needs"""
    t = openmc.stats.Tabular(np.array(x, float), np.array(p, float),
                             interp)
    if normalize:
        t.normalize()
    t.c = t.cdf()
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
    # Index of the first point in the energy grid, which writing the
    # reaction to HDF5 needs
    xs._threshold_idx = i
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
    rx.q_reaction = q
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
    rx.q_reaction = -4.9e6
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
        rx.q_reaction = 1.9e8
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

# Number of threads used when generating results
NTHREADS = 4

# Processing options of the golden outputs (Legendre moments, and a
# histogram of HISTOGRAM_BINS lab cosine bins)
SCATTER_FORMAT = 'legendre'
ORDER = 3
HISTOGRAM_BINS = 8

CASES = {
    # Elastic (free gas and target at rest), level inelastic, evaporation
    # (n,2n) in the lab frame and a Watt fission spectrum
    'mixed': lambda: make_nuclide(fission=True),
}


def save_results(n, path, compression=None):
    """Write an Ndpp object's results as dense arrays to an HDF5 file
    (compressed with the h5py filter compression, e.g. 'gzip', if given)."""
    import h5py
    with h5py.File(path, 'w') as f:
        def write(key, data):
            f.create_dataset(key, data=data, compression=compression)

        for T in n.elastic:
            write(f'elastic/{T}/energy', np.asarray(n.elastic_energy[T]))
            write(f'elastic/{T}/data',
                  np.array([m.toarray() for m in n.elastic[T]]))
        if n.inelastic is not None:
            write('inelastic/energy', np.asarray(n.inelastic_energy))
            write('inelastic/data',
                  np.array([m.toarray() for m in n.inelastic]))
            write('nu_inelastic/data',
                  np.array([m.toarray() for m in n.nu_inelastic]))
        for T in n.chi:
            write(f'chi/{T}/energy', np.asarray(n.chi_energy[T]))
            write(f'chi/{T}/data', np.array([m.toarray() for m in n.chi[T]]))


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
    rx.q_reaction = -9.0e5
    rx.xs[strT] = XS([1e6, 2e7], [0., 0.5])
    p = openmc.data.Product('neutron')
    p.yield_ = T1([1e-5, 2e7], [1., 1.])
    eout = [Tab([0., 2e5, 1e6], [2e-6, 1e-6, 0.]),
            Tab([0., 1e6, 1.9e7], [1e-7, 6e-8, 0.])]
    for t in eout:
        t.p[:] /= np.sum(0.5 * (t.p[:-1] + t.p[1:]) * np.diff(t.x))
        t.c = t.cdf()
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
    rx.q_reaction = -1.1e7
    rx.center_of_mass = False
    rx.xs[strT] = XS([1.12e7, 2e7], [0., 0.4])
    p = openmc.data.Product('neutron')
    p.yield_ = T1([1e-5, 2e7], [2., 2.])
    E16 = np.array([1.12e7, 2e7])
    eout16 = [Tab([0., 1e5, 2e5], [5e-6, 5e-6, 0.]),
              Tab([0., 1e6, 8e6], [2e-7, 1e-7, 0.])]
    for t in eout16:
        t.p[:] /= np.sum(0.5 * (t.p[:-1] + t.p[1:]) * np.diff(t.x))
        t.c = t.cdf()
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
    rx.q_reaction = -7.0e6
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
    tsl.elastic = openmc.data.ThermalScatteringReaction({strT: xs},
                                                        {strT: dist})
    return tsl


CASES['thermal_coherent'] = lambda: make_thermal(True)
CASES['thermal_incoherent'] = lambda: make_thermal(False)


# ---------------------------------------------------------------------------
# Per-law test library
# ---------------------------------------------------------------------------
#
# One small library for each kind of data NDPP processes, written to OpenMC
# HDF5 files with a cross_sections.xml (write_library) so that the end-to-end
# tests (test_library.py) process them exactly as a user's run does: through
# the input file, openmc.data's reader, and the output file. Each library
# isolates one distribution law next to a minimal isotropic elastic
# reaction, and its data are chosen so that an independent reference
# (references.py) gives the exact answer at any incoming energy of the
# output grid. The parameters each reference needs are kept in PARAMETERS.
#
# Run this file to write the library to a folder:
#
#     python tests/synthetic.py OUTDIR

# Room temperature of the libraries in K
T_ROOM = 294

# Parameters of the libraries that the references need, by library name
PARAMETERS = {}


def _uniform_cosine():
    """Isotropic cosine distribution"""
    return Tab([-1., 1.], [0.5, 0.5])


def _linear_cosine(b):
    """Cosine PDF 0.5 (1 + b mu)"""
    return Tab([-1., 1.], [0.5 * (1. - b), 0.5 * (1. + b)])


def _product(distribution, yield_=1., applicability=None):
    p = openmc.data.Product('neutron')
    p.yield_ = (yield_ if isinstance(yield_, openmc.data.Function1D)
                else T1([1e-5, 2e7], [yield_, yield_]))
    p.distribution = (distribution if isinstance(distribution, list)
                      else [distribution])
    if applicability is not None:
        p.applicability = applicability
    return p


def _neutron_library(name, awr, temperatures=(T_ROOM,), elastic_xs=(4., 4.),
                     angle=None):
    """IncidentNeutron library holding only elastic scattering, isotropic in
    the center-of-mass frame unless angle (an AngleDistribution) is given,
    with a cross section linear between elastic_xs at 1e-5 eV and 20 MeV"""
    lib = openmc.data.IncidentNeutron(
        name, 0, 0, 0, awr, [T * K_BOLTZMANN for T in temperatures])
    rx = openmc.data.Reaction(2)
    rx.center_of_mass = True
    for T in temperatures:
        lib.energy[f'{T}K'] = GRID
        rx.xs[f'{T}K'] = XS([1e-5, 2e7], list(elastic_xs))
    if angle is None:
        angle = openmc.data.AngleDistribution(
            np.array([1e-5, 2e7]), [_uniform_cosine()] * 2)
    rx.products = [_product(openmc.data.UncorrelatedAngleEnergy(angle))]
    lib.reactions[2] = rx
    return lib


def _threshold(q, awr):
    """Threshold in eV of a reaction with Q-value q < 0"""
    return -q * (awr + 1.) / awr


def _add_reaction(lib, mt, q, xs, products, center_of_mass):
    """Add reaction mt with Q-value q and cross section xs, given at its
    threshold (zero) and at 20 MeV, at every temperature of lib"""
    rx = openmc.data.Reaction(mt)
    rx.q_reaction = q
    rx.center_of_mass = center_of_mass
    thr = _threshold(q, lib.atomic_weight_ratio) if q < 0. else 1e-5
    for strT in lib.energy:
        rx.xs[strT] = XS([thr, 2e7], xs)
    rx.products = products
    lib.reactions[mt] = rx
    return rx


def lib_elastic():
    """Elastic scattering only, at two temperatures, with an angular
    distribution isotropic up to 10 keV and linearly anisotropic above it:
    free gas below the cutoff, target at rest above it."""
    energy = np.array([1e-5, 1e4, 2e7])
    b = np.array([0., 0., 0.6])
    angle = openmc.data.AngleDistribution(
        energy, [_linear_cosine(x) for x in b])
    PARAMETERS['Syn_elastic'] = {'energy': energy, 'b': b}
    return _neutron_library('Syn_elastic', 55.45, (T_ROOM, 600),
                            elastic_xs=(10., 2.), angle=angle)


def lib_level():
    """Discrete-level inelastic scattering (MT 51) with the linearly
    anisotropic center-of-mass cosine PDF 0.5 (1 + 0.4 w)."""
    awr, q, b = 11.9, -4.4e6, 0.4
    lib = _neutron_library('Syn_level', awr)
    thr = _threshold(q, awr)
    angle = openmc.data.AngleDistribution(
        np.array([thr, 2e7]), [_linear_cosine(b)] * 2)
    dist = openmc.data.UncorrelatedAngleEnergy(
        angle, openmc.data.LevelInelastic(thr, (awr / (awr + 1.))**2))
    _add_reaction(lib, 51, q, [0., 0.4], [_product(dist)], True)
    PARAMETERS['Syn_level'] = {'q': q, 'b': b}
    return lib


def _energy_table(lib_name, ex, ep, energies):
    """ContinuousTabular with the same normalized outgoing energy table at
    each incoming energy"""
    table = Tab(ex, ep, normalize=True)
    PARAMETERS.setdefault(lib_name, {}).update(
        {'ex': np.array(ex, float), 'ep': table.p.copy()})
    return openmc.data.ContinuousTabular(
        np.array([len(energies)]), np.array([2]), np.array(energies),
        [table] * len(energies))


def lib_continuum_lab():
    """Continuum inelastic scattering (MT 91) with uncorrelated tabular
    outgoing energy and cosine distributions in the laboratory frame. The
    tables are the same at every incoming energy, so the result is too."""
    name, awr, q = 'Syn_continuum_lab', 20., -1e6
    lib = _neutron_library(name, awr)
    energies = [_threshold(q, awr), 2e7]
    edist = _energy_table(name, [0., 2e5, 1e6, 3e6], [0., 2., 1., 0.],
                          energies)
    mu = Tab([-1., 0.3, 1.], [0.2, 0.8, 0.5], normalize=True)
    PARAMETERS[name].update({'mx': mu.x.copy(), 'mp': mu.p.copy()})
    angle = openmc.data.AngleDistribution(np.array(energies), [mu, mu])
    dist = openmc.data.UncorrelatedAngleEnergy(angle, edist)
    _add_reaction(lib, 91, q, [0., 0.5], [_product(dist)], False)
    return lib


def lib_continuum_cm():
    """As lib_continuum_lab, in the center-of-mass frame, on a target light
    enough (A = 2) that the lab cosine has a minimum inside the range of the
    center-of-mass cosine at low outgoing energies."""
    name, awr, q = 'Syn_continuum_cm', 2., -1e6
    lib = _neutron_library(name, awr)
    energies = [_threshold(q, awr), 2e7]
    edist = _energy_table(name, [0., 1e6, 5e6], [1., 1., 0.], energies)
    mu = Tab([-1., 0.2, 1.], [0.2, 0.9, 0.3], normalize=True)
    PARAMETERS[name].update({'mx': mu.x.copy(), 'mp': mu.p.copy()})
    angle = openmc.data.AngleDistribution(np.array(energies), [mu, mu])
    dist = openmc.data.UncorrelatedAngleEnergy(angle, edist)
    _add_reaction(lib, 91, q, [0., 0.5], [_product(dist)], True)
    return lib


def lib_kalbach():
    """Kalbach-Mann continuum scattering (MT 91, center-of-mass frame) with
    a slope and precompound fraction that vary with the outgoing energy."""
    name, awr, q = 'Syn_kalbach', 55.45, -1e6
    lib = _neutron_library(name, awr)
    energies = [_threshold(q, awr), 2e7]
    ex = [0., 2e6, 6e6, 1e7]
    table = Tab(ex, [0., 3., 1., 0.], normalize=True)
    slope = T1(ex, [0.2, 0.8, 1.5, 2.5])
    precompound = T1(ex, [0., 0.3, 0.6, 0.9])
    dist = openmc.data.KalbachMann(
        np.array([2]), np.array([2]), np.array(energies), [table] * 2,
        [precompound] * 2, [slope] * 2)
    PARAMETERS[name] = {'ex': np.array(ex), 'ep': table.p.copy(),
                        'slope': slope.y.copy(),
                        'precompound': precompound.y.copy()}
    _add_reaction(lib, 91, q, [0., 0.5], [_product(dist)], True)
    return lib


def _correlated(name, center_of_mass, awr, q):
    """Correlated angle-energy continuum scattering (MT 91) whose cosine PDF
    differs at each tabulated outgoing energy"""
    lib = _neutron_library(name, awr)
    energies = [_threshold(q, awr), 2e7]
    ex = [0., 1e6, 3e6, 4e6]
    table = Tab(ex, [1., 2., 1., 0.], normalize=True)
    mx = [-1., -0.5, 1.]
    mu = [Tab(mx, p, normalize=True)
          for p in ([0.5, 0.5, 0.5], [0.1, 0.3, 0.7], [0.9, 0.2, 0.6],
                    [0.2, 0.4, 0.5])]
    dist = openmc.data.CorrelatedAngleEnergy(
        np.array([2]), np.array([2]), np.array(energies), [table] * 2,
        [mu] * 2)
    PARAMETERS[name] = {'ex': np.array(ex), 'ep': table.p.copy(),
                        'mx': np.array(mx), 'mp': [t.p.copy() for t in mu]}
    _add_reaction(lib, 91, q, [0., 0.5], [_product(dist)], center_of_mass)
    return lib


def lib_correlated_lab():
    """Correlated angle-energy data in the laboratory frame."""
    return _correlated('Syn_correlated_lab', False, 10., -1e6)


def lib_correlated_cm():
    """Correlated angle-energy data in the center-of-mass frame."""
    return _correlated('Syn_correlated_cm', True, 6., -1e6)


def lib_nbody():
    """N-body phase space, (n,n alpha)-like (MT 22): three particles of
    total mass 3 neutron masses, isotropic in the center-of-mass frame."""
    name, awr, q = 'Syn_nbody', 8.93, -2.2e6
    lib = _neutron_library(name, awr)
    dist = openmc.data.NBodyPhaseSpace(3., 3, awr, q)
    _add_reaction(lib, 22, q, [0., 0.1], [_product(dist)], True)
    PARAMETERS[name] = {'q': q, 'total_mass': 3., 'n_particles': 3}
    return lib


def lib_evaporation():
    """Neutron multiplication with analytic, isotropic laboratory spectra:
    (n,2n) (MT 16) with an evaporation spectrum and (n,3n) (MT 17) with a
    Maxwell spectrum, yields 2 and 3. (The general evaporation spectrum has
    no OpenMC HDF5 form, so it is tested only by the kernel tests.)"""
    name, awr = 'Syn_evaporation', 30.
    lib = _neutron_library(name, awr)
    theta16 = ([1e-5, 2e7], [1e6, 1.2e6])
    evap = openmc.data.Evaporation(T1(*theta16), 1e5)
    _add_reaction(lib, 16, -8e6, [0., 0.3],
                  [_product(openmc.data.UncorrelatedAngleEnergy(None, evap),
                            2.)], False)
    theta17 = ([1e-5, 2e7], [5e5, 7e5])
    maxwell = openmc.data.MaxwellEnergy(T1(*theta17), 2e5)
    _add_reaction(lib, 17, -1.3e7, [0., 0.1],
                  [_product(openmc.data.UncorrelatedAngleEnergy(None,
                                                                maxwell),
                            3.)], False)
    PARAMETERS[name] = {'theta16': theta16, 'u16': 1e5,
                        'theta17': theta17, 'u17': 2e5}
    return lib


def lib_fission():
    """Fission (MT 18): a prompt neutron product with two energy
    distributions (Watt and Maxwell) weighted by energy-dependent
    probabilities, a prompt yield linear in energy, and two delayed groups
    (a Maxwell spectrum and a tabulated one)."""
    name, awr = 'Syn_fission', 233.
    lib = _neutron_library(name, awr)
    rx = openmc.data.Reaction(18)
    rx.q_reaction = 1.9e8
    rx.center_of_mass = False
    rx.xs[f'{T_ROOM}K'] = XS([1e-5, 1., 1e3, 1e6, 2e7],
                             [500., 50., 5., 1.2, 1.5])
    watt = openmc.data.WattEnergy(T1([1e-5, 2e7], [0.988e6, 1.0e6]),
                                  T1([1e-5, 2e7], [2.249e-6, 2.3e-6]), -2e7)
    maxwell = openmc.data.MaxwellEnergy(T1([1e-5, 2e7], [1.3e6, 1.4e6]),
                                        -2e7)
    prompt = _product(
        [openmc.data.UncorrelatedAngleEnergy(None, watt),
         openmc.data.UncorrelatedAngleEnergy(None, maxwell)],
        openmc.data.Polynomial((2.4, 1e-7)),
        applicability=[T1([1e-5, 2e7], [0.7, 0.4]),
                       T1([1e-5, 2e7], [0.3, 0.6])])
    prompt.emission_mode = 'prompt'
    d1 = _product(openmc.data.UncorrelatedAngleEnergy(
        None, openmc.data.MaxwellEnergy(T1([1e-5, 2e7], [4e5, 4e5]), -2e7)),
        0.01)
    ex, ep = [0., 1e5, 1e6], [0., 1., 0.]
    d2 = _product(openmc.data.UncorrelatedAngleEnergy(
        None, _energy_table(name, ex, ep, [1e-5, 2e7])), 0.006)
    for d, rate in ((d1, 0.0124), (d2, 0.0305)):
        d.emission_mode = 'delayed'
        d.decay_rate = rate
    rx.products = [prompt, d1, d2]
    lib.reactions[18] = rx
    PARAMETERS[name].update({'nu_prompt': (2.4, 1e-7),
                             'nu_delayed': (0.01, 0.006)})
    return lib


# Thermal scattering libraries: a graphite-like target (A = 11.9) with
# incoming energies tabulated up to 4 eV
THERMAL_AWR = 11.9
THERMAL_ENERGY = np.geomspace(1e-5, 4., 12)


def _discrete_inelastic(skewed):
    """Discrete incoherent inelastic data whose outgoing energies are fixed
    multiples of the incoming energy and whose cosines do not depend on it,
    so that interpolating between tabulated energies (as NDPP and OpenMC
    do) is exact at any incoming energy"""
    frac = np.array([0.2, 0.5, 0.9, 1.0, 1.3, 2.0, 3.0, 5.0])
    base = np.linspace(-0.9, 0.9, 4)
    mu = np.array([np.clip(base + 0.05 * j, -1., 1.)
                   for j in range(len(frac))])
    e_out = np.outer(THERMAL_ENERGY, frac)
    mu_out = np.broadcast_to(mu, (len(THERMAL_ENERGY),) + mu.shape).copy()
    dist = openmc.data.IncoherentInelasticAEDiscrete(e_out, mu_out,
                                                     skewed=skewed)
    xs = T1(THERMAL_ENERGY, 4. + 1. / np.sqrt(THERMAL_ENERGY))
    return xs, dist, {'frac': frac, 'mu': mu, 'skewed': skewed}


def _thermal_library(name, inelastic, elastic):
    strT = f'{T_ROOM}K'
    tsl = openmc.data.ThermalScattering(name, THERMAL_AWR, 4.0,
                                        [T_ROOM * K_BOLTZMANN])
    xs, dist = inelastic
    tsl.inelastic = openmc.data.ThermalScatteringReaction({strT: xs},
                                                          {strT: dist})
    xs, dist = elastic
    tsl.elastic = openmc.data.ThermalScatteringReaction({strT: xs},
                                                        {strT: dist})
    return tsl


def lib_thermal_coherent():
    """Coherent elastic (Bragg edges) and skewed discrete inelastic
    thermal scattering."""
    edges = np.array([2e-3, 5e-3, 1.2e-2, 3e-2, 0.1])
    factors = np.cumsum([0.01, 0.02, 0.015, 0.03, 0.02])
    xs = openmc.data.CoherentElastic(edges, factors)
    inel_xs, inel, params = _discrete_inelastic(True)
    PARAMETERS['c_Syn_coherent'] = dict(params, bragg_edges=edges,
                                        factors=factors)
    return _thermal_library('c_Syn_coherent', (inel_xs, inel),
                            (xs, openmc.data.CoherentElasticAE(xs)))


def lib_thermal_incoherent():
    """Analytic incoherent elastic and equally probable discrete inelastic
    thermal scattering."""
    bound_xs, W = 80., 2.5
    inel_xs, inel, params = _discrete_inelastic(False)
    PARAMETERS['c_Syn_incoherent'] = dict(params, W=W)
    return _thermal_library(
        'c_Syn_incoherent', (inel_xs, inel),
        (openmc.data.IncoherentElastic(bound_xs, W),
         openmc.data.IncoherentElasticAE(W)))


def lib_thermal_continuous():
    """Incoherent elastic thermal scattering with discrete cosines that
    change with the incoming energy, and continuous (correlated) inelastic
    data: an outgoing energy table at each tabulated incoming energy, each
    outgoing energy with its own equally probable discrete cosines."""
    energy = np.array([1.5e-3, 1.5e-2, 0.15, 1.5, 4.])
    el_mu = np.array([np.linspace(-0.8, 0.95, 6) + 0.01 * i
                      for i in range(len(energy))])
    el_mu = np.clip(el_mu, -1., 1.)
    el_xs = T1(energy, [2., 2.5, 3., 3.5, 4.])
    frac = np.array([0., 0.5, 1., 1.5, 3.])
    shape = np.array([0., 1., 2., 1., 0.])
    tables, cosines = [], []
    for i, E in enumerate(energy):
        tables.append(Tab(E * frac, shape, normalize=True))
        mus = [np.linspace(-0.75, 0.75, 4) * (1. - 0.1 * j) + 0.02 * i
               for j in range(len(frac))]
        row = [openmc.stats.Discrete(m, np.full(4, 0.25)) for m in mus]
        for d in row:
            d.c = np.cumsum(d.p)
        cosines.append(row)
    inel = openmc.data.IncoherentInelasticAE(
        np.array([len(energy)]), np.array([2]), energy, tables, cosines)
    inel_xs = T1(energy, [6., 5., 4.5, 4.2, 4.])
    PARAMETERS['c_Syn_continuous'] = {
        'energy': energy, 'el_mu': el_mu,
        'eout': [t.x.copy() for t in tables],
        'pout': [t.p.copy() for t in tables],
        'mu': [[c.x.copy() for c in row] for row in cosines]}
    return _thermal_library('c_Syn_continuous', (inel_xs, inel),
                            (el_xs, openmc.data.IncoherentElasticAEDiscrete(
                                el_mu)))


# Builders of the per-law test library, by library name
LIBRARIES = {
    'Syn_elastic': lib_elastic,
    'Syn_level': lib_level,
    'Syn_continuum_lab': lib_continuum_lab,
    'Syn_continuum_cm': lib_continuum_cm,
    'Syn_kalbach': lib_kalbach,
    'Syn_correlated_lab': lib_correlated_lab,
    'Syn_correlated_cm': lib_correlated_cm,
    'Syn_nbody': lib_nbody,
    'Syn_evaporation': lib_evaporation,
    'Syn_fission': lib_fission,
    'c_Syn_coherent': lib_thermal_coherent,
    'c_Syn_incoherent': lib_thermal_incoherent,
    'c_Syn_continuous': lib_thermal_continuous,
}


def write_library(directory, libraries=None):
    """Write synthetic libraries to HDF5 files in directory, with a
    cross_sections.xml listing them.

    Parameters
    ----------
    directory : str or pathlib.Path
        Folder to write to; created if needed
    libraries : dict, optional
        Builders of the libraries, by name; defaults to :data:`LIBRARIES`
        plus the golden-output cases of :data:`CASES`

    Returns
    -------
    pathlib.Path
        Path of the cross_sections.xml file

    """
    from pathlib import Path
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    if libraries is None:
        libraries = dict(LIBRARIES)
        libraries.update({f'golden_{k}': v for k, v in CASES.items()})
    data_library = openmc.data.DataLibrary()
    for name, build in libraries.items():
        lib = build()
        lib.name = name
        path = directory / f'{name}.h5'
        lib.export_to_hdf5(path, 'w')
        data_library.register_file(path)
    xml = directory / 'cross_sections.xml'
    data_library.export_to_xml(xml)
    return xml


if __name__ == '__main__':
    import sys
    if len(sys.argv) != 2:
        sys.exit('usage: python tests/synthetic.py OUTDIR')
    print('Wrote', write_library(sys.argv[1]))
