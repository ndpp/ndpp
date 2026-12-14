"""End-to-end checks of NDPP against OpenMC itself.

NDPP's results are meant to be what a Monte Carlo code would tally. The other
tests compare NDPP with references written from a description of the data;
when that description is wrong or incomplete (as OpenMC's documentation of
continuous S(a,b) sampling was), the code and the reference can agree and
both be wrong. These tests instead run OpenMC on real nuclear data and
compare its analog first-collision scattering tallies with NDPP's results:

* an infinite medium (a reflective box) of one nuclide, optionally with a
  thermal scattering table, and an isotropic fixed source, either at one
  incoming energy or uniform over an energy range;
* OpenMC's analog ``scatter`` tally of each source neutron's first collision
  (``CollisionFilter([1])``: the collision count is incremented before the
  collision is scored), binned by outgoing energy group and Legendre moment
  of the laboratory cosine, per source neutron;
* the NDPP expectation for the same quantity: the scattering matrix at the
  incoming energy (sigma_el times the normalized elastic matrix plus the
  cross-section-weighted inelastic matrix, or sigma_sab times the normalized
  thermal matrix), divided by the total cross section, which is the
  probability per source neutron of scattering at the first collision in an
  infinite medium; for a uniform source, its average over the source range.

The incoming energies are chosen between the tabulated incoming energies of
the secondary distributions, where interpolation matters.

The tests need the ``openmc`` executable, real data (OPENMC_CROSS_SECTIONS,
e.g. ENDF/B-VII.1 as OpenMC distributes it) and several minutes on many
cores, so they run only with ``--run-openmc``; a case whose data is missing
is skipped. Each comparison is a chi-square test over the tallied moments
with a 5-sigma gate.

"""

import os
import shutil
from dataclasses import dataclass

import numpy as np
import pytest

import openmc
import openmc.data
import openmc.mgxs

import ndpp

T = 294
STR_T = f'{T}K'
ORDER = 3
# Outgoing groups: fine enough to resolve the shapes, coarse enough that
# each group gets many counts
EDGES = np.array([
    0., 1e-3, 5e-3, 0.01, 0.02, 0.035, 0.05, 0.07, 0.1, 0.15, 0.2, 0.3, 0.45,
    0.625, 0.8, 1., 1.3, 1.8, 2.5, 4., 10., 100., 1e3, 1e4, 1e5, 3e5, 6e5,
    1e6, 1.4e6, 2e6, 2.5e6, 3e6, 4e6, 5e6, 6.5e6, 8e6, 1e7, 2e7])
PARTICLES = 500_000
BATCHES = 20
DENSITY = 0.05  # atom/b-cm
# Histories end at this many mean free times at the source energy: a source
# neutron collides before then with probability 1 - exp(-40), and the
# histories after the first collision, which are not tallied, stay short
# even in a medium that hardly absorbs
TIME_CUTOFF = 40.
# Neutron speed [cm/s] per sqrt(energy [eV])
SPEED = 1.3831e6
# Chi-square gate: chi2 below dof + GATE * sqrt(2 dof)
GATE = 5.


@dataclass
class Case:
    nuclide: str
    # Incoming energies [eV] near which to test: each is moved to 30% and
    # 70% of the way through its interval of the tabulated incoming energies
    # of the distributions that matter there
    energies: tuple
    # Uniform source range [eV]
    uniform: tuple
    sab: str = None


CASES = [
    # Kalbach-Mann continuum (MT 91) and discrete levels
    Case('U238', (2.2e6, 4.6e6), (1.4e6, 2.5e6)),
    # Discrete levels, continuum and (n,2n)-type reactions
    Case('Fe56', (5.4e6, 9.2e6), (3e6, 6.5e6)),
    # Light-nucleus continuum
    Case('O16', (1.45e7,), (1e7, 1.6e7)),
    # Continuous S(a,b) inelastic: between tables and across midpoints
    Case('H1', (0.1, 0.5, 1.0, 3.0), (0.3, 1.2), sab='c_H_in_H2O'),
]


@pytest.fixture(scope='module')
def data_library():
    if shutil.which('openmc') is None:
        pytest.skip('needs the openmc executable')
    path = os.environ.get('OPENMC_CROSS_SECTIONS')
    if not path:
        pytest.skip('needs OPENMC_CROSS_SECTIONS')
    return openmc.data.DataLibrary.from_xml(path)


def _path(library, name, data_type='neutron'):
    entry = library.get_by_material(name, data_type)
    if entry is None:
        pytest.skip(f'{name} is not in the data library')
    return entry['path']


def _off_grid(energies, target):
    """Energies 30% and 70% of the way through the interval of energies that
    holds target"""
    energies = np.asarray(energies)
    i = int(np.clip(np.searchsorted(energies, target) - 1, 0,
                    len(energies) - 2))
    lo, hi = energies[i], energies[i + 1]
    return [lo + 0.3 * (hi - lo), lo + 0.7 * (hi - lo)]


def _tabulated_energies(lib, sab, target):
    """The incoming energies at which the secondary distributions that apply
    at target are tabulated: those of the thermal table, or the finest set
    of a neutron-producing reaction (other than elastic) that brackets
    target"""
    if sab is not None:
        return np.asarray(sab.inelastic.distribution[STR_T].energy)
    best = None
    for mt, rx in lib.reactions.items():
        if mt == 2 or rx.redundant or rx.xs[STR_T](target) <= 0.:
            continue
        for p in rx.products:
            if p.particle != 'neutron':
                continue
            for d in p.distribution:
                # Kalbach-Mann and correlated data, or the outgoing energy
                # table of uncorrelated data
                dist = getattr(d, 'energy_distribution', d)
                e = getattr(dist, 'energy', None)
                if e is None or np.ndim(e) != 1 or len(e) < 2:
                    continue
                e = np.asarray(e)
                if not e[0] < target < e[-1]:
                    continue
                i = np.searchsorted(e, target)
                if best is None or e[i] - e[i - 1] < best[0]:
                    best = (e[i] - e[i - 1], e)
    if best is None:
        pytest.skip(f'no tabulated distribution of {lib.name} brackets '
                    f'{target:g} eV')
    return best[1]


class Expected:
    """NDPP's scattering matrix per source neutron at the first collision,
    from NDPP's results for the nuclide (and thermal table)"""

    def __init__(self, lib, n, sab=None, n_sab=None):
        self.lib = lib
        self.sab = sab
        self.el_E = np.asarray(n.elastic_energy[STR_T])
        self.el = np.array([m.toarray() for m in n.elastic[STR_T]])
        if n.inelastic is not None and len(n.inelastic_energy) > 0:
            self.in_E = np.asarray(n.inelastic_energy)
            self.inel = np.array([m.toarray() for m in n.inelastic])
        else:
            self.in_E = None
        if sab is not None:
            self.th_E = np.asarray(n_sab.elastic_energy[STR_T])
            self.th = np.array([m.toarray() for m in n_sab.elastic[STR_T]])
        rx = [r for mt, r in lib.reactions.items() if not r.redundant]
        self.total = lambda E: sum(r.xs[STR_T](E) for r in rx)
        self.elastic_xs = lib.reactions[2].xs[STR_T]

    @staticmethod
    def _interp(E_grid, data, E):
        """Linear interpolation in incoming energy, as OpenMC's NDPP scoring
        does; zero outside the grid"""
        if E < E_grid[0] or E > E_grid[-1]:
            return np.zeros(data.shape[1:])
        i = int(np.clip(np.searchsorted(E_grid, E, side='right') - 1, 0,
                        len(E_grid) - 2))
        f = (E - E_grid[i]) / (E_grid[i + 1] - E_grid[i])
        return (1. - f) * data[i] + f * data[i + 1]

    def _sigma_sab(self, E):
        """Thermal scattering cross section [b], or None above the table"""
        if self.sab is None or E >= self.sab.energy_max:
            return None
        sigma = self.sab.inelastic.xs[STR_T](E)
        if self.sab.elastic is not None:
            sigma += self.sab.elastic.xs[STR_T](E)
        return sigma

    def sigma_t(self, E):
        """Total cross section [b] as OpenMC uses it: the thermal table
        replaces free-atom elastic scattering"""
        sigma_sab = self._sigma_sab(E)
        if sigma_sab is None:
            return self.total(E)
        return self.total(E) - self.elastic_xs(E) + sigma_sab

    def __call__(self, E):
        sigma_t = self.sigma_t(E)
        sigma_sab = self._sigma_sab(E)
        if sigma_sab is not None:
            row = sigma_sab * self._interp(self.th_E, self.th, E)
        else:
            row = self.elastic_xs(E) * self._interp(self.el_E, self.el, E)
        if self.in_E is not None:
            row = row + self._interp(self.in_E, self.inel, E)
        return row / sigma_t

    def time_cutoff(self, energies):
        """TIME_CUTOFF mean free times [s] at the slowest of energies"""
        return TIME_CUTOFF * max(
            1. / (DENSITY * self.sigma_t(E) * SPEED * np.sqrt(E))
            for E in energies)

    def uniform(self, lo, hi, n=4001):
        """Average over a source uniform in [lo, hi]"""
        E = np.linspace(lo, hi, n)
        rows = np.array([self(e) for e in E])
        return np.trapezoid(rows, E, axis=0) / (hi - lo)


def _run_openmc(path, nuclide, sab, source, time_cutoff, threads):
    m = openmc.Material()
    m.add_nuclide(nuclide, 1.)
    if sab is not None:
        m.add_s_alpha_beta(sab)
    m.set_density('atom/b-cm', DENSITY)
    m.temperature = T
    box = openmc.model.RectangularParallelepiped(
        -100., 100., -100., 100., -100., 100., boundary_type='reflective')
    geometry = openmc.Geometry([openmc.Cell(fill=m, region=-box)])

    s = openmc.Settings()
    s.run_mode = 'fixed source'
    s.particles = PARTICLES
    s.batches = BATCHES
    s.source = openmc.IndependentSource(
        space=openmc.stats.Point(), angle=openmc.stats.Isotropic(),
        energy=source)
    s.temperature = {'method': 'nearest', 'tolerance': 10., 'default': T}
    s.create_fission_neutrons = False
    s.photon_transport = False
    # Only the first collision is tallied (see TIME_CUTOFF)
    s.cutoff = {'time_neutron': time_cutoff}
    s.seed = 271828
    s.output = {'summary': False}

    t = openmc.Tally(name='first collision')
    t.filters = [openmc.CollisionFilter([1]), openmc.EnergyoutFilter(EDGES),
                 openmc.LegendreFilter(ORDER)]
    t.scores = ['scatter']
    t.estimator = 'analog'

    model = openmc.Model(geometry, openmc.Materials([m]), s,
                         openmc.Tallies([t]))
    sp_path = model.run(cwd=path, threads=threads, output=False)
    with openmc.StatePoint(sp_path) as sp:
        tally = sp.get_tally(name='first collision')
        shape = (len(EDGES) - 1, ORDER + 1)
        return (tally.mean.reshape(shape).copy(),
                tally.std_dev.reshape(shape).copy())


def _chi2(analog, std, expected):
    """Chi-square of the expectation against the analog tally, over the
    groups with enough counts for their batch standard deviations to be
    reliable (P0 known to 20%)"""
    p0, s0 = analog[:, :1], std[:, :1]
    mask = (std > 0.) & (s0 < 0.2 * p0)
    z = (analog[mask] - expected[mask]) / std[mask]
    return float(np.sum(z * z)), int(mask.sum()), z


@pytest.mark.openmc
@pytest.mark.parametrize('case', CASES, ids=[c.nuclide + (
    '+' + c.sab if c.sab else '') for c in CASES])
def test_first_collision(case, data_library, tmp_path):
    threads = os.cpu_count()
    lib = openmc.data.IncidentNeutron.from_hdf5(
        _path(data_library, case.nuclide))
    if STR_T not in lib.temperatures:
        pytest.skip(f'{case.nuclide} has no data at {STR_T}')
    groups = openmc.mgxs.EnergyGroups(EDGES.copy())
    # The evaluation's own temperature: '294K' is 293.6 K in ENDF/B-VII.1
    kT = lib.kTs[lib.temperatures.index(STR_T)]

    n = ndpp.Ndpp(case.nuclide, None, True, groups, 'legendre', ORDER,
                  kTs=[kT], num_threads=threads,
                  minimum_relative_threshold=0., library=lib, verbosity=0)
    n.process()
    sab = n_sab = None
    if case.sab is not None:
        sab = openmc.data.ThermalScattering.from_hdf5(
            _path(data_library, case.sab, 'thermal'))
        kT_sab = sab.kTs[sab.temperatures.index(STR_T)]
        n_sab = ndpp.Ndpp(case.sab, None, False,
                          openmc.mgxs.EnergyGroups(EDGES.copy()), 'legendre',
                          ORDER, kTs=[kT_sab], num_threads=threads,
                          minimum_relative_threshold=0., library=sab,
                          verbosity=0)
        n_sab.process()
    expected = Expected(lib, n, sab, n_sab)

    sources = []
    E0s = sorted({E0 for target in case.energies for E0 in
                  _off_grid(_tabulated_energies(lib, sab, target), target)})
    for E0 in E0s:
        sources.append((f'E0 = {E0:.6g} eV',
                        openmc.stats.Discrete([E0], [1.]), expected(E0),
                        expected.time_cutoff([E0])))
    lo, hi = case.uniform
    sources.append((f'uniform {lo:g}-{hi:g} eV', openmc.stats.Uniform(lo, hi),
                    expected.uniform(lo, hi),
                    expected.time_cutoff(np.geomspace(lo, hi, 200))))

    failures = []
    for k, (label, source, ref, cutoff) in enumerate(sources):
        run_dir = tmp_path / f'run{k}'
        run_dir.mkdir()
        analog, std = _run_openmc(run_dir, case.nuclide, case.sab, source,
                                  cutoff, threads)
        chi2, dof, z = _chi2(analog, std, ref)
        limit = dof + GATE * np.sqrt(2. * dof)
        print(f'{case.nuclide} {label}: chi2 = {chi2:.1f}, dof = {dof}, '
              f'limit {limit:.1f}, max |z| = {np.abs(z).max():.1f}')
        if not chi2 < limit:
            failures.append(f'{label}: chi2 {chi2:.1f} > {limit:.1f} '
                            f'(dof {dof}, max |z| {np.abs(z).max():.1f})')
    assert not failures, '; '.join(failures)
