"""End-to-end tests of NDPP on the synthetic per-law library.

The library (synthetic.LIBRARIES) is written to OpenMC HDF5 files with a
cross_sections.xml, processed with the ``ndpp`` command from a TOML input,
and the output file is read back with an independent reader of the
documented output format. Each library holds one distribution law, so its
results can be compared, at the incoming energies of NDPP's own grid, with
an independent reference solution (references.py). Every result of every
library is also checked against invariants that need no reference: the
normalization of each matrix, the cross section and yield sums of the
inelastic matrices, and the bounds that Legendre moments of a non-negative
distribution obey.

The runs keep every outgoing group (minimum_relative_threshold = 0) so the
results can be compared with the references exactly; the thinning of small
entries is covered by the golden outputs.

"""

import numpy as np
import pytest

import h5py
import openmc.data
from openmc.data import K_BOLTZMANN

from ndpp.cli import main
import references as ref
from synthetic import LIBRARIES, PARAMETERS, T_ROOM, write_library

# Outgoing group edges in eV: fine thermal groups, then a decade structure
EDGES = np.array([0., 0.01, 0.05, 0.1, 0.625, 1., 10., 100., 1e3, 1e4, 1e5,
                  5e5, 1e6, 2e6, 4e6, 7e6, 1e7, 1.4e7, 2e7])

# Legendre order and number of cosine bins of the two runs
ORDER = 3
BINS = 8
MUS = np.linspace(-1., 1., BINS + 1)

NEUTRON = [n for n in LIBRARIES if not n.startswith('c_')]
THERMAL = [n for n in LIBRARIES if n.startswith('c_')]

# Free-gas cutoff of Syn_elastic in multiples of kT (the default); every
# other library treats elastic scattering with the target at rest
FREEGAS_CUTOFF = 400.

# Agreement required with each kind of reference, relative to the total of
# the compared result (its P0 moments or bins summed over groups):
# adaptive quadrature references are accurate to about 1e-12 and NDPP's
# Gauss rules on tabulated intervals and closed-form spectra to about 1e-11
TOL_QUADRATURE = 1e-9
# NDPP's free-gas kernel converges to a relative tolerance of 1e-7
TOL_FREEGAS = 1e-6



# ---------------------------------------------------------------------------
# Running NDPP and reading its output
# ---------------------------------------------------------------------------

@pytest.fixture(scope='session')
def data_dir(tmp_path_factory):
    path = tmp_path_factory.mktemp('synthetic')
    write_library(path, LIBRARIES)
    return path


def _toml_list(names):
    return '[' + ', '.join(f'"{n}"' for n in names) + ']'


def _run(data_dir, scatter_format, order):
    """Process the whole library with the ndpp command; returns the path of
    the output file"""
    out = data_dir / f'ndpp_{scatter_format}.h5'
    toml = data_dir / f'{scatter_format}.toml'
    toml.write_text(f'''
cross_sections = "{data_dir / 'cross_sections.xml'}"
libraries = {_toml_list(NEUTRON)}
thermal = {_toml_list(THERMAL)}
groups = [{', '.join(repr(float(e)) for e in EDGES)}]

[scatter]
format = "{scatter_format}"
order = {order}

[settings]
minimum_relative_threshold = 0.0
freegas_cutoff = 0.0

[library.Syn_elastic]
freegas_cutoff = {FREEGAS_CUTOFF}

[output]
path = "{out}"
mode = "overwrite"
''')
    assert main([str(toml), '--threads', '4']) == 0
    return out


def _unpack(group, name, n_values):
    """Dense [energy, group, value] array of a matrix stored in the sparse
    layout of the output format (1-based group bounds, group 1 lowest)"""
    data = group[name][()]
    g_min = group[f'{name}_g_min'][()]
    g_max = group[f'{name}_g_max'][()]
    dense = np.zeros((len(g_min), len(EDGES) - 1, n_values))
    k = 0
    for i, (lo, hi) in enumerate(zip(g_min, g_max)):
        if lo == 0:
            continue
        n = (hi - lo + 1) * n_values
        dense[i, lo - 1:hi] = data[k:k + n].reshape(hi - lo + 1, n_values)
        k += n
    assert k == len(data)
    return dense


def _str(value):
    return value.decode() if isinstance(value, bytes) else str(value)


def read_output(path):
    """Read every library of an NDPP output file into dense arrays."""
    results = {}
    with h5py.File(path, 'r') as f:
        assert _str(f.attrs['filetype']) == 'ndpp'
        assert np.array_equal(f['group structure'][()], EDGES)
        fmt = _str(f.attrs['scatter_format'])
        n_values = int(f.attrs['order']) + (1 if fmt == 'legendre' else 0)
        for name, lib in f.items():
            if not isinstance(lib, h5py.Group):
                continue
            r = {'temperatures': {}}
            if 'inelastic' in lib:
                r['inelastic_energy'] = lib['inelastic_energy'][()]
                r['inelastic'] = _unpack(lib, 'inelastic', n_values)
                r['nu_inelastic'] = _unpack(lib, 'nu_inelastic', n_values)
            for strT in lib['kTs']:
                g = lib[strT]
                t = {'kT': lib['kTs'][strT][()],
                     'elastic_energy': g['elastic_energy'][()],
                     'elastic': _unpack(g, 'elastic', n_values)}
                if 'chi_energy' in g:
                    t['chi_energy'] = g['chi_energy'][()]
                    t['total_chi'] = _unpack(g, 'total_chi', 1)[..., 0]
                    t['prompt_chi'] = _unpack(g, 'prompt_chi', 1)[..., 0]
                    t['delayed_chi'] = [
                        _unpack(g['delayed_chi'], d, 1)[..., 0]
                        for d in sorted((k for k in g['delayed_chi']
                                         if not k.endswith(('_g_min',
                                                            '_g_max'))),
                                        key=int)]
                r['temperatures'][strT] = t
            results[name] = r
    return results


@pytest.fixture(scope='session')
def legendre(data_dir):
    return read_output(_run(data_dir, 'legendre', ORDER))


@pytest.fixture(scope='session')
def histogram(data_dir):
    return read_output(_run(data_dir, 'histogram', BINS))


@pytest.fixture(scope='session')
def libraries(data_dir):
    """The libraries as openmc.data reads them back from the files"""
    libs = {}
    for name in NEUTRON:
        libs[name] = openmc.data.IncidentNeutron.from_hdf5(
            data_dir / f'{name}.h5')
    for name in THERMAL:
        libs[name] = openmc.data.ThermalScattering.from_hdf5(
            data_dir / f'{name}.h5')
    # The builders fill PARAMETERS
    for build in LIBRARIES.values():
        build()
    return libs


def _pick(energies, targets):
    """Indices of the grid energies nearest (logarithmically) to each
    target"""
    idx = [int(np.argmin(np.abs(np.log(energies / t)))) for t in targets]
    return sorted(set(idx))


def _angle(histogram):
    return {'mus': MUS} if histogram else {'order': ORDER}


def _check(result, reference, tol, histogram):
    """result and reference agree to tol times the result's total"""
    total = result.sum() if histogram else result[:, 0].sum()
    err = np.abs(result - reference).max() / total
    assert err < tol, f'error {err:.3e} > {tol:.1e}'


# ---------------------------------------------------------------------------
# Comparisons with the reference solutions
# ---------------------------------------------------------------------------

def _xs(lib, mt, E):
    return lib.reactions[mt].xs[f'{T_ROOM}K'](E)


def _inelastic_reference(name, lib, E, histogram):
    """Reference (inelastic, nu_inelastic) rows of a library at E, and the
    tolerance of the comparison"""
    p = PARAMETERS.get(name, {})
    awr = lib.atomic_weight_ratio
    angle = _angle(histogram)

    def interp(x, xp, fp):
        return np.interp(x, xp, fp)

    if name == 'Syn_level':
        b = p['b']
        m = ref.twobody(E, awr, p['q'], lambda w: 0.5 * (1. + b * w), EDGES,
                        **angle)
        return _xs(lib, 51, E) * m, _xs(lib, 51, E) * m, TOL_QUADRATURE
    if name == 'Syn_continuum_lab':
        m = ref.lab_uncorrelated(
            lambda x: interp(x, p['ex'], p['ep']), p['ex'][-1],
            lambda u: interp(u, p['mx'], p['mp']), EDGES,
            energy_breaks=p['ex'][1:-1], angle_breaks=p['mx'][1:-1],
            **angle)
    elif name == 'Syn_continuum_cm':
        m = ref.center_of_mass(
            E, awr, lambda x: interp(x, p['ex'], p['ep']), p['ex'][-1],
            lambda w, x: interp(w, p['mx'], p['mp']), EDGES,
            breaks=p['ex'][1:-1], angle_breaks=p['mx'][1:-1], **angle)
    elif name == 'Syn_kalbach':
        def km(w, x):
            a = interp(x, p['ex'], p['slope'])
            r = interp(x, p['ex'], p['precompound'])
            return a / (2. * np.sinh(a)) * (np.cosh(a * w) +
                                             r * np.sinh(a * w))
        m = ref.center_of_mass(
            E, awr, lambda x: interp(x, p['ex'], p['ep']), p['ex'][-1], km,
            EDGES, breaks=p['ex'][1:-1], **angle)
    elif name == 'Syn_correlated_lab':
        values = [ref.angular(lambda u, t=t: interp(u, p['mx'], t),
                              breaks=p['mx'][1:-1], **angle)
                  for t in p['mp']]
        m = ref.lab_correlated(p['ex'], p['ep'], values, EDGES, histogram)
    elif name == 'Syn_correlated_cm':
        ex = p['ex']
        mids = ref.cdf_midpoints(ex, p['ep'])

        def pdf(w, x):
            j = min(max(np.searchsorted(ex, x, side='right') - 1, 0),
                    len(ex) - 2)
            return interp(w, p['mx'], p['mp'][j + 1 if x > mids[j] else j])
        m = ref.center_of_mass(
            E, awr, lambda x: interp(x, ex, p['ep']), ex[-1], pdf, EDGES,
            breaks=np.concatenate((ex[1:-1], mids)),
            angle_breaks=p['mx'][1:-1], **angle)
    elif name == 'Syn_nbody':
        Emax = (p['total_mass'] - 1.) / p['total_mass'] * (
            awr / (awr + 1.) * E + p['q'])
        exponent = 1.5 * p['n_particles'] - 4.
        m = ref.center_of_mass(
            E, awr, lambda x: np.sqrt(x) * (Emax - x)**exponent, Emax,
            lambda w, x: np.full_like(w, 0.5), EDGES, **angle)
        return _xs(lib, 22, E) * m, _xs(lib, 22, E) * m, TOL_QUADRATURE
    elif name == 'Syn_evaporation':
        iso = (np.full(BINS, 1. / BINS) if histogram
               else np.eye(ORDER + 1)[0])
        inel = np.zeros((len(EDGES) - 1, len(iso)))
        nu = np.zeros_like(inel)
        for mt, y, law in ((16, 2., 'evaporation'), (17, 3., 'maxwell')):
            sigma = _xs(lib, mt, E)
            if sigma == 0.:
                continue
            theta = interp(E, *p[f'theta{mt}'])
            Emax = E - p[f'u{mt}']
            if law == 'evaporation':
                def pdf(x):
                    return x * np.exp(-x / theta)
            else:
                def pdf(x):
                    return np.sqrt(x) * np.exp(-x / theta)
            m = np.outer(ref.spectrum(pdf, Emax, EDGES), iso)
            inel += sigma * m
            nu += y * sigma * m
        return inel, nu, TOL_QUADRATURE
    else:
        raise ValueError(name)
    return _xs(lib, 91, E) * m, _xs(lib, 91, E) * m, TOL_QUADRATURE


INELASTIC_LIBRARIES = ['Syn_level', 'Syn_continuum_lab', 'Syn_continuum_cm',
                       'Syn_kalbach', 'Syn_correlated_lab',
                       'Syn_correlated_cm', 'Syn_nbody', 'Syn_evaporation']


@pytest.mark.parametrize('fmt', ['legendre', 'histogram'])
@pytest.mark.parametrize('name', INELASTIC_LIBRARIES)
def test_inelastic_laws(name, fmt, libraries, request):
    results = request.getfixturevalue(fmt)[name]
    histogram = fmt == 'histogram'
    lib = libraries[name]
    # The grid starts at the threshold, where the cross section is zero, and
    # ends with a copy of the top result 0.1 eV above the top group edge
    E = results['inelastic_energy']
    # Near the threshold, 5 MeV above it, and at 12 and 20 MeV (the slower
    # histogram references at two of them)
    targets = [E[1] * 1.01, E[0] + 5e6, 1.2e7, 2e7]
    if histogram:
        targets = targets[1:3]
    for i in _pick(E[1:-1], targets):
        i += 1
        inel, nu, tol = _inelastic_reference(name, lib, E[i], histogram)
        _check(results['inelastic'][i], inel, tol, histogram)
        _check(results['nu_inelastic'][i], nu, tol, histogram)


@pytest.mark.parametrize('fmt', ['legendre', 'histogram'])
def test_elastic_target_at_rest(fmt, libraries, request):
    # Above the free-gas cutoff: two-body kinematics with the cosine PDF
    # 0.5 (1 + b(E) mu), b interpolated linearly between the tabulated
    # incoming energies (1e4 eV and 2e7 eV, where it is 0 and 0.6)
    results = request.getfixturevalue(fmt)['Syn_elastic']
    histogram = fmt == 'histogram'
    p = PARAMETERS['Syn_elastic']
    awr = libraries['Syn_elastic'].atomic_weight_ratio
    for strT, t in results['temperatures'].items():
        E = t['elastic_energy']
        targets = [100., 5e3, 1e5, 3e6, 2e7]
        if histogram:
            targets = targets[::2]
        for i in _pick(E, targets):
            assert E[i] > FREEGAS_CUTOFF * t['kT']
            b = np.interp(E[i], p['energy'], p['b'])
            m = ref.twobody(E[i], awr, 0., lambda w: 0.5 * (1. + b * w),
                            EDGES, **_angle(histogram))
            _check(t['elastic'][i], m, TOL_QUADRATURE, histogram)


def test_elastic_free_gas(legendre, libraries):
    # Below the cutoff: the free-gas kernel with a constant cross section
    # and isotropic center-of-mass scattering, by brute-force double
    # integration in the lab cosine and outgoing energy
    awr = libraries['Syn_elastic'].atomic_weight_ratio
    for strT, t in legendre['Syn_elastic']['temperatures'].items():
        E = t['elastic_energy']
        for i in _pick(E, [1e-3, 0.0253, 1.]):
            assert E[i] < FREEGAS_CUTOFF * t['kT']
            m = ref.freegas(E[i], awr, t['kT'], EDGES, ORDER)
            _check(t['elastic'][i], m, TOL_FREEGAS, False)


@pytest.mark.parametrize('fmt', ['legendre', 'histogram'])
def test_temperatures(fmt, request):
    # Syn_elastic is processed at both of its temperatures, with kT stored
    temps = request.getfixturevalue(fmt)['Syn_elastic']['temperatures']
    assert sorted(temps) == ['294K', '600K']
    for strT, t in temps.items():
        assert t['kT'] == pytest.approx(int(strT[:-1]) * K_BOLTZMANN,
                                        rel=1e-12)


def _spectrum_reference(p, lib, E):
    """Reference prompt, delayed and total fission spectra at E"""
    rx = lib.reactions[18]
    prompt, d1, d2 = rx.products
    watt, maxwell = (d.energy for d in prompt.distribution)
    a, b = watt.a(E), watt.b(E)
    theta = maxwell.theta(E)
    chi_watt = ref.spectrum(
        lambda x: np.exp(-x / a) * np.sinh(np.sqrt(b * x)), EDGES[-1], EDGES)
    chi_maxwell = ref.spectrum(
        lambda x: np.sqrt(x) * np.exp(-x / theta), EDGES[-1], EDGES)
    w = [f(E) for f in prompt.applicability]
    chi_p = w[0] * chi_watt + w[1] * chi_maxwell
    theta1 = d1.distribution[0].energy.theta(E)
    chi_d1 = ref.spectrum(lambda x: np.sqrt(x) * np.exp(-x / theta1),
                          EDGES[-1], EDGES)
    chi_d2 = ref.spectrum(lambda x: np.interp(x, p['ex'], p['ep']),
                          p['ex'][-1], EDGES, breaks=p['ex'][1:-1])
    nu_p = prompt.yield_(E)
    nu_d = [d1.yield_(E), d2.yield_(E)]
    total = (nu_p * chi_p + nu_d[0] * chi_d1 + nu_d[1] * chi_d2) / (
        nu_p + sum(nu_d))
    return chi_p, [chi_d1, chi_d2], total


def test_fission_spectra(legendre, libraries):
    # Prompt spectrum: the applicability-weighted mixture of a Watt and a
    # Maxwell spectrum; two delayed groups; total weighted by the yields
    t = legendre['Syn_fission']['temperatures'][f'{T_ROOM}K']
    p = PARAMETERS['Syn_fission']
    E = t['chi_energy']
    assert len(t['delayed_chi']) == 2
    for i in _pick(E, [1e-5, 1., 1e6, 2e7]):
        chi_p, chi_d, total = _spectrum_reference(p, libraries['Syn_fission'],
                                                  E[i])
        assert np.abs(t['prompt_chi'][i] - chi_p).max() < TOL_QUADRATURE
        for d in range(2):
            assert np.abs(t['delayed_chi'][d][i] - chi_d[d]).max() < \
                TOL_QUADRATURE
        assert np.abs(t['total_chi'][i] - total).max() < TOL_QUADRATURE


def _thermal_reference(name, lib, E, histogram):
    """Reference of the combined (elastic plus inelastic) thermal scattering
    matrix of a library at E, normalized to one"""
    p = PARAMETERS[name]
    angle = _angle(histogram)
    strT = f'{T_ROOM}K'
    n_values = BINS if histogram else ORDER + 1
    result = np.zeros((len(EDGES) - 1, n_values))
    g_in = ref.group_of(E, EDGES)

    # Elastic: no change of energy
    el_xs = lib.elastic.xs[strT]
    if name == 'c_Syn_coherent':
        edges, factors = p['bragg_edges'], p['factors']
        below = edges < E
        s = np.diff(np.concatenate(([0.], factors)))[below]
        result[g_in] += ref.discrete(1. - 2. * edges[below] / E, s / E,
                                     **angle)
    elif name == 'c_Syn_incoherent':
        c = 2. * E * p['W']

        def pdf(u):
            return c * np.exp(-c * (1. - u)) / (1. - np.exp(-2. * c))
        result[g_in] += el_xs(E) * ref.angular(pdf, **angle)
    else:
        energy, el_mu = p['energy'], p['el_mu']
        k = min(np.searchsorted(energy, E, side='right') - 1,
                len(energy) - 2)
        f = (E - energy[k]) / (energy[k + 1] - energy[k])
        mus = (1. - f) * el_mu[k] + f * el_mu[k + 1]
        # Each cosine smeared as OpenMC samples it
        result[g_in] += ref.smeared(mus, el_xs(E) / len(mus), **angle)

    # Inelastic
    inel_xs = lib.inelastic.xs[strT](E)
    if name == 'c_Syn_continuous':
        # The nearest tabulated incoming energy (the lower one at a
        # midpoint), as OpenMC samples these data
        energy = p['energy']
        i = int(np.searchsorted(energy, E))
        if i == len(energy) or (i > 0 and E - energy[i - 1] <=
                                energy[i] - E):
            i -= 1
        # OpenMC moves an outgoing energy E' sampled from that table to E:
        # E' + (E - E_i) above E_i / 2, E' (2 E / E_i - 1) below. The group
        # boundaries are mapped back to E' instead
        E_i = energy[i]
        scale = 2. * E / E_i - 1.
        lower = (EDGES < E - 0.5 * E_i) & (scale > 0.)
        edges = np.where(lower, EDGES / np.where(lower, scale, 1.),
                         EDGES - (E - E_i))
        part = ref.thermal_continuous(p['eout'][i], p['pout'][i],
                                      p['mu'][i], edges, **angle)
        total = part.sum() if histogram else part[:, 0].sum()
        result += inel_xs * part / total
    else:
        w = np.ones(len(p['frac']))
        if p['skewed']:
            w[[0, -1]] = 0.1
            w[[1, -2]] = 0.4
        w /= w.sum()
        for j, frac in enumerate(p['frac']):
            g = ref.group_of(frac * E, EDGES)
            n_mu = len(p['mu'][j])
            result[g] += ref.discrete(p['mu'][j], inel_xs * w[j] / n_mu,
                                      **angle)
    total = result.sum() if histogram else result[:, 0].sum()
    return result / total


@pytest.mark.parametrize('fmt', ['legendre', 'histogram'])
@pytest.mark.parametrize('name', THERMAL)
def test_thermal(name, fmt, libraries, request):
    t = request.getfixturevalue(fmt)[name]['temperatures'][f'{T_ROOM}K']
    histogram = fmt == 'histogram'
    E = t['elastic_energy']
    # Away from the Bragg edges, where the coherent elastic cross section
    # jumps
    for i in _pick(E, [3e-3, 0.02, 0.2, 1.5, 3.]):
        m = _thermal_reference(name, libraries[name], E[i], histogram)
        _check(t['elastic'][i], m, TOL_QUADRATURE, histogram)


# ---------------------------------------------------------------------------
# Invariants at every incoming energy of every library
# ---------------------------------------------------------------------------

def _check_bounds(m, histogram):
    """Moments of a non-negative distribution: P0 >= 0 and |P_l| <= P0 in
    every group; bins >= 0"""
    total = m.sum() if histogram else m[..., 0].sum()
    eps = 1e-12 * total
    if histogram:
        assert m.min() >= -eps
    else:
        assert m[..., 0].min() >= -eps
        assert (np.abs(m[..., 1:]) <= m[..., :1] + eps).all()


def _check_top_point(E, m):
    """Each incident-neutron table ends with a copy of its top result 0.1 eV
    above the top group edge, for interpolation at the top energy"""
    assert E[-2] == EDGES[-1]
    assert E[-1] == pytest.approx(EDGES[-1] + 0.1, abs=1e-8)
    assert np.array_equal(m[-1], m[-2])


@pytest.mark.parametrize('fmt', ['legendre', 'histogram'])
@pytest.mark.parametrize('name', list(LIBRARIES))
def test_invariants(name, fmt, libraries, request):
    results = request.getfixturevalue(fmt)[name]
    histogram = fmt == 'histogram'
    lib = libraries[name]

    def totals(m):
        return m.sum(axis=(1, 2)) if histogram else m[:, :, 0].sum(axis=1)

    # Elastic (for thermal libraries, all thermal scattering) sums to one;
    # thermal results end at the top of the data (4 eV); below the first
    # tabulated energy (1.5e-3 eV for c_Syn_continuous) they are zero
    for t in results['temperatures'].values():
        el = t['elastic']
        total = totals(el)
        if name in THERMAL:
            E = t['elastic_energy']
            assert E[-1] == lib.energy_max
            inside = E >= lib.inelastic.xs[f'{T_ROOM}K'].x[0]
            assert np.allclose(total[inside], 1., rtol=0., atol=1e-12)
            assert np.all(total[~inside] == 0.)
        else:
            assert np.allclose(total, 1., rtol=0., atol=1e-12)
            _check_top_point(t['elastic_energy'], el)
        for row in el:
            _check_bounds(row, histogram)
        if 'chi_energy' in t:
            for chi in [t['total_chi'], t['prompt_chi']] + t['delayed_chi']:
                assert np.allclose(chi.sum(axis=1), 1., rtol=0., atol=1e-12)
                assert chi.min() >= 0.
                _check_top_point(t['chi_energy'], chi)

    # The inelastic matrices sum to the inelastic cross section, and the
    # nu-inelastic ones to the cross sections times the yields
    if 'inelastic' in results:
        E = results['inelastic_energy']
        for m in (results['inelastic'], results['nu_inelastic']):
            _check_top_point(E, m)
        # A reaction contributes above its threshold, the first energy of
        # its cross section
        E = E[:-1]
        sigma = np.zeros_like(E)
        nu_sigma = np.zeros_like(E)
        for mt, rx in lib.reactions.items():
            if mt in (2, 18):
                continue
            xs = rx.xs[f'{T_ROOM}K']
            s = np.where(E > xs.x[0], xs(E), 0.)
            sigma += s
            nu_sigma += rx.products[0].yield_(E) * s
        assert np.allclose(totals(results['inelastic'][:-1]), sigma,
                           rtol=1e-10, atol=0.)
        assert np.allclose(totals(results['nu_inelastic'][:-1]), nu_sigma,
                           rtol=1e-10, atol=0.)
        for m in (results['inelastic'], results['nu_inelastic']):
            for row in m:
                if row.any():
                    _check_bounds(row, histogram)
    else:
        assert name in THERMAL or name in ('Syn_elastic', 'Syn_fission')


def test_every_library_processed(legendre, histogram):
    assert sorted(legendre) == sorted(LIBRARIES)
    assert sorted(histogram) == sorted(LIBRARIES)
