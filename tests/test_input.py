"""Tests of the TOML input file (ndpp.input) and the ndpp command
(ndpp.cli): defaults, every kind of user error, checks against the nuclear
data and the output file, and small end-to-end runs."""
import re
import textwrap
import warnings

import h5py
import numpy as np
import openmc
import openmc.data
import openmc.stats
import pytest

from ndpp.cli import main
from ndpp.ndpp import _mt_list
from ndpp.input import InputError, InputWarning, read_input, resolve_input, \
    SETTINGS_DEFAULTS

from synthetic import _elastic_only, make_thermal


def write(tmp_path, text, name='ndpp.toml'):
    path = tmp_path / name
    path.write_text(textwrap.dedent(text))
    return path


def problems(tmp_path, text):
    """The problems read_input reports for an input text."""
    with pytest.raises(InputError) as e:
        read_input(write(tmp_path, text))
    return e.value.problems


def one_problem(tmp_path, text):
    found = problems(tmp_path, text)
    assert len(found) == 1, found
    return found[0]


MINIMAL = """
libraries = ["Fe56"]
groups = "CASMO-8"
"""


# ---------------------------------------------------------------------------
# Reading the file
# ---------------------------------------------------------------------------

def test_minimal_input_defaults(tmp_path):
    inp = read_input(write(tmp_path, MINIMAL))
    assert inp.particle == 'neutron'
    assert inp.cross_sections is None
    assert inp.libraries == ['Fe56']
    assert inp.thermal == []
    assert inp.temperatures == 'all'
    assert inp.temperature_tolerance == 50.
    assert inp.groups == 'CASMO-8'
    assert np.array_equal(inp.group_edges,
                          openmc.mgxs.GROUP_STRUCTURES['CASMO-8'])
    assert (inp.scatter_format, inp.order) == ('legendre', 5)
    assert inp.settings == SETTINGS_DEFAULTS
    assert inp.library_settings == {}
    assert inp.output_path == str((tmp_path / 'ndpp_lib.h5').resolve())
    assert inp.output_mode == 'append'
    assert inp.threads is None
    assert inp.verbosity == 1


def test_full_input(tmp_path):
    inp = read_input(write(tmp_path, """
        particle = "neutron"
        cross_sections = "data/cross_sections.xml"
        libraries = "all"
        thermal = ["c_H_in_H2O"]
        temperatures = [294, 600.0]
        temperature_tolerance = 5
        groups = [0.0, 0.625, 2.0e7]

        [scatter]
        format = "histogram"
        order = 16

        [settings]
        grid_tolerance = 1e-4
        minimum_relative_threshold = 0
        freegas_cutoff = inf
        thermal_interpolation = "linear"

        [output]
        path = "out/lib.h5"
        mode = "overwrite"

        [run]
        threads = 3
        verbosity = 0

        [library.U238]
        freegas_cutoff = 0.0
        temperatures = [600]
        """))
    assert inp.cross_sections == str(tmp_path / 'data' / 'cross_sections.xml')
    assert inp.libraries == 'all'
    assert inp.temperatures == [294., 600.]
    assert inp.groups is None
    assert np.array_equal(inp.group_edges, [0., 0.625, 2e7])
    assert (inp.scatter_format, inp.order) == ('histogram', 16)
    assert inp.settings == {'grid_tolerance': 1e-4,
                            'minimum_relative_threshold': 0.,
                            'freegas_cutoff': np.inf,
                            'thermal_interpolation': 'linear'}
    assert inp.library_settings == {
        'U238': {'freegas_cutoff': 0., 'temperatures': [600.]}}
    assert inp.output_path == str(tmp_path / 'out' / 'lib.h5')
    assert (inp.output_mode, inp.threads, inp.verbosity) == \
        ('overwrite', 3, 0)


def test_home_and_environment_in_paths(tmp_path, monkeypatch):
    monkeypatch.setenv('NDPP_TEST_DIR', str(tmp_path / 'x'))
    inp = read_input(write(tmp_path, MINIMAL + """
        cross_sections = "$NDPP_TEST_DIR/cross_sections.xml"
        """.replace('\n        ', '\n')))
    assert inp.cross_sections == str(tmp_path / 'x' / 'cross_sections.xml')


def test_missing_file(tmp_path):
    with pytest.raises(InputError, match='does not exist'):
        read_input(tmp_path / 'nope.toml')


def test_folder_given(tmp_path):
    with pytest.raises(InputError, match='folder'):
        read_input(tmp_path)


def test_bad_toml_syntax(tmp_path):
    msg = one_problem(tmp_path, 'libraries = ["Fe56"\ngroups = "CASMO-8"\n')
    assert 'not valid TOML' in msg and 'line' in msg


def test_all_problems_reported_together(tmp_path):
    found = problems(tmp_path, """
        libraries = "Fe56"
        groups = "CASMO-7"
        [scatter]
        order = 11
        [run]
        threads = 0
        """)
    assert len(found) == 4
    with pytest.raises(InputError) as e:
        read_input(write(tmp_path, 'groups = 1\n'))
    assert str(e.value).startswith(str(tmp_path / 'ndpp.toml') +
                                   ' has 2 problems:')


@pytest.mark.parametrize('text, expected', [
    # Unknown keys and tables, with hints
    (MINIMAL + 'librarys = ["U235"]\n', "Did you mean 'libraries'?"),
    (MINIMAL + 'order = 3\n', 'belongs in [scatter]'),
    (MINIMAL + 'threads = 3\n', 'belongs in [run]'),
    (MINIMAL + '[setings]\ngrid_tolerance = 1e-3\n', "Did you mean "
     "'settings'?"),
    (MINIMAL + '[settings]\ntoleranse = 1e-3\n', "Did you mean "
     "'grid_tolerance'?"),
    (MINIMAL + '[settings]\nthreads = 2\n', 'belongs in [run]'),
    (MINIMAL + '[run]\nverbose = 2\n', "Did you mean 'verbosity'?"),
    (MINIMAL + '[output]\nfile = "a.h5"\n', "Unknown key 'file' in "
     "[output]"),
    (MINIMAL + 'scatter = 5\n', "'scatter' must be a table"),
    ('libraries = ["Fe56"]\n[groups]\nneutron = "CASMO-8"\n',
     "'groups' must be a value, not a table"),
    (MINIMAL + 'version = 1\n', "Unknown key 'version'"),
    # Particle
    (MINIMAL + 'particle = "photon"\n', 'not supported yet'),
    (MINIMAL + 'particle = "neutrons"\n', "Did you mean 'neutron'?"),
    (MINIMAL + 'particle = 1\n', 'particle must be one of'),
    # Cross sections
    (MINIMAL + 'cross_sections = 3\n', 'cross_sections must be the path'),
    (MINIMAL + 'cross_sections = ""\n', 'cross_sections must be the path'),
    # Library lists
    ('libraries = "Fe56"\ngroups = "CASMO-8"\n', 'write libraries = '
     '["Fe56"]'),
    ('libraries = "ALL"\ngroups = "CASMO-8"\n', 'lower case'),
    ('libraries = [1]\ngroups = "CASMO-8"\n', 'only library names'),
    ('libraries = 5\ngroups = "CASMO-8"\n', 'not an integer'),
    ('libraries = ["all", "Fe56"]\ngroups = "CASMO-8"\n', 'together with'),
    ('libraries = ["Fe56", "Fe56"]\ngroups = "CASMO-8"\n', 'more than '
     'once'),
    ('thermal = ["c_H", "c_H"]\ngroups = "CASMO-8"\n', 'more than once'),
    ('groups = "CASMO-8"\n', 'No libraries to process'),
    ('libraries = []\nthermal = []\ngroups = "CASMO-8"\n', 'both empty'),
    # Temperatures
    (MINIMAL + 'temperatures = "room"\n', 'must be "all" or an array'),
    (MINIMAL + 'temperatures = []\n', 'not an empty array'),
    (MINIMAL + 'temperatures = [294, -1]\n', '-1 is not one'),
    (MINIMAL + 'temperatures = [294, "600"]\n', 'is not one'),
    (MINIMAL + 'temperatures = [294, nan]\n', 'is not one'),
    (MINIMAL + 'temperatures = [294, 294.0]\n', 'more than once'),
    (MINIMAL + 'temperature_tolerance = -1\n', 'out of range'),
    (MINIMAL + 'temperature_tolerance = inf\n', 'must be finite'),
    (MINIMAL + 'temperature_tolerance = "1"\n', 'must be a number'),
    # Groups
    ('libraries = ["Fe56"]\n', 'groups is required'),
    ('libraries = ["Fe56"]\ngroups = "casmo-70"\n', "Did you mean "
     "'CASMO-70'?"),
    ('libraries = ["Fe56"]\ngroups = "CASMO-71"\n', 'ndpp --list-groups'),
    ('libraries = ["Fe56"]\ngroups = [1.0]\n', 'at least two edges'),
    ('libraries = ["Fe56"]\ngroups = [1.0, 0.5]\n', 'strictly increasing'),
    ('libraries = ["Fe56"]\ngroups = [1.0, 1.0]\n', 'strictly increasing'),
    ('libraries = ["Fe56"]\ngroups = [-1.0, 1.0]\n', 'is not one'),
    ('libraries = ["Fe56"]\ngroups = [0.0, true]\n', 'is not one'),
    ('libraries = ["Fe56"]\ngroups = [0.0, inf]\n', 'is not one'),
    ('libraries = ["Fe56"]\ngroups = 70\n', 'not an integer'),
    # [scatter]
    (MINIMAL + '[scatter]\nformat = "tabular"\n', 'choose one of'),
    (MINIMAL + '[scatter]\norder = 2.0\n', 'must be an integer'),
    (MINIMAL + '[scatter]\norder = true\n', 'must be an integer'),
    (MINIMAL + '[scatter]\norder = 11\n', 'Legendre order must be from 0 '
     'to 10'),
    (MINIMAL + '[scatter]\norder = -1\n', 'Legendre order'),
    (MINIMAL + '[scatter]\nformat = "histogram"\norder = 0\n', 'histogram '
     'bins must be from 1 to 32'),
    (MINIMAL + '[scatter]\nformat = "histogram"\norder = 33\n', 'from 1 '
     'to 32'),
    # [settings]
    (MINIMAL + '[settings]\ngrid_tolerance = 0\n', 'greater than 0'),
    (MINIMAL + '[settings]\ngrid_tolerance = 1\n', 'less than 1'),
    (MINIMAL + '[settings]\ngrid_tolerance = nan\n', 'must be a number'),
    (MINIMAL + '[settings]\ngrid_tolerance = "1e-3"\n', 'not a string'),
    (MINIMAL + '[settings]\nminimum_relative_threshold = -1e-6\n',
     'out of range'),
    (MINIMAL + '[settings]\nfreegas_cutoff = -1\n', 'out of range'),
    (MINIMAL + '[settings]\nfreegas_cutoff = -inf\n', 'must be finite'),
    (MINIMAL + '[settings]\nthermal_interpolation = "cubic"\n',
     'choose one of'),
    # [library.<name>]
    (MINIMAL + 'library = 3\n', "'library' must be a table"),
    (MINIMAL + '[library]\nFe56 = 3\n', 'library.Fe56 must be a table'),
    (MINIMAL + '[library.Fe56]\ngroups = "CASMO-2"\n', "Unknown key "
     "'groups' in [library.Fe56]"),
    (MINIMAL + '[library.Fe56]\n', 'is empty'),
    (MINIMAL + '[library.Fe56]\ntemperatures = [-5]\n', 'is not one'),
    (MINIMAL + '[library.Fe56]\nfreegas_cutoff = "inf"\n', 'not a string'),
    # [output]
    (MINIMAL + '[output]\npath = 5\n', 'output.path must be'),
    (MINIMAL + '[output]\nmode = "w"\n', 'choose one of'),
    # [run]
    (MINIMAL + '[run]\nthreads = 0\n', 'positive integer'),
    (MINIMAL + '[run]\nthreads = "ALL"\n', 'positive integer'),
    (MINIMAL + '[run]\nthreads = true\n', 'positive integer'),
    (MINIMAL + '[run]\nthreads = 2.0\n', 'positive integer'),
    (MINIMAL + '[run]\nverbosity = 3\n', 'must be 0, 1 or 2'),
])
def test_user_errors(tmp_path, text, expected):
    found = problems(tmp_path, text)
    assert any(expected in p for p in found), found


def test_valid_edge_values(tmp_path):
    # Values at the edges of their ranges are accepted
    inp = read_input(write(tmp_path, MINIMAL + """
        temperature_tolerance = 0
        [scatter]
        order = 10
        [settings]
        freegas_cutoff = 0
        minimum_relative_threshold = 0.0
        [run]
        threads = "all"
        verbosity = 2
        """.replace('\n        ', '\n')))
    assert inp.order == 10 and inp.settings['freegas_cutoff'] == 0.
    inp = read_input(write(tmp_path, MINIMAL + """
        [scatter]
        format = "histogram"
        order = 32
        """.replace('\n        ', '\n')))
    assert inp.order == 32


# ---------------------------------------------------------------------------
# Checking against the nuclear data and the output file
# ---------------------------------------------------------------------------

@pytest.fixture(scope='module')
def data_dir(tmp_path_factory):
    """A cross_sections.xml with one neutron (Fe56, tabulated at 294 K and
    600 K) and one thermal (c_Synth, 294 K) library."""
    path = tmp_path_factory.mktemp('data')
    tabular_c = getattr(openmc.stats.Tabular, 'c', None)
    if tabular_c is None:
        # The synthetic distributions are not normalized by reading, so
        # give them the CDF that writing to HDF5 needs
        openmc.stats.Tabular.c = property(lambda self: self.cdf())
    try:
        fe = _elastic_only(55.45)[0]
        fe600 = _elastic_only(55.45, T=600)[0]
        fe.kTs += fe600.kTs
        fe.energy['600K'] = fe600.energy['600K']
        fe.reactions[2].xs['600K'] = fe600.reactions[2].xs['600K']
        fe.export_to_hdf5(path / 'Fe56.h5', 'w')
        make_thermal(True).export_to_hdf5(path / 'c_Synth.h5', 'w')
    finally:
        if tabular_c is None:
            del openmc.stats.Tabular.c
    library = openmc.data.DataLibrary()
    library.register_file(path / 'Fe56.h5')
    library.register_file(path / 'c_Synth.h5')
    library.export_to_xml(path / 'cross_sections.xml')
    return path


# Fast processing options for the end-to-end runs
FAST = """
[scatter]
order = 1
[settings]
grid_tolerance = 0.05
freegas_cutoff = 0.0
"""


def data_input(tmp_path, data_dir, text):
    return write(tmp_path, f'cross_sections = "{data_dir}/'
                 f'cross_sections.xml"\n' + textwrap.dedent(text))


def resolve(tmp_path, data_dir, text):
    return resolve_input(read_input(data_input(tmp_path, data_dir, text)))


def resolve_problems(tmp_path, data_dir, text):
    with pytest.raises(InputError) as e:
        resolve(tmp_path, data_dir, text)
    return e.value.problems


def test_resolve(tmp_path, data_dir):
    plan = resolve(tmp_path, data_dir, """
        libraries = "all"
        thermal = "all"
        groups = "CASMO-8"
        [library.Fe56]
        grid_tolerance = 1e-2
        """)
    assert [(p.name, p.kind) for p in plan.libraries] == \
        [('Fe56', 'neutron'), ('c_Synth', 'thermal')]
    assert plan.libraries[0].temperatures == ['294K', '600K']
    assert plan.libraries[0].options == {'tolerance': 1e-2}
    assert plan.libraries[1].temperatures == ['294K']
    lib = plan.library()
    assert lib.names == ['Fe56', 'c_Synth']
    assert lib.library_options['Fe56']['tolerance'] == 1e-2
    assert len(lib.library_options['Fe56']['kTs']) == 2
    assert 'Fe56' in plan.summary() and 'tolerance=0.01' in plan.summary()


def test_temperature_matching(tmp_path, data_dir):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        plan = resolve(tmp_path, data_dir, """
            libraries = ["Fe56"]
            thermal = ["c_Synth"]
            temperatures = [300, 590, 450]
            groups = "CASMO-8"
            """)
    # 300 K matches 294 K and 590 K matches 600 K (both within 50 K); no
    # library has 450 K, and c_Synth has no 600 K
    assert plan.libraries[0].temperatures == ['294K', '600K']
    assert plan.libraries[1].temperatures == ['294K']
    messages = [str(w.message) for w in caught
                if issubclass(w.category, InputWarning)]
    assert len(messages) == 3
    assert any('Fe56' in m and '450 K' in m for m in messages)
    assert any('c_Synth' in m and '590 K' in m and 'nearest is 294K' in m
               for m in messages)


def test_per_library_temperatures(tmp_path, data_dir):
    plan = resolve(tmp_path, data_dir, """
        libraries = ["Fe56"]
        groups = "CASMO-8"
        [library.Fe56]
        temperatures = [600]
        """)
    assert plan.libraries[0].temperatures == ['600K']


def test_library_with_no_temperature_is_skipped(tmp_path, data_dir):
    with pytest.warns(InputWarning) as caught:
        plan = resolve(tmp_path, data_dir, """
            libraries = ["Fe56"]
            thermal = ["c_Synth"]
            groups = "CASMO-8"
            [library.c_Synth]
            temperatures = [1000]
            """)
    assert [p.name for p in plan.libraries] == ['Fe56']
    messages = [str(w.message) for w in caught]
    assert 'c_Synth has no temperature within 50 K of 1000 K' in messages[0]
    assert 'c_Synth has none of the requested temperatures' in messages[1]


def test_nothing_left_to_process(tmp_path, data_dir):
    with pytest.warns(InputWarning):
        found = resolve_problems(tmp_path, data_dir, """
            libraries = ["Fe56"]
            temperatures = [1000]
            groups = "CASMO-8"
            """)
    assert 'nothing to process' in found[0]


def test_setting_with_no_effect_warns(tmp_path, data_dir):
    with pytest.warns(InputWarning, match='freegas_cutoff has no effect'):
        resolve(tmp_path, data_dir, """
            thermal = ["c_Synth"]
            groups = "CASMO-8"
            [library.c_Synth]
            freegas_cutoff = 0.0
            """)
    with pytest.warns(InputWarning, match='thermal_interpolation has no '
                      'effect'):
        resolve(tmp_path, data_dir, """
            libraries = ["Fe56"]
            groups = "CASMO-8"
            [library.Fe56]
            thermal_interpolation = "linear"
            """)


@pytest.mark.parametrize('text, expected', [
    ('libraries = ["Fe55"]\n', "Fe55 (in libraries) is not in"),
    ('libraries = ["Fe55"]\n', "Did you mean 'Fe56'?"),
    ('libraries = ["c_Synth"]\n', 'c_Synth is a thermal library, not an '
     'neutron one; list it under thermal'),
    ('thermal = ["Fe56"]\n', 'Fe56 is a neutron library, not a thermal '
     'one; list it under libraries'),
    ('libraries = ["Fe56"]\n[library.U238]\ngrid_tolerance = 0.1\n',
     '[library.U238] is set, but U238 is not in libraries or thermal'),
])
def test_names_checked_against_data(tmp_path, data_dir, text, expected):
    found = resolve_problems(tmp_path, data_dir, 'groups = "CASMO-8"\n' +
                             text)
    assert any(expected in p for p in found), found


def test_cross_sections_problems(tmp_path, monkeypatch):
    path = write(tmp_path, MINIMAL)
    monkeypatch.delitem(openmc.config, 'cross_sections', raising=False)
    with pytest.raises(InputError, match='OPENMC_CROSS_SECTIONS'):
        resolve_input(read_input(path))

    path = write(tmp_path, MINIMAL + 'cross_sections = "nope.xml"\n')
    with pytest.raises(InputError, match='does not exist'):
        resolve_input(read_input(path))

    (tmp_path / 'bad.xml').write_text('<cross_sections><library')
    path = write(tmp_path, MINIMAL + 'cross_sections = "bad.xml"\n')
    with pytest.raises(InputError, match='cannot be read'):
        resolve_input(read_input(path))


def test_missing_data_file(tmp_path, data_dir):
    library = openmc.data.DataLibrary()
    library.libraries.append({'path': str(tmp_path / 'gone.h5'),
                              'type': 'neutron', 'materials': ['Gone']})
    library.export_to_xml(tmp_path / 'cross_sections.xml')
    path = write(tmp_path, 'cross_sections = "cross_sections.xml"\n'
                 'libraries = ["Gone"]\ngroups = "CASMO-8"\n')
    with pytest.raises(InputError, match='data file of Gone.*does not '
                       'exist'):
        resolve_input(read_input(path))


def test_output_problems(tmp_path, data_dir):
    base = 'libraries = ["Fe56"]\ngroups = "CASMO-8"\n'
    found = resolve_problems(tmp_path, data_dir, base + '[output]\npath = '
                             '"no/such/folder/lib.h5"\n')
    assert 'does not exist' in found[0]

    found = resolve_problems(tmp_path, data_dir, base + '[output]\npath = '
                             '"."\n')
    assert 'is a folder' in found[0]

    (tmp_path / 'exists.h5').write_text('not HDF5')
    found = resolve_problems(tmp_path, data_dir, base + '[output]\npath = '
                             '"exists.h5"\nmode = "new"\n')
    assert 'already exists' in found[0]
    found = resolve_problems(tmp_path, data_dir, base + '[output]\npath = '
                             '"exists.h5"\n')
    assert 'not an HDF5 file' in found[0]
    # Overwriting replaces whatever is there
    resolve(tmp_path, data_dir, base + '[output]\npath = "exists.h5"\n'
            'mode = "overwrite"\n')

    with h5py.File(tmp_path / 'other.h5', 'w') as f:
        f.attrs['filetype'] = np.bytes_('data_neutron')
    found = resolve_problems(tmp_path, data_dir, base + '[output]\npath = '
                             '"other.h5"\n')
    assert 'not an NDPP library' in found[0]


# ---------------------------------------------------------------------------
# The ndpp command
# ---------------------------------------------------------------------------

def test_list_groups(capsys):
    assert main(['--list-groups']) == 0
    out = capsys.readouterr().out
    assert 'CASMO-70' in out and '70 groups' in out


def test_no_input_given(capsys):
    with pytest.raises(SystemExit) as e:
        main([])
    assert e.value.code == 2
    assert 'give an input file' in capsys.readouterr().err


def test_bad_threads_option(tmp_path, capsys):
    with pytest.raises(SystemExit) as e:
        main([str(write(tmp_path, MINIMAL)), '--threads', '0'])
    assert e.value.code == 2


def test_errors_exit_with_status_2(tmp_path, capsys):
    path = write(tmp_path, 'libraries = "Fe56"\n')
    assert main([str(path)]) == 2
    err = capsys.readouterr().err
    assert err.startswith('ndpp: error: ')
    assert 'has 2 problems' in err


def test_check_and_overrides(tmp_path, data_dir, capsys):
    path = data_input(tmp_path, data_dir, """
        libraries = ["Fe56"]
        temperatures = [294, 450]
        groups = "CASMO-8"
        """)
    assert main([str(path), '--check', '--threads', '3', '--output',
                 str(tmp_path / 'x.h5')]) == 0
    captured = capsys.readouterr()
    assert 'ndpp: warning: Fe56 has no temperature within 50 K of 450 K' \
        in captured.err
    assert 'Threads:         3 (3)' in captured.out
    assert str(tmp_path / 'x.h5') in captured.out
    assert 'nothing was processed' in captured.out
    assert not (tmp_path / 'x.h5').exists()


def test_run_and_append(tmp_path, data_dir, capsys):
    path = data_input(tmp_path, data_dir, """
        libraries = ["Fe56"]
        thermal = ["c_Synth"]
        temperatures = [294]
        groups = [1e-5, 1.0, 2e7]
        """ + FAST)
    assert main([str(path)]) == 0
    out = capsys.readouterr().out
    assert 'Evaluating Fe56' in out and 'Evaluating c_Synth' in out
    with h5py.File(tmp_path / 'ndpp_lib.h5', 'r') as f:
        assert set(f) == {'Fe56', 'c_Synth', 'group structure'}
        assert list(f['Fe56']['kTs']) == ['294K']
        record = f['Fe56'].attrs['input']
        assert '"libraries": ["Fe56"]' in record
        assert '"freegas_cutoff": 0.0' in record

    # Running again appends nothing: both libraries are already there
    assert main([str(path), '--check']) == 0
    assert capsys.readouterr().out.count('[already in output, skipped]') \
        == 2
    assert main([str(path)]) == 0
    assert capsys.readouterr().out.count('Bypassing') == 2

    # Appending with different options is refused before processing
    text = path.read_text().replace('order = 1', 'order = 2')
    path.write_text(text)
    assert main([str(path)]) == 2
    assert 'different order' in capsys.readouterr().err


def test_run_quietly(tmp_path, data_dir, capsys):
    path = data_input(tmp_path, data_dir, """
        thermal = ["c_Synth"]
        groups = [1e-5, 1.0, 2e7]
        [run]
        verbosity = 0
        """ + FAST.replace('freegas_cutoff = 0.0', ''))
    assert main([str(path)]) == 0
    assert capsys.readouterr().out == ''
    assert (tmp_path / 'ndpp_lib.h5').exists()


def test_run_verbosely(tmp_path, data_dir, capsys):
    # Verbosity 2 names each step (the kind of data, its reactions and its
    # temperature) with its wall time, and each library's total time
    path = data_input(tmp_path, data_dir, """
        libraries = ["Fe56"]
        thermal = ["c_Synth"]
        temperatures = [294]
        groups = [1e-5, 1.0, 2e7]
        [run]
        verbosity = 2
        """ + FAST)
    assert main([str(path)]) == 0
    out = capsys.readouterr().out
    assert re.search(r'  Elastic scattering \(MT 2\) at 294K \.\.\. '
                     r'\d+\.\d s\n', out)
    assert re.search(r'  Thermal scattering at 294K \.\.\. \d+\.\d s\n', out)
    assert re.search(r'  Fe56 written \(\d+\.\d s\)\n', out)


@pytest.mark.parametrize('mts, expected', [
    ([2], 'MT 2'),
    ([91, 16, 17, 51, 52, 53], 'MT 16-17, 51-53, 91'),
    ([18, 19, 20, 21, 38], 'MT 18-21, 38'),
])
def test_mt_list(mts, expected):
    assert _mt_list(mts) == expected
