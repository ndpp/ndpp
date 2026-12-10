"""Reading and checking NDPP's TOML input file.

An NDPP run is described by one TOML file (by convention ``ndpp.toml``),
parsed with the standard library's :mod:`tomllib`. Reading it happens in two
steps, so that mistakes are reported before any nuclear data is processed:

1. :func:`read_input` parses the file and checks every key against the input
   format: unknown keys and tables, wrong types and out-of-range values are
   all collected and reported together in one :class:`InputError`. No
   nuclear data is touched.
2. :func:`resolve_input` checks the request against the data: it reads the
   ``cross_sections.xml`` file, expands ``"all"``, checks that every library
   exists and has the right type, matches the requested temperatures to the
   tabulated ones and checks the output file. It returns a :class:`RunPlan`,
   which builds the :class:`ndpp.NdppLibrary` that does the work.

Problems that stop the run raise :class:`InputError`; problems that only
leave something out (a temperature a library does not have, an option with
no effect on a library) are reported with an :class:`InputWarning`, so that
nothing is skipped silently.

"""

from dataclasses import dataclass, field
import difflib
import json
import math
import os
from pathlib import Path
import tomllib
import warnings

import h5py
import numpy as np

import openmc
import openmc.data
import openmc.mgxs
from openmc.data import K_BOLTZMANN
from openmc.mgxs import EnergyGroups

from . import NDPP_FILETYPE
from .ndpp import _SCATTER_REPRESENTATION, _MAX_LEGENDRE_ORDER, \
    _MAX_HISTOGRAM_BINS, _THERMAL_INTERPOLATION
from .ndpplibrary import NdppLibrary, _mismatched_options


# Incident particles that can be processed, and those that are planned
PARTICLES = ('neutron',)
_FUTURE_PARTICLES = ('photon',)

# Output modes and the h5py file modes they correspond to
OUTPUT_MODES = {'append': 'a', 'overwrite': 'w', 'new': 'x'}

# Keys of the [settings] table and their defaults (a freegas_cutoff of None
# means 400, or infinity for nuclides lighter than a neutron)
SETTINGS_DEFAULTS = {
    'grid_tolerance': 1.e-3,
    'minimum_relative_threshold': 1.e-6,
    'freegas_cutoff': None,
    'thermal_interpolation': 'nearest',
}

# Keys allowed at the top level of the file
_TOP_KEYS = ('particle', 'cross_sections', 'libraries', 'thermal',
             'temperatures', 'temperature_tolerance', 'groups')

# Tables and the keys allowed in each ([library] holds one table per name)
_TABLES = {
    'scatter': ('format', 'order'),
    'settings': tuple(SETTINGS_DEFAULTS),
    'output': ('path', 'mode'),
    'run': ('threads', 'verbosity'),
    'library': (),
}

# Keys allowed in a [library.<name>] table
_LIBRARY_KEYS = tuple(SETTINGS_DEFAULTS) + ('temperatures',)

# Settings that only affect one kind of library
_NEUTRON_ONLY = ('freegas_cutoff',)
_THERMAL_ONLY = ('thermal_interpolation',)

# [settings] keys and the NdppLibrary options they set
_LIBRARY_OPTION_NAMES = {
    'grid_tolerance': 'tolerance',
    'minimum_relative_threshold': 'minimum_relative_threshold',
    'freegas_cutoff': 'freegas_cutoff',
    'thermal_interpolation': 'thermal_interpolation',
}

# Largest verbosity level
_MAX_VERBOSITY = 2


def _temperature_name(kT):
    """Name of a temperature in an OpenMC library, e.g. '294K'."""
    return f"{int(round(kT / K_BOLTZMANN))}K"


class InputError(Exception):
    """Problems in an NDPP input file that stop the run.

    Parameters
    ----------
    source : str
        Name of the input (usually its path), used in the message
    problems : list of str
        Every problem found, each a complete sentence

    Attributes
    ----------
    source : str
        Name of the input
    problems : list of str
        Every problem found

    """

    def __init__(self, source, problems):
        self.source = source
        self.problems = list(problems)
        super().__init__(str(self))

    def __str__(self):
        n = len(self.problems)
        head = f"{self.source} has {n} problem{'s' if n > 1 else ''}:"
        return '\n'.join([head] + [f"  - {p}" for p in self.problems])


class InputWarning(UserWarning):
    """Something in an NDPP input file that is left out or has no effect,
    but does not stop the run."""


@dataclass
class Input:
    """The contents of an NDPP input file, checked and with defaults filled
    in. Paths are absolute; library names and temperatures are not yet
    checked against the nuclear data (see :func:`resolve_input`).

    Attributes
    ----------
    source : str
        Where the input came from (its path), for messages
    particle : str
        Incident particle of every library
    cross_sections : str or None
        Path of the OpenMC cross_sections.xml file; None means
        ``openmc.config['cross_sections']``
    libraries : 'all' or list of str
        Incident-particle libraries to process
    thermal : 'all' or list of str
        Thermal scattering libraries to process
    temperatures : 'all' or list of float
        Temperatures to process, in K
    temperature_tolerance : float
        Largest allowed gap, in K, between a requested and a tabulated
        temperature
    groups : str or None
        Name of the group structure, if one from
        :data:`openmc.mgxs.GROUP_STRUCTURES` was given
    group_edges : numpy.ndarray
        Outgoing group edges in eV
    scatter_format : {'legendre', 'histogram'}
        Angular representation of the scattering matrices
    order : int
        Legendre order or number of histogram bins
    settings : dict
        Library-wide [settings] values, keyed as in
        :data:`SETTINGS_DEFAULTS`
    library_settings : dict of str to dict
        Per-library [library.<name>] values, keyed by library name
    output_path : str
        Path of the HDF5 library to write
    output_mode : {'append', 'overwrite', 'new'}
        How an existing output file is treated
    threads : int or None
        Number of threads; None means all available
    verbosity : int
        Amount of progress output (0, 1 or 2)

    """

    source: str
    particle: str = 'neutron'
    cross_sections: str | None = None
    libraries: str | list = field(default_factory=list)
    thermal: str | list = field(default_factory=list)
    temperatures: str | list = 'all'
    temperature_tolerance: float = 50.
    groups: str | None = None
    group_edges: np.ndarray | None = None
    scatter_format: str = 'legendre'
    order: int = 5
    settings: dict = field(default_factory=lambda: dict(SETTINGS_DEFAULTS))
    library_settings: dict = field(default_factory=dict)
    output_path: str = 'ndpp_lib.h5'
    output_mode: str = 'append'
    threads: int | None = None
    verbosity: int = 1

    def to_dict(self):
        """The input as a dictionary of plain values, for recording in the
        output file (infinity is written as the string 'inf')."""
        def plain(value):
            if isinstance(value, float) and math.isinf(value):
                return 'inf'
            if isinstance(value, dict):
                return {k: plain(v) for k, v in value.items()}
            if isinstance(value, (list, tuple, np.ndarray)):
                return [plain(v) for v in value]
            if isinstance(value, np.generic):
                return value.item()
            return value

        return {
            'particle': self.particle,
            'cross_sections': self.cross_sections,
            'libraries': plain(self.libraries),
            'thermal': plain(self.thermal),
            'temperatures': plain(self.temperatures),
            'temperature_tolerance': self.temperature_tolerance,
            'groups': self.groups,
            'group_edges': plain(self.group_edges),
            'scatter': {'format': self.scatter_format, 'order': self.order},
            'settings': plain(self.settings),
            'library': plain(self.library_settings),
            'output': {'path': self.output_path, 'mode': self.output_mode},
            'run': {'threads': self.threads, 'verbosity': self.verbosity},
        }


class _Checker:
    """Collects problems while an input file is checked."""

    def __init__(self, source):
        self.source = source
        self.problems = []

    def problem(self, message):
        self.problems.append(message)

    def done(self):
        if self.problems:
            raise InputError(self.source, self.problems)


def _suggest(word, candidates):
    """A ' Did you mean ...?' hint naming the closest candidate, or ''."""
    close = difflib.get_close_matches(word, list(candidates), n=1,
                                      cutoff=0.6)
    return f" Did you mean '{close[0]}'?" if close else ''


def _type_name(value):
    """How a TOML value's type is described in messages."""
    if isinstance(value, bool):
        return 'a boolean'
    if isinstance(value, int):
        return 'an integer'
    if isinstance(value, float):
        return 'a number'
    if isinstance(value, str):
        return 'a string'
    if isinstance(value, list):
        return 'an array'
    if isinstance(value, dict):
        return 'a table'
    return type(value).__name__


def _is_number(value):
    """Whether a TOML value is a number (booleans are not)."""
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _show(value):
    """A value as it would be written in TOML, for messages."""
    if isinstance(value, str):
        return f'"{value}"'
    if isinstance(value, bool):
        return 'true' if value else 'false'
    return repr(value)


def _resolve_path(value, base):
    """A path from the input file: ~ and environment variables expanded,
    and a relative path taken relative to the input file's folder."""
    path = Path(os.path.expandvars(os.path.expanduser(value)))
    if not path.is_absolute():
        path = base / path
    return str(path.resolve())


def _check_unknown_keys(table, allowed, where, check, elsewhere=None):
    """Report each key of a table that is not allowed there, with a hint
    when the key is misspelt or belongs in another table."""
    for key in table:
        if key in allowed:
            continue
        hint = ''
        if elsewhere and key in elsewhere:
            hint = f" It belongs in {elsewhere[key]}."
        else:
            hint = _suggest(key, allowed)
        check.problem(f"Unknown key '{key}' in {where}.{hint}")


def _key_locations():
    """Where each key of the format belongs, for 'belongs in' hints."""
    places = {key: 'the top level (before any [table])' for key in _TOP_KEYS}
    for table, keys in _TABLES.items():
        for key in keys:
            places[key] = f'[{table}]'
    return places


def _check_name_list(value, key, check):
    """Check a list of library names (or "all"); returns it, or None."""
    if isinstance(value, str):
        if value == 'all':
            return 'all'
        if value.lower() == 'all':
            check.problem(f'{key} = {_show(value)} is not valid; write "all" '
                          'in lower case.')
        else:
            check.problem(f'{key} must be an array of library names or '
                          f'"all", not a single string; write {key} = '
                          f'[{_show(value)}].')
        return None
    if not isinstance(value, list):
        check.problem(f'{key} must be an array of library names or "all", '
                      f'not {_type_name(value)}.')
        return None
    bad = [v for v in value if not isinstance(v, str)]
    if bad:
        check.problem(f'{key} must hold only library names (strings); '
                      f'{_show(bad[0])} is {_type_name(bad[0])}.')
        return None
    if 'all' in value and len(value) > 1:
        check.problem(f'{key} lists "all" together with other names; use '
                      f'either {key} = "all" or a list of names.')
        return None
    if value == ['all']:
        return 'all'
    seen, dups = set(), []
    for v in value:
        if v in seen and v not in dups:
            dups.append(v)
        seen.add(v)
    if dups:
        check.problem(f"{key} lists {', '.join(repr(d) for d in dups)} more "
                      "than once.")
    return list(value)


def _check_temperatures(value, key, check):
    """Check a temperatures value ("all" or a list of K); returns it, or
    None."""
    if isinstance(value, str):
        if value == 'all':
            return 'all'
        check.problem(f'{key} must be "all" or an array of temperatures in K, '
                      f'not {_show(value)}.')
        return None
    if not isinstance(value, list) or not value:
        what = 'an empty array' if isinstance(value, list) else \
            _type_name(value)
        check.problem(f'{key} must be "all" or an array of temperatures in K, '
                      f'not {what}.')
        return None
    ok = True
    for v in value:
        if not _is_number(v) or not math.isfinite(v) or v < 0.:
            check.problem(f'{key} must hold temperatures in K (finite, not '
                          f'negative numbers); {_show(v)} is not one.')
            ok = False
    if not ok:
        return None
    if len(set(value)) < len(value):
        check.problem(f'{key} lists a temperature more than once.')
        return None
    return [float(v) for v in value]


def _check_number(value, key, check, minimum=None, maximum=None,
                  include_minimum=True, allow_inf=False):
    """Check a number in a range; returns it as a float, or None."""
    if not _is_number(value) or math.isnan(value):
        check.problem(f'{key} must be a number, not {_type_name(value)} '
                      f'({_show(value)}).')
        return None
    if math.isinf(value) and not (allow_inf and value > 0):
        check.problem(f'{key} = {value} is not allowed; it must be finite.')
        return None
    low_ok = minimum is None or value > minimum or \
        (include_minimum and value == minimum)
    high_ok = maximum is None or value < maximum
    if not (low_ok and high_ok):
        if maximum is None:
            bound = f"{'at least' if include_minimum else 'greater than'} " \
                f"{minimum}"
        else:
            bound = f"{'at least' if include_minimum else 'greater than'} " \
                f"{minimum} and less than {maximum}"
        check.problem(f'{key} = {_show(value)} is out of range; it must be '
                      f'{bound}.')
        return None
    return float(value)


def _check_choice(value, key, choices, check):
    """Check a string from a set of choices; returns it, or None."""
    if not isinstance(value, str):
        check.problem(f"{key} must be one of "
                      f"{', '.join(_show(c) for c in choices)}, not "
                      f"{_type_name(value)}.")
        return None
    if value not in choices:
        check.problem(f"{key} = {_show(value)} is not valid; choose one of "
                      f"{', '.join(_show(c) for c in choices)}."
                      f"{_suggest(value, choices)}")
        return None
    return value


def _check_settings(table, where, check, allowed):
    """Check the keys of a [settings] or [library.<name>] table; returns
    the valid values found."""
    values = {}
    for key, value in table.items():
        if key not in allowed:
            continue
        name = f'{where}.{key}' if where else key
        if key == 'grid_tolerance':
            v = _check_number(value, name, check, 0., 1.,
                              include_minimum=False)
        elif key == 'minimum_relative_threshold':
            v = _check_number(value, name, check, 0., 1.)
        elif key == 'freegas_cutoff':
            v = _check_number(value, name, check, 0., allow_inf=True)
        elif key == 'thermal_interpolation':
            v = _check_choice(value, name, _THERMAL_INTERPOLATION, check)
        elif key == 'temperatures':
            v = _check_temperatures(value, name, check)
        if v is not None:
            values[key] = v
    return values


def _check_groups(value, check):
    """Check the group structure; returns (name or None, edges) or
    (None, None)."""
    if isinstance(value, str):
        structures = openmc.mgxs.GROUP_STRUCTURES
        if value in structures:
            return value, np.array(structures[value], dtype=float)
        by_case = {k.lower(): k for k in structures}
        if value.lower() in by_case:
            hint = f" Did you mean '{by_case[value.lower()]}'?"
        else:
            hint = _suggest(value, structures)
        check.problem(f"groups = {_show(value)} is not a known group "
                      f"structure.{hint} Run 'ndpp --list-groups' to see them "
                      "all, or give the edges in eV as an array.")
        return None, None
    if not isinstance(value, list):
        check.problem('groups must be the name of a group structure or an '
                      f'array of group edges in eV, not {_type_name(value)}.')
        return None, None
    if len(value) < 2:
        check.problem('groups needs at least two edges (one group).')
        return None, None
    for v in value:
        if not _is_number(v) or not math.isfinite(v) or v < 0.:
            check.problem('groups must hold edges in eV (finite, not '
                          f'negative numbers); {_show(v)} is not one.')
            return None, None
    edges = np.array(value, dtype=float)
    steps = np.diff(edges)
    if np.any(steps <= 0.):
        i = int(np.argmax(steps <= 0.))
        check.problem('groups edges must be strictly increasing; '
                      f'{_show(value[i + 1])} follows {_show(value[i])}.')
        return None, None
    return None, edges


def read_input(path):
    """Read and check an NDPP TOML input file.

    Every problem in the file is reported at once. The nuclear data is not
    read; see :func:`resolve_input` for the checks that need it.

    Parameters
    ----------
    path : str or pathlib.Path
        Path of the input file

    Returns
    -------
    Input
        The checked input, with defaults filled in

    Raises
    ------
    InputError
        If the file cannot be read or has any problems

    """
    path = Path(path)
    source = str(path)
    try:
        with open(path, 'rb') as fh:
            data = tomllib.load(fh)
    except FileNotFoundError:
        raise InputError(source, ['The input file does not exist.']) from None
    except IsADirectoryError:
        raise InputError(source, ['This is a folder, not an input '
                                  'file.']) from None
    except OSError as e:
        raise InputError(source, [f'The input file cannot be read: '
                                  f'{e.strerror}.']) from None
    except tomllib.TOMLDecodeError as e:
        raise InputError(source, [f'It is not valid TOML: {e}.']) from None
    return input_from_dict(data, source, path.resolve().parent)


def input_from_dict(data, source='input', base=None):
    """Check a parsed NDPP input (as :func:`tomllib.load` returns it).

    Parameters
    ----------
    data : dict
        Parsed input
    source : str, optional
        Name of the input, used in messages
    base : pathlib.Path, optional
        Folder that relative paths in the input are taken relative to;
        defaults to the current folder

    Returns
    -------
    Input
        The checked input, with defaults filled in

    Raises
    ------
    InputError
        If the input has any problems

    """
    base = Path.cwd() if base is None else Path(base)
    check = _Checker(source)
    places = _key_locations()
    inp = Input(source=source)

    # Unknown top-level keys and tables
    for key, value in data.items():
        if key in _TOP_KEYS:
            if isinstance(value, dict):
                check.problem(f"'{key}' must be a value, not a table "
                              f"([{key}]); write {key} = ... at the top "
                              "level.")
            continue
        if key in _TABLES:
            if not isinstance(value, dict):
                check.problem(f"'{key}' must be a table: write [{key}] on its "
                              "own line, followed by its keys.")
            continue
        if key in places:
            check.problem(f"'{key}' is not a top-level key; it belongs in "
                          f"{places[key]}.")
        elif isinstance(value, dict):
            check.problem(f"Unknown table [{key}].{_suggest(key, _TABLES)}")
        else:
            check.problem(f"Unknown key '{key}'.{_suggest(key, _TOP_KEYS)}")

    def top(key):
        value = data.get(key)
        return None if isinstance(value, dict) else value

    def table(name):
        value = data.get(name, {})
        return value if isinstance(value, dict) else {}

    # Particle
    value = top('particle')
    if value is not None:
        if isinstance(value, str) and value in _FUTURE_PARTICLES:
            check.problem(f'particle = "{value}" is not supported yet; only '
                          '"neutron" can be processed.')
        else:
            v = _check_choice(value, 'particle', PARTICLES, check)
            if v is not None:
                inp.particle = v

    # Cross sections
    value = top('cross_sections')
    if value is not None:
        if not isinstance(value, str) or not value:
            check.problem('cross_sections must be the path of an OpenMC '
                          'cross_sections.xml file (a string).')
        else:
            inp.cross_sections = _resolve_path(value, base)

    # Libraries
    libraries = top('libraries')
    thermal = top('thermal')
    if libraries is not None:
        v = _check_name_list(libraries, 'libraries', check)
        if v is not None:
            inp.libraries = v
    if thermal is not None:
        v = _check_name_list(thermal, 'thermal', check)
        if v is not None:
            inp.thermal = v
    if not inp.libraries and not inp.thermal and \
            libraries is None and thermal is None:
        check.problem('No libraries to process: give libraries = [...] '
                      '(and/or thermal = [...]), or "all".')
    elif inp.libraries == [] and inp.thermal == [] and \
            isinstance(libraries, list) and isinstance(thermal or [], list):
        check.problem('libraries and thermal are both empty; there is '
                      'nothing to process.')

    # Temperatures
    value = top('temperatures')
    if value is not None:
        v = _check_temperatures(value, 'temperatures', check)
        if v is not None:
            inp.temperatures = v
    value = top('temperature_tolerance')
    if value is not None:
        v = _check_number(value, 'temperature_tolerance', check, 0.)
        if v is not None:
            inp.temperature_tolerance = v

    # Groups
    value = top('groups')
    if value is None and not isinstance(data.get('groups'), dict):
        check.problem('groups is required: give a group structure name '
                      '(see ndpp --list-groups) or an array of edges in eV.')
    elif value is not None:
        name, edges = _check_groups(value, check)
        if edges is not None:
            inp.groups, inp.group_edges = name, edges

    # [scatter]
    scatter = table('scatter')
    _check_unknown_keys(scatter, _TABLES['scatter'], '[scatter]', check,
                        places)
    if 'format' in scatter:
        v = _check_choice(scatter['format'], 'scatter.format',
                          _SCATTER_REPRESENTATION, check)
        if v is not None:
            inp.scatter_format = v
    if 'order' in scatter:
        order = scatter['order']
        if not isinstance(order, int) or isinstance(order, bool):
            check.problem('scatter.order must be an integer, not '
                          f'{_type_name(order)} ({_show(order)}).')
        else:
            inp.order = order
    if inp.scatter_format == 'legendre' and \
            not 0 <= inp.order <= _MAX_LEGENDRE_ORDER:
        check.problem(f'scatter.order = {inp.order} is out of range; a '
                      'Legendre order must be from 0 to '
                      f'{_MAX_LEGENDRE_ORDER}.')
    elif inp.scatter_format == 'histogram' and \
            not 1 <= inp.order <= _MAX_HISTOGRAM_BINS:
        check.problem(f'scatter.order = {inp.order} is out of range; the '
                      'number of histogram bins must be from 1 to '
                      f'{_MAX_HISTOGRAM_BINS}.')

    # [settings]
    settings = table('settings')
    _check_unknown_keys(settings, _TABLES['settings'], '[settings]', check,
                        places)
    inp.settings.update(_check_settings(settings, 'settings', check,
                                        _TABLES['settings']))

    # [library.<name>]
    for name, options in table('library').items():
        where = f'[library.{name}]'
        if not isinstance(options, dict):
            check.problem(f"library.{name} must be a table: write {where} "
                          "on its own line, followed by the settings it "
                          "changes.")
            continue
        _check_unknown_keys(options, _LIBRARY_KEYS, where, check)
        values = _check_settings(options, f'library.{name}', check,
                                 _LIBRARY_KEYS)
        if values:
            inp.library_settings[name] = values
        elif not options:
            check.problem(f'{where} is empty; remove it or add the settings '
                          'it changes.')

    # [output]
    output = table('output')
    _check_unknown_keys(output, _TABLES['output'], '[output]', check, places)
    if 'path' in output:
        value = output['path']
        if not isinstance(value, str) or not value:
            check.problem('output.path must be the path of the HDF5 file to '
                          'write (a string).')
        else:
            inp.output_path = value
    inp.output_path = _resolve_path(inp.output_path, base)
    if 'mode' in output:
        v = _check_choice(output['mode'], 'output.mode', tuple(OUTPUT_MODES),
                          check)
        if v is not None:
            inp.output_mode = v

    # [run]
    run = table('run')
    _check_unknown_keys(run, _TABLES['run'], '[run]', check, places)
    if 'threads' in run:
        value = run['threads']
        if value == 'all':
            inp.threads = None
        elif isinstance(value, int) and not isinstance(value, bool) and \
                value >= 1:
            inp.threads = value
        else:
            check.problem('run.threads must be "all" or a positive integer, '
                          f'not {_show(value)}.')
    if 'verbosity' in run:
        value = run['verbosity']
        if isinstance(value, int) and not isinstance(value, bool) and \
                0 <= value <= _MAX_VERBOSITY:
            inp.verbosity = value
        else:
            check.problem(f'run.verbosity must be 0, 1 or {_MAX_VERBOSITY}, '
                          f'not {_show(value)}.')

    check.done()
    return inp


@dataclass
class LibraryPlan:
    """What will be done for one library.

    Attributes
    ----------
    name : str
        Library name
    kind : {'neutron', 'thermal'}
        Library type
    path : str
        Path of the library's HDF5 file
    kTs : list of float
        Temperatures to process, as kT in eV (as tabulated)
    options : dict
        Processing options that differ from the library-wide ones, as
        :class:`ndpp.NdppLibrary` `library_options` keys
    present : bool
        Whether the output file already holds this library (it is then
        skipped in append mode)

    """

    name: str
    kind: str
    path: str
    kTs: list
    options: dict
    present: bool = False

    @property
    def temperatures(self):
        return [_temperature_name(kT) for kT in self.kTs]


@dataclass
class RunPlan:
    """An input checked against the nuclear data: everything needed to run.

    Attributes
    ----------
    input : Input
        The input it was made from
    cross_sections_xml : str
        Path of the cross_sections.xml file used
    libraries : list of LibraryPlan
        The libraries to process, in order

    """

    input: Input
    cross_sections_xml: str
    libraries: list

    @property
    def num_threads(self):
        return self.input.threads or (os.cpu_count() or 1)

    def record(self):
        """The resolved input as JSON text, stored with every library."""
        data = self.input.to_dict()
        data['cross_sections'] = self.cross_sections_xml
        data['libraries'] = [p.name for p in self.libraries
                             if p.kind != 'thermal']
        data['thermal'] = [p.name for p in self.libraries
                           if p.kind == 'thermal']
        return json.dumps(data, sort_keys=True)

    def library(self):
        """The :class:`ndpp.NdppLibrary` that carries out this plan (the
        nuclear data is read only when each library is processed)."""
        inp = self.input
        options = {p.name: dict(p.options, kTs=p.kTs) for p in self.libraries}
        return NdppLibrary(
            [p.name for p in self.libraries], self.cross_sections_xml,
            EnergyGroups(inp.group_edges), inp.scatter_format, inp.order,
            num_threads=self.num_threads,
            tolerance=inp.settings['grid_tolerance'],
            freegas_cutoff=inp.settings['freegas_cutoff'],
            minimum_relative_threshold=inp.settings[
                'minimum_relative_threshold'],
            thermal_interpolation=inp.settings['thermal_interpolation'],
            library_options=options, verbosity=inp.verbosity,
            input_record=self.record())

    def run(self):
        """Process every library and write the output file."""
        self.library().process_and_write(
            self.input.output_path, OUTPUT_MODES[self.input.output_mode],
            keep_in_memory=False)

    def summary(self):
        """A readable description of what the run will do."""
        inp = self.input
        n_groups = len(inp.group_edges) - 1
        groups = f"{inp.groups} ({n_groups} groups)" if inp.groups else \
            f"{n_groups} groups from the given edges"
        order = 'order' if inp.scatter_format == 'legendre' else 'bins:'
        threads = 'all' if inp.threads is None else str(inp.threads)
        lines = [
            f"Input:           {inp.source}",
            f"Particle:        {inp.particle}",
            f"Cross sections:  {self.cross_sections_xml}",
            f"Groups:          {groups}",
            f"Scatter:         {inp.scatter_format}, {order} {inp.order}",
            f"Output:          {inp.output_path} ({inp.output_mode})",
            f"Threads:         {threads} ({self.num_threads})",
            f"Libraries ({len(self.libraries)}):",
        ]
        width = max(len(p.name) for p in self.libraries)
        for p in self.libraries:
            temps = ', '.join(p.temperatures)
            extra = ''.join(f", {k}={v}" for k, v in sorted(p.options.items()))
            note = '  [already in output, skipped]' if p.present else ''
            lines.append(f"  {p.name:<{width}}  {p.kind:<7}  {temps}"
                         f"{extra}{note}")
        return '\n'.join(lines)


def _warn(message):
    warnings.warn(message, InputWarning, stacklevel=3)


def _read_kTs(path, name):
    """The tabulated temperatures of one library, {name: kT in eV}."""
    with h5py.File(path, 'r') as f:
        group = f[name]['kTs']
        return {T: float(group[T][()]) for T in group}


def _match_temperatures(name, available, requested, tolerance):
    """Match requested temperatures (K) to a library's tabulated ones.

    Returns the kTs to process; a requested temperature with no tabulated
    one within `tolerance` is skipped with a warning.
    """
    usable = sorted(kT for kT in available.values() if kT > 0.)
    if requested == 'all':
        return usable
    kTs = []
    for T in requested:
        if not usable:
            break
        nearest = min(usable, key=lambda kT: abs(kT / K_BOLTZMANN - T))
        gap = abs(nearest / K_BOLTZMANN - T)
        if gap <= tolerance:
            if nearest not in kTs:
                kTs.append(nearest)
        else:
            _warn(f"{name} has no temperature within "
                  f"{tolerance:g} K of {T:g} K (nearest is "
                  f"{_temperature_name(nearest)}); {T:g} K is skipped for "
                  f"{name}.")
    return sorted(kTs)


def resolve_input(inp):
    """Check an input against the nuclear data and the output file.

    Reads the cross_sections.xml file and the temperature lists of the
    requested libraries (not their data). Problems that stop the run are
    reported together; temperatures and libraries that are left out are
    reported with :class:`InputWarning`.

    Parameters
    ----------
    inp : Input
        Input from :func:`read_input`

    Returns
    -------
    RunPlan
        Everything needed to run

    Raises
    ------
    InputError
        If the input does not match the data or the output file

    """
    check = _Checker(inp.source)

    # Cross sections
    xml = inp.cross_sections
    if xml is None:
        xml = openmc.config.get('cross_sections')
        if xml is None:
            check.problem('No cross_sections file given, and none is '
                          'configured: set cross_sections = "<path>" or the '
                          'OPENMC_CROSS_SECTIONS environment variable.')
            check.done()
        xml = str(Path(xml).resolve())
    if not os.path.isfile(xml):
        check.problem(f'cross_sections file {xml} does not exist.')
        check.done()
    try:
        data_library = openmc.data.DataLibrary.from_xml(xml)
    except Exception as e:
        # The XML parser that openmc uses (lxml or the standard library's)
        # decides which exception a malformed file raises
        check.problem(f'cross_sections file {xml} cannot be read: {e}.')
        check.done()

    # Every library of each type, in file order
    by_kind = {'neutron': {}, 'thermal': {}}
    kind_of = {}
    for entry in data_library.libraries:
        for material in entry['materials']:
            kind_of.setdefault(material, entry['type'])
            if entry['type'] in by_kind:
                by_kind[entry['type']].setdefault(material, entry['path'])

    # Expand "all" and check the names
    wanted = []
    for key, kind, names in (('libraries', inp.particle, inp.libraries),
                             ('thermal', 'thermal', inp.thermal)):
        available = by_kind[kind]
        if names == 'all':
            if not available:
                check.problem(f'{key} = "all", but {xml} has no {kind} '
                              'libraries.')
            wanted += [(name, kind) for name in available]
            continue
        for name in names:
            if name in available:
                wanted.append((name, kind))
            elif name in kind_of:
                other = 'thermal' if kind_of[name] == 'thermal' else \
                    'libraries'
                check.problem(f"{name} is a {kind_of[name]} library, not "
                              f"{'a' if kind == 'thermal' else 'an'} {kind} "
                              f"one; list it under {other}.")
            else:
                check.problem(f"{name} (in {key}) is not in {xml}."
                              f"{_suggest(name, available)}")

    # Settings for libraries that are not processed
    names = [name for name, _ in wanted]
    for name in inp.library_settings:
        if name not in names:
            check.problem(f"[library.{name}] is set, but {name} is not in "
                          "libraries or thermal."
                          f"{_suggest(name, names)}")

    # The library files and their temperatures
    plans = []
    for name, kind in wanted:
        path = by_kind[kind][name]
        if not os.path.isfile(path):
            check.problem(f"The data file of {name}, {path}, does not exist.")
            continue
        try:
            available = _read_kTs(path, name)
        except (OSError, KeyError) as e:
            check.problem(f"The data file of {name}, {path}, cannot be read "
                          f"as an OpenMC library ({e}).")
            continue

        settings = inp.library_settings.get(name, {})
        for key in settings:
            if (key in _NEUTRON_ONLY and kind == 'thermal') or \
                    (key in _THERMAL_ONLY and kind != 'thermal'):
                _warn(f"library.{name}.{key} has no effect: {name} is a "
                      f"{kind} library.")
        requested = settings.get('temperatures', inp.temperatures)
        kTs = _match_temperatures(name, available, requested,
                                  inp.temperature_tolerance)
        if not kTs:
            _warn(f"{name} has none of the requested temperatures; it is "
                  "skipped.")
            continue
        options = {_LIBRARY_OPTION_NAMES[k]: v for k, v in settings.items()
                   if k != 'temperatures'}
        plans.append(LibraryPlan(name, kind, path, kTs, options))

    check.done()
    if not plans:
        check.problem('None of the requested libraries has any of the '
                      'requested temperatures; there is nothing to process.')
        check.done()

    plan = RunPlan(inp, xml, plans)
    _check_output(plan, check)
    check.done()
    return plan


def _check_output(plan, check):
    """Check that the output file can be written as the input asks, and
    mark the libraries it already holds."""
    inp = plan.input
    path = inp.output_path
    folder = os.path.dirname(path)
    if not os.path.isdir(folder):
        check.problem(f'output.path: the folder {folder} does not exist.')
        return
    if os.path.isdir(path):
        check.problem(f'output.path {path} is a folder, not a file.')
        return
    if not os.path.exists(path):
        if not os.access(folder, os.W_OK):
            check.problem(f'output.path: the folder {folder} is not '
                          'writable.')
        return
    if inp.output_mode == 'new':
        check.problem(f'output.path {path} already exists and output.mode is '
                      '"new"; remove it, choose another path, or use mode '
                      '"append" or "overwrite".')
        return
    if not os.access(path, os.W_OK):
        check.problem(f'output.path {path} is not writable.')
        return
    if inp.output_mode != 'append':
        return
    try:
        f = h5py.File(path, 'r')
    except OSError:
        check.problem(f'output.path {path} exists but is not an HDF5 file; '
                      'use mode "overwrite" to replace it.')
        return
    with f:
        filetype = f.attrs.get('filetype')
        if isinstance(filetype, bytes):
            filetype = filetype.decode()
        if filetype != NDPP_FILETYPE:
            check.problem(f'output.path {path} is not an NDPP library; use '
                          'mode "overwrite" to replace it.')
            return
        mismatched = _mismatched_options(plan.library(), f)
        if mismatched:
            check.problem(f"output.path {path} was written with different "
                          f"{', '.join(mismatched)}, so it cannot be appended "
                          "to; use mode \"overwrite\" or another path.")
            return
        for p in plan.libraries:
            p.present = p.name in f
