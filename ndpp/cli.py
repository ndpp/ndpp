"""The ``ndpp`` command: run NDPP from a TOML input file.

Usage::

    ndpp ndpp.toml                  # process the libraries it lists
    ndpp ndpp.toml --check          # check the input and the data only
    ndpp ndpp.toml --threads 8 --output /scratch/lib.h5
    ndpp --list-groups              # names usable as groups = "..."

The same command is available as ``python -m ndpp``. Problems in the input
are reported together, before any processing, and the command exits with
status 2; a temperature or library that is left out is reported as a
warning.

"""

import argparse
import os
from pathlib import Path
import sys
import warnings

import openmc.mgxs

from .input import InputError, InputWarning, read_input, resolve_input


def _parser():
    parser = argparse.ArgumentParser(
        prog='ndpp',
        description='Pre-process nuclear data into group-wise scattering '
        'matrices and fission spectra, as described by a TOML input file.')
    parser.add_argument('input', nargs='?', help='the TOML input file '
                        '(e.g. ndpp.toml)')
    parser.add_argument('--check', action='store_true',
                        help='check the input against the nuclear data and '
                        'the output file, print what would be done, and '
                        'stop without processing')
    parser.add_argument('--threads', type=int, metavar='N',
                        help='number of threads; replaces run.threads')
    parser.add_argument('--output', metavar='PATH',
                        help='output HDF5 file; replaces output.path '
                        '(a relative path is taken from the current folder)')
    parser.add_argument('--list-groups', action='store_true',
                        help='list the group structures that groups = "..." '
                        'accepts, and stop')
    return parser


def list_groups():
    """The group structures of :data:`openmc.mgxs.GROUP_STRUCTURES`, one
    per line with its number of groups, sorted by name."""
    structures = openmc.mgxs.GROUP_STRUCTURES
    width = max(len(name) for name in structures)
    return '\n'.join(f"{name:<{width}}  {len(edges) - 1:>6} groups"
                     for name, edges in sorted(structures.items()))


def _show_warning(message, category, filename, lineno, file=None,
                  line=None):
    """Print input warnings as 'ndpp: warning: ...' (others as usual)."""
    if issubclass(category, InputWarning):
        print(f"ndpp: warning: {message}", file=sys.stderr)
    else:
        _default_showwarning(message, category, filename, lineno, file, line)


_default_showwarning = warnings.showwarning


def main(argv=None):
    """Run the ``ndpp`` command.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments; defaults to :data:`sys.argv`

    Returns
    -------
    int
        Exit status: 0 on success, 2 for a problem with the input or the
        command line

    """
    parser = _parser()
    args = parser.parse_args(argv)

    if args.list_groups:
        print(list_groups())
        return 0
    if args.input is None:
        parser.error('give an input file, e.g. ndpp ndpp.toml (or see '
                     'ndpp --help)')
    if args.threads is not None and args.threads < 1:
        parser.error('--threads must be a positive integer')

    warnings.showwarning = _show_warning
    warnings.simplefilter('always', InputWarning)
    try:
        inp = read_input(args.input)
        if args.threads is not None:
            inp.threads = args.threads
        if args.output is not None:
            inp.output_path = str(Path(os.path.expanduser(
                args.output)).resolve())
        plan = resolve_input(inp)
    except InputError as e:
        print(f"ndpp: error: {e}", file=sys.stderr)
        return 2
    finally:
        warnings.showwarning = _default_showwarning

    if args.check:
        print(plan.summary())
        print("Input OK; nothing was processed (--check).")
        return 0

    if inp.verbosity >= 1:
        print(plan.summary(), flush=True)
    plan.run()
    return 0


if __name__ == '__main__':
    sys.exit(main())
