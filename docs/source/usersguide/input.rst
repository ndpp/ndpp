.. _usersguide_input:

========================
Writing the Input File
========================

An NDPP run is described by one TOML_ file, by convention named
``ndpp.toml``. TOML is a small, readable configuration format: ``key = value``
lines, grouped into tables that start with a ``[table]`` header. NDPP reads it
with Python's standard :mod:`tomllib` module.

NDPP reads its nuclear data with the :mod:`openmc.data` package, so the
libraries to process are the HDF5 libraries listed in an OpenMC
``cross_sections.xml`` file. One run processes libraries for one incident
particle and writes them to one HDF5 file, which holds one group structure.
Processing a second group structure, or another particle, is a second run with
its own output file, so a change to one never forces the other to be redone.

---------------
A Short Example
---------------

.. code-block:: toml

    cross_sections = "~/xs/endfb71/cross_sections.xml"
    libraries = ["H1", "O16", "U235"]
    thermal = ["c_H_in_H2O"]
    temperatures = [294.0, 600.0]
    groups = "CASMO-70"

    [scatter]
    format = "legendre"
    order = 3

    [settings]
    grid_tolerance = 1e-3

    [library.H1]
    grid_tolerance = 1e-4

    [output]
    path = "ndpp_casmo70.h5"

Only ``groups`` and the libraries are required; everything else has a default.
Relative paths are taken relative to the folder that holds the input file, and
``~`` and environment variables such as ``$HOME`` are expanded.

-----------------
Running the Input
-----------------

NDPP is run with the ``ndpp`` command (or ``python -m ndpp``):

.. code-block:: sh

    ndpp ndpp.toml

The command takes these options:

``--check``
  Read and check the input against the nuclear data, print what would be
  processed, and stop without processing anything.

``--threads N``
  Use ``N`` threads, overriding ``[run] threads``.

``--output PATH``
  Write to ``PATH``, overriding ``[output] path``.

``--list-groups``
  Print the names of the group structures that ``groups`` accepts (the keys of
  :data:`openmc.mgxs.GROUP_STRUCTURES`) with their numbers of groups, then
  exit. No input file is needed.

``--help``
  Print a summary of the command and its options.

Before processing starts, NDPP checks the whole input and the nuclear data it
names, and reports every problem it finds at once, so that a typo is found in
seconds rather than after hours of processing. Problems that stop the run are
printed as ``ndpp: error:`` lines, and the command exits with status 2. Problems
that do not stop the run, such as a requested temperature that a library does
not have, are printed as ``ndpp: warning:`` lines. Where a name looks like a
misspelling, the message suggests the name that was probably meant.

The same checks are available from Python with :func:`ndpp.input.read_input`
and :func:`ndpp.input.resolve_input`.

----------------------
Top-Level Keys
----------------------

``particle``
  The incident particle of every library in the run. Only ``"neutron"`` is
  supported now.

  *Default*: ``"neutron"``

``cross_sections``
  Path of the OpenMC ``cross_sections.xml`` file that lists the libraries.

  *Default*: ``openmc.config['cross_sections']``, which OpenMC sets from the
  :envvar:`OPENMC_CROSS_SECTIONS` environment variable

``libraries``
  The incident-neutron libraries to process: either a list of names as they
  appear in ``cross_sections.xml`` (for example ``["H1", "U235"]``), or
  ``"all"`` for every neutron library in the file. If it is left out, no
  neutron libraries are processed.

  *Default*: none

``thermal``
  The thermal scattering (S(a,b)) libraries to process: a list of names (for
  example ``["c_H_in_H2O"]``), or ``"all"``. If it is left out, no thermal
  libraries are processed. At least one of ``libraries`` and ``thermal`` is
  required.

  *Default*: none

``temperatures``
  The temperatures to process, in K: a list of numbers or ``"all"`` for every
  temperature each library holds. Each requested temperature is matched to the
  nearest temperature tabulated in the library, within
  ``temperature_tolerance``. A requested temperature that a library does not
  have is skipped for that library, with a warning; a library left with no
  temperatures is skipped, with a warning. Inelastic data do not depend on
  temperature and are written once per library; elastic scattering and fission
  data are written for each temperature.

  *Default*: ``"all"``

``temperature_tolerance``
  The largest allowed difference, in K, between a requested temperature and the
  library temperature it is matched to.

  *Default*: ``10.0``

``groups``
  The outgoing energy group structure: either the name of a structure in
  :data:`openmc.mgxs.GROUP_STRUCTURES` (see ``ndpp --list-groups``), such as
  ``"CASMO-70"``, or a list of group edges in eV in increasing order, as OpenMC
  uses them.

  *Required*

----------------------
``[scatter]`` Table
----------------------

``format``
  How the angular distribution of scattering is represented:
  ``"legendre"`` for Legendre moments, or ``"histogram"`` for equal-width
  bins in the scattering cosine.

  *Default*: ``"legendre"``

``order``
  The Legendre order (0 to 31) for ``"legendre"``, or the number of bins
  (1 to 32) for ``"histogram"``.

  *Default*: ``5``

----------------------
``[settings]`` Table
----------------------

These settings apply to every library in the run. Any of them can be changed
for one library in a ``[library.<name>]`` table.

``grid_tolerance``
  The relative tolerance used when building and thinning the incoming energy
  grid. Must be greater than 0 and at most 1.

  *Default*: ``1e-3``

``minimum_relative_threshold``
  Group-to-group values below this fraction of the largest value at an
  incoming energy are not stored. Must be from 0 to 1.

  *Default*: ``1e-6``

``freegas_cutoff``
  The energy, as a multiple of kT, below which the free gas target motion
  treatment is used for elastic scattering. ``inf`` (written ``inf`` in TOML)
  uses it at all energies. Only used by neutron libraries.

  *Default*: 400, except infinity for nuclides lighter than a neutron
  (H-1), as in OpenMC

``thermal_interpolation``
  How continuous S(a,b) inelastic data are used between the tabulated incoming
  energies: ``"nearest"`` uses the nearest table, matching how OpenMC samples
  them; ``"linear"`` interpolates linearly between tables (as the legacy
  Fortran NDPP did). Only used by thermal libraries.

  *Default*: ``"nearest"``

A setting that has no effect on a library (``freegas_cutoff`` on a thermal
library, for example) is reported with a warning.

-----------------------------
``[library.<name>]`` Tables
-----------------------------

A ``[library.<name>]`` table changes settings for the library ``<name>``
alone. It accepts every ``[settings]`` key, and ``temperatures``, which
replaces the top-level ``temperatures`` for that library. The library must be
one of those being processed.

.. code-block:: toml

    [library.c_H_in_H2O]
    temperatures = [293.6]
    thermal_interpolation = "linear"

--------------------
``[output]`` Table
--------------------

``path``
  Path of the HDF5 file to write.

  *Default*: ``"ndpp_lib.h5"``

``mode``
  What to do if the file already exists. ``"append"`` adds the libraries the
  file does not already hold and leaves the rest untouched, so a run that was
  stopped can be restarted; the file must have been written with the same
  group structure, scattering format and order, and settings, otherwise the
  run stops with an error. ``"overwrite"`` replaces the file. ``"new"`` stops
  with an error if the file exists.

  *Default*: ``"append"``

Each library group in the output records the input it was made from, as a
JSON string in its ``input`` attribute.

------------------
``[run]`` Table
------------------

``threads``
  The number of threads to use: a positive integer, or ``"all"`` for every
  available processor.

  *Default*: ``"all"``

``verbosity``
  How much progress is printed: 0 prints only warnings and errors, 1 prints a
  summary and one line per library, 2 also prints each section of each
  library.

  *Default*: ``1``

.. _TOML: https://toml.io
