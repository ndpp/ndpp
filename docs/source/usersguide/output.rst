.. _usersguide_output:

======================
The Output File Format
======================

NDPP writes one HDF5 file per run (see :ref:`usersguide_input`). It holds the
processed data of each library for one incident particle and one outgoing
energy group structure. This chapter describes the file's layout, as it is
written by version 1.0 of the format.

In what follows, ``G`` is the number of outgoing groups and ``A`` is the
number of angular values in each group-to-group entry: the Legendre order plus
one for ``scatter_format = "legendre"``, or the number of cosine bins for
``"histogram"``.

Group indices are 1-based, and group 1 is the *lowest* energy group, in the
order of the group edges. This is the reverse of the usual convention in
reactor physics, where group 1 is the highest energy group. It is chosen
because Monte Carlo tallies bin outgoing energies in increasing order (as
OpenMC's energy filters do), so data in this order can be used for tallying
without being reversed.

-------------
File Contents
-------------

**/**

:Attributes: - **filetype** (*char[]*) -- ``ndpp``
             - **version** (*int[2]*) -- Major and minor version of the
               format, currently ``[1, 0]``
             - **cross_sections_xml** (*char[]*) -- Path of the
               ``cross_sections.xml`` file the libraries were read from
             - **scatter_format** (*char[]*) -- ``legendre`` or
               ``histogram``
             - **order** (*int*) -- Legendre order, or number of cosine bins
             - **tolerance** (*double*) -- The run's ``grid_tolerance``
             - **minimum_relative_threshold** (*double*) -- The run's
               ``minimum_relative_threshold``
             - **freegas_cutoff** (*double*) -- The run's ``freegas_cutoff``
               in multiples of kT; -1 means the default (400, or infinity
               for H-1)
             - **num_threads** (*int*) -- Number of threads used

:Datasets: **group structure** (*double[G+1]*) -- Outgoing group
           edges in eV, in increasing order

These attributes hold the ``[settings]`` values of the run that created the
file. A run that appends to the file must use the same ones; values changed
for one library in a ``[library.<name>]`` table are recorded in that library's
``input`` attribute instead.

**/<library name>/**

One group for each library, named as in ``cross_sections.xml`` (for example
``U235`` or ``c_H_in_H2O``).

:Attributes: - **fissionable** (*bool*) -- Whether the library has fission
               data
             - **num_delayed_groups** (*int*) -- Number of delayed neutron
               precursor groups, ``D``
             - **input** (*char[]*) -- The input the library was made from, as
               JSON: every input key with the values that were used, including
               defaults, the resolved paths and the list of libraries of the
               run. Written when the library is made with the ``ndpp``
               command.

:Datasets: - **inelastic_energy** (*double[N]*) -- Incoming energies in eV of
               the inelastic data
             - **inelastic**, **inelastic_g_min**, **inelastic_g_max** --
               Inelastic scattering matrices, each reaction weighted by its
               cross section only (one outgoing neutron per reaction), in the
               sparse layout described below. The sum of the P0 moments over
               the outgoing groups is the inelastic cross section in barns.
             - **nu_inelastic**, **nu_inelastic_g_min**,
               **nu_inelastic_g_max** -- The same, with each reaction weighted
               by its cross section times its neutron yield, so (n,2n) counts
               twice. This is the matrix to use for transport.

The inelastic datasets do not depend on temperature, so they are written once
per library. They are present only for incident-neutron libraries with
inelastic reactions below the top group edge.

**/<library name>/kTs/**

:Datasets: **<T>K** (*double*) -- kT in eV of each processed
           temperature, named by the temperature rounded to the nearest
           Kelvin (for example ``294K``)

**/<library name>/<T>K/**

One group for each processed temperature.

:Datasets: - **elastic_energy** (*double[N]*) -- Incoming energies in eV of
               the elastic data
             - **elastic**, **elastic_g_min**, **elastic_g_max** -- Elastic
               scattering matrices in the sparse layout described below,
               normalized at each incoming energy so that the sum of the P0
               moments (Legendre) or of all bins (histogram) over the outgoing
               groups is 1. For a thermal scattering library, this is the
               whole S(a,b) scattering (elastic and inelastic), and the
               incoming energies end at the top of the S(a,b) data (or of
               the group structure, if lower): above them the library does
               not apply, and nothing is stored.
             - **chi_energy** (*double[N]*) -- Incoming energies in eV of the
               fission spectra (fissionable libraries only)
             - **total_chi**, **total_chi_g_min**, **total_chi_g_max** --
               Total fission spectrum, in the sparse layout for spectra
               described below
             - **prompt_chi**, **prompt_chi_g_min**, **prompt_chi_g_max** --
               Prompt fission spectrum

**/<library name>/<T>K/delayed_chi/**

:Datasets: **<d>**, **<d>_g_min**, **<d>_g_max** -- Fission spectrum
           of delayed group ``d``, for ``d`` from 1 to ``D``

Each fission spectrum is normalized over the outgoing groups at each incoming
energy.

-------------
Sparse Layout
-------------

Most entries of a group-to-group matrix are zero, so only the outgoing groups
from the lowest to the highest nonzero one are stored at each incoming energy.
For a matrix named ``x`` with incoming energies ``E[0..N-1]``:

* ``x_g_min[i]`` and ``x_g_max[i]`` (*int[N]*) are the lowest and highest
  stored outgoing groups (1-based) at ``E[i]``. Both are 0 when nothing is
  stored at ``E[i]``.
* ``x`` (*double[]*) is the stored rows of every incoming energy, in order,
  flattened: for ``E[0]``, the ``A`` values of group ``x_g_min[0]``, then those
  of the next group, up to ``x_g_max[0]``; then the same for ``E[1]``; and so
  on. Its length is the sum over ``i`` of
  ``(x_g_max[i] - x_g_min[i] + 1) * A``, counting only energies that store
  something.

Fission spectra use the same layout with one value per group (``A = 1``), and
each spectrum (total, prompt and each delayed group) has its own bounds.

Values between incoming energies are found by linear interpolation; the grid
is built so that this reproduces the data to within ``grid_tolerance``.
