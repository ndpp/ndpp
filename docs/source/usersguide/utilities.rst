.. _usersguide_utilities:

=======================
Using NDPP from Python
=======================

Besides the ``ndpp`` command, NDPP can be used as a Python package: to run an
input file from a script, to process libraries with options set in Python,
and to read the output.

-------------------
Running from Python
-------------------

:func:`ndpp.read_input` reads and checks an input file, and
:func:`ndpp.resolve_input` checks it against the nuclear data and the output
file, as the ``ndpp`` command does. Both raise :class:`ndpp.InputError`, which
lists every problem found, if the input cannot be run. The plan that
:func:`ndpp.resolve_input` returns carries out the run:

.. code-block:: python

    import ndpp

    inp = ndpp.read_input('ndpp.toml')
    plan = ndpp.resolve_input(inp)
    print(plan.summary())
    plan.run()

The same processing can be set up directly with :class:`ndpp.NdppLibrary`,
without an input file. Temperatures are given as kT in eV:

.. code-block:: python

    import openmc.mgxs
    import ndpp

    groups = openmc.mgxs.EnergyGroups('CASMO-70')
    lib = ndpp.NdppLibrary(['H1', 'O16'], '/path/to/cross_sections.xml',
                           groups, 'legendre', 3, kTs=[0.025335])
    lib.process_and_write('ndpp_casmo70.h5')

This route does not check the input in advance as the input file does, and it
does not record the input in the output file.

-------------------
Reading the Output
-------------------

:meth:`ndpp.NdppLibrary.from_hdf5` reads an output file back into Python. The
processed data of each library are on its :class:`ndpp.Ndpp` object:

.. code-block:: python

    import ndpp

    lib = ndpp.NdppLibrary.from_hdf5('ndpp_casmo70.h5')
    h1 = lib.ndpps[lib.names.index('H1')]

    energy = h1.elastic_energy['294K']    # incoming energies, eV
    matrix = h1.elastic['294K'][0]        # at energy[0]
    dense = matrix.toarray()              # shape (groups, order + 1)

    h1.inelastic_energy, h1.inelastic, h1.nu_inelastic
    h1.chi_energy, h1.chi                 # fissionable libraries

Each matrix is a sparse :class:`ndpp.SparseScatter`, which
:meth:`~ndpp.SparseScatter.toarray` turns into a dense NumPy array indexed by
outgoing group and Legendre moment (or cosine bin). The meaning and
normalization of each kind of data are described in :ref:`usersguide_output`.

:meth:`ndpp.NdppLibrary.from_hdf5` also opens the nuclear data listed in the
file's ``cross_sections.xml``, so that file and the data it lists must still
be at the paths used when the file was made. To read an output file without
the nuclear data, or from another language, read the HDF5 file directly, with
h5py_ for example, following :ref:`usersguide_output`.

.. _h5py: https://www.h5py.org
