.. _usersguide_install:

==============================
Installation and Configuration
==============================

NDPP is a Python package with a compiled C++ core. The Python layer reads the
input file and the nuclear data and writes the output; all of the numerical
work is done by the C++ core, which is parallelized with OpenMP. Installing
NDPP with ``pip`` compiles the core and installs the ``ndpp`` command.

NDPP runs on Linux and macOS. Windows is not supported.

-------------
Prerequisites
-------------

.. admonition:: Required
   :class: error

   * Python_ 3.11 or newer, with ``pip``

   * A C++17 compiler, such as gcc_ 9 or newer or clang_ 10 or newer

   * CMake_ 3.18 or newer (``pip`` installs it if it is missing)

   * The Python API of OpenMC_

     NDPP reads its nuclear data with OpenMC's Python package,
     :mod:`openmc.data`, so that package must be installed first. It is not
     on PyPI; install it from source as described below, or with conda from
     conda-forge. Only the Python package is needed, not the OpenMC
     executable.

   * NumPy_, SciPy_ and h5py_, which ``pip`` installs with NDPP

.. admonition:: Optional
   :class: note

   * OpenMP_

     The C++ core uses OpenMP to process the incoming energies of a library in
     parallel. gcc and LLVM clang support it out of the box; on macOS, Apple's
     clang needs the ``libomp`` library (for example, ``brew install
     libomp``). If OpenMP is not found, NDPP is built without it and runs on
     one thread.

   * git_, to obtain the source code and the OpenMC Python API

   * pytest_, to run the tests

   * Sphinx_, to build this documentation

--------------------
Obtaining the Source
--------------------

All NDPP source code is hosted on GitHub_. With git_ installed, download it
with::

    git clone https://github.com/ndpp/ndpp.git
    cd ndpp

The ``develop`` branch holds the latest development version.

-------------------
Installing the Code
-------------------

It is best to install NDPP in its own Python virtual environment (or conda
environment), so that its dependencies do not affect other software:

.. code-block:: sh

    python3 -m venv ~/envs/ndpp
    source ~/envs/ndpp/bin/activate
    python -m pip install --upgrade pip

Then install the OpenMC Python API, followed by NDPP from the directory that
holds its source code:

.. code-block:: sh

    python -m pip install "openmc @ git+https://github.com/openmc-dev/openmc.git@develop"
    python -m pip install .

The second command compiles the C++ core, which takes a minute or two. Check
the installation with:

.. code-block:: sh

    ndpp --help
    ndpp --list-groups

The ``ndpp`` command is available whenever the environment is active.

Installing for Development
--------------------------

To work on NDPP itself, install it in editable mode, with the tests' extra
requirements. The options below build the C++ core inside the source tree,
which the tests expect:

.. code-block:: sh

    python -m pip install scikit-build-core nanobind
    python -m pip install --no-build-isolation -Ceditable.mode=inplace -e ".[test]"

Changes to the Python files take effect at once. After changing the C++ core
(``ndpp/core`` or ``src/bindings.cpp``), run the second command again to
rebuild it.

Running the Tests
-----------------

The Python tests use synthetic nuclear data, so they need no data library:

.. code-block:: sh

    python -m pytest tests              # the quick tests
    python -m pytest tests --run-slow   # all of them, as in continuous integration

The C++ core also has unit tests of its own, built with CMake and Catch2_
(which CMake downloads if it is not installed):

.. code-block:: sh

    cmake -S . -B build -DNDPP_BUILD_PYTHON=OFF -DNDPP_BUILD_TESTS=ON
    cmake --build build
    ctest --test-dir build

Building the Documentation
--------------------------

The documentation is built with Sphinx_:

.. code-block:: sh

    python -m pip install sphinx
    cd docs
    make html

The pages are written to ``docs/build/html``.

-----------------------------
Nuclear Data for Processing
-----------------------------

NDPP processes nuclear data libraries in OpenMC's HDF5 format, listed in a
``cross_sections.xml`` file. Ready-made libraries from ENDF/B, JEFF and other
evaluations can be downloaded from the `OpenMC data libraries`_ page; each
comes with its ``cross_sections.xml``. Data in the ACE format can be converted
to HDF5 with :mod:`openmc.data` (``IncidentNeutron.from_ace`` or
``ThermalScattering.from_ace``, then ``export_to_hdf5``), and data can be made
from ENDF files with ``IncidentNeutron.from_njoy``, which runs NJOY_. A
``cross_sections.xml`` for your own files is written with
``openmc.data.DataLibrary``. See the OpenMC documentation for details.

Tell NDPP where the ``cross_sections.xml`` file is either with the
``cross_sections`` key of the input file (see :ref:`usersguide_input`) or with
the :envvar:`OPENMC_CROSS_SECTIONS` environment variable, which is the default.
Setting the variable in your ``.profile``, ``.bashrc`` (or equivalent) saves
naming the file in every input:

.. code-block:: sh

    export OPENMC_CROSS_SECTIONS=/path/to/endfb-viii.0-hdf5/cross_sections.xml

------------
Running NDPP
------------

Once an NDPP input file has been created (see :ref:`usersguide_input`), run
it with the ``ndpp`` command:

.. code-block:: sh

    ndpp /path/to/somemodel/ndpp.toml

Relative paths in the input file are taken relative to the folder that holds
it, so the command can be run from any directory. To check an input file and
the nuclear data it names without processing anything, add ``--check``; see
``ndpp --help`` for the other options.

Processing a whole library can take hours, so on a remote machine it is
convenient to run NDPP in the background, keeping its progress output in a
file:

.. code-block:: sh

    nohup ndpp ndpp.toml > ndpp.log 2>&1 &

If the run is stopped, running the same input again resumes it: with the
default ``[output] mode = "append"``, the libraries that are already in the
output file are skipped.

.. _Python: https://www.python.org
.. _gcc: https://gcc.gnu.org
.. _clang: https://clang.llvm.org
.. _CMake: https://cmake.org
.. _OpenMC: https://docs.openmc.org
.. _NumPy: https://numpy.org
.. _SciPy: https://scipy.org
.. _h5py: https://www.h5py.org
.. _OpenMP: https://www.openmp.org
.. _git: https://git-scm.com
.. _pytest: https://pytest.org
.. _Sphinx: https://www.sphinx-doc.org
.. _Catch2: https://github.com/catchorg/Catch2
.. _GitHub: https://github.com/ndpp/ndpp
.. _OpenMC data libraries: https://openmc.org/data/
.. _NJOY: https://www.njoy21.io
