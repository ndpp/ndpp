.. _quickinstall:

===================
Quick Install Guide
===================

This quick install guide outlines the basic steps needed to install NDPP on
your computer. For more detailed instructions on configuring and installing
NDPP, see :ref:`usersguide_install` in the User's Guide.

-------------
Prerequisites
-------------

- Python_ 3.11 or newer
- A C++17 compiler, such as gcc_ or clang_ (with OpenMP_ support, to run in
  parallel)
- git_, to obtain the source code

NDPP runs on Linux and macOS.

------------------------
Obtaining and Installing
------------------------

Download the source code from GitHub_, then install OpenMC's Python API
(which NDPP uses to read nuclear data, and which is not on PyPI) and NDPP,
preferably in a virtual environment:

.. code-block:: sh

    git clone https://github.com/ndpp/ndpp.git
    cd ndpp
    python3 -m venv ~/envs/ndpp
    source ~/envs/ndpp/bin/activate
    python -m pip install "openmc @ git+https://github.com/openmc-dev/openmc.git@develop"
    python -m pip install .

This compiles NDPP's C++ core and installs the ``ndpp`` command. Check it
with:

.. code-block:: sh

    ndpp --help

-------
Running
-------

Write an input file (see :ref:`usersguide_input`) and run it:

.. code-block:: sh

    ndpp <input_file.toml>

.. _Python: https://www.python.org
.. _gcc: https://gcc.gnu.org
.. _clang: https://clang.llvm.org
.. _OpenMP: https://www.openmp.org
.. _git: https://git-scm.com
.. _GitHub: https://github.com/ndpp/ndpp
