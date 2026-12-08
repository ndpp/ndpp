==========================================
Nuclear Data PreProcessor (NDPP) Code
==========================================

The NDPP program is a code which extracts nuclear data from ACE format 
data files (used by the Monte Carlo neutron transport codes MCNP_, Serpent_, and 
OpenMC_, among others), to a form more readily tallied by the Monte Carlo codes.
Specifically, NDPP integrates outgoing particle angle and energy probability 
distributions from both scattering and fission reactions over outgoing energy
and/or angle to produce a quantity which only depends on incoming neutron
energy, significantly increasing the convergence rate.  The project started 
under the Fission Systems and Radiation Transport group at the University of
Michigan.

This branch is being modernized: NDPP is now a Python package (``ndpp/``)
that reads nuclear data through OpenMC's data API (``openmc.data``). The
integration kernels are a header-only C++ library in ``ndpp/core``, written
so that it can later be compiled for GPUs (plain data structs, templates
instead of virtual functions, no allocation or exceptions in the kernels).
A nanobind_ extension module, ``ndpp._core`` (``src/bindings.cpp``), exposes
it to Python, and the build uses CMake through scikit-build-core. The original Fortran implementation is
kept in ``legacy/`` for reference.

------------
Installation
------------

NDPP requires Python 3.11+, a C++17 compiler, CMake 3.18+, and the ``openmc``
Python package (its ``openmc.data`` and ``openmc.stats`` modules; the OpenMC
executable is not needed). From the repository root::

    pip install .

For development, an editable install that builds the extension in place (the
build requirements ``scikit-build-core`` and ``nanobind`` must already be
installed in the environment)::

    pip install scikit-build-core nanobind
    pip install --no-build-isolation -Ceditable.mode=inplace -e .

Rerun the second command after changing any C++ source.

-------
Testing
-------

::

    pytest tests            # unit tests and fast regression tests
    pytest tests --run-slow # also the full neutron regression cases

The regression tests compare against reference results generated with the
earlier Python implementation (the ``pyndpp`` branch of OpenMC); see
``tests/reference/README.md``.

---------------
Troubleshooting
---------------

If you run into problems compiling, installing, or running NDPP, first check
the Troubleshooting section in the User's Guide. If you are not able to find
a solution to your problem there, please contact the `developer`_.

--------------
Reporting Bugs
--------------

NDPP is hosted on BitBucket and all bugs are reported and tracked through the
Issues_ feature on BitBucket. However, BitBucket Issues should not be used for 
common troubleshooting purposes. If you are having trouble installing the code 
or getting your model to run properly, you should first send a message to the
`developer`_. If it turns out your issue really is a bug in the
code, an issue will then be created on BitBucket. If you want to request that a
feature be added to the code, you may create an Issue on BitBucket.

-------
License
-------

NDPP is distributed under the MIT/X license.


.. _MCNP: http://mcnp.lanl.gov
.. _Serpent: http://montecarlo.vtt.fi
.. _OpenMC: http://mit-crpg.github.io/openmc/index.html
.. _nanobind: https://github.com/wjakob/nanobind
.. _developer: mailto:nelsonag@umich.edu
.. _Issues: https://bitbucket.org/nelsonag/ndpp/issues?status=new&status=open
