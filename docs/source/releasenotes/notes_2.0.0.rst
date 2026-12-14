.. _notes_2.0.0:

==============================================
Release Notes for NDPP 2.0.0 (in development)
==============================================

NDPP 2.0 is a rewrite of NDPP. The Fortran code of NDPP 1.0 has been replaced
by a Python package with a C++ core.

-------------------
System Requirements
-------------------

NDPP 2.0 needs Python 3.11 or newer, a C++17 compiler, and OpenMC's Python
API; see :ref:`usersguide_install`. It runs on Linux and macOS, in parallel on
the processors of one computer through OpenMP. Run time and memory depend
mostly on the number of libraries, temperatures and outgoing groups.

------------
New Features
------------

- Nuclear data are read from OpenMC's HDF5 libraries through the OpenMC
  Python API (:mod:`openmc.data`), instead of from ACE files.
- The input is a TOML file run with the new ``ndpp`` command, which checks the
  input and the nuclear data before processing and reports every problem at
  once (:ref:`usersguide_input`).
- The output is an HDF5 file with a documented layout
  (:ref:`usersguide_output`), which records the input each library was made
  from. A stopped run resumes where it stopped.
- All of the numerical work is done by a C++ core, parallelized with OpenMP.
- Incoming energy grids are refined adaptively, then thinned, so that linear
  interpolation between points reproduces every entry to within
  ``grid_tolerance`` times the total of its row.
- Elastic scattering below the free gas cutoff accounts for the thermal motion
  of the target with an accurate free gas kernel, including anisotropic
  scattering in the center-of-mass frame.
- Thermal scattering (S(a,b)) libraries are supported: coherent and
  incoherent elastic scattering, and inelastic scattering in its discrete and
  continuous forms.
- Inelastic scattering is written both without (``inelastic``) and with
  (``nu_inelastic``) the neutron multiplicity of (n,xn) reactions.
- Settings can be changed for each library, and temperatures chosen per
  library.
- Scattering is available as Legendre moments up to order 10 or as up to 32
  equal-width cosine bins.

----------------
Removed Features
----------------

- The Fortran code, the ``ndpp.xml`` input file, ACE data and the ASCII and
  binary output formats of NDPP 1.0.
- Combining libraries into materials.
