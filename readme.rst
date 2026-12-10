====================================
NDPP: the Nuclear Data Pre-Processor
====================================

NDPP pre-processes continuous-energy nuclear data so that a Monte Carlo
transport code can tally multi-group cross sections with outgoing energy and
angle dependence, such as scattering moment matrices and fission spectra, with
far less statistical noise. For each incoming energy, NDPP integrates a
library's secondary energy and angle distributions over the outgoing energy
groups (as Legendre moments or cosine histograms), on an incoming energy grid
refined until linear interpolation meets a tolerance. A Monte Carlo code then
looks the result up at each collision instead of tallying the outgoing
neutron.

NDPP reads OpenMC's HDF5 nuclear data libraries through the OpenMC Python API
(``openmc.data``) and writes its results to an HDF5 file. Its numerical core
is written in C++ and parallelized with OpenMP; a thin Python layer handles
the input, the nuclear data and the output.

Quick start
-----------

.. code-block:: sh

    python -m pip install "openmc @ git+https://github.com/openmc-dev/openmc.git@develop"
    python -m pip install .
    ndpp ndpp.toml

where ``ndpp.toml`` is an input file such as:

.. code-block:: toml

    cross_sections = "/path/to/cross_sections.xml"
    libraries = ["H1", "O16", "U235"]
    thermal = ["c_H_in_H2O"]
    groups = "CASMO-70"

    [scatter]
    order = 3

See the documentation in ``docs/`` (build it with ``make html`` there) for
installation, the input and output formats, and the methods.

NDPP is developed by Adam Nelson and contributors.
