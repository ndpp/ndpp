===================================================
The NDPP Continuous Energy Data Pre-Processing Code
===================================================

NDPP (the Nuclear Data Pre-Processor) pre-processes continuous-energy nuclear
data so that a Monte Carlo transport code can tally multi-group cross sections
with outgoing energy and angle dependence, such as scattering moment matrices
and fission spectra, with far less statistical noise. For each incoming
energy, NDPP integrates a library's secondary energy and angle distributions
over the outgoing energy groups, as Legendre moments or cosine histograms, in
the group structure the user chooses. The Monte Carlo code then looks these
results up at each collision instead of tallying the outgoing neutron.

NDPP reads nuclear data libraries in OpenMC's HDF5 format, through the
`OpenMC`_ Python API, and writes its results to an HDF5 file. Its numerical
core is written in C++ and parallelized with OpenMP.

NDPP is developed by `Adam Nelson`_ and contributors.

.. _OpenMC: https://docs.openmc.org
.. _Adam Nelson: mailto:nelsonag@umich.edu

.. toctree::
    :maxdepth: 1

    quickinstall
    usersguide/index
    methods/index
    verification
    releasenotes/index
    publications
    license
