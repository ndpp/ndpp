.. _methods_cross_sections:

============================
Cross Section Representation
============================

NDPP reads continuous-energy nuclear data in the HDF5 format of OpenMC_,
through OpenMC's Python API (:mod:`openmc.data`). These libraries are made from
evaluated nuclear data files, such as `ENDF/B`_, with the NJOY_ nuclear data
processing system, either directly or by converting ACE files; ready-made
libraries for several evaluations are distributed by the OpenMC project.

A neutron library contains continuous-energy cross sections for elastic
scattering, fission (or first-chance fission, second-chance fission, etc.),
inelastic scattering, :math:`(n,xn)`, :math:`(n,\gamma)`, and other
reactions, at one or more temperatures. Reactions with neutrons in the exit
channel carry secondary angle and energy distributions in the forms of the
ENDF format (two-body angular distributions, continuous tabular, Kalbach-Mann,
correlated energy-angle, N-body phase space, Maxwell, evaporation and Watt
spectra, and others), and fissionable nuclides also carry prompt and delayed
neutron yields and delayed neutron precursor data. Thermal scattering
libraries carry the :math:`S(\alpha,\beta,T)` scattering law of bound
scatterers as coherent and incoherent elastic and incoherent inelastic
scattering data.

NDPP uses the secondary distributions, yields and cross sections of the
scattering and fission reactions; it does not use absorption reactions,
photon production or the unresolved resonance probability tables.

.. _OpenMC: https://docs.openmc.org
.. _NJOY: https://www.njoy21.io
.. _ENDF/B: https://www.nndc.bnl.gov/endf/
