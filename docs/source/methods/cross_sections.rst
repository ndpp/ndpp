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

------------------------------------------
Secondary Distributions Processed by NDPP
------------------------------------------

Each neutron product of a reaction has one or more secondary distributions,
each with an applicability (the probability that it describes the product)
that may depend on the incoming energy, and a yield. NDPP integrates each
distribution over the outgoing groups, normalizes the result over all of
them, and adds the distributions weighted by their applicabilities. The
following table lists the representations NDPP processes and where their
treatment is described.

.. list-table::
    :header-rows: 1
    :widths: 50 50

    * - Representation
      - Treatment
    * - Two-body (elastic or discrete level), tabular, uniform or Legendre
        center-of-mass cosines
      - :ref:`methods_two_body`; :ref:`methods_free_gas` for elastic
        scattering below the free gas cutoff
    * - Uncorrelated: tabular outgoing energy distribution (continuous
        tabular) with tabular, uniform or Legendre cosines, or isotropic
      - :ref:`methods_continuum`
    * - Uncorrelated: Maxwell, evaporation, Watt or general evaporation
        spectrum
      - Tabulated (:ref:`methods_interpolation`), then as above
    * - Kalbach-Mann
      - :ref:`methods_continuum` (center-of-mass frame only)
    * - Correlated energy-angle, tabular or discrete cosines
      - :ref:`methods_continuum` (discrete cosines in the laboratory frame
        only)
    * - N-body phase space
      - :ref:`methods_continuum`
    * - Thermal scattering: coherent elastic, incoherent elastic, and
        incoherent inelastic (discrete or continuous)
      - :ref:`methods_thermal`

Outgoing energy distributions with discrete lines, the Madland-Nix spectrum,
and the other forms not listed are not processed; NDPP stops with an error
that names the unsupported data when it reaches them. Cross sections,
yields and applicabilities may be tabulated with any of the ENDF
interpolation laws, and yields may also be polynomials.

.. _OpenMC: https://docs.openmc.org
.. _NJOY: https://www.njoy21.io
.. _ENDF/B: https://www.nndc.bnl.gov/endf/
