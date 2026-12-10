.. _methods_introduction:

============
Introduction
============

A Monte Carlo transport code can estimate multi-group cross sections, such as
the scattering moment matrices and fission spectra a deterministic code needs,
by tallying neutron interactions as they are simulated. The quantities that
depend on what leaves a collision are the hardest to converge. The analog
estimator of the group-to-group scattering moments of order :math:`l` in a
region :math:`V`, for example, is

.. math::
    :label: analog-moments

    \Sigma_{s,l,g' \rightarrow g} = \frac{\displaystyle \int_V dV
    \int_{E_{g'-1}}^{E_{g'}} dE \sum_{n} \sum_{r} N_n \sigma_{n,r}(E)
    \int_{E_{g-1}}^{E_g} dE' \int_{-1}^{1} d\mu \, \nu_{n,r}(E)
    f_{n,r}(E \rightarrow E', \mu) P_l(\mu) \, \phi(\mathbf{r}, E)}
    {\displaystyle \int_V dV \int_{E_{g'-1}}^{E_{g'}} dE \, \phi(\mathbf{r},
    E)}

where :math:`E` and :math:`E'` are the incoming and outgoing neutron energies,
:math:`\mu` is the cosine of the scattering angle in the laboratory frame,
:math:`n` runs over the nuclides of the region with number densities
:math:`N_n`, :math:`r` over their scattering reactions with cross sections
:math:`\sigma_{n,r}`, neutron yields :math:`\nu_{n,r}`, and secondary energy
and angle distributions :math:`f_{n,r}`, and :math:`P_l` is the Legendre
polynomial of order :math:`l`. An analog estimator samples every one of these
variables: a collision only scores when the outgoing neutron lands in group
:math:`g`, and then with the Legendre polynomial of the cosine it happened to
take. With many groups and anisotropic scattering, most collisions score to
few entries of the matrix, and the variance of the higher moments converges
slowly.

The integrals over :math:`E'` and :math:`\mu` in :eq:`analog-moments` need not
be sampled, since :math:`f_{n,r}` is known from the evaluated nuclear data.
If, at every collision, the tally scores the integral of the distribution over
the outgoing group and the Legendre polynomial instead of the outcome of one
sampled event, every collision contributes to every outgoing group it can
reach, and the moments converge much faster [Nelson2013]_. Evaluating those
integrals during the simulation would be far too costly, however: the
secondary distributions come in a dozen forms (tabulated or analytic,
correlated or not, in the laboratory or the center-of-mass frame), and each
must be integrated over every outgoing group at every collision.

The Nuclear Data Pre-Processor (NDPP) moves this work out of the transport
code. For each nuclide and temperature it integrates the secondary
distributions over the outgoing groups once, as functions of the incoming
energy, and writes them as tables that the transport code interpolates at
each collision. The estimator of :eq:`analog-moments` then reduces to
scoring, at each collision or along each track, the product of the cross
section and the pre-integrated matrix row at the particle's energy:

.. math::
    :label: ndpp-estimator

    \Sigma_{s,l,E \rightarrow g} = \sum_n \sum_r N_n \sigma_{n,r}(E)
    \nu_{n,r}(E) \, S_{n,r,l,g}(E),

where :math:`S_{n,r,l,g}(E)` is the quantity NDPP provides.

--------
Notation
--------

The rest of this manual uses the following conventions.

* :math:`E` is the incoming neutron energy and :math:`E'` the outgoing
  neutron energy, both in the laboratory frame and in eV.
* The outgoing groups are bounded by energies :math:`E_0 < E_1 < \dots <
  E_G`, the ``groups`` of the input, and group :math:`g` is the interval
  :math:`[E_{g-1}, E_g]`. Group 1 is the lowest energy group, as in the
  output file.
* :math:`\mu` is the cosine of the angle between the incoming and outgoing
  directions in the laboratory frame. Quantities in the center-of-mass frame
  carry the subscript :math:`cm`: :math:`E'_{cm}` and :math:`\mu_{cm}`.
* :math:`A` is the atomic weight ratio of the target (its mass in neutron
  masses), and :math:`kT` its temperature in eV.
* :math:`f(E \rightarrow E', \mu)` is a secondary distribution normalized so
  that its integral over all :math:`E'` and :math:`\mu` is one.

-----------------------------
Quantities Computed by NDPP
-----------------------------

For a distribution :math:`f`, NDPP computes either the Legendre moments of
each outgoing group,

.. math::
    :label: legendre-moments

    S_{l,g}(E) = \int_{E_{g-1}}^{E_g} dE' \int_{-1}^{1} d\mu \, P_l(\mu)
    f(E \rightarrow E', \mu), \qquad l = 0, 1, \dots, L,

or, for the histogram representation, the probabilities of :math:`K`
equal-width bins in the laboratory cosine,
:math:`\mu_k = -1 + 2k/K`,

.. math::
    :label: histogram-bins

    H_{k,g}(E) = \int_{E_{g-1}}^{E_g} dE' \int_{\mu_{k-1}}^{\mu_k} d\mu \,
    f(E \rightarrow E', \mu), \qquad k = 1, \dots, K.

The order :math:`L` (at most 10) or the number of bins :math:`K` (at most 32)
is the ``order`` of the input. Both representations are discussed in
:ref:`methods_angular`. From these, NDPP builds the following tables for each
library, each a function of :math:`E`:

Elastic scattering
    :math:`S_{l,g}(E)` or :math:`H_{k,g}(E)` of elastic scattering (MT 2) at
    each temperature, normalized so that the :math:`P_0` moments (or all
    bins) sum to one over the outgoing groups. Below the free gas cutoff, the
    distribution includes the thermal motion of the target
    (:ref:`methods_free_gas`); above it, the target is at rest
    (:ref:`methods_two_body`). For a thermal scattering library, this table
    holds all of its scattering, elastic and inelastic
    (:ref:`methods_thermal`).

Inelastic scattering
    The sum over the non-elastic, non-fission reactions :math:`r` that emit
    prompt neutrons (the discrete inelastic levels and the continuum,
    :math:`(n,xn)`, and reactions such as :math:`(n,n'\alpha)`) of the cross
    section times the moments of each, :math:`\sum_r \sigma_r(E) S_{r,l,g}(E)`, so that the
    :math:`P_0` moments sum to the total inelastic cross section. These
    reactions do not depend on temperature.

Nu-inelastic scattering
    The same sum with each reaction also weighted by its neutron yield,
    :math:`\sum_r \sigma_r(E) \nu_r(E) S_{r,l,g}(E)`, so that an
    :math:`(n,2n)` reaction counts twice. This is the matrix used for
    transport.

Fission spectra
    For fissionable nuclides, the total, prompt, and delayed (one per
    precursor group) fission neutron spectra, integrated over each outgoing
    group and normalized to one (:ref:`methods_chi`).

Each of these tables is computed on its own grid of incoming energies, chosen
so that linear interpolation between the grid points reproduces the
integrals to within ``grid_tolerance`` (:ref:`methods_energy_grid`).

------------------------
Overview of Program Flow
------------------------

To provide the pre-integrated nuclear data to a Monte Carlo code, NDPP performs
the following steps:

1. Read the input file, which gives the libraries and temperatures to process,
   the outgoing energy group structure, and the representation of the angular
   data (Legendre moments or cosine bins). Check it, the nuclear data it names,
   and the output file, and stop if there are any problems.

2. For each library:

   a. Read the nuclear data with the OpenMC Python API.

   b. For each kind of data (inelastic scattering once, since it does not
      depend on temperature; then elastic scattering and fission spectra, or
      thermal scattering, at each temperature):

      i. For each reaction, start from a coarse grid of incoming energies and
         compute, at each one, the outgoing group-to-group matrix: the
         integral of the secondary energy and angle distribution over each
         outgoing group, as Legendre moments or cosine bins.

      ii. Add incoming energies between neighboring points wherever linear
          interpolation between them does not reproduce the matrix computed
          at the midpoint to within the tolerance.

      iii. Combine the reactions on the union of their grids, weighted by
           their cross sections, and remove the points that linear
           interpolation reproduces to within the tolerance.

   c. Write the library's results to the output file.

All of step 2b is done by NDPP's C++ core, in parallel over incoming energies.

The chapters that follow describe, in turn, the nuclear data NDPP reads
(:ref:`methods_cross_sections`), how the angular dependence is represented
(:ref:`methods_angular`), how a distribution is formed at an incoming energy
between its tabulated ones (:ref:`methods_interpolation`), the integration of
each kind of distribution (:ref:`methods_two_body`, :ref:`methods_free_gas`,
:ref:`methods_continuum` and :ref:`methods_thermal`), the fission spectra
(:ref:`methods_chi`), and the construction of the incoming energy grids
(:ref:`methods_energy_grid`).

----------
References
----------

.. [Nelson2013] Adam G. Nelson and William R. Martin, "Improved Convergence of
   Monte Carlo Generated Multi-Group Scattering Moments," *Proc. Int. Conf.
   Mathematics and Computational Methods Applied to Nuclear Science and
   Engineering*, Sun Valley, Idaho, May 5--9 (2013).
