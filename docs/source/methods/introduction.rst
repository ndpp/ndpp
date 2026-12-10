.. _methods_introduction:

============
Introduction
============

`Monte Carlo`_ tallies are multi-variate functions integrated over some portion 
of phase-space.  The variables of these functions for neutron simulation include 
the neutron's incoming and outgoing energies (:math:`E'` and 
:math:`E`, respectively), direction of motion and change in angle 
(:math:`\Omega` and :math:`\mu`, respectively), and space (:math:`\vec{r}`).  
In an analog tally, each of these dimensions must be adequately represented by 
the sample population. In a production environment it can become prohibitively 
costly to perform this tallying to a sufficient degree of convergence.  The 
prime example of this is tallying multi-group scattering moments in a system 
with anisotropic scattering. The analog Monte Carlo estimator for multi-group 
scattering moments is:

.. math::
    \Sigma_{s,l,g' \rightarrow g,i}\ =\ {\sum\limits_n\:\sum\limits_{MT}\:
    \int\limits_{V_i} \int\limits_{E_{g'}}^{E_{g'-1}}\int\limits_{E_{g}}^{E_{g-1}}
    \int\limits_{-1}^{1} \:N_{n,i}\:\sigma_{s,n,MT}(E')\:f_{n,MT}(E',E,\mu)\:
    P_l(\mu)\:\phi(\vec{r},E')\:d\mu\:dE\:dE'\:dr^3
    \over{\int\limits_{V_i}\int\limits_{E_{g'}}^{E_{g'-1}}\:\phi(\vec{r},E')\:
    dE'\:dr^3}}

where :math:`l` is the Legendre-moment order, :math:`g'` and :math:`g` are the 
incoming and outgoing energy groups, :math:`n` and :math:`MT` are the nuclide
and reaction channels, and :math:`i` is the volumetric region of interest.

However, for certain tallies some of these variables are actually dependent 
variables and the function relating the variables is known from the
continuous-energy nuclear data.  In the above example of multi-group
scattering moments, the :math:`f_{n,MT}(E',E,\mu)` is tabulated in the nuclear
data as a function of the incoming energy, :math:`E'`. If this continuous functional
form is tallied instead of a discrete event (like with an analog estimator), the
tallies' rate of convergence will increased, as discussed in `Moment Tally`_.

However, these functions exist in various, non-concise forms within the
nuclear data.  To convert these functions to a consistent and concise format such as
functional expansion moments as the neutron tracking takes place would be 
quite costly, outweighing any increase in convergence rate by the method.  

The Nuclear Data PreProcessor (NDPP) solves this problem by converting all the 
various forms of these functions for each nuclide in to a single format for each
tally type as a function of :math:`E'`.  The integration over outgoing energies
is also performed, further lessening the dimensionality which must be resolved
statistically.  

If a Monte Carlo code takes advantage of the pre-processing performed by NDPP,
the analog Monte Carlo estimator above is reduced to:

.. math::
    \Sigma_{s,E' \rightarrow g,i}(E',\mu)\ =\ \sum\limits_n\:\sum\limits_{MT}
    \int\limits_{E_{g}}^{E_{g-1}}N_{n,i}\:\sigma_{s,n,MT}(E')\:
    f_{n,MT}(E',E,\mu)dE

where :math:`\int\limits_{E_{g}}^{E_{g-1}}f_{n,MT}(E',E,\mu)dE` is the term
provided (as) a function of :math:`E'`) by NDPP.

NDPP currently only provides the values shown above for the scattering angular
distribution and provides pre-integrated values of :math:`\chi_g`.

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

.. _Monte Carlo: http://en.wikipedia.org/wiki/Monte_Carlo_method
.. _Moment Tally: Adam G. Nelson and William R. Martin, "Improved Convergence of Monte Carlo
  Generated Multi-Group Scattering Moments," *Proc. Int. Conf. Mathematics and
  Computational Methods Applied to Nuclear Science and Engineering*, Sun Valley,
  Idaho, May 5--9 (2013).
