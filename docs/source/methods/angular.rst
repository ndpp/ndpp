.. _methods_angular:

==========================
Angular Representation
==========================

NDPP represents the dependence of each group-to-group entry on the
laboratory scattering cosine :math:`\mu` in one of two ways, chosen with the
``format`` key of the ``[scatter]`` table: as Legendre moments or as
probabilities of equal-width cosine bins. This chapter describes the two
representations and the parts of their calculation shared by all
distributions. How the cosine integral is done for each kind of distribution
is described in the chapters on those distributions.

-----------------
Legendre Moments
-----------------

The Legendre moments of the outgoing group :math:`g` are

.. math::
    :label: angular-moments

    S_{l,g}(E) = \int_{E_{g-1}}^{E_g} dE' \int_{-1}^{1} d\mu \, P_l(\mu)
    f(E \rightarrow E', \mu), \qquad l = 0, 1, \dots, L.

They are the coefficients of the truncated expansion

.. math::
    :label: legendre-expansion

    \int_{E_{g-1}}^{E_g} dE' f(E \rightarrow E', \mu) \approx
    \sum_{l=0}^{L} \frac{2l + 1}{2} S_{l,g}(E) P_l(\mu),

so :math:`S_{0,g}` is the probability of scattering into group :math:`g`, and
:math:`S_{1,g}` the probability times the average cosine of scattering into
it. Since :math:`|P_l(\mu)| \le 1`, :math:`|S_{l,g}| \le S_{0,g}` for every
order. Wherever a kernel evaluates the polynomials at many cosines, it uses
Bonnet's recursion,

.. math::
    :label: bonnet

    (l + 1) P_{l+1}(\mu) = (2l + 1) \mu P_l(\mu) - l P_{l-1}(\mu),

starting from :math:`P_0 = 1` and :math:`P_1 = \mu`.

Tabulated Cosine Distributions
++++++++++++++++++++++++++++++

When a distribution is given as a function of the laboratory cosine (the
uncorrelated and correlated distributions in the laboratory frame of
:ref:`methods_continuum`), the cosine distribution :math:`p(\mu)` is a table
of points :math:`\mu_1 < \dots < \mu_K` with an interpolation law between
them. Its moments are integrated interval by interval,

.. math::
    :label: tabular-cosine-moments

    \int_{-1}^{1} P_l(\mu) p(\mu) \, d\mu = \sum_{k=1}^{K-1}
    \int_{\mu_k}^{\mu_{k+1}} P_l(\mu) p(\mu) \, d\mu,

each with a 20-point Gauss-Legendre rule mapped onto the interval. On one
interval a histogram or linear-linear :math:`p(\mu)` is a polynomial of
degree at most one, so the integrand is a polynomial of degree at most
:math:`l + 1`, which the rule integrates exactly up to :math:`l = 38`; the
kinks of the table at its points cost no accuracy because the rule never
spans one. The logarithmic laws are smooth on each interval and are
integrated to round-off.

An earlier version of NDPP replaced :math:`p(\mu)` by a single polynomial of
degree 19 through 20 points on :math:`[-1, 1]` (a Lagrange-Gauss rule). That
is exact only for distributions that are themselves polynomials, and on
tables with kinks it gave relative errors of up to :math:`10^{-3}` in the
higher moments (:ref:`verification`).

Discrete cosines :math:`\mu_k` with probabilities :math:`p_k` have the moments
:math:`\sum_k p_k P_l(\mu_k)`.

--------------
Cosine Bins
--------------

With the histogram representation, the cosine range is divided into
:math:`K` bins of equal width bounded by :math:`\mu_k = -1 + 2k/K`, and NDPP
computes the probability of each,

.. math::
    :label: angular-bins

    H_{k,g}(E) = \int_{E_{g-1}}^{E_g} dE' \int_{\mu_{k-1}}^{\mu_k} d\mu \,
    f(E \rightarrow E', \mu), \qquad k = 1, \dots, K.

A tabulated distribution of the laboratory cosine is integrated over each
bin exactly, split at the tabulated points inside the bin (with an 8-point
Gauss-Legendre rule on each piece for the logarithmic laws). A discrete cosine adds its
whole probability to the bin that holds it, and a cosine of exactly 1 to the
last bin. Kernels that integrate in another variable (the center-of-mass
cosine, for instance) split their integrals where the laboratory cosine
crosses a bin boundary, so that each piece lies in one bin.

The histogram representation describes strongly forward-peaked scattering
with non-negative probabilities, which a truncated Legendre expansion
cannot; the Legendre representation is the more compact one for transport
codes that use moments.

-------------------------------
Normalization and Thresholds
-------------------------------

Every distribution is normalized to one, but the integrals over the outgoing
groups can sum to slightly less or more than one: some outgoing energies may
lie outside the group structure, and each quadrature has a small error.
NDPP therefore divides the integrals of each distribution, at each incoming
energy, by their sum over the outgoing groups, the sum of the :math:`P_0`
moments or of all bins. With several distributions for one product, each is
normalized before it is weighted by its applicability.

Group-to-group entries that are negligible are then removed. At each incoming
energy, the entries of each outgoing group whose :math:`P_0` moment (or sum
over bins) is less than ``minimum_relative_threshold`` times the sum over all
groups are set to zero, and only the range of groups from the lowest to the
highest non-zero one is stored (:ref:`usersguide_output`).
