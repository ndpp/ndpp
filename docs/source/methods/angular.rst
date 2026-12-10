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

Lagrange-Gauss Quadrature
+++++++++++++++++++++++++

When a distribution is given as a function of the laboratory cosine (the
uncorrelated and correlated distributions in the laboratory frame of
:ref:`methods_continuum`), its moments are computed with a Lagrange-Gauss
quadrature. The cosine distribution :math:`p(\mu)` is evaluated at the
:math:`K = 20` roots :math:`\mu_k` of :math:`P_K(\mu)` and replaced by its
Lagrange interpolant through those points,

.. math::
    :label: lagrange-interpolant

    p(\mu) \approx \sum_{k=1}^{K} p(\mu_k) \ell_k(\mu), \qquad
    \ell_k(\mu) = \prod_{j \ne k} \frac{\mu - \mu_j}{\mu_k - \mu_j}.

The product of the interpolant, a polynomial of degree :math:`K - 1`, and
:math:`P_l` is integrated exactly by Gauss-Legendre quadrature with
:math:`N = \lceil (K + L - 1)/2 \rceil` points :math:`\mu_n` and weights
:math:`w_n`, so that

.. math::
    :label: lagrange-gauss

    \int_{-1}^{1} P_l(\mu) p(\mu) \, d\mu \approx \sum_{k=1}^{K} p(\mu_k)
    W_{k,l}, \qquad W_{k,l} = \sum_{n=1}^{N} w_n P_l(\mu_n) \ell_k(\mu_n).

The weights :math:`W_{k,l}` depend only on :math:`K` and :math:`L` and are
computed once per run. The rule integrates any cosine distribution that is a
polynomial of degree below :math:`K` exactly; tabulated distributions with
kinks are integrated approximately.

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

A distribution given as a function of the laboratory cosine is integrated
over each bin with a 20-point Gauss-Legendre rule. A discrete cosine adds its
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
