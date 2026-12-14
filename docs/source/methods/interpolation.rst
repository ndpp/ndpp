.. _methods_interpolation:

=======================================
Distributions at an Incoming Energy
=======================================

Secondary distributions are tabulated at a set of incoming energies
:math:`E_i`. NDPP integrates them at the incoming energies of its own grid
(:ref:`methods_energy_grid`), which generally fall between the tabulated
ones, so before each integration it builds the distribution at the incoming
energy :math:`E` from the two tables that bound it. This chapter describes
that construction, and the conversion of the distributions that are not
tabulated to tabulated form.

-------------------------
Incoming Energy Interval
-------------------------

For :math:`E_i < E \le E_{i+1}`, the tables of :math:`E_i` and
:math:`E_{i+1}` are combined with the interpolation factor

.. math::
    :label: interpolation-factor

    f = \frac{E - E_i}{E_{i+1} - E_i}.

Below the first tabulated energy the first interval is used, and above the
last one the last interval; :math:`f` is zero for an interval of zero width.
The factor is linear in :math:`E` whatever interpolation law the data give
for the incoming energy. The one
exception is an uncorrelated outgoing energy distribution whose incoming
energy interpolation is a single histogram region: there the table of
:math:`E_i` is used as it is.

----------------------------
Unit-Base Interpolation
----------------------------

Outgoing energy distributions at neighboring incoming energies usually cover
different ranges of :math:`E'`, so interpolating their densities at the same
:math:`E'` would smear the end points. NDPP instead uses unit-base
interpolation. Let the lower table have the points :math:`x_{1,j}` and
densities :math:`p_{1,j}` on :math:`[a_1, b_1]`, and the upper table
:math:`x_{2,j}` and :math:`p_{2,j}` on :math:`[a_2, b_2]`. Each table is mapped
to the unit interval by

.. math::
    :label: unit-base-map

    u = \frac{x - a_m}{b_m - a_m}, \qquad m = 1, 2,

and the union of the mapped points of both tables forms the grid
:math:`u_k` of the result (points closer than :math:`10^{-12}` are merged).
This is how a Monte Carlo code samples these data: it chooses the lower table
with probability :math:`1 - f` or the upper one with probability :math:`f`,
samples :math:`E'` from that table, and maps it linearly from the table's
domain onto the interpolated domain

.. math::
    :label: unit-base-domain

    [E_1, E_K] = (1 - f) [a_1, b_1] + f [a_2, b_2].

The distribution at :math:`E` is therefore the mixture of the two tables, each
mapped onto :math:`[E_1, E_K]`. At each :math:`u_k`, the position is mapped
back to the interpolated domain and the densities are combined with each
table's probability and the ratio of its width to the interpolated one:

.. math::
    :label: unit-base-interpolation

    \begin{aligned}
    x_k &= (1 - f) \left[ a_1 + u_k (b_1 - a_1) \right]
           + f \left[ a_2 + u_k (b_2 - a_2) \right], \\
    p_k &= \frac{(1 - f) (b_1 - a_1) \, p_1(u_k)
           + f (b_2 - a_2) \, p_2(u_k)}{E_K - E_1}.
    \end{aligned}

(Weighting the densities by :math:`1 - f` and :math:`f` alone, as earlier
versions of NDPP did, gives the narrower table too much weight whenever the
two tables have different widths.)

Each table's density is evaluated on the interval of its own mapped points
that holds :math:`u_k`, with the table's interpolation law, so a histogram
table keeps the density of the right interval at its own points. Densities
made negative by round-off are set to zero, and the result is renormalized:
its integral, exact for histogram and linear-linear data, is divided out. The
result has the interpolation law of the lower table.

When the cosine distribution depends on the outgoing energy (Kalbach-Mann and
correlated data), the mixture of the two tables cannot be written as one
table with interpolated cosine distributions: at a given :math:`E'` the
cosine distribution is that of the table the neutron was sampled from. NDPP
therefore integrates these data as the sum of the two tables, each mapped
onto :math:`[E_1, E_K]` with its density scaled by
:math:`(b_m - a_m)/(E_K - E_1)` and by its probability, and each with its own
cosine distributions (or Kalbach-Mann slope and precompound fraction). This is
exact for the mixture.

Unit-base interpolation is applied to

* tabulated outgoing energy distributions of uncorrelated (continuous
  tabular) data;
* tabulated cosine distributions, uncorrelated, two-body or correlated. These
  all span :math:`[-1, 1]`, so the map of :eq:`unit-base-map` is the identity
  and the method reduces to interpolating the densities on the union of the
  two tables' cosines.

Correlated Cosine Distributions
+++++++++++++++++++++++++++++++

In correlated energy-angle data, each tabulated outgoing energy of each
incoming energy has its own cosine distribution. Each of the two mapped
tables keeps the cosine distributions of its own tabulated outgoing
energies (see above).

The cosine distribution at an outgoing energy between two of these points is
that of the nearer point (:ref:`methods_continuum`).

------------------------------------
Analytic Outgoing Energy Spectra
------------------------------------

Maxwell, evaporation and Watt spectra are analytic functions of :math:`E'`
whose parameters are tabulated in :math:`E`. With :math:`U` the restriction
energy, the outgoing energies run from 0 to :math:`E - U`, and the normalized
densities are

.. math::
    :label: analytic-spectra

    \begin{aligned}
    \text{Maxwell:} \quad & f(E') = \frac{\sqrt{E'}}{I} e^{-E'/\theta},
    & I &= \theta^{3/2} \left[ \frac{\sqrt{\pi}}{2} \operatorname{erf}
       \sqrt{x} - \sqrt{x} e^{-x} \right], \\
    \text{evaporation:} \quad & f(E') = \frac{E'}{I} e^{-E'/\theta},
    & I &= \theta^2 \left[ 1 - e^{-x} (1 + x) \right], \\
    \text{Watt:} \quad & f(E') = \frac{e^{-E'/a}}{I} \sinh \sqrt{b E'},
    & I &= \frac{a}{2} \sqrt{\frac{\pi a b}{4}} e^{ab/4} \left[
       \operatorname{erf}\left(\sqrt{x} - \sqrt{\tfrac{ab}{4}}\right) +
       \operatorname{erf}\left(\sqrt{x} + \sqrt{\tfrac{ab}{4}}\right)
       \right] - a e^{-x} \sinh \sqrt{b (E - U)},
    \end{aligned}

where :math:`\theta(E)`, :math:`a(E)` and :math:`b(E)` are the tabulated
parameters, and :math:`x = (E - U)/\theta` (or :math:`(E - U)/a` for the Watt
spectrum). Each normalization :math:`I` is the integral of the unnormalized
density from 0 to :math:`E - U`; the same expressions with :math:`x` replaced
by :math:`y = E'/\theta` (or :math:`E'/a`) give the integral
:math:`F(E')` from 0 to any :math:`E'`.

In the laboratory frame (the only frame evaluated data use for these
spectra), the probability of an outgoing group is therefore exact:

.. math::
    :label: analytic-group

    \int_{E_{g-1}}^{E_g} f(E') \, dE' = \frac{F(\min(E_g, E - U)) -
    F(E_{g-1})}{I}.

For :math:`y < 0.1` each closed form is the difference of terms much larger
than :math:`F` and loses digits to cancellation, so there :math:`F(E')` is
computed instead as :math:`\int_0^{\sqrt{E'}} 2t f(t^2) \, dt` with a
20-point Gauss-Legendre rule, which is exact to round-off for these smooth,
nearly polynomial integrands.

In the center-of-mass frame, the density is needed at arbitrary
:math:`E'`, so NDPP linearizes it at each incoming energy on
:math:`[10^{-5}\text{ eV}, E - U]`: starting from the two end points, it
bisects every interval whose midpoint density differs from the linear
interpolation of its ends by more than :math:`10^{-5}` relative to the
density, up to 32,768 points. The linear-linear table is then integrated like
any other tabulated distribution.

The general evaporation spectrum, :math:`f(E') = g(E'/\theta(E)) /
\theta(E)`, is already a tabulated function. Its points are scaled by
:math:`\theta(E)`, cut at :math:`E - U`, and the table, with the
interpolation law of :math:`g`, is renormalized over the result.

-------------------------------------
Other Cosine Distributions
-------------------------------------

A uniform cosine distribution becomes a two-point histogram on its range, and
an absent one (isotropic scattering) a histogram of 1/2 on :math:`[-1, 1]`.
Cosine distributions given as Legendre series, or as mixtures of
distributions, are tabulated at 401 equally spaced cosines on :math:`[-1, 1]`
with linear-linear interpolation, with any negative values of the series set
to zero.
