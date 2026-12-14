.. _methods_continuum:

=====================================
Continuum Energy-Angle Distributions
=====================================

Reactions other than two-body scattering emit neutrons with a continuous
distribution in both energy and angle: inelastic scattering to the continuum,
:math:`(n,xn)` reactions, and fission. Their secondary distributions are given
either in the laboratory frame or in the center-of-mass frame, in one of four
forms:

Uncorrelated
    The outgoing energy and the cosine are independent,
    :math:`f(E', \mu) = g(E') \, p(\mu)`, with :math:`g` a tabulated or
    analytic spectrum and :math:`p` a tabulated cosine distribution (or
    isotropic) that depends on the incoming energy only.

Kalbach-Mann
    The systematics of Kalbach,

    .. math::
        :label: kalbach-mann

        f(E', \mu) = g(E') \frac{a}{2 \sinh a} \left[ \cosh(a \mu) + r
        \sinh(a \mu) \right],

    with the outgoing energy distribution :math:`g`, the slope :math:`a` and
    the precompound fraction :math:`r` tabulated as functions of :math:`E'`
    (a zero slope is the isotropic limit). These data are always in the
    center-of-mass frame.

Correlated
    Each tabulated outgoing energy :math:`E'_j` has its own cosine
    distribution :math:`p_j(\mu)`, continuous or discrete. Between the
    tabulated outgoing energies, NDPP uses the cosine distribution that
    OpenMC samples, :math:`f(E', \mu) = g(E') \, p_{j(E')}(\mu)`: with
    histogram outgoing energy data, that of the lower point; otherwise that
    of the point nearer in the cumulative distribution, so it changes where
    the interval's probability is split in half.

N-body phase space
    For one of :math:`n` particles (3, 4 or 5) of total mass :math:`A_p`
    neutron masses, the outgoing energy in the center-of-mass frame has the
    density

    .. math::
        :label: n-body

        f(E') = C_n \sqrt{E'} \left( E'_{max} - E' \right)^{3n/2 - 4}, \qquad
        E'_{max} = \frac{A_p - 1}{A_p} \left( \frac{A}{A + 1} E + Q \right),

    isotropic in that frame, with :math:`C_3 = 4 / (\pi E_{max}'^2)`,
    :math:`C_4 = 105 / (32 E_{max}'^{7/2})` and :math:`C_5 = 256 / (14 \pi
    E_{max}'^5)`.

The distribution at each incoming energy is first built from the tabulated
ones as described in :ref:`methods_interpolation`. NDPP then integrates it
over the outgoing groups in the frame of its data, as the following sections
describe, and normalizes the result (:ref:`methods_angular`). The results are
always in the laboratory frame: only the variables of integration differ.

---------------------
Laboratory Frame
---------------------

Uncorrelated Distributions
++++++++++++++++++++++++++

In the laboratory frame, an uncorrelated distribution integrates as a
product:

.. math::
    :label: uncorrelated-lab

    S_{l,g}(E) = \left[ \int_{E_{g-1}}^{E_g} g(E') \, dE' \right]
    \left[ \int_{-1}^{1} P_l(\mu) \, p(\mu) \, d\mu \right].

The energy integral is exact for histogram and linear-linear tables and uses
an 8-point Gauss-Legendre rule on each tabulated interval for the logarithmic
interpolation laws. The cosine integral is computed interval by interval, as in
:eq:`tabular-cosine-moments`, or over each cosine bin split at the tabulated
cosines for the histogram representation.

Correlated Distributions
++++++++++++++++++++++++

On each tabulated interval :math:`[E'_j, E'_{j+1}]`, the cosine distribution
is :math:`p_j` up to the switch point :math:`\bar{E}'_j` and :math:`p_{j+1}`
above it. For histogram outgoing energy data :math:`\bar{E}'_j = E'_{j+1}`;
for linear-linear data it is the root of
:math:`\int_{E'_j}^{\bar{E}'_j} g \, dE' = \frac{1}{2}
\int_{E'_j}^{E'_{j+1}} g \, dE'` (a quadratic; bisection for the
logarithmic laws). NDPP computes the angular integrals of every :math:`p_j` once (interval
by interval, :eq:`tabular-cosine-moments`, or over each bin, for continuous
cosines; as sums
over the points for discrete ones) and adds each part's share of the
outgoing energy distribution times the angular integrals of its cosine
distribution:

.. math::
    :label: correlated-lab

    S_{l,g}(E) = \sum_j \left[ \int_{[E'_j, \bar{E}'_j] \cap g} g(E') \, dE'
    \right] p_{j,l} + \left[ \int_{[\bar{E}'_j, E'_{j+1}] \cap g} g(E') \,
    dE' \right] p_{j+1,l},

where :math:`p_{j,l}` is the moment of order :math:`l` of :math:`p_j`. The energy integrals are exact
for histogram and linear-linear outgoing energy tables, and use a 20-point
Gauss-Legendre rule for the logarithmic laws. Continuous thermal inelastic
scattering data interpolate and smear their cosines instead
(:ref:`methods_thermal`).

N-Body Phase Space
++++++++++++++++++

N-body data are given in the center-of-mass frame in practice. When they are
given in the laboratory frame, NDPP integrates the laboratory density over
each group with a composite Simpson's 3/8 rule on 202 outgoing energies, and,
at each one, over the cosine with a 20-point Gauss-Legendre rule (for
Legendre moments) or exactly (for cosine bins), from the smallest cosine at
which the density is positive.

-----------------------------
Center-of-Mass Frame
-----------------------------

Distributions in the center-of-mass frame (Kalbach-Mann, correlated data
with continuous cosines, uncorrelated, and N-body data) are integrated over
laboratory-frame groups and cosines with one method, in which the variables
of integration are the center-of-mass outgoing energy and cosine.

Change of Variables
+++++++++++++++++++

Write velocities in units in which a neutron of energy :math:`E` has speed
:math:`\sqrt{E}`. The center of mass moves with speed
:math:`a = \sqrt{E}/(A + 1)` along the incoming direction. A neutron leaving
with center-of-mass energy :math:`E'_{cm} = t^2` and cosine :math:`\mu_{cm}`
has the laboratory energy and cosine

.. math::
    :label: cm-to-lab

    E' = t^2 + a^2 + 2 a t \mu_{cm}, \qquad
    \mu = \frac{t \mu_{cm} + a}{\sqrt{E'}}.

The laboratory density times :math:`dE' \, d\mu` equals the center-of-mass
density times :math:`dE'_{cm} \, d\mu_{cm}` (both are the probability of the
same set of outcomes), so the group integrals need no Jacobian:

.. math::
    :label: cm-moments

    S_{l,g}(E) = \int dE'_{cm} \int_{\mu_{cm} : E' \in g} d\mu_{cm} \,
    f_{cm}(E'_{cm}, \mu_{cm}) \, P_l\big(\mu(E'_{cm}, \mu_{cm})\big).

At each :math:`E'_{cm}`, the laboratory energy :eq:`cm-to-lab` is linear in
:math:`\mu_{cm}`, from :math:`(t - a)^2` to :math:`(t + a)^2`, so the range of
:math:`\mu_{cm}` that lands in each group is known exactly:

.. math::
    :label: cm-group-range

    \frac{E_{g-1} - t^2 - a^2}{2 a t} \le \mu_{cm} \le
    \frac{E_g - t^2 - a^2}{2 a t},

limited to :math:`[-1, 1]`. The center-of-mass energies that reach the groups
at all lie between :math:`(\sqrt{E_0} - a)^2` (when :math:`\sqrt{E_0} > a`) and
:math:`(\sqrt{E_G} + a)^2`, within the range of the distribution.

Cosine Integral
+++++++++++++++

The inner integral, over :math:`\mu_{cm}` at fixed :math:`E'_{cm}`, is taken
over the range :eq:`cm-group-range` of each group, split at the points where
the integrand is not smooth:

* the tabulated center-of-mass cosines of the distribution (uncorrelated
  and correlated data);
* for the histogram representation, the center-of-mass cosines at which the
  laboratory cosine equals an interior bin boundary :math:`m`. From
  :eq:`cm-to-lab`, these are the roots of

  .. math::
      :label: cm-bin-roots

      t^2 \mu_{cm}^2 + 2 a t (1 - m^2) \mu_{cm} + a^2 - m^2 (t^2 + a^2) = 0,

  :math:`\mu_{cm} = \left( -a (1 - m^2) \pm m \sqrt{t^2 - a^2 (1 - m^2)}
  \right) / t`, kept where :math:`t \mu_{cm} + a` has the sign of :math:`m`.
  When :math:`t < a`, the laboratory cosine has a minimum at
  :math:`\mu_{cm} = -t/a` and a boundary can be crossed twice.

Each piece is integrated with a 20-point Gauss-Legendre rule, and each
quadrature point adds to the Legendre moments, or to the bin, of its
laboratory cosine. With the pieces split at the bin crossings, every point of
a piece lies in one bin.

The laboratory cosine, written as a function of the laboratory energy,
:math:`\mu = (E' - t^2 + a^2)/(2 a \sqrt{E'})`, has a branch point at
:math:`E' = 0`. When :math:`t` is close to :math:`a`, which happens for light
targets, the lowest laboratory energies of the range approach it and the
integrand changes rapidly there. NDPP therefore splits each piece further,
from its top down, so that the laboratory energies of the sub-pieces shrink
by factors of 10 (at most 15 times). The branch point then stays at a fixed
relative distance from each sub-piece, where the Gauss-Legendre rule converges
quickly.

Outgoing Energy Integral
++++++++++++++++++++++++

The outer integral, over :math:`E'_{cm}`, uses the variable :math:`\theta`
defined by

.. math::
    :label: cm-theta

    E'_{cm} = E'_{cm,max} \sin^2 \theta, \qquad
    dE'_{cm} = 2 t \sqrt{E'_{cm,max}} \cos \theta \, d\theta,

in which :math:`\sqrt{E'_{cm}}` and :math:`\sqrt{E'_{cm,max} - E'_{cm}}` are
smooth. This removes the square-root behavior of the N-body density at
:math:`E'_{cm} = 0` and of the 3-body density at :math:`E'_{cm,max}`, and is
harmless for densities that are smooth there. The range is divided into
panels whose ends are the energies at which the inner integral is not smooth
in :math:`E'_{cm}`:

* the distribution's own breakpoints: its tabulated outgoing energies, and,
  for correlated data, the switch points :math:`\bar{E}'_j` between them,
  where the cosine distribution in use changes;
* the energies at which a group boundary :math:`E_g` is first or last
  reached, at :math:`\mu_{cm} = \pm 1`: :math:`t = |\sqrt{E_g} - a|` and
  :math:`t = \sqrt{E_g} + a`;
* the energies at which a tabulated center-of-mass cosine :math:`x` meets a
  group boundary, :math:`t^2 + 2 a x t + a^2 = E_g`, or, for the histogram
  representation, a bin boundary; and those at which a group boundary meets
  a bin boundary, :math:`E'_{cm} = E_g + a^2 - 2 a \sqrt{E_g} \, m`. At each
  of these, two curves that split the inner integral cross, and the integral
  over a piece has a kink;
* for the histogram representation, the energies :math:`E'_c = a^2 (1 - m^2)`
  at which the minimum laboratory cosine reaches a bin boundary :math:`m > 0`.

Each panel is integrated with a 20-point Gauss-Legendre rule in
:math:`\theta`. Above an energy :math:`E'_c`, the bin boundary :math:`m` is
crossed at two cosines that separate like :math:`\sqrt{E'_{cm} - E'_c}`, and
the bin integrals inherit that behavior. For a panel that starts within its
own width of such a point, NDPP integrates in :math:`v` with :math:`\theta =
\theta_c + v^2`, in which the integrand is smooth.

Comparisons with adaptive quadrature of :eq:`cm-moments` on synthetic data
of every center-of-mass form agree to within :math:`10^{-10}`, for both
angular representations.
