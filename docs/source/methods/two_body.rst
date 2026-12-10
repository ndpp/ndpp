.. _methods_two_body:

=====================================
Two-Body Scattering, Target at Rest
=====================================

In elastic scattering and inelastic scattering to a discrete level, the
neutron and the target leave the collision as two bodies, so the
center-of-mass scattering cosine :math:`\mu_{cm}` determines both the
outgoing energy and the laboratory cosine. The nuclear data give only the
distribution :math:`p(\mu_{cm})` of the center-of-mass cosine. This chapter
describes the integration of these reactions when the target is at rest,
which NDPP uses for discrete inelastic levels at all energies and for
elastic scattering above the free gas cutoff. Below the cutoff, elastic
scattering accounts for the thermal motion of the target
(:ref:`methods_free_gas`).

-----------
Kinematics
-----------

For a reaction with Q-value :math:`Q` (zero for elastic scattering, negative
for a discrete level) on a target at rest, let

.. math::
    :label: two-body-R

    R = A \sqrt{1 + \frac{(A + 1) Q}{A E}},

the ratio of the neutron's speed after the collision in the center-of-mass
frame to the speed of the center of mass; :math:`R = A` for elastic
scattering. The
outgoing energy and the laboratory cosine are

.. math::
    :label: two-body-kinematics

    E' = \frac{E \left( 1 + R^2 + 2 R \mu_{cm} \right)}{(A + 1)^2},
    \qquad
    \mu = \frac{1 + R \mu_{cm}}{\sqrt{1 + R^2 + 2 R \mu_{cm}}}.

The outgoing energy increases linearly with :math:`\mu_{cm}`, from
:math:`E (R - 1)^2 / (A + 1)^2` at :math:`\mu_{cm} = -1` to
:math:`E (R + 1)^2 / (A + 1)^2` at :math:`\mu_{cm} = 1`, so the outgoing group
:math:`g` is reached by the center-of-mass cosines between

.. math::
    :label: two-body-cosine-range

    \mu_{cm,g-1} = \frac{(A + 1)^2 E_{g-1} / E - 1 - R^2}{2 R}
    \quad \text{and} \quad
    \mu_{cm,g} = \frac{(A + 1)^2 E_g / E - 1 - R^2}{2 R},

limited to :math:`[-1, 1]`. Groups whose range lies entirely outside
:math:`[-1, 1]` receive nothing.

Just above the threshold of a discrete level, :math:`R < 1`: the center of
mass moves faster than the neutron within it, and every outgoing neutron
moves forward. The laboratory cosine :eq:`two-body-kinematics` then falls
from 1 at :math:`\mu_{cm} = -1` to its minimum :math:`\sqrt{1 - R^2}` at
:math:`\mu_{cm} = -R` and rises back to 1 at :math:`\mu_{cm} = 1`, so it is
not monotonic in :math:`\mu_{cm}`. The formula holds as it is; the
integration below allows for the non-monotonic mapping.

---------------------
Group Integrals
---------------------

Because the outgoing energy is a function of :math:`\mu_{cm}`, the double
integral over the outgoing group and the laboratory cosine reduces to a single
integral over :math:`\mu_{cm}`. The Legendre moments of group :math:`g` are

.. math::
    :label: two-body-moments

    S_{l,g}(E) = \int_{\mu_{cm,g-1}}^{\mu_{cm,g}} p(\mu_{cm}) \,
    P_l\big(\mu(\mu_{cm})\big) \, d\mu_{cm},

which NDPP evaluates with a 20-point Gauss-Legendre rule on the range of
each group. The mapping :math:`\mu(\mu_{cm})` is smooth for every :math:`R \ne 1`
(its denominator is at least :math:`(R - 1)^2`), and :math:`p(\mu_{cm})` is a
smooth function or a table with modest structure, so the rule is accurate on
the range that each group spans.

For the histogram representation, the probability of cosine bin :math:`k`
in group :math:`g` is the integral of :math:`p(\mu_{cm})` over the part of
:math:`[\mu_{cm,g-1}, \mu_{cm,g}]` on which the laboratory cosine lies in
:math:`[\mu_{k-1}, \mu_k]`. NDPP finds the center-of-mass cosines at which
:math:`\mu(\mu_{cm})` crosses each interior bin boundary by dividing the
group's range into 64 equal parts, looking for a sign change of
:math:`\mu(\mu_{cm}) - \mu_k` in each, and refining each crossing by
bisection. The mapping need not be monotonic, so a boundary may be crossed
more than once. The range is split at all crossings, and the integral of
:math:`p(\mu_{cm})` over each piece, with a 20-point Gauss-Legendre rule, is
added to the bin that holds the laboratory cosine at the piece's midpoint.

The integrals of each incoming energy are then normalized over the outgoing
groups (:ref:`methods_angular`).
