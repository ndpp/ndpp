.. _methods_free_gas:

=============================
Free Gas Elastic Scattering
=============================

At incoming energies comparable to the thermal energy of the target nuclei,
the motion of the target changes the outcome of elastic scattering: the
neutron can gain energy, and the angular distribution in the laboratory frame
broadens. NDPP accounts for this with the free gas model, in which the
target nuclei move with a Maxwellian distribution of velocities at the
temperature :math:`T` and the elastic cross section is constant. It is used for
elastic scattering at incoming energies up to ``freegas_cutoff`` times
:math:`kT` (400 by default; at all energies for nuclides lighter than a
neutron, that is, hydrogen-1); above the cutoff the target is treated as at
rest (:ref:`methods_two_body`).

---------------------
The Free Gas Kernel
---------------------

For isotropic scattering in the center-of-mass frame, the double-differential
scattering kernel of a free gas is, up to a constant factor that cancels when
the result is normalized,

.. math::
    :label: free-gas-kernel

    \sigma(E \rightarrow E', \mu) \propto \sqrt{\frac{E'}{E}}
    \frac{1}{\sqrt{4 \pi \alpha}} \exp\left( -\frac{(\alpha + \beta)^2}{4
    \alpha} \right),

with the momentum and energy transfers

.. math::
    :label: free-gas-alpha-beta

    \alpha = \frac{E + E' - 2 \mu \sqrt{E E'}}{A kT}, \qquad
    \beta = \frac{E' - E}{kT}.

The kernel is singular at :math:`\alpha = 0`, that is, forward scattering
with no change of energy, and at incoming energies well above :math:`kT` it
is sharply peaked in :math:`\mu` at each :math:`E'`. Both make
:eq:`free-gas-kernel` hard to integrate directly in :math:`\mu`.

------------------
Cosine Integral
------------------

Both difficulties disappear in the variable :math:`s = \sqrt{\alpha}`. Since
:math:`\alpha` is linear in :math:`\mu`,
:math:`d\mu = -A kT \, s \, ds / \sqrt{E E'}`, and the cosine integral of the
kernel times a Legendre polynomial becomes

.. math::
    :label: free-gas-s-integral

    \int_{-1}^{1} \sigma(E \rightarrow E', \mu) P_l(\mu) \, d\mu \propto
    \frac{A kT}{E \sqrt{4 \pi}} \int_{s_-}^{s_+} \exp\left( -\frac{1}{4}
    \left( s + \frac{\beta}{s} \right)^2 \right) P_l\big(\mu(s)\big) \, ds,

with

.. math::
    :label: free-gas-mu-of-s

    \mu(s) = \frac{E + E' - A kT \, s^2}{2 \sqrt{E E'}}, \qquad
    s_\mp = \frac{\left| \sqrt{E} \mp \sqrt{E'} \right|}{\sqrt{A kT}}.

The integrand is a smooth, bounded bump with its maximum at
:math:`s = \sqrt{|\beta|}`. NDPP limits the integral to the window in which
the exponential exceeds :math:`10^{-14}` of its maximum, that is, where

.. math::
    :label: free-gas-window

    \left| s + \frac{\beta}{s} \right| \le 2 \sqrt{\max(\beta, 0) -
    \ln 10^{-14}},

intersected with :math:`[s_-, s_+]`, and integrates it with a 32-point
Gauss-Legendre rule on each side of the peak. For the histogram
representation, :math:`s` decreases as :math:`\mu` increases, so the cosine
bin :math:`[\mu_{k-1}, \mu_k]` is the interval :math:`[s(\mu_k),
s(\mu_{k-1})]`, and each bin's part of the window is integrated the same way.

Because the cosine integral is a deterministic quadrature of a smooth
integrand, the result is a smooth function of :math:`E'`, apart from kinks
at :math:`E' = E` and at :math:`E' = \left( \frac{A - 1}{A + 1} \right)^2 E`,
the lowest outgoing energy of a collision with a target at rest.

------------------------
Outgoing Energy Integral
------------------------

The cosine integrals are integrated over the outgoing energies of each group
with adaptive Simpson quadrature, separately on the pieces of the group
between the two kinks above. The outgoing energies are limited to

.. math::
    :label: free-gas-emax

    E' \le \left( \sqrt{E} + 40 \sqrt{\frac{(A + 1) kT}{A}} \right)^2,

beyond which the kernel is negligible. Each interval is halved until the
two-panel and one-panel Simpson estimates of every Legendre moment (or every
bin) differ by less than 15 times its share of the absolute tolerance, and the
two-panel estimate with Richardson's correction is kept. Every interval is
halved at least four times, so that a narrow peak inside a wide interval is
not missed by the first error estimate, and at most 30 times. All moments are
checked, not only :math:`P_0`, because the higher moments have structure
that the :math:`P_0` integrand lacks, in particular at incoming energies far
below :math:`kT` and for light targets.

The absolute tolerance is :math:`10^{-7}` times an estimate of the integral
of the :math:`P_0` kernel over all outgoing energies, from a 256-point midpoint
rule on each side of :math:`E`. The results are normalized over the outgoing
groups at the end (:ref:`methods_angular`).

----------------------------------------
Anisotropic Center-of-Mass Scattering
----------------------------------------

Elastic scattering becomes anisotropic in the center-of-mass frame as the
incoming energy increases. NDPP includes the
anisotropy in the free gas kernel, with the center-of-mass cosine
distribution :math:`p(\mu_{cm})` of the nuclear data at the incoming energy
:math:`E` independent of the target velocity, as OpenMC samples it. The kernel
:eq:`free-gas-kernel` at each :math:`(E', \mu)` is multiplied by the ratio of
the anisotropic kernel to the isotropic one, which this section derives.

Write velocities in units in which a neutron of energy :math:`E` has speed
:math:`\sqrt{E}`, and let :math:`\mathbf{v}` and :math:`\mathbf{v}'` be the
neutron velocities before and after the collision, with
:math:`\mathbf{q} = \mathbf{v} - \mathbf{v}'`. The velocity of the center of
mass is :math:`\mathbf{V}_c = (\mathbf{v} + A \mathbf{V})/(A + 1)`, where
:math:`\mathbf{V}` is the target velocity. Elastic scattering conserves the
neutron's speed in the center-of-mass frame, :math:`|\mathbf{v} -
\mathbf{V}_c| = |\mathbf{v}' - \mathbf{V}_c|`, so :math:`\mathbf{V}_c` lies in
the plane that bisects the segment from :math:`\mathbf{v}'` to
:math:`\mathbf{v}`. If it lies a distance :math:`r` from the midpoint
:math:`(\mathbf{v} + \mathbf{v}')/2` of that segment, the center-of-mass
scattering cosine is

.. math::
    :label: free-gas-cm-cosine

    \mu_{cm}(r) = \frac{r^2 - q^2/4}{r^2 + q^2/4}.

For a Maxwellian target, :math:`\mathbf{V}_c` is normally distributed about
:math:`\mathbf{v}/(A + 1)` with variance :math:`\sigma^2 = A kT / (2 (A +
1)^2)` in each direction. Restricted to the plane, its distance :math:`r` from
the midpoint therefore follows a Rice distribution,

.. math::
    :label: free-gas-rice

    p(r) = \frac{r}{\sigma^2} \exp\left( -\frac{r^2 + \nu^2}{2 \sigma^2}
    \right) I_0\left( \frac{r \nu}{\sigma^2} \right),

where :math:`\nu` is the distance from the midpoint to the projection of
:math:`\mathbf{v}/(A + 1)` onto the plane and :math:`I_0` is the modified
Bessel function of order zero. The ratio of the anisotropic kernel to the
isotropic one, whose cosine distribution is 1/2, is then

.. math::
    :label: free-gas-cm-weight

    w(E', \mu) = 2 \int_0^\infty p(r) \, p\big(\mu_{cm}(r)\big) \, dr.

The center-of-mass cosine increases with :math:`r`, and each tabulated cosine
:math:`\mu_{cm,j}` corresponds to the distance
:math:`r_j = (q/2) \sqrt{(1 + \mu_{cm,j}) / (1 - \mu_{cm,j})}`, where the
integrand has a kink (or, for a histogram table, a jump). NDPP integrates
:eq:`free-gas-cm-weight` over :math:`r \in [\max(\nu - 9 \sigma, 0), \nu + 9
\sigma]`, divided into four equal panels and further split at the
:math:`r_j`, with an 8-point Gauss-Legendre rule on each piece, and divides by
the integral of :math:`p(r)` with the same rule. Splitting at the
:math:`r_j` keeps the ratio smooth in :math:`E'`; integrating across the
kinks makes it slightly noisy, and the adaptive outgoing energy integral then
subdivides far more than it needs to. The cosine distribution must be a
histogram or linear-linear table on :math:`[-1, 1]` (Legendre series and
uniform distributions are converted to such tables first, as described in
:ref:`methods_interpolation`); NDPP stops with an error for other forms.
