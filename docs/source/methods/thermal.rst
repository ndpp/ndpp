.. _methods_thermal:

=====================
Thermal Scattering
=====================

Below a few eV, neutrons scattering from nuclei bound in a molecule or a
crystal exchange energy with the vibrations and rotations of the material,
and the free gas model of :ref:`methods_free_gas` no longer describes them.
Thermal scattering libraries describe this scattering with the scattering
law :math:`S(\alpha, \beta, T)`, processed into the cross sections and
secondary distributions of up to three components:

* coherent elastic scattering, from the Bragg planes of a crystal;
* incoherent elastic scattering, from hydrogen in solids such as polyethylene
  and zirconium hydride;
* incoherent inelastic scattering, which every library has.

NDPP processes a thermal scattering library at each requested temperature
into a single table, written as the library's elastic data
(:ref:`usersguide_output`): the sum of the components, each weighted by its
cross section, normalized at each incoming energy so that the :math:`P_0`
moments (or all bins) sum to one over the outgoing groups. The incoming
energies run up to the top of the library's data: the larger of its highest
energy (above which a transport code does not use the library) and the end of
its tabulated cross sections, or the top of the group structure if that is
lower. The elastic components contribute only up to the highest energy of the
library.

-----------------------------
Coherent Elastic Scattering
-----------------------------

Coherent elastic scattering changes the direction of the neutron but not its
energy, so it lands entirely in the outgoing group that holds :math:`E` (the
lower one if :math:`E` is a group boundary). Each Bragg edge :math:`E_i`
below :math:`E` scatters the neutron to the single laboratory cosine

.. math::
    :label: bragg-cosine

    \mu_i = 1 - \frac{2 E_i}{E},

with a cross section :math:`s_i / E`, where :math:`s_i` is the structure
factor of the edge (the difference of the cumulative structure factors of the
library). The cross section-weighted moments of the component are therefore

.. math::
    :label: coherent-moments

    \sigma S_{l}(E) = \sum_{E_i < E} \frac{s_i}{E} P_l(\mu_i),

and, for the histogram representation, each edge adds :math:`s_i / E` to the
bin that holds :math:`\mu_i`.

------------------------------
Incoherent Elastic Scattering
------------------------------

Incoherent elastic scattering also keeps the neutron's energy. Its cosine
distribution, with the Debye-Waller integral :math:`W`, is

.. math::
    :label: incoherent-elastic

    p(\mu) = \frac{c \, e^{-c (1 - \mu)}}{1 - e^{-2c}}, \qquad c = 2 E W,

and its cross section is either tabulated or given by the bound cross section
:math:`\sigma_b` as

.. math::
    :label: incoherent-elastic-xs

    \sigma(E) = \frac{\sigma_b}{2} \frac{1 - e^{-4 E W}}{2 E W}.

NDPP computes the Legendre moments of :eq:`incoherent-elastic` with a
64-point Gauss-Legendre rule and the bin probabilities exactly, from the
integral of the exponential. Some libraries give the incoherent elastic
cosines instead as equally probable discrete cosines at each tabulated
incoming energy; NDPP interpolates each cosine linearly in :math:`E` between
the tabulated energies and adds the moments (or the bins) of the resulting
cosines, each with probability :math:`1/N_\mu`.

--------------------------------
Incoherent Inelastic Scattering
--------------------------------

Inelastic thermal scattering is given in one of two forms.

Discrete Form
+++++++++++++

At each tabulated incoming energy, the discrete form gives :math:`N_E`
outgoing energies, each with :math:`N_\mu` equally probable cosines. The
outgoing energies are equally probable, unless the data are *skewed*, in
which case the first and last two have the relative weights 0.1 and 0.4
against 1 for the others. At an incoming energy between two tabulated ones,
NDPP interpolates each outgoing energy and each cosine linearly in :math:`E`,
as a Monte Carlo code that samples these data does, and adds each
outgoing energy's weight, times the cross section, to the Legendre moments
of each of its cosines (or to the bins of its cosines) in its outgoing group.
Outgoing energies outside the group structure are dropped.

Continuous Form
+++++++++++++++

The continuous form is a correlated energy-angle distribution in the
laboratory frame, with an outgoing energy distribution at each tabulated
incoming energy and a set of discrete cosines at each of its outgoing
energies. Between the tabulated incoming energies, NDPP either uses the
nearest table (the default, which is how a Monte Carlo code samples these
data) or interpolates linearly between the results of the two tables on
either side, as the ``thermal_interpolation`` setting selects.

With the nearest table, a Monte Carlo code samples :math:`E'` from the table
of the tabulated incoming energy :math:`E_l` nearest to :math:`E` (the lower
one at a midpoint) and then moves it to :math:`E`:

.. math::
    :label: sab-shift

    E_{out} = \begin{cases}
      E' + (E - E_l), & E' \ge E_l / 2, \\
      E' \, (2E / E_l - 1), & E' < E_l / 2.
    \end{cases}

The two branches meet at :math:`E_{out} = E - E_l/2`, and the map increases
with :math:`E'` when :math:`E > E_l/2` (otherwise the lower branch gives
:math:`E_{out} \le 0`, below every group). NDPP therefore integrates table
:math:`l` at each incoming energy :math:`E`, as described in
:ref:`methods_continuum`, between the group boundaries mapped back to
:math:`E'` through :eq:`sab-shift`, and normalizes the result. With linear
interpolation, each tabulated incoming energy is integrated once, without a
shift, and the normalized results are interpolated. In both cases the result
is then multiplied by the inelastic cross section.

The result of the nearest table jumps at the midpoints between tabulated
incoming energies, and the linearly interpolated one has kinks at the
tabulated energies. NDPP adds these points to the initial incoming energy
grid (:ref:`methods_energy_grid`) so that the grid resolves them.
