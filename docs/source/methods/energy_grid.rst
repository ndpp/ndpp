.. _methods_energy_grid:

=========================
Incoming Energy Grids
=========================

NDPP stores each of its tables (elastic, inelastic, nu-inelastic and fission
spectra) at a set of incoming energies, and a transport code interpolates
linearly between them. The grids are built so that this interpolation
reproduces the computed results to within the tolerance
``grid_tolerance`` (:math:`\epsilon` below), relative to the total of each
row, while keeping as few points as the tolerance allows. Each grid starts
from a coarse initial grid, which is refined adaptively; the results of
several reactions are then combined and the grid is thinned.

The incoming energies run from the bottom of the group structure (or
:math:`10^{-5}` eV if the bottom edge is zero) to its top.

----------------
Initial Grids
----------------

Each section starts from a grid that holds the points where its results are
known to change character, with 32 logarithmically spaced intervals between
neighboring ones:

Elastic scattering
    32 intervals from the bottom of the group structure to the free gas
    cutoff, and 32 from the cutoff to the top (or 32 over the whole range if
    the cutoff is above it). Added to these are, for each group boundary
    :math:`E_g` below the top, the incoming energies at which the highest
    outgoing energy of a collision with a target at rest, :math:`E`, and the
    lowest, :math:`\left( \frac{A - 1}{A + 1} \right)^2 E`, reach the
    boundary: :math:`E = E_g` and :math:`E = E_g \left( \frac{A + 1}{A - 1}
    \right)^2`.

Inelastic scattering
    For each incoming group and each reaction whose threshold lies below the
    top of the group, 32 intervals from the larger of the threshold and the
    bottom of the group to its top.

Fission spectra
    For each fission reaction, 32 intervals from the larger of its threshold
    and the bottom of the group structure to the top.

Thermal scattering
    32 intervals between each pair of neighboring points among the group
    boundaries and the ends of the tabulated data of each component, up to
    the top of the data (:ref:`methods_thermal`). For
    continuous inelastic data, the tabulated incoming energies, or, with the
    nearest table, the midpoints between them and the next representable
    numbers above the midpoints, where the results jump
    (:ref:`methods_thermal`).

-------------------------
Adaptive Refinement
-------------------------

Each interval :math:`[E_a, E_b]` of the initial grid is refined by recursive
bisection. NDPP computes the group-to-group matrix :math:`M(E)` (with the
entries below ``minimum_relative_threshold`` removed, see
:ref:`methods_angular`) at both ends and at the midpoint :math:`E_m`, and
compares the midpoint result with the linear interpolation of the ends,

.. math::
    :label: interpolation-error

    \tilde{M}(E_m) = M(E_a) + \frac{E_m - E_a}{E_b - E_a} \big( M(E_b) -
    M(E_a) \big).

The interval is split at :math:`E_m` if, for any outgoing group :math:`g`
and any Legendre order :math:`l`,

.. math::
    :label: legendre-refinement

    \left| \tilde{M}_{l,g}(E_m) - M_{l,g}(E_m) \right| >
    \frac{\epsilon}{2} \, \| M(E_m) \|,

where the scale :math:`\|M(E_m)\|` is the total of the row: the sum over
outgoing groups of :math:`|M_{0,g}(E_m)|` for Legendre moments, or of every
:math:`|M_{k,g}(E_m)|` for the histogram representation and the fission
spectra. Measuring each entry against the row total bounds the change that
interpolation makes to any group-to-group transfer by a fraction of the total
transfer rate out of the incoming energy, without keeping points
for entries that are a negligible part of the row (far tails, or higher
moments that cross zero), which a test relative to each entry would demand.
An entry whose error is 0/0 counts as no error.

A midpoint can agree with the line by chance, when the results bend in
opposite directions on either side of it (a threshold or a narrow feature in
one half of the interval). So when the midpoint passes, NDPP also tests the
quarter points :math:`(E_a + E_m)/2` and :math:`(E_m + E_b)/2` against the
same line; if either fails, the interval is split at all three points, and
each piece is refined in turn. On ENDF/B-VII.1 Si-28, the midpoint test alone
missed the structure just above the thresholds of the 7.6-7.7 MeV levels and
left errors of 9% of the row in the nu-inelastic matrix.

Otherwise the interval is accepted. Intervals narrower than :math:`10^{-5}`
relative to their lower end are accepted without the test, which bounds the
refinement near discontinuities.

The intervals are independent, so NDPP refines them in parallel, each on
one thread.

-----------------------------
Combination and Thinning
-----------------------------

The inelastic reactions are each refined on their own grids, in each
incoming group. For each incoming group, NDPP then forms the union of the
grids of its reactions and, at each point, sums the results of the reactions
above threshold, each interpolated linearly on its own grid. A reaction
contributes nothing at its threshold, the first energy of its cross section,
so the union grid also gets the next representable energy above each
threshold; the jump from zero then stays at the threshold instead of being
spread over the interval to the next point. The grids of the incoming groups
are then joined.

The nu-inelastic matrix is the sum of :math:`\sigma_r \nu_r S_r` over the
reactions; the inelastic matrix is formed in the same way from the results of
each reaction divided by its yield, :math:`\sigma_r S_r`, and then scaled at
each incoming energy so that its :math:`P_0` moments (or bins) sum exactly to
the summed cross section of the reactions.

Fission spectra with several partial fission reactions are combined in the
same way, weighted by the reactions' cross sections, on the union of their
grids and the fission cross section grid (:ref:`methods_chi`). Elastic and
thermal scattering have a single reaction and need no combination; their
results are normalized at each incoming energy.

Every table is then thinned. Refinement only adds points, and its initial
grid and bisection leave many that linear interpolation does not need. From
the lowest point, NDPP keeps the farthest point such that interpolation
between the two reproduces every point in between to within
:math:`\epsilon / 2` times that point's row total (as in
:eq:`legendre-refinement`), searching by doubling the distance and then
bisecting, and repeats from the point kept. Each fission spectrum is measured
against its own total, and the inelastic and nu-inelastic matrices are
thinned together on their common grid, so that both meet the tolerance. The
ends of the grid, both points of a discontinuity (a repeated energy), the
points where a row starts or stops being zero (thresholds) and the ends of
each incoming group's inelastic grid are always kept. Because every removed
point is checked against the interpolation that replaces it, the stored
tables reproduce all computed results to within :math:`\epsilon / 2`.

Refinement and thinning each take half of the tolerance because their errors
add: the refined grid already differs from the exact results by up to its
tolerance between its points, and thinning then departs from the refined
grid by up to its own. With each at :math:`\epsilon / 2`, the stored tables
stay within about :math:`\epsilon` of the exact results everywhere (slightly
more is possible between points, since refinement tests only midpoints).
Giving each the whole tolerance kept about 25-40% fewer points but let the
error reach :math:`2.5 \epsilon` in the inelastic scattering of real
nuclides with many levels.

Finally, the elastic, inelastic and fission tables get one more point,
0.1 eV above the top of the grid, that repeats the results of the top
point, so that an interpolation at the top energy itself has a point on
either side.
