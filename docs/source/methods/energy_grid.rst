.. _methods_energy_grid:

=========================
Incoming Energy Grids
=========================

NDPP stores each of its tables (elastic, inelastic, nu-inelastic and fission
spectra) at a set of incoming energies, and a transport code interpolates
linearly between them. The grids are built so that this interpolation
reproduces the computed results to within the relative tolerance
``grid_tolerance``, :math:`\epsilon` below, while keeping as few points as
the tolerance allows. Each grid starts from a coarse initial grid, which is
refined adaptively; the results of several reactions are then combined and,
for inelastic scattering, thinned.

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
    \epsilon \left| M_{0,g}(E_m) \right|,

that is, every moment is measured against the :math:`P_0` moment of its group,
so that small higher moments do not force a needlessly fine grid. For the
histogram representation, and for the fission spectra, each entry is
measured against itself:
:math:`|\tilde{M}_{k,g} - M_{k,g}| > \epsilon |M_{k,g}|`. An entry that is
zero in both the interpolation and the midpoint result counts as no error.
Otherwise the interval is accepted. Intervals narrower than :math:`10^{-5}` relative to their lower end are
accepted without the test, which bounds the refinement near
discontinuities.

The intervals are independent, so NDPP refines them in parallel, each on
one thread.

-----------------------------
Combination and Thinning
-----------------------------

The inelastic reactions are each refined on their own grids, in each
incoming group. For each incoming group, NDPP then forms the union of the
grids of its reactions and, at each point, sums the results of the reactions
above threshold, each interpolated linearly on its own grid. Points of the
union grid that the sum does not need are removed as the sum is formed: when
a new point is added, the previous point is dropped if linear interpolation
between the point before it and the new one reproduces it to within
:math:`\epsilon`, relative to each entry, for both the inelastic and the
nu-inelastic matrices. The grids of the incoming groups are then joined.

The nu-inelastic matrix is the sum of :math:`\sigma_r \nu_r S_r` over the
reactions; the inelastic matrix is formed in the same way from the results of
each reaction divided by its yield, :math:`\sigma_r S_r`, and then scaled at
each incoming energy so that its :math:`P_0` moments (or bins) sum exactly to
the summed cross section of the reactions.

Fission spectra with several partial fission reactions are combined in the
same way, weighted by the reactions' cross sections, on the union of their
grids and the fission cross section grid, without thinning
(:ref:`methods_chi`). Elastic and thermal scattering have a single reaction
and need no combination; their results are normalized at each incoming
energy.

Finally, the elastic, inelastic and fission tables get one more point,
0.1 eV above the top of the grid, that repeats the results of the top
point, so that an interpolation at the top energy itself has a point on
either side.
