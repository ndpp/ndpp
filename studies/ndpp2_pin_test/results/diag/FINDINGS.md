# NDPP pin-study diagnostics (2026-12-12)

OpenMC worktree 3b10a77f (ndpp2 build), NDPP develop f66c474 (~/git/ndpp, run via ~/envs/openmc/bin/ndpp;
not installed in the study venv). ENDF/B-VII.1 HDF5, 600 K, MPACT-51, Legendre P5.
Analog tallies use CollisionFilter([1]) (OpenMC increments n_collision before scoring a collision);
first-flight tracklength tallies use CollisionFilter([0]).

## Diagnostic 1: H in H2O 600 K. NDPP side is wrong
c_H_in_H2O (ENDF/B-VII.1) has inelastic only (continuous IncoherentInelasticAE, 106 Ein, energy_max 3.75 eV),
no incoherent elastic. OpenMC used 600 K (exact table). OpenMC samples the nearest tabulated Ein (E_l) and then
translates E_out to E_in (E_out += E_in - E_l above E_l/2, else E_out *= 2E_in/E_l - 1).
NDPP (thermal_interpolation = "nearest") integrates each table once at E_l and reuses it unchanged for every
E_in nearest to E_l: no translation. Result: exact at tabulated Ein, wrong in between, row sums unchanged.

| E0 [eV] | nearest E_l | shift | chi2 h5 vs analog | chi2 Python-OpenMC vs analog | chi2 h5 vs Python-no-shift | dof |
|---|---|---|---|---|---|---|
| 0.01   | 0.01     | 0        | 27      | 11.2 | 50 | 26 |
| 0.0253 | 0.0253   | 0        | 48      | 30.9 | 41 | 26 |
| 0.1    | 0.1035   | -0.0035  | 377,749 | 25.5 | 41 | 28 |
| 0.5    | 0.50326  | -0.0033  | 42,759  | 23.6 | 57 | 40 |
| 1.0    | 1.05     | -0.05    | 3,663,591 | 28.0 | 49 | 44 |
| 3.0    | 3.12     | -0.12    | 179,182 | 35.3 | 43 | 48 |
Max |h5 - analog| in a normalized P0 element: 0.044 (0.1 eV), 0.015 (0.5), 0.057 (1.0), 0.038 (3.0).
NDPP tally = h5 row exactly (P0 sum / tracklength scatter = 1.000000). Full tables: d1_tables.txt.
Fix in NDPP: for nearest mode, integrate the table at each E_in grid point with outgoing group edges mapped
back through the translation (lower branch scale (2E_in/E_l - 1), upper branch shift E_in - E_l).

## Diagnostic 2: fuel fast. NDPP side is wrong (both libraries identical)
Regenerated U235/U238/O16 at 600 K with develop f66c474 (95 s) -> fuel_new.h5. Identical to the old library
to round-off (max rel 1e-14) in elastic, inelastic, nu_inelastic, total/prompt chi, except the U235 inelastic
threshold point (2244.33 eV new vs 2246.36 eV old), which only touches 2.24-2.25 keV.
First collision at round E0 (1.5, 2.0, 5.0 MeV) agrees with analog (P0 |z| <= 1 in groups 1-8, except one
-2.9). Group-uniform sources and a 24-point U238 scan show errors of up to 0.3% absolute (5-8% relative in
groups 8-9) between MT91 tabulated incoming energies (1.5, 1.6, 1.7, 1.8, 2.0, 2.5, 3.0, ... MeV). The errors vanish
at those energies.
Cause: ndpp/core/unitbase.hpp interpolate_tabular_unit_base mixes the raw densities p_i(x), p_i+1(x) on the
unit base and then renormalizes. That gives the tables weights (1-f)/W_i and f/W_i+1 (W = table width) instead of 1-f
and f, as in OpenMC (stochastic choice of table plus scaling) and ENDF unit-base interpolation. The prediction from this
correlates with the measured h5-analog shift at 0.97-1.00 for 1.9-4.3 MeV (d2_km_tables.txt).
Fix: interpolate the width-scaled densities (W_i p_i and W_i+1 p_i+1), then divide by the interpolated width.
This helper is called for Kalbach-Mann (core/tables.hpp:152), correlated (232-273) and uncorrelated (563-630)
tables, so it may also affect chi and other law 4/44/61 data. Cosine tables all span [-1, 1], so they are not affected.
The effect grows with how much the table width changes between incoming energies.
Group-averaged (uniform source over the group) row deviation ||n-a||/||a||, P0: U238 g3 0.175%, g4 0.183%;
U235 g3 0.104%, g4 0.255%; O16 g3 0.003%, g4 0.009% (O16 fine).
