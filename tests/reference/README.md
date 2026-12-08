# Reference results

The `*.h5` files here are NDPP results for the synthetic cases in
`../synthetic.py`, produced by the earlier Python implementation of NDPP: the
`pyndpp` branch of [nelsonag/openmc](https://github.com/nelsonag/openmc)
(commit `d4044e658a9e5371a06c27e2753282e1fbe79194`, `openmc/ndpp/`).
`../test_regression.py` checks the current package against them.

Both implementations are evaluated on the same fixed incoming energy grid (see
`../fixedgrid.py`) rather than on their adaptive grids, so the comparison is
point-by-point and the reference files stay small.

These results check consistency with pyndpp, not correctness. Correctness is
checked separately in `../test_analytic.py`, against quadrature references
(several taken from the Sage worksheets of the legacy Fortran tests) and
exact-kinematics Monte Carlo; many of the fixes below were found that way.

## Why pyndpp is patched

`pyndpp_patches/` holds six patches against that commit (apply with
`patch -p1` in a checkout of the branch):

1. `01-run-as-is.diff`: the minimum needed for pyndpp to run at all on these
   cases. Without it, building fails (`Extension` not imported in `setup.py`),
   thermal processing fails (`openmc` not imported in `ndpp.py`; `.value`
   called on arrays), and Watt fission spectra fail (the interpolation
   function was returned instead of called).
2. `02-bug-fixes.diff`: bugs found while porting. The current package fixes
   them, and the references include the same fixes so that the tests isolate
   unintended differences:
   - coherent elastic S(α,β): structure factors are cumulative and were used
     as if they were per-edge; elastic scattering also stopped at the last
     Bragg edge instead of the table's maximum energy;
   - S(α,β) elastic at an incoming energy equal to the lowest group edge was
     put in the highest group (index -1);
   - discrete S(α,β) inelastic stopped at the first outgoing energy outside
     the group structure instead of skipping it;
   - secondary distributions were evaluated below the reaction threshold;
   - fission spectra with more than one distribution per product kept only
     the last one;
   - correlated angle-energy interpolation used the wrong width for the upper
     outgoing-energy table; histogram-interpolated outgoing-energy tables
     returned nothing; `ArbitraryTabulated` used an invalid interpolation
     name;
   - interpolating discrete distributions between incoming energies
     evaluated them at unit-base coordinates (now a probability-weighted
     mixture, as OpenMC samples them); correlated angular tables were always
     evaluated lin-lin regardless of their interpolation law; discrete
     angular data was integrated by quadrature (giving zero);
   - lab-frame correlated Legendre integration overwrote rather than
     accumulated the quadrature sum, keeping only the last cosine point;
   - the center-of-mass integrator (Kalbach-Mann, uncorrelated, and N-body
     data) aliased the previous and current trapezoid values, interpolated
     reversed at group boundaries, jumped to the top group edge for its last
     point, and spread one set of points over all groups (errors of order
     1e-3 against Monte Carlo); it now integrates each group separately;
   - the composite Simpson 3/8 rule used 201 points (200 intervals, not a
     multiple of 3), under-integrating by 6e-4; 202 points are now used;
   - N-body phase space was evaluated outside [0, Emax];
   - the free-gas peak search used an unbounded bracket that stepped to
     negative energies or missed the peak above about 9 eV (SciPy 1.5),
     truncating the outgoing energy range; it is now a bounded search;
   - merging inelastic reactions onto one grid dropped each reaction's last
     grid point, giving zero inelastic scattering at the top energy.
3. `03-accurate-free-gas.diff`: adds `ndpp/freegas_sab.pyx` from the current
   package, which the current package uses for elastic scattering with the
   constant cross section free-gas kernel. It integrates the kernel in
   s = sqrt(alpha), where it has no singularity, and agrees with a
   brute-force double integral to about 1e-8 for isotropic center-of-mass
   scattering. pyndpp's fixed-grid Sanchez method is off by about 1e-3 for
   these cases (the legacy Fortran NDPP by about 1e-6), and its histogram
   output had no backscatter for hydrogen at 2 kT, where Monte Carlo gives
   3%. Anisotropic center-of-mass data is included exactly (the kernel is
   weighted by the expected center-of-mass PDF over the target velocities
   that produce each outgoing velocity) and matches exact-kinematics Monte
   Carlo, where pyndpp's method was off by up to 6e-2 for a strongly
   anisotropic test case. pyndpp's method is still used for the `'doppler'`
   kernel.

4. `04-review-fixes.diff`: bugs found reviewing the port, present in pyndpp
   as well:
   - uncorrelated lab-frame Legendre moments overwrote rather than
     accumulated the quadrature sum, keeping only the last cosine point;
   - correlated data evaluated at the top tabulated outgoing energy read past
     the end of the outgoing energy grid when choosing the nearest angular
     distribution;
   - fission spectra multiplied the yield into the running sum once per
     distribution instead of once per product, and data with only a total
     neutron product (emission mode `'total'`) was stored as a delayed group;
   - target-at-rest histogram output returned after the first outgoing
     group, and put each center-of-mass cosine range into lab cosine bins by
     its center-of-mass value (it now splits the range where the lab cosine
     crosses a bin edge).

5. `05-exact-correlated-and-zero-width.diff`: bugs found comparing real
   nuclides (ENDF/B-VII.1 O-16, U-235, H-1, H in H2O) across the codes:
   - correlated data (including continuous thermal S(α,β)) was integrated
     with a fixed 202-point rule over each outgoing group; with hundreds of
     tabulated outgoing energies per group it aliased the nearest-point
     angular distributions, giving thermal mean cosines off by 0.1 at
     1e-4 eV. It is now integrated exactly, piece by piece between the
     tabulated outgoing energies and their midpoints;
   - unit-base interpolation could produce two outgoing energies an ulp
     apart that became one, leaving a zero-width interval; with Kalbach-Mann
     data this gave NaN (0/0), and the precompound factor was read past the
     end of its table at the top outgoing energy. NaN results silently
     dropped the whole reaction at that incoming energy (about 1 in 200
     energies for U-235 MT 17 and 91) and made results vary from run to run.

6. `06-cross-section-weighted-inelastic.diff`: a change of definition, not
   a bug fix. pyndpp built the plain (non-nu) inelastic matrix by rescaling
   the nu-weighted shape to the inelastic cross section, so (n,2n) and (n,3n)
   counted two and three times in its shape. Like the legacy Fortran NDPP and
   OpenMC's `scatter` score (one outgoing neutron per event), it now weights
   each reaction by its cross section only; the yield enters only the nu
   matrix, as for OpenMC's `nu-scatter` score.

The generator also replaces the 2018 Boltzmann constant (CODATA 2014) with the
current one (CODATA 2018) so temperature-dependent results are comparable.

## Regenerating

The reference environment needs the 2018 software stack:

```bash
uv python install 3.8
uv venv -p 3.8 pyndpp-env
uv pip install -p pyndpp-env/bin/python "numpy==1.19.5" "scipy==1.5.4" \
    "h5py==2.10.0" "cython==0.29.36" "pandas==1.1.5" "matplotlib==3.3.4" \
    six uncertainties "setuptools<60" wheel

git -C openmc checkout d4044e658a9e5371a06c27e2753282e1fbe79194  # pyndpp
cd openmc
patch -p1 < .../tests/reference/pyndpp_patches/01-run-as-is.diff
patch -p1 < .../tests/reference/pyndpp_patches/02-bug-fixes.diff
patch -p1 < .../tests/reference/pyndpp_patches/03-accurate-free-gas.diff
patch -p1 < .../tests/reference/pyndpp_patches/04-review-fixes.diff
patch -p1 < .../tests/reference/pyndpp_patches/05-exact-correlated-and-zero-width.diff
patch -p1 < .../tests/reference/pyndpp_patches/06-cross-section-weighted-inelastic.diff
../pyndpp-env/bin/python setup.py build_ext --inplace

cd .../tests/reference
PYTHONPATH=/path/to/openmc ../../pyndpp-env/bin/python generate_reference.py
```
