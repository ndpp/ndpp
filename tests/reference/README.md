# Reference results

The `*.h5` files here are NDPP results for the synthetic cases in
`../synthetic.py`, produced by the earlier Python implementation of NDPP: the
`pyndpp` branch of [nelsonag/openmc](https://github.com/nelsonag/openmc)
(commit `d4044e658a9e5371a06c27e2753282e1fbe79194`, `openmc/ndpp/`).
`../test_regression.py` checks the current package against them.

## Why pyndpp is patched

`pyndpp_patches/` holds two patches against that commit (apply with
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
     name.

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
../pyndpp-env/bin/python setup.py build_ext --inplace

cd .../tests/reference
PYTHONPATH=/path/to/openmc ../../pyndpp-env/bin/python generate_reference.py
```
