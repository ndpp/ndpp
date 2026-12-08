"""Tests of the per-table treatment of continuous S(a,b) inelastic data."""

import numpy as np
import pytest

import openmc.data

from ndpp.evaluators import sab_table_breakpoints, sab_table_results


ENERGY = np.array([1., 2., 4.])
# Distinct per-table results, indexed by [table, group, order]
TABLES = np.arange(3 * 2 * 2, dtype=float).reshape(3, 2, 2) + 1.
XS = openmc.data.Tabulated1D([0.5, 10.], [3., 3.])


@pytest.mark.parametrize('Ein, expected', [
    (1., 0), (1.5, 0), (1.5000001, 1), (2., 1), (3.2, 2), (4., 2), (9., 2),
    (0.7, 0)])
def test_nearest_table(Ein, expected):
    # As OpenMC samples continuous S(a,b) data: the nearest table, and the
    # lower one at a midpoint
    result = sab_table_results(Ein, ENERGY, TABLES, True, XS)
    assert np.array_equal(result, 3. * TABLES[expected])


def test_linear_between_tables():
    result = sab_table_results(3., ENERGY, TABLES, False, XS)
    assert np.allclose(result, 3. * 0.5 * (TABLES[1] + TABLES[2]))
    assert np.allclose(sab_table_results(2., ENERGY, TABLES, False, XS),
                       3. * TABLES[1])


def test_breakpoints():
    assert np.array_equal(sab_table_breakpoints(ENERGY, False), ENERGY)
    breaks = np.sort(sab_table_breakpoints(ENERGY, True))
    # The ends, each midpoint, and the next float above each midpoint
    assert np.array_equal(breaks[[0, -1]], [1., 4.])
    assert 1.5 in breaks and 3. in breaks
    assert np.nextafter(1.5, np.inf) in breaks
    # The result changes table exactly between the two points at a midpoint
    for mid in (1.5, 3.):
        above = np.nextafter(mid, np.inf)
        lo = sab_table_results(mid, ENERGY, TABLES, True, XS)
        hi = sab_table_results(above, ENERGY, TABLES, True, XS)
        assert not np.array_equal(lo, hi)
