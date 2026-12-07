"""Unit tests for the sparse scattering matrix containers."""

import numpy as np
import pytest

from ndpp.sparsescatter import SparseScatter, SparseScatters


@pytest.fixture
def dense():
    # Non-zero only in outgoing groups 1 and 2 of a 4-group, P2 matrix
    m = np.zeros((4, 3))
    m[1] = [1., 0.5, 0.25]
    m[2] = [2., -0.5, 0.125]
    return m


def test_compression(dense):
    s = SparseScatter(dense.copy(), scatter_format='legendre')
    assert (s.gout_min, s.gout_max) == (1, 2)
    assert s.data.shape == (2, 3)
    assert np.array_equal(s.toarray(), dense)


def test_all_zero():
    s = SparseScatter(np.zeros((3, 2)), scatter_format='legendre')
    assert s.gout_min == -1
    assert np.array_equal(s.toarray(), np.zeros((3, 2)))
    assert s[1, 0] == 0.


def test_indexing(dense):
    s = SparseScatter(dense.copy(), scatter_format='legendre')
    # Scalars, both inside and outside the stored band
    for g in range(4):
        for l in range(3):
            assert s[g, l] == dense[g, l]
    # Slices in either or both dimensions
    assert np.array_equal(s[:, :], dense)
    assert np.array_equal(s[::2, 1:], dense[::2, 1:])
    assert np.array_equal(s[:, 0], dense[:, 0])
    assert np.array_equal(s[2, :], dense[2, :])
    assert np.array_equal(s[0, :], dense[0, :])


def test_arithmetic(dense):
    a = SparseScatter(dense.copy(), scatter_format='legendre')
    other = np.zeros((4, 3))
    other[2:] = 1.
    b = SparseScatter(other.copy(), scatter_format='legendre')
    assert np.allclose((a + b).toarray(), dense + other)
    assert np.allclose((a - b).toarray(), dense - other)
    assert np.allclose((other - a).toarray(), other - dense)
    assert np.allclose((2. * a).toarray(), 2. * dense)
    assert np.allclose((a / 2.).toarray(), dense / 2.)


def test_container(dense):
    mats = SparseScatters([SparseScatter(dense.copy(),
                                         scatter_format='legendre'),
                           SparseScatter(2. * dense,
                                         scatter_format='legendre')])
    assert len(mats) == 2
    assert mats[1, 2, 0] == 2. * dense[2, 0]
    assert np.array_equal(mats[1:, 1, 0], [2. * dense[1, 0]])
