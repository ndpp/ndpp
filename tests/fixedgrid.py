"""Evaluate NDPP on a fixed incoming energy grid, for regression tests.

NDPP normally builds its incoming energy grid adaptively. The adaptive grids
of two implementations differ whenever their convergence criteria differ, and
a converged grid can hold tens of thousands of points. For regression testing
it is simpler and more exact to evaluate both implementations at the same,
fixed points: :func:`use_fixed_grid` replaces the adaptive linearizer of an
NDPP ``evaluators`` module (this package's or pyndpp's) with one that
subdivides each interval of the initial grid into a fixed number of
logarithmically spaced points. Everything else in ``Ndpp.process`` (grid
construction, parallel evaluation, normalization, and sparse storage) runs as
usual.

"""

import numpy as np

# Number of points each interval of the initial incoming energy grid is
# divided into
POINTS_PER_INTERVAL = 6


def _fixed_points(Ein_grid, n):
    """Divide each interval of Ein_grid into n logarithmically spaced
    points, keeping every point of Ein_grid."""
    points = [np.geomspace(lo, hi, n + 1)[:-1]
              for lo, hi in zip(Ein_grid[:-1], Ein_grid[1:])]
    return np.concatenate(points + [Ein_grid[-1:]])


def use_fixed_grid(evaluators, sparse_scatter,
                   points_per_interval=POINTS_PER_INTERVAL):
    """Replace the adaptive linearizer of an NDPP evaluators module.

    Parameters
    ----------
    evaluators : module
        The ``evaluators`` module of the NDPP implementation to patch
    sparse_scatter : type
        That implementation's ``SparseScatter`` class
    points_per_interval : int, optional
        Number of points each interval of the initial grid is divided into

    """
    def fixed_linearizer(Ein_grid, func, args, tolerance, min_rel_threshold,
                         scatter_format):
        Eins = _fixed_points(np.asarray(Ein_grid, dtype=float),
                             points_per_interval)
        results = [sparse_scatter(func(Ein, *args), min_rel_threshold,
                                  scatter_format) for Ein in Eins]
        out = np.empty(len(results), dtype=object)
        out[:] = results
        return Eins, out

    evaluators._linearizer = fixed_linearizer
