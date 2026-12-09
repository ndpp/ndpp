"""Helpers that run single distributions through the C++ core.

The tests build a reaction around one angle-energy distribution (with a
cross section and yield of one) and evaluate it at one incoming energy with
:func:`ndpp._core.evaluate_reaction`, exactly as :class:`ndpp.Ndpp` does
for each point of its incoming energy grid.

"""

import numpy as np

import openmc.data
import openmc.stats

from ndpp import _core
from ndpp.ndpp import FREEGAS_TOLERANCE, initialize_quadrature
from ndpp.tables import reaction_table, chi_table


def tabular(x, p, interpolation='linear-linear'):
    """An openmc.stats.Tabular of x and p."""
    return openmc.stats.Tabular(np.asarray(x, float), np.asarray(p, float),
                                interpolation)


def linear_angle(b, energy=(1e-5, 2e7)):
    """Cosine PDF 0.5 (1 + b mu) at every incoming energy."""
    mu = np.array([-1., 1.])
    t = tabular(mu, 0.5 * (1. + b * mu))
    return openmc.data.AngleDistribution(np.array(energy), [t, t])


def reaction(dist, center_of_mass, q_value=0., mt=91, yield_=1.):
    """A reaction emitting one neutron with the distribution dist, with a
    cross section of one barn at all energies."""
    rxn = openmc.data.Reaction(mt)
    rxn.center_of_mass = center_of_mass
    rxn.q_reaction = q_value
    product = openmc.data.Product('neutron')
    product.yield_ = openmc.data.Polynomial((yield_,))
    product.distribution = [dist]
    product.applicability = [openmc.data.Tabulated1D([1e-5, 2e7], [1., 1.])]
    rxn.products.append(product)
    return rxn


def evaluate(dist, Ein, edges, awr, order=None, mus=None,
             center_of_mass=True, q_value=0., kT=0., freegas_cutoff=0.,
             tolerance=FREEGAS_TOLERANCE):
    """Group-wise Legendre moments (order) or lab cosine bins (mus) of a
    distribution at one incoming energy, as ndpp.Ndpp computes them.

    Parameters
    ----------
    dist : openmc.data.AngleEnergy
        Distribution of the outgoing neutron
    Ein : float
        Incoming energy in eV
    edges : Iterable of float
        Outgoing group boundaries in eV
    awr : float
        Atomic weight ratio of the target
    order : int, optional
        Legendre order of the results; give this or mus
    mus : Iterable of float, optional
        Lab cosine bin boundaries of the results
    center_of_mass : bool, optional
        Whether dist is in the center-of-mass frame
    q_value : float, optional
        Reaction Q-value in eV
    kT : float, optional
        Target temperature in eV, for free-gas elastic scattering
    freegas_cutoff : float, optional
        Incoming energy in eV below which two-body scattering with a zero
        Q-value uses the free-gas kernel
    tolerance : float, optional
        Relative tolerance of the free-gas kernel

    Returns
    -------
    numpy.ndarray
        Results indexed by [group, order or bin]

    """
    rxn = reaction(dist, center_of_mass, q_value, mt=2 if q_value == 0.
                   else 51)
    xs = openmc.data.Tabulated1D([1e-5, 2e7], [1., 1.])
    table = reaction_table(rxn, rxn.products[0], xs, awr)
    legendre = order is not None
    if legendre:
        mus_grid, wgts = initialize_quadrature(order)
        mus = None
    else:
        mus_grid = wgts = None
        mus = np.asarray(mus, dtype=np.float64)
        order = 0
    return _core.evaluate_reaction(
        table, Ein, np.asarray(edges, dtype=np.float64), legendre, order,
        mus, mus_grid, wgts, float(awr), kT, freegas_cutoff, tolerance)


def evaluate_chi(rxn, Ein, edges, n_delayed=0, awr=235.):
    """Group-wise fission spectra (total, prompt, then each delayed group)
    of a fission reaction at one incoming energy, as ndpp.Ndpp computes
    them; the shape is (groups, n_delayed + 2)."""
    table = chi_table(rxn, awr, n_delayed)
    return _core.evaluate_chi(
        table, Ein, np.asarray(edges, dtype=np.float64), False, 0,
        np.array([-1., 1.]), None, None, float(awr), 0., 0.,
        FREEGAS_TOLERANCE)


def normalize(m):
    """Scale results so that their P0 moments sum to one."""
    m = np.asarray(m)
    return m / m[:, 0].sum()
