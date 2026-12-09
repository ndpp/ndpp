"""Helpers for thermal scattering (S(a,b)) data.

The thermal scattering kernels are evaluated in the C++ core
(``ndpp/core/thermal.hpp``); the functions here split and inspect the
openmc.data objects that :func:`ndpp.tables.thermal_table` converts.

"""

import numpy as np

import openmc.data


# Gauss-Legendre quadrature of the incoherent elastic cosine integrals
IE_POINTS, IE_WEIGHTS = np.polynomial.legendre.leggauss(64)


def sab_elastic_parts(xs, distribution):
    """Split thermal elastic data into its coherent and incoherent parts.

    Parameters
    ----------
    xs : openmc.data.Function1D
        Elastic cross section at one temperature
    distribution : openmc.data.AngleEnergy
        Elastic secondary distribution at the same temperature

    Returns
    -------
    list of 2-tuple
        (cross section, distribution) pairs, one per elastic component

    """
    if isinstance(distribution, openmc.data.MixedElasticAE):
        # openmc.data stores mixed elastic cross sections as
        # Sum([coherent, incoherent])
        coherent_xs, incoherent_xs = xs.functions
        return [(coherent_xs, distribution.coherent),
                (incoherent_xs, distribution.incoherent)]
    return [(xs, distribution)]


def sab_elastic_energies(xs):
    """Return the incoming energies at which an elastic component is
    tabulated.

    Parameters
    ----------
    xs : openmc.data.Function1D
        Cross section of one elastic component

    Returns
    -------
    numpy.ndarray of float or None
        Bragg edges or tabulated energies in eV; None for an analytic
        component

    """
    if isinstance(xs, openmc.data.CoherentElastic):
        return xs.bragg_edges
    elif isinstance(xs, openmc.data.Tabulated1D):
        return xs.x
    return None


def sab_table_breakpoints(energy, nearest):
    """Incoming energies where continuous S(a,b) inelastic results have a
    kink or a jump, which the incoming energy grid must contain.

    Continuous inelastic data is integrated once at each tabulated incoming
    energy; between those, the results of the nearest table are used (a
    step function, as OpenMC samples the data) or interpolated linearly.

    Parameters
    ----------
    energy : numpy.ndarray of float
        Tabulated incoming energies in eV
    nearest : bool
        Whether the nearest table is used

    Returns
    -------
    numpy.ndarray of float
        Break points in eV

    """
    energy = np.asarray(energy, dtype=float)
    if not nearest:
        return energy
    # The result jumps just above each midpoint (the lower table is used at
    # the midpoint itself)
    mid = 0.5 * (energy[:-1] + energy[1:])
    return np.concatenate((energy[[0, -1]], mid, np.nextafter(mid, np.inf)))
