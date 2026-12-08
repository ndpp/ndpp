"""Integration of secondary angle-energy distributions over outgoing energy
groups and angle at one incoming energy.

:func:`integrate` chooses the method from the kinematics: two-body
scattering uses the target-at-rest or free-gas kernel; other distributions
are interpolated to the incoming energy and integrated in the
center-of-mass or laboratory frame by the compiled classes.

"""

import numpy as np

import openmc.stats
from openmc.data import KalbachMann, UncorrelatedAngleEnergy, \
    CorrelatedAngleEnergy, LevelInelastic, NBodyPhaseSpace
from .interpolators import *
from .distributions import as_angular_tabular
from .uncorrelated import Uncorrelated
from .correlated import Correlated
from .kalbach import KM
from .nbody import NBody
from .twobody_tar import TwoBody_TAR
from .twobody_fgk import TwoBody_FGK, freegas_uses_cxs
from .tables import compiled_table, compiled_twobody_table
from .freegas_sab import freegas_legendre, freegas_histogram, \
    MAX_BINS as _FREEGAS_MAX_BINS


# Relative tolerance of the free-gas integration of freegas_sab; its cost
# grows slowly with accuracy, so this is set well below the tolerance of the
# incoming energy grid
_FREEGAS_TOLERANCE = 1.e-7


def integrate(Ein, this, Eouts, scatter_format, cm, awr, freegas_cutoff, kT,
              q_value, mus=None, order=None, xs=None, mus_grid=None,
              wgts=None):
    """Integrates this distribution at a given incoming energy,
    over a given lab-frame mu range and given outgoing energy bounds.

    Parameters
    ----------
    Ein : float
        Incoming energy, in units of eV
    this : openmc.AngleEnergy
        Distribution to be integrated
    Eouts : Iterable of float
        Outgoing energy bins (in units of eV) to integrate across
    scatter_format : {'legendre' or 'histogram'}
        Mathematical scatter_format of the scattering matrices: either a
        Legendre expansion of the order defined in the order parameter, or
        a histogram scatter_format with a number of bins defined by the order
        parameter.
    cm : bool
        Flag stating whether or not the reaction providing the distribution
        is in the center of mass frame (True) or not.
    awr : float
        Atomic weight ratio
    freegas_cutoff : float
        Maximal energy (in eV) in which the free-gas kernel is applied
    kT : float
        Temperature (in units of eV) of the material; defaults to 2.53E-2 eV.
    q_value : float
        The Q-value of this reaction in eV.
    mus : Iterable of float; optional
        Lab-frame angular bins to integrate across. Defaults to [-1., 1.]
        which integrates across the entire mu domain. Required if
        scatter_format is 'histogram.'
    order : int, optional
        Order of the Legendre expansion of the result; the value of this
        parameter + 1 sets the dimensionality of the 3rd index of the
        result. Required if scatter_format is 'histogram.'
    xs : openmc.data.Tabulated1D, optional
        Cross sections. Only used if performing free-gas kernel integration.
    mus_grid : numpy.ndarray of float
        Array of lab-frame mu values to use when quadrature integrating the
        freegas kernel; passed in here to avoid re-calculating at every Ein;
        only required for Legendre scattering
    wgts : numpy.ndarray of float
        wgts corresponding to the mus_grid; also passed in to avoid
        re-calculating at every Ein; only required for Legendre scattering

    Returns
    -------
    np.ndarray
        Resultant integral with the following dimensions:
        [# energy bins, # mu bins or expansion orders]

    """

    # First deal with the default value of mus (None), if applicable
    if scatter_format == 'histogram':
        order = None
        if mus is None:
            mus = np.array([-1., 1.])

        # The C++ kernels take arrays, not None, so pass placeholders that
        # are never read for this distribution type
        mus_grid = np.array([0.])
        wgts = np.array([[0.]])

    elif scatter_format == 'legendre' and order is None:
        # Then make sure the order is similarly consistent
        raise ValueError("order cannot be 'None' if scatter_format is "
                         "'legendre'")

    # Check first for two-body kinematics
    if isinstance(this, UncorrelatedAngleEnergy):
        if this.energy is None or isinstance(this.energy, LevelInelastic):
            if Ein <= freegas_cutoff and q_value == 0.:
                return integrate_twobody_cm_freegas(this, Ein, Eouts, order,
                                                    mus, awr, kT, xs,
                                                    mus_grid, wgts)
            else:
                return integrate_twobody_cm_TAR(this, Ein, Eouts, awr,
                                                q_value, order, mus)
    # Now move on to general center-of-mass or lab-frame integration
    return integrate_generic(this, Ein, Eouts, awr, order, mus, mus_grid,
                             wgts, cm)


###############################################################################
# DATA PREPARATON
###############################################################################


def _preprocess_kalbach(this, Ein):
    """Interpolate a Kalbach-Mann distribution to Ein for integration.

    Parameters
    ----------
    this : openmc.data.KalbachMann
        Distribution to prepare
    Ein : float
        Incoming energy in eV

    Returns
    -------
    ndpp.kalbach.KM
        Compiled representation of the distribution at Ein

    """

    # Generate the distribution via interpolation
    edist, precompound, slope = interpolate_kalbach(this, Ein)

    return KM(slope, precompound, edist)


def _preprocess_uncorr(this, Ein):
    """Interpolate an uncorrelated distribution to Ein for integration.

    Parameters
    ----------
    this : openmc.data.UncorrelatedAngleEnergy
        Distribution to prepare
    Ein : float
        Incoming energy in eV

    Returns
    -------
    ndpp.uncorrelated.Uncorrelated
        Compiled representation of the distribution at Ein

    """

    # Do not proceed if we have a Discrete angular distribution;
    # This will require a special integration routine which until encountered,
    # has not been implemented.
    # This check assumes all angular distributions within this.angle.mu will be
    # of the same type

    if this.angle and isinstance(this.angle.mu[0], openmc.stats.Discrete):
        raise NotImplementedError("Integration of a discrete angular "
                                  "distribution in the center-of-mass "
                                  "has not been implemented")

    # Generate the distribution via interpolation
    edist, adist = interpolate_uncorr(this, Ein)

    return Uncorrelated(adist, edist)


def _preprocess_corr(this, Ein):
    """Interpolate a correlated distribution to Ein for integration.

    Parameters
    ----------
    this : openmc.data.CorrelatedAngleEnergy
        Distribution to prepare
    Ein : float
        Incoming energy in eV

    Returns
    -------
    ndpp.correlated.Correlated
        Compiled representation of the distribution at Ein

    """

    # Generate the distribution via interpolation
    edist, adists = interpolate_corr(this, Ein)

    return Correlated(adists, edist)


def _preprocess_nbody(this, Ein):
    """Build the N-body phase space distribution at Ein for integration.

    Parameters
    ----------
    this : openmc.data.NBodyPhaseSpace
        Distribution to prepare
    Ein : float
        Incoming energy in eV

    Returns
    -------
    ndpp.nbody.NBody
        Compiled representation of the distribution at Ein

    """

    return NBody(this, Ein)


###############################################################################
# TWO-BODY KINEMATICS INTEGRATION
###############################################################################


def integrate_twobody_cm_freegas(this, Ein, Eouts, order, mus, awr, kT, xs,
                                 mus_grid, wgts):
    """Integrate two-body elastic scattering from a target in thermal motion
    (the free-gas kernel) at one incoming energy.

    Parameters
    ----------
    this : openmc.data.UncorrelatedAngleEnergy
        Elastic scattering distribution (center-of-mass angular data)
    Ein : float
        Incoming energy in eV
    Eouts : numpy.ndarray of float
        Outgoing energy group boundaries in eV
    order : int or None
        Legendre order; None for the histogram representation
    mus : numpy.ndarray of float
        Lab-frame cosine bin boundaries (histogram representation)
    awr : float
        Atomic weight ratio of the target
    kT : float
        Target temperature in eV
    xs : openmc.data.Tabulated1D
        Elastic cross section, used by the Doppler-broadened kernel
    mus_grid : numpy.ndarray of float
        Cosines of the Legendre quadrature
    wgts : numpy.ndarray of float
        Weights of the Legendre quadrature

    Returns
    -------
    numpy.ndarray of float
        Integral indexed by [outgoing group, order or angular bin]

    """

    # Generate the incoming distribution via interpolation
    if this.angle:
        adist = interpolate_distribution(this.angle, Ein)
    else:
        adist = openmc.stats.Tabular(np.array([-1., 1.]), np.array([0.5, 0.5]),
                                     'histogram')

    # With a constant cross section, freegas_sab integrates the kernel to near
    # machine precision, for isotropic or tabulated center-of-mass data
    if freegas_uses_cxs() and (order is not None or
                               len(mus) - 1 <= _FREEGAS_MAX_BINS):
        cm_args = _cm_table(adist)
        if cm_args is not None:
            if order is not None:
                return freegas_legendre(Ein, awr, kT, Eouts, order,
                                        _FREEGAS_TOLERANCE, *cm_args)
            return freegas_histogram(Ein, awr, kT, Eouts, mus,
                                     _FREEGAS_TOLERANCE, *cm_args)

    # Otherwise, use the method of Sanchez, Previti, and Mostacci. If the
    # angular distribution is ONLY tabular, then the freegas integrands
    # can be written more explicitly, giving much needed speed (4x) in free-gas
    # integration (note the same could be done for target-at-rest two-body, but
    # those integration routines are nearly instantaneous anyways and so the
    # extra lines provide no value)
    adist = as_angular_tabular(adist)

    eadist = TwoBody_FGK(adist, Ein, awr, kT, xs, Eouts)

    if order is not None:
        integral = eadist.integrate_cm_legendre(Ein, Eouts, order, mus_grid,
                                                wgts)
    else:
        integral = eadist.integrate_cm_histogram(Ein, Eouts, mus)

    return integral


def _cm_table(adist):
    """Center-of-mass cosine PDF arguments for :mod:`ndpp.freegas_sab`.

    Parameters
    ----------
    adist : openmc.stats.Univariate
        Angular distribution at one incoming energy

    Returns
    -------
    tuple or None
        Empty for isotropic scattering; (cosines, PDF, interpolation) for a
        tabular distribution with histogram or linear-linear interpolation;
        None for any other distribution

    """
    if isinstance(adist, openmc.stats.Uniform):
        if adist.a == -1. and adist.b == 1.:
            return ()
        return None
    if isinstance(adist, openmc.stats.Tabular):
        x = np.asarray(adist.x, dtype=float)
        p = np.asarray(adist.p, dtype=float)
        if adist.interpolation not in ('histogram', 'linear-linear'):
            return None
        if x[0] != -1. or x[-1] != 1.:
            return None
        p_check = p[:-1] if adist.interpolation == 'histogram' else p
        if np.all(p_check == p_check[0]):
            return ()
        return (x, p, adist.interpolation)
    return None


def integrate_twobody_cm_TAR(this, Ein, Eouts, awr, q_value, order, mus):
    """Integrate two-body scattering from a target at rest at one incoming
    energy.

    Parameters
    ----------
    this : openmc.data.UncorrelatedAngleEnergy
        Scattering distribution (center-of-mass angular data)
    Ein : float
        Incoming energy in eV
    Eouts : numpy.ndarray of float
        Outgoing energy group boundaries in eV
    awr : float
        Atomic weight ratio of the target
    q_value : float
        Reaction Q-value in eV
    order : int or None
        Legendre order; None for the histogram representation
    mus : numpy.ndarray of float
        Lab-frame cosine bin boundaries (histogram representation)

    Returns
    -------
    numpy.ndarray of float
        Integral indexed by [outgoing group, order or angular bin]

    """

    # Tabular or uniform cosine data is interpolated and integrated in C++
    table = compiled_twobody_table(this, awr, q_value)
    if table is not None:
        if order is not None:
            return table.integrate_cm_legendre(Ein, Eouts, order)
        return table.integrate_cm_histogram(Ein, Eouts, mus)

    # Generate the incoming distribution via interpolation
    if this.angle:
        adist = interpolate_distribution(this.angle, Ein)
    else:
        adist = openmc.stats.Tabular(np.array([-1., 1.]), np.array([0.5, 0.5]),
                                     'histogram')

    eadist = TwoBody_TAR(adist, Ein, awr, q_value)

    if order is not None:
        integral = eadist.integrate_cm_legendre(Ein, Eouts, order)
    else:
        integral = eadist.integrate_cm_histogram(Ein, Eouts, mus)

    return integral


###############################################################################
# GENERIC NON-TWO-BODY INTEGRATION
###############################################################################


def integrate_generic(this, Ein, Eouts, awr, order, mus, mus_grid, wgts, cm):
    """Integrate a non-two-body distribution at one incoming energy.

    Parameters
    ----------
    this : openmc.data.AngleEnergy
        Distribution to integrate
    Ein : float
        Incoming energy in eV
    Eouts : numpy.ndarray of float
        Outgoing energy group boundaries in eV
    awr : float
        Atomic weight ratio of the target
    order : int or None
        Legendre order; None for the histogram representation
    mus : numpy.ndarray of float
        Lab-frame cosine bin boundaries (histogram representation)
    mus_grid : numpy.ndarray of float
        Cosines of the Legendre quadrature
    wgts : numpy.ndarray of float
        Weights of the Legendre quadrature
    cm : bool
        Whether the distribution is given in the center-of-mass frame

    Returns
    -------
    numpy.ndarray of float
        Integral indexed by [outgoing group, order or angular bin]

    """

    # Distributions with a C++ table are interpolated and integrated there
    table = compiled_table(this)
    if isinstance(this, KalbachMann) and not cm:
        # Kalbach-Mann data is always in the center-of-mass frame
        table = None
    if isinstance(this, CorrelatedAngleEnergy) and cm and table is not None \
            and table.discrete:
        # Discrete cosines are only handled in the lab frame (raised below)
        table = None
    if table is not None:
        if cm:
            if order is not None:
                return table.integrate_cm_legendre(Ein, Eouts, awr, order)
            return table.integrate_cm_histogram(Ein, Eouts, awr, mus)
        if order is not None:
            return table.integrate_lab_legendre(Ein, Eouts, order, mus_grid,
                                                wgts)
        return table.integrate_lab_histogram(Ein, Eouts, mus)

    # Pre-process to obtain our energy and angle distributions
    if isinstance(this, UncorrelatedAngleEnergy):
        eadist = _preprocess_uncorr(this, Ein)

    elif isinstance(this, KalbachMann):
        eadist = _preprocess_kalbach(this, Ein)

    elif isinstance(this, CorrelatedAngleEnergy):
        eadist = _preprocess_corr(this, Ein)

    elif isinstance(this, NBodyPhaseSpace):
        eadist = _preprocess_nbody(this, Ein)

    # Discrete angular distributions are only handled in the lab frame
    if cm and isinstance(this, CorrelatedAngleEnergy) and \
            any(isinstance(mu, openmc.stats.Discrete)
                for mu_Ein in this.mu for mu in mu_Ein):
        raise NotImplementedError("Integration of a discrete angular "
                                  "distribution in the center-of-mass frame "
                                  "has not been implemented")

    # Initialize the memory for the result and call our integration routine
    # The specific calls depends on if we are using a Legendre expansion or not
    if cm:
        if order is not None:
            integral = eadist.integrate_cm_legendre(Ein, Eouts, awr, order)
        else:
            integral = eadist.integrate_cm_histogram(Ein, Eouts, awr, mus)
    else:
        if order is not None:
            integral = eadist.integrate_lab_legendre(Eouts, order, mus_grid,
                                                     wgts)
        else:
            integral = eadist.integrate_lab_histogram(Eouts, mus)

    return integral
