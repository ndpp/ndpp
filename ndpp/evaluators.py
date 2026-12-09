"""Evaluation of NDPP quantities at a single incoming energy.

The functions here compute, for one incoming energy, the group-to-group
scattering moments (or histogram bins) and fission spectra that NDPP
tabulates. :func:`linearizer_wrapper` builds the incoming energy grid on which
these results are tabulated, adding points until linear interpolation between
them meets a requested tolerance.

"""

import numpy as np
import scipy.special as ss

import openmc.data

from .integrators import integrate
from .sparsescatter import SparseScatter


# Minimum relative change in energy to allow for the linearizer's grid
# generation
_DE_REL_THRESH = 1.E-5


def linearizer_wrapper(linearizer_args):
    """Build an adaptive incoming energy grid for one energy interval.

    :meth:`multiprocessing.Pool.map` passes a single argument, so this
    unpacks the argument tuple for :func:`_linearizer`.

    Parameters
    ----------
    linearizer_args : tuple
        Arguments of :func:`_linearizer`, in order

    Returns
    -------
    numpy.ndarray of float
        Incoming energies in eV
    numpy.ndarray of ndpp.sparsescatter.SparseScatter
        Results at each incoming energy

    """
    return _linearizer(*linearizer_args)


def _linearizer(Ein_grid, func, args, tolerance, min_rel_threshold,
                scatter_format):
    """Tabulate func on an incoming energy grid refined until linear
    interpolation between points is accurate to the tolerance.

    This follows :func:`openmc.data.linearize`, but passes extra arguments to
    the function and works on array-valued results: an interval is bisected
    while any element of the result at its midpoint differs from the
    linearly interpolated value by more than the relative tolerance. For the
    Legendre representation the error in every moment of an outgoing group is
    measured relative to that group's P0 moment.

    Parameters
    ----------
    Ein_grid : numpy.ndarray of float
        Initial incoming energies in eV; every point is kept
    func : callable
        Function of the incoming energy followed by `args` that returns a
        numpy.ndarray of results
    args : tuple
        Additional arguments to func
    tolerance : float
        Maximum relative interpolation error
    min_rel_threshold : float
        Results smaller than this fraction of the largest result are treated
        as zero (see :class:`ndpp.sparsescatter.SparseScatter`)
    scatter_format : {'legendre', 'histogram'}
        Representation of the angular dependence of the results

    Returns
    -------
    numpy.ndarray of float
        Incoming energies in eV
    numpy.ndarray of ndpp.sparsescatter.SparseScatter
        Results at each incoming energy

    """

    # Initialize output arrays
    Ein_output = []
    results_out = []
    # Initialize stack
    Ein_stack = [Ein_grid[0]]
    results_stack = [SparseScatter(func(Ein_grid[0], *args),
                                   min_rel_threshold, scatter_format)]
    error = np.empty(results_stack[0].shape)

    for i in range(Ein_grid.shape[0] - 1):
        Ein_stack.insert(0, Ein_grid[i + 1])
        results_stack.insert(0, SparseScatter(func(Ein_grid[i + 1], *args),
                                              min_rel_threshold,
                                              scatter_format))

        while True:
            Ein_high, Ein_low = Ein_stack[-2:]

            # There are some distributions where right near the threshold
            # the results become unstable and the algorithm searches over a
            # very small delta_Ein; lets avoid that
            if (Ein_high - Ein_low) / Ein_low < _DE_REL_THRESH:
                Ein_output.append(Ein_stack.pop())
                results_out.append(results_stack.pop())
                if len(Ein_stack) == 1:
                    break
            else:
                results_high, results_low = results_stack[-2:]

                # Converts to an array for faster operations at a minor memory
                # hit
                results_high = results_high.toarray()
                results_low = results_low.toarray()

                Ein_mid = 0.5 * (Ein_low + Ein_high)
                results_mid = func(Ein_mid, *args)

                # Don't let insignificant values require additional Ein grid
                # points.
                # We do it with the SparseScatter object to ensure we have the
                # same methods at all steps of the process
                results_mid = SparseScatter(results_mid, min_rel_threshold,
                                            scatter_format).toarray()

                results_interp = results_low + (results_high - results_low) / \
                    (Ein_high - Ein_low) * (Ein_mid - Ein_low)

                # Measure the interpolation error relative to a meaningful
                # scale. For Legendre moments that is the P0 moment of the
                # same outgoing group, since |P_l| <= P0; measuring each moment
                # against itself would let moments that are zero to within
                # round-off (e.g., P2 of a linear angular distribution) force
                # bisection down to the minimum energy spacing.
                if scatter_format == 'legendre':
                    scale = np.abs(results_mid[:, :1])
                else:
                    scale = np.abs(results_mid)
                # Avoid division by 0 errors since they are fully expected
                # with our sparse results
                with np.errstate(divide='ignore', invalid='ignore'):
                    error = np.abs(np.nan_to_num(
                        (results_interp - results_mid) / scale))

                if np.any(error > tolerance):
                    Ein_stack.insert(-1, Ein_mid)
                    results_stack.insert(-1, SparseScatter(results_mid,
                                                           min_rel_threshold,
                                                           scatter_format))
                else:
                    Ein_output.append(Ein_stack.pop())
                    results_out.append(results_stack.pop())
                    if len(Ein_stack) == 1:
                        break

    Ein_output.append(Ein_stack.pop())
    results_out.append(results_stack.pop())

    return np.array(Ein_output), np.array(results_out)


# The adaptive linearizer, which the C++ driver reproduces; tests may replace
# _linearizer (e.g., with a fixed grid), in which case the Python driver runs
ADAPTIVE_LINEARIZER = _linearizer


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


def do_sab(Ein, elastic_args, inelastic_args, inelastic_distribution):
    """Compute the thermal scattering (S(a,b)) moments at one incoming energy.

    Parameters
    ----------
    Ein : float
        Incoming energy in eV
    elastic_args : tuple
        Arguments of :func:`_do_sab_elastic` after the incoming energy, or an
        empty tuple if the table has no elastic data
    inelastic_args : tuple
        Arguments of :func:`sab_table_results` (for a continuous
        distribution) or of :func:`_do_sab_inelastic` (for discrete data)
        after the incoming energy
    inelastic_distribution : bool
        Whether the inelastic data is a continuous distribution

    Returns
    -------
    numpy.ndarray of float
        Cross section-weighted moments indexed by [outgoing group, order or
        angular bin]

    """
    if inelastic_distribution:
        results = sab_table_results(Ein, *inelastic_args)
    else:
        results = _do_sab_inelastic(Ein, *inelastic_args)
    if elastic_args:
        elastic = _do_sab_elastic(Ein, *elastic_args)
        results = np.add(results, elastic)

    return results


def sab_table_results(Ein, energy, tables, nearest, xs):
    """Continuous S(a,b) inelastic moments at one incoming energy, from the
    results integrated once at each tabulated incoming energy.

    Parameters
    ----------
    Ein : float
        Incoming energy in eV
    energy : numpy.ndarray of float
        Tabulated incoming energies in eV
    tables : numpy.ndarray of float
        Normalized moments at each tabulated incoming energy, indexed by
        [table, outgoing group, order or angular bin]
    nearest : bool
        Whether to use the table nearest to `Ein`, as OpenMC samples
        continuous S(a,b) data (a step function between tables), instead of
        interpolating linearly between the bracketing tables
    xs : openmc.data.Tabulated1D
        Inelastic cross section

    Returns
    -------
    numpy.ndarray of float
        Cross section-weighted moments indexed by [outgoing group, order or
        angular bin]

    """
    if Ein <= energy[0]:
        i, f = 0, 0.
    elif Ein >= energy[-1]:
        i, f = len(energy) - 2, 1.
    else:
        i = np.searchsorted(energy, Ein, side='right') - 1
        f = (Ein - energy[i]) / (energy[i + 1] - energy[i])
    if nearest:
        # As in OpenMC's IncoherentInelasticAE::sample_params
        result = tables[i + 1] if f > 0.5 else tables[i]
    else:
        result = (1. - f) * tables[i] + f * tables[i + 1]
    return result * xs(Ein)


def sab_table_breakpoints(energy, nearest):
    """Incoming energies where the result of :func:`sab_table_results` has a
    kink or a jump, which the incoming energy grid must contain.

    Parameters
    ----------
    energy : numpy.ndarray of float
        Tabulated incoming energies in eV
    nearest : bool
        Whether the nearest table is used (see :func:`sab_table_results`)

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


def _sab_table(args):
    """Integrate one continuous S(a,b) table; a helper for a process pool.

    Parameters
    ----------
    args : tuple
        Incoming energy in eV followed by the arguments of
        :func:`ndpp.integrators.integrate` after the incoming energy

    Returns
    -------
    numpy.ndarray of float
        Moments normalized so that the P0 moments (or all bins) sum to one

    """
    result = integrate(*args)
    scatter_format = args[3]
    total = result[:, 0].sum() if scatter_format == 'legendre' else \
        result.sum()
    return result / total if total > 0. else result


def _do_sab_elastic(Ein, num_groups, num_angle, scatter_format, group_edges,
                    parts, mu_bins, energy_max):
    """Compute thermal elastic scattering moments at one incoming energy.

    Elastic scattering does not change the neutron energy, so all of the
    result is in the group containing the incoming energy.

    Parameters
    ----------
    Ein : float
        Incoming energy in eV
    num_groups : int
        Number of energy groups
    num_angle : int
        Number of Legendre moments or angular bins
    scatter_format : {'legendre', 'histogram'}
        Representation of the angular dependence
    group_edges : numpy.ndarray of float
        Energy group boundaries in eV
    parts : list of 2-tuple
        (cross section, distribution) pairs from :func:`sab_elastic_parts`
    mu_bins : numpy.ndarray of float or None
        Cosine bin boundaries for the histogram representation
    energy_max : float
        Maximum energy of the thermal scattering table in eV

    Returns
    -------
    numpy.ndarray of float
        Cross section-weighted moments indexed by [outgoing group, order or
        angular bin]

    """
    result = np.zeros((num_groups, num_angle))

    # Thermal scattering data only applies up to the table's maximum energy
    if Ein > energy_max:
        return result

    # For elastic scattering the incoming energy is the same as the outgoing
    # energy, so use the incoming energy to find the outgoing energy group;
    # an energy on a group boundary belongs to the lower group
    if Ein < group_edges[0] or Ein > group_edges[-1]:
        return result
    g = max(np.searchsorted(group_edges, Ein) - 1, 0)

    for xs, dist in parts:
        if isinstance(dist, openmc.data.CoherentElasticAE):
            result[g, :] += _coherent_elastic(Ein, xs, num_angle,
                                              scatter_format, mu_bins)
        elif isinstance(dist, openmc.data.IncoherentElasticAEDiscrete):
            result[g, :] += _incoherent_elastic_discrete(
                Ein, xs, np.asarray(dist.mu_out), num_angle, scatter_format,
                mu_bins)
        elif isinstance(dist, openmc.data.IncoherentElasticAE):
            result[g, :] += _incoherent_elastic(Ein, xs, dist.debye_waller,
                                                num_angle, scatter_format,
                                                mu_bins)
        else:
            raise NotImplementedError(
                f"Thermal elastic distribution {type(dist).__name__} is not "
                "supported")

    return result


def _coherent_elastic(Ein, xs, num_angle, scatter_format, mu_bins):
    r"""Moments of coherent elastic scattering at one incoming energy.

    Each Bragg edge :math:`E_i < E` scatters into the cosine
    :math:`\mu_i = 1 - 2 E_i / E` with weight :math:`s_i / E`, where
    :math:`s_i` is its structure factor.

    Parameters
    ----------
    Ein : float
        Incoming energy in eV
    xs : openmc.data.Function1D
        Cross section of this elastic component
    num_angle : int
        Number of Legendre moments or angular bins
    scatter_format : {'legendre', 'histogram'}
        Representation of the angular dependence
    mu_bins : numpy.ndarray of float or None
        Cosine bin boundaries for the histogram representation

    Returns
    -------
    numpy.ndarray of float
        Cross section-weighted moments or bin values

    """
    result = np.zeros(num_angle)
    edges = np.asarray(xs.bragg_edges)
    factors = np.asarray(xs.factors)
    mu_is = 1. - 2. * edges / Ein
    keep = mu_is >= -1.
    mu_is = mu_is[keep]
    # Cumulative structure factors give the contribution of each edge
    s_i = np.diff(np.concatenate(([0.], factors)))[keep]
    b_i_over_E = s_i / Ein
    if mu_is.size == 0:
        return result

    if scatter_format == 'legendre':
        for l in range(num_angle):
            result[l] = np.sum(ss.eval_legendre(l, mu_is) * b_i_over_E)
    else:
        k = np.clip(np.digitize(mu_is, mu_bins) - 1, 0, num_angle - 1)
        np.add.at(result, k, b_i_over_E)
    return result


def _incoherent_elastic_discrete(Ein, xs, mu_out, num_angle, scatter_format,
                                 mu_bins):
    """Moments of incoherent elastic scattering at one incoming energy, from
    equiprobable discrete cosines tabulated versus incoming energy.

    Parameters
    ----------
    Ein : float
        Incoming energy in eV
    xs : openmc.data.Function1D
        Cross section of this elastic component
    mu_out : numpy.ndarray of float
        Discrete cosines indexed by [incoming energy, cosine]
    num_angle : int
        Number of Legendre moments or angular bins
    scatter_format : {'legendre', 'histogram'}
        Representation of the angular dependence
    mu_bins : numpy.ndarray of float or None
        Cosine bin boundaries for the histogram representation

    Returns
    -------
    numpy.ndarray of float
        Cross section-weighted moments or bin values

    """
    result = np.zeros(num_angle)
    xs_Ein = xs.x
    if Ein < xs_Ein[0] or Ein > xs_Ein[-1]:
        return result
    j = min(np.searchsorted(xs_Ein, Ein, side='right') - 1, len(xs_Ein) - 2)
    f = (Ein - xs_Ein[j]) / (xs_Ein[j + 1] - xs_Ein[j])
    mus = (1. - f) * mu_out[j, :] + f * mu_out[j + 1, :]
    wgt = 1.0 / float(mu_out.shape[1])
    if scatter_format == 'legendre':
        for l in range(num_angle):
            result[l] = wgt * np.sum(ss.eval_legendre(l, mus))
    else:
        k = np.clip(np.digitize(mus, mu_bins) - 1, 0, num_angle - 1)
        np.add.at(result, k, wgt)
    return result * xs(Ein)


# Gauss-Legendre points on [-1, 1] for the analytic incoherent elastic kernel
_IE_POINTS, _IE_WEIGHTS = np.polynomial.legendre.leggauss(64)


def _incoherent_elastic(Ein, xs, debye_waller, num_angle, scatter_format,
                        mu_bins):
    r"""Moments of incoherent elastic scattering at one incoming energy, from
    the analytic angular PDF, which is proportional to
    :math:`\exp(-2 E W' (1 - \mu))`.

    Parameters
    ----------
    Ein : float
        Incoming energy in eV
    xs : openmc.data.Function1D
        Cross section of this elastic component
    debye_waller : float
        Debye-Waller integral divided by atomic mass, :math:`W'`, in 1/eV
    num_angle : int
        Number of Legendre moments or angular bins
    scatter_format : {'legendre', 'histogram'}
        Representation of the angular dependence
    mu_bins : numpy.ndarray of float or None
        Cosine bin boundaries for the histogram representation

    Returns
    -------
    numpy.ndarray of float
        Cross section-weighted moments or bin values

    """
    result = np.zeros(num_angle)
    a = 2. * Ein * debye_waller
    if a <= 0.:
        # Isotropic limit
        if scatter_format == 'legendre':
            result[0] = 1.
        else:
            result[:] = np.diff(mu_bins) / 2.
        return result * xs(Ein)

    # Normalized PDF: a exp(a (mu - 1)) / (1 - exp(-2a))
    norm = -np.expm1(-2. * a)
    if scatter_format == 'legendre':
        mus = _IE_POINTS
        p = a * np.exp(a * (mus - 1.)) / norm
        for l in range(num_angle):
            result[l] = np.sum(_IE_WEIGHTS * p * ss.eval_legendre(l, mus))
    else:
        result[:] = (np.exp(a * (mu_bins[1:] - 1.)) -
                     np.exp(a * (mu_bins[:-1] - 1.))) / norm
    return result * xs(Ein)


def _do_sab_inelastic(Ein, num_groups, num_angle, scatter_format, group_edges,
                      Eout_data, mu_data, mu_bins, wgt, xs):
    """Compute thermal inelastic scattering moments at one incoming energy
    from discrete outgoing energies and cosines.

    The discrete outgoing energies and cosines are linearly interpolated
    between the tabulated incoming energies, and each contributes its weight
    to the group of its outgoing energy.

    Parameters
    ----------
    Ein : float
        Incoming energy in eV
    num_groups : int
        Number of energy groups
    num_angle : int
        Number of Legendre moments or angular bins
    scatter_format : {'legendre', 'histogram'}
        Representation of the angular dependence
    group_edges : numpy.ndarray of float
        Energy group boundaries in eV
    Eout_data : numpy.ndarray of float
        Discrete outgoing energies in eV indexed by [incoming energy,
        outgoing energy]
    mu_data : numpy.ndarray of float
        Discrete cosines indexed by [incoming energy, outgoing energy,
        cosine]
    mu_bins : numpy.ndarray of float or None
        Cosine bin boundaries for the histogram representation
    wgt : numpy.ndarray of float
        Weight of each discrete outgoing energy, already divided by the
        number of cosines
    xs : openmc.data.Tabulated1D
        Inelastic cross section, tabulated on the same incoming energies as
        the discrete data

    Returns
    -------
    numpy.ndarray of float
        Cross section-weighted moments indexed by [outgoing group, order or
        angular bin]

    """
    result = np.zeros((num_groups, num_angle))

    if Ein < xs.x[0] or Ein > xs.x[-1]:
        return result

    j = np.searchsorted(xs.x, Ein) - 1
    f = (Ein - xs.x[j]) / (xs.x[j + 1] - xs.x[j])

    # Get the cross section value
    xs_val = xs(Ein)

    # Loop through each equally likely Eout, find its group
    # and sum legendre moments of discrete mu to it.
    # Eout and mu need to be interpolated to
    for eo in range(Eout_data.shape[1]):
        # Interpolate to our Eout
        Eout = (1. - f) * Eout_data[j, eo] + \
            f * Eout_data[j + 1, eo]
        if Eout < group_edges[0] or Eout >= group_edges[-1]:
            continue

        g = np.digitize(Eout, group_edges) - 1

        # Find interpolated mu values
        mus = np.add(np.multiply((1. - f), mu_data[j, eo, :]),
                     np.multiply(f, mu_data[j + 1, eo, :]))

        wgt_xs = wgt[eo] * xs_val

        # Find the bins in our histogram of the mus, if necessary
        if scatter_format != 'legendre':
            ks = np.digitize(mus, mu_bins) - 1
            for u in range(mu_data.shape[2]):
                result[g, ks[u]] += wgt_xs
        else:
            for u in range(mu_data.shape[2]):
                for l in range(result.shape[-1]):
                    result[g, l] += wgt_xs * ss.eval_legendre(l, mus[u])

    return result


def do_by_rxn(Ein, awr, rxn, product, this, kT, mu_bins, xs_func,
              freegas_cutoff, mus_grid=None, wgts=None):
    """Compute the scattering moments of one reaction product at one incoming
    energy.

    Each of the product's distributions is integrated, normalized, and
    weighted by its applicability; the sum is then multiplied by the
    product yield and the reaction cross section.

    Parameters
    ----------
    Ein : float
        Incoming energy in eV
    awr : float
        Atomic weight ratio of the target
    rxn : openmc.data.Reaction
        Reaction producing the neutron
    product : openmc.data.Product
        Outgoing neutron
    this : ndpp.Ndpp
        Pre-processor, which provides the group structure and representation
    kT : float
        Target temperature in eV
    mu_bins : numpy.ndarray of float or None
        Cosine bin boundaries for the histogram representation
    xs_func : openmc.data.Tabulated1D
        Reaction cross section
    freegas_cutoff : float
        Incoming energy in eV below which the free-gas kernel is used for
        elastic scattering
    mus_grid : numpy.ndarray of float, optional
        Cosines of the Legendre quadrature (see
        :func:`ndpp.ndpp.initialize_quadrature`)
    wgts : numpy.ndarray of float, optional
        Weights of the Legendre quadrature

    Returns
    -------
    numpy.ndarray of float
        Moments indexed by [outgoing group, order or angular bin]

    """
    # Initialize the storage
    results = np.zeros((this.num_groups, this.num_angle))

    # Below the reaction threshold there is nothing to integrate, and the
    # secondary distributions may not be defined there
    if isinstance(xs_func, openmc.data.Tabulated1D) and Ein < xs_func.x[0]:
        return results

    # The result is weighted by the cross section, so where it is zero
    # (typically exactly at a threshold, where some kinematics, such as
    # two-body scattering with no center-of-mass speed, are degenerate)
    # there is nothing to integrate
    xs = xs_func(Ein)
    if xs <= 0.:
        return results

    for d, distrib in enumerate(product.distribution):
        if len(product.applicability) > 1:
            applicability = product.applicability[d](Ein)
        else:
            applicability = 1.

        unnorm_result = integrate(Ein, distrib, this.group_edges,
                                  this.scatter_format, rxn.center_of_mass,
                                  awr, freegas_cutoff, kT, rxn.q_reaction,
                                  mu_bins, this.order, xs_func, mus_grid, wgts)

        # Now normalize and multiply by applicability
        if this.scatter_format == 'legendre':
            norm_factor = np.sum(unnorm_result[:, 0])
        else:
            norm_factor = np.sum(unnorm_result)
        # A non-finite result would otherwise fail the positivity check
        # below and silently drop the reaction at this energy
        _check_finite(unnorm_result, rxn, Ein)
        if norm_factor > 0.:
            results[:, :] += applicability * unnorm_result / norm_factor

    return results * product.yield_(Ein) * xs


def _check_finite(result, rxn, Ein):
    """Raise an error if an integrated distribution is not finite.

    Parameters
    ----------
    result : numpy.ndarray
        Integrated distribution
    rxn : openmc.data.Reaction
        Reaction the distribution belongs to, for the error message
    Ein : float
        Incoming energy in eV, for the error message

    Raises
    ------
    ValueError
        If any entry of `result` is NaN or infinite

    """
    if not np.all(np.isfinite(result)):
        raise ValueError(f'Non-finite result integrating {rxn} at an '
                         f'incoming energy of {Ein!r} eV')


def do_chi(Ein, awr, rxn, this, kT, xs_func, n_delayed):
    """Compute the group-wise fission neutron spectra at one incoming energy.

    Parameters
    ----------
    Ein : float
        Incoming energy in eV
    awr : float
        Atomic weight ratio of the target
    rxn : openmc.data.Reaction
        Fission reaction
    this : ndpp.Ndpp
        Pre-processor, which provides the group structure
    kT : float
        Target temperature in eV
    xs_func : openmc.data.Tabulated1D
        Fission cross section
    n_delayed : int
        Number of delayed neutron precursor groups

    Returns
    -------
    numpy.ndarray of float
        Yield-weighted spectra indexed by [outgoing group, spectrum], where
        the spectra are ordered total, prompt, then each delayed group

    """
    # Initialize the storage; to use the sparse matrix representation, it is
    # better if the first dimension contains outgoing groups and the 2nd dim
    # includes the total ([0]), prompt([1]) or delayed ([2:]) data.
    results = np.zeros((this.num_groups, 2 + n_delayed))

    # Get results for each reaction
    delay_index = 0
    for product in rxn.products:
        if product.particle != 'neutron':
            continue
        if product.emission_mode in ('prompt', 'total'):
            # Data with only total nu has a single neutron product, labeled
            # 'total'; it is stored with the prompt spectrum
            index = 1
        elif product.emission_mode == 'delayed':
            index = 2 + delay_index
            delay_index += 1
        else:
            continue

        for d, distrib in enumerate(product.distribution):
            if len(product.applicability) > 1:
                applicability = product.applicability[d](Ein)
            else:
                applicability = 1.

            unnorm_result = \
                integrate(Ein, distrib, this.group_edges, 'histogram',
                          rxn.center_of_mass, awr, this.freegas_cutoff,
                          kT, rxn.q_reaction)[:, 0]
            norm_factor = np.sum(unnorm_result)
            _check_finite(unnorm_result, rxn, Ein)

            if norm_factor > 0.:
                results[:, index] += \
                    applicability * unnorm_result / norm_factor

        # Weight this product's spectrum (all of its distributions) by its
        # yield
        results[:, index] *= product.yield_(Ein)
    results[:, 0] = np.sum(results[:, 1:], axis=1)

    return results
