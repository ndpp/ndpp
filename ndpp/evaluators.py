import numpy as np
import scipy.special as ss

import openmc.data

from .integrators import integrate
from .sparsescatter import SparseScatter


# Minimum relative change in energy to allow for the linearizer's grid
# generation
_DE_REL_THRESH = 1.E-5


def linearizer_wrapper(linearizer_args):
    # multiprocessing.Pool requires a single argument to be passed for python2
    # compatibility; so this method acts as the interface between
    # multiprocessing.Pool and _linearizer
    return _linearizer(*linearizer_args)


def _linearizer(Ein_grid, func, args, tolerance, min_rel_threshold,
                scatter_format):
    # This method constructs the Ein and results grid with the incoming grid
    # set so that the tolerance is achieved when interpolating between values
    # This method is based on the openmc.data.linearize method, but modified to
    # accept arguments to the function and to also work on a numpy.ndarray
    # result from the function.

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

                error = results_interp - results_mid
                # Avoid division by 0 errors since they are fully expected
                # with our sparse results
                with np.errstate(divide='ignore', invalid='ignore'):
                    error = np.abs(np.nan_to_num(error / results_mid))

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
    tabulated, or None for an analytic component."""
    if isinstance(xs, openmc.data.CoherentElastic):
        return xs.bragg_edges
    elif isinstance(xs, openmc.data.Tabulated1D):
        return xs.x
    return None


def do_sab(Ein, elastic_args, inelastic_args, inelastic_distribution):
    if inelastic_distribution:
        # The distribution integral is per unit cross section, so weight it
        # by the inelastic cross section to combine it with elastic
        xs = inelastic_args[-1]
        results = integrate(Ein, *inelastic_args) * xs(Ein)
    else:
        results = _do_sab_inelastic(Ein, *inelastic_args)
    if elastic_args:
        elastic = _do_sab_elastic(Ein, *elastic_args)
        results = np.add(results, elastic)

    return results


def _do_sab_elastic(Ein, num_groups, num_angle, scatter_format, group_edges,
                    parts, mu_bins, energy_max):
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
    """Moments of coherent elastic scattering: discrete cosines
    mu_i = 1 - 2 E_i / E with weights s_i / E for each Bragg edge E_i < E."""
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
    """Moments of incoherent elastic scattering represented by equiprobable
    discrete cosines tabulated versus incoming energy."""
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
    """Moments of analytic incoherent elastic scattering, whose angular PDF is
    proportional to exp(-2 E W' (1 - mu))."""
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
    result = np.zeros((num_groups, num_angle))

    if Ein < xs._x[0] or Ein > xs._x[-1]:
        return result

    j = np.searchsorted(xs._x, Ein) - 1
    f = (Ein - xs._x[j]) / (xs._x[j + 1] - xs._x[j])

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
    # Initialize the storage
    results = np.zeros((this.num_groups, this.num_angle))

    # Below the reaction threshold there is nothing to integrate, and the
    # secondary distributions may not be defined there
    if isinstance(xs_func, openmc.data.Tabulated1D) and Ein < xs_func.x[0]:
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
        if norm_factor > 0.:
            results[:, :] += applicability * unnorm_result / norm_factor

    return results * product.yield_(Ein) * xs_func(Ein)


def do_chi(Ein, awr, rxn, this, kT, xs_func, n_delayed):
    # Initialize the storage; to use the sparse matrix representation, it is
    # better if the first dimension contains outgoing groups and the 2nd dim
    # includes the total ([0]), prompt([1]) or delayed ([2:]) data.
    results = np.zeros((this.num_groups, 2 + n_delayed))

    # Get results for each reaction
    delay_index = 0
    for product in rxn.products:
        if product.particle != 'neutron':
            continue
        if product.emission_mode == 'prompt':
            index = 1
        else:
            index = 2 + delay_index
            delay_index += 1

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

            if norm_factor > 0.:
                results[:, index] += \
                    applicability * unnorm_result / norm_factor

            results[:, index] *= product.yield_(Ein)
    results[:, 0] = np.sum(results[:, 1:], axis=1)

    return results
