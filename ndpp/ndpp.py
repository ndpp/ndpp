"""Pre-processing of one nuclide or thermal scattering library.

The :class:`Ndpp` class takes a single :class:`openmc.data.IncidentNeutron`
or :class:`openmc.data.ThermalScattering` library and computes, on an
adaptively-refined incoming energy grid, the group-to-group scattering
matrices (as Legendre moments or angular histograms) and the fission energy
spectra (total, prompt, and per-delayed-group) needed to tally multi-group
cross sections with continuous-energy transport.

The incoming energy grid is built by
:func:`ndpp.evaluators.linearizer_wrapper`, which adds points until the
processed data can be linearly interpolated to within the requested tolerance.
The incoming energy range is split into subdomains that are processed in
parallel with :class:`multiprocessing.Pool`.

"""

from collections.abc import MutableMapping
import multiprocessing
import os
from numbers import Integral, Real
from functools import reduce

import numpy as np
import h5py
import scipy.special as ss

import openmc.data
from openmc.data.data import K_BOLTZMANN
from openmc.data.endf import SUM_RULES
from openmc.data.neutron import IncidentNeutron
from openmc.data.thermal import ThermalScattering
from openmc.mgxs import EnergyGroups
import openmc.checkvalue as cv
from .evaluators import *
from .evaluators import _sab_table
from .twobody_fgk import set_freegas_method
from .sparsescatter import *
from . import _core
from . import evaluators as _evaluators
from .tables import reaction_table, chi_table, compiled_table, \
    thermal_table, _tabulated1d as tabulated1d
from .twobody_fgk import freegas_uses_cxs
from .integrators import _FREEGAS_TOLERANCE


# Options for output scatter_formats for scattering angle distributions
_SCATTER_REPRESENTATION = ['legendre', 'histogram']

# Options for methods to use when calculating the free-gas scattering kernel
_FREEGAS_METHODS = ['cxs', 'doppler']

# Fission reaction channel number
_FISSION_MTS = set([18] + [mt for mt in SUM_RULES[18]])

# Inelastic scattering reaction channel numbers
_INELASTIC_MTS = set([mt for mt in SUM_RULES[3] if mt != 27] +
                     [mt for mt in SUM_RULES[4]])

# Elastic scattering reaction channel number
_ELASTIC_MT = 2

# Number of incoming energy domain subdivisions for parallelizations
_NUM_ENERGY_SUBDIV = 32

# Low energy point to use to avoid division by zero (if 0 energy was used)
_LOW_ENERGY = 1.e-5

# Number of Lagrange interpolation points for kernel quadrature integration
_K_LAGRANGE = 20


def _pool(processes):
    """Return a process pool that forks its workers where possible.

    Since Python 3.14 the default start method on Linux is 'forkserver',
    whose workers re-import their modules. Forking instead lets the workers
    share the parent's state: callers need no ``if __name__ == '__main__'``
    guard, and changes made at run time (such as the fixed incoming energy
    grid of the regression tests) apply in the workers too. Platforms without
    'fork' (Windows) use their default method.

    Parameters
    ----------
    processes : int
        Number of worker processes

    Returns
    -------
    multiprocessing.pool.Pool
        The pool

    """
    if 'fork' in multiprocessing.get_all_start_methods():
        return multiprocessing.get_context('fork').Pool(processes)
    return multiprocessing.Pool(processes)


class Ndpp(object):
    """Nuclear data pre-processor.  This class takes an OpenMC HDF5 nuclear
    data library and pre-computes the data needed to most efficiently tally
    multi-group cross section data with secondary particle distributions like
    scattering moment matrices and fission energy spectra.

    Parameters
    ----------
    name : str
        Name of the library in this dataset.
    filepath : str
        Paths to this dataset's hdf5 file
    is_neutron : bool
        Whether or not this is a neutron or a thermal scattering library
    group_structure : openmc.mgxs.EnergyGroups
        Energy group structure for energy condensation
    scatter_format : {'legendre', 'histogram'}
        Mathematical scatter_format of the scattering matrices: either a
        Legendre expansion of the order defined in the order parameter, or
        a histogram scatter_format with a number of bins defined by the order
        parameter.
    order : int
        Either the Legendre expansion order or the number of histogram bins.
    kTs : Iterable of float, optional
        Subset of temperatures of the target nuclide to process from the
        `library`. The temperatures have units of eV. Default is to process all
        temperatures in the library except for the 0K data
    num_threads : int, optional
        Number of threads to use for the parallel calculation. Defaults to all
        CPU threads available.
    tolerance : float, optional
        Interpolation tolerance to apply to the incoming energy grid
        constructed by this class. Defaults to 0.001, which is equivalent to a
        0.1% error.
    freegas_cutoff : float, optional
        Multiplier of temperature in which the free-gas kernel is applied;
        defaults to 400 unless the `library` is for H-1, then a large value is
        used so all energies are treated with this method.
    freegas_method : {'cxs' or 'doppler'}, optional
        The method to be used for the cross section of the target. If `cxs` is
        provided, the constant cross-section free-gas kernel will be used. If
        `doppler` is provided, then the cross section variation is included in
        the free-gas kernel. The `doppler` method can only be used if `0K`
        elastic scattering data is present in the `library`. Defaults to `cxs`.
        With `cxs`, the kernel (including anisotropic center-of-mass
        scattering) is integrated to near machine precision by
        :mod:`ndpp.freegas_sab`; with `doppler`, or angular data that is not
        tabulated, the method of Sanchez, Previti, and Mostacci is used.
    thermal_interpolation : {'nearest', 'linear'}, optional
        How continuous S(a,b) inelastic data is treated between its tabulated
        incoming energies. Each table is integrated once; 'nearest' uses the
        nearest table, as OpenMC samples this data, and 'linear' interpolates
        linearly between the bracketing tables (as the legacy Fortran NDPP
        did). Defaults to 'nearest'.
    minimum_relative_threshold : float, optional
        The minimum threshold for which outgoing data will be included in the
        output files. Defaults to 1.E-6.
    library : openmc.data.IncidentNeutron or openmc.data.ThermalScattering, \
              optional
        Library to process directly; when given, `filepath` and `is_neutron`
        are not used to read data and `filepath` may be None.

    Attributes
    ----------
    name : str
        Name of the library in this dataset.
    group_structure : openmc.mgxs.EnergyGroups
        Energy group structure for energy condensation
    library : openmc.data.IncidentNeutron or openmc.data.ThermalScattering
        Nuclear data to operate on
    scatter_format : {'legendre', or 'histogram'}
        Mathematical scatter_format of the scattering matrices: either a
        Legendre expansion of the order defined in the order attribute, or
        a histogram scatter_format with a number of bins defined by the order
        attribute.
    order : int
        Either the Legendre expansion order or the number of histogram bins.
    kTs : Iterable of float
        Subset of temperatures of the target nuclide to process from the
        `library`. The temperatures have units of eV.
    num_threads : int, optional
        Number of threads to use for the parallel calculation.
    tolerance : float
        Interpolation tolerance to apply to the incoming energy grid
        constructed by this class.
    num_groups : int
        Number of energy groups
    elastic : dict of str to np.ndarray
        Elastic scattering data calculated by the pre-processor for later use
        in tallying of multi-group scattering matrices by OpenMC.
        The array has a shape of (len(elastic_energy), num_groups, order). This
        data is provided in a dictionary where the key is the temperature of
        the data set.
    elastic_energy : dict of str to np.ndarray
        Incoming energy grid for the elastic scattering data (in eV). This
        data is provided in a dictionary where the key is the temperature of
        the data set.
    nu_inelastic : np.ndarray
        Inelastic scattering data including the neutron multiplicity of
        (n,xn) reactions: each reaction is weighted by its cross section times
        its yield, as for OpenMC's 'nu-scatter' score. This is the matrix to
        use for transport analysis. The array has a shape of
        (len(inelastic_energy), num_groups, order)
    inelastic : np.ndarray
        Inelastic scattering data without the neutron multiplicity: each
        reaction is weighted by its cross section only (one outgoing neutron
        per event), as for OpenMC's 'scatter' score, and the total is the
        inelastic cross section. The array has a shape of
        (len(inelastic_energy), num_groups, order)
    inelastic_energy : np.ndarray
        Incoming energy grid for the inelastic scattering data (in eV)
    num_delayed_groups : int
        Number of delayed neutron precursor groups
    chi : np.ndarray
        Data calculated by the pre-processor for later use in tallying of
        multi-group fission spectra data by OpenMC.
        The array has a shape of (len(chi_energy), num_groups,
        num_delayed_groups + 2) and the final index is ordered as follows:
        total, prompt, delayed[:num_delayed_groups]
    chi_energy : np.ndarray
        Incoming energy grid for the fission spectra data (in eV)
    freegas_cutoff : float
        Multiplier of temperature in which the free-gas kernel is applied.
    freegas_method : {'cxs' or 'doppler'}
        The method to be used for the cross section of the target. If `cxs` is
        provided, the constant cross-section free-gas kernel will be used. If
        `doppler` is provided, then the cross section variation is included in
        the free-gas kernel. The `doppler` method can only be used if `0K`
        elastic scattering data is present in the `library`.
    thermal_interpolation : {'nearest', 'linear'}
        How continuous S(a,b) inelastic data is treated between its tabulated
        incoming energies. Each table is integrated once; 'nearest' uses the
        nearest table, as OpenMC samples this data, and 'linear' interpolates
        linearly between the bracketing tables (as the legacy Fortran NDPP
        did).
    minimum_relative_threshold : float
        The minimum threshold for which outgoing data will be included in the
        output files.

    """

    def __init__(self, name, filepath, is_neutron, group_structure,
                 scatter_format, order, kTs=None, num_threads=None,
                 tolerance=0.001, freegas_cutoff=None, freegas_method='cxs',
                 minimum_relative_threshold=1.e-6, library=None,
                 thermal_interpolation='nearest'):
        self.name = name
        self.filepath = filepath

        # Get the library, unless one was provided directly
        if library is None:
            with h5py.File(filepath, 'r') as h5file:
                if is_neutron:
                    library = IncidentNeutron.from_hdf5(h5file[name])
                else:
                    library = ThermalScattering.from_hdf5(h5file[name])

        self.library = library
        self.group_structure = group_structure
        self.scatter_format = scatter_format
        self.order = order
        if kTs is None:
            kTs = [kT for kT in library.kTs if kT > 0.]
        self.kTs = kTs
        self.num_threads = num_threads
        self.tolerance = tolerance
        self.elastic = {}
        self.elastic_energy = {}
        self.nu_inelastic = None
        self.inelastic = None
        self.inelastic_energy = None
        self.chi = {}
        self.chi_energy = {}
        self.fissionable = False
        self.num_delayed_groups = 0

        if freegas_cutoff is None:
            if library.atomic_weight_ratio < 1.:
                # Set this to a number large enough so all Ein values are
                # below it even after multiplying by kT
                self.freegas_cutoff = np.finfo(float).max
            else:
                self.freegas_cutoff = 400.
        else:
            self.freegas_cutoff = freegas_cutoff
        self.freegas_method = freegas_method
        self.thermal_interpolation = thermal_interpolation
        self.minimum_relative_threshold = minimum_relative_threshold

    @property
    def name(self):
        return self._name

    @property
    def filepath(self):
        return self._filepath

    @property
    def library(self):
        return self._library

    @property
    def group_structure(self):
        return self._group_structure

    @property
    def scatter_format(self):
        return self._scatter_format

    @property
    def order(self):
        return self._order

    @property
    def kTs(self):
        return self._kTs

    @property
    def num_threads(self):
        return self._num_threads

    @property
    def tolerance(self):
        return self._tolerance

    @property
    def freegas_cutoff(self):
        return self._freegas_cutoff

    @property
    def freegas_method(self):
        return self._freegas_method

    @property
    def thermal_interpolation(self):
        return self._thermal_interpolation

    @property
    def minimum_relative_threshold(self):
        return self._minimum_relative_threshold

    @property
    def fissionable(self):
        return self._fissionable

    @property
    def num_delayed_groups(self):
        return self._num_delayed_groups

    @property
    def elastic(self):
        return self._elastic

    @property
    def elastic_energy(self):
        return self._elastic_energy

    @property
    def inelastic(self):
        return self._inelastic

    @property
    def nu_inelastic(self):
        return self._nu_inelastic

    @property
    def inelastic_energy(self):
        return self._inelastic_energy

    @property
    def chi(self):
        return self._chi

    @property
    def chi_energy(self):
        return self._chi_energy

    @property
    def num_groups(self):
        return self.group_structure.num_groups

    @property
    def group_edges(self):
        return self.group_structure.group_edges

    @property
    def num_angle(self):
        """Number of angular bins/expansion orders to use
        """
        if self.scatter_format == 'legendre':
            return self.order + 1
        else:
            return self.order

    @property
    def temperatures(self):
        return ["{}K".format(int(round(kT / K_BOLTZMANN))) for kT in self.kTs]

    @name.setter
    def name(self, name):
        cv.check_type('name', name, str)
        self._name = name

    @filepath.setter
    def filepath(self, filepath):
        cv.check_type('filepath', filepath, (str, type(None)))
        self._filepath = filepath

    @library.setter
    def library(self, library):
        # The library could be None when reading from disk
        cv.check_type('library', library, (IncidentNeutron, ThermalScattering,
                                           type(None)))
        self._library = library

    @group_structure.setter
    def group_structure(self, group_structure):
        cv.check_type('group_structure', group_structure,
                      EnergyGroups)
        self._group_structure = group_structure

    @scatter_format.setter
    def scatter_format(self, scatter_format):
        cv.check_value('scatter_format', scatter_format,
                       _SCATTER_REPRESENTATION)
        self._scatter_format = scatter_format

    @order.setter
    def order(self, order):
        cv.check_type('order', order, Integral)
        if self.scatter_format == 'legendre':
            cv.check_greater_than('order', order, 0, equality=True)
            cv.check_less_than('order', order, 10, equality=True)
        elif self.scatter_format == 'histogram':
            cv.check_greater_than('order', order, 0, equality=False)
        self._order = order

    @kTs.setter
    def kTs(self, kTs):
        if kTs is not None:
            cv.check_iterable_type('kTs', kTs, Real)
            # Make sure kTs are in the temperature set of the library
            for kT in kTs:
                cv.check_value('kT in kTs', kT, self.library.kTs)
        self._kTs = kTs

    @num_threads.setter
    def num_threads(self, num_threads):
        # None means all available CPU threads; 0 runs serially
        if num_threads is None:
            num_threads = os.cpu_count() or 1
        cv.check_type('num_threads', num_threads, Integral)
        cv.check_greater_than('num_threads', num_threads, 0, equality=True)
        self._num_threads = num_threads

    @tolerance.setter
    def tolerance(self, tolerance):
        cv.check_type('tolerance', tolerance, Real)
        cv.check_greater_than('tolerance', tolerance, 0.,
                              equality=True)
        self._tolerance = tolerance

    @freegas_cutoff.setter
    def freegas_cutoff(self, freegas_cutoff):
        cv.check_type('freegas_cutoff', freegas_cutoff, Real)
        cv.check_greater_than('freegas_cutoff', freegas_cutoff, 0.,
                              equality=True)
        self._freegas_cutoff = freegas_cutoff

    @freegas_method.setter
    def freegas_method(self, freegas_method):
        cv.check_value('freegas_method', freegas_method,
                       _FREEGAS_METHODS)
        self._freegas_method = freegas_method

    @thermal_interpolation.setter
    def thermal_interpolation(self, thermal_interpolation):
        cv.check_value('thermal_interpolation', thermal_interpolation,
                       ('nearest', 'linear'))
        self._thermal_interpolation = thermal_interpolation

    @minimum_relative_threshold.setter
    def minimum_relative_threshold(self, minimum_relative_threshold):
        cv.check_type('minimum_relative_threshold',
                      minimum_relative_threshold, Real)
        cv.check_greater_than('minimum_relative_threshold',
                              minimum_relative_threshold, 0., equality=True)
        self._minimum_relative_threshold = minimum_relative_threshold

    @fissionable.setter
    def fissionable(self, fissionable):
        cv.check_type('fissionable', fissionable, bool)
        self._fissionable = fissionable

    @num_delayed_groups.setter
    def num_delayed_groups(self, num_delayed_groups):
        cv.check_type('num_delayed_groups', num_delayed_groups, Integral)
        self._num_delayed_groups = num_delayed_groups

    @elastic.setter
    def elastic(self, elastic):
        cv.check_type('elastic', elastic, MutableMapping)
        self._elastic = elastic

    @elastic_energy.setter
    def elastic_energy(self, elastic_energy):
        cv.check_type('elastic_energy', elastic_energy, MutableMapping)
        self._elastic_energy = elastic_energy

    @inelastic.setter
    def inelastic(self, inelastic):
        if inelastic is not None:
            cv.check_type('inelastic', inelastic, (np.ndarray, SparseScatters))
        self._inelastic = inelastic

    @nu_inelastic.setter
    def nu_inelastic(self, nu_inelastic):
        if nu_inelastic is not None:
            cv.check_type('nu_inelastic', nu_inelastic, (np.ndarray,
                                                         SparseScatters))
        self._nu_inelastic = nu_inelastic

    @inelastic_energy.setter
    def inelastic_energy(self, inelastic_energy):
        if inelastic_energy is not None:
            cv.check_iterable_type('inelastic_energy', inelastic_energy, Real)
        self._inelastic_energy = inelastic_energy

    @chi.setter
    def chi(self, chi):
        if chi is not None:
            cv.check_type('chi', chi, MutableMapping)
        self._chi = chi

    @chi_energy.setter
    def chi_energy(self, chi_energy):
        if chi_energy is not None:
            cv.check_iterable_type('chi_energy', chi_energy, MutableMapping)
        self._chi_energy = chi_energy

    def process(self):
        """Compute the pre-processed data.
        """

        # temporarily replace the lower group boundary to a low, nonzero number
        # to avoid lots of if-branches later on
        if self.group_edges[0] == 0.:
            self.group_structure.group_edges[0] = _LOW_ENERGY
            replaced_low_energy = True
        else:
            replaced_low_energy = False

        for ikT, kT in enumerate(self.kTs):
            # Get temperature string
            strT = "{}K".format(int(round(kT / K_BOLTZMANN)))
            if isinstance(self.library, IncidentNeutron):
                self._compute_neutron(ikT, kT, strT)
            elif isinstance(self.library, ThermalScattering):
                self._compute_thermal(kT, strT)

        if replaced_low_energy:
            self.group_structure.group_edges[0] = 0.

    def _compute_neutron(self, ikT, kT, strT):
        """Compute the pre-processed data for IncidentNeutron data.

        Inelastic data is temperature independent and so is only computed
        for the first temperature; elastic and fission data are computed for
        every temperature.

        Parameters
        ----------
        ikT : int
            Index of this temperature in :attr:`kTs`
        kT : float
            Temperature of the target in eV
        strT : str
            Temperature string (e.g., '294K') used to index the library

        """

        if _FISSION_MTS.intersection(set(self.library.reactions)):
            self.fissionable = True
        else:
            self.fissionable = False

        # Only do the inelastic data if it is our 1st time through since
        # it is temperature independent
        if ikT == 0:
            print('  Processing Inelastic Data')
            self._compute_inelastic(kT, strT)

        # Calculate the scattering data
        print('  Processing Elastic Data at ' + strT)
        self._compute_elastic(kT, strT)

        # Process the fission spectra data
        if self.fissionable:
            print('  Processing Fission Data at ' + strT)
            self._compute_chi(kT, strT)

    def _compute_thermal(self, kT, strT):
        """Compute the pre-processed data for ThermalScattering data.

        Incoherent inelastic data is processed with either the discrete
        (equiprobable outgoing energy and cosine) or the continuous
        (correlated energy-angle) evaluator, depending on the representation
        in the library. Elastic data may be coherent, incoherent, or both
        (see :func:`ndpp.evaluators.sab_elastic_parts`). The results are
        stored in :attr:`elastic` and :attr:`elastic_energy` and in
        :attr:`inelastic` and :attr:`inelastic_energy`, keyed by `strT`.

        Parameters
        ----------
        kT : float
            Temperature of the moderator in eV
        strT : str
            Temperature string (e.g., '294K') used to index the library

        """

        # Calculate the scattering data
        print('  Processing Thermal Data at ' + strT)

        # store a short hand to the library itself
        lib = self.library
        inelastic_xs = lib.inelastic.xs[strT]
        inelastic_dist = lib.inelastic.distribution[strT]

        # Split the elastic data (if present) into its coherent and/or
        # incoherent parts; each part is a (cross section, distribution) pair
        if lib.elastic is not None:
            elastic_parts = sab_elastic_parts(lib.elastic.xs[strT],
                                              lib.elastic.distribution[strT])
        else:
            elastic_parts = []

        # This method will generate the incoming energy grid according so that
        # the requested tolerance will be met. To use this we only need to
        # divide the solution space in to enough pieces that we can adequately
        # parallelize over it while also keeping in mind the desire to evenly
        # distribute the work.

        # Begin by setting the intervals to evaluate
        xs_range = [inelastic_xs.x[0], inelastic_xs.x[-1]]
        for xs, _ in elastic_parts:
            elastic_Ein = sab_elastic_energies(xs)
            if elastic_Ein is not None:
                xs_range.append(elastic_Ein[0])
                xs_range.append(elastic_Ein[-1])
        Ein_intervals = np.clip(xs_range, self.group_edges[0],
                                self.group_edges[-1])

        # Add in the group boundaries
        Ein_intervals = np.append(Ein_intervals, self.group_edges)

        # Remove duplicates and make sure all the numbers in the right order
        Ein_intervals = np.unique(Ein_intervals)
        Ein_intervals.sort()

        # Now parse through every threshold interval and, if the interval
        # has any width, add the grid points
        for e, (Ein_low, Ein_high) in enumerate(zip(Ein_intervals[:-1],
                                                    Ein_intervals[1:])):
            grid = np.geomspace(Ein_low, Ein_high,
                                num=(_NUM_ENERGY_SUBDIV + 1), endpoint=False)
            # Add the grid to our running Ein_grid
            if e == 0:
                Ein_grid = grid
            else:
                Ein_grid = np.concatenate((Ein_grid, grid))
        # Finally add the very last interval point (since endpoint=False above)
        Ein_grid = np.concatenate((Ein_grid, [Ein_intervals[-1]]))

        # Create our mu_bins (which we do not need if doing legendre)
        if self.scatter_format == 'legendre':
            mu_bins = None
        else:
            mu_bins = np.linspace(-1, 1, self.num_angle + 1, endpoint=True)

        # Set up the arguments for our elastic S(a,b) integration routine
        # These have to be aggregated into a tuple to support our usage of
        # the multiprocessing pool
        if elastic_parts:
            elastic_args = (self.num_groups, self.num_angle,
                            self.scatter_format, self.group_edges,
                            elastic_parts, mu_bins, lib.energy_max)
        else:
            elastic_args = ()

        if isinstance(inelastic_dist,
                      openmc.data.IncoherentInelasticAEDiscrete):
            mu_data = np.asarray(inelastic_dist.mu_out)
            Eout_data = np.asarray(inelastic_dist.energy_out)

            # Build weighting scheme
            wgt = np.ones(mu_data.shape[1])
            if inelastic_dist.skewed:
                wgt[0] = 0.1
                wgt[1] = 0.4
                wgt[-2] = 0.4
                wgt[-1] = 0.1
                wgt /= (np.sum(wgt) * mu_data.shape[2])
            else:
                wgt /= (mu_data.shape[1] * mu_data.shape[2])

            # Set up the arguments for our inelastic S(a,b) integration routine
            # These have to be aggregated into a tuple to support our usage of
            # the multiprocessing pool
            inelastic_args = (self.num_groups, self.num_angle,
                              self.scatter_format, self.group_edges, Eout_data,
                              mu_data, mu_bins, wgt, inelastic_xs)
            inelastic_distribution = False
        else:
            # Continuous (correlated) representation. Integrate each tabulated
            # incoming energy once, with the integrate(...) routine used for
            # IncidentNeutron data; other incoming energies use those results
            # (see evaluators.sab_table_results)
            energy = np.asarray(inelastic_dist.energy, dtype=float)
            table_args = [(E, inelastic_dist, self.group_edges,
                           self.scatter_format, False,
                           self.library.atomic_weight_ratio, 0., kT, 0.,
                           mu_bins, self.order, None) for E in energy]
            tables = self._sab_tables(inelastic_dist, energy, kT, mu_bins,
                                      table_args)
            nearest = (self.thermal_interpolation == 'nearest')
            inelastic_args = (energy, np.array(tables), nearest, inelastic_xs)
            inelastic_distribution = True

            # The incoming energy grid must hold the kinks or jumps between
            # tables
            breaks = sab_table_breakpoints(energy, nearest)
            breaks = breaks[(breaks > Ein_grid[0]) & (breaks < Ein_grid[-1])]
            Ein_grid = np.unique(np.concatenate((Ein_grid, breaks)))

        # Set the arguments for our linearize function, except dont yet include
        # the Ein grid points (the first argument), since that will be
        # dependent upon the thread's work
        linearize_args = (do_sab, (elastic_args, inelastic_args,
                                   inelastic_distribution),
                          self.tolerance, self.minimum_relative_threshold,
                          self.scatter_format)

        inputs = [(Ein_grid[e: e + 2],) + linearize_args
                  for e in range(len(Ein_grid) - 1)]

        # Use the C++ driver when all of the data has a C++ representation
        out = None
        if self._use_core_sections:
            if inelastic_distribution:
                thermal_args = inelastic_args[:3]
            else:
                thermal_args = (Eout_data, mu_data, wgt)
            table = thermal_table(inelastic_xs, thermal_args,
                                  inelastic_distribution, elastic_parts,
                                  lib.energy_max)
            if table is not None:
                try:
                    section = _core.process_thermal(
                        table,
                        np.ascontiguousarray(Ein_grid, dtype=np.float64),
                        self.tolerance, self.minimum_relative_threshold,
                        max(self.num_threads, 1),
                        self._core_settings(mu_bins, None, None, kT, 0.))
                except (_core.DriverUnsupported, ValueError):
                    pass
                else:
                    self.elastic_energy[strT] = section[0]
                    self.elastic[strT] = SparseScatters(
                        _sparse_scatters(section))
                    return
        grid, results = self._linearize_python(inputs)

        # Now lets combine our grids together
        Ein_grid = np.concatenate(grid)
        results = np.concatenate(results)

        # Remove the non-unique entries obtained since the linearizer
        # includes the endpoints of each bracketed region
        Ein_grid, unique_indices = np.unique(Ein_grid, return_index=True)
        results = results[unique_indices, ...]

        # Normalize results to remove the cross section dependence and
        # any numerical errors
        for e in range(len(Ein_grid)):
            if self.scatter_format == 'legendre':
                divisor = np.sum(results[e][:, 0], axis=0)
            else:
                divisor = np.sum(results[e][:, :], axis=(0, 1))
            if divisor > 0.:
                results[e] = results[e] / divisor

        self.elastic_energy[strT] = Ein_grid
        self.elastic[strT] = results
        self.elastic[strT] = SparseScatters(self.elastic[strT])

    def _sab_tables(self, dist, energy, kT, mu_bins, table_args):
        """Integrate continuous S(a,b) inelastic data at each tabulated
        incoming energy, as :func:`ndpp.evaluators._sab_table` does.

        The C++ core (:func:`ndpp._core.integrate_tables`) is used when the
        distribution has a C++ table; otherwise the Python integration runs,
        in a process pool if :attr:`num_threads` is positive.

        Parameters
        ----------
        dist : openmc.data.IncoherentInelasticAE
            Inelastic distribution
        energy : numpy.ndarray of float
            Tabulated incoming energies in eV
        kT : float
            Temperature of the moderator in eV
        mu_bins : numpy.ndarray of float or None
            Cosine bin boundaries for the histogram representation
        table_args : list of tuple
            Arguments of :func:`ndpp.evaluators._sab_table` for each energy

        Returns
        -------
        list or numpy.ndarray of numpy.ndarray of float
            Normalized results at each energy, indexed by [outgoing group,
            order or angular bin]

        """
        table = compiled_table(dist)
        if table is not None:
            fmt = self.scatter_format
            order = self.order if fmt == 'legendre' else 0
            try:
                return _core.integrate_tables(
                    table, np.ascontiguousarray(energy, dtype=np.float64),
                    False, 0., max(self.num_threads, 1),
                    np.ascontiguousarray(self.group_edges, dtype=np.float64),
                    fmt == 'legendre', order, mu_bins, None, None,
                    self.library.atomic_weight_ratio, kT, 0.,
                    freegas_uses_cxs(), _FREEGAS_TOLERANCE)
            except (_core.DriverUnsupported, ValueError):
                pass
        if self.num_threads < 1:
            return [_sab_table(a) for a in table_args]
        with _pool(self.num_threads) as p:
            return p.map(_sab_table, table_args)

    def _linearize(self, inputs, func_args, chi=False):
        """Tabulate a reaction product on adaptive incoming energy grids.

        The C++ driver (:func:`ndpp._core.linearize_reaction`) is used when
        all of the reaction's data has a C++ representation (see
        :func:`ndpp.tables.reaction_table`) and the adaptive linearizer is in
        use; otherwise, or if it cannot evaluate some incoming energy,
        :func:`linearizer_wrapper` is run for each interval, in a process
        pool if :attr:`num_threads` is positive. Both give the same
        results.

        Parameters
        ----------
        inputs : list of tuple
            Arguments of :func:`linearizer_wrapper` for each interval of the
            initial grid
        func_args : tuple
            Arguments of :func:`do_by_rxn` (or of :func:`do_chi`) after the
            incoming energy
        chi : bool, optional
            Whether the results are fission spectra (:func:`do_chi`)

        Returns
        -------
        list of numpy.ndarray of float
            Incoming energies of each interval (or of all, concatenated)
        list of numpy.ndarray of SparseScatter
            Results at those energies

        """
        adaptive = _evaluators._linearizer is _evaluators.ADAPTIVE_LINEARIZER
        table = None
        if chi:
            awr, rxn, _, kT, _, n_delayed = func_args
            if adaptive:
                table = chi_table(rxn, awr, n_delayed)
            # do_chi integrates over all cosines, with the free-gas cutoff
            # (not scaled by kT) passed as is
            fmt, order, mus_grid, wgts = 'histogram', 0, None, None
            mu_bins = np.array([-1., 1.])
            freegas_cutoff = self.freegas_cutoff
            run = _core.linearize_chi
        else:
            awr, rxn, product, _, kT, mu_bins, xs_func, freegas_cutoff, \
                mus_grid, wgts = func_args
            if adaptive:
                table = reaction_table(rxn, product, xs_func, awr)
            fmt = self.scatter_format
            order = self.order if fmt == 'legendre' else 0
            run = _core.linearize_reaction
        if table is not None:
            out = self._linearize_compiled(
                run, table, inputs, fmt, order, mu_bins, mus_grid, wgts, awr,
                kT, freegas_cutoff)
            if out is not None:
                return out
        return self._linearize_python(inputs)

    def _linearize_compiled(self, run, table, inputs, fmt, order, mu_bins,
                            mus_grid, wgts, awr, kT, freegas_cutoff):
        """Tabulate a table of the C++ driver on adaptive incoming energy
        grids.

        Parameters
        ----------
        run : callable
            :func:`ndpp._core.linearize_reaction`, ``linearize_chi`` or
            ``linearize_thermal``
        table : object
            The C++ table that `run` takes
        inputs : list of tuple
            Arguments of :func:`linearizer_wrapper` for each interval of the
            initial grid; only the intervals are used
        fmt : {'legendre', 'histogram'}
            Representation of the angular dependence
        order : int
            Legendre order (ignored for histograms)
        mu_bins : numpy.ndarray of float or None
            Cosine bin boundaries for the histogram representation
        mus_grid : numpy.ndarray of float or None
            Cosines of the Legendre quadrature
        wgts : numpy.ndarray of float or None
            Weights of the Legendre quadrature
        awr : float
            Atomic weight ratio of the target
        kT : float
            Target temperature in eV
        freegas_cutoff : float
            Incoming energy in eV below which free-gas elastic scattering
            is used

        Returns
        -------
        2-tuple of list or None
            The incoming energies and the SparseScatter results (each in a
            one-item list, as :meth:`_linearize` returns them), or None if
            the C++ driver cannot evaluate the data

        """
        # The initial grid is the union of the intervals' end points
        Ein_grid = np.array([inp[0][0] for inp in inputs] +
                            [inputs[-1][0][-1]], dtype=np.float64)
        try:
            energy, data = run(
                table, Ein_grid, self.tolerance,
                self.minimum_relative_threshold, max(self.num_threads, 1),
                np.ascontiguousarray(self.group_edges, dtype=np.float64),
                fmt == 'legendre', order, mu_bins, mus_grid, wgts, awr, kT,
                freegas_cutoff, freegas_uses_cxs(), _FREEGAS_TOLERANCE)
        except (_core.DriverUnsupported, ValueError):
            # The Python driver handles it (and reports any error)
            return None
        results = np.empty(len(energy), dtype=object)
        for k in range(len(energy)):
            results[k] = SparseScatter(
                data[k], self.minimum_relative_threshold, fmt)
        return [energy], [results]

    def _core_settings(self, mu_bins, mus_grid, wgts, kT, freegas_cutoff,
                       chi=False):
        """Settings of the C++ section drivers.

        Parameters
        ----------
        mu_bins : numpy.ndarray of float or None
            Cosine bin boundaries for the histogram representation
        mus_grid : numpy.ndarray of float or None
            Cosines of the Legendre quadrature
        wgts : numpy.ndarray of float or None
            Weights of the Legendre quadrature
        kT : float
            Target temperature in eV
        freegas_cutoff : float
            Incoming energy in eV below which free-gas elastic scattering
            is used
        chi : bool, optional
            Whether the settings are for fission spectra, which integrate
            over all cosines

        Returns
        -------
        ndpp._core.Settings

        """
        if chi:
            legendre, order, mu_bins = False, 0, np.array([-1., 1.])
        else:
            legendre = self.scatter_format == 'legendre'
            order = self.order if legendre else 0
        return _core.Settings(
            np.ascontiguousarray(self.group_edges, dtype=np.float64),
            legendre, order, mu_bins, mus_grid, wgts,
            float(self.library.atomic_weight_ratio), kT, freegas_cutoff,
            freegas_uses_cxs(), _FREEGAS_TOLERANCE)

    @property
    def _use_core_sections(self):
        """Whether the C++ section drivers may be used (only with the
        adaptive linearizer, which they reproduce)."""
        return _evaluators._linearizer is _evaluators.ADAPTIVE_LINEARIZER

    def _linearize_python(self, inputs):
        """Run :func:`linearizer_wrapper` for each interval, in a process
        pool if :attr:`num_threads` is positive.

        Parameters
        ----------
        inputs : list of tuple
            Arguments of :func:`linearizer_wrapper` for each interval

        Returns
        -------
        list of numpy.ndarray of float
            Incoming energies of each interval
        list of numpy.ndarray of SparseScatter
            Results at those energies

        """
        grid = [None] * len(inputs)
        results = [None] * len(inputs)
        if self.num_threads < 1:
            for e, in_data in enumerate(inputs):
                grid[e], results[e] = linearizer_wrapper(in_data)
        else:
            p = _pool(self.num_threads)
            output = p.map(linearizer_wrapper, inputs)
            p.close()
            # output contains a 2-tuple for every parallelized bin;
            # the first entry in the tuple is the energy grid, and the second
            # is the results array
            for e in range(len(inputs)):
                grid[e] = output[e][0]
                results[e] = output[e][1]
        return grid, results

    def _compute_elastic(self, kT, strT):
        """Compute the pre-processed energy-angle data from the elastic
        scattering reaction of an IncidentNeutron dataset.

        Below :attr:`freegas_cutoff` times `kT` the free-gas kernel (with the
        constant cross section or Doppler-broadened cross section treatment
        set by :attr:`freegas_method`) is used; above it the target is
        treated as at rest.

        Parameters
        ----------
        kT : float
            Temperature of the target in eV
        strT : str
            Temperature string (e.g., '294K') used to index the library

        """

        # Get our reaction data
        awr = self.library.atomic_weight_ratio

        # Set the freegas cutoff in units of eV
        freegas_cutoff = self.freegas_cutoff * kT

        # Set the free-gas method to use
        set_freegas_method(self.freegas_method == 'cxs')

        # Pre-calculate our free-gas kernel weights if needed
        if self.scatter_format == 'legendre':
            mus_grid, wgts = initialize_quadrature(self.order)
        else:
            mus_grid, wgts = None, None

        # Create our mu_bins (which we do not need if doing Legendre)
        if self.scatter_format == 'legendre':
            mu_bins = None
        else:
            mu_bins = np.linspace(-1, 1, self.num_angle + 1, endpoint=True)

        # This method will generate the incoming energy grid according so that
        # the requested tolerance will be met. To use this we only need to
        # divide the solution space in to enough pieces that we can adequately
        # parallelize over it while also keeping in mind the desire to evenly
        # distribute the work.
        # For elastic scattering, this means making sure all threads are
        # working on chunks of the free gas portion since that is very time
        # intensive.
        Ein_low = self.group_edges[0]
        Ein_high = self.group_edges[-1]
        # Reduce the high Ein if we need to consider freegas scattering
        if freegas_cutoff > 0.:
            Ein_high = min(freegas_cutoff, self.group_edges[-1])
        Ein_grid = np.geomspace(Ein_low, Ein_high,
                                num=(_NUM_ENERGY_SUBDIV),
                                endpoint=False)

        # If Ein_high was set by the freegas cutoff, then we need to
        # also add in the bins for the non-freegas part
        if Ein_high == freegas_cutoff:
            Ein_low = Ein_high
            Ein_high = self.group_edges[-1]
            upper_grid = np.geomspace(Ein_low, Ein_high,
                                      num=(_NUM_ENERGY_SUBDIV + 1),
                                      endpoint=True)
        else:
            # Since the first geomspace call had endpoint=False, and we now
            # want that endpoint, lets add it in
            upper_grid = [self.group_edges[-1]]
        Ein_grid = np.concatenate((Ein_grid, upper_grid))

        # Now add in the critical points (Ein where Eout reaches a group
        # threshold); this will be done not considering the free-gas treatment
        crit_pts = []
        for Eout in self.group_edges[:-1]:
            crit_pts.append(Eout * (1. + awr)**2 / (awr * awr + 2. * awr + 1.))
            crit_pts.append(Eout * (1. + awr)**2 / (awr * awr - 2. * awr + 1.))
        crit_pts = np.sort(crit_pts)
        crit_pts = np.clip(crit_pts, self.group_edges[0], self.group_edges[-1])
        Ein_grid = np.union1d(Ein_grid, crit_pts)

        Ein_grid = np.unique(Ein_grid)

        # We want our lower Eout bound to be 0 for these integrations, so
        # lets momentarily switch the group structure to have a 0 value
        # at the bottom
        if self.group_edges[0] == _LOW_ENERGY:
            self.group_structure.group_edges[0] = 0.

        # Set up the arguments for our do_neutron_scatter routine
        # These have to be aggregated into a tuple to support our usage of
        # the multiprocessing pool
        func_args = (awr, self.library.reactions[2],
                     self.library.reactions[2].products[0], self, kT, mu_bins,
                     self.library.reactions[2].xs[strT], freegas_cutoff,
                     mus_grid, wgts)

        # Set the arguments for our linearize function, except dont yet include
        # the Ein grid points (the first argument), since that will be
        # dependent upon the thread's work
        linearize_args = (do_by_rxn, func_args, self.tolerance,
                          self.minimum_relative_threshold, self.scatter_format)

        inputs = [(Ein_grid[e: e + 2],) + linearize_args
                  for e in range(len(Ein_grid) - 1)]

        # The whole section in C++ where the data allows
        section = None
        table = reaction_table(self.library.reactions[2],
                               self.library.reactions[2].products[0],
                               self.library.reactions[2].xs[strT], awr) \
            if self._use_core_sections else None
        if table is not None:
            try:
                section = _core.process_elastic(
                    table, np.ascontiguousarray(Ein_grid, dtype=np.float64),
                    self.tolerance, self.minimum_relative_threshold,
                    max(self.num_threads, 1),
                    self._core_settings(mu_bins, mus_grid, wgts, kT,
                                        freegas_cutoff))
            except (_core.DriverUnsupported, ValueError):
                section = None

        # Otherwise run in serial or parallel Python mode
        if section is None:
            grid, results = self._linearize(inputs, func_args)

        # Reverse what we did to the group structure
        if self.group_edges[0] == 0.:
            self.group_structure.group_edges[0] = _LOW_ENERGY

        if section is not None:
            self.elastic_energy[strT] = section[0]
            self.elastic[strT] = SparseScatters(_sparse_scatters(section))
            return

        # Now lets combine our grids together
        Ein_grid = np.concatenate(grid)
        results = np.concatenate(results)

        # Remove the non-unique entries obtained since the linearizer
        # includes the endpoints of each bracketed region
        Ein_grid, unique_indices = np.unique(Ein_grid, return_index=True)
        self.elastic[strT] = results[unique_indices]

        # Normalize results to remove the cross section dependence and
        # any numerical errors
        for e in range(len(Ein_grid)):
            if self.scatter_format == 'legendre':
                divisor = np.sum(self.elastic[strT][e][:, 0])
            else:
                divisor = np.sum(self.elastic[strT][e][:, :])
            if divisor > 0.:
                self.elastic[strT][e] = self.elastic[strT][e] / divisor

        # Finally add a top point to use as interpolation
        Ein_grid = np.append(Ein_grid, Ein_grid[-1] + 1.e-1)
        self.elastic_energy[strT] = Ein_grid
        self.elastic[strT] = np.append(self.elastic[strT],
                                       [self.elastic[strT][-1]])
        self.elastic[strT] = SparseScatters(self.elastic[strT])

    def _process_inelastic_core(self, rxns, products, xs_funcs, thresholds,
                                mu_bins, mus_grid, wgts, kT):
        """Compute the inelastic section with the C++ driver
        (:func:`ndpp._core.process_inelastic`), which reproduces the Python
        loops of :meth:`_compute_inelastic`.

        Parameters
        ----------
        rxns : list of openmc.data.Reaction
            Inelastic reactions
        products : list of openmc.data.Product
            Outgoing neutron of each reaction
        xs_funcs : list of openmc.data.Tabulated1D
            Cross section of each reaction
        thresholds : list of float
            Threshold energy of each reaction in eV
        mu_bins : numpy.ndarray of float or None
            Cosine bin boundaries for the histogram representation
        mus_grid : numpy.ndarray of float or None
            Cosines of the Legendre quadrature
        wgts : numpy.ndarray of float or None
            Weights of the Legendre quadrature
        kT : float
            Target temperature in eV

        Returns
        -------
        bool
            Whether the section was computed (and stored)

        """
        if not self._use_core_sections:
            return False
        awr = self.library.atomic_weight_ratio
        tables = [reaction_table(rxn, products[r], xs_funcs[r], awr)
                  for r, rxn in enumerate(rxns)]
        if any(t is None for t in tables):
            return False

        # The initial grid of each (incoming group, reaction) pair
        job_group, job_reaction, grids = [], [], []
        for g in range(self.num_groups):
            for r in range(len(rxns)):
                if thresholds[r] > self.group_edges[g + 1]:
                    continue
                job_group.append(g)
                job_reaction.append(r)
                grids.append(np.geomspace(
                    max(thresholds[r], self.group_edges[g]),
                    self.group_edges[g + 1], num=_NUM_ENERGY_SUBDIV + 1,
                    endpoint=True))
        if not grids:
            return False
        offset = np.cumsum([0] + [len(x) for x in grids])
        try:
            nu, plain = _core.process_inelastic(
                tables, np.array(job_group, dtype=np.int64),
                np.array(job_reaction, dtype=np.int64),
                offset.astype(np.int64),
                np.ascontiguousarray(np.concatenate(grids), dtype=np.float64),
                self.tolerance, self.minimum_relative_threshold,
                max(self.num_threads, 1),
                self._core_settings(mu_bins, mus_grid, wgts, kT, 0.))
        except (_core.DriverUnsupported, ValueError):
            return False
        if len(nu[0]) == 0:
            return False

        self.inelastic_energy = nu[0]
        self.nu_inelastic = SparseScatters(_sparse_scatters(nu))
        self.inelastic = SparseScatters(_sparse_scatters(plain))
        return True

    def _compute_inelastic(self, kT, strT):
        """Compute the pre-processed energy-angle data from the inelastic
        scattering reactions of an IncidentNeutron dataset.

        Every non-elastic, non-fission reaction that emits neutrons (as listed
        in :data:`_INELASTIC_MTS`) is included, both with and without its
        neutron multiplicity, and the results are stored in :attr:`inelastic`,
        :attr:`nu_inelastic`, and :attr:`inelastic_energy`.

        Parameters
        ----------
        kT : float
            Temperature of the target in eV (unused, since inelastic data is
            temperature independent, but kept for a uniform interface)
        strT : str
            Temperature string (e.g., '294K') used to index the library

        """

        # store a short hand to the library itself and the atomic weight ratio
        awr = self.library.atomic_weight_ratio

        # Get the relevant reactions, their products, and their products'
        # distributions
        # We will also find the minimum threshold energy of these reactions
        Emin = self.group_edges[-1]
        rxns = []
        products = []
        xs_funcs = []
        thresholds = []
        for r in _INELASTIC_MTS.intersection(set(self.library.reactions)):
            rxn = self.library.reactions[r]
            include = False
            for p in rxn.products:
                if (p.particle == 'neutron' and p.emission_mode == 'prompt'
                        and rxn.xs[strT].x[0] < self.group_edges[-1]):

                    products.append(p)
                    include = True
                    continue
            if include:
                Emin = min(Emin, rxn.xs[strT].x[0])
                rxns.append(rxn)
                xs_funcs.append(rxn.xs[strT])
                thresholds.append(rxn.xs[strT].x[0])

        # If we found no inelastic data, dont waste time with the rest
        if not rxns:
            return

        # Pre-calculate our quadrature integration weights if needed
        if self.scatter_format == 'legendre':
            mus_grid, wgts = initialize_quadrature(self.order)
        else:
            mus_grid, wgts = None, None

        # Create our mu_bins (which we do not need if doing Legendre)
        if self.scatter_format == 'legendre':
            mu_bins = None
        else:
            mu_bins = np.linspace(-1, 1, self.num_angle + 1, endpoint=True)

        # The whole section in C++ where the data allows
        if self._process_inelastic_core(rxns, products, xs_funcs, thresholds,
                                        mu_bins, mus_grid, wgts, kT):
            return

        # Loop over incoming groups so we dont have too much memory storage
        # for each reaction at once before we combine the data
        for g in range(self.num_groups):
            # We will parse through each reaction one at a time. Doing so
            # allows us to get the variation in the reaction-wise distributions
            # themselves without having to individually evaluate the variation
            # in yields and xs
            # Once we have the distribution variations we will combine on to a
            # unionized inelastic energy grid
            rxn_results = [None] * len(rxns)
            rxn_plain = [None] * len(rxns)
            rxn_grids = [None] * len(rxns)
            above_threshold = False

            for r, rxn in enumerate(rxns):
                if thresholds[r] > self.group_edges[g + 1]:
                    # Then there is no reason to compute anything, move on
                    continue

                # Note that we actually were above the threshold
                above_threshold = True

                # Create the energy grid we will be evaluating for this case
                Ein_grid = np.geomspace(max(thresholds[r],
                                            self.group_edges[g]),
                                        self.group_edges[g + 1],
                                        num=_NUM_ENERGY_SUBDIV + 1,
                                        endpoint=True)

                # Set up the arguments for our processing routine
                # These have to be aggregated into a tuple to support the usage
                # of the multiprocessing pool
                func_args = (awr, rxn, products[r], self, kT, mu_bins,
                             xs_funcs[r], 0., mus_grid, wgts)

                # Set the arguments for our linearize function, except dont yet
                # include the Ein grid points (the first argument), since that
                # will be dependent upon the thread's given work
                linearize_args = (do_by_rxn, func_args, self.tolerance,
                                  self.minimum_relative_threshold,
                                  self.scatter_format)

                inputs = [(Ein_grid[e: e + 2],) + linearize_args
                          for e in range(len(Ein_grid) - 1)]

                # Run in C++ where the data allows, else in serial or parallel
                # Python mode
                grid, results = self._linearize(inputs, func_args)

                # Now lets combine our grids together
                rxn_grids[r] = np.concatenate(grid)
                rxn_results[r] = np.concatenate(results)

                # Retain only the unique end-points
                rxn_grids[r], unique_indices = np.unique(rxn_grids[r],
                                                         return_index=True)
                rxn_results[r] = rxn_results[r][unique_indices, ...]

                # The results include the neutron yield (multiplicity). The
                # plain scattering matrix weights each reaction by its cross
                # section only, as OpenMC's 'scatter' score does (one
                # outgoing neutron per event); the yield enters only the
                # nu-scatter matrix, as for the 'nu-scatter' score
                rxn_plain[r] = np.empty(len(rxn_grids[r]), dtype=object)
                for i, E in enumerate(rxn_grids[r]):
                    nu = products[r].yield_(E)
                    rxn_plain[r][i] = rxn_results[r][i] * \
                        (1. / nu if nu > 0. else 0.)

            # Now combine the data on to a unionized energy grid
            # The inelastic data can have many points and so we have to do this
            # in a memory conscious way.
            # So, we will attack the problem by thinning according to the
            # user's chosen tolerance as we go

            # Make sure we had any data above the threshold
            if not above_threshold:
                continue

            # Start with the energy grid
            Ein_grid = []
            for grid in rxn_grids:
                if grid is not None:
                    Ein_grid = np.union1d(Ein_grid, grid)

            new_Ein_grid = []
            nu_inelastic = []
            plain_inelastic = []

            # Now step through each point, compare with the neighbors and see
            # if it is necessary
            for e, Ein in enumerate(Ein_grid):
                combined = np.zeros((self.num_groups, self.num_angle))
                combined_plain = np.zeros_like(combined)
                for r in range(len(rxn_grids)):
                    # Include reactions above threshold whose grid covers Ein;
                    # the last point of each grid is included (excluding it
                    # zeroed the result at the top of the energy range)
                    grid_r = rxn_grids[r]
                    if grid_r is None or not \
                            (thresholds[r] < Ein <= grid_r[-1]):
                        continue
                    if len(grid_r) == 1:
                        combined += rxn_results[r][0].toarray()
                        combined_plain += rxn_plain[r][0].toarray()
                        continue

                    # Find the interval containing Ein and interpolate
                    i = min(max(np.searchsorted(grid_r, Ein) - 1, 0),
                            len(grid_r) - 2)
                    f = (Ein - grid_r[i]) / (grid_r[i + 1] - grid_r[i])
                    combined += ((1. - f) * rxn_results[r][i] +
                                 f * rxn_results[r][i + 1]).toarray()
                    combined_plain += ((1. - f) * rxn_plain[r][i] +
                                       f * rxn_plain[r][i + 1]).toarray()

                if len(nu_inelastic) >= 2:
                    # If we have enough points already, use our latest point
                    # and the point calculated (and kept) 2 times ago, and see
                    # if the point calculated (and kept) immediately prior to
                    # this is useful

                    # The middle point is needed if linear interpolation
                    # between its neighbors misses either matrix (with or
                    # without the yield) by more than the tolerance
                    f = (new_Ein_grid[-1] - new_Ein_grid[-2]) / \
                        (Ein - new_Ein_grid[-2])
                    needed = False
                    for kept, latest in ((nu_inelastic, combined),
                                         (plain_inelastic, combined_plain)):
                        middle = kept[-1].toarray()
                        interp = (1. - f) * kept[-2].toarray() + f * latest
                        # Zero entries are expected in sparse results, so
                        # ignore the resulting divisions by zero
                        with np.errstate(divide='ignore', invalid='ignore'):
                            error = np.abs(np.nan_to_num(
                                np.divide(interp - middle, middle)))
                        if not np.all(error < self.tolerance):
                            needed = True
                            break

                    if not needed:
                        del new_Ein_grid[-1]
                        del nu_inelastic[-1]
                        del plain_inelastic[-1]

                # Add the point we just calculated, unless this is the last
                # point in the set.
                # However, for the highest energy group, I do want that point
                if (e < len(Ein_grid) - 1) or (g == self.num_groups - 1):
                    new_Ein_grid.append(Ein)

                    # And add combined, and when we do it, lets save space by
                    # using a sparse representation
                    nu_inelastic.append(
                        SparseScatter(combined,
                                      self.minimum_relative_threshold,
                                      self.scatter_format))
                    plain_inelastic.append(
                        SparseScatter(combined_plain,
                                      self.minimum_relative_threshold,
                                      self.scatter_format))

            # And add to our growing list of energies and results
            if self.inelastic_energy is not None:
                self.inelastic_energy = np.append(self.inelastic_energy,
                                                  new_Ein_grid)
                self.nu_inelastic = np.append(self.nu_inelastic, nu_inelastic)
                plain = np.append(plain, plain_inelastic)
            else:
                # First time through, nothing to append to
                self.inelastic_energy = np.array(new_Ein_grid)
                self.nu_inelastic = np.array(nu_inelastic)
                plain = np.array(plain_inelastic)

        # Scale the plain (cross section weighted) matrix so that its total
        # is exactly the inelastic cross section, removing the small errors
        # of integration and interpolation
        inelastic_xs = get_inelastic_xs(self.inelastic_energy, rxns, xs_funcs)
        inelastic = np.zeros_like(plain)
        for e in range(len(self.inelastic_energy)):
            if self.scatter_format == 'legendre':
                norm = np.sum(plain[e].data[:, 0])
            else:
                norm = np.sum(plain[e].data[:, :])

            if norm > 0.:
                inelastic[e] = plain[e] / norm * inelastic_xs[e]
            else:
                inelastic[e] = plain[e]

        self.inelastic = inelastic

        # Finally, duplicate the top point to help with interpolation if Ein is
        # exactly equal in the Monte Carlo code to the top energy
        self.inelastic_energy = np.append(self.inelastic_energy,
                                          self.inelastic_energy[-1] + 1.e-1)
        self.nu_inelastic = np.append(self.nu_inelastic,
                                      [self.nu_inelastic[-1]])
        self.inelastic = np.append(self.inelastic, [self.inelastic[-1]])

        self.nu_inelastic = SparseScatters(self.nu_inelastic)
        self.inelastic = SparseScatters(self.inelastic)

    def _process_chi_core(self, rxns, xs_funcs, thresholds, n_delayed, kT,
                          strT):
        """Compute the fission spectra with the C++ driver
        (:func:`ndpp._core.process_chi`), which reproduces the Python loops
        of :meth:`_compute_chi`.

        Parameters
        ----------
        rxns : list of openmc.data.Reaction
            Fission reactions
        xs_funcs : list of openmc.data.Tabulated1D
            Cross section of each reaction
        thresholds : list of float
            Threshold energy of each reaction in eV
        n_delayed : int
            Number of delayed neutron precursor groups
        kT : float
            Target temperature in eV
        strT : str
            Temperature string (e.g., '294K') used to index the results

        Returns
        -------
        bool
            Whether the section was computed (and stored)

        """
        if not self._use_core_sections:
            return False
        awr = self.library.atomic_weight_ratio
        tables = [chi_table(rxn, awr, n_delayed) for rxn in rxns]
        if any(t is None for t in tables) or \
                any(type(x) is not openmc.data.Tabulated1D for x in xs_funcs):
            return False
        grids = [np.geomspace(max(thresholds[r], self.group_edges[0]),
                              self.group_edges[-1],
                              num=_NUM_ENERGY_SUBDIV + 1)
                 for r in range(len(rxns))]
        offset = np.cumsum([0] + [len(x) for x in grids])
        xs_grid = np.unique(np.clip(xs_funcs[0].x, self.group_edges[0],
                                    self.group_edges[-1]))
        try:
            section = _core.process_chi(
                tables, [tabulated1d(x) for x in xs_funcs],
                offset.astype(np.int64),
                np.ascontiguousarray(np.concatenate(grids), dtype=np.float64),
                np.ascontiguousarray(xs_grid, dtype=np.float64),
                self.tolerance, self.minimum_relative_threshold,
                max(self.num_threads, 1),
                self._core_settings(None, None, None, kT,
                                    self.freegas_cutoff, chi=True))
        except (_core.DriverUnsupported, ValueError):
            return False

        self.chi_energy[strT] = section[0]
        self.chi[strT] = SparseScatters(_sparse_scatters(section))
        self.num_delayed_groups = n_delayed
        return True

    def _compute_chi(self, kT, strT):
        """Compute the pre-processed fission spectral data from an
        IncidentNeutron dataset.

        The total, prompt, and each delayed-group fission spectrum are
        integrated over the outgoing groups and weighted by the corresponding
        neutron yields and fission cross sections; the results are stored in
        :attr:`chi` and :attr:`chi_energy`.

        Parameters
        ----------
        kT : float
            Temperature of the target in eV
        strT : str
            Temperature string (e.g., '294K') used to index the library

        """

        # Build the incoming energy grids.
        # We also will gather references to the per-rxn information we will
        # later need for processing.
        rxns = []
        xs_funcs = []
        thresholds = []

        n_delayed = 0
        fission_mts = _FISSION_MTS.intersection(self.library.reactions)
        for r in sorted(fission_mts):
            rxn = self.library.reactions[r]
            # Store the reaction and create new lists to traverse for the
            # products, distributions, and applicability indices
            rxns.append(rxn)
            xs_funcs.append(rxn.xs[strT])
            thresholds.append(rxn.xs[strT].x[0])

            # Count the delayed precursor groups. Every reaction with delayed
            # neutrons has the same groups, but not every fission reaction
            # has them (e.g., U-234's MT 18 has no neutron products, while
            # its partial reactions do), so use the largest count
            n_delayed = max(n_delayed, sum(
                1 for p in rxn.derived_products + rxn.products
                if p.particle == 'neutron' and p.emission_mode == 'delayed'))

        # If we found no fission data, dont waste time with the rest
        if not rxns:
            return

        # We will parse through each relevant reaction one at a time.
        # Doing so allows us to get the variation in the reaction-wise
        # distributions themselves without having to individually evaluate
        # their variation in yields and xs
        # Since we know the fission x/s are likely strongly varying (since
        # these reactions have been measured and evaluated heavily, unlike
        # inelastic scatter channels), we will put the data on to the x/s
        # grid, normalize the CDF to 1.0, and then make sure the grid
        # is thinned so we arent giving the downstream code way to much data.

        # The whole section in C++ where the data allows
        if self._process_chi_core(rxns, xs_funcs, thresholds, n_delayed, kT,
                                  strT):
            return

        rxn_results = [None] * len(rxns)
        rxn_grids = [None] * len(rxns)
        for r, rxn in enumerate(rxns):

            # Create the energy grid we will be evaluating for this case
            Ein_grid = np.geomspace(max(thresholds[r], self.group_edges[0]),
                                    self.group_edges[-1],
                                    num=_NUM_ENERGY_SUBDIV + 1)

            # Set up the arguments for our do_chi routine
            # These have to be aggregated into a tuple to support our usage of
            # the multiprocessing pool
            func_args = (self.library.atomic_weight_ratio, rxn, self, kT,
                         xs_funcs[r], n_delayed)

            # Set the arguments for our linearize function, except dont yet
            # include the Ein grid points (the first argument), since that will
            # be dependent upon the thread's work
            linearize_args = (do_chi, func_args, self.tolerance,
                              self.minimum_relative_threshold, 'histogram')

            inputs = [(Ein_grid[e: e + 2],) + linearize_args
                      for e in range(len(Ein_grid) - 1)]

            # Run in C++ where the data allows, else in serial or parallel
            # Python mode
            grid, results = self._linearize(inputs, func_args, chi=True)

            # Now lets combine our grids together
            rxn_grids[r] = np.concatenate(grid)
            rxn_results[r] = np.concatenate(results)

            # Retain only the unique end-points
            rxn_grids[r], unique_indices = np.unique(rxn_grids[r],
                                                     return_index=True)
            rxn_results[r] = rxn_results[r][unique_indices, ...]

        if len(rxns) > 1:
            # Then we have to combine the results on to a unionized grid
            # This unionized grid will be the union of the rxn_grids above
            # and the actual x/s grid in the range of interest

            # First lets get the x/s grid in the range of interest
            # We dont need to combine all x/s grids, since they are all the
            # same. We will also use the xs data from the first entry in rxns
            # and xs_funcs, since that will be the MT=18 channel
            xs_grid = np.unique(np.clip(xs_funcs[0].x, self.group_edges[0],
                                        self.group_edges[-1]))

            # Combine the reaction grids
            Ein_grid = reduce(np.union1d, rxn_grids)

            # Finally combine the reaction grid and xs grid
            Ein_grid = np.union1d(Ein_grid, xs_grid)

            results = []

            # Now interpolate the reaction distributions at each Ein on xs_grid
            # and combine in to a unionized grid
            for e, Ein in enumerate(Ein_grid):
                combined = np.zeros((self.num_groups, n_delayed + 2))
                for r in range(len(rxn_grids)):
                    if Ein > thresholds[r]:
                        # Find the corresponding point
                        if Ein <= rxn_grids[r][0]:
                            i = 0
                        elif Ein < rxn_grids[r][-2]:
                            i = np.searchsorted(rxn_grids[r], Ein) - 1
                        else:
                            i = len(rxn_grids[r]) - 2

                        # Get the interpolant
                        f = (Ein - rxn_grids[r][i]) / \
                            (rxn_grids[r][i + 1] - rxn_grids[r][i])

                        combined += xs_funcs[r](Ein) * \
                            ((1. - f) * rxn_results[r][i] +
                             f * rxn_results[r][i + 1]).toarray()
                results.append(SparseScatter(combined,
                                             self.minimum_relative_threshold,
                                             'histogram'))

        else:
            # If we only have the total fission channel, then we dont have to
            # worry about x/s interference and we can instead skip right to the
            # normalization step
            # Lets just put the data in to the same variables as the other
            # side of the if-branch
            Ein_grid = rxn_grids[0]
            results = rxn_results[0]

        # With chi data, we only care about the normalized secondary energy
        # data, so lets normalize
        for e in range(len(Ein_grid)):
            for tpd in range(2 + n_delayed):
                results[e].data[:, tpd] /= np.sum(results[e].data[:, tpd])

        # Add a top point to use as interpolation
        Ein_grid = np.append(Ein_grid, Ein_grid[-1] + 1.e-1)
        results = np.append(results, [results[-1]])

        # Finally store the incoming energy grid and chi values
        self.chi_energy[strT] = Ein_grid[:]
        self.chi[strT] = SparseScatters(results[:])
        self.num_delayed_groups = n_delayed

    def to_hdf5(self, file):
        """Export processed data to an HDF5 file.

        Parameters
        ----------
        file : h5py.File
            HDF5 File (a root Group) to write to

        """

        # Open file and write version
        g = file.create_group(self.name)
        g.attrs['fissionable'] = (self.fissionable)
        g.attrs['num_delayed_groups'] = self.num_delayed_groups
        ktg = g.create_group('kTs')
        for i, temperature in enumerate(self.temperatures):
            ktg.create_dataset(temperature, data=self.kTs[i])

        # Add temperature dependent data
        for T, energy in self.elastic_energy.items():
            g_out_bounds, flattened = _sparsify(energy, self.elastic[T])
            Tgroup = g.create_group(T)
            Tgroup.create_dataset('elastic_energy', data=energy)
            Tgroup.create_dataset('elastic', data=flattened)
            Tgroup.create_dataset("elastic_g_min", data=g_out_bounds[:, 0])
            Tgroup.create_dataset("elastic_g_max", data=g_out_bounds[:, 1])

        # Temperature independent data
        if self.inelastic_energy is not None:
            g_out_bounds, flattened = _sparsify(self.inelastic_energy,
                                                self.inelastic)
            g.create_dataset('inelastic_energy', data=self.inelastic_energy)
            g.create_dataset('inelastic', data=flattened)
            g.create_dataset("inelastic_g_min", data=g_out_bounds[:, 0])
            g.create_dataset("inelastic_g_max", data=g_out_bounds[:, 1])
            g_out_bounds, flattened = _sparsify(self.inelastic_energy,
                                                self.nu_inelastic)
            g.create_dataset('nu_inelastic', data=flattened)

        if self.chi_energy:
            for T, energy in self.chi_energy.items():
                Tgroup = g[T]
                Tgroup.create_dataset('chi_energy', data=energy)
                # Do prompt and total
                for i in range(2):
                    if i == 0:
                        label = 'total_'
                    if i == 1:
                        label = 'prompt_'
                    g_out_bounds, flattened = \
                        _sparsify_chi(energy, self.chi[T], i)
                    Tgroup.create_dataset(label + 'chi', data=flattened)
                    Tgroup.create_dataset(label + "_g_min",
                                          data=g_out_bounds[:, 0])
                    Tgroup.create_dataset(label + "_g_max",
                                          data=g_out_bounds[:, 1])

                # Do for delayed
                dgroup = Tgroup.create_group('delayed_chi')
                for c in range(self.num_delayed_groups):
                    g_out_bounds, flattened = \
                        _sparsify_chi(energy, self.chi[T], c + 2)
                    dgroup.create_dataset(str(c + 1), data=flattened)
                    dgroup.create_dataset(str(c + 1) + "_g_min",
                                          data=g_out_bounds[:, 0])
                    dgroup.create_dataset(str(c + 1) + "_g_max",
                                          data=g_out_bounds[:, 1])

    def from_hdf5(self, group):
        """Extract the data from an HDF5 file

        Parameters
        ----------
        group : h5py.Group
            HDF5 File (a root Group) to read from

        Returns
        -------
        openmc.data.Ndpp
            Pre-processed nuclear data (NDPP) object

        """

        # Read in the Library-specific data
        self.fissionable = bool(group.attrs['fissionable'])
        self.num_delayed_groups = group.attrs['num_delayed_groups']

        # Read temperature dependent self
        for T, Tgroup in group.items():
            if T.endswith('K'):
                self.elastic_energy[T] = Tgroup['elastic_energy'][()]
                elastic_flat = Tgroup['elastic'][()]
                elastic_g_min = Tgroup['elastic_g_min'][()] - 1
                elastic_g_max = Tgroup['elastic_g_max'][()] - 1

                # Have to "unsparsify" it
                self.elastic[T] = _unsparsify(elastic_g_min, elastic_g_max,
                                              elastic_flat,
                                              (self.num_groups,
                                               self.num_angle))

                # Get Chi
                if 'chi_energy' in Tgroup:
                    self.chi_energy[T] = Tgroup['chi_energy'][()]
                    total_flat = Tgroup['total_chi'][()]
                    total_g_min = Tgroup['total__g_min'][()] - 1
                    total_g_max = Tgroup['total__g_max'][()] - 1
                    prompt_flat = Tgroup['prompt_chi'][()]
                    prompt_g_min = Tgroup['prompt__g_min'][()] - 1
                    prompt_g_max = Tgroup['prompt__g_max'][()] - 1

                    dgroup = Tgroup['delayed_chi']
                    delay_flat_self = [None] * self.num_delayed_groups
                    delay_g_min_self = [None] * self.num_delayed_groups
                    delay_g_max_self = [None] * self.num_delayed_groups
                    for c in range(self.num_delayed_groups):
                        delay_flat = dgroup[str(c + 1)][()]
                        delay_g_min = dgroup[str(c + 1) + '_g_min'][()] - 1
                        delay_g_max = dgroup[str(c + 1) + '_g_max'][()] - 1
                        delay_flat_self[c] = delay_flat[:]
                        delay_g_min_self[c] = delay_g_min[:]
                        delay_g_max_self[c] = delay_g_max[:]

                    # Unsparsify the chi self
                    self.chi[T] = \
                        _unsparsify_chi(total_g_min, total_g_max, total_flat,
                                        prompt_g_min, prompt_g_max,
                                        prompt_flat, delay_g_min_self,
                                        delay_g_max_self, delay_flat_self,
                                        (self.num_groups,
                                         2 + self.num_delayed_groups))

        # Read temperature independent self
        if 'inelastic_energy' in group:
            self.inelastic_energy = group['inelastic_energy'][()]
            inelastic_flat = group['inelastic'][()]
            nu_inelastic_flat = group['nu_inelastic'][()]
            inelastic_g_min = group['inelastic_g_min'][()] - 1
            inelastic_g_max = group['inelastic_g_max'][()] - 1

            # Have to "unsparsify" it
            self.inelastic = _unsparsify(inelastic_g_min, inelastic_g_max,
                                         inelastic_flat,
                                         (self.num_groups, self.num_angle))
            self.nu_inelastic = _unsparsify(inelastic_g_min, inelastic_g_max,
                                            nu_inelastic_flat,
                                            (self.num_groups, self.num_angle))


def _sparse_scatters(section):
    """SparseScatter objects of the results of a C++ section driver.

    Parameters
    ----------
    section : tuple
        (energy, data, g_min, g_max) as the ndpp._core.process_* functions
        return them, with data indexed by [energy, group, order or bin]

    Returns
    -------
    numpy.ndarray of SparseScatter
        One matrix per energy, storing the groups g_min to g_max

    """
    _, data, g_min, g_max = section
    out = np.empty(len(data), dtype=object)
    for e in range(len(data)):
        sparse = SparseScatter()
        sparse.gout_min = int(g_min[e])
        sparse.gout_max = int(g_max[e])
        sparse.shape = data.shape[1:]
        sparse.data = data[e, sparse.gout_min: sparse.gout_max + 1, :]
        out[e] = sparse
    return out


def get_inelastic_xs(Eins, rxns, xs_func):
    """Sum the inelastic cross sections of several reactions.

    Parameters
    ----------
    Eins : numpy.ndarray
        Incoming energies in eV
    rxns : Iterable of openmc.data.Reaction
        Reactions to sum; only its length is used
    xs_func : Iterable of openmc.data.Function1D
        Cross section of each reaction in `rxns`

    Returns
    -------
    numpy.ndarray
        Summed cross section at each incoming energy, in barns. Reactions
        do not contribute at or below their threshold.

    """
    inelastic_xs = np.zeros_like(Eins)
    # Get the cross section for each reaction/product pair
    for r, rxn in enumerate(rxns):
        xs = xs_func[r]
        for e, Ein in enumerate(Eins):
            if Ein > xs.x[0]:
                inelastic_xs[e] += xs(Ein)

    return inelastic_xs


def initialize_quadrature(order):
    r"""Build the Lagrange-Gauss quadrature used to obtain Legendre moments.

    The angular distribution is evaluated at the :data:`_K_LAGRANGE` roots
    :math:`\mu_k` of :math:`P_K(\mu)`. Interpolating through those points
    with Lagrange polynomials :math:`f_k(\mu)` and integrating each moment
    with an :math:`N`-point Gauss-Legendre rule gives

    .. math::

        \int_{-1}^1 P_l(\mu) p(\mu) d\mu \approx \sum_k p(\mu_k)
        \sum_n w_n P_l(\mu_n) f_k(\mu_n) = \sum_k p(\mu_k) W_{k,l}

    where :math:`N = \lceil (K + L - 1) / 2 \rceil` is large enough to
    integrate the product of the interpolant and :math:`P_L` exactly.

    Parameters
    ----------
    order : int
        Maximum Legendre order, :math:`L`

    Returns
    -------
    mus_k : numpy.ndarray
        Cosines at which the distribution must be evaluated
    wgts : numpy.ndarray
        Weights :math:`W_{k,l}` with shape (:data:`_K_LAGRANGE`, order + 1)

    """
    # Set our lab-frame angles to calculate at and calculate the weights
    # of the quadrature integration
    # N is the quadrature integration order and K is the number of Lagrange
    # points

    # First find our K zeros
    # Set up the polynomial so we can find our poly.
    coeffs = [0] * (_K_LAGRANGE + 1)
    coeffs[-1] = 1
    mus_k = np.polynomial.legendre.legroots(coeffs)
    mus_k = np.ascontiguousarray(np.real(mus_k))

    # Now we need to find how many orders (N) we need to include in our
    # quadrature integration
    N = int(np.ceil((_K_LAGRANGE + order - 1) / 2))

    # With our N, find the quadrature points
    mus_n, wgts_n = np.polynomial.legendre.leggauss(N)
    mus_n = np.ascontiguousarray(mus_n)
    wgts_n = np.ascontiguousarray(wgts_n)

    # Now we have to find the values of \alpha_{k,n}, which is equal to
    # the lagrange interpolating function evaluated at the quadrature
    # points.
    # First define the interpolationg function
    def f_k(mu, k, mus_k):
        """Evaluate the k-th Lagrange basis polynomial at mu."""
        # mu is the value to to evaluate at
        # k is the order of the lagrange function
        # mus_k is a list of our interpolant points
        num = 1.
        denom = 1.
        for i in range(len(mus_k)):
            if i != k:
                num *= (mu - mus_k[i])
                denom *= (mus_k[k] - mus_k[i])
        return num / denom

    # Find \alpha_{k,n} all we need to do is evaluate f_k at mus_n
    alpha_kn = np.empty((_K_LAGRANGE, len(mus_n)), float)
    for k in range(_K_LAGRANGE):
        for n in range(N):
            alpha_kn[k, n] = f_k(mus_n[n], k, mus_k)

    # Find the weights to use for each scattering moment Legendre order
    # at every quadrature integration point
    wgts_ln = np.empty((order + 1, N), float)
    for l in range(order + 1):
        for n in range(N):
            wgts_ln[l, n] = wgts_n[n] * ss.eval_legendre(l, mus_n[n])

    # Finally, to save expense later, lets now calculate
    # wgts = \sum_{n} w_{l,n} * \alpha_{k, n}
    wgts = np.empty((_K_LAGRANGE, order + 1), float)
    for k in range(_K_LAGRANGE):
        for l in range(order + 1):
            wgts[k, l] = np.dot(wgts_ln[l, :], alpha_kn[k, :])

    return mus_k, wgts


def _sparsify(energy, data):
    """Flatten a list of sparse scattering matrices for writing to HDF5.

    Parameters
    ----------
    energy : Iterable of float
        Incoming energy grid; one matrix per point
    data : Iterable of ndpp.SparseScatter
        Scattering matrix at each incoming energy

    Returns
    -------
    g_out_bounds : numpy.ndarray of int
        1-based minimum and maximum non-zero outgoing group at each incoming
        energy, with shape (len(energy), 2); 0 means no non-zero data
    flattened : numpy.ndarray
        Concatenation of the non-zero rows of every matrix

    """
    g_out_bounds = np.zeros((len(energy), 2), dtype=int)
    flattened = []
    for ei in range(len(energy)):
        g_out_bounds[ei, :] = data[ei].gout_min, data[ei].gout_max
        flattened.extend(data[ei].data.flatten())

    # And finally, adjust g_out_bounds for 1-based group counting
    g_out_bounds[:, :] += 1

    return g_out_bounds, np.array(flattened)


def _unsparsify(g_min, g_max, flat_data, shape):
    """Rebuild sparse scattering matrices from their flattened HDF5 form.

    This is the inverse of :func:`_sparsify`, after the group bounds have been
    converted back to 0-based indices.

    Parameters
    ----------
    g_min, g_max : numpy.ndarray of int
        0-based minimum and maximum outgoing group at each incoming energy;
        -1 means the matrix is all zeros
    flat_data : numpy.ndarray
        Concatenated non-zero rows of every matrix
    shape : tuple of int
        Shape of the dense matrix, (num_groups, num_angle)

    Returns
    -------
    ndpp.SparseScatters
        Scattering matrix at each incoming energy

    """
    data = []
    orders = shape[-1]
    twod_data = flat_data.reshape((-1, orders))
    i = 0
    for ei in range(g_min.shape[0]):
        ein_data = np.zeros(shape)
        if g_min[ei] != -1:
            for gout in range(g_min[ei], g_max[ei] + 1):
                ein_data[gout, :] = twod_data[i, :]
                i += 1
        data.append(SparseScatter(ein_data))
    data = SparseScatters(data)
    return data


def _sparsify_chi(energy, data, index):
    """Flatten one component of the fission spectra for writing to HDF5.

    Parameters
    ----------
    energy : Iterable of float
        Incoming energy grid
    data : ndpp.SparseScatters
        Fission spectra at each incoming energy; column 0 is the total,
        column 1 the prompt, and columns 2 and up each delayed group
    index : int
        Column of `data` to flatten

    Returns
    -------
    g_out_bounds : numpy.ndarray of int
        1-based minimum and maximum non-zero outgoing group at each incoming
        energy, with shape (len(energy), 2); 0 means no non-zero data
    flattened : numpy.ndarray
        Entries g_min through g_max of column `index` of every matrix,
        concatenated; nothing is written for an incoming energy whose column
        is all zeros

    """
    g_out_bounds = np.zeros((len(energy), 2), dtype=int)
    flattened = []
    for ei in range(len(energy)):
        # Dense copy of this component's spectrum
        column = data[ei, :, index]

        # The bounds are those of this column, not of the whole sparse
        # matrix (whose stored rows span every component), so only the rows
        # between them are written; _unsparsify_chi reads exactly that many.
        nz = np.nonzero(column)[0]
        if len(nz) == 0:
            # All zeros: flag with -1 (0 once made 1-based) and write nothing
            g_out_bounds[ei, :] = -1
        else:
            g_out_bounds[ei, 0] = nz[0]
            g_out_bounds[ei, 1] = nz[-1]
            flattened.extend(column[nz[0]:nz[-1] + 1])

    # And finally, adjust g_out_bounds for 1-based group counting
    g_out_bounds[:, :] += 1

    return g_out_bounds, np.array(flattened)


def _unsparsify_chi(total_g_min, total_g_max, total_flat,
                    prompt_g_min, prompt_g_max, prompt_flat,
                    delay_g_min, delay_g_max, delay_flat, shape):
    """Rebuild fission spectra from their flattened HDF5 form.

    Parameters
    ----------
    total_g_min, total_g_max : numpy.ndarray of int
        0-based outgoing group bounds of the total spectrum
    total_flat : numpy.ndarray
        Flattened total spectrum
    prompt_g_min, prompt_g_max : numpy.ndarray of int
        0-based outgoing group bounds of the prompt spectrum
    prompt_flat : numpy.ndarray
        Flattened prompt spectrum
    delay_g_min, delay_g_max : list of numpy.ndarray of int
        0-based outgoing group bounds of each delayed group's spectrum; -1
        means no data at that incoming energy
    delay_flat : list of numpy.ndarray
        Flattened spectrum of each delayed group
    shape : tuple of int
        Shape of the dense matrix, (num_groups, 2 + num_delayed_groups)

    Returns
    -------
    ndpp.SparseScatters
        Fission spectra at each incoming energy

    """
    data = []

    # Initialize counters for the total, prompt, and delayed data
    t = 0
    p = 0
    d = [0] * len(delay_g_min)
    for ei in range(len(total_g_min)):
        ein_data = np.zeros(shape)

        # Include the total data; a minimum of -1 means nothing was written
        if total_g_min[ei] != -1:
            n = total_g_max[ei] - total_g_min[ei] + 1
            ein_data[total_g_min[ei]: total_g_max[ei] + 1, 0] = \
                total_flat[t: t + n]
            t += n

        # Include the prompt data
        if prompt_g_min[ei] != -1:
            n = prompt_g_max[ei] - prompt_g_min[ei] + 1
            ein_data[prompt_g_min[ei]: prompt_g_max[ei] + 1, 1] = \
                prompt_flat[p: p + n]
            p += n

        # Include the delayed data
        for dg in range(len(d)):
            gmin = delay_g_min[dg][ei]
            if gmin == -1:
                continue
            gmax = delay_g_max[dg][ei]
            ein_data[gmin: gmax + 1, 2 + dg] = \
                delay_flat[dg][d[dg]: d[dg] + gmax - gmin + 1]
            d[dg] += gmax - gmin + 1

        data.append(SparseScatter(ein_data))
    data = SparseScatters(data)
    return data
