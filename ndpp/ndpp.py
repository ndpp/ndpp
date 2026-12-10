"""Pre-processing of one nuclide or thermal scattering library.

The :class:`Ndpp` class takes a single :class:`openmc.data.IncidentNeutron`
or :class:`openmc.data.ThermalScattering` library and computes, on an
adaptively-refined incoming energy grid, the group-to-group scattering
matrices (as Legendre moments or angular histograms) and the fission energy
spectra (total, prompt, and per-delayed-group) needed to tally multi-group
cross sections with continuous-energy transport.

Python only gathers the data from :mod:`openmc.data` (see
:mod:`ndpp.tables`) and builds the initial incoming energy grids. Each
section (elastic, inelastic, fission spectra, thermal scattering) is then
computed by one call to the C++ core (:mod:`ndpp._core`), which refines the
grid until the results can be interpolated linearly to within the requested
tolerance, using OpenMP threads. Data that the C++ core cannot represent
raises :class:`ndpp.tables.UnsupportedDataError`.

"""

from collections.abc import MutableMapping
from contextlib import contextmanager
import os
from numbers import Integral, Real
import time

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
from .sparsescatter import *
from . import _core
from ._arrays import as_float64
from .tables import UnsupportedDataError, reaction_table, chi_table, \
    check_free_gas_angles, compiled_table, thermal_table, \
    _tabulated1d as tabulated1d
from .thermal import sab_elastic_parts, sab_elastic_energies, \
    sab_table_breakpoints


# Options for output scatter_formats for scattering angle distributions
_SCATTER_REPRESENTATION = ['legendre', 'histogram']

# Options for the treatment of continuous S(a,b) inelastic data between its
# tabulated incoming energies
_THERMAL_INTERPOLATION = ('nearest', 'linear')

# Maximum Legendre order of the scattering matrices
_MAX_LEGENDRE_ORDER = 10

# Maximum number of histogram bins of the scattering matrices (the C++ core
# carries at most this many moments or bins on the stack)
_MAX_HISTOGRAM_BINS = 32

# Relative tolerance of the free-gas kernel's adaptive integration
FREEGAS_TOLERANCE = 1.e-7

# Fission reaction channel number
_FISSION_MTS = set([18] + [mt for mt in SUM_RULES[18]])

# Inelastic scattering reaction channel numbers
_INELASTIC_MTS = set([mt for mt in SUM_RULES[3] if mt != 27] +
                     [mt for mt in SUM_RULES[4]])

# Elastic scattering reaction channel number
_ELASTIC_MT = 2

# Number of points per interval of the initial incoming energy grids
_NUM_ENERGY_SUBDIV = 32

# Low energy point to use to avoid division by zero (if 0 energy was used)
_LOW_ENERGY = 1.e-5

# Number of Lagrange interpolation points for kernel quadrature integration
_K_LAGRANGE = 20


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
        Either the Legendre expansion order (at most 10) or the number of
        histogram bins (at most 32).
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
    thermal_interpolation : {'nearest', 'linear'}, optional
        How continuous S(a,b) inelastic data is treated between its tabulated
        incoming energies. Each table is integrated once; 'nearest' uses the
        nearest table, as OpenMC samples this data, and 'linear' interpolates
        linearly between the bracketing tables. Defaults to 'nearest'.
    minimum_relative_threshold : float, optional
        The minimum threshold for which outgoing data will be included in the
        output files. Defaults to 1.E-6.
    library : openmc.data.IncidentNeutron or openmc.data.ThermalScattering, \
              optional
        Library to process directly; when given, `filepath` and `is_neutron`
        are not used to read data and `filepath` may be None.
    verbosity : int, optional
        Amount of progress output: 0 prints nothing, and 2 prints one line
        per processing step (one kind of data, with its reactions, at one
        temperature) with its wall time. Defaults to 1, which prints nothing
        here (an :class:`ndpp.NdppLibrary` prints one line per library).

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
    thermal_interpolation : {'nearest', 'linear'}
        How continuous S(a,b) inelastic data is treated between its tabulated
        incoming energies. Each table is integrated once; 'nearest' uses the
        nearest table, as OpenMC samples this data, and 'linear' interpolates
        linearly between the bracketing tables.
    minimum_relative_threshold : float
        The minimum threshold for which outgoing data will be included in the
        output files.
    verbosity : int
        Amount of progress output (0, 1 or 2).

    """

    def __init__(self, name, filepath, is_neutron, group_structure,
                 scatter_format, order, kTs=None, num_threads=None,
                 tolerance=0.001, freegas_cutoff=None,
                 minimum_relative_threshold=1.e-6, library=None,
                 thermal_interpolation='nearest', verbosity=1):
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
        self.thermal_interpolation = thermal_interpolation
        self.minimum_relative_threshold = minimum_relative_threshold
        self.verbosity = verbosity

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
    def thermal_interpolation(self):
        return self._thermal_interpolation

    @property
    def minimum_relative_threshold(self):
        return self._minimum_relative_threshold

    @property
    def verbosity(self):
        return self._verbosity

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
            cv.check_less_than('order', order, _MAX_LEGENDRE_ORDER,
                               equality=True)
        elif self.scatter_format == 'histogram':
            cv.check_greater_than('order', order, 0, equality=False)
            cv.check_less_than('order', order, _MAX_HISTOGRAM_BINS,
                               equality=True)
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

    @thermal_interpolation.setter
    def thermal_interpolation(self, thermal_interpolation):
        cv.check_value('thermal_interpolation', thermal_interpolation,
                       _THERMAL_INTERPOLATION)
        self._thermal_interpolation = thermal_interpolation

    @minimum_relative_threshold.setter
    def minimum_relative_threshold(self, minimum_relative_threshold):
        cv.check_type('minimum_relative_threshold',
                      minimum_relative_threshold, Real)
        cv.check_greater_than('minimum_relative_threshold',
                              minimum_relative_threshold, 0., equality=True)
        self._minimum_relative_threshold = minimum_relative_threshold

    @verbosity.setter
    def verbosity(self, verbosity):
        cv.check_type('verbosity', verbosity, Integral)
        cv.check_greater_than('verbosity', verbosity, 0, equality=True)
        self._verbosity = verbosity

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

    @contextmanager
    def _step(self, description):
        """Report one processing step (one kind of data at one temperature)
        and its wall time, if :attr:`verbosity` asks for it.

        The description is printed, and flushed so that it appears at once
        even when output is redirected to a file, before the step starts;
        the wall time is added to the same line when the step ends.

        Parameters
        ----------
        description : str
            What the step processes, e.g. 'Elastic scattering at 294K'

        """
        if self.verbosity < 2:
            yield
            return
        print(f'  {description} ...', end='', flush=True)
        start = time.perf_counter()
        try:
            yield
        except BaseException:
            # End the line so that the error starts on a line of its own
            print(' failed', flush=True)
            raise
        print(f' {time.perf_counter() - start:.1f} s', flush=True)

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
            self._compute_inelastic(kT, strT)

        # Calculate the scattering data
        with self._step(f'Elastic scattering (MT 2) at {strT}'):
            self._compute_elastic(kT, strT)

        # Process the fission spectra data
        if self.fissionable:
            self._compute_chi(kT, strT)

    def _compute_thermal(self, kT, strT):
        """Compute the pre-processed data for ThermalScattering data.

        The results are stored in :attr:`elastic` and :attr:`elastic_energy`,
        keyed by `strT`.

        Parameters
        ----------
        kT : float
            Temperature of the moderator in eV
        strT : str
            Temperature string (e.g., '294K') used to index the library

        """

        # Create our mu_bins (which we do not need if doing legendre)
        if self.scatter_format == 'legendre':
            mu_bins = None
        else:
            mu_bins = np.linspace(-1, 1, self.num_angle + 1, endpoint=True)

        with self._step(f'Thermal scattering at {strT}'):
            table, Ein_grid = self._thermal_table(kT, strT, mu_bins)
            section = self._run_section(
                _core.process_thermal, 'thermal scattering', table,
                as_float64(Ein_grid),
                self.tolerance, self.minimum_relative_threshold,
                max(self.num_threads, 1),
                self._core_settings(mu_bins, None, None, kT, 0.))
        self.elastic_energy[strT] = section[0]
        self.elastic[strT] = SparseScatters(_sparse_scatters(section))

    def _thermal_table(self, kT, strT, mu_bins):
        """The C++ table of the thermal scattering data at one temperature,
        and the initial incoming energy grid on which it is processed.

        Incoherent inelastic data is either discrete (equiprobable outgoing
        energies and cosines) or continuous (correlated energy-angle data,
        integrated once at each tabulated incoming energy). Elastic data may
        be coherent, incoherent, or both (see
        :func:`ndpp.thermal.sab_elastic_parts`).

        Parameters
        ----------
        kT : float
            Temperature of the moderator in eV
        strT : str
            Temperature string (e.g., '294K') used to index the library
        mu_bins : numpy.ndarray of float or None
            Cosine bin boundaries for the histogram representation

        Returns
        -------
        table : ndpp._core.ThermalTable
            The data
        Ein_grid : numpy.ndarray of float
            Initial incoming energy grid in eV

        """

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

        # The initial incoming energy grid: _NUM_ENERGY_SUBDIV points in each
        # interval between the ends of the tabulated data and the group
        # boundaries; the C++ driver refines it until the results can be
        # interpolated linearly to within the tolerance
        xs_range = [inelastic_xs.x[0], inelastic_xs.x[-1]]
        for xs, _ in elastic_parts:
            elastic_Ein = sab_elastic_energies(xs)
            if elastic_Ein is not None:
                xs_range.append(elastic_Ein[0])
                xs_range.append(elastic_Ein[-1])
        Ein_intervals = np.clip(xs_range, self.group_edges[0],
                                self.group_edges[-1])
        Ein_intervals = np.unique(np.append(Ein_intervals, self.group_edges))
        grids = [np.geomspace(lo, hi, num=_NUM_ENERGY_SUBDIV + 1,
                              endpoint=False)
                 for lo, hi in zip(Ein_intervals[:-1], Ein_intervals[1:])]
        Ein_grid = np.concatenate(grids + [[Ein_intervals[-1]]])

        if isinstance(inelastic_dist,
                      openmc.data.IncoherentInelasticAEDiscrete):
            mu_data = np.asarray(inelastic_dist.mu_out)
            Eout_data = np.asarray(inelastic_dist.energy_out)

            # Weights of each outgoing energy and cosine, as OpenMC samples
            # them: with skewed data, the first and last two outgoing
            # energies are less likely
            wgt = np.ones(mu_data.shape[1])
            if inelastic_dist.skewed:
                wgt[0] = 0.1
                wgt[1] = 0.4
                wgt[-2] = 0.4
                wgt[-1] = 0.1
                wgt /= (np.sum(wgt) * mu_data.shape[2])
            else:
                wgt /= (mu_data.shape[1] * mu_data.shape[2])
            thermal_args = (Eout_data, mu_data, wgt)
            continuous = False
        else:
            # Continuous (correlated) representation: each tabulated incoming
            # energy is integrated once, as IncidentNeutron data is; other
            # incoming energies use those results
            energy = np.asarray(inelastic_dist.energy, dtype=float)
            tables = self._sab_tables(inelastic_dist, energy, kT, mu_bins)
            nearest = (self.thermal_interpolation == 'nearest')
            thermal_args = (energy, tables, nearest)
            continuous = True

            # The incoming energy grid must hold the kinks or jumps between
            # tables
            breaks = sab_table_breakpoints(energy, nearest)
            breaks = breaks[(breaks > Ein_grid[0]) & (breaks < Ein_grid[-1])]
            Ein_grid = np.unique(np.concatenate((Ein_grid, breaks)))

        table = thermal_table(inelastic_xs, thermal_args, continuous,
                              elastic_parts, lib.energy_max)
        return table, Ein_grid

    def _sab_tables(self, dist, energy, kT, mu_bins):
        """Integrate continuous S(a,b) inelastic data at each tabulated
        incoming energy (:func:`ndpp._core.integrate_tables`).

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

        Returns
        -------
        numpy.ndarray of float
            Normalized results at each energy, indexed by [table, outgoing
            group, order or angular bin]

        """
        table = compiled_table(dist)
        fmt = self.scatter_format
        order = self.order if fmt == 'legendre' else 0
        return self._run_section(
            _core.integrate_tables, 'thermal inelastic scattering', table,
            as_float64(energy), False, 0.,
            max(self.num_threads, 1),
            as_float64(self.group_edges),
            fmt == 'legendre', order, mu_bins, None, None,
            self.library.atomic_weight_ratio, kT, 0., FREEGAS_TOLERANCE)

    def _run_section(self, run, what, *args):
        """Run a C++ section driver, naming the library and the section in
        the error if the C++ core cannot evaluate the data.

        Parameters
        ----------
        run : callable
            The ``ndpp._core`` function
        what : str
            Description of the section, for the error message
        *args
            Arguments of `run`

        Returns
        -------
        object
            What `run` returns

        """
        try:
            return run(*args)
        except _core.DriverUnsupported as e:
            raise UnsupportedDataError(
                f'{self.name}: {what} data cannot be processed ({e})') from e
        except ArithmeticError as e:
            raise ArithmeticError(
                f'{self.name}: {what}: {e}') from e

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
            as_float64(self.group_edges),
            legendre, order, mu_bins, mus_grid, wgts,
            float(self.library.atomic_weight_ratio), kT, freegas_cutoff,
            FREEGAS_TOLERANCE)

    def _compute_elastic(self, kT, strT):
        """Compute the pre-processed energy-angle data from the elastic
        scattering reaction of an IncidentNeutron dataset.

        Below :attr:`freegas_cutoff` times `kT` the free-gas kernel is used
        (with a constant cross section; see :mod:`ndpp.freegas_sab`); above
        it the target is treated as at rest.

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

        # Pre-calculate our quadrature weights if needed
        if self.scatter_format == 'legendre':
            mus_grid, wgts = initialize_quadrature(self.order)
        else:
            mus_grid, wgts = None, None

        # Create our mu_bins (which we do not need if doing Legendre)
        if self.scatter_format == 'legendre':
            mu_bins = None
        else:
            mu_bins = np.linspace(-1, 1, self.num_angle + 1, endpoint=True)

        # The initial incoming energy grid, which the C++ driver refines until
        # the results can be interpolated linearly to within the tolerance:
        # _NUM_ENERGY_SUBDIV points below the free-gas cutoff and as many
        # above it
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
        try:
            rxn = self.library.reactions[_ELASTIC_MT]
            if freegas_cutoff > 0.:
                check_free_gas_angles(rxn.products[0])
            table = reaction_table(rxn, rxn.products[0], rxn.xs[strT], awr)
            section = self._run_section(
                _core.process_elastic, 'elastic scattering', table,
                as_float64(Ein_grid),
                self.tolerance, self.minimum_relative_threshold,
                max(self.num_threads, 1),
                self._core_settings(mu_bins, mus_grid, wgts, kT,
                                    freegas_cutoff))
        finally:
            # Reverse what we did to the group structure
            if self.group_edges[0] == 0.:
                self.group_structure.group_edges[0] = _LOW_ENERGY

        self.elastic_energy[strT] = section[0]
        self.elastic[strT] = SparseScatters(_sparse_scatters(section))

    def _compute_inelastic(self, kT, strT):
        """Compute the pre-processed energy-angle data from the inelastic
        scattering reactions of an IncidentNeutron dataset.

        Every non-elastic, non-fission reaction that emits neutrons (as listed
        in :data:`_INELASTIC_MTS`) is included, both with and without its
        neutron multiplicity, and the results are stored in :attr:`inelastic`,
        :attr:`nu_inelastic`, and :attr:`inelastic_energy`. Each pair of an
        incoming group and a reaction is tabulated on its own adaptive grid;
        the reactions of a group are then combined on the union of their
        grids and thinned to the tolerance
        (:func:`ndpp._core.process_inelastic`).
        The plain matrix weights each reaction by its cross section only, as
        OpenMC's 'scatter' score does; the multiplicity enters only the
        nu-scatter matrix.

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

        # Get the relevant reactions, their outgoing neutrons, and their
        # threshold energies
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

        tables = [reaction_table(rxn, products[r], xs_funcs[r], awr)
                  for r, rxn in enumerate(rxns)]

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
            return
        offset = np.cumsum([0] + [len(x) for x in grids])
        # The reactions are evaluated together, in parallel, and combined, so
        # the step names them all
        mts = _mt_list(rxn.mt for rxn in rxns)
        with self._step(f'Inelastic scattering ({mts})'):
            nu, plain = self._run_section(
                _core.process_inelastic, 'inelastic scattering', tables,
                np.array(job_group, dtype=np.int64),
                np.array(job_reaction, dtype=np.int64),
                offset.astype(np.int64), as_float64(np.concatenate(grids)),
                self.tolerance, self.minimum_relative_threshold,
                max(self.num_threads, 1),
                self._core_settings(mu_bins, mus_grid, wgts, kT, 0.))
        if len(nu[0]) == 0:
            return

        self.inelastic_energy = nu[0]
        self.nu_inelastic = SparseScatters(_sparse_scatters(nu))
        self.inelastic = SparseScatters(_sparse_scatters(plain))

    def _compute_chi(self, kT, strT):
        """Compute the pre-processed fission spectral data from an
        IncidentNeutron dataset.

        The total, prompt, and each delayed-group fission spectrum are
        integrated over the outgoing groups and weighted by the corresponding
        neutron yields and fission cross sections; the results are stored in
        :attr:`chi` and :attr:`chi_energy`. With partial fission reactions,
        the spectra of each are combined, weighted by their cross sections,
        on the union of their grids and the fission cross section grid
        (:func:`ndpp._core.process_chi`).

        Parameters
        ----------
        kT : float
            Temperature of the target in eV
        strT : str
            Temperature string (e.g., '294K') used to index the library

        """

        rxns = []
        xs_funcs = []
        thresholds = []

        n_delayed = 0
        fission_mts = _FISSION_MTS.intersection(self.library.reactions)
        for r in sorted(fission_mts):
            rxn = self.library.reactions[r]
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

        awr = self.library.atomic_weight_ratio
        tables = [chi_table(rxn, awr, n_delayed) for rxn in rxns]
        for x in xs_funcs:
            if type(x) is not openmc.data.Tabulated1D:
                raise UnsupportedDataError(
                    f'{self.name}: fission cross sections of type '
                    f'{type(x).__name__}')
        grids = [np.geomspace(max(thresholds[r], self.group_edges[0]),
                              self.group_edges[-1],
                              num=_NUM_ENERGY_SUBDIV + 1)
                 for r in range(len(rxns))]
        offset = np.cumsum([0] + [len(x) for x in grids])
        # The cross section grid (that of the first reaction, MT 18 or the
        # first partial fission reaction; all are the same)
        xs_grid = np.unique(np.clip(xs_funcs[0].x, self.group_edges[0],
                                    self.group_edges[-1]))
        mts = _mt_list(rxn.mt for rxn in rxns)
        with self._step(f'Fission spectra ({mts}) at {strT}'):
            section = self._run_section(
                _core.process_chi, 'fission spectrum', tables,
                [tabulated1d(x) for x in xs_funcs], offset.astype(np.int64),
                as_float64(np.concatenate(grids)),
                as_float64(xs_grid),
                self.tolerance, self.minimum_relative_threshold,
                max(self.num_threads, 1),
                self._core_settings(None, None, None, kT,
                                    self.freegas_cutoff, chi=True))

        self.chi_energy[strT] = section[0]
        self.chi[strT] = SparseScatters(_sparse_scatters(section))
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
            # nu_inelastic can have non-zero groups of its own, so it has
            # its own bounds
            g_out_bounds, flattened = _sparsify(self.inelastic_energy,
                                                self.nu_inelastic)
            g.create_dataset('nu_inelastic', data=flattened)
            g.create_dataset("nu_inelastic_g_min", data=g_out_bounds[:, 0])
            g.create_dataset("nu_inelastic_g_max", data=g_out_bounds[:, 1])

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
                    Tgroup.create_dataset(label + 'chi_g_min',
                                          data=g_out_bounds[:, 0])
                    Tgroup.create_dataset(label + 'chi_g_max',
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
                    # Files written before the bounds were named
                    # '<x>_chi_g_min' used '<x>__g_min'
                    sep = '_chi_' if 'total_chi_g_min' in Tgroup else '__'
                    total_flat = Tgroup['total_chi'][()]
                    total_g_min = Tgroup[f'total{sep}g_min'][()] - 1
                    total_g_max = Tgroup[f'total{sep}g_max'][()] - 1
                    prompt_flat = Tgroup['prompt_chi'][()]
                    prompt_g_min = Tgroup[f'prompt{sep}g_min'][()] - 1
                    prompt_g_max = Tgroup[f'prompt{sep}g_max'][()] - 1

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
            # Files written before nu_inelastic had bounds of its own used
            # the inelastic ones (which _unsparsify rejects if they do not
            # fit)
            if 'nu_inelastic_g_min' in group:
                nu_g_min = group['nu_inelastic_g_min'][()] - 1
                nu_g_max = group['nu_inelastic_g_max'][()] - 1
            else:
                nu_g_min, nu_g_max = inelastic_g_min, inelastic_g_max
            self.nu_inelastic = _unsparsify(nu_g_min, nu_g_max,
                                            nu_inelastic_flat,
                                            (self.num_groups, self.num_angle))


def _mt_list(mts):
    """Compact description of a set of reaction MT numbers, for progress
    output, e.g. 'MT 16, 17, 51-91'.

    Parameters
    ----------
    mts : Iterable of int
        MT numbers

    Returns
    -------
    str
        The sorted MT numbers, with runs of consecutive numbers written as
        ranges

    """
    mts = sorted(set(mts))
    parts = []
    i = 0
    while i < len(mts):
        # Extend j to the end of the run of consecutive numbers starting at i
        j = i
        while j + 1 < len(mts) and mts[j + 1] == mts[j] + 1:
            j += 1
        if j > i:
            parts.append(f'{mts[i]}-{mts[j]}')
        else:
            parts.append(str(mts[i]))
        i = j + 1
    return 'MT ' + ', '.join(parts)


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

    Raises
    ------
    ValueError
        If the group bounds do not account for exactly the rows of
        flat_data

    """
    data = []
    orders = shape[-1]
    twod_data = flat_data.reshape((-1, orders))
    i = 0
    for ei in range(g_min.shape[0]):
        ein_data = np.zeros(shape)
        if g_min[ei] != -1:
            for gout in range(g_min[ei], g_max[ei] + 1):
                if i >= twod_data.shape[0]:
                    raise ValueError('Group bounds exceed the stored data')
                ein_data[gout, :] = twod_data[i, :]
                i += 1
        data.append(SparseScatter(ein_data))
    if i != twod_data.shape[0]:
        raise ValueError(f'Group bounds use {i} of the {twod_data.shape[0]} '
                         'stored rows')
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
