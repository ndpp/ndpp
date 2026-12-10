"""Collections of pre-processed nuclides written to one NDPP library file.

An :class:`NdppLibrary` resolves library names through an OpenMC
``cross_sections.xml`` file, creates an :class:`ndpp.Ndpp` for each one with
common processing options, and reads and writes the resulting HDF5 library.

"""

from collections.abc import Mapping
from numbers import Integral, Real
import os
import time

import numpy as np
import h5py

from openmc.data import K_BOLTZMANN, IncidentNeutron, ThermalScattering, \
    DataLibrary
from openmc.mgxs import EnergyGroups
import openmc.checkvalue as cv
from . import NDPP_VERSION, NDPP_FILETYPE
from .ndpp import Ndpp, _SCATTER_REPRESENTATION, _THERMAL_INTERPOLATION


# Processing options that may differ from library to library
_LIBRARY_OPTIONS = ('kTs', 'tolerance', 'minimum_relative_threshold',
                    'freegas_cutoff', 'thermal_interpolation')


class NdppLibrary(object):
    """Pre-processed nuclear data file used for improved tallying efficiency
    in an OpenMC simulation.

    Parameters
    ----------
    names : List of str
        Library names to process for this NDPP Library; the names must
        correspond to those in the provided cross_sections file
    cross_sections_xml : str
        Path to the cross_sections.xml file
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
        Subset of temperatures (in eV) to process from the continuous-energy
        data.  Defaults to processing all temperatures in the data library
    num_threads : int, optional
        Number of threads to use for the parallel calculation. Defaults to all
        CPU threads available.
    tolerance : float, optional
        Interpolation tolerance to apply to the incoming energy grid
        constructed by this class. Defaults to 0.001, which is equivalent to a
        0.1% error.
    freegas_cutoff : float, optional
        Multiplier of temperature (kT) in which the free-gas kernel is applied;
        defaults to 400 unless the `library` is for H-1, then a large value is
        used so all energies are treated with this method.
    minimum_relative_threshold : float, optional
        The minimum threshold for which outgoing data will be included in the
        output files. Defaults to 1.E-6.
    thermal_interpolation : {'nearest', 'linear'}, optional
        How continuous S(a,b) inelastic data is treated between its tabulated
        incoming energies (see :class:`ndpp.Ndpp`). Defaults to 'nearest'.
    library_options : dict of str to dict, optional
        Per-library processing options that replace the library-wide ones,
        keyed by library name. Each value maps any of 'kTs', 'tolerance',
        'minimum_relative_threshold', 'freegas_cutoff' and
        'thermal_interpolation' to the value used for that library only.
    verbosity : int, optional
        Amount of progress output: 0 prints nothing, 1 one line per library,
        and 2 also one line per processed reaction section. Defaults to 1.
    input_record : str, optional
        Text that records how this library was requested (the NDPP input
        file, resolved); it is written as the 'input' attribute of every
        library group this object writes. Defaults to None (not written).

    Attributes
    ----------
    names : List of str
        The names of all the data libraries contained within this NDPP Library
    filepaths : List of str
        Paths to each dataset's hdf5 file
    cross_sections_xml : str
        Path to the cross_sections.xml file
    group_structure : openmc.mgxs.EnergyGroups
        Energy group structure for energy condensation
    scatter_format : {'legendre' or 'histogram'}
        Mathematical scatter_format of the scattering matrices: either a
        Legendre expansion of the order defined in the order parameter, or
        a histogram scatter_format with a number of bins defined by the order
        parameter.
    order : int
        Either the Legendre expansion order or the number of histogram bins.
    kTs : Iterable of float
        Subset of temperatures (in eV) to process from the continuous-energy
        data.
    num_threads : int
        Number of threads to use for the parallel calculation.
    tolerance : float
        Interpolation tolerance to apply to the incoming energy grid
        constructed by this class.
    freegas_cutoff : float
        Multiplier of temperature (kT) in which the free-gas kernel is applied
    minimum_relative_threshold : float
        The minimum threshold for which outgoing data will be included in the
        output files.
    thermal_interpolation : {'nearest', 'linear'}
        How continuous S(a,b) inelastic data is treated between its tabulated
        incoming energies.
    library_options : dict of str to dict
        Per-library processing options, keyed by library name.
    verbosity : int
        Amount of progress output (0, 1 or 2).
    input_record : str or None
        Text written as the 'input' attribute of every library group.
    ndpps: list of ndpp.Ndpp
        Pre-processed data relating to the datasets within `libraries`. The
        nuclear data of each library is read when this attribute is first
        accessed; :meth:`process_and_write` instead reads one library at a
        time, so that only one is in memory when `keep_in_memory` is False.

    """

    def __init__(self, names, cross_sections_xml, group_structure,
                 scatter_format, order, kTs=None, num_threads=None,
                 tolerance=0.001, freegas_cutoff=None,
                 minimum_relative_threshold=1.e-6,
                 thermal_interpolation='nearest', library_options=None,
                 verbosity=1, input_record=None):
        self.cross_sections_xml = cross_sections_xml
        library = DataLibrary.from_xml(cross_sections_xml)
        filepaths = []
        are_neutron = []

        for name in names:
            # A name is looked up among the neutron libraries first, then
            # the thermal scattering ones
            item = library.get_by_material(name, 'neutron') or \
                library.get_by_material(name, 'thermal')
            if item is not None:
                # Then we found it
                filepaths.append(item['path'])
                if item['type'] == 'neutron':
                    are_neutron.append(True)
                else:
                    are_neutron.append(False)
            else:
                raise ValueError(name + " is not present in " +
                                 cross_sections_xml)

        self.names = names
        self.filepaths = filepaths
        self.are_neutron = are_neutron
        self.group_structure = group_structure
        self.scatter_format = scatter_format
        self.order = order
        self.kTs = kTs
        self.num_threads = num_threads
        self.tolerance = tolerance
        self.freegas_cutoff = freegas_cutoff
        self.minimum_relative_threshold = minimum_relative_threshold
        self.thermal_interpolation = thermal_interpolation
        self.library_options = {} if library_options is None else \
            library_options
        self.verbosity = verbosity
        self.input_record = input_record

        # The Ndpp objects (and with them the nuclear data) are created on
        # first use, so that a large library list is never all in memory
        self._ndpps = [None] * len(self.names)

    def _make_ndpp(self, index):
        """Create the Ndpp object of one library, reading its data.

        Parameters
        ----------
        index : int
            Index of the library in :attr:`names`

        Returns
        -------
        ndpp.Ndpp
            Pre-processor of that library, with the library-wide options
            replaced by any in :attr:`library_options`

        """
        name = self.names[index]
        options = {'kTs': self.kTs, 'tolerance': self.tolerance,
                   'freegas_cutoff': self.freegas_cutoff,
                   'minimum_relative_threshold':
                       self.minimum_relative_threshold,
                   'thermal_interpolation': self.thermal_interpolation}
        options.update(self.library_options.get(name, {}))
        return Ndpp(name, self.filepaths[index], self.are_neutron[index],
                    self.group_structure, self.scatter_format, self.order,
                    num_threads=self.num_threads, verbosity=self.verbosity,
                    **options)

    @property
    def ndpps(self):
        for i, ndpp in enumerate(self._ndpps):
            if ndpp is None:
                self._ndpps[i] = self._make_ndpp(i)
        return self._ndpps

    @ndpps.setter
    def ndpps(self, ndpps):
        cv.check_iterable_type('ndpps', ndpps, Ndpp)
        self._ndpps = list(ndpps)

    @property
    def cross_sections_xml(self):
        return self._cross_sections_xml

    @property
    def names(self):
        return self._names

    @property
    def filepaths(self):
        return self._filepaths

    @property
    def are_neutron(self):
        return self._are_neutron

    @property
    def libraries(self):
        return self._libraries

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
    def minimum_relative_threshold(self):
        return self._minimum_relative_threshold

    @property
    def thermal_interpolation(self):
        return self._thermal_interpolation

    @property
    def library_options(self):
        return self._library_options

    @property
    def verbosity(self):
        return self._verbosity

    @property
    def input_record(self):
        return self._input_record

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
        if self.kTs is None:
            return None
        return ["{}K".format(int(round(kT / K_BOLTZMANN))) for kT in self.kTs]

    @cross_sections_xml.setter
    def cross_sections_xml(self, cross_sections_xml):
        cv.check_type('cross_sections_xml', cross_sections_xml, str)
        self._cross_sections_xml = cross_sections_xml

    @names.setter
    def names(self, names):
        cv.check_iterable_type('names', names, str)
        self._names = names

    @filepaths.setter
    def filepaths(self, filepaths):
        cv.check_iterable_type('filepaths', filepaths, str)
        self._filepaths = filepaths

    @are_neutron.setter
    def are_neutron(self, are_neutron):
        cv.check_iterable_type('are_neutron', are_neutron, bool)
        self._are_neutron = are_neutron

    @libraries.setter
    def libraries(self, libraries):
        cv.check_iterable_type('libraries', libraries,
                               (IncidentNeutron, ThermalScattering))
        self._libraries = libraries

    @group_structure.setter
    def group_structure(self, group_structure):
        cv.check_type('group_structure', group_structure, EnergyGroups)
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
        # Each Ndpp checks that its own library has these temperatures
        if kTs is not None:
            cv.check_iterable_type('kTs', kTs, Real)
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
        if freegas_cutoff is not None:
            cv.check_type('freegas_cutoff', freegas_cutoff, Real)
            cv.check_greater_than('freegas_cutoff', freegas_cutoff, 0.,
                                  equality=True)
        self._freegas_cutoff = freegas_cutoff

    @minimum_relative_threshold.setter
    def minimum_relative_threshold(self, minimum_relative_threshold):
        cv.check_type('minimum_relative_threshold',
                      minimum_relative_threshold, Real)
        cv.check_greater_than('minimum_relative_threshold',
                              minimum_relative_threshold, 0., equality=True)
        self._minimum_relative_threshold = minimum_relative_threshold

    @thermal_interpolation.setter
    def thermal_interpolation(self, thermal_interpolation):
        cv.check_value('thermal_interpolation', thermal_interpolation,
                       _THERMAL_INTERPOLATION)
        self._thermal_interpolation = thermal_interpolation

    @library_options.setter
    def library_options(self, library_options):
        cv.check_type('library_options', library_options, Mapping)
        for name, options in library_options.items():
            cv.check_value('library name in library_options', name,
                           self.names)
            cv.check_type('options of ' + name, options, Mapping)
            for key in options:
                cv.check_value('option of ' + name, key, _LIBRARY_OPTIONS)
        self._library_options = dict(library_options)

    @verbosity.setter
    def verbosity(self, verbosity):
        cv.check_type('verbosity', verbosity, Integral)
        cv.check_greater_than('verbosity', verbosity, 0, equality=True)
        self._verbosity = verbosity

    @input_record.setter
    def input_record(self, input_record):
        cv.check_type('input_record', input_record, (str, type(None)))
        self._input_record = input_record

    def get_by_name(self, name):
        """Access the NDPP objects by name

        Parameters
        ----------
        name : str
            Name of ndpp.Ndpp object to obtain

        Returns
        -------
        result : ndpp.Ndpp or None
            Provides the matching NDPP object or None, if not found

        """
        cv.check_type("name", name, str)
        result = None
        for ndpp in self.ndpps:
            if name == ndpp.name:
                result = ndpp
        return result

    def process_and_write(self, path='ndpp_lib.h5', mode='a',
                          keep_in_memory=True):
        """Create an hdf5 file that can be used for a simulation by first
        computing and then writing the isotopic data.

        Parameters
        ----------
        path : str
            Path to write HDF5 file to; defaults to 'ndpp_lib.h5'
        mode : {'w', 'w-', 'x', 'a'}
            Mode that is used to open the HDF5 file.
            This is the second argument to the :class:`h5py.File` constructor.
        keep_in_memory : bool, optional
            Whether or not to keep each Ndpp object in memory after it has
            been written to disk; set to False to reduce memory use. Defaults
            to True.

        """

        with _open_for_writing(self, path, mode) as f:
            for i, name in enumerate(self.names):
                if mode == 'a' and name in f:
                    self._report("Bypassing " + name + " (already in " +
                                 path + ")")
                    continue
                self._report("Evaluating " + name)
                start = time.perf_counter()
                ndpp = self._ndpps[i]
                if ndpp is None:
                    ndpp = self._make_ndpp(i)
                ndpp.process()
                self._write(f, ndpp)
                self._report(f"  {name} written "
                             f"({time.perf_counter() - start:.1f} s)")
                self._ndpps[i] = ndpp if keep_in_memory else None

    def process(self):
        """Compute the pre-processed data for every library in memory."""

        for ndpp in self.ndpps:
            self._report("Evaluating " + ndpp.name)
            ndpp.process()

    def export_to_hdf5(self, path='ndpp_lib.h5', mode='a'):
        """Create an hdf5 file that can be used for a simulation.

        Parameters
        ----------
        path : str
            Path to write HDF5 file to; defaults to 'ndpp_lib.h5'
        mode : {'r', r+', 'w', 'x', 'a'}
            Mode that is used to open the HDF5 file.
            This is the second argument to the :class:`h5py.File` constructor.

        """

        with _open_for_writing(self, path, mode) as f:
            for ndpp in self.ndpps:
                self._write(f, ndpp)

    def _report(self, message):
        """Print a progress message about one library, if :attr:`verbosity`
        asks for it."""
        if self.verbosity >= 1:
            print(message, flush=True)

    def _write(self, f, ndpp):
        """Write one library's results, with :attr:`input_record` when one
        is set, to an open library file.

        Parameters
        ----------
        f : h5py.File
            Library file
        ndpp : ndpp.Ndpp
            Processed library

        """
        ndpp.to_hdf5(f)
        if self.input_record is not None:
            f[ndpp.name].attrs['input'] = self.input_record

    @classmethod
    def from_hdf5(cls, filename=None):
        """Generate an NDPP Library from an HDF5 group or file

        Parameters
        ----------
        filename : str
            Name of HDF5 file containing NDPP data

        Returns
        -------
        ndpp.NdppLibrary
            Pre-processed nuclear data object.

        """

        cv.check_type('filename', filename, str)
        f = h5py.File(filename, 'r')

        # Check filetype and version
        cv.check_filetype_version(f, NDPP_FILETYPE, NDPP_VERSION[0])

        # Get cross section library
        cross_sections_xml = f.attrs['cross_sections_xml'].decode()

        # Get names
        names = []
        for name in f:
            if name not in ('group structure', 'kTs'):
                names.append(name)

        group_edges = f['group structure'][()]
        group_structure = EnergyGroups(group_edges)
        scatter_format = f.attrs['scatter_format'].decode()
        if 'kTs' in f:
            kTs = f['kTs'][()]
        else:
            kTs = None
        num_threads = f.attrs['num_threads']
        tolerance = f.attrs['tolerance']
        minimum_relative_threshold = f.attrs['minimum_relative_threshold']
        order = f.attrs['order']
        freegas_cutoff = _read_freegas_cutoff(f)

        # Initialize the object
        data = cls(names, cross_sections_xml, group_structure, scatter_format,
                   order, kTs=kTs, num_threads=num_threads,
                   tolerance=tolerance, freegas_cutoff=freegas_cutoff,
                   minimum_relative_threshold=minimum_relative_threshold)

        for ndpp in data.ndpps:
            ndpp.from_hdf5(f[ndpp.name])

        return data


def _read_freegas_cutoff(f):
    """Read the free-gas cutoff of a library file.

    Parameters
    ----------
    f : h5py.File
        Library file

    Returns
    -------
    float or None
        The cutoff, or None if the default cutoff (stored as -1) was used

    """
    cutoff = float(f.attrs['freegas_cutoff'])
    return None if cutoff < 0. else cutoff


def _open_for_writing(this, path, mode):
    """Open an NDPP library file and make sure its metadata matches.

    A new file has the library-wide metadata (processing options and group
    structure) written to it. When appending to an existing file, the
    metadata already in the file must match that of `this`.

    Parameters
    ----------
    this : NdppLibrary
        Library whose data will be written
    path : str
        Path of the HDF5 file
    mode : {'w', 'w-', 'x', 'a'}
        Mode used to open the file (see :class:`h5py.File`)

    Returns
    -------
    h5py.File
        The opened file

    Raises
    ------
    ValueError
        If appending to a file that was written with different options

    """
    cv.check_type('path', path, str)

    if mode not in ['w', 'w-', 'x', 'a']:
        raise ValueError("Invalid option for mode")

    if os.path.isfile(path):
        exists = True
    else:
        exists = False

    # Open file
    f = h5py.File(path, mode, libver='latest')

    if mode == 'a' and exists:
        # Then we need to make sure all the processing parameters match
        # Check filetype and version
        cv.check_filetype_version(f, NDPP_FILETYPE, NDPP_VERSION[0])
        mismatched = _mismatched_options(this, f)
        if mismatched:
            f.close()
            raise ValueError("Cannot append to {} since it was written "
                             "with different {}".format(
                                 path, ', '.join(mismatched)))
    else:
        f.attrs['filetype'] = np.bytes_('ndpp')
        f.attrs['version'] = np.array(NDPP_VERSION)
        f.attrs['cross_sections_xml'] = np.bytes_(this.cross_sections_xml)
        f.create_dataset('group structure', data=this.group_edges)
        if this.kTs is not None:
            f.create_dataset('kTs', data=this.kTs)
        f.attrs['num_threads'] = this.num_threads
        f.attrs['tolerance'] = this.tolerance
        f.attrs['minimum_relative_threshold'] = \
            this.minimum_relative_threshold
        f.attrs['scatter_format'] = np.bytes_(this.scatter_format)
        f.attrs['order'] = this.order
        if this.freegas_cutoff is None:
            f.attrs['freegas_cutoff'] = -1
        else:
            f.attrs['freegas_cutoff'] = this.freegas_cutoff

    return f


def _mismatched_options(this, f):
    """The library-wide processing options that differ between a library
    and an existing library file.

    Parameters
    ----------
    this : NdppLibrary
        Library whose data would be written
    f : h5py.File
        Existing library file

    Returns
    -------
    list of str
        Names of the options that differ (empty if the file can be appended
        to)

    """
    mismatched = []

    cross_sections_xml = f.attrs['cross_sections_xml'].decode()
    if cross_sections_xml != this.cross_sections_xml:
        mismatched.append('cross_sections_xml')

    group_edges = f['group structure'][()]
    if not np.array_equal(group_edges, this.group_edges):
        mismatched.append('group structure')

    if f.attrs['scatter_format'].decode() != this.scatter_format:
        mismatched.append('scatter_format')

    if f.attrs['order'] != this.order:
        mismatched.append('order')

    kTs = f['kTs'][()] if 'kTs' in f else None
    if (kTs is None) != (this.kTs is None) or \
            (kTs is not None and not np.array_equal(kTs, this.kTs)):
        mismatched.append('kTs')

    if f.attrs['tolerance'] != this.tolerance:
        mismatched.append('tolerance')

    if f.attrs['minimum_relative_threshold'] != \
            this.minimum_relative_threshold:
        mismatched.append('minimum_relative_threshold')

    if _read_freegas_cutoff(f) != this.freegas_cutoff:
        mismatched.append('freegas_cutoff')

    return mismatched
