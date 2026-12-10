"""NDPP: the Nuclear Data Pre-Processor.

NDPP pre-computes group-to-group scattering matrices (Legendre moments or
angular histograms) and fission energy spectra on adaptively-refined incoming
energy grids from OpenMC nuclear data libraries (:mod:`openmc.data`), so that
multi-group cross sections with outgoing energy and angle dependence can be
tallied efficiently in continuous-energy Monte Carlo.

"""

# Version of the NDPP HDF5 library format
NDPP_VERSION_MAJOR = 1
NDPP_VERSION_MINOR = 0
NDPP_VERSION = (NDPP_VERSION_MAJOR, NDPP_VERSION_MINOR)
NDPP_FILETYPE = 'ndpp'

from .ndpplibrary import NdppLibrary
from .ndpp import *
from .input import (Input, InputError, InputWarning, RunPlan, read_input,
                    resolve_input)
