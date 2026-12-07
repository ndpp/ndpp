"""Build configuration for NDPP's compiled (Cython) integration kernels.

Package metadata lives in pyproject.toml.
"""
import numpy as np
from Cython.Build import cythonize
from setuptools import Extension, setup

_MODULES = [
    "bisect",
    "cconstants",
    "cevals",
    "energyangledist",
    "uncorrelated",
    "correlated",
    "kalbach",
    "nbody",
    "freegas",
    "freegas_sab",
    "twobody_tar",
    "twobody_fgk",
]

extensions = [
    Extension(f"ndpp.{name}", [f"ndpp/{name}.pyx"],
              include_dirs=[np.get_include()],
              define_macros=[("NPY_NO_DEPRECATED_API",
                              "NPY_1_7_API_VERSION")])
    for name in _MODULES
]

setup(ext_modules=cythonize(extensions, language_level=3,
                            compiler_directives={"embedsignature": True}))
