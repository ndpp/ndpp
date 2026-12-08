"""Build configuration for NDPP's compiled integration kernels.

The kernels are a header-only C++ library in ndpp/core; each extension
module below is a thin Cython binding of part of it. Package metadata lives
in pyproject.toml.
"""
import os

import numpy as np
from Cython.Build import cythonize
from setuptools import Extension, setup

_MODULES = [
    "uncorrelated",
    "correlated",
    "kalbach",
    "nbody",
    "freegas_sab",
    "twobody_tar",
    "twobody_fgk",
]

_CORE = os.path.join("ndpp", "core")

extensions = [
    Extension(f"ndpp.{name}", [f"ndpp/{name}.pyx"],
              language="c++",
              include_dirs=[np.get_include(), _CORE],
              depends=[os.path.join(_CORE, f) for f in os.listdir(_CORE)],
              extra_compile_args=["-std=c++17"],
              define_macros=[("NPY_NO_DEPRECATED_API",
                              "NPY_1_7_API_VERSION")])
    for name in _MODULES
]

setup(ext_modules=cythonize(extensions, language_level=3,
                            compiler_directives={"embedsignature": True}))
