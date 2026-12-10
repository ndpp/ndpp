.. _usersguide_troubleshoot:

===============
Troubleshooting
===============

---------------------
Installation Problems
---------------------

No matching distribution found for openmc
*****************************************

NDPP needs OpenMC's Python package, which is not on PyPI, so ``pip`` cannot
find it by itself. Install it first, from source or with conda, as described
in :ref:`usersguide_install`, then install NDPP again.

The C++ core does not compile
*****************************

The C++ core needs a compiler that supports C++17. Check the compiler that
CMake found, which ``pip`` prints when run with ``-v``, and update it if it is
older than gcc 9 or clang 10. To use another compiler, set it before
installing, for example:

.. code-block:: sh

    CXX=clang++ python -m pip install -v .

For an editable install, which builds without isolation, ``scikit-build-core``
and ``nanobind`` must be installed in the environment first (see
:ref:`usersguide_install`).

NDPP runs on one thread only
****************************

If OpenMP was not found when the C++ core was built, NDPP is built without it
and ignores the number of threads. With ``pip install -v .``, CMake reports
whether it found OpenMP. On macOS, Apple's clang needs the ``libomp`` library
(``brew install libomp``); after installing it, build NDPP again.

Python cannot import ndpp._core
*******************************

Python is importing the ``ndpp`` source directory, in which the C++ core has
not been built, instead of the installed package. This happens when Python is
started from the root of the NDPP source code. Run from another directory, or
use an editable install with ``-Ceditable.mode=inplace``, which builds the core
inside the source tree.

-----------------------
Problems with the Input
-----------------------

NDPP checks the input file and the nuclear data it names before it processes
anything, and reports every problem it finds at once as ``ndpp: error:``
lines. The messages say what is wrong and, where a name looks misspelled,
suggest the name that was probably meant. Run ``ndpp --check`` on the input
to see these messages without starting a run. The most common ones are
described here.

No cross_sections file given
****************************

NDPP needs to know where to find the ``cross_sections.xml`` file that lists
the nuclear data. Give it with the ``cross_sections`` key of the input file,
or set the :envvar:`OPENMC_CROSS_SECTIONS` environment variable to its path.
Setting the variable in your ``.profile``, ``.bashrc`` (or equivalent) saves
giving it in every input.

A library is not in the cross_sections file
*******************************************

Library names must match the names in ``cross_sections.xml`` exactly,
including case: ``U235`` and ``c_H_in_H2O``, not ``U-235`` or ``h-h2o``.
Neutron libraries go in ``libraries`` and thermal scattering libraries in
``thermal``; the message says so if one is in the wrong list.

A library has no temperature within the tolerance
*************************************************

This warning means that a requested temperature is not in that library (for
example, 600 K in a library that only has 294 K and 900 K). NDPP skips that
temperature for that library and goes on. Use ``temperatures = "all"`` to
process whatever temperatures each library has, set different temperatures
for one library in a ``[library.<name>]`` table, or raise
``temperature_tolerance``.

The output file was written with different settings
****************************************************

By default, NDPP appends to an existing output file, so that a stopped run can
be resumed. That is only possible if the file was made with the same group
structure, scattering format and order, and settings, since a file holds one
set of each. Either write to a new file (``[output] path``), or replace the
file with ``[output] mode = "overwrite"``.

-------------------------
Problems While Processing
-------------------------

A library cannot be processed
*****************************

If a library holds a kind of data that NDPP does not support, the run stops
with an ``UnsupportedDataError`` that describes the data; the progress output
shows which library was being processed. Every
reaction in the ENDF/B-VII.1 neutron and thermal scattering libraries is
supported. The libraries processed before the error are already in the output
file; remove the unsupported library from the input and run it again to
process the rest.

Processing is slow
******************

Most of the time goes into elastic scattering at low energies, where the
thermal motion of the target nucleus (the free gas model) is accounted for.
It takes longest for nuclides whose elastic scattering is strongly
anisotropic at low energies and for high temperatures, and a complete
evaluated library can take many hours. Some ways to make a run shorter:

* Process only the libraries and temperatures that are needed.
* Use all of the processors: ``[run] threads = "all"`` (the default).
* Loosen ``grid_tolerance``, at the cost of accuracy.
* Use a lower ``freegas_cutoff`` (in a ``[library.<name>]`` table for the slow
  libraries only), if the free gas model is not needed up to 400 kT.

Run with ``[run] verbosity = 2`` to see how long each step of each library
takes.

The progress output appears late in a log file
**********************************************

NDPP writes each progress line out as soon as it is printed, so the output of
``nohup ndpp ndpp.toml > ndpp.log 2>&1 &`` appears in ``ndpp.log`` at once.
At the default verbosity, a line is printed only when a library starts and
when it is written, and one library can take a long time; use
``verbosity = 2`` to see each step.

------------
Getting Help
------------

If you are still stuck, or think you have found a bug, open an issue on the
NDPP `GitHub repository`_ with the input file, the full output, and the
versions of NDPP, OpenMC's Python package and Python.

.. _GitHub repository: https://github.com/ndpp/ndpp/issues
