#!/usr/bin/env bash
# Measure line coverage of NDPP's C++ core and Python package.
#
# The C++ is instrumented with gcov (GCC only) through the NDPP_COVERAGE CMake
# option, both in the Python extension (rebuilt in place, as for an editable
# install) and in the Catch2 unit tests. The Python package is measured with
# pytest-cov. Both test suites are run, including the slow tests, and the
# results are combined into one report per language.
#
# Usage (from the repository root, with NDPP installed in place with its
# coverage extra, pip install -Ceditable.mode=inplace -e ".[coverage]"):
#
#     tools/coverage.sh [output_directory]
#
# The output directory (default: coverage/) receives:
#
#     cpp.txt, cpp.json     gcovr summary of ndpp/core and src
#     cpp_html/             gcovr HTML report, line by line
#     python.txt            coverage.py summary of the ndpp package
#     python_html/          coverage.py HTML report, line by line
#
# An in-place editable install builds in the source tree, so the instrumented
# extension replaces the normal one while the tests run. The script rebuilds
# the normal, optimized extension when it exits, even after a failure.

set -euo pipefail

out=$(realpath -m "${1:-coverage}")
root=$(cd "$(dirname "$0")/.." && pwd)
cd "$root"
mkdir -p "$out/cpp_html"

install_extension() {
  python -m pip install --no-build-isolation --no-deps \
    -Ceditable.mode=inplace -Ccmake.define.NDPP_COVERAGE="$1" -e . >/dev/null
}
trap 'echo "Rebuilding the optimized extension"; install_extension OFF' EXIT

# Instrumented in-place build of the Python extension (object files and
# counters go to CMakeFiles/ in the source tree)
install_extension ON

# Instrumented Catch2 unit tests
cmake -S . -B build/coverage-cpp -DNDPP_COVERAGE=ON \
  -DNDPP_BUILD_PYTHON=OFF -DNDPP_BUILD_TESTS=ON >/dev/null
cmake --build build/coverage-cpp -j >/dev/null

# Start from zero counters
find CMakeFiles build/coverage-cpp -name '*.gcda' -delete

# Run both suites on one thread: gcov's counters are shared by all threads,
# and their cache lines bouncing between cores slows the OpenMP loops by
# more than an order of magnitude
export OMP_THREAD_LIMIT=1
ctest --test-dir build/coverage-cpp --output-on-failure
python -m pytest tests --run-slow -q \
  --cov=ndpp --cov-report=term --cov-report="html:$out/python_html" \
  | tee "$out/python.txt"

# Combine the C++ counters of both builds. Only NDPP's own sources count:
# Catch2, nanobind and the generated constant tables are excluded.
gcovr --root "$root" \
  --filter 'ndpp/core/' --filter 'src/' \
  --exclude 'ndpp/core/constants_data.hpp' \
  --exclude-unreachable-branches --exclude-throw-branches \
  --gcov-suspicious-hits-threshold 0 \
  --txt "$out/cpp.txt" --json-summary "$out/cpp.json" \
  --html-details "$out/cpp_html/index.html" \
  CMakeFiles build/coverage-cpp
cat "$out/cpp.txt"
