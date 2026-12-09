// Common definitions of the NDPP C++ core.
//
// The core is header-only and written so it can later be compiled for GPUs:
// kernels use plain structs of non-owning pointers to the data, take any
// scratch space from the caller, and use no virtual functions, exceptions,
// recursion, or heap allocation. Every function callable from a kernel is
// marked NDPP_HD, which expands to __host__ __device__ under CUDA or HIP.
#pragma once

#include <cmath>
#include <cstddef>

#if defined(__CUDACC__) || defined(__HIPCC__)
#define NDPP_HD __host__ __device__
#else
#define NDPP_HD
#endif

#include "constants_data.hpp"

namespace ndpp {

// Interpolation laws, with the ENDF codes
enum Interpolation : int {
  HISTOGRAM = 1,
  LINLIN = 2,
  LINLOG = 3,
  LOGLIN = 4,
  LOGLOG = 5
};

// Types of tabulated angular distributions
enum AngleType : int {
  ADIST_TABULAR = 0,
  ADIST_UNIFORM = 1,
  ADIST_DISCRETE = 2
};

// numpy.pi
inline constexpr double PI = 3.141592653589793;

// Number of Gauss-Legendre points of the cosine and energy integrals
inline constexpr int N_QUAD = GL20_X_N;

// Maximum number of Legendre moments or lab cosine bins of a calculation
// (ndpp.Ndpp checks the order up front)
inline constexpr int MAX_ANGULAR = 32;

// Number of outgoing energy points of the composite Simpson's 3/8 rule over
// one outgoing group; the number of intervals must be a multiple of 3
inline constexpr int N_EOUT = 202;

// Weight of point i of the composite Simpson's 3/8 rule (without the 3/8 h
// factor, which callers apply as dE)
NDPP_HD inline double simpson_weight(int i)
{
  if (i == 0 || i == N_EOUT - 1)
    return 0.375;
  if (i % 3 == 0)
    return 0.375 * 2.;
  return 0.375 * 3.;
}

NDPP_HD inline double dmax(double a, double b)
{
  return a > b ? a : b;
}
NDPP_HD inline double dmin(double a, double b)
{
  return a < b ? a : b;
}

// A tabulated probability density (openmc.stats.Tabular): n points with one
// interpolation law
struct Tabular {
  const double* x;
  const double* p;
  std::size_t n;
  int interpolation;
};

// A tabulated function with interpolation regions (openmc.data.Tabulated1D)
struct Tabulated1D {
  const double* x;
  const double* y;
  std::size_t n;
  const long* breakpoints;
  const long* interpolation;
  std::size_t n_regions;
};

} // namespace ndpp
