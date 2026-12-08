// Tabulation of whole reaction sections of a nuclide: the adaptive grids of
// every reaction, their combination onto a union grid, the thinning of that
// grid, and the final normalization. These are the C++ counterparts of the
// loops of ndpp.Ndpp._compute_elastic, _compute_inelastic, _compute_chi and
// _compute_thermal that follow the per-interval linearization.
//
// The Python code keeps each result as an ndpp.SparseScatter, which zeroes
// the outgoing groups below the relative threshold and drops the groups
// outside the range of non-zero (P0 or bin-summed) results. Here results are
// dense (n_groups x n_angle) blocks in which those groups are zero, with the
// range kept alongside (Sparse), so that every arithmetic step, including the
// sums over the stored range, is done in the same order as in Python.
//
// This is host code: it allocates as the grids grow and runs the reactions
// and groups in parallel with OpenMP.
#pragma once

#include "reaction.hpp"
#include "unitbase.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace ndpp {

//==============================================================================
// Sparse results
//==============================================================================

// Range of stored outgoing groups of a result (-1, -1 when it is all zero),
// as SparseScatter.gout_min and gout_max
struct GroupRange {
  int gmin;
  int gmax;
};

// Threshold a result and zero the groups outside its non-zero range, as
// SparseScatter(m, min_rel_threshold, scatter_format) does
inline GroupRange sparsify(
  double* m, int ng, int na, bool legendre, double min_rel_threshold)
{
  apply_threshold(m, ng, na, legendre, min_rel_threshold);
  GroupRange r {-1, -1};
  for (int g = 0; g < ng; ++g) {
    const double v = legendre ? m[g * na] : pairwise_sum(m + g * na, na);
    if (v != 0.) {
      if (r.gmin < 0)
        r.gmin = g;
      r.gmax = g;
    }
  }
  for (int g = 0; g < ng; ++g) {
    if (r.gmin < 0 || g < r.gmin || g > r.gmax) {
      for (int l = 0; l < na; ++l)
        m[g * na + l] = 0.;
    }
  }
  return r;
}

// Results on an incoming energy grid: energies, dense blocks and ranges
struct Tabulated {
  std::vector<double> energy;
  std::vector<double> data; // n x n_groups x n_angle
  std::vector<GroupRange> range;

  const double* at(std::size_t e, std::size_t n) const
  {
    return data.data() + e * n;
  }
  double* at(std::size_t e, std::size_t n) { return data.data() + e * n; }
};

// Linearize a table on each interval of an initial grid and keep the first
// result at each distinct energy, sparsified, as Ndpp._linearize followed by
// numpy.unique(..., return_index=True), with the intervals run on
// num_threads threads. Returns an EvalStatus.
template<class R>
inline int linearize_grid(const R& r, const Settings& s, const double* grid,
  std::size_t n_grid, double tolerance, double min_rel_threshold,
  int num_threads, Tabulated& out)
{
  const long n_int = static_cast<long>(n_grid) - 1;
  const int ng = s.n_groups(), na = r.n_angle(s);
  const std::size_t n = static_cast<std::size_t>(ng * na);
  std::vector<std::vector<double>> energies(n_int), results(n_int);
  std::vector<int> status(n_int, EVAL_OK);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(num_threads)
#endif
  for (long e = 0; e < n_int; ++e) {
    status[e] = linearize(r, s, grid[e], grid[e + 1], tolerance,
      min_rel_threshold, energies[e], results[e]);
  }
  (void)num_threads;
  for (long e = 0; e < n_int; ++e) {
    if (status[e] != EVAL_OK)
      return status[e];
  }

  // The intervals are increasing, and adjacent ones share an end point
  out.energy.clear();
  out.data.clear();
  out.range.clear();
  for (long e = 0; e < n_int; ++e) {
    for (std::size_t k = 0; k < energies[e].size(); ++k) {
      if (!out.energy.empty() && energies[e][k] == out.energy.back())
        continue;
      out.energy.push_back(energies[e][k]);
      out.data.insert(out.data.end(), results[e].begin() + k * n,
        results[e].begin() + (k + 1) * n);
      out.range.push_back(sparsify(out.data.data() + out.data.size() - n, ng,
        na, r.legendre(s), min_rel_threshold));
    }
  }
  return EVAL_OK;
}

// Divide each result by its P0 sum (Legendre) or total (histogram) over all
// groups when that is positive, as the normalization of _compute_elastic and
// _compute_thermal
inline void normalize_by_total(Tabulated& t, int ng, int na, bool legendre)
{
  const std::size_t n = static_cast<std::size_t>(ng * na);
  for (std::size_t e = 0; e < t.energy.size(); ++e) {
    double* m = t.at(e, n);
    const double divisor =
      legendre ? pairwise_sum(m, ng, na) : pairwise_sum(m, n);
    if (divisor > 0.) {
      const GroupRange r = t.range[e];
      for (int g = r.gmin; r.gmin >= 0 && g <= r.gmax; ++g) {
        for (int l = 0; l < na; ++l)
          m[g * na + l] = m[g * na + l] / divisor;
      }
    }
  }
}

// Append a copy of the last result at an energy 0.1 eV above the last
// energy, which the sections add to help interpolation at the top energy
inline void append_top_point(Tabulated& t, std::size_t n)
{
  const std::size_t last = t.energy.size() - 1;
  t.energy.push_back(t.energy[last] + 1.e-1);
  t.data.insert(
    t.data.end(), t.data.begin() + last * n, t.data.begin() + (last + 1) * n);
  t.range.push_back(t.range[last]);
}

//==============================================================================
// Elastic and thermal sections
//==============================================================================

// A section with one reaction, normalized at each incoming energy: elastic
// scattering (ReactionTable, with a top point appended) or thermal
// scattering (ThermalTable, without)
template<class R>
inline int process_normalized(const R& r, const Settings& s, const double* grid,
  std::size_t n_grid, double tolerance, double min_rel_threshold,
  int num_threads, bool top_point, Tabulated& out)
{
  const int status = linearize_grid(
    r, s, grid, n_grid, tolerance, min_rel_threshold, num_threads, out);
  if (status != EVAL_OK)
    return status;
  const int ng = s.n_groups(), na = r.n_angle(s);
  normalize_by_total(out, ng, na, r.legendre(s));
  if (top_point)
    append_top_point(out, static_cast<std::size_t>(ng * na));
  return EVAL_OK;
}

//==============================================================================
// Inelastic section
//==============================================================================

// Whether linear interpolation between kept results misses the middle one
// by the relative tolerance anywhere, as the thinning of _compute_inelastic
// tests it (numpy.nan_to_num of the relative error: 0 / 0 is no error, a
// non-zero difference from zero a large one)
inline bool thinning_needs(const double* lower, const double* middle,
  const double* latest, double f, std::size_t n, double tolerance)
{
  for (std::size_t i = 0; i < n; ++i) {
    const double interp = (1. - f) * lower[i] + f * latest[i];
    double error = (interp - middle[i]) / middle[i];
    if (std::isnan(error))
      error = 0.;
    error = std::fabs(error);
    if (std::isinf(error))
      error = 1.7976931348623157e308;
    if (!(error < tolerance))
      return true;
  }
  return false;
}

// The inelastic reactions of a nuclide and the initial grids of each
// (incoming group, reaction) pair to evaluate
struct InelasticJobs {
  const ReactionTable* reactions; // each with its cross section and yield
  int n_reactions;
  const int* job_group;      // incoming group of each job
  const int* job_reaction;   // reaction of each job
  const std::size_t* offset; // job j's initial grid is grid[offset[j]:...]
  const double* grid;
  int n_jobs;
};

// The inelastic section, as _compute_inelastic: the nu-weighted results
// (nu) and those without the yield, scaled to the summed cross section
// (plain), on a thinned union grid with a top point
inline int process_inelastic(const InelasticJobs& jobs, const Settings& s,
  double tolerance, double min_rel_threshold, int num_threads, Tabulated& nu,
  Tabulated& plain)
{
  const int ng = s.n_groups(), na = s.n_angle();
  const bool legendre = s.legendre;
  const std::size_t n = static_cast<std::size_t>(ng * na);

  // The adaptive grids of every job
  std::vector<Tabulated> rxn(jobs.n_jobs);
  std::vector<int> status(jobs.n_jobs, EVAL_OK);
  {
    // Flatten the intervals of all jobs for load balancing
    std::vector<int> int_job;
    std::vector<std::size_t> int_index;
    for (int j = 0; j < jobs.n_jobs; ++j) {
      for (std::size_t k = jobs.offset[j]; k + 1 < jobs.offset[j + 1]; ++k) {
        int_job.push_back(j);
        int_index.push_back(k);
      }
    }
    const long n_int = static_cast<long>(int_job.size());
    std::vector<std::vector<double>> energies(n_int), results(n_int);
    std::vector<int> int_status(n_int, EVAL_OK);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(num_threads)
#endif
    for (long i = 0; i < n_int; ++i) {
      const ReactionTable& r = jobs.reactions[jobs.job_reaction[int_job[i]]];
      const std::size_t k = int_index[i];
      int_status[i] = linearize(r, s, jobs.grid[k], jobs.grid[k + 1], tolerance,
        min_rel_threshold, energies[i], results[i]);
    }
    for (long i = 0; i < n_int; ++i) {
      if (int_status[i] != EVAL_OK)
        return int_status[i];
    }
    for (long i = 0; i < n_int; ++i) {
      Tabulated& t = rxn[int_job[i]];
      for (std::size_t k = 0; k < energies[i].size(); ++k) {
        if (!t.energy.empty() && energies[i][k] == t.energy.back())
          continue;
        t.energy.push_back(energies[i][k]);
        t.data.insert(t.data.end(), results[i].begin() + k * n,
          results[i].begin() + (k + 1) * n);
        t.range.push_back(sparsify(t.data.data() + t.data.size() - n, ng, na,
          legendre, min_rel_threshold));
      }
    }
  }

  // The results without the yield, as rxn_results[r][i] * (1 / nu)
  std::vector<std::vector<double>> rxn_plain(jobs.n_jobs);
  for (int j = 0; j < jobs.n_jobs; ++j) {
    const ReactionTable& r = jobs.reactions[jobs.job_reaction[j]];
    const Tabulated& t = rxn[j];
    rxn_plain[j] = t.data;
    for (std::size_t i = 0; i < t.energy.size(); ++i) {
      const double y = r.yield(t.energy[i]);
      const double scale = y > 0. ? 1. / y : 0.;
      double* m = rxn_plain[j].data() + i * n;
      const GroupRange gr = t.range[i];
      for (int g = gr.gmin; gr.gmin >= 0 && g <= gr.gmax; ++g) {
        for (int l = 0; l < na; ++l)
          m[g * na + l] = m[g * na + l] * scale;
      }
    }
  }

  // Combine and thin each incoming group, in parallel
  std::vector<Tabulated> group_nu(ng), group_plain(ng);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(num_threads)
#endif
  for (int g = 0; g < ng; ++g) {
    // The jobs of this group, in reaction order
    std::vector<int> js;
    for (int j = 0; j < jobs.n_jobs; ++j) {
      if (jobs.job_group[j] == g)
        js.push_back(j);
    }
    if (js.empty())
      continue;
    std::sort(js.begin(), js.end(), [&](int a, int b) {
      return jobs.job_reaction[a] < jobs.job_reaction[b];
    });

    // The union of the reactions' grids
    std::vector<double> grid;
    for (int j : js)
      grid.insert(grid.end(), rxn[j].energy.begin(), rxn[j].energy.end());
    std::sort(grid.begin(), grid.end());
    grid.erase(std::unique(grid.begin(), grid.end()), grid.end());

    Tabulated& kn = group_nu[g];
    Tabulated& kp = group_plain[g];
    std::vector<double> combined(n), combined_plain(n);
    for (std::size_t e = 0; e < grid.size(); ++e) {
      const double Ein = grid[e];
      std::fill(combined.begin(), combined.end(), 0.);
      std::fill(combined_plain.begin(), combined_plain.end(), 0.);
      for (int j : js) {
        const ReactionTable& r = jobs.reactions[jobs.job_reaction[j]];
        const std::vector<double>& gr = rxn[j].energy;
        if (!(r.xs.x[0] < Ein && Ein <= gr.back()))
          continue;
        const double* a_nu = rxn[j].data.data();
        const double* a_pl = rxn_plain[j].data();
        if (gr.size() == 1) {
          for (std::size_t k = 0; k < n; ++k) {
            combined[k] += a_nu[k];
            combined_plain[k] += a_pl[k];
          }
          continue;
        }
        // The interval containing Ein: searchsorted(grid, Ein) - 1, clamped
        long i = static_cast<long>(
                   std::lower_bound(gr.begin(), gr.end(), Ein) - gr.begin()) -
                 1;
        i = std::min(std::max(i, 0L), static_cast<long>(gr.size()) - 2);
        const double f = (Ein - gr[i]) / (gr[i + 1] - gr[i]);
        const double* lo_nu = a_nu + i * n;
        const double* lo_pl = a_pl + i * n;
        for (std::size_t k = 0; k < n; ++k) {
          combined[k] += (1. - f) * lo_nu[k] + f * lo_nu[k + n];
          combined_plain[k] += (1. - f) * lo_pl[k] + f * lo_pl[k + n];
        }
      }

      const std::size_t kept = kn.energy.size();
      if (kept >= 2) {
        // Drop the previous point if linear interpolation between its
        // neighbors reproduces both matrices
        const double E_lo = kn.energy[kept - 2], E_mid = kn.energy[kept - 1];
        const double f = (E_mid - E_lo) / (Ein - E_lo);
        const bool needed =
          thinning_needs(kn.at(kept - 2, n), kn.at(kept - 1, n),
            combined.data(), f, n, tolerance) ||
          thinning_needs(kp.at(kept - 2, n), kp.at(kept - 1, n),
            combined_plain.data(), f, n, tolerance);
        if (!needed) {
          for (Tabulated* t : {&kn, &kp}) {
            t->energy.pop_back();
            t->data.resize(t->data.size() - n);
            t->range.pop_back();
          }
        }
      }

      // Keep this point, except the last of a group below the top one
      if (e < grid.size() - 1 || g == ng - 1) {
        for (auto [t, m] :
          {std::pair<Tabulated*, std::vector<double>*>(&kn, &combined),
            std::pair<Tabulated*, std::vector<double>*>(
              &kp, &combined_plain)}) {
          t->energy.push_back(Ein);
          t->data.insert(t->data.end(), m->begin(), m->end());
          t->range.push_back(sparsify(t->data.data() + t->data.size() - n, ng,
            na, legendre, min_rel_threshold));
        }
      }
    }
  }

  // Gather the groups in order
  nu = Tabulated {};
  plain = Tabulated {};
  for (int g = 0; g < ng; ++g) {
    for (auto [dst, src] :
      {std::pair<Tabulated*, Tabulated*>(&nu, &group_nu[g]),
        std::pair<Tabulated*, Tabulated*>(&plain, &group_plain[g])}) {
      dst->energy.insert(
        dst->energy.end(), src->energy.begin(), src->energy.end());
      dst->data.insert(dst->data.end(), src->data.begin(), src->data.end());
      dst->range.insert(dst->range.end(), src->range.begin(), src->range.end());
    }
  }
  if (nu.energy.empty())
    return EVAL_OK;

  // Scale the plain matrix so its total is the summed cross section
  // (get_inelastic_xs), with the sum over the stored groups only
  for (std::size_t e = 0; e < plain.energy.size(); ++e) {
    const double Ein = plain.energy[e];
    double xs = 0.;
    for (int r = 0; r < jobs.n_reactions; ++r) {
      const Tabulated1D& x = jobs.reactions[r].xs;
      if (Ein > x.x[0])
        xs += tabulated1d_scalar(x, Ein);
    }
    const GroupRange gr = plain.range[e];
    if (gr.gmin < 0)
      continue;
    double* m = plain.at(e, n) + gr.gmin * na;
    const std::size_t rows = static_cast<std::size_t>(gr.gmax - gr.gmin + 1);
    const double norm =
      legendre ? pairwise_sum(m, rows, na) : pairwise_sum(m, rows * na);
    if (norm > 0.) {
      for (std::size_t k = 0; k < rows * na; ++k)
        m[k] = m[k] / norm * xs;
    }
  }

  append_top_point(nu, n);
  append_top_point(plain, n);
  return EVAL_OK;
}

//==============================================================================
// Fission spectra
//==============================================================================

// The fission reactions of a nuclide: each with its spectra (ChiTable),
// cross section and initial grid
struct ChiJobs {
  const ChiTable* reactions;
  const Tabulated1D* xs;
  int n_reactions;
  const std::size_t* offset; // reaction r's grid is grid[offset[r]:...]
  const double* grid;
  const double* xs_grid; // energies added when combining reactions
  std::size_t n_xs_grid;
};

// The fission spectra, as _compute_chi: each reaction tabulated, the
// reactions combined on a union grid weighted by their cross sections, each
// spectrum normalized over the stored groups, and a top point appended
inline int process_chi(const ChiJobs& jobs, const Settings& s, double tolerance,
  double min_rel_threshold, int num_threads, Tabulated& out)
{
  const int ng = s.n_groups();
  const int nc = jobs.reactions[0].n_angle(s);
  const std::size_t n = static_cast<std::size_t>(ng * nc);

  std::vector<Tabulated> rxn(jobs.n_reactions);
  for (int r = 0; r < jobs.n_reactions; ++r) {
    const int status = linearize_grid(jobs.reactions[r], s,
      jobs.grid + jobs.offset[r], jobs.offset[r + 1] - jobs.offset[r],
      tolerance, min_rel_threshold, num_threads, rxn[r]);
    if (status != EVAL_OK)
      return status;
    if (rxn[r].energy.size() < 2)
      return EVAL_UNSUPPORTED;
  }

  if (jobs.n_reactions == 1) {
    out = std::move(rxn[0]);
  } else {
    // The union of the reaction grids and the cross section grid
    std::vector<double> grid(jobs.xs_grid, jobs.xs_grid + jobs.n_xs_grid);
    for (const Tabulated& t : rxn)
      grid.insert(grid.end(), t.energy.begin(), t.energy.end());
    std::sort(grid.begin(), grid.end());
    grid.erase(std::unique(grid.begin(), grid.end()), grid.end());

    out = Tabulated {};
    out.energy = grid;
    out.data.assign(grid.size() * n, 0.);
    out.range.resize(grid.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(num_threads)
#endif
    for (long e = 0; e < static_cast<long>(grid.size()); ++e) {
      const double Ein = grid[e];
      double* combined = out.at(e, n);
      for (int r = 0; r < jobs.n_reactions; ++r) {
        const std::vector<double>& gr = rxn[r].energy;
        if (!(Ein > jobs.xs[r].x[0]))
          continue;
        const long m = static_cast<long>(gr.size());
        long i;
        if (Ein <= gr[0]) {
          i = 0;
        } else if (Ein < gr[m - 2]) {
          i = static_cast<long>(
                std::lower_bound(gr.begin(), gr.end(), Ein) - gr.begin()) -
              1;
        } else {
          i = m - 2;
        }
        const double f = (Ein - gr[i]) / (gr[i + 1] - gr[i]);
        const double x = tabulated1d_scalar(jobs.xs[r], Ein);
        const double* lo = rxn[r].at(i, n);
        for (std::size_t k = 0; k < n; ++k)
          combined[k] += x * ((1. - f) * lo[k] + f * lo[k + n]);
      }
      out.range[e] = sparsify(combined, ng, nc, false, min_rel_threshold);
    }
  }

  // Normalize each spectrum over the stored groups
  for (std::size_t e = 0; e < out.energy.size(); ++e) {
    const GroupRange gr = out.range[e];
    if (gr.gmin < 0)
      continue;
    double* m = out.at(e, n) + gr.gmin * nc;
    const std::size_t rows = static_cast<std::size_t>(gr.gmax - gr.gmin + 1);
    for (int c = 0; c < nc; ++c) {
      const double total = pairwise_sum(m + c, rows, nc);
      for (std::size_t k = 0; k < rows; ++k)
        m[k * nc + c] /= total;
    }
  }
  append_top_point(out, n);
  (void)num_threads;
  return EVAL_OK;
}

} // namespace ndpp
