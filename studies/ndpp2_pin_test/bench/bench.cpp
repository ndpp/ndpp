// Microbenchmark of NDPP track-length scoring variants (copy of the
// src/ndpp.cpp kernel shape with synthetic data of realistic size).
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>
#include <omp.h>

constexpr int G = 51;

template<typename T>
struct Matrix {
  std::vector<double> E;
  std::vector<int> gmin, gmax;
  std::vector<int64_t> off;
  std::vector<T> data;
  int n_angle;
  // log hash
  double lmin, dl;
  std::vector<int> hash;
  void build(int n, double e0, double e1, int width, int n_ang, int g_top,
             std::mt19937& rng)
  {
    n_angle = n_ang;
    E.resize(n);
    for (int i = 0; i < n; ++i)
      E[i] = e0 * std::pow(e1 / e0, double(i) / (n - 1));
    std::uniform_real_distribution<double> u(0.1, 1.0);
    int64_t o = 0;
    for (int i = 0; i < n; ++i) {
      // band ends at the group containing E (g_top scales lowest->highest)
      int ghi = std::min(G - 1, int(g_top * double(i) / n) + G - g_top);
      int glo = std::max(0, ghi - width + 1);
      gmin.push_back(glo); gmax.push_back(ghi); off.push_back(o);
      o += int64_t(ghi - glo + 1) * n_angle;
    }
    data.resize(o);
    for (auto& v : data) v = T(u(rng));
    int nh = 8192;
    lmin = std::log(e0); dl = (std::log(e1) - lmin) / nh;
    hash.resize(nh + 1);
    for (int h = 0; h <= nh; ++h) {
      double eh = std::exp(lmin + h * dl);
      hash[h] = std::max<int>(0, std::upper_bound(E.begin(), E.end(), eh) - E.begin() - 1);
    }
  }
  inline bool locate(double e, bool hashed, size_t& i, double& f) const
  {
    size_t n = E.size();
    if (e <= E.front()) return false;
    if (e >= E.back()) { i = n - 1; f = 0; return true; }
    if (hashed) {
      int h = int((std::log(e) - lmin) / dl);
      size_t lo = hash[h], hi = std::min<size_t>(hash[h + 1] + 1, n - 1);
      i = std::upper_bound(E.begin() + lo, E.begin() + hi + 1, e) - E.begin() - 1;
    } else {
      i = std::upper_bound(E.begin(), E.end(), e) - E.begin() - 1;
    }
    f = (e - E[i]) / (E[i + 1] - E[i]);
    return true;
  }
  // add rows into up to two buffers (b2 may be null)
  inline void acc(size_t i, double f, double w, int n_out, double* b1,
                  double* b2, int& glo, int& ghi) const
  {
    for (int k = 0; k < 2; ++k) {
      size_t j = i + k;
      double ww = k ? w * f : w * (1 - f);
      if (ww == 0.0 || j >= E.size()) continue;
      const T* row = data.data() + off[j];
      for (int g = gmin[j]; g <= gmax[j]; ++g) {
        const T* v = row + (g - gmin[j]) * n_angle;
        double* o1 = b1 + g * n_out;
        for (int a = 0; a < n_out; ++a) o1[a] += ww * v[a];
        if (b2) { double* o2 = b2 + g * n_out;
          for (int a = 0; a < n_out; ++a) o2[a] += ww * v[a]; }
      }
      glo = std::min(glo, gmin[j]); ghi = std::max(ghi, gmax[j]);
    }
  }
};

template<typename T>
struct Nuc { Matrix<T> el, inel, nuinel; double xs; };

struct Opts { bool one_pass, hashed, flush_atomic, trim; int n_ang_store; };

template<typename T>
double run(const std::vector<Nuc<T>>& nucs, const std::vector<double>& energies,
           const Opts& o, std::vector<double>& tally, int threads)
{
  int n_out = 3;
  auto t0 = std::chrono::steady_clock::now();
#pragma omp parallel num_threads(threads)
  {
    std::vector<double> b1(G * n_out), b2(G * n_out);
#pragma omp for schedule(static)
    for (size_t ev = 0; ev < energies.size(); ++ev) {
      double e = energies[ev];
      int nscore = o.one_pass ? 1 : 2;
      for (int s = 0; s < nscore; ++s) {
        int lo1 = G, hi1 = -1, lo2 = G, hi2 = -1;
        std::fill(b1.begin(), b1.end(), 0.0);
        if (o.one_pass) std::fill(b2.begin(), b2.end(), 0.0);
        for (auto& n : nucs) {
          size_t i; double f;
          double w = 1e-3 * n.xs;
          if (n.el.locate(e, o.hashed, i, f))
            n.el.acc(i, f, w, n_out, b1.data(), o.one_pass ? b2.data() : nullptr, lo1, hi1);
          if (n.inel.locate(e, o.hashed, i, f)) {
            if (o.one_pass) {
              n.inel.acc(i, f, w, n_out, b1.data(), nullptr, lo1, hi1);
              n.nuinel.acc(i, f, w, n_out, b2.data(), nullptr, lo2, hi2);
            } else {
              (s == 0 ? n.inel : n.nuinel).acc(i, f, w, n_out, b1.data(), nullptr, lo1, hi1);
            }
          }
        }
        hi2 = std::max(hi2, hi1); lo2 = std::min(lo2, lo1);
        int bin = (ev % 4) * G * n_out;  // 4 materials share the tally
        for (int g = lo1; g <= hi1; ++g)
          for (int a = 0; a < n_out; ++a) {
            double v = b1[g * n_out + a];
            if (o.flush_atomic) {
#pragma omp atomic
              tally[bin + g * n_out + a] += v;
            } else tally[bin + g * n_out + a] += 0.0 * v;
          }
        if (o.one_pass)
          for (int g = lo2; g <= hi2; ++g)
            for (int a = 0; a < n_out; ++a) {
              double v = b2[g * n_out + a];
              if (o.flush_atomic) {
#pragma omp atomic
                tally[4 * G * n_out + bin + g * n_out + a] += v;
              }
            }
      }
    }
  }
  auto t1 = std::chrono::steady_clock::now();
  return std::chrono::duration<double, std::nano>(t1 - t0).count() / energies.size();
}

template<typename T>
std::vector<Nuc<T>> make(int n_nuc, int n_ang, int el_width, int inel_width,
                         std::mt19937& rng)
{
  std::vector<Nuc<T>> v(n_nuc);
  for (auto& n : v) {
    n.el.build(24000, 1e-5, 2e7, el_width, n_ang, G, rng);
    // inelastic: threshold 1e5 eV, groups above ~1e5 eV are the top ~10
    n.inel.build(66000, 1e5, 2e7, inel_width, n_ang, 10, rng);
    n.nuinel.build(66000, 1e5, 2e7, inel_width, n_ang, 10, rng);
    n.xs = 1.0;
  }
  return v;
}

int main(int argc, char** argv)
{
  std::mt19937 rng(1);
  int n_ev = 200000;
  // energy spectrum of track segments: 40% thermal, 40% epithermal, 20% fast
  std::vector<double> en(n_ev);
  std::uniform_real_distribution<double> u(0, 1);
  for (auto& e : en) {
    double r = u(rng);
    if (r < 0.4) e = std::pow(10.0, -3 + 3 * u(rng));
    else if (r < 0.8) e = std::pow(10.0, 0 + 5 * u(rng));
    else e = std::pow(10.0, 5 + 2.3 * u(rng));
  }
  struct Case { const char* name; int n_nuc, el_w, inel_w; };
  Case cases[] = {{"fuel (5 nuc, el 3, inel 25)", 5, 3, 25},
                  {"clad (29 nuc, el 3, inel 25)", 29, 3, 25},
                  {"water (3 nuc, el 30, inel 15)", 3, 30, 15}};
  int threads[] = {1, 4};
  std::vector<double> tally(8 * G * 3, 0.0);
  for (auto& c : cases) {
    auto d6 = make<double>(c.n_nuc, 6, c.el_w, c.inel_w, rng);
    auto d3 = make<double>(c.n_nuc, 3, c.el_w, c.inel_w, rng);
    auto f3 = make<float>(c.n_nuc, 3, c.el_w, c.inel_w, rng);
    for (int th : threads) {
      Opts base{false, false, true, false, 6};
      double t_base = run(d6, en, base, tally, th);
      Opts op = base; op.one_pass = true;
      double t_one = run(d6, en, op, tally, th);
      double t_trim = run(d3, en, op, tally, th);
      Opts oh = op; oh.hashed = true;
      double t_hash = run(d3, en, oh, tally, th);
      double t_f32 = run(f3, en, oh, tally, th);
      Opts on = oh; on.flush_atomic = false;
      double t_noat = run(f3, en, on, tally, th);
      printf("%-30s thr %d  ns/event: base %7.0f | +one-pass %7.0f | +trim P2 %7.0f | +hash %7.0f | +float32 %7.0f | -atomics %7.0f\n",
             c.name, th, t_base, t_one, t_trim, t_hash, t_f32, t_noat);
    }
  }
}
