// SPDX-License-Identifier: GPL-2.0-only
// =============================================================================
// ct_core.cpp -- compiled core of the conditional-t and conditional-F null simulations
// (package enrichedrf).  Compiled by R CMD INSTALL; routines are
// registered in R_init_enrichedrf() and called as .Call(C_<name>, ...).
//
// Definitions (identical to the pure-R engine in R/ct.R): per simulated gene,
// group means (left-to-right sum / n), centred squares, pooled SD as one
// sequential sum over group-1 then group-2 columns, Welch t with
// fixed thresholds (|num| < 1e-6 & den < 1e-6 -> t = 0).  The same file holds the block
// CT simulation (residual permutation, ct_block_sim) and the conditional-F core: one-way ANOVA statistics per row, identical to
// anova_rows() in R/conditional.R, with drawing by the same samplers.  Residual
// indices are drawn in R's column-major order with R_unif_index ("sample.int")
// or the exact-uniform lattice mapping ("lattice").  RNG via Rcpp::RNGScope;
// single-threaded.  Floating-point contraction (FMA) is disabled below so that
// the arithmetic follows R's operation order on every platform.  Square roots
// are taken by R's own sqrt() (r_sqrt below), so the engines agree on any R.
// =============================================================================
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize ("fp-contract=off")
#endif
#include <Rcpp.h>
#include <R_ext/Random.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace {

// Replaces x[0..n-1] by their square roots, computed by R's own sqrt().  The last
// bit of a square root depends on the build: on Windows, R <= 4.5 calls the C library
// (x87, double rounding, 1 ulp away from the correctly rounded value in about 1 of
// 4000 cases), and R >= 4.6 uses the correctly rounded compiled operation.  Asking R
// keeps the compiled engines bit-identical to the R engine on every version.
inline void r_sqrt(double* x, R_xlen_t n) {
  if (n < 1) return;
  Rcpp::Shield<SEXP> v(Rf_allocVector(REALSXP, n));
  std::copy(x, x + n, REAL(v));
  Rcpp::Shield<SEXP> call(Rf_lang2(Rf_install("sqrt"), v));
  Rcpp::Shield<SEXP> res(Rf_eval(call, R_BaseEnv));
  std::copy(REAL(res), REAL(res) + n, x);
}

struct Draw {                       // residual-pool index source (0-based)
  int sampler;                      // 0 = R_unif_index, 1 = lattice
  bool lec;                         // lattice: L'Ecuyer-CMRG (true) or Mersenne-Twister (false)
  double L;
  uint64_t m, lim;
  bool off_grid = false;
  Draw(int sampler_, bool lec_, double L_) : sampler(sampler_), lec(lec_), L(L_) {
    const uint64_t K = lec ? 4294967087ULL : 4294967296ULL;
    const uint64_t Li = (uint64_t) L_;
    m = K / Li; lim = m * Li;
  }
  inline std::size_t next() {
    if (sampler == 0) return (std::size_t) R_unif_index(L);
    for (;;) {
      const double U = unif_rand();
      uint64_t y;
      if (lec) {
        const double d = U * 4294967088.0;
        const double k = std::floor(d + 0.5);
        if (std::fabs(d - k) > 1e-3) off_grid = true;          // not k/(m1+1)
        y = (uint64_t) k - 1ULL;                                 // 0 .. m1-1
      } else {
        const double d = U * 4294967296.0;
        const double f = std::floor(d);
        if (d != f && f != 0.0) off_grid = true;                 // only the y = 0 fix-up is off-grid
        y = (uint64_t) f;                                        // 0 .. 2^32-1
      }
      if (y < lim) return (std::size_t) (y / m);                 // accept: exactly m values per index
    }
  }
};

// Fill one group (R rows x n columns, column-major draw order) into buf and
// compute per-row means; then add the centered squares to tot (continuing the
// cbind order) and, optionally, to a separate per-group sum ssg (from 0).
inline void group_pass(const double* u, Draw& dr, int R, int n, const double* s,
                       std::vector<double>& buf, std::vector<double>& mean,
                       std::vector<double>& tot, std::vector<double>* ssg) {
  for (int j = 0; j < n; ++j) {
    double* col = buf.data() + (std::size_t) j * R;
    for (int r = 0; r < R; ++r) col[r] = u[dr.next()] * s[r];
  }
  for (int r = 0; r < R; ++r) mean[r] = 0.0;
  for (int j = 0; j < n; ++j) { const double* col = buf.data() + (std::size_t) j * R; for (int r = 0; r < R; ++r) mean[r] += col[r]; }
  for (int r = 0; r < R; ++r) mean[r] = mean[r] / n;
  if (ssg) for (int r = 0; r < R; ++r) (*ssg)[r] = 0.0;
  for (int j = 0; j < n; ++j) {
    const double* col = buf.data() + (std::size_t) j * R;
    for (int r = 0; r < R; ++r) {
      const double a = col[r] - mean[r];
      const double a2 = a * a;
      tot[r] += a2;
      if (ssg) (*ssg)[r] += a2;
    }
  }
}

// Same as group_pass but with indices supplied by R (1-based, column-major).
inline void group_pass_idx(const double* u, const int* idx, int R, int n, const double* s,
                           std::vector<double>& buf, std::vector<double>& mean,
                           std::vector<double>& tot, std::vector<double>* ssg) {
  for (int j = 0; j < n; ++j) {
    double* col = buf.data() + (std::size_t) j * R;
    const int* ic = idx + (std::size_t) j * R;
    for (int r = 0; r < R; ++r) col[r] = u[ic[r] - 1] * s[r];
  }
  for (int r = 0; r < R; ++r) mean[r] = 0.0;
  for (int j = 0; j < n; ++j) { const double* col = buf.data() + (std::size_t) j * R; for (int r = 0; r < R; ++r) mean[r] += col[r]; }
  for (int r = 0; r < R; ++r) mean[r] = mean[r] / n;
  if (ssg) for (int r = 0; r < R; ++r) (*ssg)[r] = 0.0;
  for (int j = 0; j < n; ++j) {
    const double* col = buf.data() + (std::size_t) j * R;
    for (int r = 0; r < R; ++r) { const double a = col[r] - mean[r]; const double a2 = a * a; tot[r] += a2; if (ssg) (*ssg)[r] += a2; }
  }
}

// welch_t(x1, x2) for R rows, from group means and per-group sums of squares
inline void t_stats(const double* m1, const double* m2, const double* ss1, const double* ss2, int n1, int n2, int R, double* t) {
  std::vector<double> den(R);
  for (int r = 0; r < R; ++r) {
    const double v1 = ss1[r] / (n1 - 1.0), v2 = ss2[r] / (n2 - 1.0);   // rvar
    den[r] = v1 / n1 + v2 / n2;
  }
  r_sqrt(den.data(), R);
  for (int r = 0; r < R; ++r) {
    double num = m1[r] - m2[r], d = den[r];
    if (std::fabs(num) < 1e-6 && d < 1e-6) { num = 0.0; d = 1.0; }     // fixed thresholds
    t[r] = num / d;
  }
}

// Accumulator of R's rowSums() in this R build: R sums in its LDOUBLE type, which is
// long double, or plain double when R was built without it (configure
// --disable-long-double, CRAN's "noLD" check).  The compiler's long double does not
// follow R's configure option, so the choice is read from R when the package is loaded
// (capabilities("long.double"), set by set_rowsums_long_double() from .onLoad()).
// Where long double is no wider than double (e.g. arm64 macOS) both branches agree.
static bool rowsums_long_double = true;

// One-way ANOVA per row of z (R rows x n columns, column-major), identical to
// anova_rows(): class sums left to right, then means; between SS summed over classes
// in order; within SS accumulated in the order and precision rowSums() uses.
struct AnovaWork {
  std::vector<double> cs, tot, nkd, bss, sswd;
  std::vector<long double> ssw;
  AnovaWork(int R, int k) : cs((std::size_t) R * k), tot(R), nkd(k), bss(R), sswd(R), ssw(R) {}
};
inline void anova_pass(const double* z, int R, int n, const int* g, int k, AnovaWork& w, double* F, double* rmse) {
  std::fill(w.cs.begin(), w.cs.end(), 0.0);
  std::fill(w.tot.begin(), w.tot.end(), 0.0);
  std::fill(w.nkd.begin(), w.nkd.end(), 0.0);
  std::fill(w.bss.begin(), w.bss.end(), 0.0);
  std::fill(w.ssw.begin(), w.ssw.end(), 0.0L);
  std::fill(w.sswd.begin(), w.sswd.end(), 0.0);
  for (int j = 0; j < n; ++j) {
    const double* col = z + (std::size_t) j * R;
    double* cs = w.cs.data() + (std::size_t) g[j] * R;
    double* tot = w.tot.data();
    for (int r = 0; r < R; ++r) { cs[r] += col[r]; tot[r] += col[r]; }
    w.nkd[g[j]] += 1.0;
  }
  for (int c = 0; c < k; ++c) { double* cs = w.cs.data() + (std::size_t) c * R; for (int r = 0; r < R; ++r) cs[r] = cs[r] / w.nkd[c]; }
  for (int r = 0; r < R; ++r) w.tot[r] = w.tot[r] / n;
  for (int c = 0; c < k; ++c) {
    const double* cm = w.cs.data() + (std::size_t) c * R;
    const double nc = w.nkd[c];
    for (int r = 0; r < R; ++r) { const double d = cm[r] - w.tot[r]; w.bss[r] += nc * (d * d); }
  }
  for (int j = 0; j < n; ++j) {
    const double* col = z + (std::size_t) j * R;
    const double* cm = w.cs.data() + (std::size_t) g[j] * R;
    if (rowsums_long_double) for (int r = 0; r < R; ++r) { const double a = col[r] - cm[r]; const double a2 = a * a; w.ssw[r] += a2; }
    else                     for (int r = 0; r < R; ++r) { const double a = col[r] - cm[r]; const double a2 = a * a; w.sswd[r] += a2; }
  }
  const double dfb = k - 1.0, dfw = (double) n - k;
  for (int r = 0; r < R; ++r) {
    const double s = rowsums_long_double ? (double) w.ssw[r] : w.sswd[r];
    F[r] = (w.bss[r] / dfb) / (s / dfw);
    rmse[r] = s / dfw;
  }
  r_sqrt(rmse, R);
}
inline void check_groups(const Rcpp::IntegerVector& g, int k, const char* who) {
  for (R_xlen_t i = 0; i < g.size(); ++i) if (g[i] < 0 || g[i] >= k) Rcpp::stop("%s: class index out of range", who);
}

// One block of the block CT: R x n residuals in column-major order, each multiplied by the
// scale of its row.  If the pool is at least as large as the block, the whole pool is
// permuted with the algorithm of R's sample() (all L draws are consumed) and the first N
// values are used; a smaller pool is resampled with replacement.
inline void block_fill(const double* u, std::size_t L, int R, int n, const double* s,
                       std::vector<double>& buf, std::vector<int>& perm) {
  const std::size_t N = (std::size_t) R * n;
  if (L >= N) {
    perm.resize(L);
    for (std::size_t i = 0; i < L; ++i) perm[i] = (int) i;
    std::size_t m = L;
    int r = 0;
    for (std::size_t i = 0; i < L; ++i) {
      const int j = (int) R_unif_index((double) m);
      if (i < N) { buf[i] = u[perm[j]] * s[r]; if (++r == R) r = 0; }
      perm[j] = perm[--m];
    }
  } else {
    int r = 0;
    for (std::size_t i = 0; i < N; ++i) { buf[i] = u[(std::size_t) R_unif_index((double) L)] * s[r]; if (++r == R) r = 0; }
  }
}
// Row means of buf; centred squares added to tot and collected per group in ssg.
inline void block_stats(int R, int n, const std::vector<double>& buf, std::vector<double>& mean,
                        std::vector<double>& tot, std::vector<double>& ssg) {
  std::fill(mean.begin(), mean.end(), 0.0);
  std::fill(ssg.begin(), ssg.end(), 0.0);
  for (int j = 0; j < n; ++j) { const double* col = buf.data() + (std::size_t) j * R; for (int r = 0; r < R; ++r) mean[r] += col[r]; }
  for (int r = 0; r < R; ++r) mean[r] = mean[r] / n;
  for (int j = 0; j < n; ++j) {
    const double* col = buf.data() + (std::size_t) j * R;
    for (int r = 0; r < R; ++r) { const double a = col[r] - mean[r]; const double a2 = a * a; tot[r] += a2; ssg[r] += a2; }
  }
}

} // namespace

extern "C" {

// statistics only, indices supplied by R.  final = 0: returns sp (R);
// final = 1: returns list(t, sp).
SEXP ct_stats_idx(SEXP u_, SEXP idx1_, SEXP idx2_, SEXP R_, SEXP n1_, SEXP n2_, SEXP s_, SEXP final_) {
  BEGIN_RCPP
  Rcpp::NumericVector u(u_), s(s_);
  Rcpp::IntegerVector idx1(idx1_), idx2(idx2_);
  const int R = Rcpp::as<int>(R_), n1 = Rcpp::as<int>(n1_), n2 = Rcpp::as<int>(n2_);
  const bool fin = Rcpp::as<int>(final_) != 0;
  if (idx1.size() != (R_xlen_t) R * n1 || idx2.size() != (R_xlen_t) R * n2 || s.size() != R) Rcpp::stop("ct_stats_idx: dimension mismatch");
  for (R_xlen_t i = 0; i < idx1.size(); ++i) if (idx1[i] < 1 || idx1[i] > u.size()) Rcpp::stop("ct_stats_idx: index out of range");
  for (R_xlen_t i = 0; i < idx2.size(); ++i) if (idx2[i] < 1 || idx2[i] > u.size()) Rcpp::stop("ct_stats_idx: index out of range");
  std::vector<double> buf((std::size_t) R * std::max(n1, n2)), m1(R), m2(R), tot(R, 0.0), ss1(R), ss2(R);
  group_pass_idx(u.begin(), idx1.begin(), R, n1, s.begin(), buf, m1, tot, fin ? &ss1 : nullptr);
  group_pass_idx(u.begin(), idx2.begin(), R, n2, s.begin(), buf, m2, tot, fin ? &ss2 : nullptr);
  Rcpp::NumericVector sp(R);
  for (int r = 0; r < R; ++r) sp[r] = tot[r] / (n1 + n2 - 2.0);
  r_sqrt(sp.begin(), R);
  if (!fin) return sp;
  Rcpp::NumericVector t(R);
  t_stats(m1.data(), m2.data(), ss1.data(), ss2.data(), n1, n2, R, t.begin());
  return Rcpp::List::create(Rcpp::Named("t") = t, Rcpp::Named("sp") = sp);
  END_RCPP
}

// fused sampling + statistics for the nblocks inner calibration blocks
// of one outer iteration.  Returns the pooled SDs, block by block (== unlist of
// the R reference's xsp1 list).  Rows R = 2*nr, scale s = rep(xsps, 2).
SEXP ct_sim_blocks(SEXP u_, SEXP R_, SEXP n1_, SEXP n2_, SEXP s_, SEXP nblocks_, SEXP sampler_, SEXP lec_) {
  BEGIN_RCPP
  Rcpp::NumericVector u(u_), s(s_);
  const int R = Rcpp::as<int>(R_), n1 = Rcpp::as<int>(n1_), n2 = Rcpp::as<int>(n2_), nb = Rcpp::as<int>(nblocks_);
  const int sampler = Rcpp::as<int>(sampler_);
  const bool lec = Rcpp::as<int>(lec_) != 0;
  if (u.size() < 1) Rcpp::stop("ct_sim_blocks: empty residual pool");
  if (s.size() != R) Rcpp::stop("ct_sim_blocks: scale length != rows");
  Rcpp::NumericVector out((R_xlen_t) R * nb);
  std::vector<double> buf((std::size_t) R * std::max(n1, n2)), m1(R), m2(R), tot(R);
  bool off = false;
  {
    Rcpp::RNGScope rng;                                  // GetRNGstate / PutRNGstate
    Draw dr(sampler, lec, (double) u.size());
    for (int b = 0; b < nb; ++b) {
      std::fill(tot.begin(), tot.end(), 0.0);
      group_pass(u.begin(), dr, R, n1, s.begin(), buf, m1, tot, nullptr);
      group_pass(u.begin(), dr, R, n2, s.begin(), buf, m2, tot, nullptr);
      double* o = out.begin() + (std::size_t) b * R;
      for (int r = 0; r < R; ++r) o[r] = tot[r] / (n1 + n2 - 2.0);
      r_sqrt(o, R);
    }
    off = dr.off_grid;
  }
  if (off) Rcpp::stop("lattice sampler: unif_rand() output is not on the expected grid in this R build; use sampler = \"sample.int\"");
  return out;
  END_RCPP
}

// fused final null block (rows R = nr, scale s = xsps): list(t, sp).
SEXP ct_sim_final(SEXP u_, SEXP R_, SEXP n1_, SEXP n2_, SEXP s_, SEXP sampler_, SEXP lec_) {
  BEGIN_RCPP
  Rcpp::NumericVector u(u_), s(s_);
  const int R = Rcpp::as<int>(R_), n1 = Rcpp::as<int>(n1_), n2 = Rcpp::as<int>(n2_);
  const int sampler = Rcpp::as<int>(sampler_);
  const bool lec = Rcpp::as<int>(lec_) != 0;
  if (u.size() < 1) Rcpp::stop("ct_sim_final: empty residual pool");
  if (s.size() != R) Rcpp::stop("ct_sim_final: scale length != rows");
  std::vector<double> buf((std::size_t) R * std::max(n1, n2)), m1(R), m2(R), tot(R, 0.0), ss1(R), ss2(R);
  bool off = false;
  {
    Rcpp::RNGScope rng;
    Draw dr(sampler, lec, (double) u.size());
    group_pass(u.begin(), dr, R, n1, s.begin(), buf, m1, tot, &ss1);
    group_pass(u.begin(), dr, R, n2, s.begin(), buf, m2, tot, &ss2);
    off = dr.off_grid;
  }
  if (off) Rcpp::stop("lattice sampler: unif_rand() output is not on the expected grid in this R build; use sampler = \"sample.int\"");
  Rcpp::NumericVector t(R), sp(R);
  for (int r = 0; r < R; ++r) sp[r] = tot[r] / (n1 + n2 - 2.0);
  r_sqrt(sp.begin(), R);
  t_stats(m1.data(), m2.data(), ss1.data(), ss2.data(), n1, n2, R, t.begin());
  return Rcpp::List::create(Rcpp::Named("t") = t, Rcpp::Named("sp") = sp);
  END_RCPP
}

// CF: F statistics of a matrix built in R (engine "rcpp_idx"): list(F, rmse)
SEXP cf_stats(SEXP z_, SEXP g_, SEXP k_) {
  BEGIN_RCPP
  Rcpp::NumericMatrix z(z_);
  Rcpp::IntegerVector g(g_);
  const int k = Rcpp::as<int>(k_), R = z.nrow(), n = z.ncol();
  if (g.size() != n) Rcpp::stop("cf_stats: length(g) != ncol(z)");
  check_groups(g, k, "cf_stats");
  Rcpp::NumericVector F(R), rmse(R);
  AnovaWork w(R, k);
  anova_pass(z.begin(), R, n, g.begin(), k, w, F.begin(), rmse.begin());
  return Rcpp::List::create(Rcpp::Named("F") = F, Rcpp::Named("rmse") = rmse);
  END_RCPP
}

// CF quantile-regression simulation (engine "rcpp_fused"): R x n residuals drawn with
// replacement in column-major order, times the scales recycled along the rows;
// list(F, rmse), one value per row.
SEXP cf_sim_draw(SEXP u_, SEXP R_, SEXP n_, SEXP s_, SEXP g_, SEXP k_, SEXP sampler_, SEXP lec_) {
  BEGIN_RCPP
  Rcpp::NumericVector u(u_), s(s_);
  Rcpp::IntegerVector g(g_);
  const int R = Rcpp::as<int>(R_), n = Rcpp::as<int>(n_), k = Rcpp::as<int>(k_), sampler = Rcpp::as<int>(sampler_);
  const bool lec = Rcpp::as<int>(lec_) != 0;
  if (u.size() < 1) Rcpp::stop("cf_sim_draw: empty residual pool");
  if (g.size() != n) Rcpp::stop("cf_sim_draw: length(g) != n");
  const int S = (int) s.size();
  if (S < 1 || R % S != 0) Rcpp::stop("cf_sim_draw: scale length must divide the rows");
  check_groups(g, k, "cf_sim_draw");
  std::vector<double> z((std::size_t) R * n);
  bool off = false;
  {
    Rcpp::RNGScope rng;
    Draw dr(sampler, lec, (double) u.size());
    std::size_t p = 0;
    const double* up = u.begin(); const double* sp = s.begin();
    for (int j = 0; j < n; ++j) for (int r = 0; r < R; ++r) z[p++] = up[dr.next()] * sp[r % S];
    off = dr.off_grid;
  }
  if (off) Rcpp::stop("lattice sampler: unif_rand() output is not on the expected grid in this R build; use sampler = \"sample.int\"");
  Rcpp::NumericVector F(R), rmse(R);
  AnovaWork w(R, k);
  anova_pass(z.data(), R, n, g.begin(), k, w, F.begin(), rmse.begin());
  return Rcpp::List::create(Rcpp::Named("F") = F, Rcpp::Named("rmse") = rmse);
  END_RCPP
}

// CF block simulation (engine "rcpp_fused"): reps simulations.  r has its columns
// sorted by class, nk columns per class; in each simulation the cells of each class
// are permuted (the algorithm of R's sample()), filled in column-major order and
// multiplied by the scale of their row.  list(F, rmse), simulation after simulation.
SEXP cf_sim_perm(SEXP r_, SEXP nk_, SEXP s_, SEXP reps_) {
  BEGIN_RCPP
  Rcpp::NumericMatrix rm(r_);
  Rcpp::IntegerVector nk(nk_);
  Rcpp::NumericVector s(s_);
  const int R = rm.nrow(), n = rm.ncol(), k = (int) nk.size(), reps = Rcpp::as<int>(reps_);
  if (s.size() != R) Rcpp::stop("cf_sim_perm: scale length != rows");
  std::vector<int> g(n);
  { int j = 0, tot = 0; for (int c = 0; c < k; ++c) { tot += nk[c]; if (tot > n) Rcpp::stop("cf_sim_perm: class sizes exceed columns"); for (int i = 0; i < nk[c]; ++i) g[j++] = c; }
    if (tot != n) Rcpp::stop("cf_sim_perm: class sizes do not match the columns"); }
  Rcpp::NumericVector F((R_xlen_t) R * reps), rmse((R_xlen_t) R * reps);
  std::vector<double> z((std::size_t) R * n);
  std::vector<int> perm;
  AnovaWork w(R, k);
  const double* rp = rm.begin(); const double* sp = s.begin();
  {
    Rcpp::RNGScope rng;
    for (int b = 0; b < reps; ++b) {
      std::size_t off = 0;
      for (int c = 0; c < k; ++c) {
        const std::size_t N = (std::size_t) R * nk[c];
        perm.resize(N);
        for (std::size_t i = 0; i < N; ++i) perm[i] = (int) i;
        std::size_t m = N;
        for (std::size_t i = 0; i < N; ++i) {
          const int j = (int) R_unif_index((double) m);
          z[off + i] = rp[off + perm[j]] * sp[i % R];
          perm[j] = perm[--m];
        }
        off += N;
      }
      anova_pass(z.data(), R, n, g.data(), k, w, F.begin() + (std::size_t) b * R, rmse.begin() + (std::size_t) b * R);
    }
  }
  return Rcpp::List::create(Rcpp::Named("F") = F, Rcpp::Named("rmse") = rmse);
  END_RCPP
}

// Block CT (engine "rcpp_fused"): nb blocks of R features, group 1 then group 2 in each
// block.  final = 0: pooled SDs, block after block; final = 1: list(t, sp).
SEXP ct_block_sim(SEXP u_, SEXP R_, SEXP n1_, SEXP n2_, SEXP s_, SEXP nb_, SEXP final_) {
  BEGIN_RCPP
  Rcpp::NumericVector u(u_), s(s_);
  const int R = Rcpp::as<int>(R_), n1 = Rcpp::as<int>(n1_), n2 = Rcpp::as<int>(n2_), nb = Rcpp::as<int>(nb_);
  const bool fin = Rcpp::as<int>(final_) != 0;
  if (u.size() < 1) Rcpp::stop("ct_block_sim: empty residual pool");
  if (s.size() != R) Rcpp::stop("ct_block_sim: scale length != rows");
  const R_xlen_t total = (R_xlen_t) R * nb;
  Rcpp::NumericVector sp(total), t(fin ? total : 0);
  const std::size_t L = (std::size_t) u.size();
  std::vector<double> buf((std::size_t) R * std::max(n1, n2)), m1(R), m2(R), tot(R), ss1(R), ss2(R);
  std::vector<int> perm;
  {
    Rcpp::RNGScope rng;
    for (int b = 0; b < nb; ++b) {
      std::fill(tot.begin(), tot.end(), 0.0);
      block_fill(u.begin(), L, R, n1, s.begin(), buf, perm);
      block_stats(R, n1, buf, m1, tot, ss1);
      block_fill(u.begin(), L, R, n2, s.begin(), buf, perm);
      block_stats(R, n2, buf, m2, tot, ss2);
      double* o = sp.begin() + (std::size_t) b * R;
      for (int r = 0; r < R; ++r) o[r] = tot[r] / (n1 + n2 - 2.0);
      r_sqrt(o, R);
      if (fin) t_stats(m1.data(), m2.data(), ss1.data(), ss2.data(), n1, n2, R, t.begin() + (std::size_t) b * R);
    }
  }
  if (!fin) return sp;
  return Rcpp::List::create(Rcpp::Named("t") = t, Rcpp::Named("sp") = sp);
  END_RCPP
}

// Test hook: N residual-pool indices (1-based) from the compiled samplers, for
// comparison with R's sample.int / lattice_index.
SEXP ct_sample_idx(SEXP L_, SEXP N_, SEXP sampler_, SEXP lec_) {
  BEGIN_RCPP
  const double L = Rcpp::as<double>(L_);
  const R_xlen_t N = (R_xlen_t) Rcpp::as<double>(N_);
  Rcpp::IntegerVector out(N);
  bool off = false;
  {
    Rcpp::RNGScope rng;
    Draw dr(Rcpp::as<int>(sampler_), Rcpp::as<int>(lec_) != 0, L);
    for (R_xlen_t i = 0; i < N; ++i) out[i] = (int) dr.next() + 1;
    off = dr.off_grid;
  }
  if (off) Rcpp::stop("lattice sampler: off-grid unif_rand() output");
  return out;
  END_RCPP
}

// Called once from .onLoad() with capabilities("long.double"); see rowsums_long_double.
SEXP set_rowsums_long_double(SEXP x_) {
  rowsums_long_double = Rf_asLogical(x_) == TRUE;
  return Rf_ScalarLogical(rowsums_long_double);
}

static const R_CallMethodDef callMethods[] = {
  {"set_rowsums_long_double", (DL_FUNC) &set_rowsums_long_double, 1},
  {"ct_stats_idx",  (DL_FUNC) &ct_stats_idx,  8},
  {"ct_sim_blocks", (DL_FUNC) &ct_sim_blocks, 8},
  {"ct_sim_final",  (DL_FUNC) &ct_sim_final,  7},
  {"ct_sample_idx", (DL_FUNC) &ct_sample_idx, 4},
  {"ct_block_sim",  (DL_FUNC) &ct_block_sim,  7},
  {"cf_stats",      (DL_FUNC) &cf_stats,      3},
  {"cf_sim_draw",   (DL_FUNC) &cf_sim_draw,   8},
  {"cf_sim_perm",   (DL_FUNC) &cf_sim_perm,   4},
  {NULL, NULL, 0}
};
void R_init_enrichedrf(DllInfo* dll) {
  R_registerRoutines(dll, NULL, callMethods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}

} // extern "C"
