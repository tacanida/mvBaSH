// Gibbs sampler for mvBaSH (Canida et al., 2025, JRSS-C 74:331-351).
//
// Model:  Y ~ MN(X B, I_n (x) Sigma),  B = Z o b,  z_jk = alpha_g gamma_j omega_jk,
//         b_j ~ N_q(0, s2 Sigma),  Sigma ~ IW(nu0, Psi),  s2 ~ IG(a, b),
//         alpha_g ~ Ber(pi_alpha), gamma_j ~ Ber(Phi(A_j' d)), omega_jk ~ Ber(pi_omega).
// That is the paper's model (pattern = 0). The pattern models (pattern = 1, 2, 3;
// docs/derivations.md section 2b) put the prior on the pattern z_j directly:
//         P(z_j = 0) = 1 - pi_gamma_j,  P(z_j = M) = pi_gamma_j p(M)  (M != 0),
// with p(M) a truncated Binomial(pi_omega) (1), w_|M| / choose(q, |M|) with
// w ~ Dirichlet (2), a truncated product of Bernoulli(pi_k), one rate per
// trait (3), or w_|M| prod_{k in M} lambda_k / e_|M|(lambda) (4): the size from
// w, and which traits from weights lambda_k = exp(theta_k), where e_k is the
// elementary symmetric polynomial of degree k. gamma_j = 1(z_j != 0) and omega_j = z_j; the predictor
// step draws z_j from all 2^q patterns at once (section 4.2b) or one trait at
// a time (section 4.2c).
// The slab (section 2c) is b_j ~ N(0, s2 U) with U = Sigma (slab = 0, the
// paper), U = D = diag(S_Y) (1) or U = (1 - lambda) D + lambda S_Y (2), where
// S_Y is the sample covariance of Y, fixed, and lambda has a uniform prior on
// a grid. Everywhere below, Uinv / s2 is the prior precision of b_j.
//
// Every update works on sufficient statistics. The sampler keeps
//   W = X'E = X'Y - X'X B   (p x q)
// up to date. When rows S of B change by Delta, W -= X'X[, S] Delta. So no update
// touches the n x p genotype matrix. The derivation of each step is in
// docs/derivations.md (section numbers below refer to it). The R reference in
// R/reference.R draws random numbers in exactly the same order. The tests use it
// to check this file against a direct (non-incremental) implementation.

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <cmath>
#include <vector>

namespace {

inline double logit(double p) { return std::log(p) - std::log1p(-p); }

// Bernoulli draw from log-odds (stable for any finite or infinite lo).
inline int rbern_lo(double lo) {
  double u = R::unif_rand();
  return u < R::plogis(lo, 0.0, 1.0, 1, 0) ? 1 : 0;
}

inline arma::vec rnorm_vec(arma::uword k) {
  arma::vec z(k);
  for (arma::uword i = 0; i < k; ++i) z[i] = R::norm_rand();
  return z;
}

// Gaussian in canonical form N(P^{-1} h, P^{-1}). With P = U'U:
//   mean = U^{-1} U'^{-1} h,  quad = h' P^{-1} h,  logdet = log|P|.
// The log marginal likelihood contribution of a block of b (sec. 4.2) is
// 0.5 * quad - 0.5 * logdet, up to terms that do not involve z.
struct Gauss {
  arma::mat U;
  arma::vec mean;
  double quad;
  double logdet;
};

inline void gauss_prec(const arma::mat& P, const arma::vec& h, Gauss& g) {
  if (!arma::chol(g.U, P)) {
    Rcpp::stop("Cholesky factorization failed (precision not positive definite).");
  }
  arma::vec y = arma::solve(arma::trimatl(g.U.t()), h);
  g.mean = arma::solve(arma::trimatu(g.U), y);
  g.quad = arma::dot(y, y);
  g.logdet = 2.0 * arma::accu(arma::log(g.U.diag()));
}

inline double gauss_lml(const Gauss& g) { return 0.5 * g.quad - 0.5 * g.logdet; }

inline arma::vec gauss_draw(const Gauss& g) {
  arma::vec z = rnorm_vec(g.U.n_rows);
  return g.mean + arma::solve(arma::trimatu(g.U), z);
}

struct Data {
  int n, p, q, G, r;
  arma::mat XtX, XtY, YtY, AMAT;
  arma::vec dXtX;
  arma::uvec group;                  // 0-based group of each predictor
  std::vector<arma::uvec> members;   // predictors in each group
  std::vector<bool> singleton;
};

struct Priors {
  int slab;           // 0 = sigma, 1 = diag, 2 = mix
  arma::mat slab_cov; // S_Y (slab > 0)
  arma::vec lambda_grid;
  int pattern;        // 0 = paper, 1 = independent, 2 = size, 3 = trait, 4 = size_trait
  double trait_sd;    // prior sd tau of theta_k (pattern = 4)
  double size_conc;   // Dirichlet concentration of the size weights (pattern = 2)
  double s2_a, s2_b, pa_a, pa_b, po_a, po_b, nu0;
  arma::vec d_mean, d_var;
  arma::mat Psi;
};

struct State {
  arma::mat b, B, W, Sigma, Omega, omega;
  arma::vec alpha, gamma, d, chi, pi_gamma;
  double s2, pi_alpha, pi_omega;
  double lambda;        // slab mixing weight (slab = 2)
  arma::mat U, Uinv;    // slab covariance shape and its inverse (derived, not stored)
  arma::vec w;          // size weights (pattern = 2)
  arma::vec pt;         // trait rates pi_k (pattern = 3)
  arma::vec th;         // log trait weights theta_k (pattern = 4)
  arma::mat rb_sum;     // running sum of pattern probabilities, p x 2^q (pattern > 0)
  double rb_n;          // number of iterations in rb_sum
};

Data read_data(const Rcpp::List& L) {
  Data d;
  d.XtX = Rcpp::as<arma::mat>(L["XtX"]);
  d.XtY = Rcpp::as<arma::mat>(L["XtY"]);
  d.YtY = Rcpp::as<arma::mat>(L["YtY"]);
  d.AMAT = Rcpp::as<arma::mat>(L["AMAT"]);
  d.n = Rcpp::as<int>(L["n"]);
  d.p = d.XtX.n_rows;
  d.q = d.XtY.n_cols;
  d.r = d.AMAT.n_cols;
  d.dXtX = d.XtX.diag();
  arma::ivec g = Rcpp::as<arma::ivec>(L["group0"]);
  d.group = arma::conv_to<arma::uvec>::from(g);
  d.G = Rcpp::as<int>(L["G"]);
  d.members.resize(d.G);
  d.singleton.resize(d.G);
  for (int k = 0; k < d.G; ++k) {
    d.members[k] = arma::find(d.group == static_cast<arma::uword>(k));
    d.singleton[k] = d.members[k].n_elem == 1;
  }
  return d;
}

Priors read_priors(const Rcpp::List& L) {
  Priors pr;
  arma::vec s2 = Rcpp::as<arma::vec>(L["s2"]);
  arma::vec pa = Rcpp::as<arma::vec>(L["pi_alpha"]);
  arma::vec po = Rcpp::as<arma::vec>(L["pi_omega"]);
  pr.s2_a = s2[0]; pr.s2_b = s2[1];
  pr.pa_a = pa[0]; pr.pa_b = pa[1];
  pr.po_a = po[0]; pr.po_b = po[1];
  pr.d_mean = Rcpp::as<arma::vec>(L["d_mean"]);
  pr.d_var = Rcpp::as<arma::vec>(L["d_var"]);
  pr.nu0 = Rcpp::as<double>(L["Sigma_df"]);
  pr.Psi = Rcpp::as<arma::mat>(L["Sigma_scale"]);
  pr.pattern = L.containsElementNamed("pattern") ? Rcpp::as<int>(L["pattern"]) : 0;
  pr.slab = L.containsElementNamed("slab") ? Rcpp::as<int>(L["slab"]) : 0;
  if (pr.slab > 0) {
    pr.slab_cov = Rcpp::as<arma::mat>(L["slab_cov"]);
    pr.lambda_grid = Rcpp::as<arma::vec>(L["lambda_grid"]);
  }
  pr.size_conc = L.containsElementNamed("size_conc") ? Rcpp::as<double>(L["size_conc"]) : 1.0;
  pr.trait_sd = L.containsElementNamed("trait_sd") ? Rcpp::as<double>(L["trait_sd"]) : 2.0;
  return pr;
}

State read_state(const Rcpp::List& L) {
  State s;
  s.b = Rcpp::as<arma::mat>(L["b"]);
  s.B = Rcpp::as<arma::mat>(L["B"]);
  s.W = Rcpp::as<arma::mat>(L["W"]);
  s.Sigma = Rcpp::as<arma::mat>(L["Sigma"]);
  s.Omega = Rcpp::as<arma::mat>(L["Omega"]);
  s.omega = Rcpp::as<arma::mat>(L["omega"]);
  s.alpha = Rcpp::as<arma::vec>(L["alpha"]);
  s.gamma = Rcpp::as<arma::vec>(L["gamma"]);
  s.d = Rcpp::as<arma::vec>(L["d"]);
  s.chi = Rcpp::as<arma::vec>(L["chi"]);
  s.pi_gamma = Rcpp::as<arma::vec>(L["pi_gamma"]);
  s.s2 = Rcpp::as<double>(L["s2"]);
  s.pi_alpha = Rcpp::as<double>(L["pi_alpha"]);
  s.pi_omega = Rcpp::as<double>(L["pi_omega"]);
  const arma::uword q = s.b.n_cols;
  if (L.containsElementNamed("w")) {
    s.w = Rcpp::as<arma::vec>(L["w"]);
  } else {
    s.w = arma::vec(q, arma::fill::value(1.0 / q));
  }
  if (L.containsElementNamed("pi_trait")) {
    s.pt = Rcpp::as<arma::vec>(L["pi_trait"]);
  } else {
    s.pt = arma::vec(q, arma::fill::value(s.pi_omega));
  }
  if (L.containsElementNamed("theta_trait")) {
    s.th = Rcpp::as<arma::vec>(L["theta_trait"]);
  } else {
    s.th = arma::vec(q, arma::fill::zeros);
  }
  if (L.containsElementNamed("rb_sum")) s.rb_sum = Rcpp::as<arma::mat>(L["rb_sum"]);
  s.rb_n = L.containsElementNamed("rb_n") ? Rcpp::as<double>(L["rb_n"]) : 0.0;
  s.lambda = L.containsElementNamed("lambda") ? Rcpp::as<double>(L["lambda"]) : 1.0;
  return s;
}

// Slab covariance shape U for slab = 1, 2 at mixing weight lambda.
inline arma::mat slab_U(const Priors& pr, double lambda) {
  arma::mat D = arma::diagmat(pr.slab_cov.diag());
  if (pr.slab == 1) return D;
  return (1.0 - lambda) * D + lambda * pr.slab_cov;
}

// Keep s.U and s.Uinv in sync with Sigma (slab = 0) or lambda (slab = 2).
inline void set_slab(const Priors& pr, State& s) {
  if (pr.slab == 0) {
    s.U = s.Sigma;
    s.Uinv = s.Omega;
  } else {
    s.U = slab_U(pr, s.lambda);
    s.Uinv = arma::inv_sympd(0.5 * (s.U + s.U.t()));
    s.Uinv = 0.5 * (s.Uinv + s.Uinv.t());
  }
}

Rcpp::List write_state(const State& s) {
  return Rcpp::List::create(
    Rcpp::Named("b") = s.b, Rcpp::Named("B") = s.B, Rcpp::Named("W") = s.W,
    Rcpp::Named("Sigma") = s.Sigma, Rcpp::Named("Omega") = s.Omega,
    Rcpp::Named("omega") = s.omega,
    Rcpp::Named("alpha") = Rcpp::NumericVector(s.alpha.begin(), s.alpha.end()),
    Rcpp::Named("gamma") = Rcpp::NumericVector(s.gamma.begin(), s.gamma.end()),
    Rcpp::Named("d") = Rcpp::NumericVector(s.d.begin(), s.d.end()),
    Rcpp::Named("chi") = Rcpp::NumericVector(s.chi.begin(), s.chi.end()),
    Rcpp::Named("pi_gamma") = Rcpp::NumericVector(s.pi_gamma.begin(), s.pi_gamma.end()),
    Rcpp::Named("s2") = s.s2, Rcpp::Named("pi_alpha") = s.pi_alpha,
    Rcpp::Named("pi_omega") = s.pi_omega, Rcpp::Named("lambda") = s.lambda,
    Rcpp::Named("w") = Rcpp::NumericVector(s.w.begin(), s.w.end()),
    Rcpp::Named("pi_trait") = Rcpp::NumericVector(s.pt.begin(), s.pt.end()),
    Rcpp::Named("theta_trait") = Rcpp::NumericVector(s.th.begin(), s.th.end()),
    Rcpp::Named("rb_sum") = s.rb_sum, Rcpp::Named("rb_n") = s.rb_n);
}

// Replace rows S of B by Bnew and keep W = X'Y - X'X B in sync.
inline void set_rows(const Data& d, State& s, const arma::uvec& S, const arma::mat& Bnew) {
  arma::mat Delta = Bnew - s.B.rows(S);
  if (arma::any(arma::vectorise(Delta) != 0.0)) {
    s.W -= d.XtX.cols(S) * Delta;
    s.B.rows(S) = Bnew;
  }
}

inline void set_row(const Data& d, State& s, arma::uword j, const arma::rowvec& Bj) {
  arma::rowvec Delta = Bj - s.B.row(j);
  if (arma::any(Delta != 0.0)) {
    s.W -= d.XtX.col(j) * Delta;
    s.B.row(j) = Bj;
  }
}

// Section 4.1: full conditional of row j of b given z_j and everything else.
//   P = x_j'x_j (Omega o z z') + Uinv / s2,   h = z o (Omega r),
// with r = X_j' (Y - X_{-j} B_{-j}) = W_j' + x_j'x_j B_j'.
inline void row_system(const Data& d, const State& s, arma::uword j, const arma::vec& z,
                       const arma::vec& Omr, Gauss& g) {
  arma::mat P = d.dXtX[j] * (s.Omega % (z * z.t())) + s.Uinv / s.s2;
  arma::vec h = z % Omr;
  gauss_prec(P, h, g);
}

// Section 4.3: rows S of b jointly given Z_S (m x q). vec ordering is row-major
// (predictor a, trait k) -> a * q + k.
inline void group_system(const Data& d, const State& s, const arma::uvec& S,
                         const arma::mat& ZS, Gauss& g) {
  const arma::uword m = S.n_elem, q = d.q;
  arma::mat GSS = d.XtX.submat(S, S);
  arma::mat R = s.W.rows(S) + GSS * s.B.rows(S);   // row a: x_a' (Y - X_{-S} B_{-S})
  arma::mat OmR = R * s.Omega;
  arma::mat P(m * q, m * q, arma::fill::zeros);
  arma::vec h(m * q);
  for (arma::uword a = 0; a < m; ++a) {
    arma::vec za = ZS.row(a).t();
    h.subvec(a * q, a * q + q - 1) = za % OmR.row(a).t();
    for (arma::uword c = 0; c < m; ++c) {
      arma::vec zc = ZS.row(c).t();
      arma::mat blk = GSS(a, c) * (s.Omega % (za * zc.t()));
      if (a == c) blk += s.Uinv / s.s2;
      P.submat(a * q, c * q, a * q + q - 1, c * q + q - 1) = blk;
    }
  }
  gauss_prec(P, h, g);
}

// Prior draw of one row of b: N(0, s2 U) = N(0, (Uinv/s2)^{-1}).
inline arma::vec prior_row(const arma::mat& Uprior) {
  arma::vec z = rnorm_vec(Uprior.n_rows);
  return arma::solve(arma::trimatu(Uprior), z);
}

// Change in the log-likelihood when rows S of B move by Delta (section 4.4):
//   tr(Omega Delta' W_S) - 0.5 tr(Omega Delta' X_S'X_S Delta).
inline double dloglik(const arma::mat& WS, const arma::mat& GSS, const arma::mat& Omega,
                      const arma::mat& Delta) {
  return arma::accu((WS * Omega) % Delta) - 0.5 * arma::accu((GSS * Delta * Omega) % Delta);
}

// ---------------------------------------------------------------------------
// Pattern models (pattern > 0): joint draw of z_j over all 2^q patterns
// ---------------------------------------------------------------------------
inline int popcount(int m) {
  int k = 0;
  for (; m; m >>= 1) k += m & 1;
  return k;
}

inline arma::vec pattern_bits(int m, int q) {
  arma::vec z(q);
  for (int k = 0; k < q; ++k) z[k] = (m >> k) & 1;
  return z;
}

// log(1 - (1 - p)^q), the log probability that a Binomial(q, p) pattern is non-empty.
inline double log_nonempty(double p, int q) {
  return std::log(-std::expm1(q * std::log1p(-p)));
}

// log(1 - prod_k (1 - p_k)), the log probability that a product-Bernoulli
// pattern with trait rates p is non-empty.
inline double log_nonempty_trait(const arma::vec& p) {
  double l0 = 0.0;
  for (arma::uword k = 0; k < p.n_elem; ++k) l0 += std::log1p(-p[k]);
  return std::log(-std::expm1(l0));
}

// log p(M | z != 0) of pattern z under the trait rates (pattern = 3):
// sum_k z_k log p_k + (1 - z_k) log(1 - p_k) - log(1 - prod_k (1 - p_k)).
inline double trait_logprior(const arma::vec& p, const arma::vec& z, double lz) {
  double l = -lz;
  for (arma::uword k = 0; k < p.n_elem; ++k) l += z[k] == 1.0 ? std::log(p[k]) : std::log1p(-p[k]);
  return l;
}

// log e_r(lambda), r = 0..n, of lambda = exp(theta): the elementary symmetric
// polynomials, by e_r <- e_r + lambda_i e_{r-1}, on lambda / max(lambda) to
// avoid overflow.
inline arma::vec log_esym(const arma::vec& theta) {
  const arma::uword n = theta.n_elem;
  arma::vec e(n + 1, arma::fill::zeros);
  e[0] = 1.0;
  if (n == 0) return arma::log(e);
  const double tm = theta.max();
  for (arma::uword i = 0; i < n; ++i) {
    const double l = std::exp(theta[i] - tm);
    for (arma::uword r = i + 1; r >= 1; --r) e[r] += l * e[r - 1];
  }
  arma::vec out(n + 1);
  for (arma::uword r = 0; r <= n; ++r) out[r] = std::log(e[r]) + r * tm;
  return out;
}

// log p(M | z != 0) under pattern = 4: log w_k + sum_{i in M} theta_i - log e_k.
inline double size_trait_logprior(const arma::vec& w, const arma::vec& th, const arma::vec& z,
                                  const arma::vec& le) {
  int k = 0;
  double l = 0.0;
  for (arma::uword i = 0; i < z.n_elem; ++i) {
    if (z[i] == 1.0) { ++k; l += th[i]; }
  }
  return std::log(w[k - 1]) + l - le[k];
}

// Per-sweep quantities shared by all predictors (Sigma, s2 and the pattern
// prior are fixed during the selection block). Index m = 1..2^q - 1 is the
// pattern with trait k in it when bit k of m is set.
struct PatternCache {
  int q = 0, K = 0;
  std::vector<arma::uvec> idx;
  std::vector<arma::mat> OmMM, VinvMM;
  arma::vec half_ldV, logprior, prior;
};

void init_pattern_cache(int q, PatternCache& pc) {
  pc.q = q;
  pc.K = 1 << q;
  pc.idx.assign(pc.K, arma::uvec());
  for (int m = 1; m < pc.K; ++m) {
    std::vector<arma::uword> v;
    for (int k = 0; k < q; ++k) if ((m >> k) & 1) v.push_back(k);
    pc.idx[m] = arma::uvec(v);
  }
  pc.OmMM.assign(pc.K, arma::mat());
  pc.VinvMM.assign(pc.K, arma::mat());
  pc.half_ldV.zeros(pc.K);
  pc.logprior.zeros(pc.K);
  pc.prior.zeros(pc.K);
}

// log p(M | z != 0) of every non-empty pattern (section 2b).
void pattern_logprior(const State& s, const Priors& pr, PatternCache& pc) {
  const int q = pc.q;
  if (pr.pattern == 3) {
    const double lz = log_nonempty_trait(s.pt);
    for (int m = 1; m < pc.K; ++m) {
      pc.logprior[m] = trait_logprior(s.pt, pattern_bits(m, q), lz);
      pc.prior[m] = std::exp(pc.logprior[m]);
    }
    return;
  }
  if (pr.pattern == 4) {
    const arma::vec le = log_esym(s.th);
    for (int m = 1; m < pc.K; ++m) {
      pc.logprior[m] = size_trait_logprior(s.w, s.th, pattern_bits(m, q), le);
      pc.prior[m] = std::exp(pc.logprior[m]);
    }
    return;
  }
  const double lz = pr.pattern == 1 ? log_nonempty(s.pi_omega, q) : 0.0;
  for (int m = 1; m < pc.K; ++m) {
    const int k = popcount(m);
    pc.logprior[m] = pr.pattern == 1
      ? k * std::log(s.pi_omega) + (q - k) * std::log1p(-s.pi_omega) - lz
      : std::log(s.w[k - 1]) - R::lchoose(q, k);
    pc.prior[m] = std::exp(pc.logprior[m]);
  }
}

// Slab covariance blocks V_MM = s2 U_MM and their inverses.
void pattern_slab(const State& s, PatternCache& pc) {
  for (int m = 1; m < pc.K; ++m) {
    const arma::uvec& M = pc.idx[m];
    pc.OmMM[m] = s.Omega.submat(M, M);
    arma::mat V = s.s2 * s.U.submat(M, M);
    pc.VinvMM[m] = arma::inv_sympd(0.5 * (V + V.t()));
    pc.half_ldV[m] = 0.5 * arma::log_det_sympd(V);
  }
}

// Section 4.2b: log marginal likelihood of pattern m for a row with
// Omr = Omega r and cj = x_j'x_j, with b_j integrated out and l(0) = 0:
//   l(M) = 0.5 h_M' P_M^{-1} h_M - 0.5 log|P_M| - 0.5 log|V_MM|,
//   P_M = cj Omega_MM + V_MM^{-1},  h_M = (Omega r)_M.
inline double pattern_lml(const PatternCache& pc, int m, const arma::vec& Omr, double cj) {
  const arma::uvec& M = pc.idx[m];
  arma::vec h = Omr.elem(M);
  arma::mat U;
  if (!arma::chol(U, cj * pc.OmMM[m] + pc.VinvMM[m])) {
    Rcpp::stop("Cholesky factorization failed in the pattern step.");
  }
  arma::vec y = arma::solve(arma::trimatl(U.t()), h);
  return 0.5 * arma::dot(y, y) - arma::accu(arma::log(U.diag())) - pc.half_ldV[m];
}

// Categorical draw from unnormalized log weights lw (one uniform, inverse CDF
// in index order). On return lw holds the normalized probabilities.
inline int draw_categorical(arma::vec& lw) {
  lw = arma::exp(lw - lw.max());
  lw /= arma::accu(lw);
  const double u = R::unif_rand();
  double cum = 0.0;
  for (arma::uword m = 0; m < lw.n_elem; ++m) {
    cum += lw[m];
    if (u < cum) return static_cast<int>(m);
  }
  return static_cast<int>(lw.n_elem) - 1;
}

// A pattern from its prior p(M | z != 0) (one uniform).
inline int draw_prior_pattern(const PatternCache& pc) {
  const double u = R::unif_rand();
  double cum = 0.0;
  for (int m = 1; m < pc.K; ++m) {
    cum += pc.prior[m];
    if (u < cum) return m;
  }
  return pc.K - 1;
}

// P(|z_j| = k | z_j != 0), k = 1..q (defined with the hyperparameter updates).
arma::rowvec size_prob(const State& s, const Priors& pr, int q);

// log p(M | z != 0) for a non-empty pattern z of size k (cache-free, section 4.2c).
inline double pattern_logprior_z(const State& s, const Priors& pr, int q, const arma::vec& z,
                                 int k) {
  if (pr.pattern == 3) return trait_logprior(s.pt, z, log_nonempty_trait(s.pt));
  if (pr.pattern == 4) return size_trait_logprior(s.w, s.th, z, log_esym(s.th));
  if (pr.pattern == 1) {
    return k * std::log(s.pi_omega) + (q - k) * std::log1p(-s.pi_omega) -
           log_nonempty(s.pi_omega, q);
  }
  return std::log(s.w[k - 1]) - R::lchoose(q, k);
}

// A pattern from p(M | z != 0) without enumerating patterns (section 4.2c):
// the size from P(|z| = k) with one uniform, then a uniformly random subset of
// that size, one uniform per trait drawn. For the trait rates (pattern = 3),
// trait by trait with one uniform each: until the first trait is in, trait k
// is in with probability p_k / (1 - prod_{l >= k} (1 - p_l)), and after that
// with probability p_k.
arma::vec draw_prior_pattern_direct(const State& s, const Priors& pr, int q) {
  if (pr.pattern == 3) {
    arma::vec z(q, arma::fill::zeros);
    arma::vec tail0(q + 1, arma::fill::zeros);  // log prod_{l >= k} (1 - p_l)
    for (int k = q - 1; k >= 0; --k) tail0[k] = tail0[k + 1] + std::log1p(-s.pt[k]);
    bool any = false;
    for (int k = 0; k < q; ++k) {
      const double pk = any ? s.pt[k] : s.pt[k] / (-std::expm1(tail0[k]));
      if (R::unif_rand() < pk) {
        z[k] = 1.0;
        any = true;
      }
    }
    return z;
  }
  const arma::rowvec sp = size_prob(s, pr, q);
  const double u = R::unif_rand();
  int k = q;
  double cum = 0.0;
  for (int kk = 1; kk <= q; ++kk) {
    cum += sp[kk - 1];
    if (u < cum) { k = kk; break; }
  }
  std::vector<int> pool(q);
  for (int i = 0; i < q; ++i) pool[i] = i;
  arma::vec z(q, arma::fill::zeros);
  if (pr.pattern == 4) {
    // Which k traits: trait by trait with one uniform each. With r traits
    // still to choose from traits i..q-1, trait i is in with probability
    // lambda_i e_{r-1}(lambda_{i+1..}) / e_r(lambda_{i..}).
    const double tm = s.th.max();
    arma::vec l = arma::exp(s.th - tm);
    arma::mat E(q + 1, q + 1, arma::fill::zeros);  // E(i, r) = e_r(l_i..l_{q-1})
    E(q, 0) = 1.0;
    for (int i = q - 1; i >= 0; --i) {
      E(i, 0) = 1.0;
      for (int r = 1; r <= q - i; ++r) E(i, r) = E(i + 1, r) + l[i] * E(i + 1, r - 1);
    }
    arma::vec z(q, arma::fill::zeros);
    int r = k;
    for (int i = 0; i < q; ++i) {
      const double pin = r == 0 ? 0.0 : l[i] * E(i + 1, r - 1) / E(i, r);
      if (R::unif_rand() < pin) {
        z[i] = 1.0;
        --r;
      }
    }
    return z;
  }
  for (int i = 0; i < k; ++i) {
    int r = static_cast<int>(std::floor(R::unif_rand() * (q - i)));
    if (r > q - i - 1) r = q - i - 1;
    z[pool[r]] = 1.0;
    pool.erase(pool.begin() + r);
  }
  return z;
}

// ---------------------------------------------------------------------------
// Selection block, partially collapsed sampler (sampler = "collapsed")
// ---------------------------------------------------------------------------
void collapsed_block(const Data& d, State& s, const Priors& pr, int max_block,
                     const PatternCache& pc, bool accumulate, bool single) {
  const int q = d.q;
  const double logdetUinv = arma::log_det_sympd(s.Uinv);
  const double lml_zero_row = -0.5 * (logdetUinv - q * std::log(s.s2));
  arma::mat Uprior = arma::chol(s.Uinv / s.s2);
  Gauss g;

  // (alpha_g, b_S) for every non-singleton group (section 4.3).
  const double lo_pa = logit(s.pi_alpha);
  for (int k = 0; k < d.G; ++k) {
    if (d.singleton[k]) continue;
    const arma::uvec& S = d.members[k];
    const arma::uword m = S.n_elem;
    arma::mat ZS = s.omega.rows(S);
    ZS.each_col() %= s.gamma.elem(S);
    if (static_cast<int>(m * q) > max_block) {
      // Too large to integrate b_S: alpha_g given b (section 4.4).
      arma::mat Bon = ZS % s.b.rows(S);
      arma::mat GSS = d.XtX.submat(S, S);
      arma::mat WS = s.W.rows(S);
      double lo = lo_pa + dloglik(WS, GSS, s.Omega, Bon - s.B.rows(S)) -
                  dloglik(WS, GSS, s.Omega, -s.B.rows(S));
      s.alpha[k] = rbern_lo(lo);
      set_rows(d, s, S, s.alpha[k] * Bon);
      continue;
    }
    group_system(d, s, S, ZS, g);
    double lo = lo_pa + gauss_lml(g) - m * lml_zero_row;
    s.alpha[k] = rbern_lo(lo);
    if (s.alpha[k] == 1) {
      arma::vec v = gauss_draw(g);
      for (arma::uword a = 0; a < m; ++a) s.b.row(S[a]) = v.subvec(a * q, a * q + q - 1).t();
      set_rows(d, s, S, ZS % s.b.rows(S));
    } else {
      for (arma::uword a = 0; a < m; ++a) s.b.row(S[a]) = prior_row(Uprior).t();
      set_rows(d, s, S, arma::zeros<arma::mat>(m, q));
    }
  }

  // (gamma_j, omega_j., b_j) for every predictor (section 4.2).
  const double lo_po = logit(s.pi_omega);
  for (int j = 0; j < d.p; ++j) {
    const double aj = s.alpha[d.group[j]];
    arma::vec r = s.W.row(j).t() + d.dXtX[j] * s.B.row(j).t();
    arma::vec Omr = s.Omega * r;
    const double lo_pg = logit(s.pi_gamma[j]);
    arma::vec om = s.omega.row(j).t();
    if (pr.pattern > 0 && single) {
      // Section 4.2c: z_j one trait at a time. The empty pattern is
      // "excluded", with prior 1 - pi_gamma_j.
      if (aj == 0) {
        s.gamma[j] = rbern_lo(lo_pg);
        om.zeros();
        if (s.gamma[j] == 1) om = draw_prior_pattern_direct(s, pr, q);
      } else {
        const double l_ex = std::log1p(-s.pi_gamma[j]), l_in = std::log(s.pi_gamma[j]);
        auto lprior = [&](const arma::vec& z) {
          const int k = static_cast<int>(arma::accu(z));
          return k == 0 ? l_ex : l_in + pattern_logprior_z(s, pr, q, z, k);
        };
        auto lml = [&](const arma::vec& z) {
          if (arma::accu(z) == 0.0) return 0.0;
          row_system(d, s, j, z, Omr, g);
          return gauss_lml(g) - lml_zero_row;
        };
        arma::vec zc = s.gamma[j] * om;
        double l_cur = lml(zc);
        for (int k = 0; k < q; ++k) {
          arma::vec alt = zc;
          alt[k] = 1.0 - zc[k];
          const double l_alt = lml(alt);
          const bool on = zc[k] == 1.0;
          const double lo = on ? lprior(zc) + l_cur - lprior(alt) - l_alt
                               : lprior(alt) + l_alt - lprior(zc) - l_cur;
          const int newk = rbern_lo(lo);
          if (newk != static_cast<int>(zc[k])) {
            zc = alt;
            l_cur = l_alt;
          }
        }
        s.gamma[j] = arma::accu(zc) > 0.0 ? 1.0 : 0.0;
        om = zc;
      }
    } else if (pr.pattern > 0) {
      // Section 4.2b: z_j from all 2^q patterns at once.
      if (aj == 0) {
        s.gamma[j] = rbern_lo(lo_pg);
        om.zeros();
        if (s.gamma[j] == 1) om = pattern_bits(draw_prior_pattern(pc), q);
        if (accumulate) s.rb_sum(j, 0) += 1.0;
      } else {
        arma::vec lw(pc.K);
        lw[0] = std::log1p(-s.pi_gamma[j]);
        const double lpg = std::log(s.pi_gamma[j]);
        for (int m = 1; m < pc.K; ++m) lw[m] = lpg + pc.logprior[m] + pattern_lml(pc, m, Omr, d.dXtX[j]);
        const int m = draw_categorical(lw);
        s.gamma[j] = m > 0 ? 1.0 : 0.0;
        om = pattern_bits(m, q);
        if (accumulate) s.rb_sum.row(j) += lw.t();
      }
    } else if (aj == 0) {
      s.gamma[j] = rbern_lo(lo_pg);
      for (int k = 0; k < q; ++k) om[k] = rbern_lo(lo_po);
    } else {
      row_system(d, s, j, om, Omr, g);
      double lml_on = gauss_lml(g);
      s.gamma[j] = rbern_lo(lo_pg + lml_on - lml_zero_row);
      if (s.gamma[j] == 0) {
        for (int k = 0; k < q; ++k) om[k] = rbern_lo(lo_po);
      } else {
        double lml_cur = lml_on;
        for (int k = 0; k < q; ++k) {
          arma::vec alt = om;
          alt[k] = 1.0 - om[k];
          row_system(d, s, j, alt, Omr, g);
          double lml_alt = gauss_lml(g);
          double lml1 = om[k] == 1 ? lml_cur : lml_alt;
          double lml0 = om[k] == 1 ? lml_alt : lml_cur;
          int newk = rbern_lo(lo_po + lml1 - lml0);
          if (newk != om[k]) {
            om[k] = newk;
            lml_cur = lml_alt;
          }
        }
      }
    }
    s.omega.row(j) = om.t();
    arma::vec z = (aj * s.gamma[j]) * om;
    row_system(d, s, j, z, Omr, g);
    s.b.row(j) = gauss_draw(g).t();
    set_row(d, s, j, (z % s.b.row(j).t()).t());
  }
}

// ---------------------------------------------------------------------------
// Selection block, conditional sampler of the paper (sampler = "conditional")
// b | Z, then alpha, gamma, omega | b (Kuo and Mallick, 1998).
// ---------------------------------------------------------------------------
void conditional_block(const Data& d, State& s, const Priors& pr) {
  const int q = d.q;
  Gauss g;
  // b rows (section 4.1).
  for (int j = 0; j < d.p; ++j) {
    arma::vec z = (s.alpha[d.group[j]] * s.gamma[j]) * s.omega.row(j).t();
    arma::vec r = s.W.row(j).t() + d.dXtX[j] * s.B.row(j).t();
    row_system(d, s, j, z, s.Omega * r, g);
    s.b.row(j) = gauss_draw(g).t();
    set_row(d, s, j, (z % s.b.row(j).t()).t());
  }
  // alpha_g (section 4.4).
  const double lo_pa = logit(s.pi_alpha);
  for (int k = 0; k < d.G; ++k) {
    if (d.singleton[k]) continue;
    const arma::uvec& S = d.members[k];
    arma::mat ZS = s.omega.rows(S);
    ZS.each_col() %= s.gamma.elem(S);
    arma::mat Bon = ZS % s.b.rows(S);
    arma::mat GSS = d.XtX.submat(S, S);
    arma::mat WS = s.W.rows(S);
    double lo = lo_pa + dloglik(WS, GSS, s.Omega, Bon - s.B.rows(S)) -
                dloglik(WS, GSS, s.Omega, -s.B.rows(S));
    s.alpha[k] = rbern_lo(lo);
    set_rows(d, s, S, s.alpha[k] * Bon);
  }
  // gamma_j.
  for (int j = 0; j < d.p; ++j) {
    arma::mat Wj = s.W.row(j);
    arma::mat Gjj(1, 1);
    Gjj(0, 0) = d.dXtX[j];
    arma::rowvec Bon = s.alpha[d.group[j]] * (s.omega.row(j) % s.b.row(j));
    double lo = logit(s.pi_gamma[j]) + dloglik(Wj, Gjj, s.Omega, Bon - s.B.row(j)) -
                dloglik(Wj, Gjj, s.Omega, -s.B.row(j));
    s.gamma[j] = rbern_lo(lo);
    set_row(d, s, j, s.gamma[j] * Bon);
  }
  // omega_jk.
  const double lo_po = logit(s.pi_omega);
  for (int j = 0; j < d.p; ++j) {
    const double ag = s.alpha[d.group[j]] * s.gamma[j];
    for (int k = 0; k < q; ++k) {
      const double WOm = arma::dot(s.W.row(j), s.Omega.col(k));
      const double c = 0.5 * d.dXtX[j] * s.Omega(k, k);
      const double don = ag * s.b(j, k) - s.B(j, k);
      const double doff = -s.B(j, k);
      double lo = lo_po + (don * WOm - c * don * don) - (doff * WOm - c * doff * doff);
      s.omega(j, k) = rbern_lo(lo);
      arma::rowvec Bj = s.B.row(j);
      Bj[k] = s.omega(j, k) * ag * s.b(j, k);
      set_row(d, s, j, Bj);
    }
  }
}

// ---------------------------------------------------------------------------
// Remaining full conditionals (sections 4.5-4.9)
// ---------------------------------------------------------------------------
inline arma::mat resid_crossprod(const Data& d, const State& s) {
  // E'E = Y'Y - (X'Y)'B - B'W  (E = Y - XB, W = X'E).
  arma::mat EtE = d.YtY - d.XtY.t() * s.B - s.B.t() * s.W;
  return 0.5 * (EtE + EtE.t());
}

// Active cells z_jk = alpha_g gamma_j omega_jk (the cells with B_jk = Z_jk b_jk free).
inline arma::mat active_z(const Data& d, const State& s) {
  arma::mat Z = s.omega;
  for (int j = 0; j < d.p; ++j) Z.row(j) *= s.alpha[d.group[j]] * s.gamma[j];
  return Z;
}

void update_s2(const Data& d, State& s, const Priors& pr) {
  double shape = pr.s2_a + 0.5 * d.p * d.q;
  double rate = pr.s2_b + 0.5 * arma::accu((s.b * s.Uinv) % s.b);
  s.s2 = 1.0 / R::rgamma(shape, 1.0 / rate);
}

// Section 4.5b: (s2, b_inactive) as one block. The inactive cells of b do not
// enter the likelihood, so integrating them out leaves b_{j,M} ~ N(0, s2 Sigma_MM)
// for the active set M of each row (U = Sigma for the paper's slab):
//   s2 | b_active ~ IG(a + |active|/2, b + 0.5 sum_j b_jM' U_MM^{-1} b_jM).
// The inactive cells are then redrawn from their prior given the active ones,
//   b_jI | b_jM ~ N(-Uinv_II^{-1} Uinv_IM b_jM, s2 Uinv_II^{-1}).
void redraw_inactive_b(const Data& d, State& s, const arma::mat& Z) {
  const arma::mat Uprior = arma::chol(s.Uinv / s.s2);
  for (int j = 0; j < d.p; ++j) {
    arma::uvec M = arma::find(Z.row(j) != 0.0);
    arma::uvec I = arma::find(Z.row(j) == 0.0);
    if (I.n_elem == 0) continue;
    if (M.n_elem == 0) {
      s.b.row(j) = prior_row(Uprior).t();
      continue;
    }
    arma::vec bj = s.b.row(j).t();
    arma::mat OII = s.Uinv.submat(I, I);
    arma::vec mean = -arma::solve(OII, arma::mat(s.Uinv.submat(I, M)) * bj.elem(M));
    arma::mat U = arma::chol(arma::mat(OII / s.s2));
    arma::vec bI = mean + arma::solve(arma::trimatu(U), rnorm_vec(I.n_elem));
    bj.elem(I) = bI;
    s.b.row(j) = bj.t();
  }
}

void update_s2_collapsed(const Data& d, State& s, const Priors& pr) {
  const arma::mat Z = active_z(d, s);
  double nact = 0.0, quad = 0.0;
  for (int j = 0; j < d.p; ++j) {
    arma::uvec M = arma::find(Z.row(j) != 0.0);
    if (M.n_elem == 0) continue;
    nact += M.n_elem;
    arma::vec bM = s.b.row(j).t();
    bM = bM.elem(M);
    arma::mat U = arma::chol(arma::mat(s.U.submat(M, M)));
    arma::vec y = arma::solve(arma::trimatl(U.t()), bM);
    quad += arma::dot(y, y);
  }
  s.s2 = 1.0 / R::rgamma(pr.s2_a + 0.5 * nact, 1.0 / (pr.s2_b + 0.5 * quad));
  redraw_inactive_b(d, s, Z);
}

// Section 4.5c: lambda (slab = 2) on its grid, uniform prior. With `collapse`
// only the active cells enter (b_jM ~ N(0, s2 U_MM(lambda))) and the inactive
// cells are redrawn afterwards, as for s2; otherwise all rows of b enter.
void update_lambda(const Data& d, State& s, const Priors& pr, bool collapse) {
  const arma::mat Z = active_z(d, s);
  const arma::uword G = pr.lambda_grid.n_elem;
  arma::vec lp(G, arma::fill::zeros);
  for (arma::uword g = 0; g < G; ++g) {
    const arma::mat Ug = s.s2 * slab_U(pr, pr.lambda_grid[g]);
    for (int j = 0; j < d.p; ++j) {
      arma::uvec M = collapse ? arma::find(Z.row(j) != 0.0) : arma::regspace<arma::uvec>(0, d.q - 1);
      if (M.n_elem == 0) continue;
      arma::vec bM = s.b.row(j).t();
      bM = bM.elem(M);
      arma::mat L = arma::chol(arma::mat(Ug.submat(M, M)), "lower");
      arma::vec y = arma::solve(arma::trimatl(L), bM);
      lp[g] += -0.5 * arma::dot(y, y) - arma::accu(arma::log(L.diag()));
    }
  }
  int pick = 0;
  {
    arma::vec pw = arma::exp(lp - lp.max());
    pw /= arma::accu(pw);
    const double u = R::unif_rand();
    double cum = 0.0;
    pick = static_cast<int>(G) - 1;
    for (arma::uword g = 0; g < G; ++g) {
      cum += pw[g];
      if (u < cum) { pick = static_cast<int>(g); break; }
    }
  }
  s.lambda = pr.lambda_grid[pick];
  set_slab(pr, s);
  if (collapse) redraw_inactive_b(d, s, Z);
}

// Sigma ~ IW(df, S) via Omega = Sigma^{-1} ~ Wishart(df, S^{-1}) (Bartlett).
void update_Sigma(const Data& d, State& s, const Priors& pr) {
  const int q = d.q;
  // With slab = 0 the prior of b involves Sigma (section 4.6); otherwise the
  // update uses the likelihood only (section 4.6b).
  arma::mat S = pr.Psi + resid_crossprod(d, s);
  if (pr.slab == 0) S += (s.b.t() * s.b) / s.s2;
  S = 0.5 * (S + S.t());
  const double df = pr.nu0 + d.n + (pr.slab == 0 ? d.p : 0);
  arma::mat L = arma::chol(arma::inv_sympd(S), "lower");
  arma::mat A(q, q, arma::fill::zeros);
  for (int i = 0; i < q; ++i) A(i, i) = std::sqrt(R::rchisq(df - i));
  for (int jc = 0; jc < q; ++jc)
    for (int i = jc + 1; i < q; ++i) A(i, jc) = R::norm_rand();
  arma::mat LA = L * A;
  s.Omega = LA * LA.t();
  s.Omega = 0.5 * (s.Omega + s.Omega.t());
  s.Sigma = arma::inv_sympd(s.Omega);
  s.Sigma = 0.5 * (s.Sigma + s.Sigma.t());
  set_slab(pr, s);
}

void update_pi_alpha(const Data& d, State& s, const Priors& pr) {
  double n1 = 0.0, n0 = 0.0;
  for (int k = 0; k < d.G; ++k) {
    if (d.singleton[k]) continue;
    if (s.alpha[k] == 1) n1 += 1.0; else n0 += 1.0;
  }
  s.pi_alpha = R::rbeta(pr.pa_a + n1, pr.pa_b + n0);
}

// Albert-Chib probit step for pi_gamma (section 4.8). With `collapse`
// (section 4.8b), gamma_j is integrated out where it does not enter the
// likelihood (alpha_g = 0 or omega_j = 0): d is drawn from the latent variables
// of the other predictors only, and those gamma_j (with chi_j) are then redrawn
// from their prior given d.
// `mode`: 0 = all predictors (section 4.8), 1 = collapsed paper model
// (section 4.8b), 2 = pattern models (section 4.8c): gamma_j = 1(z_j != 0)
// enters the likelihood whenever alpha_g = 1, and the predictors of excluded
// groups are redrawn later by redraw_excluded().
void update_probit(const Data& d, State& s, const Priors& pr, int mode) {
  arma::vec mu = d.AMAT * s.d;
  std::vector<bool> on(d.p, true);
  if (mode == 1) {
    for (int j = 0; j < d.p; ++j) {
      on[j] = s.alpha[d.group[j]] != 0.0 && arma::any(s.omega.row(j) != 0.0);
    }
  } else if (mode == 2) {
    for (int j = 0; j < d.p; ++j) on[j] = s.alpha[d.group[j]] != 0.0;
  }
  for (int j = 0; j < d.p; ++j) {
    if (!on[j]) continue;
    double lu = std::log(R::unif_rand());
    double t;
    if (s.gamma[j] == 1) {
      t = -R::qnorm(lu + R::pnorm(mu[j], 0.0, 1.0, 1, 1), 0.0, 1.0, 1, 1);
    } else {
      t = R::qnorm(lu + R::pnorm(-mu[j], 0.0, 1.0, 1, 1), 0.0, 1.0, 1, 1);
    }
    s.chi[j] = mu[j] + t;
  }
  arma::mat P = arma::diagmat(1.0 / pr.d_var);
  arma::vec h = pr.d_mean / pr.d_var;
  for (int j = 0; j < d.p; ++j) {
    if (!on[j]) continue;
    arma::vec aj = d.AMAT.row(j).t();
    P += aj * aj.t();
    h += aj * s.chi[j];
  }
  Gauss g;
  gauss_prec(P, h, g);
  s.d = gauss_draw(g);
  arma::vec eta = d.AMAT * s.d;
  for (int j = 0; j < d.p; ++j) {
    if (!on[j] && mode == 1) {
      s.chi[j] = eta[j] + R::norm_rand();
      s.gamma[j] = s.chi[j] > 0.0 ? 1.0 : 0.0;
    }
    s.pi_gamma[j] = R::pnorm(eta[j], 0.0, 1.0, 1, 0);
  }
}

// Polya-Gamma PG(1, c) draws, by Devroye's method as in Polson, Scott and
// Windle (2013, JASA 108:1339-1349), section 4: J*(1, |c|/2) / 4, from a
// mixture of a truncated exponential (x > t) and a truncated inverse Gaussian
// (x < t) proposal, accepted by the alternating series of the density.
const double PG_T = 0.64;

inline double pg_coef(int n, double x) {
  const double k = n + 0.5;
  if (x > PG_T) return M_PI * k * std::exp(-0.5 * k * k * M_PI * M_PI * x);
  return std::pow(2.0 / (M_PI * x), 1.5) * M_PI * k * std::exp(-2.0 * k * k / x);
}

// P(X < t) for X ~ IG(mean 1/z, shape 1).
inline double pg_pigauss(double z) {
  const double rt = std::sqrt(1.0 / PG_T);
  const double b = rt * (PG_T * z - 1.0);
  const double a = -rt * (PG_T * z + 1.0);
  return R::pnorm(b, 0.0, 1.0, 1, 0) + std::exp(2.0 * z + R::pnorm(a, 0.0, 1.0, 1, 1));
}

// IG(mean 1/z, shape 1) truncated to (0, t).
inline double pg_rtigauss(double z) {
  double x = PG_T + 1.0;
  if (z < 1.0 / PG_T) {
    double alpha = 0.0;
    while (R::unif_rand() > alpha) {
      double e1, e2;
      do {
        e1 = R::exp_rand();
        e2 = R::exp_rand();
      } while (e1 * e1 > 2.0 * e2 / PG_T);
      x = PG_T / ((1.0 + PG_T * e1) * (1.0 + PG_T * e1));
      alpha = std::exp(-0.5 * z * z * x);
    }
  } else {
    const double mu = 1.0 / z;
    while (x > PG_T) {
      const double y0 = R::norm_rand();
      const double y = y0 * y0;
      x = mu + 0.5 * mu * mu * y - 0.5 * mu * std::sqrt(4.0 * mu * y + mu * mu * y * y);
      if (R::unif_rand() > mu / (mu + x)) x = mu * mu / x;
    }
  }
  return x;
}

double rpg1(double c) {
  const double z = 0.5 * std::fabs(c);
  const double K = M_PI * M_PI / 8.0 + 0.5 * z * z;
  const double p = M_PI / (2.0 * K) * std::exp(-K * PG_T);
  const double qq = 2.0 * std::exp(-z) * pg_pigauss(z);
  while (true) {
    const double x = R::unif_rand() < p / (p + qq) ? PG_T + R::exp_rand() / K : pg_rtigauss(z);
    double sn = pg_coef(0, x);
    const double y = R::unif_rand() * sn;
    for (int n = 1;; ++n) {
      if (n % 2 == 1) {
        sn -= pg_coef(n, x);
        if (y <= sn) return 0.25 * x;
      } else {
        sn += pg_coef(n, x);
        if (y > sn) break;
      }
    }
  }
}

// Section 4.9c: hyperparameters of the pattern prior from the patterns of the
// included predictors (alpha_g gamma_j = 1) only.
//   independent: pi_omega has density proportional to
//     Beta(a + n1, b + n0) x (1 - (1 - pi)^q)^(-n_inc);
//     five independence Metropolis-Hastings steps with the Beta as proposal.
//   size: w ~ Dirichlet(c + n_1, ..., c + n_q), n_k = included patterns of size k.
//   trait: pi_k with the zero truncation removed by data augmentation. Each
//     included pattern is the first non-empty one of a sequence of
//     product-Bernoulli draws; the R_j empty draws before it are geometric, so
//     R = sum_j R_j ~ NegBin(n_inc, 1 - prod_k (1 - pi_k)), and given R each
//     pi_k ~ Beta(a + n1_k, b + n_inc - n1_k + R) independently. Both are exact
//     Gibbs draws; five (R, pi) cycles per sweep, as they cost nothing.
// size_trait (pattern = 4): theta_k given the patterns of the included
// predictors. With e_r^(-i) the elementary symmetric polynomials of the other
// weights, e_k(lambda) = lambda_i e_{k-1}^(-i) + e_k^(-i), so the likelihood
// of theta_i is logistic: prod_j sigma(theta_i + c_j)^{z_ji} (1 - sigma)^{1 - z_ji}
// with offsets c_j = log e_{k_j - 1}^(-i) - log e_{k_j}^(-i) (predictors with
// k_j = q carry no information and are skipped). Polya-Gamma augmentation
// makes it conjugate: omega_j ~ PG(1, theta_i + c_j), then
// theta_i ~ N(V sum_j (z_ji - 1/2 - omega_j c_j), V), V = 1 / (1/tau^2 + sum_j omega_j).
// The likelihood depends on theta only through its contrasts, and under the
// iid N(0, tau^2) prior the mean is independent of them, so the mean is then
// redrawn from N(0, tau^2 / q). Every step is an exact conditional draw.
void update_trait_weights(const Data& d, State& s, const Priors& pr) {
  const int q = d.q;
  std::vector<int> inc;
  std::vector<int> size;
  for (int j = 0; j < d.p; ++j) {
    if (s.alpha[d.group[j]] * s.gamma[j] == 0.0) continue;
    const int k = static_cast<int>(arma::accu(s.omega.row(j)));
    if (k > 0 && k < q) {
      inc.push_back(j);
      size.push_back(k);
    }
  }
  const double prec0 = 1.0 / (pr.trait_sd * pr.trait_sd);
  for (int i = 0; i < q; ++i) {
    arma::vec others(q - 1);
    for (int l = 0, m = 0; l < q; ++l) if (l != i) others[m++] = s.th[l];
    const arma::vec le = log_esym(others);
    double P = prec0, h = 0.0;
    for (std::size_t a = 0; a < inc.size(); ++a) {
      const int k = size[a];
      const double c = le[k - 1] - le[k];
      const double om = rpg1(s.th[i] + c);
      P += om;
      h += s.omega(inc[a], i) - 0.5 - om * c;
    }
    s.th[i] = h / P + R::norm_rand() / std::sqrt(P);
  }
  s.th += -arma::mean(s.th) + pr.trait_sd / std::sqrt(static_cast<double>(q)) * R::norm_rand();
}

void update_pattern_hyper(const Data& d, State& s, const Priors& pr) {
  const int q = d.q;
  if (pr.pattern == 3) {
    double n_inc = 0.0;
    arma::vec n1(q, arma::fill::zeros);
    for (int j = 0; j < d.p; ++j) {
      if (s.alpha[d.group[j]] * s.gamma[j] == 0.0) continue;
      n_inc += 1.0;
      n1 += s.omega.row(j).t();
    }
    for (int it = 0; it < 5; ++it) {
      double R = 0.0;
      if (n_inc > 0.0) {
        const double pne = std::max(std::exp(log_nonempty_trait(s.pt)), 1e-12);
        R = R::rnbinom(n_inc, pne);
      }
      for (int k = 0; k < q; ++k) {
        double v = R::rbeta(pr.po_a + n1[k], pr.po_b + n_inc - n1[k] + R);
        s.pt[k] = std::min(std::max(v, 1e-12), 1.0 - 1e-12);
      }
    }
    s.pi_omega = arma::mean(s.pt);
  } else if (pr.pattern == 1) {
    double n_inc = 0.0, n1 = 0.0;
    for (int j = 0; j < d.p; ++j) {
      if (s.alpha[d.group[j]] * s.gamma[j] == 0.0) continue;
      n_inc += 1.0;
      n1 += arma::accu(s.omega.row(j));
    }
    const double n0 = n_inc * q - n1;
    for (int it = 0; it < 5; ++it) {
      const double prop = R::rbeta(pr.po_a + n1, pr.po_b + n0);
      const double lu = std::log(R::unif_rand());
      if (!(prop > 0.0 && prop < 1.0)) continue;
      const double la = n_inc * (log_nonempty(s.pi_omega, q) - log_nonempty(prop, q));
      if (lu < la) s.pi_omega = prop;
    }
  } else {
    arma::vec cnt(q, arma::fill::zeros);
    for (int j = 0; j < d.p; ++j) {
      if (s.alpha[d.group[j]] * s.gamma[j] == 0.0) continue;
      const int k = static_cast<int>(arma::accu(s.omega.row(j)));
      if (k > 0) cnt[k - 1] += 1.0;
    }
    for (int k = 0; k < q; ++k) s.w[k] = R::rgamma(pr.size_conc + cnt[k], 1.0);
    s.w /= arma::accu(s.w);
    double mk = 0.0;
    for (int k = 0; k < q; ++k) mk += (k + 1) * s.w[k];
    s.pi_omega = mk / q;
    if (pr.pattern == 4) update_trait_weights(d, s, pr);
  }
}

// Section 4.9c: (gamma_j, omega_j) of predictors in excluded groups do not
// enter the likelihood; redraw them (with chi_j) from the prior given the new
// d and pattern hyperparameters.
void redraw_excluded(const Data& d, State& s, const Priors& pr, const PatternCache& pc,
                     bool single) {
  arma::vec eta = d.AMAT * s.d;
  for (int j = 0; j < d.p; ++j) {
    if (s.alpha[d.group[j]] != 0.0) continue;
    s.chi[j] = eta[j] + R::norm_rand();
    s.gamma[j] = s.chi[j] > 0.0 ? 1.0 : 0.0;
    arma::rowvec om(d.q, arma::fill::zeros);
    if (s.gamma[j] == 1) {
      om = single ? draw_prior_pattern_direct(s, pr, d.q).t()
                  : pattern_bits(draw_prior_pattern(pc), d.q).t();
    }
    s.omega.row(j) = om;
  }
}

// P(|z_j| = k | z_j != 0), k = 1..q, under the current pattern prior.
arma::rowvec size_prob(const State& s, const Priors& pr, int q) {
  arma::rowvec out(q);
  if (pr.pattern == 2 || pr.pattern == 4) return s.w.t();
  if (pr.pattern == 3) {
    // Poisson-binomial size distribution, truncated at zero.
    arma::vec f(q + 1, arma::fill::zeros);
    f[0] = 1.0;
    for (int k = 0; k < q; ++k) {
      for (int m = k + 1; m >= 1; --m) f[m] = f[m] * (1.0 - s.pt[k]) + f[m - 1] * s.pt[k];
      f[0] *= 1.0 - s.pt[k];
    }
    const double nz = 1.0 - f[0];
    for (int k = 1; k <= q; ++k) out[k - 1] = f[k] / nz;
    return out;
  }
  const double lz = log_nonempty(s.pi_omega, q);
  for (int k = 1; k <= q; ++k) {
    out[k - 1] = std::exp(R::lchoose(q, k) + k * std::log(s.pi_omega) +
                          (q - k) * std::log1p(-s.pi_omega) - lz);
  }
  return out;
}

// Section 4.9. With `collapse` (section 4.9b), omega_j. is integrated out for
// the predictors where it does not enter the likelihood (alpha_g gamma_j = 0):
// pi_omega is drawn from the other predictors' indicators only, and those
// omega_j. are then redrawn from their prior given pi_omega.
void update_pi_omega(const Data& d, State& s, const Priors& pr, bool collapse) {
  if (!collapse) {
    double n1 = arma::accu(s.omega);
    double n0 = static_cast<double>(d.p) * d.q - n1;
    s.pi_omega = R::rbeta(pr.po_a + n1, pr.po_b + n0);
    return;
  }
  double n1 = 0.0, n_on = 0.0;
  for (int j = 0; j < d.p; ++j) {
    if (s.alpha[d.group[j]] * s.gamma[j] == 0.0) continue;
    n_on += 1.0;
    n1 += arma::accu(s.omega.row(j));
  }
  s.pi_omega = R::rbeta(pr.po_a + n1, pr.po_b + n_on * d.q - n1);
  const double lo = logit(s.pi_omega);
  for (int j = 0; j < d.p; ++j) {
    if (s.alpha[d.group[j]] * s.gamma[j] != 0.0) continue;
    for (int k = 0; k < d.q; ++k) s.omega(j, k) = rbern_lo(lo);
  }
}

inline double loglik(const Data& d, const State& s) {
  double ld = arma::log_det_sympd(s.Sigma);
  return -0.5 * d.n * ld - 0.5 * arma::accu(s.Omega % resid_crossprod(d, s)) -
         0.5 * d.n * d.q * std::log(2.0 * M_PI);
}

}  // namespace

// One full sweep in the order used by both the C++ and the R reference:
// selection block, s2, Sigma, pi_alpha, probit (chi, d, pi_gamma), pi_omega.
// `collapse` is a bit mask: 1 = s2 with the inactive cells of b integrated out
// (section 4.5b), 2 = probit and pi_omega with the indicators that do not enter
// the likelihood integrated out (sections 4.8b, 4.9b). 0 is the sampler of
// version 2.0.
// [[Rcpp::export]]
Rcpp::List mvbash_run_cpp(const Rcpp::List& data, const Rcpp::List& state,
                          const Rcpp::List& priors, int n_iter, int burnin, int thin,
                          int sampler, int max_block, int refresh, bool store_b,
                          bool verbose, int collapse = 0, int pattern_update = 0) {
  Data d = read_data(data);
  Priors pr = read_priors(priors);
  State s = read_state(state);
  set_slab(pr, s);
  if (pr.pattern > 0 && sampler != 0) Rcpp::stop("Pattern priors need the collapsed sampler.");
  // pattern_update: 0 = joint 2^q draw (section 4.2b), 1 = one trait at a
  // time (section 4.2c; no pattern cache, no Rao-Blackwellised sums).
  const bool single = pattern_update == 1;
  PatternCache pc;
  if (pr.pattern > 0 && !single) {
    init_pattern_cache(d.q, pc);
    if (s.rb_sum.n_rows != static_cast<arma::uword>(d.p) ||
        s.rb_sum.n_cols != static_cast<arma::uword>(pc.K)) {
      s.rb_sum.zeros(d.p, pc.K);
      s.rb_n = 0.0;
    }
  }
  const int n_keep = n_iter > burnin ? (n_iter - burnin) / thin : 0;
  arma::cube B_out(d.p, d.q, n_keep), b_out, Sig_out(d.q, d.q, n_keep);
  if (store_b) b_out.set_size(d.p, d.q, n_keep);
  arma::mat alpha_out(n_keep, d.G), gamma_out(n_keep, d.p), d_out(n_keep, d.r);
  arma::vec s2_out(n_keep), pa_out(n_keep), po_out(n_keep), ll_out(n_keep);
  arma::mat size_out(n_keep, d.q);
  arma::mat pt_out(pr.pattern == 3 ? n_keep : 0, d.q);
  arma::mat tw_out(pr.pattern == 4 ? n_keep : 0, d.q);
  arma::vec lambda_out(n_keep);
  int kept = 0;
  for (int it = 1; it <= n_iter; ++it) {
    const bool accumulate = pr.pattern > 0 && !single && it > burnin;
    if (pr.pattern > 0 && !single) {
      pattern_slab(s, pc);
      pattern_logprior(s, pr, pc);
    }
    if (sampler == 0) collapsed_block(d, s, pr, max_block, pc, accumulate, single);
    else conditional_block(d, s, pr);
    if (accumulate) s.rb_n += 1.0;
    if (collapse & 1) update_s2_collapsed(d, s, pr); else update_s2(d, s, pr);
    if (pr.slab == 2) update_lambda(d, s, pr, (collapse & 1) != 0);
    update_Sigma(d, s, pr);
    update_pi_alpha(d, s, pr);
    if (pr.pattern > 0) {
      update_probit(d, s, pr, 2);
      update_pattern_hyper(d, s, pr);
      if (!single) pattern_logprior(s, pr, pc);
      redraw_excluded(d, s, pr, pc, single);
    } else {
      update_probit(d, s, pr, (collapse & 2) != 0 ? 1 : 0);
      update_pi_omega(d, s, pr, (collapse & 2) != 0);
    }
    if (refresh > 0 && it % refresh == 0) s.W = d.XtY - d.XtX * s.B;
    if (it > burnin && (it - burnin) % thin == 0 && kept < n_keep) {
      B_out.slice(kept) = s.B;
      if (store_b) b_out.slice(kept) = s.b;
      Sig_out.slice(kept) = s.Sigma;
      alpha_out.row(kept) = s.alpha.t();
      gamma_out.row(kept) = s.gamma.t();
      d_out.row(kept) = s.d.t();
      s2_out[kept] = s.s2;
      pa_out[kept] = s.pi_alpha;
      po_out[kept] = s.pi_omega;
      size_out.row(kept) = size_prob(s, pr, d.q);
      if (pr.pattern == 3) pt_out.row(kept) = s.pt.t();
      if (pr.pattern == 4) {
        arma::vec l = arma::exp(s.th - s.th.max());
        tw_out.row(kept) = (l / arma::accu(l)).t();
      }
      lambda_out[kept] = s.lambda;
      ll_out[kept] = loglik(d, s);
      ++kept;
    }
    if (it % 50 == 0) Rcpp::checkUserInterrupt();
    if (verbose && it % std::max(1, n_iter / 10) == 0) {
      Rcpp::Rcout << "iteration " << it << "/" << n_iter << "  model size "
                  << arma::accu(s.B != 0.0) << "\n";
    }
  }
  Rcpp::List draws = Rcpp::List::create(
    Rcpp::Named("B") = B_out, Rcpp::Named("Sigma") = Sig_out,
    Rcpp::Named("alpha") = alpha_out, Rcpp::Named("gamma") = gamma_out,
    Rcpp::Named("d") = d_out, Rcpp::Named("s2") = s2_out,
    Rcpp::Named("pi_alpha") = pa_out, Rcpp::Named("pi_omega") = po_out,
    Rcpp::Named("size_prob") = size_out, Rcpp::Named("lambda") = lambda_out,
    Rcpp::Named("loglik") = ll_out);
  if (store_b) draws["b"] = b_out;
  if (pr.pattern == 3) draws["pi_trait"] = pt_out;
  if (pr.pattern == 4) draws["trait_weight"] = tw_out;
  return Rcpp::List::create(Rcpp::Named("draws") = draws,
                            Rcpp::Named("state") = write_state(s));
}

// Log marginal likelihood contribution used by the collapsed steps, exported
// for the tests (section 4.2): 0.5 h'P^{-1}h - 0.5 log|P| for rows S given Z_S.
// [[Rcpp::export]]
double block_lml_cpp(const Rcpp::List& data, const Rcpp::List& state, arma::uvec S1,
                     const arma::mat& ZS) {
  Data d = read_data(data);
  State s = read_state(state);
  s.U = s.Sigma;  // the paper's slab
  s.Uinv = s.Omega;
  arma::uvec S = S1 - 1;
  Gauss g;
  group_system(d, s, S, ZS, g);
  return gauss_lml(g);
}

// Section 4.2b log marginal likelihoods l(M), M = 1..2^q - 1, of row j (1-based)
// in `state`, exported for the tests.
// [[Rcpp::export]]
arma::vec pattern_lml_cpp(const Rcpp::List& data, const Rcpp::List& state, int j1) {
  Data d = read_data(data);
  State s = read_state(state);
  s.U = s.Sigma;  // the paper's slab
  s.Uinv = s.Omega;
  PatternCache pc;
  init_pattern_cache(d.q, pc);
  pattern_slab(s, pc);
  const int j = j1 - 1;
  arma::vec r = s.W.row(j).t() + d.dXtX[j] * s.B.row(j).t();
  arma::vec Omr = s.Omega * r;
  arma::vec out(pc.K - 1);
  for (int m = 1; m < pc.K; ++m) out[m - 1] = pattern_lml(pc, m, Omr, d.dXtX[j]);
  return out;
}

// Polya-Gamma PG(1, c) draws, exported for the tests.
// [[Rcpp::export]]
Rcpp::NumericVector rpg_cpp(int n, double c) {
  Rcpp::NumericVector out(n);
  for (int i = 0; i < n; ++i) out[i] = rpg1(c);
  return out;
}
