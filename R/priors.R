#' Hyperparameters of the mvBaSH model
#'
#' Collects the hyperparameters for [mvbash()]. The model is
#' \deqn{Y \sim MN_{n \times q}(XB, I_n \otimes \Sigma), \quad B = Z \odot b,
#'   \quad z_{gj,k} = \alpha_g \gamma_{gj} \omega_{gj,k},}
#' \deqn{b_{gj} \sim N_q(0, s^2 \Sigma), \quad s^2 \sim IG(a_s, b_s), \quad
#'   \Sigma \sim IW(\nu_0, \Psi),}
#' \deqn{\alpha_g \sim Ber(\pi^{(\alpha)}), \quad
#'   \gamma_{gj} \sim Ber(\Phi(d_0 + d_1 A_{gj})), \quad
#'   \omega_{gj,k} \sim Ber(\pi^{(\omega)}),}
#' \deqn{\pi^{(\alpha)} \sim Beta, \quad \pi^{(\omega)} \sim Beta, \quad
#'   d_0 \sim N(m_0, v_0), \quad d_1 \sim N(\mu_d, v_1).}
#' The inclusion probabilities are shared: one \eqn{\pi^{(\alpha)}} for all
#' groups, one \eqn{\pi^{(\omega)}} for all predictor-trait pairs, and
#' \eqn{\pi^{(\gamma)}_{gj}} depends on predictor \eqn{gj} only through its
#' annotation \eqn{A_{gj}} (equation 9 of the paper). Without annotations
#' (`A = NULL` in [mvbash()]) only the intercept \eqn{d_0} is used, so
#' \eqn{\pi^{(\gamma)} = \Phi(d_0)} is shared too.
#'
#' @section Pattern priors:
#' `pattern = "paper"` is the model above: a predictor is included when
#' \eqn{\gamma_{gj} = 1} and at least one \eqn{\omega_{gj,k} = 1}. The other
#' choices, including the default `"size"`, put the prior on the trait
#' pattern \eqn{z_{gj} \in \{0,1\}^q} of a predictor directly
#' (`docs/derivations.md`, section 2b):
#' \deqn{P(z_{gj} = 0) = 1 - \pi^{(\gamma)}_{gj}, \qquad
#'   P(z_{gj} = M) = \pi^{(\gamma)}_{gj}\, p(M) \quad (M \ne \emptyset),}
#' so \eqn{\gamma_{gj}} is exactly the inclusion indicator and the probit
#' layer acts on inclusion. `p(M)` is
#' * `"independent"`: \eqn{\pi_\omega^{|M|}(1-\pi_\omega)^{q-|M|} /
#'   (1 - (1-\pi_\omega)^q)}, the paper's pattern prior given inclusion;
#' * `"size"`: \eqn{w_{|M|} / \binom{q}{|M|}} with
#'   \eqn{w \sim Dirichlet(c, \dots, c)}, \eqn{c} = `size_conc`. Patterns of
#'   the same size are equally likely, and the model learns how many traits
#'   causal predictors tend to act on;
#' * `"trait"`: \eqn{\prod_k \pi_k^{z_k}(1-\pi_k)^{1-z_k} /
#'   (1 - \prod_k (1-\pi_k))} with one rate per trait,
#'   \eqn{\pi_k \sim Beta(a_\omega, b_\omega)} (`pi_omega`). The model learns
#'   which traits causal predictors tend to act on. The zero truncation is
#'   removed by data augmentation, so the rates have exact Gibbs updates
#'   (`docs/derivations.md`, section 4.9c). Draws are in
#'   `fit$draws$pi_trait`;
#' * `"size_trait"`: \eqn{w_{|M|} \prod_{k \in M} \lambda_k / e_{|M|}(\lambda)},
#'   where \eqn{e_m} is the elementary symmetric polynomial of degree
#'   \eqn{m}. The size comes from the Dirichlet size weights \eqn{w}, as for
#'   `"size"`, and the traits of a given size from trait weights
#'   \eqn{\lambda_k = e^{\theta_k}}, \eqn{\theta_k \sim N(0, \tau^2)},
#'   \eqn{\tau} = `trait_sd`. With equal weights this is `"size"`. Only the
#'   relative weights are identified; they are stored as
#'   \eqn{\lambda_k / \sum_l \lambda_l} in `fit$draws$trait_weight`. The
#'   weights have exact Gibbs updates by Polya-Gamma augmentation
#'   (`docs/derivations.md`, section 4.9c).
#'
#' In simulations (`legacy/sim/benchmark_size_trait.md`), `"size_trait"`
#' gained 3 to 11 points of exact subset recovery over `"size"` when traits
#' differ in how often they are hit. It lost about 2 points when they do not.
#' `"trait"` gained more when the truth is its own model, but lost 8 points
#' when subset sizes are uniform. The default `trait_sd = 2` was chosen
#' there. With `trait_sd = 1` the weights were shrunk strongly and their 95%
#' intervals covered the truth 65% of the time, against 97% with 2. Exact
#' recovery was 2 to 3 points better with 2 when traits differ and 3 points
#' worse with equal rates. Against `"size"`, the default gained 6 to 14
#' points when traits differ and lost 2.5 to 4.5 when they do not.
#'
#' `"trait"` gained 10 to 13 points of exact subset recovery over `"size"`
#' in simulations where the traits differ in how often they are hit
#' (`legacy/sim/benchmark_trait_rates.md`). It was neutral when they do not
#' differ, and lost 8 points when subset sizes are uniform on 1..q, because a
#' product of Bernoullis shrinks all-trait loci towards smaller subsets.
#' The rates are only informative with more than a handful of causal
#' predictors: with 5, their 95% intervals were about 0.8 wide.
#'
#' `"size"` is the default. In simulations from the paper's heterogeneous
#' designs (`legacy/sim/benchmark_patterns.md` in the source repository) it
#' recovered the exact trait subset 4.7 points more often than `"paper"`, and
#' its subset probabilities were better calibrated. Its weights learn slowly
#' from a few causal predictors, though. When every causal predictor acts on
#' all traits and \eqn{q} is large, `"paper"` or `"independent"` did better
#' (by 4 to 8 points at \eqn{q = 6}). A smaller `size_conc` (0.25) closed that
#' gap, but lost about 3 points where sizes vary, so the default stays 1.
#' Predictor-level selection was the same under all three.
#'
#' All four need the collapsed sampler. They are sampled according to
#' `pattern_update` in [mvbash()]:
#' * for \eqn{q \le 4}, by default, each \eqn{z_{gj}} is drawn from all
#'   \eqn{2^q} patterns at once, and the fit keeps Rao-Blackwellised pattern
#'   probabilities (`fit$pattern_rb`), which [best_subset()] and
#'   [subset_pip()] use;
#' * otherwise, one trait at a time, with no limit on \eqn{q}.
#'
#' With `sampler = "conditional"`, the default `"size"` falls back to
#' `"paper"` with a message, and an explicit `"size"`, `"independent"`,
#' `"trait"` or `"size_trait"` stops with an error.
#'
#' @section Slab:
#' The prior of an effect row is \eqn{b_{gj} \sim N_q(0, s^2 U)}
#' (`docs/derivations.md`, section 2c):
#' * `"sigma"` (default): \eqn{U = \Sigma}, the residual covariance (the
#'   paper). Effects are a priori correlated like the residuals.
#' * `"diag"`: \eqn{U = D}, the diagonal of the sample covariance \eqn{S_Y}
#'   of the (centred) traits. Effects on different traits are a priori
#'   independent, and \eqn{s^2} keeps the same scale.
#' * `"mix"`: \eqn{U = (1 - \lambda) D + \lambda S_Y}, with \eqn{\lambda}
#'   uniform on a grid of 21 values in \eqn{[0, 1]} and learned from the
#'   data. \eqn{\lambda = 0} is `"diag"`; \eqn{\lambda = 1} correlates effects
#'   like the traits.
#'
#' \eqn{S_Y = Y^\top Y / (n - 1)} is computed once from the data, so `"diag"`
#' and `"mix"` use a data-based (empirical Bayes) scale. With either, the
#' prior of \eqn{b} no longer involves \eqn{\Sigma}, and the update of
#' \eqn{\Sigma} uses the likelihood only.
#'
#' In simulations (`legacy/sim/benchmark_slabs.md` in the source repository)
#' neither `"diag"` nor `"mix"` beat the default, even when the true effects
#' were uncorrelated across traits. A single locus carries little information
#' about \eqn{\lambda}.
#'
#' Singleton groups have \eqn{\alpha_g} fixed at 1 (Remark 7 of the paper:
#' for a singleton \eqn{\alpha_g} and \eqn{\gamma_{gj}} play the same role) and
#' do not enter the update of \eqn{\pi^{(\alpha)}}.
#'
#' @param s2 Shape and rate \eqn{(a_s, b_s)} of the inverse gamma prior on the
#'   slab scale \eqn{s^2}. The paper uses \eqn{IG(1, \nu)} with \eqn{\nu} tuned
#'   by Monte Carlo EM (see [mcem_nu()]). `c(0, 0)` gives the improper Jeffreys
#'   prior \eqn{p(s^2) \propto 1/s^2} used by versions before 2.0. The scale
#'   of \eqn{s^2} depends on the scale of `X`: with `standardize = TRUE` in
#'   [mvbash()], \eqn{s^2} is the prior variance of a standardized effect
#'   relative to the residual variance.
#' @param pi_alpha,pi_omega Beta hyperparameters of \eqn{\pi^{(\alpha)}} and
#'   \eqn{\pi^{(\omega)}}. For `pattern = "trait"`, `pi_omega` is the Beta
#'   prior of every trait rate \eqn{\pi_k}.
#' @param pattern Prior on the trait pattern of a predictor: `"size"`
#'   (default), `"paper"`, `"independent"`, `"trait"` or `"size_trait"`; see
#'   Pattern priors.
#' @param slab Covariance shape of the effect prior: `"sigma"` (default),
#'   `"diag"` or `"mix"`; see Slab.
#' @param size_conc Concentration \eqn{c} of the Dirichlet prior on the size
#'   weights (`pattern = "size"` and `"size_trait"`).
#' @param trait_sd Prior standard deviation \eqn{\tau} of the log trait
#'   weights (`pattern = "size_trait"` only). Two traits' weights then differ
#'   a priori by a factor of up to \eqn{e^{1.96 \sqrt{2} \tau}} (95%), about
#'   250 for the default \eqn{\tau = 2}. Use a smaller value if the traits
#'   are expected to be hit about equally often.
#' @param d_mean,d_var Prior means and variances of the probit coefficients
#'   \eqn{(d_0, d_1)}. The paper sets the mean of \eqn{d_1} (\eqn{\mu_d}) to 0
#'   in the real-data analysis; a positive value up-weights annotated
#'   predictors.
#' @param Sigma_df,Sigma_scale Degrees of freedom \eqn{\nu_0} and scale matrix
#'   \eqn{\Psi} of the inverse Wishart prior on \eqn{\Sigma}. `NULL` gives the
#'   paper's choice \eqn{IW(q, I_q)}.
#' @return A list of class `mvbash_priors`.
#' @seealso [mvbash()], [mcem_nu()]
#' @examples
#' mvbash_priors()
#' mvbash_priors(s2 = c(1, 0.05), d_mean = c(0, 0.5))
#' @export
mvbash_priors <- function(s2 = c(1, 0.1), pi_alpha = c(1, 1), pi_omega = c(1, 1),
                          d_mean = c(0, 0), d_var = c(5, 5), Sigma_df = NULL,
                          Sigma_scale = NULL, pattern = c("size", "paper", "independent", "trait", "size_trait"),
                          size_conc = 1, slab = c("sigma", "diag", "mix"), trait_sd = 2) {
  slab <- match.arg(slab)
  pattern_explicit <- !missing(pattern)
  pattern <- match.arg(pattern)
  if (!is.numeric(size_conc) || length(size_conc) != 1 || !(size_conc > 0)) {
    stop("`size_conc` must be a positive number.", call. = FALSE)
  }
  if (!is.numeric(trait_sd) || length(trait_sd) != 1 || !(trait_sd > 0)) {
    stop("`trait_sd` must be a positive number.", call. = FALSE)
  }
  chk2 <- function(x, nm, pos = FALSE, nonneg = FALSE) {
    if (!is.numeric(x) || length(x) != 2 || anyNA(x)) {
      stop(sprintf("`%s` must be a numeric vector of length 2.", nm), call. = FALSE)
    }
    if (pos && any(x <= 0)) stop(sprintf("`%s` must be positive.", nm), call. = FALSE)
    if (nonneg && any(x < 0)) stop(sprintf("`%s` must be non-negative.", nm), call. = FALSE)
  }
  chk2(s2, "s2", nonneg = TRUE)
  if (xor(s2[1] == 0, s2[2] == 0)) {
    stop("`s2`: use c(0, 0) for the Jeffreys prior or two positive values.", call. = FALSE)
  }
  chk2(pi_alpha, "pi_alpha", pos = TRUE)
  chk2(pi_omega, "pi_omega", pos = TRUE)
  chk2(d_mean, "d_mean")
  chk2(d_var, "d_var", pos = TRUE)
  if (!is.null(Sigma_df) && (!is.numeric(Sigma_df) || length(Sigma_df) != 1)) {
    stop("`Sigma_df` must be a single number.", call. = FALSE)
  }
  if (!is.null(Sigma_scale)) {
    Sigma_scale <- as.matrix(Sigma_scale)
    if (nrow(Sigma_scale) != ncol(Sigma_scale) || !isSymmetric(unname(Sigma_scale))) {
      stop("`Sigma_scale` must be a symmetric matrix.", call. = FALSE)
    }
  }
  structure(list(s2 = s2, pi_alpha = pi_alpha, pi_omega = pi_omega, d_mean = d_mean,
                 d_var = d_var, Sigma_df = Sigma_df, Sigma_scale = Sigma_scale,
                 pattern = pattern, size_conc = size_conc, trait_sd = trait_sd,
                 pattern_explicit = pattern_explicit, slab = slab),
            class = "mvbash_priors")
}

#' @export
print.mvbash_priors <- function(x, ...) {
  cat("mvBaSH hyperparameters\n")
  s2 <- if (all(x$s2 == 0)) "Jeffreys, p(s2) ~ 1/s2" else sprintf("IG(%g, %g)", x$s2[1], x$s2[2])
  cat("  s2        :", s2, "\n")
  cat(sprintf("  pi_alpha  : Beta(%g, %g)\n", x$pi_alpha[1], x$pi_alpha[2]))
  pat <- if (is.null(x[["pattern"]])) "paper" else x[["pattern"]]
  cat("  pattern   :", switch(pat, paper = "paper (gamma x independent omega)",
                               independent = "independent omega given inclusion",
                               trait = "one rate per trait given inclusion",
                               size = sprintf("size, w ~ Dirichlet(%g)", x$size_conc),
                               size_trait = sprintf(
                                 "size x trait weights, w ~ Dirichlet(%g), log weights ~ N(0, %g^2)",
                                 x$size_conc, x$trait_sd)), "\n")
  if (!pat %in% c("size", "size_trait")) {
    cat(sprintf("  %s: Beta(%g, %g)\n", if (pat == "trait") "pi_trait  " else "pi_omega  ",
                x$pi_omega[1], x$pi_omega[2]))
  }
  sl <- if (is.null(x$slab)) "sigma" else x$slab
  cat("  slab      :", switch(sl, sigma = "b ~ N(0, s2 Sigma)", diag = "b ~ N(0, s2 diag(S_Y))",
                             mix = "b ~ N(0, s2 [(1 - lambda) diag(S_Y) + lambda S_Y]), lambda on [0, 1]"),
      "\n")
  cat(sprintf("  d0, d1    : N(%g, %g), N(%g, %g)  [pi_gamma = Phi(d0 + d1 A)]\n",
              x$d_mean[1], x$d_var[1], x$d_mean[2], x$d_var[2]))
  df <- if (is.null(x$Sigma_df)) "q" else format(x$Sigma_df)
  sc <- if (is.null(x$Sigma_scale)) "I" else "user matrix"
  cat(sprintf("  Sigma     : IW(df = %s, scale = %s)\n", df, sc))
  invisible(x)
}

# Resolve the priors for data with q traits and r probit columns into the list
# read by the C++ sampler.
resolve_priors <- function(priors, q, r) {
  df <- if (is.null(priors$Sigma_df)) q else priors$Sigma_df
  if (df <= q - 1) stop("`Sigma_df` must exceed q - 1.", call. = FALSE)
  Psi <- if (is.null(priors$Sigma_scale)) diag(q) else priors$Sigma_scale
  if (!all(dim(Psi) == q)) stop("`Sigma_scale` must be q x q.", call. = FALSE)
  if (min(eigen(Psi, symmetric = TRUE, only.values = TRUE)$values) <= 0) {
    stop("`Sigma_scale` must be positive definite.", call. = FALSE)
  }
  list(s2 = as.numeric(priors$s2), pi_alpha = as.numeric(priors$pi_alpha),
       pi_omega = as.numeric(priors$pi_omega), d_mean = as.numeric(priors$d_mean[seq_len(r)]),
       d_var = as.numeric(priors$d_var[seq_len(r)]), Sigma_df = as.numeric(df),
       Sigma_scale = unname(as.matrix(Psi)), pattern = pattern_code(priors),
       size_conc = if (is.null(priors$size_conc)) 1 else as.numeric(priors$size_conc),
       trait_sd = if (is.null(priors$trait_sd)) 2 else as.numeric(priors$trait_sd),
       slab = slab_code(priors))
}

slab_code <- function(priors) {
  sl <- if (is.null(priors$slab)) "sigma" else priors$slab
  match(sl, c("sigma", "diag", "mix")) - 1L
}

# Data-based slab shape for slab = "diag" / "mix": S_Y = Y'Y / (n - 1) of the
# centred traits, and the grid of lambda.
slab_setup <- function(pr, dat) {
  if (pr$slab == 0) return(pr)
  S <- dat$YtY / (dat$n - 1)
  pr$slab_cov <- unname((S + t(S)) / 2)
  pr$lambda_grid <- seq(0, 1, length.out = 21)
  pr
}

pattern_code <- function(priors) {
  pat <- if (is.null(priors[["pattern"]])) "paper" else priors[["pattern"]]
  match(pat, c("paper", "independent", "size", "trait", "size_trait")) - 1L
}
