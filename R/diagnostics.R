# Convergence diagnostics and Monte Carlo EM for the s2 prior.

# Effective sample size of one chain (Geyer's initial monotone sequence).
ess_chain <- function(x) {
  n <- length(x)
  if (n < 4 || stats::var(x) == 0) return(if (stats::var(x) == 0) NA_real_ else n)
  ac <- stats::acf(x, lag.max = min(n - 1, 1000), plot = FALSE)$acf[, 1, 1]
  pairs <- ac[seq(1, length(ac) - 1, 2)] + ac[seq(2, length(ac), 2)]
  k <- which(pairs <= 0)[1]
  pairs <- pairs[seq_len(if (is.na(k)) length(pairs) else k - 1)]
  if (length(pairs) > 1) pairs <- cummin(pairs)
  tau <- -1 + 2 * sum(pairs)
  n / max(tau, 1 / n)
}

# Split R-hat (Gelman et al., BDA3) over chains, each split in halves.
rhat_split <- function(x, chain) {
  pieces <- unlist(lapply(split(x, chain), function(v) {
    h <- floor(length(v) / 2)
    if (h < 2) return(list())
    list(v[seq_len(h)], v[h + seq_len(h)])
  }), recursive = FALSE)
  if (length(pieces) < 2) return(NA_real_)
  m <- length(pieces)
  n <- min(lengths(pieces))
  pieces <- lapply(pieces, `[`, seq_len(n))
  means <- vapply(pieces, mean, numeric(1))
  vars <- vapply(pieces, stats::var, numeric(1))
  W <- mean(vars)
  if (W == 0) return(NA_real_)
  Bv <- n * stats::var(means)
  sqrt(((n - 1) / n * W + Bv / n) / W)
}

#' MCMC convergence diagnostics
#'
#' Posterior mean, standard deviation, effective sample size (summed over
#' chains) and split R-hat for the scalar parameters (see [plot_trace()];
#' including the slab weight `lambda` for `slab = "mix"` and the size weights
#' `w[k]` for `pattern = "size"`), the residual variances, the model size and
#' the inclusion indicators of the top predictors. R-hat needs at least two chains
#' or one chain long enough to split; values above about 1.01-1.05 suggest
#' running longer.
#'
#' @param fit An `mvbash` fit.
#' @param predictors Predictors whose indicators \eqn{1(\beta_{gj} \ne 0)} are
#'   also checked; default the 5 with the largest PIP.
#' @return A data frame with one row per quantity.
#' @examples
#' set.seed(1)
#' sim <- simulate_mvbash(n = 200, group_sizes = c(5, 5, 5), q = 2, n_causal = 2, s2 = 0.1)
#' fit <- mvbash(sim$Y, sim$X, sim$group, n_iter = 400, burnin = 200, n_chains = 2)
#' mcmc_diagnostics(fit)
#' @export
mcmc_diagnostics <- function(fit, predictors = NULL) {
  check_fit(fit)
  tr <- trace_matrix(fit, default_traces(fit, c(if (fit_pattern(fit) == "size") "size_weights",
                                                 "Sigma")))
  if (is.null(predictors)) predictors <- names(utils::head(sort(pip(fit), decreasing = TRUE), 5))
  for (j in predictors) {
    tr <- cbind(tr, stats::setNames(data.frame(as.numeric(colSums(fit$draws$B[j, , ] != 0) > 0)),
                                    paste0("included[", j, "]")))
  }
  tr <- as.matrix(tr)
  ch <- fit$draws$chain
  out <- data.frame(
    parameter = colnames(tr),
    mean = colMeans(tr),
    sd = apply(tr, 2, stats::sd),
    ess = apply(tr, 2, function(x) sum(vapply(split(x, ch), ess_chain, numeric(1)))),
    rhat = apply(tr, 2, rhat_split, chain = ch),
    stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}

#' Convert draws to a coda object
#'
#' @param fit An `mvbash` fit.
#' @param which Scalar quantities to include (see [plot_trace()]). `NULL`
#'   (default) gives the quantities of [mcmc_diagnostics()] other than the
#'   inclusion indicators.
#' @return A `coda::mcmc.list` with one element per chain.
#' @export
as_mcmc <- function(fit, which = NULL) {
  check_fit(fit)
  if (is.null(which)) {
    which <- default_traces(fit, c(if (fit_pattern(fit) == "size") "size_weights", "Sigma"))
  }
  if (!requireNamespace("coda", quietly = TRUE)) stop("Package 'coda' is required.", call. = FALSE)
  tr <- trace_matrix(fit, which)
  ch <- fit$draws$chain
  coda::mcmc.list(lapply(sort(unique(ch)), function(c) {
    coda::mcmc(tr[ch == c, , drop = FALSE], thin = fit$settings$thin)
  }))
}

#' Monte Carlo EM for the rate of the s2 prior
#'
#' The paper places \eqn{s^2 \sim IG(a, \nu)} with \eqn{a = 1} and chooses
#' \eqn{\nu} by Monte Carlo EM (supplementary section 1): at round \eqn{m},
#' \deqn{\nu^{(m)} = a / E_{\nu^{(m-1)}}[1/s^2 \mid Y],}
#' the expectation being estimated from the Gibbs draws under
#' \eqn{\nu^{(m-1)}}. Each round continues the chain from the previous state
#' and averages \eqn{1/s^2} over the second half of its draws. The posterior of
#' \eqn{s^2} depends strongly on this prior (it is informed only by the
#' coefficients that are currently selected), so tuning \eqn{\nu} is
#' recommended when the default is in doubt.
#'
#' @param Y,X,group,A Data, as in [mvbash()].
#' @param priors Other hyperparameters; the shape of `priors$s2` is kept as
#'   \eqn{a} and its rate is the starting value of \eqn{\nu}.
#' @param rounds Maximum number of EM rounds.
#' @param n_iter Iterations per round.
#' @param tol Stop when the relative change in \eqn{\nu} is below `tol`.
#' @param ... Further arguments for [mvbash()] (e.g. `sampler`, `seed`).
#' @return A list with the final `nu`, the `path` of \eqn{\nu} over rounds,
#'   and `priors`, the [mvbash_priors()] object with the tuned rate, ready for
#'   a final [mvbash()] run.
#' @examples
#' \donttest{
#' set.seed(1)
#' sim <- simulate_mvbash(n = 300, group_sizes = c(5, 10, 5, 10), q = 3, n_causal = 3, s2 = 0.1)
#' em <- mcem_nu(sim$Y, sim$X, sim$group, rounds = 5, n_iter = 400)
#' em$path
#' fit <- mvbash(sim$Y, sim$X, sim$group, priors = em$priors, n_iter = 2000)
#' }
#' @export
mcem_nu <- function(Y, X, group = NULL, A = NULL, priors = mvbash_priors(), rounds = 10,
                    n_iter = 1000, tol = 0.02, ...) {
  a <- priors$s2[1]
  nu <- priors$s2[2]
  if (a <= 0 || nu <= 0) stop("`priors$s2` must be a proper IG(a, nu) prior.", call. = FALSE)
  set_nu <- function(pr, nu) {
    pr$s2 <- c(a, nu)
    pr
  }
  fit <- mvbash(Y, X, group, A, priors = set_nu(priors, nu), n_iter = n_iter,
                burnin = floor(n_iter / 2), keep_data = FALSE, ...)
  path <- nu
  for (m in seq_len(rounds)) {
    new_nu <- a / mean(1 / fit$draws$s2)
    path <- c(path, new_nu)
    done <- abs(new_nu - nu) / nu < tol
    nu <- new_nu
    if (done || m == rounds) break
    fit <- stats::update(fit, n_iter = n_iter, priors = set_nu(priors, nu), append = FALSE)
    keep <- seq_along(fit$draws$s2) > length(fit$draws$s2) / 2
    fit$draws$s2 <- fit$draws$s2[keep]
  }
  list(nu = nu, path = path, priors = set_nu(priors, nu))
}
