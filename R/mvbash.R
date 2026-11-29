#' Fit the mvBaSH model
#'
#' Fits the multivariate Bayesian variable selection model of Canida et al.
#' (2025) by Gibbs sampling. Each coefficient \eqn{\beta_{gj,k}} (predictor
#' \eqn{j} in group \eqn{g}, trait \eqn{k}) is the product of an effect size
#' \eqn{b_{gj,k}} and three indicators: \eqn{\alpha_g} (group selected),
#' \eqn{\gamma_{gj}} (predictor selected within its group) and
#' \eqn{\omega_{gj,k}} (predictor acts on trait \eqn{k}). The full model and
#' priors are given in [mvbash_priors()].
#'
#' @section Samplers:
#' Both samplers target the same posterior.
#'
#' * `"collapsed"` (default) is a partially collapsed Gibbs sampler (van Dyk
#'   and Park, 2008). It draws \eqn{\alpha_g} with the effects of group
#'   \eqn{g} integrated out and then those effects given \eqn{\alpha_g}, and for
#'   each predictor it draws \eqn{\gamma_{gj}} and \eqn{\omega_{gj,1..q}} with
#'   \eqn{b_{gj}} integrated out before drawing \eqn{b_{gj}}. A predictor can
#'   then enter the model without its effect first having been drawn, by chance,
#'   near a value that fits. In our tests it found causal predictors within a
#'   few iterations from an empty start where the conditional sampler needed
#'   tens to hundreds, and it gave 1.5-2 times the effective sample size per
#'   iteration at about twice the cost per iteration (\eqn{O(q^3)} per
#'   predictor-trait pair; these figures are for the paper's model in version
#'   2.0). Groups with more than `max_block` effects (\eqn{m_g q}) fall back
#'   to the conditional update of \eqn{\alpha_g}. It is the only sampler for
#'   the pattern priors of [mvbash_priors()], including the default `"size"`;
#'   see `pattern_update` for how their patterns are drawn.
#' * `"conditional"` is the sampler of the paper's supplement: \eqn{b \mid Z}
#'   row by row, then each indicator given \eqn{b} (Kuo and Mallick, 1998),
#'   with the corrected full conditional of \eqn{b} (see the derivations
#'   vignette). It needs `pattern = "paper"`, to which the default prior falls
#'   back with a message.
#'
#' Both samplers keep \eqn{X^\top(Y - XB)} up to date instead of recomputing
#' \eqn{XB}, so after forming \eqn{X^\top X} the cost of an iteration does not
#' depend on \eqn{n}.
#'
#' @param Y \eqn{n \times q} numeric matrix of traits. Columns are centred.
#' @param X \eqn{n \times p} numeric matrix of predictors (e.g. minor allele
#'   counts). Columns are centred, and scaled to unit variance if
#'   `standardize = TRUE`.
#' @param group Length-\eqn{p} vector of group labels (any type; groups need not
#'   be contiguous). `NULL` puts every predictor in its own group, which
#'   removes the group level.
#' @param A Optional length-\eqn{p} annotation (e.g. 1 for an eQTL, 0
#'   otherwise; any numeric covariate is allowed) entering the probit prior
#'   \eqn{\Phi^{-1}(\pi^{(\gamma)}_{gj}) = d_0 + d_1 A_{gj}}.
#' @param priors Hyperparameters from [mvbash_priors()].
#' @param n_iter,burnin,thin Iterations per chain, burn-in, and thinning
#'   interval. Draws `burnin + thin, burnin + 2 * thin, ...` are kept.
#' @param sampler `"collapsed"` or `"conditional"`, see Samplers.
#' @param n_chains Number of chains. Several chains allow R-hat in
#'   [mcmc_diagnostics()]; their draws are pooled in all summaries.
#' @param cores Cores for running chains in parallel (forked processes via
#'   [parallel::mclapply()]; not available on Windows).
#' @param init Starting indicators: `"screen"` (default) switches on the
#'   predictors with a marginal association passing a Bonferroni threshold,
#'   `"empty"` starts from the empty model, `"full"` from the full model. A list
#'   with any of `alpha`, `gamma`, `omega`, `b`, `Sigma`, `s2` overrides the
#'   corresponding starting values.
#' @param standardize Scale the columns of `X` to unit variance. Coefficients
#'   are reported on the standardized scale; use
#'   `coef(fit, scale = "original")` for the original scale.
#' @param max_block Largest group block (\eqn{m_g q}) whose effects the
#'   collapsed sampler integrates out when updating \eqn{\alpha_g}.
#' @param collapse_hyper Update \eqn{s^2}, \eqn{\pi^{(\omega)}} and the probit
#'   coefficients \eqn{d} with the indicators and effects that do not enter
#'   the likelihood integrated out (`docs/derivations.md`, sections 4.5b, 4.8b
#'   and 4.9b). These are the cells of \eqn{b} with \eqn{z_{jk} = 0}, the
#'   \eqn{\omega_{j\cdot}} of excluded predictors and the \eqn{\gamma_j}
#'   of predictors in excluded groups or with \eqn{\omega_{j\cdot} = 0}.
#'   Without this, these hyperparameters condition on draws from their own
#'   prior and mix very slowly (effective sample sizes of 10 to 40 per 2000
#'   draws in the designs of the paper). The target posterior is the same
#'   either way. `FALSE` gives the sampler of version 2.0. The \eqn{s^2} part
#'   needs a proper prior and is skipped for the Jeffreys prior.
#' @param pattern_update How the pattern priors `"size"` and `"independent"`
#'   (see [mvbash_priors()]) update a predictor's trait pattern
#'   (`docs/derivations.md`, sections 4.2b and 4.2c). Ignored for
#'   `pattern = "paper"`.
#'   * `"joint"` draws the pattern from all \eqn{2^q} patterns at once and
#'     keeps Rao-Blackwellised pattern probabilities (`fit$pattern_rb`). It
#'     needs \eqn{q \le 10}.
#'   * `"single"` flips one trait at a time, like the paper's sampler, with
#'     no limit on \eqn{q}.
#'   * `"auto"` (default) uses `"joint"` for \eqn{q \le 4} and `"single"`
#'     above.
#'
#'   In simulations (`legacy/sim/benchmark_pattern_update.md`) both recovered
#'   best subsets equally well. `"joint"` gave more stable pattern
#'   probabilities: two runs chose the same subset 98% of the time instead of
#'   95%. It cost 1.2, 1.9 and 4.8 times the run time of `"single"` at
#'   \eqn{q =} 4, 6 and 8.
#' @param store_b Also store the effect sizes \eqn{b} (including those of
#'   unselected coefficients). Only \eqn{B = Z \odot b} is needed for inference.
#' @param keep_data Keep the standardized `X` and centred `Y` in the fit (used
#'   by [plot_ld()] and for prediction).
#' @param refresh Recompute \eqn{X^\top(Y - XB)} from scratch every `refresh`
#'   iterations to remove floating point drift (0 = never).
#' @param seed Optional random seed. With several chains each chain gets its
#'   own seed derived from it, so results do not depend on `cores`.
#' @param verbose Print progress.
#'
#' @return An object of class `mvbash` with components
#'   * `draws`: posterior draws pooled over chains. `B` (\eqn{p \times q \times S}
#'     array of \eqn{B = Z \odot b}; \eqn{z_{jk} = 1} exactly when
#'     \eqn{B_{jk} \ne 0}), `Sigma` (\eqn{q \times q \times S}), `alpha`
#'     (\eqn{S \times G}), `gamma` (\eqn{S \times p}), `d` (probit
#'     coefficients), `s2`, `pi_alpha`, `pi_omega` (for `pattern = "size"` and `"size_trait"`,
#'     the mean share of traits per included predictor; for `"trait"`, the
#'     mean of the trait rates), `size_prob`
#'     (\eqn{S \times q}, the prior \eqn{P(|z_{gj}| = k \mid z_{gj} \ne 0)} of
#'     each draw), `pi_trait` (\eqn{S \times q} trait rates, `pattern = "trait"`
#'     only), `trait_weight` (\eqn{S \times q} relative trait weights,
#'     `pattern = "size_trait"` only), `lambda` (the slab mixing weight; only meaningful for
#'     `slab = "mix"`), `loglik`, `chain`, and `b` if `store_b = TRUE`;
#'   * `pattern_rb`: Rao-Blackwellised pattern probabilities
#'     (\eqn{p \times 2^q}, first column "none"), for pattern priors with
#'     joint pattern updates; otherwise `NULL`;
#'   * `state`: the final state of each chain (used by [update.mvbash()]);
#'   * `predictor_names`, `trait_names`, `group`, `A`, `settings`, `scaling`,
#'     and `data` (if `keep_data`).
#'
#' @references Canida T, Ke H, Chen S, Ye Z, Ma T (2025). Multivariate Bayesian
#'   variable selection for multi-trait genetic fine mapping. JRSS-C 74(2),
#'   331-351.
#'
#'   van Dyk DA, Park T (2008). Partially collapsed Gibbs samplers. JASA
#'   103(482), 790-796.
#'
#'   Kuo L, Mallick B (1998). Variable selection for regression models.
#'   Sankhya B 60(1), 65-81.
#' @seealso [mvbash_priors()], [pip()], [bfdr()], [best_subset()],
#'   [plot.mvbash()], [mcmc_diagnostics()]
#' @examples
#' set.seed(1)
#' sim <- simulate_mvbash(n = 300, group_sizes = c(5, 10, 5, 10), q = 3,
#'                        n_causal = 3, heterogeneous = TRUE, s2 = 0.1)
#' fit <- mvbash(sim$Y, sim$X, group = sim$group, A = sim$A,
#'               n_iter = 600, burnin = 200)
#' fit
#' head(sort(pip(fit), decreasing = TRUE))
#' @export
mvbash <- function(Y, X, group = NULL, A = NULL, priors = mvbash_priors(),
                   n_iter = 5000, burnin = floor(n_iter / 2), thin = 1,
                   sampler = c("collapsed", "conditional"), n_chains = 1, cores = 1,
                   init = "screen", standardize = TRUE, max_block = 400,
                   store_b = FALSE, keep_data = TRUE, refresh = 100, seed = NULL,
                   collapse_hyper = TRUE, pattern_update = c("auto", "joint", "single"),
                   verbose = FALSE) {
  pattern_update <- match.arg(pattern_update)
  call <- match.call()
  sampler <- match.arg(sampler)
  if (!inherits(priors, "mvbash_priors")) {
    stop("`priors` must come from mvbash_priors().", call. = FALSE)
  }
  check_iterations(n_iter, burnin, thin)
  n_chains <- as.integer(n_chains)
  if (n_chains < 1) stop("`n_chains` must be at least 1.", call. = FALSE)
  dat <- prepare_data(Y, X, group, A, standardize)
  if (pattern_update == "auto") pattern_update <- if (dat$q <= 4) "joint" else "single"
  priors <- check_pattern(priors, sampler, dat$q, pattern_update)
  pr <- slab_setup(resolve_priors(priors, dat$q, ncol(dat$AMAT)), dat)
  if (!is.null(seed)) set.seed(seed)
  seeds <- if (n_chains > 1) sample.int(.Machine$integer.max, n_chains) else NULL
  settings <- list(n_iter = n_iter, burnin = burnin, thin = thin, sampler = sampler,
                   max_block = as.integer(max_block), store_b = store_b,
                   refresh = as.integer(refresh), priors = priors, standardize = standardize,
                   collapse_hyper = isTRUE(collapse_hyper), pattern_update = pattern_update,
                   init = if (is.character(init)) init else "user")
  t0 <- proc.time()[["elapsed"]]
  runs <- run_chains(dat, pr, settings, init, seeds, cores, verbose)
  settings$runtime <- proc.time()[["elapsed"]] - t0
  build_fit(runs, dat, settings, call, keep_data)
}

# Pattern priors other than "paper" need the collapsed sampler, and the joint
# pattern update needs q <= 10.
# The default "size" falls back to "paper"; an explicit choice is an error.
check_pattern <- function(priors, sampler, q, pattern_update = "joint") {
  pat <- if (is.null(priors[["pattern"]])) "paper" else priors[["pattern"]]
  if (pat == "paper") return(priors)
  why <- if (sampler != "collapsed") {
    "needs `sampler = \"collapsed\"`"
  } else if (q > 10 && pattern_update == "joint") {
    "with `pattern_update = \"joint\"` enumerates 2^q patterns and needs q <= 10"
  }
  if (is.null(why)) return(priors)
  if (isTRUE(priors$pattern_explicit)) {
    stop(sprintf("The \"%s\" pattern prior %s.", pat, why), call. = FALSE)
  }
  message(sprintf("Using pattern = \"paper\": the default \"size\" pattern prior %s.", why))
  priors$pattern <- "paper"
  priors
}

check_iterations <- function(n_iter, burnin, thin) {
  ok <- function(x) is.numeric(x) && length(x) == 1 && !is.na(x) && x == round(x)
  if (!ok(n_iter) || n_iter < 1) stop("`n_iter` must be a positive integer.", call. = FALSE)
  if (!ok(burnin) || burnin < 0 || burnin >= n_iter) {
    stop("`burnin` must be an integer in [0, n_iter).", call. = FALSE)
  }
  if (!ok(thin) || thin < 1) stop("`thin` must be a positive integer.", call. = FALSE)
  if ((n_iter - burnin) %/% thin < 1) stop("No draws would be kept; check `thin`.", call. = FALSE)
}

# ---------------------------------------------------------------------------
# Data preparation and initial values
# ---------------------------------------------------------------------------

prepare_data <- function(Y, X, group, A, standardize) {
  Y <- as.matrix(Y)
  X <- as.matrix(X)
  if (!is.numeric(Y) || !is.numeric(X)) stop("`Y` and `X` must be numeric.", call. = FALSE)
  if (anyNA(Y) || anyNA(X)) stop("`Y` and `X` must not contain missing values.", call. = FALSE)
  n <- nrow(Y)
  if (nrow(X) != n) stop("`X` and `Y` must have the same number of rows.", call. = FALSE)
  p <- ncol(X)
  q <- ncol(Y)
  if (n < 3) stop("At least 3 observations are needed.", call. = FALSE)
  pn <- if (is.null(colnames(X))) paste0("x", seq_len(p)) else make.unique(colnames(X))
  tn <- if (is.null(colnames(Y))) paste0("y", seq_len(q)) else make.unique(colnames(Y))
  y_center <- colMeans(Y)
  Y <- sweep(Y, 2, y_center)
  x_center <- colMeans(X)
  X <- sweep(X, 2, x_center)
  x_scale <- sqrt(colSums(X^2) / (n - 1))
  if (any(x_scale < 1e-12)) {
    stop("Constant columns in `X`: ", paste(pn[x_scale < 1e-12], collapse = ", "), call. = FALSE)
  }
  if (!standardize) x_scale <- rep(1, p)
  X <- sweep(X, 2, x_scale, "/")
  dimnames(X) <- list(NULL, pn)
  dimnames(Y) <- list(NULL, tn)

  if (is.null(group)) group <- seq_len(p)
  if (length(group) != p) stop("`group` must have one entry per column of `X`.", call. = FALSE)
  if (anyNA(group)) stop("`group` must not contain missing values.", call. = FALSE)
  gf <- factor(group, levels = unique(group))
  if (is.null(A)) {
    AMAT <- matrix(1, p, 1)
  } else {
    A <- as.numeric(A)
    if (length(A) != p || anyNA(A)) {
      stop("`A` must be a numeric vector with one entry per column of `X`.", call. = FALSE)
    }
    AMAT <- cbind(1, A)
    if (length(unique(A)) < 2) {
      warning("`A` is constant; its coefficient d1 is not identified by the data.", call. = FALSE)
    }
  }
  XtX <- crossprod(X)
  list(n = n, p = p, q = q, X = X, Y = Y, XtX = XtX, XtY = crossprod(X, Y), YtY = crossprod(Y),
       AMAT = unname(AMAT), A = A, group = gf, group0 = as.integer(gf) - 1L, G = nlevels(gf),
       predictor_names = pn, trait_names = tn, x_center = x_center, x_scale = x_scale,
       y_center = y_center)
}

# List passed to the C++ sampler (sufficient statistics only).
cpp_data <- function(dat) {
  dat[c("n", "XtX", "XtY", "YtY", "AMAT", "group0", "G")]
}

init_state <- function(dat, pr, init) {
  n <- dat$n
  p <- dat$p
  q <- dat$q
  user <- if (is.list(init)) init else list()
  mode <- if (is.character(init)) match.arg(init, c("screen", "empty", "full")) else "screen"
  Sigma <- if (!is.null(user$Sigma)) user$Sigma else (dat$YtY + pr$Sigma_scale) / n
  s2 <- if (!is.null(user$s2)) user$s2 else if (pr$s2[2] > 0) pr$s2[2] / (pr$s2[1] + 1) else 0.01
  sizes <- tabulate(dat$group0 + 1L, dat$G)
  alpha <- if (!is.null(user$alpha)) as.numeric(user$alpha) else rep(1, dat$G)
  alpha[sizes == 1] <- 1
  gamma <- if (!is.null(user$gamma)) {
    as.numeric(user$gamma)
  } else if (mode == "empty") {
    rep(0, p)
  } else if (mode == "full") {
    rep(1, p)
  } else {
    bhat <- dat$XtY / diag(dat$XtX)
    se <- sqrt(outer(1 / diag(dat$XtX), diag(dat$YtY) / (n - 1)))
    as.numeric(apply(abs(bhat / se), 1, max) > stats::qnorm(1 - 0.025 / (p * q)))
  }
  omega <- if (!is.null(user$omega)) as.matrix(user$omega) * 1 else matrix(1, p, q)
  if (length(alpha) != dat$G || length(gamma) != p || !all(dim(omega) == c(p, q))) {
    stop("Initial `alpha`, `gamma` or `omega` has the wrong length.", call. = FALSE)
  }
  Z <- omega * (alpha[dat$group0 + 1L] * gamma)
  b <- if (!is.null(user$b)) {
    as.matrix(user$b)
  } else {
    b <- matrix(0, p, q)
    on <- which(rowSums(Z) > 0)
    if (length(on)) {
      b[on, ] <- solve(dat$XtX[on, on, drop = FALSE] + diag(1 / s2, length(on)),
                       dat$XtY[on, , drop = FALSE])
    }
    b
  }
  B <- Z * b
  d <- pr$d_mean
  list(b = b, B = B, W = dat$XtY - dat$XtX %*% B, Sigma = Sigma, Omega = solve(Sigma),
       omega = omega, alpha = alpha, gamma = gamma, d = d, chi = rep(0, p),
       pi_gamma = as.numeric(stats::pnorm(dat$AMAT %*% d)), s2 = s2, pi_alpha = 0.5,
       pi_omega = 0.5, lambda = 0.5, w = rep(1 / q, q), pi_trait = rep(0.5, q), theta_trait = rep(0, q), rb_sum = matrix(0, 0, 0), rb_n = 0)
}

# ---------------------------------------------------------------------------
# Running chains and assembling the fit
# ---------------------------------------------------------------------------

run_one <- function(dat, pr, settings, state, n_iter, burnin, verbose) {
  out <- mvbash_run_cpp(cpp_data(dat), state, pr, as.integer(n_iter), as.integer(burnin),
                        as.integer(settings$thin),
                        if (settings$sampler == "collapsed") 0L else 1L,
                        settings$max_block, settings$refresh, settings$store_b, verbose,
                        collapse_code(settings, pr),
                        if (identical(settings$pattern_update, "single")) 1L else 0L)
  out
}

# Bit mask for mvbash_run_cpp(): 1 = collapsed s2 (proper prior only),
# 2 = collapsed probit and pi_omega. Fits from version 2.0 have no
# `collapse_hyper` setting and keep the original sampler in update().
collapse_code <- function(settings, pr) {
  if (!isTRUE(settings$collapse_hyper)) return(0L)
  as.integer(2L + if (all(pr$s2 > 0)) 1L else 0L)
}

run_chains <- function(dat, pr, settings, init, seeds, cores, verbose, states = NULL,
                       n_iter = settings$n_iter, burnin = settings$burnin) {
  n_chains <- if (!is.null(states)) length(states) else max(1L, length(seeds))
  one <- function(ch) {
    if (!is.null(seeds)) set.seed(seeds[ch])
    st <- if (!is.null(states)) states[[ch]] else init_state(dat, pr, init)
    run_one(dat, pr, settings, st, n_iter, burnin, verbose && ch == 1)
  }
  if (cores > 1 && n_chains > 1 && .Platform$OS.type != "windows") {
    runs <- parallel::mclapply(seq_len(n_chains), one, mc.cores = min(cores, n_chains))
    bad <- vapply(runs, inherits, logical(1), "try-error")
    if (any(bad)) stop("A chain failed: ", as.character(runs[[which(bad)[1]]]), call. = FALSE)
    runs
  } else {
    lapply(seq_len(n_chains), one)
  }
}

bind_draws <- function(runs) {
  dl <- lapply(runs, `[[`, "draws")
  cat3 <- function(nm) {
    arrs <- lapply(dl, `[[`, nm)
    dims <- dim(arrs[[1]])
    array(unlist(arrs, use.names = FALSE),
          c(dims[1], dims[2], sum(vapply(arrs, function(a) dim(a)[3], numeric(1)))))
  }
  out <- list(B = cat3("B"), Sigma = cat3("Sigma"),
              alpha = do.call(rbind, lapply(dl, `[[`, "alpha")),
              gamma = do.call(rbind, lapply(dl, `[[`, "gamma")),
              d = do.call(rbind, lapply(dl, `[[`, "d")),
              s2 = unlist(lapply(dl, `[[`, "s2")), pi_alpha = unlist(lapply(dl, `[[`, "pi_alpha")),
              pi_omega = unlist(lapply(dl, `[[`, "pi_omega")),
              size_prob = do.call(rbind, lapply(dl, `[[`, "size_prob")),
              pi_trait = do.call(rbind, lapply(dl, `[[`, "pi_trait")),
              trait_weight = do.call(rbind, lapply(dl, `[[`, "trait_weight")),
              lambda = unlist(lapply(dl, `[[`, "lambda")),
              loglik = unlist(lapply(dl, `[[`, "loglik")),
              chain = rep(seq_along(dl), vapply(dl, function(x) length(x$s2), numeric(1))))
  if (!is.null(dl[[1]]$b)) out$b <- cat3("b")
  out
}

name_draws <- function(draws, dat) {
  pn <- dat$predictor_names
  tn <- dat$trait_names
  dimnames(draws$B) <- list(pn, tn, NULL)
  if (!is.null(draws$b)) dimnames(draws$b) <- list(pn, tn, NULL)
  dimnames(draws$Sigma) <- list(tn, tn, NULL)
  colnames(draws$alpha) <- levels(dat$group)
  colnames(draws$gamma) <- pn
  colnames(draws$d) <- if (ncol(draws$d) == 2) c("d0", "d1") else "d0"
  if (!is.null(draws$size_prob)) colnames(draws$size_prob) <- seq_len(ncol(draws$size_prob))
  if (!is.null(draws$pi_trait)) colnames(draws$pi_trait) <- tn
  if (!is.null(draws$trait_weight)) colnames(draws$trait_weight) <- tn
  draws
}

# Rao-Blackwellised pattern probabilities pooled over chains (pattern models):
# p x 2^q, column c + 1 is the pattern with bit pattern c (column 1 = excluded).
pattern_rb <- function(states, dat) {
  n <- sum(vapply(states, function(s) if (is.null(s$rb_n)) 0 else s$rb_n, numeric(1)))
  if (n == 0 || !length(states[[1]]$rb_sum)) return(NULL)
  out <- Reduce(`+`, lapply(states, `[[`, "rb_sum")) / n
  dimnames(out) <- list(dat$predictor_names, c("none", subset_labels(dat$trait_names)))
  out
}

build_fit <- function(runs, dat, settings, call, keep_data) {
  draws <- name_draws(bind_draws(runs), dat)
  states <- lapply(runs, `[[`, "state")
  fit <- list(draws = draws, state = states, predictor_names = dat$predictor_names,
              trait_names = dat$trait_names, group = dat$group, A = dat$A,
              settings = settings, call = call,
              scaling = list(x_center = dat$x_center, x_scale = dat$x_scale,
                             y_center = dat$y_center),
              suff = dat[c("n", "p", "q", "XtX", "XtY", "YtY", "AMAT", "group0", "G")],
              data = if (keep_data) list(X = dat$X, Y = dat$Y) else NULL)
  fit$pattern_rb <- pattern_rb(states, dat)
  class(fit) <- "mvbash"
  fit
}

#' Continue the chains of an mvBaSH fit
#'
#' Runs every chain of `object` for `n_iter` more iterations from its final
#' state and appends the new draws (no burn-in is discarded). This replaces
#' `f_extend()` of earlier versions.
#'
#' @param object An `mvbash` fit.
#' @param n_iter Additional iterations per chain.
#' @param priors Optional new hyperparameters (used by [mcem_nu()]).
#' @param append If `FALSE`, the new draws replace the old ones.
#' @param cores Cores for running chains in parallel.
#' @param verbose Print progress.
#' @param ... Unused.
#' @return The updated `mvbash` object.
#' @examples
#' set.seed(2)
#' sim <- simulate_mvbash(n = 200, group_sizes = c(5, 5, 5), q = 2, n_causal = 2, s2 = 0.1)
#' fit <- mvbash(sim$Y, sim$X, sim$group, n_iter = 200, burnin = 100)
#' fit <- update(fit, n_iter = 100)
#' length(fit$draws$s2)
#' @export
update.mvbash <- function(object, n_iter = 1000, priors = NULL, append = TRUE, cores = 1,
                          verbose = FALSE, ...) {
  settings <- object$settings
  if (!is.null(priors)) {
    if (!inherits(priors, "mvbash_priors")) stop("`priors` must come from mvbash_priors().", call. = FALSE)
    settings$priors <- priors
  }
  dat <- object$suff
  dat$predictor_names <- object$predictor_names
  dat$trait_names <- object$trait_names
  dat$group <- object$group
  pr <- slab_setup(resolve_priors(settings$priors, dat$q, ncol(dat$AMAT)), dat)
  if (pr$pattern != pattern_code(object$settings$priors)) {
    stop("`update()` cannot change the pattern prior; refit with mvbash().", call. = FALSE)
  }
  if (pr$slab != slab_code(object$settings$priors)) {
    stop("`update()` cannot change the slab; refit with mvbash().", call. = FALSE)
  }
  n_chains <- length(object$state)
  if (!append) object$state <- lapply(object$state, function(s) {
    s$rb_sum <- matrix(0, 0, 0)
    s$rb_n <- 0
    s
  })
  seeds <- if (n_chains > 1) sample.int(.Machine$integer.max, n_chains) else NULL
  t0 <- proc.time()[["elapsed"]]
  runs <- run_chains(dat, pr, settings, NULL, seeds, cores, verbose, states = object$state,
                     n_iter = n_iter, burnin = 0L)
  new <- name_draws(bind_draws(runs), dat)
  if (append) {
    old <- object$draws
    S_old <- length(old$s2)
    nc <- n_chains
    # Re-interleave so that the draws of each chain stay contiguous.
    ord <- function(ch_old, ch_new) {
      c(unlist(lapply(seq_len(nc), function(ch) c(which(ch_old == ch), S_old + which(ch_new == ch)))))
    }
    o <- ord(old$chain, new$chain)
    cat3 <- function(a, b) {
      x <- array(c(a, b), c(dim(a)[1:2], dim(a)[3] + dim(b)[3]), dimnames = dimnames(a))
      x[, , o, drop = FALSE]
    }
    rb <- function(a, b) rbind(a, b)[o, , drop = FALSE]
    cv <- function(a, b) c(a, b)[o]
    merged <- list(B = cat3(old$B, new$B), Sigma = cat3(old$Sigma, new$Sigma),
                   alpha = rb(old$alpha, new$alpha), gamma = rb(old$gamma, new$gamma),
                   d = rb(old$d, new$d), s2 = cv(old$s2, new$s2),
                   pi_alpha = cv(old$pi_alpha, new$pi_alpha),
                   pi_omega = cv(old$pi_omega, new$pi_omega), loglik = cv(old$loglik, new$loglik),
                   size_prob = if (!is.null(old$size_prob)) rb(old$size_prob, new$size_prob),
                   pi_trait = if (!is.null(old$pi_trait)) rb(old$pi_trait, new$pi_trait),
                   trait_weight = if (!is.null(old$trait_weight)) rb(old$trait_weight, new$trait_weight),
                   lambda = if (!is.null(old$lambda)) cv(old$lambda, new$lambda),
                   chain = cv(old$chain, new$chain))
    if (!is.null(old$b) && !is.null(new$b)) merged$b <- cat3(old$b, new$b)
    object$draws <- merged
    object$settings$n_iter <- object$settings$n_iter + n_iter
  } else {
    object$draws <- new
    object$settings$n_iter <- n_iter
    object$settings$burnin <- 0
  }
  object$state <- lapply(runs, `[[`, "state")
  object$pattern_rb <- pattern_rb(object$state, dat)
  object$settings$priors <- settings$priors
  object$settings$runtime <- object$settings$runtime + proc.time()[["elapsed"]] - t0
  object
}
