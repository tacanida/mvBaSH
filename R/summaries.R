# Posterior summaries of mvBaSH fits.

check_fit <- function(fit) {
  if (!inherits(fit, "mvbash")) stop("`fit` must be an mvbash object.", call. = FALSE)
  invisible(fit)
}

# S x p x q logical array of z_jk = 1(B_jk != 0) is avoided: work on B directly.
nonzero <- function(fit) fit$draws$B != 0

#' Posterior inclusion probabilities
#'
#' `pip()` returns the predictor-level PIP of equation (10) of the paper,
#' \eqn{PIP_{gj} = P(\bigcup_k \{\beta_{gj,k} \ne 0\} \mid X, Y)}, the
#' posterior probability that predictor \eqn{gj} affects at least one trait.
#' `trait_pip()` returns the \eqn{p \times q} matrix of
#' \eqn{P(\beta_{gj,k} \ne 0 \mid X, Y)}, and `group_pip()` the probability that
#' at least one predictor of the group affects at least one trait.
#'
#' The indicators \eqn{\alpha_g}, \eqn{\gamma_{gj}} and \eqn{\omega_{gj,k}} are
#' not separately identified when their product is zero (Remark 5 of the
#' paper), so all PIPs are computed from \eqn{z_{gj,k} = 1(\beta_{gj,k} \ne 0)}.
#'
#' @param fit An `mvbash` fit.
#' @return `pip()` and `group_pip()`: named numeric vectors. `trait_pip()`: a
#'   \eqn{p \times q} matrix.
#' @seealso [bfdr()], [subset_pip()]
#' @examples
#' set.seed(1)
#' sim <- simulate_mvbash(n = 200, group_sizes = c(5, 5, 5), q = 2, n_causal = 2, s2 = 0.1)
#' fit <- mvbash(sim$Y, sim$X, sim$group, n_iter = 400, burnin = 200)
#' round(pip(fit), 2)
#' round(trait_pip(fit)[sim$causal, ], 2)
#' group_pip(fit)
#' @export
pip <- function(fit) {
  check_fit(fit)
  nz <- nonzero(fit)
  any_k <- apply(nz, c(1, 3), any)
  stats::setNames(rowMeans(any_k), fit$predictor_names)
}

#' @rdname pip
#' @export
trait_pip <- function(fit) {
  check_fit(fit)
  apply(nonzero(fit), c(1, 2), mean)
}

#' @rdname pip
#' @export
group_pip <- function(fit) {
  check_fit(fit)
  any_k <- apply(nonzero(fit), c(1, 3), any)
  g <- fit$group
  out <- vapply(levels(g), function(l) mean(colSums(any_k[g == l, , drop = FALSE]) > 0),
                numeric(1))
  stats::setNames(out, levels(g))
}

#' Bayesian false discovery rate selection
#'
#' Finds the PIP threshold that controls the Bayesian FDR of Newton et al.
#' (2004) (equation 11 of the paper),
#' \deqn{BFDR(t) = \frac{\sum_j P_j(H_0) d_j(t)}{\sum_j d_j(t)}, \quad
#'   d_j(t) = 1\{P_j(H_0) < t\},}
#' with \eqn{P_j(H_0) = 1 - PIP_j}, at level `alpha`. The rule selects the
#' largest set of top-ranked predictors whose BFDR is at most `alpha`;
#' predictors tied at the boundary are either all selected or all excluded.
#' Earlier versions picked the threshold whose BFDR was closest to `alpha`,
#' which could exceed it.
#'
#' @param pips Numeric vector of PIPs, e.g. from [pip()]; or an `mvbash` fit,
#'   in which case predictor PIPs are used.
#' @param alpha Target BFDR level.
#' @return The PIP threshold: predictors with `pips >= threshold` are selected.
#'   A value above 1 means nothing can be selected. The attributes `bfdr`
#'   (achieved BFDR) and `n_selected` are attached.
#' @references Newton MA, Noueiry A, Sarkar D, Ahlquist P (2004). Detecting
#'   differential gene expression with a semiparametric hierarchical mixture
#'   method. Biostatistics 5(2), 155-176.
#' @seealso [selected()]
#' @examples
#' pips <- c(0.99, 0.95, 0.6, 0.2, 0.01)
#' thr <- bfdr(pips, 0.1)
#' pips >= thr
#' @export
bfdr <- function(pips, alpha = 0.05) {
  if (inherits(pips, "mvbash")) pips <- pip(pips)
  if (!is.numeric(pips) || anyNA(pips) || any(pips < 0 | pips > 1)) {
    stop("`pips` must be probabilities without missing values.", call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1 || alpha < 0 || alpha > 1) {
    stop("`alpha` must be a single number in [0, 1].", call. = FALSE)
  }
  phat <- sort(1 - unname(pips))
  fdr <- cumsum(phat) / seq_along(phat)
  ends <- c(phat[-1] > phat[-length(phat)], TRUE)   # last index of each tie block
  ok <- which(fdr <= alpha + 1e-12 & ends)
  k <- if (length(ok)) max(ok) else 0L
  thr <- if (k == 0) 1 + .Machine$double.eps else 1 - phat[k]
  structure(thr, bfdr = if (k == 0) 0 else fdr[k], n_selected = k)
}

#' Predictors selected at a Bayesian FDR level
#'
#' @param fit An `mvbash` fit.
#' @param alpha BFDR level passed to [bfdr()].
#' @param level `"predictor"` (default) or `"group"`.
#' @return Character vector of selected predictor (or group) names, ordered by
#'   decreasing PIP.
#' @examples
#' set.seed(1)
#' sim <- simulate_mvbash(n = 200, group_sizes = c(5, 5, 5), q = 2, n_causal = 2, s2 = 0.1)
#' fit <- mvbash(sim$Y, sim$X, sim$group, n_iter = 400, burnin = 200)
#' selected(fit, 0.1)
#' @export
selected <- function(fit, alpha = 0.05, level = c("predictor", "group")) {
  level <- match.arg(level)
  pp <- if (level == "predictor") pip(fit) else group_pip(fit)
  thr <- bfdr(pp, alpha)
  sel <- pp[pp >= thr]
  names(sort(sel, decreasing = TRUE))
}

#' Posterior estimates of the coefficient matrix
#'
#' The posterior median is the estimator used in the paper (supplement
#' section 2: under orthogonal design it is a soft-thresholding estimator
#' with the oracle property). Medians are exactly zero for coefficients with
#' \eqn{P(\beta_{gj,k} \ne 0) < 1/2}.
#'
#' @param object An `mvbash` fit.
#' @param type `"median"` (default) or `"mean"`.
#' @param scale `"standardized"` (per standard deviation of each predictor,
#'   the scale the model was fitted on) or `"original"` (per unit of `X`).
#' @param ... Unused.
#' @return A \eqn{p \times q} matrix.
#' @export
coef.mvbash <- function(object, type = c("median", "mean"),
                        scale = c("standardized", "original"), ...) {
  type <- match.arg(type)
  scale <- match.arg(scale)
  f <- if (type == "median") stats::median else mean
  est <- apply(object$draws$B, c(1, 2), f)
  if (scale == "original") est <- est / object$scaling$x_scale
  est
}

#' Predict traits from an mvBaSH fit
#'
#' @param object An `mvbash` fit.
#' @param newdata Matrix of predictors on the original scale (same columns as
#'   the `X` used for fitting). `NULL` uses the fitted data.
#' @param type Estimator of \eqn{B} (see [coef.mvbash()]).
#' @param ... Unused.
#' @return An \eqn{n \times q} matrix of predicted traits (original scale,
#'   including the trait means).
#' @export
predict.mvbash <- function(object, newdata = NULL, type = c("median", "mean"), ...) {
  type <- match.arg(type)
  Bh <- stats::coef(object, type = type, scale = "standardized")
  if (is.null(newdata)) {
    if (is.null(object$data)) stop("Fit has no stored data; supply `newdata`.", call. = FALSE)
    Xs <- object$data$X
  } else {
    newdata <- as.matrix(newdata)
    if (ncol(newdata) != nrow(Bh)) stop("`newdata` has the wrong number of columns.", call. = FALSE)
    Xs <- sweep(sweep(newdata, 2, object$scaling$x_center), 2, object$scaling$x_scale, "/")
  }
  out <- sweep(Xs %*% Bh, 2, object$scaling$y_center, "+")
  colnames(out) <- object$trait_names
  out
}

#' Interval summaries of predictor-trait effects
#'
#' One row per predictor and trait with the trait-level PIP, the posterior
#' median and mean of \eqn{\beta_{gj,k}}, a credible interval from all draws
#' (which includes the point mass at zero), and the mean and interval of the
#' effect conditional on inclusion (\eqn{\beta_{gj,k} \mid \beta_{gj,k} \ne 0}).
#'
#' @param fit An `mvbash` fit.
#' @param predictors Predictor names or indices; default the predictors
#'   selected at BFDR `alpha` (all predictors if none is selected).
#' @param alpha BFDR level for the default predictors.
#' @param probs Interval probabilities.
#' @param scale `"standardized"` or `"original"`, see [coef.mvbash()].
#' @return A data frame.
#' @examples
#' set.seed(1)
#' sim <- simulate_mvbash(n = 200, group_sizes = c(5, 5, 5), q = 2, n_causal = 2, s2 = 0.1)
#' fit <- mvbash(sim$Y, sim$X, sim$group, n_iter = 400, burnin = 200)
#' trait_effects(fit)
#' @export
trait_effects <- function(fit, predictors = NULL, alpha = 0.05, probs = c(0.025, 0.975),
                    scale = c("standardized", "original")) {
  check_fit(fit)
  scale <- match.arg(scale)
  pr <- pick_predictors(fit, predictors, alpha, fallback = "all")
  tp <- trait_pip(fit)
  rows <- list()
  for (j in pr) {
    jj <- match(j, fit$predictor_names)
    sc <- if (scale == "original") fit$scaling$x_scale[jj] else 1
    for (k in seq_along(fit$trait_names)) {
      x <- fit$draws$B[jj, k, ] / sc
      nzx <- x[x != 0]
      ci <- stats::quantile(x, probs, names = FALSE)
      cci <- if (length(nzx)) stats::quantile(nzx, probs, names = FALSE) else c(NA, NA)
      rows[[length(rows) + 1]] <- data.frame(
        predictor = j, group = as.character(fit$group[jj]), trait = fit$trait_names[k],
        pip = tp[jj, k], median = stats::median(x), mean = mean(x), lower = ci[1], upper = ci[2],
        cond_mean = if (length(nzx)) mean(nzx) else NA_real_, cond_lower = cci[1],
        cond_upper = cci[2], stringsAsFactors = FALSE)
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# Resolve a predictor selection: explicit names/indices, else BFDR-selected.
pick_predictors <- function(fit, predictors, alpha, fallback = c("all", "top", "error"),
                            n_top = 20) {
  fallback <- match.arg(fallback)
  pn <- fit$predictor_names
  if (!is.null(predictors)) {
    if (is.numeric(predictors)) predictors <- pn[predictors]
    bad <- setdiff(predictors, pn)
    if (length(bad)) stop("Unknown predictors: ", paste(bad, collapse = ", "), call. = FALSE)
    return(predictors)
  }
  sel <- selected(fit, alpha)
  if (length(sel)) return(sel)
  switch(fallback,
         all = pn,
         top = names(sort(pip(fit), decreasing = TRUE))[seq_len(min(n_top, length(pn)))],
         error = stop(sprintf("No predictor passes BFDR %.2f; supply `predictors` or raise `alpha`.",
                              alpha), call. = FALSE))
}

#' Posterior residual covariance and correlation
#'
#' @param fit An `mvbash` fit.
#' @return A list with the posterior mean of \eqn{\Sigma} (`Sigma`) and of the
#'   residual correlation matrix (`correlation`), and posterior 95% intervals
#'   of the correlations (`lower`, `upper`).
#' @export
residual_cov <- function(fit) {
  check_fit(fit)
  S <- fit$draws$Sigma
  R <- array(apply(S, 3, stats::cov2cor), dim(S), dimnames(S))
  list(Sigma = apply(S, c(1, 2), mean), correlation = apply(R, c(1, 2), mean),
       lower = apply(R, c(1, 2), stats::quantile, 0.025),
       upper = apply(R, c(1, 2), stats::quantile, 0.975))
}

#' @export
print.mvbash <- function(x, ...) {
  d <- x$draws
  st <- x$settings
  cat("mvBaSH fit (", st$sampler, " sampler)\n", sep = "")
  cat(sprintf("  n = %d, p = %d predictors in %d groups, q = %d traits\n", x$suff$n, x$suff$p,
              x$suff$G, x$suff$q))
  cat(sprintf("  %d chain(s) x %d iterations, burn-in %d, thin %d -> %d draws (%.1fs)\n",
              length(x$state), st$n_iter, st$burnin, st$thin, length(d$s2), st$runtime))
  pp <- pip(x)
  thr <- bfdr(pp, 0.05)
  cat(sprintf("  predictors selected at BFDR 0.05: %d", attr(thr, "n_selected")))
  top <- utils::head(sort(pp, decreasing = TRUE), 5)
  cat("\n  top PIPs:", paste(sprintf("%s %.3f", names(top), top), collapse = ", "), "\n")
  pat <- fit_pattern(x)
  cat(sprintf("  posterior mean model size %.1f, s2 %.3g, pi_alpha %.3f, %s %.3f\n",
              mean(apply(d$B != 0, 3, sum)), mean(d$s2), mean(d$pi_alpha),
              switch(pat, size = , size_trait = "mean trait share", trait = "mean trait rate",
                     "pi_omega"),
              mean(d$pi_omega)))
  if (pat != "paper") {
    cat(sprintf("  pattern prior \"%s\"; P(size = 1..q | included):", pat),
        sprintf("%.2f", colMeans(d$size_prob)), "\n")
  }
  if (pat == "size_trait") {
    cat("  relative trait weights:", paste(sprintf("%s %.2f", x$trait_names,
                                                   colMeans(d$trait_weight)), collapse = ", "), "\n")
  }
  if (pat == "trait") {
    cat("  trait rates:", paste(sprintf("%s %.2f", x$trait_names, colMeans(d$pi_trait)),
                               collapse = ", "), "\n")
  }
  sl <- fit_slab(x)
  if (sl != "sigma") {
    cat(sprintf("  slab \"%s\"%s\n", sl,
                if (sl == "mix") sprintf(", posterior mean lambda %.2f", mean(d$lambda)) else ""))
  }
  invisible(x)
}

#' Summarise an mvBaSH fit
#'
#' Selects predictors at BFDR level `alpha` and reports, for each, its group,
#' PIP, trait-level PIPs and the traits with trait-level PIP of at least 0.5
#' (the support of the posterior median; `-` if there are none), together with hyperparameter
#' summaries. The hyperparameters follow the fitted model: for
#' `pattern = "size"` the table gives the size weights `w[k]` and the mean
#' trait share (`trait_share`) instead of \eqn{\pi^{(\omega)}}, for
#' `pattern = "trait"` the trait rates `pi[trait]` and their mean, for
#' `pattern = "size_trait"` the size weights and the relative trait weights
#' `weight[trait]`, and for
#' `slab = "mix"` it includes \eqn{\lambda}. Use [best_subset()] for the most
#' probable trait subset of each selected predictor, or the permutation method
#' of the paper.
#'
#' @param object An `mvbash` fit.
#' @param alpha BFDR level.
#' @param ... Unused.
#' @return An object of class `summary.mvbash`.
#' @export
summary.mvbash <- function(object, alpha = 0.05, ...) {
  pp <- pip(object)
  thr <- bfdr(pp, alpha)
  sel <- names(sort(pp[pp >= thr], decreasing = TRUE))
  tp <- trait_pip(object)
  tab <- data.frame(predictor = sel, group = as.character(object$group[match(sel, names(pp))]),
                    pip = unname(pp[sel]), stringsAsFactors = FALSE)
  if (length(sel)) {
    tpm <- tp[sel, , drop = FALSE]
    colnames(tpm) <- paste0("pip_", object$trait_names)
    tab <- cbind(tab, round(tpm, 3))
    tab$traits <- apply(tp[sel, , drop = FALSE] >= 0.5, 1,
                        function(z) if (any(z)) paste(object$trait_names[z], collapse = ",") else "-")
  }
  extra <- pattern_extra(object)
  hyp <- trace_matrix(object, setdiff(default_traces(object, extra), c("loglik", "size")))
  hyper <- t(apply(hyp, 2, function(x) c(mean = mean(x), stats::quantile(x, c(0.025, 0.975)))))
  structure(list(table = tab, alpha = alpha, threshold = as.numeric(thr),
                 bfdr = attr(thr, "bfdr"), hyper = hyper,
                 group_pip = group_pip(object), residual = residual_cov(object)$correlation,
                 fit = object), class = "summary.mvbash")
}

#' @export
print.summary.mvbash <- function(x, digits = 3, ...) {
  print(x$fit)
  cat(sprintf("\nPredictors selected at BFDR %.3g (PIP >= %.3f, achieved BFDR %.3f):\n",
              x$alpha, min(x$threshold, 1), x$bfdr))
  if (nrow(x$table)) print(x$table, digits = digits, row.names = FALSE) else cat("  none\n")
  cat("\nHyperparameters (posterior mean and 95% interval):\n")
  print(round(x$hyper, digits))
  cat("\nPosterior mean residual correlation:\n")
  print(round(x$residual, 2))
  invisible(x)
}
