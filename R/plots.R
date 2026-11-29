# Graphics for mvBaSH fits (base R graphics only).
#
# One palette throughout: categorical series in a fixed order, a sequential
# white-to-blue scale for probabilities, a blue-grey-red diverging scale for
# signed quantities, and grey for "not selected". Multi-panel functions set
# and restore par(); single-panel functions draw into the current device.

.mv_col <- list(
  ink = "#0b0b0b", ink2 = "#52514e", muted = "#898781", grid = "#e1e0d9",
  surface = "#fcfcfb", neutral = "#f0efec", neg = "#2a78d6", pos = "#e34948",
  other = "#b8b7b1",
  series = c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300",
             "#6250d6", "#e34948")
)

.mv_par <- function(...) {
  graphics::par(bg = .mv_col$surface, fg = .mv_col$ink2, col.axis = .mv_col$ink2,
                col.lab = .mv_col$ink2, col.main = .mv_col$ink, font.main = 1,
                cex.main = 1, las = 1, tcl = -0.2, mgp = c(2, 0.5, 0), bty = "n", ...)
}

.series <- function(k) rep(.mv_col$series, length.out = k)

.sequential <- function(n = 101) grDevices::colorRampPalette(c("#ffffff", "#9cc3ee", .mv_col$neg, "#0f3f7a"))(n)

.diverging <- function(n = 101) {
  grDevices::colorRampPalette(c(.mv_col$neg, .mv_col$neutral, .mv_col$pos))(n)
}

# Heatmap of matrix M (rows top to bottom), with optional cell labels.
.heat <- function(M, col, zlim, main, values = TRUE, cex = 0.7, fmt = "%.2f", star = NULL,
                  xlab_srt = 0) {
  nr <- nrow(M)
  nc <- ncol(M)
  graphics::image(seq_len(nc), seq_len(nr), t(M[nr:1, , drop = FALSE]), col = col, zlim = zlim,
                  axes = FALSE, xlab = "", ylab = "", main = main)
  graphics::abline(h = seq(0.5, nr + 0.5), v = seq(0.5, nc + 0.5), col = .mv_col$surface, lwd = 1.5)
  if (xlab_srt == 0) {
    graphics::axis(1, seq_len(nc), colnames(M), tick = FALSE, line = -0.6, cex.axis = 0.8)
  } else {
    usr <- graphics::par("usr")
    graphics::text(seq_len(nc), usr[3] - 0.02 * (usr[4] - usr[3]), colnames(M), srt = xlab_srt,
                   adj = c(1, 1), xpd = TRUE, cex = 0.75, col = .mv_col$ink2)
  }
  graphics::axis(2, seq_len(nr), rev(rownames(M)), tick = FALSE, line = -0.6, cex.axis = 0.8)
  if (values) {
    lab <- sprintf(fmt, M)
    if (!is.null(star)) lab[star] <- paste0(lab[star], "*")
    dark <- (M - zlim[1]) / diff(zlim) > 0.6
    graphics::text(rep(seq_len(nc), each = nr), rep(nr:1, times = nc), lab, cex = cex,
                   col = ifelse(dark, "#ffffff", .mv_col$ink))
  }
}

.legend_bar <- function(col, zlim, label) {
  op <- graphics::par(mar = c(3, 0.5, 3, 3))
  on.exit(graphics::par(op))
  z <- seq(zlim[1], zlim[2], length.out = length(col))
  graphics::image(1, z, matrix(z, nrow = 1), col = col, axes = FALSE, xlab = "", ylab = "")
  graphics::axis(4, cex.axis = 0.75, tick = FALSE, line = -0.6)
  graphics::mtext(label, side = 3, line = 0.3, cex = 0.7, col = .mv_col$ink2)
}

#' Plot predictor PIPs
#'
#' Manhattan-style plot of predictor-level PIPs (equation 10 of the paper),
#' coloured by group (alternating), with selected predictors filled, annotated
#' predictors (`A > 0`) drawn as triangles, and the BFDR threshold as a dashed
#' line. Selected predictors are labelled.
#'
#' @param fit An `mvbash` fit.
#' @param alpha BFDR level for the threshold line and the selection.
#' @param pos Optional predictor positions (e.g. base-pair coordinates) for the
#'   x-axis; default is the column index.
#' @param label Label the selected predictors.
#' @param truth Optional names of known causal predictors (simulations), ringed.
#' @param main Title.
#' @return Invisibly, the PIPs.
#' @examples
#' set.seed(1)
#' sim <- simulate_mvbash(n = 300, group_sizes = c(5, 10, 5, 10), q = 3, n_causal = 3, s2 = 0.1)
#' fit <- mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = 600, burnin = 200)
#' plot_pip(fit, truth = sim$causal)
#' @export
plot_pip <- function(fit, alpha = 0.05, pos = NULL, label = TRUE, truth = NULL,
                     main = "Predictor PIPs") {
  check_fit(fit)
  pp <- pip(fit)
  x <- if (is.null(pos)) seq_along(pp) else pos
  thr <- bfdr(pp, alpha)
  sel <- pp >= thr
  gcol <- c(.mv_col$neg, .mv_col$series[2])[(as.integer(fit$group) - 1L) %% 2L + 1L]
  ann <- !is.null(fit$A) && length(fit$A) == length(pp)
  pch <- if (ann) ifelse(fit$A > 0, 17, 16) else rep(16, length(pp))
  op <- .mv_par(mar = c(3.5, 3.5, 2.5, 1))
  on.exit(graphics::par(op))
  graphics::plot(x, pp, ylim = c(0, 1.05), type = "n", xlab = if (is.null(pos)) "predictor" else "position",
                 ylab = "PIP", main = main)
  graphics::abline(h = seq(0, 1, 0.25), col = .mv_col$grid, lwd = 0.8)
  graphics::points(x, pp, pch = pch, col = ifelse(sel, gcol, grDevices::adjustcolor(gcol, 0.35)),
                   cex = ifelse(sel, 1.1, 0.8))
  if (!is.null(truth)) {
    tt <- names(pp) %in% truth
    graphics::points(x[tt], pp[tt], pch = 1, cex = 1.9, col = .mv_col$ink, lwd = 1.2)
  }
  if (thr <= 1) {
    graphics::abline(h = thr, lty = 2, col = .mv_col$pos)
    graphics::mtext(sprintf("BFDR %.2g", alpha), side = 4, at = thr, las = 1, cex = 0.7,
                    col = .mv_col$pos, line = -0.2, adj = 1)
  }
  if (label && any(sel)) {
    graphics::text(x[sel], pp[sel], names(pp)[sel], pos = 3, cex = 0.7, col = .mv_col$ink, xpd = TRUE)
  }
  leg <- c("selected", "not selected")
  lp <- c(16, 16)
  lc <- c(.mv_col$neg, grDevices::adjustcolor(.mv_col$neg, 0.35))
  if (ann) { leg <- c(leg, "annotated"); lp <- c(lp, 17); lc <- c(lc, .mv_col$ink2) }
  if (!is.null(truth)) { leg <- c(leg, "true causal"); lp <- c(lp, 1); lc <- c(lc, .mv_col$ink) }
  graphics::legend("topleft", leg, pch = lp, col = lc, bty = "n", cex = 0.75, horiz = TRUE,
                   inset = c(0, -0.02))
  invisible(pp)
}

#' Heatmap of predictor-by-trait PIPs
#'
#' Shows \eqn{P(\beta_{gj,k} \ne 0 \mid X, Y)} for the selected predictors
#' (rows) and all traits (columns). Cells with PIP of at least 0.5 (the
#' support of the posterior median) are starred. The left margin gives the
#' predictor-level PIP and group.
#'
#' @param fit An `mvbash` fit.
#' @param predictors Predictor names or indices; default those selected at
#'   BFDR `alpha` (top 20 if none).
#' @param alpha BFDR level.
#' @param truth Optional true \eqn{p \times q} coefficient matrix (simulations);
#'   true nonzero cells are outlined.
#' @param main Title.
#' @return Invisibly, the plotted matrix.
#' @export
plot_trait_pip <- function(fit, predictors = NULL, alpha = 0.05, truth = NULL,
                           main = "Predictor-by-trait PIPs") {
  check_fit(fit)
  pr <- pick_predictors(fit, predictors, alpha, fallback = "top")
  M <- trait_pip(fit)[pr, , drop = FALSE]
  pp <- pip(fit)[pr]
  rownames(M) <- sprintf("%s (%.2f)", pr, pp)
  op <- .mv_par(mar = c(3, 9, 2.5, 1))
  on.exit(graphics::par(op))
  graphics::layout(matrix(1:2, 1), widths = c(1, 0.12))
  on.exit(graphics::layout(1), add = TRUE)
  .heat(M, .sequential(), c(0, 1), main, star = M >= 0.5)
  if (!is.null(truth)) {
    Tm <- as.matrix(truth)[pr, , drop = FALSE] != 0
    idx <- which(Tm, arr.ind = TRUE)
    nr <- nrow(M)
    graphics::rect(idx[, 2] - 0.5, nr + 1 - idx[, 1] - 0.5, idx[, 2] + 0.5, nr + 1 - idx[, 1] + 0.5,
                   border = .mv_col$pos, lwd = 2)
  }
  .legend_bar(.sequential(), c(0, 1), "PIP")
  invisible(M)
}

#' Forest plot of predictor-trait effects
#'
#' For each selected predictor and trait: the posterior median of
#' \eqn{\beta_{gj,k}} (point; filled when the trait-level PIP is at least
#' 0.5) and the credible interval of the effect conditional on inclusion
#' (segment, from [trait_effects()]). Point size grows with the trait-level PIP.
#'
#' @param fit An `mvbash` fit.
#' @param predictors Predictor names or indices; default those selected at BFDR
#'   `alpha`.
#' @param alpha BFDR level.
#' @param probs Interval probabilities.
#' @param scale `"standardized"` or `"original"`.
#' @param main Title.
#' @return Invisibly, the data frame from [trait_effects()].
#' @export
plot_effects <- function(fit, predictors = NULL, alpha = 0.05, probs = c(0.025, 0.975),
                         scale = c("standardized", "original"), main = "Effects by trait") {
  check_fit(fit)
  scale <- match.arg(scale)
  pr <- pick_predictors(fit, predictors, alpha, fallback = "top", n_top = 10)
  ef <- trait_effects(fit, pr, probs = probs, scale = scale)
  q <- length(fit$trait_names)
  cols <- .series(q)
  off <- if (q > 1) seq(-0.3, 0.3, length.out = q) else 0
  ypos <- rev(seq_along(pr))
  ef$y <- ypos[match(ef$predictor, pr)] + off[match(ef$trait, fit$trait_names)]
  rng <- range(c(ef$cond_lower, ef$cond_upper, ef$median, 0), na.rm = TRUE)
  op <- .mv_par(mar = c(3.5, 6, 2.5, 7))
  on.exit(graphics::par(op))
  graphics::plot(rng, c(0.5, length(pr) + 0.5), type = "n", yaxt = "n", ylab = "",
                 xlab = if (scale == "standardized") "effect (per SD of predictor)" else "effect",
                 main = main)
  graphics::abline(v = 0, col = .mv_col$muted)
  graphics::abline(h = seq_along(pr)[-1] - 0.5, col = .mv_col$grid)
  graphics::axis(2, ypos, pr, tick = FALSE, cex.axis = 0.8)
  tc <- cols[match(ef$trait, fit$trait_names)]
  graphics::segments(ef$cond_lower, ef$y, ef$cond_upper, ef$y,
                     col = mapply(grDevices::adjustcolor, tc, ifelse(ef$pip >= 0.5, 1, 0.35)),
                     lwd = 1.5)
  graphics::points(ifelse(ef$pip >= 0.5, ef$median, ef$cond_mean), ef$y,
                   pch = ifelse(ef$pip >= 0.5, 16, 1), col = tc, cex = 0.6 + 0.8 * ef$pip)
  graphics::legend("topright", fit$trait_names, col = cols, pch = 16, lwd = 1.5, bty = "n",
                   cex = 0.75, inset = c(-0.22, 0), xpd = TRUE)
  invisible(ef)
}

#' Plot best-subset scores
#'
#' For each predictor in a [best_subset()] result, bars give the score of the
#' trait subsets (the top `top` by score, ordered by subset size), with the
#' chosen subset highlighted and, above each bar, the posterior probability
#' that the predictor's support is exactly that subset (given inclusion).
#'
#' @param x An `mvbash_subsets` object from [best_subset()].
#' @param predictors Which predictors to show (default: the first six).
#' @param top Number of subsets shown per predictor.
#' @param main Title prefix.
#' @return Invisibly, `x`.
#' @export
plot_subsets <- function(x, predictors = NULL, top = 15, main = "Best subset") {
  if (!inherits(x, "mvbash_subsets")) stop("`x` must come from best_subset().", call. = FALSE)
  sc <- attr(x, "score")
  pr_mat <- attr(x, "prob")
  ylab <- switch(attr(x, "method"), map = "P(support = subset | included)",
                 bayes_factor = "log posterior / prior odds", median = "chosen",
                 permutation = "Z-score")
  pr <- if (is.null(predictors)) utils::head(rownames(sc), 6) else predictors
  n <- length(pr)
  nc <- min(n, 2)
  op <- .mv_par(mfrow = c(ceiling(n / nc), nc), mar = c(6, 3.5, 2.5, 1))
  on.exit(graphics::par(op))
  for (j in pr) {
    sj <- sc[j, ]
    keep <- utils::head(order(sj, decreasing = TRUE), top)
    keep <- keep[order(lengths(strsplit(colnames(sc)[keep], "+", fixed = TRUE)), -sj[keep])]
    best <- which.max(sj)
    fin <- sj[is.finite(sj)]
    splot <- pmin(pmax(sj[keep], min(fin, 0)), max(fin))
    cols <- ifelse(keep == best, .mv_col$pos, .mv_col$neg)
    b <- graphics::barplot(splot, col = cols, border = NA, names.arg = rep("", length(keep)),
                           main = sprintf("%s: %s", main, j), ylab = ylab, cex.lab = 0.8)
    graphics::text(b, graphics::par("usr")[3], colnames(sc)[keep], srt = 45, adj = c(1.05, 1.2),
                   xpd = TRUE, cex = 0.7, col = .mv_col$ink2)
    graphics::text(b, pmax(splot, 0), sprintf("%.2f", pr_mat[j, keep]), pos = 3, cex = 0.6,
                   xpd = TRUE, col = .mv_col$ink2)
  }
  invisible(x)
}

#' Plot the posterior residual correlation
#'
#' @param fit An `mvbash` fit.
#' @param main Title.
#' @return Invisibly, the posterior mean correlation matrix.
#' @export
plot_sigma <- function(fit, main = "Residual correlation (posterior mean)") {
  check_fit(fit)
  R <- residual_cov(fit)$correlation
  op <- .mv_par(mar = c(3, 5, 2.5, 1))
  on.exit(graphics::par(op))
  graphics::layout(matrix(1:2, 1), widths = c(1, 0.12))
  on.exit(graphics::layout(1), add = TRUE)
  .heat(R, .diverging(), c(-1, 1), main)
  .legend_bar(.diverging(), c(-1, 1), "r")
  invisible(R)
}

#' Plot group PIPs
#'
#' @param fit An `mvbash` fit.
#' @param alpha BFDR level applied to the group PIPs.
#' @param main Title.
#' @return Invisibly, the group PIPs.
#' @export
plot_group_pip <- function(fit, alpha = 0.05, main = "Group PIPs") {
  check_fit(fit)
  gp <- group_pip(fit)
  thr <- bfdr(gp, alpha)
  op <- .mv_par(mar = c(4, 3.5, 2.5, 1))
  on.exit(graphics::par(op))
  b <- graphics::barplot(gp, col = ifelse(gp >= thr, .mv_col$neg, .mv_col$other), border = NA,
                         ylim = c(0, 1.05), ylab = "PIP", main = main, las = 2, cex.names = 0.75)
  graphics::text(b, gp, sprintf("%d", as.integer(table(fit$group)[names(gp)])), pos = 3,
                 cex = 0.6, col = .mv_col$muted)
  if (thr <= 1) graphics::abline(h = thr, lty = 2, col = .mv_col$pos)
  invisible(gp)
}

#' MCMC trace plots
#'
#' Traces of scalar parameters, one colour per chain.
#'
#' @param fit An `mvbash` fit.
#' @param which Any of
#'   * `"s2"`, `"pi_alpha"`, `"d"` (probit coefficients) and `"loglik"`;
#'   * `"pi_omega"`, labelled `trait_share` for `pattern = "size"`, where it is
#'     the mean share of traits per included predictor, \eqn{\sum_k k w_k / q},
#'     and `mean_trait_rate` for `pattern = "trait"`;
#'   * `"size_weights"`: the size weights \eqn{w_k = P(|z| = k \mid z \ne 0)}
#'     (`pattern = "size"` and `"size_trait"`);
#'   * `"pi_trait"`: the trait rates \eqn{\pi_k} (`pattern = "trait"` only);
#'   * `"trait_weight"`: the relative trait weights
#'     \eqn{\lambda_k / \sum_l \lambda_l} (`pattern = "size_trait"` only);
#'   * `"lambda"`: the slab mixing weight (`slab = "mix"` only);
#'   * `"size"` (number of nonzero coefficients) and `"Sigma"` (residual
#'     variances).
#'
#'   `NULL` (default) gives `"s2"`, `"pi_alpha"`, `"pi_omega"`, `"d"`,
#'   `"loglik"` and `"size"`, plus `"lambda"` for `slab = "mix"`.
#' @return Invisibly, `fit`.
#' @export
plot_trace <- function(fit, which = NULL) {
  check_fit(fit)
  if (is.null(which)) which <- default_traces(fit)
  tr <- trace_matrix(fit, which)
  ch <- fit$draws$chain
  k <- ncol(tr)
  op <- .mv_par(mfrow = c(ceiling(k / 2), min(k, 2)), mar = c(3, 3.5, 2, 1))
  on.exit(graphics::par(op))
  cols <- .series(max(ch))
  for (nm in colnames(tr)) {
    graphics::plot(NA, xlim = c(1, max(tabulate(ch))), ylim = range(tr[, nm], finite = TRUE),
                   xlab = "retained draw", ylab = "", main = nm)
    for (c in unique(ch)) graphics::lines(tr[ch == c, nm], col = grDevices::adjustcolor(cols[c], 0.8))
  }
  invisible(fit)
}

# Pattern prior and slab of a fit (fits from version 2.0 have neither setting).
fit_pattern <- function(fit) {
  pat <- fit$settings$priors[["pattern"]]
  if (is.null(pat)) "paper" else pat
}

fit_slab <- function(fit) {
  sl <- fit$settings$priors$slab
  if (is.null(sl)) "sigma" else sl
}

# Pattern-prior parameters beyond pi_omega that diagnostics and summaries track.
pattern_extra <- function(fit) {
  switch(fit_pattern(fit), size = "size_weights", trait = "pi_trait",
         size_trait = c("size_weights", "trait_weight"), NULL)
}

# Default scalar traces: lambda is added only where it is a parameter.
default_traces <- function(fit, extra = NULL) {
  c("s2", "pi_alpha", "pi_omega", if (fit_slab(fit) == "mix") "lambda", "d", "loglik", "size",
    extra)
}

trace_matrix <- function(fit, which) {
  d <- fit$draws
  out <- list()
  for (w in which) {
    switch(w,
      s2 = out$s2 <- d$s2,
      pi_alpha = out$pi_alpha <- d$pi_alpha,
      pi_omega = out[[switch(fit_pattern(fit), size = , size_trait = "trait_share",
                             trait = "mean_trait_rate",
                             "pi_omega")]] <- d$pi_omega,
      trait_weight = {
        if (fit_pattern(fit) != "size_trait") {
          stop("`trait_weight` are parameters only of the \"size_trait\" pattern prior.",
               call. = FALSE)
        }
        for (k in seq_len(ncol(d$trait_weight))) {
          out[[paste0("weight[", fit$trait_names[k], "]")]] <- d$trait_weight[, k]
        }
      },
      pi_trait = {
        if (fit_pattern(fit) != "trait") {
          stop("`pi_trait` are parameters only of the \"trait\" pattern prior.", call. = FALSE)
        }
        for (k in seq_len(ncol(d$pi_trait))) {
          out[[paste0("pi[", fit$trait_names[k], "]")]] <- d$pi_trait[, k]
        }
      },
      size_weights = {
        if (!fit_pattern(fit) %in% c("size", "size_trait")) {
          stop("`size_weights` are parameters only of the \"size\" and \"size_trait\" pattern priors.",
               call. = FALSE)
        }
        for (k in seq_len(ncol(d$size_prob))) out[[paste0("w[", k, "]")]] <- d$size_prob[, k]
      },
      lambda = {
        if (fit_slab(fit) != "mix") {
          stop("`lambda` is a parameter only of `slab = \"mix\"`.", call. = FALSE)
        }
        out$lambda <- d$lambda
      },
      d = for (nm in colnames(d$d)) out[[nm]] <- d$d[, nm],
      loglik = out$loglik <- d$loglik,
      size = out$size <- apply(d$B != 0, 3, sum),
      Sigma = for (k in seq_len(dim(d$Sigma)[1])) {
        out[[paste0("Sigma[", fit$trait_names[k], "]")]] <- d$Sigma[k, k, ]
      },
      stop("Unknown trace: ", w, call. = FALSE))
  }
  do.call(cbind, out)
}

#' Running PIP plot
#'
#' Cumulative PIP of each predictor along the retained draws, one line per
#' chain; lines that have not levelled off indicate too short a run.
#'
#' @param fit An `mvbash` fit.
#' @param predictors Predictor names or indices; default selected at BFDR
#'   `alpha` (top 8 if none).
#' @param alpha BFDR level.
#' @param main Title.
#' @return Invisibly, `fit`.
#' @export
plot_running_pip <- function(fit, predictors = NULL, alpha = 0.05, main = "Running PIP") {
  check_fit(fit)
  pr <- utils::head(pick_predictors(fit, predictors, alpha, fallback = "top", n_top = 8), 8)
  any_k <- apply(fit$draws$B[pr, , , drop = FALSE] != 0, c(1, 3), any)
  if (length(pr) == 1) any_k <- matrix(any_k, 1)
  ch <- fit$draws$chain
  cols <- .series(length(pr))
  op <- .mv_par(mar = c(3.5, 3.5, 2.5, 7))
  on.exit(graphics::par(op))
  graphics::plot(NA, xlim = c(1, max(tabulate(ch))), ylim = c(0, 1), xlab = "retained draw",
                 ylab = "cumulative PIP", main = main)
  for (i in seq_along(pr)) {
    for (c in unique(ch)) {
      x <- any_k[i, ch == c]
      graphics::lines(cumsum(x) / seq_along(x), col = cols[i], lty = c)
    }
  }
  graphics::legend("topright", pr, col = cols, lwd = 1.5, bty = "n", cex = 0.75,
                   inset = c(-0.25, 0), xpd = TRUE)
  invisible(fit)
}

#' LD heatmap with PIPs
#'
#' Pairwise \eqn{r^2} between predictors (from the stored `X`) with a PIP track
#' on top and group boundaries marked; helps to see whether credible signals
#' are shared between predictors in LD.
#'
#' @param fit An `mvbash` fit with stored data (`keep_data = TRUE`).
#' @param predictors Predictor names or indices (default all, at most 200).
#' @param main Title.
#' @return Invisibly, the \eqn{r^2} matrix.
#' @export
plot_ld <- function(fit, predictors = NULL, main = "LD (r^2) and PIP") {
  check_fit(fit)
  if (is.null(fit$data)) stop("The fit has no stored data; refit with keep_data = TRUE.", call. = FALSE)
  pn <- fit$predictor_names
  idx <- if (is.null(predictors)) seq_along(pn) else if (is.numeric(predictors)) predictors else match(predictors, pn)
  if (anyNA(idx)) stop("Unknown predictors.", call. = FALSE)
  if (length(idx) > 200) stop("Select at most 200 predictors.", call. = FALSE)
  R2 <- stats::cor(fit$data$X[, idx])^2
  pp <- pip(fit)[idx]
  m <- length(idx)
  op <- .mv_par(mar = c(3, 3.5, 1, 1), oma = c(0, 0, 2, 0))
  on.exit(graphics::par(op))
  graphics::layout(matrix(1:2, 2), heights = c(0.25, 1))
  on.exit(graphics::layout(1), add = TRUE)
  graphics::par(mar = c(0.5, 3.5, 0.5, 1))
  graphics::plot(seq_len(m), pp, type = "h", lwd = 3, col = .mv_col$neg, ylim = c(0, 1), xaxt = "n",
                 xlab = "", ylab = "PIP", xaxs = "i", xlim = c(0.5, m + 0.5))
  graphics::par(mar = c(3, 3.5, 0.5, 1))
  graphics::image(seq_len(m), seq_len(m), R2[, m:1], col = .sequential(), zlim = c(0, 1),
                  axes = FALSE, xlab = "predictor", ylab = "")
  g <- as.integer(fit$group[idx])
  br <- which(diff(g) != 0) + 0.5
  graphics::abline(v = br, h = m + 1 - br, col = .mv_col$pos, lwd = 0.8)
  graphics::axis(1, tick = FALSE, cex.axis = 0.75)
  graphics::mtext(main, outer = TRUE, line = 0.5, col = .mv_col$ink)
  invisible(R2)
}

#' Plot an mvBaSH fit
#'
#' Dispatches to the `plot_*()` functions.
#'
#' @param x An `mvbash` fit.
#' @param type One of `"pip"` ([plot_pip()]), `"trait_pip"`
#'   ([plot_trait_pip()]), `"effects"` ([plot_effects()]), `"group_pip"`
#'   ([plot_group_pip()]), `"trace"` ([plot_trace()]), `"running_pip"`
#'   ([plot_running_pip()]), `"sigma"` ([plot_sigma()]) or `"ld"`
#'   ([plot_ld()]).
#' @param ... Passed to the plotting function.
#' @return Invisibly, what the plotting function returns.
#' @examples
#' set.seed(1)
#' sim <- simulate_mvbash(n = 300, group_sizes = c(5, 10, 5, 10), q = 3, n_causal = 3,
#'                        heterogeneous = TRUE, s2 = 0.1)
#' fit <- mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = 600, burnin = 200)
#' plot(fit)
#' plot(fit, "trait_pip", truth = sim$B)
#' plot(fit, "trace")
#' @export
plot.mvbash <- function(x, type = c("pip", "trait_pip", "effects", "group_pip", "trace",
                                    "running_pip", "sigma", "ld"), ...) {
  type <- match.arg(type)
  f <- switch(type, pip = plot_pip, trait_pip = plot_trait_pip, effects = plot_effects,
              group_pip = plot_group_pip, trace = plot_trace, running_pip = plot_running_pip,
              sigma = plot_sigma, ld = plot_ld)
  f(x, ...)
}
