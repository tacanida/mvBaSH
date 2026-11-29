# Subset PIPs and best response subset selection (section 3.3 and Algorithm 1
# of Canida et al., 2025), plus permutation-free alternatives.

# Labels of the 2^q - 1 non-empty subsets, indexed by bit pattern 1..2^q - 1.
subset_labels <- function(traits) {
  q <- length(traits)
  vapply(seq_len(2^q - 1), function(m) {
    paste(traits[bitwAnd(m, 2^(seq_len(q) - 1)) > 0], collapse = "+")
  }, character(1))
}

popcount <- function(x, q) vapply(x, function(v) sum(bitwAnd(v, 2^(seq_len(q) - 1)) > 0), numeric(1))

# Inclusion matrix: entry [c + 1, M] is 1 when pattern c contains subset M
# ("all") or equals it ("exact").
pattern_map <- function(q, type) {
  cs <- 0:(2^q - 1)
  Ms <- seq_len(2^q - 1)
  if (type == "exact") return(outer(cs, Ms, `==`) * 1)
  outer(cs, Ms, function(c, m) (bitwAnd(c, m) == m) * 1)
}

# S x |J| matrix of bit patterns of predictors J from an S x (p q) matrix of
# 0/1 cells (column (k - 1) p + j is cell j, k), optionally after permuting
# the cells.
pattern_codes <- function(N, J, p, q, perm = NULL) {
  codes <- matrix(0L, nrow(N), length(J))
  for (k in seq_len(q)) {
    cols <- J + (k - 1) * p
    if (!is.null(perm)) cols <- perm[cols]
    codes <- codes + N[, cols, drop = FALSE] * as.integer(2^(k - 1))
  }
  codes
}

# |J| x 2^q matrix of pattern frequencies (column c + 1 is pattern c).
pattern_freq <- function(codes, q) {
  t(apply(codes, 2, function(cd) tabulate(cd + 1L, 2^q))) / nrow(codes)
}

cells_matrix <- function(fit) {
  nz <- fit$draws$B != 0
  dims <- dim(nz)
  t(matrix(as.integer(nz), dims[1] * dims[2], dims[3]))
}

# Subset PIPs (rows: predictors, cols: subsets) from pattern frequencies.
#   all:         P(beta_k != 0 for all k in M)                    (eq. 12)
#   exact:       P(support = M)
#   conditional: P(all k in M | support size is 0 or >= |M|), the definition
#                used in the authors' original script (equals "all" for |M| = 1)
subset_from_freq <- function(freq, q, type) {
  if (type != "conditional") return(freq %*% pattern_map(q, type))
  num <- freq %*% pattern_map(q, "all")
  szc <- popcount(0:(2^q - 1), q)
  szM <- popcount(seq_len(2^q - 1), q)
  den <- freq %*% outer(szc, szM, function(c, m) (c == 0 | c >= m) * 1)
  out <- num / den
  out[, szM == 1] <- num[, szM == 1]
  out[is.na(out)] <- 0
  out
}

# |J| x 2^q pattern probabilities: Rao-Blackwellised (pattern priors) or
# frequencies of the stored draws.
pattern_probs <- function(fit, J, estimator = c("auto", "rb", "freq"), N = NULL) {
  estimator <- match.arg(estimator)
  if (estimator == "rb" && is.null(fit$pattern_rb)) {
    stop("This fit has no Rao-Blackwellised pattern probabilities; they need a pattern ",
         "prior other than \"paper\" (see mvbash_priors()) and pattern_update = \"joint\".",
         call. = FALSE)
  }
  if (estimator != "freq" && !is.null(fit$pattern_rb)) return(unname(fit$pattern_rb[J, , drop = FALSE]))
  if (is.null(N)) N <- cells_matrix(fit)
  pattern_freq(pattern_codes(N, J, length(fit$predictor_names), length(fit$trait_names)),
               length(fit$trait_names))
}

check_q <- function(q) {
  if (q > 12) stop("Subset PIPs enumerate 2^q - 1 subsets; q must be at most 12.", call. = FALSE)
}

#' Subset posterior inclusion probabilities
#'
#' For a predictor \eqn{gj} and a non-empty subset \eqn{M_S} of the traits,
#' the subset PIP of equation (12) of the paper is
#' \deqn{PIP_{gj}^{M_S} = P(\beta_{gj,k} \ne 0 \ \forall k \in M_S \mid X, Y).}
#' A subset's PIP is at most that of any of its subsets, so small subsets are
#' favoured when PIPs are compared directly. `type = "exact"` gives the
#' posterior probability that the support of \eqn{\beta_{gj}} is exactly
#' \eqn{M_S}, and `type = "conditional"` the size-adjusted version used in the
#' authors' original script, \eqn{P(\text{all } k \in M_S \mid |supp| = 0
#' \text{ or } |supp| \ge |M_S|)}.
#'
#' @param fit An `mvbash` fit.
#' @param predictors Predictor names or indices; default the predictors
#'   selected at BFDR `alpha` (the top 20 by PIP if none is selected).
#' @param alpha BFDR level for the default predictors.
#' @param type `"all"` (equation 12), `"exact"` or `"conditional"`.
#' @param estimator `"rb"` uses the Rao-Blackwellised pattern probabilities of
#'   a fit with a pattern prior (see [mvbash_priors()]) and joint pattern
#'   updates (`pattern_update` in [mvbash()]; the default for \eqn{q \le 4}),
#'   `"freq"` the pattern frequencies of the stored draws; `"auto"` (default)
#'   uses `"rb"` when available. The Rao-Blackwellised subset PIPs of single traits can then
#'   differ slightly (by Monte Carlo error) from [trait_pip()], which, like
#'   [pip()], counts the stored draws.
#' @return A matrix with one row per predictor and one column per non-empty
#'   subset (labelled by the trait names joined with `+`).
#' @examples
#' set.seed(1)
#' sim <- simulate_mvbash(n = 300, group_sizes = c(5, 5, 5), q = 3, n_causal = 2,
#'                        heterogeneous = TRUE, s2 = 0.1)
#' fit <- mvbash(sim$Y, sim$X, sim$group, n_iter = 600, burnin = 200)
#' round(subset_pip(fit, predictors = sim$causal), 2)
#' sim$subsets
#' @export
subset_pip <- function(fit, predictors = NULL, alpha = 0.05,
                       type = c("all", "exact", "conditional"),
                       estimator = c("auto", "rb", "freq")) {
  check_fit(fit)
  type <- match.arg(type)
  q <- length(fit$trait_names)
  check_q(q)
  pr <- pick_predictors(fit, predictors, alpha, fallback = "top")
  J <- match(pr, fit$predictor_names)
  freq <- pattern_probs(fit, J, estimator)
  out <- subset_from_freq(freq, q, type)
  dimnames(out) <- list(pr, subset_labels(fit$trait_names))
  out
}

#' Best response subset of each selected predictor
#'
#' Chooses, for each selected predictor, the subset of traits it acts on.
#'
#' @section Methods:
#' * `"map"` (default): the posterior mode of the support pattern among
#'   non-empty patterns, \eqn{\arg\max_{M} P(supp(\beta_{gj}) = M \mid X, Y)}.
#'   This is the Bayes rule for recovering the exact subset (0-1 loss). The
#'   score is \eqn{P(supp = M \mid supp \ne \emptyset)}, which also serves as
#'   the posterior probability that the reported subset is right.
#' * `"bayes_factor"`: the pattern with the largest posterior-to-prior odds,
#'   the prior being the fit's pattern prior given inclusion, averaged over
#'   the draws (`fit$draws$size_prob`, or `fit$draws$pi_trait` for
#'   `pattern = "trait"`, or both `size_prob` and `trait_weight` for
#'   `pattern = "size_trait"`; for the paper's model, independent
#'   \eqn{Ber(\pi^{(\omega)})} indicators). It corrects the mode for the
#'   prior's preference for small or large subsets.
#' * `"median"`: the traits with \eqn{P(\beta_{gj,k} \ne 0 \mid \beta_{gj} \ne 0)
#'   \ge 1/2}, i.e. the support of the posterior median given that the
#'   predictor is causal (the single most probable trait if no trait reaches
#'   1/2).
#' * `"permutation"`: Algorithm 1 of the paper. Each subset PIP is compared
#'   with its distribution under `R` permutations,
#'   \deqn{Z_{gj}^{M_S} = (PIP_{gj}^{M_S} - \overline{PIP}^{M_S,\cdot}) /
#'   sd_r(PIP^{M_S,r}),}
#'   and the subset with the largest \eqn{Z} is chosen. With
#'   `reference = "cells"` (the manuscript's description) one random reordering
#'   of the \eqn{pq} cells of the coefficient matrix is applied to every stored
#'   draw; with `reference = "rows"` (the authors' original script) the
#'   reference is the subset PIPs of `R` predictors drawn at random, with
#'   replacement. `reference = "rows", type = "conditional"` reproduces the
#'   original script. When all reference values of a subset are equal, its
#'   standard deviation is replaced by `sd_floor`.
#'
#' In simulations from the paper's heterogeneous designs (see
#' `legacy/sim/benchmark_subsets.md` in the source repository) `"map"` and
#' `"bayes_factor"` recovered the true subset most often, the permutation
#' method with `reference = "rows"` and `type = "all"` came next, and the
#' cell-permutation reference and the conditional subset PIP were biased
#' towards large and small subsets respectively.
#'
#' @param fit An `mvbash` fit.
#' @param alpha BFDR level used to select predictors.
#' @param predictors Optional predictor names or indices to use instead of the
#'   BFDR selection.
#' @param method `"map"`, `"bayes_factor"`, `"median"` or `"permutation"`.
#' @param reference,type,R,sd_floor Permutation method only: reference
#'   distribution, subset PIP definition (see [subset_pip()]), number of
#'   permutations, and lower bound for the reference standard deviation
#'   (default \eqn{1/S}, the resolution of a PIP from \eqn{S} draws).
#' @param estimator Pattern probabilities to use for all methods but
#'   `"permutation"`; see [subset_pip()].
#' @param seed Optional random seed for the permutations.
#' @return An object of class `mvbash_subsets`: a data frame with one row per
#'   predictor (`predictor`, `group`, `pip`, `best_subset`, `size`, `score`,
#'   `prob` = posterior probability that the support is exactly the chosen
#'   subset given that the predictor is included, and `subset_pip` = the
#'   equation (12) PIP of the chosen subset). The attribute `score` holds the
#'   predictor-by-subset score matrix and `prob` the matrix of exact-pattern
#'   probabilities given inclusion.
#' @seealso [subset_pip()], [plot_subsets()]
#' @examples
#' set.seed(1)
#' sim <- simulate_mvbash(n = 300, group_sizes = c(5, 5, 5), q = 3, n_causal = 2,
#'                        heterogeneous = TRUE, s2 = 0.1)
#' fit <- mvbash(sim$Y, sim$X, sim$group, n_iter = 600, burnin = 200)
#' best_subset(fit, alpha = 0.1)
#' best_subset(fit, alpha = 0.1, method = "permutation", R = 50)
#' sim$subsets
#' @export
best_subset <- function(fit, alpha = 0.05, predictors = NULL,
                        method = c("map", "bayes_factor", "median", "permutation"),
                        reference = c("cells", "rows"), type = c("all", "exact", "conditional"),
                        R = 200, sd_floor = NULL, seed = NULL,
                        estimator = c("auto", "rb", "freq")) {
  check_fit(fit)
  method <- match.arg(method)
  reference <- match.arg(reference)
  type <- match.arg(type)
  tn <- fit$trait_names
  q <- length(tn)
  check_q(q)
  p <- length(fit$predictor_names)
  pr <- pick_predictors(fit, predictors, alpha, fallback = "error")
  J <- match(pr, fit$predictor_names)
  N <- cells_matrix(fit)
  S <- nrow(N)
  freq <- if (method == "permutation") pattern_freq(pattern_codes(N, J, p, q), q) else
    pattern_probs(fit, J, estimator, N)
  incl <- pmax(1 - freq[, 1], 1 / S)
  prob <- freq[, -1, drop = FALSE] / incl
  labs <- subset_labels(tn)
  size <- popcount(seq_len(2^q - 1), q)

  score <- switch(method,
    map = prob,
    bayes_factor = {
      sp <- if (!is.null(fit$draws$size_prob)) colMeans(fit$draws$size_prob) else {
        po <- mean(fit$draws$pi_omega)  # fits from version 2.0
        stats::dbinom(seq_len(q), q, po)
      }
      prior <- if (!is.null(fit$draws$trait_weight)) {
        # Size x trait weights: average w_k prod lambda / e_k(lambda) over the draws.
        bits <- outer(seq_len(2^q - 1), seq_len(q), function(m, k) bitwAnd(m, 2^(k - 1)) > 0) * 1
        tw <- fit$draws$trait_weight
        w <- fit$draws$size_prob
        colMeans(t(vapply(seq_len(nrow(tw)), function(s) {
          exp(ref_pattern_logprior(4, NA, w[s, ], q, th = log(tw[s, ])))
        }, numeric(2^q - 1))))
      } else if (!is.null(fit$draws$pi_trait)) {
        # Trait rates: average p(M | z != 0) over the draws.
        bits <- outer(seq_len(2^q - 1), seq_len(q), function(m, k) bitwAnd(m, 2^(k - 1)) > 0) * 1
        pt <- fit$draws$pi_trait
        lp <- log(pt) %*% t(bits) + log1p(-pt) %*% t(1 - bits)
        colMeans(exp(lp) / (1 - exp(rowSums(log1p(-pt)))))
      } else {
        sp[size] / choose(q, size)
      }
      sweep(log(pmax(prob, 1e-300)), 2, log(prior))
    },
    median = {
      # tp[i, k] = P(beta_k != 0 | included). Score: 1 for the chosen subset.
      contains <- outer(seq_len(2^q - 1), seq_len(q), function(m, k) bitwAnd(m, 2^(k - 1)) > 0) * 1
      tp <- prob %*% contains
      sc <- matrix(0, length(J), 2^q - 1)
      for (i in seq_along(J)) {
        ks <- which(tp[i, ] >= 0.5)
        if (!length(ks)) ks <- which.max(tp[i, ])
        sc[i, sum(2^(ks - 1))] <- 1
      }
      sc
    },
    permutation = {
      if (!is.null(seed)) set.seed(seed)
      if (is.null(sd_floor)) sd_floor <- 1 / S
      obs <- subset_from_freq(freq, q, type)
      sum1 <- sum2 <- matrix(0, length(J), 2^q - 1)
      if (reference == "cells") {
        for (r in seq_len(R)) {
          ref <- subset_from_freq(pattern_freq(pattern_codes(N, J, p, q, sample.int(p * q)), q), q, type)
          sum1 <- sum1 + ref
          sum2 <- sum2 + ref^2
        }
      } else {
        all_sp <- subset_from_freq(pattern_freq(pattern_codes(N, seq_len(p), p, q), q), q, type)
        ref <- all_sp[sample.int(p, R, replace = TRUE), , drop = FALSE]
        sum1 <- matrix(colSums(ref), length(J), 2^q - 1, byrow = TRUE)
        sum2 <- matrix(colSums(ref^2), length(J), 2^q - 1, byrow = TRUE)
      }
      m <- sum1 / R
      sdv <- sqrt(pmax(sum2 / R - m^2, 0) * R / max(R - 1, 1))
      (obs - m) / pmax(sdv, sd_floor)
    })
  dimnames(score) <- dimnames(prob) <- list(pr, labs)
  best <- apply(score, 1, which.max)
  eq12 <- freq %*% pattern_map(q, "all")
  out <- data.frame(predictor = pr, group = as.character(fit$group[J]), pip = unname(pip(fit)[J]),
                    best_subset = labs[best], size = size[best],
                    score = score[cbind(seq_along(pr), best)],
                    prob = prob[cbind(seq_along(pr), best)],
                    subset_pip = eq12[cbind(seq_along(pr), best)], stringsAsFactors = FALSE)
  rownames(out) <- NULL
  structure(out, score = score, prob = prob, method = method,
            settings = if (method == "permutation") list(reference = reference, type = type, R = R) else NULL,
            class = c("mvbash_subsets", "data.frame"))
}

#' @export
print.mvbash_subsets <- function(x, digits = 3, ...) {
  st <- attr(x, "settings")
  how <- switch(attr(x, "method"),
    map = "posterior mode of the support pattern",
    bayes_factor = "largest posterior-to-prior odds",
    median = "traits with conditional PIP >= 0.5",
    permutation = sprintf("Algorithm 1, %s reference, \"%s\" subset PIP, %d permutations",
                          st$reference, st$type, st$R))
  cat("Best response subsets (", how, ")\n", sep = "")
  df <- as.data.frame(unclass(x)[names(x)], stringsAsFactors = FALSE)
  print(df, digits = digits, row.names = FALSE)
  invisible(x)
}

#' Credible sets of response subsets
#'
#' Instead of a single best subset, reports for each predictor the traits it
#' surely acts on (the *core*), the traits it may act on (the *possible*
#' traits) and, with `method = "pattern"`, a credible set of trait patterns.
#'
#' The `"pattern"` and `"marginal"` methods use probabilities conditional on
#' the predictor being included,
#' \eqn{P(supp(\beta_{gj}) = M \mid supp \ne \emptyset, X, Y)}, and make a
#' statement about each predictor. `"bfdr"` controls the false discovery rate
#' over all predictor-trait pairs.
#'
#' @section Methods:
#' * `"pattern"` (default): a highest-posterior-density set of patterns. The
#'   non-empty patterns are sorted by posterior probability and the most
#'   probable ones are kept until their total reaches `level`. The core is
#'   the traits in every kept pattern (their intersection), and the possible
#'   traits are the traits in any kept pattern (their union). Whenever the
#'   true pattern is in the set, which has posterior probability at least
#'   `level`, the true traits contain the core and lie within the possible
#'   traits.
#' * `"marginal"`: trait by trait, using
#'   \eqn{P(\beta_{gj,k} \ne 0 \mid \beta_{gj} \ne 0)}. The core is the traits
#'   with this probability at least `level`, and the possible traits are those
#'   with probability above `1 - level`. Each trait in the core, and each
#'   trait left out of the possible traits, is then wrong with posterior
#'   probability at most `1 - level`, but there is no guarantee for the set
#'   as a whole.
#' * `"bfdr"`: the Bayesian FDR rule of [bfdr()], applied to the
#'   predictor-trait pairs of all the predictors shown at once, using the
#'   unconditional trait PIPs \eqn{P(\beta_{gj,k} \ne 0 \mid X, Y)}. The core is
#'   the largest set of top-ranked pairs whose average posterior probability
#'   of being null is at most `1 - level`. This is the expected proportion of
#'   false traits among all core calls, so a pair can enter the core with a
#'   probability well below `level`. Symmetrically, a trait is left out of the
#'   possible set when it is in the largest set of bottom-ranked pairs whose
#'   average trait PIP is at most `1 - level` (a Bayesian false non-discovery
#'   rate). The result depends on which predictors are passed, since they
#'   share one error budget.
#'
#' A trait in the possible set but not in the core is *undecided*: the data
#' cannot say whether the predictor acts on it.
#'
#' In simulations (`legacy/sim/benchmark_credible.md` in the source
#' repository), the 95% sets of selected predictors were calibrated and the
#' core was almost free of false traits: about 1% of core traits were false
#' with `"pattern"` or `"marginal"`, which leaves power unused. `"bfdr"` at
#' `level = 0.95` found about a fifth more true traits with about 5% false,
#' close to the best possible for a single locus. Ruling a trait out takes much more
#' data than detecting one, though, so at moderate sample sizes the possible
#' set is often all traits. For predictors that are rarely included, the
#' pattern given inclusion rests on few draws unless Rao-Blackwellised
#' probabilities are available (joint pattern updates, the default for
#' \eqn{q \le 4}). Their credible sets can then under-cover.
#'
#' @inheritParams best_subset
#' @param level Credible level, in (0.5, 1). For `method = "bfdr"`, the core
#'   and the exclusions are made at Bayesian FDR `1 - level`.
#' @param method `"pattern"`, `"marginal"` or `"bfdr"`; see Methods.
#' @return An object of class `mvbash_credible`: a data frame with one row per
#'   predictor (`predictor`, `group`, `pip`, `core`, `possible`, `undecided`,
#'   traits joined with `+` and `""` for none, their sizes `n_core` and
#'   `n_possible`, and the posterior mode `map` with its probability
#'   `map_prob`). For `method = "pattern"` it also has `n_patterns`, the
#'   number of patterns in the credible set, and `mass`, their total
#'   probability. The attributes `core` and `possible` hold logical
#'   predictor-by-trait matrices, `trait_prob` the conditional trait
#'   probabilities, `cell_prob` the unconditional trait PIPs, and `sets`
#'   (pattern method) a list with each predictor's credible patterns and
#'   their probabilities. For `method = "bfdr"`, the attribute `bfdr` gives
#'   the achieved Bayesian FDR of the core (`core`) and the expected
#'   proportion of true traits among the exclusions (`exclusion`).
#' @seealso [best_subset()], [subset_pip()]
#' @examples
#' set.seed(1)
#' sim <- simulate_mvbash(n = 300, group_sizes = c(5, 5, 5), q = 3, n_causal = 2,
#'                        heterogeneous = TRUE, s2 = 0.1)
#' fit <- mvbash(sim$Y, sim$X, sim$group, n_iter = 600, burnin = 200)
#' credible_subset(fit, predictors = sim$causal)
#' credible_subset(fit, predictors = sim$causal, method = "marginal")
#' credible_subset(fit, predictors = sim$causal, method = "bfdr")
#' sim$subsets
#' @export
credible_subset <- function(fit, level = 0.95, alpha = 0.05, predictors = NULL,
                            method = c("pattern", "marginal", "bfdr"),
                            estimator = c("auto", "rb", "freq")) {
  check_fit(fit)
  method <- match.arg(method)
  if (!is.numeric(level) || length(level) != 1 || level <= 0.5 || level >= 1) {
    stop("`level` must be a number in (0.5, 1).", call. = FALSE)
  }
  tn <- fit$trait_names
  q <- length(tn)
  check_q(q)
  pr <- pick_predictors(fit, predictors, alpha, fallback = "error")
  J <- match(pr, fit$predictor_names)
  freq <- pattern_probs(fit, J, estimator)
  prob <- freq[, -1, drop = FALSE]
  tot <- rowSums(prob)
  prob <- prob / ifelse(tot > 0, tot, 1)
  labs <- subset_labels(tn)
  bits <- outer(seq_len(2^q - 1), seq_len(q), function(m, k) bitwAnd(m, 2^(k - 1)) > 0)
  tprob <- prob %*% (bits * 1)
  core <- poss <- matrix(FALSE, length(J), q, dimnames = list(pr, tn))
  dimnames(tprob) <- list(pr, tn)
  cellp <- tprob * tot   # P(beta_jk != 0 | Y)
  err <- NULL
  n_pat <- mass <- rep(NA_real_, length(J))
  sets <- vector("list", length(J))
  names(sets) <- pr
  if (method == "bfdr") {
    thr_in <- bfdr(pmin(pmax(as.vector(cellp), 0), 1), 1 - level)
    thr_out <- bfdr(pmin(pmax(1 - as.vector(cellp), 0), 1), 1 - level)
    core[] <- cellp >= thr_in
    poss[] <- core | !(1 - cellp >= thr_out)
    err <- c(core = attr(thr_in, "bfdr"), exclusion = attr(thr_out, "bfdr"))
  }
  for (i in seq_along(J)[method != "bfdr"]) {
    if (tot[i] <= 0) {
      # Never included in the draws: nothing is known about the pattern.
      poss[i, ] <- TRUE
      next
    }
    if (method == "pattern") {
      o <- order(prob[i, ], decreasing = TRUE)
      cum <- cumsum(prob[i, o])
      m <- which(cum >= level - 1e-12)[1]
      keep <- o[seq_len(m)]
      core[i, ] <- apply(bits[keep, , drop = FALSE], 2, all)
      poss[i, ] <- apply(bits[keep, , drop = FALSE], 2, any)
      n_pat[i] <- m
      mass[i] <- cum[m]
      sets[[i]] <- stats::setNames(prob[i, keep], labs[keep])
    } else {
      core[i, ] <- tprob[i, ] >= level
      poss[i, ] <- tprob[i, ] > 1 - level
    }
  }
  join <- function(M) apply(M, 1, function(r) paste(tn[r], collapse = "+"))
  best <- apply(prob, 1, which.max)
  out <- data.frame(predictor = pr, group = as.character(fit$group[J]), pip = unname(pip(fit)[J]),
                    core = join(core), possible = join(poss), undecided = join(poss & !core),
                    n_core = rowSums(core), n_possible = rowSums(poss),
                    map = labs[best], map_prob = prob[cbind(seq_along(J), best)],
                    stringsAsFactors = FALSE)
  if (method == "pattern") {
    out$n_patterns <- n_pat
    out$mass <- mass
  }
  out$map[tot <= 0] <- NA
  out$map_prob[tot <= 0] <- NA
  rownames(out) <- NULL
  structure(out, core = core, possible = poss, trait_prob = tprob, cell_prob = cellp,
            sets = if (method == "pattern") sets, bfdr = err, level = level, method = method,
            class = c("mvbash_credible", "data.frame"))
}

#' @export
print.mvbash_credible <- function(x, digits = 3, ...) {
  lev <- attr(x, "level")
  if (attr(x, "method") == "bfdr") {
    e <- attr(x, "bfdr")
    cat(sprintf("Response subsets at Bayesian FDR %g over predictor-trait pairs\n", 1 - lev))
    cat(sprintf("(core BFDR %.3f; expected share of true traits among exclusions %.3f)\n",
                e[["core"]], e[["exclusion"]]))
  } else {
    how <- if (attr(x, "method") == "pattern") "highest-probability patterns" else "trait by trait"
    cat(sprintf("%g%% credible response subsets (%s, given inclusion)\n", 100 * lev, how))
  }
  df <- as.data.frame(unclass(x)[names(x)], stringsAsFactors = FALSE)
  for (v in c("core", "possible", "undecided")) df[[v]][df[[v]] == ""] <- "-"
  print(df, digits = digits, row.names = FALSE)
  invisible(x)
}
