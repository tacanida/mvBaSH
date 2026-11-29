#' Simulate multi-trait fine-mapping data
#'
#' Generates genotypes, effects and traits following the simulation design of
#' Canida et al. (2025, section 5.1). Genotypes are minor-allele counts from a
#' latent Gaussian model: two latent haplotype vectors with block correlation
#' (\eqn{\rho_{within}} inside an LD block, \eqn{\rho_{between}} across
#' blocks) are thresholded at the minor allele frequency and summed. Causal
#' predictors get \eqn{\beta_{gj} \sim N_q(0, s^2\Sigma)}; in heterogeneous
#' designs each causal predictor acts only on a random subset of traits.
#' Traits are \eqn{Y \sim MN(XB, I \otimes \Sigma)} with compound-symmetric
#' \eqn{\Sigma} (variance `sigma2_Y`, correlation `rho_Y`).
#'
#' @param n Sample size.
#' @param p Number of predictors (ignored if `group_sizes` or `X` is given).
#' @param q Number of traits.
#' @param group_sizes LD block sizes. Default: sizes drawn from 5, 10 and 20
#'   until `p` predictors are reached.
#' @param n_causal Number of causal predictors.
#' @param causal_groups Number of groups the causal predictors fall in
#'   (default `n_causal`, i.e. all in different groups).
#' @param heterogeneous If `TRUE`, each causal predictor affects a random
#'   subset of traits of size drawn from `subset_sizes`.
#' @param subset_sizes Possible subset sizes in heterogeneous designs.
#' @param s2,sigma2_Y,rho_Y Effect scale, residual variance and residual
#'   correlation. The paper uses `s2 = 0.015` (\eqn{h^2 \approx 7\%}) or
#'   `0.00175` (\eqn{h^2 \approx 1\%}), `sigma2_Y = 10` (homogeneous) or 8
#'   (heterogeneous) and `rho_Y = 0.66`.
#' @param rho_within,rho_between,maf Genotype model parameters.
#' @param eqtl_prob Probabilities that a non-causal and a causal predictor,
#'   respectively, is annotated (`A = 1`).
#' @param scenario Optional preset `"I"` to `"V"` from the paper; explicit
#'   arguments override the preset.
#' @param X Optional genotype matrix to use instead of simulating one (e.g.
#'   `simulated_X`); `group_sizes` must then sum to `ncol(X)` (default: blocks
#'   of 10).
#' @return A list with `Y`, `X`, `group`, `A`, the true `B`, `Sigma`, the
#'   names of the `causal` predictors, their true trait `subsets` (named list),
#'   and the `settings`.
#' @examples
#' set.seed(1)
#' sim <- simulate_mvbash(scenario = "III", q = 4)
#' str(sim[c("causal", "subsets")])
#' @export
simulate_mvbash <- function(n = 500, p = 100, q = 6, group_sizes = NULL, n_causal = 5,
                            causal_groups = NULL, heterogeneous = FALSE,
                            subset_sizes = seq_len(max(1, q - 1)), s2 = 0.015, sigma2_Y = 10,
                            rho_Y = 0.66, rho_within = 0.6, rho_between = 0.3, maf = 0.24,
                            eqtl_prob = c(0.1, 0.5), scenario = NULL, X = NULL) {
  if (!is.null(scenario)) {
    preset <- switch(match.arg(scenario, c("I", "II", "III", "IV", "V")),
      I = list(n = 500, p = 100, n_causal = 5, causal_groups = 5, heterogeneous = FALSE, sigma2_Y = 10),
      II = list(n = 500, p = 100, n_causal = 10, causal_groups = 3, heterogeneous = FALSE, sigma2_Y = 10),
      III = list(n = 500, p = 100, n_causal = 5, causal_groups = 5, heterogeneous = TRUE, sigma2_Y = 8),
      IV = list(n = 500, p = 100, n_causal = 10, causal_groups = 3, heterogeneous = TRUE, sigma2_Y = 8),
      V = list(n = 300, p = 500, n_causal = 5, causal_groups = 1, heterogeneous = TRUE, sigma2_Y = 8))
    given <- names(match.call())[-1]
    for (nm in setdiff(names(preset), given)) assign(nm, preset[[nm]])
    if (!"subset_sizes" %in% given) subset_sizes <- seq_len(max(1, q - 1))
  }
  if (!is.null(X)) {
    X <- as.matrix(X)
    n <- nrow(X)
    p <- ncol(X)
    if (is.null(group_sizes)) group_sizes <- c(rep(10, p %/% 10), if (p %% 10) p %% 10)
  }
  if (is.null(group_sizes)) {
    group_sizes <- integer(0)
    while (sum(group_sizes) < p) group_sizes <- c(group_sizes, sample(c(5L, 10L, 20L), 1))
    group_sizes[length(group_sizes)] <- group_sizes[length(group_sizes)] - (sum(group_sizes) - p)
  }
  p <- sum(group_sizes)
  G <- length(group_sizes)
  group <- rep(seq_len(G), group_sizes)
  if (is.null(causal_groups)) causal_groups <- min(n_causal, G)
  if (causal_groups > n_causal || causal_groups > G) {
    stop("`causal_groups` must not exceed `n_causal` or the number of groups.", call. = FALSE)
  }

  if (is.null(X)) {
    R <- matrix(rho_between, p, p)
    for (g in seq_len(G)) R[group == g, group == g] <- rho_within
    diag(R) <- 1
    U <- chol(R)
    thr <- stats::qnorm(1 - maf)
    hap <- function() (matrix(stats::rnorm(n * p), n, p) %*% U > thr) * 1
    X <- hap() + hap()
    for (j in which(apply(X, 2, stats::var) == 0)) X[sample.int(n, 1), j] <- 1
  }
  colnames(X) <- paste0("snp", seq_len(p))

  # Causal predictors: spread over `causal_groups` groups large enough to hold them.
  per <- rep(n_causal %/% causal_groups, causal_groups)
  per[seq_len(n_causal %% causal_groups)] <- per[seq_len(n_causal %% causal_groups)] + 1L
  cand <- which(group_sizes >= max(per))
  if (length(cand) < causal_groups) stop("Not enough groups large enough for the causal predictors.", call. = FALSE)
  cg <- cand[sample.int(length(cand), causal_groups)]
  causal <- sort(unlist(lapply(seq_along(cg), function(i) {
    idx <- which(group == cg[i])
    idx[sample.int(length(idx), per[i])]
  })))

  Sigma <- sigma2_Y * (matrix(rho_Y, q, q) + diag(1 - rho_Y, q))
  B <- matrix(0, p, q, dimnames = list(colnames(X), paste0("trait", seq_len(q))))
  Uc <- chol(s2 * Sigma)
  subsets <- list()
  for (j in causal) {
    bj <- as.numeric(crossprod(Uc, stats::rnorm(q)))
    keep <- if (heterogeneous) {
      sz <- if (length(subset_sizes) == 1) subset_sizes else sample(subset_sizes, 1)
      sort(sample.int(q, sz))
    } else {
      seq_len(q)
    }
    B[j, keep] <- bj[keep]
    subsets[[colnames(X)[j]]] <- colnames(B)[keep]
  }
  E <- matrix(stats::rnorm(n * q), n, q) %*% chol(Sigma)
  Y <- X %*% B + E
  colnames(Y) <- colnames(B)
  A <- stats::rbinom(p, 1, eqtl_prob[1])
  A[causal] <- stats::rbinom(length(causal), 1, eqtl_prob[2])
  list(Y = Y, X = X, group = group, A = A, B = B, Sigma = Sigma, causal = colnames(X)[causal],
       subsets = subsets,
       settings = list(n = n, p = p, q = q, group_sizes = group_sizes, n_causal = n_causal,
                       causal_groups = causal_groups, heterogeneous = heterogeneous, s2 = s2,
                       sigma2_Y = sigma2_Y, rho_Y = rho_Y, rho_within = rho_within,
                       rho_between = rho_between, maf = maf))
}
