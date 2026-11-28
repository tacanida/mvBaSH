# Effect of collapse_hyper on the pattern posterior, on the datasets of
# diagnose_subsets.R (same seeds and settings).
#
# For each dataset: two independent short runs (3000 iterations, 1000 burn-in)
# with collapse_hyper = FALSE and two with TRUE. For the SNPs stored in
# diagnose_subsets.rds we record
#   * the total-variation distance between the two runs' pattern
#     probabilities (run-to-run instability),
#   * the distance of each run to rb_long from diagnose_subsets.rds (the long
#     reference; both samplers target the same posterior),
#   * the MAP pattern of each run (exact recovery),
#   * the ESS of s2 and pi_omega.
#
# Run from the repository root:  Rscript legacy/sim/diagnose_collapse.R [cores]

args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else 22L
suppressMessages(devtools::load_all(".", quiet = TRUE))
ref <- readRDS("legacy/sim/diagnose_subsets.rds")

settings <- list(
  list(id = 1, q = 4, s2 = 0.015, n_causal = 5, causal_groups = 5, effects = "full"),
  list(id = 2, q = 4, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "full"),
  list(id = 3, q = 4, s2 = 0.05, n_causal = 10, causal_groups = 3, effects = "full"),
  list(id = 4, q = 6, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "full"),
  list(id = 5, q = 4, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "indep"),
  list(id = 6, q = 6, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "indep"))

make_data <- function(setting, rep) {
  set.seed(1000 * setting$id + rep)
  q <- setting$q
  sim <- simulate_mvbash(n = 500, p = 100, q = q, n_causal = setting$n_causal,
                         causal_groups = setting$causal_groups, heterogeneous = TRUE,
                         subset_sizes = seq_len(q), s2 = setting$s2, sigma2_Y = 8)
  if (setting$effects == "indep") {
    Bn <- sim$B
    sd_b <- sqrt(setting$s2 * diag(sim$Sigma))
    for (nm in sim$causal) {
      keep <- sim$B[nm, ] != 0
      Bn[nm, ] <- 0
      Bn[nm, keep] <- stats::rnorm(q, 0, sd_b)[keep]
    }
    sim$Y <- sim$Y + sim$X %*% (Bn - sim$B)
    sim$B <- Bn
  }
  sim
}

ess <- function(x) {
  if (stats::sd(x) == 0) return(NA)
  a <- stats::acf(x, lag.max = 1000, plot = FALSE)$acf[-1]
  k <- which(a < 0.05)[1]
  if (is.na(k)) k <- length(a)
  length(x) / (1 + 2 * sum(a[seq_len(k)]))
}

cond_prob <- function(fit, J) {
  N <- mvbash:::cells_matrix(fit)
  q <- length(fit$trait_names)
  P <- mvbash:::pattern_freq(mvbash:::pattern_codes(N, J, length(fit$predictor_names), q), q)
  P[, -1, drop = FALSE] / pmax(1 - P[, 1], 1e-12)
}

one <- function(k) {
  x <- ref[[k]]
  st <- settings[[x$id]]
  sim <- make_data(st, x$rep)
  J <- match(x$snps, colnames(sim$X))
  fits <- lapply(c(FALSE, FALSE, TRUE, TRUE), function(cl) {
    mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = 3000, burnin = 1000, collapse_hyper = cl)
  })
  probs <- lapply(fits, cond_prob, J = J)
  rbl <- x$est$rb_long$prob
  tv <- function(a, b) 0.5 * rowSums(abs(a - b))
  ci <- which(x$causal)
  data.frame(setting = x$setting, rep = x$rep, snp = x$snps[ci], sel05 = x$sel05[ci],
             truth = x$truth[ci],
             tv_runs_full = tv(probs[[1]], probs[[2]])[ci], tv_runs_coll = tv(probs[[3]], probs[[4]])[ci],
             tv_ref_full = tv(probs[[1]], rbl)[ci], tv_ref_coll = tv(probs[[3]], rbl)[ci],
             map_full = apply(probs[[1]][ci, , drop = FALSE], 1, which.max),
             map_full2 = apply(probs[[2]][ci, , drop = FALSE], 1, which.max),
             map_coll = apply(probs[[3]][ci, , drop = FALSE], 1, which.max),
             map_coll2 = apply(probs[[4]][ci, , drop = FALSE], 1, which.max),
             map_ref = apply(rbl[ci, , drop = FALSE], 1, which.max),
             pip_full = unname(pip(fits[[1]])[J[ci]]), pip_coll = unname(pip(fits[[3]])[J[ci]]),
             ess_s2_full = ess(fits[[1]]$draws$s2), ess_s2_coll = ess(fits[[3]]$draws$s2),
             ess_po_full = ess(fits[[1]]$draws$pi_omega), ess_po_coll = ess(fits[[3]]$draws$pi_omega),
             secs_full = fits[[1]]$settings$runtime, secs_coll = fits[[3]]$settings$runtime)
}

RNGkind("L'Ecuyer-CMRG")
set.seed(77)
t0 <- Sys.time()
res <- parallel::mclapply(seq_along(ref), function(k) try(one(k)), mc.cores = cores,
                          mc.preschedule = FALSE)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) print(res[bad][[1]])
d <- do.call(rbind, res[!bad])
saveRDS(d, "legacy/sim/diagnose_collapse.rds")
message("done in ", round(as.numeric(Sys.time() - t0, units = "mins"), 1), " min")

s <- d[d$sel05, ]
f <- function(v) tapply(v, s$setting, mean)
out <- cbind(
  `TV run-to-run, before` = f(s$tv_runs_full), `TV run-to-run, after` = f(s$tv_runs_coll),
  `TV to long ref, before` = f(s$tv_ref_full), `TV to long ref, after` = f(s$tv_ref_coll),
  `same MAP twice, before` = f(s$map_full == s$map_full2), `same MAP twice, after` = f(s$map_coll == s$map_coll2),
  `MAP = ref MAP, before` = f(s$map_full == s$map_ref), `MAP = ref MAP, after` = f(s$map_coll == s$map_ref),
  `exact, before` = f(s$map_full == s$truth), `exact, after` = f(s$map_coll == s$truth),
  `exact, long ref` = f(s$map_ref == s$truth))
cat("\nCausal SNPs selected at BFDR 5% (selection from the diagnostic's short run)\n")
print(round(out, 3))
cat("\nPooled:\n")
print(round(colMeans(cbind(tvrf = s$tv_runs_full, tvrc = s$tv_runs_coll, tvf = s$tv_ref_full,
                           tvc = s$tv_ref_coll, samef = s$map_full == s$map_full2,
                           samec = s$map_coll == s$map_coll2, exf = s$map_full == s$truth,
                           exc = s$map_coll == s$truth)), 3))
e <- d[!duplicated(d[c("setting", "rep")]), ]
cat("\nPer-fit ESS (median) and run time (s):\n")
print(round(sapply(e[c("ess_s2_full", "ess_s2_coll", "ess_po_full", "ess_po_coll", "secs_full", "secs_coll")],
                   stats::median, na.rm = TRUE), 1))
