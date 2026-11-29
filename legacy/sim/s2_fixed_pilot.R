# Pilot for benchmark_s2_grid.R (Nov 2026): fixed vs learned vs MCEM s2.
# Run from the package root: Rscript legacy/sim/s2_fixed_pilot.R
# What happens if s2 is fixed instead of learned? Paper Scenario III, q = 4.
# Fixed s2 is emulated with IG(a, a * s0), a = 1e6 (posterior sd ~ 0.1% of s0).
# s0 is on the standardized-X scale; true genotype s2 = 0.05 is ~0.018 there
# (var(x) = 2 * 0.24 * 0.76), and 0.015 is ~0.0055.
suppressMessages(devtools::load_all(".", quiet = TRUE))
fixed <- function(s0) c(1e6, 1e6 * s0)
auc <- function(score, truth) {
  r <- rank(score); n1 <- sum(truth); n0 <- sum(!truth)
  (sum(r[truth]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
res <- list()
for (s2_true in c(0.05, 0.015)) for (rep in 1:5) {
  set.seed(rep)
  sim <- simulate_mvbash(scenario = "III", q = 4, s2 = s2_true)
  truth <- colnames(sim$X) %in% sim$causal
  vx <- mean(apply(sim$X, 2, var))
  t0 <- proc.time()[3]
  mc <- mcem_nu(sim$Y, sim$X, group = sim$group, A = sim$A, seed = rep)
  t_mcem <- proc.time()[3] - t0
  cfgs <- list("IG(1,0.1) default" = c(1, 0.1), "MCEM nu" = mc$priors$s2,
               "fixed 0.005" = fixed(0.005), "fixed oracle" = fixed(s2_true * vx),
               "fixed 0.05" = fixed(0.05), "fixed 0.2" = fixed(0.2), "fixed 1" = fixed(1))
  for (nm in names(cfgs)) {
    t0 <- proc.time()[3]
    fit <- mvbash(sim$Y, sim$X, group = sim$group, A = sim$A,
                  priors = mvbash_priors(s2 = cfgs[[nm]]),
                  n_iter = 3000, burnin = 1000, n_chains = 2, seed = rep)
    el <- proc.time()[3] - t0 + if (nm == "MCEM nu") t_mcem else 0
    pp <- pip(fit)
    sel <- pp >= bfdr(pp)
    res[[length(res) + 1]] <- data.frame(
      s2_true = s2_true, rep = rep, prior = nm, s2_oracle_std = s2_true * vx,
      s2 = mean(fit$draws$s2), size = mean(apply(fit$draws$B != 0, 3, sum)),
      true_size = sum(sim$B != 0), max_null = max(pp[!truth]), auc = auc(pp, truth),
      tp = sum(sel & truth), fp = sum(sel & !truth), n_causal = sum(truth), sec = el)
    cat(sprintf("%.3f rep %d %-18s s2=%.4f size=%.1f tp=%d fp=%d %.1fs\n", s2_true, rep, nm,
                tail(res, 1)[[1]]$s2, tail(res, 1)[[1]]$size, tail(res, 1)[[1]]$tp,
                tail(res, 1)[[1]]$fp, el))
  }
}
res <- do.call(rbind, res)
saveRDS(res, "legacy/sim/s2_fixed_pilot.rds")
agg <- aggregate(cbind(s2_oracle_std, s2, size, true_size, max_null, auc, tp, fp, n_causal, sec) ~ s2_true + prior, res, mean)
print(agg[order(-agg$s2_true, match(agg$prior, unique(res$prior))), ], digits = 3, row.names = FALSE)
