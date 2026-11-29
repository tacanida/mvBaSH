# Sensitivity of the fit to the s2 prior (docs/derivations.md, section 7).
# Paper Scenario III, q = 4, true s2 = 0.05 on the genotype scale; 5 datasets.
# Current defaults otherwise (size pattern prior, collapse_hyper = TRUE).
# Run from the package root: Rscript legacy/sim/s2_prior_sensitivity.R
suppressMessages(devtools::load_all(".", quiet = TRUE))
priors <- list("1/s2 (v1.0)" = c(0, 0), "IG(1, 0.01)" = c(1, 0.01),
               "IG(1, 0.1) (default)" = c(1, 0.1), "IG(1, 0.5)" = c(1, 0.5))
auc <- function(score, truth) {
  r <- rank(score); n1 <- sum(truth); n0 <- sum(!truth)
  (sum(r[truth]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
res <- list()
for (rep in 1:5) {
  set.seed(rep)
  sim <- simulate_mvbash(scenario = "III", q = 4, s2 = 0.05)
  truth <- colnames(sim$X) %in% sim$causal
  for (nm in names(priors)) {
    fit <- mvbash(sim$Y, sim$X, group = sim$group, A = sim$A,
                  priors = mvbash_priors(s2 = priors[[nm]]),
                  n_iter = 3000, burnin = 1000, n_chains = 2, seed = rep)
    pp <- pip(fit)
    res[[length(res) + 1]] <- data.frame(
      rep = rep, prior = nm, s2 = mean(fit$draws$s2),
      size = mean(apply(fit$draws$B != 0, 3, sum)), max_null = max(pp[!truth]),
      auc = auc(pp, truth), true_size = sum(sim$B != 0))
  }
}
res <- do.call(rbind, res)
saveRDS(res, "legacy/sim/s2_prior_sensitivity.rds")
agg <- aggregate(cbind(s2, size, max_null, auc, true_size) ~ prior, res, mean)
print(agg[match(names(priors), agg$prior), ], digits = 3, row.names = FALSE)
