# Speed of the original sampler (legacy/R, MBIVS 1.0) vs mvbash 2.0.
# Run from the repository root:  Rscript legacy/sim/benchmark_speed.R
suppressMessages({
  library(Matrix)  # the original b_update calls bdiag() unqualified
  devtools::load_all(".", quiet = TRUE)
})
old <- new.env()
local({
  owd <- setwd("legacy")
  on.exit(setwd(owd))
  Rcpp::sourceCpp("src/matfuns.cpp", env = old)
  for (f in c("R/updater_functions.R", "R/inference_functions.R")) sys.source(f, envir = old)
  src <- readLines("R/MBIVS.R")
  src <- src[!grepl("^sourceCpp", src)]
  eval(parse(text = src), envir = old)
})
environment(old$f) <- old

time_per_iter <- function(expr_fun, iters) {
  t <- system.time(expr_fun(iters))[["elapsed"]]
  t / iters
}

rows <- list()
for (cfg in list(list(n = 500, p = 100, q = 4, old_iters = 30), list(n = 500, p = 100, q = 8, old_iters = 15),
                 list(n = 300, p = 500, q = 4, old_iters = 3))) {
  set.seed(1)
  sim <- simulate_mvbash(n = cfg$n, p = cfg$p, q = cfg$q, group_sizes = rep(10, cfg$p / 10),
                         n_causal = 5, heterogeneous = TRUE, s2 = 0.05)
  t_old <- time_per_iter(function(k) old$f(sim$X, sim$Y, sim$group, sim$A, burnin = 1, niter = k - 1),
                         cfg$old_iters)
  t_col <- time_per_iter(function(k) mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = k, burnin = 0,
                                            keep_data = FALSE), 2000)
  t_con <- time_per_iter(function(k) mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = k, burnin = 0,
                                            sampler = "conditional", keep_data = FALSE), 2000)
  rows[[length(rows) + 1]] <- data.frame(n = cfg$n, p = cfg$p, q = cfg$q,
    legacy_ms = 1000 * t_old, collapsed_ms = 1000 * t_col, conditional_ms = 1000 * t_con,
    speedup_collapsed = t_old / t_col, speedup_conditional = t_old / t_con)
  print(utils::tail(do.call(rbind, rows), 1), digits = 3, row.names = FALSE)
}
res <- do.call(rbind, rows)
saveRDS(res, "legacy/sim/benchmark_speed.rds")
print(res, digits = 3, row.names = FALSE)
