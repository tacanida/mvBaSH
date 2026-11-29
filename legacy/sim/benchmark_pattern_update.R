# Single-trait vs joint pattern updates for the size prior
# (mvbash(pattern_update = "single" | "joint"), default priors otherwise).
#
# 1. Accuracy and stability. On the 240 uniform-size datasets of
#    benchmark_patterns.R and the 240 skewed-size datasets of
#    benchmark_patterns_skew.R, two independent runs per update (3000
#    iterations, 1000 burn-in). Recorded for the causal SNPs:
#    * MAP exact recovery;
#    * the conditional pattern probabilities, both Rao-Blackwellised (joint
#      only) and frequencies, with their run-to-run total-variation distance
#      and whether the two runs pick the same MAP subset;
#    * ESS of s2 and of the size weight w_1.
#    Selected SNPs are the same common sets as before (BFDR 5%).
# 2. Run time per fit for q = 4, 6, 8 and 10 (single only for q = 10), with
#    "paper" as the baseline: 4 datasets each, run one at a time.
#
# Run from the repository root:  Rscript legacy/sim/benchmark_pattern_update.R [cores]

args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else 21L
suppressMessages(devtools::load_all(".", quiet = TRUE))
ref <- readRDS("legacy/sim/diagnose_subsets.rds")
skew_old <- readRDS("legacy/sim/benchmark_patterns_skew.rds")

uni_settings <- list(
  list(id = 1, q = 4, s2 = 0.015, n_causal = 5, causal_groups = 5, effects = "full"),
  list(id = 2, q = 4, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "full"),
  list(id = 3, q = 4, s2 = 0.05, n_causal = 10, causal_groups = 3, effects = "full"),
  list(id = 4, q = 6, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "full"),
  list(id = 5, q = 4, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "indep"),
  list(id = 6, q = 6, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "indep"))
uni_data <- function(setting, rep) {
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
sizes_for <- function(kind, q) {
  switch(kind,
    homogeneous = q,
    `mostly-one` = c(rep(1, 6 * (q - 1)), rep(2:q, each = 4)),
    `mostly-all` = c(rep(q, 6 * (q - 1)), rep(1:(q - 1), each = 4)))
}
skew_settings <- list()
id <- 10
for (q in c(4, 6)) for (kind in c("homogeneous", "mostly-one", "mostly-all")) {
  id <- id + 1
  skew_settings[[length(skew_settings) + 1]] <- list(id = id, q = q, kind = kind,
                                                     name = sprintf("q%d, %s", q, kind))
}
skew_data <- function(st, rep) {
  set.seed(1000 * st$id + rep)
  simulate_mvbash(n = 500, p = 100, q = st$q, n_causal = 5, causal_groups = 5,
                  heterogeneous = TRUE, subset_sizes = sizes_for(st$kind, st$q),
                  s2 = 0.05, sigma2_Y = 8)
}

ess <- function(x) {
  if (stats::sd(x) == 0) return(NA)
  a <- stats::acf(x, lag.max = 1000, plot = FALSE)$acf[-1]
  k <- which(a < 0.05)[1]
  if (is.na(k)) k <- length(a)
  length(x) / (1 + 2 * sum(a[seq_len(k)]))
}
cond <- function(P) P[, -1, drop = FALSE] / pmax(1 - P[, 1], 1e-12)
tv <- function(a, b) 0.5 * rowSums(abs(a - b))

score <- function(family, setting, rep, sim, csnp, truth, sel, seed) {
  J <- match(csnp, colnames(sim$X))
  out <- list()
  for (pu in c("joint", "single")) {
    runs <- lapply(1:2, function(r) {
      set.seed(seed + 1000 * r)
      fit <- mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = 3000, burnin = 1000, pattern_update = pu)
      list(freq = cond(mvbash:::pattern_probs(fit, J, "freq")),
           rb = if (pu == "joint") cond(mvbash:::pattern_probs(fit, J, "rb")) else NULL,
           ess_s2 = ess(fit$draws$s2), ess_w1 = ess(fit$draws$size_prob[, 1]),
           secs = fit$settings$runtime)
    })
    est <- if (pu == "joint") "rb" else "freq"
    p1 <- runs[[1]][[est]]
    p2 <- runs[[2]][[est]]
    m1 <- apply(p1, 1, which.max)
    m2 <- apply(p2, 1, which.max)
    out[[pu]] <- data.frame(family = family, setting = setting, rep = rep, snp = csnp,
                            update = pu, truth = truth, sel = sel,
                            exact = m1 == truth, exact2 = m2 == truth, prob = p1[cbind(seq_along(m1), m1)],
                            tv_runs = tv(p1, p2), same_map = m1 == m2,
                            tv_runs_freq = tv(runs[[1]]$freq, runs[[2]]$freq),
                            ess_s2 = runs[[1]]$ess_s2, ess_w1 = runs[[1]]$ess_w1, secs = runs[[1]]$secs)
  }
  do.call(rbind, out)
}

uni_job <- function(k) {
  x <- ref[[k]]
  sim <- uni_data(uni_settings[[x$id]], x$rep)
  ci <- which(x$causal)
  score("uniform", x$setting, x$rep, sim, x$snps[ci], x$truth[ci], x$sel05[ci], 31 + k)
}
skew_job <- function(s, rep) {
  st <- skew_settings[[s]]
  sim <- skew_data(st, rep)
  truth <- vapply(sim$subsets[sim$causal], function(tr) sum(2^(match(tr, colnames(sim$Y)) - 1)), numeric(1))
  old <- skew_old[skew_old$setting == st$name & skew_old$rep == rep & skew_old$model == "paper", ]
  score("skewed", st$name, rep, sim, sim$causal, unname(truth), old$sel[match(sim$causal, old$snp)], 7 + rep)
}

RNGkind("L'Ecuyer-CMRG")
jobs <- rbind(data.frame(family = "uniform", k = seq_along(ref), s = NA, rep = NA),
              expand.grid(family = "skewed", k = NA, s = seq_along(skew_settings), rep = 1:40))
t0 <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
  j <- jobs[i, ]
  try(if (j$family == "uniform") uni_job(j$k) else skew_job(j$s, j$rep))
}, mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) {
  message(sum(bad), " failed; first error:")
  print(res[bad][[1]])
}
d <- do.call(rbind, res[!bad])
message("accuracy part done in ", round(as.numeric(Sys.time() - t0, units = "mins"), 1), " min")

# 2. Timing, one fit at a time on an otherwise idle machine.
timing <- list()
for (q in c(4, 6, 8, 10)) for (rep in 1:4) {
  set.seed(9000 + 10 * q + rep)
  sim <- simulate_mvbash(n = 500, p = 100, q = q, n_causal = 5, causal_groups = 5,
                         heterogeneous = TRUE, subset_sizes = seq_len(q), s2 = 0.05, sigma2_Y = 8)
  for (cfg in c("paper", "joint", "single")) {
    if (cfg == "joint" && q > 8) next
    pri <- if (cfg == "paper") mvbash_priors(pattern = "paper") else mvbash_priors()
    pu <- if (cfg == "single") "single" else "joint"
    f <- mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = 3000, burnin = 1000, priors = pri,
                pattern_update = pu)
    timing[[length(timing) + 1]] <- data.frame(q = q, rep = rep, cfg = cfg, secs = f$settings$runtime)
  }
}
timing <- do.call(rbind, timing)
saveRDS(list(scores = d, timing = timing), "legacy/sim/benchmark_pattern_update.rds")
message("done in ", round(as.numeric(Sys.time() - t0, units = "mins"), 1), " min")

# --- summary ---------------------------------------------------------------
md <- function(m, title, digits = 3) {
  cat("\n### ", title, "\n\n", sep = "")
  m <- as.matrix(m)
  cat("| |", paste(colnames(m), collapse = " | "), "|\n")
  cat("|---|", paste(rep("---", ncol(m)), collapse = "|"), "|\n")
  for (i in seq_len(nrow(m))) cat("|", rownames(m)[i], "|", paste(formatC(m[i, ], format = "f", digits = digits), collapse = " | "), "|\n")
}
s <- d[d$sel, ]
lev <- unique(as.character(d$setting))
s$setting <- factor(s$setting, lev)
tab <- function(v) sapply(c("joint", "single"), function(u) tapply(s[[v]][s$update == u], s$setting[s$update == u], mean))
cat("# Single-trait vs joint pattern updates (size prior)\n")
md(tab("exact"), "Exact recovery, MAP, selected causal SNPs (first run)")
w <- reshape(s[c("setting", "rep", "snp", "update", "exact")], idvar = c("setting", "rep", "snp"),
             timevar = "update", direction = "wide")
df <- w$exact.single - w$exact.joint
fam <- ifelse(grepl("homogeneous|mostly", w$setting), "skewed", "uniform")
cat(sprintf("\nPaired difference single - joint: pooled %+.3f (SE %.3f); uniform %+.3f; skewed %+.3f\n",
            mean(df), sd(df) / sqrt(length(df)), mean(df[fam == "uniform"]), mean(df[fam == "skewed"])))
md(tab("tv_runs"), "Run-to-run TV of the pattern probabilities used (joint: RB, single: frequencies)")
md(tab("same_map"), "Same MAP subset in both runs")
md(tab("tv_runs_freq"), "Run-to-run TV of pattern frequencies (both updates)")
cal <- sapply(c("joint", "single"), function(u) c(reported = mean(s$prob[s$update == u]), observed = mean(s$exact[s$update == u])))
md(t(cal), "Calibration, selected causal SNPs (pooled)")
e <- d[!duplicated(d[c("setting", "rep", "update")]), ]
md(sapply(c("joint", "single"), function(u) c(ess_s2 = median(e$ess_s2[e$update == u], na.rm = TRUE),
                                               ess_w1 = median(e$ess_w1[e$update == u], na.rm = TRUE))),
   "Median ESS per 2000 draws", 0)
tm <- tapply(timing$secs, list(timing$q, timing$cfg), median)
md(tm[, c("paper", "joint", "single")], "Run time per fit (s, median of 4, sequential), by q", 2)
