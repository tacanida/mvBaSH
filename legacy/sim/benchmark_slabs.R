# Benchmark of the slab options (mvbash_priors(slab = ...)).
#
# Designs (n = 500, p = 100, residual correlation rho_Y = 0.66, true subset
# sizes uniform on 1..q, 40 datasets each). How the effects b_j of a causal
# SNP are correlated across traits:
#   sigma    b ~ N(0, s2 Sigma): like the residuals (rho 0.66). The
#            simulator's default; settings 1-4 of diagnose_subsets.R.
#   indep    b ~ N(0, s2 diag(Sigma)): uncorrelated (settings 5-6).
#   partial  b ~ N(0, s2 Sigma_b), Sigma_b with correlation 0.3: positively
#            correlated, but less than the residuals.
# Settings 1-6 reuse the datasets of diagnose_subsets.R (same seeds).
#
# Each dataset gets one fit per slab ("sigma", "diag", "mix"), all with the
# default "size" pattern prior: 3000 iterations, 1000 burn-in, same seed.
# Scored with MAP best subsets on the causal SNPs selected at BFDR 5% by the
# "sigma" fit (a common set), and on all causal SNPs.
#
# Run from the repository root:  Rscript legacy/sim/benchmark_slabs.R [reps] [cores]

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 40L
cores <- if (length(args) >= 2) as.integer(args[2]) else 20L
suppressMessages(devtools::load_all(".", quiet = TRUE))

settings <- list(
  list(id = 1, q = 4, s2 = 0.015, n_causal = 5, causal_groups = 5, effects = "sigma"),
  list(id = 2, q = 4, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "sigma"),
  list(id = 3, q = 4, s2 = 0.05, n_causal = 10, causal_groups = 3, effects = "sigma"),
  list(id = 4, q = 6, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "sigma"),
  list(id = 5, q = 4, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "indep"),
  list(id = 6, q = 6, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "indep"),
  list(id = 7, q = 4, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "partial"),
  list(id = 8, q = 6, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "partial"))
for (k in seq_along(settings)) {
  st <- settings[[k]]
  settings[[k]]$name <- sprintf("q%d, s2=%g, %d/%d, %s", st$q, st$s2, st$n_causal, st$causal_groups,
                                st$effects)
}

make_data <- function(setting, rep) {
  set.seed(1000 * setting$id + rep)
  q <- setting$q
  sim <- simulate_mvbash(n = 500, p = 100, q = q, n_causal = setting$n_causal,
                         causal_groups = setting$causal_groups, heterogeneous = TRUE,
                         subset_sizes = seq_len(q), s2 = setting$s2, sigma2_Y = 8)
  if (setting$effects != "sigma") {
    Sb <- if (setting$effects == "indep") {
      diag(diag(sim$Sigma))
    } else {
      8 * (matrix(0.3, q, q) + diag(0.7, q))
    }
    Uc <- chol(setting$s2 * Sb)
    Bn <- sim$B
    for (nm in sim$causal) {
      keep <- sim$B[nm, ] != 0
      bj <- if (setting$effects == "indep") {
        stats::rnorm(q, 0, sqrt(setting$s2 * diag(sim$Sigma)))  # as diagnose_subsets.R
      } else {
        as.numeric(crossprod(Uc, stats::rnorm(q)))
      }
      Bn[nm, ] <- 0
      Bn[nm, keep] <- bj[keep]
    }
    sim$Y <- sim$Y + sim$X %*% (Bn - sim$B)
    sim$B <- Bn
  }
  sim
}

auc <- function(score, truth) {
  r <- rank(score)
  n1 <- sum(truth)
  n0 <- length(truth) - n1
  (sum(r[truth]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

one <- function(st, rep) {
  sim <- make_data(st, rep)
  q <- st$q
  pn <- colnames(sim$X)
  truth <- vapply(sim$subsets[sim$causal], function(tr) sum(2^(match(tr, colnames(sim$Y)) - 1)), numeric(1))
  code_of <- function(lbl) vapply(strsplit(lbl, "+", fixed = TRUE),
                                  function(tr) sum(2^(match(tr, colnames(sim$Y)) - 1)), numeric(1))
  jac <- function(a, b) {
    A <- bitwAnd(a, 2^(0:(q - 1))) > 0
    B <- bitwAnd(b, 2^(0:(q - 1))) > 0
    sum(A & B) / sum(A | B)
  }
  rows <- list()
  sel_ref <- NULL
  for (slab in c("sigma", "diag", "mix")) {
    set.seed(11 + rep)
    fit <- mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = 3000, burnin = 1000,
                  priors = mvbash_priors(slab = slab))
    sel <- selected(fit, 0.05)
    if (slab == "sigma") sel_ref <- sel
    bs <- best_subset(fit, predictors = sim$causal)
    code <- code_of(bs$best_subset)
    pp <- pip(fit)
    rows[[slab]] <- data.frame(
      setting = st$name, rep = rep, slab = slab, snp = sim$causal,
      true_size = lengths(sim$subsets[sim$causal]), sel = sim$causal %in% sel_ref,
      exact = code == truth, jaccard = mapply(jac, code, truth), prob = bs$prob,
      auc = auc(pp, pn %in% sim$causal), power = mean(sim$causal %in% sel),
      fdp = if (length(sel)) mean(!sel %in% sim$causal) else 0,
      lambda = mean(fit$draws$lambda), s2 = mean(fit$draws$s2), secs = fit$settings$runtime)
  }
  do.call(rbind, rows)
}

RNGkind("L'Ecuyer-CMRG")
jobs <- expand.grid(s = seq_along(settings), rep = seq_len(reps))
t0 <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(jobs)), function(k) try(one(settings[[jobs$s[k]]], jobs$rep[k])),
                          mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) {
  message(sum(bad), " failed; first error:")
  print(res[bad][[1]])
}
d <- do.call(rbind, res[!bad])
d$setting <- factor(d$setting, vapply(settings, `[[`, character(1), "name"))
saveRDS(d, "legacy/sim/benchmark_slabs.rds")  # tables: stdout > benchmark_slabs_tables.md
message("done in ", round(as.numeric(Sys.time() - t0, units = "mins"), 1), " min")

md <- function(m, title) {
  cat("\n### ", title, "\n\n", sep = "")
  m <- as.matrix(m)
  cat("| |", paste(colnames(m), collapse = " | "), "|\n")
  cat("|---|", paste(rep("---", ncol(m)), collapse = "|"), "|\n")
  for (i in seq_len(nrow(m))) cat("|", rownames(m)[i], "|", paste(formatC(m[i, ], format = "f", digits = 3), collapse = " | "), "|\n")
}
slabs <- c("sigma", "diag", "mix")
tab <- function(dd, v) sapply(slabs, function(m) tapply(dd[[v]][dd$slab == m], dd$setting[dd$slab == m], mean))
s <- d[d$sel, ]
cat("# Slab benchmark\n")
md(tab(s, "exact"), "Exact recovery, MAP, causal SNPs selected at BFDR 5% (sigma fit)")
md(tab(d, "exact"), "Exact recovery, MAP, all causal SNPs")
md(tab(s, "jaccard"), "Mean Jaccard, selected causal SNPs")
w <- reshape(s[c("setting", "rep", "snp", "slab", "exact")], idvar = c("setting", "rep", "snp"),
             timevar = "slab", direction = "wide")
cat("\nPaired difference in exact recovery vs sigma, selected SNPs (mean, SE):\n")
for (m in c("diag", "mix")) {
  df <- w[[paste0("exact.", m)]] - w$exact.sigma
  grp <- sub(".*, ", "", as.character(w$setting))
  cat(sprintf("  %-5s pooled %+.3f (%.3f); sigma-effects %+.3f; indep %+.3f; partial %+.3f\n", m,
              mean(df), sd(df) / sqrt(length(df)), mean(df[grp == "sigma"]), mean(df[grp == "indep"]),
              mean(df[grp == "partial"])))
  cat("        by setting:", paste(sprintf("%+.3f", tapply(df, w$setting, mean)), collapse = " "), "\n")
}
cal <- sapply(slabs, function(m) c(reported = mean(s$prob[s$slab == m]), observed = mean(s$exact[s$slab == m])))
md(t(cal), "Calibration, selected causal SNPs (pooled)")
pf <- d[!duplicated(d[c("setting", "rep", "slab")]), ]
md(tab(pf, "auc"), "Predictor AUC")
md(tab(pf, "power"), "Power at BFDR 5%")
md(tab(pf, "fdp"), "FDP at BFDR 5%")
md(tab(pf[pf$slab == "mix", ], "lambda")[, "mix", drop = FALSE], "Posterior mean lambda (mix)")
md(tab(pf, "secs"), "Run time per fit (s)")
