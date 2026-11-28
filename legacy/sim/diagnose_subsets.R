# Diagnostic for best-subset detection: where is exact recovery lost?
#
# For each simulated dataset we fit mvbash() twice (the benchmark's short run,
# and a long multi-chain run) and estimate, for every causal SNP and every SNP
# selected at BFDR 10%, the posterior over its 2^q - 1 non-empty trait
# patterns given inclusion, in several ways:
#
#   freq_short  pattern frequencies, 1 chain x 3000 iter (current package)
#   rb_short    Rao-Blackwellised: average over (thinned) draws of the exact
#               conditional over all 2^q patterns of row j with b_j integrated
#               out, given B_-j, Sigma, s2, pi's, alpha. This is the estimator a
#               joint (gamma_j, omega_j.) update by enumeration would give.
#   freq_long   pattern frequencies, 4 chains x 15000 iter (5000 burn-in)
#   rb_long     Rao-Blackwellised on the long run
#
# and, for causal SNPs only, an oracle that knows every other effect, Sigma
# and s2 (the generating values, raw genotype scale) and integrates b_j out:
#
#   oracle_full  pattern log marginal likelihoods under the slab N(0, s2 Sigma)
#   oracle_diag  same under the slab N(0, s2 diag(Sigma))
#
# Priors, decision rules and scoring are applied in
# summarize_diagnose_subsets.R. Settings 1-4 reproduce the datasets of
# benchmark_subsets.R (same seeds); settings 5-6 draw independent effects,
# b ~ N(0, s2 diag(Sigma)), instead of the simulator's N(0, s2 Sigma).
#
# Run from the repository root:  Rscript legacy/sim/diagnose_subsets.R [reps] [cores]

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 40L
cores <- if (length(args) >= 2) as.integer(args[2]) else 20L
only <- if (length(args) >= 3) as.integer(strsplit(args[3], ",")[[1]]) else NULL
suppressMessages(devtools::load_all(".", quiet = TRUE))

pattern_bits <- function(q) t(vapply(0:(2^q - 1), function(m) as.numeric(bitwAnd(m, 2^(0:(q - 1))) > 0), numeric(q)))

# Log marginal likelihood (up to a pattern-free constant, so that l(0) = 0) of
# each non-empty pattern z for one row: r = x_j'(Y - X_-j B_-j), cj = x_j'x_j,
# Om = Sigma^-1, Lam = prior precision of b_j.
row_lml <- function(r, cj, Om, Lam, bits) {
  Omr <- as.numeric(Om %*% r)
  half_ldLam <- sum(log(diag(chol(Lam))))
  vapply(2:nrow(bits), function(m) {
    z <- bits[m, ]
    U <- chol(cj * (Om * outer(z, z)) + Lam)
    y <- backsolve(U, z * Omr, transpose = TRUE)
    0.5 * sum(y^2) - sum(log(diag(U))) + half_ldLam
  }, numeric(1))
}

softmax <- function(x) {
  e <- exp(x - max(x))
  e / sum(e)
}

# Rao-Blackwellised pattern probabilities (over all 2^q patterns, column 1 =
# empty) for predictors J, averaged over draws `idx`.
rb_patterns <- function(fit, J, idx) {
  q <- length(fit$trait_names)
  bits <- pattern_bits(q)
  k <- rowSums(bits)[-1]
  XtX <- fit$suff$XtX
  XtY <- fit$suff$XtY
  grp <- fit$suff$group0 + 1L
  out <- matrix(0, length(J), 2^q)
  for (t in idx) {
    B <- fit$draws$B[, , t]
    Sig <- fit$draws$Sigma[, , t]
    Om <- solve(Sig)
    s2 <- fit$draws$s2[t]
    po <- fit$draws$pi_omega[t]
    pg <- as.numeric(stats::pnorm(fit$suff$AMAT %*% fit$draws$d[t, ]))
    W <- XtY - XtX %*% B
    for (i in seq_along(J)) {
      j <- J[i]
      if (fit$draws$alpha[t, grp[j]] == 0) {
        out[i, 1] <- out[i, 1] + 1
        next
      }
      r <- W[j, ] + XtX[j, j] * B[j, ]
      l <- row_lml(r, XtX[j, j], Om, Om / s2, bits)
      lp <- c(log(1 - pg[j] + pg[j] * (1 - po)^q), l + log(pg[j]) + k * log(po) + (q - k) * log(1 - po))
      out[i, ] <- out[i, ] + softmax(lp)
    }
  }
  out / length(idx)
}

freq_patterns <- function(fit, J, draws = NULL) {
  N <- mvbash:::cells_matrix(fit)
  if (!is.null(draws)) N <- N[draws, , drop = FALSE]
  q <- length(fit$trait_names)
  mvbash:::pattern_freq(mvbash:::pattern_codes(N, J, length(fit$predictor_names), q), q)
}

cond_incl <- function(P) {
  inc <- pmax(1 - P[, 1], 1e-12)
  list(prob = P[, -1, drop = FALSE] / inc, incl = 1 - P[, 1])
}

run_rep <- function(rep, setting) {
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
  t0 <- proc.time()[["elapsed"]]
  fit <- mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = 3000, burnin = 1000)
  t_short <- proc.time()[["elapsed"]] - t0
  t0 <- proc.time()[["elapsed"]]
  fitL <- mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = 15000, burnin = 5000, thin = 5,
                 n_chains = 4, cores = 1)
  t_long <- proc.time()[["elapsed"]] - t0

  pn <- fit$predictor_names
  pp <- pip(fit)
  sel10 <- selected(fit, 0.10)
  sel05 <- selected(fit, 0.05)
  snps <- union(sim$causal, sel10)
  J <- match(snps, pn)

  S <- dim(fit$draws$B)[3]
  SL <- dim(fitL$draws$B)[3]
  t0 <- proc.time()[["elapsed"]]
  est <- list(
    freq_short = freq_patterns(fit, J),
    rb_short = rb_patterns(fit, J, round(seq(1, S, length.out = min(S, 500)))),
    freq_long = freq_patterns(fitL, J),
    rb_long = rb_patterns(fitL, J, round(seq(1, SL, length.out = min(SL, 1000)))))
  t_rb <- proc.time()[["elapsed"]] - t0

  # Between-chain disagreement in the long run: mean total-variation distance
  # between each chain's conditional pattern distribution and the pooled one.
  ch <- fitL$draws$chain
  pooled <- cond_incl(est$freq_long)$prob
  tv_chain <- rowMeans(sapply(sort(unique(ch)), function(cc) {
    pc <- cond_incl(freq_patterns(fitL, J, which(ch == cc)))$prob
    0.5 * rowSums(abs(pc - pooled))
  }))

  # Oracle, raw genotype scale, generating Sigma and s2.
  Xc <- scale(sim$X, scale = FALSE)
  Yc <- scale(sim$Y, scale = FALSE)
  Om <- solve(sim$Sigma)
  bits <- pattern_bits(q)
  Wt <- crossprod(Xc, Yc - Xc %*% sim$B)
  oracle <- lapply(c(full = "full", diag = "diag"), function(sl) {
    Lam <- if (sl == "full") Om / setting$s2 else diag(1 / (setting$s2 * diag(sim$Sigma)))
    t(vapply(match(sim$causal, pn), function(j) {
      cj <- sum(Xc[, j]^2)
      row_lml(Wt[j, ] + cj * sim$B[j, ], cj, Om, Lam, bits)
    }, numeric(2^q - 1)))
  })

  truth_code <- vapply(sim$causal, function(nm) sum(2^(which(sim$B[nm, ] != 0) - 1)), numeric(1))
  list(setting = setting$name, id = setting$id, rep = rep, q = q, snps = snps,
       causal = snps %in% sim$causal, truth = unname(truth_code[match(snps, sim$causal)]),
       pip = unname(pp[J]), pip_long = unname(pip(fitL)[J]),
       sel05 = snps %in% sel05, sel10 = snps %in% sel10,
       pi_omega = c(short = mean(fit$draws$pi_omega), long = mean(fitL$draws$pi_omega)),
       est = lapply(est, cond_incl), tv_chain = tv_chain,
       oracle = oracle, times = c(short = t_short, long = t_long, rb = t_rb))
}

settings <- list(
  list(id = 1, name = "q4, s2=0.015, 5/5", q = 4, s2 = 0.015, n_causal = 5, causal_groups = 5, effects = "full"),
  list(id = 2, name = "q4, s2=0.05, 5/5", q = 4, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "full"),
  list(id = 3, name = "q4, s2=0.05, 10/3", q = 4, s2 = 0.05, n_causal = 10, causal_groups = 3, effects = "full"),
  list(id = 4, name = "q6, s2=0.05, 5/5", q = 6, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "full"),
  list(id = 5, name = "q4, s2=0.05, 5/5, indep", q = 4, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "indep"),
  list(id = 6, name = "q6, s2=0.05, 5/5, indep", q = 6, s2 = 0.05, n_causal = 5, causal_groups = 5, effects = "indep"))
if (!is.null(only)) settings <- settings[vapply(settings, `[[`, numeric(1), "id") %in% only]

RNGkind("L'Ecuyer-CMRG")
out_file <- Sys.getenv("DIAG_OUT", "legacy/sim/diagnose_subsets.rds")
jobs <- do.call(rbind, lapply(settings, function(s) data.frame(i = s$id, rep = seq_len(reps))))
t0 <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(jobs)), function(k) {
  st <- settings[[which(vapply(settings, `[[`, numeric(1), "id") == jobs$i[k])]]
  try(run_rep(jobs$rep[k], st))
}, mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) {
  message(sum(bad), " failed jobs; first error:")
  print(res[bad][[1]])
}
saveRDS(res[!bad], out_file)
message("done: ", sum(!bad), " datasets in ", round(as.numeric(Sys.time() - t0, units = "mins"), 1), " min")
