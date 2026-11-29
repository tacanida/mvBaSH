# Benchmark of the pattern priors (mvbash_priors(pattern = ...)) on the
# datasets of diagnose_subsets.R (same seeds and settings; true subset sizes
# uniform on 1..q).
#
# Models, each fitted once per dataset (3000 iterations, 1000 burn-in,
# collapse_hyper = TRUE, same seed):
#   paper        the paper's model (gamma x independent omega), pattern frequencies
#   independent  truncated-Binomial pattern prior, joint pattern update, RB probabilities
#   size         Dirichlet size prior, joint pattern update, RB probabilities
# and "size_freq" = the size model scored with pattern frequencies instead of
# RB probabilities, to separate the estimator from the prior.
#
# Scored for every causal SNP: MAP and bayes_factor exact recovery, Jaccard,
# the reported probability of the chosen subset (calibration). Predictor-level
# AUC, power and FDP at BFDR 5% use each model's own PIPs. The oracle ceilings
# come from diagnose_subsets.rds.
#
# Run from the repository root:  Rscript legacy/sim/benchmark_patterns.R [cores]

args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else 20L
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

auc <- function(score, truth) {
  r <- rank(score)
  n1 <- sum(truth)
  n0 <- length(truth) - n1
  (sum(r[truth]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

one <- function(k) {
  x <- ref[[k]]
  st <- settings[[x$id]]
  sim <- make_data(st, x$rep)
  q <- st$q
  pn <- colnames(sim$X)
  ci <- which(x$causal)
  csnp <- x$snps[ci]
  truth_code <- x$truth[ci]
  jac <- function(a, b) {
    A <- bitwAnd(a, 2^(0:(q - 1))) > 0
    B <- bitwAnd(b, 2^(0:(q - 1))) > 0
    sum(A & B) / sum(A | B)
  }
  code_of <- function(lbl) {
    vapply(strsplit(lbl, "+", fixed = TRUE), function(tr) sum(2^(match(tr, colnames(sim$Y)) - 1)),
           numeric(1))
  }
  rows <- list()
  times <- c()
  for (model in c("paper", "independent", "size")) {
    set.seed(31 + k)
    fit <- mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = 3000, burnin = 1000,
                  priors = mvbash_priors(pattern = model))
    times[model] <- fit$settings$runtime
    pp <- pip(fit)
    sel <- selected(fit, 0.05)
    is_c <- pn %in% sim$causal
    pred <- data.frame(auc = auc(pp, is_c), power = mean(sim$causal %in% sel),
                       fdp = if (length(sel)) mean(!sel %in% sim$causal) else 0,
                       n_sel = length(sel))
    ests <- if (model == "size") c("rb", "freq") else "auto"
    for (est in ests) {
      lab <- if (model == "size" && est == "freq") "size_freq" else model
      for (meth in c("map", "bayes_factor")) {
        bs <- best_subset(fit, predictors = csnp, method = meth, estimator = est)
        code <- code_of(bs$best_subset)
        rows[[length(rows) + 1]] <- data.frame(
          setting = x$setting, rep = x$rep, model = lab, method = meth, snp = csnp,
          true_size = vapply(truth_code, function(t) sum(bitwAnd(t, 2^(0:(q - 1))) > 0), numeric(1)),
          sel05 = x$sel05[ci], sel_own = csnp %in% sel, pip = unname(pp[csnp]),
          exact = code == truth_code, jaccard = mapply(jac, code, truth_code), prob = bs$prob,
          est_size = bs$size, pred,
          size_w = paste(sprintf("%.3f", colMeans(fit$draws$size_prob)), collapse = " "))
      }
    }
  }
  out <- do.call(rbind, rows)
  attr(out, "times") <- times
  out
}

RNGkind("L'Ecuyer-CMRG")
t0 <- Sys.time()
ks <- if (nzchar(Sys.getenv("BENCH_LIMIT"))) seq_len(as.integer(Sys.getenv("BENCH_LIMIT"))) else seq_along(ref)
res <- parallel::mclapply(ks, function(k) try(one(k)), mc.cores = cores,
                          mc.preschedule = FALSE)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) {
  message(sum(bad), " failed; first error:")
  print(res[bad][[1]])
}
times <- do.call(rbind, lapply(res[!bad], attr, "times"))
d <- do.call(rbind, res[!bad])
saveRDS(list(scores = d, times = times), Sys.getenv("BENCH_OUT", "legacy/sim/benchmark_patterns.rds"))
message("done in ", round(as.numeric(Sys.time() - t0, units = "mins"), 1), " min")
