# Benchmark of the trait-rate pattern prior (mvbash_priors(pattern = "trait"))
# against "paper", "independent" and "size", with a sensitivity analysis of the
# Beta prior on the trait rates.
#
# Designs (true pattern of each causal SNP, given that it is causal):
#   skewed    truncated product Bernoulli with rates that differ by trait,
#             q = 4: (0.9, 0.6, 0.3, 0.1); q = 6: (0.9, 0.7, 0.5, 0.3, 0.15, 0.05)
#   dominant  one trait carries most signals: (0.95, 0.1, 0.1, ...)
#   equal     truncated product Bernoulli, all rates 0.5 (the "independent" model)
#   sizes     size uniform on 1..q, then a uniformly random subset (the
#             design of benchmark_patterns.R; the "size" model with flat w)
# crossed with q in {4, 6} and n_causal in {5, 15} (5 groups), s2 = 0.05,
# n = 500, p = 100, 20 datasets per setting. Effects are drawn from
# N(0, s2 Sigma) for all traits and then masked by the pattern.
#
# Models, each fitted once per dataset (3000 iterations, 1000 burn-in, default
# pattern_update: joint for q = 4, single for q = 6; same seed for all):
#   paper, independent, size (c = 1), trait (Beta(1, 1)), and the trait prior
#   with Beta(0.5, 0.5) and Beta(2, 2) on each rate (sensitivity).
#
# Scored: exact subset recovery and Jaccard (MAP) for all causal SNPs and for
# the causal SNPs selected at BFDR 5% by the default "size" model (a common
# set), the reported probability of the chosen subset (calibration), cell-level
# AUC of P(B_jk != 0) over all p x q cells, predictor AUC / power / FDP, trait
# rate recovery (posterior mean, 95% interval coverage of the generating rate
# and of the realised share among the causal SNPs), ESS of s2 and the rates,
# and run time.
#
# Run from the repository root:  Rscript legacy/sim/benchmark_trait_rates.R [cores]

args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else 22L
suppressMessages(devtools::load_all(".", quiet = TRUE))

rates_for <- function(design, q) {
  switch(design,
    skewed = if (q == 4) c(0.9, 0.6, 0.3, 0.1) else c(0.9, 0.7, 0.5, 0.3, 0.15, 0.05),
    dominant = c(0.95, rep(0.1, q - 1)),
    equal = rep(0.5, q),
    sizes = rep(NA, q))
}

settings <- list()
for (design in c("skewed", "dominant", "equal", "sizes")) for (q in c(4, 6)) {
  for (nc in c(5, 15)) {
    settings[[length(settings) + 1]] <- list(id = length(settings) + 1, design = design, q = q,
                                             n_causal = nc)
  }
}
n_rep <- as.integer(Sys.getenv("BENCH_REPS", "20"))
jobs <- expand.grid(rep = seq_len(n_rep), id = seq_along(settings))

models <- list(
  paper = mvbash_priors(pattern = "paper"),
  independent = mvbash_priors(pattern = "independent"),
  size = mvbash_priors(pattern = "size"),
  trait = mvbash_priors(pattern = "trait"),
  trait_b05 = mvbash_priors(pattern = "trait", pi_omega = c(0.5, 0.5)),
  trait_b22 = mvbash_priors(pattern = "trait", pi_omega = c(2, 2)))

draw_pattern <- function(design, q, rates) {
  if (design == "sizes") {
    z <- rep(0, q)
    z[sample.int(q, sample.int(q, 1))] <- 1
    return(z)
  }
  repeat {
    z <- stats::rbinom(q, 1, rates)
    if (any(z == 1)) return(z)
  }
}

make_data <- function(st, rep) {
  set.seed(7000 + 100 * st$id + rep)
  q <- st$q
  sim <- simulate_mvbash(n = 500, p = 100, q = q, n_causal = st$n_causal, causal_groups = 5,
                         heterogeneous = FALSE, s2 = 0.05, sigma2_Y = 8)
  rates <- rates_for(st$design, q)
  Bn <- sim$B
  pats <- matrix(0, length(sim$causal), q, dimnames = list(sim$causal, colnames(sim$Y)))
  for (nm in sim$causal) {
    z <- draw_pattern(st$design, q, rates)
    pats[nm, ] <- z
    Bn[nm, ] <- sim$B[nm, ] * z
  }
  sim$Y <- sim$Y + sim$X %*% (Bn - sim$B)
  sim$B <- Bn
  sim$patterns <- pats
  sim$rates <- rates
  sim
}

auc <- function(score, truth) {
  r <- rank(score)
  n1 <- sum(truth)
  n0 <- length(truth) - n1
  (sum(r[truth]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

ess_per <- function(x) mvbash:::ess_chain(x) / length(x) * 2000

one <- function(k) {
  st <- settings[[jobs$id[k]]]
  rp <- jobs$rep[k]
  sim <- make_data(st, rp)
  q <- st$q
  pn <- colnames(sim$X)
  tn <- colnames(sim$Y)
  csnp <- sim$causal
  truth_code <- as.numeric(sim$patterns %*% 2^(0:(q - 1)))
  code_of <- function(lbl) {
    vapply(strsplit(lbl, "+", fixed = TRUE), function(tr) sum(2^(match(tr, tn) - 1)), numeric(1))
  }
  jac <- function(a, b) {
    A <- bitwAnd(a, 2^(0:(q - 1))) > 0
    B <- bitwAnd(b, 2^(0:(q - 1))) > 0
    sum(A & B) / sum(A | B)
  }
  is_c <- pn %in% csnp
  cell_truth <- as.vector(sim$B != 0)
  rows <- list()
  rate_rows <- list()
  common <- NULL
  for (model in c("size", setdiff(names(models), "size"))) {
    set.seed(41 + k)
    fit <- mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = 3000, burnin = 1000,
                  priors = models[[model]])
    pp <- pip(fit)
    sel <- selected(fit, 0.05)
    if (model == "size") common <- intersect(csnp, sel)
    bs <- best_subset(fit, predictors = csnp, method = "map")
    code <- code_of(bs$best_subset)
    tp <- trait_pip(fit)
    rows[[model]] <- data.frame(
      setting = st$id, design = st$design, q = q, n_causal = st$n_causal, rep = rp,
      model = model, snp = csnp, true_size = rowSums(sim$patterns),
      in_common = csnp %in% common, pip = unname(pp[csnp]),
      exact = code == truth_code, jaccard = mapply(jac, code, truth_code), prob = bs$prob,
      est_size = bs$size,
      auc = auc(pp, is_c), power = mean(csnp %in% sel),
      fdp = if (length(sel)) mean(!sel %in% csnp) else 0, n_sel = length(sel),
      cell_auc = auc(as.vector(tp), cell_truth),
      ess_s2 = ess_per(fit$draws$s2), ess_po = ess_per(fit$draws$pi_omega),
      ess_pt_min = if (!is.null(fit$draws$pi_trait)) min(apply(fit$draws$pi_trait, 2, ess_per)) else NA,
      s2_mean = mean(fit$draws$s2), runtime = fit$settings$runtime,
      stringsAsFactors = FALSE)
    if (!is.null(fit$draws$pi_trait)) {
      pt <- fit$draws$pi_trait
      ci <- apply(pt, 2, stats::quantile, c(0.025, 0.975))
      realised <- colMeans(sim$patterns)
      rate_rows[[model]] <- data.frame(
        setting = st$id, design = st$design, q = q, n_causal = st$n_causal, rep = rp,
        model = model, trait = seq_len(q), true_rate = sim$rates, realised = realised,
        post_mean = colMeans(pt), lo = ci[1, ], hi = ci[2, ],
        ess = apply(pt, 2, ess_per), stringsAsFactors = FALSE)
    }
  }
  list(scores = do.call(rbind, rows), rates = do.call(rbind, rate_rows))
}

RNGkind("L'Ecuyer-CMRG")
t0 <- Sys.time()
ks <- if (nzchar(Sys.getenv("BENCH_LIMIT"))) seq_len(as.integer(Sys.getenv("BENCH_LIMIT"))) else seq_len(nrow(jobs))
res <- parallel::mclapply(ks, function(k) try(one(k)), mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) {
  message(sum(bad), " failed; first error:")
  print(res[bad][[1]])
}
out <- list(scores = do.call(rbind, lapply(res[!bad], `[[`, "scores")),
            rates = do.call(rbind, lapply(res[!bad], `[[`, "rates")),
            settings = settings)
saveRDS(out, Sys.getenv("BENCH_OUT", "legacy/sim/benchmark_trait_rates.rds"))
message("done in ", round(as.numeric(Sys.time() - t0, units = "mins"), 1), " min")
