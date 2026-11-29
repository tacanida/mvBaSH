# Benchmark of the slab scale: learned s2 vs fixed s2 vs a grid scale mixture.
#
# Designs (n = 500, p = 100, rho_Y = 0.66, sigma2_Y = 8, true subset sizes
# uniform on 1..q, heterogeneous effects). s2 is the genotype-scale effect
# variance of simulate_mvbash() (b ~ N(0, s2 Sigma)); on the standardized
# scale used by mvbash() it is about 0.365 * s2.
#   homog-strong  q = 4, 5 causal in 5 groups, s2 = 0.05 for every causal SNP
#   homog-weak    q = 4, 5 causal in 5 groups, s2 = 0.015
#   one-strong    q = 4, 5 causal in 5 groups, s2 = 0.015, but the first causal
#                 SNP's effects are multiplied by 4 (s2 = 0.24)
#   mixed         q = 4, 5 causal in 5 groups, each causal SNP has s2 = 0.2
#                 with probability 0.3 and 0.01 otherwise (heavy-tailed)
#   ld-cluster    q = 4, 10 causal in 3 groups, s2 = 0.015, two of them x4
#   q6-mixed      q = 6, like "mixed" (single-trait pattern updates)
#
# Methods (all with the default "size" pattern prior and "sigma" slab):
#   IG(1,0.1)     the current default, s2 learned
#   IG(2,0.1)     s2 learned, shape 2
#   g=5..100      s2 fixed at g / (n - 1), i.e. n s2 = g
#   grid          s2_grid = "auto" (scale mixture from g = 1; needs the scale-grid code)
#   grid g>=5/10  the same with s2_grid_min = 5 or 10
# Without the s2_grid argument (Stage 1, old code), fixed s2 is emulated with
# IG(1e6, 1e6 s0) and the grid methods are skipped.
#
# Each dataset gets one fit per method: 3000 iterations, 1000 burn-in, one
# chain, same seed. Scored on AUC, power and FDP at BFDR 5%, the largest
# non-causal PIP, model size, and MAP exact-subset recovery on the causal
# SNPs selected at BFDR 5% by the IG(1,0.1) fit (a common set).
#
# Run from the package root:
#   Rscript legacy/sim/benchmark_s2_grid.R [reps] [cores] [pkg_dir] [out]

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 30L
cores <- if (length(args) >= 2) as.integer(args[2]) else 20L
pkg <- if (length(args) >= 3) args[3] else "."
out <- if (length(args) >= 4) args[4] else "legacy/sim/benchmark_s2_grid.rds"
suppressMessages(devtools::load_all(pkg, quiet = TRUE))
has_grid <- "s2_grid" %in% names(formals(mvbash_priors))

designs <- list(
  list(id = 1, name = "homog-strong", q = 4, s2 = 0.05, n_causal = 5, groups = 5, mod = "none"),
  list(id = 2, name = "homog-weak", q = 4, s2 = 0.015, n_causal = 5, groups = 5, mod = "none"),
  list(id = 3, name = "one-strong", q = 4, s2 = 0.015, n_causal = 5, groups = 5, mod = "one"),
  list(id = 4, name = "mixed", q = 4, s2 = 0.01, n_causal = 5, groups = 5, mod = "mixed"),
  list(id = 5, name = "ld-cluster", q = 4, s2 = 0.015, n_causal = 10, groups = 3, mod = "two"),
  list(id = 6, name = "q6-mixed", q = 6, s2 = 0.01, n_causal = 5, groups = 5, mod = "mixed"))

make_data <- function(ds, rep) {
  set.seed(5000 * ds$id + rep)
  sim <- simulate_mvbash(n = 500, p = 100, q = ds$q, n_causal = ds$n_causal,
                         causal_groups = ds$groups, heterogeneous = TRUE,
                         subset_sizes = seq_len(ds$q), s2 = ds$s2, sigma2_Y = 8)
  f <- rep(1, length(sim$causal))
  if (ds$mod == "one") f[1] <- 4
  if (ds$mod == "two") f[sample.int(length(f), 2)] <- 4
  if (ds$mod == "mixed") f[stats::runif(length(f)) < 0.3] <- sqrt(0.2 / 0.01)
  Bn <- sim$B
  Bn[sim$causal, ] <- Bn[sim$causal, , drop = FALSE] * f
  sim$Y <- sim$Y + sim$X %*% (Bn - sim$B)
  sim$B <- Bn
  sim$scale <- stats::setNames(f^2 * ds$s2, sim$causal)
  sim
}

n_obs <- 500
fixed_prior <- function(g) {
  s0 <- g / (n_obs - 1)
  if (has_grid) mvbash_priors(s2_grid = s0) else mvbash_priors(s2 = c(1e6, 1e6 * s0))
}
methods <- list(
  "IG(1,0.1)" = function() mvbash_priors(),
  "IG(2,0.1)" = function() mvbash_priors(s2 = c(2, 0.1)),
  "g=5" = function() fixed_prior(5), "g=10" = function() fixed_prior(10),
  "g=25" = function() fixed_prior(25), "g=50" = function() fixed_prior(50),
  "g=100" = function() fixed_prior(100))
if (has_grid) {
  methods[["grid"]] <- function() mvbash_priors(s2_grid = "auto")
  methods[["grid g>=5"]] <- function() mvbash_priors(s2_grid = "auto", s2_grid_min = 5)
  methods[["grid g>=10"]] <- function() mvbash_priors(s2_grid = "auto", s2_grid_min = 10)
}
if (nzchar(Sys.getenv("S2_METHODS"))) methods <- methods[strsplit(Sys.getenv("S2_METHODS"), ",")[[1]]]

auc <- function(score, truth) {
  r <- rank(score)
  n1 <- sum(truth)
  n0 <- length(truth) - n1
  (sum(r[truth]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

one <- function(ds, rep) {
  sim <- make_data(ds, rep)
  pn <- colnames(sim$X)
  is_c <- pn %in% sim$causal
  code_of <- function(lbl) vapply(strsplit(lbl, "+", fixed = TRUE),
                                  function(tr) sum(2^(match(tr, colnames(sim$Y)) - 1)), numeric(1))
  truth <- code_of(vapply(sim$subsets[sim$causal], paste, character(1), collapse = "+"))
  rows <- list()
  sel_ref <- NULL
  for (m in names(methods)) {
    set.seed(17 + rep)
    fit <- mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = 3000, burnin = 1000,
                  priors = methods[[m]](), keep_data = FALSE)
    sel <- selected(fit, 0.05)
    if (is.null(sel_ref)) sel_ref <- sel
    pp <- pip(fit)
    bs <- best_subset(fit, predictors = sim$causal)
    rows[[m]] <- data.frame(
      design = ds$name, rep = rep, method = m, snp = sim$causal, scale = sim$scale,
      sel_ref = sim$causal %in% sel_ref, sel_own = sim$causal %in% sel,
      exact = code_of(bs$best_subset) == truth, pip = pp[sim$causal],
      auc = auc(pp, is_c), power = mean(sim$causal %in% sel),
      fdp = if (length(sel)) mean(!sel %in% sim$causal) else 0,
      n_fp = sum(!sel %in% sim$causal), max_null = max(pp[!is_c]),
      size = mean(apply(fit$draws$B != 0, 3, sum)), true_size = sum(sim$B != 0),
      s2 = mean(fit$draws$s2), secs = fit$settings$runtime)
  }
  do.call(rbind, rows)
}

RNGkind("L'Ecuyer-CMRG")
jobs <- expand.grid(d = seq_along(designs), rep = seq_len(reps))
t0 <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(jobs)), function(k) try(one(designs[[jobs$d[k]]], jobs$rep[k])),
                          mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) {
  message(sum(bad), " failed; first error:")
  print(res[bad][[1]])
}
d <- do.call(rbind, res[!bad])
d$design <- factor(d$design, vapply(designs, `[[`, character(1), "name"))
d$method <- factor(d$method, names(methods))
saveRDS(d, out)
message("done in ", round(as.numeric(Sys.time() - t0, units = "mins"), 1), " min")
