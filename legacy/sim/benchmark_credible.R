# Benchmark of credible response subsets (credible_subset()): how often the
# core and possible traits bracket the true traits of a causal SNP, how
# informative they are, and which traits stay undecided.
#
# Designs:
#   A. The five pattern designs of benchmark_size_trait.R (skewed, dominant,
#      equal, sizes, sizes_skewed) x q in {4, 6} x n_causal in {5, 15},
#      s2 = 0.05 (same data generator and seeds).
#   B. The paper's heterogeneous Scenarios III (5 causal SNPs in 5 groups) and
#      IV (10 in 3 groups) x q in {4, 6} x s2 in {0.015, 0.05}; patterns have
#      sizes uniform on 1..q-1.
# n = 500, p = 100, 30 datasets per setting.
#
# Models (3000 iterations, 1000 burn-in, default pattern_update): the default
# "size" pattern prior and "size_trait".
#
# For every causal SNP (whatever its PIP), method in {pattern, marginal} and
# level in {0.8, 0.9, 0.95}: core, possible traits, whether the true pattern
# is in the credible set, and whether core <= truth <= possible ("bracket").
# Method "bfdr" (added later) pools its error budget over the SNPs passed, so
# it is run as in practice, on the SNPs selected at BFDR 5%, false positives
# included (their cells all count as false calls); `causal` marks the rows.
# For every causal SNP x trait at level 0.95: true status, signal strength
# |b_jk| sqrt(x_j'x_j / Sigma_kk) (marginal z ignoring LD) and the call
# (core / undecided / excluded).
#
# Run from the repository root:  Rscript legacy/sim/benchmark_credible.R [cores]

args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else 22L
suppressMessages(devtools::load_all(".", quiet = TRUE))

rates_for <- function(design, q) {
  switch(design,
    skewed = if (q == 4) c(0.9, 0.6, 0.3, 0.1) else c(0.9, 0.7, 0.5, 0.3, 0.15, 0.05),
    dominant = c(0.95, rep(0.1, q - 1)),
    equal = rep(0.5, q),
    sizes = rep(0.5, q),
    sizes_skewed = rates_for("skewed", q))
}

settings <- list()
for (design in c("skewed", "dominant", "equal", "sizes", "sizes_skewed")) for (q in c(4, 6)) {
  for (nc in c(5, 15)) {
    settings[[length(settings) + 1]] <- list(id = length(settings) + 1, family = "A",
                                             design = design, q = q, n_causal = nc, s2 = 0.05)
  }
}
for (sc in c("III", "IV")) for (q in c(4, 6)) for (s2 in c(0.015, 0.05)) {
  settings[[length(settings) + 1]] <- list(id = length(settings) + 1, family = "B",
                                           design = paste0("scen", sc), scenario = sc, q = q,
                                           n_causal = if (sc == "III") 5 else 10, s2 = s2)
}
n_rep <- as.integer(Sys.getenv("BENCH_REPS", "30"))
jobs <- expand.grid(rep = seq_len(n_rep), id = seq_along(settings))

models <- list(size = mvbash_priors(pattern = "size"),
               size_trait = mvbash_priors(pattern = "size_trait"))
levels <- c(0.8, 0.9, 0.95)

draw_pattern <- function(design, q, rates) {
  if (design == "sizes") {
    z <- rep(0, q)
    z[sample.int(q, sample.int(q, 1))] <- 1
    return(z)
  }
  if (design == "sizes_skewed") {
    k <- sample.int(q, 1)
    repeat {
      z <- stats::rbinom(q, 1, rates)
      if (sum(z) == k) return(z)
    }
  }
  repeat {
    z <- stats::rbinom(q, 1, rates)
    if (any(z == 1)) return(z)
  }
}

make_data <- function(st, rep) {
  if (st$family == "A") {
    # Same seeds as benchmark_size_trait.R (its setting ids are the first 20 here).
    set.seed(7000 + 100 * st$id + rep)
    q <- st$q
    sim <- simulate_mvbash(n = 500, p = 100, q = q, n_causal = st$n_causal, causal_groups = 5,
                           heterogeneous = FALSE, s2 = 0.05, sigma2_Y = 8)
    rates <- rates_for(st$design, q)
    Bn <- sim$B
    for (nm in sim$causal) Bn[nm, ] <- sim$B[nm, ] * draw_pattern(st$design, q, rates)
    sim$Y <- sim$Y + sim$X %*% (Bn - sim$B)
    sim$B <- Bn
    return(sim)
  }
  set.seed(9000 + 100 * st$id + rep)
  simulate_mvbash(scenario = st$scenario, q = st$q, s2 = st$s2)
}

one <- function(k) {
  st <- settings[[jobs$id[k]]]
  rp <- jobs$rep[k]
  sim <- make_data(st, rp)
  q <- st$q
  tn <- colnames(sim$Y)
  csnp <- sim$causal
  xc_all <- scale(sim$X, scale = FALSE)
  zsig_all <- abs(sim$B) * outer(sqrt(colSums(xc_all^2)), 1 / sqrt(diag(sim$Sigma)))
  snp_rows <- list()
  cell_rows <- list()
  for (model in names(models)) {
    set.seed(41 + k)
    fit <- mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = 3000, burnin = 1000,
                  priors = models[[model]])
    pp <- pip(fit)
    sel <- selected(fit, 0.05)
    bs <- best_subset(fit, predictors = csnp, method = "map")
    map_code <- vapply(strsplit(bs$best_subset, "+", fixed = TRUE),
                       function(x) paste(as.integer(tn %in% x), collapse = ""), character(1))
    true_code <- apply((sim$B[csnp, , drop = FALSE] != 0) * 1L, 1, paste, collapse = "")
    for (method in c("pattern", "marginal", "bfdr")) for (lev in levels) {
      preds <- if (method == "bfdr") sel else csnp
      if (!length(preds)) next
      truth <- sim$B[preds, , drop = FALSE] != 0
      zsig <- zsig_all[preds, , drop = FALSE]
      on_causal <- preds %in% csnp
      cs <- credible_subset(fit, level = lev, predictors = preds, method = method)
      core <- attr(cs, "core")
      poss <- attr(cs, "possible")
      in_set <- if (method == "pattern") {
        vapply(seq_along(csnp), function(i) {
          s <- names(attr(cs, "sets")[[i]])
          if (is.null(s)) return(TRUE)
          any(vapply(strsplit(s, "+", fixed = TRUE), function(x) all((tn %in% x) == truth[i, ]),
                     logical(1)))
        }, logical(1))
      } else NA
      snp_rows[[length(snp_rows) + 1]] <- data.frame(
        setting = st$id, family = st$family, design = st$design, q = q, n_causal = st$n_causal,
        s2 = st$s2, rep = rp, model = model, method = method, level = lev, snp = preds,
        causal = on_causal, pip = unname(pp[preds]), selected = preds %in% sel,
        n_true = rowSums(truth),
        n_core = rowSums(core), n_possible = rowSums(poss),
        core_false = rowSums(core & !truth), missed = rowSums(truth & !poss),
        bracket = rowSums(core & !truth) == 0 & rowSums(truth & !poss) == 0,
        exact = rowSums(core != poss) == 0 & rowSums(core != truth) == 0,
        in_set = in_set, n_patterns = if (method == "pattern") cs$n_patterns else NA,
        mass = if (method == "pattern") cs$mass else NA,
        map_exact = if (method == "bfdr") NA else map_code == true_code,
        map_prob = if (method == "bfdr") NA else bs$prob,
        stringsAsFactors = FALSE)
      if (lev == 0.95) {
        tp <- attr(cs, "trait_prob")
        cell_rows[[length(cell_rows) + 1]] <- data.frame(
          setting = st$id, family = st$family, design = st$design, q = q, rep = rp,
          model = model, method = method, snp = rep(preds, q), causal = rep(on_causal, q),
          selected = rep(preds %in% sel, q),
          trait = rep(seq_len(q), each = length(preds)), truth = as.vector(truth),
          z = as.vector(zsig), trait_prob = as.vector(tp),
          cell_prob = as.vector(attr(cs, "cell_prob")),
          call = ifelse(as.vector(core), "core", ifelse(as.vector(poss), "undecided", "excluded")),
          stringsAsFactors = FALSE)
      }
    }
  }
  list(snps = do.call(rbind, snp_rows), cells = do.call(rbind, cell_rows))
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
out <- list(snps = do.call(rbind, lapply(res[!bad], `[[`, "snps")),
            cells = do.call(rbind, lapply(res[!bad], `[[`, "cells")),
            settings = settings)
saveRDS(out, Sys.getenv("BENCH_OUT", "legacy/sim/benchmark_credible.rds"))
message("done in ", round(as.numeric(Sys.time() - t0, units = "mins"), 1), " min")
