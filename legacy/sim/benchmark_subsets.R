# Benchmark of best-subset rules for mvBaSH.
#
# For each simulated dataset (heterogeneous designs of Canida et al. 2025,
# section 5.1, with true subset sizes drawn uniformly from 1..q) we fit
# mvbash() once and choose a trait subset for every true causal SNP with each
# rule below. We then score exact recovery, Jaccard similarity and Hamming
# distance against the true subset.
#
#   user_script        refs/helper_funs.R, unmodified: find_permutation_set() +
#                      find_sets(), P = 200. Reference = subset PIPs of randomly
#                      drawn SNP rows; subset PIP conditional on model size.
#   perm_rows_cond     best_subset(method = "permutation", reference = "rows",
#                      type = "conditional"): the package's re-implementation
#                      of the user script (must agree with it).
#   alg1_cells         best_subset(method = "permutation", reference = "cells",
#                      type = "all"): Algorithm 1 as written in the manuscript.
#   perm_rows_eq12     reference = "rows", type = "all".
#   perm_cells_cond    reference = "cells", type = "conditional".
#   map                best_subset(method = "map") (package default).
#   bayes_factor       best_subset(method = "bayes_factor").
#   median             best_subset(method = "median") (conditional on inclusion).
#   median_uncond      traits with unconditional trait PIP >= 0.5 (support of
#                      the paper's posterior median estimator).
#
# Run from the repository root:  Rscript legacy/sim/benchmark_subsets.R [reps] [cores]

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 24L
cores <- if (length(args) >= 2) as.integer(args[2]) else 12L
suppressMessages(devtools::load_all(".", quiet = TRUE))
user <- new.env()
sys.source(Sys.getenv("MVBASH_HELPER_FUNS", "../refs/helper_funs.R"), envir = user)

run_rep <- function(rep, setting) {
  set.seed(1000 * setting$id + rep)
  q <- setting$q
  sim <- simulate_mvbash(n = 500, p = 100, q = q, n_causal = setting$n_causal,
                         causal_groups = setting$causal_groups, heterogeneous = TRUE,
                         subset_sizes = seq_len(q), s2 = setting$s2, sigma2_Y = 8)
  fit <- mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = 3000, burnin = 1000)
  tn <- fit$trait_names
  p <- length(fit$predictor_names)
  J <- match(sim$causal, fit$predictor_names)
  N <- mvbash:::cells_matrix(fit)
  S <- nrow(N)
  P <- 200
  picks <- list()
  beta <- fit$draws$B
  dimnames(beta) <- NULL
  t0 <- proc.time()[["elapsed"]]
  permset <- user$find_permutation_set(beta, sim$X, sim$Y, P)
  picks$user_script <- lapply(J, function(j) {
    r <- user$find_sets(beta, permset, sim$X, sim$Y, j)
    tn[r[1, seq_len(q)][r[1, seq_len(q)] > 0]]
  })
  time_user <- proc.time()[["elapsed"]] - t0
  bs <- function(...) {
    t0 <- proc.time()[["elapsed"]]
    out <- best_subset(fit, predictors = sim$causal, R = P, ...)
    structure(strsplit(out$best_subset, "+", fixed = TRUE), time = proc.time()[["elapsed"]] - t0)
  }
  picks$perm_rows_cond <- bs(method = "permutation", reference = "rows", type = "conditional")
  picks$alg1_cells <- bs(method = "permutation", reference = "cells", type = "all")
  time_alg1 <- attr(picks$alg1_cells, "time")
  picks$perm_rows_eq12 <- bs(method = "permutation", reference = "rows", type = "all")
  picks$perm_cells_cond <- bs(method = "permutation", reference = "cells", type = "conditional")
  picks$map <- bs(method = "map")
  time_map <- attr(picks$map, "time")
  picks$bayes_factor <- bs(method = "bayes_factor")
  picks$median <- bs(method = "median")
  tp <- trait_pip(fit)[J, , drop = FALSE]
  picks$median_uncond <- lapply(seq_len(nrow(tp)), function(i) {
    s <- tn[tp[i, ] >= 0.5]
    if (length(s)) s else tn[which.max(tp[i, ])]
  })

  truth <- sim$subsets[sim$causal]
  score <- do.call(rbind, lapply(names(picks), function(m) {
    est <- picks[[m]]
    data.frame(setting = setting$name, rep = rep, method = m, snp = sim$causal,
               pip = unname(pip(fit)[J]), true_size = lengths(truth),
               exact = mapply(function(a, b) setequal(a, b), est, truth),
               jaccard = mapply(function(a, b) length(intersect(a, b)) / length(union(a, b)), est, truth),
               hamming = mapply(function(a, b) length(setdiff(union(a, b), intersect(a, b))), est, truth),
               est_size = lengths(est), est = vapply(est, paste, character(1), collapse = "+"),
               stringsAsFactors = FALSE)
  }))
  attr(score, "time") <- c(user_script = time_user, alg1_cells = time_alg1, map = time_map)
  score
}

settings <- list(
  list(id = 1, name = "q4, s2=0.015, 5 causal / 5 groups", q = 4, s2 = 0.015, n_causal = 5, causal_groups = 5),
  list(id = 2, name = "q4, s2=0.05, 5 causal / 5 groups", q = 4, s2 = 0.05, n_causal = 5, causal_groups = 5),
  list(id = 3, name = "q4, s2=0.05, 10 causal / 3 groups", q = 4, s2 = 0.05, n_causal = 10, causal_groups = 3),
  list(id = 4, name = "q6, s2=0.05, 5 causal / 5 groups", q = 6, s2 = 0.05, n_causal = 5, causal_groups = 5))

RNGkind("L'Ecuyer-CMRG")
all <- list()
times <- list()
for (st in settings) {
  t0 <- Sys.time()
  res <- parallel::mclapply(seq_len(reps), run_rep, setting = st, mc.cores = cores)
  bad <- vapply(res, inherits, logical(1), "try-error")
  if (any(bad)) print(res[bad][[1]])
  res <- res[!bad]
  times[[st$name]] <- colMeans(do.call(rbind, lapply(res, attr, "time")))
  all[[st$name]] <- do.call(rbind, res)
  message(st$name, ": ", round(as.numeric(Sys.time() - t0, units = "mins"), 1), " min")
}
scores <- do.call(rbind, all)
saveRDS(list(scores = scores, times = times), "legacy/sim/benchmark_subsets.rds")

methods <- c("user_script", "perm_rows_cond", "alg1_cells", "perm_rows_eq12", "perm_cells_cond",
             "map", "bayes_factor", "median", "median_uncond")
summ <- function(d) {
  t(vapply(methods, function(m) {
    x <- d[d$method == m, ]
    c(exact = mean(x$exact), jaccard = mean(x$jaccard), hamming = mean(x$hamming),
      est_size = mean(x$est_size))
  }, numeric(4)))
}
for (nm in names(all)) {
  cat("\n==", nm, "(", length(unique(all[[nm]]$rep)), "reps,", nrow(all[[nm]]) / length(methods), "causal SNPs )\n")
  print(round(summ(all[[nm]]), 3))
  cat("true mean subset size:", round(mean(all[[nm]]$true_size[all[[nm]]$method == "map"]), 2), "\n")
}
cat("\n== By true subset size (all settings pooled), exact recovery\n")
print(round(sapply(methods, function(m) tapply(scores$exact[scores$method == m],
                                                 scores$true_size[scores$method == m], mean)), 3))
cat("\n== Causal SNPs with PIP >= 0.9 only, exact recovery\n")
hi <- scores[scores$pip >= 0.9, ]
print(round(sapply(methods, function(m) mean(hi$exact[hi$method == m])), 3))
cat("\n== Agreement of perm_rows_cond with user_script (same rule, independent random reference)\n")
u <- scores[scores$method == "user_script", ]
v <- scores[scores$method == "perm_rows_cond", ]
cat("identical choice:", round(mean(u$est == v$est), 3), "\n")
cat("\nMean seconds per dataset:\n")
print(round(do.call(rbind, times), 2))
