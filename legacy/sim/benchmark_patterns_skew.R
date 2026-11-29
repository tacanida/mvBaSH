# Robustness of the pattern priors when the true subset sizes are not uniform.
#
# benchmark_patterns.R draws true sizes uniformly on 1..q, which is also the
# prior mean of the "size" model's Dirichlet(1) weights. Here the sizes are
# skewed instead:
#   homogeneous  every causal SNP acts on all q traits (the paper's scenarios I/II)
#   mostly-one   P(size = 1) = 0.6, the rest spread over 2..q
#   mostly-all   P(size = q) = 0.6, the rest spread over 1..q-1
# The settings are q = 4 and 6, s2 = 0.05, 5 causal SNPs in 5 groups, and 40
# datasets each. Each dataset gets one fit per model (3000 iterations, 1000
# burn-in, same seed). Scored on the causal SNPs selected at BFDR 5% by the
# paper model's fit (a common set), and on all causal SNPs.
#
# Run from the repository root:  Rscript legacy/sim/benchmark_patterns_skew.R [reps] [cores]

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 40L
cores <- if (length(args) >= 2) as.integer(args[2]) else 20L
suppressMessages(devtools::load_all(".", quiet = TRUE))

sizes_for <- function(kind, q) {
  switch(kind,
    homogeneous = q,
    `mostly-one` = c(rep(1, 6 * (q - 1)), rep(2:q, each = 4)),  # P(1) = 0.6
    `mostly-all` = c(rep(q, 6 * (q - 1)), rep(1:(q - 1), each = 4)))  # P(q) = 0.6
}
settings <- list()
id <- 10
for (q in c(4, 6)) for (kind in c("homogeneous", "mostly-one", "mostly-all")) {
  id <- id + 1
  settings[[length(settings) + 1]] <- list(id = id, q = q, kind = kind,
                                           name = sprintf("q%d, %s", q, kind))
}

one <- function(st, rep) {
  set.seed(1000 * st$id + rep)
  q <- st$q
  sim <- simulate_mvbash(n = 500, p = 100, q = q, n_causal = 5, causal_groups = 5,
                         heterogeneous = TRUE, subset_sizes = sizes_for(st$kind, q),
                         s2 = 0.05, sigma2_Y = 8)
  truth <- vapply(sim$subsets[sim$causal], function(tr) sum(2^(match(tr, colnames(sim$Y)) - 1)), numeric(1))
  code_of <- function(lbl) vapply(strsplit(lbl, "+", fixed = TRUE),
                                  function(tr) sum(2^(match(tr, colnames(sim$Y)) - 1)), numeric(1))
  jac <- function(a, b) {
    A <- bitwAnd(a, 2^(0:(q - 1))) > 0
    B <- bitwAnd(b, 2^(0:(q - 1))) > 0
    sum(A & B) / sum(A | B)
  }
  rows <- list()
  sel_paper <- NULL
  for (model in c("paper", "independent", "size")) {
    set.seed(7 + rep)
    fit <- mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = 3000, burnin = 1000,
                  priors = mvbash_priors(pattern = model))
    if (model == "paper") sel_paper <- selected(fit, 0.05)
    bs <- best_subset(fit, predictors = sim$causal)
    code <- code_of(bs$best_subset)
    rows[[model]] <- data.frame(setting = st$name, rep = rep, model = model, snp = sim$causal,
                                true_size = lengths(sim$subsets[sim$causal]),
                                sel = sim$causal %in% sel_paper, exact = code == truth,
                                jaccard = mapply(jac, code, truth), prob = bs$prob, est_size = bs$size,
                                power = mean(sim$causal %in% selected(fit, 0.05)),
                                size_w = paste(sprintf("%.3f", colMeans(fit$draws$size_prob)), collapse = " "))
  }
  do.call(rbind, rows)
}

RNGkind("L'Ecuyer-CMRG")
jobs <- expand.grid(s = seq_along(settings), rep = seq_len(reps))
t0 <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(jobs)), function(k) try(one(settings[[jobs$s[k]]], jobs$rep[k])),
                          mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) print(res[bad][[1]])
d <- do.call(rbind, res[!bad])
saveRDS(d, "legacy/sim/benchmark_patterns_skew.rds")
message("done in ", round(as.numeric(Sys.time() - t0, units = "mins"), 1), " min")

md <- function(m, title) {
  cat("\n### ", title, "\n\n", sep = "")
  m <- as.matrix(m)
  cat("| |", paste(colnames(m), collapse = " | "), "|\n")
  cat("|---|", paste(rep("---", ncol(m)), collapse = "|"), "|\n")
  for (i in seq_len(nrow(m))) cat("|", rownames(m)[i], "|", paste(formatC(m[i, ], format = "f", digits = 3), collapse = " | "), "|\n")
}
models <- c("paper", "independent", "size")
lev <- vapply(settings, `[[`, character(1), "name")
d$setting <- factor(d$setting, lev)
tab <- function(dd, v) sapply(models, function(m) tapply(dd[[v]][dd$model == m], dd$setting[dd$model == m], mean))
s <- d[d$sel, ]
cat("# Pattern priors with skewed true subset sizes\n")
md(tab(s, "exact"), "Exact recovery, MAP, causal SNPs selected at BFDR 5% (paper fit)")
md(tab(d, "exact"), "Exact recovery, MAP, all causal SNPs")
md(tab(s, "jaccard"), "Mean Jaccard, selected causal SNPs")
cal <- sapply(models, function(m) c(reported = mean(s$prob[s$model == m]), observed = mean(s$exact[s$model == m])))
md(t(cal), "Calibration, selected causal SNPs (pooled)")
pw <- d[!duplicated(d[c("setting", "rep", "model")]), ]
md(tab(pw, "power"), "Power at BFDR 5% (own PIPs)")
w <- reshape(s[c("setting", "rep", "snp", "model", "exact")], idvar = c("setting", "rep", "snp"),
             timevar = "model", direction = "wide")
cat("\nPaired difference in exact recovery vs paper, selected SNPs (mean, SE):\n")
for (m in c("independent", "size")) {
  df <- w[[paste0("exact.", m)]] - w$exact.paper
  cat(sprintf("  %-12s pooled %+.3f (%.3f); by setting: %s\n", m, mean(df), sd(df) / sqrt(length(df)),
              paste(sprintf("%+.3f", tapply(df, w$setting, mean)), collapse = " ")))
}
cat("\nFitted size distribution (mean over datasets):\n")
for (m in c("paper", "size")) {
  z <- pw[pw$model == m, ]
  for (nm in lev) {
    v <- colMeans(do.call(rbind, lapply(strsplit(z$size_w[z$setting == nm], " "), as.numeric)))
    cat(sprintf("  %-6s %-18s %s\n", m, nm, paste(sprintf("%.2f", v), collapse = " ")))
  }
}
