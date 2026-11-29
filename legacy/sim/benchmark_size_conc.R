# Tuning the Dirichlet concentration of the "size" pattern prior
# (mvbash_priors(pattern = "size", size_conc = c)).
#
# Reuses the datasets and fit seeds of
#   benchmark_patterns.R       (240 datasets, true sizes uniform on 1..q)
#   benchmark_patterns_skew.R  (240 datasets: homogeneous, mostly-one, mostly-all)
# so each value of c can be compared, paired, with the stored "paper" fits.
# c = 1 reruns the stored "size" fits, which checks reproducibility.
# Smaller c lets the size weights w concentrate faster on the sizes the
# included SNPs actually have; larger c pulls w towards uniform.
#
# Run from the repository root:  Rscript legacy/sim/benchmark_size_conc.R [cores]

args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else 21L
concs <- c(0.1, 0.25, 0.5, 1, 2)
suppressMessages(devtools::load_all(".", quiet = TRUE))
ref <- readRDS("legacy/sim/diagnose_subsets.rds")
uni_old <- readRDS("legacy/sim/benchmark_patterns.rds")$scores
skew_old <- readRDS("legacy/sim/benchmark_patterns_skew.rds")

# --- designs (copied from the two benchmark scripts) -------------------------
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

code_of <- function(lbl, tn) {
  vapply(strsplit(lbl, "+", fixed = TRUE), function(tr) sum(2^(match(tr, tn) - 1)), numeric(1))
}
fit_size <- function(sim, conc, seed) {
  set.seed(seed)
  mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = 3000, burnin = 1000,
         priors = mvbash_priors(pattern = "size", size_conc = conc))
}

# --- jobs --------------------------------------------------------------------
uni_job <- function(k, conc) {
  x <- ref[[k]]
  sim <- uni_data(uni_settings[[x$id]], x$rep)
  ci <- which(x$causal)
  fit <- fit_size(sim, conc, 31 + k)
  bs <- best_subset(fit, predictors = x$snps[ci])
  data.frame(family = "uniform", setting = x$setting, rep = x$rep, snp = x$snps[ci], conc = conc,
             truth = x$truth[ci], sel = x$sel05[ci],
             exact = code_of(bs$best_subset, colnames(sim$Y)) == x$truth[ci], prob = bs$prob,
             w = paste(sprintf("%.3f", colMeans(fit$draws$size_prob)), collapse = " "))
}
skew_job <- function(s, rep, conc) {
  st <- skew_settings[[s]]
  sim <- skew_data(st, rep)
  truth <- code_of(vapply(sim$subsets[sim$causal], paste, character(1), collapse = "+"), colnames(sim$Y))
  old <- skew_old[skew_old$setting == st$name & skew_old$rep == rep & skew_old$model == "paper", ]
  fit <- fit_size(sim, conc, 7 + rep)
  bs <- best_subset(fit, predictors = sim$causal)
  data.frame(family = "skewed", setting = st$name, rep = rep, snp = sim$causal, conc = conc,
             truth = truth, sel = old$sel[match(sim$causal, old$snp)],
             exact = code_of(bs$best_subset, colnames(sim$Y)) == truth, prob = bs$prob,
             w = paste(sprintf("%.3f", colMeans(fit$draws$size_prob)), collapse = " "))
}

jobs <- rbind(
  expand.grid(family = "uniform", k = seq_along(ref), s = NA, rep = NA, conc = concs,
              stringsAsFactors = FALSE),
  expand.grid(family = "skewed", k = NA, s = seq_along(skew_settings), rep = 1:40, conc = concs,
              stringsAsFactors = FALSE))
RNGkind("L'Ecuyer-CMRG")
t0 <- Sys.time()
res <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
  j <- jobs[i, ]
  try(if (j$family == "uniform") uni_job(j$k, j$conc) else skew_job(j$s, j$rep, j$conc))
}, mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) {
  message(sum(bad), " failed; first error:")
  print(res[bad][[1]])
}
d <- do.call(rbind, res[!bad])
saveRDS(d, "legacy/sim/benchmark_size_conc.rds")
message("done in ", round(as.numeric(Sys.time() - t0, units = "mins"), 1), " min")

# --- summary -----------------------------------------------------------------
# Paper fits: uniform family from benchmark_patterns.rds, skewed from the skew run.
paper_uni <- uni_old[uni_old$model == "paper" & uni_old$method == "map",
                     c("setting", "rep", "snp", "exact")]
paper_skew <- skew_old[skew_old$model == "paper", c("setting", "rep", "snp", "exact")]
paper <- rbind(paper_uni, paper_skew)
names(paper)[4] <- "exact_paper"
d <- merge(d, paper, by = c("setting", "rep", "snp"))
old_size <- rbind(uni_old[uni_old$model == "size" & uni_old$method == "map", c("setting", "rep", "snp", "exact")],
                  skew_old[skew_old$model == "size", c("setting", "rep", "snp", "exact")])
names(old_size)[4] <- "exact_size_old"
d <- merge(d, old_size, by = c("setting", "rep", "snp"))
s <- d[d$sel, ]

cat("# Size prior concentration\n\n")
c1 <- s[s$conc == 1, ]
cat("Reproducibility: c = 1 matches the stored size fits for", sprintf("%.1f%%", 100 * mean(c1$exact == c1$exact_size_old)),
    "of selected SNPs.\n")
md <- function(m, title) {
  cat("\n### ", title, "\n\n", sep = "")
  m <- as.matrix(m)
  cat("| |", paste(colnames(m), collapse = " | "), "|\n")
  cat("|---|", paste(rep("---", ncol(m)), collapse = "|"), "|\n")
  for (i in seq_len(nrow(m))) cat("|", rownames(m)[i], "|", paste(formatC(m[i, ], format = "f", digits = 3), collapse = " | "), "|\n")
}
lev <- c(unique(as.character(uni_old$setting)), vapply(skew_settings, `[[`, character(1), "name"))
s$setting <- factor(s$setting, lev)
ex <- sapply(concs, function(c) tapply(s$exact[s$conc == c], s$setting[s$conc == c], mean))
colnames(ex) <- paste0("c=", concs)
pp <- tapply(s$exact_paper[s$conc == 1], s$setting[s$conc == 1], mean)
md(cbind(paper = pp, ex), "Exact recovery, MAP, selected causal SNPs")
cat("\n### Paired difference vs paper (mean, SE)\n\n")
cat("| c | uniform sizes | skewed sizes | all | worst setting |\n|---|---|---|---|---|\n")
for (c in concs) {
  z <- s[s$conc == c, ]
  f <- function(v) sprintf("%+.3f (%.3f)", mean(v), sd(v) / sqrt(length(v)))
  dd <- z$exact - z$exact_paper
  by <- tapply(dd, z$setting, mean)
  cat(sprintf("| %g | %s | %s | %s | %+.3f (%s) |\n", c, f(dd[z$family == "uniform"]), f(dd[z$family == "skewed"]),
              f(dd), min(by, na.rm = TRUE), names(which.min(by))))
}
cat("\n### Calibration (selected causal SNPs): mean reported probability / observed exact recovery\n\n")
for (c in concs) {
  z <- s[s$conc == c, ]
  cat(sprintf("c = %-4g uniform %.3f / %.3f   skewed %.3f / %.3f\n", c,
              mean(z$prob[z$family == "uniform"]), mean(z$exact[z$family == "uniform"]),
              mean(z$prob[z$family == "skewed"]), mean(z$exact[z$family == "skewed"])))
}
cat("\n### Fitted size distribution (mean over datasets), selected settings\n\n")
for (nm in c("q4, s2=0.05, 5/5", "q6, homogeneous", "q4, mostly-one", "q6, mostly-all")) {
  for (c in concs) {
    z <- d[d$setting == nm & d$conc == c & !duplicated(d[c("setting", "rep", "conc")]), ]
    if (!nrow(z)) next
    v <- colMeans(do.call(rbind, lapply(strsplit(z$w, " "), as.numeric)))
    cat(sprintf("%-20s c = %-4g %s\n", nm, c, paste(sprintf("%.2f", v), collapse = " ")))
  }
}
