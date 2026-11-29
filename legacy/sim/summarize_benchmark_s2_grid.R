# Tables for benchmark_s2_grid.R. Usage:
#   Rscript legacy/sim/summarize_benchmark_s2_grid.R [rds] > legacy/sim/benchmark_s2_grid_tables.md
args <- commandArgs(trailingOnly = TRUE)
f <- if (length(args)) args[1] else "legacy/sim/benchmark_s2_grid.rds"
d <- readRDS(f)
methods <- levels(d$method)
# One row per fit for the dataset-level metrics.
fits <- d[!duplicated(d[c("design", "rep", "method")]), ]

md <- function(m, title, digits = 3) {
  cat("\n### ", title, "\n\n", sep = "")
  m <- as.matrix(m)
  cat("| |", paste(colnames(m), collapse = " | "), "|\n")
  cat("|---|", paste(rep("---", ncol(m)), collapse = "|"), "|\n")
  for (i in seq_len(nrow(m))) {
    cat("|", rownames(m)[i], "|", paste(formatC(m[i, ], format = "f", digits = digits), collapse = " | "), "|\n")
  }
}
tab <- function(dd, v) {
  out <- sapply(methods, function(m) tapply(dd[[v]][dd$method == m], dd$design[dd$method == m], mean))
  rbind(out, pooled = colMeans(out))
}

cat("# s2 benchmark: learned vs fixed vs scale grid\n\n")
cat("Datasets per design:", length(unique(fits$rep)), "\n")
md(tab(fits, "auc"), "SNP AUC")
md(tab(fits, "power"), "Power at BFDR 5%")
md(tab(fits, "fdp"), "Empirical FDP at BFDR 5%")
md(tab(fits, "n_fp"), "False positives per dataset at BFDR 5%", 2)
md(tab(fits, "max_null"), "Largest non-causal PIP")
fits$size_ratio <- fits$size / fits$true_size
md(tab(fits, "size_ratio"), "Posterior model size / true number of nonzero cells", 2)
md(tab(d[d$sel_ref, ], "exact"), "Exact subset recovery (MAP), causal SNPs selected by IG(1,0.1)")
md(tab(d, "exact"), "Exact subset recovery (MAP), all causal SNPs")
md(tab(d, "pip"), "Mean PIP of causal SNPs")
md(tab(fits, "secs"), "Run time per fit (s)", 1)

# Strong vs weak causal SNPs (heavy-tailed designs): PIP by true scale.
het <- d[d$design %in% c("one-strong", "mixed", "ld-cluster", "q6-mixed"), ]
het$kind <- ifelse(het$scale >= 0.1, "strong", "weak")
cat("\n### Mean PIP of causal SNPs by true effect scale (heavy-tailed designs)\n\n")
cat("| |", paste(methods, collapse = " | "), "|\n|---|", paste(rep("---", length(methods)), collapse = "|"), "|\n")
for (k in c("strong", "weak")) {
  v <- sapply(methods, function(m) mean(het$pip[het$method == m & het$kind == k]))
  cat("|", k, "|", paste(formatC(v, format = "f", digits = 3), collapse = " | "), "|\n")
}

# Paired differences against the current default, pooled over designs.
ref <- methods[1]
cat("\n### Paired difference vs ", ref, " (mean and SE over datasets)\n\n", sep = "")
cat("| method | AUC | power | false positives | exact (selected) |\n|---|---|---|---|---|\n")
key <- function(x) paste(x$design, x$rep)
for (m in methods[-1]) {
  a <- fits[fits$method == m, ]
  b <- fits[fits$method == ref, ][match(key(a), key(fits[fits$method == ref, ])), ]
  s <- d[d$method == m & d$sel_ref, ]
  t0 <- d[d$method == ref & d$sel_ref, ]
  t0 <- t0[match(paste(key(s), s$snp), paste(key(t0), t0$snp)), ]
  f1 <- function(x) sprintf("%+.3f (%.3f)", mean(x), sd(x) / sqrt(length(x)))
  cat("|", m, "|", f1(a$auc - b$auc), "|", f1(a$power - b$power), "|", f1(a$n_fp - b$n_fp), "|",
      f1(s$exact - t0$exact), "|\n")
}
