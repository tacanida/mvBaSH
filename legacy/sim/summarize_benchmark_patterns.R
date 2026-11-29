# Tables for benchmark_patterns.R.
# Run from the repository root:  Rscript legacy/sim/summarize_benchmark_patterns.R

x <- readRDS("legacy/sim/benchmark_patterns.rds")
d <- x$scores
ref <- readRDS("legacy/sim/diagnose_subsets_scores.rds")  # from summarize_diagnose_subsets.R
models <- c("paper", "independent", "size", "size_freq")
md <- function(m, title, digits = 3) {
  cat("\n### ", title, "\n\n", sep = "")
  m <- as.matrix(m)
  cat("| |", paste(colnames(m), collapse = " | "), "|\n")
  cat("|---|", paste(rep("---", ncol(m)), collapse = "|"), "|\n")
  for (i in seq_len(nrow(m))) {
    cat("|", rownames(m)[i], "|", paste(formatC(m[i, ], format = "f", digits = digits), collapse = " | "), "|\n")
  }
}
tab <- function(dd, val, by = "setting") {
  sapply(models, function(m) tapply(dd[[val]][dd$model == m], dd[[by]][dd$model == m], mean))
}
oracle <- function(sub) {
  o <- ref[ref$rule == "map" & ref$prior == "true" & ref$estimator %in% c("oracle_full", "oracle_diag") & sub(ref), ]
  tapply(o$exact, list(o$setting, o$estimator), mean)
}

cat("# Pattern prior benchmark\n\n")
cat("Datasets:", nrow(x$times), "; causal SNPs per model:", sum(d$model == "paper" & d$method == "map"), "\n")

map <- d[d$method == "map", ]
sel <- map[map$sel05, ]
md(cbind(tab(sel, "exact"), oracle(function(r) r$sel05)),
   "1. Exact recovery, MAP, causal SNPs selected at BFDR 5% (common set), with oracle ceilings (true prior)")
md(tab(sel, "jaccard"), "2. Mean Jaccard, MAP, selected causal SNPs")
md(cbind(tab(map, "exact"), oracle(function(r) TRUE)), "3. Exact recovery, MAP, all causal SNPs")
bf <- d[d$method == "bayes_factor" & d$sel05, ]
md(tab(bf, "exact"), "4. Exact recovery, bayes_factor rule, selected causal SNPs")
md(tab(sel, "exact", "true_size"), "5. Exact recovery by true subset size, MAP, selected causal SNPs (pooled)")
md(tab(sel, "est_size", "true_size"), "5b. Mean size of the chosen subset by true size, MAP, selected causal SNPs (pooled)")

cat("\n### 6. Calibration, MAP, selected causal SNPs: mean reported probability vs observed exact recovery\n\n")
cal <- t(sapply(models, function(m) c(reported = mean(sel$prob[sel$model == m]), observed = mean(sel$exact[sel$model == m]))))
md(cal, "6", 3)
cat("\nBy reported-probability bin (pooled models paper / size):\n")
for (m in c("paper", "size")) {
  z <- sel[sel$model == m, ]
  b <- cut(z$prob, c(0, .3, .5, .7, .9, 1))
  print(round(rbind(n = table(b), reported = tapply(z$prob, b, mean), observed = tapply(z$exact, b, mean)), 3))
}

pred <- map[!duplicated(map[c("setting", "rep", "model")]), ]
md(cbind(sapply(c("paper", "independent", "size"), function(m) tapply(pred$auc[pred$model == m], pred$setting[pred$model == m], mean))),
   "7. Predictor-level AUC (each model's own PIPs)")
md(cbind(sapply(c("paper", "independent", "size"), function(m) tapply(pred$power[pred$model == m], pred$setting[pred$model == m], mean))),
   "7b. Power at BFDR 5%")
md(cbind(sapply(c("paper", "independent", "size"), function(m) tapply(pred$fdp[pred$model == m], pred$setting[pred$model == m], mean))),
   "7c. FDP at BFDR 5%")

cat("\n### 8. Fitted size distribution P(|z| = k | included), mean over datasets (truth: uniform)\n\n")
for (m in c("paper", "independent", "size")) {
  z <- pred[pred$model == m, ]
  w <- lapply(split(z$size_w, z$setting), function(s) colMeans(do.call(rbind, lapply(strsplit(s, " "), as.numeric))))
  cat(m, ":\n")
  for (nm in names(w)) cat("  ", nm, ": ", paste(sprintf("%.2f", w[[nm]]), collapse = " "), "\n", sep = "")
}

cat("\n### 9. Run time per fit (s), median\n\n")
print(round(apply(x$times, 2, median), 2))
