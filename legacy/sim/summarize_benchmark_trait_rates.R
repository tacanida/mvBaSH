# Tables for benchmark_trait_rates.R -> benchmark_trait_rates.md
# Run from the repository root: Rscript legacy/sim/summarize_benchmark_trait_rates.R

x <- readRDS("legacy/sim/benchmark_trait_rates.rds")
d <- x$scores
r <- x$rates
main <- c("paper", "independent", "size", "trait")
sens <- c("trait_b05", "trait", "trait_b22")
d$lab <- sprintf("%s, q%d, %d causal", d$design, d$q, d$n_causal)
r$lab <- sprintf("%s, q%d, %d causal", r$design, r$q, r$n_causal)
labs <- unique(d$lab[order(match(d$design, c("skewed", "dominant", "equal", "sizes")), d$q, d$n_causal)])
d$lab <- factor(d$lab, labs)
r$lab <- factor(r$lab, labs)

md_table <- function(m, digits = 3) {
  m <- as.data.frame(m, check.names = FALSE)
  fmt <- function(v) if (is.numeric(v)) formatC(v, digits = digits, format = "f") else as.character(v)
  out <- c(paste0("| | ", paste(colnames(m), collapse = " | "), " |"),
           paste0("|---|", paste(rep("---", ncol(m)), collapse = "|"), "|"))
  for (i in seq_len(nrow(m))) {
    out <- c(out, paste0("| ", rownames(m)[i], " | ",
                         paste(vapply(m[i, ], fmt, character(1)), collapse = " | "), " |"))
  }
  paste(out, collapse = "\n")
}

by_lab <- function(dd, var, models, fun = mean) {
  m <- tapply(dd[[var]], list(dd$lab, dd$model), fun)[, models, drop = FALSE]
  pooled <- tapply(dd[[var]], dd$model, fun)[models]
  rbind(m, "**pooled**" = pooled)
}

by_design <- function(dd, var, models) {
  m <- tapply(dd[[var]], list(dd$design, dd$model), mean)[c("skewed", "dominant", "equal", "sizes"), models]
  m
}

# Paired difference (model a - model b) in exact recovery per SNP, by design,
# with the SE from dataset-level means (SNPs within a dataset are correlated).
paired <- function(dd, a, b, var = "exact") {
  key <- c("setting", "rep", "snp")
  A <- dd[dd$model == a, c(key, "design", "q", var)]
  B <- dd[dd$model == b, c(key, var)]
  m <- merge(A, B, by = key, suffixes = c(".a", ".b"))
  m$diff <- m[[paste0(var, ".a")]] - m[[paste0(var, ".b")]]
  ds <- aggregate(diff ~ setting + rep + design + q, m, mean)
  grp <- c(split(ds, ds$design), list(all = ds))
  t(vapply(grp, function(g) c(diff = mean(g$diff), se = stats::sd(g$diff) / sqrt(nrow(g))),
           numeric(2)))
}

dc <- d[d$in_common, ]
ds <- d[!duplicated(d[c("setting", "rep", "model")]), ]  # one row per fit

cat("# Trait-rate pattern prior benchmark\n\n")
cat(sprintf("Datasets: %d; causal SNPs per model: %d (%d in the common set selected by \"size\" at BFDR 5%%).\n\n",
            nrow(ds) / length(unique(ds$model)), sum(d$model == "size"), sum(dc$model == "size")))

cat("### 1. Exact recovery (MAP), all causal SNPs\n\n")
cat(md_table(by_lab(d, "exact", main)), "\n\n")
cat("### 2. Exact recovery (MAP), common set of selected causal SNPs\n\n")
cat(md_table(by_lab(dc, "exact", main)), "\n\n")
cat("### 3. Paired difference in exact recovery, all causal SNPs (mean, SE over datasets)\n\n")
pd <- cbind(paired(d, "trait", "size"), paired(d, "trait", "independent"), paired(d, "trait", "paper"))
colnames(pd) <- c("trait - size", "se", "trait - independent", "se", "trait - paper", "se")
cat(md_table(pd), "\n\n")
cat("### 4. Mean Jaccard (MAP), all causal SNPs\n\n")
cat(md_table(by_lab(d, "jaccard", main)), "\n\n")
cat("### 5. Cell-level AUC of P(B_jk != 0), all p x q cells\n\n")
cat(md_table(by_lab(ds, "cell_auc", main)), "\n\n")
cat("### 6. Predictor level, pooled over settings\n\n")
pl <- sapply(c("auc", "power", "fdp", "n_sel"), function(v) tapply(ds[[v]], ds$model, mean)[main])
cat(md_table(pl), "\n\n")
cat("### 7. Calibration: mean reported P(chosen subset) vs. exact rate, all causal SNPs, by design\n\n")
cal <- cbind(by_design(d, "prob", main), by_design(d, "exact", main))
colnames(cal) <- c(paste(main, "prob"), paste(main, "exact"))
cat(md_table(cal), "\n\n")
cat("### 8. Exact recovery by true subset size, all causal SNPs, pooled over designs and q\n\n")
cat(md_table(tapply(d$exact, list(d$true_size, d$model), mean)[, main]), "\n\n")

cat("### 9. Trait-rate recovery (\"trait\" model, Beta(1, 1))\n\n")
rt <- r[r$model == "trait" & r$design != "sizes", ]
rt$cov_true <- rt$lo <= rt$true_rate & rt$true_rate <= rt$hi
rt$cov_real <- rt$lo <= rt$realised & rt$realised <= rt$hi
rt$err <- rt$post_mean - rt$true_rate
rt$width <- rt$hi - rt$lo
tab <- sapply(c("err", "width", "cov_true", "cov_real"), function(v) tapply(rt[[v]], rt$lab, mean))
tab <- cbind(tab, rmse = sqrt(tapply(rt$err^2, rt$lab, mean)))
cat(md_table(tab[stats::complete.cases(tab), ]), "\n\n")
cat("Posterior mean of each rate by trait (skewed and dominant designs, Beta(1, 1)):\n\n")
for (des in c("skewed", "dominant")) for (qq in c(4, 6)) {
  sub <- rt[rt$design == des & rt$q == qq, ]
  m <- rbind(true = tapply(sub$true_rate, sub$trait, mean),
             `5 causal` = tapply(sub$post_mean[sub$n_causal == 5], sub$trait[sub$n_causal == 5], mean),
             `15 causal` = tapply(sub$post_mean[sub$n_causal == 15], sub$trait[sub$n_causal == 15], mean))
  colnames(m) <- paste0("trait", colnames(m))
  cat(sprintf("%s, q = %d\n\n", des, qq), md_table(m, 2), "\n\n", sep = "")
}

cat("### 10. Sensitivity to the Beta prior on the rates\n\n")
cat("Exact recovery (MAP), all causal SNPs:\n\n")
cat(md_table(by_lab(d, "exact", sens)), "\n\n")
rs <- r[r$model %in% sens & r$design != "sizes", ]
rs$cov_true <- rs$lo <= rs$true_rate & rs$true_rate <= rs$hi
rs$abs_err <- abs(rs$post_mean - rs$true_rate)
rs$width <- rs$hi - rs$lo
cat("Rate recovery pooled over the product-Bernoulli designs, by number of causal SNPs:\n\n")
st <- do.call(rbind, lapply(c(5, 15), function(nc) {
  s <- rs[rs$n_causal == nc, ]
  m <- sapply(c("abs_err", "width", "cov_true"), function(v) tapply(s[[v]], s$model, mean)[sens])
  rownames(m) <- paste0(sens, ", ", nc, " causal")
  m
}))
cat(md_table(st), "\n\n")

cat("### 11. Mixing and cost (median per fit)\n\n")
mx <- sapply(c("ess_s2", "ess_po", "ess_pt_min", "runtime"), function(v) {
  tapply(ds[[v]], list(ds$model), stats::median, na.rm = TRUE)[c(main, "trait_b05", "trait_b22")]
})
colnames(mx) <- c("ESS s2 /2000", "ESS pi_omega /2000", "min ESS pi_k /2000", "run time (s)")
cat(md_table(mx, 1), "\n\n")
cat("Run time by q (median, s):\n\n")
cat(md_table(tapply(ds$runtime, list(ds$q, ds$model), stats::median)[, main], 2), "\n\n")
cat("Posterior mean s2 (median over fits) by design:\n\n")
cat(md_table(tapply(ds$s2_mean, list(ds$design, ds$model), stats::median)[, main], 4), "\n")
