# Tables for benchmark_size_trait.R -> benchmark_size_trait.md
# Run from the repository root: Rscript legacy/sim/summarize_benchmark_size_trait.R

x <- readRDS("legacy/sim/benchmark_size_trait.rds")
d <- x$scores
r <- x$rates
main <- c("size", "trait", "size_trait")
sens <- c("size_trait_sd05", "size_trait", "size_trait_sd2")
designs <- c("skewed", "dominant", "equal", "sizes", "sizes_skewed")
d$lab <- sprintf("%s, q%d, %d causal", d$design, d$q, d$n_causal)
r$lab <- sprintf("%s, q%d, %d causal", r$design, r$q, r$n_causal)
labs <- unique(d$lab[order(match(d$design, designs), d$q, d$n_causal)])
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
  tapply(dd[[var]], list(dd$design, dd$model), mean)[designs, models, drop = FALSE]
}

# Paired difference (a - b) per SNP, by design, SE from dataset means.
paired <- function(dd, a, b, var = "exact") {
  key <- c("setting", "rep", "snp")
  A <- dd[dd$model == a, c(key, "design", var)]
  B <- dd[dd$model == b, c(key, var)]
  m <- merge(A, B, by = key, suffixes = c(".a", ".b"))
  m$diff <- m[[paste0(var, ".a")]] - m[[paste0(var, ".b")]]
  ds <- aggregate(diff ~ setting + rep + design, m, mean)
  grp <- c(split(ds, ds$design)[designs], list(all = ds))
  t(vapply(grp, function(g) c(diff = mean(g$diff), se = stats::sd(g$diff) / sqrt(nrow(g))),
           numeric(2)))
}

dc <- d[d$in_common, ]
ds <- d[!duplicated(d[c("setting", "rep", "model")]), ]

cat("# Size x trait-weight pattern prior benchmark\n\n")
cat(sprintf("Datasets: %d; causal SNPs per model: %d (%d in the common set selected by \"size\" at BFDR 5%%).\n\n",
            nrow(ds) / length(unique(ds$model)), sum(d$model == "size"), sum(dc$model == "size")))

cat("### 1. Exact recovery (MAP), all causal SNPs\n\n")
cat(md_table(by_lab(d, "exact", main)), "\n\n")
cat("### 2. Exact recovery (MAP), common set of selected causal SNPs\n\n")
cat(md_table(by_lab(dc, "exact", main)), "\n\n")
cat("### 3. Paired difference in exact recovery, all causal SNPs (mean, SE over datasets)\n\n")
pd <- cbind(paired(d, "size_trait", "size"), paired(d, "size_trait", "trait"),
            paired(d, "trait", "size"))
colnames(pd) <- c("size_trait - size", "se", "size_trait - trait", "se", "trait - size", "se")
cat(md_table(pd), "\n\n")
cat("Same, common set of selected causal SNPs:\n\n")
pdc <- cbind(paired(dc, "size_trait", "size"), paired(dc, "size_trait", "trait"))
colnames(pdc) <- c("size_trait - size", "se", "size_trait - trait", "se")
cat(md_table(pdc), "\n\n")
cat("### 4. Mean Jaccard (MAP), all causal SNPs, by design\n\n")
cat(md_table(rbind(by_design(d, "jaccard", main), "**pooled**" = tapply(d$jaccard, d$model, mean)[main])), "\n\n")
cat("### 5. Cell-level AUC of P(B_jk != 0), by design\n\n")
cat(md_table(rbind(by_design(ds, "cell_auc", main), "**pooled**" = tapply(ds$cell_auc, ds$model, mean)[main])), "\n\n")
cat("### 6. Predictor level, pooled over settings\n\n")
pl <- sapply(c("auc", "power", "fdp", "n_sel"), function(v) tapply(ds[[v]], ds$model, mean)[main])
cat(md_table(pl), "\n\n")
cat("### 7. Calibration: mean reported P(chosen subset) vs. exact rate, all causal SNPs\n\n")
cal <- cbind(by_design(d, "prob", main), by_design(d, "exact", main))
colnames(cal) <- c(paste(main, "prob"), paste(main, "exact"))
cat(md_table(cal), "\n\n")
cat("### 8. Exact recovery by true subset size, all causal SNPs, pooled\n\n")
cat(md_table(tapply(d$exact, list(d$true_size, d$model), mean)[, main]), "\n\n")

cat("### 9. Recovery of the relative trait weights lambda_k / sum(lambda)\n\n")
cat("For \"trait\", the normalised odds of its rates. Mean absolute error of the posterior mean and 95% interval coverage, by design and number of causal SNPs:\n\n")
r$abs_err <- abs(r$post_mean - r$true_weight)
r$cov <- r$lo <= r$true_weight & r$true_weight <= r$hi
r$grp <- sprintf("%s, %d causal", r$design, r$n_causal)
grp_lab <- unique(r$grp[order(match(r$design, designs), r$n_causal)])
wt <- do.call(cbind, lapply(c("trait", "size_trait", "size_trait_sd2"), function(mdl) {
  s <- r[r$model == mdl, ]
  m <- cbind(tapply(s$abs_err, s$grp, mean), tapply(s$cov, s$grp, mean))[grp_lab, ]
  colnames(m) <- paste(mdl, c("abs err", "coverage"))
  m
}))
cat(md_table(wt), "\n\n")
cat("Posterior mean weights by trait, q = 4 (\"size_trait\", trait_sd = 1 and 2):\n\n")
for (des in c("skewed", "dominant", "sizes_skewed")) {
  sub <- r[r$design == des & r$q == 4, ]
  rows <- list(true = tapply(sub$true_weight, sub$trait, mean))
  for (mdl in c("size_trait", "size_trait_sd2")) for (nc in c(5, 15)) {
    ss <- sub[sub$model == mdl & sub$n_causal == nc, ]
    rows[[sprintf("%s, %d causal", mdl, nc)]] <- tapply(ss$post_mean, ss$trait, mean)
  }
  m <- do.call(rbind, rows)
  colnames(m) <- paste0("trait", colnames(m))
  cat(des, "\n\n", md_table(m, 2), "\n\n", sep = "")
}

cat("### 10. Sensitivity to trait_sd\n\n")
cat("Exact recovery (MAP), all causal SNPs, by design:\n\n")
cat(md_table(rbind(by_design(d, "exact", sens), "**pooled**" = tapply(d$exact, d$model, mean)[sens])), "\n\n")
pds <- cbind(paired(d, "size_trait_sd05", "size_trait"), paired(d, "size_trait_sd2", "size_trait"))
colnames(pds) <- c("sd 0.5 - sd 1", "se", "sd 2 - sd 1", "se")
cat("Paired differences against trait_sd = 1:\n\n", md_table(pds), "\n\n", sep = "")
sw <- sapply(sens, function(mdl) {
  s <- r[r$model == mdl, ]
  c(abs_err = mean(s$abs_err), coverage = mean(s$cov))
})
cat("Weight recovery pooled over designs:\n\n", md_table(t(sw)), "\n\n", sep = "")

cat("### 11. Mixing and cost (median per fit)\n\n")
mx <- sapply(c("ess_s2", "ess_w1", "ess_pt_min", "runtime"), function(v) {
  tapply(ds[[v]], ds$model, stats::median, na.rm = TRUE)[c(main, "size_trait_sd05", "size_trait_sd2")]
})
colnames(mx) <- c("ESS s2 /2000", "ESS w1 /2000", "min ESS of rates/weights /2000", "run time (s)")
cat(md_table(mx, 1), "\n\n")
cat("Run time by q (median, s):\n\n")
cat(md_table(tapply(ds$runtime, list(ds$q, ds$model), stats::median)[, main], 2), "\n")
