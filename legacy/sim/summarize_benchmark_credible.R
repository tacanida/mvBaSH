# Tables for benchmark_credible.md from benchmark_credible.rds.
# Run from the repository root:  Rscript legacy/sim/summarize_benchmark_credible.R

x <- readRDS(Sys.getenv("BENCH_OUT", "legacy/sim/benchmark_credible.rds"))
s <- x$snps
cl <- x$cells
s$row <- ifelse(s$family == "A", sprintf("%s, q%d", s$design, s$q),
                sprintf("%s, q%d, s2=%g", sub("scen", "Scen. ", s$design), s$q, s$s2))
cl <- merge(cl, unique(s[, c("setting", "row")]), by = "setting")
s$decided <- (s$n_core + s$q - s$n_possible) / s$q
ord <- unique(s$row[order(s$family, s$design != "skewed", s$design, s$q, s$s2)])

f3 <- function(v) formatC(v, format = "f", digits = 3)
f2 <- function(v) formatC(v, format = "f", digits = 2)
md <- function(df, digits = NULL) {
  cat("|", paste(names(df), collapse = " | "), "|\n")
  cat("|", paste(rep("---", ncol(df)), collapse = " | "), "|\n")
  for (i in seq_len(nrow(df))) cat("|", paste(df[i, ], collapse = " | "), "|\n")
  cat("\n")
}
byrow <- function(d, fun) {
  out <- do.call(rbind, lapply(ord, function(r) {
    dd <- d[d$row == r, ]
    if (!nrow(dd)) return(NULL)
    cbind(data.frame(setting = r, n = nrow(dd)), fun(dd))
  }))
  pooled <- cbind(data.frame(setting = "**pooled**", n = nrow(d)), fun(d))
  rbind(out, pooled)
}

pat_tab <- function(d) data.frame(
  coverage = f3(mean(d$in_set)), mass = f3(mean(d$mass, na.rm = TRUE)), bracket = f3(mean(d$bracket)),
  true = f2(mean(d$n_true)), core = f2(mean(d$n_core)), possible = f2(mean(d$n_possible)),
  patterns = f2(mean(d$n_patterns, na.rm = TRUE)), decided = f3(mean(d$decided)),
  `fully decided & right` = f3(mean(d$exact)), `MAP exact` = f3(mean(d$map_exact)),
  check.names = FALSE)
mar_tab <- function(d) data.frame(
  bracket = f3(mean(d$bracket)), true = f2(mean(d$n_true)), core = f2(mean(d$n_core)),
  possible = f2(mean(d$n_possible)), decided = f3(mean(d$decided)),
  `core wrong` = f3(mean(d$core_false > 0)), `true missed` = f3(mean(d$missed > 0)),
  `fully decided & right` = f3(mean(d$exact)), check.names = FALSE)

for (sub_sel in c(TRUE, FALSE)) {
  lab <- if (sub_sel) "causal SNPs selected at BFDR 5%" else "all causal SNPs"
  d0 <- s[s$model == "size" & s$level == 0.95 & (!sub_sel | s$selected), ]
  cat(sprintf("### Pattern credible sets, level 0.95, \"size\" prior (%s)\n\n", lab))
  md(byrow(d0[d0$method == "pattern", ], pat_tab))
  cat(sprintf("### Marginal (trait-by-trait) sets, level 0.95, \"size\" prior (%s)\n\n", lab))
  md(byrow(d0[d0$method == "marginal", ], mar_tab))
}

cat("### Calibration by level (selected causal SNPs, \"size\" prior, pooled)\n\n")
cal <- do.call(rbind, lapply(c(0.8, 0.9, 0.95), function(l) {
  dp <- s[s$model == "size" & s$selected & s$level == l & s$method == "pattern", ]
  dm <- s[s$model == "size" & s$selected & s$level == l & s$method == "marginal", ]
  data.frame(level = l, `pattern coverage` = f3(mean(dp$in_set)),
             `pattern mass` = f3(mean(dp$mass)), `pattern bracket` = f3(mean(dp$bracket)),
             `pattern core` = f2(mean(dp$n_core)), `pattern possible` = f2(mean(dp$n_possible)),
             `marginal bracket` = f3(mean(dm$bracket)), `marginal core` = f2(mean(dm$n_core)),
             `marginal possible` = f2(mean(dm$n_possible)), check.names = FALSE)
}))
md(cal)

cat("### Calibration by family and q, level 0.95 (selected causal SNPs, \"size\" prior)\n\n")
s$fq <- sprintf("%s, q%d", ifelse(s$family == "A", "pattern designs", "paper scenarios"), s$q)
cq <- do.call(rbind, lapply(sort(unique(s$fq)), function(g) {
  dp <- s[s$model == "size" & s$selected & s$level == 0.95 & s$method == "pattern" & s$fq == g, ]
  dm <- s[s$model == "size" & s$selected & s$level == 0.95 & s$method == "marginal" & s$fq == g, ]
  data.frame(group = g, n = nrow(dp), coverage = f3(mean(dp$in_set)), mass = f3(mean(dp$mass)),
             `pattern bracket` = f3(mean(dp$bracket)), `marginal bracket` = f3(mean(dm$bracket)),
             check.names = FALSE)
}))
md(cq)

cat("### Trait calls, level 0.95, \"size\" prior (selected causal SNPs, all designs)\n\n")
cs <- cl[cl$model == "size" & cl$selected, ]
calls <- do.call(rbind, lapply(c("pattern", "marginal"), function(m) {
  d <- cs[cs$method == m, ]
  tt <- prop.table(table(factor(d$truth, c(TRUE, FALSE), c("true trait", "not a true trait")),
                         factor(d$call, c("core", "undecided", "excluded"))), 1)
  data.frame(method = m, traits = rownames(tt), core = f3(tt[, 1]), undecided = f3(tt[, 2]),
             excluded = f3(tt[, 3]), n = as.vector(table(d$truth)[c("TRUE", "FALSE")]))
}))
md(calls)

cat("### Precision of the calls, level 0.95, \"size\" prior (selected causal SNPs)\n\n")
prec <- do.call(rbind, lapply(c("pattern", "marginal"), function(m) {
  d <- cs[cs$method == m, ]
  data.frame(method = m, `core traits that are true` = f3(mean(d$truth[d$call == "core"])),
             `excluded traits that are not true` = f3(mean(!d$truth[d$call == "excluded"])),
             `undecided traits that are true` = f3(mean(d$truth[d$call == "undecided"])),
             check.names = FALSE)
}))
md(prec)

cat("### True traits by signal strength z = |b| sqrt(x'x / Sigma_kk), level 0.95, \"size\" prior (selected causal SNPs)\n\n")
tr <- cs[cs$truth, ]
tr$zbin <- cut(tr$z, c(0, 1, 2, 3, 4, 6, Inf), right = FALSE,
               labels = c("<1", "1-2", "2-3", "3-4", "4-6", ">=6"))
zt <- do.call(rbind, lapply(levels(tr$zbin), function(b) {
  dp <- tr[tr$zbin == b & tr$method == "pattern", ]
  dm <- tr[tr$zbin == b & tr$method == "marginal", ]
  data.frame(z = b, n = nrow(dp), `pattern core` = f3(mean(dp$call == "core")),
             `pattern excluded` = f3(mean(dp$call == "excluded")),
             `marginal core` = f3(mean(dm$call == "core")),
             `marginal excluded` = f3(mean(dm$call == "excluded")),
             `mean P(trait)` = f3(mean(dp$trait_prob)), check.names = FALSE)
}))
md(zt)

cat("### \"size_trait\" vs \"size\", level 0.95 (selected causal SNPs, pooled)\n\n")
mt <- do.call(rbind, lapply(c("size", "size_trait"), function(mo) do.call(rbind, lapply(c("pattern", "marginal"), function(m) {
  d <- s[s$model == mo & s$selected & s$level == 0.95 & s$method == m, ]
  data.frame(model = mo, method = m, n = nrow(d),
             coverage = if (m == "pattern") f3(mean(d$in_set)) else "",
             bracket = f3(mean(d$bracket)), core = f2(mean(d$n_core)),
             possible = f2(mean(d$n_possible)), decided = f3(mean(d$decided)),
             `fully decided & right` = f3(mean(d$exact)), `MAP exact` = f3(mean(d$map_exact)),
             check.names = FALSE)
}))))
md(mt)

cat("### How far down do non-causal traits go? P(trait | included) for traits a selected causal SNP does not act on (\"size\" prior, marginal rows)\n\n")
nt <- cs[!cs$truth & cs$method == "marginal", ]
nt$fq <- sprintf("%s, q%d", ifelse(nt$family == "A", "pattern designs", "paper scenarios"), nt$q)
ntab <- do.call(rbind, lapply(c(sort(unique(nt$fq)), "pooled"), function(g) {
  d <- if (g == "pooled") nt else nt[nt$fq == g, ]
  qs <- stats::quantile(d$trait_prob, c(0.1, 0.5, 0.9))
  data.frame(group = g, n = nrow(d), `10%` = f3(qs[1]), median = f3(qs[2]), `90%` = f3(qs[3]),
             `< 0.05` = f3(mean(d$trait_prob < 0.05)), `< 0.10` = f3(mean(d$trait_prob < 0.10)),
             `< 0.20` = f3(mean(d$trait_prob < 0.20)), check.names = FALSE)
}))
md(ntab)
cat("For comparison, true traits of the same SNPs below each threshold:\n\n")
tt <- cs[cs$truth & cs$method == "marginal", ]
md(data.frame(`< 0.05` = f3(mean(tt$trait_prob < 0.05)), `< 0.10` = f3(mean(tt$trait_prob < 0.10)),
              `< 0.20` = f3(mean(tt$trait_prob < 0.20)), check.names = FALSE))

cat("### Asymmetric marginal calls: core at P >= 0.95, excluded at P < t (selected causal SNPs, \"size\" prior)\n\n")
mm <- cs[cs$method == "marginal", ]
asym <- do.call(rbind, lapply(c(0.05, 0.1, 0.2, 0.3), function(t) {
  ex <- mm$trait_prob < t
  data.frame(t = t, `non-causal traits excluded` = f3(mean(ex[!mm$truth])),
             `true traits excluded` = f3(mean(ex[mm$truth])),
             `excluded traits that are not true` = f3(mean(!mm$truth[ex])), check.names = FALSE)
}))
md(asym)

cat("### BFDR core (method = \"bfdr\") vs the per-pair core, by level\n\n")
cat("\"bfdr\" runs on all SNPs selected at BFDR 5%, false positives included; the per-pair\n",
    "(\"marginal\") rows cover the selected causal SNPs only. \"true traits found\" is over the\n",
    "selected causal SNPs for both.\n\n", sep = "")
bt <- NULL
for (mo in c("size", "size_trait")) for (l in c(0.8, 0.9, 0.95)) {
  b <- s[s$model == mo & s$method == "bfdr" & s$level == l, ]
  mr <- s[s$model == mo & s$method == "marginal" & s$level == l & s$selected, ]
  bc <- b[b$causal, ]
  ds_fdp <- tapply(seq_len(nrow(b)), paste(b$setting, b$rep), function(i) {
    nc <- sum(b$n_core[i]); if (nc) sum(b$core_false[i]) / nc else 0 })
  bt <- rbind(bt, data.frame(model = mo, level = l,
    `per-pair: true traits found` = f3(sum(mr$n_core - mr$core_false) / sum(mr$n_true)),
    `per-pair: false among core` = f3(sum(mr$core_false) / sum(mr$n_core)),
    `bfdr: true traits found` = f3(sum(bc$n_core - bc$core_false) / sum(bc$n_true)),
    `bfdr: false among core (pooled)` = f3(sum(b$core_false) / sum(b$n_core)),
    `bfdr: mean per-dataset FDP` = f3(mean(ds_fdp)),
    `bfdr: SNPs` = nrow(b), `bfdr: false-positive SNPs` = sum(!b$causal),
    check.names = FALSE))
}
md(bt)

cat("### BFDR exclusions (level 0.95, \"size\"): cells of selected SNPs\n\n")
bcell <- x$cells[x$cells$method == "bfdr" & x$cells$model == "size", ]
md(data.frame(`null cells excluded` = f3(mean(bcell$call[!bcell$truth] == "excluded")),
              `true cells excluded` = f3(mean(bcell$call[bcell$truth] == "excluded")),
              `true among excluded` = f3(mean(bcell$truth[bcell$call == "excluded"])),
              `null cells in core` = f3(mean(bcell$call[!bcell$truth] == "core")),
              `true cells in core` = f3(mean(bcell$call[bcell$truth] == "core")),
              check.names = FALSE))

cat("### BFDR core: true traits found by signal strength z (level 0.95, \"size\", causal SNPs)\n\n")
tb <- bcell[bcell$truth, ]
tb$zbin <- cut(tb$z, c(0, 1, 2, 3, 4, 6, Inf), right = FALSE,
               labels = c("<1", "1-2", "2-3", "3-4", "4-6", ">=6"))
mc <- cl[cl$model == "size" & cl$method == "marginal" & cl$selected & cl$truth, ]
mc$zbin <- cut(mc$z, c(0, 1, 2, 3, 4, 6, Inf), right = FALSE,
               labels = c("<1", "1-2", "2-3", "3-4", "4-6", ">=6"))
md(data.frame(z = levels(tb$zbin), n = as.vector(table(tb$zbin)),
              `per-pair core` = f3(tapply(mc$call == "core", mc$zbin, mean)),
              `bfdr core` = f3(tapply(tb$call == "core", tb$zbin, mean)), check.names = FALSE))
