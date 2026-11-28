# Summaries for diagnose_subsets.R: applies priors and decision rules to the
# stored pattern posteriors and scores them against the true subsets.
#
#   Estimators: freq_short, rb_short, freq_long, rb_long (see diagnose_subsets.R),
#               oracle_full, oracle_diag (b_j integrated out under each slab,
#               everything else at its generating value).
#   Priors on patterns (posteriors are reweighted by p_new / p_old, where
#   p_old is the model's Binomial prior at the posterior mean of pi_omega):
#     model    the fitted model's prior (no reweighting)
#     uniform  uniform over non-empty patterns (the "bayes_factor" rule)
#     true     the generating prior: size uniform on 1..q, uniform within size
#     eb       size distribution estimated by EM from the SNPs selected at
#              BFDR 10% in the same dataset, uniform within size
#     eb_pool  as eb, pooling all datasets of a setting (many loci)
#   Rules: map (0-1 loss), median (Hamming loss), size_first (most probable
#   size, then most probable pattern of that size), jaccard (maximise
#   expected Jaccard similarity).
#
# Run from the repository root:  Rscript legacy/sim/summarize_diagnose_subsets.R [rds]

args <- commandArgs(trailingOnly = TRUE)
res <- readRDS(if (length(args)) args[1] else "legacy/sim/diagnose_subsets.rds")

bits_ne <- function(q) t(vapply(seq_len(2^q - 1), function(m) as.numeric(bitwAnd(m, 2^(0:(q - 1))) > 0), numeric(q)))
cache <- new.env()
geom <- function(q) {
  key <- as.character(q)
  if (is.null(cache[[key]])) {
    b <- bits_ne(q)
    k <- rowSums(b)
    inter <- b %*% t(b)
    uni <- outer(k, k, `+`) - inter
    cache[[key]] <- list(bits = b, k = k, jac = inter / uni)
  }
  cache[[key]]
}
norm_rows <- function(P) {
  P[!is.finite(P)] <- 0
  z <- rowSums(P) <= 0
  P[z, ] <- 1  # never-included SNP: no information about its pattern
  P / rowSums(P)
}
binom_prior <- function(q, po) {
  k <- geom(q)$k
  po^k * (1 - po)^(q - k)
}
size_prior <- function(q, w) {
  k <- geom(q)$k
  w[k] / choose(q, k)
}
true_prior <- function(q) size_prior(q, rep(1 / q, q))

# EM for the size distribution w given per-SNP pattern likelihoods L (rows).
eb_sizes <- function(L, q, iters = 200, pseudo = 1) {
  k <- geom(q)$k
  w <- rep(1 / q, q)
  for (it in seq_len(iters)) {
    R <- norm_rows(sweep(L, 2, size_prior(q, w), `*`))
    cnt <- vapply(seq_len(q), function(s) sum(R[, k == s]), numeric(1))
    w <- (cnt + pseudo) / sum(cnt + pseudo)
  }
  w
}

choose_rule <- function(P, q, rule) {
  g <- geom(q)
  switch(rule,
    map = apply(P, 1, which.max),
    median = apply(P, 1, function(p) {
      tp <- as.numeric(p %*% g$bits)
      ks <- which(tp >= 0.5)
      if (!length(ks)) ks <- which.max(tp)
      sum(2^(ks - 1))
    }),
    size_first = apply(P, 1, function(p) {
      ps <- vapply(seq_len(q), function(s) sum(p[g$k == s]), numeric(1))
      cand <- which(g$k == which.max(ps))
      cand[which.max(p[cand])]
    }),
    jaccard = apply(P %*% t(g$jac), 1, which.max))
}

score <- function(est, truth, q) {
  g <- geom(q)
  data.frame(exact = est == truth, jaccard = g$jac[cbind(est, truth)])
}

estimators <- c("freq_short", "rb_short", "freq_long", "rb_long")
priors <- c("model", "uniform", "true", "eb", "eb_pool")
rules <- c("map", "median", "size_first", "jaccard")

# Likelihood-scale matrices (posterior / model prior) for each dataset.
lik <- function(x, e) {
  po <- x$pi_omega[if (grepl("long", e)) "long" else "short"]
  norm_rows(sweep(x$est[[e]]$prob, 2, binom_prior(x$q, po), `/`))
}

pool_w <- list()
for (nm in unique(vapply(res, `[[`, character(1), "setting"))) {
  xs <- res[vapply(res, `[[`, character(1), "setting") == nm]
  q <- xs[[1]]$q
  for (e in estimators) {
    L <- do.call(rbind, lapply(xs, function(x) lik(x, e)[x$sel10, , drop = FALSE]))
    pool_w[[paste(nm, e)]] <- eb_sizes(L, q)
  }
}

rows <- list()
for (x in res) {
  q <- x$q
  ci <- which(x$causal)
  truth <- x$truth[ci]
  base <- data.frame(setting = x$setting, rep = x$rep, snp = x$snps[ci], true_size = geom(q)$k[truth],
                     pip = x$pip[ci], sel05 = x$sel05[ci], tv_chain = x$tv_chain[ci])
  for (e in estimators) {
    po <- x$pi_omega[if (grepl("long", e)) "long" else "short"]
    L <- lik(x, e)
    w_eb <- if (any(x$sel10)) eb_sizes(L[x$sel10, , drop = FALSE], q) else rep(1 / q, q)
    for (pr in priors) {
      pn <- switch(pr, model = binom_prior(q, po), uniform = rep(1, 2^q - 1), true = true_prior(q),
                   eb = size_prior(q, w_eb), eb_pool = size_prior(q, pool_w[[paste(x$setting, e)]]))
      P <- norm_rows(sweep(L[ci, , drop = FALSE], 2, pn, `*`))
      for (ru in rules) {
        rows[[length(rows) + 1]] <- cbind(base, estimator = e, prior = pr, rule = ru,
                                          score(choose_rule(P, q, ru), truth, q),
                                          prob_chosen = P[cbind(seq_along(ci), choose_rule(P, q, ru))])
      }
    }
  }
  for (sl in c("full", "diag")) {
    LL <- x$oracle[[sl]]
    for (pr in c("model", "uniform", "true")) {
      pn <- switch(pr, model = binom_prior(q, x$pi_omega["short"]), uniform = rep(1, 2^q - 1), true = true_prior(q))
      lp <- sweep(LL, 2, log(pn), `+`)
      P <- norm_rows(exp(lp - apply(lp, 1, max)))
      for (ru in rules) {
        rows[[length(rows) + 1]] <- cbind(base, estimator = paste0("oracle_", sl), prior = pr, rule = ru,
                                          score(choose_rule(P, q, ru), truth, q),
                                          prob_chosen = P[cbind(seq_along(ci), choose_rule(P, q, ru))])
      }
    }
  }
}
d <- do.call(rbind, rows)
saveRDS(d, sub("\\.rds$", "_scores.rds", if (length(args)) args[1] else "legacy/sim/diagnose_subsets.rds"))

settings <- unique(d$setting)
tab <- function(dd, by, val = "exact") {
  m <- tapply(dd[[val]], dd[by], mean)
  round(m, 3)
}
md <- function(m, title) {
  cat("\n### ", title, "\n\n", sep = "")
  m <- as.matrix(m)
  cat("| |", paste(colnames(m), collapse = " | "), "|\n")
  cat("|---|", paste(rep("---", ncol(m)), collapse = "|"), "|\n")
  for (i in seq_len(nrow(m))) cat("|", rownames(m)[i], "|", paste(formatC(m[i, ], format = "f", digits = 3), collapse = " | "), "|\n")
}

cat("# Subset diagnostic summary\n\n")
cat("Datasets per setting:", paste(names(table(vapply(res, `[[`, character(1), "setting"))),
                                   table(vapply(res, `[[`, character(1), "setting")), sep = " = ", collapse = "; "), "\n")
nsnp <- table(d$setting[d$estimator == "rb_long" & d$prior == "model" & d$rule == "map"],
              d$sel05[d$estimator == "rb_long" & d$prior == "model" & d$rule == "map"])
cat("\nCausal SNPs (all / selected at BFDR 5%):\n")
print(nsnp)

# 1. Monte Carlo / mixing: distance of each estimator to rb_long.
tvd <- do.call(rbind, lapply(res, function(x) {
  ci <- which(x$causal)
  ref <- x$est$rb_long$prob[ci, , drop = FALSE]
  data.frame(setting = x$setting,
             freq_short = 0.5 * rowSums(abs(x$est$freq_short$prob[ci, , drop = FALSE] - ref)),
             rb_short = 0.5 * rowSums(abs(x$est$rb_short$prob[ci, , drop = FALSE] - ref)),
             freq_long = 0.5 * rowSums(abs(x$est$freq_long$prob[ci, , drop = FALSE] - ref)),
             between_chains_long = x$tv_chain[ci], sel05 = x$sel05[ci])
}))
md(t(sapply(split(tvd[tvd$sel05, 2:5], tvd$setting[tvd$sel05]), colMeans)),
   "1. Mean total-variation distance to rb_long, selected causal SNPs")

sub_sel <- d$sel05
for (subset in c("selected", "all")) {
  dd <- if (subset == "selected") d[sub_sel, ] else d
  lab <- if (subset == "selected") "causal SNPs selected at BFDR 5%" else "all causal SNPs"
  md(tab(dd[dd$rule == "map" & dd$prior == "model", ], c("setting", "estimator")),
     paste0("2. Exact recovery by estimator, MAP rule, model prior (", lab, ")"))
  md(tab(dd[dd$rule == "map" & dd$estimator == "rb_long", ], c("setting", "prior")),
     paste0("3. Exact recovery by prior, MAP rule, rb_long (", lab, ")"))
  md(tab(dd[dd$rule == "map" & dd$estimator == "freq_short", ], c("setting", "prior")),
     paste0("3b. Exact recovery by prior, MAP rule, freq_short (", lab, ")"))
  md(tab(dd[dd$prior == "model" & dd$estimator == "freq_short", ], c("setting", "rule")),
     paste0("4. Exact recovery by rule, freq_short, model prior (", lab, ")"))
  md(tab(dd[dd$prior == "true" & dd$estimator == "rb_long", ], c("setting", "rule")),
     paste0("4b. Exact recovery by rule, rb_long, true prior (", lab, ")"))
  md(tab(dd[dd$prior == "model" & dd$estimator == "freq_short", ], c("setting", "rule"), "jaccard"),
     paste0("4c. Mean Jaccard by rule, freq_short, model prior (", lab, ")"))
  md(tab(dd[dd$rule == "map" & grepl("oracle", dd$estimator), ], c("setting", "estimator", "prior"))[, , "true"],
     paste0("5. Oracle exact recovery, MAP rule, true prior (", lab, ")"))
  md(tab(dd[dd$rule == "map" & grepl("oracle", dd$estimator), ], c("setting", "estimator", "prior"))[, , "model"],
     paste0("5b. Oracle exact recovery, MAP rule, model prior (", lab, ")"))
}

dd <- d[d$sel05 & d$rule == "map", ]
key <- with(dd, paste(estimator, prior))
keep <- c("freq_short model", "freq_short uniform", "freq_short true", "freq_short eb_pool",
          "rb_long model", "rb_long true", "oracle_full true", "oracle_diag true")
md(sapply(keep, function(k) tapply(dd$exact[key == k], dd$true_size[key == k], mean)),
   "6. Exact recovery by true subset size, MAP rule, selected causal SNPs (all settings pooled)")
dd2 <- d[d$sel05 & d$prior == "model" & d$estimator == "freq_short", ]
md(sapply(rules, function(r) tapply(dd2$exact[dd2$rule == r], dd2$true_size[dd2$rule == r], mean)),
   "6b. Exact recovery by true size and rule, freq_short, model prior, selected causal SNPs")

cat("\n### 7. Estimated size distribution (eb_pool, freq_short) vs truth (uniform)\n\n")
for (nm in settings) cat(nm, ": ", paste(round(pool_w[[paste(nm, "freq_short")]], 2), collapse = " "), "\n", sep = "")

cat("\n### 8. Calibration, MAP rule, selected causal SNPs: mean reported prob vs observed exact\n\n")
cal <- d[d$sel05 & d$rule == "map" & d$estimator %in% c("freq_short", "rb_long") & d$prior %in% c("model", "true", "eb_pool"), ]
print(round(do.call(rbind, lapply(split(cal, list(cal$estimator, cal$prior)), function(z)
  c(reported = mean(z$prob_chosen), observed = mean(z$exact)))), 3))

cat("\nMean seconds per dataset:\n")
print(round(colMeans(do.call(rbind, lapply(res, `[[`, "times"))), 1))
