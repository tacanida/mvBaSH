# How close is the core to the best possible? Oracle trait probabilities for
# the datasets of benchmark_credible.R.
#
# For each causal SNP the oracle knows every other effect, Sigma and s2 (the
# generating values, raw genotype scale), integrates b_j out under the
# generating slab N(0, s2 Sigma) and computes exact pattern probabilities
# given inclusion under two pattern priors:
#   oracle_true  the generating pattern prior of the design
#   oracle_flat  a flat size prior, P(|M| = m) = 1/q, uniform within size
#                (the kind of prior the default "size" model starts from)
# No MCMC is involved, so the datasets are regenerated from their seeds.
#
# Ranking is compared with the fitted trait probabilities (stored in
# benchmark_credible.rds) by the share of true traits found at a realised
# false-call rate of 5%, over the cells of causal SNPs selected at BFDR 5%.
#
# Run from the repository root after benchmark_credible.R:
#   Rscript legacy/sim/oracle_core.R [cores]

args <- commandArgs(trailingOnly = TRUE)
cores_oracle <- if (length(args) >= 1) as.integer(args[1]) else 22L
src <- readLines("legacy/sim/benchmark_credible.R")
eval(parse(text = src[seq_len(grep("^one <- function", src) - 1)]))  # settings, make_data, ...

pattern_bits <- function(q) t(vapply(0:(2^q - 1), function(m) as.numeric(bitwAnd(m, 2^(0:(q - 1))) > 0), numeric(q)))

# Log marginal likelihood of each non-empty pattern for one row (as in
# diagnose_subsets.R): r = x_j'(Y - X_-j B_-j), cj = x_j'x_j.
row_lml <- function(r, cj, Om, Lam, bits) {
  Omr <- as.numeric(Om %*% r)
  half <- sum(log(diag(chol(Lam))))
  vapply(2:nrow(bits), function(m) {
    z <- bits[m, ]
    U <- chol(cj * (Om * outer(z, z)) + Lam)
    y <- backsolve(U, z * Omr, transpose = TRUE)
    0.5 * sum(y^2) - sum(log(diag(U))) + half
  }, numeric(1))
}

true_prior <- function(st, q, bits) {
  sz <- rowSums(bits)
  if (st$family == "B") return(ifelse(sz < q, 1 / (q - 1) / choose(q, sz), 0))
  if (st$design == "sizes") return(1 / q / choose(q, sz))
  r <- rates_for(st$design, q)
  pb <- apply(bits, 1, function(z) prod(r^z * (1 - r)^(1 - z)))
  if (st$design == "sizes_skewed") return(pb / tapply(pb, sz, sum)[as.character(sz)] / q)
  pb / sum(pb)
}

one_oracle <- function(k) {
  st <- settings[[jobs$id[k]]]
  rp <- jobs$rep[k]
  sim <- make_data(st, rp)
  q <- st$q
  bits <- pattern_bits(q)[-1, , drop = FALSE]
  priors <- list(oracle_true = true_prior(st, q, bits),
                 oracle_flat = 1 / q / choose(q, rowSums(bits)))
  Xc <- scale(sim$X, scale = FALSE)
  Yc <- scale(sim$Y, scale = FALSE)
  Om <- solve(sim$Sigma)
  W <- crossprod(Xc, Yc - Xc %*% sim$B)
  pn <- colnames(sim$X)
  do.call(rbind, lapply(sim$causal, function(s) {
    j <- match(s, pn)
    cj <- sum(Xc[, j]^2)
    lml <- row_lml(W[j, ] + cj * sim$B[j, ], cj, Om, Om / st$s2, rbind(0, bits))
    out <- data.frame(setting = st$id, rep = rp, snp = s, trait = seq_len(q))
    for (nm in names(priors)) {
      l <- lml + log(priors[[nm]])
      pm <- exp(l - max(l))
      out[[nm]] <- as.numeric((pm / sum(pm)) %*% bits)
    }
    out
  }))
}

RNGkind("L'Ecuyer-CMRG")
orc <- do.call(rbind, parallel::mclapply(seq_len(nrow(jobs)), one_oracle, mc.cores = cores_oracle))
saveRDS(orc, "legacy/sim/oracle_core.rds")

# Comparison.
x <- readRDS("legacy/sim/benchmark_credible.rds")
cl <- x$cells[x$cells$method == "marginal" & x$cells$selected & x$cells$causal, ]
m <- merge(cl, orc, by = c("setting", "rep", "snp", "trait"))
stopifnot(nrow(m) == nrow(cl))
m$fam <- ifelse(m$family == "A", "pattern designs", "paper scenarios")
power_at <- function(p, t, f = 0.05) {
  o <- order(p, decreasing = TRUE)
  fdp <- cumsum(!t[o]) / seq_along(o)
  sum(t[o][seq_len(max(which(fdp <= f)))]) / sum(t)
}
auc <- function(p, t) {
  r <- rank(p)
  n1 <- sum(t)
  (sum(r[t]) - n1 * (n1 + 1) / 2) / (n1 * sum(!t))
}
md <- function(df) {
  cat("|", paste(names(df), collapse = " | "), "|\n")
  cat("|", paste(rep("---", ncol(df)), collapse = " | "), "|\n")
  for (i in seq_len(nrow(df))) cat("|", paste(df[i, ], collapse = " | "), "|\n")
  cat("\n")
}
f3 <- function(v) formatC(v, format = "f", digits = 3)
cat("### Share of true traits found at a realised false-call rate of 5% (cells of selected causal SNPs)\n\n")
tab <- NULL
for (mod in c("size", "size_trait")) for (g in c("all", "pattern designs", "paper scenarios")) {
  d <- m[m$model == mod & (g == "all" | m$fam == g), ]
  tab <- rbind(tab, data.frame(model = mod, designs = g, cells = nrow(d),
    fitted = f3(power_at(d$trait_prob, d$truth)),
    `oracle, flat prior` = f3(power_at(d$oracle_flat, d$truth)),
    `oracle, true prior` = f3(power_at(d$oracle_true, d$truth)),
    `AUC fitted` = f3(auc(d$trait_prob, d$truth)), `AUC oracle (true prior)` = f3(auc(d$oracle_true, d$truth)),
    check.names = FALSE))
}
md(tab)
cat("### Share of true traits with P >= 0.95, by signal strength z (\"size\", same cells)\n\n")
d <- m[m$model == "size" & m$truth, ]
d$zb <- cut(d$z, c(0, 1, 2, 3, 4, 6, Inf), right = FALSE, labels = c("<1", "1-2", "2-3", "3-4", "4-6", ">=6"))
md(data.frame(z = levels(d$zb), n = as.vector(table(d$zb)),
              fitted = f3(tapply(d$trait_prob >= 0.95, d$zb, mean)),
              `oracle, true prior` = f3(tapply(d$oracle_true >= 0.95, d$zb, mean)),
              check.names = FALSE))
