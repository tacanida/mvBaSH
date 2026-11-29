fit_small <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      set.seed(4)
      sim <- simulate_mvbash(n = 200, group_sizes = c(5, 5, 5, 5), q = 3, n_causal = 3,
                             heterogeneous = TRUE, s2 = 0.1)
      fit <<- list(sim = sim, fit = mvbash(sim$Y, sim$X, sim$group, sim$A, n_iter = 600,
                                           burnin = 200, n_chains = 2, seed = 1))
    }
    fit
  }
})

test_that("bfdr selects the largest set with BFDR <= alpha and respects ties", {
  pips <- c(a = 0.99, b = 0.95, c = 0.6, d = 0.2, e = 0.01)
  thr <- bfdr(pips, 0.1)
  expect_equal(names(pips)[pips >= thr], c("a", "b"))
  expect_lte(attr(thr, "bfdr"), 0.1)
  expect_equal(attr(bfdr(pips, 0.2), "n_selected"), 3)
  expect_gt(bfdr(c(0.3, 0.2), 0.05), 1)
  tied <- c(0.99, 0.8, 0.8)
  expect_equal(sum(tied >= bfdr(tied, 0.1)), 1)
  expect_error(bfdr(c(0.5, 1.2)))
})

test_that("PIP summaries are consistent", {
  f <- fit_small()$fit
  pp <- pip(f)
  tp <- trait_pip(f)
  expect_equal(dim(tp), c(20, 3))
  expect_true(all(pp >= apply(tp, 1, max) - 1e-12))
  expect_true(all(pp <= pmin(1, rowSums(tp)) + 1e-12))
  gp <- group_pip(f)
  expect_length(gp, 4)
  for (g in names(gp)) expect_gte(gp[[g]], max(pp[f$group == g]) - 1e-12)
  # Draw-based subset PIPs agree exactly with pip() and trait_pip().
  sp <- subset_pip(f, predictors = 1:20, estimator = "freq")
  expect_equal(unname(sp[, c("trait1", "trait2", "trait3")]), unname(tp), tolerance = 1e-12)
  ex <- subset_pip(f, predictors = 1:20, type = "exact", estimator = "freq")
  expect_equal(unname(rowSums(ex)), unname(pp), tolerance = 1e-12)
  expect_true(all(sp >= ex - 1e-12))
  cond <- subset_pip(f, predictors = 1:20, type = "conditional", estimator = "freq")
  expect_true(all(cond >= sp - 1e-12))
  expect_equal(cond[, 1:2], sp[, 1:2])
  # The default ("size" prior) uses the Rao-Blackwellised probabilities: the
  # same identities hold for them, and they agree with the draws up to
  # Monte Carlo error.
  rb <- subset_pip(f, predictors = 1:20, type = "exact")
  expect_equal(unname(rowSums(rb)), unname(1 - f$pattern_rb[, 1]), tolerance = 1e-12)
  expect_true(all(subset_pip(f, predictors = 1:20) >= rb - 1e-12))
  expect_lt(max(abs(rowSums(rb) - pp)), 0.05)
})

test_that("best_subset methods return valid subsets", {
  f <- fit_small()$fit
  pr <- fit_small()$sim$causal
  for (m in c("map", "bayes_factor", "median")) {
    bs <- best_subset(f, predictors = pr, method = m)
    expect_s3_class(bs, "mvbash_subsets")
    expect_equal(nrow(bs), length(pr))
    expect_true(all(bs$best_subset %in% colnames(subset_pip(f, predictors = pr))))
    expect_true(all(bs$prob >= 0 & bs$prob <= 1))
  }
  bs <- best_subset(f, predictors = pr, method = "map")
  ex <- subset_pip(f, predictors = pr, type = "exact")
  expect_equal(bs$best_subset, colnames(ex)[apply(ex, 1, which.max)])
  for (ref in c("cells", "rows")) for (ty in c("all", "conditional")) {
    bp <- best_subset(f, predictors = pr, method = "permutation", reference = ref, type = ty,
                      R = 30, seed = 1)
    expect_true(all(is.finite(bp$score)))
  }
  expect_output(print(bs), "posterior mode")
})

test_that("coef, trait_effects, predict and summary work", {
  f <- fit_small()$fit
  cm <- coef(f)
  expect_equal(dim(cm), c(20, 3))
  expect_equal(coef(f, scale = "original"), cm / f$scaling$x_scale)
  ef <- trait_effects(f, predictors = 1:2)
  expect_equal(nrow(ef), 6)
  expect_true(all(ef$lower <= ef$upper))
  pr <- predict(f)
  expect_equal(dim(pr), c(200, 3))
  s <- summary(f, alpha = 0.2)
  expect_s3_class(s, "summary.mvbash")
  expect_output(print(s), "Hyperparameters")
  expect_true(all(nzchar(s$table$traits)))
  hyp <- rownames(s$hyper)
  if (mvbash:::fit_pattern(f) == "size") {
    expect_true(all(c("trait_share", paste0("w[", 1:3, "]")) %in% hyp))
    expect_false("pi_omega" %in% hyp)
  } else {
    expect_true("pi_omega" %in% hyp)
  }
  expect_false("lambda" %in% hyp)
  # A fit from version 2.0 has no pattern, slab, size_prob or lambda.
  old <- f
  old$settings$priors[c("pattern", "slab")] <- NULL
  old$draws[c("size_prob", "lambda")] <- NULL
  expect_true("pi_omega" %in% rownames(summary(old)$hyper))
  expect_true("pi_omega" %in% mcmc_diagnostics(old)$parameter)
  rc <- residual_cov(f)
  expect_equal(unname(diag(rc$correlation)), rep(1, 3))
})

test_that("diagnostics and plots run", {
  f <- fit_small()$fit
  d <- mcmc_diagnostics(f)
  expect_true(all(c("ess", "rhat") %in% names(d)))
  expect_true(any(is.finite(d$rhat)))
  if (requireNamespace("coda", quietly = TRUE)) expect_s3_class(as_mcmc(f), "mcmc.list")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  for (ty in c("pip", "trait_pip", "effects", "group_pip", "trace", "running_pip", "sigma", "ld")) {
    expect_no_error(plot(f, ty))
  }
  expect_no_error(plot_subsets(best_subset(f, predictors = fit_small()$sim$causal)))
  expect_no_error(plot_trait_pip(f, truth = fit_small()$sim$B))
})

test_that("credible_subset returns nested, valid credible sets", {
  f <- fit_small()$fit
  pr <- fit_small()$sim$causal
  tn <- f$trait_names
  ex <- subset_pip(f, predictors = pr, type = "exact")
  cond <- ex / rowSums(ex)
  for (lev in c(0.8, 0.95)) {
    cs <- credible_subset(f, level = lev, predictors = pr)
    expect_s3_class(cs, "mvbash_credible")
    core <- attr(cs, "core")
    poss <- attr(cs, "possible")
    expect_true(all(!core | poss))
    expect_true(all(cs$mass >= lev - 1e-12))
    for (i in seq_along(pr)) {
      s <- attr(cs, "sets")[[i]]
      expect_equal(length(s), cs$n_patterns[i])
      expect_equal(unname(s), unname(sort(cond[i, ], decreasing = TRUE)[seq_along(s)]))
      # The set is the smallest one: without its last pattern it misses the level.
      expect_lt(sum(s) - s[length(s)], lev)
      in_set <- lapply(strsplit(names(s), "+", fixed = TRUE), function(x) tn %in% x)
      expect_equal(unname(core[i, ]), Reduce(`&`, in_set))
      expect_equal(unname(poss[i, ]), Reduce(`|`, in_set))
    }
    expect_equal(cs$map, colnames(ex)[apply(ex, 1, which.max)])
  }
  # A higher level gives a larger set.
  lo <- credible_subset(f, level = 0.6, predictors = pr)
  hi <- credible_subset(f, level = 0.99, predictors = pr)
  expect_true(all(hi$n_patterns >= lo$n_patterns))
  expect_true(all(attr(lo, "possible") <= attr(hi, "possible")))
  expect_true(all(attr(lo, "core") >= attr(hi, "core")))
  # Marginal method: thresholds on the conditional trait probabilities.
  cm <- credible_subset(f, predictors = pr, method = "marginal")
  tp <- attr(cm, "trait_prob")
  expect_equal(attr(cm, "core"), tp >= 0.95)
  expect_equal(attr(cm, "possible"), tp > 0.05)
  expect_null(cm$n_patterns)
  expect_output(print(cm), "trait by trait")
  expect_output(print(credible_subset(f, predictors = pr)), "credible response subsets")
  expect_error(credible_subset(f, level = 0.4, predictors = pr), "level")
})

test_that("credible_subset method bfdr applies the BFDR rule to trait PIPs", {
  f <- fit_small()$fit
  pr <- f$predictor_names[order(pip(f), decreasing = TRUE)[1:6]]
  for (lev in c(0.8, 0.95)) {
    cb <- credible_subset(f, level = lev, predictors = pr, method = "bfdr")
    cp <- attr(cb, "cell_prob")
    # Unconditional trait PIPs: conditional ones times the predictor's inclusion probability.
    ex <- subset_pip(f, predictors = pr, type = "exact")
    expect_equal(unname(cp), unname(attr(cb, "trait_prob") * rowSums(ex)), tolerance = 1e-12)
    core <- attr(cb, "core")
    poss <- attr(cb, "possible")
    expect_true(all(!core | poss))
    # The core is the top of the ranking, with average null probability <= 1 - level,
    # and adding the next pair would break the bound.
    thr <- bfdr(as.vector(cp), 1 - lev)
    expect_equal(as.vector(core), as.vector(cp) >= thr)
    if (any(core)) expect_lte(mean(1 - cp[core]), 1 - lev + 1e-12)
    if (any(!core)) expect_gt(mean(1 - c(cp[core], max(cp[!core]))), 1 - lev - 1e-12)
    # Exclusions: bottom of the ranking with average trait PIP <= 1 - level.
    excl <- !poss
    if (any(excl)) expect_lte(mean(cp[excl]), 1 - lev + 1e-12)
    expect_equal(unname(attr(cb, "bfdr")[["core"]]),
                 if (any(core)) mean(1 - cp[core]) else 0, tolerance = 1e-12)
    expect_null(cb$n_patterns)
  }
  # The BFDR core contains the per-pair core at the same level.
  expect_true(all(attr(credible_subset(f, predictors = pr, method = "bfdr"), "core") >=
                  (attr(credible_subset(f, predictors = pr, method = "marginal"), "trait_prob") *
                     rowSums(subset_pip(f, predictors = pr, type = "exact")) >= 0.95)))
  expect_output(print(credible_subset(f, predictors = pr, method = "bfdr")), "Bayesian FDR")
})
