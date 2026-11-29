test_that("input validation", {
  X <- matrix(rnorm(40), 10, 4)
  Y <- matrix(rnorm(20), 10, 2)
  expect_error(mvbash(Y, X[1:9, ], n_iter = 10, burnin = 5), "same number of rows")
  expect_error(mvbash(Y, X, group = 1:3, n_iter = 10, burnin = 5), "one entry per column")
  expect_error(mvbash(Y, cbind(X, 1), n_iter = 10, burnin = 5), "Constant columns")
  expect_error(mvbash(Y, X, n_iter = 10, burnin = 10), "burnin")
  expect_error(mvbash(Y, X, priors = list(), n_iter = 10, burnin = 5), "mvbash_priors")
  expect_error(mvbash_priors(s2 = c(1, 0)), "Jeffreys")
  expect_warning(mvbash(Y, X, A = rep(1, 4), n_iter = 10, burnin = 5), "constant")
})

test_that("non-contiguous and character group labels are handled", {
  set.seed(2)
  X <- matrix(rnorm(30 * 6), 30, 6)
  Y <- matrix(rnorm(60), 30, 2)
  f1 <- mvbash(Y, X, group = c("b", "a", "b", "c", "a", "c"), n_iter = 30, burnin = 10, seed = 1)
  expect_equal(levels(f1$group), c("b", "a", "c"))
  expect_equal(ncol(f1$draws$alpha), 3)
})

test_that("seeds make fits reproducible, also across cores", {
  set.seed(3)
  X <- matrix(rnorm(30 * 5), 30, 5)
  Y <- matrix(rnorm(60), 30, 2)
  a <- mvbash(Y, X, n_iter = 40, burnin = 10, n_chains = 2, seed = 9)
  b <- mvbash(Y, X, n_iter = 40, burnin = 10, n_chains = 2, seed = 9,
              cores = if (.Platform$OS.type == "windows") 1 else 2)
  expect_equal(a$draws$B, b$draws$B)
  expect_equal(dim(a$draws$B), c(5, 2, 60))
  expect_equal(a$draws$chain, rep(1:2, each = 30))
})

test_that("update appends draws per chain and keeps state", {
  set.seed(3)
  X <- matrix(rnorm(30 * 5), 30, 5)
  Y <- matrix(rnorm(60), 30, 2)
  f <- mvbash(Y, X, n_iter = 40, burnin = 10, n_chains = 2, seed = 9, store_b = TRUE)
  g <- update(f, n_iter = 20)
  expect_equal(dim(g$draws$B)[3], 100)
  expect_equal(g$draws$chain, rep(1:2, each = 50))
  expect_equal(g$draws$B[, , 1:30], f$draws$B[, , 1:30])
  expect_equal(dim(g$draws$b), dim(g$draws$B))
  h <- update(f, n_iter = 20, append = FALSE)
  expect_equal(dim(h$draws$B)[3], 40)
})

test_that("collapse_hyper selects the hyperparameter updates and survives update()", {
  set.seed(3)
  X <- matrix(rnorm(30 * 5), 30, 5)
  Y <- matrix(rnorm(60), 30, 2)
  pr <- mvbash:::resolve_priors(mvbash_priors(), 2, 1)
  expect_equal(mvbash:::collapse_code(list(collapse_hyper = TRUE), pr), 3L)
  expect_equal(mvbash:::collapse_code(list(collapse_hyper = FALSE), pr), 0L)
  expect_equal(mvbash:::collapse_code(list(), pr), 0L)  # fits from version 2.0
  prj <- mvbash:::resolve_priors(mvbash_priors(s2 = c(0, 0)), 2, 1)
  expect_equal(mvbash:::collapse_code(list(collapse_hyper = TRUE), prj), 2L)
  f1 <- mvbash(Y, X, n_iter = 40, burnin = 10, seed = 9)
  f0 <- mvbash(Y, X, n_iter = 40, burnin = 10, seed = 9, collapse_hyper = FALSE)
  expect_true(f1$settings$collapse_hyper)
  expect_false(f0$settings$collapse_hyper)
  expect_false(isTRUE(all.equal(f1$draws$s2, f0$draws$s2)))
  # update() continues with the fit's own setting.
  set.seed(1); g0 <- update(f0, n_iter = 10)
  st <- f0$state[[1]]
  dat <- f0$suff
  set.seed(1)
  r0 <- mvbash:::mvbash_run_cpp(mvbash:::cpp_data(dat), st, mvbash:::resolve_priors(f0$settings$priors, 2, 1),
                                10L, 0L, 1L, 0L, f0$settings$max_block, f0$settings$refresh, FALSE,
                                FALSE, 0L)
  expect_equal(unname(g0$draws$s2[31:40]), as.numeric(r0$draws$s2))
})

test_that("pattern priors fit, keep RB pattern probabilities and update them", {
  set.seed(3)
  X <- matrix(rnorm(100 * 6), 100, 6)
  Y <- X[, 1:2] %*% matrix(c(1.5, 0, 0, 1.5, 0, 1.2), 2) + matrix(rnorm(300), 100, 3)
  expect_error(mvbash_priors(pattern = "foo"))
  expect_error(mvbash_priors(size_conc = 0), "size_conc")
  pr <- mvbash_priors(pattern = "size")
  expect_output(print(pr), "Dirichlet")
  expect_equal(mvbash_priors()$pattern, "size")
  expect_false(mvbash_priors()$pattern_explicit)
  # The default falls back to "paper" where "size" cannot be used.
  expect_message(fc <- mvbash(Y, X, sampler = "conditional", n_iter = 20, burnin = 5),
                 "Using pattern = \"paper\"")
  expect_equal(fc$settings$priors$pattern, "paper")
  expect_null(fc$pattern_rb)
  expect_error(mvbash(Y, X, priors = pr, sampler = "conditional", n_iter = 20, burnin = 5),
               "collapsed")
  expect_error(mvbash(matrix(rnorm(100 * 11), 100, 11), X, priors = pr, n_iter = 20, burnin = 5),
               "q <= 10")
  f <- mvbash(Y, X, priors = pr, n_iter = 300, burnin = 100, n_chains = 2, seed = 1)
  expect_equal(dim(f$pattern_rb), c(6, 8))
  expect_equal(unname(rowSums(f$pattern_rb)), rep(1, 6), tolerance = 1e-10)
  expect_equal(colnames(f$pattern_rb)[1:3], c("none", "y1", "y2"))
  expect_equal(dim(f$draws$size_prob), c(400, 3))
  expect_equal(unname(rowSums(f$draws$size_prob)), rep(1, 400), tolerance = 1e-10)
  expect_output(print(f), "pattern prior")
  bs <- best_subset(f, predictors = 1:2)
  expect_equal(bs$best_subset, c("y1", "y2+y3"))
  expect_equal(unname(attr(bs, "prob")[1, ]),
               unname(f$pattern_rb[1, -1] / (1 - f$pattern_rb[1, 1])))
  bf <- best_subset(f, predictors = 1:2, estimator = "freq")
  expect_false(isTRUE(all.equal(attr(bf, "prob"), attr(bs, "prob"))))
  expect_no_error(best_subset(f, predictors = 1:2, method = "bayes_factor"))
  sp <- subset_pip(f, predictors = 1:2)
  expect_equal(unname(sp[1, "y1"]), unname(sum(f$pattern_rb[1, c(2, 4, 6, 8)])))
  # update() adds to the running sums; append = FALSE restarts them.
  g <- update(f, n_iter = 100)
  n_old <- vapply(f$state, `[[`, numeric(1), "rb_n")
  n_new <- vapply(g$state, `[[`, numeric(1), "rb_n")
  expect_equal(n_new, n_old + 100)
  expect_equal(dim(g$draws$size_prob), c(600, 3))
  h <- update(f, n_iter = 50, append = FALSE)
  expect_equal(vapply(h$state, `[[`, numeric(1), "rb_n"), c(50, 50))
  expect_error(update(f, n_iter = 10, priors = mvbash_priors(pattern = "paper")), "pattern prior")
  fi <- mvbash(Y, X, priors = mvbash_priors(pattern = "independent"), n_iter = 200, burnin = 50)
  expect_equal(dim(fi$pattern_rb), c(6, 8))
  fp <- mvbash(Y, X, n_iter = 200, burnin = 50, priors = mvbash_priors(pattern = "paper"))
  expect_null(fp$pattern_rb)
  expect_error(subset_pip(fp, predictors = 1, estimator = "rb"), "Rao-Blackwellised")
  # The paper model's implied size distribution is a truncated binomial.
  po <- fp$draws$pi_omega[1]
  expect_equal(unname(fp$draws$size_prob[1, ]), dbinom(1:3, 3, po) / (1 - (1 - po)^3))
})

test_that("slab options fit, record lambda and survive update()", {
  set.seed(5)
  X <- matrix(rnorm(80 * 6), 80, 6)
  Y <- X[, 1:2] %*% matrix(c(1, 0, 0, 1, 0, .8), 2) + matrix(rnorm(240), 80, 3)
  expect_error(mvbash_priors(slab = "foo"))
  expect_output(print(mvbash_priors(slab = "mix")), "lambda")
  fm <- mvbash(Y, X, priors = mvbash_priors(slab = "mix"), n_iter = 200, burnin = 50, seed = 2)
  expect_length(fm$draws$lambda, 150)
  expect_true(all(fm$draws$lambda %in% seq(0, 1, length.out = 21)))
  expect_output(print(fm), "posterior mean lambda")
  g <- update(fm, n_iter = 20)
  expect_length(g$draws$lambda, 170)
  expect_error(update(fm, n_iter = 5, priors = mvbash_priors()), "slab")
  fd <- mvbash(Y, X, priors = mvbash_priors(slab = "diag"), n_iter = 200, burnin = 50, seed = 2)
  expect_true(all(fd$draws$lambda == fd$draws$lambda[1]))
  pr <- mvbash:::slab_setup(mvbash:::resolve_priors(mvbash_priors(slab = "diag"), 3, 1), fd$suff)
  expect_equal(pr$slab_cov, unname(fd$suff$YtY / 79))
  fs <- mvbash(Y, X, n_iter = 200, burnin = 50, seed = 2)
  expect_null(mvbash:::slab_setup(mvbash:::resolve_priors(mvbash_priors(), 3, 1), fs$suff)$slab_cov)
  for (f in list(fm, fd)) expect_equal(dim(best_subset(f, predictors = 1:2)), c(2, 8))
})

test_that("thinning and the conditional sampler work", {
  set.seed(3)
  X <- matrix(rnorm(30 * 5), 30, 5)
  Y <- matrix(rnorm(60), 30, 2)
  f <- suppressMessages(mvbash(Y, X, n_iter = 50, burnin = 10, thin = 4, sampler = "conditional",
                               init = "empty"))
  expect_equal(length(f$draws$s2), 10)
  expect_output(print(f), "conditional sampler")
})

test_that("simulate_mvbash follows the paper's designs", {
  set.seed(1)
  s <- simulate_mvbash(scenario = "IV", q = 4)
  expect_equal(dim(s$X), c(500, 100))
  expect_length(s$causal, 10)
  expect_equal(length(unique(s$group[match(s$causal, colnames(s$X))])), 3)
  expect_true(all(s$X %in% 0:2))
  expect_true(all(rowSums(s$B != 0)[s$causal] >= 1))
  expect_true(all(vapply(names(s$subsets), function(j) {
    setequal(s$subsets[[j]], colnames(s$B)[s$B[j, ] != 0])
  }, logical(1))))
  s5 <- simulate_mvbash(scenario = "V", q = 3)
  expect_equal(dim(s5$X), c(300, 500))
  data(simulated_X, package = "mvbash", envir = environment())
  s0 <- simulate_mvbash(X = simulated_X, q = 2, n_causal = 2)
  expect_equal(dim(s0$Y), c(500, 2))
})

test_that("legacy wrappers are deprecated but work", {
  set.seed(3)
  X <- matrix(rnorm(30 * 4), 30, 4)
  Y <- matrix(rnorm(60), 30, 2)
  expect_warning(o <- f(X, Y, group = c(1, 1, 2, 2), A = c(1, 0, 0, 1), burnin = 10, niter = 20),
                 "deprecated")
  expect_s3_class(o, "mvbash")
  expect_warning(o2 <- f_extend(o, 10), "deprecated")
  expect_equal(length(o2$draws$s2), 30)
  expect_warning(expect_length(get_pips(o), 4), "deprecated")
  expect_warning(expect_equal(dim(pos_med(o)), c(4, 2)), "deprecated")
})

test_that("mcem_nu returns a tuned prior", {
  skip_on_cran()
  set.seed(1)
  sim <- simulate_mvbash(n = 200, group_sizes = c(5, 5, 5), q = 2, n_causal = 2, s2 = 0.1)
  em <- mcem_nu(sim$Y, sim$X, sim$group, rounds = 3, n_iter = 200, seed = 1)
  expect_s3_class(em$priors, "mvbash_priors")
  expect_true(em$nu > 0)
  expect_equal(em$priors$s2[2], em$nu)
})
