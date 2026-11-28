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

test_that("thinning and the conditional sampler work", {
  set.seed(3)
  X <- matrix(rnorm(30 * 5), 30, 5)
  Y <- matrix(rnorm(60), 30, 2)
  f <- mvbash(Y, X, n_iter = 50, burnin = 10, thin = 4, sampler = "conditional", init = "empty")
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
