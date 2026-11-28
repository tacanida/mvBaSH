# Brute-force checks of the full conditionals (docs/derivations.md, section 4).

test_that("b_j | rest: precision and mean match finite differences of the log density", {
  set.seed(1)
  n <- 50; q <- 3; s2 <- 0.4
  x <- rnorm(n)
  R <- matrix(rnorm(n * q), n, q)
  Sig <- matrix(c(1, .7, .4, .7, 1, .6, .4, .6, 1), 3)
  Om <- solve(Sig)
  for (z in list(c(1, 0, 1), c(0, 1, 0), c(1, 1, 1), c(0, 0, 0))) {
    D <- diag(z)
    ld <- function(b) {
      E <- R - x %*% t(D %*% b)
      -0.5 * sum((E %*% Om) * E) - 0.5 * drop(t(b) %*% Om %*% b) / s2
    }
    h <- 1e-3
    H <- matrix(0, q, q)
    I <- diag(q) * h
    for (i in 1:q) for (j in 1:q) {
      H[i, j] <- (ld(I[, i] + I[, j]) - ld(I[, i] - I[, j]) - ld(-I[, i] + I[, j]) +
                    ld(-I[, i] - I[, j])) / (4 * h^2)
    }
    g0 <- vapply(1:q, function(i) (ld(I[, i]) - ld(-I[, i])) / (2 * h), numeric(1))
    P <- sum(x^2) * Om * outer(z, z) + Om / s2           # section 4.1
    hv <- z * as.numeric(Om %*% crossprod(R, x))
    expect_equal(-H, P, tolerance = 1e-5)
    expect_equal(solve(-H, g0), solve(P, hv), tolerance = 1e-5)
  }
})

test_that("the supplement's b covariance (S1.2) is wrong when traits are partly selected", {
  set.seed(1)
  n <- 50; q <- 3; s2 <- 0.4; z <- c(1, 0, 1)
  x <- rnorm(n)
  Sig <- matrix(c(1, .7, .4, .7, 1, .6, .4, .6, 1), 3)
  Om <- solve(Sig)
  cj <- sum(x^2)
  V_exact <- solve(cj * Om * outer(z, z) + Om / s2)
  f <- (1 / (1 + cj * s2))^(z / 2)
  V_supp <- s2 * outer(f, f) * Sig
  expect_gt(max(abs(V_exact - V_supp) / abs(V_exact)), 0.5)
  # ... and right when all traits are selected.
  z1 <- c(1, 1, 1)
  f1 <- (1 / (1 + cj * s2))^(z1 / 2)
  expect_equal(solve(cj * Om + Om / s2), s2 * outer(f1, f1) * Sig)
})

test_that("collapsed block marginal likelihood matches the Gaussian marginal of Y", {
  sp <- small_problem(n = 12, p = 5, q = 2, group = c(1, 1, 2, 3, 3))
  dat <- sp$dat
  st <- mixed_state(dat, sp$pr)
  st$s2 <- 0.3
  S <- c(1, 2)
  base <- dat$Y - dat$X[, -S] %*% st$B[-S, ]
  marg <- function(ZS) {
    V <- kronecker(st$Sigma, diag(dat$n))
    for (a in seq_along(S)) {
      Da <- diag(ZS[a, ], 2)
      V <- V + st$s2 * kronecker(Da %*% st$Sigma %*% Da, tcrossprod(dat$X[, S[a]]))
    }
    log_dmvnorm(as.vector(base), V)
  }
  Zs <- list(matrix(c(1, 1, 0, 1), 2, byrow = TRUE), matrix(c(1, 0, 0, 1), 2, byrow = TRUE),
             matrix(0, 2, 2), matrix(1, 2, 2))
  lml <- vapply(Zs, function(Z) mvbash:::block_lml_cpp(mvbash:::cpp_data(dat), st, S, Z), numeric(1))
  ref <- vapply(Zs, marg, numeric(1))
  expect_equal(lml - lml[3], ref - ref[3], tolerance = 1e-8)
})

test_that("probit latent variables are truncated, not folded, normals", {
  # One sweep of the probit layer with gamma = 1 and mean mu: chi | gamma = 1
  # must follow N(mu, 1) truncated to (0, Inf).
  sp <- small_problem()
  dat <- sp$dat
  dat$AMAT <- matrix(1, dat$p, 1)
  pr <- mvbash:::resolve_priors(mvbash_priors(d_var = c(1e-10, 1)), dat$q, 1)
  pr$d_mean <- -1
  st <- mixed_state(dat, pr)
  st$d <- -1
  draws <- replicate(400, {
    o <- cpp_sweeps(dat, st, pr, "collapsed")$state
    o$chi[o$gamma == 1]
  })
  x <- unlist(draws)
  expect_true(all(x > 0))
  # Mean of N(-1, 1) truncated to (0, Inf): -1 + phi(1) / (1 - Phi(1)).
  expect_equal(mean(x), -1 + dnorm(1) / pnorm(-1), tolerance = 0.03)
})
