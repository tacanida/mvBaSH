# Geweke (2004) "getting it right" test of the full Gibbs sweep.
#
# Marginal-conditional simulator: draw (theta, Y) from prior x likelihood.
# Successive-conditional simulator: alternate one Gibbs sweep theta | Y with a
# fresh Y | theta. Both target the same joint distribution, so test-function
# means must agree; an error in any full conditional shows up as a large
# z-score. A correlated Sigma prior and cross-trait test functions give the
# test power against the published b update (S1.2); the negative controls
# below confirm that it detects both errors fixed in version 2.0.

geweke_setup <- function(seed = 11) {
  set.seed(seed)
  n <- 12; p <- 6; q <- 2
  X <- scale(matrix(rnorm(n * p), n, p))
  X[, 2] <- X[, 1] * .7 + X[, 2] * .5
  group <- c(1, 1, 1, 2, 2, 3)
  A <- c(1, 0, 1, 0, 0, 1)
  dat <- mvbash:::prepare_data(matrix(rnorm(n * q), n, q), X, group, A, FALSE)
  dat$X <- X
  dat$XtX <- crossprod(X)
  pri <- mvbash_priors(s2 = c(6, 2), pi_alpha = c(2, 2), pi_omega = c(2, 2), d_mean = c(0, .5),
                       d_var = c(.5, .5), Sigma_df = q + 8,
                       Sigma_scale = 7 * matrix(c(1, .8, .8, 1), 2), pattern = "paper")
  list(dat = dat, pr = mvbash:::resolve_priors(pri, q, 2), n = n, p = p, q = q, X = X)
}

geweke_run <- function(g, sweep, M) {
  dat <- g$dat; pr <- g$pr; X <- g$X; n <- g$n; p <- g$p; q <- g$q
  G <- dat$G; g1 <- dat$group0 + 1; single <- tabulate(g1, G) == 1
  prior_draw <- function() {
    s2 <- 1 / rgamma(1, pr$s2[1], pr$s2[2])
    Sigma <- solve(rWishart(1, pr$Sigma_df, solve(pr$Sigma_scale))[, , 1])
    pa <- rbeta(1, 2, 2); po <- rbeta(1, 2, 2); d <- rnorm(2, pr$d_mean, sqrt(pr$d_var))
    pg <- pnorm(drop(dat$AMAT %*% d)); alpha <- rbinom(G, 1, pa); alpha[single] <- 1
    gamma <- rbinom(p, 1, pg); omega <- matrix(rbinom(p * q, 1, po), p, q)
    b <- matrix(rnorm(p * q), p, q) %*% chol(s2 * Sigma)
    list(b = b, B = omega * (alpha[g1] * gamma) * b, Sigma = Sigma, Omega = solve(Sigma),
         omega = omega, alpha = alpha, gamma = gamma, d = d, chi = rep(0, p), pi_gamma = pg,
         s2 = s2, pi_alpha = pa, pi_omega = po)
  }
  tf <- function(st) c(s2 = st$s2, pa = st$pi_alpha, po = st$pi_omega, d0 = st$d[1],
                       d1 = st$d[2], S11 = st$Sigma[1, 1], S12 = st$Sigma[1, 2],
                       z = mean(st$B != 0), al = sum(st$alpha), ga = sum(st$gamma),
                       B11 = st$B[1, 1], B11sq = st$B[1, 1]^2, b1x = st$b[1, 1] * st$b[1, 2],
                       b12sq = st$b[1, 2]^2, bxx = sum(st$b[, 1] * st$b[, 2]),
                       sumB2 = sum(st$B^2))
  mc <- t(replicate(M, tf(prior_draw())))
  st <- prior_draw()
  out <- matrix(NA, M, ncol(mc))
  for (i in seq_len(M)) {
    Y <- X %*% st$B + matrix(rnorm(n * q), n, q) %*% chol(st$Sigma)
    dat$Y <- Y; dat$XtY <- crossprod(X, Y); dat$YtY <- crossprod(Y)
    st$W <- dat$XtY - dat$XtX %*% st$B
    st <- sweep(dat, st, pr)
    out[i, ] <- tf(st)
  }
  bm_se <- function(x, nb = 50) {
    m <- matrix(x[seq_len(nb * (length(x) %/% nb))], ncol = nb)
    sd(colMeans(m)) / sqrt(nb)
  }
  z <- (colMeans(out) - colMeans(mc)) / sqrt(apply(mc, 2, var) / M + apply(out, 2, bm_se)^2)
  stats::setNames(z, colnames(mc))
}

test_that("Geweke test passes for the collapsed sampler", {
  skip_on_cran()
  g <- geweke_setup()
  z <- geweke_run(g, function(dat, st, pr) cpp_sweeps(dat, st, pr, "collapsed")$state, 30000)
  # 16 correlated statistics: allow |z| up to 3.5.
  expect_lt(max(abs(z)), 3.5, label = paste(names(z), round(z, 2), collapse = " "))
})

test_that("Geweke test passes with the large-group fallback of the collapsed sampler", {
  skip_on_cran()
  g <- geweke_setup(seed = 12)
  z <- geweke_run(g, function(dat, st, pr) cpp_sweeps(dat, st, pr, "collapsed", max_block = 2L)$state,
                  30000)
  expect_lt(max(abs(z)), 3.5, label = paste(names(z), round(z, 2), collapse = " "))
})

test_that("Geweke test passes with collapsed hyperparameter updates", {
  skip_on_cran()
  g <- geweke_setup(seed = 13)
  z <- geweke_run(g, function(dat, st, pr) cpp_sweeps(dat, st, pr, "collapsed", collapse = 3L)$state,
                  30000)
  expect_lt(max(abs(z)), 3.5, label = paste(names(z), round(z, 2), collapse = " "))
})

test_that("Geweke test passes with collapsed hyperparameters and the large-group fallback", {
  skip_on_cran()
  g <- geweke_setup(seed = 14)
  z <- geweke_run(g, function(dat, st, pr) cpp_sweeps(dat, st, pr, "collapsed", max_block = 2L,
                                                      collapse = 3L)$state, 30000)
  expect_lt(max(abs(z)), 3.5, label = paste(names(z), round(z, 2), collapse = " "))
})

test_that("Geweke test passes for the conditional sampler with collapsed hyperparameters", {
  skip_on_cran()
  g <- geweke_setup(seed = 15)
  z <- geweke_run(g, function(dat, st, pr) cpp_sweeps(dat, st, pr, "conditional", collapse = 3L)$state,
                  30000)
  expect_lt(max(abs(z)), 4, label = paste(names(z), round(z, 2), collapse = " "))
})

test_that("Geweke test detects the published b update and the folded probit draws", {
  skip_on_cran()
  g <- geweke_setup()
  ref <- function(variant) {
    function(dat, st, pr) mvbash:::ref_sweep(dat$X, dat$Y, dat$AMAT, dat$group0, st, pr,
                                             "collapsed", 400L, variant)
  }
  expect_gt(max(abs(geweke_run(g, ref("supp_b"), 20000))), 4)
  expect_gt(max(abs(geweke_run(g, ref("folded_chi"), 20000))), 4)
})

test_that("conditional and collapsed samplers agree on a fixed data set", {
  # The conditional (Kuo-Mallick) sampler mixes too slowly in the joint Geweke
  # chain for a sharp test, so compare its posterior with the collapsed one.
  skip_on_cran()
  g <- geweke_setup(seed = 5)
  dat <- g$dat
  set.seed(8)
  dat$Y <- g$X %*% cbind(c(1, 0, 0, 0, .8, 0), c(.7, 0, 0, 0, 0, 0)) +
    matrix(rnorm(g$n * g$q), g$n, g$q)
  dat$XtY <- crossprod(g$X, dat$Y); dat$YtY <- crossprod(dat$Y)
  summ <- function(o) c(s2 = mean(o$draws$s2), z = mean(o$draws$B != 0),
                        z11 = mean(o$draws$B[1, 1, ] != 0), z51 = mean(o$draws$B[5, 1, ] != 0),
                        B11 = mean(o$draws$B[1, 1, ]), S11 = mean(o$draws$Sigma[1, 1, ]))
  res <- lapply(0:1, function(smp) {
    t(vapply(1:4, function(ch) {
      st <- mvbash:::init_state(dat, g$pr, "full")
      summ(mvbash:::mvbash_run_cpp(mvbash:::cpp_data(dat), st, g$pr, 52000L, 2000L, 1L, smp,
                                   400L, 100L, FALSE, FALSE))
    }, numeric(6)))
  })
  z <- (colMeans(res[[1]]) - colMeans(res[[2]])) /
    sqrt(apply(res[[1]], 2, var) / 4 + apply(res[[2]], 2, var) / 4 + 1e-12)
  expect_lt(max(abs(z)), 5, label = paste(names(z), round(z, 2), collapse = " "))
  expect_lt(max(abs(colMeans(res[[1]]) - colMeans(res[[2]]))), 0.03)
})

# Geweke test for the pattern priors (section 2b). The prior draw follows the
# pattern model: gamma_j ~ Ber(pi_gamma_j), and an included predictor draws its
# pattern from p(M | z != 0).
geweke_pattern <- function(pattern, seed, M = 30000, max_block = 400L, slab = "sigma",
                           sampler = "collapsed", pattern_update = "joint") {
  g <- geweke_setup(seed)
  g$pr$pattern <- match(pattern, c("paper", "independent", "size", "trait", "size_trait")) - 1L
  g$pr$trait_sd <- 0.8
  g$pr$size_conc <- 1.5
  # Slab (section 2c) with a fixed S_Y, as the sampler treats it.
  g$pr$slab <- match(slab, c("sigma", "diag", "mix")) - 1L
  g$pr$slab_cov <- matrix(c(4, 1.5, 1.5, 3), 2)
  g$pr$lambda_grid <- seq(0, 1, length.out = 21)
  slab_U <- function(lam) {
    D <- diag(diag(g$pr$slab_cov))
    if (slab == "diag") D else (1 - lam) * D + lam * g$pr$slab_cov
  }
  dat <- g$dat; pr <- g$pr; X <- g$X; n <- g$n; p <- g$p; q <- g$q
  G <- dat$G; g1 <- dat$group0 + 1; single <- tabulate(g1, G) == 1
  prior_draw <- function() {
    s2 <- 1 / rgamma(1, pr$s2[1], pr$s2[2])
    Sigma <- solve(rWishart(1, pr$Sigma_df, solve(pr$Sigma_scale))[, , 1])
    pa <- rbeta(1, 2, 2); d <- rnorm(2, pr$d_mean, sqrt(pr$d_var))
    pg <- pnorm(drop(dat$AMAT %*% d)); alpha <- rbinom(G, 1, pa); alpha[single] <- 1
    gamma <- rbinom(p, 1, pg)
    lambda <- if (slab == "mix") sample(pr$lambda_grid, 1) else 1  # a parameter only for "mix"
    pt <- rep(0.5, q)
    th <- rep(0, q)
    if (pattern == "paper") {
      po <- rbeta(1, 2, 2); w <- rep(1 / q, q)
    } else if (pattern == "size_trait") {
      w <- rgamma(q, pr$size_conc); w <- w / sum(w); po <- sum(seq_len(q) * w) / q
      th <- rnorm(q, 0, pr$trait_sd)
      lp <- exp(mvbash:::ref_pattern_logprior(4, NA, w, q, th = th))
      pat <- function() mvbash:::ref_bits(sample.int(2^q - 1, 1, prob = lp), q)
    } else if (pattern == "trait") {
      pt <- rbeta(q, 2, 2); po <- mean(pt); w <- rep(1 / q, q)
      pat <- function() repeat { z <- rbinom(q, 1, pt); if (any(z == 1)) return(z) }
    } else if (pattern == "independent") {
      po <- rbeta(1, 2, 2); w <- rep(1 / q, q)
      pat <- function() repeat { z <- rbinom(q, 1, po); if (any(z == 1)) return(z) }
    } else {
      w <- rgamma(q, pr$size_conc); w <- w / sum(w); po <- sum(seq_len(q) * w) / q
      pat <- function() { z <- rep(0, q); z[sample.int(q, sample.int(q, 1, prob = w))] <- 1; z }
    }
    if (pattern == "paper") {
      omega <- matrix(rbinom(p * q, 1, po), p, q)
    } else {
      omega <- matrix(0, p, q)
      for (j in which(gamma == 1)) omega[j, ] <- pat()
    }
    U <- if (slab == "sigma") Sigma else slab_U(lambda)
    b <- matrix(rnorm(p * q), p, q) %*% chol(s2 * U)
    list(b = b, B = omega * (alpha[g1] * gamma) * b, Sigma = Sigma, Omega = solve(Sigma),
         omega = omega, alpha = alpha, gamma = gamma, d = d, chi = rep(0, p), pi_gamma = pg,
         s2 = s2, pi_alpha = pa, pi_omega = po, lambda = lambda, w = w, pi_trait = pt,
         theta_trait = th)
  }
  tf <- function(st) c(s2 = st$s2, pa = st$pi_alpha, po = st$pi_omega, w1 = st$w[1],
                       pt1 = st$pi_trait[1], pt2 = st$pi_trait[2],
                       th1 = st$theta_trait[1], thd = st$theta_trait[1] - st$theta_trait[2],
                       t1 = sum(st$omega[, 1]), t2 = sum(st$omega[, 2]),
                       lam = st$lambda, S11 = st$Sigma[1, 1],
                       d0 = st$d[1], d1 = st$d[2], S12 = st$Sigma[1, 2],
                       z = mean(st$B != 0), al = sum(st$alpha), ga = sum(st$gamma),
                       full = sum(rowSums(st$omega) == q), B11 = st$B[1, 1],
                       B11sq = st$B[1, 1]^2, bxx = sum(st$b[, 1] * st$b[, 2]),
                       sumB2 = sum(st$B^2))
  mc <- t(replicate(M, tf(prior_draw())))
  st <- prior_draw()
  out <- matrix(NA, M, ncol(mc))
  for (i in seq_len(M)) {
    Y <- X %*% st$B + matrix(rnorm(n * q), n, q) %*% chol(st$Sigma)
    dat$Y <- Y; dat$XtY <- crossprod(X, Y); dat$YtY <- crossprod(Y)
    st$W <- dat$XtY - dat$XtX %*% st$B
    st <- cpp_sweeps(dat, st, pr, sampler, max_block = max_block, collapse = 3L,
                     pattern_update = pattern_update)$state
    out[i, ] <- tf(st)
  }
  bm_se <- function(x, nb = 50) {
    m <- matrix(x[seq_len(nb * (length(x) %/% nb))], ncol = nb)
    sd(colMeans(m)) / sqrt(nb)
  }
  z <- (colMeans(out) - colMeans(mc)) / sqrt(apply(mc, 2, var) / M + apply(out, 2, bm_se)^2)
  z[is.finite(z)]
}

test_that("Geweke test passes for the independent pattern prior", {
  skip_on_cran()
  z <- geweke_pattern("independent", 21)
  expect_lt(max(abs(z)), 3.5, label = paste(names(z), round(z, 2), collapse = " "))
})

test_that("Geweke test passes for the size pattern prior", {
  skip_on_cran()
  z <- geweke_pattern("size", 22)
  expect_lt(max(abs(z)), 3.5, label = paste(names(z), round(z, 2), collapse = " "))
})

test_that("Geweke test passes for the size pattern prior with the large-group fallback", {
  skip_on_cran()
  z <- geweke_pattern("size", 23, max_block = 2L)
  expect_lt(max(abs(z)), 3.5, label = paste(names(z), round(z, 2), collapse = " "))
})

# The paper's pattern prior mixes slowly in these short joint chains; with
# 30000 sweeps the batch-means SE understates the error and max |z| wanders to
# about 3.4 for some seeds without growing with the chain length (seed 31:
# 3.46 at 30000, 1.35 at 90000). Hence the longer chains.
test_that("Geweke test passes for slab = diag (paper pattern)", {
  skip_on_cran()
  z <- geweke_pattern("paper", 31, M = 90000, slab = "diag")
  expect_lt(max(abs(z)), 3.5, label = paste(names(z), round(z, 2), collapse = " "))
})

test_that("Geweke test passes for slab = mix (paper pattern)", {
  skip_on_cran()
  z <- geweke_pattern("paper", 32, M = 90000, slab = "mix")
  expect_lt(max(abs(z)), 3.5, label = paste(names(z), round(z, 2), collapse = " "))
})

test_that("Geweke test passes for slab = mix with the size prior and the large-group fallback", {
  skip_on_cran()
  z <- geweke_pattern("size", 33, slab = "mix", max_block = 2L)
  expect_lt(max(abs(z)), 3.5, label = paste(names(z), round(z, 2), collapse = " "))
})

test_that("Geweke test passes for single-trait updates under the size prior", {
  skip_on_cran()
  z <- geweke_pattern("size", 41, pattern_update = "single")
  expect_lt(max(abs(z)), 3.5, label = paste(names(z), round(z, 2), collapse = " "))
})

test_that("Geweke test passes for single-trait updates, independent prior, mix slab, fallback", {
  skip_on_cran()
  z <- geweke_pattern("independent", 42, max_block = 2L, slab = "mix", pattern_update = "single")
  expect_lt(max(abs(z)), 3.5, label = paste(names(z), round(z, 2), collapse = " "))
})

test_that("Geweke test passes for the trait-rate pattern prior", {
  skip_on_cran()
  z <- geweke_pattern("trait", 51)
  expect_lt(max(abs(z)), 3.5, label = paste(names(z), round(z, 2), collapse = " "))
})

test_that("Geweke test passes for the trait-rate prior, single updates, large-group fallback", {
  skip_on_cran()
  z <- geweke_pattern("trait", 52, pattern_update = "single", max_block = 2L)
  expect_lt(max(abs(z)), 3.5, label = paste(names(z), round(z, 2), collapse = " "))
})

test_that("Geweke test passes for the size_trait pattern prior", {
  skip_on_cran()
  z <- geweke_pattern("size_trait", 61)
  expect_lt(max(abs(z)), 3.5, label = paste(names(z), round(z, 2), collapse = " "))
})

test_that("Geweke test passes for size_trait, single updates, large-group fallback", {
  skip_on_cran()
  z <- geweke_pattern("size_trait", 62, pattern_update = "single", max_block = 2L)
  expect_lt(max(abs(z)), 3.5, label = paste(names(z), round(z, 2), collapse = " "))
})
