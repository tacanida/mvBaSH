# The C++ sampler must reproduce the plain-R reference sweep draw for draw.
# The reference recomputes residuals from X and Y, builds group precisions with
# Kronecker products and evaluates conditional indicator updates through the
# full log-likelihood, so agreement checks the incremental X'E bookkeeping and
# every algebraic shortcut in src/mvbash_kernels.cpp.

for (cl in 0:3) for (smp in c("collapsed", "conditional")) {
  for (mb in c(400L, 4L)) {
    test_that(sprintf("C++ sweep equals R reference (%s, max_block = %d, collapse = %d)",
                      smp, mb, cl), {
      sp <- small_problem()
      dat <- sp$dat
      pr <- sp$pr
      st <- mixed_state(dat, pr)
      for (rep in 1:8) {
        set.seed(100 + rep)
        oc <- cpp_sweeps(dat, st, pr, smp, max_block = mb, collapse = cl)$state
        set.seed(100 + rep)
        orf <- mvbash:::ref_sweep(dat$X, dat$Y, dat$AMAT, dat$group0, st, pr, smp, mb,
                                  collapse = cl)
        for (nm in names(orf)) {
          expect_equal(as.numeric(oc[[nm]]), as.numeric(orf[[nm]]), tolerance = 1e-8,
                       label = paste(smp, nm, "sweep", rep))
        }
        st <- oc
      }
    })
  }
}

test_that("collapsed hyperparameter steps leave B and X'E unchanged", {
  sp <- small_problem()
  st <- mixed_state(sp$dat, sp$pr)
  out <- cpp_sweeps(sp$dat, st, sp$pr, "collapsed", n = 200L, collapse = 3L)$state
  expect_equal(unname(out$W), unname(sp$dat$XtY - sp$dat$XtX %*% out$B), tolerance = 1e-8)
  z <- out$omega * (out$alpha[sp$dat$group0 + 1] * out$gamma)
  expect_equal(out$B, z * out$b)
})

test_that("running X'E stays equal to X'(Y - XB) over many iterations", {
  sp <- small_problem()
  st <- mixed_state(sp$dat, sp$pr)
  out <- cpp_sweeps(sp$dat, st, sp$pr, "collapsed", n = 300L)$state
  expect_equal(unname(out$W), unname(sp$dat$XtY - sp$dat$XtX %*% out$B), tolerance = 1e-8)
  z <- out$omega * (out$alpha[sp$dat$group0 + 1] * out$gamma)
  expect_equal(out$B, z * out$b)
})

# Pattern priors (section 2b): the C++ evaluates each pattern through the
# reduced |M| x |M| system of section 4.2b, the reference through the full
# q x q system, so agreement also checks that reduction.
pattern_problem <- function(pattern) {
  sp <- small_problem()
  sp$pr <- mvbash:::resolve_priors(mvbash_priors(pattern = pattern, size_conc = 1.5), 3, 2)
  sp
}

for (pat in c("independent", "size", "trait", "size_trait")) for (cl in c(0L, 1L, 3L)) for (mb in c(400L, 4L)) {
  test_that(sprintf("C++ sweep equals R reference (pattern = %s, collapse = %d, max_block = %d)",
                    pat, cl, mb), {
    sp <- pattern_problem(pat)
    dat <- sp$dat
    pr <- sp$pr
    st <- mixed_state(dat, pr)
    st$w <- c(0.5, 0.3, 0.2)
    st$pi_trait <- c(0.6, 0.15, 0.4)
    st$theta_trait <- c(0.7, -0.9, 0.1)
    for (rep in 1:8) {
      set.seed(200 + rep)
      oc <- cpp_sweeps(dat, st, pr, "collapsed", max_block = mb, collapse = cl)$state
      set.seed(200 + rep)
      orf <- mvbash:::ref_sweep(dat$X, dat$Y, dat$AMAT, dat$group0, st, pr, "collapsed", mb,
                                collapse = cl)
      for (nm in names(orf)) {
        expect_equal(as.numeric(oc[[nm]]), as.numeric(orf[[nm]]), tolerance = 1e-8,
                     label = paste(pat, nm, "sweep", rep))
      }
      st <- oc
    }
    z <- st$omega * (st$alpha[dat$group0 + 1] * st$gamma)
    expect_equal(st$B, z * st$b)
    expect_true(all(st$omega[st$gamma == 0, ] == 0))
    expect_equal(as.numeric(st$gamma), as.numeric(rowSums(st$omega) > 0))
  })
}

test_that("reduced pattern likelihood equals the full q x q one", {
  sp <- small_problem()
  st <- mixed_state(sp$dat, sp$pr)
  st$s2 <- 0.3
  q <- 3
  for (j in c(1, 4, 6)) {
    l <- mvbash:::pattern_lml_cpp(mvbash:::cpp_data(sp$dat), st, j)
    r <- st$W[j, ] + sp$dat$XtX[j, j] * st$B[j, ]
    full <- vapply(1:7, function(m) {
      z <- mvbash:::ref_bits(m, q)
      g <- mvbash:::ref_gauss(sp$dat$XtX[j, j] * st$Omega * outer(z, z) + st$Omega / st$s2,
                              z * as.numeric(st$Omega %*% r))
      mvbash:::ref_lml(g) + 0.5 * as.numeric(determinant(st$Omega / st$s2)$modulus)
    }, numeric(1))
    expect_equal(as.numeric(l), full, tolerance = 1e-10)
  }
})

test_that("Rao-Blackwellised pattern probabilities agree with pattern frequencies", {
  sp <- pattern_problem("size")
  st <- mixed_state(sp$dat, sp$pr)
  set.seed(4)
  out <- mvbash:::mvbash_run_cpp(mvbash:::cpp_data(sp$dat), st, sp$pr, 6000L, 1000L, 1L, 0L,
                                 400L, 100L, FALSE, FALSE, 3L)
  rb <- out$state$rb_sum / out$state$rb_n
  expect_equal(out$state$rb_n, 5000)
  expect_equal(rowSums(rb), rep(1, nrow(rb)), tolerance = 1e-10)
  N <- t(matrix(as.integer(out$draws$B != 0), 7 * 3))
  fr <- mvbash:::pattern_freq(mvbash:::pattern_codes(N, 1:7, 7, 3), 3)
  expect_lt(max(0.5 * rowSums(abs(rb - fr))), 0.05)
})

# Slab options (section 2c).
slab_problem <- function(slab, pattern) {
  sp <- small_problem()
  pri <- mvbash_priors(pattern = pattern, slab = slab)
  sp$pr <- mvbash:::slab_setup(mvbash:::resolve_priors(pri, 3, 2), sp$dat)
  sp
}

for (sl in c("diag", "mix")) for (pat in c("paper", "size")) for (cl in c(0L, 1L, 3L)) {
  for (mb in c(400L, 4L)) {
    test_that(sprintf("C++ sweep equals R reference (slab = %s, pattern = %s, collapse = %d, max_block = %d)",
                      sl, pat, cl, mb), {
      sp <- slab_problem(sl, pat)
      dat <- sp$dat
      pr <- sp$pr
      st <- mixed_state(dat, pr)
      st$lambda <- 0.35
      for (rep in 1:6) {
        set.seed(300 + rep)
        oc <- cpp_sweeps(dat, st, pr, "collapsed", max_block = mb, collapse = cl)$state
        set.seed(300 + rep)
        orf <- mvbash:::ref_sweep(dat$X, dat$Y, dat$AMAT, dat$group0, st, pr, "collapsed", mb,
                                  collapse = cl)
        for (nm in names(orf)) {
          expect_equal(as.numeric(oc[[nm]]), as.numeric(orf[[nm]]), tolerance = 1e-8,
                       label = paste(sl, pat, nm, "sweep", rep))
        }
        st <- oc
      }
      if (sl == "diag") expect_equal(st$lambda, 0.35)
      expect_true(st$lambda %in% pr$lambda_grid || sl == "diag")
    })
  }
}

test_that("C++ sweep equals R reference for the conditional sampler with slab = mix", {
  sp <- slab_problem("mix", "paper")
  st <- mixed_state(sp$dat, sp$pr)
  for (rep in 1:6) {
    set.seed(400 + rep)
    oc <- cpp_sweeps(sp$dat, st, sp$pr, "conditional", collapse = 3L)$state
    set.seed(400 + rep)
    orf <- mvbash:::ref_sweep(sp$dat$X, sp$dat$Y, sp$dat$AMAT, sp$dat$group0, st, sp$pr,
                              "conditional", collapse = 3L)
    for (nm in names(orf)) {
      expect_equal(as.numeric(oc[[nm]]), as.numeric(orf[[nm]]), tolerance = 1e-8,
                   label = paste("conditional mix", nm, "sweep", rep))
    }
    st <- oc
  }
})

# Single-trait pattern updates (section 4.2c).
for (pat in c("independent", "size", "trait", "size_trait")) for (sl in c("sigma", "mix")) for (cl in c(0L, 3L)) {
  for (mb in c(400L, 4L)) {
    test_that(sprintf("C++ sweep equals R reference (single updates, %s, slab = %s, collapse = %d, max_block = %d)",
                      pat, sl, cl, mb), {
      sp <- slab_problem(sl, pat)
      dat <- sp$dat
      pr <- sp$pr
      pr$size_conc <- 1.5
      st <- mixed_state(dat, pr)
      st$omega[st$gamma == 0, ] <- 0
      st$w <- c(0.5, 0.3, 0.2)
      st$pi_trait <- c(0.6, 0.15, 0.4)
      st$theta_trait <- c(0.7, -0.9, 0.1)
      st$lambda <- 0.35
      for (rep in 1:6) {
        set.seed(500 + rep)
        oc <- cpp_sweeps(dat, st, pr, "collapsed", max_block = mb, collapse = cl,
                         pattern_update = "single")$state
        set.seed(500 + rep)
        orf <- mvbash:::ref_sweep(dat$X, dat$Y, dat$AMAT, dat$group0, st, pr, "collapsed", mb,
                                  collapse = cl, pattern_update = "single")
        for (nm in names(orf)) {
          expect_equal(as.numeric(oc[[nm]]), as.numeric(orf[[nm]]), tolerance = 1e-8,
                       label = paste("single", pat, sl, nm, "sweep", rep))
        }
        st <- oc
      }
      expect_true(all(st$omega[st$gamma == 0, ] == 0))
      expect_equal(st$rb_n, 0)
    })
  }
}

test_that("single and joint pattern updates target the same pattern posterior", {
  sp <- pattern_problem("size")
  st <- mixed_state(sp$dat, sp$pr)
  run <- function(pu, seed) {
    set.seed(seed)
    out <- mvbash:::mvbash_run_cpp(mvbash:::cpp_data(sp$dat), st, sp$pr, 21000L, 1000L, 1L, 0L,
                                   400L, 100L, FALSE, FALSE, 3L, if (pu == "single") 1L else 0L)
    N <- t(matrix(as.integer(out$draws$B != 0), 7 * 3))
    mvbash:::pattern_freq(mvbash:::pattern_codes(N, 1:7, 7, 3), 3)
  }
  fs <- run("single", 6)
  fj <- run("joint", 7)
  expect_lt(max(0.5 * rowSums(abs(fs - fj))), 0.05)
})

# Trait rates (pattern = "trait"): the direct prior draw of section 4.2c and
# the zero-truncated Poisson-binomial size distribution.
test_that("trait-rate prior draws and size probabilities match p(M | z != 0)", {
  pt <- c(0.7, 0.1, 0.25)
  lp <- mvbash:::ref_pattern_logprior(3, NA, NA, 3, pt)
  expect_equal(sum(exp(lp)), 1, tolerance = 1e-12)
  set.seed(9)
  codes <- replicate(40000, sum(mvbash:::ref_prior_pattern_direct(3, NA, NA, 3, pt) * c(1, 2, 4)))
  expect_false(any(codes == 0))
  freq <- tabulate(codes, 7) / length(codes)
  expect_lt(max(abs(freq - exp(lp)) / sqrt(exp(lp) * (1 - exp(lp)) / length(codes))), 4)
  sz <- vapply(1:7, function(m) sum(mvbash:::ref_bits(m, 3)), numeric(1))
  expect_equal(mvbash:::ref_size_prob(3, NA, NA, 3, pt), as.numeric(tapply(exp(lp), sz, sum)))
})

# Size x trait weights (pattern = "size_trait").
test_that("size_trait prior draws match p(M | z != 0), and weights are only relative", {
  w <- c(0.2, 0.5, 0.1, 0.2)
  th <- c(1.2, -0.4, 0, -1.5)
  lp <- mvbash:::ref_pattern_logprior(4, NA, w, 4, th = th)
  expect_equal(sum(exp(lp)), 1, tolerance = 1e-12)
  sz <- vapply(1:15, function(m) sum(mvbash:::ref_bits(m, 4)), numeric(1))
  expect_equal(as.numeric(tapply(exp(lp), sz, sum)), w, tolerance = 1e-12)
  expect_equal(lp, mvbash:::ref_pattern_logprior(4, NA, w, 4, th = th + 3), tolerance = 1e-12)
  expect_equal(mvbash:::ref_pattern_logprior(4, NA, w, 4, th = rep(0, 4)),
               mvbash:::ref_pattern_logprior(2, NA, w, 4), tolerance = 1e-12)
  set.seed(4)
  codes <- replicate(40000, sum(mvbash:::ref_prior_pattern_direct(4, NA, w, 4, th = th) * 2^(0:3)))
  freq <- tabulate(codes, 15) / length(codes)
  expect_lt(max(abs(freq - exp(lp)) / sqrt(exp(lp) * (1 - exp(lp)) / length(codes))), 4.5)
})

test_that("Polya-Gamma draws have the PG(1, c) moments and match the R reference", {
  for (cc in c(0, 1.3, 6)) {
    set.seed(8)
    x <- mvbash:::rpg_cpp(1e5, cc)
    m <- if (cc == 0) 1 / 4 else tanh(cc / 2) / (2 * cc)
    v <- if (cc == 0) 1 / 24 else (sinh(cc) - cc) / (4 * cc^3 * cosh(cc / 2)^2)
    expect_lt(abs(mean(x) - m) / sqrt(v / 1e5), 4)
    expect_lt(abs(var(x) / v - 1), 0.03)
  }
  set.seed(5)
  a <- mvbash:::rpg_cpp(40, 0.9)
  set.seed(5)
  b <- replicate(40, mvbash:::ref_rpg1(0.9))
  expect_equal(a, b, tolerance = 1e-12)
})
