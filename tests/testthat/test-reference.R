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
