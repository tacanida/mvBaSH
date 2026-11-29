# Small problems shared by the tests.

small_problem <- function(seed = 3, n = 40, p = 7, q = 3, group = c(1, 1, 1, 2, 2, 3, 4)) {
  set.seed(seed)
  X <- matrix(rnorm(n * p), n, p)
  X[, 2] <- X[, 1] + 0.4 * rnorm(n)
  B <- matrix(0, p, q)
  B[1, ] <- rep(c(1, 0, 0.8), length.out = q)
  B[min(5, p), min(2, q)] <- -1
  Sig <- matrix(0.6, q, q) + diag(0.4, q)
  Y <- X %*% B + matrix(rnorm(n * q), n, q) %*% chol(Sig)
  A <- rbinom(p, 1, 0.4)
  dat <- mvbash:::prepare_data(Y, X, group, A, TRUE)
  pr <- mvbash:::resolve_priors(mvbash_priors(pattern = "paper"), q, 2)
  list(dat = dat, pr = pr)
}

# A state with mixed indicators (some rows partly selected).
mixed_state <- function(dat, pr) {
  st <- mvbash:::init_state(dat, pr, "full")
  st$omega[1, 2] <- 0
  st$omega[3, 1] <- 0
  st$gamma[4] <- 0
  st$b <- st$b + 0.1
  st$B <- st$omega * (st$alpha[dat$group0 + 1] * st$gamma) * st$b
  st$W <- dat$XtY - dat$XtX %*% st$B
  st
}

cpp_sweeps <- function(dat, st, pr, sampler, n = 1L, max_block = 400L, collapse = 0L,
                       pattern_update = "joint") {
  mvbash:::mvbash_run_cpp(mvbash:::cpp_data(dat), st, pr, as.integer(n), 0L, 1L,
                          if (sampler == "collapsed") 0L else 1L, as.integer(max_block), 0L,
                          FALSE, FALSE, as.integer(collapse),
                          if (pattern_update == "single") 1L else 0L)
}

log_dmvnorm <- function(x, S) {
  U <- chol(S)
  z <- backsolve(U, x, transpose = TRUE)
  -0.5 * sum(z^2) - sum(log(diag(U))) - 0.5 * length(x) * log(2 * pi)
}
