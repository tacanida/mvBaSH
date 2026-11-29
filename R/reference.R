# Reference implementation of one Gibbs sweep in plain R.
#
# This is written for clarity, not speed. It recomputes every residual from X and Y
# directly (no running X'E), builds the group precision with Kronecker
# products, and evaluates the conditional indicator updates through the full
# log-likelihood tr(E Omega E'). It draws random numbers in exactly the same
# order as src/mvbash_kernels.cpp. From the same seed, one sweep of each must
# therefore agree to rounding error; tests/testthat/test-reference.R checks this.
# It is not used by mvbash() itself.

ref_logit <- function(p) log(p) - log1p(-p)

ref_bern <- function(lo) as.integer(stats::runif(1) < stats::plogis(lo))

ref_gauss <- function(P, h) {
  U <- chol(P)
  y <- backsolve(U, h, transpose = TRUE)
  list(U = U, mean = backsolve(U, y), quad = sum(y^2), logdet = 2 * sum(log(diag(U))))
}

ref_lml <- function(g) 0.5 * g$quad - 0.5 * g$logdet

ref_draw <- function(g) g$mean + backsolve(g$U, stats::rnorm(nrow(g$U)))

ref_bits <- function(m, q) as.numeric(bitwAnd(m, 2^(seq_len(q) - 1)) > 0)

# log p(M | z != 0) for the non-empty patterns M = 1..2^q - 1 (section 2b).
ref_pattern_logprior <- function(pattern, pi_omega, w, q, pt = NULL, th = NULL) {
  if (pattern == 4) {
    le <- ref_log_esym(th)
    return(vapply(seq_len(2^q - 1), function(m) {
      z <- ref_bits(m, q)
      k <- sum(z)
      log(w[k]) + sum(z * th) - le[k + 1]
    }, numeric(1)))
  }
  if (pattern == 3) {
    lz <- log(1 - prod(1 - pt))
    return(vapply(seq_len(2^q - 1), function(m) {
      z <- ref_bits(m, q)
      sum(z * log(pt) + (1 - z) * log1p(-pt)) - lz
    }, numeric(1)))
  }
  k <- vapply(seq_len(2^q - 1), function(m) sum(ref_bits(m, q)), numeric(1))
  if (pattern == 1) {
    k * log(pi_omega) + (q - k) * log1p(-pi_omega) - log(1 - (1 - pi_omega)^q)
  } else {
    log(w[k]) - lchoose(q, k)
  }
}

# P(|z| = k | z != 0), k = 1..q.
ref_size_prob <- function(pattern, pi_omega, w, q, pt = NULL) {
  if (pattern == 2 || pattern == 4) return(w)
  if (pattern == 3) {
    lp <- ref_pattern_logprior(3, NA, NA, q, pt)
    k <- vapply(seq_len(2^q - 1), function(m) sum(ref_bits(m, q)), numeric(1))
    return(vapply(seq_len(q), function(s) sum(exp(lp[k == s])), numeric(1)))
  }
  k <- seq_len(q)
  exp(lchoose(q, k) + k * log(pi_omega) + (q - k) * log1p(-pi_omega) - log(1 - (1 - pi_omega)^q))
}

# A pattern from p(M | z != 0) without enumeration (section 4.2c): the size,
# then a uniformly random subset, in the uniform order of the C++.
ref_prior_pattern_direct <- function(pattern, pi_omega, w, q, pt = NULL, th = NULL) {
  if (pattern == 3) {
    # Trait by trait: before the first trait is in, trait k is in with
    # probability p_k / (1 - prod_{l >= k} (1 - p_l)).
    z <- rep(0, q)
    for (k in seq_len(q)) {
      pk <- if (any(z == 1)) pt[k] else pt[k] / (1 - prod(1 - pt[k:q]))
      if (stats::runif(1) < pk) z[k] <- 1
    }
    return(z)
  }
  u <- stats::runif(1)
  k <- which(u < cumsum(ref_size_prob(pattern, pi_omega, w, q)))[1]
  if (is.na(k)) k <- q
  if (pattern == 4) {
    # Which k traits, trait by trait: P(in) = lambda_i e_{r-1}(later) / e_r(i and later).
    l <- exp(th - max(th))
    es <- function(v, r) if (r == 0) 1 else if (r > length(v)) 0 else
      sum(apply(utils::combn(length(v), r), 2, function(ix) prod(v[ix])))
    z <- rep(0, q)
    r <- k
    for (i in seq_len(q)) {
      rest <- l[-seq_len(i)]
      pin <- if (r == 0) 0 else l[i] * es(rest, r - 1) / es(l[i:q], r)
      if (stats::runif(1) < pin) {
        z[i] <- 1
        r <- r - 1
      }
    }
    return(z)
  }
  pool <- seq_len(q)
  z <- rep(0, q)
  for (i in seq_len(k) - 1) {
    r <- min(floor(stats::runif(1) * (q - i)), q - i - 1)
    z[pool[r + 1]] <- 1
    pool <- pool[-(r + 1)]
  }
  z
}

# log e_r(exp(theta)), r = 0..length(theta), by brute force over subsets.
ref_log_esym <- function(theta) {
  n <- length(theta)
  l <- exp(theta)
  c(0, vapply(seq_len(n), function(r) {
    log(sum(apply(utils::combn(n, r), 2, function(ix) prod(l[ix]))))
  }, numeric(1)))
}

# PG(1, c) by Devroye's method (Polson, Scott and Windle, 2013), drawing
# random numbers in the order of rpg1() in the C++.
ref_rpg1 <- function(c) {
  tt <- 0.64
  coef <- function(n, x) {
    k <- n + 0.5
    if (x > tt) pi * k * exp(-0.5 * k^2 * pi^2 * x) else (2 / (pi * x))^1.5 * pi * k * exp(-2 * k^2 / x)
  }
  z <- abs(c) / 2
  K <- pi^2 / 8 + z^2 / 2
  p <- pi / (2 * K) * exp(-K * tt)
  rt <- sqrt(1 / tt)
  pig <- stats::pnorm(rt * (tt * z - 1)) + exp(2 * z + stats::pnorm(-rt * (tt * z + 1), log.p = TRUE))
  qq <- 2 * exp(-z) * pig
  rtig <- function() {
    x <- tt + 1
    if (z < 1 / tt) {
      alpha <- 0
      while (stats::runif(1) > alpha) {
        repeat {
          e1 <- stats::rexp(1)
          e2 <- stats::rexp(1)
          if (!(e1^2 > 2 * e2 / tt)) break
        }
        x <- tt / (1 + tt * e1)^2
        alpha <- exp(-0.5 * z^2 * x)
      }
    } else {
      mu <- 1 / z
      while (x > tt) {
        y <- stats::rnorm(1)^2
        x <- mu + 0.5 * mu^2 * y - 0.5 * mu * sqrt(4 * mu * y + (mu * y)^2)
        if (stats::runif(1) > mu / (mu + x)) x <- mu^2 / x
      }
    }
    x
  }
  repeat {
    x <- if (stats::runif(1) < p / (p + qq)) tt + stats::rexp(1) / K else rtig()
    s <- coef(0, x)
    y <- stats::runif(1) * s
    n <- 0
    repeat {
      n <- n + 1
      if (n %% 2 == 1) {
        s <- s - coef(n, x)
        if (y <= s) return(0.25 * x)
      } else {
        s <- s + coef(n, x)
        if (y > s) break
      }
    }
  }
}

# Inverse-CDF categorical draw with one uniform; returns the 0-based index.
ref_categorical <- function(prob) {
  u <- stats::runif(1)
  m <- which(u < cumsum(prob))[1]
  if (is.na(m)) length(prob) - 1L else m - 1L
}

# Full Gaussian log-likelihood of Y given B and Sigma (up to a constant).
ref_loglik_B <- function(X, Y, B, Omega) {
  E <- Y - X %*% B
  -0.5 * sum((E %*% Omega) * E)
}

# x_S' (Y - X_{-S} B_{-S}) for a set of rows S.
ref_partial_resid <- function(X, Y, B, S) {
  crossprod(X[, S, drop = FALSE], Y - X[, -S, drop = FALSE] %*% B[-S, , drop = FALSE])
}

# Joint precision and linear term of vec_row(b_S) given Z_S (section 4.3).
ref_group_system <- function(X, Y, B, S, ZS, Omega, s2, Uinv = Omega) {
  m <- length(S)
  RS <- ref_partial_resid(X, Y, B, S)
  zv <- as.vector(t(ZS))
  P <- kronecker(crossprod(X[, S, drop = FALSE]), Omega) * outer(zv, zv) +
    kronecker(diag(m), Uinv / s2)
  h <- zv * as.vector(t(RS %*% Omega))
  ref_gauss(P, h)
}

# `variant` re-introduces the errors of the published supplement / original code
# so that the tests can show the Geweke test detects them (negative controls):
# "supp_b" draws b_j from equation (S1.2) and "folded_chi" draws the probit
# latent variables from a folded instead of a truncated normal. `collapse` is
# the bit mask of mvbash_run_cpp() (1 = s2, 2 = probit and pi_omega with the
# variables that do not enter the likelihood integrated out).
ref_sweep <- function(X, Y, AMAT, group0, st, pr, sampler = c("collapsed", "conditional"),
                      max_block = 400L, variant = c("exact", "supp_b", "folded_chi"),
                      collapse = 0L, pattern_update = c("joint", "single")) {
  pattern_update <- match.arg(pattern_update)
  one_trait <- pattern_update == "single"
  sampler <- match.arg(sampler)
  variant <- match.arg(variant)
  Sig <- st$Sigma
  # Row draw of b_j given z_j: exact (section 4.1) or equation (S1.2).
  draw_row <- function(z, r, cj, Om, s2) {
    if (variant != "supp_b") {
      return(ref_draw(ref_gauss(cj * Om * outer(z, z) + Uinv / s2, z * as.numeric(Om %*% r))))
    }
    f <- (1 / (1 + cj * s2))^(z / 2)
    V <- s2 * outer(f, f) * Sig
    as.numeric(z * r / (cj + 1 / s2) + crossprod(chol(V), stats::rnorm(length(z))))
  }
  n <- nrow(X)
  p <- ncol(X)
  q <- ncol(Y)
  G <- max(group0) + 1L
  members <- lapply(seq_len(G), function(k) which(group0 == k - 1L))
  single <- lengths(members) == 1
  b <- st$b
  B <- st$B
  Om <- st$Omega
  s2 <- st$s2
  alpha <- st$alpha
  gamma <- st$gamma
  omega <- st$omega
  pattern <- if (is.null(pr$pattern)) 0L else pr$pattern
  # Slab (section 2c): b_j ~ N(0, s2 U); Uinv / s2 is the prior precision.
  slab <- if (is.null(pr$slab)) 0L else pr$slab
  slab_U <- function(lam) {
    D <- diag(diag(pr$slab_cov), q)
    if (slab == 1) D else (1 - lam) * D + lam * pr$slab_cov
  }
  lambda <- if (is.null(st$lambda)) 1 else st$lambda
  Ush <- if (slab == 0) Sig else slab_U(lambda)
  Uinv <- if (slab == 0) st$Omega else solve(Ush)
  w <- if (is.null(st$w)) rep(1 / q, q) else st$w
  pt <- if (is.null(st$pi_trait)) rep(st$pi_omega, q) else st$pi_trait
  th <- if (is.null(st$theta_trait)) rep(0, q) else st$theta_trait
  if (pattern > 0) {
    if (sampler != "collapsed") stop("Pattern priors need the collapsed sampler.")
    lprior <- ref_pattern_logprior(pattern, st$pi_omega, w, q, pt, th)
  }

  if (sampler == "collapsed") {
    lml0 <- -0.5 * (as.numeric(determinant(Uinv)$modulus) - q * log(s2))
    Uprior <- chol(Uinv / s2)
    for (k in seq_len(G)) {
      if (single[k]) next
      S <- members[[k]]
      m <- length(S)
      ZS <- omega[S, , drop = FALSE] * gamma[S]
      if (m * q > max_block) {
        Bon <- ZS * b[S, , drop = FALSE]
        B1 <- B; B1[S, ] <- Bon
        B0 <- B; B0[S, ] <- 0
        lo <- ref_logit(st$pi_alpha) + ref_loglik_B(X, Y, B1, Om) - ref_loglik_B(X, Y, B0, Om)
        alpha[k] <- ref_bern(lo)
        B[S, ] <- alpha[k] * Bon
        next
      }
      g <- ref_group_system(X, Y, B, S, ZS, Om, s2, Uinv)
      alpha[k] <- ref_bern(ref_logit(st$pi_alpha) + ref_lml(g) - m * lml0)
      if (alpha[k] == 1) {
        b[S, ] <- matrix(ref_draw(g), m, q, byrow = TRUE)
        B[S, ] <- ZS * b[S, , drop = FALSE]
      } else {
        for (a in seq_len(m)) b[S[a], ] <- backsolve(Uprior, stats::rnorm(q))
        B[S, ] <- 0
      }
    }
    for (j in seq_len(p)) {
      aj <- alpha[group0[j] + 1L]
      r <- as.numeric(ref_partial_resid(X, Y, B, j))
      cj <- sum(X[, j]^2)
      sys <- function(z) ref_gauss(cj * Om * outer(z, z) + Uinv / s2, z * as.numeric(Om %*% r))
      om <- omega[j, ]
      if (pattern > 0 && one_trait) {
        # Section 4.2c: one trait at a time; the empty pattern is "excluded".
        if (aj == 0) {
          gamma[j] <- ref_bern(ref_logit(st$pi_gamma[j]))
          om <- rep(0, q)
          if (gamma[j] == 1) om <- ref_prior_pattern_direct(pattern, st$pi_omega, w, q, pt, th)
        } else {
          pg <- st$pi_gamma[j]
          lpr <- function(z) {
            k <- sum(z)
            if (k == 0) log1p(-pg) else log(pg) + lprior[sum(z * 2^(seq_len(q) - 1))]
          }
          lml <- function(z) if (sum(z) == 0) 0 else ref_lml(sys(z)) - lml0
          zc <- gamma[j] * om
          for (k in seq_len(q)) {
            z1 <- zc; z1[k] <- 1
            z0 <- zc; z0[k] <- 0
            zc[k] <- ref_bern(lpr(z1) + lml(z1) - lpr(z0) - lml(z0))
          }
          gamma[j] <- as.numeric(sum(zc) > 0)
          om <- zc
        }
      } else if (pattern > 0) {
        # Section 4.2b, through the full q x q system as a check on the C++.
        if (aj == 0) {
          gamma[j] <- ref_bern(ref_logit(st$pi_gamma[j]))
          om <- rep(0, q)
          if (gamma[j] == 1) om <- ref_bits(ref_categorical(c(0, exp(lprior))), q)
        } else {
          pg <- st$pi_gamma[j]
          lw <- c(log1p(-pg), vapply(seq_len(2^q - 1), function(m) {
            log(pg) + lprior[m] + ref_lml(sys(ref_bits(m, q))) - lml0
          }, numeric(1)))
          pw <- exp(lw - max(lw))
          m <- ref_categorical(pw / sum(pw))
          gamma[j] <- as.numeric(m > 0)
          om <- ref_bits(m, q)
        }
      } else if (aj == 0) {
        gamma[j] <- ref_bern(ref_logit(st$pi_gamma[j]))
        for (k in seq_len(q)) om[k] <- ref_bern(ref_logit(st$pi_omega))
      } else {
        gamma[j] <- ref_bern(ref_logit(st$pi_gamma[j]) + ref_lml(sys(om)) - lml0)
        if (gamma[j] == 0) {
          for (k in seq_len(q)) om[k] <- ref_bern(ref_logit(st$pi_omega))
        } else {
          for (k in seq_len(q)) {
            z1 <- om; z1[k] <- 1
            z0 <- om; z0[k] <- 0
            om[k] <- ref_bern(ref_logit(st$pi_omega) + ref_lml(sys(z1)) - ref_lml(sys(z0)))
          }
        }
      }
      omega[j, ] <- om
      z <- aj * gamma[j] * om
      b[j, ] <- draw_row(z, r, cj, Om, s2)
      B[j, ] <- z * b[j, ]
    }
  } else {
    for (j in seq_len(p)) {
      z <- alpha[group0[j] + 1L] * gamma[j] * omega[j, ]
      r <- as.numeric(ref_partial_resid(X, Y, B, j))
      cj <- sum(X[, j]^2)
      b[j, ] <- draw_row(z, r, cj, Om, s2)
      B[j, ] <- z * b[j, ]
    }
    for (k in seq_len(G)) {
      if (single[k]) next
      S <- members[[k]]
      Bon <- omega[S, , drop = FALSE] * gamma[S] * b[S, , drop = FALSE]
      B1 <- B; B1[S, ] <- Bon
      B0 <- B; B0[S, ] <- 0
      lo <- ref_logit(st$pi_alpha) + ref_loglik_B(X, Y, B1, Om) - ref_loglik_B(X, Y, B0, Om)
      alpha[k] <- ref_bern(lo)
      B[S, ] <- alpha[k] * Bon
    }
    for (j in seq_len(p)) {
      Bon <- alpha[group0[j] + 1L] * omega[j, ] * b[j, ]
      B1 <- B; B1[j, ] <- Bon
      B0 <- B; B0[j, ] <- 0
      lo <- ref_logit(st$pi_gamma[j]) + ref_loglik_B(X, Y, B1, Om) - ref_loglik_B(X, Y, B0, Om)
      gamma[j] <- ref_bern(lo)
      B[j, ] <- gamma[j] * Bon
    }
    for (j in seq_len(p)) {
      ag <- alpha[group0[j] + 1L] * gamma[j]
      for (k in seq_len(q)) {
        B1 <- B; B1[j, k] <- ag * b[j, k]
        B0 <- B; B0[j, k] <- 0
        lo <- ref_logit(st$pi_omega) + ref_loglik_B(X, Y, B1, Om) - ref_loglik_B(X, Y, B0, Om)
        omega[j, k] <- ref_bern(lo)
        B[j, k] <- omega[j, k] * ag * b[j, k]
      }
    }
  }

  Z <- omega * (alpha[group0 + 1L] * gamma)
  # Inactive cells of b from their prior given the active ones (section 4.5b).
  redraw_inactive <- function(b) {
    for (j in seq_len(p)) {
      M <- which(Z[j, ] != 0)
      I <- which(Z[j, ] == 0)
      if (!length(I)) next
      if (!length(M)) {
        b[j, ] <- backsolve(chol(Uinv / s2), stats::rnorm(q))
        next
      }
      OII <- Uinv[I, I, drop = FALSE]
      mean <- -solve(OII, Uinv[I, M, drop = FALSE] %*% b[j, M])
      b[j, I] <- as.numeric(mean) + backsolve(chol(OII / s2), stats::rnorm(length(I)))
    }
    b
  }
  if (bitwAnd(collapse, 1L)) {
    # (s2, b_inactive) as one block (section 4.5b).
    nact <- sum(Z != 0)
    quad <- 0
    for (j in seq_len(p)) {
      M <- which(Z[j, ] != 0)
      if (length(M)) quad <- quad + sum(b[j, M] * solve(Ush[M, M, drop = FALSE], b[j, M]))
    }
    s2 <- 1 / stats::rgamma(1, pr$s2[1] + 0.5 * nact, rate = pr$s2[2] + 0.5 * quad)
    b <- redraw_inactive(b)
  } else {
    # s2 (section 4.5).
    s2 <- 1 / stats::rgamma(1, pr$s2[1] + 0.5 * p * q,
                            rate = pr$s2[2] + 0.5 * sum((b %*% Uinv) * b))
  }
  if (slab == 2) {
    # lambda on its grid (section 4.5c).
    cl1 <- bitwAnd(collapse, 1L) > 0
    lp <- vapply(pr$lambda_grid, function(lam) {
      Ug <- s2 * slab_U(lam)
      tot <- 0
      for (j in seq_len(p)) {
        M <- if (cl1) which(Z[j, ] != 0) else seq_len(q)
        if (!length(M)) next
        Lc <- t(chol(Ug[M, M, drop = FALSE]))
        y <- forwardsolve(Lc, b[j, M])
        tot <- tot - 0.5 * sum(y^2) - sum(log(diag(Lc)))
      }
      tot
    }, numeric(1))
    pw <- exp(lp - max(lp))
    lambda <- pr$lambda_grid[ref_categorical(pw / sum(pw)) + 1L]
    Ush <- slab_U(lambda)
    Uinv <- solve(Ush)
    if (cl1) b <- redraw_inactive(b)
  }
  # Sigma (section 4.6; 4.6b for slab = "diag" / "mix"), Bartlett
  # decomposition of Omega ~ W(df, S^{-1}).
  E <- Y - X %*% B
  S <- pr$Sigma_scale + crossprod(E) + if (slab == 0) crossprod(b) / s2 else 0
  S <- (S + t(S)) / 2
  df <- pr$Sigma_df + n + if (slab == 0) p else 0
  L <- t(chol(solve(S)))
  Am <- matrix(0, q, q)
  for (i in seq_len(q)) Am[i, i] <- sqrt(stats::rchisq(1, df - (i - 1)))
  for (jc in seq_len(q)) for (i in seq_len(q)) if (i > jc) Am[i, jc] <- stats::rnorm(1)
  LA <- L %*% Am
  Om <- LA %*% t(LA)
  Om <- (Om + t(Om)) / 2
  Sigma <- solve(Om)
  Sigma <- (Sigma + t(Sigma)) / 2
  # pi_alpha (section 4.7), singletons excluded.
  nonsingle <- which(!single)
  pi_alpha <- stats::rbeta(1, pr$pi_alpha[1] + sum(alpha[nonsingle]),
                           pr$pi_alpha[2] + sum(1 - alpha[nonsingle]))
  # Probit layer (section 4.8; 4.8b with collapse).
  cl2 <- bitwAnd(collapse, 2L) > 0 && pattern == 0
  on <- if (pattern > 0) {
    alpha[group0 + 1L] != 0
  } else if (cl2) {
    alpha[group0 + 1L] != 0 & rowSums(omega != 0) > 0
  } else {
    rep(TRUE, p)
  }
  mu <- as.numeric(AMAT %*% st$d)
  chi <- st$chi
  for (j in seq_len(p)) {
    if (!on[j]) next
    if (variant == "folded_chi") {
      x <- abs(stats::rnorm(1, mu[j]))
      chi[j] <- if (gamma[j] == 1) x else -x
      next
    }
    lu <- log(stats::runif(1))
    t <- if (gamma[j] == 1) {
      -stats::qnorm(lu + stats::pnorm(mu[j], log.p = TRUE), log.p = TRUE)
    } else {
      stats::qnorm(lu + stats::pnorm(-mu[j], log.p = TRUE), log.p = TRUE)
    }
    chi[j] <- mu[j] + t
  }
  Aon <- AMAT[on, , drop = FALSE]
  P <- crossprod(Aon) + diag(1 / pr$d_var, ncol(AMAT))
  d <- ref_draw(ref_gauss(P, pr$d_mean / pr$d_var + as.numeric(crossprod(Aon, chi[on]))))
  eta <- as.numeric(AMAT %*% d)
  if (pattern == 0) {
    for (j in which(!on)) {
      chi[j] <- eta[j] + stats::rnorm(1)
      gamma[j] <- as.numeric(chi[j] > 0)
    }
  }
  pi_gamma <- as.numeric(stats::pnorm(eta))
  pi_omega <- st$pi_omega
  if (pattern > 0) {
    # Pattern hyperparameters from the included predictors (section 4.9c).
    inc <- which(alpha[group0 + 1L] * gamma != 0)
    if (pattern == 1) {
      n1 <- sum(omega[inc, ])
      n0 <- length(inc) * q - n1
      for (it in 1:5) {
        prop <- stats::rbeta(1, pr$pi_omega[1] + n1, pr$pi_omega[2] + n0)
        lu <- log(stats::runif(1))
        if (!(prop > 0 && prop < 1)) next
        la <- length(inc) * (log(1 - (1 - pi_omega)^q) - log(1 - (1 - prop)^q))
        if (lu < la) pi_omega <- prop
      }
    } else if (pattern == 3) {
      # Trait rates by data augmentation (section 4.9c), five (R, pi) cycles.
      n1 <- colSums(omega[inc, , drop = FALSE])
      for (it in 1:5) {
        R <- 0
        if (length(inc)) R <- stats::rnbinom(1, length(inc), max(1 - prod(1 - pt), 1e-12))
        for (k in seq_len(q)) {
          v <- stats::rbeta(1, pr$pi_omega[1] + n1[k], pr$pi_omega[2] + length(inc) - n1[k] + R)
          pt[k] <- min(max(v, 1e-12), 1 - 1e-12)
        }
      }
      pi_omega <- mean(pt)
    } else {
      cnt <- tabulate(rowSums(omega[inc, , drop = FALSE]), q)
      for (k in seq_len(q)) w[k] <- stats::rgamma(1, pr$size_conc + cnt[k], 1)
      w <- w / sum(w)
      pi_omega <- sum(seq_len(q) * w) / q
      if (pattern == 4) {
        # Trait weights by Polya-Gamma augmentation (section 4.9c). The
        # offsets use brute-force elementary symmetric polynomials.
        tau <- if (is.null(pr$trait_sd)) 1 else pr$trait_sd
        sz <- rowSums(omega[inc, , drop = FALSE])
        use <- inc[sz > 0 & sz < q]
        es <- function(v, r) if (r == 0) 1 else if (r > length(v)) 0 else
          sum(apply(utils::combn(length(v), r), 2, function(ix) prod(v[ix])))
        for (i in seq_len(q)) {
          lo <- exp(th[-i])
          P <- 1 / tau^2
          h <- 0
          for (j in use) {
            k <- sum(omega[j, ])
            cc <- log(es(lo, k - 1)) - log(es(lo, k))
            om <- ref_rpg1(th[i] + cc)
            P <- P + om
            h <- h + omega[j, i] - 0.5 - om * cc
          }
          th[i] <- h / P + stats::rnorm(1) / sqrt(P)
        }
        th <- th - mean(th) + tau / sqrt(q) * stats::rnorm(1)
      }
    }
    # Predictors of excluded groups from their prior (section 4.9c).
    lprior <- ref_pattern_logprior(pattern, pi_omega, w, q, pt, th)
    for (j in which(alpha[group0 + 1L] == 0)) {
      chi[j] <- eta[j] + stats::rnorm(1)
      gamma[j] <- as.numeric(chi[j] > 0)
      omega[j, ] <- 0
      if (gamma[j] == 1) {
        omega[j, ] <- if (one_trait) ref_prior_pattern_direct(pattern, pi_omega, w, q, pt, th) else
          ref_bits(ref_categorical(c(0, exp(lprior))), q)
      }
    }
  } else if (cl2) {
    rows <- alpha[group0 + 1L] * gamma != 0
    pi_omega <- stats::rbeta(1, pr$pi_omega[1] + sum(omega[rows, ]),
                             pr$pi_omega[2] + sum(1 - omega[rows, ]))
    for (j in which(!rows)) for (k in seq_len(q)) omega[j, k] <- ref_bern(ref_logit(pi_omega))
  } else {
    pi_omega <- stats::rbeta(1, pr$pi_omega[1] + sum(omega), pr$pi_omega[2] + sum(1 - omega))
  }

  list(b = b, B = B, W = crossprod(X, Y - X %*% B), Sigma = Sigma, Omega = Om, omega = omega,
       alpha = alpha, gamma = gamma, d = d, chi = chi, pi_gamma = pi_gamma, s2 = s2,
       pi_alpha = pi_alpha, pi_omega = pi_omega, lambda = lambda, w = w, pi_trait = pt,
       theta_trait = th)
}
