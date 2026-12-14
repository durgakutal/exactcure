## =============================================================================
## 05_profile_mle.R -- unsmoothed profile-likelihood MLE of the threshold and
## bootstrap confidence intervals (frequentist comparator for Section 7.2).
##
## Exponential latency, structure M_both.  For a fixed partition the likelihood
## factorises over the two regimes; in regime j
##   l_j(lambda, mu) = D log lambda + D log mu - mu B - lambda A(mu),
##   A(mu) = sum_{i in regime} {1 - exp(-mu y_i)},  B = sum delta_i y_i,
## lambda is profiled out exactly (lambda_hat = D / A(mu)), and mu is maximised on
## a log grid with prefix sums over the x-ordered data, refined by a parabola.
## The threshold estimate is the midpoint of the best partition interval, over the
## same support [q_lo, q_hi] quantiles of x as the Bayesian prior.
## =============================================================================

.prof_regime <- function(D, B, A, lmu, mug) {
  ## D, B: length-K vectors; A: K x G matrix; returns K x G profile log-likelihood
  out <- matrix(0, nrow(A), ncol(A))
  pos <- D > 0
  if (any(pos))
    out[pos, ] <- D[pos] * log(D[pos] / A[pos, , drop = FALSE]) - D[pos] +
      outer(D[pos], lmu) - outer(B[pos], mug)
  out
}

.grid_max <- function(M, lmu) {
  ## row-wise maximum with 3-point parabolic refinement on the log-mu grid
  G <- ncol(M); j <- max.col(M, ties.method = "first")
  jj <- pmin(pmax(j, 2), G - 1)
  f0 <- M[cbind(seq_len(nrow(M)), jj)]
  fm <- M[cbind(seq_len(nrow(M)), jj - 1)]; fp <- M[cbind(seq_len(nrow(M)), jj + 1)]
  den <- fm - 2 * f0 + fp
  off <- ifelse(den < 0 & j > 1 & j < G, 0.5 * (fm - fp) / den, 0)
  h <- lmu[2] - lmu[1]; ok <- den < 0 & j > 1 & j < G
  list(value = ifelse(ok, f0 - 0.25 * (fm - fp) * off, M[cbind(seq_len(nrow(M)), j)]),
       lmu = ifelse(ok, lmu[jj] + off * h, lmu[j]))
}

profile_fit <- function(y, d, x, q_lo = 0.10, q_hi = 0.90, G = 300, span = 40) {
  n <- length(y); o <- order(x); ys <- y[o]; ds <- d[o]
  P <- make_partitions(x, q_lo, q_hi)
  rate0 <- max(sum(d), 1) / sum(y)
  lmu <- seq(log(rate0 / span), log(rate0 * span), length.out = G); mug <- exp(lmu)
  CA <- rbind(0, apply(1 - exp(-outer(ys, mug)), 2, cumsum))       # (n+1) x G prefix sums
  cD <- c(0, cumsum(ds)); cB <- c(0, cumsum(ds * ys))
  c1 <- P$cut + 1
  D1 <- cD[c1]; B1 <- cB[c1]; A1 <- CA[c1, , drop = FALSE]
  D2 <- cD[n + 1] - D1; B2 <- cB[n + 1] - B1
  A2 <- matrix(CA[n + 1, ], length(c1), G, byrow = TRUE) - A1
  m1 <- .grid_max(.prof_regime(D1, B1, A1, lmu, mug), lmu)
  m2 <- .grid_max(.prof_regime(D2, B2, A2, lmu, mug), lmu)
  ll <- m1$value + m2$value
  k <- which.max(ll)
  mu <- exp(c(m1$lmu[k], m2$lmu[k]))
  A_at <- function(idx, m) sum(1 - exp(-m * ys[idx]))
  lam <- c(if (D1[k] > 0) D1[k] / A_at(seq_len(P$cut[k]), mu[1]) else 0,
           if (D2[k] > 0) D2[k] / A_at(setdiff(seq_len(n), seq_len(P$cut[k])), mu[2]) else 0)
  c(tau = (P$lo[k] + P$hi[k]) / 2, p1 = exp(-lam[1]), p2 = exp(-lam[2]),
    mu1 = mu[1], mu2 = mu[2], loglik = ll[k])
}

## Bootstrap intervals for tau:
##  "percentile": ordinary nonparametric bootstrap (n out of n), percentile interval;
##  "m_out_of_n": resamples of size m = ceiling(n^m_pow), using the n-rate of the
##                threshold: n(tau_hat - tau0) is approximated by m(tau*_m - tau_hat).
profile_boot <- function(y, d, x, B = 200, m_pow = 0.8, level = 0.95, ...) {
  n <- length(y); fit <- profile_fit(y, d, x, ...); th <- fit[["tau"]]
  a <- (1 - level) / 2
  bt <- function(m) vapply(seq_len(B), function(b) {
    i <- sample.int(n, m, replace = TRUE)
    profile_fit(y[i], d[i], x[i], ...)[["tau"]]
  }, numeric(1))
  tn <- bt(n)
  m <- ceiling(n^m_pow); tm <- bt(m)
  q <- quantile(tm - th, c(1 - a, a), names = FALSE) * m / n
  list(fit = fit,
       percentile = quantile(tn, c(a, 1 - a), names = FALSE),
       m_out_of_n = c(th - q[1], th - q[2]), m = m)
}
