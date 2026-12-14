## =============================================================================
## 03_simulate_and_smle.R -- data generator and the smoothed-likelihood comparator
## =============================================================================

## Generate (y, d, x, Z) from the threshold promotion-time cure model.
##  N ~ Poisson(lambda_j e^{z'beta}); T = (E / (N mu_j))^(1/alpha), E ~ Exp(1); T = Inf if N = 0
##  censoring C = min(Exp(cens_rate), admin)
simulate_cp <- function(n, tau = 1, p = c(0.40, 0.15), mu = c(0.5, 1.0), alpha = 1, beta = NULL,
                        x_dist = c("unif", "tnorm"), cens_rate = 0.05, admin = 10) {
  x_dist <- match.arg(x_dist)
  x <- if (x_dist == "unif") runif(n, 0, 2) else
    qnorm(runif(n, pnorm(0, 1, 1), pnorm(3, 1, 1)), 1, 1)   # N(1,1) truncated to [0, 3]
  reg <- ifelse(x <= tau, 1L, 2L)
  Z <- NULL; lin <- rep(0, n)
  if (!is.null(beta)) {
    Z <- sapply(seq_along(beta), function(b) if (b %% 2 == 1) rnorm(n) else rbinom(n, 1, 0.5) - 0.5)
    Z <- matrix(Z, n); lin <- as.vector(Z %*% beta)
  }
  theta <- -log(p)[reg] * exp(lin); m <- mu[reg]
  N <- rpois(n, theta); T <- rep(Inf, n); pos <- N > 0
  T[pos] <- (rexp(sum(pos)) / (N[pos] * m[pos]))^(1 / alpha)
  C <- pmin(if (cens_rate > 0) rexp(n, cens_rate) else rep(Inf, n), admin)
  list(y = pmin(T, C), d = as.integer(T <= C), x = x, Z = Z)
}

## Smoothed maximum likelihood estimator (logistic kernel, h = n^-gamma), exponential latency.
## Wald SE for tau from the numerical observed information. Comparator only.
## n_starts threshold starts spread over the q_range quantiles of x, crossed with cure-fraction
## starts (logit scale). The defaults (used in the simulations) are 9 x 1 starts; the applications use
## a wider grid because the smoothed likelihood can have a far-out degenerate maximum (E1684).
smle_fit <- function(y, d, x, gamma = 0.5, n_starts = 9, q_range = c(0.15, 0.85), cure_starts = 0) {
  n <- length(y); h <- n^(-gamma)
  ll_terms <- function(th, mu) { F <- -expm1(-mu * y)
    ifelse(d == 1, log(th) + log(mu) - mu * y, 0) - th * F }
  negll <- function(eta) {
    p <- plogis(eta[1:2]); th <- -log(p); mu <- exp(eta[3:4]); k <- plogis((eta[5] - x) / h)
    v <- -sum(k * ll_terms(th[1], mu[1]) + (1 - k) * ll_terms(th[2], mu[2]))
    if (is.finite(v)) v else 1e12
  }
  best <- NULL
  starts <- expand.grid(t0 = quantile(x, seq(q_range[1], q_range[2], length.out = n_starts), names = FALSE),
                        a1 = cure_starts, a2 = cure_starts)
  for (i in seq_len(nrow(starts))) {
    eta0 <- c(starts$a1[i], starts$a2[i], log(1 / mean(y)), log(1 / mean(y)), starts$t0[i])
    r1 <- optim(eta0, negll, method = "Nelder-Mead", control = list(maxit = 4000, reltol = 1e-10))
    r2 <- optim(r1$par, negll, method = "BFGS", control = list(maxit = 500))
    if (r1$value < r2$value) r2 <- r1
    if (is.null(best) || r2$value < best$value) best <- r2
  }
  H <- optimHess(best$par, negll)
  V <- tryCatch(solve(H), error = function(e) matrix(NA, 5, 5))
  se_tau <- if (is.finite(V[5, 5]) && V[5, 5] > 0) sqrt(V[5, 5]) else NA
  c(p1 = plogis(best$par[1]), p2 = plogis(best$par[2]), mu1 = exp(best$par[3]), mu2 = exp(best$par[4]),
    tau = best$par[5], se_tau = se_tau, nll = best$value)
}
