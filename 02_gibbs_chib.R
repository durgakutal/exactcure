## =============================================================================
## 02_gibbs_chib.R -- latent-Poisson Gibbs sampler with covariates in the cure part,
## exact threshold update, and Chib / Chib-Jeliazkov marginal likelihood (Section 6).
##
##   theta_i = phi_j * exp(z_i' beta)   (z centred; continuous z scaled to SD 1)
##   S_pop(t) = exp{-theta_i F_j(t)},   F_j(t) = 1 - exp(-mu_j t^alpha)
##   phi_j ~ Gamma(a_phi, b_phi) [(1,1) <=> p_j(z=0) ~ U(0,1)],  mu_j ~ Gamma(a_mu, b_mu),
##   alpha ~ Gamma(a_al, b_al),  beta ~ N(0, s_beta^2 I),  tau ~ U[L, U]
## =============================================================================

gibbs_model <- function(y, d, x, Z = NULL, structure = c("both", "cure", "latency", "none"),
                        latency = c("exp", "weibull"), a_phi = 1, b_phi = 1, a_mu = 1, b_mu = NULL,
                        a_al = 2, b_al = 2, s_beta = 2.5, q_lo = 0.10, q_hi = 0.90) {
  structure <- match.arg(structure); latency <- match.arg(latency)
  n <- length(y)
  if (!is.null(Z)) Z <- as.matrix(Z)
  M <- list(y = y, d = d, x = x, n = n, logy = log(y), Z = Z, pb = if (is.null(Z)) 0 else ncol(Z),
            weib = latency == "weibull", structure = structure, cp = structure != "none",
            a_phi = a_phi, b_phi = b_phi, a_mu = a_mu,
            b_mu = if (is.null(b_mu)) default_b_mu(y, d) else b_mu,
            a_al = a_al, b_al = b_al, s_beta = s_beta,
            n_phi = if (structure %in% c("both", "cure")) 2 else 1,
            n_mu  = if (structure %in% c("both", "latency")) 2 else 1,
            o = order(x))
  if (M$cp) M$P <- make_partitions(x, q_lo, q_hi)
  M
}

g_regime <- function(M, k) {             # 1 or 2 for every subject
  r <- rep(2L, M$n)
  if (!M$cp) return(rep(1L, M$n))
  if (M$P$cut[k] > 0) r[M$o[seq_len(M$P$cut[k])]] <- 1L
  r
}
g_ez <- function(M, beta) if (M$pb == 0) rep(1, M$n) else as.vector(exp(M$Z %*% beta))

## observed-data log-likelihood terms if every subject had regime parameters (phi_j, mu_j)
g_ll_terms <- function(M, phi_j, mu_j, alpha, ez) {
  mu_j <- max(mu_j, 1e-300); th <- max(phi_j, 1e-300) * ez
  ya <- exp(alpha * M$logy); F <- -expm1(-mu_j * ya)
  logf <- log(alpha) + log(mu_j) + (alpha - 1) * M$logy - mu_j * ya
  ifelse(M$d == 1, log(th) + logf, 0) - th * F
}
g_loglik <- function(M, k, phi, mu, alpha, beta) {
  r <- g_regime(M, k); ez <- g_ez(M, beta)
  pj <- phi[pmin(r, M$n_phi)]; mj <- mu[pmin(r, M$n_mu)]
  ya <- exp(alpha * M$logy); th <- pj * ez; F <- -expm1(-mj * ya)
  logf <- log(alpha) + log(mj) + (alpha - 1) * M$logy - mj * ya
  ifelse(M$d == 1, log(th) + logf, 0) - th * F
}
## log P(k | phi, mu, alpha, beta, D) for all k  (N integrated out; Proposition 4 / Section 6)
g_k_logweights <- function(M, phi, mu, alpha, beta) {
  ez <- g_ez(M, beta)
  l1 <- g_ll_terms(M, phi[1], mu[1], alpha, ez)[M$o]
  l2 <- g_ll_terms(M, phi[M$n_phi], mu[M$n_mu], alpha, ez)[M$o]
  c1 <- c(0, cumsum(l1)); c2 <- c(0, cumsum(l2))
  lp <- M$P$logw + c1[M$P$cut + 1] + (c2[M$n + 1] - c2[M$P$cut + 1])
  lp[!is.finite(lp)] <- -Inf
  lp - lse(lp)
}
g_log_prior <- function(M, k, phi, mu, alpha, beta) {
  lp <- sum(dgamma(phi, M$a_phi, rate = M$b_phi, log = TRUE)) +
        sum(dgamma(mu, M$a_mu, rate = M$b_mu, log = TRUE))
  if (M$weib) lp <- lp + dgamma(alpha, M$a_al, rate = M$b_al, log = TRUE)
  if (M$pb) lp <- lp + sum(dnorm(beta, 0, M$s_beta, log = TRUE))
  if (M$cp) lp <- lp + M$P$logw[k]
  lp
}
g_gpar_phi <- function(M, N, r, ez) lapply(seq_len(M$n_phi), function(j) {
  m <- if (M$n_phi == 2) r == j else rep(TRUE, M$n)
  c(M$a_phi + sum(N[m]), M$b_phi + sum(ez[m])) })
g_gpar_mu <- function(M, N, r, alpha) {
  ya <- exp(alpha * M$logy)
  lapply(seq_len(M$n_mu), function(j) {
    m <- if (M$n_mu == 2) r == j else rep(TRUE, M$n)
    c(M$a_mu + sum(M$d[m]), M$b_mu + sum(N[m] * ya[m])) })
}
g_lcond_beta <- function(M, beta, N, phi, r) {
  lin <- as.vector(M$Z %*% beta)
  sum(dnorm(beta, 0, M$s_beta, log = TRUE)) + sum(N * lin) - sum(phi[pmin(r, M$n_phi)] * exp(lin))
}
g_lcond_alpha <- function(M, a, N, mu, r) {
  if (a <= 0) return(-Inf)
  mj <- mu[pmin(r, M$n_mu)]
  (M$a_al - 1) * log(a) - M$b_al * a + sum(M$d) * log(a) + (a - 1) * sum(M$d * M$logy) -
    sum(mj * N * exp(a * M$logy))
}

## ---------------------------------------------------------------------------
## sampler. `fix`: named list of blocks held fixed (k, beta, alpha, phi) for Chib reduced runs.
## `collect(state)` is called at every kept draw.
## ---------------------------------------------------------------------------
gibbs_run <- function(M, n_iter = 5000, burn = 1500, thin = 2, fix = list(), tune = NULL,
                      init = list(), store_ll = TRUE, collect = NULL) {
  n <- M$n
  st <- list(k = if (M$cp) which.min(abs(M$P$lo - median(M$x))) else 1L,
             phi = rep(1, M$n_phi), mu = rep(1 / mean(M$y), M$n_mu), alpha = 1,
             beta = rep(0, M$pb))
  st[names(init)] <- init; st[names(fix)] <- fix
  adapt <- is.null(tune)
  sd_a <- if (adapt) 0.05 else tune$sd_alpha
  cov_b <- if (M$pb == 0) NULL else if (adapt) diag(0.01, M$pb) else tune$cov_beta
  hist_b <- list(); hist_a <- numeric(0); acc <- c(alpha = 0, beta = 0)
  keep <- seq(burn + 1, n_iter, by = thin); S <- length(keep); s <- 0
  keep_flag <- logical(n_iter); keep_flag[keep] <- TRUE
  D <- list(k = integer(S), tau = numeric(S), phi = matrix(NA, S, M$n_phi), mu = matrix(NA, S, M$n_mu),
            alpha = numeric(S), beta = matrix(NA, S, M$pb))
  LL <- if (store_ll) matrix(NA, S, n) else NULL
  for (it in seq_len(n_iter)) {
    ## (1) threshold, N integrated out
    if (M$cp && is.null(fix$k)) {
      lw <- g_k_logweights(M, st$phi, st$mu, st$alpha, st$beta)
      st$k <- sample.int(length(lw), 1, prob = exp(lw))
    }
    r <- g_regime(M, st$k); ez <- g_ez(M, st$beta)
    ## (2) latent counts
    pj <- st$phi[pmin(r, M$n_phi)]; mj <- st$mu[pmin(r, M$n_mu)]
    N <- M$d + rpois(n, pj * ez * exp(-mj * exp(st$alpha * M$logy)))
    ## (3) beta: random-walk Metropolis
    if (M$pb > 0 && is.null(fix$beta)) {
      prop <- rmvn1(st$beta, cov_b)
      if (log(runif(1)) < g_lcond_beta(M, prop, N, st$phi, r) - g_lcond_beta(M, st$beta, N, st$phi, r)) {
        st$beta <- prop; acc["beta"] <- acc["beta"] + 1 }
      ez <- g_ez(M, st$beta)
      if (adapt && it <= burn) {
        hist_b[[length(hist_b) + 1]] <- st$beta
        if (it > 200 && it %% 100 == 0) {
          H <- do.call(rbind, tail(hist_b, 1000))
          cov_b <- (2.38^2 / M$pb) * matrix(cov(H), M$pb, M$pb) + diag(1e-8, M$pb)
        }
      }
    }
    ## (4) alpha: random-walk Metropolis on log alpha
    if (M$weib && is.null(fix$alpha)) {
      a_new <- st$alpha * exp(sd_a * rnorm(1))
      if (log(runif(1)) < g_lcond_alpha(M, a_new, N, st$mu, r) - g_lcond_alpha(M, st$alpha, N, st$mu, r) +
          log(a_new / st$alpha)) { st$alpha <- a_new; acc["alpha"] <- acc["alpha"] + 1 }
      if (adapt && it <= burn) {
        hist_a <- c(hist_a, log(st$alpha))
        if (it > 200 && it %% 100 == 0) sd_a <- 2.38 * sd(tail(hist_a, 1000)) + 1e-4
      }
    }
    ## (5) phi, (6) mu: conjugate Gamma
    if (is.null(fix$phi))
      st$phi <- vapply(g_gpar_phi(M, N, r, ez), function(g) max(rgamma(1, g[1], rate = g[2]), 1e-12), 1)
    st$mu <- vapply(g_gpar_mu(M, N, r, st$alpha), function(g) max(rgamma(1, g[1], rate = g[2]), 1e-12), 1)
    if (keep_flag[it]) {
      s <- s + 1
      D$k[s] <- st$k
      D$tau[s] <- if (M$cp) runif(1, M$P$lo[st$k], M$P$hi[st$k]) else NA
      D$phi[s, ] <- st$phi; D$mu[s, ] <- st$mu; D$alpha[s] <- st$alpha
      if (M$pb) D$beta[s, ] <- st$beta
      if (store_ll) LL[s, ] <- g_loglik(M, st$k, st$phi, st$mu, st$alpha, st$beta)
      if (!is.null(collect)) collect(c(st, list(N = N, r = r, ez = ez)))
    }
  }
  structure(list(model = M, draws = D, ll = LL, acc = acc / n_iter,
                 tune = list(sd_alpha = sd_a, cov_beta = cov_b)), class = "gibbsfit")
}

waic <- function(fit) { ll <- fit$ll
  lppd <- apply(ll, 2, lse) - log(nrow(ll)); -2 * (sum(lppd) - sum(apply(ll, 2, var))) }
lpml <- function(fit) { ll <- fit$ll; -sum(apply(-ll, 2, lse) - log(nrow(ll))) }

## ---------------------------------------------------------------------------
## Chib (1995) + Chib & Jeliazkov (2001) log marginal likelihood
## ---------------------------------------------------------------------------
chib_log_marginal <- function(M, n_iter = 5000, burn = 1500, thin = 1, fit = NULL) {
  if (is.null(fit)) fit <- gibbs_run(M, n_iter, burn, thin, store_ll = FALSE)
  T <- fit$tune; Dr <- fit$draws
  if (M$cp) { tb <- table(Dr$k); k_s <- as.integer(names(tb)[which.max(tb)]); sel <- Dr$k == k_s }
  else { k_s <- 1L; sel <- rep(TRUE, length(Dr$k)) }
  beta_s <- if (M$pb) colMeans(Dr$beta[sel, , drop = FALSE]) else numeric(0)
  alpha_s <- median(Dr$alpha[sel])
  phi_s <- apply(Dr$phi[sel, , drop = FALSE], 2, median); mu_s <- apply(Dr$mu[sel, , drop = FALSE], 2, median)
  log_like <- sum(g_loglik(M, k_s, phi_s, mu_s, alpha_s, beta_s))
  log_pri <- g_log_prior(M, k_s, phi_s, mu_s, alpha_s, beta_s)
  lord <- 0
  if (M$cp) {                                     # Rao-Blackwell ordinate of k*
    idx <- seq(1, length(Dr$k), by = max(1, length(Dr$k) %/% 1500))
    v <- vapply(idx, function(g) g_k_logweights(M, Dr$phi[g, ], Dr$mu[g, ], Dr$alpha[g],
                                                 if (M$pb) Dr$beta[g, ] else numeric(0))[k_s], 1)
    lord <- lord + lse(v) - log(length(v))
  }
  fixed <- if (M$cp) list(k = k_s) else list()
  if (M$pb) {                                     # Chib-Jeliazkov ordinate of beta*
    num <- numeric(0); den <- numeric(0)
    gibbs_run(M, n_iter, burn, thin, fix = fixed, tune = T, init = list(beta = beta_s), store_ll = FALSE,
      collect = function(st) {
        lb <- g_lcond_beta(M, beta_s, st$N, st$phi, st$r) - g_lcond_beta(M, st$beta, st$N, st$phi, st$r)
        num <<- c(num, min(0, lb) + dmvn_log(beta_s, st$beta, T$cov_beta)) })
    fixed$beta <- beta_s
    gibbs_run(M, n_iter, burn, thin, fix = fixed, tune = T, store_ll = FALSE,
      collect = function(st) {
        b <- rmvn1(beta_s, T$cov_beta)
        den <<- c(den, min(0, g_lcond_beta(M, b, st$N, st$phi, st$r) - g_lcond_beta(M, beta_s, st$N, st$phi, st$r))) })
    lord <- lord + (lse(num) - log(length(num))) - (lse(den) - log(length(den)))
  }
  if (M$weib) {                                   # Chib-Jeliazkov ordinate of alpha*
    sd <- T$sd_alpha; num <- numeric(0); den <- numeric(0)
    q <- function(a_to, a_from) dnorm(log(a_to), log(a_from), sd, log = TRUE) - log(a_to)
    gibbs_run(M, n_iter, burn, thin, fix = fixed, tune = T, init = list(alpha = alpha_s), store_ll = FALSE,
      collect = function(st) {
        la <- g_lcond_alpha(M, alpha_s, st$N, st$mu, st$r) - g_lcond_alpha(M, st$alpha, st$N, st$mu, st$r) +
              log(alpha_s / st$alpha)
        num <<- c(num, min(0, la) + q(alpha_s, st$alpha)) })
    fixed$alpha <- alpha_s
    gibbs_run(M, n_iter, burn, thin, fix = fixed, tune = T, store_ll = FALSE,
      collect = function(st) {
        a <- alpha_s * exp(sd * rnorm(1))
        la <- g_lcond_alpha(M, a, st$N, st$mu, st$r) - g_lcond_alpha(M, alpha_s, st$N, st$mu, st$r) + log(a / alpha_s)
        den <<- c(den, min(0, la)) })
    lord <- lord + (lse(num) - log(length(num))) - (lse(den) - log(length(den)))
  } else fixed$alpha <- 1
  v <- numeric(0)                                 # Rao-Blackwell ordinate of phi*
  gibbs_run(M, n_iter, burn, thin, fix = fixed, tune = T, store_ll = FALSE,
    collect = function(st) {
      g <- g_gpar_phi(M, st$N, st$r, st$ez)
      v <<- c(v, sum(vapply(seq_along(g), function(j) dgamma(phi_s[j], g[[j]][1], rate = g[[j]][2], log = TRUE), 1))) })
  lord <- lord + lse(v) - log(length(v))
  v <- numeric(0)                                 # Rao-Blackwell ordinate of mu*
  gibbs_run(M, n_iter, burn, thin, fix = c(fixed, list(phi = phi_s)), tune = T, store_ll = FALSE,
    collect = function(st) {
      g <- g_gpar_mu(M, st$N, st$r, st$alpha)
      v <<- c(v, sum(vapply(seq_along(g), function(j) dgamma(mu_s[j], g[[j]][1], rate = g[[j]][2], log = TRUE), 1))) })
  lord <- lord + lse(v) - log(length(v))
  list(log_marginal = log_like + log_pri - lord, fit = fit)
}

## convenient summaries of a Gibbs fit
gibbs_summary <- function(fit, znames = NULL) {
  D <- fit$draws; M <- fit$model; out <- list()
  if (M$cp) out$tau <- post_sum(D$tau)
  for (j in seq_len(M$n_phi)) out[[paste0("p", j)]] <- post_sum(exp(-D$phi[, j]))
  for (j in seq_len(M$n_mu)) out[[paste0("mu", j)]] <- post_sum(D$mu[, j])
  if (M$weib) out$alpha <- post_sum(D$alpha)
  if (M$pb) for (j in seq_len(M$pb))
    out[[paste0("exp_beta_", if (is.null(znames)) j else znames[j])]] <- post_sum(exp(D$beta[, j]))
  do.call(rbind, out)
}

## split R-hat for a list of chains (vectors)
split_rhat <- function(chains) {
  v <- do.call(rbind, chains); h <- ncol(v) %/% 2
  s <- rbind(v[, 1:h], v[, (h + 1):(2 * h)]); n <- ncol(s)
  W <- mean(apply(s, 1, var)); B <- n * var(rowMeans(s))
  sqrt(((n - 1) / n * W + B / n) / W)
}
