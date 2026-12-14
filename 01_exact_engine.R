## =============================================================================
## 01_exact_engine.R -- deterministic (MCMC-free) posterior and evidence
##
## Model: regime j = 1 if x <= tau, 2 otherwise
##   S_pop(t) = exp{-lambda_j F_j(t)},  p_j = exp(-lambda_j),
##   F_j(t)   = 1 - exp(-mu_j t^alpha)        (alpha = 1: exponential latency)
## Priors: lambda_j ~ Gamma(r, s); mu_j ~ Gamma(a_mu, b_mu) (b_mu default = median
##   observed event time, i.e. Gamma(1,1) after rescaling time); alpha ~ Gamma(a_al, b_al);
##   tau ~ U[L, U] (10% / 90% sample quantiles of x).
## lambda integrates out analytically (Proposition 2), tau sums out over a finite set of
## partitions (Section 4.2) and mu (and alpha) are integrated by Gauss-Legendre on the log scale.
## Structures: "both", "cure" (mu shared), "latency" (lambda shared), "none".
## =============================================================================

## per-alpha building blocks on the sorted data
.exact_blocks <- function(fit, alpha) {
  ya <- fit$ys^alpha
  F  <- -expm1(-outer(ya, fit$mu))                 # n x G
  list(cA = rbind(0, apply(F, 2, cumsum)),          # (n+1) x G
       cD = c(0, cumsum(fit$ds)),
       cB = c(0, cumsum(fit$ds * ya)),
       cS = c(0, cumsum(fit$ds * ((alpha - 1) * log(fit$ys) + log(alpha)))))
}

## log of the analytic lambda integral (Proposition 2); A may be a vector or matrix
.lam_int <- function(fit, D, A) {
  q <- D + fit$r
  fit$r * log(fit$s) - lgamma(fit$r) + lgamma(q) - q * log(fit$s + A)
}

## segment sums for the sorted block (a, b]  (a, b = counts, 0-based like the paper)
.seg <- function(blk, a, b)
  list(D = blk$cD[b + 1] - blk$cD[a + 1], B = blk$cB[b + 1] - blk$cB[a + 1],
       A = blk$cA[b + 1, ] - blk$cA[a + 1, ], S = blk$cS[b + 1] - blk$cS[a + 1])


## ---- adaptive log-mu window ("zoom") -------------------------------------------------
## With many events the posterior of log mu_j is narrow (sd ~ 1/sqrt(events)), and a fixed grid
## over the wide default range under-resolves it. A cheap coarse pass over a sample of partitions
## (and alpha nodes) finds where the integrands carry mass; the main grid is then placed on that
## window, with a panel count that grows like sqrt(events). Checked against 3,000-panel reference
## integrals: error <= 3e-8 in log evidence and posterior means for n up to 6,400.
.zoom_window <- function(fit, zr, coarse = 16, nsamp = 25, drop = 40, keepJ = 60) {
  R <- gl_rule(zr[1], zr[2], coarse)
  tmp <- fit; tmp$z <- R$z; tmp$mu <- exp(R$z)
  lpd <- dgamma(tmp$mu, fit$a_mu, rate = fit$b_mu, log = TRUE) + R$z     # density on log scale
  lpm <- lpd + log(R$w)
  K <- length(fit$P$cut); n <- fit$n
  ks <- unique(c(1, K, round(seq(1, K, length.out = nsamp))))
  ias <- unique(round(seq(1, length(fit$Ra$z), length.out = min(13, length(fit$Ra$z)))))
  cand <- list(); Js <- numeric(0)
  for (ia in ias) {
    al <- exp(fit$Ra$z[ia]); blk <- .exact_blocks(tmp, al)
    la <- if (fit$latency == "weibull")
      log(fit$Ra$w[ia]) + fit$Ra$z[ia] + dgamma(al, fit$a_al, rate = fit$b_al, log = TRUE) else 0
    for (k in ks) {
      c1 <- if (fit$structure == "none") n else fit$P$cut[k]
      segs <- if (fit$structure == "none") list(.seg(blk, 0, n)) else list(.seg(blk, 0, c1), .seg(blk, c1, n))
      hs <- lapply(segs, function(g) g$D * tmp$z - tmp$mu * g$B + .lam_int(fit, g$D, g$A))
      Js <- c(Js, la + fit$P$logw[k] * (fit$structure != "none") +
                  sum(vapply(seq_along(hs), function(j) segs[[j]]$S + lse(hs[[j]] + lpm), 1)))
      cand[[length(Js)]] <- lapply(hs, function(h) (h + lpd) - max(h + lpd))
    }
  }
  keep <- rep(FALSE, length(R$z))
  for (i in which(Js >= max(Js) - keepJ)) for (h in cand[[i]]) keep <- keep | (h > -drop)
  lo <- min(R$z[keep]); hi <- max(R$z[keep]); W <- hi - lo; sp <- diff(zr) / coarse
  c(max(zr[1], lo - 0.25 * W - sp), min(zr[2], hi + 0.25 * W + sp))
}

exact_fit <- function(y, d, x, structure = c("both", "cure", "latency", "none"),
                      latency = c("exp", "weibull"), r = 1, s = 1, a_mu = 1, b_mu = NULL,
                      a_al = 2, b_al = 2, q_lo = 0.10, q_hi = 0.90, panels = 48, a_panels = 12,
                      partitions = NULL, z_range = NULL, zoom = TRUE) {
  ## partitions: optional list(lo, hi, cut, logw) to override the default [q_lo, q_hi] support
  ##             (cut = number of observations with x <= lo, x sorted); see make_partitions()
  ## z_range:    optional c(lower, upper) for the log-mu integration domain (disables zoom)
  ## zoom:       place the log-mu grid on the window where the integrands carry mass, with
  ##             panels = max(panels, ceiling(width * sqrt(events) / 6)), and (Weibull) use
  ##             a_panels = max(a_panels, ceiling(log(40) * sqrt(events) / 3)); see .zoom_window()
  structure <- match.arg(structure); latency <- match.arg(latency)
  stopifnot(length(y) == length(d), length(d) == length(x), all(y > 0), all(d %in% 0:1))
  o <- order(x)
  fit <- list(y = y, d = d, x = x, n = length(y), structure = structure, latency = latency,
              r = r, s = s, a_mu = a_mu, a_al = a_al, b_al = b_al,
              b_mu = if (is.null(b_mu)) default_b_mu(y, d) else b_mu,
              o = o, ys = y[o], ds = d[o])
  if (structure == "none") {
    fit$P <- list(lo = NA, hi = NA, cut = fit$n, logw = 0)
  } else fit$P <- if (is.null(partitions)) make_partitions(x, q_lo, q_hi) else partitions
  ## log-mu domain covers both the data-based rate and the prior mean (matters with few events)
  z0 <- log(max(sum(d), 1) / sum(y)); zp <- log(a_mu / fit$b_mu)
  zr <- if (is.null(z_range)) c(min(z0, zp) - 14, max(z0, zp) + 9) else z_range
  if (zoom && latency == "weibull")       # the posterior of log alpha also narrows like 1/sqrt(events)
    a_panels <- max(a_panels, ceiling(log(6 / 0.15) * sqrt(sum(d)) / 3))
  fit$Ra <- if (latency == "weibull") gl_rule(log(0.15), log(6), a_panels) else list(z = 0, w = 1)
  if (zoom && is.null(z_range)) {
    zr <- .zoom_window(fit, zr)
    panels <- max(panels, ceiling(diff(zr) * sqrt(sum(d)) / 6))
  }
  fit$z_range <- zr; fit$panels <- panels
  Rz <- gl_rule(zr[1], zr[2], panels)
  fit$z <- Rz$z; fit$mu <- exp(Rz$z)
  fit$lpm <- dgamma(fit$mu, a_mu, rate = fit$b_mu, log = TRUE) + Rz$z + log(Rz$w)

  K <- length(fit$P$cut); J <- matrix(NA_real_, length(fit$Ra$z), K)
  z <- fit$z; mu <- fit$mu; lpm <- fit$lpm; n <- fit$n
  for (ia in seq_along(fit$Ra$z)) {
    al <- exp(fit$Ra$z[ia]); blk <- .exact_blocks(fit, al)
    la <- if (latency == "weibull")
      log(fit$Ra$w[ia]) + fit$Ra$z[ia] + dgamma(al, a_al, rate = b_al, log = TRUE) else 0
    for (k in seq_len(K)) {
      c1 <- fit$P$cut[k]; g1 <- .seg(blk, 0, c1); g2 <- .seg(blk, c1, n)
      v <- switch(structure,
        none = g1$S + lse(lpm + g1$D * z - mu * g1$B + .lam_int(fit, g1$D, g1$A)),
        both = g1$S + g2$S +
               lse(lpm + g1$D * z - mu * g1$B + .lam_int(fit, g1$D, g1$A)) +
               lse(lpm + g2$D * z - mu * g2$B + .lam_int(fit, g2$D, g2$A)),
        cure = g1$S + g2$S +
               lse(lpm + (g1$D + g2$D) * z - mu * (g1$B + g2$B) +
                   .lam_int(fit, g1$D, g1$A) + .lam_int(fit, g2$D, g2$A)),
        latency = {
          h1 <- lpm + g1$D * z - mu * g1$B; h2 <- lpm + g2$D * z - mu * g2$B
          g1$S + g2$S + lse(outer(h1, h2, "+") + .lam_int(fit, g1$D + g2$D, outer(g1$A, g2$A, "+")))
        })
      J[ia, k] <- la + fit$P$logw[k] + v
    }
  }
  fit$J <- J
  fit$log_evidence <- lse(J)
  Pm <- exp(J - fit$log_evidence)
  fit$Q <- colSums(Pm); fit$Palpha <- rowSums(Pm)
  class(fit) <- "exactfit"
  fit
}

print.exactfit <- function(x, ...) {
  cat(sprintf("Exact fit: structure=%s latency=%s n=%d events=%d partitions=%d  log Z=%.4f\n",
              x$structure, x$latency, x$n, sum(x$d), length(x$P$cut), x$log_evidence))
  invisible(x)
}

## 2 log Bayes factor of structure `alt` against no threshold (same latency)
exact_2logBF <- function(y, d, x, alt = "both", latency = "exp", ...) {
  2 * (exact_fit(y, d, x, alt, latency, ...)$log_evidence -
       exact_fit(y, d, x, "none", latency, ...)$log_evidence)
}

## exact posterior of tau (Proposition 4): mean, sd, equal-tailed interval
exact_tau <- function(fit, probs = c(0.025, 0.5, 0.975)) {
  stopifnot(fit$structure != "none")
  Q <- fit$Q; lo <- fit$P$lo; hi <- fit$P$hi; mid <- (lo + hi) / 2; w <- hi - lo
  m <- sum(Q * mid); v <- sum(Q * (mid^2 + w^2 / 12)) - m^2
  cdf <- function(t) sum(Q * pmin(1, pmax(0, (t - lo) / w)))
  q <- vapply(probs, function(p) uniroot(function(t) cdf(t) - p, c(lo[1], hi[length(hi)]),
                                          tol = 1e-10)$root, numeric(1))
  c(mean = m, sd = sqrt(max(v, 0)), setNames(q, paste0("q", probs)))
}

## posterior probability of each integer cut-off (integer covariates)
exact_cutoff_prob <- function(fit) {
  k <- floor(fit$P$lo + 1e-9)
  tapply(fit$Q, k, sum)
}

## exact iid posterior draws by composition (Section 4.5)
exact_sample <- function(fit, S = 4000) {
  P <- as.vector(exp(fit$J - fit$log_evidence))      # column-major: index over (alpha, k)
  na <- nrow(fit$J); K <- ncol(fit$J)
  idx <- sample.int(length(P), S, replace = TRUE, prob = P) - 1
  ia <- idx %% na + 1; ik <- idx %/% na + 1
  out <- list(tau = rep(NA_real_, S), p1 = numeric(S), p2 = numeric(S),
              mu1 = numeric(S), mu2 = numeric(S), alpha = numeric(S))
  z <- fit$z; mu <- fit$mu; lpm <- fit$lpm; n <- fit$n; st <- fit$structure
  draw_node <- function(logp, m) { p <- exp(logp - max(logp)); sample.int(length(p), m, TRUE, p) }
  for (a in unique(ia)) {
    al <- exp(fit$Ra$z[a]); blk <- .exact_blocks(fit, al)
    for (k in unique(ik[ia == a])) {
      sel <- which(ia == a & ik == k); m <- length(sel); c1 <- fit$P$cut[k]
      g1 <- .seg(blk, 0, c1); g2 <- if (st == "none") g1 else .seg(blk, c1, n)
      if (st %in% c("both", "none")) {
        i1 <- draw_node(lpm + g1$D * z - mu * g1$B + .lam_int(fit, g1$D, g1$A), m)
        i2 <- if (st == "none") i1 else draw_node(lpm + g2$D * z - mu * g2$B + .lam_int(fit, g2$D, g2$A), m)
        l1 <- rgamma(m, g1$D + fit$r, rate = fit$s + g1$A[i1])
        l2 <- if (st == "none") l1 else rgamma(m, g2$D + fit$r, rate = fit$s + g2$A[i2])
      } else if (st == "cure") {
        i1 <- draw_node(lpm + (g1$D + g2$D) * z - mu * (g1$B + g2$B) +
                        .lam_int(fit, g1$D, g1$A) + .lam_int(fit, g2$D, g2$A), m); i2 <- i1
        l1 <- rgamma(m, g1$D + fit$r, rate = fit$s + g1$A[i1])
        l2 <- rgamma(m, g2$D + fit$r, rate = fit$s + g2$A[i1])
      } else {                                           # latency: lambda shared, 2-D over (mu1, mu2)
        W <- outer(lpm + g1$D * z - mu * g1$B, lpm + g2$D * z - mu * g2$B, "+") +
             .lam_int(fit, g1$D + g2$D, outer(g1$A, g2$A, "+"))
        gg <- draw_node(as.vector(W), m) - 1
        i1 <- gg %% length(z) + 1; i2 <- gg %/% length(z) + 1
        l1 <- rgamma(m, g1$D + g2$D + fit$r, rate = fit$s + g1$A[i1] + g2$A[i2]); l2 <- l1
      }
      out$mu1[sel] <- mu[i1]; out$mu2[sel] <- mu[i2]
      out$p1[sel] <- exp(-l1); out$p2[sel] <- exp(-l2); out$alpha[sel] <- al
      if (st != "none") out$tau[sel] <- runif(m, fit$P$lo[k], fit$P$hi[k])
    }
  }
  out
}

## fit all 8 models (4 structures x 2 latencies); returns fits + evidence table
exact_all_models <- function(y, d, x, ...) {
  grid <- expand.grid(structure = c("none", "cure", "latency", "both"),
                      latency = c("exp", "weibull"), stringsAsFactors = FALSE)
  fits <- lapply(seq_len(nrow(grid)), function(i)
    exact_fit(y, d, x, grid$structure[i], grid$latency[i], ...))
  lz <- vapply(fits, `[[`, numeric(1), "log_evidence")
  grid$logZ <- lz
  grid$twologBF_vs_M0 <- 2 * (lz - lz[ifelse(grid$latency == "exp", 1, 5)])
  grid$post_prob <- exp(lz - lse(lz))
  names(fits) <- paste(grid$structure, grid$latency, sep = "_")
  list(table = grid, fits = fits)
}

## model-averaged threshold posterior over the threshold structures
exact_model_average_tau <- function(all) {
  keep <- all$table$structure != "none"
  w <- exp(all$table$logZ[keep] - lse(all$table$logZ[keep]))
  f <- all$fits[keep]
  Q <- Reduce(`+`, Map(function(fi, wi) wi * fi$Q, f, w))
  avg <- f[[1]]; avg$Q <- Q
  list(fit_like = avg, summary = exact_tau(avg))
}

## exact posterior means and SDs of mu_j, lambda_j, p_j (and tau) for the structures with
## independent regimes ("both", "none"); no sampling error. Returns a matrix (mean, sd).
exact_moments <- function(fit) {
  stopifnot(fit$structure %in% c("both", "none"))
  Pm <- exp(fit$J - fit$log_evidence); n <- fit$n
  acc <- matrix(0, 6, 2, dimnames = list(c("mu[1]", "lambda[1]", "p[1]", "mu[2]", "lambda[2]", "p[2]"),
                                         c("m1", "m2")))
  for (ia in seq_along(fit$Ra$z)) {
    blk <- .exact_blocks(fit, exp(fit$Ra$z[ia]))
    for (k in seq_along(fit$P$cut)) {
      wk <- Pm[ia, k]; if (wk < 1e-300) next
      c1 <- fit$P$cut[k]
      segs <- if (fit$structure == "none") list(.seg(blk, 0, n), .seg(blk, 0, n))
              else list(.seg(blk, 0, c1), .seg(blk, c1, n))
      for (j in 1:2) {
        g <- segs[[j]]
        lw <- fit$lpm + g$D * fit$z - fit$mu * g$B + .lam_int(fit, g$D, g$A)
        w <- exp(lw - lse(lw)); q <- g$D + fit$r; v <- fit$s + g$A
        e <- rbind(c(sum(w * fit$mu), sum(w * fit$mu^2)),
                   c(sum(w * q / v), sum(w * q * (q + 1) / v^2)),
                   c(sum(w * exp(-q * log1p(1 / v))), sum(w * exp(-q * log1p(2 / v)))))
        acc[(3 * j - 2):(3 * j), ] <- acc[(3 * j - 2):(3 * j), ] + wk * e
      }
    }
  }
  out <- cbind(mean = acc[, "m1"], sd = sqrt(pmax(acc[, "m2"] - acc[, "m1"]^2, 0)))
  if (fit$structure == "both") { t <- exact_tau(fit); out <- rbind(out, tau = t[c("mean", "sd")]) }
  out
}
