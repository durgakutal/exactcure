## =============================================================================
## 00_utils.R  -- shared helpers
## Exact Bayesian inference for a promotion-time cure model with an unknown
## covariate threshold.  Base R only.
## =============================================================================

## 8-point Gauss-Legendre nodes/weights on [-1, 1]
.GL8 <- list(
  x = c(-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
         0.1834346424956498,  0.5255324099163290,  0.7966664774136267,  0.9602898564975363),
  w = c( 0.1012285362903763,  0.2223810344533745,  0.3137066458778873,  0.3626837833783620,
         0.3626837833783620,  0.3137066458778873,  0.2223810344533745,  0.1012285362903763))

## composite 8-point Gauss-Legendre rule on [lo, hi] with `panels` panels
gl_rule <- function(lo, hi, panels) {
  h   <- (hi - lo) / panels / 2
  mid <- lo + (2 * seq_len(panels) - 1) * h
  list(z = as.vector(outer(.GL8$x * h, mid, "+")),
       w = rep(.GL8$w * h, panels))
}

## numerically stable log(sum(exp(v)))
lse <- function(v) {
  m <- max(v)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(v - m)))
}

## threshold partitions: tau ~ U[L, U] with L, U the q_lo / q_hi sample quantiles of x.
## Interval k = [lo_k, hi_k); regime 1 = {x <= lo_k}; `cut` = #{x <= lo_k}.
make_partitions <- function(x, q_lo = 0.10, q_hi = 0.90) {
  xs <- sort(x)
  LU <- quantile(x, c(q_lo, q_hi), names = FALSE, type = 7)
  inner <- unique(xs[xs > LU[1] & xs < LU[2]])
  brk <- c(LU[1], inner, LU[2])
  lo <- head(brk, -1); hi <- tail(brk, -1)
  keep <- hi > lo
  lo <- lo[keep]; hi <- hi[keep]
  list(lo = lo, hi = hi, cut = findInterval(lo, xs),
       logw = log((hi - lo) / sum(hi - lo)), L = LU[1], U = LU[2])
}

## multivariate normal helpers (for the beta block)
rmvn1 <- function(mean, Sigma) as.vector(mean + t(chol(Sigma)) %*% rnorm(length(mean)))
dmvn_log <- function(x, mean, Sigma) {
  R <- chol(Sigma); u <- backsolve(R, x - mean, transpose = TRUE)
  -0.5 * length(x) * log(2 * pi) - sum(log(diag(R))) - 0.5 * sum(u^2)
}

## run a function over a list of jobs in parallel (works on Windows and Unix)
run_parallel <- function(jobs, FUN, cores = max(1, parallel::detectCores() - 1),
                         export_files = NULL) {
  if (cores <= 1) return(lapply(jobs, FUN))
  cl <- parallel::makeCluster(cores)
  on.exit(parallel::stopCluster(cl))
  if (!is.null(export_files))
    parallel::clusterCall(cl, function(f) { for (ff in f) source(ff); NULL }, export_files)
  parallel::parLapply(cl, jobs, FUN)
}

## posterior summary of a vector of draws
post_sum <- function(v, digits = 4) {
  round(c(mean = mean(v), median = median(v),
          lower = unname(quantile(v, 0.025)), upper = unname(quantile(v, 0.975))), digits)
}

## summarise simulation output (needs columns err, cover, width, cens)
summarise_sim <- function(raw, by) {
  grp <- split(raw, raw[by], drop = TRUE)
  do.call(rbind, lapply(grp, function(g) data.frame(g[1, by, drop = FALSE], reps = nrow(g),
    censoring = mean(g$cens), bias = mean(g$err), rmse = sqrt(mean(g$err^2)),
    coverage = mean(g$cover, na.rm = TRUE), median_width = median(g$width, na.rm = TRUE))))
}

## default latency-prior rate: median observed event time (median follow-up if no events)
default_b_mu <- function(y, d) if (any(d == 1)) median(y[d == 1]) else median(y)
