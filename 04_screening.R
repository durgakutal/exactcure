## =============================================================================
## 04_screening.R -- exact threshold screening over several candidate covariates
## For every candidate covariate, fit the chosen structures exactly, return the Bayes factor
## of the best threshold structure against M_0 and the model-averaged threshold posterior.
## Because each fit is deterministic and fast, the screen can be repeated on bootstrap
## resamples to see how stable the detected threshold is.
## =============================================================================

## y, d: survival time and event indicator; X: data frame or matrix of candidate covariates
## (one column per covariate, named). Returns one row per covariate.
exact_screen <- function(y, d, X, structures = c("none", "cure", "both"), latency = "exp",
                         min_partitions = 2, ...) {
  X <- as.data.frame(X)
  if (!"none" %in% structures) structures <- c("none", structures)
  rows <- lapply(names(X), function(v) {
    x <- X[[v]]
    P <- make_partitions(x)
    if (length(P$cut) < min_partitions)
      return(data.frame(covariate = v, partitions = length(P$cut), best_structure = NA,
                        twologBF = NA, tau_median = NA, tau_lower = NA, tau_upper = NA,
                        P_threshold = NA, seconds = 0))
    t0 <- proc.time()[["elapsed"]]
    fits <- lapply(structures, function(s) exact_fit(y, d, x, s, latency, ...))
    names(fits) <- structures
    lz <- vapply(fits, `[[`, numeric(1), "log_evidence")
    thr <- setdiff(structures, "none")
    best <- thr[which.max(lz[thr])]
    w <- exp(lz[thr] - lse(lz[thr]))
    avg <- fits[[thr[1]]]
    avg$Q <- Reduce(`+`, Map(function(f, wi) wi * f$Q, fits[thr], w))
    ts <- exact_tau(avg)
    secs <- proc.time()[["elapsed"]] - t0
    data.frame(covariate = v, partitions = length(P$cut), best_structure = best,
               twologBF = 2 * (lz[[best]] - lz[["none"]]),
               tau_median = ts[["q0.5"]], tau_lower = ts[["q0.025"]], tau_upper = ts[["q0.975"]],
               P_threshold = 1 - exp(lz[["none"]] - lse(lz)),   # equal prior model probabilities
               seconds = secs)
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL
  out
}

## bootstrap stability of exact_screen(): B resamples of the subjects
exact_screen_boot <- function(y, d, X, B = 100, seed = 1, ...) {
  X <- as.data.frame(X); set.seed(seed); n <- length(y)
  res <- lapply(seq_len(B), function(b) {
    i <- sample.int(n, n, replace = TRUE)
    s <- exact_screen(y[i], d[i], X[i, , drop = FALSE], ...)
    s$rep <- b; s
  })
  do.call(rbind, res)
}
