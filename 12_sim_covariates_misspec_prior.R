## =============================================================================
## 12_sim_covariates_misspec_prior.R -- Section 7.5 and Supplement S2b, S3
##  (a) covariates in the cure part (Gibbs sampler)
##  (b) latency misspecification (exact engine: exponential vs Weibull fit)
##  (c) prior sensitivity of the Bayes factor (exact engine, same datasets)
## Runtime (8 cores): (a) ~30-60 min, (b) ~20 min, (c) ~10 min.
## =============================================================================
if (!file.exists(file.path("R", "01_exact_engine.R")) && file.exists(file.path("..", "R", "01_exact_engine.R"))) setwd("..")   # started inside scripts/
if (!file.exists(file.path("R", "01_exact_engine.R")))
  stop("Working directory is ", getwd(), "\n  Set it to the folder 'paper' of this repository (the one that contains R/, scripts/ and data/), e.g.\n  setwd(\"path/to/exactcure/paper\")", call. = FALSE)
for (f in list.files("R", full.names = TRUE)) source(f)
CORES <- max(1, parallel::detectCores() - 1)
dir.create("output", showWarnings = FALSE)
files <- normalizePath(list.files("R", full.names = TRUE))

## ---- (a) covariates ----
B_TRUE <- c(0.5, -0.7)
jobs <- list(); id <- 0
for (n in c(200, 400)) for (r in 1:200) { id <- id + 1; jobs[[id]] <- list(n = n, rep = r, seed = 4e6 + id) }
one_cov <- function(job) {
  set.seed(job$seed)
  s <- simulate_cp(job$n, beta = c(0.5, -0.7))
  D <- gibbs_run(gibbs_model(s$y, s$d, s$x, Z = s$Z), 5000, 1500, 2, store_ll = FALSE)$draws
  est <- list(tau = D$tau, p1 = exp(-D$phi[, 1]), p2 = exp(-D$phi[, 2]), mu1 = D$mu[, 1], mu2 = D$mu[, 2],
              beta1 = D$beta[, 1], beta2 = D$beta[, 2])
  tru <- c(tau = 1, p1 = 0.4, p2 = 0.15, mu1 = 0.5, mu2 = 1, beta1 = 0.5, beta2 = -0.7)
  do.call(rbind, lapply(names(est), function(k) data.frame(n = job$n, rep = job$rep, par = k, true = tru[[k]],
    est = mean(est[[k]]), lo = quantile(est[[k]], .025), hi = quantile(est[[k]], .975), cens = 1 - mean(s$d))))
}
A <- do.call(rbind, run_parallel(jobs, one_cov, CORES, files))
A$err <- A$est - A$true; A$cover <- as.numeric(A$lo <= A$true & A$true <= A$hi); A$width <- A$hi - A$lo
write.csv(A, "output/sim_covariates_raw.csv", row.names = FALSE)
print(summarise_sim(A, c("par", "n")), digits = 3)

## ---- (b) latency misspecification: Weibull truth (alpha = 2) ----
jobs <- list(); id <- 0
for (n in c(100, 200, 400)) for (r in 1:100) { id <- id + 1; jobs[[id]] <- list(n = n, rep = r, seed = 5e6 + id) }
one_mis <- function(job) {
  set.seed(job$seed); s <- simulate_cp(job$n, alpha = 2)
  tru <- c(tau = 1, p1 = 0.4, p2 = 0.15, mu1 = 0.5, mu2 = 1, alpha = 2)
  do.call(rbind, lapply(c("exp", "weibull"), function(lat) {
    E <- exact_fit(s$y, s$d, s$x, "both", lat); dr <- exact_sample(E, 4000)
    do.call(rbind, lapply(names(tru), function(k) {
      if (k == "alpha" && lat == "exp") return(NULL)
      v <- dr[[k]]
      data.frame(n = job$n, rep = job$rep, fit = lat, par = k, true = tru[[k]], est = mean(v),
                 lo = quantile(v, .025), hi = quantile(v, .975), cens = 1 - mean(s$d))
    }))
  }))
}
Mi <- do.call(rbind, run_parallel(jobs, one_mis, CORES, files))
Mi$err <- Mi$est - Mi$true; Mi$cover <- as.numeric(Mi$lo <= Mi$true & Mi$true <= Mi$hi); Mi$width <- Mi$hi - Mi$lo
write.csv(Mi, "output/sim_misspec_raw.csv", row.names = FALSE)
print(summarise_sim(Mi, c("fit", "par", "n")), digits = 3)

## ---- (c) prior sensitivity of 2 log BF (true structure vs M0), n = 200 ----
SCEN <- list(none = list(p = c(.3, .3), mu = c(.7, .7), alt = "cure"),
             cure = list(p = c(.4, .15), mu = c(.7, .7), alt = "cure"),
             both = list(p = c(.4, .15), mu = c(.5, 1), alt = "both"))
PRIORS <- list(default = list(), bmu_x4 = list(bmu_mult = 4), bmu_div4 = list(bmu_mult = 0.25),
               lambda_gamma05 = list(r = 0.5, s = 0.5), trim05 = list(q_lo = .05, q_hi = .95),
               trim15 = list(q_lo = .15, q_hi = .85))
jobs <- list(); id <- 0
for (sc in names(SCEN)) for (r in 1:100) { id <- id + 1; jobs[[id]] <- list(sc = sc, rep = r, seed = 6e6 + id, par = SCEN[[sc]], PRIORS = PRIORS) }
one_prior <- function(job) {
  set.seed(job$seed); s <- simulate_cp(200, p = job$par$p, mu = job$par$mu)
  do.call(rbind, lapply(names(job$PRIORS), function(pn) {
    pr <- job$PRIORS[[pn]]; bm <- median(s$y[s$d == 1]) * (if (is.null(pr$bmu_mult)) 1 else pr$bmu_mult)
    args <- list(b_mu = bm, r = if (is.null(pr$r)) 1 else pr$r, s = if (is.null(pr$s)) 1 else pr$s,
                 q_lo = if (is.null(pr$q_lo)) .1 else pr$q_lo, q_hi = if (is.null(pr$q_hi)) .9 else pr$q_hi)
    l1 <- do.call(exact_fit, c(list(s$y, s$d, s$x, job$par$alt), args))
    l0 <- do.call(exact_fit, c(list(s$y, s$d, s$x, "none"), args))
    data.frame(scenario = job$sc, rep = job$rep, prior = pn, two_log_bf = 2 * (l1$log_evidence - l0$log_evidence),
               tau_mean = exact_tau(l1)[["mean"]])
  }))
}
S3 <- do.call(rbind, run_parallel(jobs, one_prior, CORES, files))
write.csv(S3, "output/sim_prior_sensitivity_raw.csv", row.names = FALSE)
print(aggregate(cbind(declared = two_log_bf > 2, median_2logBF = two_log_bf) ~ scenario + prior, S3,
                function(v) c(m = mean(v), med = median(v))), digits = 3)
