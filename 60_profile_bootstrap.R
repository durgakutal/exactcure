## =============================================================================
## 60_profile_bootstrap.R -- Section 7.2, Table 2 (new):
## exact posterior vs the unsmoothed profile-likelihood MLE with bootstrap intervals.
##
## Same data as 10_sim_threshold.R (same seeds and job order), M_both, exponential latency,
## 2 covariate designs x 2 censoring levels x n in {100, 200, 400} x REPS replications.
## Intervals for tau:
##   exact        95% equal-tailed credible interval (one fit, no resampling)
##   percentile   ordinary n-out-of-n nonparametric bootstrap, B resamples
##   m_out_of_n   m-out-of-n bootstrap, m = ceiling(n^0.8), using the n-rate of tau_hat
## The ordinary bootstrap is known to be inconsistent for a threshold (Yu 2014;
## Xu, Sen and Ying 2014); the m-out-of-n bootstrap is the standard remedy.
## Runtime (REPS = 200, B = 200, 8 cores): roughly 30-60 min.
## Output: output/profile_boot_raw.csv, output/profile_boot_summary.csv
## =============================================================================
if (!file.exists(file.path("R", "01_exact_engine.R")) && file.exists(file.path("..", "R", "01_exact_engine.R"))) setwd("..")
if (!file.exists(file.path("R", "01_exact_engine.R")))
  stop("Set the working directory to the folder 'paper' of this repository.", call. = FALSE)
for (f in list.files("R", full.names = TRUE)) source(f)
REPS <- 200; B <- 200; CORES <- max(1, parallel::detectCores() - 1)
dir.create("output", showWarnings = FALSE)
files <- normalizePath(list.files("R", full.names = TRUE))

jobs <- list(); id <- 0
for (xd in c("unif", "tnorm")) for (cr in c(0.05, 0.30)) for (n in c(100, 200, 400)) for (r in seq_len(REPS)) {
  id <- id + 1; jobs[[id]] <- list(xd = xd, cr = cr, n = n, rep = r, seed = 1e6 + id, B = B)
}

one_rep <- function(job) {
  set.seed(job$seed); tau0 <- if (job$xd == "unif") 1 else 1.5
  s <- simulate_cp(job$n, tau = tau0, x_dist = job$xd, cens_rate = job$cr)   # identical to 10_sim
  t1 <- proc.time()[["elapsed"]]
  E <- exact_fit(s$y, s$d, s$x, "both"); tt <- exact_tau(E)
  t2 <- proc.time()[["elapsed"]]
  set.seed(job$seed + 5e6)
  pb <- profile_boot(s$y, s$d, s$x, B = job$B)
  t3 <- proc.time()[["elapsed"]]
  data.frame(x_dist = job$xd, cens_rate = job$cr, n = job$n, rep = job$rep, cens = 1 - mean(s$d),
             method = c("exact", "percentile", "m_out_of_n"), true = tau0,
             est = c(tt[["mean"]], pb$fit[["tau"]], pb$fit[["tau"]]),
             lo = c(tt[["q0.025"]], pb$percentile[1], pb$m_out_of_n[1]),
             hi = c(tt[["q0.975"]], pb$percentile[2], pb$m_out_of_n[2]),
             seconds = c(t2 - t1, t3 - t2, t3 - t2))
}

t0 <- Sys.time()
raw <- do.call(rbind, run_parallel(jobs, one_rep, CORES, files))
write.csv(raw, "output/profile_boot_raw.csv", row.names = FALSE)
cat("elapsed:", format(Sys.time() - t0), "\n")

raw$err <- raw$est - raw$true
raw$cover <- as.numeric(raw$lo <= raw$true & raw$true <= raw$hi)
raw$width <- raw$hi - raw$lo
tab <- summarise_sim(raw, c("method", "x_dist", "cens_rate", "n"))
tab$median_seconds <- unlist(lapply(split(raw$seconds, raw[c("method", "x_dist", "cens_rate", "n")], drop = TRUE), median))
tab <- tab[order(tab$x_dist, tab$cens_rate, tab$n, tab$method), ]
write.csv(tab, "output/profile_boot_summary.csv", row.names = FALSE)
print(tab[, c("method", "x_dist", "cens_rate", "n", "rmse", "coverage", "median_width", "median_seconds")],
      digits = 3, row.names = FALSE)
