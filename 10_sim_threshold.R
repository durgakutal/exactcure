## =============================================================================
## 10_sim_threshold.R -- Section 7.2-7.3 (Tables 1, 2, S2a)
## Exact posterior vs Gibbs sampler vs smoothed MLE, M_both with exponential latency.
## 2 designs x 2 censoring levels x 3 sample sizes x REPS replications.
## Runtime (REPS = 200, 8 cores): about 1-2 h, dominated by the Gibbs fits and the SMLE.
## Set RUN_GIBBS <- FALSE to skip the sampler (exact + SMLE only: much faster).
## =============================================================================
if (!file.exists(file.path("R", "01_exact_engine.R")) && file.exists(file.path("..", "R", "01_exact_engine.R"))) setwd("..")   # started inside scripts/
if (!file.exists(file.path("R", "01_exact_engine.R")))
  stop("Working directory is ", getwd(), "\n  Set it to the folder 'paper' of this repository (the one that contains R/, scripts/ and data/), e.g.\n  setwd(\"path/to/exactcure/paper\")", call. = FALSE)
for (f in list.files("R", full.names = TRUE)) source(f)
REPS <- 200; RUN_GIBBS <- TRUE; CORES <- max(1, parallel::detectCores() - 1)
dir.create("output", showWarnings = FALSE)
files <- normalizePath(list.files("R", full.names = TRUE))
truth <- c(p1 = 0.40, p2 = 0.15, mu1 = 0.5, mu2 = 1.0)

jobs <- list(); id <- 0
for (xd in c("unif", "tnorm")) for (cr in c(0.05, 0.30)) for (n in c(100, 200, 400)) for (r in seq_len(REPS)) {
  id <- id + 1; jobs[[id]] <- list(xd = xd, cr = cr, n = n, rep = r, seed = 1e6 + id, gibbs = RUN_GIBBS)
}

one_rep <- function(job) {
  set.seed(job$seed); tau0 <- if (job$xd == "unif") 1 else 1.5
  truth <- c(p1 = 0.40, p2 = 0.15, mu1 = 0.5, mu2 = 1.0)      # local: workers don't see globals
  s <- simulate_cp(job$n, tau = tau0, x_dist = job$xd, cens_rate = job$cr)
  E <- exact_fit(s$y, s$d, s$x, "both"); E0 <- exact_fit(s$y, s$d, s$x, "none")
  tt <- exact_tau(E); dr <- exact_sample(E, 4000)
  row <- function(method, par, true, est, lo, hi) data.frame(method, par, true, est, lo, hi)
  out <- row("exact", "tau", tau0, tt[["mean"]], tt[["q0.025"]], tt[["q0.975"]])
  for (k in names(truth)) out <- rbind(out, row("exact", k, truth[[k]], mean(dr[[k]]),
                                                quantile(dr[[k]], .025), quantile(dr[[k]], .975)))
  if (job$gibbs) {
    G <- gibbs_run(gibbs_model(s$y, s$d, s$x), 5000, 1500, 2, store_ll = FALSE)$draws
    gv <- list(tau = G$tau, p1 = exp(-G$phi[, 1]), p2 = exp(-G$phi[, 2]), mu1 = G$mu[, 1], mu2 = G$mu[, 2])
    for (k in names(gv)) out <- rbind(out, row("gibbs", k, if (k == "tau") tau0 else truth[[k]],
                                               mean(gv[[k]]), quantile(gv[[k]], .025), quantile(gv[[k]], .975)))
  }
  sm <- smle_fit(s$y, s$d, s$x)
  se <- sm[["se_tau"]]
  out <- rbind(out, row("smle", "tau", tau0, sm[["tau"]], sm[["tau"]] - 1.96 * se, sm[["tau"]] + 1.96 * se))
  for (k in names(truth)) out <- rbind(out, row("smle", k, truth[[k]], sm[[k]], NA, NA))
  data.frame(x_dist = job$xd, cens_rate = job$cr, n = job$n, rep = job$rep, cens = 1 - mean(s$d),
        two_log_bf = 2 * (E$log_evidence - E0$log_evidence),
        smle_diverged = sm[["tau"]] < min(s$x) || sm[["tau"]] > max(s$x), out, row.names = NULL)
}

t0 <- Sys.time()
raw <- do.call(rbind, run_parallel(jobs, one_rep, CORES, files))
write.csv(raw, "output/sim_threshold_raw.csv", row.names = FALSE)
cat("elapsed:", format(Sys.time() - t0), "\n")

## ---- summaries (SMLE runs with tau outside the covariate range are excluded) ----
raw <- subset(raw, !(method == "smle" & smle_diverged))
raw$err <- raw$est - raw$true
raw$cover <- with(raw, ifelse(is.na(lo), NA, as.numeric(lo <= true & true <= hi)))
raw$width <- raw$hi - raw$lo
tab <- summarise_sim(raw, c("method", "par", "x_dist", "cens_rate", "n"))
tab <- tab[order(tab$par, tab$x_dist, tab$cens_rate, tab$n, tab$method), ]
write.csv(tab, "output/sim_threshold_summary.csv", row.names = FALSE)
print(subset(tab, par == "tau")[, c("method", "x_dist", "cens_rate", "n", "bias", "rmse", "coverage", "median_width")], digits = 3)
all_raw <- read.csv("output/sim_threshold_raw.csv")
cat("SMLE runs excluded (diverged):", sum(all_raw$smle_diverged & all_raw$method == "smle" & all_raw$par == "tau"), "\n")
cat("Power of the exact Bayes factor (2 log BF > 2):\n")
print(aggregate(I(two_log_bf > 2) ~ x_dist + cens_rate + n, subset(raw, method == "exact" & par == "tau"), mean))
