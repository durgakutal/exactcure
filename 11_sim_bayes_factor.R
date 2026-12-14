## =============================================================================
## 11_sim_bayes_factor.R -- Section 7.4 (Table 3 and the latency comparison)
## Exact evidence for M0, M_cure, M_lat, M_both on data from each true structure.
## Runtime (REPS = 200, 8 cores): about 15-30 min.
## =============================================================================
if (!file.exists(file.path("R", "01_exact_engine.R")) && file.exists(file.path("..", "R", "01_exact_engine.R"))) setwd("..")   # started inside scripts/
if (!file.exists(file.path("R", "01_exact_engine.R")))
  stop("Working directory is ", getwd(), "\n  Set it to the folder 'paper' of this repository (the one that contains R/, scripts/ and data/), e.g.\n  setwd(\"path/to/exactcure/paper\")", call. = FALSE)
for (f in list.files("R", full.names = TRUE)) source(f)
REPS <- 200; CORES <- max(1, parallel::detectCores() - 1)
dir.create("output", showWarnings = FALSE)
files <- normalizePath(list.files("R", full.names = TRUE))
SCEN <- list(none    = list(p = c(0.30, 0.30), mu = c(0.7, 0.7)),
             both    = list(p = c(0.40, 0.15), mu = c(0.5, 1.0)),
             cure    = list(p = c(0.40, 0.15), mu = c(0.7, 0.7)),
             latency = list(p = c(0.30, 0.30), mu = c(0.4, 1.2)))

## ---- Part B: structure selection ----
jobs <- list(); id <- 0
for (sc in names(SCEN)) for (n in c(100, 200, 400)) for (r in seq_len(REPS)) {
  id <- id + 1; jobs[[id]] <- list(sc = sc, n = n, rep = r, seed = 2e6 + id, par = SCEN[[sc]])
}
one_B <- function(job) {
  set.seed(job$seed)
  s <- simulate_cp(job$n, p = job$par$p, mu = job$par$mu)
  lz <- vapply(c("none", "cure", "latency", "both"), function(m)
    exact_fit(s$y, s$d, s$x, m, panels = 32)$log_evidence, 1)
  data.frame(scenario = job$sc, n = job$n, rep = job$rep, t(lz))
}
B <- do.call(rbind, run_parallel(jobs, one_B, CORES, files))
write.csv(B, "output/sim_bf_raw.csv", row.names = FALSE)
L <- as.matrix(B[, c("none", "cure", "latency", "both")])
B$pick <- colnames(L)[max.col(L, ties.method = "first")]
B$declared <- 2 * (apply(L[, -1], 1, max) - L[, 1]) > 2
B$declared6 <- 2 * (apply(L[, -1], 1, max) - L[, 1]) > 6
B$correct <- B$pick == B$scenario
cat("\nProportion declaring a threshold (2 log BF > 2) and selecting the true structure:\n")
print(aggregate(cbind(declared, declared6, correct) ~ scenario + n, B, mean), digits = 3)

## ---- Part C: Weibull vs exponential latency (n = 200) ----
jobsC <- list(); id <- 0
for (sc in c("exp", "weib")) for (r in seq_len(REPS %/% 2)) {
  id <- id + 1; jobsC[[id]] <- list(sc = sc, rep = r, seed = 3e6 + id)
}
one_C <- function(job) {
  set.seed(job$seed)
  s <- simulate_cp(200, alpha = if (job$sc == "weib") 2 else 1)
  g <- expand.grid(st = c("none", "both"), lat = c("exp", "weibull"), stringsAsFactors = FALSE)
  lz <- vapply(seq_len(nrow(g)), function(i) exact_fit(s$y, s$d, s$x, g$st[i], g$lat[i], panels = 32)$log_evidence, 1)
  data.frame(scenario = job$sc, rep = job$rep, t(setNames(lz, paste(g$st, g$lat, sep = "_"))))
}
C <- do.call(rbind, run_parallel(jobsC, one_C, CORES, files))
write.csv(C, "output/sim_latency_raw.csv", row.names = FALSE)
C$weibull_preferred <- C$both_weibull > C$both_exp
C$two_log_bf_weib_vs_exp <- 2 * (C$both_weibull - C$both_exp)
print(aggregate(cbind(weibull_preferred, two_log_bf_weib_vs_exp) ~ scenario, C,
                function(v) c(mean = mean(v), median = median(v))), digits = 3)
