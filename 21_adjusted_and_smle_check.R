## =============================================================================
## 21_adjusted_and_smle_check.R  (run after 20_real_data.R)
##  (a) Monte Carlo error of the covariate-adjusted Bayes factors: Chib's estimate
##      repeated with 2 seeds, for the preferred model (best structure + latency from the
##      exact analysis) and for exponential M_both (the specification used in the earlier draft).
##  (b) Smoothed MLE re-fitted from 171 starting values over the full covariate range
##      (the 9-start search can miss the far-out degenerate maximum in E1684).
## Output: output/adjusted_bf_check.csv, output/smle_check.csv
## Runtime: about 30-60 min (colon dominates).
## =============================================================================
if (!file.exists(file.path("R", "01_exact_engine.R")) && file.exists(file.path("..", "R", "01_exact_engine.R"))) setwd("..")
if (!file.exists(file.path("R", "01_exact_engine.R")))
  stop("Set the working directory to the folder 'paper' of this repository", call. = FALSE)
for (f in list.files("R", full.names = TRUE)) source(f)
source("scripts/data_prep.R")
dat <- load_all_data()
N_ITER <- 8000; BURN <- 2000; SEEDS <- c(101, 202)

rows <- list(); sm_rows <- list()
for (nm in names(dat)) {
  D <- dat[[nm]]; if (is.null(D)) next
  y <- D$time; d <- D$status; x <- D$x; Z <- design_Z(D)
  rds <- sprintf("output/%s_exact.rds", nm)
  tab <- if (file.exists(rds)) readRDS(rds)$all$table else exact_all_models(y, d, x)$table
  lat <- tab$latency[which.max(tab$logZ)]
  thr <- subset(tab, structure != "none" & latency == lat)
  specs <- unique(data.frame(label = c("preferred", "M_both exponential"),
                             structure = c(thr$structure[which.max(thr$logZ)], "both"),
                             latency = c(lat, "exp")))
  for (i in seq_len(nrow(specs))) for (seed in SEEDS) {
    set.seed(seed)
    lt <- chib_log_marginal(gibbs_model(y, d, x, Z = Z, structure = specs$structure[i], latency = specs$latency[i]),
                            N_ITER, BURN, 1)$log_marginal
    l0 <- chib_log_marginal(gibbs_model(y, d, x, Z = Z, structure = "none", latency = specs$latency[i]),
                            N_ITER, BURN, 1)$log_marginal
    rows[[length(rows) + 1]] <- data.frame(dataset = nm, spec = specs$label[i], structure = specs$structure[i],
                                           latency = specs$latency[i], seed = seed, logm_threshold = lt,
                                           logm_M0 = l0, two_log_BF = 2 * (lt - l0))
    cat(sprintf("%-9s %-19s (%s, %s) seed %d: 2 log BF = %6.2f\n", nm, specs$label[i],
                specs$structure[i], specs$latency[i], seed, 2 * (lt - l0)))
  }
  sm <- smle_fit(y, d, x, n_starts = 19, q_range = c(0.03, 0.97), cure_starts = c(-2, 0, 2))
  sm_rows[[nm]] <- data.frame(dataset = nm, t(round(sm, 4)), n_above_tau = sum(x > sm[["tau"]]))
}
A <- do.call(rbind, rows); S <- do.call(rbind, sm_rows)
dir.create("output", showWarnings = FALSE)
write.csv(A, "output/adjusted_bf_check.csv", row.names = FALSE)
write.csv(S, "output/smle_check.csv", row.names = FALSE)
cat("\nAdjusted 2 log BF (mean and range over seeds):\n")
print(aggregate(two_log_BF ~ dataset + spec + structure + latency, A,
                function(v) round(c(mean = mean(v), min = min(v), max = max(v)), 2)))
cat("\nSmoothed MLE, global search:\n"); print(S, row.names = FALSE)
