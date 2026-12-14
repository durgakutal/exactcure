## =============================================================================
## 20_real_data.R -- Section 8 (Tables 4-7) for the three applications
## For each dataset:
##   1. exact evidence for all 8 models (4 structures x exponential/Weibull)
##   2. exact threshold posterior: best model, and model-averaged over structures
##   3. exact posterior draws -> cure fractions, latency rates, alpha
##   4. covariate-adjusted model (Gibbs sampler) + Chib marginal likelihood vs M0
##   5. smoothed-likelihood MLE comparator
## Output: printed tables + output/<dataset>_*.csv + output/<dataset>_exact.rds
## Runtime: about 5-15 min in total (the Chib estimates dominate).
## =============================================================================
if (!file.exists(file.path("R", "01_exact_engine.R")) && file.exists(file.path("..", "R", "01_exact_engine.R"))) setwd("..")   # started inside scripts/
if (!file.exists(file.path("R", "01_exact_engine.R")))
  stop("Working directory is ", getwd(), "\n  Set it to the folder 'paper' of this repository (the one that contains R/, scripts/ and data/), e.g.\n  setwd(\"path/to/exactcure/paper\")", call. = FALSE)
for (f in list.files("R", full.names = TRUE)) source(f)
source("scripts/data_prep.R")
dir.create("output", showWarnings = FALSE)
set.seed(2026)
dat <- load_all_data()

analyse <- function(name, D, n_iter = 8000, burn = 2000) {
  cat("\n=====================================================================\n")
  cat(sprintf("%s: n = %d, events = %d, censoring = %.1f%%, x range = [%.2f, %.2f]\n", toupper(name),
              nrow(D), sum(D$status), 100 * (1 - mean(D$status)), min(D$x), max(D$x)))
  y <- D$time; d <- D$status; x <- D$x

  ## 1. evidence table
  all <- exact_all_models(y, d, x)
  tab <- all$table
  cat("\nExact log evidence (2 log BF is against M0 with the same latency):\n")
  print(transform(tab, logZ = round(logZ, 3), twologBF_vs_M0 = round(twologBF_vs_M0, 2),
                  post_prob = signif(post_prob, 3)), row.names = FALSE)
  write.csv(tab, sprintf("output/%s_evidence.csv", name), row.names = FALSE)
  best_lat <- tab$latency[which.max(tab$logZ)]
  thr <- subset(tab, structure != "none" & latency == best_lat)
  best <- thr$structure[which.max(thr$logZ)]
  m0 <- tab$logZ[tab$structure == "none" & tab$latency == best_lat]
  bf <- 2 * (max(thr$logZ) - m0)
  cat(sprintf("\nPreferred latency: %s.  Best threshold structure: %s.  2 log BF vs M0 = %.2f -> %s\n",
              best_lat, best, bf, if (bf > 2) "threshold supported" else "no threshold"))
  lw <- tab$logZ[tab$structure == "both"]
  cat(sprintf("2 log BF, Weibull vs exponential (M_both): %.2f\n", 2 * (lw[2] - lw[1])))

  ## 2. threshold posterior
  fb <- all$fits[[paste(best, best_lat, sep = "_")]]
  tau_best <- exact_tau(fb)
  avg <- exact_model_average_tau(list(table = subset(tab, latency == best_lat),
                                      fits = all$fits[grepl(best_lat, names(all$fits), fixed = TRUE)]))
  cat("\nThreshold posterior (best model):\n"); print(round(tau_best, 3))
  cat("Threshold posterior (averaged over threshold structures):\n"); print(round(avg$summary, 3))
  if (all(abs(x - round(x)) < 1e-8)) {
    cat("Posterior probability of each integer cut-off rule 'x <= c' (best model):\n")
    print(round(exact_cutoff_prob(fb), 3))
  }

  ## 3. parameters
  dr <- exact_sample(fb, 20000)
  par <- rbind(tau = post_sum(dr$tau), p1 = post_sum(dr$p1), p2 = post_sum(dr$p2),
               mu1 = post_sum(dr$mu1), mu2 = post_sum(dr$mu2),
               alpha = if (best_lat == "weibull") post_sum(dr$alpha) else NULL,
               cure_diff = post_sum(dr$p1 - dr$p2), log_mu_ratio = post_sum(log(dr$mu2 / dr$mu1)))
  cat("\nPosterior summaries (exact iid draws):\n"); print(round(par, 4))
  write.csv(par, sprintf("output/%s_parameters.csv", name))
  saveRDS(list(all = all, best = fb, draws = dr, avg = avg), sprintf("output/%s_exact.rds", name))

  ## 4. covariate adjustment (Gibbs + Chib), threshold model vs no threshold
  Z <- design_Z(D)
  Mt <- gibbs_model(y, d, x, Z = Z, structure = best, latency = best_lat)
  M0 <- gibbs_model(y, d, x, Z = Z, structure = "none", latency = best_lat)
  ft <- gibbs_run(Mt, n_iter, burn, 2)
  cht <- chib_log_marginal(Mt, n_iter, burn, 1)
  ch0 <- chib_log_marginal(M0, n_iter, burn, 1)
  cat(sprintf("\nAdjusted for %s:\n", paste(sub("^z_", "", colnames(Z)), collapse = ", ")))
  cat(sprintf("  Chib log m: threshold model %.3f, M0 %.3f, 2 log BF = %.2f\n",
              cht$log_marginal, ch0$log_marginal, 2 * (cht$log_marginal - ch0$log_marginal)))
  gs <- gibbs_summary(ft, sub("^z_", "", colnames(Z)))
  print(round(gs, 3))
  cat(sprintf("  WAIC = %.1f, LPML = %.1f; acceptance: %s\n", waic(ft), lpml(ft),
              paste(names(ft$acc), round(ft$acc, 2), collapse = " ")))
  write.csv(gs, sprintf("output/%s_adjusted.csv", name))

  ## 5. smoothed-likelihood MLE comparator
  sm <- smle_fit(y, d, x, n_starts = 19, q_range = c(0.03, 0.97), cure_starts = c(-2, 0, 2))
  cat("\nSmoothed MLE (logistic kernel, h = n^-1/2; 171 starting values):\n"); print(round(unlist(sm), 4))
  cat(sprintf("  subjects with x > tau_hat: %d\n", sum(x > sm[["tau"]])))
  write.csv(t(unlist(sm)), sprintf("output/%s_smle.csv", name), row.names = FALSE)
  invisible(list(table = tab, tau = tau_best, avg = avg, par = par, adjusted = gs, smle = sm))
}

res <- list()
for (nm in names(dat)) {
  if (is.null(dat[[nm]])) { cat("\n", nm, ": data not available, skipped\n"); next }
  res[[nm]] <- analyse(nm, dat[[nm]])
}
saveRDS(res, "output/real_data_results.rds")
