## =============================================================================
## 50_screening.R -- Section 8.4: exact threshold screening over candidate covariates
## (i)  For each dataset, every candidate covariate is screened for a threshold with the
##      exact engine: all eight models (4 structures x 2 latencies) on the original data.
## (ii) Bootstrap stability: the screen (M_0, M_cure, M_both, exponential latency) is
##      repeated on B resamples of the subjects.
## (iii) Cost: the total exact time is compared with the measured cost of one Gibbs + Chib
##      fit, multiplied by the number of fits the same screen would need with MCMC.
## Outputs: output/screening_full.csv, output/screening_boot_raw.csv,
##          output/screening_boot_summary.csv, output/screening_cost.csv,
##          figures/fig5_screening.png
## Runtime: about 15-40 min on one core (the full 8-model fits with Weibull latency dominate).
## =============================================================================
if (!file.exists(file.path("R", "01_exact_engine.R")) && file.exists(file.path("..", "R", "01_exact_engine.R"))) setwd("..")
if (!file.exists(file.path("R", "01_exact_engine.R")))
  stop("Set the working directory to the folder 'paper' of this repository", call. = FALSE)
for (f in list.files("R", full.names = TRUE)) source(f)
source("scripts/data_prep.R")
dir.create("output", showWarnings = FALSE); dir.create("figures", showWarnings = FALSE)

B <- 100                      # bootstrap resamples per dataset
MCMC <- list(n_iter = 8000, burn = 2000)   # the settings used for the adjusted analyses (Section 8)

## ---- candidate covariates (all continuous or ordinal ones available) ----
dat <- load_all_data()
cand <- list()
if (!is.null(dat$colon)) {
  D <- dat$colon
  cand$colon <- list(y = D$time, d = D$status, X = data.frame(nodes = D$x, age = D$z_age))
}
if (!is.null(dat$melanoma)) {
  D <- dat$melanoma
  X <- data.frame(thickness = D$x, age = D$z_age)
  if (requireNamespace("boot", quietly = TRUE) && nrow(boot::melanoma) == nrow(D) &&
      isTRUE(all.equal(boot::melanoma$thickness, D$x)))
    X$year <- boot::melanoma$year                       # year of operation
  cand$melanoma <- list(y = D$time, d = D$status, X = X)
}
if (!is.null(dat$e1684)) {
  D <- dat$e1684
  cand$e1684 <- list(y = D$time, d = D$status, X = data.frame(age = D$x))
}

## ---- (i) full eight-model screen on the original data ----
full <- list(); t_full <- 0
for (nm in names(cand)) {
  C <- cand[[nm]]
  for (v in names(C$X)) {
    t0 <- proc.time()[["elapsed"]]
    all <- exact_all_models(C$y, C$d, C$X[[v]])
    secs <- proc.time()[["elapsed"]] - t0; t_full <- t_full + secs
    tb <- all$table; tb$model <- paste(tb$structure, tb$latency)
    thr <- tb$structure != "none"
    best <- which.max(ifelse(thr, tb$logZ, -Inf)); best0 <- which.max(ifelse(thr, -Inf, tb$logZ))
    avg <- exact_model_average_tau(all)$summary
    full[[length(full) + 1]] <- data.frame(dataset = nm, covariate = v, n = length(C$y), events = sum(C$d),
      partitions = length(all$fits[[1 + 1]]$P$cut),
      best_model = tb$model[best], twologBF_best_vs_best_M0 = 2 * (tb$logZ[best] - tb$logZ[best0]),
      P_threshold = sum(tb$post_prob[thr]),
      tau_median = avg[["q0.5"]], tau_lower = avg[["q0.025"]], tau_upper = avg[["q0.975"]],
      seconds = secs)
    cat(sprintf("%-9s %-10s best %-15s 2logBF %7.1f  P(threshold) %.3f  tau %6.2f (%6.2f, %6.2f)  %5.1fs\n",
                nm, v, tb$model[best], 2 * (tb$logZ[best] - tb$logZ[best0]), sum(tb$post_prob[thr]),
                avg[["q0.5"]], avg[["q0.025"]], avg[["q0.975"]], secs))
  }
}
full <- do.call(rbind, full)
write.csv(full, "output/screening_full.csv", row.names = FALSE)

## ---- (ii) bootstrap stability (exponential latency; M_0, M_cure, M_both) ----
boot_raw <- list(); t_boot <- 0
for (nm in names(cand)) {
  C <- cand[[nm]]
  t0 <- proc.time()[["elapsed"]]
  r <- exact_screen_boot(C$y, C$d, C$X, B = B, seed = 2026)
  t_boot <- t_boot + proc.time()[["elapsed"]] - t0
  r$dataset <- nm; boot_raw[[nm]] <- r
  cat(sprintf("bootstrap %-9s done (%d resamples x %d covariates)\n", nm, B, ncol(C$X)))
}
boot_raw <- do.call(rbind, boot_raw)
write.csv(boot_raw, "output/screening_boot_raw.csv", row.names = FALSE)
boot_sum <- do.call(rbind, lapply(split(boot_raw, list(boot_raw$dataset, boot_raw$covariate), drop = TRUE), function(g)
  data.frame(dataset = g$dataset[1], covariate = g$covariate[1], resamples = nrow(g),
             detect_rate = mean(g$twologBF > 2, na.rm = TRUE),
             median_twologBF = median(g$twologBF, na.rm = TRUE),
             tau_median_q25 = quantile(g$tau_median[g$twologBF > 2], 0.25, na.rm = TRUE, names = FALSE),
             tau_median_q50 = median(g$tau_median[g$twologBF > 2], na.rm = TRUE),
             tau_median_q75 = quantile(g$tau_median[g$twologBF > 2], 0.75, na.rm = TRUE, names = FALSE),
             mean_seconds_per_screen = mean(g$seconds))))
boot_sum <- boot_sum[order(boot_sum$dataset, -boot_sum$detect_rate), ]
write.csv(boot_sum, "output/screening_boot_summary.csv", row.names = FALSE)
cat("\nBootstrap summary (detect = 2 log BF > 2 for the better of M_cure / M_both vs M_0, exponential latency):\n")
print(transform(boot_sum, detect_rate = round(detect_rate, 2), median_twologBF = round(median_twologBF, 1),
                tau_median_q25 = signif(tau_median_q25, 3), tau_median_q50 = signif(tau_median_q50, 3),
                tau_median_q75 = signif(tau_median_q75, 3), mean_seconds_per_screen = round(mean_seconds_per_screen, 2)),
      row.names = FALSE)

## ---- (iii) cost: measured exact time vs projected MCMC (Gibbs + Chib) time ----
## One Gibbs + Chib fit (M_both, exponential latency, the paper's settings) is timed on each
## dataset's first candidate covariate; the MCMC cost of the screen is that time multiplied by
## the number of model fits the screen needs. Weibull and M_lat fits are slower with MCMC,
## so the projection is a lower bound for the full eight-model screen.
cost <- list()
for (nm in names(cand)) {
  C <- cand[[nm]]
  M <- gibbs_model(C$y, C$d, C$X[[1]], structure = "both")
  set.seed(1)
  t_mcmc <- system.time(chib_log_marginal(M, MCMC$n_iter, MCMC$burn))[["elapsed"]]
  nfit_full <- 8 * ncol(C$X); nfit_boot <- 3 * ncol(C$X) * B
  cost[[nm]] <- data.frame(dataset = nm, n = length(C$y), covariates = ncol(C$X),
    seconds_per_mcmc_fit = t_mcmc,
    full_screen_fits = nfit_full,
    full_exact_seconds = sum(full$seconds[full$dataset == nm]),
    full_mcmc_seconds_projected = nfit_full * t_mcmc,
    boot_fits = nfit_boot,
    boot_exact_seconds = sum(boot_raw$seconds[boot_raw$dataset == nm]),
    boot_mcmc_seconds_projected = nfit_boot * t_mcmc)
}
cost <- do.call(rbind, cost)
tot <- data.frame(dataset = "total", n = NA, covariates = sum(cost$covariates), seconds_per_mcmc_fit = NA,
                  full_screen_fits = sum(cost$full_screen_fits), full_exact_seconds = sum(cost$full_exact_seconds),
                  full_mcmc_seconds_projected = sum(cost$full_mcmc_seconds_projected),
                  boot_fits = sum(cost$boot_fits), boot_exact_seconds = sum(cost$boot_exact_seconds),
                  boot_mcmc_seconds_projected = sum(cost$boot_mcmc_seconds_projected))
cost <- rbind(cost, tot)
write.csv(cost, "output/screening_cost.csv", row.names = FALSE)
cat("\nCost of the screen (seconds, one core). MCMC = Gibbs sampler + Chib marginal likelihood, projected:\n")
print(transform(cost, seconds_per_mcmc_fit = round(seconds_per_mcmc_fit, 1),
                full_exact_seconds = round(full_exact_seconds, 1), full_mcmc_seconds_projected = round(full_mcmc_seconds_projected),
                boot_exact_seconds = round(boot_exact_seconds, 1), boot_mcmc_seconds_projected = round(boot_mcmc_seconds_projected)),
      row.names = FALSE)
cat(sprintf("\nBootstrap screen: exact %.1f min vs MCMC about %.1f h (lower bound), ratio about %.0f.\n",
            tot$boot_exact_seconds / 60, tot$boot_mcmc_seconds_projected / 3600,
            tot$boot_mcmc_seconds_projected / tot$boot_exact_seconds))

## ---- Figure 5: bootstrap distribution of 2 log BF per candidate covariate ----
INK <- "#2b2f36"; GREY <- "#6b7079"; BLUE <- "#257de0"
bl <- boot_raw[!is.na(boot_raw$twologBF), ]
bl$lab <- paste0(bl$dataset, ": ", bl$covariate)
lev <- unique(bl$lab[order(bl$dataset, bl$covariate)])
png("figures/fig5_screening.png", 1800, 200 + 140 * length(lev), res = 220)
par(mar = c(4.4, 11, 1, 1))
v <- pmax(pmin(bl$twologBF, 200), -20)                       # clip for display
plot(NA, xlim = c(-20, 200), ylim = c(0.5, length(lev) + 0.5), axes = FALSE,
     xlab = "2 log BF, best threshold structure vs no threshold (bootstrap)", ylab = "")
abline(v = c(0, 2, 6, 10), col = c(GREY, "#e6e7ea", "#e6e7ea", "#e6e7ea"), lty = c(1, 2, 2, 2))
for (i in seq_along(lev)) {
  vi <- v[bl$lab == lev[i]]
  points(vi, i + runif(length(vi), -0.25, 0.25), pch = 16, cex = 0.5, col = adjustcolor(BLUE, 0.5))
  segments(median(vi), i - 0.35, median(vi), i + 0.35, lwd = 2.5, col = INK)
}
axis(1, col = GREY, col.axis = INK); axis(2, at = seq_along(lev), labels = lev, las = 1, tick = FALSE, col.axis = INK)
box(bty = "l", col = GREY)
dev.off()
cat("Wrote output/screening_*.csv and figures/fig5_screening.png\n")
