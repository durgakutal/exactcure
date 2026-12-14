## =============================================================================
## 00_selfcheck.R -- RUN THIS FIRST.
## Verifies the R implementation against (i) brute-force 2-D integration,
## (ii) quadrature refinement, (iii) Chib's estimator, and (iv) reference log
## evidences computed with the independently tested Python implementation on the
## three real datasets. Every check prints PASS/FAIL.
## Usage (from the project folder):  source("scripts/00_selfcheck.R")
## =============================================================================
if (!file.exists(file.path("R", "01_exact_engine.R")) && file.exists(file.path("..", "R", "01_exact_engine.R"))) setwd("..")   # started inside scripts/
if (!file.exists(file.path("R", "01_exact_engine.R")))
  stop("Working directory is ", getwd(), "\n  Set it to the folder 'paper' of this repository (the one that contains R/, scripts/ and data/), e.g.\n  setwd(\"path/to/exactcure/paper\")", call. = FALSE)
for (f in list.files("R", full.names = TRUE)) source(f)
set.seed(20261129)
ok <- function(name, cond, detail = "") {
  cat(sprintf("%-62s %s %s\n", name, if (isTRUE(cond)) "PASS" else "FAIL", detail)); invisible(cond)
}

## ---- (i) collapsed evidence vs brute-force 2-D integration (no analytic step) ----
brute_logZ <- function(y, d, x, structure, b_mu = median(y[d == 1])) {
  P <- if (structure == "none") list(cut = length(y), logw = 0) else make_partitions(x)
  o <- order(x); ys <- y[o]; ds <- d[o]; n <- length(y)
  lt <- seq(-6, 4, length.out = 300); lm <- seq(log(1 / b_mu) - 8, log(1 / b_mu) + 6, length.out = 300)
  th <- exp(lt); mu <- exp(lm); dA <- (lt[2] - lt[1]) * (lm[2] - lm[1])
  lpt <- dgamma(th, 1, 1, log = TRUE) + lt; lpm <- dgamma(mu, 1, rate = b_mu, log = TRUE) + lm
  Fm <- -expm1(-outer(ys, mu)); cF <- rbind(0, apply(Fm, 2, cumsum))
  cD <- c(0, cumsum(ds)); cB <- c(0, cumsum(ds * ys))
  regime <- function(a, b) {          # log int int L dpi(theta) dpi(mu) over the block (a, b]
    D <- cD[b + 1] - cD[a + 1]; B <- cB[b + 1] - cB[a + 1]; SF <- cF[b + 1, ] - cF[a + 1, ]
    L <- outer(D * lt + lpt, D * lm - mu * B + lpm, "+") - outer(th, SF)
    lse(L) + log(dA)
  }
  terms <- vapply(seq_along(P$cut), function(k)
    P$logw[k] + regime(0, P$cut[k]) + (if (structure == "none") 0 else regime(P$cut[k], n)), 1)
  lse(terms)
}
sim <- simulate_cp(100)
for (st in c("both", "none")) {
  e <- exact_fit(sim$y, sim$d, sim$x, st)$log_evidence; b <- brute_logZ(sim$y, sim$d, sim$x, st)
  ok(sprintf("(i) exact vs brute force, %s", st), abs(e - b) < 0.01, sprintf("[%.4f vs %.4f]", e, b))
}

## ---- (ii) quadrature refinement ----
for (lat in c("exp", "weibull")) for (st in c("both", "latency")) {
  if (lat == "weibull" && st == "latency") next
  a <- exact_fit(sim$y, sim$d, sim$x, st, lat)$log_evidence
  b <- exact_fit(sim$y, sim$d, sim$x, st, lat, panels = 96, a_panels = 24)$log_evidence
  ok(sprintf("(ii) panel doubling, %s/%s", st, lat), abs(a - b) < 1e-4, sprintf("[diff %.1e]", abs(a - b)))
}

## ---- (iii) Chib (Gibbs) vs exact ----
M <- gibbs_model(sim$y, sim$d, sim$x, structure = "both")
ch <- chib_log_marginal(M, 4000, 1000)$log_marginal
ex <- exact_fit(sim$y, sim$d, sim$x, "both")$log_evidence
ok("(iii) Chib vs exact, M_both exponential", abs(ch - ex) < 0.15, sprintf("[%.3f vs %.3f]", ch, ex))
Mw <- gibbs_model(sim$y, sim$d, sim$x, structure = "both", latency = "weibull")
chw <- chib_log_marginal(Mw, 4000, 1000)$log_marginal
exw <- exact_fit(sim$y, sim$d, sim$x, "both", "weibull")$log_evidence
ok("(iii) Chib vs exact, M_both Weibull", abs(chw - exw) < 0.2, sprintf("[%.3f vs %.3f]", chw, exw))

## ---- (iv) reference values from the tested Python implementation ----
ref <- list(
  colon    = c(-1270.243, -1239.083, -1251.602, -1238.653, -1260.054, -1226.899, -1246.495, -1224.588),
  melanoma = c(-234.392, -223.979, -224.316, -224.342, -232.759, -221.611, -219.844, -219.968),
  e1684    = c(-383.985, -385.126, -384.780, -385.899, -386.515, -387.654, -387.257, -388.379))
source("scripts/data_prep.R")
dat <- load_all_data()
for (nm in names(dat)) {
  if (is.null(dat[[nm]])) { cat(sprintf("(iv) %-10s skipped (data not available)\n", nm)); next }
  D <- dat[[nm]]; tab <- exact_all_models(D$time, D$status, D$x)$table
  dev <- max(abs(tab$logZ - ref[[nm]]))
  ok(sprintf("(iv) reference log evidences, %s (8 models)", nm), dev < 0.005, sprintf("[max diff %.4f]", dev))
}

## ---- (v) large-n accuracy of the zoomed grid against a fine full-range reference (about 1 min) ----
for (cfg in list(list(n = 1600, lat = "exp", ref = 800, aref = 12), list(n = 800, lat = "weibull", ref = 160, aref = 48))) {
  set.seed(cfg$n); s5 <- simulate_cp(cfg$n, alpha = if (cfg$lat == "weibull") 1.5 else 1)
  a5 <- exact_fit(s5$y, s5$d, s5$x, "both", cfg$lat)
  b5 <- exact_fit(s5$y, s5$d, s5$x, "both", cfg$lat, panels = cfg$ref, a_panels = cfg$aref, zoom = FALSE)
  e5 <- max(abs(a5$log_evidence - b5$log_evidence), abs(exact_tau(a5)[["mean"]] - exact_tau(b5)[["mean"]]))
  ok(sprintf("(v) zoomed grid, n = %d, %s", cfg$n, cfg$lat), e5 < 1e-5, sprintf("[max diff %.1e]", e5))
}
cat("\nAll checks must PASS before running the simulation and real-data scripts.\n")
