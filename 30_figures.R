## =============================================================================
## 30_figures.R -- Figures 2-4 of the paper (needs output/*_exact.rds from 20_real_data.R)
##  Fig 1: (a) colon, posterior probability of each lymph-node cut-off (Weibull M_both)
##         (b) E1684, exact posterior density of the age threshold under exponential M_both
##  Fig 2: colon, Kaplan-Meier by cut-off with posterior population survival (Weibull M_both)
##  Fig 3: (a) melanoma, model-averaged threshold posterior with AJCC T boundaries and the SMLE
##         (b) thin lesions, joint posterior of (mu1, p1) under exponential M_both
## =============================================================================
if (!file.exists(file.path("R", "01_exact_engine.R")) && file.exists(file.path("..", "R", "01_exact_engine.R"))) setwd("..")
if (!file.exists(file.path("R", "01_exact_engine.R")))
  stop("Set the working directory to the folder 'paper' of this repository", call. = FALSE)
for (f in list.files("R", full.names = TRUE)) source(f)
source("scripts/data_prep.R")
dir.create("figures", showWarnings = FALSE)
set.seed(2026)
BLUE <- "#257de0"; ORANGE <- "#f47230"; GREY <- "#6b7079"; GRID <- "#e6e7ea"; INK <- "#2b2f36"
dat <- load_all_data()
R <- lapply(setNames(nm = names(dat)), function(nm) readRDS(sprintf("output/%s_exact.rds", nm)))
## smoothed MLE: global search (21_adjusted_and_smle_check.R) if available
smle <- if (file.exists("output/smle_check.csv")) read.csv("output/smle_check.csv") else
  do.call(rbind, lapply(names(dat), function(nm) cbind(dataset = nm, read.csv(sprintf("output/%s_smle.csv", nm)))))
sm <- function(nm, v) smle[smle$dataset == nm, v]

steps <- function(fit) {                     # piecewise-constant posterior density of tau
  h <- fit$Q / (fit$P$hi - fit$P$lo)
  list(x = as.vector(rbind(fit$P$lo, fit$P$hi)), y = as.vector(rbind(h, h)))
}
frame <- function(xlab, ylab, main, xaxis = TRUE) {
  grid(nx = NA, ny = NULL, col = GRID, lty = 1)
  box(bty = "l", col = GREY); if (xaxis) axis(1, col = GREY, col.axis = INK); axis(2, las = 1, col = GREY, col.axis = INK)
  title(xlab = xlab, ylab = ylab, col.lab = INK); mtext(main, side = 3, adj = 0, line = 0.6, col = INK)
}

## ---- Figure 1 ----
png("figures/fig1_threshold_posteriors.png", 2400, 920, res = 220)
par(mfrow = c(1, 2), mar = c(4.4, 4.6, 2.4, 1.2), family = "sans")
cp <- exact_cutoff_prob(R$colon$best); cp <- cp[as.integer(names(cp)) %in% 1:7]
b <- barplot(cp, names.arg = sprintf("≤%s | ≥%d", names(cp), as.integer(names(cp)) + 1),
             col = BLUE, border = NA, ylim = c(0, 1), axes = FALSE, cex.names = 0.8, space = 0.6)
frame("Cut-off (positive nodes in regime 1 | regime 2)", "Posterior probability",
      "(a) Colon cancer: lymph-node cut-off", xaxis = FALSE)
barplot(cp, col = BLUE, border = NA, axes = FALSE, axisnames = FALSE, space = 0.6, add = TRUE)   # bars above grid
text(b[cp > 0.01], cp[cp > 0.01], sprintf("%.2f", cp[cp > 0.01]), pos = 3, col = INK)
i3 <- which(names(cp) == "3"); arrows(b[i3] + 0.5, 0.58, b[i3] + 2.2, 0.66, length = 0, col = GREY)
text(b[i3] + 2.25, 0.68, "AJCC N1/N2 boundary\n(≤3 vs ≥4 nodes)", adj = c(0, 0.5), col = GREY, cex = 0.85)

fe <- R$e1684$all$fits$both_exp; s <- steps(fe)
bf <- with(R$e1684$all$table, twologBF_vs_M0[structure == "both" & latency == "exp"])
tsm <- sm("e1684", "tau"); xl <- range(c(s$x, tsm)) + c(-2, 3)
plot(s$x, s$y, type = "n", axes = FALSE, xlim = xl, ylim = c(0, max(s$y) * 1.1), xlab = "", ylab = "")
frame("Age threshold τ (years from cohort mean)", "Density",
      sprintf("(b) E1684 melanoma: age threshold (2 log BF = %.1f)", bf))
lines(s$x, s$y, col = BLUE, lwd = 2)
segments(min(s$x), 1 / diff(range(s$x)), max(s$x), 1 / diff(range(s$x)), col = GREY, lty = 2, lwd = 1.5)
abline(v = tsm, col = ORANGE, lwd = 2)
legend("topleft", c(expression("Posterior of " * tau * " (M_both)"), "Uniform prior (10–90% age range)",
                    as.expression(bquote("SMLE: " * list(hat(tau) == .(sprintf("%+.1f", tsm)),
                                                           hat(p)[2] == .(sprintf("%.2f", sm("e1684", "p2"))))))),
       col = c(BLUE, GREY, ORANGE), lty = c(1, 2, 1), lwd = 2, bty = "n", cex = 0.85, text.col = INK)
dev.off()

## ---- Figure 2 ----
D <- dat$colon; dr <- R$colon$draws; tt <- seq(0, 9.2, length.out = 200)
cut <- as.integer(names(which.max(exact_cutoff_prob(R$colon$best))))
Spop <- function(p, mu, al) exp(log(p) * (1 - exp(-mu * outer(rep(1, length(mu)), tt)^al)))
idx <- sample.int(length(dr$p1), 4000)
al <- if (is.null(dr$alpha)) rep(1, length(idx)) else dr$alpha[idx]
bands <- list(apply(Spop(dr$p1[idx], dr$mu1[idx], al), 2, quantile, c(.025, .5, .975)),
              apply(Spop(dr$p2[idx], dr$mu2[idx], al), 2, quantile, c(.025, .5, .975)))
png("figures/fig2_colon_survival.png", 1700, 1150, res = 220)
par(mar = c(4.4, 4.6, 3.2, 6.5), xpd = FALSE)
plot(NA, xlim = c(0, 10), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
frame("Years since randomisation", "Recurrence-free probability",
      "Colon cancer: Kaplan–Meier (steps) and posterior population survival\n(lines: median; bands: 95%; M_both, Weibull latency)")
cols <- c(BLUE, ORANGE)
for (j in 1:2) polygon(c(tt, rev(tt)), c(bands[[j]][1, ], rev(bands[[j]][3, ])), col = adjustcolor(cols[j], 0.18), border = NA)
if (requireNamespace("survival", quietly = TRUE)) {
  km <- survival::survfit(survival::Surv(time, status) ~ I(x > cut), data = D)
  lines(km, col = cols, lwd = 1.2, mark.time = FALSE, conf.int = FALSE)
}
for (j in 1:2) lines(tt, bands[[j]][2, ], col = cols[j], lwd = 2.5)
par(xpd = TRUE)
text(9.3, bands[[1]][2, 200], sprintf("≤ %d nodes\ncure %.2f", cut, median(dr$p1)), adj = 0, col = INK, cex = 0.85)
text(9.3, bands[[2]][2, 200], sprintf("≥ %d nodes\ncure %.2f", cut + 1, median(dr$p2)), adj = 0, col = INK, cex = 0.85)
dev.off()

## ---- Figure 3 ----
avg <- R$melanoma$avg$fit_like; s <- steps(avg); tm <- sm("melanoma", "tau")
fx <- R$melanoma$all$fits$both_exp; de <- exact_sample(fx, 5000)
png("figures/fig3_melanoma.png", 2400, 920, res = 220)
par(mfrow = c(1, 2), mar = c(4.4, 4.6, 2.4, 1.2))
plot(s$x, s$y, type = "n", axes = FALSE, xlim = c(0, 7), ylim = c(0, max(s$y) * 1.08), xlab = "", ylab = "")
frame("Breslow thickness threshold τ (mm)", "Density", "(a) Melanoma: thickness threshold")
abline(v = c(1, 2, 4), col = GREY, lty = 2)
text(c(1, 2, 4), max(s$y) * 1.05, c("T1/T2", "T2/T3", "T3/T4"), pos = 4, col = GREY, cex = 0.8)
lines(s$x, s$y, col = BLUE, lwd = 2.2); abline(v = tm, col = ORANGE, lwd = 2.2)
legend("right", c(expression("Posterior of " * tau * " (averaged)"),
                  as.expression(bquote("SMLE: " * tau == .(sprintf("%.2f", tm))))),
       col = c(BLUE, ORANGE), lwd = 2, bty = "n", cex = 0.8, y.intersp = 1.4, text.col = INK, inset = 0.01)
xmin <- 1e-3; mu1 <- pmax(de$mu1, xmin)
plot(mu1, de$p1, log = "x", pch = 16, cex = 0.35, col = adjustcolor(BLUE, 0.3), axes = FALSE,
     xlim = c(xmin, max(mu1)), ylim = c(0, 1), xlab = "", ylab = "")
frame(expression("Latency rate " * mu[1] * ", thin lesions (per year, log scale)"), expression("Cure fraction " * p[1] * ", thin lesions"),
      sprintf("(b) Thin lesions: cure vs slow failure (corr %.2f)", cor(de$p1, log(de$mu1))))
points(xmin, 0, pch = 4, lwd = 3, cex = 1.4, col = ORANGE)
arrows(xmin * 1.05, 0.04, xmin * 1.25, 0.76, length = 0, col = GREY)
text(xmin * 1.1, 0.88, "SMLE boundary solution", adj = c(0, 0.5), col = GREY, cex = 0.85)
text(xmin * 1.1, 0.81, expression(list(p[1] == 0, mu[1] == 0)), adj = c(0, 0.5), col = GREY, cex = 0.85)
dev.off()
cat("Figures written to figures/\n")

