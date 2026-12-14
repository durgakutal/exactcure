## =============================================================================
## 05_bridge_frozen_engine.R
## Checks that the paper's exact engine (R/01_exact_engine.R) gives the same posterior
## as the independently validated frozen engine v1.0.0 (Bayesian_Change_Point_Engine_v1.0.0.R,
## MD5 faab47f639de14a596c3008f9ffae482) on
##   (a) the 20 benchmark datasets of the numerical validation (Supplement S1), and
##   (b) the six boundary datasets C01-C06.
## If every line says PASS, all numerical validation of the frozen engine (720 integrated
## checks, 41,120 audited integrals, tolerance sensitivity, boundary tests) carries over
## to the engine used for the simulations, Bayes factors and applications.
##
## Settings matched to the frozen engine: M_both, exponential latency, lambda_j ~ Gamma(1,1),
## mu_j ~ Gamma(1,1) (b_mu = 1), the same admissible partitions and log-mu domain [-22, 12].
## Usage: set FROZEN_DIR below, then source("scripts/05_bridge_frozen_engine.R").
## Runtime: about 5-15 min (most of it in the frozen engine's adaptive fits, if they are re-run).
## =============================================================================
FROZEN_DIR <- "validation"     # folder with the frozen reference engine and its saved fits (see validation/README.md)
RERUN_FROZEN <- FALSE   # FALSE: use the saved validated fits; TRUE: refit with the frozen engine

if (!file.exists(file.path("R", "01_exact_engine.R")) && file.exists(file.path("..", "R", "01_exact_engine.R"))) setwd("..")   # started inside scripts/
if (!file.exists(file.path("R", "01_exact_engine.R")))
  stop("Working directory is ", getwd(), "\n  Set it to the folder 'paper' of this repository (the one that contains R/, scripts/ and data/), e.g.\n  setwd(\"path/to/exactcure/paper\")", call. = FALSE)
for (f in list.files("R", full.names = TRUE)) source(f)
out_root <- file.path(FROZEN_DIR, "output")
engine_file <- file.path(out_root, "Step3A_Final_Validation_v1", "Bayesian_Change_Point_Engine_v1.0.0.R")
stopifnot(file.exists(engine_file))
cat("Frozen engine MD5:", unname(tools::md5sum(engine_file)), "\n")
FE <- new.env(parent = globalenv()); sys.source(engine_file, envir = FE, keep.source = FALSE)

## ---- data generator of the numerical validation (verbatim from Step 3A) ----
s34_design <- function() {
  d <- data.frame(n = c(100,100,100,100,200,200,400,400,800,800),
                  cure = c('low','low','moderate','moderate','low','moderate','low','moderate','low','moderate'),
                  target = c(.3,.7,.3,.7,.5,.5,.3,.7,.7,.3))
  d <- rbind(transform(d, covariate = 'uniform'), transform(d, covariate = 'truncated_normal'))
  d$id <- seq_len(nrow(d)); d$seed <- 20261126L + d$id; d
}
s34_data <- function(d) {
  set.seed(d$seed); n <- d$n; p <- if (d$cure == 'low') c(.02,.01) else c(.3,.1); mu <- c(.3,.4); lambda <- -log(p)
  if (d$covariate == 'uniform') { tau <- 1; x <- runif(n,0,2); weight <- c(.5,.5); L <- .2; U <- 1.8 } else {
    tau <- 1.5; lo <- pnorm(0,1,1); hi <- pnorm(3,1,1); x <- qnorm(runif(n,lo,hi),1,1)
    w <- (pnorm(tau,1,1)-lo)/(hi-lo); weight <- c(w,1-w); L <- .3; U <- 2.7 }
  censor <- function(eta) 1 - sum(weight*vapply(1:2, function(j) integrate(function(z)
    lambda[j]*exp(-lambda[j]*(1-z))*z^(eta/mu[j]), 0, 1, rel.tol = 1e-10)$value, numeric(1)))
  stopifnot(d$target > sum(weight*p)); upper <- 1; while (censor(upper) < d$target) upper <- 2*upper
  eta <- uniroot(function(e) censor(e) - d$target, c(0, upper), tol = 1e-10)$root
  j <- ifelse(x <= tau, 1L, 2L); v <- runif(n); T <- rep(Inf, n); f <- v < 1 - p[j]
  T[f] <- -log1p(log1p(-v[f])/lambda[j[f]])/mu[j[f]]; C <- rexp(n, eta)
  dat <- data.frame(x = x, y = pmin(T, C), event = as.integer(T <= C)); dat <- dat[order(dat$x), ]
  edges <- sort(unique(c(L, dat$x[dat$x > L & dat$x < U], U))); lo <- head(edges, -1); hi <- tail(edges, -1)
  cut <- findInterval(lo, dat$x); keep <- cut >= 10 & cut <= n - 10
  lo <- lo[keep]; hi <- hi[keep]; cut <- cut[keep]
  list(dat = dat, a = list(N = n, y = dat$y, event = dat$event, K = length(cut), cut = cut, lo = lo, hi = hi,
                           w = (hi-lo)/sum(hi-lo), r = c(1,1), s = c(1,1), c = c(1,1), d = c(1,1)))
}

## ---- the paper's engine on a frozen-engine input object `a` (x sorted) ----
paper_fit <- function(a, x) {
  f <- exact_fit(a$y, a$event, x, "both", "exp", r = 1, s = 1, a_mu = 1, b_mu = 1,
                 partitions = list(lo = a$lo, hi = a$hi, cut = a$cut, logw = log(a$w)),
                 z_range = c(-22, 12), panels = 160)      # 1,280 nodes on [-22, 12]
  list(fit = f, mom = exact_moments(f), tau = exact_tau(f))
}

TOL <- c(log_evidence = 1e-5, TV = 1e-5, mean = 1e-5, sd = 1e-5, tau_quantile = 1e-4)
compare <- function(label, a, x, frozen) {           # frozen: list(summary, prob, log_evidence)
  P <- paper_fit(a, x); S <- frozen$summary; rn <- rownames(P$mom)
  err <- c(log_evidence = abs(P$fit$log_evidence - frozen$log_evidence),
           TV = sum(abs(P$fit$Q - frozen$prob)) / 2,
           mean = max(abs(P$mom[rn, "mean"] - S[rn, "mean"])),
           sd = max(abs(P$mom[rn, "sd"] - S[rn, "sd"])),
           tau_quantile = max(abs(P$tau[c("q0.025", "q0.5", "q0.975")] - S["tau", c("lower95", "median", "upper95")])))
  pass <- all(is.finite(err)) && all(err <= TOL[names(err)])
  cat(sprintf("%-28s %s  logZ %.2e  TV %.2e  mean %.2e  sd %.2e  tau-q %.2e\n", label,
              if (pass) "PASS" else "FAIL", err[1], err[2], err[3], err[4], err[5]))
  data.frame(case = label, t(err), passed = pass)
}

res <- list()
## ---- (a) 20 benchmark datasets ----
design <- s34_design()
for (id in design$id) {
  sim <- s34_data(design[id, , drop = FALSE]); a <- sim$a
  saved <- file.path(out_root, "Step3A7_Optimization", "Integrated_v1", sprintf("dataset_%02d.rds", id))
  frozen <- if (!RERUN_FROZEN && file.exists(saved)) readRDS(saved) else FE$s37_adaptive(a)$fit
  res[[length(res) + 1]] <- compare(sprintf("benchmark %02d (n=%d, K=%d)", id, a$N, a$K), a, sim$dat$x, frozen)
}
## ---- (b) boundary datasets ----
bfile <- file.path(out_root, "Step3A7_Optimization", "Numerical_Safeguards", "Boundary_Reduced_v1", "Final_Results.rds")
if (file.exists(bfile)) {
  B <- readRDS(bfile)
  for (key in names(B$results)) {
    z <- B$results[[key]]
    res[[length(res) + 1]] <- compare(sprintf("boundary %s (K=%d)", key, z$a$K), z$a, z$data$x, z)
  }
} else cat("Boundary results not found; part (b) skipped.\n")

tab <- do.call(rbind, res)
dir.create("output", showWarnings = FALSE)
write.csv(tab, "output/bridge_frozen_engine.csv", row.names = FALSE)
cat(sprintf("\n%d of %d cases PASS. Maximum discrepancies:\n", sum(tab$passed), nrow(tab)))
print(signif(apply(tab[, names(TOL)], 2, max), 3))
