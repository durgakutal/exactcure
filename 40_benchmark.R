## =============================================================================
## 40_benchmark.R -- Section 7.6: computational benchmark
## Exact engine vs latent-Poisson Gibbs sampler vs Stan (HMC/NUTS) on the SAME posterior:
## M_both, exponential latency, lambda_j ~ Gamma(1,1), mu_j ~ Gamma(1, b_mu), tau ~ U[q10, q90].
## In Stan the discrete threshold is summed out over the same partitions (log-sum-exp), and
## its posterior mean is recovered by Rao-Blackwellisation in generated quantities.
##
## Recorded per dataset and method:
##   wall time; effective sample size (ESS) for tau, p1, p2, mu1, mu2; ESS per second;
##   absolute error of posterior means against a high-resolution exact reference;
##   time and error of the log marginal likelihood (exact vs Chib; Stan gives none directly).
## Output: output/benchmark_raw.csv, output/benchmark_summary.csv, figures/fig4_benchmark.png
## Needs: cmdstanr (preferred) or rstan for the Stan column; everything else is base R.
## Runtime: about 1-2 h (Stan at n = 3200 dominates). Run on an otherwise idle machine:
## the benchmark is deliberately SEQUENTIAL (one core) so the timings are comparable.
## =============================================================================
if (!file.exists(file.path("R", "01_exact_engine.R")) && file.exists(file.path("..", "R", "01_exact_engine.R"))) setwd("..")
if (!file.exists(file.path("R", "01_exact_engine.R")))
  stop("Set the working directory to the folder 'paper' of this repository", call. = FALSE)
for (f in list.files("R", full.names = TRUE)) source(f)
dir.create("output", showWarnings = FALSE); dir.create("figures", showWarnings = FALSE)

NS <- c(200, 400, 800, 1600, 3200)   # sample sizes
REPS <- 10                            # datasets per sample size
CHIB_NMAX <- 800                      # Chib's estimator only up to this n (it needs many extra runs)
GIBBS <- list(n_iter = 5000, burn = 1500, thin = 2)
STAN <- list(chains = 4, warmup = 1000, sampling = 1000)
PARS <- c("tau", "p1", "p2", "mu1", "mu2")

## ---- effective sample size (Geyer's initial monotone sequence), base R ----
ess1 <- function(x) {
  n <- length(x); if (n < 10 || var(x) == 0) return(NA_real_)
  a <- acf(x, lag.max = min(n - 1, 2000), plot = FALSE)$acf[, 1, 1]
  m <- floor(length(a) / 2); P <- a[2 * seq_len(m) - 1] + a[2 * seq_len(m)]
  k <- which(P <= 0)[1]; if (!is.na(k)) P <- P[seq_len(k - 1)]
  if (length(P) == 0) return(n)
  P <- cummin(P); n / max(1, -1 + 2 * sum(P))
}
ess_chains <- function(M) sum(apply(as.matrix(M), 2, ess1), na.rm = TRUE)   # columns = chains

## ---- Stan model (threshold summed out) ----
stan_code <- "
functions {
  vector part_logp(vector y, vector d, array[] int cut, vector logw, vector lambda, vector mu) {
    int n = num_elements(y); int K = num_elements(logw);
    vector[n] l1 = d .* (log(lambda[1]) + log(mu[1]) - mu[1] * y) - lambda[1] * (1 - exp(-mu[1] * y));
    vector[n] l2 = d .* (log(lambda[2]) + log(mu[2]) - mu[2] * y) - lambda[2] * (1 - exp(-mu[2] * y));
    vector[n + 1] c1 = append_row(0, cumulative_sum(l1));
    vector[n + 1] c2 = append_row(0, cumulative_sum(l2));
    vector[K] lp;
    for (k in 1:K) lp[k] = logw[k] + c1[cut[k] + 1] + (c2[n + 1] - c2[cut[k] + 1]);
    return lp;
  }
}
data {
  int<lower=1> n; int<lower=1> K;
  vector[n] y; vector[n] d;
  array[K] int<lower=0, upper=n> cut; vector[K] logw; vector[K] mid;
  real<lower=0> b_mu;
}
parameters { vector<lower=0>[2] lambda; vector<lower=0>[2] mu; }
model {
  lambda ~ gamma(1, 1);
  mu ~ gamma(1, b_mu);
  target += log_sum_exp(part_logp(y, d, cut, logw, lambda, mu));
}
generated quantities {
  real tau = dot_product(softmax(part_logp(y, d, cut, logw, lambda, mu)), mid);
  real p1 = exp(-lambda[1]); real p2 = exp(-lambda[2]);
  real mu1 = mu[1]; real mu2 = mu[2];
}"
STAN_BACKEND <- if (requireNamespace("cmdstanr", quietly = TRUE)) "cmdstanr" else
                if (requireNamespace("rstan", quietly = TRUE)) "rstan" else "none"
cat("Stan backend:", STAN_BACKEND, "\n")
stan_mod <- switch(STAN_BACKEND,
  cmdstanr = cmdstanr::cmdstan_model(cmdstanr::write_stan_file(stan_code)),
  rstan = rstan::stan_model(model_code = stan_code),
  NULL)
run_stan <- function(sd, seed) {
  if (is.null(stan_mod)) return(NULL)
  if (STAN_BACKEND == "cmdstanr") {
    fit <- stan_mod$sample(data = sd, chains = STAN$chains, parallel_chains = 1, seed = seed,
                           iter_warmup = STAN$warmup, iter_sampling = STAN$sampling, refresh = 0,
                           show_messages = FALSE)
    dr <- fit$draws(PARS, format = "draws_array")            # iterations x chains x variables
    list(time = fit$time()$total,
         draws = lapply(setNames(PARS, PARS), function(p) matrix(dr[, , p], ncol = STAN$chains)),
         divergent = tryCatch(sum(fit$diagnostic_summary(quiet = TRUE)$num_divergent), error = function(e) NA))
  } else {
    t <- system.time(fit <- rstan::sampling(stan_mod, data = sd, chains = STAN$chains, cores = 1,
                     warmup = STAN$warmup, iter = STAN$warmup + STAN$sampling, seed = seed, refresh = 0))
    ex <- rstan::extract(fit, pars = PARS, permuted = FALSE)
    list(time = t[["elapsed"]],
         draws = lapply(setNames(PARS, PARS), function(p) matrix(ex[, , p], ncol = STAN$chains)),
         divergent = tryCatch(sum(rstan::get_divergent_iterations(fit)), error = function(e) NA))
  }
}

## ---- one dataset ----
one <- function(n, r) {
  seed <- 7e6 + 1000 * n + r; set.seed(seed)
  s <- simulate_cp(n)
  o <- order(s$x); y <- s$y[o]; d <- s$d[o]; x <- s$x[o]; bmu <- default_b_mu(y, d)
  ## reference: exact engine at doubled resolution
  ref <- exact_fit(y, d, x, "both", "exp", panels = 96)
  rm <- exact_moments(ref)
  truth <- c(tau = rm["tau", "mean"], p1 = rm["p[1]", "mean"], p2 = rm["p[2]", "mean"],
             mu1 = rm["mu[1]", "mean"], mu2 = rm["mu[2]", "mean"])
  rows <- list()
  add <- function(method, time, means, ess, ev_time = NA, ev_err = NA, extra = NA)
    rows[[length(rows) + 1]] <<- data.frame(n = n, rep = r, K = length(ref$P$cut), method = method,
      time = time, par = PARS, abs_err = abs(means[PARS] - truth[PARS]), ess = ess[PARS],
      ev_time = ev_time, ev_err = ev_err, divergent = extra)
  ## exact engine (default resolution): evidence + tau posterior + moments, all in one timing
  t_ex <- system.time({ fx <- exact_fit(y, d, x, "both", "exp"); mx <- exact_moments(fx) })[["elapsed"]]
  add("exact", t_ex,
      c(tau = mx["tau", "mean"], p1 = mx["p[1]", "mean"], p2 = mx["p[2]", "mean"],
        mu1 = mx["mu[1]", "mean"], mu2 = mx["mu[2]", "mean"]),
      setNames(rep(Inf, 5), PARS), ev_time = t_ex, ev_err = abs(fx$log_evidence - ref$log_evidence))
  ## Gibbs sampler
  M <- gibbs_model(y, d, x, structure = "both", b_mu = bmu)
  t_g <- system.time(G <- gibbs_run(M, GIBBS$n_iter, GIBBS$burn, GIBBS$thin, store_ll = FALSE))[["elapsed"]]
  gd <- list(tau = G$draws$tau, p1 = exp(-G$draws$phi[, 1]), p2 = exp(-G$draws$phi[, 2]),
             mu1 = G$draws$mu[, 1], mu2 = G$draws$mu[, 2])
  ev_t <- ev_e <- NA
  if (n <= CHIB_NMAX) {
    ev_t <- system.time(ch <- chib_log_marginal(M, GIBBS$n_iter, GIBBS$burn, 1)$log_marginal)[["elapsed"]]
    ev_e <- abs(ch - ref$log_evidence)
  }
  add("gibbs", t_g, sapply(gd, mean), sapply(gd, ess1), ev_t, ev_e)
  ## Stan
  sd <- list(n = n, K = length(ref$P$cut), y = y, d = as.numeric(d), cut = as.integer(ref$P$cut),
             logw = ref$P$logw, mid = (ref$P$lo + ref$P$hi) / 2, b_mu = bmu)
  st <- tryCatch(run_stan(sd, seed), error = function(e) { message("Stan failed: ", conditionMessage(e)); NULL })
  if (!is.null(st))
    add("stan", st$time, sapply(st$draws, mean), sapply(st$draws, ess_chains), extra = st$divergent)
  out <- do.call(rbind, rows)
  cat(sprintf("n = %4d rep %2d | exact %.3fs | gibbs %.1fs | stan %s\n", n, r, t_ex, t_g,
              if (is.null(st)) "-" else sprintf("%.1fs", st$time)))
  out
}

raw <- do.call(rbind, lapply(NS, function(n) do.call(rbind, lapply(seq_len(REPS), function(r) one(n, r)))))
raw$ess_per_sec <- raw$ess / raw$time
write.csv(raw, "output/benchmark_raw.csv", row.names = FALSE)

## ---- summary: medians over datasets ----
by_ds <- aggregate(cbind(time, ev_time, ev_err) ~ method + n + rep + K, raw, function(v) v[1], na.action = na.pass)
mins <- aggregate(cbind(min_ess = ess, min_ess_per_sec = ess_per_sec, max_abs_err = abs_err) ~ method + n + rep, raw,
                  function(v) if (all(is.infinite(v))) Inf else min(v[is.finite(v)]), na.action = na.pass)
mx_err <- aggregate(abs_err ~ method + n + rep, raw, max); names(mx_err)[4] <- "max_abs_err"
mins$max_abs_err <- NULL
D <- merge(merge(by_ds, mins), mx_err)
D$time_per_1000_ess <- ifelse(is.finite(D$min_ess_per_sec), 1000 / D$min_ess_per_sec, D$time)
summ <- aggregate(cbind(K, time, min_ess, min_ess_per_sec, time_per_1000_ess, max_abs_err, ev_time, ev_err) ~ method + n,
                  D, median, na.action = na.pass)
summ <- summ[order(summ$n, match(summ$method, c("exact", "gibbs", "stan"))), ]
write.csv(summ, "output/benchmark_summary.csv", row.names = FALSE)
cat("\nMedian over", REPS, "datasets per n (time in seconds; ESS = minimum over tau, p1, p2, mu1, mu2):\n")
print(transform(summ, time = signif(time, 3), min_ess = round(min_ess), min_ess_per_sec = signif(min_ess_per_sec, 3),
                time_per_1000_ess = signif(time_per_1000_ess, 3), max_abs_err = signif(max_abs_err, 2),
                ev_time = signif(ev_time, 3), ev_err = signif(ev_err, 2)), row.names = FALSE)
sp <- reshape(summ[, c("method", "n", "time")], idvar = "n", timevar = "method", direction = "wide")
cat("\nSpeed-up of the exact engine (median wall time ratio):\n")
print(data.frame(n = sp$n, gibbs_over_exact = round(sp$time.gibbs / sp$time.exact),
                 stan_over_exact = if ("time.stan" %in% names(sp)) round(sp$time.stan / sp$time.exact) else NA))
if ("stan" %in% raw$method) cat("Stan divergent transitions (total):", sum(raw$divergent[raw$method == "stan" & raw$par == "tau"], na.rm = TRUE), "\n")

## ---- Figure 4: wall time against n (log-log) ----
BLUE <- "#257de0"; ORANGE <- "#f47230"; GREEN <- "#2e9e6b"; GREY <- "#6b7079"; INK <- "#2b2f36"
png("figures/fig4_benchmark.png", 1800, 1150, res = 220)
par(mar = c(4.4, 4.8, 2.4, 9))
meth <- intersect(c("exact", "gibbs", "stan"), unique(summ$method))
cols <- c(exact = BLUE, gibbs = ORANGE, stan = GREEN)
labs <- c(exact = "Exact engine", gibbs = "Gibbs sampler", stan = "Stan (NUTS)")
yr <- range(c(summ$time, summ$ev_time), na.rm = TRUE)
plot(NA, log = "xy", xlim = range(NS), ylim = yr * c(0.5, 2), axes = FALSE, xlab = "Sample size n", ylab = "Wall time (seconds)")
abline(h = 10^(-3:4), col = "#e6e7ea"); box(bty = "l", col = GREY)
axis(1, at = NS, col = GREY, col.axis = INK); axis(2, at = 10^(-3:4), labels = c("0.001", "0.01", "0.1", "1", "10", "100", "1000", "10000"), las = 1, col = GREY, col.axis = INK)
for (m in meth) {
  z <- summ[summ$method == m, ]
  lines(z$n, z$time, col = cols[m], lwd = 2.5); points(z$n, z$time, col = cols[m], pch = 16)
  text(max(NS) * 1.08, tail(z$time, 1), labs[m], col = INK, adj = 0, xpd = TRUE, cex = 0.85)
}
z <- summ[summ$method == "gibbs" & !is.na(summ$ev_time), ]
if (nrow(z)) {
  lines(z$n, z$ev_time, col = ORANGE, lwd = 2, lty = 2)
  text(tail(z$n, 1) * 1.08, tail(z$ev_time, 1), "Chib evidence", col = INK, adj = 0, cex = 0.8, xpd = TRUE)
}
mtext("Median wall time per dataset (single core); exact engine includes the marginal likelihood", side = 3, adj = 0, line = 0.6, col = INK, cex = 0.85)
dev.off()
cat("Wrote output/benchmark_raw.csv, output/benchmark_summary.csv, figures/fig4_benchmark.png\n")
