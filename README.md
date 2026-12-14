# Code for the paper

Kutal, D.H. *Exact Bayesian Change-Point Detection in Promotion-Time Cure Models Without MCMC.* Submitted to *Computational Statistics & Data Analysis*.

This folder reproduces every table and figure of the paper and its supplement with fixed seeds. The functions in `R/` are the same as those in the `exactcure` package, so the scripts run without installing it.

## Requirements

- R ≥ 4.1 with the base packages `stats` and `parallel`.
- `survival` (Kaplan–Meier curves) and `boot`; `smcure` only if you rebuild the E1684 data from the package.
- `cmdstanr` or `rstan`, only for the Stan column of Table 4.

The three analysis datasets are in `data/`, prepared as in the paper (`scripts/data_prep.R` rebuilds them from the packages): `colon.csv` from the `colon` data of **survival**, `melanoma.csv` from the `melanoma` data of **boot**, and `e1684.csv` from the `e1684` data of **smcure**.

## Layout

```
R/00_utils.R                 Gauss–Legendre rules, log-sum-exp, threshold partitions, parallel runner
R/01_exact_engine.R          exact evidence, threshold posterior, iid draws, Bayes factors, model averaging
R/02_gibbs_chib.R            latent-Poisson Gibbs sampler, Chib marginal likelihood, WAIC/LPML
R/03_simulate_and_smle.R     data generator and smoothed-likelihood comparator
R/04_screening.R             screening of candidate covariates, with bootstrap
R/05_profile_mle.R           profile-likelihood estimator with ordinary and m-out-of-n bootstrap
data/                        the three prepared datasets
validation/                  place for the frozen reference engine (see validation/README.md)
run_all.R                    runs everything in order
```

## Scripts and what they produce

| Script | Produces | Time |
|---|---|---|
| `scripts/00_selfcheck.R` | Brute-force, refinement, Chib, reference-value and large-n checks (Supplement S1.1–S1.4; Table 5) | 2–4 min |
| `scripts/05_bridge_frozen_engine.R` | Agreement with the frozen reference engine (Supplement S1.5; Table 5); needs `validation/` | 5–15 min |
| `scripts/10_sim_threshold.R` | Table 1, Supplement Table S2a | 1–2 h |
| `scripts/11_sim_bayes_factor.R` | Table 3, latency selection | 15–30 min |
| `scripts/12_sim_covariates_misspec_prior.R` | Section 7.4, Appendix B (Tables B.1–B.4) | about 1 h |
| `scripts/20_real_data.R` | Sections 8.1–8.3, Tables 6–9 | 5–15 min |
| `scripts/21_adjusted_and_smle_check.R` | Section 8: repeat Chib runs for the adjusted Bayes factors, and a 171-start check of the SMLE (run after `20_real_data.R`) | 5–15 min |
| `scripts/30_figures.R` | Figures 2–4 | seconds |
| `scripts/40_benchmark.R` | Section 7.5, Table 4, Figure 1 (one core) | 1–3 h |
| `scripts/50_screening.R` | Section 8.4, Table 10 (one core) | 15–40 min |
| `scripts/60_profile_bootstrap.R` | Section 7.2, Table 2 | 30–60 min |

Times are approximate, on 8 cores unless stated.

## Running

Set the working directory to this folder, then

```r
source("scripts/00_selfcheck.R")   # run first; every line should print PASS
source("run_all.R")                # or run the scripts above one at a time
```

`run_all.R` skips `05_bridge_frozen_engine.R` when `validation/` does not contain the frozen engine.


The simulation scripts use `parallel::parLapply`, which also works on Windows. Every replication has its own fixed seed, so results do not depend on the number of cores. Raw results are written to `output/*_raw.csv`, summaries to `output/*_summary.csv`, and figures to `figures/`.

`00_selfcheck.R` also compares log evidences with reference values from an independently written Python implementation of the same model, to 0.005.

## Default priors

| Parameter | Prior |
|---|---|
| λ_j | Gamma(1, 1), i.e. cure fraction p_j ~ Uniform(0, 1) |
| μ_j | Gamma(1, 1) after rescaling time by the median observed event time |
| α (Weibull shape) | Gamma(2, 2) |
| β | N(0, 2.5²) on standardised covariates |
| τ | Uniform on the 10th–90th percentiles of x |
