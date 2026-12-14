if (!file.exists(file.path("R", "01_exact_engine.R")) && file.exists(file.path("..", "R", "01_exact_engine.R"))) setwd("..")   # started inside scripts/
if (!file.exists(file.path("R", "01_exact_engine.R")))
  stop("Working directory is ", getwd(), "\n  Set it to the folder 'paper' of this repository (the one that contains R/, scripts/ and data/), e.g.\n  setwd(\"path/to/exactcure/paper\")", call. = FALSE)
## Runs every analysis in the paper, in order. Set the working directory to this folder first.
t0 <- Sys.time()
for (s in c("00_selfcheck", "05_bridge_frozen_engine", "20_real_data", "21_adjusted_and_smle_check", "30_figures",
            "10_sim_threshold", "11_sim_bayes_factor", "12_sim_covariates_misspec_prior", "40_benchmark", "50_screening", "60_profile_bootstrap")) {
  if (s == "05_bridge_frozen_engine" && !file.exists(file.path("validation", "output", "Step3A_Final_Validation_v1", "Bayesian_Change_Point_Engine_v1.0.0.R"))) {
    cat("\nSkipping 05_bridge_frozen_engine: frozen engine not found in validation/ (see validation/README.md)\n"); next
  }
  cat("\n\n#################### ", s, " ####################\n")
  source(file.path("scripts", paste0(s, ".R")), echo = FALSE)
  cat("cumulative time:", format(Sys.time() - t0), "\n")
}
