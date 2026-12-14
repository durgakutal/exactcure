## =============================================================================
## data_prep.R -- the three analysis datasets, prepared exactly as in the paper.
## Time is in years. Columns: time, status (1 = event), x (threshold covariate),
## plus z_* adjustment covariates (raw scale; centring/scaling is done at analysis).
## =============================================================================

prep_colon <- function() {
  if (!requireNamespace("survival", quietly = TRUE)) return(NULL)
  d <- subset(survival::colon, etype == 1)                 # recurrence
  d <- d[complete.cases(d[, c("time", "status", "nodes", "age", "sex", "rx", "extent")]) & d$time > 0, ]
  data.frame(time = d$time / 365.25, status = d$status, x = d$nodes,
             z_age = d$age, z_sex = d$sex,
             z_lev = as.integer(d$rx == "Lev"), z_lev5fu = as.integer(d$rx == "Lev+5FU"),
             z_extent34 = as.integer(d$extent >= 3))
}

prep_melanoma <- function() {
  if (!requireNamespace("boot", quietly = TRUE)) return(NULL)
  m <- boot::melanoma                                       # status 1 = died of melanoma
  data.frame(time = m$time / 365.25, status = as.integer(m$status == 1), x = m$thickness,
             z_ulcer = m$ulcer, z_age = m$age, z_sex = m$sex)
}

## E1684: from a CSV with columns TRT, FAILTIME, FAILCENS, AGE, SEX (e.g. smcure::e1684)
prep_e1684 <- function(path = "data/Melanoma_E1684_Data.csv") {
  e <- NULL
  if (file.exists(path)) {
    e <- read.csv(path)
  } else if (requireNamespace("smcure", quietly = TRUE)) {
    env <- new.env(); utils::data("e1684", package = "smcure", envir = env); e <- env$e1684
  }
  if (is.null(e)) return(NULL)
  e <- e[complete.cases(e[, c("TRT", "FAILTIME", "FAILCENS", "AGE", "SEX")]) & e$FAILTIME > 0, ]
  data.frame(time = e$FAILTIME, status = as.integer(e$FAILCENS), x = e$AGE,   # AGE is centred
             z_trt = e$TRT, z_sex = e$SEX)
}

## the prepared files shipped in data/ (identical to the paper's analysis files) are used
## when present; otherwise the data are rebuilt from the R packages / raw CSV
load_all_data <- function(prefer_shipped = TRUE) {
  get1 <- function(nm, builder) {
    f <- file.path("data", paste0(nm, ".csv"))
    if (prefer_shipped && file.exists(f)) read.csv(f) else builder()
  }
  list(colon = get1("colon", prep_colon), melanoma = get1("melanoma", prep_melanoma),
       e1684 = get1("e1684", prep_e1684))
}

## centre all z_* columns; scale non-binary ones to SD 1
design_Z <- function(D) {
  zc <- grep("^z_", names(D), value = TRUE)
  Z <- as.matrix(D[, zc, drop = FALSE])
  for (j in seq_len(ncol(Z))) {
    v <- Z[, j]; Z[, j] <- v - mean(v)
    if (length(unique(v)) > 2) Z[, j] <- Z[, j] / sd(v) * sqrt((length(v) - 1) / length(v))
  }
  colnames(Z) <- zc; Z
}
