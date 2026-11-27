# ============================================================================
# 00_common.R  Shared definitions — the single source of truth for the pipeline
# ============================================================================
# Loaded first by run_all.R. Every downstream script relies on these conventions.
# No individual-level data are distributed with this repository.

suppressPackageStartupMessages({
  library(dplyr);      library(readr);     library(haven);    library(Hmisc)
  library(survey);     library(survival);  library(stringr)
  library(mice);       library(writexl);   library(ggplot2)
  library(meta);       library(rms);       library(jstable)
  library(mediation);  library(cmprsk);    library(purrr);    library(tidyr)
})

options(survey.lonely.psu = "adjust", stringsAsFactors = FALSE)

# ---- Data locations -------------------------------------------------------
# All paths are defined once in config/paths.R and sourced here.
source("config/paths.R")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

if (!dir.exists(DATA_DIR)) {
  message("NOTE: ", DATA_DIR, " does not exist. Point CTI_DATA_DIR at the folder ",
          "containing the CDC NHANES XPT files, the NCHS 2019 Public-Use LMF, ",
          "and the seven CHARLS CSV files listed in config/charls_source_files.csv.")
}

# ---- Random seeds (one per stochastic process) ----------------------------
SEED_IMPUTE       <- 12345   # NHANES mice m=5, maxit=20
SEED_BOOT_PRED    <- 20261109 # prediction-evaluation paired bootstrap
SEED_BOOT_PSI     <- 20261110 # PSI grid / internal resampling
SEED_MEDIATION    <- 20261111 # 500 individual-level bootstrap replicates
N_BOOT_PRED       <- 300L     # stratum-PSU cluster bootstrap
N_BOOT_MEDIATION  <- 500L

# ---- Index algebra --------------------------------------------------------
# CTI (final specification, v3): division by 2 is OUTSIDE the logarithm.
#   CTI = 0.412 * ln[CRP (mg/L)] + ln[TG (mg/dL) * FBG (mg/dL)] / 2
# CHARLS eligibility uses a DIFFERENT convention (division INSIDE the log):
#   TyG = ln[TG * FBG / 2]   with TyG-WC cut-offs 775 / 570
# These two are not interchangeable. See docs/METHODS_MAP.md.
CTI_FINAL <- function(crp_mgl, tg_mgdl, glu_mgdl) {
  0.412 * log(crp_mgl) + log(tg_mgdl * glu_mgdl) / 2
}
TYG_ELIGIBILITY <- function(tg_mgdl, glu_mgdl) {
  log(tg_mgdl * glu_mgdl / 2)
}
EXP12 <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR",
           "CTI_ABSI","CTI_RFM","CTI_BRI","CTI_LAP",
           "CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")

# Non-positive inputs are floored before log transformation.
floor_positive <- function(x, floor = 1e-6) pmax(as.numeric(x), floor)

winsorize <- function(x, probs = c(0.01, 0.99)) {
  x <- as.numeric(x)
  q <- quantile(x, probs, na.rm = TRUE, names = FALSE)
  x[x < q[1]] <- q[1]; x[x > q[2]] <- q[2]
  x
}

# Survey-weight scaling for the eight included NHANES cycles:
#   1999-2002: WTSAF4YR * 2/8 ; 2003-2018: WTSAF2YR * 1/8 ; total = 1
stopifnot(abs(2/8 + 6 * (1/8) - 1) < 1e-12)
nhanes_weight <- function(cycle, WTSAF4YR, WTSAF2YR) {
  is_9902 <- cycle %in% c("1999-2000","2001-2002")
  case_when(is_9902 & !is.na(WTSAF4YR) ~ WTSAF4YR * (2/8),
            !is_9902 & !is.na(WTSAF2YR) ~ WTSAF2YR * (1/8),
            TRUE ~ NA_real_)
}

# ---- Design-based inference helpers --------------------------------------
# CI from the design-based robust SE reported by summary(svycoxph).
# confint() on a survey Cox fit gives a model-based interval and is not used.
extract_robust_ci <- function(fit, term, level = 0.95) {
  s  <- tryCatch(summary(fit), error = function(e) NULL)
  if (is.null(s)) return(c(NA_real_, NA_real_))
  cf <- tryCatch(as.data.frame(s$coefficients), error = function(e) NULL)
  if (is.null(cf) || !term %in% rownames(cf)) return(c(NA_real_, NA_real_))
  se_col <- grep("robust|^se$|std\\.?error|Std", colnames(cf),
                 ignore.case = TRUE, value = TRUE)[1]
  if (is.na(se_col)) return(c(NA_real_, NA_real_))
  b <- as.numeric(cf[term, 1]); se <- as.numeric(cf[term, se_col])
  z <- qnorm(1 - (1 - level)/2)
  c(exp(b - z*se), exp(b + z*se))
}

# ---- Reproducibility assertions -------------------------------------------
chk <- function(label, ok) {
  cat(sprintf("[%s] %s\n", if (isTRUE(ok)) "PASS" else "FAIL", label))
  if (!isTRUE(ok)) stop("Reproducibility check failed: ", label)
}
message("00_common.R loaded. CTI_DATA_DIR = ", DATA_DIR)
