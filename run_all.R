# ============================================================================
# run_all.R  Single entry point — CTI / MASLD mortality analysis
# ============================================================================
# Usage (from the repository root, R >= 4.2):
#   export CTI_DATA_DIR=/path/to/public/source/files
#   export CTI_OUT_DIR=./output
#   Rscript run_all.R
#
# The repository contains NO individual-level data. It regenerates the derived
# analytic datasets, tables and figures from the public CDC NHANES XPT files,
# the NCHS 2019 Public-Use Linked Mortality File, and the seven CHARLS CSV
# files listed in config/charls_source_files.csv.
#
# Execution order is by DATA DEPENDENCY, not by the order of the original
# working notes. Each script's input/output contract is noted inline.
# ============================================================================

source("R/00_common.R")

## ---- NHANES ---------------------------------------------------------------
source("R/nhanes/01_import_xpt.R")
source("R/nhanes/02_mortality_lmf.R")
source("R/nhanes/03_merge_base.R")
source("R/nhanes/04_missing_codes.R")
source("R/nhanes/05_exclusions_covars.R")
source("R/nhanes/06_casedef_indices_outcome.R")
source("R/nhanes/07_quartiles.R")
source("R/nhanes/08_weights_impute.R")
source("R/nhanes/09_rubin_primary_cox.R")
source("R/nhanes/10_tables_km.R")
source("R/nhanes/11_subgroup_interaction.R")
source("R/nhanes/12_prediction_eval.R")
source("R/nhanes/13_competing_risk_calibration.R")

## ---- CHARLS ---------------------------------------------------------------
source("R/charls/01_raw_data_build.R")
source("R/charls/02_codebook.R")
source("R/charls/03_casedef_winsor.R")
source("R/charls/04_baseline_tables.R")     # descriptive only
source("R/charls/05_bloodweight.R")
source("R/charls/06_statuscode_followup.R")
source("R/charls/07_full_distribution.R")
source("R/charls/08_primary_cox.R")
source("R/charls/09_subgroup.R")
source("R/charls/10_prediction_eval.R")
source("R/charls/11_frozen_rule.R")
source("R/charls/12_exploratory.R")          # EXPLORATORY / descriptive only

## ---- Sensitivity and heterogeneity (requires the main outputs above) ------
source("R/sensitivity/01_charls_vai_replace.R")
source("R/sensitivity/02_heterogeneity_meta.R")
source("R/sensitivity/03_nhanes_exclude2y.R")
source("R/sensitivity/04_nhanes_hsi_vai_replace.R")
source("R/sensitivity/05_charls_exclude2y.R")

source("checks.R")
message("run_all.R finished. See ", OUT_DIR, " and reproducibility_check.txt")
