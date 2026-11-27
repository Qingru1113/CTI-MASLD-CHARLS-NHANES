# ============================================================================
# config/paths.R  Single source of truth for data locations
# ============================================================================
# Sourced by R/00_common.R. Set CTI_DATA_DIR before running:
#   export CTI_DATA_DIR=/path/to/public/source/files
#   export CTI_OUT_DIR=./output
# No individual-level data are stored inside this repository.
DATA_DIR    <- Sys.getenv("CTI_DATA_DIR", unset = "data")
NHANES_DIR  <- file.path(DATA_DIR, "nhanes")
CHARLS_DIR  <- file.path(DATA_DIR, "charls")
OUT_DIR     <- Sys.getenv("CTI_OUT_DIR", unset = "output")
