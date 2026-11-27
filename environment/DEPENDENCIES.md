# R dependencies

All packages are loaded once in `R/00_common.R`. Capture exact versions with
`renv::init()` / `renv::snapshot()` in the release environment and commit the
resulting `renv.lock`; a lock file is not fabricated in this repository.

| Package | Role |
|---|---|
| dplyr, tidyr, purrr, stringr, readr | data manipulation and CSV import |
| haven | NHANES XPT import and labelled-vector handling |
| Hmisc | `cut2` quartiles |
| survey | `svydesign`, `svycoxph`, design-based robust SE, weighted KM |
| survival | `Surv`, Cox models, Aalen–Johansen |
| mice | NHANES multiple imputation (m = 5) and Rubin pooling |
| meta | `metagen` (REML) for the two-cohort heterogeneity analysis |
| writexl | supplementary xlsx outputs |
| ggplot2 | curves and forest plots |
| rms, jstable | restricted cubic splines and subgroup displays (exploratory) |
| mediation | biomarker statistical decomposition (exploratory) |
| cmprsk | Fine–Gray subdistribution hazard |

`pROC` is **not** a dependency: ordinary DeLong tests are not used.
