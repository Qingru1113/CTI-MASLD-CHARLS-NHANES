# CTI and adiposity-derived indices for mortality in MASLD — analytic code

Frozen analytic scripts for the two-cohort study of the C-reactive
protein–triglyceride–glucose index (CTI) and its 11 adiposity-related
derivatives in relation to all-cause and cardiovascular mortality.

**This repository contains code and configuration only. It does not contain
individual-level data, derived analytic datasets, imputed objects, or result
tables.** Running `run_all.R` regenerates them locally from the public source
files listed below.

## What is here

| Folder | Contents |
|---|---|
| `R/00_common.R` | Shared definitions: paths, seeds, both logarithmic conventions, winsorisation, weight scaling, design-based robust-SE helpers |
| `R/nhanes/` | 13 scripts: import, 2019 Linked Mortality File parsing, case definition, index construction, weights and multiple imputation, Rubin pooling, Cox models, tables, curves, prediction evaluation, competing risks |
| `R/charls/` | 12 scripts: public-CSV import and survey design, codebook, case definition, full-distribution rebuild, time locking, primary Cox, subgroups, prediction evaluation, exploratory analyses |
| `R/sensitivity/` | 5 scripts: alternative case definitions (VAI, HSI), exclusion of deaths within two years, and the two-cohort heterogeneity meta-analysis |
| `config/` | Cycle map, 440-row XPT file/variable manifest, **10-row LMF filename list**, 91-row CHARLS column codebook, survey-design parameters, source-file list, sensitivity input/output list |
| `docs/` | Requirement-to-script map, version history, release audit |
| `manifest.csv` | Every script -> reviewer requirement -> cohort -> status -> output |
| `run_all.R` | Single entry point, ordered by data dependency |
| `checks.R` | Reproducibility assertions; writes `reproducibility_check.txt` |

## Public source data (not redistributed)

1. **CDC NHANES** 1999–2000 through 2017–2018 XPT files (eight included cycles).
   2011–2012 and 2013–2014 files are read for completeness but contribute no
   participants because CRP was not released for those cycles.
   See `config/nhanes_file_manifest.csv` for all 440 file/variable reads.
2. **NCHS 2019 Public-Use Linked Mortality File** (fixed-width), for MORTSTAT,
   UCOD_LEADING and PERMTH_EXM. CDC distributes this as **ten separate `.dat`
   files, one per NHANES cycle**, not a single combined file:
   `NHANES_1999_2000_MORT_2019_PUBLIC.dat` through
   `NHANES_2017_2018_MORT_2019_PUBLIC.dat`. The full list is in
   `config/nhanes_lmf_files.csv`. Download them from the CDC FTP directory
   `https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/`
   and place all ten, **unchanged**, in `$CTI_DATA_DIR/nhanes/` (i.e.
   `NHANES_DIR`). `R/nhanes/02_mortality_lmf.R` now fails early with a clear
   message if none of them is present, instead of printing ten warnings and
   silently producing an empty `death` object. The public-use LMF covers
   NHANES 1999-2018 with follow-up through 31 December 2019; vital status is
   not perturbed, although follow-up time and cause of death may be synthetic
   for selected records.
3. **CHARLS** seven public CSV files listed in `config/charls_source_files.csv`:
   the baseline biomarker/questionnaire table, 2011 blood-weight file, PSU
   file, Harmonized CHARLS D, 2020 Sample Information, Demographic Background
   and Exit Module.

Download these into one directory, then point `CTI_DATA_DIR` at it. Users are
responsible for complying with each data provider's terms of use; no
individual-level records are redistributed here.

## Running

```bash
export CTI_DATA_DIR=/path/to/public/source/files
export CTI_OUT_DIR=./output
Rscript run_all.R
```

Dependency versions should be captured with `renv::snapshot()` before release;
`environment/DEPENDENCIES.md` lists the required packages and their roles.
Random seeds are defined once in `R/00_common.R` and listed there per
stochastic process.

`checks.R` verifies algebraic invariants (both logarithmic conventions, 1%/99%
winsorisation, the fasting-subsample weight scaling `2/8 + 6 x 1/8 = 1`) and
published-domain invariants (cohort sizes, death counts, person-years, HKSJ
critical value). Numeric checks on reconstructed estimates run only when the
pipeline has actually been executed; with no source data they are reported as
skipped, not as passes.

## Methodological conventions

- **CTI** `= 0.412 x ln[CRP (mg/L)] + ln[TG (mg/dL) x FBG (mg/dL)] / 2`, with
  the division by 2 **outside** the logarithm.
- **CHARLS eligibility** uses `TyG = ln[TG x FBG / 2]` with TyG-WC cut-offs
  775 / 570. This is a **different** convention and is not interchangeable
  with the CTI expression above.
- Raw components are winsorised at cohort-specific 1st/99th percentiles;
  **no participant is excluded** by this step. A parallel analysis retaining
  the complete, un-winsorised distribution is provided
  (`R/charls/07_full_distribution.R`, `R/nhanes/13_competing_risk_calibration.R`).
- Both cohorts use survey-weighted Cox models with design-based robust
  standard errors. Model-based `confint()` intervals are not used.
- Discrimination is evaluated at prespecified time points with IPCW-weighted
  time-dependent AUC and paired bootstrap intervals. **No DeLong test is
  performed**; the ordinary DeLong variance does not apply to censored,
  survey-weighted time-dependent ROC curves. Any "DeLong" strings remaining
  in the code are table-caption or banned-word checks documenting that
  withdrawal, not executed tests.
- NHANES covariates with missingness are imputed with `mice` (m = 5,
  maxit = 20, seed 12345) and pooled by Rubin's rules. **CHARLS uses complete
  cases only; no imputation was performed.** One NHANES sensitivity script
  uses a single completed imputed dataset; `docs/VERSION_HISTORY.md` records
  this difference explicitly.
- Cardiovascular mortality is available in NHANES only. Competing
  non-cardiovascular deaths are retained as competing events for absolute-risk
  (Aalen–Johansen) and subdistribution-hazard (Fine–Gray) estimation, and are
  censored at their date of death in the cause-specific curve displays; the
  figure captions state which estimand each display shows.

Interpretation boundaries: all discrimination, calibration and net-benefit
estimates are apparent within-sample results without independent external
validation. No clinical cut-off is proposed and no hierarchy of clinical
utility among the indices is claimed. See `docs/METHODS_MAP.md`.

## Citation and licence

See `CITATION.cff` and `LICENSE` (MIT). If a different licence is required by
the journal or institution, replace `LICENSE` before publishing.

## Release status

`docs/RELEASE_AUDIT.md` records the machine-checked release audit. The only
items that must be supplied outside this repository are the repository URL,
the commit hash and (if archived) the Zenodo DOI; `DATA_AVAILABILITY.md`
contains clearly marked fields for these.
