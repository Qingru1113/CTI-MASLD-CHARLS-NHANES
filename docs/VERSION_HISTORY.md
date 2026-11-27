# Version history

Neutral record of specification changes between early working versions and
the frozen scripts. Early drafts are not distributed with this repository;
the differences are documented here so that the published pipeline remains
unambiguous.

| Component | Earlier specification | Frozen specification |
|---|---|---|
| CTI (CHARLS) | sum of three logarithms | `0.412 x ln(CRP) + ln(TG x FBG) / 2`, with a cross-environment reconstruction check |
| CHARLS eligibility | — | `ln(TG x FBG / 2)` with TyG-WC 775/570; documented as a different convention from CTI |
| Height unit (CHARLS) | fixed cm assumption | adaptive: values below 3 are treated as metres |
| VAI coefficients | 1.28 / 1.38 | 1.31 / 1.52 |
| CHARLS follow-up | fixed 9 years; status-keyword matching | wave-specific interview dates; status-code prefixes ^5/^6; `lock_time()` aliases |
| CHARLS strata | character | integer-coded (character strata produced infinite robust SE) |
| CHARLS weight | mixed weights | single official 2011 `bio_weight2` |
| CHARLS missing data | a multiple-imputation specification was sketched | complete cases only; no imputed values generated |
| ROC comparison | ordinary binary ROC with DeLong tests | prespecified-time IPCW time-dependent AUC with paired bootstrap; DeLong-based claims withdrawn |
| NHANES alternative-definition sensitivity | 4 indices | 12 indices (the 12-index version is the one distributed) |
| Exclusion of early deaths (NHANES) | filtered on survival beyond 24 months, which also removed short-term survivors | filtered on `died_within_2years == 0`, matching the CHARLS-side rule |
| Model 3 covariate set | included BMI in some sensitivity scripts | BMI excluded in both cohorts (11 CHARLS / 12 NHANES covariates), enforced by the heterogeneity audit gate |
| Confidence intervals in one sensitivity script | `confint()` model-based | design-based robust SE via `extract_robust_ci()` |
| Heterogeneity | fixed-effect pooled estimates | REML random effects, HKSJ (k = 2, df = 1), prediction interval with an ad hoc floor, common raw-unit Delta; k = 2 Q-test P not interpreted as homogeneity or transportability |
| Imputation scope | — | NHANES main analysis: m = 5 with Rubin pooling; one NHANES sensitivity script uses a single completed dataset; CHARLS: none |

## Clarifications that are not changes

- Ten NHANES cycle labels appear in `config/nhanes_file_manifest.csv`, but only
  eight cycles contribute participants. The 2011–2012 and 2013–2014 labels
  correspond to two physical-activity questionnaire files read for
  completeness; CRP was not released for those cycles.
- The heterogeneity audit anchor `CTI_ABSI = 1.373` is the full-distribution
  audit value, not the published main-Cox HR of 1.380; the gate tolerance is
  0.02. The NHANES anchor 1.289 reproduces the published estimate.
- Generated CSV names do not carry manuscript table numbers; see
  `docs/METHODS_MAP.md`.
