# Release audit

Machine-checked immediately before packaging. `PASS` means the item is
absent, or present exactly once where one is required. The report itself,
`R/00_common.R` and `config/paths.R` are excluded from the structural scan.

| Check | Result | Observed | Expected |
|---|---|---|---|
| 个人路径/姓名 | PASS | 0 | 0 |
| 本机绝对路径 | PASS | 0 | 0 |
| DeLong执行调用 | PASS | 0 | 0 |
| DeLong结果文件 | PASS | 0 | 0 |
| pROC加载 | PASS | 0 | 0 |
| 动态装包 | PASS | 0 | 0 |
| LaTeX/抽取层残留 | PASS | 0 | 0 |
| 三对数旧CTI | PASS | 0 | 0 |
| 固定9年随访 | PASS | 0 | 0 |
| 旧死亡关键词判定 | PASS | 0 | 0 |
| model-based confint | PASS | 0 | 0 |
| 旧2年排除规则 | PASS | 0 | 0 |
| USE_OLD_COV3=TRUE | PASS | 0 | 0 |
| Model3含BMI | PASS | 0 | 0 |
| 表号占位符/旧表号输出名 | PASS | 0 | 0 |
| 内部审计标签 CONTENT/ALIGNS | PASS | 0 | 0 |
| REVIEW 状态 | PASS | 0 | 0 |
| 不存在的内部编号文件引用 | PASS | 0 | 0 |
| 草稿/对话式措辞 | PASS | 0 | 0 |
| 硬塞的图表编号 | PASS | 0 | 0 |
| 内存对象data2 | PASS | 0 | 0 |
| 12指标函数唯一 | PASS | 1 | 1 |
| 全局变量被覆盖 | PASS | 0 | 0 |
| 个体数据/草稿归档 | PASS | 0 | 0 |

## Per-script cross-check against the seven source documents

| Item | Result |
|---|---|
| 01 EXPOSURE_SOURCE <- recompute | PASS |
| 01 无内部编号文件引用 | PASS |
| 02 审计闸门 !grepl(BMI|BMXBMI) 保留 | PASS |
| 02 旧表号输出名全部中性化 | PASS |
| 03 排除规则 died_within_2years==0 | PASS |
| 03 covar_model3 不含 BMXBMI | PASS |
| 03 total_cycles/-Inf/q_cuts[1] 正确 | PASS |
| 04 只剩 1 个 12 指标函数 | PASS |
| 04 共用前置 step3_sens/HSI/masld 保留 | PASS |
| 04 头部不再声称含 v1 | PASS |
| 04 无 confint(model)/无 BMXBMI | PASS |
| 05 USE_OLD_COV3 <- FALSE | PASS |
| 05 审计文字 none; complete cases only 保留 | PASS |
| 05 输出 audit_charls_exclude2y.csv | PASS |

## Syntax pass (added after the LMF check)

A static tokenizer that removes comments and string literals was applied to
all 34 R scripts. Two genuine parse-level defects were found and fixed:

1. `R/nhanes/02_mortality_lmf.R`: an inline comment had swallowed the `) {`
   of `load_and_merge_death_data()`'s signature. The signature is now
   `function(cycles_to_merge = NULL, base_path = NHANES_DIR) {`.
2. `R/nhanes/13_competing_risk_calibration.R`: `build12()` was missing its
   closing brace and an explicit return value; the following `d_full <- ...`
   calls were being parsed as part of the function body. `return(z)` and the
   closing brace were inserted. The same omission is present in the original
   source document, so this is a correction of the frozen script, not a
   transcription artefact.

All 34 scripts now have balanced parentheses and braces. This is a static
check: the release environment has no R interpreter, so `Rscript run_all.R`
remains the authoritative syntax check.

## Structural checks

- R scripts: 34 (shared, 13 NHANES, 12 CHARLS, 5 sensitivity/heterogeneity, entry point, checks, path config)
- `run_all.R` is the single entry point; `R/00_common.R` sources `config/paths.R` once.
- Every section writes to `file.path(OUT_DIR, ...)` through `SECTION_OUT`.
- `checks.R` reports numeric checks as skipped (not passed) when source data are absent.
- DeLong strings that remain are caption or banned-word checks recording the withdrawal of pairwise claims; no DeLong test is executed.
- Generated output filenames are neutral; manuscript table cross-references live only in `docs/METHODS_MAP.md`.

## Source-document verification

The seven source `.docx` files were read directly, not from the chat rendering.
LaTeX / extraction-layer residue: 0 across all sensitivity paragraphs and both
recall documents. Strings that look corrupted in the chat view (`VAL`/`HSl`,
`total cycles`, `writext`, `-ln f`, `uts[1]`, duplicated tails, `$$\text{}`)
are normal `VAI`/`HSI`, `total_cycles`, `writexl`, `-Inf`, `q_cuts[1]` and
single copies in the actual files. No source file was edited.

## LMF source-file note

CDC distributes the 2019 public-use LMF as ten cycle-specific fixed-width
`.dat` files (1999-2000 ... 2017-2018), listed in
`config/nhanes_lmf_files.csv`. `R/nhanes/02_mortality_lmf.R` now checks for
them before looping and stops with an actionable message if none is present,
so a missing `CTI_DATA_DIR` no longer produces ten warnings followed by an
empty `death` object.

## Items supplied at release time

The repository URL is stated in `DATA_AVAILABILITY.md` and
`docs/METHODS_MAP.md`. A Zenodo DOI will be added to those files only after
archiving. A local run with `CTI_DATA_DIR` set, plus an `renv.lock` snapshot,
are the remaining steps; see `PUBLISH_CHECKLIST.md`.
