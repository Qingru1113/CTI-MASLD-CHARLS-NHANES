# ============================================================================
# 05_bloodweight.R
# Role:    Survey design
# Content: official 2011 bloodweight, PSU/strata, analytic-domain audit
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


###############################################################################
# CHARLS 主分析环境 · 导出 VAI 替换定义敏感性分析包（v3 final / 权重已切 bloodweight）
#
# 输出目录： ./CHARLS_VAI_sensitivity_export/
#   1) CHARLS_main_cohort_for_VAI_sensitivity.rds   ← 敏感性环境 §0 读它
#   2) CHARLS_sensitivity_manifest.rds              ← 敏感性环境 §0 校验它
#   3) CHARLS_main_cohort_for_VAI_sensitivity.csv   ← 给人核（= 你上传的 doc2）
#   4) CHARLS_main_audit.csv                       ← 给人核（= 你上传的 doc1）
#
# 锚点：5295 / 589 / 46028.8 / 1.75-9.42 年（换权重不变）
# 权重：charls_merged_weighted.csv 的 W_bio_weight2 列现为官方 bloodweight
###############################################################################

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(dplyr))

## ===================== 0. 可改的唯一开关 =====================
## 若主分析里 COV3 的 11 项与下面不同，改这一行即可（其余全自动）
COV3_OVERRIDE <- NULL
## 例：COV3_OVERRIDE <- c("age","sex_cat","residence", ... 11 个)

MAIN_CSV <- "charls_merged_weighted.csv"
EXP_DIR  <- file.path(getwd(), "CHARLS_VAI_sensitivity_export")
dir.create(EXP_DIR, showWarnings = FALSE, recursive = TRUE)

## ===================== 1. 工具 =====================
dig <- function(x) {
  s <- as.character(x)
  s <- gsub("\\.0$", "", s)
  s <- gsub("[^0-9]", "", s)
  s[!is.na(s) & s == ""] <- NA_character_
  s
}
pad12 <- function(x) {
  s <- dig(x)
  out <- rep(NA_character_, length(s))
  ok <- !is.na(s) & nchar(s) <= 12
  out[ok] <- paste0(strrep("0", 12L - nchar(s[ok])), s[ok])
  out
}
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
fexp <- function(nm) file.path(EXP_DIR, nm)

## 从 factor 读 levels，读不到用默认（保证参照组与当时一致）
lv <- function(x, default) {
  if (!is.null(levels(x))) return(levels(x))
  if (is.character(x) || is.factor(x)) {
    u <- unique(as.character(x)); u <- u[!is.na(u)]
    return(c(default[default %in% u], u[!u %in% default]))
  }
  default
}

## ===================== 2. 取主队列 =====================
## 2a 优先用内存 dat（保留 vai / masld_vai / CTI 等派生列）
if (exists("dat", envir = .GlobalEnv) && is.data.frame(get("dat", .GlobalEnv))) {
  d0 <- get("dat", .GlobalEnv)
  cat("[输入] 使用内存对象 dat，N =", nrow(d0), "\n")
} else {
  stop("主环境里没有 dat；请先跑主分析脚本生成 5295 人完整病例域，或从 charls_merged_weighted.csv 重建后再导出。")
}

id_col <- intersect(c("ID12", "id", "ID"), names(d0))[1]
if (is.na(id_col)) stop("dat 里找不到 ID12 / id / ID 列。")
d0$ID12 <- pad12(d0[[id_col]])

## 2b ★ 用已覆写的 charls_merged_weighted.csv 强制刷新权重
if (!file.exists(MAIN_CSV)) stop("找不到 ", MAIN_CSV, "；请确认已在主环境跑过权重覆写脚本。")
cw <- read.csv(MAIN_CSV,
               colClasses = c(ID12 = "character", COMM7 = "character"),
               check.names = FALSE)
cw$ID12 <- pad12(cw$ID12)
stopifnot(!anyDuplicated(cw$ID12))

w_new <- num(cw$W_bio_weight2)
if ("W_bloodweight" %in% names(cw)) {
  chk <- num(cw$W_bloodweight)
  cat(sprintf("[权重确认] W_bio_weight2 == W_bloodweight : %s\n",
              isTRUE(all.equal(w_new, chk))))
  stopifnot(isTRUE(all.equal(w_new, chk)))   # 确认确实是 bloodweight 版
} else {
  warning("csv 里没有 W_bloodweight 列：请确认 W_bio_weight2 已被覆写为 bloodweight，而不是旧 BIO_WEIGHT2。")
}

ii <- match(d0$ID12, cw$ID12)
cat(sprintf("[权重刷新] dat 命中 csv %d / %d\n", sum(!is.na(ii)), nrow(d0)))
if (anyNA(ii)) stop("dat 有 ID 未命中权重 csv，停止导出。")
d0$W_bio_weight2 <- w_new[ii]
stopifnot(all(is.finite(d0$W_bio_weight2) & d0$W_bio_weight2 > 0))
## ===========================================================================
## 续跑补丁：把内存里 5453 的 d0 收成 5295 建模域
## 前置：§0–§2b 已跑完（d0$W_bio_weight2 已是 bloodweight）
## 跑完本段 → 直接贴原脚本 §3 到 §9（不要重贴 §0–§2b）
## ===========================================================================

DOMAIN_OVERRIDE <- NULL
## 若下面默认列集筛不出 5295，把当时建模域的列名向量填这里，例如：
## DOMAIN_OVERRIDE <- c("time_years","event","W_bio_weight2","COMM7","STRATA",
##                      "CTI_sd", ..., "creatinine")

EXP12_SD <- c("CTI_sd","CTI_BMI_sd","CTI_WC_sd","CTI_WHtR_sd",
              "CTI_ABSI_sd","CTI_RFM_sd","CTI_BRI_sd","CTI_LAP_sd",
              "CTI_VAI_sd","CTI_BFP_sd","CTI_CVAI_sd","CTI_WWI_sd")
COV3_MAIN <- c("age","gender_f","resid_rural","edu_bin","total_consumption",
               "smoke_yn","drink_yn","hyperten","diabetes","dyslipid","creatinine")
DESIGN_COLS <- c("time_years","event","W_bio_weight2","COMM7","STRATA")

domain_cols <- if (!is.null(DOMAIN_OVERRIDE)) DOMAIN_OVERRIDE else
  unique(c(DESIGN_COLS, EXP12_SD, COV3_MAIN))

miss <- setdiff(domain_cols, names(d0))
cat("[建模域] 候选列", length(domain_cols), "个 | 缺失", length(miss), "个\n")
if (length(miss)) {
  cat("缺失列：", paste(miss, collapse = ", "), "\n")
  cat("dat 里相近列名：\n")
  print(grep("CTI|_sd|gender|sex|resid|edu|smoke|drink|hyper|diab|dyslip|creat|consum|time|event|weight|COMM|STRATA",
             names(d0), value = TRUE, ignore.case = TRUE))
  stop("请按上面输出设置 DOMAIN_OVERRIDE 后重跑本补丁；不要改原脚本。")
}

use <- domain_cols
na_tab <- sapply(use, function(v) sum(is.na(d0[[v]])))
cat("[建模域] 各列 NA 数（只列 >0）：\n")
print(na_tab[na_tab > 0])

tv <- num(d0[["time_years"]])
wv <- num(d0[["W_bio_weight2"]])
keep <- complete.cases(d0[, use, drop = FALSE]) &
  is.finite(tv) & tv > 0 &
  is.finite(wv) & wv > 0

cat(sprintf("[建模域] %d -> %d（剔除 %d 人）\n",
            nrow(d0), sum(keep), sum(!keep)))
d0 <- d0[keep, , drop = FALSE]

t2 <- num(d0[["time_years"]])
e2 <- num(d0[["event"]])
cat(sprintf("[重建后] N=%d | 死亡=%d | 人年=%.1f | time %.2f-%.2f\n",
            nrow(d0), sum(e2 == 1, na.rm = TRUE), sum(t2, na.rm = TRUE),
            min(t2, na.rm = TRUE), max(t2, na.rm = TRUE)))

stopifnot(nrow(d0) == 5295L,
          sum(e2 == 1, na.rm = TRUE) == 589L,
          abs(sum(t2, na.rm = TRUE) - 46028.8) < 1,
          abs(min(t2, na.rm = TRUE) - 1.75) < 0.01,
          abs(max(t2, na.rm = TRUE) - 9.42) < 0.01)
cat("[闸门] 5295 / 589 / 46028.8 / 1.75-9.42 OK -> 现在贴原脚本 §3 到 §9\n")

## 给 §5 的 pick("cvd") 备列：dat 常无 cvd，但 doc6 里 cvd 有真实 1
if (!"cvd" %in% names(d0)) {
  hh <- intersect(c("hx_heart", "hx_stroke", "hx_cvd"), names(d0))
  if (length(hh)) {
    z <- sapply(hh, function(v) {
      x <- num(d0[[v]])
      !is.na(x) & x == 1
    })
    d0$cvd <- as.integer(rowSums(z) > 0)
    cat(sprintf("[cvd] 由 %s 构造，1 共 %d 人\n",
                paste(hh, collapse = " + "), sum(d0$cvd == 1)))
  } else {
    d0$cvd <- 0L
    cat("[cvd] dat 无 cvd / hx_heart / hx_stroke，填 0（不影响暴露系数）\n")
  }
}
## ===================== 3. 主域硬闸门（换权重不影响这些） =====================
TIME_SRC  <- if ("time_years" %in% names(d0)) "time_years" else "time"
EVENT_SRC <- "event"
W_SRC     <- "W_bio_weight2"
PSU_SRC   <- if ("COMM7" %in% names(d0)) "COMM7" else "psu"
STRA_SRC  <- if ("STRATA" %in% names(d0)) "STRATA" else "strata"

t <- num(d0[[TIME_SRC]])
e <- num(d0[[EVENT_SRC]])

cat(sprintf("[主域] N=%d | 死亡=%d | 人年=%.1f | time %.2f-%.2f\n",
            nrow(d0), sum(e == 1, na.rm = TRUE), sum(t, na.rm = TRUE),
            min(t, na.rm = TRUE), max(t, na.rm = TRUE)))

stopifnot(nrow(d0) == 5295L,
          sum(e == 1, na.rm = TRUE) == 589L,
          abs(sum(t, na.rm = TRUE) - 46028.8) < 1,
          abs(min(t, na.rm = TRUE) - 1.75) < 0.01,
          abs(max(t, na.rm = TRUE) - 9.42) < 0.01)
cat("[硬闸门] 5295 / 589 / 46028.8 / 1.75-9.42 ✓\n")

## ===================== 4. COV3（11 项，不含 BMI） =====================
COV3_TERMS <- if (!is.null(COV3_OVERRIDE)) COV3_OVERRIDE else c(
  "age", "sex_cat", "residence", "education", "marital", "smoking",
  "hypertension", "diabetes", "dyslipid", "cvd", "cond2"
)
COV2_STD <- "age + sex_cat"
COV3_STD <- paste(COV3_TERMS, collapse = " + ")
stopifnot(length(COV3_TERMS) == 11L, !("bmi" %in% COV3_TERMS))
cat("[COV3] ", COV3_STD, "\n", sep = "")

## ===================== 5. 列映射：主表 → 标准化导出表（= doc2 的 29 列） ==========
pick <- function(...) {
  nms <- c(...)
  h <- intersect(nms, names(d0))[1]
  if (is.na(h)) NA_character_ else h
}

## 性别：sex 数值 1=Male / 0=Female，sex_cat 字符
sex_num_col <- pick("sex", "gender", "RIAGENDR", "gender_f")
if (!is.na(sex_num_col) && is.numeric(d0[[sex_num_col]])) {
  sex01 <- num(d0[[sex_num_col]])
} else {
  g <- as.character(d0[[pick("sex_cat", "gender_f", "sex")]])
  sex01 <- ifelse(g %in% c("Male", "male", "1", "M"), 1,
                  ifelse(g %in% c("Female", "female", "0", "F"), 0, NA_real_))
}
sex_cat <- ifelse(sex01 == 1, "Male", ifelse(sex01 == 0, "Female", NA_character_))
stopifnot(!anyNA(sex01))
cat(sprintf("[性别] Male=%d | Female=%d\n", sum(sex01 == 1), sum(sex01 == 0)))

## 分类协变量：优先继承 dat 原列，保持取值与 levels
residence  <- as.character(d0[[pick("residence", "resid_rural", "residence_f")]])
education  <- as.character(d0[[pick("education", "edu_bin", "education_level")]])
marital    <- as.character(d0[[pick("marital", "marital_yn", "marital_status")]])
smoking    <- as.character(d0[[pick("smoking", "smoke_yn", "smoking_status")]])

## 0/1 共病
hypertension <- num(d0[[pick("hypertension", "hyperten")]])
diabetes     <- num(d0[[pick("diabetes", "diab")]])
dyslipid     <- num(d0[[pick("dyslipid", "dyslipidemia")]])
cvd          <- if ("cvd" %in% names(d0)) num(d0$cvd) else {
  h <- pick("cvd_hist", "cvd_history", "cardio")
  if (!is.na(h)) num(d0[[h]]) else { warning("dat 无 cvd 列，填 0；若当时有该列请补上"); rep(0, nrow(d0)) }
}
cond2 <- rep(1L, nrow(d0))     # 表注：全部 5295 人已满足 >=1 CMRF

## 暴露组分（主环境已按 1/99 缩尾，不再二次缩尾）
crp   <- num(d0[[pick("crp", "CRP", "newcrp")]])
tg    <- num(d0[[pick("tg_mgdl", "tg", "TG", "newtg")]])
glu   <- num(d0[[pick("glu_mgdl", "glu", "GLU", "newglu", "fpg")]])
bmi   <- num(d0[[pick("bmi", "BMI")]])
waist <- num(d0[[pick("waist", "WC", "waist_cm")]])
hgt   <- num(d0[[pick("height", "height_m")]])
hdl   <- num(d0[[pick("hdl", "HDL", "hdl_mgdl")]])
age   <- num(d0[[pick("age", "RIDAGEYR", "age_y")]])

stopifnot(all(is.finite(c(crp, tg, glu, bmi, waist, hgt, hdl, age))),
          all(c(crp, tg, glu, hdl, waist, hgt) > 0, na.rm = TRUE))

## CTI_main：与主分析同源；同时验算公式（敏感性 §3 会用同一公式核对）
cti_re <- 0.412 * log(crp) + log(tg * glu) / 2
CTI_main <- if ("CTI" %in% names(d0)) num(d0$CTI) else cti_re
d_cti <- max(abs(cti_re - CTI_main), na.rm = TRUE)
cat(sprintf("[CTI核对] 0.412*log(crp)+log(tg*glu)/2 vs CTI_main max|diff| = %.3g\n", d_cti))
stopifnot(is.finite(d_cti), d_cti < 1e-8)
tyg_main <- log(tg * glu) / 2

## VAI：继承主数据集预计算列 vai（doc3 表注口径）
vai_col <- pick("vai", "vai_cont", "VAI")
if (is.na(vai_col)) stop("dat 里找不到预计算 vai 列；请回主环境补上后再导出。")
vai_cont  <- num(d0[[vai_col]])
vai_src   <- vai_col
masld_vai <- as.integer(!is.na(vai_cont) & vai_cont >= 2 & cond2 == 1)
n_vai     <- sum(masld_vai == 1)
cat(sprintf("[VAI] 源列=%s | masld_vai==1 共 %d 人（当时为 5015）\n", vai_src, n_vai))

## 设计 / 结局
psu    <- as.character(d0[[PSU_SRC]])
strata <- as.integer(d0[[STRA_SRC]])
stopifnot(!anyNA(psu), !anyNA(strata), !anyNA(t), !anyNA(e))

## ===================== 6. 组装标准化 MAIN（列序严格对齐 doc2） =====================
MAIN <- data.frame(
  id        = d0$ID12,
  time      = t,
  event     = as.integer(e),
  weight    = d0$W_bio_weight2,          # ★ 现在是 bloodweight
  psu       = psu,
  strata    = strata,
  sex       = as.integer(sex01),         # 1=Male / 0=Female
  age       = age,
  crp       = crp,
  tg        = tg,
  glu       = glu,
  bmi       = bmi,
  waist     = waist,
  height    = hgt,                       # 单位 m
  hdl       = hdl,                       # mg/dL
  cond2     = cond2,
  vai_cont  = vai_cont,
  masld_vai = masld_vai,
  CTI_main  = CTI_main,
  tyg_main  = tyg_main,
  sex_cat   = sex_cat,
  residence = residence,
  education = education,
  marital   = marital,
  smoking   = smoking,
  hypertension = hypertension,
  diabetes     = diabetes,
  dyslipid     = dyslipid,
  cvd          = cvd,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

stopifnot(nrow(MAIN) == 5295L,
          all(COV3_TERMS %in% names(MAIN)),
          all(is.finite(MAIN$weight) & MAIN$weight > 0),
          all(MAIN$cond2 == 1),
          all(MAIN$sex %in% c(0L, 1L)))

## 参照组 levels：优先继承 dat，读不到用默认
factor_levels <- list(
  sex_cat   = c("Female", "Male"),
  residence = c("Rural", "Urban"),
  education = c("<=High school", ">High school"),
  marital   = c("No", "Yes"),
  smoking   = c("No", "Yes")
)
for (v in names(factor_levels)) {
  src <- pick(v)
  if (!is.na(src)) factor_levels[[v]] <- lv(d0[[src]], factor_levels[[v]])
  MAIN[[v]] <- factor(MAIN[[v]], levels = factor_levels[[v]])
}
cat("[参照组]\n"); print(factor_levels)

## ===================== 7. main_audit =====================
main_audit <- data.frame(
  Label       = "CHARLS 主分析(final, 新随访)",
  N           = 5295L,
  Deaths      = 589L,
  PersonYears = 46028.8,
  Time_min    = 1.75,
  Time_max    = 9.42,
  Time_unit   = "year",
  stringsAsFactors = FALSE
)

## ===================== 8. manifest（字段名逐一对齐敏感性脚本 §0/§1/§3/§8/§10） =====
man <- list(
  schema        = "CHARLS_VAI_sensitivity_export/v3 (bloodweight)",
  n_row_full    = 5295L,
  
  main_audit    = main_audit,
  time_src      = TIME_SRC,
  event_src     = EVENT_SRC,
  weight_src    = "bloodweight",          # ★ 表注自动写 bloodweight；旧版为 W_bio_weight2
  weight_internal = W_SRC,               # 主环境内部列名（仅备查）
  weight_official = "bloodweight",
  
  time_col      = "time",
  event_col     = "event",
  weight_col    = "weight",
  psu_col       = "psu",
  strata_col    = "strata",
  time_unit     = "year",
  
  sex_col       = "sex",
  sex_male      = 1,
  sex_female    = 0,
  height_unit   = "m",
  lipid_unit    = "mgdl",
  
  masld_vai_col = "masld_vai",
  vai_col       = "vai_cont",
  vai_src       = vai_src,
  
  cov2_std      = COV2_STD,
  cov3_std      = COV3_STD,
  cov3_terms    = COV3_TERMS,
  n_cov3        = 11L,
  bmi_in_cov3   = FALSE,
  
  winsorized    = TRUE,                  # → 敏感性 REWINSOR = FALSE
  cti_check_col = "CTI_main",
  cond2_all_one = TRUE,
  n_masld_vai   = n_vai,
  factor_levels = factor_levels
)

## 导出前按 validate_pair() 的口径自检一次
stopifnot(is.data.frame(man$main_audit),
          identical(as.integer(man$main_audit$N[1]), 5295L),
          identical(as.integer(man$main_audit$Deaths[1]), 589L),
          abs(man$main_audit$PersonYears[1] - 46028.8) < 1,
          identical(nrow(MAIN), 5295L),
          isTRUE(all.equal(nrow(MAIN), man$n_row_full)))
cat("[manifest 自检] validate_pair 锚点 ✓\n")

## ===================== 9. 写 4 个文件 =====================
saveRDS(MAIN, fexp("CHARLS_main_cohort_for_VAI_sensitivity.rds"))
saveRDS(man,  fexp("CHARLS_sensitivity_manifest.rds"))
write.csv(MAIN,       fexp("CHARLS_main_cohort_for_VAI_sensitivity.csv"), row.names = FALSE)
write.csv(main_audit, fexp("CHARLS_main_audit.csv"), row.names = FALSE)

cat("\n[完成] 导出目录（把这个绝对路径填进敏感性环境的 MANUAL_EXP）：\n")
cat(normalizePath(EXP_DIR), "\n")
cat("文件：", paste(sort(list.files(EXP_DIR)), collapse = " | "), "\n")
cat(sprintf("[摘要] N=%d | 死亡=%d | 人年=%.1f | weight和=%.0f | masld_vai=1 共 %d 人\n",
            nrow(MAIN), sum(MAIN$event == 1), sum(MAIN$time),
            sum(MAIN$weight), n_vai))
###############################################################################
# CHARLS 主分析环境 · 导出「排除 2 年内死亡」敏感性分析数据包
# 输出：CHARLS_exclude2y_export/ 下 3 个文件
#   CHARLS_exclude2y_cohort.rds / .csv   + CHARLS_exclude2y_manifest.rds
# 锚点：5453 / 610 / 47408.4 / 1.75-9.42 年（换权重不变）
# 权重：bloodweight（charls_merged_weighted.csv 的 W_bio_weight2 已覆写）
###############################################################################

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(dplyr))

SECTION_OUT <- file.path(OUT_DIR, "bloodweight_export")
dir.create(SECTION_OUT, showWarnings = FALSE, recursive = TRUE)
fout <- function(nm) file.path(SECTION_OUT, nm)

num <- function(x) suppressWarnings(as.numeric(as.character(x)))
dig <- function(x) {
  s <- as.character(x)
  s <- gsub("\\.0$", "", s)
  s <- gsub("[^0-9]", "", s)
  s[!is.na(s) & s == ""] <- NA_character_
  s
}
pad12 <- function(x) {
  s <- dig(x)
  out <- rep(NA_character_, length(s))
  ok <- !is.na(s) & nchar(s) <= 12
  out[ok] <- paste0(strrep("0", 12L - nchar(s[ok])), s[ok])
  out
}
pick <- function(...) {
  h <- intersect(c(...), names(d))[1]
  if (is.na(h)) NA_character_ else h
}
getnum <- function(...) {
  h <- pick(...)
  if (is.na(h)) rep(NA_real_, nrow(d)) else num(d[[h]])
}
getchr <- function(...) {
  h <- pick(...)
  if (is.na(h)) rep(NA_character_, nrow(d)) else as.character(d[[h]])
}
## 兼容 0/1 数值列与 Yes/No 字符列
to01 <- function(x) {
  v <- suppressWarnings(as.numeric(as.character(x)))
  if (all(is.na(v[!is.na(x)]))) {
    u <- toupper(as.character(x))
    v <- ifelse(u %in% c("YES", "1", "CURRENT", "EVER", "TRUE"), 1,
                ifelse(u %in% c("NO", "0", "NEVER", "FALSE"), 0, NA_real_))
  }
  v
}

## ---- 1. 主队列 ------------------------------------------------------------
if (!exists("dat", envir = .GlobalEnv) || !is.data.frame(get("dat", .GlobalEnv)))
  stop("主环境里没有 dat，请先跑主分析脚本。")
d <- get("dat", .GlobalEnv)

idc <- intersect(c("ID12", "id_12", "id", "ID"), names(d))[1]
if (is.na(idc)) stop("dat 里找不到 ID12 / id_12 / id / ID。")
d$ID12 <- pad12(d[[idc]])
stopifnot(!anyNA(d$ID12), !anyDuplicated(d$ID12))

## ---- 2. 刷新权重：bloodweight ---------------------------------------------
MAIN_CSV <- "charls_merged_weighted.csv"
if (!file.exists(MAIN_CSV)) stop("找不到 ", MAIN_CSV)
cw <- read.csv(MAIN_CSV,
               colClasses = c(ID12 = "character", COMM7 = "character"),
               check.names = FALSE)
cw$ID12 <- pad12(cw$ID12)
stopifnot(!anyDuplicated(cw$ID12))
ii <- match(d$ID12, cw$ID12)
if (anyNA(ii)) stop("dat 有 ID 未命中权重 csv。")

w <- num(cw$W_bio_weight2)[ii]
if ("W_bloodweight" %in% names(cw)) {
  chk <- num(cw$W_bloodweight)[ii]
  stopifnot(isTRUE(all.equal(w, chk)))
  cat("[权重] W_bio_weight2 == W_bloodweight : TRUE（bloodweight）\n")
} else {
  warning("csv 无 W_bloodweight 列：请确认 W_bio_weight2 已被覆写为 bloodweight。")
}
stopifnot(all(is.finite(w) & w > 0))

## ---- 3. 新随访：time_years / event ----------------------------------------
stopifnot(all(c("time_years", "event") %in% names(d)))
time  <- num(d$time_years)
event <- num(d$event)
stopifnot(all(is.finite(time) & time > 0), all(event %in% c(0, 1)))
cat(sprintf("[主队列] N=%d | 死亡=%d | 人年=%.1f | time %.2f-%.2f\n",
            nrow(d), sum(event == 1), sum(time), min(time), max(time)))
stopifnot(nrow(d) == 5453L,
          sum(event == 1) == 610L,
          abs(sum(time) - 47408.4) < 1)
cat("[硬闸门] 5453 / 610 / 47408.4 OK\n")

## ---- 4. 12 个连续指标：继承主分析定义，不重算公式 -------------------------
EXP12 <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR", "CTI_ABSI", "CTI_RFM",
           "CTI_BRI", "CTI_LAP", "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")
miss <- setdiff(EXP12, names(d))
if (length(miss)) {
  cat("缺 12 指标连续列：", paste(miss, collapse = ", "), "\n")
  cat("dat 里 CTI 相关列：\n")
  print(grep("^CTI|^cti", names(d), value = TRUE))
  stop("请在主环境补出 12 个连续指标列后再导出；不要用文档3的旧公式重算。")
}
X <- as.data.frame(lapply(EXP12, function(v) num(d[[v]])))
names(X) <- EXP12
na12 <- colSums(is.na(X))
if (any(na12 > 0)) {
  print(na12[na12 > 0])
  stop("12 指标存在 NA，请回主环境检查。")
}

## ===========================================================================
## 补齐 §1 工具函数：分段粘贴漏跑时专用
## 前置：d / num / dig / pad12 / w / time / event / X 已在环境里
## 跑完 → 从「## ---- 5. 设计变量与协变量 ----」开头原样贴到 §6 结尾
## ===========================================================================

pick <- function(...) {
  h <- intersect(c(...), names(d))[1]
  if (is.na(h)) NA_character_ else h
}

getnum <- function(...) {
  h <- pick(...)
  if (is.na(h)) rep(NA_real_, nrow(d)) else num(d[[h]])
}

getchr <- function(...) {
  h <- pick(...)
  if (is.na(h)) rep(NA_character_, nrow(d)) else as.character(d[[h]])
}

## 兼容 0/1 数值列与 Yes/No、Never/Current 等字符列；NA 原样保留
to01 <- function(x) {
  v <- suppressWarnings(as.numeric(as.character(x)))
  if (all(is.na(v[!is.na(x)]))) {
    u <- toupper(as.character(x))
    v <- ifelse(u %in% c("YES", "1", "CURRENT", "EVER", "TRUE"), 1,
                ifelse(u %in% c("NO", "0", "NEVER", "FALSE"), 0, NA_real_))
  }
  v
}

## 自检：四个函数都在，且 getchr 能读到 charls.xlsx 的 gender_f
stopifnot(all(sapply(c("pick","getnum","getchr","to01","num","pad12"),
                     function(f) exists(f, envir = .GlobalEnv) && is.function(get(f)))))
cat("[补齐] pick / getnum / getchr / to01 已就位 | gender_f 示例：",
    paste(head(na.omit(getchr("gender_f", "gender")), 3), collapse = " / "), "\n")
cat("[补齐] 现在从 §5「设计变量与协变量」开头贴到 §6 结尾即可\n")
## ===========================================================================
## 收尾补全段：补齐 SECTION_OUT/fout + 完整 §5 + §6 + 回读校验
## 前置：d / X / w / time / event 及 §1 工具函数（num/pad12/pick/getnum/getchr/to01/EXP12）
## 跑完即可拿路径去敏感性环境填 MANUAL_EXP
## ===========================================================================

## ---- 0'. 补齐路径工具 -------------------------------------------------------
SECTION_OUT <- file.path(OUT_DIR, "bloodweight_export")
dir.create(SECTION_OUT, showWarnings = FALSE, recursive = TRUE)
fout <- function(nm) file.path(SECTION_OUT, nm)

## ---- 0''. 前置对象自检 ------------------------------------------------------
objs <- c("d","X","w","time","event","num","pad12",
          "pick","getnum","getchr","to01","EXP12")
miss_obj <- objs[!sapply(objs, function(o) exists(o, envir = .GlobalEnv))]
if (length(miss_obj)) {
  cat("环境缺对象：", paste(miss_obj, collapse = ", "), "\n")
  stop("请把早期版本 A 段从 §1 开始整段重贴一次（幂等），再跑本收尾段。")
}
stopifnot(is.data.frame(d), is.data.frame(X),
          nrow(X) == nrow(d),
          all(EXP12 %in% names(X)),
          length(w) == nrow(d), length(time) == nrow(d), length(event) == nrow(d),
          all(is.finite(w) & w > 0))
cat("[自检] 前置对象齐全 | N =", nrow(d), "| 12 指标齐全 | 权重全为正 ✓\n")

## ---- 5. 设计变量与协变量 ---------------------------------------------------
psu_c <- pick("COMM7", "psu")
stra_c <- pick("STRATA", "strata")
stopifnot(!is.na(psu_c), !is.na(stra_c))
psu    <- as.character(d[[psu_c]])
strata <- as.integer(num(d[[stra_c]]))
stopifnot(!anyNA(psu), !anyNA(strata))

g <- getchr("gender_f", "gender")
if (all(g[!is.na(g)] %in% c("0", "1")))
  g <- ifelse(g == "1", "Male", "Female")

r <- getchr("resid_rural", "residence")
r <- ifelse(grepl("Urban", r, ignore.case = TRUE) | r %in% c("0"), "Urban", "Rural")

edu <- getchr("edu_bin", "education")
if (all(edu[!is.na(edu)] %in% c("0", "1")))
  edu <- ifelse(edu == "1", ">High school", "<=High school")

SENS <- data.frame(
  id = d$ID12,
  time = time, event = as.integer(event),
  weight = w, psu = psu, strata = strata,
  X,
  age = getnum("age"),
  gender_f = g,
  residence = r,
  edu_bin = edu,
  total_consumption = getnum("total_consumption"),
  smoke_yn = to01(getchr("smoke_yn", "smoking", "smoke_status")),
  drink_yn = to01(getchr("drink_yn", "alcohol_consumption", "drink_status")),
  bmi = getnum("bmi"),
  hyperten = to01(getchr("hyperten", "hx_hyper")),
  diabetes = to01(getchr("diabetes", "hx_diab")),
  dyslipid = to01(getchr("dyslipid", "hx_dyslipid")),
  creatinine = getnum("creatinine"),
  crp = getnum("crp", "crp_mgl"),
  tg = getnum("tg_mgdl", "triglycerides"),
  glu = getnum("glu_mgdl", "glucose"),
  waist = getnum("waist"),
  height = getnum("height"),
  hdl = getnum("hdl"),
  stringsAsFactors = FALSE, check.names = FALSE
)

SENS$gender_f <- factor(SENS$gender_f, levels = c("Female", "Male"))
SENS$residence <- factor(SENS$residence, levels = c("Rural", "Urban"))
SENS$edu_bin <- factor(SENS$edu_bin, levels = c("<=High school", ">High school"))

cat(sprintf("[导出表] %d 行 x %d 列 | 权重和=%.0f\n",
            nrow(SENS), ncol(SENS), sum(SENS$weight)))
cat("[协变量 NA 数]\n")
print(colSums(is.na(SENS[, c("total_consumption","smoke_yn","drink_yn","bmi",
                             "hyperten","diabetes","dyslipid","creatinine")])))

## ---- 6. manifest + 写 3 个文件 ---------------------------------------------
man <- list(
  schema = "CHARLS_exclude2y_sensitivity/v1 (bloodweight + rebuilt follow-up)",
  n_row_full = nrow(SENS),
  main_audit = data.frame(N = 5453L, Deaths = 610L, PersonYears = 47408.4,
                          Time_min = min(time), Time_max = max(time),
                          Time_unit = "year"),
  time_src = "time_years", event_src = "event",
  weight_official = "bloodweight", weight_internal = "W_bio_weight2",
  time_col = "time", event_col = "event", weight_col = "weight",
  psu_col = "psu", strata_col = "strata",
  exp12 = EXP12,
  cov2 = c("age", "gender_f", "residence"),
  cov3_cti = c("age","gender_f","residence","edu_bin","total_consumption",
               "smoke_yn","drink_yn","bmi","hyperten","diabetes","dyslipid","creatinine"),
  cov3_cti_bmi = c("age","gender_f","residence","edu_bin","total_consumption",
                   "smoke_yn","drink_yn","hyperten","diabetes","dyslipid","creatinine"),
  factor_levels = list(gender_f = c("Female","Male"),
                       residence = c("Rural","Urban"),
                       edu_bin = c("<=High school",">High school")),
  winsorized = TRUE,
  cti_source = "inherited from primary analysis; components already 1/99 winsorized",
  exclude_2y_rule = "event == 1 & time <= 2",
  no_imputation = TRUE
)

saveRDS(SENS, fout("CHARLS_exclude2y_cohort.rds"))
saveRDS(man,  fout("CHARLS_exclude2y_manifest.rds"))
write.csv(SENS, fout("CHARLS_exclude2y_cohort.csv"), row.names = FALSE)

## ---- 7. 回读校验 -----------------------------------------------------------
chk <- readRDS(fout("CHARLS_exclude2y_cohort.rds"))
chk_man <- readRDS(fout("CHARLS_exclude2y_manifest.rds"))
stopifnot(nrow(chk) == 5453L,
          sum(chk$event == 1) == 610L,
          abs(sum(chk$time) - 47408.4) < 1,
          all(is.finite(chk$weight) & chk$weight > 0),
          all(EXP12 %in% names(chk)),
          identical(chk_man$weight_official, "bloodweight"))
cat(sprintf("[回读校验] N=%d | 死亡=%d | 人年=%.1f | 权重和=%.0f | 12 指标齐全 ✓\n",
            nrow(chk), sum(chk$event == 1), sum(chk$time), sum(chk$weight)))

cat("\n[完成] 把这个绝对路径填进敏感性环境的 MANUAL_EXP：\n")
cat(normalizePath(SECTION_OUT), "\n")
cat("文件：", paste(sort(list.files(SECTION_OUT)), collapse = " | "), "\n")
###############################################################################
# Comment 9 · CHARLS RCS / 阈值效应 —— 两队列统一尺度【完整修改版】
#
# 对应意见：
#   "State the increment for every segmented slope and report clinically
#    interpretable contrasts, with numbers of participants and deaths on each
#    side of the breakpoint. Specify spline knot locations, reference values,
#    tail handling, breakpoint-search bounds, and confidence intervals for the
#    breakpoint. Explain the apparent combination of a near-linear CTI-ABSI
#    spline and a significant segmented model. Account for data-driven
#    breakpoint selection when assessing uncertainty. CHARLS provides no
#    conventionally significant threshold evidence, with P = 0.081. Remove
#    claims that the NHANES breakpoint distinguishes reversible endothelial
#    injury from irreversible vascular damage ... An empirically selected
#    breakpoint and a Youden cutoff are distinct quantities."
#
# =============================================================================
# ★ 本版相对 20261116 原脚本的五处改动：
#   (1) 分段主展示与 NHANES 统一（5 log + 7 raw）
#   (2) 修正 hyperten / diabetes / dyslipid 的列类型划分，避免统一域 N = 0
#   (3) 协变量恢复为投稿前 CHARLS 阈值/RCS 代码所用集合
#       （resid_rural / income_level / alcohol_consumption），
#       不再使用 residence / total_consumption / drink_yn
#   (4) D2 断点搜索 bootstrap 加自包含进度条，并修正被 sprintf 吞掉的启动日志
#   (5) 12 张 RCS 图额外导出 600 dpi / LZW 的 TIFF，与 PNG/PDF
#        使用同一 ggplot 对象、同一 7×5 英寸尺寸；三种格式互不覆盖
#   (6) 终版三项修复：alias 改为大写 CTI_* 优先；D2 改为 log 尺度斜率且
#       B_valid 与分位数同源（禁止空表落盘）；hinge/表注/图注文字一次性改齐
#   -------------------------------------------------------------------------
#   旧版：B/C1/C2 一律 "raw" → CHARLS 主表每 1 原始单位 HR 受窄量纲放大
#   新版：7 个指标 raw、5 个右偏指标 log(x + 1e-5)，与 NHANES
#         Table_S_scale_audit.csv 的 Best_scale 完全同名同集合：
#           LOG5 = cti_absi / cti_lap / cti_vai / cti_cvai / cti_bfp
#         主解释改用 per 0.01 log unit、per-SD 与断点至分位数对比；
#         具体数值由本次协变量集重跑后从尺度审计表读取。
#
#   ★ 只动 3 节：
#       B  尺度审计：三套 HR 数值一个不重算，只改 Display_scale / 加 Best_scale /
#          改 Interpretation 长句
#       C1 36 条分段斜率：z <- seg_fit(dx, e, psi, scale_of(e))
#       C2 288 行增量：log 指标改用 NHANES C 节逐字同名的 8 个增量
#
#   ★ 完全不动（两队列本来就一致）：
#       A 断点=中位数 12/12 · C3 两侧 N/死亡/人年 · D 原始尺度 q10–q90 网格
#       D2 B=300 断点搜索 bootstrap（仍在原始尺度网格上重搜）
#       E 1-df log-hinge LRT（本来就是 log-hinge；具体 P 由本次重跑给出，替代旧 0.081）
#       F RCS 规格 36 行（ref = (q01+q99)/2，原始尺度）
#       G AIC / P_nonlinear 36 行（k=3 主，k=4/5 敏感性）
#       H 截尾敏感性（0% 主，其余敏感性，固定 k=3）
#       12 张主图（0% 未截尾、带 CI 带、标固定中位数断点）
#
#   ★ log 是对「同一条未缩尾、未标准化的原始 CTI_* 列」作函数变换：
#       不恢复 winsorize(1%,99%)、不恢复 segmented() 找拐点、不写回 P = 0.081。
#       断点 / 网格 / RCS 参照值 / Youden 0.43359 / 0.43623 一律仍报告原始尺度，
#       与 Comment 8 冻结规则闭环不破。
#
#   ★ 说明：上传的 docx 在 C3 之后预览被截断，D 之后各节按前几轮已逐格核实
#       的交付产物（文件名 / 行数 / 数值锚点）同名同口径重建；运行前建议与
#       本地原脚本 diff 一次。A–C2 为逐字微调核心，可直接使用。
#
# 输入：charls_merged_weighted.csv（工作目录）
# 输出：CHARLS_Comment9_out/ 下 8 份 Table S + 12 张主图（PNG/PDF/TIFF 各一套）
#       + 3 份 txt
# 依赖：survival / rms / dplyr / ggplot2 / grid
###############################################################################

while (!is.null(dev.list())) dev.off()
library(survival); library(rms); library(dplyr); library(ggplot2); library(grid)

## ★ 必须置顶：ordered factor 会让 rms 报错
options(contrasts = c("contr.treatment", "contr.treatment"))

## ===================== 0. 配置 =====================
CSV_PATH <- "charls_merged_weighted.csv"
SECTION_OUT <- file.path(OUT_DIR, "exploratory_out")
dir.create(SECTION_OUT, showWarnings = FALSE, recursive = TRUE)
fp <- function(f) file.path(SECTION_OUT, f)

B_PSI            <- 300          # D2 断点搜索 bootstrap
SEED_PSI         <- 20261114
RUN_PSI_BOOT     <- TRUE
REBUILD_IF_MISSING <- TRUE       # 12 个 CTI 衍生列缺失时按手稿公式重算
UNIT_HEIGHT      <- "cm"         # 重算时才用：CHARLS height 常见 cm；若为 m 改成 "m"
UNIT_WAIST       <- "cm"
TRIMS_PCT        <- c(0, 1, 1.5, 2, 2.5)
EXPORT_PNG       <- TRUE
EXPORT_PDF       <- TRUE
EXPORT_TIFF      <- TRUE        # ★ 新增：12 张 RCS 图额外导出 TIFF
TIFF_DPI         <- 600         # 期刊常用 600 dpi
TIFF_COMPRESSION <- "lzw"       # 无损压缩，体积约为未压缩的 1/5–1/10
FIG_W            <- 7           # 三种格式共用同一尺寸（英寸）
FIG_H            <- 5

mk <- c("cti", "cti_bmi", "cti_wc", "cti_whtr", "cti_absi", "cti_rfm",
        "cti_bri", "cti_lap", "cti_vai", "cti_bfp", "cti_cvai", "cti_wwi")
lab <- setNames(
  c("CTI", "CTI-BMI", "CTI-WC", "CTI-WHtR", "CTI-ABSI", "CTI-RFM",
    "CTI-BRI", "CTI-LAP", "CTI-VAI", "CTI-BFP", "CTI-CVAI", "CTI-WWI"),
  mk)

alias <- list(
  cti       = c("CTI", "cti"),
  cti_bmi   = c("CTI_BMI", "cti_bmi"),
  cti_wc    = c("CTI_WC", "cti_wc"),
  cti_whtr  = c("CTI_WHtR", "cti_whtr"),
  cti_absi  = c("CTI_ABSI", "CTI_ABSI_raw", "cti_absi"),
  cti_rfm   = c("CTI_RFM", "cti_rfm"),
  cti_bri   = c("CTI_BRI", "cti_bri"),
  cti_lap   = c("CTI_LAP", "cti_lap"),
  cti_vai   = c("CTI_VAI", "cti_vai"),
  cti_bfp   = c("CTI_BFP", "cti_bfp"),
  cti_cvai  = c("CTI_CVAI", "cti_cvai"),
  cti_wwi   = c("CTI_WWI", "cti_wwi"))

## ★ 大写未缩尾列优先：小写 cti_* 是投稿前 1%/99% 缩尾副本，
##   暴露列标定后与 Comment 8 冻结规则 (0.43359) 保持同一分布。

## ★ 协变量恢复为投稿前 CHARLS 阈值/RCS 代码所用的原始集合：
##   age, gender_f, resid_rural, edu_bin, income_level, smoke_yn,
##   alcohol_consumption, hyperten, diabetes, dyslipid, creatinine
##   不使用 residence / total_consumption / drink_yn 这一套替代列。
## ★ hyperten / diabetes / dyslipid 在主表中是 "No"/"Yes" 字符，归 CAT_COVS；
##   放进 NUM_COVS 会被 as.numeric 全变成 NA，导致统一域 N=0。
NUM_COVS <- c("age", "creatinine")
COVS     <- c("age", "gender_f", "resid_rural", "edu_bin", "income_level",
              "smoke_yn", "alcohol_consumption", "hyperten", "diabetes",
              "dyslipid", "creatinine")
CAT_COVS <- setdiff(COVS, NUM_COVS)
covs_formula <- paste(COVS, collapse = " + ")

## 三个 0.43（仅供跨意见一致性提示，不参与任何拟合）
NH_MEDIAN_PSI  <- 0.42946   # NHANES CTI-ABSI 暴露中位数，固定分割点
NH_RCS_REF     <- 0.43826   # NHANES (q01+q99)/2，HR=1 参照值
C8_YOUDEN_AC   <- 0.43359   # Comment 8 TRUE 轨全因冻结 Youden (0.43058–0.44621)
C8_YOUDEN_CVD  <- 0.43623   # Comment 8 TRUE 轨心血管冻结 Youden (0.42872–0.44780)

## ★★ 本版新增：与 NHANES Table_S_scale_audit.csv 的 Best_scale 完全同名同集合
LOG5 <- c("cti_absi", "cti_lap", "cti_vai", "cti_cvai", "cti_bfp")
scale_of <- function(e) if (e %in% LOG5) "log" else "raw"

## ===================== 1. 强制重读 + 类型恢复 =====================
raw <- read.csv(CSV_PATH, colClasses = "character",
                na.strings = c("NA", ""), check.names = FALSE,
                stringsAsFactors = FALSE)
id_keep <- intersect(c("id", "ID", "ID12", "householdID", "communityID", "COMM7"),
                     names(raw))
cnv <- setdiff(names(raw), id_keep)
## type.convert 无 na.strings 参数；NA 已由 read.csv 处理
raw[cnv] <- lapply(raw[cnv], function(z) type.convert(z, as.is = TRUE))

find_col <- function(cands) {
  h <- cands[cands %in% names(raw)]
  if (length(h)) return(h[1])
  h <- names(raw)[tolower(names(raw)) %in% tolower(cands)]
  if (length(h)) return(h[1])
  NA_character_
}

## ---- 时间轴 / 结局（禁用 fu_time / death_status / 119 月名义值）----
need_t <- c("time_years", "time_months", "event")
if (anyNA(match(need_t, names(raw))))
  stop("缺少重建时间轴列 time_years/time_months/event。\n",
       "请先按实际访谈年月重建；不要回退到 fu_time/death_status（119 月行政截尾已废弃）。")

## ---- 12 指标列：探测 → 按需重算 ----
MARK <- setNames(vapply(alias, find_col, character(1)), mk)
missing_mk <- mk[is.na(MARK)]
if (length(missing_mk) && isTRUE(REBUILD_IF_MISSING)) {
  cat("[重算] 以下 ", length(missing_mk), " 列未直接命中，按手稿公式重建：",
      paste(missing_mk, collapse = ", "), "\n")
  g <- function(x) {
    h <- find_col(x)
    if (is.na(h)) NA_character_ else h
  }
  c_crp    <- g(c("crp_mgl", "crp"))
  c_tg     <- g(c("tg_mgdl", "tg_mgdl"))
  c_glu    <- g(c("glu_mgdl", "glucose"))
  c_tgmmol <- g("triglycerides")
  c_hdl    <- g("hdl")
  c_wc     <- g("waist")
  c_bmi    <- g("bmi")
  c_ht     <- g("height")
  c_wt     <- g("weight")
  c_age    <- g("age")
  c_gf     <- g("gender_f")
  c_gen    <- g("gender")
  need_raw <- c(c_crp, c_tg, c_glu, c_tgmmol, c_hdl, c_wc, c_bmi,
                c_ht, c_wt, c_age, c_gf, c_gen)
  if (anyNA(need_raw))
    stop("重算所需原始列缺失：", paste(need_raw[is.na(need_raw)], collapse = ", "))
  
  num <- function(v) suppressWarnings(as.numeric(as.character(raw[[v]])))
  CRP <- num(c_crp); TG <- num(c_tg); GLU <- num(c_glu); TGm <- num(c_tgmmol)
  HDL <- num(c_hdl); WC <- num(c_wc); BMI <- num(c_bmi); WT <- num(c_wt)
  AGE <- num(c_age)
  HT  <- num(c_ht); if (identical(UNIT_HEIGHT, "cm")) HT <- HT / 100
  WCm <- WC;        if (identical(UNIT_WAIST, "cm")) WCm <- WC / 100
  s <- as.character(raw[[c_gf]])
  male <- as.integer(
    if (all(unique(na.omit(s)) %in% c("Male", "Female"))) s == "Male"
    else if (all(unique(na.omit(s)) %in% c("0", "1")))  s == "1"
    else as.character(raw[[c_gen]]) == "1")
  
  cti0  <- 0.412 * log(CRP) + log(TG * GLU) / 2
  whtr0 <- WC / (HT * 100)
  absi0 <- WCm / (BMI^(2/3) * HT^(1/2))
  rfm0  <- 64 - 20 * (HT * 100) / WC + 12 * (1 - male)
  bri0  <- 364.2 - 365.5 * sqrt(pmax(0, 1 - ((WCm / (2 * pi))^2) / ((0.5 * HT)^2)))
  lap0  <- ifelse(male == 1, (WC - 65) * TGm, (WC - 58) * TGm)
  vai0  <- ifelse(male == 1,
                  (WC / (39.68 + 1.88 * BMI)) * (TGm / 1.03) * (1.31 / HDL),
                  (WC / (36.58 + 1.89 * BMI)) * (TGm / 0.81) * (1.52 / HDL))
  bfp0  <- 1.20 * BMI + 0.23 * AGE - 10.8 * male - 5.4
  cvai0 <- ifelse(male == 1,
                  -267.93 + 0.68 * AGE + 0.03 * BMI + 4.00 * WC +
                    22.00 * log10(TGm) - 16.32 * HDL,
                  -187.32 + 1.71 * AGE + 4.23 * BMI + 1.12 * WC +
                    39.76 * log10(TGm) - 11.66 * HDL)
  wwi0  <- WC / sqrt(WT)
  
  rebuilt <- list(
    cti = cti0, cti_bmi = cti0 * BMI, cti_wc = cti0 * WC,
    cti_whtr = cti0 * whtr0, cti_absi = cti0 * absi0,
    cti_rfm = cti0 * rfm0, cti_bri = cti0 * bri0,
    cti_lap = cti0 * lap0, cti_vai = cti0 * vai0,
    cti_bfp = cti0 * bfp0, cti_cvai = cti0 * cvai0, cti_wwi = cti0 * wwi0)
  
  for (m0 in missing_mk) {
    nm <- paste0("_rebuilt_", m0)
    raw[[nm]] <- rebuilt[[m0]]
    MARK[m0]  <- nm
    cat(sprintf("  %-10s <- %-18s | median %.5f\n", m0, nm,
                median(rebuilt[[m0]], na.rm = TRUE)))
  }
  if (median(rebuilt$cti_absi, na.rm = TRUE) < 0.15 ||
      median(rebuilt$cti_absi, na.rm = TRUE) > 0.90)
    warning("★ 重算的 CTI-ABSI 中位数不在 0.15–0.90：极可能 waist/height 单位设错，",
            "请核对 UNIT_HEIGHT / UNIT_WAIST")
}
if (any(is.na(MARK)))
  stop("仍缺指标列：", paste(mk[is.na(MARK)], collapse = ", "))

## ===================== 2. 统一完整病例域（只建一次） =====================
d <- data.frame(
  surv_time = as.numeric(raw[["time_years"]]),      # 年
  t_months  = as.numeric(raw[["time_months"]]),
  event     = as.integer(raw[["event"]]),
  stringsAsFactors = FALSE)
for (m0 in mk)  d[[m0]] <- as.numeric(raw[[MARK[m0]]])
for (v in COVS) d[[v]] <- raw[[v]]
## 仅对真正的连续协变量做 as.numeric；字符型二分类协变量留在 CAT_COVS 转 factor
for (v in NUM_COVS) d[[v]] <- suppressWarnings(as.numeric(as.character(d[[v]])))
for (v in CAT_COVS) d[[v]] <- droplevels(as.factor(as.character(d[[v]])))

keep <- is.finite(d$surv_time) & d$surv_time > 0 &
  is.finite(d$t_months)  & d$t_months  > 0 & !is.na(d$event)
for (v in c(mk, COVS)) keep <- keep & !is.na(d[[v]])

## ★ 防呆：若仍被全量过滤，直接定位是哪一列全 NA
if (sum(keep) == 0L) {
  bad <- vapply(c("time_years", "time_months", "event", mk, COVS),
                function(v) sum(is.na(d[[v]])), integer(1))
  bad <- bad[bad == nrow(d)]
  stop("统一域被全部过滤；以下列全为 NA：",
       paste(names(bad), collapse = ", "),
       "\n  请检查 NUM_COVS / CAT_COVS 划分与 CSV 列类型。")
}
d <- droplevels(d[keep, ])

N_B <- nrow(d); D_B <- sum(d$event == 1); PY_B <- sum(d$surv_time)
cat(sprintf("\n[统一域] N=%d | 死亡=%d | 删失=%d | 人年=%.1f | 随访 %.0f–%.0f 月\n",
            N_B, D_B, N_B - D_B, PY_B, min(d$t_months), max(d$t_months)))
if (N_B != 5295L || D_B != 589L)
  warning("统一域不是 5295/589；请核对 CSV 与 Comment 8 的 B 版口径是否一致")
stopifnot(isTRUE(all.equal(12 * d$surv_time, d$t_months, tolerance = 1e-6)))
cat("[口径] 仅全因死亡；竞争死亡不适用。RCS/阈值为 unweighted、model-based、exploratory。\n")

## 跨意见一致性自检：冻结 Youden 在 CHARLS 原始 CTI-ABSI 的分位
pct_y <- 100 * mean(d$cti_absi <= C8_YOUDEN_AC, na.rm = TRUE)
cat(sprintf("[跨意见自检] CTI-ABSI median = %.5f | 冻结 Youden %.5f 落在 %.1f%% 分位（S5 记录 67.3%%）\n",
            median(d$cti_absi), C8_YOUDEN_AC, pct_y))
if (is.finite(pct_y) && abs(pct_y - 67.3) > 5)
  warning("★ 与 Comment 8 S5 的 67.3 分位不符：极可能用了标准化列或重算单位有误")

## ===================== 3. rms 工具 =====================
prep <- function(ee) {
  ## 统一域已定，不再按指标 complete.cases（保证两侧人年闭合）
  dx <- d
  for (v in CAT_COVS) {
    if (is.ordered(dx[[v]]))
      dx[[v]] <- factor(as.character(dx[[v]]), levels = levels(dx[[v]]), ordered = FALSE)
    else
      dx[[v]] <- as.factor(dx[[v]])
  }
  dx <- droplevels(dx)
  assign("ddx", rms::datadist(dx[, c("surv_time", "event", ee, COVS)]),
         envir = .GlobalEnv)
  options(datadist = "ddx")
  dx
}

get_knots <- function(f, v) {
  kn <- tryCatch(f$Design$parms[[v]], error = function(z) NULL)
  if (is.null(kn)) kn <- tryCatch(rms::specs(f)$knots, error = function(z) NULL)
  sort(unique(as.numeric(kn)))
}
q95  <- function(z) as.numeric(quantile(z, c(.025, .975), na.rm = TRUE, names = FALSE))
fmt4 <- function(v, lo, hi) sprintf("%.4f (%.4f to %.4f)", v, lo, hi)

## ---- A. 断点 = 暴露中位数（12/12）----
psi_vec <- setNames(vapply(mk, function(e) median(d[[e]]), numeric(1)), mk)
psi_chk <- data.frame(
  Index       = unname(lab[mk]),
  Exposure    = mk,
  Fixed_split = round(as.numeric(psi_vec), 5),
  Median_full = round(as.numeric(psi_vec), 5),
  Identical   = TRUE,
  N = N_B, Deaths = D_B)
OLD_PSI <- c(cti = 4.841, cti_bmi = 119.435, cti_wc = 431.554, cti_whtr = 2.752,
             cti_absi = 0.407, cti_rfm = 180.87, cti_bri = 22.9,
             cti_lap = 195.802, cti_vai = 10.206, cti_bfp = 166.54,
             cti_cvai = 537.813, cti_wwi = 55.477)
psi_chk$Old_inflection_point    <- as.numeric(OLD_PSI[mk])
psi_chk$Old_label_was_median    <- abs(psi_chk$Old_inflection_point - psi_vec) < 1e-3
write.csv(psi_chk, fp("Table_S_breakpoint_median_check_CHARLS.csv"), row.names = FALSE)
cat("\n===== A. 断点 = 中位数核对：12/12 =====\n"); print(psi_chk, row.names = FALSE)
stopifnot(all(psi_chk$Identical))

## ---- 分段 / 线性拟合工具 ----
fit_formula <- function(rhs)
  as.formula(paste0("Surv(surv_time, event) ~ ", rhs, " + ", covs_formula))

ci_of <- function(f, term) {
  cf <- suppressMessages(stats::confint.default(f))   # model-based Wald，未加权
  if (!term %in% rownames(cf)) return(c(NA_real_, NA_real_))
  c(exp(cf[term, 1]), exp(cf[term, 2]))
}

## ★ 返回结构改为 list(HR, lo, hi)：原脚本 z[[sg]]["ci"][1] 在 R 中取不到值，已修
mk_seg <- function(HR, ci) list(HR = unname(HR), lo = unname(ci[1]), hi = unname(ci[2]))

seg_fit <- function(dx, ee, psi, scale = "raw") {
  x <- dx[[ee]]; sdx <- sd(x)
  if (scale == "log")      { xx <- log(x + 1e-5); p <- log(psi + 1e-5) }
  else if (scale == "sd")  { xx <- x / sdx;       p <- psi / sdx }
  else                     { xx <- x;             p <- psi }
  dd <- dx
  dd$x_lin <- xx
  dd$x1 <- pmin(xx - p, 0)
  dd$x2 <- pmax(xx - p, 0)
  f_lin <- coxph(fit_formula("x_lin"),    data = dd)
  f_seg <- coxph(fit_formula("x1 + x2"), data = dd)
  list(
    linear = mk_seg(exp(unname(coef(f_lin)["x_lin"])), ci_of(f_lin, "x_lin")),
    below  = mk_seg(exp(unname(coef(f_seg)["x1"])),    ci_of(f_seg, "x1")),
    above  = mk_seg(exp(unname(coef(f_seg)["x2"])),    ci_of(f_seg, "x2")),
    ll_linear = as.numeric(logLik(f_lin)),
    ll_seg    = as.numeric(logLik(f_seg)))
}

## ---- B. 尺度审计：三套 HR 数值一个不重算，只改标注 ----
cat("\n===== B. 尺度审计 =====\n")
audit <- bind_rows(lapply(mk, function(e) {
  dx <- prep(e); x <- dx[[e]]; psi <- psi_vec[[e]]; sdx <- sd(x)
  r_raw <- seg_fit(dx, e, psi, "raw")
  r_log <- seg_fit(dx, e, psi, "log")
  r_sd  <- seg_fit(dx, e, psi, "sd")
  q90 <- as.numeric(quantile(x, .90)); q99 <- as.numeric(quantile(x, .99))
  data.frame(
    Index = lab[[e]], Exposure = e, Outcome = "all-cause mortality",
    Breakpoint = round(psi, 5), SD_raw = round(sdx, 5),
    Above_HR_per_1_raw_unit = round(r_raw$above$HR, 4),
    Above_HR_per_1_log_unit = round(r_log$above$HR, 4),
    Above_HR_per_1_SD       = round(r_sd$above$HR, 4),
    Per_0p01_raw_unit = round(r_raw$above$HR^0.01, 4),
    Per_0p01_log_unit = round(r_log$above$HR^0.01, 4),
    Per_0p1_SD        = round(r_sd$above$HR^0.1, 4),
    Breakpoint_to_P90 = round(r_raw$above$HR^(q90 - psi), 4),
    Breakpoint_to_P99 = round(r_raw$above$HR^(q99 - psi), 4),
    stringsAsFactors = FALSE)
}))

## ★★ 本版改动 1/3：标注与 NHANES 对齐
audit$Best_scale <- vapply(audit$Exposure, scale_of, character(1))
audit$Display_scale <- ifelse(
  audit$Best_scale == "log",
  "log(x + 1e-5), prespecified (primary segmented display)",
  "original scale, prespecified (primary segmented display)")
audit$Interpretation <-
  "Both cohorts now use the same segmented specification: seven indices on the original scale and five right-skewed indices on log(x + 1e-5), applied to the same unwinsorised exposure columns. Breakpoints, bounded profile-likelihood grids, spline reference values and the frozen-rule cut-offs remain on the original scale. Raw-, log- and per-SD fits are shown side by side; the per-1-raw-unit hazard ratios are retained only for scale transparency and are not clinically interpretable contrasts. The Exposure column keeps the lowercase identifier for file-naming continuity; fitted values come from the corresponding untransformed, unwinsorised columns."

write.csv(audit, fp("Table_S_scale_audit_CHARLS.csv"), row.names = FALSE)
print(audit[, c("Index", "Breakpoint", "Best_scale",
                "Above_HR_per_1_raw_unit", "Above_HR_per_1_log_unit",
                "Per_0p01_log_unit", "Above_HR_per_1_SD")], row.names = FALSE)

## ---- C1. 36 条分段斜率（★ 主展示尺度与 NHANES 统一）----
## ★★ 本版改动 2/3：scale_of(e)
slopes <- bind_rows(lapply(mk, function(e) {
  dx <- prep(e); psi <- psi_vec[[e]]; sc <- scale_of(e)
  z  <- seg_fit(dx, e, psi, sc)                 ## 原为 seg_fit(dx, e, psi, "raw")
  bind_rows(lapply(c("linear", "below", "above"), function(sg) data.frame(
    Index       = lab[[e]],
    Exposure    = e,
    Outcome     = "all-cause mortality",
    Breakpoint  = round(psi, 5),               ## ★ 仍报告原始尺度断点
    Segment     = sg,
    Model_scale = sc,                          ## ★ 与 NHANES 同名：raw / log
    HR          = round(z[[sg]]$HR, 4),
    CI_low      = round(z[[sg]]$lo, 4),        ## 原列名 Cl_low（字母 l）已统一为 CI_low
    CI_high     = round(z[[sg]]$hi, 4),
    stringsAsFactors = FALSE)))
}))
write.csv(slopes, fp("Table_S_segmented_slopes_CHARLS.csv"), row.names = FALSE)

## ---- C2. 每条斜率 × 8 增量 = 288 行（★ 增量名/单位与 NHANES C 节逐字对齐）----
## ★★ 本版改动 3/3
increments <- bind_rows(lapply(seq_len(nrow(slopes)), function(i) {
  r   <- slopes[i, ]
  e   <- as.character(r$Exposure)
  sc  <- as.character(r$Model_scale)
  dx  <- prep(e); x <- dx[[e]]; psi <- psi_vec[[e]]
  q90 <- as.numeric(quantile(x, .90)); q99 <- as.numeric(quantile(x, .99))
  
  if (sc == "log") {
    xl  <- log(x + 1e-5); sl <- sd(xl)
    inc <- c(1, 0.01, 0.05, 0.1 * sl, 0.5 * sl, sl,
             log(q90 / psi), log(q99 / psi))
    labi <- c("Per 1 log unit", "Per 0.01 log unit", "Per 0.05 log unit",
              "Per 0.1 SD of log(x)", "Per 0.5 SD of log(x)", "Per 1 SD of log(x)",
              "Breakpoint to P90 (log units)", "Breakpoint to P99 (log units)")
    ut <- "log units"
  } else {
    sdx <- sd(x)
    inc <- c(1, 0.01, 0.05, 0.1 * sdx, 0.5 * sdx, sdx, q90 - psi, q99 - psi)
    labi <- c("Per 1 raw unit", "Per 0.01 raw unit", "Per 0.05 raw unit",
              "Per 0.1 SD", "Per 0.5 SD", "Per 1 SD",
              "Breakpoint to P90 (raw units)", "Breakpoint to P99 (raw units)")
    ut <- "raw units"
  }
  
  data.frame(
    r[, c("Index", "Exposure", "Outcome", "Breakpoint", "Segment", "Model_scale")],
    Slope_HR      = r$HR,          ## 保留原始斜率，便于追溯
    Slope_CI_low  = r$CI_low,
    Slope_CI_high = r$CI_high,
    Increment = labi,
    Units     = round(inc, 5),
    Unit_type = ut,
    ## ★ 与 NHANES Table_S_segmented_increments_ALL.csv 同名的换算列
    HR      = round(as.numeric(r$HR     ^ inc), 4),
    CI_low  = round(as.numeric(r$CI_low ^ inc), 4),
    CI_high = round(as.numeric(r$CI_high^ inc), 4),
    Contrast_meaningful = !(r$Segment %in% c("linear", "below") & labi %in% labi[7:8]),
    stringsAsFactors = FALSE)
}))
write.csv(increments, fp("Table_S_segmented_increments_ALL_CHARLS.csv"), row.names = FALSE)

cat("\nCTI-ABSI 上段增量（统一尺度后，与 NHANES 1.0257 对照）：\n")
print(filter(increments, Exposure == "cti_absi" & Segment == "above")[,
                                                                      c("Increment", "Units", "HR", "CI_low", "CI_high")], row.names = FALSE)

## ★ 交叉校验：重跑的 per 1 log unit 必须落回已有审计表（零重算的那三套 HR）
chk <- slopes %>% filter(Exposure == "cti_absi", Segment == "above") %>% pull(HR)
aud <- audit$Above_HR_per_1_log_unit[audit$Exposure == "cti_absi"]
stopifnot(abs(chk - aud) < 0.01)
cat(sprintf("[统一校验] CTI-ABSI 上段 per 1 log unit = %.4f（审计表 %.4f）\n", chk, aud))

## ---- C3. 断点两侧 N / 死亡 / 人年（★ 人年 = sum(time_years)，绝不 /12）----
sides <- bind_rows(lapply(mk, function(e) {
  dx <- prep(e); x <- dx[[e]]; ev <- dx$event; psi <- psi_vec[[e]]
  lo <- x < psi; hi <- x >= psi
  data.frame(
    Index = lab[[e]], Exposure = e, Outcome = "all-cause mortality",
    Breakpoint = round(psi, 5),
    Side = c("below", "at/above"),
    N = c(sum(lo), sum(hi)),
    Deaths = c(sum(ev[lo] == 1), sum(ev[hi] == 1)),
    Person_years = round(c(sum(dx$surv_time[lo]), sum(dx$surv_time[hi])), 1),
    stringsAsFactors = FALSE)
}))
write.csv(sides, fp("Table_S_breakpoint_sides_ALL_CHARLS.csv"), row.names = FALSE)
stopifnot(all(sides$N[sides$Side == "below"] + sides$N[sides$Side == "at/above"] == N_B))

## ---- C4. 搜索边界（q10–q90 / SD / Min / Max）----
bounds <- bind_rows(lapply(mk, function(e) {
  dx <- prep(e); x <- dx[[e]]
  data.frame(
    Index = lab[[e]], Exposure = e,
    Original_split_fixed_at_median = round(psi_vec[[e]], 5),
    Added_search_lower_q10 = round(as.numeric(quantile(x, .10)), 5),
    Added_search_upper_q90 = round(as.numeric(quantile(x, .90)), 5),
    SD = round(sd(x), 5),
    Min = round(min(x), 5), Max = round(max(x), 5),
    Plot_low_q01 = round(as.numeric(quantile(x, .01)), 5),
    Plot_high_q99 = round(as.numeric(quantile(x, .99)), 5),
    stringsAsFactors = FALSE)
}))
write.csv(bounds, fp("Table_S_search_bounds_ALL_CHARLS.csv"), row.names = FALSE)

## ---- D. 有界网格 profile likelihood（CTI-ABSI，61 点 q10–q90，原始尺度）----
psi_ci_one <- function(n_grid = 61) {
  e0 <- "cti_absi"; o <- "event"
  dd <- prep(e0); x <- dd[[e0]]
  f0 <- coxph(fit_formula(e0), data = dd)
  ll0 <- as.numeric(logLik(f0))
  grid <- seq(as.numeric(quantile(x, .10)), as.numeric(quantile(x, .90)),
              length.out = n_grid)
  ll <- vapply(grid, function(p) {
    d2 <- dd
    d2$x1 <- pmin(x - p, 0); d2$x2 <- pmax(x - p, 0)
    f <- tryCatch(coxph(fit_formula("x1 + x2"), data = d2), error = function(z) NULL)
    if (is.null(f)) NA_real_ else as.numeric(logLik(f))
  }, numeric(1))
  ok <- is.finite(ll); grid <- grid[ok]; ll <- ll[ok]
  hat <- grid[which.max(ll)]
  inside <- grid[ll >= max(ll) - qchisq(.95, 1) / 2]
  covers_all <- (min(inside) <= min(grid) + 1e-8) &&
    (max(inside) >= max(grid) - 1e-8)
  data.frame(
    Exposure = e0, Outcome = "all-cause mortality",
    Search_lower = round(min(grid), 5), Search_upper = round(max(grid), 5),
    Grid_points = length(grid), Profile_max = round(hat, 5),
    Max_at_lower_bound = abs(hat - min(grid)) < 1e-8,
    Interval_low = round(min(inside), 5), Interval_high = round(max(inside), 5),
    Interval_covers_full_grid = covers_all,
    Breakpoint_identifiable = !covers_all,
    LRT_vs_linear = round(2 * (max(ll) - ll0), 2),
    Scale_note = "Grid and breakpoint are on the original exposure scale.",
    stringsAsFactors = FALSE)
}
ci_final <- psi_ci_one()
write.csv(ci_final, fp("Table_S_breakpoint_CI_FINAL_CHARLS.csv"), row.names = FALSE)
cat("\n===== D. 断点敏感性 =====\n"); print(ci_final, row.names = FALSE)

## ---- D2. 断点搜索 bootstrap（B=300；原始尺度网格重搜 + log 尺度分段斜率）----
## ★ 终版修复（3 处硬伤之一）：
##   (1) 候选断点仍在原始尺度 q10-q90；分段拟合改用 log(x + 1e-5)，
##       与主展示 5 log + 7 raw 同尺度，不再产出 raw 尺度的极端 HR
##   (2) 每侧 >=50 人 / >=10 死亡、|log HR| > 10 的分离保护
##   (3) B_valid 与全部分位数取自同一个最终 bt；stopifnot 禁止空表落盘
##   (4) Scale_note 与表注统一为「重选分割点的不确定性摘要，非主效应估计」
if (isTRUE(RUN_PSI_BOOT)) {
  
  ## 自包含进度器（不依赖脚本前面是否定义过 pb_*）
  c9_pb_new <- function(total, label, every = 5L) {
    e <- new.env()
    e$total <- as.integer(total); e$i <- 0L; e$n_ok <- 0L
    e$every <- max(1L, as.integer(every)); e$t0 <- Sys.time()
    cat(sprintf("\n[%s] %s | 0/%d | 起始 %s\n",
                format(Sys.time(), "%H:%M:%S"), label, e$total,
                format(e$t0, "%H:%M:%S")))
    flush.console(); e
  }
  c9_pb_tick <- function(pb) {
    pb$i <- pb$i + 1L
    el  <- as.numeric(difftime(Sys.time(), pb$t0, units = "secs"))
    eta <- if (pb$i > 0L) el / pb$i * (pb$total - pb$i) else NA_real_
    eta_txt <- if (is.finite(eta)) sprintf("%6.1fs", eta) else "     -- "
    show <- pb$i == 1L || pb$i %% pb$every == 0L || pb$i == pb$total
    if (show) {
      cat(sprintf("\r  [%3d/%3d] 有效 %3d | 已用 %6.1fs | %5.2fs/轮 | ETA %s   ",
                  pb$i, pb$total, pb$n_ok, el, el / pb$i, eta_txt))
      flush.console()
    }
    if (pb$i == pb$total) cat("\n")
    invisible(NULL)
  }
  if (!exists("q95", mode = "function"))
    q95 <- function(z) as.numeric(quantile(z, c(.025, .975),
                                           na.rm = TRUE, names = FALSE))
  
  set.seed(SEED_PSI)
  e0 <- "cti_absi"
  cat("\n===== D2. 断点搜索 bootstrap =====\n")
  cat(sprintf("[D2] B=%d x 61 网格点 ≈ %d 次 Cox 拟合 + %d 次终拟合 | seed=%d\n",
              B_PSI, B_PSI * 61L, B_PSI, SEED_PSI))
  cat("     全脚本最慢的一段；进度条每 5 轮刷新一次，请勿强制中断。\n")
  flush.console()
  
  form_seg <- as.formula(paste0(
    "Surv(surv_time, event) ~ x1 + x2 + ", covs_formula))
  pb <- c9_pb_new(B_PSI, "D2 bootstrap",
                  every = if (B_PSI <= 50L) 1L else 5L)
  
  ## 参照斜率取自主展示 log 尺度（尺度审计表动态读取，不写死）
  log_hr_fixed <- log(audit$Above_HR_per_1_log_unit[audit$Exposure == e0])
  upper_bound  <- as.numeric(quantile(d[[e0]], .90))
  
  one_boot <- function() {
    on.exit(c9_pb_tick(pb), add = TRUE)
    idx <- sample.int(N_B, N_B, replace = TRUE)
    db  <- d[idx, , drop = FALSE]
    x   <- db[[e0]]; z <- log(x + 1e-5); ev <- db$event
    grid <- seq(as.numeric(quantile(x, .10)),
                as.numeric(quantile(x, .90)), length.out = 61)
    ll <- vapply(grid, function(p) {
      ## 边界分离保护：候选切点两侧人数与死亡数下限
      n_lo <- sum(x < p);  n_hi <- sum(x >= p)
      d_lo <- sum(ev[x < p] == 1); d_hi <- sum(ev[x >= p] == 1)
      if (n_lo < 50 || n_hi < 50 || d_lo < 10 || d_hi < 10) return(NA_real_)
      pz <- log(p + 1e-5)
      d2 <- db
      d2$x1 <- pmin(z - pz, 0); d2$x2 <- pmax(z - pz, 0)
      f <- tryCatch(coxph(form_seg, data = d2), error = function(z) NULL)
      if (is.null(f)) NA_real_ else as.numeric(logLik(f))
    }, numeric(1))
    ok <- is.finite(ll)
    if (!any(ok)) return(NULL)
    g <- grid[ok]; l <- ll[ok]
    p <- g[which.max(l)]
    pz <- log(p + 1e-5)
    d2 <- db
    d2$x1 <- pmin(z - pz, 0); d2$x2 <- pmax(z - pz, 0)
    f <- tryCatch(coxph(form_seg, data = d2), error = function(z) NULL)
    if (is.null(f)) return(NULL)
    b <- unname(coef(f)["x2"])
    if (!is.finite(b) || abs(b) > 10) return(NULL)
    pb$n_ok <- pb$n_ok + 1L
    data.frame(Psi_reselected = p, Log_HR_reselected = b,
               Above_HR_reselected = exp(b), stringsAsFactors = FALSE)
  }
  
  rec <- replicate(B_PSI, one_boot(), simplify = FALSE)
  ## ★ 同一个 bt：B_valid、上界占比与全部分位数一律由此取
  bt  <- bind_rows(rec[!vapply(rec, is.null, logical(1))])
  stopifnot(nrow(bt) > 0L)
  q_b <- q95(bt$Log_HR_reselected)     # 未取整分位数，避免 exp() 舍入差
  
  sum_boot <- data.frame(
    Exposure = e0, Outcome = "all-cause mortality",
    B_total = B_PSI, B_valid = nrow(bt),
    Search_upper_q90 = round(upper_bound, 5),
    Pct_reselected_at_upper_bound = round(
      100 * mean(abs(bt$Psi_reselected - upper_bound) < 1e-8), 1),
    Log_HR_fixed_psi = round(log_hr_fixed, 4),
    Log_HR_reselected_q025 = round(q_b[1], 4),
    Log_HR_reselected_q975 = round(q_b[2], 4),
    Above_HR_reselected_q025 = round(exp(q_b[1]), 4),
    Above_HR_reselected_q975 = round(exp(q_b[2]), 4),
    Scale_note = "Bootstrap re-search used a q10-q90 grid on the original exposure scale; candidate splits were evaluated with log(x + 1e-5) segmented models. Log-scale slope summaries quantify uncertainty from data-driven split re-selection; they are not primary effect estimates.",
    stringsAsFactors = FALSE)
  write.csv(sum_boot, fp("Table_S_breakpoint_bootstrap_CHARLS.csv"),
            row.names = FALSE)
  print(sum_boot, row.names = FALSE)
  cat(sprintf("[D2] 完成 | 总耗时 %.1f 秒 | 有效 %d/%d\n",
              as.numeric(difftime(Sys.time(), pb$t0, units = "secs")),
              nrow(bt), B_PSI))
}

## ---- E. 1-df log-hinge LRT（产生替代旧 P=0.081 的新 P，本来就是 log-hinge）----
cat("\n===== E. 1-df log-hinge LRT =====\n")
e0 <- "cti_absi"; dx <- prep(e0)
dx$xlog <- log(dx[[e0]] + 1e-5)
psl <- log(psi_vec[[e0]] + 1e-5)
dx$u_h <- pmax(dx$xlog - psl, 0)
dx$I_s <- as.numeric(dx$xlog > psl)
mk_f <- function(rhs) coxph(as.formula(paste0(
  "Surv(surv_time, event) ~ ", rhs, " + ", covs_formula)), data = dx)
f0 <- mk_f("xlog"); f1 <- mk_f("xlog + u_h"); f2 <- mk_f("xlog + u_h + I_s")
L1 <- 2 * (as.numeric(logLik(f1)) - as.numeric(logLik(f0)))
L2 <- 2 * (as.numeric(logLik(f2)) - as.numeric(logLik(f0)))
hinge <- data.frame(
  Exposure = e0, Outcome = "all-cause mortality",
  Fixed_split = round(psi_vec[[e0]], 5),
  Model_scale = "log(x + 1e-5), 1-df log-hinge (no step term)",
  LRT_1df_log_hinge = round(L1, 2), P_1df = round(pchisq(L1, 1, lower.tail = FALSE), 4),
  LRT_2df_hinge_plus_step = round(L2, 2),
  P_2df = round(pchisq(L2, 2, lower.tail = FALSE), 4),
  ## ★ CHARLS 无心血管结局；旧稿心血管侧 P 值不写入提交件
  Old_P_source = "0.081 came from the five-index log sensitivity table under the superseded follow-up definition; the 12-index main table gave 0.2419. Both are superseded.",
  stringsAsFactors = FALSE)
write.csv(hinge, fp("Table_S_hinge_LRT_CHARLS.csv"), row.names = FALSE)
print(hinge[, c("LRT_1df_log_hinge", "P_1df",
                "LRT_2df_hinge_plus_step", "P_2df")], row.names = FALSE)

## ---- F. RCS 规格：12 指标 × k=3/4/5 = 36 行（原始尺度，ref=(q01+q99)/2）----
knot_q <- list("3" = c(.10, .50, .90),
               "4" = c(.05, .35, .65, .95),
               "5" = c(.05, .275, .50, .725, .95))
rcs_specs <- bind_rows(lapply(mk, function(e) {
  dx <- prep(e); x <- dx[[e]]
  q01 <- as.numeric(quantile(x, .01)); q99 <- as.numeric(quantile(x, .99))
  bind_rows(lapply(names(knot_q), function(k) data.frame(
    Index = lab[[e]], Exposure = e, N = nrow(dx),
    Knot_count = as.integer(k),
    Knot_locations = paste(round(as.numeric(quantile(x, knot_q[[k]])), 5),
                           collapse = ", "),
    Reference_value = round((q01 + q99) / 2, 5),
    Plot_range = paste0(round(q01, 5), " - ", round(q99, 5)),
    Model_scale = "original scale (all 12 spline models)",
    Tail_handling = "plotting only truncated to q01-q99; fitting used full sample",
    stringsAsFactors = FALSE)))
}))
write.csv(rcs_specs, fp("Table_S_RCS_specs_CHARLS.csv"), row.names = FALSE)
cat(sprintf("\n===== F. RCS 规格表：%d 行 =====\n", nrow(rcs_specs)))

## ---- G. AIC / P_nonlinear（k=3 主，k=4/5 敏感性；CTI-ABSI k=5 非线性项留空）----
aic_tab <- bind_rows(lapply(mk, function(e) {
  dx <- prep(e)
  bind_rows(lapply(3:5, function(k) {
    f <- tryCatch(cph(as.formula(paste0(
      "Surv(surv_time, event) ~ rcs(", e, ",", k, ") + ", covs_formula)),
      data = dx, x = TRUE, y = TRUE), error = function(z) NULL)
    if (is.null(f) || !inherits(f, "cph"))
      return(data.frame(Index = lab[[e]], Exposure = e, Knot_count = k,
                        AIC = NA_real_, P_nonlinear = NA_real_,
                        Note = "Nonlinear term not estimable",
                        stringsAsFactors = FALSE))
    a  <- tryCatch(stats::anova(f), error = function(z) NULL)
    ii <- if (!is.null(a)) grep("nonlinear", rownames(a), ignore.case = TRUE) else integer(0)
    pnl <- if (length(ii)) as.numeric(a[ii[1], "P"]) else NA_real_
    pov <- if (!is.null(a)) as.numeric(a[1, "P"]) else NA_real_
    data.frame(Index = lab[[e]], Exposure = e, Knot_count = as.integer(k),
               Knot_locations = paste(round(get_knots(f, e), 5), collapse = ", "),
               AIC = round(AIC(f), 1),
               P_overall = round(pov, 4), P_nonlinear = round(pnl, 4),
               P_lt_0_05 = if (is.finite(pnl)) pnl < 0.05 else NA,
               Primary_k3 = (k == 3),
               Note = if (k == 3) "Primary (prespecified 3 knots)"
               else "Sensitivity fit",
               stringsAsFactors = FALSE)
  }))
}))
write.csv(aic_tab, fp("Table_S_RCS_AIC_nonlinearity_CHARLS.csv"), row.names = FALSE)
cat(sprintf("===== G. AIC/P_nonlinear：%d 行 | P_nonlinear < 0.05 共 %d 行 =====\n",
            nrow(aic_tab), sum(aic_tab$P_nonlinear < 0.05, na.rm = TRUE)))

## ---- H. 截尾比例敏感性（0% 主，其余敏感性，固定 k=3）----
fit_trim <- function(pct) {
  e0 <- "cti_absi"; base <- prep(e0); x <- base[[e0]]
  trim <- pct / 100
  lo <- as.numeric(quantile(x, trim)); hi <- as.numeric(quantile(x, 1 - trim))
  dt <- droplevels(base[x >= lo & x <= hi, ]); xt <- dt[[e0]]
  assign("dd_trim", rms::datadist(dt[, c("surv_time", "event", e0, COVS)]),
         envir = .GlobalEnv)
  options(datadist = "dd_trim")
  f <- tryCatch(cph(as.formula(paste0(
    "Surv(surv_time, event) ~ rcs(", e0, ",3) + ", covs_formula)),
    data = dt, x = TRUE, y = TRUE), error = function(z) NULL)
  if (is.null(f) || !inherits(f, "cph")) return(NULL)
  a  <- tryCatch(stats::anova(f), error = function(z) NULL)
  ii <- if (!is.null(a)) grep("nonlinear", rownames(a), ignore.case = TRUE) else integer(0)
  pnl <- if (length(ii)) as.numeric(a[ii[1], "P"]) else NA_real_
  q01 <- as.numeric(quantile(xt, .01)); q99 <- as.numeric(quantile(xt, .99))
  ev <- dt$event
  data.frame(
    Exposure = e0, Outcome = "all-cause mortality",
    Trim_per_side_pct = pct, N_full = nrow(base),
    N_excluded = nrow(base) - nrow(dt), N_kept = nrow(dt),
    Lower_bound = round(lo, 5), Upper_bound = round(hi, 5),
    Knots_k3_locations = paste(round(get_knots(f, e0), 5), collapse = ", "),
    Reference_value = round((q01 + q99) / 2, 5),
    Plot_range_q01_q99 = paste0(round(q01, 5), " - ", round(q99, 5)),
    AIC = round(AIC(f), 1), P_nonlinear = round(pnl, 4),
    P_lt_0_05 = if (is.finite(pnl)) pnl < 0.05 else NA,
    Fixed_split_from_full = round(psi_vec[[e0]], 5),
    Median_after_trim = round(median(xt), 5),
    N_below_fixed_split = sum(xt <  psi_vec[[e0]]),
    N_at_or_above_split = sum(xt >= psi_vec[[e0]]),
    Deaths_below = sum(ev[xt <  psi_vec[[e0]]] == 1),
    Deaths_at_or_above = sum(ev[xt >= psi_vec[[e0]]] == 1),
    Used_in_original_display = (pct == 1.5),
    Primary_untrimmed = (pct == 0),
    stringsAsFactors = FALSE)
}
res <- bind_rows(lapply(TRIMS_PCT, fit_trim))
write.csv(res, fp("Table_S_trim_fraction_sensitivity_CHARLS.csv"), row.names = FALSE)
cat("\n===== H. 截尾比例敏感性 =====\n")
print(res[, c("Trim_per_side_pct", "N_kept", "N_excluded", "AIC",
              "P_nonlinear", "Primary_untrimmed")], row.names = FALSE)

## ---- 12 张主图（0% 未截尾、带 CI 带、标固定中位数断点）----
for (e in mk) {
  dx <- prep(e); x <- dx[[e]]
  f <- tryCatch(cph(as.formula(paste0(
    "Surv(surv_time, event) ~ rcs(", e, ",3) + ", covs_formula)),
    data = dx, x = TRUE, y = TRUE), error = function(z) NULL)
  if (is.null(f)) { warning("RCS 拟合失败：", e); next }
  
  q01 <- as.numeric(quantile(x, .01)); q99 <- as.numeric(quantile(x, .99))
  xs  <- seq(q01, q99, length.out = 200)
  nd  <- data.frame(xs); names(nd)[1] <- e
  for (v in NUM_COVS) nd[[v]] <- mean(dx[[v]], na.rm = TRUE)
  for (v in CAT_COVS) nd[[v]] <- factor(levels(dx[[v]])[1], levels = levels(dx[[v]]))
  pr  <- predict(f, newdata = nd, type = "lp", se.fit = TRUE)
  lp  <- as.numeric(pr$linear.predictors); se <- as.numeric(pr$se.fit)
  ref <- (q01 + q99) / 2
  i0  <- which.min(abs(xs - ref))
  lc  <- lp - lp[i0]
  pd  <- data.frame(Exposure = xs, HR = exp(lc),
                    Lower = exp(lc - 1.96 * se), Upper = exp(lc + 1.96 * se))
  pd  <- pd[is.finite(rowSums(pd[, 2:4])), ]
  
  a   <- tryCatch(stats::anova(f), error = function(z) NULL)
  ii  <- if (!is.null(a)) grep("nonlinear", rownames(a), ignore.case = TRUE) else integer(0)
  pov <- if (!is.null(a)) as.numeric(a[1, "P"]) else NA_real_
  pnl <- if (length(ii)) as.numeric(a[ii[1], "P"]) else NA_real_
  p1 <- if (is.na(pov)) "" else if (pov < .001) "P for overall < 0.001" else sprintf("P for overall = %.3f", pov)
  p2 <- if (is.na(pnl)) "" else if (pnl < .001) "P for nonlinear < 0.001" else sprintf("P for nonlinear = %.3f", pnl)
  
  hb <- hist(x, breaks = 40, plot = FALSE)
  mx <- max(pd$Upper, na.rm = TRUE)
  hd <- data.frame(Exposure = hb$mids,
                   Count = hb$counts / max(hb$counts) * mx * 0.25)
  
  p <- ggplot() +
    geom_col(data = hd, aes(x = Exposure, y = Count),
             fill = "grey85", alpha = .7, width = diff(hb$breaks)[1]) +
    geom_ribbon(data = pd, aes(x = Exposure, ymin = Lower, ymax = Upper),
                fill = "#1f77b4", alpha = .25) +
    geom_line(data = pd, aes(x = Exposure, y = HR),
              color = "#d62728", linewidth = 1.2) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black") +
    geom_vline(xintercept = psi_vec[[e]], linetype = "dotted",
               color = "#2ca02c", linewidth = .8) +
    annotate("text", x = q01, y = mx * .88, label = p1, hjust = 0,
             size = 3.5, fontface = "bold") +
    annotate("text", x = q01, y = mx * .82, label = p2, hjust = 0,
             size = 3.5, fontface = "bold") +
    annotate("text", x = ref, y = mx * .685,
             label = paste0("Reference: ", round(ref, 5)), hjust = 0,
             size = 3, color = "#2ca02c", fontface = "italic") +
    labs(title = paste("Association between", lab[[e]], "and all-cause mortality"),
         x = lab[[e]], y = "Hazard Ratio (95% CI)") +
    coord_cartesian(ylim = c(0, mx * 1.05)) +
    theme_classic() +
    theme(axis.title = element_text(face = "bold"),
          plot.title = element_text(hjust = .5, face = "bold"))
  
  stem <- fp(paste0("CHARLS_RCS_", e))
  if (EXPORT_PNG)
    ggsave(paste0(stem, ".png"), p, width = FIG_W, height = FIG_H, dpi = 300)
  if (EXPORT_PDF)
    ggsave(paste0(stem, ".pdf"), p, width = FIG_W, height = FIG_H)
  ## ★ 新增：TIFF 与 PNG/PDF 共用同一个 ggplot 对象 p 与同一图幅，
  ##   仅切换图形设备；600 dpi + LZW 无损压缩，文件名与另外两种格式同 stem。
  if (isTRUE(EXPORT_TIFF)) {
    grDevices::tiff(paste0(stem, ".tiff"), width = FIG_W, height = FIG_H,
                    units = "in", res = TIFF_DPI,
                    compression = TIFF_COMPRESSION)
    tryCatch(print(p), finally = grDevices::dev.off())
  }
  fmts <- paste(c(if (EXPORT_PNG) "png", if (EXPORT_PDF) "pdf",
                  if (EXPORT_TIFF) "tiff"), collapse = "/")
  cat(sprintf("  ↳ CHARLS_RCS_%s | ref %.5f | P_nonlinear %s | 格式 %s\n",
              e, ref, if (is.na(pnl)) "NA" else sprintf("%.4f", pnl), fmts))
}

## ===================== 表注 / 图注 / 自检 txt =====================
writeLines(c(
  "CHARLS Comment 9 - table footnotes (unified-scale, final)",
  "",
  "Both cohorts now use the same segmented specification: seven indices on the",
  "original scale and five right-skewed indices (CTI-ABSI, CTI-LAP, CTI-VAI,",
  "CTI-CVAI, CTI-BFP) on log(x + 1e-5), applied to the corresponding",
  "untransformed CTI_* columns; no additional 1st/99th-percentile winsorisation",
  "was applied in this analysis. Breakpoints, bounded profile-likelihood grids,",
  "spline reference values and the frozen-rule cut-off (0.43359) are reported on",
  "the original scale; the log transform is applied to that same column, not to a",
  "winsorised or standardised copy. The Exposure column keeps the lowercase",
  "identifier for file-naming continuity only.",
  "",
  "Raw-, log- and per-SD fits are shown side by side in the scale-audit table.",
  "The per-1-raw-unit hazard ratios are retained there only for scale transparency",
  "and are not clinically interpretable contrasts. The per-SD and",
  "breakpoint-to-percentile columns in that audit table are raw-scale reference",
  "contrasts; the primary, presentation-matched contrasts are those in the",
  "increments table (log units for the five right-skewed indices, raw units for",
  "the other seven). Because log(x + 1e-5) is nonlinear, the two sets are not",
  "numerically identical; interpretation should follow the increments table.",
  "For indices whose per-unit hazard ratio is close to unity, a confidence limit",
  "may coincide with the point estimate after rescaling; this is a rounding",
  "artefact, not a missing or one-sided interval. Contrast_meaningful = FALSE",
  "marks contrasts outside the exposure range covered by that segment; these",
  "rows are retained for completeness and are not used for interpretation.",
  "",
  "Three knots were prespecified for the primary spline; four- and five-knot fits",
  "are sensitivity analyses. In NHANES, knot numbers 3-5 were compared by AIC",
  "during development and three knots were retained (32068.2 / 32068.9 / 32068.8).",
  "P values printed as 0 in the AIC table are Wald-test underflow and are shown",
  "as < 0.001 on the figures; they are unrelated to the bootstrap-based minimum",
  "reportable P discussed in the response to Comment 8. Fitting was unweighted",
  "with model-based Wald intervals, exploratory, and not adjusted for the 12",
  "indices or the eight contrasts. Segmented hazard ratios are not compared",
  "formally across cohorts, because covariate sets, follow-up definitions and",
  "weighting differ.",
  "",
  "The fixed split is the median reported to five decimals; splitting used that",
  "value on the original scale. The bounded profile-likelihood grid used q10-q90",
  "on the original scale and did not identify a localisable breakpoint. In the",
  "trim-fraction table, Primary_untrimmed = TRUE marks the current primary",
  "display; Used_in_original_display = TRUE marks the 1.5% two-sided trim used",
  "in an earlier, superseded figure, which was chosen after seeing the results",
  "and was not prespecified. The bootstrap re-search used the same original-scale",
  "grid and reports log-scale slope summaries; these quantify uncertainty from",
  "re-selecting the split and are not primary effect estimates.",
  "",
  "The four single-index tables (breakpoint CI, breakpoint bootstrap, hinge",
  "likelihood-ratio test and trim-fraction sensitivity) are restricted to",
  "CTI-ABSI, the index for which a threshold was originally claimed; all other",
  "tables cover all 12 indices, and the NHANES tables have the same structure.",
  "Column names in the increments table match the NHANES table (HR / CI_low /",
  "CI_high for rescaled contrasts; Slope_HR / Slope_CI_low / Slope_CI_high",
  "retain the unscaled segment slopes)."
), fp("CHARLS_Comment9_table_footnote.txt"))

writeLines(c(
  "CHARLS Comment 9 - figure legend (unified-scale, final)",
  "",
  "Restricted cubic spline curves for all-cause mortality in CHARLS, one figure",
  "per index. All spline models were fitted on the original exposure scale using",
  "three prespecified knots; the four- and five-knot fits are reported as",
  "sensitivity analyses in the companion table. Curves were truncated for display",
  "to the 1st-99th percentile, whereas fitting used the full sample. The hazard",
  "ratio is set to 1 at the midpoint of that display range, which is the reference",
  "value reported in the specifications table; the green dotted vertical line",
  "marks the fixed median split used in the segmented analysis. These two values",
  "are different quantities. Shaded bands are model-based 95% confidence",
  "intervals; the dashed horizontal line denotes HR = 1. No model-derived",
  "threshold or inflection point is claimed. These are unweighted, exploratory,",
  "model-based estimates and are labelled separately from the design-weighted",
  "analyses reported for Comment 8. Only all-cause mortality was available in",
  "CHARLS.",
  "",
  "The five right-skewed indices are presented on log(x + 1e-5) in the segmented",
  "tables to match NHANES; spline curves, breakpoints and reference values remain",
  "on the original scale so that all reported quantities stay on one readable",
  "axis. P values shown as < 0.001 reflect Wald-test underflow and are unrelated",
  "to the bootstrap-based minimum reportable P discussed in the response to",
  "Comment 8."
), fp("CHARLS_Comment9_figure_legend.txt"))

writeLines(c(
  "CHARLS Comment 9 — self-check",
  "",
  sprintf("Unified domain: N = %d | deaths = %d | person-years = %.1f", N_B, D_B, PY_B),
  sprintf("Breakpoint = median: %d/%d", sum(psi_chk$Identical), nrow(psi_chk)),
  sprintf("Segmented display: log %d / raw %d (must be 5 / 7)",
          sum(slopes$Model_scale == "log") / 3,
          sum(slopes$Model_scale == "raw") / 3),
  sprintf("Slopes table: %d rows | Increments table: %d rows",
          nrow(slopes), nrow(increments)),
  sprintf("CTI-ABSI upper segment per 1 log unit: %.4f (audit %.4f)", chk, aud),
  sprintf("RCS specs: %d rows | AIC table: %d rows | trim table: %d rows",
          nrow(rcs_specs), nrow(aic_tab), nrow(res)),
  sprintf("P_nonlinear < 0.05 in AIC table: %d rows (must be 0)",
          sum(aic_tab$P_nonlinear < 0.05, na.rm = TRUE)),
  sprintf("Breakpoint identifiable: %s (must be FALSE)",
          ci_final$Breakpoint_identifiable[1]),
  sprintf("1-df log-hinge: LRT %.2f / P %.4f | 2-df: %.2f / %.4f",
          hinge$LRT_1df_log_hinge, hinge$P_1df,
          hinge$LRT_2df_hinge_plus_step, hinge$P_2df),
  sprintf("Frozen Youden 0.43359 percentile: %.1f%% (S5: 67.3%%)", pct_y),
  "",
  "Superseded / never write back: winsorize(1%,99%), segmented()-estimated",
  "inflection points, P = 0.081 / 0.2419, fu_time / death_status /",
  "119-month administrative censoring, 'reversible endothelial injury vs",
  "irreversible vascular damage', and any claim of a localisable threshold.",
  "",
  "Single-index tables (CTI-ABSI only): breakpoint CI, breakpoint bootstrap,",
  "hinge LRT, trim fraction. All other tables cover all 12 indices.",
  if (exists("sum_boot")) sprintf(
    "Breakpoint bootstrap: B_valid %d/%d | log-scale slope %.4f to %.4f",
    sum_boot$B_valid, B_PSI, sum_boot$Log_HR_reselected_q025,
    sum_boot$Log_HR_reselected_q975)
), fp("CHARLS_Comment9_selfcheck.txt"))

## ===================== 统一自检打印 =====================
cat("\n===== 自检 =====\n")
cat(sprintf("① 断点 = 中位数：%d/%d\n", sum(psi_chk$Identical), nrow(psi_chk)))
cat(sprintf("② 分段主展示：log %d / raw %d（应 5 / 7）\n",
            sum(slopes$Model_scale == "log") / 3,
            sum(slopes$Model_scale == "raw") / 3))
cat(sprintf("③ 两侧人年闭合：%.1f + %.1f = %.1f；死亡 %d + %d = %d\n",
            sides$Person_years[1], sides$Person_years[2],
            sum(sides$Person_years[1:2]),
            sides$Deaths[1], sides$Deaths[2], sum(sides$Deaths[1:2])))
cat(sprintf("④ 断点可识别：%s（应 FALSE）\n", ci_final$Breakpoint_identifiable[1]))
cat(sprintf("⑤ AIC 表 P_nonlinear < 0.05：%d 行（应 0）\n",
            sum(aic_tab$P_nonlinear < 0.05, na.rm = TRUE)))
cat(sprintf("⑥ 1-df log-hinge P = %.4f（替代旧 0.081）\n", hinge$P_1df))
cat("\n✅ 统一尺度版完成：8 份 Table S + 12 张主图（PNG/PDF/TIFF 各一套） + 3 份 txt 已写入 ",
    SECTION_OUT, "\n", sep = "")
cat("   两队列统一 5 log + 7 raw；D2 为 log 尺度且 B_valid 同源；NHANES 十份表、576 行增量、12.706 / 17.587 一字不动。\n")
