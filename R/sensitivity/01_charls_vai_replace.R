# ============================================================================
# 01_charls_vai_replace.R
# Role:    Sensitivity / heterogeneity
# Content: CHARLS VAI>=2 alternative case definition
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


###############################################################################
# CHARLS 替换定义敏感性分析 · frozen sensitivity environment
#
# 输入：主环境导出的 CHARLS_main_cohort_for_VAI_sensitivity.rds
#       + CHARLS_sensitivity_manifest.rds
# 仅 VAI>=2 + >=1 CMRF；不含 HSI；不重拟合 TyG-WC；仅全因死亡
# 不重算 fu_time / death_status；不用 x11...x20 波次 ID 交集
###############################################################################

options(survey.lonely.psu = "adjust", stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(dplyr)
  library(survey)
  library(survival)
})
library(writexl)
###############################################################################
# 0'. 敏感性分析环境：定位导出包（替换早期版本脚本的第 0 节）
###############################################################################

options(survey.lonely.psu = "adjust", stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(dplyr)
  library(survey)
  library(survival)
})
library(writexl)

## ★ 若你已经知道主环境导出目录的绝对路径，直接填这里（用 /，不要用 \）
##   填了就跳过自动搜索；不知道就留 NULL
MANUAL_EXP <- NULL
## 例：MANUAL_EXP <- file.path(CHARLS_SENS_DIR, "export")

COHORT_FILE <- "CHARLS_main_cohort_for_VAI_sensitivity.rds"
MANIFEST_FILE <- "CHARLS_sensitivity_manifest.rds"

## ---- 自动搜索 -------------------------------------------------------------
find_cohort <- function() {
  if (!is.null(MANUAL_EXP)) {
    p <- file.path(MANUAL_EXP, COHORT_FILE)
    return(if (file.exists(p)) normalizePath(p, mustWork = TRUE) else character(0))
  }
  roots <- unique(c(
    getwd(),
    file.path(getwd(), "CHARLS_VAI_sensitivity_export"),
    dirname(getwd()),
    path.expand("~"),
    file.path(path.expand("~"), "Desktop"),
    file.path(path.expand("~"), "Documents"),
    file.path(path.expand("~"), "Downloads"),
    # local drive roots intentionally omitted; set MANUAL_EXP or CTI_DATA_DIR
  ))
  roots <- roots[dir.exists(roots)]
  hits <- character(0)
  for (r in roots) {
    h <- list.files(r, pattern = "^CHARLS_main_cohort_for_VAI_sensitivity\\.rds$",
                    recursive = TRUE, full.names = TRUE, include.dirs = FALSE)
    hits <- c(hits, h)
    if (length(hits) >= 1 && r %in% c(getwd(), file.path(getwd(),"CHARLS_VAI_sensitivity_export"))) break
  }
  if (!length(hits)) return(character(0))
  unique(normalizePath(hits, mustWork = TRUE))
}

## ---- 校验一对文件是不是「final v3 导出包」---------------------------------
validate_pair <- function(cohort_path) {
  man_path <- file.path(dirname(cohort_path), MANIFEST_FILE)
  if (!file.exists(man_path)) return(NULL)
  m <- tryCatch(readRDS(man_path), error = function(e) NULL)
  z <- tryCatch(readRDS(cohort_path), error = function(e) NULL)
  if (is.null(m) || is.null(z) || !is.data.frame(z) || !is.list(m)) return(NULL)
  a <- m$main_audit
  ok <- is.data.frame(a) &&
    identical(as.integer(a$N[1]), 5295L) &&
    identical(as.integer(a$Deaths[1]), 589L) &&
    abs(a$PersonYears[1] - 46028.8) < 1 &&
    nrow(z) == 5295L &&
    isTRUE(all.equal(nrow(z), m$n_row_full))
  if (!ok) return(NULL)
  list(cohort = cohort_path, manifest = man_path, MAIN = z, man = m)
}

hits <- find_cohort()
cat("[定位] 候选 rds 数:", length(hits), "\n")
if (length(hits)) {
  info <- data.frame(path = hits, mtime = file.mtime(hits), stringsAsFactors = FALSE)
  info <- info[order(-as.numeric(info$mtime)), ]
  print(info[, c("path","mtime")], row.names = FALSE)
}
if (!length(hits))
  stop("★ 没找到导出包。\n",
       "  (1) 回主环境跑：cat(normalizePath(file.path(getwd(),'CHARLS_VAI_sensitivity_export'))) 拿绝对路径填 MANUAL_EXP；\n",
       "  (2) 或把 4 个导出文件复制到本环境 getwd() 下；\n",
       "  (3) 或在有图形界面的 R 里跑：cohort_path <- file.choose() 选中 rds，然后 EXP <- dirname(cohort_path)。")

chosen <- NULL
for (p in info$path) {
  v <- validate_pair(p)
  if (!is.null(v)) { chosen <- v; break }
}
if (is.null(chosen))
  stop("★ 找到了 rds，但 manifest 锚点不是 5295/589/46028.8 —— 很可能是早期版本 5453/610 的earlier export。\n",
       "  请回主环境重跑 v3 续跑补丁，确认 [硬闸门] ✓ 后再导出。")

EXP  <- dirname(chosen$cohort)
MAIN <- chosen$MAIN
man  <- chosen$man
f_exp <- function(nm) file.path(EXP, nm)
OUT  <- file.path(getwd(), "CHARLS_VAI_sensitivity")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
f_out <- function(nm) file.path(OUT, nm)

cat("\n[定位] 采用目录:", EXP, "\n")
cat("[读入] schema =", man$schema, "| N =", nrow(MAIN), "\n")
cat("[主表锚点]\n"); print(man$main_audit, row.names = FALSE)
stopifnot(nrow(MAIN) == man$n_row_full,
          man$main_audit$N == 5295L,
          man$main_audit$Deaths == 589L,
          abs(man$main_audit$PersonYears - 46028.8) < 1)
cat("[锚点] 5295 / 589 / 46028.8 核对通过 ✓\n")
cat("[定位] 目录文件:", paste(list.files(EXP), collapse = " | "), "\n\n")

## ★ 接下来：粘贴早期版本脚本从「## ===== 1. 配置区 =====」开始到结尾
##   （不要再贴旧的 0 节，否则 EXP 会被cross-reference placeholder覆盖）

## ===========================================================================
## 1. 配置区：全部由 manifest 填充（列名已标准化，无需手改）
## ===========================================================================

TIME_COL  <- man$time_col        # "time"
EVENT_COL <- man$event_col       # "event"
WCOL      <- man$weight_col      # "weight"
PSU       <- man$psu_col         # "psu"
STRA      <- man$strata_col      # "strata"
TIME_UNIT <- man$time_unit       # "year"

CRP_COL <- "crp";   TG_COL <- "tg";   GLU_COL <- "glu"
BMI_COL <- "bmi";   WAIST_COL <- "waist"; HEIGHT_COL <- "height"
HDL_COL <- "hdl";   AGE_COL  <- "age"
SEX_COL <- man$sex_col                    # "sex"，1=Male / 0=Female
SEX_MALE_VALUE   <- man$sex_male
SEX_FEMALE_VALUE <- man$sex_female
HEIGHT_UNIT      <- man$height_unit       # "m"
LIPID_UNIT       <- man$lipid_unit        # "mgdl"

MASLD_VAI_COL <- man$masld_vai_col        # "masld_vai" → 直接 filter
VAI_EXIST_COL <- man$vai_col              # "vai_cont"  → CTI_VAI 直接继承
COV2 <- man$cov2_std                      # "age + sex_cat"
COV3 <- man$cov3_std                      # 11 变量，不含 BMI
COV3_TERMS <- man$cov3_terms

REWINSOR <- !isTRUE(man$winsorized)       # 主环境已缩尾 → FALSE
EXPECTED_MAIN <- list(N = man$main_audit$N,
                      Deaths = man$main_audit$Deaths,
                      PersonYears = man$main_audit$PersonYears)
SENS_LABEL <- "CHARLS VAI>=2 + >=1 CMRF (definition sensitivity)"

## ★ 暴露来源开关
##   "recompute" = 按主分析同一模板公式在子样本内重算 12 指标（默认）
##   "inherit"   = 若你在主环境补导了 12 个 cti_* 列，优先继承、只重算 _sd/_Q
EXPOSURE_SOURCE <- "recompute"

EXP12 <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR",
           "CTI_ABSI","CTI_RFM","CTI_BRI","CTI_LAP",
           "CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")

stopifnot(TIME_UNIT %in% c("year","month"),
          EXPOSURE_SOURCE %in% c("recompute","inherit"),
          isFALSE(man$bmi_in_cov3), man$n_cov3 == 11L,
          all(c(TIME_COL, EVENT_COL, WCOL, PSU, STRA, SEX_COL,
                CRP_COL, TG_COL, GLU_COL, BMI_COL, WAIST_COL,
                HEIGHT_COL, HDL_COL, AGE_COL,
                MASLD_VAI_COL, VAI_EXIST_COL) %in% names(MAIN)),
          all(COV3_TERMS %in% names(MAIN)))
cat("[配置] cov3 =", COV3, "\n")
cat("[配置] TIME_UNIT =", TIME_UNIT, "| HEIGHT_UNIT =", HEIGHT_UNIT,
    "| LIPID_UNIT =", LIPID_UNIT, "| REWINSOR =", REWINSOR,
    "| EXPOSURE_SOURCE =", EXPOSURE_SOURCE, "\n")

## ===========================================================================
## 2. 辅助函数（全部独立 if + {}，无跨行 else，抗 console 分段粘贴）
## ===========================================================================

to_num <- function(x) {
  if (inherits(x, "haven_labelled")) return(as.numeric(x))
  if (is.factor(x)) return(suppressWarnings(as.numeric(as.character(x))))
  suppressWarnings(as.numeric(x))
}
bt <- function(x) {
  if (grepl("[^A-Za-z0-9._]", x)) paste0("`", gsub("`", "", x), "`") else x
}
winsorize <- function(x, probs = c(0.01, 0.99)) {
  x <- to_num(x)
  q <- quantile(x, probs, na.rm = TRUE, names = FALSE)
  x[x < q[1]] <- q[1]
  x[x > q[2]] <- q[2]
  x
}
make_is_male <- function(x, male_value, female_value) {
  v <- suppressWarnings(as.numeric(x))
  o <- rep(NA, length(v))
  o[v == male_value]   <- TRUE
  o[v == female_value] <- FALSE
  o
}
py_fun <- function(t) {
  if (TIME_UNIT == "month") return(sum(t, na.rm = TRUE) / 12)
  sum(t, na.rm = TRUE)
}

## ★ 沿用主分析/影像脚本同一套公式模板；不改成标准 BRI 定义，避免与主分析不一致
compute_cti12 <- function(df, is_male) {
  crp <- to_num(df[[CRP_COL]])
  tg  <- to_num(df[[TG_COL]])
  glu <- to_num(df[[GLU_COL]])
  bmi <- to_num(df[[BMI_COL]])
  w   <- to_num(df[[WAIST_COL]])
  h   <- to_num(df[[HEIGHT_COL]])
  hdl <- to_num(df[[HDL_COL]])
  age <- to_num(df[[AGE_COL]])
  vai <- to_num(df[[VAI_EXIST_COL]])

  height_cm <- rep(NA_real_, length(h))
  if (HEIGHT_UNIT == "m")  height_cm <- h * 100
  if (HEIGHT_UNIT == "cm") height_cm <- h
  height_m <- height_cm / 100

  if (any(!is.finite(height_cm)) || any(height_cm <= 0, na.rm = TRUE))
    stop("height 存在非有限值或 <=0，请核对 HEIGHT_UNIT / height 列")
  if (any(c(crp, tg, glu, hdl, bmi, w) <= 0, na.rm = TRUE))
    stop("CRP / TG / GLU / HDL / BMI / waist 存在 <=0，log 无法计算")

  out <- df
  out$CTI      <- 0.412 * log(crp) + log(tg * glu) / 2
  out$CTI_BMI  <- out$CTI * bmi
  out$CTI_WC   <- out$CTI * w
  out$CTI_WHtR <- out$CTI * (w / height_cm)

  wwi          <- w / sqrt(bmi)
  out$CTI_WWI  <- out$CTI * wwi
  out$WWI      <- wwi

  absi         <- (w / 100) / (bmi^(2/3) * sqrt(height_m))
  out$CTI_ABSI <- out$CTI * absi
  out$ABSI     <- absi

  rfm          <- ifelse(is_male, 64 - 20 * (height_cm / w),
                         76 - 20 * (height_cm / w))
  out$CTI_RFM  <- out$CTI * rfm
  out$RFM      <- rfm

  bri          <- 364.2 - 365.5 * sqrt((w / 100)^2 / height_m + 1)
  out$CTI_BRI  <- out$CTI * bri
  out$BRI      <- bri

  lap          <- ifelse(is_male, (w - 102) * (tg / 2.28),
                         (w - 65)  * (tg / 2.28))
  out$CTI_LAP  <- out$CTI * lap
  out$LAP      <- lap

  out$CTI_VAI  <- out$CTI * vai       # ★ 继承主环境预计算 vai，不重算

  bfp          <- ifelse(is_male, 1.20*bmi + 0.23*age - 16.2,
                         1.20*bmi + 0.23*age - 5.4)
  out$CTI_BFP  <- out$CTI * bfp
  out$BFP      <- bfp

  cvai         <- ifelse(is_male,
                         -267.93 + 4.46*w + 4.63*bmi + 0.78*age,
                         -187.32 + 1.67*w + 2.42*bmi + 1.12*age)
  out$CTI_CVAI <- out$CTI * cvai
  out$CVAI     <- cvai
  out
}

## ===========================================================================
## 3. 重建因子参照组 + CTI 跨环境核对
## ===========================================================================

for (v in names(man$factor_levels)) {
  if (v %in% names(MAIN)) MAIN[[v]] <- factor(MAIN[[v]], levels = man$factor_levels[[v]])
}

if (!is.na(man$cti_check_col) && man$cti_check_col %in% names(MAIN)) {
  chk <- 0.412 * log(MAIN[[CRP_COL]]) +
    log(MAIN[[TG_COL]] * MAIN[[GLU_COL]]) / 2
  dmax <- max(abs(chk - MAIN[[man$cti_check_col]]), na.rm = TRUE)
  cat(sprintf("[CTI核对] 主环境 vs 本环境重算 max|diff| = %.3g（应 <1e-10）\n", dmax))
  if (!is.finite(dmax) || dmax > 1e-8)
    warning("CTI 跨环境不一致：请检查缩尾状态或单位，先别往下跑")
}

cat(sprintf("[第二条件] cond2_all_one = %s | 主环境 VAI 敏感性域 N = %d\n",
            isTRUE(man$cond2_all_one), man$n_masld_vai))

## ===========================================================================
## 4. 派生 VAI 子样本（time / event / 权重 / PSU / strata 全部继承）
## ===========================================================================

d <- MAIN %>% filter(.data[[MASLD_VAI_COL]] == 1)
stopifnot(nrow(d) > 0, nrow(d) < nrow(MAIN))
cat(sprintf("[派生] VAI 替换定义子样本 N=%d（主域 %d 的严格子集）\n",
            nrow(d), nrow(MAIN)))

if (isTRUE(REWINSOR)) {
  for (v in c(CRP_COL, TG_COL, GLU_COL, BMI_COL, WAIST_COL, HEIGHT_COL))
    d[[v]] <- winsorize(d[[v]])
  cat("[缩尾] 已在子样本内做 1%/99% 缩尾\n")
} else {
  cat("[缩尾] REWINSOR=FALSE：继承主环境已缩尾列，不做二次缩尾\n")
}

is_male <- make_is_male(d[[SEX_COL]], SEX_MALE_VALUE, SEX_FEMALE_VALUE)
if (anyNA(is_male)) stop("sex 存在无法识别取值，请核对 manifest 的 sex_male / sex_female")
if (anyNA(d[[VAI_EXIST_COL]])) stop("VAI 子样本内 vai_cont 仍有 NA，请回主环境检查")
cat(sprintf("[性别] 1=Male %d | 0=Female %d\n",
            sum(is_male == TRUE), sum(is_male == FALSE)))

## ===========================================================================
## 5. 12 个指标 + 在子样本内重算 _sd / _Q
## ===========================================================================

if (EXPOSURE_SOURCE == "recompute") {
  d <- compute_cti12(d, is_male)
  cat("[暴露] 按主分析同一模板公式重算 12 指标（CTI_VAI 继承 vai_cont）\n")
}
if (EXPOSURE_SOURCE == "inherit") {
  miss12 <- setdiff(EXP12, names(d))
  if (length(miss12))
    stop("EXPOSURE_SOURCE='inherit' 但导出包缺 12 指标列：",
         paste(miss12, collapse = ", "),
         "；请先在主环境跑文末『补导 12 列』补丁，或改回 'recompute'")
  cat("[暴露] 继承主环境 12 指标连续值，仅重算 _sd / _Q\n")
}

if (any(!is.finite(d$CTI))) stop("CTI 出现非有限值")
if (anyNA(d[EXP12])) warning("12 指标中有 NA：建模域会相应减少，请在口径审计里核对 N")

for (e in EXP12) {
  x <- to_num(d[[e]])
  mu <- mean(x, na.rm = TRUE)
  s  <- sd(x, na.rm = TRUE)
  if (!is.finite(s) || s <= 0) stop(e, " 在 VAI 子样本内 SD 无效")
  d[[paste0(e, "_sd")]] <- (x - mu) / s

  q <- quantile(x, c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE)
  qv <- cut(x, breaks = c(-Inf, q, Inf),
            labels = c("Q1","Q2","Q3","Q4"), include.lowest = TRUE)
  d[[paste0(e, "_Q")]]     <- qv
  d[[paste0(e, "_Q_num")]] <- as.numeric(qv)
}
cat(sprintf("[尺度] 12 指标 _sd / _Q 已在 n=%d 子样本内重算\n", nrow(d)))

## ===========================================================================
## 6. 建模域：仅剔除模型所需列的缺失
## ===========================================================================

model_cols <- unique(c(TIME_COL, EVENT_COL, WCOL, PSU, STRA,
                       COV3_TERMS, paste0(EXP12, "_sd"), paste0(EXP12, "_Q_num")))
model_cols <- intersect(model_cols, names(d))
keep <- complete.cases(d[, model_cols, drop = FALSE]) &
  !is.na(d[[WCOL]]) & d[[WCOL]] > 0 &
  !is.na(d[[TIME_COL]]) & d[[TIME_COL]] > 0
n_before <- nrow(d)
d <- d[keep, , drop = FALSE]
stopifnot(nrow(d) > 0)
cat(sprintf("[建模域] %d → %d（剔除 %d 行模型变量缺失）\n",
            n_before, nrow(d), n_before - nrow(d)))
options(survey.lonely.psu = "adjust", stringsAsFactors = FALSE)
stopifnot(identical(getOption("survey.lonely.psu"), "adjust"))
cat("[option] survey.lonely.psu =", getOption("survey.lonely.psu"), "✓\n")
## ===========================================================================
## 7. survey design + SE 列探查
## ===========================================================================

des <- svydesign(
  id      = as.formula(paste0("~", PSU)),
  strata  = as.formula(paste0("~", STRA)),
  weights = as.formula(paste0("~", WCOL)),
  data    = d,
  nest    = TRUE
)
cat(sprintf("[design] N=%d | 权重和=%.0f | PSU=%d | strata=%d | 权重=%s\n",
            nrow(d), sum(weights(des, "sampling")),
            length(unique(d[[PSU]])), length(unique(d[[STRA]])), WCOL))

fit_cox <- function(f, tag = "") {
  tryCatch(
    withCallingHandlers(
      survey::svycoxph(f, design = des),
      warning = function(w) { cat("[WARN]", tag, "|", conditionMessage(w), "\n"); invokeRestart("muffleWarning") }),
    error   = function(e) { cat("\n[FAILED]", tag, "|", conditionMessage(e), "\n"); NULL })
}
## 先探一个模型，打印 summary 的真实列名 → robust SE 提取有据可查
probe_f <- as.formula(paste("Surv(", bt(TIME_COL), ", ", bt(EVENT_COL),
                            ") ~ ", bt(paste0(EXP12[1], "_sd"))))
probe_m <- fit_cox(probe_f)
if (!is.null(probe_m)) {
  cat("[SE探查] colnames(summary(svycoxph)$coefficients):",
      paste(colnames(summary(probe_m)$coefficients), collapse = " | "), "\n")
} else {
  warning("探查模型失败：请检查 Surv(time,event) 与权重/PSU/strata")
}

## robust SE 提取：优先 'robust' 列；否则用 summary.svycoxph 的 design-based se 列
## ★ 绝不调用 confint()（那是 model-based）
pick_se_col <- function(cf) {
  cn <- colnames(cf)
  h <- grep("robust", cn, ignore.case = TRUE, value = TRUE)
  if (length(h)) return(h[1])
  h <- grep("se\\(coef\\)|^se$|std\\.? ?error", cn, ignore.case = TRUE, value = TRUE)
  if (length(h)) return(h[1])
  NA_character_
}
extract_robust <- function(fit, row = 1) {
  bad <- c(HR = NA_real_, CI_low = NA_real_, CI_high = NA_real_, P = NA_real_)
  if (is.null(fit)) return(bad)
  cf <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
  if (is.null(cf) || nrow(cf) == 0) return(bad)
  sc <- pick_se_col(cf)
  if (is.na(sc)) { warning("未找到 design-based SE 列，返回 NA"); return(bad) }

  bcol <- intersect(c("coef", "Estimate"), colnames(cf))[1]
  if (is.na(bcol)) return(bad)
  b  <- suppressWarnings(as.numeric(cf[row, bcol]))
  se <- suppressWarnings(as.numeric(cf[row, sc]))
  pcol <- intersect(c("p.value", "Pr(>|z|)", "Pr(>|t|)"), colnames(cf))[1]
  p <- if (!is.na(pcol)) suppressWarnings(as.numeric(cf[row, pcol])) else NA_real_
  if (!is.finite(p) && is.finite(b) && is.finite(se) && se > 0)
    p <- 2 * pnorm(-abs(b / se))
  if (!all(is.finite(c(b, se))) || se <= 0) return(bad)
  c(HR = exp(b), CI_low = exp(b - 1.96*se), CI_high = exp(b + 1.96*se), P = p)
}
fmt_hr <- function(r) {
  if (!is.finite(r["HR"]) || !is.finite(r["CI_low"]) || !is.finite(r["CI_high"])) return("-")
  p <- r["P"]
  ps <- if (!is.finite(p)) "" else if (p < 0.001) "<0.001" else sprintf("%.3f", p)
  sprintf("%.3f (%.3f-%.3f), %s", r["HR"], r["CI_low"], r["CI_high"], ps)
}
fmt_p <- function(p) {
  if (!is.finite(p)) return("-")
  if (p < 0.001) "<0.001" else sprintf("%.3f", p)
}

## ===========================================================================
## 8. 口径审计（基于建模域；三列应全 TRUE）
## ===========================================================================

sens_audit <- data.frame(
  Label            = SENS_LABEL,
  N                = nrow(d),
  Deaths           = sum(d[[EVENT_COL]] == 1, na.rm = TRUE),
  PersonYears      = round(py_fun(d[[TIME_COL]]), 1),
  Time_min         = round(min(d[[TIME_COL]], na.rm = TRUE), 2),
  Time_max         = round(max(d[[TIME_COL]], na.rm = TRUE), 2),
  Time_unit        = TIME_UNIT,
  Time_col         = TIME_COL,
  Event_col        = EVENT_COL,
  Weight_col       = WCOL,
  PSU_col          = PSU,
  Strata_col       = STRA,
  Deaths_le_main   = sum(d[[EVENT_COL]] == 1, na.rm = TRUE) <= EXPECTED_MAIN$Deaths,
  PY_le_main       = round(py_fun(d[[TIME_COL]]), 1) <= EXPECTED_MAIN$PersonYears,
  Time_within_main = min(d[[TIME_COL]], na.rm = TRUE) >= man$main_audit$Time_min - 1e-6 &&
    max(d[[TIME_COL]], na.rm = TRUE) <= man$main_audit$Time_max + 1e-6,
  stringsAsFactors = FALSE
)
audit <- rbind(man$main_audit[, c("Label","N","Deaths","PersonYears",
                                  "Time_min","Time_max","Time_unit")] %>%
                 mutate(Time_col = man$time_src, Event_col = man$event_src,
                        Weight_col = man$weight_src, PSU_col = "COMM7",
                        Strata_col = "STRATA", Deaths_le_main = TRUE,
                        PY_le_main = TRUE, Time_within_main = TRUE),
               sens_audit[, names(sens_audit)])
write.csv(audit, f_out("sens_CHARLS_VAI_audit.csv"), row.names = FALSE)
cat("\n[口径审计]\n")
print(audit[, c("Label","N","Deaths","PersonYears","Time_min","Time_max",
                "Deaths_le_main","PY_le_main","Time_within_main")], row.names = FALSE)
stopifnot(sens_audit$Deaths_le_main, sens_audit$PY_le_main, sens_audit$Time_within_main)

## ===========================================================================
## 9. Cox：per 1-SD（12×3=36 行） + 四分位 / P for trend（12×6=72 行）
## ===========================================================================

surv_lhs <- paste0("Surv(", bt(TIME_COL), ", ", bt(EVENT_COL), ")")

per_list <- list()
for (exp in EXP12) {
  e_sd <- bt(paste0(exp, "_sd"))
  forms <- list(
    Model1 = as.formula(paste(surv_lhs, "~", e_sd)),
    Model2 = as.formula(paste(surv_lhs, "~", e_sd, "+", COV2)),
    Model3 = as.formula(paste(surv_lhs, "~", e_sd, "+", COV3))
  )
  mods <- lapply(forms, fit_cox)
  for (mn in names(mods)) {
    r <- extract_robust(mods[[mn]], row = 1)
    per_list[[length(per_list) + 1]] <- data.frame(
      Sensitivity = SENS_LABEL, Exposure = exp, Outcome = "AllCause",
      Model = mn, Analysis = "per 1-SD",
      HR = round(r["HR"], 3), CI_low = round(r["CI_low"], 3),
      CI_high = round(r["CI_high"], 3), P = signif(r["P"], 3),
      HR_CI_P = fmt_hr(r),
      stringsAsFactors = FALSE, row.names = NULL)
  }
}
per_df <- do.call(rbind, per_list)
write.csv(per_df, f_out("sens_CHARLS_VAI_Cox_per1SD.csv"), row.names = FALSE)
cat(sprintf("\n[per 1-SD] %d 行（应 36）| 有效 HR %d\n",
            nrow(per_df), sum(is.finite(per_df$HR))))

quart_list <- list()
for (exp in EXP12) {
  q_var   <- bt(paste0(exp, "_Q"))
  num_var <- bt(paste0(exp, "_Q_num"))
  forms_q <- list(
    Model1 = as.formula(paste(surv_lhs, "~ factor(", q_var, ")")),
    Model2 = as.formula(paste(surv_lhs, "~ factor(", q_var, ") +", COV2)),
    Model3 = as.formula(paste(surv_lhs, "~ factor(", q_var, ") +", COV3))
  )
  mods_q <- lapply(forms_q, fit_cox)

  q1 <- data.frame(Exposure = exp, Variable = "Q1",
                   Model1 = "1.00 (Reference)", Model2 = "1.00 (Reference)",
                   Model3 = "1.00 (Reference)", stringsAsFactors = FALSE)

  qrows <- lapply(c("Q2","Q3","Q4"), function(q) {
    row <- data.frame(Exposure = exp, Variable = q, stringsAsFactors = FALSE)
    for (mn in names(mods_q)) {
      m <- mods_q[[mn]]
      if (is.null(m)) { row[[mn]] <- "-"; next }
      cf <- tryCatch(summary(m)$coefficients, error = function(e) NULL)
      if (is.null(cf) || nrow(cf) == 0) { row[[mn]] <- "-"; next }
      ridx <- grep(q, rownames(cf), fixed = TRUE)
      if (!length(ridx)) { row[[mn]] <- "-"; next }
      row[[mn]] <- fmt_hr(extract_robust(m, row = ridx[1]))
    }
    row
  })

  forms_t <- list(
    Model1 = as.formula(paste(surv_lhs, "~", num_var)),
    Model2 = as.formula(paste(surv_lhs, "~", num_var, "+", COV2)),
    Model3 = as.formula(paste(surv_lhs, "~", num_var, "+", COV3))
  )
  mods_t <- lapply(forms_t, fit_cox)
  tr <- data.frame(Exposure = exp, Variable = "P for trend", stringsAsFactors = FALSE)
  for (mn in names(mods_t))
    tr[[mn]] <- fmt_p(extract_robust(mods_t[[mn]], row = 1)["P"])

  quart_list[[length(quart_list) + 1]] <- rbind(q1, do.call(rbind, qrows), tr)
}
quart_df <- do.call(rbind, quart_list)
write.csv(quart_df, f_out("sens_CHARLS_VAI_Cox_quartiles.csv"), row.names = FALSE)
cat(sprintf("[四分位] %d 行（应 72）\n", nrow(quart_df)))

## ===========================================================================
## 10. 定义说明 + 中英表注 + 汇总 xlsx
## ===========================================================================

definition <- data.frame(
  Item = c("Sensitivity definition", "Definitions NOT used",
           "Primary CHARLS definition", "Analytic source",
           "Time / event source", "Legacy no-loss-to-follow-up filter",
           "Second MASLD condition", "VAI scale", "Outcome",
           "Exposure scaling", "Model", "Standard error", "Interpretation"),
  Value = c(
    "VAI >=2 AND >=1 CMRF; VAI-only replacement, no HSI",
    "No HSI-based CHARLS sensitivity analysis was performed",
    "TyG-WC remains the primary CHARLS definition; not re-fitted here",
    paste0("dat: ", man$main_audit$N, " participants / ",
           man$main_audit$Deaths, " deaths / ",
           man$main_audit$PersonYears, " person-years"),
    paste0("Inherited: ", man$time_src, " / ", man$event_src,
           "; fu_time and death_status were NOT recomputed"),
    "Removed; x11/x13/x15/x18/x20 wave-ID intersection is not used",
    paste0("All ", man$main_audit$N,
           " primary-cohort participants already met >=1 CMRF; ",
           "sensitivity N=", man$n_masld_vai, " is therefore determined by VAI>=2 alone"),
    paste0("Precomputed 'vai' column inherited from primary dataset ",
           "(", man$vai_src, "); source lipids in ", man$lipid_unit,
           "; absolute scale is a cohort-internal ranking rule, ",
           "not the original mmol/L-based Amato threshold"),
    "All-cause mortality only; CHARLS has no CVD-specific mortality outcome",
    paste0("12 CTI-derived indices ", EXPOSURE_SOURCE,
           "; _sd and quartiles derived within the VAI-defined subgroup (n=",
           nrow(d), " modelling domain)"),
    paste0("svycoxph with ", man$weight_src, " / COMM7 / STRATA; ",
           "Model 3 = ", man$n_cov3, " covariates without BMI"),
    "design-based robust SE from summary(svycoxph)$coefficients; no confint() model-based CI",
    "NOT independent confirmation of hepatic steatosis; definition-sensitivity check on population selection only"),
  stringsAsFactors = FALSE
)
write.csv(definition, f_out("sens_CHARLS_VAI_definition.csv"), row.names = FALSE)

note_txt <- c(
  "EN",
  paste0("supplementary table (see docs/METHODS_MAP.md). Definition-sensitivity analysis in CHARLS (VAI-based selection only). ",
         "The primary CHARLS MASLD definition (TyG-WC) was replaced, for this sensitivity ",
         "analysis only, by VAI >=2 plus at least one cardiometabolic condition. No HSI-based ",
         "sensitivity analysis was performed in CHARLS. Follow-up time, event status, survey ",
         "weights, PSU and strata were inherited from the revised primary CHARLS cohort ",
         "(", man$main_audit$N, " participants, ", man$main_audit$Deaths,
         " all-cause deaths, ", man$main_audit$PersonYears, " person-years; follow-up ",
         man$main_audit$Time_min, "-", man$main_audit$Time_max, " years); follow-up was NOT ",
         "recomputed from death year/month, and the legacy wave-ID no-loss-to-follow-up ",
         "filter was not applied. All primary-cohort participants already satisfied the >=1 ",
         "CMRF condition, so the sensitivity population (n=", man$n_masld_vai,
         ") was determined by VAI >=2 alone. VAI was taken from the precomputed 'vai' ",
         "column in the primary dataset; because source lipids are recorded in mg/dL, the ",
         "absolute VAI scale and the >=2 cut-off are used as a cohort-internal ranking rule, ",
         "not as the original mmol/L-based Amato threshold. Only all-cause mortality was ",
         "analysed. CTI and its 12 derived indices were ", EXPOSURE_SOURCE,
         "d, and standardised values and quartiles were derived within the VAI-defined ",
         "subgroup (n=", nrow(d), " in the modelling domain). Survey-weighted Cox models ",
         "used design-based robust SEs; Model 3 included ", man$n_cov3,
         " covariates without BMI. VAI shares waist circumference, BMI, triglycerides and ",
         "HDL with the CTI-derived exposures, and the second condition shares metabolic ",
         "components; therefore this analysis is NOT independent confirmation of hepatic ",
         "steatosis. CHARLS is interpreted as a replication in a population selected by a ",
         "metabolic surrogate, not as equivalent to imaging-confirmed MASLD."),
  "",
  "中文",
  paste0("补充表 CHARLS 替换定义敏感性分析（仅 VAI 定义）。本分析仅将 CHARLS 主要 ",
         "MASLD 定义（TyG-WC）替换为 VAI>=2 合并至少 1 条心血管代谢条件；CHARLS 未进行 ",
         "HSI 敏感性分析。随访时间、结局状态、调查权重、PSU 与分层均继承自重新定义随访",
         "后的final主队列（", man$main_audit$N, " 人、", man$main_audit$Deaths,
         " 例全因死亡、", man$main_audit$PersonYears, " 人年；随访 ",
         man$main_audit$Time_min, "-", man$main_audit$Time_max, " 年），未从死亡年月重算 ",
         "fu_time / death_status，也未沿用旧脚本的波次 ID「无失访」交集筛选。主队列中",
         "全部参与者已满足 >=1 CMRF，故敏感性人群（n=", man$n_masld_vai,
         "）实际由 VAI>=2 单独决定。VAI 继承主数据集预计算列 'vai'；因源血脂以 mg/dL ",
         "记录，其绝对尺度与 >=2 切点仅作为队列内部排序规则使用，并非原始 mmol/L 口径的 ",
         "Amato 阈值。仅分析全因死亡；CHARLS 无心血管特异死亡结局。CTI 及 12 个衍生指标",
         "按", if (EXPOSURE_SOURCE == "recompute") "主分析同一模板公式重算" else "主环境继承",
         "，标准化值与四分位数均在 VAI 定义子样本内生成（建模域 n=", nrow(d),
         "）。调查加权 Cox 使用 design-based robust SE；Model 3 为 ", man$n_cov3,
         " 个协变量且不含 BMI。VAI 与 CTI 衍生暴露共享腰围、BMI、甘油三酯及 HDL，第二",
         "条件亦共享代谢组分，故本分析不构成对肝脂肪变的独立验证。CHARLS 解释为「在经",
         "代谢替代指标筛出的人群中进行的关联复现」，不等同于影像确诊 MASLD。")
)
writeLines(note_txt, f_out("sens_CHARLS_VAI_note.txt"), useBytes = TRUE)

write_xlsx(
  list(Audit = audit, Definition = definition, Per1SD = per_df, Quartiles = quart_df),
  f_out("sens_CHARLS_VAI_sensitivity.xlsx"))
saveRDS(d, f_out("CHARLS_VAI_sensitivity_cohort.rds"))

cat("\n[完成] 输出目录：", normalizePath(OUT), "\n")
cat("文件：", paste(sort(list.files(OUT)), collapse = " | "), "\n")
cat("\n[自检]\n")
cat("  · per1SD 行数 =", nrow(per_df), "（应 36）| quartiles =", nrow(quart_df), "（应 72）\n")
cat("  · 口径审计三列全 TRUE ✓\n")
cat("  · definition 无 HSI；第二条件恒真已写入表注\n")
