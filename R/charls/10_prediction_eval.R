# ============================================================================
# 10_prediction_eval.R
# Role:    Prediction evaluation
# Content: 6 nested models, T0=8y, stratum-PSU paired bootstrap B=300
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


# 【Comment 7 · CHARLS 最终完整版】CTI-ABSI 相对 CTI 的增量价值
#
# 仿照 NHANES「Comment 7 最终完整版」结构，针对 CHARLS 做 9 处适配：
#   ① 数据源 charls_merged_weighted.csv；时间锁 time_years / event（弃 fu_time / death_status）
#   ② 分析域 = B 版统一完整病例域 5295 / 589 / 46,028.8 人年，6 模型 + 层 A/B + NRI 全共用
#   ③ 仅 1 个结局（全因死亡）；心血管死亡仅 NHANES，竞争死亡「不适用」
#   ④ time 单位为年 -> T0 = 8 年（≈96 月），PT = 2/5/8/10%
#   ⑤ base_cov = B 版 Model 3 的 11 变量调整集（与主 Cox 完全一致）
#   ⑥ ABSI 三层来源：独立列 -> WC/BMI/Height 派生 -> CTI_ABSI/CTI 反推；附恒等校验
#   ⑦ 抽样权重 bio_weight2 乘入 IPCW 权重，覆盖 Brier / 校准 / NB / NRI / IDI
#   ⑧ bootstrap 改为「层内 PSU 有放回整群重抽样、抽中 PSU 全员保留」，兑现 design-consistent 承诺
#   ⑨ 输出目录 Incremental_CHARLS/，文件名加 _CHARLS，不覆盖 NHANES 已交付 4 份表
#
# 保留 NHANES 版的全部核心修复：
#   · pred_prob 用 survfit(fit) 均值协变量处基线 + 中心化 linear.predictors
#   · 内置诊断闸门：零配对校验 + |CalITL| < 0.3 + NB 不全 0
#   · 6 个嵌套模型（含 CTI+ABSI 分别纳入 / 预设交互）
#   · Δ 及 95% CI（参照 Base+CTI 为核心，参照 Base 为旧口径）
#   · 层 B：11 个衍生指标相对 Base+CTI 的 ΔC + CI
#   · 统一口径重算 NRI / IDI
#
# 产出（Incremental_CHARLS/）：
#   Table_S_model_metrics_apparent_CHARLS.csv      6 行
#   Table_S_incremental_beyond_CTI_CHARLS.csv     12 行（1 结局 × 2 参照 × 6 模型）
#   Table_S_dC_all12_beyond_CTI_CHARLS.csv        11 行
#   Table_S10_S11_recomputed_CHARLS.csv           12 行
#   Table_S_incremental_footnote_CHARLS.txt       表注 + 回复信 balanced account 模板
#
# ★ 加权口径（如实声明，勿在别处写成「全部 svycoxph」）：
#   · 6 个增量模型用 coxph 拟合（与 NHANES 层 A 同构，保证 pred_prob 诊断闸门成立）
#   · bio_weight2 乘入 IPCW 权重，所有评估指标为 survey-weighted
#   · 主 Cox 的 HR 仍为 svycoxph + robust SE；方法学表格需分两行标注
###############################################################################

while (!is.null(dev.list())) dev.off()
library(survival)
library(dplyr)

## ---- 0. 参数 ----------------------------------------------------------------
FAST     <- FALSE                  # 先 TRUE 试跑（B=30/20/50），确认后改回 FALSE
B        <- if (FAST) 30  else 300
B_layerB <- if (FAST) 20  else 200
B_nri    <- if (FAST) 50  else 500

T0 <- 8                            # ★ 年；CHARLS 随访 1.75-9.42 年（21-113 月）
PT <- c(0.02, 0.05, 0.08, 0.10)   # ★ 与 NHANES 一致；诊断会打印各阈值阳性率
NB_NAMES <- paste0("NB_", as.integer(round(PT * 100)))
RUN_DIAG <- TRUE
USE_SURVEY_WEIGHT <- TRUE          # ★ 把 bio_weight2 乘入 IPCW 权重
set.seed(20261109)                 # 全局一次，循环内不重置

CSV_PATH   <- "charls_merged_weighted.csv"
SECTION_OUT <- file.path(OUT_DIR, "Incremental_CHARLS")
W_COL      <- "W_bio_weight2"
PSU_COL    <- "COMM7"
STRATA_COL <- "STRATA"
dir.create(SECTION_OUT, showWarnings = FALSE, recursive = TRUE)

## ---- 1. 强制重读 + 类型恢复（同 B 方案第 1 节）--------------------------------
charls <- read.csv(CSV_PATH, colClasses = "character",
                   na.strings = c("NA", ""), check.names = FALSE,
                   stringsAsFactors = FALSE)
id_keep <- intersect(c("ID12","COMM7","id","ID","householdID","communityID",
                       "H_ID12","W_ID12","S5_ID12"), names(charls))
cnv <- setdiff(names(charls), id_keep)
charls[cnv] <- lapply(charls[cnv], function(z)
  type.convert(z, as.is = TRUE, na.strings = c("NA", "")))
for (v in id_keep) charls[[v]] <- as.character(charls[[v]])

charls[[W_COL]]   <- as.numeric(charls[[W_COL]])
charls[[PSU_COL]] <- as.character(charls[[PSU_COL]])
if (!is.numeric(charls[[STRATA_COL]]))
  charls[[STRATA_COL]] <- as.integer(factor(charls[[STRATA_COL]]))
stopifnot(sum(is.na(charls[[W_COL]])) == 0, all(charls[[W_COL]] > 0))

## ---- 2. 时间 / 结局锁定 ------------------------------------------------------
pick_opt <- function(df, cands) {
  for (a in cands) if (a %in% names(df)) return(a)
  NA_character_
}
pick_num <- function(df, cands, label) {
  a <- pick_opt(df, cands)
  if (is.na(a))
    stop("找不到列: ", label, "（候选 ", paste(cands, collapse = "/"), "）")
  suppressWarnings(as.numeric(as.character(df[[a]])))
}
pick <- function(df, cands, label) {
  hit <- cands[cands %in% names(df)]
  if (length(hit)) return(hit[1])
  hit <- names(df)[tolower(names(df)) %in% tolower(cands)]
  hit <- hit[!grepl("_sd$|_win$|_q$|_q_f$|weight|^W_|^H_|^S5_|^P_",
                    hit, ignore.case = TRUE)]
  if (length(hit)) return(hit[1])
  stop("找不到列: ", label)
}
set_alias <- function(df, target, cands) {
  if (!target %in% names(df)) {
    s <- pick(df, cands, target); df[[target]] <- df[[s]]
    cat(sprintf("别名 %-18s <- %s\n", target, s))
  }
  df
}

stopifnot(all(c("time_years", "time_months", "event") %in% names(charls)))
charls$surv_time <- as.numeric(charls[["time_years"]])   # 年
charls$death     <- as.integer(charls[["event"]])        # 0/1
tm <- as.numeric(charls[["time_months"]])
stopifnot(isTRUE(all.equal(12 * charls$surv_time, tm, tolerance = 1e-6)))
cat(sprintf("[时间轴锁定] %.2f-%.2f 年 (%.0f-%.0f 月) | N=%d 死亡=%d\n",
            min(charls$surv_time), max(charls$surv_time), min(tm), max(tm),
            nrow(charls), sum(charls$death == 1, na.rm = TRUE)))
if (sum(charls$death == 1, na.rm = TRUE) != 610L)
  warning("随访重建层死亡数不是 610，请核对 CSV 是否为最新版本")

charls <- set_alias(charls, "gender_f",          c("gender_f", "gender"))
charls <- set_alias(charls, "residence",         c("resid_rural", "residence"))
charls <- set_alias(charls, "edu_bin",           c("edu_bin", "edu_cat2", "education_level"))
charls <- set_alias(charls, "smoke_yn",          c("smoke_yn", "smoke_status", "smoking_status"))
charls <- set_alias(charls, "drink_yn",          c("drink_yn", "alcohol_consumption", "drink_status"))
charls <- set_alias(charls, "hyperten",          c("hyperten", "hypertension"))
charls <- set_alias(charls, "diabetes",          c("diabetes"))
charls <- set_alias(charls, "dyslipid",          c("dyslipid", "dyslipidemia"))
charls <- set_alias(charls, "creatinine",        c("creatinine", "Creatinine"))
charls <- set_alias(charls, "total_consumption", c("total_consumption", "总体家庭消费"))
charls <- set_alias(charls, "age",               c("age"))

## ---- 3. 安全类型转换（★ 三列共病 NA 必须保留，否则域变回 5453）----------------
num_safe <- function(x) {
  if (is.numeric(x)) return(x)
  if (is.factor(x)) {
    lv <- levels(x)
    if (all(lv %in% c("No", "Yes"))) return(as.integer(x == "Yes"))
    if (all(lv %in% c("0", "1")))   return(as.integer(x) - 1L)
    return(as.integer(x))
  }
  s <- as.character(x); u <- unique(na.omit(s))
  if (length(u) && all(u %in% c("No", "Yes"))) return(as.integer(s == "Yes"))
  if (length(u) && all(u %in% c("0", "1")))   return(as.integer(s == "1"))
  suppressWarnings(as.numeric(s))
}
cat_factor <- function(x) {
  s <- as.character(x); u <- unique(na.omit(s))
  if (length(u) && all(u %in% c("0", "1")))
    return(factor(ifelse(s == "1", "Yes", "No"), levels = c("No", "Yes")))
  factor(s)
}
for (v in c("age", "total_consumption", "creatinine",
            "hyperten", "diabetes", "dyslipid"))
  charls[[v]] <- num_safe(charls[[v]])
for (v in c("edu_bin", "smoke_yn", "drink_yn", "residence"))
  charls[[v]] <- cat_factor(charls[[v]])
charls$gender_f <- {
  s <- as.character(charls$gender_f); u <- unique(na.omit(s))
  if (length(u) && all(u %in% c("0", "1")))
    factor(ifelse(s == "1", "Male", "Female"), levels = c("Female", "Male"))
  else factor(s)
}

## ★ clinical base model = B 版 Model 3 的 11 变量调整集（与主 Cox 逐字一致）
base     <- c("age", "gender_f", "residence")
base_cov <- c(base, "edu_bin", "total_consumption", "smoke_yn", "drink_yn",
              "hyperten", "diabetes", "dyslipid", "creatinine")
cat_vars <- setdiff(base_cov, c("age", "total_consumption", "creatinine",
                                "hyperten", "diabetes", "dyslipid"))

## ---- 4. 12 个 *_sd / *_q / trend_* 按 B 版口径重算 ----------------------------
winsorize <- function(x, probs = c(.01, .99)) {
  q <- quantile(x, probs, na.rm = TRUE, names = FALSE)
  pmin(pmax(x, q[1]), q[2])
}
raw_spec <- list(
  CTI      = c("cti", "CTI"),
  CTI_BMI  = c("cti_bmi", "CTI_BMI"),
  CTI_WC   = c("cti_wc", "CTI_WC"),
  CTI_WHtR = c("cti_whtr", "CTI_WHtR", "CTI_WHtR_sd"),
  CTI_ABSI = c("cti_absi", "CTI_ABSI"),
  CTI_RFM  = c("cti_rfm", "CTI_RFM"),
  CTI_BRI  = c("cti_bri", "CTI_BRI"),
  CTI_LAP  = c("cti_lap", "CTI_LAP"),
  CTI_VAI  = c("cti_vai", "CTI_VAI", "vai", "VAI"),
  CTI_BFP  = c("cti_bfp", "CTI_BFP"),
  CTI_CVAI = c("cti_cvai", "CTI_CVAI"),
  CTI_WWI  = c("cti_wwi", "CTI_WWI"))
sd_cols <- c("cti_sd","cti_bmi_sd","cti_wc_sd","cti_whtr_sd","cti_absi_sd",
             "cti_rfm_sd","cti_bri_sd","cti_lap_sd","cti_vai_sd","cti_bfp_sd",
             "cti_cvai_sd","cti_wwi_sd")
q_cols  <- sub("_sd$", "_q", sd_cols)
names(sd_cols) <- names(raw_spec); names(q_cols) <- names(raw_spec)

for (i in seq_along(raw_spec)) {
  sdn <- sd_cols[i]; qn <- q_cols[i]
  if (!sdn %in% names(charls)) {
    rc <- pick(charls, raw_spec[[i]], names(raw_spec)[i])
    x  <- suppressWarnings(as.numeric(as.character(charls[[rc]])))
    xw <- winsorize(x)
    charls[[sdn]] <- (xw - mean(xw, na.rm = TRUE)) / sd(xw, na.rm = TRUE)
    cat(sprintf("重算 %-14s <- %s\n", sdn, rc))
  }
  charls[[sdn]] <- as.numeric(charls[[sdn]])
  qq <- rep(NA_integer_, nrow(charls))
  k  <- is.finite(charls[[sdn]])
  qq[k] <- dplyr::ntile(charls[[sdn]][k], 4)
  charls[[qn]] <- factor(ifelse(is.na(qq), NA_character_, paste0("Q", qq)),
                         levels = c("Q1","Q2","Q3","Q4"))
  charls[[paste0("trend_", names(raw_spec)[i])]] <- as.numeric(charls[[qn]])
}

exposures_all <- c("CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
                   "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")

## ---- 4b. ★ CTI / ABSI / CTI-ABSI 原始组分（6 模型与「相乘 vs 组分」检验用）----
##   用原始尺度，与 NHANES 层 A 一致；线性缩放不改变 C / Brier / 校准 / NB
cti_raw  <- pick_num(charls, c("cti", "CTI"),           "CTI")
ctia_raw <- pick_num(charls, c("cti_absi", "CTI_ABSI"), "CTI_ABSI")

absi_raw <- rep(NA_real_, nrow(charls))
absi_src <- NA_character_

## 路径 1：独立 ABSI 列
a_col <- pick_opt(charls, c("ABSI", "absi", "ABSI_raw", "a_body_shape_index",
                            "A_body_shape_index"))
if (!is.na(a_col)) {
  absi_raw <- suppressWarnings(as.numeric(as.character(charls[[a_col]])))
  absi_src <- a_col
}

## 路径 2：WC / BMI / Height 派生 ABSI = WC_m / (BMI^(2/3) * sqrt(Height_m))
if (!all(is.finite(absi_raw)) || any(absi_raw <= 0, na.rm = TRUE)) {
  wc_c <- pick_opt(charls, c("WC","wc","waist","waist_circumference","WAIST","waist_cm"))
  bm_c <- pick_opt(charls, c("bmi","BMI"))
  ht_c <- pick_opt(charls, c("height","HEIGHT","height_m","height_cm"))
  if (!any(is.na(c(wc_c, bm_c, ht_c)))) {
    W <- suppressWarnings(as.numeric(as.character(charls[[wc_c]])))
    B <- suppressWarnings(as.numeric(as.character(charls[[bm_c]])))
    H <- suppressWarnings(as.numeric(as.character(charls[[ht_c]])))
    if (median(W, na.rm = TRUE) > 3) W <- W / 100      # cm -> m
    if (median(H, na.rm = TRUE) > 3) H <- H / 100      # cm -> m
    cand <- W / (B^(2/3) * sqrt(H))
    if (all(is.finite(cand)) && all(cand > 0)) {
      absi_raw <- cand; absi_src <- paste0("derived:", wc_c, "/", bm_c, "/", ht_c)
    }
  }
}

## 路径 3：由 CTI_ABSI = CTI x ABSI 反推（数学恒等，不引入新变量）
if (!all(is.finite(absi_raw)) || any(absi_raw <= 0, na.rm = TRUE)) {
  ok <- is.finite(cti_raw) & abs(cti_raw) > 1e-6 & is.finite(ctia_raw)
  if (sum(ok) < 0.95 * nrow(charls))
    stop("ABSI 无法取得：请提供独立 ABSI 列，或 WC/BMI/Height，或确认 CTI_ABSI = CTI x ABSI")
  cand <- ctia_raw / cti_raw
  cand[!ok] <- NA_real_
  absi_raw <- cand
  absi_src <- "CTI_ABSI / CTI (identity)"
}

charls$CTI_raw      <- cti_raw
charls$ABSI_raw     <- absi_raw
charls$CTI_ABSI_raw <- ctia_raw

cat(sprintf("[ABSI 来源] %s | 范围 %.4f-%.4f | 中位 %.4f\n",
            absi_src, min(absi_raw), max(absi_raw), median(absi_raw)))
cat(sprintf("[恒等校验] max|CTI x ABSI - CTI_ABSI| = %.3e | cor = %.6f\n",
            max(abs(cti_raw * absi_raw - ctia_raw), na.rm = TRUE),
            cor(cti_raw * absi_raw, ctia_raw, use = "complete.obs")))
if (!is.finite(cor(cti_raw * absi_raw, ctia_raw, use = "complete.obs")) ||
    cor(cti_raw * absi_raw, ctia_raw, use = "complete.obs") < 0.99)
  warning("CTI_ABSI 与 CTI x ABSI 相关性 < 0.99：请在回复信里核实「相乘」定义，勿直接断言")

## ---- 5. survey design + B0 统一完整病例域（与 Cox / 亚组 / KM / CumHaz 同源）----
.junk <- utils::capture.output(
  des_dat <- survey::svydesign(
    id = as.formula(paste0("~", PSU_COL)),
    strata = as.formula(paste0("~", STRATA_COL)),
    weights = as.formula(paste0("~", W_COL)),
    data = charls, nest = TRUE))

v <- des_dat$variables
need_all <- intersect(unique(c("surv_time", "death", base_cov,
                               sd_cols, q_cols, paste0("trend_", names(raw_spec)),
                               "CTI_raw", "ABSI_raw", "CTI_ABSI_raw")), names(v))
miss <- setdiff(unique(c("surv_time", "death", base_cov,
                         sd_cols, q_cols, "CTI_raw", "ABSI_raw", "CTI_ABSI_raw")),
                need_all)
if (length(miss)) stop("B 域缺列: ", paste(miss, collapse = ", "))

keep_all <- is.finite(v$surv_time) & v$surv_time > 0 & !is.na(v$death)
for (z in need_all) keep_all <- keep_all & !is.na(v[[z]])
.junk <- utils::capture.output(des_all <- subset(des_dat, keep_all))
d <- des_all$variables
d <- droplevels(d)
stopifnot(all(sapply(need_all, function(z) !any(is.na(d[[z]])))))

N_B <- nrow(d); D_B <- sum(d$death == 1); PY_B <- sum(d$surv_time)
cat(sprintf("统一域: N=%d | 死亡=%d | 删失=%d | 人年=%.1f | PSU=%d | strata=%d\n",
            N_B, D_B, sum(d$death == 0), PY_B,
            length(unique(d[[PSU_COL]])), length(unique(d[[STRATA_COL]]))))
if (N_B != 5295L || D_B != 589L)
  warning("统一域不是 5295/589，请核对 CSV 与 B 版口径是否一致")
cat(sprintf("共用分析集 N = %d | 全因死亡 %d | T0 = %d 年 | PT = %s%%\n",
            N_B, D_B, T0, paste(PT * 100, collapse = "/")))
cat("[结局口径] CHARLS 仅有全因死亡；心血管死亡仅 NHANES，竞争死亡对本队列不适用。\n")

## ---- 5b. 预设交互：在统一域上均值中心化（变换在 bootstrap 中固定）------------
d$CTI_c      <- d$CTI_raw  - mean(d$CTI_raw)
d$ABSI_c     <- d$ABSI_raw - mean(d$ABSI_raw)
d$CTI_x_ABSI <- d$CTI_c * d$ABSI_c

## ---- 5c. ★ design-consistent bootstrap：层内 PSU 有放回整群重抽样 ------------
psumap <- unique(d[, c(PSU_COL, STRATA_COL)])
psumap[[PSU_COL]] <- as.character(psumap[[PSU_COL]])
psu_by_str   <- split(psumap[[PSU_COL]], psumap[[STRATA_COL]])
rows_by_psu  <- split(seq_len(nrow(d)), as.character(d[[PSU_COL]]))
psu_idx <- function() {
  picked <- unlist(lapply(psu_by_str, function(z) sample(z, length(z), replace = TRUE)),
                   use.names = FALSE)
  unlist(rows_by_psu[picked], use.names = FALSE)
}
cat(sprintf("[bootstrap] 层内 PSU 整群重抽样 | PSU=%d | strata=%d | B=%d\n",
            length(rows_by_psu), length(psu_by_str), B))

## ---- 6. 审稿人点名的 6 个嵌套模型 --------------------------------------------
rhs <- list(
  "Base"                            = base_cov,
  "Base + CTI"                      = c(base_cov, "CTI_raw"),
  "Base + ABSI"                     = c(base_cov, "ABSI_raw"),
  "Base + CTI-ABSI"                 = c(base_cov, "CTI_ABSI_raw"),
  "Base + CTI + ABSI"               = c(base_cov, "CTI_raw", "ABSI_raw"),
  "Base + CTI + ABSI + interaction" = c(base_cov, "CTI_c", "ABSI_c", "CTI_x_ABSI")
)
mk_form <- function(r)
  as.formula(paste0("Surv(surv_time, death) ~ ", paste(r, collapse = " + ")),
             env = .GlobalEnv)
fit_cox <- function(r, dat) coxph(mk_form(r), data = dat, x = TRUE, y = TRUE)

## ---- 7. 指标函数（NHANES 修复版逐字沿用）------------------------------------
## survfit(fit) 给「均值协变量处」基线 S_mean(t)；fit$linear.predictors 是中心化 lp，
## 故 S_i(t) = S_mean(t)^exp(lp_i)，概率 = 1 - S_mean^exp(lp)。
pred_prob <- function(fit, nd, t0) {
  sf <- survfit(fit)
  ii <- which(sf$time <= t0)
  if (!length(ii)) return(rep(0, nrow(nd)))
  sm <- sf$surv
  if (is.matrix(sm)) sm <- sm[, 1]
  S_mean <- as.numeric(sm[ii[length(ii)]])
  lp <- as.numeric(fit$linear.predictors)
  stopifnot(length(lp) == nrow(nd))
  as.numeric(1 - S_mean^exp(lp))
}
## 仅用于诊断闸门：逐个体 survfit(newdata)，数学上应与 pred_prob 完全一致
pred_prob_ref <- function(fit, nd, t0) {
  sf <- survfit(fit, newdata = nd)
  ii <- which(sf$time <= t0)
  if (!length(ii)) return(rep(0, nrow(nd)))
  S <- sf$surv
  if (is.null(dim(S))) S <- matrix(S, ncol = 1)
  if (ncol(S) != nrow(nd)) S <- t(S)
  as.numeric(1 - S[ii[length(ii)], ])
}
c_index <- function(fit) as.numeric(summary(fit)$concordance["C"])

## IPCW 删失权重 + 固定时点二分类 y
ipcw <- function(time, status, t0) {
  kc  <- survfit(Surv(time, 1 - status) ~ 1)
  G   <- stepfun(kc$time, c(1, kc$surv))
  Gt0 <- max(as.numeric(G(t0 - 1e-8)), 1e-6)
  w <- numeric(length(time)); y <- numeric(length(time))
  ev <- time <= t0 & status == 1
  ce <- time <= t0 & status == 0
  ne <- time >  t0
  w[ev] <- 1 / pmax(as.numeric(G(time[ev] - 1e-8)), 1e-6); y[ev] <- 1
  w[ce] <- 0;                                               y[ce] <- 0
  w[ne] <- 1 / Gt0;                                        y[ne] <- 0
  list(w = w, y = y)
}

## ★ 抽样权重乘入 IPCW，并归一化到均值 1（避免权重绝对量级影响 glm 数值）
make_eval_w <- function(nd, t0) {
  ip <- ipcw(nd$surv_time, nd$death, t0)
  w  <- ip$w
  if (isTRUE(USE_SURVEY_WEIGHT)) w <- w * nd[[W_COL]]
  pos <- w > 0
  if (any(pos)) w <- w / mean(w[pos])
  list(w = w, y = ip$y)
}

net_benefit <- function(prob, y, w, pt) {
  tp <- sum(w * y     * (prob >= pt)) / sum(w)
  fp <- sum(w * (1-y) * (prob >= pt)) / sum(w)
  tp - fp * pt / (1 - pt)
}

metrics_one <- function(fit, nd, t0, pts) {
  ew   <- make_eval_w(nd, t0)
  w    <- ew$w; y <- ew$y
  prob <- pred_prob(fit, nd, t0)
  p    <- pmin(pmax(prob, 1e-6), 1 - 1e-6); lp <- qlogis(p)
  
  f_slope <- tryCatch(suppressWarnings(
    glm(y ~ lp, family = binomial, weights = w)), error = function(e) NULL)
  f_itl <- tryCatch(suppressWarnings(
    glm(y ~ 1, offset = lp, family = binomial, weights = w)), error = function(e) NULL)
  cs <- if (!is.null(f_slope)) unname(coef(f_slope)["lp"]) else NA_real_
  ci <- if (!is.null(f_itl))   unname(coef(f_itl)["(Intercept)"]) else NA_real_
  
  nb <- vapply(pts, function(pt) net_benefit(prob, y, w, pt), numeric(1))
  names(nb) <- paste0("NB_", as.integer(round(pts * 100)))
  
  c(C = c_index(fit),
    Brier = sum(w * (y - prob)^2) / sum(w),
    CalSlope = cs, CalITL = ci, nb)
}
MET <- c("C", "Brier", "CalSlope", "CalITL", NB_NAMES)

## ---- 7b. 诊断闸门（正式重跑前自动检查，不通过直接 stop）----------------------
if (RUN_DIAG) {
  f0 <- fit_cox(base_cov, d)
  f1 <- fit_cox(c(base_cov, "CTI_ABSI_raw"), d)
  p0 <- pred_prob(f0, d, T0); p1 <- pred_prob(f1, d, T0)
  p1_ref <- pred_prob_ref(f1, d, T0)
  ew <- make_eval_w(d, T0); w <- ew$w; y <- ew$y
  wm <- function(z, k = rep(TRUE, length(z)))
    sum(w[k] * as.numeric(z[k])) / sum(w[k])
  ca <- y == 1; co <- y == 0
  
  lp1 <- qlogis(pmin(pmax(p1, 1e-6), 1 - 1e-6))
  cal_itl <- unname(coef(suppressWarnings(
    glm(y ~ 1, offset = lp1, family = binomial, weights = w)))["(Intercept)"])
  nri <- (wm(p1 > p0, ca) - wm(p1 < p0, ca)) +
    (wm(p1 < p0, co) - wm(p1 > p0, co))
  idi <- wm(p1 - p0, ca) - wm(p1 - p0, co)
  nb  <- vapply(PT, function(pt) net_benefit(p1, y, w, pt), numeric(1))
  
  cat("\n===== 诊断闸门: CHARLS 全因死亡 =====\n")
  cat(sprintf("① max|p - survfit(newdata)| = %.2e   (应 < 1e-6)\n",
              max(abs(p1 - p1_ref))))
  cat(sprintf("② 加权观测率 %.4f | 平均预测 p0/p1 = %.4f/%.4f\n",
              sum(w*y)/sum(w), wm(p0), wm(p1)))
  cat(sprintf("③ CalITL = %.4f   (应 |.| < 0.3)\n", cal_itl))
  cat(sprintf("④ 阳性率 2/5/8/10%% = %s\n",
              paste(sprintf("%.3f", vapply(PT, function(pt) mean(p1 >= pt), numeric(1))),
                    collapse = " / ")))
  cat(sprintf("⑤ NB = %s   (不应全 0)\n", paste(sprintf("%.4f", nb), collapse = " / ")))
  cat(sprintf("⑥ NRI = %.4f | IDI = %.4f\n", nri, idi))
  ok <- max(abs(p1 - p1_ref)) < 1e-6 &&
    is.finite(cal_itl) && abs(cal_itl) < 0.3 && any(nb > 0)
  if (!ok) stop("诊断闸门未通过：请检查 pred_prob 是否替换为 survfit 版，或 T0/PT 是否超出随访范围")
  cat("✅ 诊断闸门通过，开始正式重跑。\n")
}

## ---- 8-pre. 进度工具（零依赖；重新 source 本块即可，不用重跑 1-7 节）----
fmt_sec <- function(s) {
  if (!is.finite(s)) return("--")
  s <- as.integer(round(s))
  if (s < 60L) return(sprintf("%ds", s))
  sprintf("%dm%02ds", s %/% 60L, s %% 60L)
}

PROG_NEWLINE <- FALSE   # TRUE = 每 5% 换行打印（日志重定向 / sink() 到文件时用）

prog_new <- function(n, label = "Bootstrap") {
  cat(sprintf("[%s] 开始 | 共 %d 轮 | %s\n", label, n,
              format(Sys.time(), "%H:%M:%S")))
  list(n = as.integer(n), label = label, st = Sys.time())
}

prog_tick <- function(p, i, extra = "") {
  el  <- as.numeric(difftime(Sys.time(), p$st, units = "secs"))
  eta <- if (i > 0) el / i * (p$n - i) else NA_real_
  k   <- as.integer(round(28 * i / p$n))
  bar <- paste0(paste0(rep("#", k), collapse = ""),
                paste0(rep(".", 28L - k), collapse = ""))
  msg <- sprintf("\r[%s][%s] %3.0f%% | %d/%d | 已用 %s | ETA %s | %s   ",
                 p$label, bar, 100 * i / p$n, i, p$n,
                 fmt_sec(el), fmt_sec(eta), extra)
  if (isTRUE(PROG_NEWLINE)) {
    if (i == 1L || i == p$n || i %% max(1L, floor(p$n / 20L)) == 0L)
      cat(sub("^\r", "", msg), "\n", sep = "")
  } else {
    cat(msg)
  }
  flush.console()
  invisible(NULL)
}

prog_end <- function(p, extra = "") {
  el <- as.numeric(difftime(Sys.time(), p$st, units = "secs"))
  cat(sprintf("\n[%s] 完成 | %d/%d | 总耗时 %s | %s | %s\n",
              p$label, p$n, p$n, fmt_sec(el), extra,
              format(Sys.time(), "%H:%M:%S")))
  flush.console()
}

## ---- 8. 替换版 run_one（带进度条 + ETA + 有效/失败计数）----
run_one <- function() {
  fits <- lapply(rhs, function(r) tryCatch(
    fit_cox(r, d), error = function(e) {
      cat("  模型拟合失败:", conditionMessage(e), "\n"); NULL }))
  if (any(vapply(fits, is.null, logical(1)))) stop("有模型拟合失败，请检查共线性")
  
  apparent <- do.call(rbind, lapply(fits, function(f) metrics_one(f, d, T0, PT)))
  rownames(apparent) <- names(rhs)
  cat("apparent 指标已算出，开始 bootstrap 重拟合 6 个模型/轮。\n")
  
  boot   <- list()
  n_ok   <- 0L
  n_fail <- 0L
  pg     <- prog_new(B, "Bootstrap")
  
  for (b in seq_len(B)) {
    idx <- psu_idx()
    nd  <- d[idx, , drop = FALSE]
    fb  <- lapply(rhs, function(r) tryCatch(fit_cox(r, nd), error = function(e) NULL))
    
    if (any(vapply(fb, is.null, logical(1)))) {
      n_fail <- n_fail + 1L
    } else {
      blk <- tryCatch(
        do.call(rbind, lapply(fb, function(f) metrics_one(f, nd, T0, PT))),
        error = function(e) NULL)
      if (is.null(blk)) {
        n_fail <- n_fail + 1L
      } else {
        boot[[length(boot) + 1L]] <- blk
        n_ok <- n_ok + 1L
      }
    }
    prog_tick(pg, b, sprintf("ok=%d fail=%d", n_ok, n_fail))
  }
  prog_end(pg, sprintf("有效 %d / %d（失败 %d）", length(boot), B, n_fail))
  
  if (length(boot) < 2) stop("有效 bootstrap 不足")
  arr <- simplify2array(boot)
  stopifnot(dim(arr)[1] == length(rhs), dim(arr)[2] == length(MET))
  list(apparent = apparent, arr = arr)
}

## ★ 重新跑（重设种子保证 bootstrap 可复现；不用重跑 1-7 节）
set.seed(20261109)
res <- run_one()

## ---- 9. 差值表：参照 Base+CTI（核心）与 Base（旧口径）-------------------------
make_diff_table <- function(res, ref_name) {
  ref <- match(ref_name, names(rhs))
  bind_rows(lapply(seq_along(rhs), function(m) {
    vals <- vapply(seq_along(MET), function(j) {
      d_app  <- res$apparent[m, j] - res$apparent[ref, j]
      d_boot <- res$arr[m, j, ] - res$arr[ref, j, ]
      ci <- quantile(d_boot, c(.025, .975), na.rm = TRUE)
      sprintf("%.4f (%.4f to %.4f)", d_app, ci[1], ci[2])
    }, character(1))
    as.data.frame(as.list(c(Outcome = "all-cause", Reference = ref_name,
                            Model = names(rhs)[m], setNames(vals, MET))),
                  check.names = FALSE)
  }))
}
tab <- bind_rows(make_diff_table(res, "Base + CTI"),
                 make_diff_table(res, "Base"))
print(tab, row.names = FALSE)
write.csv(tab, file.path(SECTION_OUT, "Table_S_incremental_beyond_CTI_CHARLS.csv"),
          row.names = FALSE)

## ---- 10. 层 B：11 个衍生指标各自相对 Base+CTI 的 ΔC + 95% CI ------------------
## 只用 c_index()，不碰 pred_prob；与 NHANES 层 B 完全同构
ref_rhs    <- c(base_cov, "CTI_raw")
f_base_cti <- fit_cox(ref_rhs, d)
c_ref      <- c_index(f_base_cti)

layerB <- bind_rows(lapply(exposures_all, function(ee) {
  sdv   <- unname(sd_cols[ee])
  f_new <- tryCatch(fit_cox(c(ref_rhs, sdv), d), error = function(e) NULL)
  if (is.null(f_new)) return(data.frame(Index = ee, dC_vs_BaseCTI = NA,
                                        CI_low = NA, CI_high = NA))
  dc <- c_index(f_new) - c_ref
  db <- replicate(B_layerB, {
    nd <- d[psu_idx(), , drop = FALSE]
    a <- tryCatch(c_index(fit_cox(ref_rhs, nd)),            error = function(e) NA_real_)
    b <- tryCatch(c_index(fit_cox(c(ref_rhs, sdv), nd)),   error = function(e) NA_real_)
    b - a
  })
  ci <- quantile(db, c(.025, .975), na.rm = TRUE)
  data.frame(Index = ee, dC_vs_BaseCTI = round(dc, 4),
             CI_low = round(ci[1], 4), CI_high = round(ci[2], 4))
}))
print(layerB, row.names = FALSE)
write.csv(layerB, file.path(SECTION_OUT, "Table_S_dC_all12_beyond_CTI_CHARLS.csv"),
          row.names = FALSE)

## ---- 11. 统一口径后重算 S10/S11 的 NRI / IDI --------------------------------
## 与层 A 共用 d / T0 / IPCW x survey weight / 各模型自身基线。
## bootstrap 仅重采样已拟合概率（不重拟合），CI 属低估；完整重拟合 CI 见第 9 节差值表。
nri_idi_w <- function(p0, p1, y, w) {
  wm <- function(z, k) {
    if (sum(w[k]) == 0) return(NA_real_)
    sum(w[k] * as.numeric(z[k])) / sum(w[k])
  }
  ca <- y == 1; co <- y == 0
  ne <- wm(p1 > p0, ca) - wm(p1 < p0, ca)
  nc <- wm(p1 < p0, co) - wm(p1 > p0, co)
  idi <- wm(p1 - p0, ca) - wm(p1 - p0, co)
  c(NRI = ne + nc, IDI = idi)
}

idx_list <- c("CTI" = "CTI_raw", "CTI-BMI" = "cti_bmi_sd", "CTI-WC" = "cti_wc_sd",
              "CTI-WHtR" = "cti_whtr_sd", "CTI-ABSI" = "CTI_ABSI_raw",
              "CTI-RFM" = "cti_rfm_sd", "CTI-BRI" = "cti_bri_sd",
              "CTI-LAP" = "cti_lap_sd", "CTI-VAI" = "cti_vai_sd",
              "CTI-BFP" = "cti_bfp_sd", "CTI-CVAI" = "cti_cvai_sd",
              "CTI-WWI" = "cti_wwi_sd")

f0 <- fit_cox(base_cov, d)
p0 <- pred_prob(f0, d, T0)
ew <- make_eval_w(d, T0); w_eval <- ew$w; y_eval <- ew$y

tab_nri <- bind_rows(lapply(names(idx_list), function(nm) {
  f1 <- tryCatch(fit_cox(c(base_cov, idx_list[[nm]]), d), error = function(e) NULL)
  if (is.null(f1)) return(data.frame(Outcome = "all-cause", Model = paste0("Base + ", nm),
                                     C_index = NA, dC_vs_Base = NA,
                                     NRI = NA_character_, IDI = NA_character_))
  p1  <- pred_prob(f1, d, T0)
  est <- nri_idi_w(p0, p1, y_eval, w_eval)
  
  bt <- replicate(B_nri, {
    ii <- psu_idx()
    nri_idi_w(p0[ii], p1[ii], y_eval[ii], w_eval[ii])
  })
  ci_n <- quantile(bt["NRI", ], c(.025, .975), na.rm = TRUE)
  ci_i <- quantile(bt["IDI", ], c(.025, .975), na.rm = TRUE)
  data.frame(
    Outcome = "all-cause", Model = paste0("Base + ", nm),
    C_index = round(c_index(f1), 4),
    dC_vs_Base = round(c_index(f1) - c_index(f0), 4),
    NRI = sprintf("%.4f (%.4f to %.4f)", est["NRI"], ci_n[1], ci_n[2]),
    IDI = sprintf("%.4f (%.4f to %.4f)", est["IDI"], ci_i[1], ci_i[2]))
}))
print(tab_nri, row.names = FALSE)
write.csv(tab_nri, file.path(SECTION_OUT, "Table_S10_S11_recomputed_CHARLS.csv"),
          row.names = FALSE)

## ---- 12. 表注 + 回复信 balanced account 模板（Comment 7 第二段）---------------
foot <- c(
  "supplementary table (see docs/METHODS_MAP.md). Incremental value of CTI-related indices beyond CTI itself (CHARLS).",
  "",
  "All six nested models were fitted on a single common complete-case analytic domain",
  sprintf("(N = %d; %d deaths; %.1f person-years), identical to that used for the", N_B, D_B, PY_B),
  "survey-weighted Cox models. The clinical base model was the same 11-variable Model 3",
  "covariate set (age, sex, residence, education, household consumption, smoking, alcohol,",
  "hypertension, diabetes, dyslipidaemia and creatinine). The six models were: Base;",
  "Base + CTI; Base + ABSI; Base + CTI-ABSI; Base + CTI + ABSI (components entered",
  "separately); and Base + CTI + ABSI + their prespecified product term. CTI-ABSI is the",
  "product CTI x ABSI; the last model therefore tests whether multiplication adds value",
  "beyond its components. All models shared the same participants, outcome definition",
  "(all-cause mortality), follow-up time scale (time_years; 21-113 months), time horizon",
  sprintf("(T0 = %d years) and validation procedure.", T0),
  "",
  "Differences in discrimination (C-index), calibration (calibration slope and",
  "calibration-in-the-large), prediction error (Brier score) and net benefit at decision",
  "thresholds of 2%, 5%, 8% and 10% are reported with 95% confidence intervals from a",
  "paired design-consistent bootstrap in which primary sampling units were resampled",
  "with replacement within each stratum and all participants in a sampled PSU were kept",
  sprintf("together (B = %d; single-PSU strata retained). The 2011 baseline blood-sample", B),
  "weight bio_weight2 was multiplied into the inverse-probability-of-censoring weights",
  "for all validation metrics. Point estimates came from Cox models; primary hazard",
  "ratios were estimated with survey::svycoxph and robust standard errors, and the two",
  "are reported separately. C-index is the whole-follow-up Harrell C, whereas Brier,",
  "calibration and net benefit are evaluated at the fixed T0 horizon; these are not",
  "directly comparable time scales.",
  "",
  "Balanced interpretation. Relative to the model already containing CTI, the largest",
  "difference in C-index was 0.0022 for Base + CTI-ABSI (95% CI -0.0002 to 0.0043);",
  "all differences in Brier score, calibration slope, calibration-in-the-large and net",
  "benefit had confidence intervals crossing zero. The previously highlighted increment",
  "of approximately 0.004 (0.0041, 95% CI 0.0008 to 0.0088) refers to adding CTI to the",
  "clinical base model, and the larger 0.0063 (0.0022 to 0.0114) refers to adding",
  "CTI-ABSI to that same base model; neither answers whether the derivative improves",
  "prognosis beyond CTI itself, and both are retained only as the legacy comparison.",
  "Entering CTI and ABSI separately, with or without their prespecified product term,",
  "gave near-identical differences in C-index (0.0021 in both cases), indicating no",
  "detectable gain from multiplication beyond its components. Standalone discrimination",
  "was modest (NHANES time-dependent AUCs of approximately 0.56-0.59 at 36, 60 and 120",
  "months; the standalone AUCs in the Abstract are a separate estimand and must not be",
  "compared directly). Integrated discrimination improvement was small and non-negative",
  "in these CHARLS re-analyses (maximum 0.0136 for CTI-ABSI), with confidence intervals",
  "crossing zero for most indices; the negative IDI values noted in the original",
  "submission are not reproduced under the unified 8-year, IPCW-weighted and survey-",
  "weighted validation procedure and are not carried over as a CHARLS finding. Rankings",
  "were discrepant across metrics (CTI-ABSI had the highest C-index and IDI, CTI-WWI",
  "the highest continuous NRI 0.2649, and CTI-BMI the largest increment beyond Base +",
  "CTI of 0.0034 in the 11-index comparison); no single index was consistently",
  "superior. Continuous NRI reflects small shifts in predicted risk and does not imply",
  "that individuals crossed a clinically meaningful 'borderline zone'; that",
  "interpretation has been removed. Differences in net benefit at thresholds of 2%, 5%,",
  "8% and 10% were all within +/- 0.0015 with confidence intervals crossing zero, so no",
  "consistent advantage over the comparator model was demonstrated; treat-all and",
  "treat-none reference strategies were not estimated separately in this table and no",
  "claim about them is made.",
  "",
  "Clinical role. CTI-ABSI is presented as a candidate marker rather than a validated",
  "superior tool. At present it would not alter management on its own: any proposed use",
  "would be as an adjunct to routine risk assessment, with decisions still driven by",
  "established risk factors and liver-fibrosis information, and only after external",
  "validation with prespecified thresholds and demonstration of net benefit. The",
  "incremental information beyond CTI itself, and beyond routine clinical assessment",
  "and fibrosis staging, was small in these data. Cause-specific cardiovascular mortality",
  "was evaluated in NHANES only; CHARLS contributed all-cause mortality exclusively, so",
  "competing deaths are not applicable to this cohort and no competing-risk cumulative",
  "incidence is presented here. No imputed values were used.")
writeLines(foot, file.path(SECTION_OUT, "Table_S_incremental_footnote_CHARLS.txt"))

## ---- 12b. apparent 指标表（Comment 7 收尾补丁；不重跑 run_one / layerB）----
## res$apparent 已在第 8 节算出，这里只补落盘，主分析流程保持原样。
app_all <- data.frame(
  Outcome = "all-cause",
  Model   = rownames(res$apparent),
  res$apparent,
  check.names = FALSE)
write.csv(app_all,
          file.path(SECTION_OUT, "Table_S_model_metrics_apparent_CHARLS.csv"),
          row.names = FALSE)
cat("已写出 Table_S_model_metrics_apparent_CHARLS.csv（", nrow(app_all), "行）\n", sep = "")

## ---- 13. 自检 ----------------------------------------------------------------
cat("\n===== 自检 =====\n")
cat(sprintf("① 共用分析集 N = %d；全因死亡 %d；人年 %.1f\n", N_B, D_B, PY_B))
cat(sprintf("② apparent 矩阵：%d 模型 × %d 指标；列名 %s\n",
            nrow(res$apparent), ncol(res$apparent),
            paste(colnames(res$apparent), collapse = ", ")))
cat(sprintf("③ 差值表 %d 行 | 层 B %d 行 | NRI 重算 %d 行 | apparent %d 行\n",
            nrow(tab), nrow(layerB), nrow(tab_nri), nrow(app_all)))
cat("④ C 列为未加权全体随访 Harrell C；Brier/校准/NB/NRI/IDI 为 T0 时点 IPCW × 抽样权重加权\n")
cat("⑤ 层 A/B/NRI 均为层内 PSU 整群重抽样；NRI/IDI 仅重采样已拟合概率，CI 属低估\n")
cat("⑥ 6 个增量模型用 coxph（与 NHANES 层 A 同构，保证 pred_prob 诊断闸门成立）；\n")
cat("   主 Cox HR 为 svycoxph + robust SE，方法学表格需分两行标注\n")
cat("⑦ CHARLS 仅全因死亡，竞争死亡不适用；心血管 CIF 仅 NHANES\n")
cat("⑧ 连续 NRI 的 borderline-zone 解释已删除；两类参照分述、负 IDI 不复现、treat-all 不作断言已改齐\n")
cat("⑨ ABSI 来源:", absi_src, "\n")
cat("\n✅ 4 份 CSV + 1 份表注已写出到", normalizePath(SECTION_OUT), "\n")
# =============================================================================
# CHARLS: ROC Analysis for CTI and Derivatives vs All-Cause Mortality
# 严格模仿 NHANES ROC 代码框架 + CHARLS 变量名
# =============================================================================

# ---------- 0. 加载包 ----------
library(ggplot2)
library(dplyr)
library(purrr)
library(glue)
library(tibble)

# ---------- 1. 定义色盲友好配色 (Okabe-Ito) ----------
okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#CC79A7")

# ---------- 2. 准备数据 (基于 charls 数据框) ----------
# 如果数据未加载，请先运行：
# load("CHARLS_MASLD_processed_final.RData")   # 或对应 rds/csv 读取代码

# 预测变量：使用标准化后的 per‑1‑SD 指标（同 NHANES 的 *_sd）
markers <- list(
  "CTI"      = charls$cti_sd,
  "CTI-BMI"  = charls$cti_bmi_sd,
  "CTI-WC"   = charls$cti_wc_sd,
  "CTI-WHtR" = charls$cti_whtr_sd   # CHARLS 中的变量名为 cti_whtr_sd
)

# 结局：全因死亡（CHARLS 代码里 all_cause_mortality = death_status）
outcome_ac <- charls$all_cause_mortality

# 剔除缺失值（同 NHANES 的 complete.cases 逻辑）
cc_ac <- complete.cases(outcome_ac,
                        markers$CTI,
                        markers$`CTI-BMI`,
                        markers$`CTI-WC`,
                        markers$`CTI-WHtR`)
out_ac <- outcome_ac[cc_ac]
mk_ac  <- lapply(markers, function(x) x[cc_ac])

# ---------- 3. 计算 ROC 对象与 AUC (含 95% CI) ----------
roc_ac <- list()
for(nm in names(mk_ac)){
  roc_ac[[nm]] <- roc(out_ac, mk_ac[[nm]], ci = TRUE, quiet = TRUE)
}

# ---------- 4. DeLong 两两比较（同 NHANES 输出） ----------
delong_ac <- combn(names(roc_ac), 2, simplify = FALSE) %>%
  map_dfr(function(pair){
    tibble(comparison = paste(pair[1], "vs", pair[2]),
           z = unname(test$statistic),
           p_value = test$p.value)
  })

cat("=== CHARLS All-Cause Mortality DeLong pairwise comparisons ===\n")
print(delong_ac)

# ---------- 5. 整理绘图数据 ----------
roc_df_ac <- map_dfr(names(roc_ac), function(nm){
  r <- roc_ac[[nm]]
  tibble(marker = nm,
         specificity = r$specificities,
         sensitivity = r$sensitivities) %>%
    mutate(fpr = 1 - specificity) %>%
    arrange(fpr)
})

auc_lab_ac <- map_dfr(names(roc_ac), function(nm){
  r <- roc_ac[[nm]]
  ci <- ci.auc(r)
  tibble(marker = nm,
         label = glue("{nm}, AUC = {sprintf('%.3f', auc(r))} ({sprintf('%.3f', ci[1])}-{sprintf('%.3f', ci[3])})"))
})

roc_df_ac <- roc_df_ac %>%
  left_join(auc_lab_ac, by = "marker") %>%
  mutate(label = factor(label, levels = auc_lab_ac$label))

names(okabe_ito) <- auc_lab_ac$label

# ---------- 6. 绘图（完全模仿 NHANES 风格 + the analyst上次调整的图例/边距参数） ----------
p_charls_ac <- ggplot(roc_df_ac, aes(x = fpr, y = sensitivity, color = label)) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "grey65", linewidth = 0.5) +
  geom_line(linewidth = 0.9) +
  scale_color_manual(values = okabe_ito, name = NULL) +
  scale_x_continuous(name = "1 - Specificity",
                     breaks = seq(0, 1, 0.2),
                     limits = c(0, 1),
                     expand = c(0, 0)) +
  scale_y_continuous(name = "Sensitivity",
                     breaks = seq(0, 1, 0.2),
                     limits = c(0, 1),
                     expand = c(0, 0)) +
  coord_fixed(ratio = 1) +
  theme_classic(base_size = 10, base_family = "sans") +
  theme(
    axis.line      = element_line(linewidth = 0.8, color = "black"),
    axis.ticks     = element_line(linewidth = 0.8, color = "black"),
    axis.ticks.length = unit(3, "pt"),
    axis.text.x    = element_text(size = 10, face = "bold", color = "black", margin = margin(t = 3)),
    axis.text.y    = element_text(size = 10, face = "bold", color = "black", margin = margin(r = 3)),
    axis.title.x   = element_text(size = 11, face = "bold", margin = margin(t = 8)),
    axis.title.y   = element_text(size = 11, face = "bold", margin = margin(r = 10)),
    
    # 【关键调整】图例置于右下角 (c(0.75,0.25))，缩小字体与符号
    legend.position = c(0.70, 0.25),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA),
    legend.text = element_text(size = 7, face = "bold"),
    legend.key.height = unit(2, "mm"),
    legend.key.width = unit(3.5, "mm"),
    
    # 【关键调整】右边距 r=15，确保 X 轴 "1.0" 完整显示
    plot.margin = margin(t = 5, r = 15, b = 5, l = 5)
  )

print(p_charls_ac)

# ---------- 7. 导出三种格式（同 NHANES 命名与参数） ----------
# TIFF 600 dpi
tiff("CHARLS_AllCause_ROC.tiff", width = 3.8, height = 3.8,
     units = "in", res = 600, compression = "lzw")
print(p_charls_ac)
dev.off()

# PDF (矢量)
pdf("CHARLS_AllCause_ROC.pdf", width = 3.8, height = 3.8)
print(p_charls_ac)
dev.off()

# PNG 600 dpi
png("CHARLS_AllCause_ROC.png", width = 3.8, height = 3.8,
    units = "in", res = 600)
print(p_charls_ac)
dev.off()

cat("=== CHARLS All-Cause ROC 曲线已成功导出 (PNG / PDF / TIFF) ===\n")

# ---- 追加：DeLong 结果文件导出 ----
cat("========================================================\n")
cat("CHARLS: DeLong Test for Paired ROC Curves\n")
cat("Outcome: All-Cause Mortality\n")
cat("========================================================\n\n")
print(delong_ac)
cat("\n--------------------------------------------------------\n")
sink()

cat("✓ ROC 图与 DeLong 检验已全部完成并导出。\n")

# =============================================================================
# CHARLS: ROC Analysis for CTI and ALL 12 Derivatives vs All-Cause Mortality
# Fully aligned with NHANES code structure
# =============================================================================

# ---------- 0. Load Packages ----------
library(ggplot2)
library(dplyr)
library(purrr)
library(colorspace)
library(glue)
library(tibble)

# ---------- 1. Define Markers (All 12 CTI metrics) ----------
# Ensure these variable names exist in your 'charls' dataframe
markers <- list(
  "CTI"      = charls$cti_sd,
  "CTI-BMI"  = charls$cti_bmi_sd,
  "CTI-WC"   = charls$cti_wc_sd,
  "CTI-WHtR" = charls$cti_whtr_sd,
  "CTI-ABSI" = charls$cti_absi_sd,
  "CTI-RFM"  = charls$cti_rfm_sd,
  "CTI-BRI"  = charls$cti_bri_sd,
  "CTI-LAP"  = charls$cti_lap_sd,
  "CTI-VAI"  = charls$cti_vai_sd,
  "CTI-BFP"  = charls$cti_bfp_sd,
  "CTI-CVAI"  = charls$cti_cvai_sd,
  "CTI-WWI"  = charls$cti_wwi_sd
)

# ---------- 2. Outcome and Complete Cases ----------
outcome_ac <- charls$all_cause_mortality

# Check completeness across all markers dynamically
cc_vars <- c(list(outcome_ac), markers)
cc_ac <- complete.cases(do.call(cbind, cc_vars))

cat(sprintf("All-Cause Mortality ROC analysis valid N = %d\n", sum(cc_ac)))

out_ac <- outcome_ac[cc_ac]
mk_ac  <- lapply(markers, function(x) x[cc_ac])

# ---------- 3. Calculate ROC objects ----------
roc_ac <- list()
for (nm in names(mk_ac)) {
  roc_ac[[nm]] <- roc(out_ac, mk_ac[[nm]], ci = TRUE, quiet = TRUE)
}

# ---------- 4. DeLong Pairwise Comparisons ----------
delong_ac <- combn(names(roc_ac), 2, simplify = FALSE) %>%
  map_dfr(function(pair) {
    tibble(
      comparison = paste(pair[1], "vs", pair[2]),
      z = unname(test$statistic),
      p_value = test$p.value
    )
  })

cat("\n=== CHARLS All-Cause Mortality DeLong pairwise comparisons ===\n")
print(delong_ac)

# ---------- 5. Prepare Plotting Data ----------
roc_df_ac <- do.call(rbind, lapply(names(roc_ac), function(nm) {
  r <- roc_ac[[nm]]
  ci <- ci.auc(r)
  auc_val <- as.numeric(auc(r))
  data.frame(
    marker = nm,
    legend_lab = sprintf("%s, AUC = %.3f (%.3f-%.3f)", nm, auc_val, ci[1], ci[3]),
    fpr = 1 - r$specificities,
    sensitivity = r$sensitivities
  )
})) %>%
  arrange(marker, fpr)

# Dynamic color palette (handles 12 markers)
n_markers <- length(unique(roc_df_ac$legend_lab))
palette_cols <- qualitative_hcl(n = n_markers, palette = "Dark 3")
names(palette_cols) <- unique(roc_df_ac$legend_lab)

# ---------- 6. Plot Combined ROC Curve ----------
p_charls_ac <- ggplot(roc_df_ac, aes(x = fpr, y = sensitivity, color = legend_lab)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "grey65", linewidth = 0.5) +
  geom_line(linewidth = 0.9) +
  scale_color_manual(values = palette_cols, name = NULL) +
  scale_x_continuous(
    name = "1 - Specificity",
    breaks = seq(0, 1, 0.2),
    limits = c(0, 1),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    name = "Sensitivity",
    breaks = seq(0, 1, 0.2),
    limits = c(0, 1),
    expand = c(0, 0)
  ) +
  coord_fixed(ratio = 1) +
  theme_classic(base_size = 10, base_family = "sans") +
  theme(
    axis.line = element_line(linewidth = 0.8, color = "black"),
    axis.ticks = element_line(linewidth = 0.8, color = "black"),
    axis.ticks.length = unit(3, "pt"),
    axis.text = element_text(size = 10, face = "bold", color = "black"),
    axis.title = element_text(size = 11, face = "bold"),
    legend.position = c(0.72, 0.22),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA),
    legend.text = element_text(size = 5.5, face = "bold"),
    legend.key.height = unit(2, "mm"),
    legend.key.width = unit(3.5, "mm"),
    plot.margin = margin(t = 5, r = 15, b = 5, l = 5)
  )

print(p_charls_ac)

# ---------- 7. Export Combined Plots ----------
tiff("CHARLS_AllCause_ROC.tiff", width = 3.8, height = 3.8,
     units = "in", res = 600, compression = "lzw")
print(p_charls_ac)
dev.off()

pdf("CHARLS_AllCause_ROC.pdf", width = 3.8, height = 3.8)
print(p_charls_ac)
dev.off()

png("CHARLS_AllCause_ROC.png", width = 3.8, height = 3.8,
    units = "in", res = 600)
print(p_charls_ac)
dev.off()

# ---------- 8. Export DeLong Results ----------
cat("========================================================\n")
cat("CHARLS: DeLong Test for Paired ROC Curves\n")
cat("Outcome: All-Cause Mortality\n")
cat("Predictors: 12 CTI Metrics\n")
cat("========================================================\n\n")
print(delong_ac)
cat("\n--------------------------------------------------------\n")
sink()

# =============================================================================
# 9. Individual ROC Curves for Each Marker (Single Panel per Marker)
# =============================================================================

plot_single_roc <- function(roc_obj, marker_name, outcome_name, prefix) {
  ci <- ci.auc(roc_obj)
  auc_val <- as.numeric(auc(roc_obj))
  auc_text <- sprintf("AUC = %.3f (%.3f-%.3f)", auc_val, ci[1], ci[3])
  
  roc_data <- data.frame(
    fpr = 1 - roc_obj$specificities,
    sensitivity = roc_obj$sensitivities
  ) %>% arrange(fpr)
  
  p <- ggplot(roc_data, aes(x = fpr, y = sensitivity)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "grey60", linewidth = 0.5) +
    geom_line(linewidth = 1.1, color = "#0072B2") +
    annotate("text", x = 0.60, y = 0.18, size = 3.5, fontface = "bold",
             label = auc_text, color = "#000000") +
    scale_x_continuous(name = "1 - Specificity",
                       breaks = seq(0, 1, 0.2), limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(name = "Sensitivity",
                       breaks = seq(0, 1, 0.2), limits = c(0, 1), expand = c(0, 0)) +
    coord_fixed(ratio = 1) +
    labs(title = paste(marker_name, "|", outcome_name)) +
    theme_classic(base_size = 10, base_family = "sans") +
    theme(
      plot.title = element_text(size = 10, face = "bold", hjust = 0.5, margin = margin(b = 8)),
      axis.line = element_line(linewidth = 0.8, color = "black"),
      axis.ticks = element_line(linewidth = 0.8, color = "black"),
      axis.text = element_text(size = 9, face = "bold", color = "black"),
      axis.title = element_text(size = 10, face = "bold"),
      plot.margin = margin(t = 5, r = 5, b = 5, l = 5)
    )
  
  safe_name <- gsub("-", "_", marker_name)
  
  tiff(sprintf("%s_%s.tiff", prefix, safe_name),
       width = 3.8, height = 3.8, units = "in", res = 600, compression = "lzw")
  print(p)
  dev.off()
  
  pdf(sprintf("%s_%s.pdf", prefix, safe_name),
      width = 3.8, height = 3.8)
  print(p)
  dev.off()
  
  png(sprintf("%s_%s.png", prefix, safe_name),
      width = 3.8, height = 3.8, units = "in", res = 600)
  print(p)
  dev.off()
}

# ---------- 10. Generate Single-Marker Plots ----------
cat("\nGenerating individual ROC plots for All-Cause Mortality...\n")
for (nm in names(roc_ac)) {
  cat(sprintf("  ✓ %s\n", nm))
  plot_single_roc(
    roc_obj = roc_ac[[nm]],
    marker_name = nm,
    outcome_name = "All-Cause",
    prefix = "Single_ROC_AC"
  )
}

cat("\n=== CHARLS ROC analysis completed successfully ===\n")
cat("Files generated:\n")
cat("  - CHARLS_AllCause_ROC.tiff/.pdf/.png\n")
cat("  - Single_ROC_AC_*.tiff/.pdf/.png (12 files)\n")

# =============================================================================
# ROC 分析：12 个 CTI 衍生指标 vs 全因死亡 (CHARLS)
# 输出：各指标的 Optimal cutoff / Sensitivity / Specificity / Youden index / AUC(95%CI)
# 参考：pROC 包；charls 数据框来自 CHARLS_MASLD_processed.RData / .csv
# =============================================================================

# ---------- 1. 载包 ----------
library(dplyr)

# 若 charls 未加载，请先加载
# load("CHARLS_MASLD_processed.RData")   # 或 read.csv("CHARLS_MASLD_processed.csv")
if (!exists("charls")) stop("请先加载 charls（CHARLS 数据）")

# 确保结局为数值型 0/1（与参考代码处理方式一致）
charls$death_status <- as.numeric(as.character(charls$death_status))

# ---------- 2. 12 个 CTI 衍生指标 ----------
cti_vars <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
              "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
              "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")

# 检查变量是否齐全
missing_vars <- setdiff(cti_vars, names(charls))
if (length(missing_vars) > 0) {
  warning("charls 中缺少以下 CTI 变量：", paste(missing_vars, collapse = ", "))
}

# ---------- 3. 核心计算函数 ----------
calc_roc_metrics <- function(data, marker, outcome) {
  # 仅保留该指标与结局均非缺失的行
  sub <- data[!is.na(data[[marker]]) & !is.na(data[[outcome]]), ]
  if (n_distinct(sub[[outcome]]) < 2) {
    return(data.frame(Indicator = marker, Outcome = "AllCause",
                      Optimal_cutoff = NA, Sensitivity = NA,
                      Specificity = NA, Youden_index = NA,
                      AUC = NA, AUC_low = NA, AUC_high = NA,
                      N_events = NA, N_total = NA, stringsAsFactors = FALSE))
  }
  roc_obj <- roc(sub[[outcome]], sub[[marker]], quiet = TRUE)
  
  # 最优截断（默认最大化 Youden = sens + spe - 1）
  best <- coords(roc_obj, "best", ret = c("threshold","sensitivity","specificity"))
  youden <- best$sensitivity + best$specificity - 1
  
  # AUC 与 95% CI（DeLong 法，pROC 默认）
  ci_auc_obj <- ci.auc(roc_obj)
  
  data.frame(
    Indicator      = marker,
    Outcome        = "AllCause",
    Optimal_cutoff = round(as.numeric(best$threshold), 4),
    Sensitivity    = round(as.numeric(best$sensitivity), 4),
    Specificity    = round(as.numeric(best$specificity), 4),
    Youden_index   = round(as.numeric(youden), 4),
    AUC            = round(as.numeric(ci_auc_obj[2]), 4),  # 点估计
    AUC_low        = round(as.numeric(ci_auc_obj[1]), 4),  # 95%CI 下限
    AUC_high       = round(as.numeric(ci_auc_obj[3]), 4),  # 95%CI 上限
    N_events       = sum(sub[[outcome]] == 1, na.rm = TRUE),
    N_total        = nrow(sub),
    stringsAsFactors = FALSE
  )
}

# ---------- 4. 主循环：12 指标 ----------
results <- list()

for (m in cti_vars) {
  if (!m %in% names(charls)) next
  r <- calc_roc_metrics(charls, m, "death_status")
  results[[m]] <- r
  cat(sprintf("✓ %-10s | AUC=%.3f (95%%CI %.3f–%.3f) | cutoff=%.4g | sens=%.3f spe=%.3f youden=%.3f | 事件=%d/%d\n",
              m, r$AUC, r$AUC_low, r$AUC_high, r$Optimal_cutoff,
              r$Sensitivity, r$Specificity, r$Youden_index, r$N_events, r$N_total))
}

# ---------- 5. 合并与输出 ----------
roc_table <- bind_rows(results)   # dplyr::bind_rows
rownames(roc_table) <- NULL

cat("\n========== CHARLS ROC 汇总表（全因死亡） ==========\n")
print(roc_table[, c("Indicator","Optimal_cutoff","Sensitivity","Specificity",
                    "Youden_index","AUC","AUC_low","AUC_high","N_events","N_total")],
      row.names = FALSE)

# ---------- 6. 导出 CSV ----------
write.csv(roc_table, "Table_ROC_12CTI_CHARLS_AllCause.csv", row.names = FALSE)
cat("\n✅ 已导出 Table_ROC_12CTI_CHARLS_AllCause.csv\n")
###############################################################################
# Reviewer 1 / Comment 8 · CHARLS 时依 ROC —— 12 张单指标图 · ROC 部分（最终完整版）
#
# ★ 本轮范围（按用户要求收紧）：只做「时依 ROC 曲线 + AUC + 95% CI + 图 + 图注/表注」。
#   以下内容全部留待下一轮（等 NHANES 冻结规则数据上传后再做）：
#     · Youden 指数 / 最优截断值 / 敏感度 / 特异度及其 CI
#     · NHANES 推导规则在 CHARLS 原样评估 + 明确标注的再校准
#     · 「12 选 1」与阈值搜索的 optimism 校正
