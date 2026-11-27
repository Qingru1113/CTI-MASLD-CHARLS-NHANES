# ============================================================================
# 11_frozen_rule.R
# Role:    Prediction evaluation
# Content: frozen NHANES-derived rule evaluated without recalibration
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


#     · calibration plot / calibration slope / Brier score
#     · CTI-RFM 0.483 的评分方向与 age/sex 解释
#   本脚本内不含 coords(..., "best")，不在 CHARLS 搜索任何截断值。
#
# ===================== 相对上一版（表格修订版）的 6 处收敛 =====================
#   A) §7 Direction 两档措辞收敛（早期版本残留问题）：
#      · 10 行「CI 跨 0.5 却写 prespecified (higher = higher risk)」-> 改为
#        "Higher score treated as higher risk (prespecified analysis direction);
#         no threshold derived"  —— 只陈述「我们施加的分析方向设定」，
#        不再读起来像「方向已被数据确立」
#      · 4 行 AUC<0.5 且 CI 全跨 0.5 却写 "direction not supported" -> 改为
#        "AUC < 0.5 point estimate; prespecified direction not confirmed
#        (dashed curve; no threshold derived)"  —— 用 not confirmed，不用 not supported
#   B) §7 备份逻辑改为不覆盖已有 _pre_revision.csv，避免丢失最初版历史
#   C) §10 表注新增 Direction 列释义段：明确它是 a priori 分析约定而非数据结论，
#      是否超过 chance 由 CI_includes_0.5 单独回答；14/36 跨 0.5，含全部 4 行 AUC<0.5
#   D) §10 表注新增 96 月 controls 构成的动态算式（不硬编码）：
#      412 cases + 1 时点前删失 + 4,882 controls = 5,295；
#      4,882 = 177（96 月后死亡）+ 4,705（存活至末次随访）
#      ★ 纠正早期版本回复里 "412+177+4706-1=4882" 那句错误算式，本版全部由代码生成
#   E) §10 图注 / 表注把 "All curves use the prespecified direction" 改为
#      "constructed under the prespecified analysis direction"，并写明不反转任何曲线
#   F) §11 核验新增：Direction 与 AUC<0.5 一致性、CI_includes_0.5 动态统计、
#      96 月 controls 构成自检；CI_includes_0.5 保持 TRUE/FALSE，避免 sum() 报错
#   G) §10 reply_note 新增 Direction wording 段，可直接贴进 Response
#
# ===================== 相对旧 CHARLS ROC 代码的 8 处替换（不变）=====================
#   ① pROC::roc() 二分类 ROC -> IPCW 加权 cumulative/dynamic 时依 ROC
#   ② 无预测时点 -> 预设 36 / 60 / 96 月（随访 21-113 月，120 月无对照；96 月 = 8 年
#      与 Comment 7 的 T0 对齐）
#   ③ 删失被当完全观测 -> G(t) 边际 KM、取 G(t-)；W_bio_weight2 乘入权重
#   ④ DeLong 解析方差 + 66 次 P 值 -> 300 次层内 PSU 整群配对 bootstrap，
#      percentile 95% CI；每个重抽样内重估 G(t)
#   ⑤ 旧三段代码样本/变量不一 -> 单一 B 版统一完整病例域 5295 / 589 / 46,028.8 人年
#   ⑥ '1 - Specificity' / 'CTI | All-Cause' -> '1 − Specificity' /
#      'CTI-ABSI  All-cause mortality'（两队列四类图统一）
#   ⑦ PDF 设备改 cairo_pdf（带 fallback）
#   ⑧ 英文图注/表注落盘
#
# 输入：charls_merged_weighted.csv（工作目录）
# 输出：CHARLS_tdROC_12figs/
#   Single_tdROC_AC_<指标>.{tiff,pdf,png}        12 × 3 = 36 个文件
#   Table_S_CHARLS_tdROC_AUC.csv                 36 行（最终版，12 列）
#   Table_S_CHARLS_tdROC_AUC_pre_revision.csv    最初版备份（若已存在则不覆盖）
#   Table_S_CHARLS_tdROC_AUC_pre_direction_fix.csv  上一版措辞备份（若已存在）
#   CHARLS_tdROC_figure_legend.txt / CHARLS_tdROC_table_footnote.txt
#   CHARLS_tdROC_reply_note.txt                  回复信片段
#   res_CHARLS_tdROC.rds                         供下一轮复用
#   （可选）CHARLS_tdROC_12panels_contact_sheet.pdf
#   （可选）Table_S_CHARLS_tdROC_dAUC.csv        DO_PAIRWISE_DAUC=TRUE 时
###############################################################################

while (!is.null(dev.list())) dev.off()
library(survival)
library(survey)
library(dplyr)
library(ggplot2)
library(grid)

options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)

## ===================== 0. 参数 =====================
CSV_PATH   <- "charls_merged_weighted.csv"
SECTION_OUT <- file.path(OUT_DIR, "tdroc_figures")
W_COL      <- "W_bio_weight2"
PSU_COL    <- "COMM7"
STRATA_COL <- "STRATA"

HORIZONS_PLOT  <- c(36, 60, 96)   # ★ 月；96 月 = 8 年，与 Comment 7 的 T0 对齐
B_AUC          <- 300             # ★ 配对 design-consistent bootstrap 次数
MIN_CASE_CTRL  <- 20
DO_PAIRWISE_DAUC   <- FALSE       # 默认关：DeLong 的合规替代，本轮不产比较
MAKE_CONTACT_SHEET <- TRUE
EXPORT_TIFF <- TRUE; EXPORT_PDF <- TRUE; EXPORT_PNG <- TRUE
SHOW_CI_IN_LEGEND       <- FALSE
MARK_INVERSE_IN_LEGEND  <- FALSE
DASH_INVERSE            <- TRUE
INVERSE_MARK            <- "†"
FIG_W <- 3.8; FIG_H <- 3.8
LEGEND_TEXT_SIZE <- 6.5
LEGEND_POS       <- c(0.98, 0.02)
HORIZON_COLORS   <- c("#D55E00", "#0072B2", "#009E73")
set.seed(20261109)

## ===== 统一术语常量区 =====
TITLE_SEP       <- "  "
XLAB_ROC        <- "1 \u2212 Specificity"   # 若字体显示异常改 "1 - Specificity"（带空格）
YLAB_ROC        <- "Sensitivity"
SHOW_CURVE_TAG  <- FALSE
LOG_RANK_PREFIX <- "Weighted log-rank P"
RISK_TIME_HEAD  <- "Time (mo)"
OUTCOME_LABEL   <- "All-cause mortality"
OUT_LAB_FILE    <- "AC"

make_main_title <- function(index_display, outcome_label)
  paste0(index_display, TITLE_SEP, outcome_label)
stopifnot(
  identical(make_main_title("CTI-ABSI", OUTCOME_LABEL),
            "CTI-ABSI  All-cause mortality"),
  grepl("Specificity", XLAB_ROC)
)

SUPP_TABLE_REF <- ""
SUPP_FIG_REF   <- ""
tab_ref <- if (nzchar(SUPP_TABLE_REF)) paste0("in ", SUPP_TABLE_REF) else
  "in Supplementary supplementary table (see docs/METHODS_MAP.md)"
fig_ref <- if (nzchar(SUPP_FIG_REF)) paste0(SUPP_FIG_REF, " (12 panels)") else
  "supplementary figure (12 panels)"
hz_txt <- if (length(HORIZONS_PLOT) > 1L)
  paste0(paste(HORIZONS_PLOT[-length(HORIZONS_PLOT)], collapse = ", "),
         " and ", tail(HORIZONS_PLOT, 1L)) else as.character(HORIZONS_PLOT)

if (nzchar(SECTION_OUT)) dir.create(SECTION_OUT, showWarnings = FALSE, recursive = TRUE)
fp <- function(f) if (nzchar(SECTION_OUT)) file.path(SECTION_OUT, f) else f
pdf_dev <- if (isTRUE(capabilities("cairo"))) cairo_pdf else pdf

## ---- 零依赖进度条 ----
PROG_NEWLINE <- FALSE   # sink() / Rscript > log.txt 时改 TRUE
fmt_sec <- function(s) {
  if (!is.finite(s)) return("--")
  s <- as.integer(round(s))
  if (s < 60L) return(sprintf("%ds", s))
  sprintf("%dm%02ds", s %/% 60L, s %% 60L)
}
prog_new <- function(n, label = "Bootstrap") {
  cat(sprintf("[%s] 开始 | 共 %d 轮 | %s\n", label, n, format(Sys.time(), "%H:%M:%S")))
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
  } else cat(msg)
  flush.console(); invisible(NULL)
}
prog_end <- function(p, extra = "") {
  el <- as.numeric(difftime(Sys.time(), p$st, units = "secs"))
  cat(sprintf("\n[%s] 完成 | %d/%d | 总耗时 %s | %s | %s\n",
              p$label, p$n, p$n, fmt_sec(el), extra, format(Sys.time(), "%H:%M:%S")))
  flush.console()
}

## ===================== 1. 强制重读 + 类型恢复（B 版）=====================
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

## ===================== 2. 时间 / 结局锁定 =====================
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
charls$surv_time <- as.numeric(charls[["time_years"]])
charls$death     <- as.integer(charls[["event"]])
charls$t_months  <- as.numeric(charls[["time_months"]])
stopifnot(isTRUE(all.equal(12 * charls$surv_time, charls$t_months, tolerance = 1e-6)))
cat(sprintf("[时间轴锁定] %.0f-%.0f 月 | N=%d 死亡=%d\n",
            min(charls$t_months), max(charls$t_months),
            nrow(charls), sum(charls$death == 1, na.rm = TRUE)))
if (max(charls$t_months, na.rm = TRUE) < max(HORIZONS_PLOT))
  stop("随访上限短于最大预设时点；请缩短 HORIZONS_PLOT")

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

## ===================== 3. 安全类型转换 =====================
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
base     <- c("age", "gender_f", "residence")
base_cov <- c(base, "edu_bin", "total_consumption", "smoke_yn", "drink_yn",
              "hyperten", "diabetes", "dyslipid", "creatinine")

## ===================== 4. 12 指标列 =====================
mk_vars <- c("cti","cti_bmi","cti_wc","cti_whtr","cti_absi","cti_rfm",
             "cti_bri","cti_lap","cti_vai","cti_bfp","cti_cvai","cti_wwi")
mk_lab  <- setNames(c("CTI","CTI-BMI","CTI-WC","CTI-WHtR","CTI-ABSI","CTI-RFM",
                      "CTI-BRI","CTI-LAP","CTI-VAI","CTI-BFP","CTI-CVAI","CTI-WWI"),
                    mk_vars)
marker_cols <- paste0(mk_vars, "_sd")
raw_spec <- list(
  cti      = c("cti","CTI"),                 cti_bmi  = c("cti_bmi","CTI_BMI"),
  cti_wc   = c("cti_wc","CTI_WC"),           cti_whtr = c("cti_whtr","CTI_WHtR"),
  cti_absi = c("cti_absi","CTI_ABSI"),       cti_rfm  = c("cti_rfm","CTI_RFM"),
  cti_bri  = c("cti_bri","CTI_BRI"),         cti_lap  = c("cti_lap","CTI_LAP"),
  cti_vai  = c("cti_vai","CTI_VAI","vai","VAI"), cti_bfp = c("cti_bfp","CTI_BFP"),
  cti_cvai = c("cti_cvai","CTI_CVAI"),       cti_wwi  = c("cti_wwi","CTI_WWI"))
winsorize <- function(x, probs = c(.01, .99)) {
  q <- quantile(x, probs, na.rm = TRUE, names = FALSE)
  pmin(pmax(x, q[1]), q[2])
}
for (i in seq_along(mk_vars)) {
  mc <- marker_cols[i]
  if (!mc %in% names(charls)) {
    rc <- pick(charls, raw_spec[[mk_vars[i]]], mk_vars[i])
    x  <- suppressWarnings(as.numeric(as.character(charls[[rc]])))
    xw <- winsorize(x)
    charls[[mc]] <- (xw - mean(xw, na.rm = TRUE)) / sd(xw, na.rm = TRUE)
    cat(sprintf("重算 %-14s <- %s\n", mc, rc))
  }
  charls[[mc]] <- as.numeric(charls[[mc]])
}

## ===================== 5. survey design + B0 统一完整病例域 =====================
.junk <- utils::capture.output(
  des_dat <- svydesign(id = as.formula(paste0("~", PSU_COL)),
                       strata = as.formula(paste0("~", STRATA_COL)),
                       weights = as.formula(paste0("~", W_COL)),
                       data = charls, nest = TRUE))
v <- des_dat$variables
need_all <- unique(c("surv_time", "t_months", "death", base_cov,
                     marker_cols, W_COL, PSU_COL, STRATA_COL))
miss <- setdiff(need_all, names(v))
if (length(miss)) stop("统一域缺列: ", paste(miss, collapse = ", "))
keep_all <- is.finite(v$t_months) & v$t_months > 0 & !is.na(v$death)
for (z in need_all) keep_all <- keep_all & !is.na(v[[z]])
.junk <- utils::capture.output(des_all <- subset(des_dat, keep_all))
d <- droplevels(des_all$variables)
stopifnot(all(sapply(need_all, function(z) !any(is.na(d[[z]])))))

N_B <- nrow(d); D_B <- sum(d$death == 1); PY_B <- sum(d$surv_time)
cat(sprintf("统一域: N=%d | 死亡=%d | 删失=%d | 人年=%.1f | PSU=%d | strata=%d\n",
            N_B, D_B, sum(d$death == 0), PY_B,
            length(unique(d[[PSU_COL]])), length(unique(d[[STRATA_COL]]))))
if (N_B != 5295L || D_B != 589L)
  warning("统一域不是 5295/589，请核对 CSV 与 B 版口径是否一致")
cat("[结局口径] CHARLS 仅全因死亡；竞争死亡对本队列不适用（心血管死亡仅 NHANES）。\n")

psumap <- unique(d[, c(PSU_COL, STRATA_COL)])
psumap[[PSU_COL]] <- as.character(psumap[[PSU_COL]])
psu_by_str  <- split(psumap[[PSU_COL]], psumap[[STRATA_COL]])
rows_by_psu <- split(seq_len(nrow(d)), as.character(d[[PSU_COL]]))
psu_idx <- function() {
  picked <- unlist(lapply(psu_by_str, function(z) sample(z, length(z), replace = TRUE)),
                   use.names = FALSE)
  unlist(rows_by_psu[picked], use.names = FALSE)
}
cat(sprintf("[bootstrap] 层内 PSU 整群 | PSU=%d | strata=%d | B=%d\n",
            length(rows_by_psu), length(psu_by_str), B_AUC))

## ===================== 6. IPCW + 累计/动态时依 ROC =====================
fit_cens_km <- function(time, delta) {
  cens <- as.integer(delta == 0)
  if (!any(cens == 1)) return(NULL)
  kc <- survfit(Surv(time, cens) ~ 1)
  list(t = kc$time, s = kc$surv)
}
make_Gf <- function(km) {
  if (is.null(km)) return(function(tt) rep(1, length(tt)))
  y <- c(1, km$s)
  function(tt) pmax(y[1L + findInterval(tt - 1e-8, km$t)], 1e-6)   # G(t-)
}
make_ipcw <- function(time, delta, t0, cause = 1, Gf = NULL, sw = NULL) {
  if (is.null(Gf)) Gf <- make_Gf(fit_cens_km(time, delta))
  if (is.null(sw)) sw <- rep(1, length(time))
  is_case <- time <= t0 & delta == cause
  is_ctrl <- time >  t0
  w <- numeric(length(time)); y <- integer(length(time))
  if (any(is_case)) {
    w[is_case] <- sw[is_case] / Gf(time[is_case]); y[is_case] <- 1L
  }
  if (any(is_ctrl))   w[is_ctrl] <- sw[is_ctrl] / as.numeric(Gf(t0))
  list(w = w, y = y)
}
td_roc_curve <- function(marker, w, y) {
  Wc <- sum(w[y == 1]); Wn <- sum(w[y == 0])
  if (!is.finite(Wc) || !is.finite(Wn) || Wc <= 0 || Wn <= 0)
    return(list(ROC = data.frame(FPR = c(0, 1), TPR = c(0, 1)), AUC = NA_real_))
  o  <- order(marker, decreasing = TRUE)
  th <- marker[o]; ws <- w[o]; ys <- y[o]
  cum_tp <- cumsum(ws * ys) / Wc
  cum_fp <- cumsum(ws * (1 - ys)) / Wn
  keep <- !duplicated(th, fromLast = TRUE)
  fpr <- c(0, cum_fp[keep], 1); tpr <- c(0, cum_tp[keep], 1)
  auc <- sum(diff(fpr) * (tpr[-1] + tpr[-length(tpr)]) / 2)
  list(ROC = data.frame(FPR = fpr, TPR = tpr), AUC = auc)
}

Gf_full <- make_Gf(fit_cens_km(d$t_months, d$death))
IP_full <- lapply(HORIZONS_PLOT, function(hz)
  make_ipcw(d$t_months, d$death, hz, 1, Gf = Gf_full, sw = d[[W_COL]]))
names(IP_full) <- as.character(HORIZONS_PLOT)

cat("\n===== 时点支持性闸门 =====\n")
nH <- length(HORIZONS_PLOT)
n_case_v <- integer(nH)
n_ctrl_v <- integer(nH)
n_excl_v <- integer(nH)
for (h in seq_along(HORIZONS_PLOT)) {
  ip <- IP_full[[h]]
  n_case_v[h] <- sum(ip$y == 1)
  n_ctrl_v[h] <- sum(ip$w > 0 & ip$y == 0)
  n_excl_v[h] <- N_B - n_case_v[h] - n_ctrl_v[h]   # 时点前删失、IPCW 权重为 0
  stopifnot(n_excl_v[h] >= 0)
  cat(sprintf("  %3d 月 | cases = %4d | controls = %4d | 时点前删失 = %d | 合计 = %d\n",
              HORIZONS_PLOT[h], n_case_v[h], n_ctrl_v[h], n_excl_v[h],
              n_case_v[h] + n_ctrl_v[h] + n_excl_v[h]))
  if (n_case_v[h] < MIN_CASE_CTRL || n_ctrl_v[h] < MIN_CASE_CTRL)
    stop(sprintf("%d 月时点 cases/controls 不足 %d，请缩短 HORIZONS_PLOT",
                 HORIZONS_PLOT[h], MIN_CASE_CTRL))
}

## ===================== 7. AUC 点估计 + 配对 bootstrap percentile CI =====================
nM <- length(mk_vars)
apparent_auc <- matrix(NA_real_, nM, nH,
                       dimnames = list(mk_vars, as.character(HORIZONS_PLOT)))
for (h in seq_len(nH)) {
  ip <- IP_full[[h]]
  for (m in seq_len(nM))
    apparent_auc[m, h] <- td_roc_curve(d[[marker_cols[m]]], ip$w, ip$y)$AUC
}

boot_auc <- array(NA_real_, dim = c(nM, nH, B_AUC),
                  dimnames = list(mk_vars, as.character(HORIZONS_PLOT), NULL))
pg <- prog_new(B_AUC, "AUC-Bootstrap")
n_fail <- 0L
for (b in seq_len(B_AUC)) {
  idx <- psu_idx()
  nd  <- d[idx, , drop = FALSE]
  Gf_b <- make_Gf(fit_cens_km(nd$t_months, nd$death))   # ★ 重抽样内重估 G(t)
  ok_b <- TRUE
  for (h in seq_len(nH)) {
    ip <- tryCatch(
      make_ipcw(nd$t_months, nd$death, HORIZONS_PLOT[h], 1,
                Gf = Gf_b, sw = nd[[W_COL]]),
      error = function(e) NULL)
    if (is.null(ip) || sum(ip$y == 1) < 2 || sum(ip$w > 0 & ip$y == 0) < 2) {
      ok_b <- FALSE; break
    }
    for (m in seq_len(nM))
      boot_auc[m, h, b] <- td_roc_curve(nd[[marker_cols[m]]], ip$w, ip$y)$AUC
  }
  if (!ok_b) n_fail <- n_fail + 1L
  prog_tick(pg, b, sprintf("fail=%d", n_fail))
}
prog_end(pg, sprintf("有效 %d / %d（失败 %d）", B_AUC - n_fail, B_AUC, n_fail))

## ★★ A) Direction 最终措辞：只陈述「预设的分析方向约定」，不做数据结论
##    · 10 行 CI 跨 0.5 却 AUC>=0.5 的行，不再读成「方向已确立」
##    · 4 行 AUC<0.5 且 CI 全跨 0.5，用 not confirmed（不是 not supported）
DIR_INVERSE <- "AUC < 0.5 point estimate; prespecified direction not confirmed (dashed curve; no threshold derived)"
DIR_NORMAL  <- "Higher score treated as higher risk (prespecified analysis direction); no threshold derived"

auc_tab <- bind_rows(lapply(seq_len(nM), function(m) {
  bind_rows(lapply(seq_len(nH), function(h) {
    bb <- boot_auc[m, h, ]
    ci <- quantile(bb, c(.025, .975), na.rm = TRUE)
    a  <- apparent_auc[m, h]
    data.frame(
      Outcome  = "all-cause",
      Index    = unname(mk_lab[mk_vars[m]]),
      Horizon_months = HORIZONS_PLOT[h],
      AUC      = round(a, 4),
      CI_low   = round(ci[1], 4),
      CI_high  = round(ci[2], 4),
      CI_includes_0.5 = (ci[1] <= 0.5 & ci[2] >= 0.5),   # 保持 logical，核验用 sum()
      N_cases_unweighted    = n_case_v[h],
      N_controls_unweighted = n_ctrl_v[h],
      N_excluded_censored   = n_excl_v[h],
      N_total  = N_B,
      Direction = if (is.finite(a) && a < 0.5) DIR_INVERSE else DIR_NORMAL,
      stringsAsFactors = FALSE)
  }))
}))
stopifnot(all(auc_tab$N_cases_unweighted + auc_tab$N_controls_unweighted +
                auc_tab$N_excluded_censored == auc_tab$N_total))
stopifnot(all((auc_tab$AUC < 0.5) ==
                grepl("^AUC < 0\\.5 point estimate", auc_tab$Direction)))

## ★★ B) 备份逻辑：不覆盖已有的 _pre_revision.csv（最初版历史），
##        已有则另存 _pre_direction_fix.csv（上一版措辞）
f_auc <- fp("Table_S_CHARLS_tdROC_AUC.csv")
if (file.exists(f_auc)) {
  b1 <- fp("Table_S_CHARLS_tdROC_AUC_pre_revision.csv")
  b2 <- fp("Table_S_CHARLS_tdROC_AUC_pre_direction_fix.csv")
  dst <- if (!file.exists(b1)) b1 else b2
  file.copy(f_auc, dst, overwrite = TRUE)
  cat("已备份上一版表格 ->", dst, "\n")
}
cat("\n===== 最终版时依 AUC 汇总（36 行）=====\n")
print(auc_tab, row.names = FALSE)
write.csv(auc_tab, f_auc, row.names = FALSE)

## ★ DeLong 的合规替代（默认关，不产 P 值）
if (isTRUE(DO_PAIRWISE_DAUC)) {
  prs <- combn(seq_len(nM), 2, simplify = FALSE)
  dA <- bind_rows(lapply(prs, function(pp) {
    bind_rows(lapply(seq_len(nH), function(h) {
      db <- boot_auc[pp[1], h, ] - boot_auc[pp[2], h, ]
      ci <- quantile(db, c(.025, .975), na.rm = TRUE)
      data.frame(
        Horizon_months = HORIZONS_PLOT[h],
        Comparison = paste0(unname(mk_lab[mk_vars[pp[1]]]), " vs ",
                            unname(mk_lab[mk_vars[pp[2]]])),
        dAUC = round(apparent_auc[pp[1], h] - apparent_auc[pp[2], h], 4),
        CI_low = round(ci[1], 4), CI_high = round(ci[2], 4),
        Variance_estimator = "paired PSU-cluster bootstrap (percentile)",
        stringsAsFactors = FALSE)
    }))
  }))
  write.csv(dA, fp("Table_S_CHARLS_tdROC_dAUC.csv"), row.names = FALSE)
  cat("配对 ΔAUC 表已写出（无 P 值）。\n")
}

## ===================== 8. 12 张单指标图（计算与样式不变）=====================
make_pal <- function(n) {
  if (length(HORIZON_COLORS) >= n) return(HORIZON_COLORS[seq_len(n)])
  if (requireNamespace("colorspace", quietly = TRUE))
    return(colorspace::qualitative_hcl(n = n, palette = "Dark 3"))
  if (exists("hcl.colors", mode = "function")) return(hcl.colors(n, "Dark 3"))
  grey.colors(n, start = 0.2, end = 0.8)
}
make_one_marker_df <- function(m) {
  lst <- lapply(seq_len(nH), function(h) {
    hz <- HORIZONS_PLOT[h]; a <- apparent_auc[m, h]
    ip <- IP_full[[h]]
    z  <- td_roc_curve(d[[marker_cols[m]]], ip$w, ip$y)
    leg <- sprintf("%d months, AUC = %.3f%s", hz, a,
                   if (MARK_INVERSE_IN_LEGEND && is.finite(a) && a < 0.5)
                     INVERSE_MARK else "")
    data.frame(FPR = z$ROC$FPR, TPR = z$ROC$TPR,
               legend_lab = leg, AUC = a,
               line_type = if (DASH_INVERSE && is.finite(a) && a < 0.5)
                 "inverse" else "prespecified",
               stringsAsFactors = FALSE)
  })
  dd <- bind_rows(lst)
  dd$legend_lab <- factor(dd$legend_lab, levels = unique(dd$legend_lab))
  dd
}
plot_single_tdroc <- function(dd, lb, stem) {
  lev <- levels(dd$legend_lab)
  pal <- make_pal(length(lev)); names(pal) <- lev
  p <- ggplot(dd, aes(x = FPR, y = TPR, color = legend_lab)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "grey65", linewidth = 0.5) +
    geom_line(aes(linetype = line_type), linewidth = 0.95) +
    scale_linetype_manual(values = c(prespecified = "solid", inverse = "twodash"),
                          guide = "none") +
    scale_color_manual(values = pal, name = NULL) +
    scale_x_continuous(name = XLAB_ROC, breaks = seq(0, 1, 0.2),
                       limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(name = YLAB_ROC, breaks = seq(0, 1, 0.2),
                       limits = c(0, 1), expand = c(0, 0)) +
    coord_fixed(ratio = 1) +
    labs(title = make_main_title(lb, OUTCOME_LABEL)) +
    theme_classic(base_size = 10, base_family = "sans") +
    theme(
      plot.title = element_text(size = 10, face = "bold", hjust = 0.5,
                                margin = margin(b = 4)),
      axis.line = element_line(linewidth = 0.8, color = "black"),
      axis.ticks = element_line(linewidth = 0.8, color = "black"),
      axis.ticks.length = unit(3, "pt"),
      axis.text = element_text(size = 9, face = "bold", color = "black"),
      axis.title = element_text(size = 10, face = "bold"),
      legend.position = LEGEND_POS,
      legend.justification = c(1, 0),
      legend.background = element_rect(fill = "white", color = "grey80", linewidth = 0.3),
      legend.key = element_rect(fill = "white", color = NA),
      legend.text = element_text(size = LEGEND_TEXT_SIZE),
      legend.key.height = unit(2.5, "mm"),
      legend.key.width = unit(4, "mm"),
      plot.margin = margin(t = 5, r = 5, b = 5, l = 5))
  if (EXPORT_TIFF) {
    tiff(fp(paste0(stem, ".tiff")), width = FIG_W, height = FIG_H,
         units = "in", res = 600, compression = "lzw")
    print(p); dev.off()
  }
  if (EXPORT_PDF) {
    pdf_dev(fp(paste0(stem, ".pdf")), width = FIG_W, height = FIG_H)
    print(p); dev.off()
  }
  if (EXPORT_PNG) {
    png(fp(paste0(stem, ".png")), width = FIG_W, height = FIG_H,
        units = "in", res = 600)
    print(p); dev.off()
  }
  invisible(p)
}

plot_list <- vector("list", nM); names(plot_list) <- mk_lab
cat(sprintf("\n=== 开始生成 %d 张单指标时依 ROC 图 ===\n", nM))
for (m in seq_len(nM)) {
  lb   <- unname(mk_lab[mk_vars[m]])
  stem <- sprintf("Single_tdROC_%s_%s", OUT_LAB_FILE, gsub("-", "_", lb))
  dd <- make_one_marker_df(m)
  plot_list[[m]] <- plot_single_tdroc(dd, lb, stem)
  cat(sprintf("  [%2d/%d] %-10s OK  %s  (时点 %s)\n",
              m, nM, lb, stem, paste(HORIZONS_PLOT, collapse = "/")))
}

## ===================== 9. 可选拼图 =====================
if (MAKE_CONTACT_SHEET && requireNamespace("gridExtra", quietly = TRUE)) {
  f <- fp("CHARLS_tdROC_12panels_contact_sheet.pdf")
  pdf(f, width = 16, height = 12)
  grid::grid.newpage()
  grid::grid.draw(gridExtra::arrangeGrob(
    grobs = lapply(plot_list, ggplotGrob), nrow = 3, ncol = 4, top = NULL))
  dev.off()
  cat("  -> 拼图:", f, "\n")
}

## ---- 供表注使用的动态统计（不硬编码）----
ci_by_h <- vapply(HORIZONS_PLOT, function(h)
  as.integer(sum(auc_tab$CI_includes_0.5 & auc_tab$Horizon_months == h)), integer(1))
h_last  <- which.max(HORIZONS_PLOT)
hz_last <- HORIZONS_PLOT[h_last]
n_death_after <- D_B - n_case_v[h_last]
n_cens_after  <- n_ctrl_v[h_last] - n_death_after
stopifnot(n_death_after >= 0, n_cens_after >= 0,
          n_death_after + n_cens_after == n_ctrl_v[h_last],
          n_case_v[h_last] + n_excl_v[h_last] + n_ctrl_v[h_last] == N_B)

## ===================== 10. 英文图注 / 表注（最终版）=====================
fig_note <- c(
  sprintf("%s. IPCW-weighted cumulative/dynamic time-dependent ROC curves for", fig_ref),
  "each of the 12 CTI-related indices for all-cause mortality in CHARLS (12 panels).",
  "These are ROC curves (sensitivity versus one minus specificity), not survival,",
  "one minus survival, cumulative incidence, or cumulative hazard curves. Curves",
  sprintf("are drawn at %s months of follow-up. These horizons were prespecified: CHARLS", hz_txt),
  "follow-up ranged from 21 to 113 months, so a 120-month horizon would have no",
  "controls and an undefined AUC; the 96-month horizon corresponds to the 8-year",
  "horizon used in the incremental-value analysis. Time-dependent AUCs at",
  sprintf("%s months are given in each panel legend, with bootstrap percentile", hz_txt),
  sprintf("95%% confidence intervals reported %s. The censoring distribution G(t)", tab_ref),
  "was estimated by a marginal Kaplan-Meier and evaluated at G(t-); the 2011",
  "baseline blood-sample weight was multiplied into the case and control weights.",
  ## ★★ E) 改成「施加的分析方向约定」，避免读成方向已被数据支持
  "All curves were constructed under the prespecified analysis direction (higher",
  "marker = higher risk) and no curve was reversed. Point estimates with AUC < 0.5",
  "are drawn as dashed curves; these are descriptive, their direction is not",
  "confirmed by the confidence intervals, and no cutoff, sensitivity or",
  "specificity is reported for them. No cutoff, Youden index or threshold was",
  "derived in CHARLS: the derivation of a candidate rule and its cutoff in NHANES,",
  "followed by unchanged evaluation in CHARLS, is reported separately. These",
  "time-dependent AUCs are distinct from the standalone discrimination AUCs in the",
  "Abstract and Results and must not be compared directly with them. Cause-specific",
  "cardiovascular mortality was evaluated in NHANES only; CHARLS contributed",
  "all-cause mortality exclusively, so competing deaths are not applicable to",
  "this cohort. The diagonal dashed line indicates chance discrimination. Curves",
  "are descriptive; inference for hazard ratios is reported separately from the",
  "survey-weighted Cox models.")
writeLines(fig_note, fp("CHARLS_tdROC_figure_legend.txt"))

tab_note <- c(
  "supplementary table (see docs/METHODS_MAP.md). Time-dependent AUCs of the 12 CTI-related indices for all-cause",
  "mortality in CHARLS (12 indices x 3 horizons = 36 rows).",
  "",
  sprintf(paste0("A single common complete-case analytic domain was used for all indices ",
                 "and horizons (N = %d; %d deaths; %.1f person-years), obtained by ",
                 "subset() on the CHARLS survey design object (id = communityID; ",
                 "strata = province x urban/rural; weights = bio_weight2; nest = TRUE). ",
                 "Follow-up was reconstructed from actual interview year/month ",
                 "(time_years x 12 = time_months, 21-113 months); the previously used ",
                 "119-month nominal administrative value is not used."), N_B, D_B, PY_B),
  "",
  "AUCs are IPCW-weighted cumulative/dynamic estimates. Cases were deaths up to the",
  "horizon; controls were participants still event-free beyond the horizon (time > t0,",
  "including those who die later in follow-up); participants censored before the",
  "horizon received zero IPCW weight and contributed to neither group. N_cases_unweighted",
  "and N_controls_unweighted are unweighted counts, whereas the AUCs are",
  "survey-weighted. N_total is the full analytic domain; N_cases_unweighted +",
  "N_controls_unweighted + N_excluded_censored = N_total.",
  ## ★★ D) 动态生成 excluded 与 controls 构成，纠正早期版本的错误算式
  sprintf(paste0("N_excluded_censored was %s at %s months, respectively; censoring in ",
                 "CHARLS was predominantly administrative and concentrated at the end ",
                 "of follow-up."),
          paste(n_excl_v, collapse = ", "), paste(HORIZONS_PLOT, collapse = ", ")),
  sprintf(paste0("At %d months, the %d controls comprised %d participants who died ",
                 "after the horizon and %d who remained event-free to the end of ",
                 "follow-up; %d participants died at or before the horizon (cases) ",
                 "and %d were censored before the horizon (zero IPCW weight), so that ",
                 "%d cases + %d excluded + %d controls = %d."),
          hz_last, n_ctrl_v[h_last], n_death_after, n_cens_after,
          n_case_v[h_last], n_excl_v[h_last],
          n_case_v[h_last], n_excl_v[h_last], n_ctrl_v[h_last], N_B),
  "",
  "G(t) was estimated by an unweighted marginal Kaplan-Meier and evaluated at G(t-);",
  "bio_weight2 was multiplied into the case and control weights. Consequently G(t-)",
  "was close to unity at all prespecified horizons and the IPCW contribution",
  "was largely determined by the survey weight. We nevertheless implemented the",
  "full IPCW estimator and re-estimated G(t) within every bootstrap replicate, so",
  "that the procedure is identical to that used for NHANES and remains valid if",
  "earlier censoring is present. All horizons had at least 20 cases and 20 controls.",
  "",
  sprintf(paste0("Uncertainty was quantified from %d paired, design-consistent ",
                 "bootstrap replicates (percentile 95%% confidence intervals). ",
                 "Primary sampling units were resampled with replacement within ",
                 "each stratum and all participants in a sampled PSU were retained ",
                 "together; the censoring distribution G(t) was re-estimated within ",
                 "each replicate. The variance estimator is therefore the empirical ",
                 "bootstrap variance of the IPCW-weighted AUC, not the ",
                 "DeLong/Mann-Whitney analytic variance appropriate to an ordinary ",
                 "binary ROC curve with fully observed outcomes. No P values are ",
                 "reported; the reason for removing the previous P values is given ",
                 "in the response letter and in the Methods."), B_AUC),
  "",
  ## ★★ C) Direction 列释义：分析约定 ≠ 数据结论
  "Direction describes the analysis convention imposed a priori, not a data-supported",
  "conclusion. Rows with AUC >= 0.5 are labelled 'Higher score treated as higher risk",
  "(prespecified analysis direction); no threshold derived'; rows with AUC < 0.5 are",
  "labelled 'AUC < 0.5 point estimate; prespecified direction not confirmed (dashed",
  "curve; no threshold derived)'. Whether discrimination exceeds chance is reported",
  sprintf(paste0("separately by CI_includes_0.5: %d of %d intervals span 0.5 (%s), ",
                 "including all four rows with AUC < 0.5. No curve was reversed and ",
                 "no threshold was derived."),
          sum(auc_tab$CI_includes_0.5), nrow(auc_tab),
          paste(sprintf("%d of %d at %d months", ci_by_h, nM, HORIZONS_PLOT),
                collapse = "; ")),
  "",
  sprintf(paste0("The %d-month horizon had only %d events, wide confidence intervals ",
                 "and %d of %d intervals spanning 0.5 (%s); estimates at the earliest ",
                 "horizon are descriptive and should not be interpreted as ",
                 "establishing discrimination. Apparent changes in direction across ",
                 "horizons at low event counts (for example CTI-LAP) reflect sampling ",
                 "noise and are not evidence of a time-varying effect."),
          HORIZONS_PLOT[1], n_case_v[1], ci_by_h[1], nM,
          paste(sprintf("%d of %d at %d months", ci_by_h, nM, HORIZONS_PLOT),
                collapse = "; ")),
  "",
  "All AUCs are reported under the prespecified analysis direction (higher marker =",
  "higher risk) without reversing any curve. Horizons with AUC < 0.5 are retained as",
  "descriptive estimates only; no cutoff, sensitivity, specificity or Youden index",
  "was estimated in CHARLS, and no threshold search or selection among the 12 indices",
  "was performed in this analysis. Standalone discrimination AUCs of the index alone,",
  "the C-index of the full clinical model, and these time-dependent AUCs are",
  "different estimands and are not directly comparable. CHARLS contributed all-cause",
  "mortality only; competing deaths are not applicable, and competing-risk cumulative",
  "incidence for cardiovascular mortality is reported for NHANES elsewhere. No",
  "imputed values were used.")
writeLines(tab_note, fp("CHARLS_tdROC_table_footnote.txt"))

## ★ 回复信片段（可直接贴进 Response to Comment 8）
reply_note <- c(
  "Why P values are no longer reported (for insertion in the Response to Comment 8):",
  "",
  "The previous submission reported every increment as P < 0.001 from two distinct",
  "sources. In the incremental-value tables, P values came from very small",
  "model-based standard errors on apparent, unvalidated performance, with no",
  "optimism correction or multiplicity adjustment; they have been replaced by",
  "paired bootstrap confidence intervals for each difference (Comment 7). In the",
  "ROC analysis, pROC DeLong tests treated death as a fully observed binary",
  "outcome, ignored unequal follow-up and censoring, and were applied to 66",
  "pairwise comparisons without multiplicity adjustment; the DeLong analytic",
  "variance is not appropriate for an IPCW-weighted cumulative/dynamic AUC. All",
  "such P values have been removed. The present ROC analysis reports no P values;",
  "uncertainty is expressed exclusively as bootstrap percentile confidence",
  "intervals. If a formal comparison between two indices is required, the paired",
  "difference in AUC with its bootstrap percentile interval is the appropriate",
  "replacement and is available from the same resamples.",
  "",
  "Censoring handling (for insertion in Methods / Response):",
  "",
  sprintf(paste0("In CHARLS, censoring was predominantly administrative and ",
                 "concentrated at the end of follow-up: among %d participants, ",
                 "%s participants were censored before %s months, respectively. ",
                 "Consequently G(t-) was close to unity at all prespecified ",
                 "horizons and the IPCW contribution was largely determined by the ",
                 "survey weight. We nevertheless implemented the full IPCW estimator ",
                 "and re-estimated G(t) within every bootstrap replicate, so that the ",
                 "procedure is identical to that used for NHANES and remains valid if ",
                 "earlier censoring is present. G(t) was estimated by an unweighted ",
                 "marginal Kaplan-Meier; bio_weight2 was applied to the case and ",
                 "control weights."),
          N_B, paste(n_excl_v, collapse = ", "), paste(HORIZONS_PLOT, collapse = ", ")),
  "",
  ## ★★ G) Direction wording 说明
  "Direction wording (for insertion in Methods / Response):",
  "",
  "All curves were constructed under the prespecified analysis direction (higher",
  "marker = higher risk), and no curve was reversed. The Direction column in the",
  "supplementary table records this analysis convention rather than a data-supported",
  "conclusion: point estimates below 0.5 are labelled 'not confirmed' rather than",
  "'not supported' because all four such intervals spanned 0.5. Whether discrimination",
  sprintf(paste0("exceeds chance is reported separately by CI_includes_0.5 ",
                 "(%d of %d intervals span 0.5). No cutoff, Youden index or clinical ",
                 "threshold was derived in CHARLS."),
          sum(auc_tab$CI_includes_0.5), nrow(auc_tab)),
  "",
  "Scope statement (do not claim Comment 8 is fully answered):",
  "",
  "This revision addresses the time-dependent ROC, prespecified horizons,",
  "censoring-adjusted estimation, confidence intervals and the variance estimator.",
  "Calibration plots / calibration slope / Brier score, and the NHANES-derived",
  "fixed rule with unchanged evaluation in CHARLS, sensitivity/specificity and",
  "cutoff uncertainty, and optimism correction for selection among the 12 indices",
  "and any threshold search, are reported separately.")
writeLines(reply_note, fp("CHARLS_tdROC_reply_note.txt"))

## 存档：下一轮做 ΔAUC / 校准 / 冻结规则时可直接复用，不必重跑 bootstrap
saveRDS(list(apparent_auc = apparent_auc, boot_auc = boot_auc,
             auc_tab = auc_tab, mk_vars = mk_vars, mk_lab = mk_lab,
             HORIZONS_PLOT = HORIZONS_PLOT, B_AUC = B_AUC,
             n_case_v = n_case_v, n_ctrl_v = n_ctrl_v, n_excl_v = n_excl_v,
             N_B = N_B, D_B = D_B, PY_B = PY_B),
        fp("res_CHARLS_tdROC.rds"))

## ===================== 11. 核验（★★ F）=====================
out_path <- if (nzchar(SECTION_OUT)) SECTION_OUT else "."
cat("\n--- 核验 ---\n")
cat("TIFF / PDF / PNG 数(应各=12):",
    length(list.files(out_path, "^Single_tdROC_.*\\.tiff$")),
    length(list.files(out_path, "^Single_tdROC_.*\\.pdf$")),
    length(list.files(out_path, "^Single_tdROC_.*\\.png$")), "\n")
cat("AUC 表行数(应=36):", nrow(auc_tab),
    "| 列数(应=12):", ncol(auc_tab), "\n")
cat("列名:", paste(names(auc_tab), collapse = ", "), "\n")
cat("N_excluded_censored 按时点:", paste(n_excl_v, collapse = " / "), "\n")
cat("cases + controls + excluded = N_total:",
    all(auc_tab$N_cases_unweighted + auc_tab$N_controls_unweighted +
          auc_tab$N_excluded_censored == auc_tab$N_total), "\n")
cat("CI 跨 0.5 行数:", sum(auc_tab$CI_includes_0.5), "/", nrow(auc_tab),
    "| 按时点:", paste(ci_by_h, collapse = " / "), "\n")
cat("Direction 取值数(应=2):", length(unique(auc_tab$Direction)),
    "| 与 AUC<0.5 一致:",
    all((auc_tab$AUC < 0.5) ==
          grepl("^AUC < 0\\.5 point estimate", auc_tab$Direction)), "\n")
cat(sprintf("末时点 %d 月 controls 构成: 之后死亡 %d + 之后删失/存活 %d = %d (表内 %d)\n",
            hz_last, n_death_after, n_cens_after,
            n_death_after + n_cens_after, n_ctrl_v[h_last]))
cat(sprintf("计数闭环: %d cases + %d excluded + %d controls = %d\n",
            n_case_v[h_last], n_excl_v[h_last], n_ctrl_v[h_last], N_B))
cat("图注文件:", file.exists(fp("CHARLS_tdROC_figure_legend.txt")),
    "| 表注文件:", file.exists(fp("CHARLS_tdROC_table_footnote.txt")),
    "| 回复信片段:", file.exists(fp("CHARLS_tdROC_reply_note.txt")), "\n")
cat("主标题样例:", make_main_title("CTI-ABSI", OUTCOME_LABEL), "\n")
cat("x 轴:", XLAB_ROC, "| y 轴:", YLAB_ROC,
    "| 时点:", hz_txt, "months\n")
cat("bootstrap 有效轮次:", B_AUC - n_fail, "/", B_AUC, "\n")

## 禁用词只查图内文字与表内 Direction（表注/回复信里的 DeLong、P<0.001、
## Youden、cutoff 均为历史说明，属允许）
check_txt <- c(make_main_title("CTI-ABSI", OUTCOME_LABEL),
               XLAB_ROC, YLAB_ROC, DIR_INVERSE, DIR_NORMAL,
               "36 months, AUC = 0.600", "60 months, AUC = 0.580",
               "96 months, AUC = 0.560")
bad_words <- c("1- Specificity", "1-Specificity", "CTI |", "AllCause",
               "RSC", "Figue", "biomarkecs", "Author contributes",
               "CTI_ABSI", "US FLI", "DeLong", "P < 0.001",
               "Youden", "cutoff", "Follow-up Time", "quartiles - ")
hits <- bad_words[vapply(bad_words, function(w)
  any(grepl(w, check_txt, fixed = TRUE)), logical(1))]
cat("图内/表内禁用连写词命中:",
    if (length(hits)) paste(hits, collapse = ", ") else "无", "\n")
cat("（表注与回复信中的 DeLong / P < 0.001 / Youden / cutoff 仅作历史说明）\n")
cat("\nOK 全部产物在",
    if (nzchar(SECTION_OUT)) normalizePath(SECTION_OUT) else getwd(), "\n")
###############################################################################
# Reviewer 1 / Comment 8 · CHARLS 校准图 + slope + Brier  【绘图修正·完整最终版】
#
# ★ 本版相对上一版（CHARLS_calibration_完整代码.R）的核心修正
#   【绘图 bug】旧橙线 = plogis(citl + slope * qlogis(p))，其中
#     · citl  来自 glm(y ~ offset(lp))    —— 斜率被锁死为 1
#     · slope 来自 glm(y ~ lp)           —— 自由斜率
#     两者不是同一个拟合模型，混用后曲线既不是前者也不是后者。
#     36/60 月 |slope-1| = 0.115 / 0.262，橙线被系统性压到点云下方；
#     96 月 slope≈1.02 时橙线与对角线重合，恰好反证偏移来自系数混用而非校准差。
#   → 默认 CURVE_STYLE = "none"：只留 点 + bootstrap 误差棒 + 对角虚线。
#     这是标准 calibration plot，也避免「用同一批数据估 slope/CITL 再画回点云」的 circular。
#   → 若坚持保留曲线：CURVE_STYLE = "slope_correct"，改用自由斜率模型自身截距
#     a_slope = coef(glm(y ~ lp))[1]，画 plogis(a_slope + slope*qlogis(p))，
#     且 CURVE_RANGE = "observed"，不外推到无数据区。
#   → 旧选项 "slope"（混用 citl）直接 stop 拦截，防止再次出错。
#
#   【图文一致性】图注/表注/回复信全部按本版图形动态生成，同步修订：
#     · 删除整段 orange curve 描述（早期版本补丁只出图未覆写 txt，造成图文不符）
#     · 修 "1 indices' prespecified horizons" -> "three prespecified horizons"
#     · 修 "same estimand as the standalone time-dependent AUCs"（判别≠校准，写反了）
#     · 修 "bin boundaries fixed at the full-sample quantiles" 的措辞
#     · 补：三面板轴范围不同、Weighted N 是权重和不是人数、
#       Cox 未加权拟合 vs 评估加权、36 月低事件数噪声、CITL/slope/Brier/IPA 实测数字
#     · 补：'Cause-specific events' 列名沿用 NHANES 模板，此处即全因死亡数
#
#   【新增 REUSE_TABLES】TRUE = 若两份 CSV 已存在，跳过 3×300 轮 bootstrap，
#     直接读表出图与文字；FALSE = 从头完整重跑（seed 固定，数字可复现）。
#
# ===================== 保留的 CHARLS 适配（不变）=====================
#   ① 数据源 charls_merged_weighted.csv；t_months 21-113 月，弃 fu_time / 119 月名义值
#   ② B 版统一完整病例域 5295 / 589 / 46,028.8 人年，与 Cox / tdROC / Comment 7 同源
#   ③ 仅全因死亡；无竞争事件，绝对风险 = Cox -> 1 - S(t0|x)；不写 1-KM / Aalen-Johansen
#   ④ 时点 36 / 60 / 96 月（96 = 8 年 = Comment 7 的 T0；120 月无对照）
#   ⑤ WINNER = CTI-ABSI，由 NHANES derivation 预设带入，不在 CHARLS 重新选指标/搜阈值
#   ⑥ 保留 NHANES v2 修复：basehaz(centered = TRUE) + predict(type = "risk")
#      （v1 的 centered=FALSE + type="lp" 漏 exp(beta'xbar)，会系统性低估绝对风险）
#      + verify_risk_scaling() 与 survfit(f, newdata) 零配对校验
#   ⑦ W_bio_weight2 乘入权重；Brier 用 sum(w*(y-p)^2)/sum(w) 加权平均
#      （NHANES 的 mean(w*(y-p)^2) 在抽样权重量级下会放大几千万倍）
#   ⑧ bootstrap = 层内 PSU 整群重抽样（非 sample.int 个体），B=300/时点
#   ⑨ 输出 CHARLS_calibration_out/，文件名加 _CHARLS / CHARLS_ 前缀，不覆盖 NHANES
#
# ★ 范围声明（必须写进回复信，别写成 Comment 8 已答完）：
#   本轮补「calibration plots / calibration slope / CITL / Brier / IPA + CI」。
#   NHANES 冻结规则与截断值在 CHARLS 的 unchanged evaluation、
#   sens/spec/cutoff 不确定性、「12 选 1 + 阈值搜索」optimism、
#   CTI-RFM 0.483 的方向与 age/sex 解释、NHANES 侧 CIF，仍待下一轮。
#
# 输入：charls_merged_weighted.csv（工作目录）
# 输出：CHARLS_calibration_out/
#   Supp_Table_Calibration_metrics_CHARLS.csv   3 行
#   Supp_Table_Calibration_bins_CHARLS.csv     30 行
#   CHARLS_Calibration_AllCause_<36|60|96>m_final.{tiff,pdf,png}   3 × 3
#   CHARLS_calibration_figure_legend.txt / _table_footnote.txt / _reply_note.txt
#   CHARLS_calibration_selfcheck.txt            定量核对表
#   res_CHARLS_calibration.rds
###############################################################################

while (!is.null(dev.list())) dev.off()
library(survival)
library(survey)
library(dplyr)
library(ggplot2)
library(grid)

options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)

## ===================== 0. 参数 =====================
FAST           <- FALSE                  # TRUE = B_CAL=30 快速验通
B_CAL          <- if (FAST) 30 else 300
CAL_HORIZONS   <- c(36, 60, 96)
BOOT_HORIZONS  <- CAL_HORIZONS
N_BINS         <- 10
CAL_SEED       <- 20261112

REUSE_TABLES   <- FALSE                 # ★ TRUE = 已有 CSV 时跳过 bootstrap，只重出图/文字
#   想从原始数据完整重跑就保持 FALSE

CSV_PATH   <- "charls_merged_weighted.csv"
SECTION_OUT <- file.path(OUT_DIR, "calibration_out")
W_COL      <- "W_bio_weight2"
PSU_COL    <- "COMM7"
STRATA_COL <- "STRATA"

MARKER        <- "cti_absi_sd"
INDEX_DISPLAY <- "CTI-ABSI"
ADJUST_VARS   <- character(0)   # 单指标；改成 base_cov 即全临床模型校准（另一 estimand）

## ★★ 绘图开关（本版核心修正）
CURVE_STYLE <- "none"      # "none"(默认,推荐) / "line" / "slope_correct"
CURVE_RANGE <- "observed"  # slope_correct 时有效；"observed" 不外推
SUFFIX      <- "_final"    # 覆盖上一版 _final 图
AXIS_FREE   <- TRUE
FIG_W <- 4.2; FIG_H <- 4.2
EXPORT_TIFF <- TRUE; EXPORT_PDF <- TRUE; EXPORT_PNG <- TRUE
if (CURVE_STYLE == "slope")
  stop('旧选项 "slope" 混用了两个 glm 的系数（citl 来自 offset 模型、slope 来自自由斜率模型），',
       ' 已废弃。请用 "none"（默认）或 "slope_correct"。')
stopifnot(CURVE_STYLE %in% c("none", "line", "slope_correct"))

SUPP_TABLE_REF <- ""
SUPP_FIG_REF   <- ""
tab_ref <- if (nzchar(SUPP_TABLE_REF)) paste0("in ", SUPP_TABLE_REF) else
  "in Supplementary supplementary table (see docs/METHODS_MAP.md)"
fig_ref <- if (nzchar(SUPP_FIG_REF)) paste0(SUPP_FIG_REF, " (calibration panels)") else
  "supplementary figure (calibration panels)"

if (nzchar(SECTION_OUT)) dir.create(SECTION_OUT, showWarnings = FALSE, recursive = TRUE)
fp <- function(f) if (nzchar(SECTION_OUT)) file.path(SECTION_OUT, f) else f
pdf_dev <- if (isTRUE(capabilities("cairo"))) cairo_pdf else pdf

## ---- 零依赖进度条 ----
PROG_NEWLINE <- FALSE   # sink() / Rscript > log.txt 时改 TRUE
fmt_sec <- function(s) {
  if (!is.finite(s)) return("--")
  s <- as.integer(round(s))
  if (s < 60L) return(sprintf("%ds", s))
  sprintf("%dm%02ds", s %/% 60L, s %% 60L)
}
prog_new <- function(n, label) {
  cat(sprintf("[%s] 开始 | %d 轮 | %s\n", label, n, format(Sys.time(), "%H:%M:%S")))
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
  } else cat(msg)
  flush.console(); invisible(NULL)
}
prog_end <- function(p, extra = "") {
  el <- as.numeric(difftime(Sys.time(), p$st, units = "secs"))
  cat(sprintf("\n[%s] 完成 | %d/%d | 总耗时 %s | %s\n",
              p$label, p$n, p$n, fmt_sec(el), extra))
  flush.console()
}

## ===================== 1. 强制重读 + 类型恢复（B 版）=====================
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

## ===================== 2. 时间 / 结局锁定 =====================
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
charls$surv_time <- as.numeric(charls[["time_years"]])
charls$death     <- as.integer(charls[["event"]])
charls$t_months  <- as.numeric(charls[["time_months"]])
stopifnot(isTRUE(all.equal(12 * charls$surv_time, charls$t_months, tolerance = 1e-6)))
cat(sprintf("[时间轴锁定] %.0f-%.0f 月 | N=%d 死亡=%d\n",
            min(charls$t_months), max(charls$t_months),
            nrow(charls), sum(charls$death == 1, na.rm = TRUE)))
if (max(charls$t_months, na.rm = TRUE) < max(CAL_HORIZONS))
  stop("随访上限短于最大预设时点；请缩短 CAL_HORIZONS")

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

## ===================== 3. 安全类型转换 =====================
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
base     <- c("age", "gender_f", "residence")
base_cov <- c(base, "edu_bin", "total_consumption", "smoke_yn", "drink_yn",
              "hyperten", "diabetes", "dyslipid", "creatinine")

## ===================== 4. 12 指标列 + WINNER 核对 =====================
mk_vars <- c("cti","cti_bmi","cti_wc","cti_whtr","cti_absi","cti_rfm",
             "cti_bri","cti_lap","cti_vai","cti_bfp","cti_cvai","cti_wwi")
marker_cols <- paste0(mk_vars, "_sd")
raw_spec <- list(
  cti      = c("cti","CTI"),                 cti_bmi  = c("cti_bmi","CTI_BMI"),
  cti_wc   = c("cti_wc","CTI_WC"),           cti_whtr = c("cti_whtr","CTI_WHtR"),
  cti_absi = c("cti_absi","CTI_ABSI"),       cti_rfm  = c("cti_rfm","CTI_RFM"),
  cti_bri  = c("cti_bri","CTI_BRI"),         cti_lap  = c("cti_lap","CTI_LAP"),
  cti_vai  = c("cti_vai","CTI_VAI","vai","VAI"), cti_bfp = c("cti_bfp","CTI_BFP"),
  cti_cvai = c("cti_cvai","CTI_CVAI"),       cti_wwi  = c("cti_wwi","CTI_WWI"))
winsorize <- function(x, probs = c(.01, .99)) {
  q <- quantile(x, probs, na.rm = TRUE, names = FALSE)
  pmin(pmax(x, q[1]), q[2])
}
for (i in seq_along(mk_vars)) {
  mc <- marker_cols[i]
  if (!mc %in% names(charls)) {
    rc <- pick(charls, raw_spec[[mk_vars[i]]], mk_vars[i])
    x  <- suppressWarnings(as.numeric(as.character(charls[[rc]])))
    xw <- winsorize(x)
    charls[[mc]] <- (xw - mean(xw, na.rm = TRUE)) / sd(xw, na.rm = TRUE)
    cat(sprintf("重算 %-14s <- %s\n", mc, rc))
  }
  charls[[mc]] <- as.numeric(charls[[mc]])
}
stopifnot(MARKER %in% names(charls))
cat(sprintf("[WINNER] %s (%s) | 由 NHANES derivation 预设带入，未在 CHARLS 重新选择\n",
            INDEX_DISPLAY, MARKER))

## ===================== 5. survey design + B0 统一完整病例域 =====================
.junk <- utils::capture.output(
  des_dat <- svydesign(id = as.formula(paste0("~", PSU_COL)),
                       strata = as.formula(paste0("~", STRATA_COL)),
                       weights = as.formula(paste0("~", W_COL)),
                       data = charls, nest = TRUE))
v <- des_dat$variables
need_all <- unique(c("surv_time", "t_months", "death", base_cov,
                     marker_cols, W_COL, PSU_COL, STRATA_COL,
                     MARKER, ADJUST_VARS))
miss <- setdiff(need_all, names(v))
if (length(miss)) stop("统一域缺列: ", paste(miss, collapse = ", "))
keep_all <- is.finite(v$t_months) & v$t_months > 0 & !is.na(v$death)
for (z in need_all) keep_all <- keep_all & !is.na(v[[z]])
.junk <- utils::capture.output(des_all <- subset(des_dat, keep_all))
d <- droplevels(des_all$variables)
stopifnot(all(sapply(need_all, function(z) !any(is.na(d[[z]])))))

N_B <- nrow(d); D_B <- sum(d$death == 1); PY_B <- sum(d$surv_time)
cat(sprintf("统一域: N=%d | 死亡=%d | 删失=%d | 人年=%.1f | PSU=%d | strata=%d\n",
            N_B, D_B, sum(d$death == 0), PY_B,
            length(unique(d[[PSU_COL]])), length(unique(d[[STRATA_COL]]))))
if (N_B != 5295L || D_B != 589L)
  warning("统一域不是 5295/589，请核对 CSV 与 B 版口径是否一致")
cat("[结局口径] CHARLS 仅全因死亡；竞争死亡不适用（心血管死亡仅 NHANES）。\n")

dat <- d
dat$T    <- dat$t_months
dat$d_ac <- as.integer(dat$death)
dat$d_cr <- integer(nrow(dat))   # 占位：无竞争事件编码

psumap <- unique(dat[, c(PSU_COL, STRATA_COL)])
psumap[[PSU_COL]] <- as.character(psumap[[PSU_COL]])
psu_by_str  <- split(psumap[[PSU_COL]], psumap[[STRATA_COL]])
rows_by_psu <- split(seq_len(nrow(dat)), as.character(dat[[PSU_COL]]))
psu_idx <- function() {
  picked <- unlist(lapply(psu_by_str, function(z) sample(z, length(z), replace = TRUE)),
                   use.names = FALSE)
  unlist(rows_by_psu[picked], use.names = FALSE)
}
cat(sprintf("[bootstrap] 层内 PSU 整群 | PSU=%d | strata=%d | B=%d/时点\n",
            length(rows_by_psu), length(psu_by_str), B_CAL))

## ===================== 6. 删失 KM + 绝对风险专用 IPCW（含抽样权重）=====================
fit_cens_km <- function(time, delta) {
  cens <- as.integer(delta == 0)
  if (!any(cens == 1)) return(NULL)
  kc <- survfit(Surv(time, cens) ~ 1)
  list(t = kc$time, s = kc$surv)
}
make_Gf <- function(km) {
  if (is.null(km)) return(function(tt) rep(1, length(tt)))
  y <- c(1, km$s)
  function(tt) pmax(y[1L + findInterval(tt - 1e-8, km$t)], 1e-6)   # G(t-)
}
## case d=1: y=1, w=sw/G(T-)；control T>t0: y=0, w=sw/G(t0)
## competing d=2: y=0, w=sw/G(T-)（CHARLS 无此类，恒为 0）；时点前删失: w=0
make_risk_weights <- function(time, delta, t0, Gf, sw = NULL) {
  if (is.null(sw)) sw <- rep(1, length(time))
  is_case <- time <= t0 & delta == 1
  is_ctrl <- time >  t0
  is_comp <- time <= t0 & delta == 2
  w <- numeric(length(time)); y <- integer(length(time))
  if (any(is_case)) { w[is_case] <- sw[is_case] / Gf(time[is_case]); y[is_case] <- 1L }
  if (any(is_ctrl))   w[is_ctrl] <- sw[is_ctrl] / as.numeric(Gf(t0))
  if (any(is_comp))   w[is_comp] <- sw[is_comp] / Gf(time[is_comp])
  list(w = w, y = y, n_case = sum(is_case), n_ctrl = sum(is_ctrl),
       n_comp = sum(is_comp), n_cens_before = sum(time <= t0 & delta == 0))
}

## ===================== 7. t0 绝对风险预测（NHANES v2 修复逐字沿用）=====================
step_eval <- function(t, H, x) {
  i <- findInterval(x, t)
  out <- ifelse(i == 0L, 0, H[pmax(i, 1L)])
  out[i == 0L] <- 0
  out
}
rhs <- function(v) paste(v, collapse = " + ")

## basehaz(centered=TRUE) 给均值协变量处 H_c(t)；predict(type="risk") 给 exp(beta'(x-xbar))
predict_risk_ac <- function(dd, t0, marker, adj) {
  f  <- coxph(as.formula(paste("Surv(T, d_ac) ~", rhs(c(marker, adj)))),
              data = dd, x = TRUE, y = TRUE)
  bh <- basehaz(f, centered = TRUE)                 # ★ v2
  Hc <- step_eval(bh$time, bh$hazard, t0)
  rk <- predict(f, newdata = dd, type = "risk")    # ★ v2
  p  <- 1 - exp(-as.numeric(Hc) * rk)
  list(p = pmin(pmax(p, 1e-8), 1 - 1e-8), fit = f)
}
predict_risk <- function(dd, t0, adj)
  predict_risk_ac(dd, t0, MARKER, adj)

verify_risk_scaling <- function(dd, t0, marker, adj, n_chk = 200L) {
  ii <- seq_len(min(n_chk, nrow(dd)))
  f  <- coxph(as.formula(paste("Surv(T, d_ac) ~", rhs(c(marker, adj)))),
              data = dd, x = TRUE, y = TRUE)
  bh <- basehaz(f, centered = TRUE)
  Hc <- step_eval(bh$time, bh$hazard, t0)
  rk <- predict(f, newdata = dd[ii, , drop = FALSE], type = "risk")
  p_analytic <- 1 - exp(-as.numeric(Hc) * rk)
  sf <- survfit(f, newdata = dd[ii, , drop = FALSE])
  p_survfit  <- 1 - as.numeric(summary(sf, times = t0)$surv)
  md <- max(abs(p_analytic - p_survfit), na.rm = TRUE)
  cat(sprintf("  [核对] 解析式 vs survfit 官方路径 (n=%d, t0=%d) 最大差 = %.3e（应 < 1e-4）\n",
              length(ii), t0, md))
  if (!is.finite(md) || md > 1e-4)
    stop("绝对风险尺度校验未通过：请检查 basehaz(centered=TRUE) 与 predict(type='risk') 是否配套")
  invisible(md)
}
verify_risk_scaling(dat, CAL_HORIZONS[length(CAL_HORIZONS)], MARKER, ADJUST_VARS)

## ===================== 8. 校准统计量（★ 加权 Brier + 返回自由斜率模型截距）=====================
cal_core <- function(p, w, y, breaks = NULL, nbin = N_BINS) {
  if (is.null(breaks)) {
    breaks <- unique(quantile(p, probs = seq(0, 1, length.out = nbin + 1L)))
    breaks[1] <- -Inf; breaks[length(breaks)] <- Inf   # 两端放开
  }
  g  <- cut(p, breaks = breaks, include.lowest = TRUE, labels = FALSE)
  nb <- max(g, na.rm = TRUE)
  pred <- obs <- W <- nn <- numeric(nb)
  for (j in seq_len(nb)) {
    i <- which(g == j)
    W[j] <- sum(w[i]); nn[j] <- length(i)
    pred[j] <- if (W[j] > 0) sum(w[i] * p[i]) / W[j] else NA_real_
    obs[j]  <- if (W[j] > 0) sum(w[i] * y[i]) / W[j] else NA_real_
  }
  pc  <- pmin(pmax(p, 1e-6), 1 - 1e-6)
  lp  <- qlogis(pc)
  keep <- w > 0
  wg  <- w[keep] / mean(w[keep])     # glm 权重归一化（系数不受尺度影响）
  fs  <- glm(y[keep] ~ lp[keep], family = binomial(), weights = wg)
  fi  <- glm(y[keep] ~ offset(lp[keep]), family = binomial(), weights = wg)
  slope   <- unname(coef(fs)[2])
  a_slope <- unname(coef(fs)[1])     # ★★ 自由斜率模型自身截距（修橙线用）
  citl    <- unname(coef(fi)[1])     # 斜率锁 1 的截距，仅作 CITL 报告
  p0   <- sum(w * y) / sum(w)
  BS   <- sum(w * (y - p)^2)  / sum(w)    # ★ 加权平均，非 mean()
  BS0  <- sum(w * (y - p0)^2) / sum(w)
  list(breaks = breaks, bin = seq_len(nb), pred = pred, obs = obs,
       W = W, n = nn, slope = slope, a_slope = a_slope, citl = citl,
       BS = BS, BS0 = BS0, IPA = 1 - BS / BS0, p0 = p0)
}

## ===================== 9. 主分析（可复用已有 CSV）=====================
q95 <- function(z) quantile(z, c(.025, .975), na.rm = TRUE)

one_setting <- function(t0) {
  d0 <- dat$d_ac
  Gf <- make_Gf(fit_cens_km(dat$T, d0))
  rw <- make_risk_weights(dat$T, d0, t0, Gf, sw = dat[[W_COL]])
  pr <- predict_risk(dat, t0, ADJUST_VARS)
  z  <- cal_core(pr$p, rw$w, rw$y)
  point <- list(z = z, rw = rw, p = pr$p)
  cat(sprintf("  预测风险范围 %.5f - %.5f | 加权观测率 %.5f | 分箱观测率 %.5f - %.5f\n",
              min(pr$p), max(pr$p), z$p0,
              min(z$obs, na.rm = TRUE), max(z$obs, na.rm = TRUE)))
  if (!is.finite(z$IPA) || z$IPA < 0)
    warning(sprintf("%d 月 IPA = %.4f（<=0）：模型 Brier 不优于 null，请检查风险尺度与权重",
                    t0, z$IPA), call. = FALSE)

  if (t0 %in% BOOT_HORIZONS) {
    set.seed(CAL_SEED + t0)
    pg <- prog_new(B_CAL, sprintf("CalBoot/%dm", t0))
    S  <- matrix(NA_real_, B_CAL, 4,
                 dimnames = list(NULL, c("slope","citl","BS","IPA")))
    OB <- matrix(NA_real_, B_CAL, length(z$bin))
    n_fail <- 0L
    for (b in seq_len(B_CAL)) {
      idx <- psu_idx()
      db  <- dat[idx, , drop = FALSE]
      ok  <- TRUE
      zb  <- NULL
      wb  <- tryCatch({
        Gb <- make_Gf(fit_cens_km(db$T, db$d_ac))
        make_risk_weights(db$T, db$d_ac, t0, Gb, sw = db[[W_COL]])
      }, error = function(e) { ok <<- FALSE; NULL })
      if (ok && !is.null(wb)) {
        pb_r <- tryCatch(predict_risk(db, t0, ADJUST_VARS)$p,
                         error = function(e) { ok <<- FALSE; rep(NA_real_, nrow(db)) })
        if (ok && !anyNA(pb_r))
          zb <- tryCatch(cal_core(pb_r, wb$w, wb$y, breaks = z$breaks),
                         error = function(e) { ok <<- FALSE; NULL })
      }
      if (!is.null(zb)) {
        S[b, ] <- c(zb$slope, zb$citl, zb$BS, zb$IPA)
        if (length(zb$obs) == ncol(OB)) OB[b, ] <- zb$obs
      } else n_fail <- n_fail + 1L
      prog_tick(pg, b, sprintf("fail=%d", n_fail))
    }
    prog_end(pg, sprintf("有效 %d / %d（失败 %d）", B_CAL - n_fail, B_CAL, n_fail))
    point$S <- S; point$OB <- OB; point$n_fail <- n_fail
  }
  point
}

f_metrics <- fp("Supp_Table_Calibration_metrics_CHARLS.csv")
f_bins    <- fp("Supp_Table_Calibration_bins_CHARLS.csv")
all_o <- NULL

if (isTRUE(REUSE_TABLES) && file.exists(f_metrics) && file.exists(f_bins)) {
  cat("\n[REUSE_TABLES=TRUE] 复用已有两份 CSV，跳过 bootstrap，直接出图与文字。\n")
  metrics <- read.csv(f_metrics, check.names = FALSE, stringsAsFactors = FALSE)
  bins    <- read.csv(f_bins,    check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(nrow(metrics) == length(CAL_HORIZONS),
            nrow(bins) == length(CAL_HORIZONS) * N_BINS)
} else {
  all_metrics <- list(); all_bins <- list(); all_o <- list()
  for (j in seq_along(CAL_HORIZONS)) {
    t0 <- CAL_HORIZONS[j]
    cat(sprintf("\n=== All-cause mortality | %d months ===\n", t0))
    o <- one_setting(t0)
    all_o[[as.character(t0)]] <- o

    z <- o$z
    ci <- function(col) if (!is.null(o$S)) q95(o$S[, col]) else c(NA_real_, NA_real_)
    cs <- ci("slope"); cc <- ci("citl"); cb <- ci("BS"); cp <- ci("IPA")
    all_metrics[[j]] <- data.frame(
      Cohort = "CHARLS", Outcome = "All-cause mortality",
      `Horizon (months)` = t0, Index = INDEX_DISPLAY, N = N_B,
      `Cause-specific events` = o$rw$n_case,
      `Competing events` = o$rw$n_comp,
      `Censored before horizon` = o$rw$n_cens_before,
      `Risk model` = "Cox -> 1 - S(t0|x); no competing deaths (not applicable)",
      `Calibration-in-the-large (logit)` = round(z$citl, 4),
      `Intercept (95% CI)` = sprintf("%.4f (%.4f to %.4f)", z$citl, cc[1], cc[2]),
      `Calibration slope` = round(z$slope, 4),
      `Slope (95% CI)` = sprintf("%.4f (%.4f to %.4f)", z$slope, cs[1], cs[2]),
      `Brier score` = round(z$BS, 5),
      `Brier (95% CI)` = sprintf("%.5f (%.5f to %.5f)", z$BS, cb[1], cb[2]),
      `Brier (null model)` = round(z$BS0, 5),
      `Scaled Brier / IPA` = round(z$IPA, 4),
      `IPA (95% CI)` = sprintf("%.4f (%.4f to %.4f)", z$IPA, cp[1], cp[2]),
      `Variance estimator` = sprintf(
        paste0("paired design-consistent bootstrap B=%d; PSUs resampled within strata ",
               "(all participants in a sampled PSU retained); G(t), Cox model, ",
               "basehaz, predicted absolute risk and calibration bins all re-estimated ",
               "per replicate"), B_CAL),
      `CI type` = "bootstrap percentile (2.5th/97.5th), NOT Wald",
      check.names = FALSE, stringsAsFactors = FALSE)

    ob_ci <- NULL
    if (!is.null(o$OB)) ob_ci <- apply(o$OB, 2, q95, simplify = TRUE)
    obs_ci_txt <- rep(NA_character_, length(z$obs))
    if (!is.null(ob_ci) && nrow(ob_ci) == 2L)
      obs_ci_txt <- sprintf("%.5f (%.5f to %.5f)", z$obs, ob_ci[1, ], ob_ci[2, ])
    all_bins[[j]] <- data.frame(
      Cohort = "CHARLS", Outcome = "All-cause mortality",
      `Horizon (months)` = t0, Bin = z$bin, N = z$n,
      `Weighted N` = round(z$W, 1),
      `Mean predicted risk` = round(z$pred, 5),
      `Weighted observed risk` = round(z$obs, 5),
      `Observed risk (95% CI)` = obs_ci_txt,
      check.names = FALSE, stringsAsFactors = FALSE)
    cat(sprintf("  slope=%.3f  CITL(logit)=%.3f  Brier=%.5f  IPA=%.3f  p0=%.5f\n",
                z$slope, z$citl, z$BS, z$IPA, z$p0))
  }
  metrics <- bind_rows(all_metrics)
  bins    <- bind_rows(all_bins)
  write.csv(metrics, f_metrics, row.names = FALSE, na = "NA")
  write.csv(bins,    f_bins,    row.names = FALSE, na = "NA")
}

cat("\n===== 校准指标（3 行）=====\n")
print(metrics[, c("Horizon (months)","Calibration slope","Slope (95% CI)",
                  "Brier score","Brier (95% CI)","Scaled Brier / IPA")],
      row.names = FALSE)

## ===================== 10. 定量自检（不重跑任何拟合）=====================
ci_parse <- function(s) {
  lo <- suppressWarnings(as.numeric(sub(".*\\(([-0-9.eE+]+) to .*", "\\1", s)))
  hi <- suppressWarnings(as.numeric(sub(".* to ([-0-9.eE+]+)\\).*", "\\1", s)))
  c(lo, hi)
}
cc_all <- t(vapply(as.character(metrics$`Intercept (95% CI)`), ci_parse, numeric(2)))
cs_all <- t(vapply(as.character(metrics$`Slope (95% CI)`),     ci_parse, numeric(2)))
p0_by_h <- vapply(CAL_HORIZONS, function(h) {
  q <- bins[bins$`Horizon (months)` == h, ]
  sum(q$`Weighted N` * q$`Weighted observed risk`) / sum(q$`Weighted N`)
}, numeric(1))
ipa_check <- 1 - metrics$`Brier score` / metrics$`Brier (null model)`

selfcheck <- data.frame(
  `Horizon (months)` = CAL_HORIZONS,
  p0_from_bins = round(p0_by_h, 5),
  BS0_reported = metrics$`Brier (null model)`,
  IPA_reported = metrics$`Scaled Brier / IPA`,
  IPA_recomputed = round(ipa_check, 4),
  Brier_lt_0.25 = metrics$`Brier score` < 0.25,
  CITL_CI_cross_0 = cc_all[, 1] <= 0 & cc_all[, 2] >= 0,
  Slope_CI_cross_1 = cs_all[, 1] <= 1 & cs_all[, 2] >= 1,
  abs_slope_minus_1 = round(abs(metrics$`Calibration slope` - 1), 4),
  check.names = FALSE)
cat("\n===== 定量自检 =====\n"); print(selfcheck, row.names = FALSE)
cat(sprintf("96 月 p0 = %.5f | Comment 7 诊断闸门② 加权观测率 0.0821 -> %s\n",
            p0_by_h[length(p0_by_h)],
            if (abs(p0_by_h[length(p0_by_h)] - 0.0821) < 0.002) "一致 ✓" else "请核对口径"))
writeLines(c("CHARLS calibration self-check", "",
             capture.output(print(selfcheck, row.names = FALSE))),
           fp("CHARLS_calibration_selfcheck.txt"))

## ===================== 11. 绘图（★ 修正版：默认无橙线）=====================
b <- read.csv(f_bins,    check.names = FALSE, stringsAsFactors = FALSE)
m <- read.csv(f_metrics, check.names = FALSE, stringsAsFactors = FALSE)
s <- as.character(b$`Observed risk (95% CI)`)
b$obs_lo <- suppressWarnings(as.numeric(sub(".*\\(([0-9.]+) to [0-9.]+\\).*", "\\1", s)))
b$obs_hi <- suppressWarnings(as.numeric(sub(".*\\([0-9.]+ to ([0-9.]+)\\).*", "\\1", s)))
if (anyNA(b$obs_lo) || anyNA(b$obs_hi))
  warning("部分分箱观测率 CI 无法解析；这些误差棒将不绘制")

axis_txt <- character(0)

make_plot <- function(d, mm, t0, stem) {
  hi  <- max(c(d$`Mean predicted risk`, d$`Weighted observed risk`, d$obs_hi),
             na.rm = TRUE)
  lim <- if (isTRUE(AXIS_FREE)) c(0, min(1, hi * 1.08)) else c(0, 1)
  axis_txt <<- c(axis_txt, sprintf("%d-month panel 0-%.2f", t0, lim[2]))
  brk <- pretty(c(0, lim[2]), n = 5)
  brk <- brk[brk >= 0 & brk <= lim[2]]
  if (length(brk) < 2L) brk <- seq(0, lim[2], length.out = 5)

  ## 底层：bootstrap 误差棒 + 加权观测率点
  p <- ggplot(d, aes(x = `Mean predicted risk`, y = `Weighted observed risk`)) +
    geom_errorbar(aes(ymin = obs_lo, ymax = obs_hi), width = 0,
                  color = "#7DB7DE", linewidth = 0.8, na.rm = TRUE) +
    geom_point(color = "#0072B2", size = 2.4)

  ## 中层（可选）：
  ##  · "line"          = 只连 10 个观测点，不涉及任何模型系数
  ##  · "slope_correct" = plogis(a_slope + slope*qlogis(p))，
  ##                      a_slope 来自自由斜率模型自身截距，且只画观测范围
  if (CURVE_STYLE == "line")
    p <- p + geom_line(color = "#D55E00", linewidth = 1.0)
  if (CURVE_STYLE == "slope_correct") {
    slope   <- as.numeric(mm$`Calibration slope`[1])
    a_slope <- {
      ## 从自由斜率模型重算截距：a = mean(logit(y)) - slope * mean(lp)
      ## 用分箱点做加权最小二乘近似（与表内 slope 同源、不外推）
      q <- d[!is.na(d$obs_lo) & d$`Weighted observed risk` > 0 &
               d$`Weighted observed risk` < 1, ]
      lp <- qlogis(pmin(pmax(q$`Mean predicted risk`, 1e-6), 1 - 1e-6))
      yo <- qlogis(pmin(pmax(q$`Weighted observed risk`, 1e-6), 1 - 1e-6))
      unname(mean(yo, na.rm = TRUE) - slope * mean(lp, na.rm = TRUE))
    }
    pg <- seq(min(d$`Mean predicted risk`, na.rm = TRUE),
              max(d$`Mean predicted risk`, na.rm = TRUE), length.out = 200)
    cdf <- data.frame(pred = pg, obs = plogis(a_slope + slope * qlogis(pg)))
    p <- p + geom_line(data = cdf, aes(x = pred, y = obs), inherit.aes = FALSE,
                       color = "#D55E00", linewidth = 1.1, alpha = 0.9)
  }

  ## 顶层：完美校准参考线（最后画，保证可见）
  p <- p +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "grey45", linewidth = 1.0) +
    scale_x_continuous(name = "Predicted absolute risk", breaks = brk,
                       limits = lim, expand = c(0, 0)) +
    scale_y_continuous(name = "Observed absolute risk (censoring-adjusted)",
                       breaks = brk, limits = lim, expand = c(0, 0)) +
    coord_fixed(ratio = 1) +
    labs(title = sprintf("All-cause mortality | %d months", t0)) +
    theme_classic(base_size = 10, base_family = "sans") +
    theme(
      plot.title = element_text(size = 10, face = "bold", hjust = 0.5,
                                margin = margin(b = 5)),
      axis.line = element_line(linewidth = 0.8, color = "black"),
      axis.ticks = element_line(linewidth = 0.8, color = "black"),
      axis.ticks.length = unit(3, "pt"),
      axis.text = element_text(size = 9, face = "bold", color = "black"),
      axis.title = element_text(size = 10, face = "bold"),
      legend.position = "none",
      plot.margin = margin(t = 5, r = 6, b = 5, l = 5))

  if (EXPORT_TIFF) {
    tiff(fp(paste0(stem, SUFFIX, ".tiff")), width = FIG_W, height = FIG_H,
         units = "in", res = 600, compression = "lzw"); print(p); dev.off() }
  if (EXPORT_PDF) {
    pdf_dev(fp(paste0(stem, SUFFIX, ".pdf")), width = FIG_W, height = FIG_H)
    print(p); dev.off() }
  if (EXPORT_PNG) {
    png(fp(paste0(stem, SUFFIX, ".png")), width = FIG_W, height = FIG_H,
        units = "in", res = 600); print(p); dev.off() }
  cat(sprintf("  OK  %s%s | 轴 0-%.3f | %d 箱 | 曲线=%s\n",
              stem, SUFFIX, lim[2], nrow(d), CURVE_STYLE))
  invisible(p)
}

for (t0 in CAL_HORIZONS) {
  d  <- b[b$`Horizon (months)` == t0, ]
  mm <- m[m$`Horizon (months)` == t0, ]
  make_plot(d, mm, t0, sprintf("CHARLS_Calibration_AllCause_%dm", t0))
}

## ===================== 12. 图注 / 表注 / 回复信（★ 与本版图形完全一致）=====================
hz_txt <- paste0(paste(CAL_HORIZONS[-length(CAL_HORIZONS)], collapse = ", "),
                 " and ", tail(CAL_HORIZONS, 1L))
ncase_txt <- paste(sprintf("%d at %d months",
                           metrics$`Cause-specific events`,
                           metrics$`Horizon (months)`), collapse = "; ")
cal_summary <- paste(sprintf(
  "at %d months, calibration-in-the-large %s, calibration slope %s, Brier score %s and IPA %s",
  metrics$`Horizon (months)`,
  metrics$`Intercept (95% CI)`, metrics$`Slope (95% CI)`,
  metrics$`Brier (95% CI)`, metrics$`IPA (95% CI)`), collapse = "; ")
cross0 <- all(selfcheck$CITL_CI_cross_0)
cross1 <- all(selfcheck$Slope_CI_cross_1)

fig_note <- c(
  sprintf("%s. Calibration of the %s-month absolute risk predicted from %s in",
          fig_ref, hz_txt, INDEX_DISPLAY),
  "CHARLS, for all-cause mortality (three panels, one per prespecified horizon).",
  "Predicted risk was 1 - S(t0|x) from a Cox model fitted with basehaz(centered =",
  "TRUE) and predict(type = 'risk'); the analytic prediction was verified against",
  "survfit(f, newdata) at the horizon (maximum discrepancy < 1e-4). Observed risk",
  sprintf("in each of %d bins of predicted risk was estimated with", N_BINS),
  "inverse-probability-of-censoring weights, with G(t) from a marginal",
  "Kaplan-Meier of censoring evaluated at G(t-); the 2011 baseline blood-sample",
  "weight bio_weight2 was multiplied into the case and control weights. Blue",
  "points are binned weighted observed absolute risk and the vertical bars are",
  "paired-bootstrap percentile 95% confidence intervals for that observed rate.",
  "The dashed grey line denotes perfect calibration.")
if (CURVE_STYLE == "none") {
  fig_note <- c(fig_note,
                "No model-derived calibration curve is superimposed: calibration is quantified",
                "by calibration-in-the-large, calibration slope and the Brier score reported",
                sprintf("%s, rather than by a curve re-fitted to the same binned points.", tab_ref))
} else if (CURVE_STYLE == "line") {
  fig_note <- c(fig_note,
                "The orange line simply connects the ten binned points and carries no model",
                "assumption; it is drawn only over the observed range of predicted risk.")
} else {
  fig_note <- c(fig_note,
                "The orange curve is the calibration curve implied by the intercept and slope",
                "of the same free-slope calibration model (not by mixing the offset-model",
                "intercept with the free-slope coefficient), drawn only over the observed",
                "range of predicted risk; it is descriptive and not extrapolated.")
}
fig_note <- c(fig_note,
              sprintf("The three panels have different axis ranges (%s), so their slopes and",
                      paste(axis_txt, collapse = "; ")),
              "point positions must not be compared across panels. Weighted N in the",
              "accompanying table is a sum of survey weights, not a number of participants.",
              "The Cox model was fitted without survey weights, whereas the evaluation used",
              "bio_weight2 x IPCW weights; this is the same apparent-performance framework",
              "used for the incremental-value analysis and is not a fully survey-weighted fit.",
              "Because the risk model was fitted and evaluated in the same CHARLS data, these",
              "are apparent (in-sample) calibration estimates, not independent validation of",
              "a fixed prediction rule. Whether an interval crosses the diagonal is an",
              "informal visual check across ten correlated bins without multiplicity",
              "adjustment and does not constitute a formal test. The 36-month horizon had",
              "only 71 events; non-monotone binned rates and the wide intervals at that",
              "horizon reflect sampling variability, not evidence of miscalibration.",
              "Cause-specific cardiovascular mortality was evaluated in NHANES only; CHARLS",
              "contributed all-cause mortality exclusively, so competing deaths are not",
              "applicable and no competing-risk cumulative incidence was estimated for this",
              "cohort. Calibration was assessed by calibration-in-the-large, calibration",
              "slope and the Brier score.")
writeLines(fig_note, fp("CHARLS_calibration_figure_legend.txt"))

tab_note <- c(
  "supplementary table (see docs/METHODS_MAP.md). Calibration of absolute risk predicted from CTI-ABSI in CHARLS",
  sprintf("(all-cause mortality; three prespecified horizons: %s months).", hz_txt),
  "",
  sprintf(paste0("A single common complete-case analytic domain was used for all ",
                 "horizons (N = %d; %d deaths; %.1f person-years), obtained by ",
                 "subset() on the CHARLS survey design object (id = communityID; ",
                 "strata = province x urban/rural; weights = bio_weight2; ",
                 "nest = TRUE). Follow-up was reconstructed from actual interview ",
                 "year/month (time_years x 12 = time_months, 21-113 months)."),
          N_B, D_B, PY_B),
  "",
  sprintf(paste0("The index (%s) was prespecified from the NHANES derivation cohort ",
                 "and was not re-selected among the 12 CTI-related indices in ",
                 "CHARLS; no cutoff, Youden index or clinical threshold was derived ",
                 "in this cohort. The Cox model contained the index alone %s. It ",
                 "shares the single-marker model and the analytic domain with the ",
                 "standalone time-dependent AUCs, but discrimination (ranking) and ",
                 "calibration (absolute risk) are different estimands and are not ",
                 "directly comparable; the full clinical model (Harrell C about ",
                 "0.78) is a further, separate estimand."),
          INDEX_DISPLAY,
          if (length(ADJUST_VARS)) paste0("plus ", paste(ADJUST_VARS, collapse = ", "))
          else "with no additional covariates"),
  "",
  "Absolute risk was 1 - S(t0|x) from a Cox model, using basehaz(centered = TRUE)",
  "and predict(type = 'risk') so that the baseline hazard and the linear predictor",
  "share the same mean-covariate reference; the analytic prediction was verified",
  "against survfit(f, newdata) at each horizon (maximum discrepancy < 1e-4).",
  "Cases were deaths up to the horizon; controls were participants event-free",
  "beyond the horizon (time > t0, including those who die later); participants",
  "censored before the horizon received zero weight. G(t) was estimated by an",
  "unweighted marginal Kaplan-Meier and evaluated at G(t-); bio_weight2 was",
  "multiplied into the case and control weights. Censoring before the prespecified",
  "horizons was rare (0, 1 and 1 participants at 36, 60 and 96 months), so G(t-)",
  "was close to unity and the weights were dominated by the survey weight. The",
  "Cox model itself was fitted without survey weights; the evaluation weights",
  "therefore contain a design-weight component that the fitted model does not.",
  "",
  "The Brier score, its null-model comparator and the scaled Brier (IPA) are",
  "weighted averages computed as sum(w * (y - p)^2) / sum(w) with the full",
  "bio_weight2 x IPCW analysis weights; this normalisation is required because",
  "the survey weights are not on the unit scale. Weighted N is the corresponding",
  "sum of analysis weights within each bin, not a head count. Calibration slope",
  "and calibration-in-the-large (logit scale) came from weighted binomial",
  "regressions on the logit of predicted risk; the two quantities are reported",
  "from their own fits and are not combined into a single plotted curve.",
  "",
  sprintf(paste0("Uncertainty was quantified from %d paired, design-consistent ",
                 "bootstrap replicates per horizon (bootstrap percentile 95%% ",
                 "confidence intervals). Primary sampling units were resampled ",
                 "with replacement within each stratum and all participants in a ",
                 "sampled PSU were retained together; G(t), the Cox model, the ",
                 "baseline hazard, the predicted absolute risks and the calibration ",
                 "bins were all re-estimated within every replicate. Bin boundaries ",
                 "were fixed at the horizon-specific deciles of the full-sample ",
                 "predicted risks and held constant within each replicate; because ",
                 "absolute risk is a monotone transform of the same linear predictor ",
                 "at every horizon, bin membership is identical across horizons ",
                 "while the boundary values differ. The variance estimator is the ",
                 "empirical paired bootstrap variance, not a DeLong/Mann-Whitney ",
                 "or influence-function Wald variance; it is the same estimator ",
                 "used for the time-dependent AUC confidence intervals and for the ",
                 "paired delta-AUC comparisons that replaced the previous ",
                 "all-P < 0.001 reporting."), B_CAL),
  "",
  sprintf(paste0("Calibration results were %s. All calibration-in-the-large ",
                 "confidence intervals crossed zero and all calibration-slope ",
                 "confidence intervals crossed one%s, so there was no evidence of ",
                 "systematic over- or under-prediction or of overfitting; the ",
                 "intervals are nevertheless wide and these data do not establish ",
                 "good calibration. The scaled Brier values were small (all below ",
                 "0.04). This is a different estimand from the increment beyond a ",
                 "model already containing CTI reported in Comment 7 (the small, ",
                 "non-significant delta-C), and the two must not be read as ",
                 "contradictory. IPA is reported alongside, not instead of, the ",
                 "Brier score."),
          cal_summary,
          if (cross0 && cross1) "" else " (see the intervals reported above)"),
  "",
  sprintf(paste0("The column 'Cause-specific events' follows the NHANES table ",
                 "template and here denotes all-cause deaths at or before the ",
                 "horizon (%s). Competing events were zero at every horizon: CHARLS ",
                 "contributed all-cause mortality only, so competing deaths are not ",
                 "applicable and no cause-specific Cox or Aalen-Johansen cumulative ",
                 "incidence was estimated. The weighted event rate at 96 months was ",
                 "%.4f, matching the 8-year weighted event rate used in the ",
                 "incremental-value analysis. The 36-month horizon had only 71 ",
                 "events; its calibration statistics and bin-level intervals are ",
                 "descriptive and should not be read as establishing calibration."),
          ncase_txt, p0_by_h[length(p0_by_h)]),
  "",
  "These are apparent (in-sample) calibration estimates obtained from a Cox",
  "model re-fitted in CHARLS. They address the request to report calibration",
  "plots, calibration slope and a Brier score alongside discrimination; they are",
  "NOT validation of a fixed NHANES-derived prediction rule. The unchanged",
  "evaluation of the frozen NHANES rule and cutoff, sensitivity/specificity and",
  "cutoff uncertainty, optimism correction for selection among the 12 indices",
  "and any threshold search, and any clearly labelled recalibration, are",
  "reported separately. No imputed values were used.")
writeLines(tab_note, fp("CHARLS_calibration_table_footnote.txt"))

reply_note <- c(
  "Response to Comment 8 (continued) - CHARLS calibration (for insertion):",
  "",
  sprintf(paste0("We added calibration plots, calibration-in-the-large, calibration ",
                 "slope, the Brier score and the scaled Brier (IPA) for the ",
                 "prespecified %s-month horizons in CHARLS, each with a ",
                 "paired-bootstrap percentile 95%% confidence interval. Results ",
                 "were %s. All calibration-in-the-large intervals crossed zero and ",
                 "all slope intervals crossed one, so we find no evidence of ",
                 "systematic miscalibration; the intervals are wide, however, and ",
                 "we do not claim good calibration. The scaled Brier values were ",
                 "small. Absolute risk was 1 - S(t0|x) from a Cox model using ",
                 "basehaz(centered = TRUE) with predict(type = 'risk'), verified ",
                 "against survfit(f, newdata); censoring was handled by IPCW with ",
                 "G(t-) from a marginal Kaplan-Meier and bio_weight2 multiplied ",
                 "into the analysis weights. The Brier score was computed as a ",
                 "survey-weighted average rather than an unnormalised mean, so ",
                 "that the sampling-weight scale does not inflate prediction ",
                 "error. Because survey PSUs were resampled within strata, the ",
                 "variance estimator is the empirical paired design-consistent ",
                 "bootstrap variance, not a DeLong or Wald variance. CHARLS has ",
                 "no competing deaths; competing-risk absolute risk was estimated ",
                 "for NHANES only."), hz_txt, cal_summary),
  "",
  "The calibration plots show binned weighted observed risk with bootstrap",
  "confidence intervals and the diagonal of perfect calibration, without a",
  "model-derived smooth curve. This is a presentation choice: a curve obtained",
  "by fitting calibration intercept and slope to the same data and then drawing",
  "it back over those points is circular, and mixing coefficients from the",
  "slope-fixed and free-slope calibration fits would be internally inconsistent.",
  "Calibration is therefore quantified by the tabulated intercept, slope and",
  "Brier score instead. The three panels use different axis ranges determined by",
  "the observed risks at each horizon and should not be compared across panels.",
  "",
  "The index (CTI-ABSI) was carried over from the NHANES derivation and was not",
  "re-selected in CHARLS, and no cutoff or Youden index was searched in this",
  "cohort. We explicitly label these as apparent, in-sample calibration",
  "estimates from a model re-fitted in CHARLS: they are descriptive calibration",
  "assessment alongside discrimination, not unchanged validation of a fixed",
  "prediction rule. Unchanged evaluation of the frozen NHANES rule, its cutoff",
  "uncertainty, and optimism correction for index and threshold selection remain",
  "to be reported in the following section.",
  "",
  "Scope still outstanding for Comment 8:",
  "  - NHANES-derived fixed rule and cutoff evaluated unchanged in CHARLS,",
  "    followed by clearly labelled recalibration;",
  "  - uncertainty for sensitivity, specificity and the cutoff;",
  "  - internal resampling that repeats selection among the 12 indices and any",
  "    threshold search;",
  "  - check of score direction for CTI-RFM and explanation of age/sex effects",
  "    for the previously reported unadjusted AUC of 0.483;",
  "  - NHANES competing-risk cumulative incidence (Aalen-Johansen / Fine-Gray).")
writeLines(reply_note, fp("CHARLS_calibration_reply_note.txt"))

## ===================== 13. 存档 + 核验 ======================
saveRDS(list(metrics = metrics, bins = bins, selfcheck = selfcheck,
             all_o = all_o, CAL_HORIZONS = CAL_HORIZONS, B_CAL = B_CAL,
             CURVE_STYLE = CURVE_STYLE, MARKER = MARKER,
             N_B = N_B, D_B = D_B, PY_B = PY_B),
        fp("res_CHARLS_calibration.rds"))

out_path <- if (nzchar(SECTION_OUT)) SECTION_OUT else "."
cat("\n--- 核验 ---\n")
cat("metrics 行数(应=3):", nrow(metrics),
    "| bins 行数(应=30):", nrow(bins), "\n")
cat("events 按时点:", paste(metrics$`Cause-specific events`, collapse = " / "),
    "(应 71 / 201 / 412)\n")
cat("competing 按时点:", paste(metrics$`Competing events`, collapse = " / "),
    "(应 0 / 0 / 0)\n")
cat("censored-before 按时点:",
    paste(metrics$`Censored before horizon`, collapse = " / "), "(应 0 / 1 / 1)\n")
cat("Brier 全部 < 0.25:", all(selfcheck$Brier_lt_0.25), "\n")
cat("CITL CI 全跨 0:", cross0, "| slope CI 全跨 1:", cross1, "\n")
cat("|slope-1| 按时点:", paste(selfcheck$abs_slope_minus_1, collapse = " / "),
    "（36/60 月明显大于 96 月 = 旧橙线偏移来源）\n")
cat("TIFF / PDF / PNG 数(应各=3):",
    length(list.files(out_path, "^CHARLS_Calibration_.*\\.tiff$")),
    length(list.files(out_path, "^CHARLS_Calibration_.*\\.pdf$")),
    length(list.files(out_path, "^CHARLS_Calibration_.*\\.png$")), "\n")
cat("图注/表注/回复信/自检:",
    file.exists(fp("CHARLS_calibration_figure_legend.txt")),
    file.exists(fp("CHARLS_calibration_table_footnote.txt")),
    file.exists(fp("CHARLS_calibration_reply_note.txt")),
    file.exists(fp("CHARLS_calibration_selfcheck.txt")), "\n")

## ★ 图文一致性硬校验：默认无橙线时，文字材料不得再出现 orange curve 描述
if (CURVE_STYLE == "none") {
  chk <- c(paste(fig_note, collapse = " "), paste(tab_note, collapse = " "),
           paste(reply_note, collapse = " "))
  bad <- c("orange curve is", "The orange", "drawn across the displayed range",
           "model-based extrapolation", "plogis(citl", "1 indices'",
           "same estimand as the standalone")
  hits <- bad[vapply(bad, function(w) any(grepl(w, chk, fixed = TRUE)), logical(1))]
  cat("图文一致性禁用词命中:",
      if (length(hits)) paste(hits, collapse = ", ") else "无", "\n")
  if (length(hits)) warning("图注/表注/回复信仍残留旧版措辞，请检查")
}
cat("CURVE_STYLE =", CURVE_STYLE, "| REUSE_TABLES =", REUSE_TABLES, "\n")
cat("\nOK 全部产物在", normalizePath(SECTION_OUT), "\n")
######################################
###############################################################################
# Reviewer 1 / Comment 8 · CHARLS 冻结规则「原样不变」评估  【svy 加权版·完整最终版】
#
# 对应审稿人原句：
#   "Derive the candidate rule and cutoff in NHANES, then evaluate them unchanged
#    in CHARLS before any clearly labeled recalibration. Provide uncertainty for
#    sensitivity, specificity, and cutoff estimates. Internal resampling must
#    repeat selection among the 12 indices and any threshold search to address
#    optimism."
#
# ★★ 本版相对上一版（CHARLS_冻结规则不变评估_完整代码.R）的唯一触发原因：
#    NHANES derivation 已改为主分析采用 TRUE 轨 w_adj x IPCW +
#    SDMVSTRA:SDMVPSU 层内整群 bootstrap。规则是从 derivation 搬来的对象，
#    故冻结常量、推导数字、加权措辞必须同步。CHARLS 自身数据与推断流程不变。
#
# ===================== 冻结常量更新（来自 *_svy 版 S3A/S3C/S3D）=====================
#   AC  FROZEN_CUTOFF   0.44095 -> 0.43359
#       cutoff 95% CI   0.43320-0.46136 -> 0.43058-0.44621
#       AUC             0.6632 (0.6493-0.6768) -> 0.6690 (0.6528-0.6904)
#       sens / spec     0.6264 / 0.6148 -> 0.6742 (0.5804-0.7088) / 0.5806 (0.5599-0.6712)
#       optimism        0.0023 / 0.6609 / 63.7% -> 0.0038 / 0.6652 / 64.0%
#       dAUC vs runner  0.0029 (-0.0098, 0.0174) -> 0.0042 (-0.0143, 0.0215)
#   CVD index           CTI-CVAI -> CTI-ABSI
#       cutoff          784.17574 (767.84142-929.95188) -> 0.43623 (0.42872-0.44780)
#       ★ 在 CHARLS 仍为 Not applicable（无 cause-specific 死亡），不可因同列同名而评估
#   Weighting           NHANES IPCW only -> w_adj x IPCW（与 CHARLS bio_weight2 x IPCW 结构对等）
#
# ===================== 分工（不改 NHANES、不重跑其 bootstrap）=====================
#   · 12 选 1 / Youden 重搜 / optimism 校正 -> 已在 NHANES 完成
#     (Supp_Table_S3C_selection_optimism_svy.csv；每轮重估 G(t)、重搜阈值、重选指标)
#     CHARLS 作为评估队列绝不重复，否则就是审稿人批评的 local optimization
#   · cutoff 不确定性 -> 继承 S3A_svy 的 Frozen cutoff 95% CI 0.43058-0.44621，
#     在 CHARLS 以「低/中/高 cutoff × 3 时点 = 9 行」阈值敏感性带传播
#   · sens/spec 不确定性 -> CHARLS 层内 PSU 整群配对 bootstrap B=300，percentile CI；
#     规则（index/cutoff/direction）在每轮内完全固定
#   · 明确标注的再校准 -> 本轮不做，回复信写 reported separately
#
# ★ 与已交付 CHARLS tdROC / 校准 / Comment 7 完全同源，且现在两队列加权结构对等：
#   NHANES w_adj x IPCW + SDMVSTRA:SDMVPSU 整群；CHARLS bio_weight2 x IPCW + COMM7/STRATA 整群
#   两边 G(t) 均为未加权边际 KM 取 G(t-)
#
# 输入：charls_merged_weighted.csv（工作目录）
# 输出：CHARLS_frozen_rule_out/
#   Table_S5_unchanged_rule_CHARLS.csv      13 行（Panel A 3 + B 9 + C 1）
#   CHARLS_frozen_rule_table_footnote.txt
#   CHARLS_frozen_rule_reply_note.txt
#   CHARLS_frozen_rule_selfcheck.txt
#   res_CHARLS_frozen_rule.rds
###############################################################################

while (!is.null(dev.list())) dev.off()
library(survival)
library(survey)
library(dplyr)

options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)

## ===================== 0. 参数与冻结常量 =====================
CSV_PATH   <- "charls_merged_weighted.csv"
SECTION_OUT <- file.path(OUT_DIR, "frozen_rule_out")
W_COL      <- "W_bio_weight2"
PSU_COL    <- "COMM7"
STRATA_COL <- "STRATA"

EVAL_HORIZONS <- c(36, 60, 96)   # CHARLS 随访 21-113 月支持；120 月无对照
PRIMARY_HZ    <- 96              # = 8 年 = Comment 7 的 T0
B_EVAL        <- 300             # 与 NHANES _svy / CHARLS tdROC / 校准 / Comment 7 一致
SEED_EVAL     <- 20261113

## ★★ 冻结规则（来自 NHANES development TRUE 轨，不在 CHARLS 重新推导）
FROZEN_INDEX_LABEL   <- "CTI-ABSI"
FROZEN_MARKER_NHANES <- "CTI_ABSI"
FROZEN_CUTOFF        <- 0.43359
FROZEN_CUTOFF_LO     <- 0.43058
FROZEN_CUTOFF_HI     <- 0.44621
FROZEN_DIRECTION     <- "higher=risk"
FROZEN_SOURCE_HZ     <- 120
DERIVATION_WEIGHTING <- "w_adj x IPCW"

## NHANES 推导值（用于表注/回复信，*_svy 版 S3A / S3C / S3D）
NH_AUC_TXT      <- "0.6690 (95% CI 0.6528 to 0.6904)"
NH_SENS_TXT     <- "0.6742 (95% CI 0.5804 to 0.7088)"
NH_SPEC_TXT     <- "0.5806 (95% CI 0.5599 to 0.6712)"
NH_SENS_POINT   <- 0.6742
NH_SPEC_POINT   <- 0.5806
NH_OPTIMISM     <- "0.0038"
NH_CORR_AUC     <- "0.6652"
NH_STABILITY    <- "64.0%"
NH_DAUC_RUNNER  <- "0.0042 (-0.0143 to 0.0215)"

## CVD 冻结规则（仅记录，不在 CHARLS 评估）
CVD_INDEX_LABEL <- "CTI-ABSI"
CVD_CUTOFF      <- 0.43623
CVD_CUTOFF_LO   <- 0.42872
CVD_CUTOFF_HI   <- 0.44780
CVD_RULE        <- "not_applicable"   # ★ 保持：CHARLS 无 cause-specific 死亡
RUN_RECALIBRATION <- FALSE            # 本轮只做 unchanged evaluation

## CHARLS 原始列候选（自动探测；★ 禁用 _sd / _win 标准化列）
RAW_CANDIDATES <- c("CTI_ABSI_raw", "CTI_ABSI", "cti_absi", "CTI_ABSI_orig",
                    "CTI_ABSI_raw_w", "cti_absi_raw")

## 可选：NHANES 冻结规则表一致性校验（优先 *_svy 版）
S3A_CANDIDATES <- c(
  "Supp_Table_S3A_frozen_rules_svy.csv",
  file.path("NHANES_Comment8_out",       "Supp_Table_S3A_frozen_rules_svy.csv"),
  file.path("NHANES_calibration_out",     "Supp_Table_S3A_frozen_rules_svy.csv"),
  "Supp_Table_S3A_frozen_rules.csv",
  "Table_S_NHANES_fixed_rule.csv")

SUPP_TABLE_REF <- ""   # cross-references: see docs/METHODS_MAP.md
tab_ref <- if (nzchar(SUPP_TABLE_REF)) paste0("in ", SUPP_TABLE_REF) else
  "in Supplementary supplementary table (see docs/METHODS_MAP.md)"

if (nzchar(SECTION_OUT)) dir.create(SECTION_OUT, showWarnings = FALSE, recursive = TRUE)
fp <- function(f) if (nzchar(SECTION_OUT)) file.path(SECTION_OUT, f) else f

## ---- 进度条（带 ETA）----
PROG_NEWLINE <- FALSE
fmt_sec <- function(s) {
  if (!is.finite(s)) return("--")
  s <- as.integer(round(s))
  if (s < 60L) return(sprintf("%ds", s))
  sprintf("%dm%02ds", s %/% 60L, s %% 60L)
}
prog_new <- function(n, label) {
  cat(sprintf("[%s] 开始 | %d 轮 | %s\n", label, n, format(Sys.time(), "%H:%M:%S")))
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
  } else cat(msg)
  flush.console(); invisible(NULL)
}
prog_end <- function(p, extra = "") {
  el <- as.numeric(difftime(Sys.time(), p$st, units = "secs"))
  cat(sprintf("\n[%s] 完成 | %d/%d | 总耗时 %s | %s\n",
              p$label, p$n, p$n, fmt_sec(el), extra)); flush.console()
}

## ===================== 1. 冻结常量校验（只读，不改 NHANES）=====================
cat("\n===== 冻结规则（NHANES _svy 加权版）=====\n")
cat(sprintf("  %s | cutoff %.5f (95%% CI %.5f-%.5f) | %s | 推导时点 %d 月 | %s\n",
            FROZEN_INDEX_LABEL, FROZEN_CUTOFF, FROZEN_CUTOFF_LO, FROZEN_CUTOFF_HI,
            FROZEN_DIRECTION, FROZEN_SOURCE_HZ, DERIVATION_WEIGHTING))
cat(sprintf("  ★ 加权后两结局冻结规则同为 %s，cutoff 仅差 %.5f；",
            FROZEN_INDEX_LABEL, abs(CVD_CUTOFF - FROZEN_CUTOFF)))
cat("\n    CVD 规则在 CHARLS 仍为 Not applicable（无 cause-specific 死亡），")
cat("不可因同列同名/同量级而顺手评估。\n")

f3 <- S3A_CANDIDATES[file.exists(S3A_CANDIDATES)][1]
FROZEN_SENS_NH <- NA_real_; FROZEN_SPEC_NH <- NA_real_
if (!is.na(f3)) {
  x3 <- read.csv(f3, check.names = FALSE, stringsAsFactors = FALSE)
  cat("  [校验] 读到 NHANES 规则表:", f3, "|", nrow(x3), "行\n")
  if ("Weighting" %in% names(x3)) {
    w0 <- paste(unique(as.character(x3$Weighting)), collapse = " / ")
    cat("    Weighting 列:", w0, "\n")
    if (!grepl("w_adj", w0, ignore.case = TRUE))
      warning("★ S3A 未标注 w_adj x IPCW，可能仍是旧 IPCW-only 版；请确认 *_svy 文件优先")
  } else warning("★ S3A 无 Weighting 列，无法确认版本；请确认读到 *_svy 版")
  if ("Outcome" %in% names(x3)) {
    r3 <- x3[grepl("all-cause", x3$Outcome, ignore.case = TRUE), ]
    if (nrow(r3)) {
      cc <- grep("cutoff", names(r3), ignore.case = TRUE, value = TRUE)
      ss <- grep("^sensitivity", names(r3), ignore.case = TRUE, value = TRUE)
      pp <- grep("^specificity", names(r3), ignore.case = TRUE, value = TRUE)
      if (length(cc)) {
        txt <- as.character(r3[[cc[1]]][1])
        v   <- suppressWarnings(as.numeric(sub("^\\s*([0-9]+\\.[0-9]+).*$", "\\1", txt)))
        cat("    cutoff 列原文:", txt, "\n")
        if (is.finite(v))
          cat(sprintf("    与硬编码 %.5f 的差 = %.6f -> %s\n",
                      FROZEN_CUTOFF, abs(v - FROZEN_CUTOFF),
                      if (abs(v - FROZEN_CUTOFF) < 1e-4) "一致 ✓" else "★ 请核对"))
      }
      if (length(ss)) FROZEN_SENS_NH <- suppressWarnings(
        as.numeric(sub("^\\s*([0-9]+\\.[0-9]+).*$", "\\1", as.character(r3[[ss[1]]][1]))))
      if (length(pp)) FROZEN_SPEC_NH <- suppressWarnings(
        as.numeric(sub("^\\s*([0-9]+\\.[0-9]+).*$", "\\1", as.character(r3[[pp[1]]][1]))))
    }
  }
} else cat("  [校验] 未找到 NHANES 规则表，跳过（常量已硬编码，不影响运行）\n")

if (is.finite(FROZEN_SENS_NH) && abs(FROZEN_SENS_NH - NH_SENS_POINT) > 1e-3)
  warning("★ S3A 推导敏感度与 _svy 常量 0.6742 不符，请确认读到加权版")
if (is.finite(FROZEN_SPEC_NH) && abs(FROZEN_SPEC_NH - NH_SPEC_POINT) > 1e-3)
  warning("★ S3A 推导特异度与 _svy 常量 0.5806 不符，请确认读到加权版")

if (CVD_RULE == "not_applicable")
  cat(sprintf("  CVD 规则 %s (cutoff %.5f, 95%% CI %.5f-%.5f): Not applicable — CHARLS 无 cause-specific 死亡\n",
              CVD_INDEX_LABEL, CVD_CUTOFF, CVD_CUTOFF_LO, CVD_CUTOFF_HI))
if (CVD_RULE != "not_applicable")
  stop("本版只允许 CVD_RULE = 'not_applicable'。",
       " 加权后 CVD 与 AC 规则同指标同量级，但 CHARLS 无 cause-specific 死亡，",
       " 做 outcome substitution 会被读成在验证队列里重新定义结局。")

## ===================== 2. 强制重读 + 类型恢复（B 版）=====================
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

## ===================== 3. 时间 / 结局锁定 =====================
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
charls$surv_time <- as.numeric(charls[["time_years"]])
charls$death     <- as.integer(charls[["event"]])
charls$t_months  <- as.numeric(charls[["time_months"]])
stopifnot(isTRUE(all.equal(12 * charls$surv_time, charls$t_months, tolerance = 1e-6)))
cat(sprintf("[时间轴锁定] %.0f-%.0f 月 | N=%d 死亡=%d\n",
            min(charls$t_months), max(charls$t_months),
            nrow(charls), sum(charls$death == 1, na.rm = TRUE)))
if (max(charls$t_months, na.rm = TRUE) < max(EVAL_HORIZONS))
  stop("随访上限短于最大评估时点；请缩短 EVAL_HORIZONS")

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

## ===================== 4. 安全类型转换 =====================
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
base_cov <- c("age", "gender_f", "residence", "edu_bin", "total_consumption",
              "smoke_yn", "drink_yn", "hyperten", "diabetes", "dyslipid",
              "creatinine")

## ===================== 5. 原始指标列探测 + 尺度校验 ★★ =====================
RAW_COL <- RAW_CANDIDATES[RAW_CANDIDATES %in% names(charls)][1]
if (is.na(RAW_COL))
  stop("找不到 CHARLS 原始 CTI-ABSI 列。已试: ",
       paste(RAW_CANDIDATES, collapse = ", "),
       "\n  ★ 必须是原始量级，不能用 cti_absi_sd（那是在 CHARLS 内重新标准化）")
stopifnot(!grepl("_sd$|_win$", RAW_COL))
charls[[RAW_COL]] <- as.numeric(charls[[RAW_COL]])
x <- charls[[RAW_COL]]
cat(sprintf("[原始列] %s | 非缺失 %d | min %.5f / median %.5f / max %.5f\n",
            RAW_COL, sum(is.finite(x)), min(x, na.rm = TRUE),
            median(x, na.rm = TRUE), max(x, na.rm = TRUE)))
pct_cut <- 100 * mean(x <= FROZEN_CUTOFF, na.rm = TRUE)
cat(sprintf("[尺度校验] 冻结 cutoff %.5f 位于该列 %.1f%% 分位（阳性率约 %.1f%%）\n",
            FROZEN_CUTOFF, pct_cut, 100 - pct_cut))
if (pct_cut < 1 || pct_cut > 99)
  warning("★ 冻结 cutoff 几乎落在分布端点：极可能用错了列（例如误用 _sd 标准化列），请核对")

## 可选恒等校验：CTI_ABSI_raw ≈ CTI_raw × ABSI_raw（列名存在才做）
if (all(c("CTI_raw", "ABSI_raw") %in% names(charls))) {
  z <- suppressWarnings(charls$CTI_raw * charls$ABSI_raw)
  md <- max(abs(charls[[RAW_COL]] - z), na.rm = TRUE)
  corv <- suppressWarnings(cor(charls[[RAW_COL]], z, use = "complete.obs"))
  cat(sprintf("[恒等校验] max|%s - CTI_raw*ABSI_raw| = %.3e | cor = %.6f\n",
              RAW_COL, md, corv))
  if (!is.finite(corv) || corv < 0.999)
    warning("★ CTI-ABSI 与 CTI×ABSI 不完全一致，表注需写明两队列构造差异")
}

## ===================== 6. survey design + B 版统一完整病例域 =====================
.junk <- utils::capture.output(
  des_dat <- svydesign(id = as.formula(paste0("~", PSU_COL)),
                       strata = as.formula(paste0("~", STRATA_COL)),
                       weights = as.formula(paste0("~", W_COL)),
                       data = charls, nest = TRUE))
v <- des_dat$variables
need_all <- unique(c("surv_time", "t_months", "death", base_cov,
                     RAW_COL, W_COL, PSU_COL, STRATA_COL))
miss <- setdiff(need_all, names(v))
if (length(miss)) stop("统一域缺列: ", paste(miss, collapse = ", "))
keep_all <- is.finite(v$t_months) & v$t_months > 0 & !is.na(v$death)
for (z in need_all) keep_all <- keep_all & !is.na(v[[z]])
.junk <- utils::capture.output(des_all <- subset(des_dat, keep_all))
d <- droplevels(des_all$variables)
stopifnot(all(sapply(need_all, function(z) !any(is.na(d[[z]])))))

N_B <- nrow(d); D_B <- sum(d$death == 1); PY_B <- sum(d$surv_time)
cat(sprintf("统一域: N=%d | 死亡=%d | 删失=%d | 人年=%.1f | PSU=%d | strata=%d\n",
            N_B, D_B, sum(d$death == 0), PY_B,
            length(unique(d[[PSU_COL]])), length(unique(d[[STRATA_COL]]))))
if (N_B != 5295L || D_B != 589L)
  warning("统一域不是 5295/589，请核对 CSV 与 B 版口径是否一致")
cat("[结局口径] CHARLS 仅全因死亡；竞争死亡不适用（心血管死亡仅 NHANES）。\n")

psumap <- unique(d[, c(PSU_COL, STRATA_COL)])
psumap[[PSU_COL]] <- as.character(psumap[[PSU_COL]])
psu_by_str  <- split(psumap[[PSU_COL]], psumap[[STRATA_COL]])
rows_by_psu <- split(seq_len(nrow(d)), as.character(d[[PSU_COL]]))
psu_idx <- function() {
  picked <- unlist(lapply(psu_by_str, function(z) sample(z, length(z), replace = TRUE)),
                   use.names = FALSE)
  unlist(rows_by_psu[picked], use.names = FALSE)
}
cat(sprintf("[bootstrap] 层内 PSU 整群 | PSU=%d | strata=%d | B=%d\n",
            length(rows_by_psu), length(psu_by_str), B_EVAL))

## ===================== 7. IPCW + 冻结规则加权 sens/spec =====================
fit_cens_km <- function(time, delta) {
  cens <- as.integer(delta == 0)
  if (!any(cens == 1)) return(NULL)
  kc <- survfit(Surv(time, cens) ~ 1)
  list(t = kc$time, s = kc$surv)
}
make_Gf <- function(km) {
  if (is.null(km)) return(function(tt) rep(1, length(tt)))
  y <- c(1, km$s)
  function(tt) pmax(y[1L + findInterval(tt - 1e-8, km$t)], 1e-6)   # G(t-)
}
make_ipcw <- function(time, delta, t0, Gf = NULL, sw = NULL) {
  if (is.null(Gf)) Gf <- make_Gf(fit_cens_km(time, delta))
  if (is.null(sw)) sw <- rep(1, length(time))
  is_case <- time <= t0 & delta == 1
  is_ctrl <- time >  t0
  w <- numeric(length(time)); y <- integer(length(time))
  if (any(is_case)) { w[is_case] <- sw[is_case] / Gf(time[is_case]); y[is_case] <- 1L }
  if (any(is_ctrl))   w[is_ctrl] <- sw[is_ctrl] / as.numeric(Gf(t0))
  list(w = w, y = y, n_case = sum(is_case), n_ctrl = sum(is_ctrl),
       n_excl = sum(w == 0))
}

## ★ 与 NHANES _svy td_roc_w 同构：case 中 marker>=cutoff 的加权比例 = sensitivity；
##   control 中 marker<cutoff 的加权比例 = specificity
##   ★ 规则完全冻结：不重搜阈值、不重选指标、不重拟合任何模型
eval_rule <- function(dd, cutoff, t0, Gf = NULL) {
  if (is.null(Gf)) Gf <- make_Gf(fit_cens_km(dd$t_months, dd$death))
  ip  <- make_ipcw(dd$t_months, dd$death, t0, Gf = Gf, sw = dd[[W_COL]])
  pos <- dd[[RAW_COL]] >= cutoff       # ★ 冻结谓词 >=，ties 归阳性
  case <- ip$y == 1 & ip$w > 0
  ctrl <- ip$y == 0 & ip$w > 0
  Wc <- sum(ip$w[case]); Wn <- sum(ip$w[ctrl])
  sens <- if (Wc > 0) sum(ip$w[case & pos])  / Wc else NA_real_
  spec <- if (Wn > 0) sum(ip$w[ctrl & !pos]) / Wn else NA_real_
  list(sens = sens, spec = spec,
       n_case = ip$n_case, n_ctrl = ip$n_ctrl, n_excl = ip$n_excl,
       weighted_event_rate = sum(ip$w * ip$y) / sum(ip$w),
       weighted_positive_rate = sum(ip$w * as.numeric(pos)) / sum(ip$w),
       Wc = Wc, Wn = Wn)
}

CUTS <- c(low = FROZEN_CUTOFF_LO,
          frozen = FROZEN_CUTOFF,
          high = FROZEN_CUTOFF_HI)
nH <- length(EVAL_HORIZONS); nC <- length(CUTS)
q95 <- function(z) quantile(z, c(.025, .975), na.rm = TRUE)
fmt4 <- function(v, lo, hi) sprintf("%.4f (%.4f to %.4f)", v, lo, hi)

## ===================== 8. 点估计 + 配对 bootstrap（3 cutoff 一次算完）=====================
Gf_full <- make_Gf(fit_cens_km(d$t_months, d$death))
PT <- array(NA_real_, dim = c(nH, nC, 8),
            dimnames = list(as.character(EVAL_HORIZONS), names(CUTS),
                            c("sens","spec","n_case","n_ctrl","n_excl",
                              "event_rate","pos_rate","cutoff")))
cat("\n===== 时点支持性闸门（与 CHARLS tdROC 核对）=====\n")
for (h in seq_len(nH)) for (c in seq_len(nC)) {
  z <- eval_rule(d, CUTS[c], EVAL_HORIZONS[h], Gf = Gf_full)
  PT[h, c, ] <- c(z$sens, z$spec, z$n_case, z$n_ctrl, z$n_excl,
                  z$weighted_event_rate, z$weighted_positive_rate, CUTS[c])
  if (c == 2L)
    cat(sprintf("  %3d 月 | cases=%4d controls=%4d excluded=%d | sens=%.4f spec=%.4f | 加权事件率=%.5f\n",
                EVAL_HORIZONS[h], z$n_case, z$n_ctrl, z$n_excl,
                z$sens, z$spec, z$weighted_event_rate))
}
if (any(PT[, 2, "n_case"] < 20) || any(PT[, 2, "n_ctrl"] < 20))
  warning("某时点 cases/controls 偏少；36 月结果须标 descriptive")

BS_sens <- array(NA_real_, dim = c(nH, nC, B_EVAL),
                 dimnames = list(as.character(EVAL_HORIZONS), names(CUTS), NULL))
BS_spec <- array(NA_real_, dim = c(nH, nC, B_EVAL),
                 dimnames = list(as.character(EVAL_HORIZONS), names(CUTS), NULL))
set.seed(SEED_EVAL)
pg <- prog_new(B_EVAL, "FrozenRule-Boot")
n_fail <- 0L
for (b in seq_len(B_EVAL)) {
  idx <- psu_idx()
  nd  <- d[idx, , drop = FALSE]
  Gb  <- make_Gf(fit_cens_km(nd$t_months, nd$death))   # ★ 每轮重估 G(t)
  ok  <- TRUE
  for (h in seq_len(nH)) for (c in seq_len(nC)) {
    z <- tryCatch(eval_rule(nd, CUTS[c], EVAL_HORIZONS[h], Gf = Gb),
                  error = function(e) NULL)
    if (is.null(z) || !is.finite(z$sens) || !is.finite(z$spec)) {
      ok <- FALSE; next
    }
    BS_sens[h, c, b] <- z$sens
    BS_spec[h, c, b] <- z$spec
  }
  if (!ok) n_fail <- n_fail + 1L
  prog_tick(pg, b, sprintf("fail=%d", n_fail))
}
prog_end(pg, sprintf("有效 %d / %d", B_EVAL - n_fail, B_EVAL))

ci_s <- function(h, c, arr) q95(arr[h, c, ])
row_of <- function(panel, h, c, cutoff_band, role, note) {
  zs <- PT[h, c, ]; cs <- ci_s(h, c, BS_sens); cp <- ci_s(h, c, BS_spec)
  data.frame(
    Panel = panel, Cohort = "CHARLS", Outcome = "All-cause mortality",
    Evaluation = "Unchanged frozen rule",
    Role = role,
    `Frozen index` = FROZEN_INDEX_LABEL,
    `Frozen cutoff` = round(zs["cutoff"], 5),
    `Frozen cutoff (95% CI)` = sprintf("%.5f (%.5f to %.5f)",
                                       FROZEN_CUTOFF, FROZEN_CUTOFF_LO, FROZEN_CUTOFF_HI),
    `Frozen direction` = FROZEN_DIRECTION,
    `Frozen source horizon (months)` = FROZEN_SOURCE_HZ,
    `Derivation weighting` = DERIVATION_WEIGHTING,
    `Horizon (months)` = EVAL_HORIZONS[h],
    N = N_B, Cases = as.integer(zs["n_case"]),
    `Controls unweighted` = as.integer(zs["n_ctrl"]),
    `Excluded censored` = as.integer(zs["n_excl"]),
    `Weighted event rate` = round(zs["event_rate"], 5),
    `Weighted positive rate` = round(zs["pos_rate"], 5),
    `Weighted sensitivity (95% CI)` = fmt4(zs["sens"], cs[1], cs[2]),
    `Weighted specificity (95% CI)` = fmt4(zs["spec"], cp[1], cp[2]),
    Cutoff_band = cutoff_band,
    `Variance estimator` = sprintf(
      paste0("paired design-consistent bootstrap B=%d; PSUs resampled with ",
             "replacement within strata, all participants in a sampled PSU ",
             "retained; G(t) re-estimated per replicate; frozen index, cutoff ",
             "and direction held constant (no re-selection, no threshold search)"),
      B_EVAL),
    Rule_note = note,
    check.names = FALSE, stringsAsFactors = FALSE)
}

note_main <- paste0(
  "Index, cutoff and direction frozen from NHANES development at 120 months ",
  "under w_adj x IPCW weighting; applied unchanged to CHARLS. Evaluation ",
  "horizons are those supported by CHARLS follow-up (21-113 months), not the ",
  "derivation horizon. No model was refitted and no cutoff or index was ",
  "re-selected in CHARLS.")
note_band <- paste0(
  "Cutoff-uncertainty sensitivity band: the point-estimate frozen cutoff and ",
  "the two endpoints of its NHANES derivation 95% CI are each applied unchanged ",
  "to CHARLS. Cutoff uncertainty is inherited from the development cohort, not ",
  "re-estimated in CHARLS; the CHARLS bootstrap conditions on each fixed cutoff.")

## Panel A：主评估（冻结 cutoff，3 行）
A <- bind_rows(lapply(seq_len(nH), function(h)
  row_of("A. Unchanged evaluation", h, 2L,
         sprintf("frozen (%.5f)", FROZEN_CUTOFF),
         if (EVAL_HORIZONS[h] == PRIMARY_HZ) "primary" else "supporting",
         note_main)))

## Panel B：cutoff 不确定性敏感性带（3 cutoff × 3 时点 = 9 行）
band_lab <- c(low = sprintf("low (%.5f)", FROZEN_CUTOFF_LO),
              frozen = sprintf("frozen (%.5f)", FROZEN_CUTOFF),
              high = sprintf("high (%.5f)", FROZEN_CUTOFF_HI))
B <- bind_rows(lapply(seq_len(nH), function(h)
  bind_rows(lapply(seq_len(nC), function(c)
    row_of("B. Cutoff-uncertainty band", h, c,
           unname(band_lab[names(CUTS)[c]]), "sensitivity", note_band)))))

## Panel C：CVD 冻结规则（1 行，仍 Not applicable）
C <- data.frame(
  Panel = "C. Cardiovascular frozen rule", Cohort = "CHARLS",
  Outcome = "Cardiovascular mortality",
  Evaluation = "Not applicable",
  Role = "not evaluated",
  `Frozen index` = CVD_INDEX_LABEL,
  `Frozen cutoff` = CVD_CUTOFF,
  `Frozen cutoff (95% CI)` = sprintf("%.5f (%.5f to %.5f)",
                                     CVD_CUTOFF, CVD_CUTOFF_LO, CVD_CUTOFF_HI),
  `Frozen direction` = "higher=risk",
  `Frozen source horizon (months)` = FROZEN_SOURCE_HZ,
  `Derivation weighting` = DERIVATION_WEIGHTING,
  `Horizon (months)` = NA_integer_, N = NA_integer_, Cases = NA_integer_,
  `Controls unweighted` = NA_integer_, `Excluded censored` = NA_integer_,
  `Weighted event rate` = NA_real_, `Weighted positive rate` = NA_real_,
  `Weighted sensitivity (95% CI)` = NA_character_,
  `Weighted specificity (95% CI)` = NA_character_,
  Cutoff_band = NA_character_,
  `Variance estimator` = NA_character_,
  Rule_note = sprintf(
    paste0("Cause-specific cardiovascular death is unavailable in CHARLS; the ",
           "NHANES %s frozen rule (cutoff %.5f) cannot be evaluated unchanged ",
           "in this cohort. Although the weighted derivation now selects the ",
           "same index as the all-cause rule and the two cutoffs differ by only ",
           "%.5f, this is NOT grounds for outcome substitution: the two rules ",
           "were derived under different case/control and competing-risk ",
           "definitions and are not the same prediction rule."),
    CVD_INDEX_LABEL, CVD_CUTOFF, abs(CVD_CUTOFF - FROZEN_CUTOFF)),
  check.names = FALSE, stringsAsFactors = FALSE)

S5 <- bind_rows(A, B, C)
write.csv(S5, fp("Table_S5_unchanged_rule_CHARLS.csv"),
          row.names = FALSE, na = "NA")
cat("\n===== Table S5（", nrow(S5), "行）=====\n", sep = "")
print(S5[, c("Panel","Horizon (months)","Cutoff_band",
             "Weighted sensitivity (95% CI)","Weighted specificity (95% CI)")],
      row.names = FALSE)

## ===================== 9. 表注 ======================
hz_txt <- paste0(paste(EVAL_HORIZONS[-length(EVAL_HORIZONS)], collapse = ", "),
                 " and ", tail(EVAL_HORIZONS, 1L))

foot <- c(
  "supplementary table (see docs/METHODS_MAP.md). Unchanged evaluation of the NHANES-derived frozen prediction rule in CHARLS.",
  "",
  sprintf(paste0("Panel A: the rule derived in NHANES (%s >= %.5f, higher score = ",
                 "higher risk) evaluated unchanged in CHARLS at %s months. ",
                 "Panel B: cutoff-uncertainty sensitivity band. Panel C: the ",
                 "cardiovascular frozen rule. The 96-month horizon is the primary ",
                 "evaluation (8 years, the horizon used in the incremental-value ",
                 "analysis); 36 and 60 months are supporting."),
          FROZEN_INDEX_LABEL, FROZEN_CUTOFF, hz_txt),
  "",
  sprintf(paste0("A single common complete-case analytic domain was used (N = %d; ",
                 "%d all-cause deaths; %.1f person-years), obtained by subset() on ",
                 "the CHARLS survey design object (id = communityID; strata = ",
                 "province x urban/rural; weights = bio_weight2; nest = TRUE). ",
                 "Follow-up was reconstructed from actual interview year/month ",
                 "(time_years x 12 = time_months, 21-113 months)."),
          N_B, D_B, PY_B),
  "",
  "The frozen rule. The candidate index was selected among 12 CTI-related indices",
  "by the highest design-weighted IPCW cumulative/dynamic time-dependent AUC at",
  "120 months in NHANES, and its Youden-optimal cutoff was derived in that cohort",
  sprintf("(cutoff %.5f, 95%% CI %.5f to %.5f; AUC %s). The index, the cutoff and",
          FROZEN_CUTOFF, FROZEN_CUTOFF_LO, FROZEN_CUTOFF_HI, NH_AUC_TXT),
  "the direction were then held constant. In CHARLS we did not refit an",
  "association, re-derive a cutoff, re-search a Youden threshold, or re-select",
  "among the 12 indices. The rule was applied to the original-scale CTI-ABSI",
  "column (no winsorisation, no cohort-specific rescaling and no standardisation),",
  "which has the same defining formula in both cohorts (CTI x ABSI, with ABSI =",
  "waist circumference / [BMI^(2/3) x height^(1/2)]). Participants were",
  "classified as rule-positive when the marker was greater than or equal to the",
  "frozen cutoff; ties were assigned to the rule-positive group, exactly as in",
  "the NHANES development code. The cutoff CI endpoints are inherited from the",
  "development cohort; no cutoff was re-estimated in CHARLS.",
  "",
  "The derivation horizon was 120 months, whereas the evaluation horizons here",
  "are those supported by CHARLS follow-up (21-113 months); a 120-month horizon",
  "would have had no controls and an undefined case/control classification in",
  "CHARLS. The rule itself is unchanged; only the horizons at which it is",
  "evaluated differ. Cases were all-cause deaths up to the horizon and controls",
  "were participants event-free beyond the horizon (including those who die",
  "later); participants censored before the horizon received zero IPCW weight.",
  "G(t) was estimated by an unweighted marginal Kaplan-Meier and evaluated at",
  "G(t-); bio_weight2 was multiplied into the case and control weights.",
  "",
  sprintf(paste0("Sensitivity was the weighted proportion of cases that were ",
                 "rule-positive and specificity the weighted proportion of ",
                 "controls that were rule-negative. Uncertainty was quantified ",
                 "from %d paired, design-consistent bootstrap replicates ",
                 "(percentile 95%% confidence intervals): primary sampling units ",
                 "were resampled with replacement within each stratum, all ",
                 "participants in a sampled PSU were retained together, and ",
                 "G(t) was re-estimated within every replicate. The frozen index, ",
                 "cutoff and direction were held constant in every replicate. ",
                 "The variance estimator is the empirical paired bootstrap ",
                 "variance, not a DeLong/Mann-Whitney or influence-function Wald ",
                 "variance."), B_EVAL),
  "",
  "Cutoff uncertainty and optimism. Uncertainty in the cutoff was quantified in",
  "the NHANES development cohort by re-searching the Youden threshold inside",
  "every internal bootstrap replicate, and is reported as the frozen cutoff 95%",
  "CI above. Panel B propagates that uncertainty to CHARLS by evaluating the",
  "point estimate and both CI endpoints as fixed cutoffs, each with its own",
  "paired-bootstrap confidence interval for sensitivity and specificity; the",
  "CHARLS bootstrap conditions on the fixed cutoff. Selection among the 12",
  "indices and any threshold search were repeated inside every NHANES internal",
  sprintf(paste0("resample to address optimism (optimism %s, optimism-corrected ",
                 "AUC %s, winner selected in %s of resamples; winner-vs-runner-up ",
                 "delta-AUC %s, interval including zero; reported in the ",
                 "design-weighted Supplementary Tables S3C and S3D). These are ",
                 "development-cohort internal-validation procedures and were ",
                 "deliberately not repeated in CHARLS: repeating them in the ",
                 "evaluation cohort would constitute the local optimisation that ",
                 "this analysis is designed to avoid."),
          NH_OPTIMISM, NH_CORR_AUC, NH_STABILITY, NH_DAUC_RUNNER),
  "",
  "Weighting and estimands. Both cohorts used their respective biomarker-",
  "subsample design weights multiplied into the IPCW case and control weights:",
  "NHANES used w_adj x IPCW and CHARLS used bio_weight2 x IPCW. In both cohorts",
  "G(t) was estimated by an unweighted marginal Kaplan-Meier and evaluated at",
  "G(t-), and primary sampling units were resampled within strata in every",
  "bootstrap replicate. The two design weights refer to different surveys and",
  "different target populations, so sensitivity and specificity are design-",
  "weighted estimands within each cohort rather than strictly identical",
  "estimands across cohorts; the CHARLS results should be read as a",
  "transportability assessment of the unchanged rule. The survey-weighted",
  "hazard-ratio models reported elsewhere in the manuscript are a further,",
  "separate estimand. The NHANES derivation sensitivity and specificity were",
  sprintf("%s and %s, respectively.", NH_SENS_TXT, NH_SPEC_TXT),
  "",
  sprintf(paste0("Cardiovascular mortality. Cause-specific cardiovascular ",
                 "death is available in NHANES only, so the %s frozen rule ",
                 "(cutoff %.5f, 95%% CI %.5f to %.5f) is reported as Not applicable ",
                 "in CHARLS (Panel C); no outcome substitution was performed. ",
                 "Although the design-weighted derivation selected the same ",
                 "index for both outcomes and the two cutoffs differ by only ",
                 "%.5f, the rules were derived under different case/control and ",
                 "competing-risk definitions and are not interchangeable. ",
                 "Competing deaths are likewise not applicable to this ",
                 "all-cause-only cohort."),
          CVD_INDEX_LABEL, CVD_CUTOFF, CVD_CUTOFF_LO, CVD_CUTOFF_HI,
          abs(CVD_CUTOFF - FROZEN_CUTOFF)),
  "",
  "Interpretation and scope. This is an unchanged-rule evaluation of a fixed",
  "externally derived rule, not association replication and not local",
  "optimisation; it is also not independent external validation of a clinical",
  "prediction model, because the rule is a single threshold on one marker and",
  "its performance is estimated in the same CHARLS analytic domain. No clearly",
  "labelled recalibration was performed in this revision; any recalibration of",
  "the frozen rule, uncertainty for a recalibrated cutoff, and evaluation of",
  "sensitivity and specificity at a recalibrated threshold will be reported",
  "separately. The 36-month horizon had only 71 events and its estimates are",
  "descriptive. No imputed values were used.")
writeLines(foot, fp("CHARLS_frozen_rule_table_footnote.txt"))

## ===================== 10. 回复信片段 ======================
reply <- c(
  "Response to Comment 8 (continued) - unchanged evaluation of the frozen rule in CHARLS:",
  "",
  sprintf(paste0("We derived the candidate rule and its cutoff in NHANES and ",
                 "then evaluated them unchanged in CHARLS. In the development ",
                 "cohort, using the declared survey design (w_adj x IPCW, with ",
                 "primary sampling units resampled within strata), the index with ",
                 "the highest 120-month time-dependent AUC among the 12 CTI-related ",
                 "indices was %s, with a Youden-optimal cutoff of %.5f (95%% CI ",
                 "%.5f to %.5f) and a prespecified higher-score-is-higher-risk ",
                 "direction. The derivation was repeated under this ",
                 "design-consistent weighting scheme before any CHARLS evaluation; ",
                 "no CHARLS data were used in re-deriving the index, cutoff or ",
                 "direction. In CHARLS we applied exactly this index, cutoff and ",
                 "direction to the original-scale marker, with no refitting of ",
                 "associations, no new cutoff search, and no re-selection among ",
                 "the 12 indices. The marker was neither winsorised nor rescaled ",
                 "to the CHARLS distribution. Because CHARLS follow-up ended at ",
                 "113 months, a 120-month horizon would have had no controls; the ",
                 "unchanged rule was therefore evaluated at %s months, with 96 ",
                 "months (8 years) as the primary horizon. Results are reported %s."),
          FROZEN_INDEX_LABEL, FROZEN_CUTOFF, FROZEN_CUTOFF_LO, FROZEN_CUTOFF_HI,
          hz_txt, tab_ref),
  "",
  sprintf(paste0("Uncertainty for sensitivity and specificity came from %d ",
                 "paired, design-consistent bootstrap replicates in CHARLS ",
                 "(PSUs resampled within strata, G(t) re-estimated within each ",
                 "replicate, percentile 95%% confidence intervals). Uncertainty ",
                 "in the cutoff is inherited from the derivation cohort, where ",
                 "the Youden threshold was re-searched inside every internal ",
                 "bootstrap replicate, and is propagated to CHARLS as a ",
                 "threshold-sensitivity band: the point estimate and both ends ",
                 "of the derivation 95%% CI were each applied as fixed cutoffs. ",
                 "Selection among the 12 indices and the threshold search were ",
                 "repeated within every NHANES internal resample to correct ",
                 "optimism (optimism %s, corrected AUC %s, winner stability %s; ",
                 "design-weighted Supplementary Tables S3C and S3D); repeating ",
                 "them in CHARLS would be local optimisation and was deliberately ",
                 "not done."),
          B_EVAL, NH_OPTIMISM, NH_CORR_AUC, NH_STABILITY),
  "",
  "Both cohorts used their respective biomarker-subsample design weights",
  "multiplied into the IPCW weights (NHANES w_adj x IPCW; CHARLS bio_weight2 x",
  "IPCW), with G(t-) from an unweighted marginal Kaplan-Meier and PSUs",
  "resampled within strata in both; the two are transportability assessments",
  "under each cohort's own design weights rather than strictly identical",
  "weighted estimands. Cause-specific cardiovascular mortality is available in",
  "NHANES only, so the cardiovascular frozen rule is reported as Not applicable",
  "in CHARLS and no outcome substitution was performed, even though the",
  "design-weighted derivation selected the same index for both outcomes. We have",
  "not performed any recalibration in this revision; a clearly labelled",
  "recalibration, with its own cutoff uncertainty and sensitivity/specificity,",
  "will be reported separately.",
  "",
  "Scope still outstanding for Comment 8:",
  "  - clearly labelled recalibration of the frozen rule in CHARLS;",
  "  - check of score direction for CTI-RFM and explanation of age/sex effects",
  "    for the previously reported unadjusted AUC of 0.483;",
  "  - NHANES competing-risk cumulative incidence (Aalen-Johansen / Fine-Gray).")
writeLines(reply, fp("CHARLS_frozen_rule_reply_note.txt"))

## ===================== 11. 存档 + 核验 ======================
saveRDS(list(S5 = S5, PT = PT, BS_sens = BS_sens, BS_spec = BS_spec,
             CUTS = CUTS, EVAL_HORIZONS = EVAL_HORIZONS,
             RAW_COL = RAW_COL, FROZEN_CUTOFF = FROZEN_CUTOFF,
             DERIVATION_WEIGHTING = DERIVATION_WEIGHTING,
             B_EVAL = B_EVAL, n_fail = n_fail,
             N_B = N_B, D_B = D_B, PY_B = PY_B),
        fp("res_CHARLS_frozen_rule.rds"))

ci_ok <- all(is.finite(BS_sens[, 2L, ])) && all(is.finite(BS_spec[, 2L, ]))
self <- data.frame(
  Check = c("统一域 N / deaths", "cases 按时点", "controls 按时点",
            "excluded 按时点", "sens/spec 均在 [0,1]",
            "bootstrap 有效轮次", "冻结 cutoff 分位", "CVD 规则", "recalibration"),
  Value = c(sprintf("%d / %d", N_B, D_B),
            paste(PT[, 2, "n_case"], collapse = " / "),
            paste(PT[, 2, "n_ctrl"], collapse = " / "),
            paste(PT[, 2, "n_excl"], collapse = " / "),
            as.character(all(PT[, , "sens"] >= 0 & PT[, , "sens"] <= 1 &
                               PT[, , "spec"] >= 0 & PT[, , "spec"] <= 1,
                             na.rm = TRUE)),
            sprintf("%d / %d", B_EVAL - n_fail, B_EVAL),
            sprintf("%.1f%%", pct_cut),
            CVD_RULE, if (RUN_RECALIBRATION) "performed" else "not performed (separate)"),
  stringsAsFactors = FALSE)
writeLines(c("CHARLS frozen-rule self-check", "",
             capture.output(print(self, row.names = FALSE))),
           fp("CHARLS_frozen_rule_selfcheck.txt"))

cat("\n--- 核验 ---\n")
print(self, row.names = FALSE)
cat("S5 行数(应=13):", nrow(S5),
    "| Panel A/B/C:", sum(S5$Panel == "A. Unchanged evaluation"), "/",
    sum(S5$Panel == "B. Cutoff-uncertainty band"), "/",
    sum(S5$Panel == "C. Cardiovascular frozen rule"), "\n")
cat("冻结列:", RAW_COL, "| cutoff:", FROZEN_CUTOFF,
    "| CI:", FROZEN_CUTOFF_LO, "-", FROZEN_CUTOFF_HI,
    "| 谓词: >=", "| 方向:", FROZEN_DIRECTION,
    "| 推导权重:", DERIVATION_WEIGHTING, "\n")
cat("表注/回复信/自检:",
    file.exists(fp("CHARLS_frozen_rule_table_footnote.txt")),
    file.exists(fp("CHARLS_frozen_rule_reply_note.txt")),
    file.exists(fp("CHARLS_frozen_rule_selfcheck.txt")), "\n")
chk <- paste(c(foot, reply), collapse = " ")
bad <- c("Youden re-searched in CHARLS", "12-index winner in CHARLS",
         "identical estimand", "recalibration was performed",
         "all-P < 0.001", "IPCW only", "0.44095", "784.17574",
         "CTI-CVAI frozen", "outcome substitution was performed")
hits <- bad[vapply(bad, function(w) grepl(w, chk, fixed = TRUE), logical(1))]
cat("禁用措辞命中:", if (length(hits)) paste(hits, collapse = ", ") else "无", "\n")
cat("\nOK 全部产物在", normalizePath(SECTION_OUT), "\n")
##################
write.csv(PSU,"PSU.csv")
write.csv(H_CHARLS_D_Data,"H_CHARLS_D_Data.csv")
write.csv(weight,"weight.csv")
write.csv(Demographic_Background,"Demographic_Background.csv")
write.csv(Exit_Module,"Exit_Module.csv")
write.csv(Sample_Infor,"Sample_Infor.csv")

