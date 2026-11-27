# ============================================================================
# 05_charls_exclude2y.R
# Role:    Sensitivity / heterogeneity
# Content: CHARLS exclusion of deaths within 2 years, full frame 5453/610
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


###############################################################################
# CHARLS 敏感性环境 · 排除 2 年内死亡 + 加权 Cox
#   ★ coxph -> svycoxph；fu_time/death -> time_years/event
#   ★ 删 MICE、删二次缩尾；12 指标继承主分析连续值
# 输出：CHARLS_exclude2y_weighted/
#       12 个 CHARLS_Cox_<NM>_AllCause_weighted.xlsx（结构同文档3）
#       1 个 CTI_Cox_Results_AllCause_weighted.xlsx（结构同文档1，取 Model3）
###############################################################################

options(survey.lonely.psu = "adjust", stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(dplyr); library(survey); library(survival)
})
library(writexl)

MANUAL_EXP <- NULL        # 填 A 段打印的绝对路径；留 NULL 则自动搜
COHORT_FILE  <- "CHARLS_exclude2y_cohort.rds"
MANIFEST_FILE <- "CHARLS_exclude2y_manifest.rds"

## ---- 0. 定位与校验 ---------------------------------------------------------
find_pkg <- function() {
  if (!is.null(MANUAL_EXP)) {
    p <- file.path(MANUAL_EXP, COHORT_FILE)
    return(if (file.exists(p)) normalizePath(p, mustWork = TRUE) else character(0))
  }
  roots <- unique(c(getwd(), file.path(getwd(), "CHARLS_exclude2y_export"),
                    dirname(getwd()), path.expand("~"),
                    file.path(path.expand("~"), "Desktop"),
                    file.path(path.expand("~"), "Downloads")))
  roots <- roots[dir.exists(roots)]
  h <- character(0)
  for (rr in roots)
    h <- c(h, list.files(rr, pattern = "^CHARLS_exclude2y_cohort\\.rds$",
                         recursive = TRUE, full.names = TRUE))
  if (!length(h)) return(character(0))
  unique(normalizePath(h, mustWork = TRUE))
}
hits <- find_pkg()
if (!length(hits)) stop("找不到导出包；请把 MANUAL_EXP 填成主分析打印的绝对路径。")
EXP <- dirname(hits[1])
SENS <- readRDS(file.path(EXP, COHORT_FILE))
man  <- readRDS(file.path(EXP, MANIFEST_FILE))
stopifnot(is.data.frame(SENS),
          nrow(SENS) == man$n_row_full, nrow(SENS) == 5453L,
          sum(SENS$event == 1) == 610L,
          abs(sum(SENS$time) - 47408.4) < 1,
          identical(man$weight_official, "bloodweight"))
cat("[读入] N=", nrow(SENS), " | 权重=", man$weight_official,
    " | 随访=", man$time_src, "/", man$event_src, "\n")

## ---- 1. 配置 ---------------------------------------------------------------
TIME_COL <- "time"; EVENT_COL <- "event"
WCOL <- "weight";   PSU <- "psu"; STRA <- "strata"
EXP12 <- man$exp12
## 只想复现文档1那 4 个时，取消下一行注释：
# EXP12 <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR")
COV2 <- man$cov2
COV3_CTI <- man$cov3_cti
COV3_CTI_BMI <- man$cov3_cti_bmi
USE_OLD_COV3 <- FALSE     # TRUE=沿用文档3（Model3含bmi，CTI_BMI特例去掉bmi）
# FALSE=12个模型统一用不含bmi的11项
if (!USE_OLD_COV3) COV3_CTI <- COV3_CTI_BMI

## ---- 2. 排除 2 年内死亡（★ 用新 time_years）-------------------------------
early <- SENS$event == 1 & SENS$time <= 2
d <- SENS[!early, , drop = FALSE]
cat(sprintf("[排除2年死亡] 5453 -> %d（剔除 %d 例 2 年内死亡）| 剩余死亡 %d\n",
            nrow(d), sum(early), sum(d$event == 1)))

## ---- 3. 完整病例域（★ 不插补、不二次缩尾）--------------------------------
need <- unique(c(TIME_COL, EVENT_COL, WCOL, PSU, STRA,
                 COV2, COV3_CTI, EXP12))
miss <- setdiff(need, names(d))
if (length(miss)) stop("导出表缺列：", paste(miss, collapse = ", "))
keep <- complete.cases(d[, need, drop = FALSE]) &
  is.finite(d[[WCOL]]) & d[[WCOL]] > 0 &
  is.finite(d[[TIME_COL]]) & d[[TIME_COL]] > 0
d <- d[keep, , drop = FALSE]
for (v in names(man$factor_levels))
  if (v %in% names(d)) d[[v]] <- factor(d[[v]], levels = man$factor_levels[[v]])
cat(sprintf("[完整病例] N=%d | 死亡=%d | 人年=%.1f | time %.2f-%.2f\n",
            nrow(d), sum(d$event == 1), sum(d$time), min(d$time), max(d$time)))

## ---- 4. 子样本内重算 _sd / _Q / _Q_num ------------------------------------
for (e in EXP12) {
  x <- as.numeric(d[[e]])
  mu <- mean(x); s <- sd(x)
  if (!is.finite(s) || s <= 0) stop(e, " 在该子样本内 SD 无效")
  d[[paste0(e, "_sd")]] <- (x - mu) / s
  q <- factor(paste0("Q", dplyr::ntile(x, 4)), levels = paste0("Q", 1:4))
  d[[paste0(e, "_Q")]] <- q
  d[[paste0(e, "_Q_num")]] <- as.numeric(q)
}

## ---- 5. survey design ------------------------------------------------------
des <- svydesign(id = as.formula(paste0("~", PSU)),
                 strata = as.formula(paste0("~", STRA)),
                 weights = as.formula(paste0("~", WCOL)),
                 data = d, nest = TRUE)
cat(sprintf("[design] 权重和=%.0f | PSU=%d | strata=%d\n",
            sum(weights(des, "sampling")),
            length(unique(d[[PSU]])), length(unique(d[[STRA]]))))

## ---- 6. design-based 提取（★ 不用 confint()）------------------------------
pick_se <- function(cf) {
  cn <- colnames(cf)
  for (p in c("robust", "se\\(coef\\)|^se$", "std\\.? ?error", "Std")) {
    h <- grep(p, cn, ignore.case = TRUE, value = TRUE)
    if (length(h)) return(h[1])
  }
  NA_character_
}
extr <- function(fit, row = 1) {
  bad <- c(HR = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_)
  if (is.null(fit)) return(bad)
  s <- tryCatch(summary(fit), error = function(e) NULL)
  if (is.null(s)) return(bad)
  cf <- tryCatch(as.data.frame(s$coefficients), error = function(e) NULL)
  if (is.null(cf) || nrow(cf) < row) return(bad)
  bc <- intersect(c("coef", "Estimate"), names(cf))[1]
  sc <- pick_se(cf)
  if (is.na(bc) || is.na(sc)) {
    ci <- tryCatch(as.data.frame(s$conf.int), error = function(e) NULL)
    if (!is.null(ci) && all(c("exp(coef)", "lower .95", "upper .95") %in% names(ci)))
      return(c(HR = as.numeric(ci[row, "exp(coef)"]),
               lo = as.numeric(ci[row, "lower .95"]),
               hi = as.numeric(ci[row, "upper .95"]), P = NA_real_))
    return(bad)
  }
  b <- as.numeric(cf[row, bc]); se <- as.numeric(cf[row, sc])
  pc <- intersect(c("p.value", "Pr(>|z|)", "Pr(>|t|)", "p"), names(cf))[1]
  p <- if (!is.na(pc)) as.numeric(cf[row, pc]) else 2 * pnorm(-abs(b / se))
  if (!all(is.finite(c(b, se))) || se <= 0) return(bad)
  c(HR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), P = p)
}
q_extr <- function(m, q) {
  bad <- c(HR = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_)
  if (is.null(m)) return(bad)
  cf <- tryCatch(as.data.frame(summary(m)$coefficients), error = function(e) NULL)
  if (is.null(cf)) return(bad)
  ridx <- grep(q, rownames(cf), fixed = TRUE)
  if (!length(ridx)) return(bad)
  extr(m, row = ridx[1])
}
fmt_p <- function(p) if (!is.finite(p)) "-" else if (p < 0.001) "<0.001" else sprintf("%.3f", p)
fmt_hr <- function(r) {
  if (!all(is.finite(r[c("HR", "lo", "hi")]))) return("-")
  sprintf("%.3f (%.3f-%.3f), %s", r["HR"], r["lo"], r["hi"], fmt_p(r["P"]))
}
fit <- function(f) tryCatch(suppressWarnings(svycoxph(f, design = des)),
                            error = function(e) NULL)
lhs <- paste0("Surv(", TIME_COL, ",", EVENT_COL, ")")

## ---- 7. 主循环 -------------------------------------------------------------
OUT <- file.path(getwd(), "CHARLS_exclude2y_weighted")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
all_rows <- list()

for (e in EXP12) {
  cov3 <- if (USE_OLD_COV3 && e == "CTI_BMI") COV3_CTI_BMI else COV3_CTI
  sdv <- paste0(e, "_sd"); qv <- paste0(e, "_Q"); nv <- paste0(e, "_Q_num")

  f_sd <- list(
    Model1 = as.formula(paste(lhs, "~", sdv)),
    Model2 = as.formula(paste(lhs, "~", paste(c(sdv, COV2), collapse = " + "))),
    Model3 = as.formula(paste(lhs, "~", paste(c(sdv, cov3), collapse = " + "))))
  m_sd <- lapply(f_sd, fit); r_sd <- lapply(m_sd, extr)

  f_q <- list(
    Model1 = as.formula(paste(lhs, "~ factor(", qv, ")")),
    Model2 = as.formula(paste(lhs, "~ factor(", qv, ") +", paste(COV2, collapse = " + "))),
    Model3 = as.formula(paste(lhs, "~ factor(", qv, ") +", paste(cov3, collapse = " + "))))
  m_q <- lapply(f_q, fit)

  f_t <- list(
    Model1 = as.formula(paste(lhs, "~", nv)),
    Model2 = as.formula(paste(lhs, "~", paste(c(nv, COV2), collapse = " + "))),
    Model3 = as.formula(paste(lhs, "~", paste(c(nv, cov3), collapse = " + "))))
  m_t <- lapply(f_t, fit); r_t <- lapply(m_t, extr)

  ## 7a 每指标 xlsx：结构同文档3（Model1/2/3 三列）
  tbl <- data.frame(
    Variable = c(paste(e, "(per 1-SD)"), "Q1", "Q2", "Q3", "Q4", "P for trend"),
    Model1 = c(fmt_hr(r_sd$Model1), "1.00 (Reference)",
               fmt_hr(q_extr(m_q$Model1, "Q2")), fmt_hr(q_extr(m_q$Model1, "Q3")),
               fmt_hr(q_extr(m_q$Model1, "Q4")), fmt_p(r_t$Model1["P"])),
    Model2 = c(fmt_hr(r_sd$Model2), "1.00 (Reference)",
               fmt_hr(q_extr(m_q$Model2, "Q2")), fmt_hr(q_extr(m_q$Model2, "Q3")),
               fmt_hr(q_extr(m_q$Model2, "Q4")), fmt_p(r_t$Model2["P"])),
    Model3 = c(fmt_hr(r_sd$Model3), "1.00 (Reference)",
               fmt_hr(q_extr(m_q$Model3, "Q2")), fmt_hr(q_extr(m_q$Model3, "Q3")),
               fmt_hr(q_extr(m_q$Model3, "Q4")), fmt_p(r_t$Model3["P"])),
    stringsAsFactors = FALSE)
  write_xlsx(tbl, file.path(OUT, paste0("CHARLS_Cox_", e, "_AllCause_weighted.xlsx")))

  ## 7b 汇总表：结构同文档1（取 Model3）
  add <- function(Variable, Term, HR, lo, hi, P, Ptrend = "—")
    data.frame(Metric = e, Variable = Variable, Term = Term,
               HR = as.character(HR), CI_low = as.character(lo),
               CI_high = as.character(hi), P_value = as.character(P),
               P_trend = as.character(Ptrend), stringsAsFactors = FALSE)
  rr <- r_sd$Model3
  rows <- list(
    add(paste(e, "(per SD)"), "Continuous",
        round(rr["HR"], 3), round(rr["lo"], 3), round(rr["hi"], 3), fmt_p(rr["P"])),
    add("Q1 (Reference)", "", "1", "—", "—", ""),
    add("Q2", "", "—", "—", "—", ""),
    add("Q3", "", "—", "—", "—", ""),
    add("Q4", "", "—", "—", "—", ""),
    add("P for trend", "", "—", "—", "—", "", fmt_p(r_t$Model3["P"]))
  )
  for (k in 2:4) {
    z <- q_extr(m_q$Model3, paste0("Q", k))
    rows[[k + 1]] <- add(paste0("Q", k), "",
                         round(z["HR"], 3), round(z["lo"], 3),
                         round(z["hi"], 3), fmt_p(z["P"]))
  }
  all_rows[[length(all_rows) + 1]] <- do.call(rbind, rows)
}

summary_df <- do.call(rbind, all_rows)
write_xlsx(summary_df, file.path(OUT, "CTI_Cox_Results_AllCause_weighted.xlsx"))
write.csv(summary_df, file.path(OUT, "CTI_Cox_Results_AllCause_weighted.csv"),
          row.names = FALSE)

## ---- 8. 审计 ---------------------------------------------------------------
audit <- data.frame(
  Item = c("Source N", "Source deaths", "Source person-years",
           "Excluded deaths within 2 years", "Analytic N", "Analytic deaths",
           "Analytic person-years", "Weight", "Follow-up",
           "Imputation", "Winsorization", "Variance", "Trend P"),
  Value = c("5453", "610", "47408.4", as.character(sum(early)),
            as.character(nrow(d)), as.character(sum(d$event == 1)),
            sprintf("%.1f", sum(d$time)),
            "bloodweight (2011 CHARLS Blood Data)",
            "time_years / event (rebuilt wave-specific interviews)",
            "none; complete cases only", "none; primary 1/99 winsorization inherited",
            "design-based robust SE; Wald P", "Q_num (1-4) as continuous term"),
  stringsAsFactors = FALSE)
write.csv(audit, file.path(OUT, "audit_charls_exclude2y.csv"),
          row.names = FALSE)
print(audit, row.names = FALSE)
cat("\n[完成] 输出目录：", normalizePath(OUT), "\n")
cat("文件数：", length(list.files(OUT)), "\n")
