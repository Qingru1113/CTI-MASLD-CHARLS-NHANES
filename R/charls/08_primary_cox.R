# ============================================================================
# 08_primary_cox.R
# Role:    Primary analysis
# Content: lock_time(), single complete-case domain 5295/589, survey-weighted Cox
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


## =====================================================================
## 0 · 配置
## =====================================================================
CSV_PATH             <- "charls_merged_weighted.csv"
SECTION_OUT <- file.path(OUT_DIR, "Cox_weighted")
W_COL                <- "W_bio_weight2"
PSU_COL              <- "COMM7"
STRATA_COL           <- "STRATA"
RUN_PH_INTERACTION   <- FALSE   # 默认关；打开也仅 exploratory，绝不用于推断

if (!dir.exists(SECTION_OUT)) dir.create(SECTION_OUT, recursive = TRUE, showWarnings = FALSE)
SE_SRC_USED <- character(0)     # 记录 extr_svy 实际取的 SE 列，供核验

## =====================================================================
## 1 · 强制重读 + 类型恢复
## =====================================================================
charls <- read.csv(CSV_PATH, colClasses = "character",
                   na.strings = c("NA", ""), check.names = FALSE,
                   stringsAsFactors = FALSE)

id_keep <- intersect(c("ID12", "COMM7", "id", "ID", "householdID", "communityID",
                       "H_ID12", "W_ID12", "S5_ID12"), names(charls))
cnv <- setdiff(names(charls), id_keep)
charls[cnv] <- lapply(charls[cnv], function(z)
  type.convert(z, as.is = TRUE, na.strings = c("NA", "")))
for (v in id_keep) charls[[v]] <- as.character(charls[[v]])

charls[[W_COL]]   <- as.numeric(charls[[W_COL]])
charls[[PSU_COL]] <- as.character(charls[[PSU_COL]])
if (!is.numeric(charls[[STRATA_COL]]))
  charls[[STRATA_COL]] <- as.integer(factor(charls[[STRATA_COL]]))
stopifnot(sum(is.na(charls[[W_COL]])) == 0)

## =====================================================================
## 2 · 别名对齐（显式传 df，不用 <<-）
## =====================================================================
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
    s <- pick(df, cands, target)
    df[[target]] <- df[[s]]
    cat(sprintf("别名 %-18s <- %s\n", target, s))
  }
  df
}

## ★ 时间与结局强制锁定重建后的列，不走别名优先
##   fu_time / surv_time / survival_time_months 都是旧别名（后者 =119 名义值），
##   若 CSV 里残留会覆盖 time_years。这里显式点名，杜绝「年/月」串用。
stopifnot(all(c("time_years", "time_months", "event") %in% names(charls)))
charls$surv_time <- as.numeric(charls[["time_years"]])    # 单位：年（逐人实际访谈日期）
charls$death     <- as.integer(charls[["event"]])
if (sum(charls$death == 1, na.rm = TRUE) != 610L)
  warning("随访重建层死亡数不是 610，请核对 charls_merged_weighted.csv 是否为最新版本")
cat(sprintf("[口径自检] surv_time <- time_years，范围 %.2f–%.2f 年 (%.0f–%.0f 月)\n",
            min(charls$time_years, na.rm = TRUE), max(charls$time_years, na.rm = TRUE),
            min(charls$time_months, na.rm = TRUE), max(charls$time_months, na.rm = TRUE)))

charls <- set_alias(charls, "gender_f",         c("gender_f", "gender"))
charls <- set_alias(charls, "residence",        c("resid_rural", "residence"))
charls <- set_alias(charls, "edu_bin",          c("edu_bin", "edu_cat2", "education_level"))
charls <- set_alias(charls, "smoke_yn",         c("smoke_yn", "smoke_status", "smoking_status"))
charls <- set_alias(charls, "drink_yn",         c("drink_yn", "alcohol_consumption", "drink_status"))
charls <- set_alias(charls, "hyperten",         c("hyperten", "hypertension"))
charls <- set_alias(charls, "diabetes",         c("diabetes"))
charls <- set_alias(charls, "dyslipid",         c("dyslipid", "dyslipidemia"))
charls <- set_alias(charls, "creatinine",       c("creatinine", "Creatinine"))
charls <- set_alias(charls, "total_consumption",c("total_consumption", "总体家庭消费"))
charls <- set_alias(charls, "age",              c("age"))

charls$surv_time <- as.numeric(charls$surv_time)   # 单位：年
charls$death     <- as.integer(charls$death)
cat(sprintf("N=%d | 死亡=%d | 删失=%d | 随访中位=%.1f 月\n",
            nrow(charls), sum(charls$death == 1), sum(charls$death == 0),
            median(charls$surv_time, na.rm = TRUE) * 12))

## =====================================================================
## 3 · 安全类型转换（绝不 as.numeric(as.character(factor))）
## =====================================================================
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
full_cti <- c(base, "edu_bin", "total_consumption", "smoke_yn", "drink_yn",
              "hyperten", "diabetes", "dyslipid", "creatinine")

## 闸门：任何协变量非缺失 < 100 就停
chk <- data.frame(variable = full_cti,
                  nonmissing = sapply(full_cti, function(v) sum(!is.na(charls[[v]]))))
print(chk, row.names = FALSE)
if (any(chk$nonmissing < 100))
  stop("以下协变量非缺失过少: ",
       paste(chk$variable[chk$nonmissing < 100], collapse = ", "))

dat <- charls   # 全样本 5453 / 610；统一域在第 8 节由 subset(design) 生成

## =====================================================================
## 4 · 12 个暴露的 sd / q / trend 一律重算（覆盖任何旧列）
##     winsorize(1%,99%) → 标准化 → ntile 四分位
## =====================================================================
winsorize <- function(x, probs = c(.01, .99)) {
  q <- quantile(x, probs, na.rm = TRUE, names = FALSE)
  pmin(pmax(x, q[1]), q[2])
}

raw_spec <- list(
  CTI     = c("cti", "CTI"),
  CTI_BMI = c("cti_bmi", "CTI_BMI"),
  CTI_WC  = c("cti_wc", "CTI_WC"),
  CTI_WHtR= c("cti_whtr", "CTI_WHtR", "CTI_WHtR_sd"),
  CTI_ABSI= c("cti_absi", "CTI_ABSI"),
  CTI_RFM = c("cti_rfm", "CTI_RFM"),
  CTI_BRI = c("cti_bri", "CTI_BRI"),
  CTI_LAP = c("cti_lap", "CTI_LAP"),
  CTI_VAI = c("cti_vai", "CTI_VAI", "vai", "VAI"),
  CTI_BFP = c("cti_bfp", "CTI_BFP"),
  CTI_CVAI= c("cti_cvai", "CTI_CVAI"),
  CTI_WWI = c("cti_wwi", "CTI_WWI")
)
sd_names <- c("cti_sd", "cti_bmi_sd", "cti_wc_sd", "cti_whtr_sd",
              "cti_absi_sd", "cti_rfm_sd", "cti_bri_sd", "cti_lap_sd",
              "cti_vai_sd", "cti_bfp_sd", "cti_cvai_sd", "cti_wwi_sd")
q_names <- sub("_sd$", "_q", sd_names)

for (i in seq_along(raw_spec)) {
  if (!sd_names[i] %in% names(dat)) {
    rc <- pick(dat, raw_spec[[i]], names(raw_spec)[i])
    x  <- suppressWarnings(as.numeric(as.character(dat[[rc]])))
    xw <- winsorize(x)
    dat[[sd_names[i]]] <- (xw - mean(xw, na.rm = TRUE)) / sd(xw, na.rm = TRUE)
    cat(sprintf("重算 %-14s <- %s\n", sd_names[i], rc))
  }
  dat[[sd_names[i]]] <- as.numeric(dat[[sd_names[i]]])
  
  qq <- rep(NA_integer_, nrow(dat))
  k  <- is.finite(dat[[sd_names[i]]])
  qq[k] <- dplyr::ntile(dat[[sd_names[i]]][k], 4)
  dat[[q_names[i]]] <- factor(ifelse(is.na(qq), NA_character_, paste0("Q", qq)),
                              levels = paste0("Q", 1:4))
  dat[[paste0("trend_", names(raw_spec)[i])]] <- as.numeric(dat[[q_names[i]]])
}
cat("四分位列已统一重算：",
    paste(sprintf("%s=%d", q_names, sapply(q_names, function(v) sum(!is.na(dat[[v]])))),
          collapse = " "), "\n")

## =====================================================================
## 5 · 用 dat 重建 survey design（全样本层）
## =====================================================================
.junk <- utils::capture.output(
  des_dat <- svydesign(id = as.formula(paste0("~", PSU_COL)),
                       strata = as.formula(paste0("~", STRATA_COL)),
                       weights = as.formula(paste0("~", W_COL)),
                       data = dat, nest = TRUE))
gg <- unique(dat[, c(PSU_COL, STRATA_COL)])
cat(sprintf("des_dat: N=%d | PSU=%d | strata=%d | 单PSU层=%d\n",
            nrow(dat), length(unique(dat[[PSU_COL]])),
            length(unique(dat[[STRATA_COL]])), sum(table(gg[[STRATA_COL]]) == 1)))

## =====================================================================
## 6 · 工具函数
## =====================================================================
fmt <- function(hr, lo, hi, p) {
  if (!all(is.finite(c(hr, lo, hi, p)))) return("")
  paste(sprintf("%.3f (%.3f-%.3f)", hr, lo, hi),
        if (p < .001) "<0.001" else sprintf("%.3f", p), sep = ", ")
}
fmt_p <- function(p) if (!is.finite(p)) "" else if (p < .001) "<0.001" else sprintf("%.3f", p)

wald_p <- function(fit, trm) {
  if (is.null(fit)) return(NA_real_)
  r <- tryCatch(as.numeric(regTermTest(fit, trm, method = "Wald")$p)[1],
                error = function(e) NA_real_)
  if (!is.finite(r)) {
    cf <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
    if (!is.null(cf) && trm %in% rownames(cf)) {
      pc <- grep("Pr\\(|p\\.value|^p$", colnames(cf), ignore.case = TRUE, value = TRUE)
      if (length(pc)) r <- suppressWarnings(as.numeric(cf[trm, pc[1]]))
    }
  }
  r
}

## A2 · robust SE 不再静默回退到 model-based SE
##      表注写死 "model-based SEs were not used"，这里必须能自证
extr_svy <- function(fit, trm) {
  if (is.null(fit)) return(rep(NA_real_, 4))
  cf <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
  if (is.null(cf) || !trm %in% rownames(cf)) return(rep(NA_real_, 4))
  
  b  <- as.numeric(cf[trm, "coef"])
  cn <- colnames(cf)
  
  rc <- grep("robust", cn, ignore.case = TRUE, value = TRUE)
  if (length(rc)) {
    se  <- as.numeric(cf[trm, rc[1]])
    src <- rc[1]
  } else {
    alt <- grep("^(se|std)", cn, ignore.case = TRUE, value = TRUE)
    if (!length(alt))
      stop("找不到 SE 列，colnames = ", paste(cn, collapse = " | "))
    se  <- as.numeric(cf[trm, alt[1]])
    src <- paste0("FALLBACK:", alt[1])
    warning("robust SE 未命中，改用 ", alt[1], "；请检查表注口径。term = ", trm)
  }
  SE_SRC_USED <<- unique(c(SE_SRC_USED, src))
  
  pc <- grep("Pr\\(|p\\.value|^p$", cn, ignore.case = TRUE, value = TRUE)
  p  <- if (length(pc)) suppressWarnings(as.numeric(cf[trm, pc[1]])) else NA_real_
  
  if (!all(is.finite(c(b, se))) || se <= 0) return(rep(NA_real_, 4))
  c(exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), p)
}

## =====================================================================
## 7 · 建模设置
## =====================================================================
exposures <- list(
  CTI     = list(sd = "cti_sd",      q = "cti_q",      nm = "CTI"),
  CTI_BMI = list(sd = "cti_bmi_sd",  q = "cti_bmi_q",  nm = "CTI_BMI"),
  CTI_WC  = list(sd = "cti_wc_sd",   q = "cti_wc_q",   nm = "CTI_WC"),
  CTI_WHtR= list(sd = "cti_whtr_sd", q = "cti_whtr_q", nm = "CTI_WHtR"),
  CTI_ABSI= list(sd = "cti_absi_sd", q = "cti_absi_q", nm = "CTI_ABSI"),
  CTI_RFM = list(sd = "cti_rfm_sd",  q = "cti_rfm_q",  nm = "CTI_RFM"),
  CTI_BRI = list(sd = "cti_bri_sd",  q = "cti_bri_q",  nm = "CTI_BRI"),
  CTI_LAP = list(sd = "cti_lap_sd",  q = "cti_lap_q",  nm = "CTI_LAP"),
  CTI_VAI = list(sd = "cti_vai_sd",  q = "cti_vai_q",  nm = "CTI_VAI"),
  CTI_BFP = list(sd = "cti_bfp_sd",  q = "cti_bfp_q",  nm = "CTI_BFP"),
  CTI_CVAI= list(sd = "cti_cvai_sd", q = "cti_cvai_q", nm = "CTI_CVAI"),
  CTI_WWI = list(sd = "cti_wwi_sd",  q = "cti_wwi_q",  nm = "CTI_WWI")
)

## =====================================================================
## 8 · B0 · 建单一完整病例域（含 q / trend 列，显式断言域内零 NA）
## =====================================================================
v  <- des_dat$variables
sd_cols <- unlist(lapply(exposures, `[[`, "sd"))
q_cols  <- unlist(lapply(exposures, `[[`, "q"))
tr_cols <- paste0("trend_", names(exposures))
need_all <- intersect(unique(c("surv_time", "death", full_cti,
                               sd_cols, q_cols, tr_cols)), names(v))

keep_all <- is.finite(v$surv_time) & v$surv_time > 0 & !is.na(v$death)
for (z in need_all) keep_all <- keep_all & !is.na(v[[z]])
.junk <- utils::capture.output(des_all <- subset(des_dat, keep_all))
d <- des_all$variables
stopifnot(all(sapply(need_all, function(z) !any(is.na(d[[z]])))))  # 有 NA 就停

w_raw <- if (W_COL %in% names(d)) d[[W_COL]] else rep(1, nrow(d))
cat(sprintf("统一域: N=%d | 死亡=%d | 删失=%d | PSU=%d | strata=%d\n",
            nrow(d), sum(d$death == 1), sum(d$death == 0),
            length(unique(d[[PSU_COL]])), length(unique(d[[STRATA_COL]]))))
cat(sprintf("人年(未加权)=%.1f | 平均随访=%.2f 年 (%.1f 月)\n",
            sum(d$surv_time), mean(d$surv_time), 12 * mean(d$surv_time)))
cat(sprintf("[勿写入稿件] 未归一化加权人年=%.3g，平均权重=%.0f\n",
            sum(w_raw * d$surv_time), mean(w_raw)))

## =====================================================================
## 9 · B1 · fit_svy：不再逐模型 subset，全部模型共用 des_all
## =====================================================================
fit_svy <- function(rhs) {
  f <- as.formula(paste("Surv(surv_time, death) ~", rhs))
  need <- intersect(all.vars(f), names(d))
  bad <- need[sapply(need, function(z) any(is.na(d[[z]])))]
  if (length(bad)) stop("统一域内仍有 NA: ", paste(bad, collapse = ", "))
  tryCatch(suppressWarnings(svycoxph(f, design = des_all)),
           error = function(e) {
             cat("  !! 拟合失败:", conditionMessage(e), "\n"); NULL
           })
}

## =====================================================================
## 10 · 主循环（12 张 CSV；代码与 v2 第 7 节一致，仅 fit_svy 换 B 版）
## =====================================================================
for (nm in names(exposures)) {
  sdv <- exposures[[nm]]$sd
  qv  <- exposures[[nm]]$q
  tn  <- paste0("trend_", nm)
  
  f <- list(
    s1 = sdv, s2 = paste(sdv, "+", paste(base, collapse = " + ")),
    s3 = paste(sdv, "+", paste(full_cti, collapse = " + ")),
    q1 = qv,  q2 = paste(qv, "+", paste(base, collapse = " + ")),
    q3 = paste(qv, "+", paste(full_cti, collapse = " + ")))
  fit <- lapply(f, fit_svy)
  if (is.null(fit$s3) || is.null(fit$q3))
    cat("  !! ", nm, ": Model3 失败，请检查上面的闸门表\n", sep = "")
  
  s1 <- extr_svy(fit$s1, sdv); s2 <- extr_svy(fit$s2, sdv); s3 <- extr_svy(fit$s3, sdv)
  ql   <- levels(d[[qv]]); qcmp <- ql[ql != ql[1]]
  t2 <- if (length(qcmp) >= 1) paste0(qv, qcmp[1]) else NA
  t3 <- if (length(qcmp) >= 2) paste0(qv, qcmp[2]) else NA
  t4 <- if (length(qcmp) >= 3) paste0(qv, qcmp[3]) else NA
  gq <- function(x, trm) if (is.na(trm)) rep(NA_real_, 4) else extr_svy(x, trm)
  
  tp1 <- wald_p(fit_svy(tn), tn)
  tp2 <- wald_p(fit_svy(paste(tn, "+", paste(base, collapse = " + "))), tn)
  tp3 <- wald_p(fit_svy(paste(tn, "+", paste(full_cti, collapse = " + "))), tn)
  
  tbl <- data.frame(
    Variable = c(paste(nm, "(per 1-SD)"), "Q1", qcmp, "P for trend"),
    Model1 = c(fmt(s1[1], s1[2], s1[3], s1[4]), "1.00 (Reference)",
               fmt(gq(fit$q1, t2)[1], gq(fit$q1, t2)[2], gq(fit$q1, t2)[3], gq(fit$q1, t2)[4]),
               fmt(gq(fit$q1, t3)[1], gq(fit$q1, t3)[2], gq(fit$q1, t3)[3], gq(fit$q1, t3)[4]),
               fmt(gq(fit$q1, t4)[1], gq(fit$q1, t4)[2], gq(fit$q1, t4)[3], gq(fit$q1, t4)[4]),
               fmt_p(tp1)),
    Model2 = c(fmt(s2[1], s2[2], s2[3], s2[4]), "1.00 (Reference)",
               fmt(gq(fit$q2, t2)[1], gq(fit$q2, t2)[2], gq(fit$q2, t2)[3], gq(fit$q2, t2)[4]),
               fmt(gq(fit$q2, t3)[1], gq(fit$q2, t3)[2], gq(fit$q2, t3)[3], gq(fit$q2, t3)[4]),
               fmt(gq(fit$q2, t4)[1], gq(fit$q2, t4)[2], gq(fit$q2, t4)[3], gq(fit$q2, t4)[4]),
               fmt_p(tp2)),
    Model3 = c(fmt(s3[1], s3[2], s3[3], s3[4]), "1.00 (Reference)",
               fmt(gq(fit$q3, t2)[1], gq(fit$q3, t2)[2], gq(fit$q3, t2)[3], gq(fit$q3, t2)[4]),
               fmt(gq(fit$q3, t3)[1], gq(fit$q3, t3)[2], gq(fit$q3, t3)[3], gq(fit$q3, t3)[4]),
               fmt(gq(fit$q3, t4)[1], gq(fit$q3, t4)[2], gq(fit$q3, t4)[3], gq(fit$q3, t4)[4]),
               fmt_p(tp3)),
    stringsAsFactors = FALSE)
  
  fn <- file.path(SECTION_OUT, paste0("2CHARLS_Cox_", nm, "_AllCause_Weighted.csv"))
  write.csv(tbl, fn, row.names = FALSE)
  cat(sprintf("%-9s trend M1/M2/M3 = %s / %s / %s | %s\n",
              nm, fmt_p(tp1), fmt_p(tp2), fmt_p(tp3), fn))
}

## =====================================================================
## 11 · PH：文字final + 12 张「暴露本身」的 Schoenfeld 图 + 图注
##      关键：plot(ph, var = sdv)，且数据源换成统一域 d
## =====================================================================
qm <- quantile(12 * d$surv_time, c(0, .25, .5, .75, 1), na.rm = TRUE)  # 月

ph_file <- file.path(SECTION_OUT, "2CHARLS_PH_assumption_weighted.txt")
sink(ph_file)
cat("===========================================================\n")
cat("CHARLS proportional hazards: assessment and limitations\n")
cat("===========================================================\n\n")

cat("Follow-up was reconstructed from actual interview year/month. The resulting\n")
cat(sprintf("time scale is highly discrete (min %.0f, Q1 %.0f, median %.0f, Q3 %.0f, max %.0f\n",
            qm[1], qm[2], qm[3], qm[4], qm[5]))
cat("months); most survivors were last contacted within a narrow Wave-5 fieldwork\n")
cat("window. Under this scale an exposure x log(time) interaction degenerates into\n")
cat("a contrast between early events and administrative censoring, so its P value\n")
cat("is not interpretable as a proportional-hazards test. Formal time-interaction\n")
cat("tests are therefore NOT used for inference, and ordinary cox.zph P values were\n")
cat("not relied upon. Proportional hazards were examined graphically with Schoenfeld\n")
cat("residual plots as a diagnostic only (Supplementary figure (see docs/METHODS_MAP.md)). Accordingly, no\n")
cat("formal conclusion regarding the proportional-hazards assumption is claimed.\n\n")

cat("All survey-weighted inference -- HRs, 95% CIs, P values and P for trend -- is\n")
cat("design-based (svycoxph, robust SE, regTermTest Wald), independent of this\n")
cat("diagnostic, and is reported as follow-up-averaged hazard ratios.\n\n")

if (isTRUE(RUN_PH_INTERACTION)) {
  cat("[EXPLORATORY ONLY, NOT FOR INFERENCE] interaction Wald P values follow.\n")
  ## surv_time 单位为「年」，txt 描述用「月」：log(12t) = log12 + log t，
  ## 中心化后完全等价，交互项不变。
  dp     <- d
  logt   <- log(pmax(dp$surv_time, .01))
  logt_c <- logt - mean(logt, na.rm = TRUE)
  for (nm in names(exposures)) {
    phv <- paste0("ph_", nm)
    dp[[phv]] <- dp[[exposures[[nm]]$sd]] * logt_c
  }
  .junk <- utils::capture.output(
    des2 <- svydesign(id = as.formula(paste0("~", PSU_COL)),
                      strata = as.formula(paste0("~", STRATA_COL)),
                      weights = as.formula(paste0("~", W_COL)),
                      data = dp, nest = TRUE))
  for (nm in names(exposures)) {
    phv <- paste0("ph_", nm)
    fit2 <- tryCatch(
      suppressWarnings(svycoxph(
        as.formula(paste("Surv(surv_time, death) ~",
                         exposures[[nm]]$sd, "+", phv)), design = des2)),
      error = function(e) NULL)
    cat(sprintf("  %-9s %s\n", nm, fmt_p(wald_p(fit2, phv))))
  }
} else {
  cat("RUN_PH_INTERACTION = FALSE: no interaction P values are reported.\n")
}
cat("\n========== End ==========\n")
sink()

## ---- 清掉旧图（含 2CHARLS_PH_residuals_CTI_WC 与 A 版 12 张）----
old <- c(file.path(SECTION_OUT, "2CHARLS_PH_residuals_CTI_WC_diagnostic_only.png"),
         list.files(SECTION_OUT, "^PH_.*_Model3_diagnostic_only\\.png$", full.names = TRUE))
old <- old[file.exists(old)]
if (length(old)) file.remove(old)

## ---- 12 张图：每张只画该暴露的 Schoenfeld 残差 ----
for (nm in names(exposures)) {
  sdv <- exposures[[nm]]$sd
  f   <- as.formula(paste("Surv(surv_time, death) ~", sdv, "+",
                          paste(full_cti, collapse = " + ")))
  fit <- tryCatch(coxph(f, data = d), error = function(e) NULL)
  if (is.null(fit)) { cat("跳过 ", nm, ": coxph 失败\n"); next }
  ph  <- tryCatch(cox.zph(fit), error = function(e) NULL)
  if (is.null(ph))  { cat("跳过 ", nm, ": cox.zph 失败\n"); next }
  
  fn <- file.path(SECTION_OUT, paste0("PH_", nm, "_Model3_diagnostic_only.png"))
  png(fn, width = 1000, height = 750)
  ok <- tryCatch({
    plot(ph, var = sdv, resid = FALSE, se = TRUE,
         main = paste(nm, "- Schoenfeld residuals (diagnostic only; ordinary coxph)"),
         xlab = "Time (years since baseline interview)")
    TRUE
  }, error = function(e) {
    cat("  !! ", nm, " 绘图失败: ", conditionMessage(e), "\n", sep = ""); FALSE
  })
  dev.off()
  if (ok) cat("OK  ", nm, " -> ", basename(fn), "\n", sep = "")
}

## ---- 补充图注 ----
fig_note <- c(
  "Supplementary figure (see docs/METHODS_MAP.md). Schoenfeld residual plots for the 12 CTI-related",
  "indices (Model 3; ordinary unweighted coxph fits; diagnostic only). Each panel",
  "shows the smoothed time-varying coefficient for the index itself with pointwise",
  "95% bands. The clustered x-axis ticks reflect the discrete wave-specific",
  "interview dates (years since the 2011 baseline). Follow-up was reconstructed from",
  "actual interview year/month and is highly concentrated at a small number of",
  "wave-specific months; log(follow-up time) therefore had very limited variation.",
  "Formal exposure x log(time) interaction tests were not interpretable and were not",
  "used for inference; ordinary cox.zph P values were not relied upon. No formal",
  "conclusion regarding the proportional-hazards assumption is claimed. All",
  "survey-weighted estimates are design-based and are reported as follow-up-averaged",
  "hazard ratios. Plots are not used for inference.")
writeLines(fig_note, file.path(SECTION_OUT, "PH_figure_legend.txt"))

## =====================================================================
## 12 · 敏感性：missing-indicator 保留全部 5453 / 610 死亡
##      ★ 这不是插补；仅把三个共病列的 NA 设为独立类别
##      用途：证明排除 21 例死亡未改变结论。补充表，不替代主分析
## =====================================================================
cov_miss <- c("hyperten", "diabetes", "dyslipid")
ds <- des_dat$variables
for (z in cov_miss) {
  x <- as.character(ds[[z]])
  x[is.na(x)] <- "Missing"
  ds[[z]] <- factor(x)
}
.junk <- utils::capture.output(
  des_sens <- svydesign(id = as.formula(paste0("~", PSU_COL)),
                        strata = as.formula(paste0("~", STRATA_COL)),
                        weights = as.formula(paste0("~", W_COL)),
                        data = ds, nest = TRUE))
cat(sprintf("敏感性设计: N=%d | 死亡=%d\n",
            nrow(ds), sum(ds$death == 1, na.rm = TRUE)))

sens <- data.frame()
for (nm in names(exposures)) {
  sdv <- exposures[[nm]]$sd
  rhs <- paste(sdv, "+", paste(full_cti, collapse = " + "))
  s_b <- extr_svy(fit_svy(rhs), sdv)                    # B 主分析 5295 / 589
  f_s <- as.formula(paste("Surv(surv_time, death) ~", rhs))
  fit_s <- tryCatch(suppressWarnings(svycoxph(f_s, design = des_sens)),
                    error = function(e) NULL)           # 敏感性 5453 / 610
  s_s <- extr_svy(fit_s, sdv)
  sens <- rbind(sens, data.frame(
    index          = nm,
    B_5295_589     = fmt(s_b[1], s_b[2], s_b[3], s_b[4]),
    Sens_5453_610  = fmt(s_s[1], s_s[2], s_s[3], s_s[4])))
}
write.csv(sens, file.path(SECTION_OUT, "Sensitivity_missing_indicator_610deaths.csv"),
          row.names = FALSE)
print(sens, row.names = FALSE)

## =====================================================================
## 13 · 表注（数字按统一域动态生成；用户确认未做插补）
## =====================================================================
N_B  <- nrow(d)
D_B  <- sum(d$death == 1)
PY_B <- sum(d$surv_time)

note <- c(
  "Cox models (CHARLS, survey-weighted):",
  "",
  "All Cox models were fitted with survey::svycoxph on a design declared as",
  "id = communityID (410 PSUs), strata = province x urban/rural (52 strata; 2 single-PSU",
  "strata with options(survey.lonely.psu = \"adjust\")), weights = 2011 baseline blood-sample",
  "weight bio_weight2.",
  sprintf("A single common complete-case domain (N = %d; %d deaths; %.1f person-years)",
          N_B, D_B, PY_B),
  "was applied to all models by subset() on the survey design object, so that",
  "out-of-domain PSUs were retained for variance estimation. The same participants,",
  "outcome definition, follow-up time scale and covariate set were used for every model",
  "and for all incremental-value comparisons. Hazard ratios and 95% CIs were computed",
  "as exp(beta +/- 1.96 * robust SE) and P values from the design-based Wald (z) test;",
  "model-based SEs were not used. P for trend was obtained from a design-based Wald",
  "test (regTermTest) on the ordinal quartile score. Proportional hazards were examined",
  "graphically with Schoenfeld residual plots as a diagnostic only. Because follow-up",
  "was reconstructed from discrete interview dates and most survivors were last contacted",
  "within a narrow Wave-5 fieldwork window, log(follow-up time) had very limited",
  "variation; formal exposure x log(time) interaction tests were not interpretable and",
  "were not used for inference, ordinary cox.zph P values were not relied upon, and no",
  "formal conclusion regarding the proportional-hazards assumption is claimed.",
  "Weighted estimates are reported as follow-up-averaged hazard ratios. No imputed",
  "values were used in the primary analyses.")
writeLines(note, file.path(SECTION_OUT, "Cox_weighted_footnote.txt"))

## =====================================================================
## 14 · 核验
## =====================================================================
cat("\n--- 核验 ---\n")
cat("SE 列:", paste(SE_SRC_USED, collapse = " | "), "\n")
if (any(grepl("FALLBACK", SE_SRC_USED)))
  warning("出现 FALLBACK：robust SE 未命中，表注口径必须改或重算，勿交稿")
cat("Cox CSV 数(应=12):",
    length(list.files(SECTION_OUT, "^2CHARLS_Cox_.*_AllCause_Weighted\\.csv$")), "\n")
cat("PH 图数(应=12):",
    length(list.files(SECTION_OUT, "^PH_.*_Model3_diagnostic_only\\.png$")), "\n")
cat(sprintf("统一域: N=%d | 死亡=%d | 删失=%d | 人年=%.1f\n",
            N_B, D_B, sum(d$death == 0), PY_B))
cat("敏感性表:", file.exists(file.path(SECTION_OUT, "Sensitivity_missing_indicator_610deaths.csv")), "\n")
cat("PH txt 预览:\n")
cat(paste(head(readLines(ph_file), 12), collapse = "\n"), "\n")
cat("\nOK 全部产物在", normalizePath(SECTION_OUT), "\n")
## ===== 下游 svy* 脚本入口：时间轴锁定（不写盘 / 不重跑 / 只覆盖内存别名）=====
lock_time <- function(df, label = "downstream") {
  need <- c("time_years", "time_months", "event")
  miss <- setdiff(need, names(df))
  if (length(miss))
    stop(label, ": 缺少重建列 ", paste(miss, collapse = ", "))
  
  ## legacy nominal列若仍在，只提示，不改文件、不采用
  if ("fu_time" %in% names(df)) {
    a <- suppressWarnings(as.numeric(df$fu_time))
    b <- suppressWarnings(as.numeric(df$time_years))
    if (!isTRUE(all.equal(a, b, tolerance = 1e-6)))
      message(label, ": 检测到legacy nominal随访 fu_time (mean=",
              sprintf("%.3f", mean(a, na.rm = TRUE)),
              " 年)；本脚本已强制改用 time_years，旧值未采用。")
  }
  
  ty <- as.numeric(df$time_years)
  tm <- as.numeric(df$time_months)
  ev <- as.integer(df$event)
  stopifnot(all(is.finite(ty)), all(ty > 0),
            all(is.finite(tm)), all(ev %in% c(0, 1)))
  
  ## 唯一权威别名：覆盖任何旧语义，供 Surv() 安全使用
  df$surv_time            <- ty
  df$fu_time              <- ty
  df$survival_time_months <- tm
  df$death                <- ev
  df$death_status         <- ev
  
  cat(sprintf("[%s] 时间轴锁定: %.2f-%.2f 年 (%.0f-%.0f 月) | N=%d | 死亡=%d\n",
              label, min(ty), max(ty), min(tm), max(tm), nrow(df), sum(ev == 1)))
  df                                   # ★ 必须赋值回 charls
}

## 用法（type.convert / id_keep 处理之后）：
## charls <- lock_time(charls, "KM_svy")
## =====================================================================
## 附：与 A 版核对 Model 3 未变（重跑前先备份旧 Cox_weighted/，取消注释即可）
## =====================================================================
# old_dir <- "Cox_weighted_A_backup"
# for (nm in names(exposures)) {
#   fn <- paste0("2CHARLS_Cox_", nm, "_AllCause_Weighted.csv")
#   a  <- read.csv(file.path(old_dir, fn), check.names = FALSE)
#   b  <- read.csv(file.path(SECTION_OUT, fn), check.names = FALSE)
#   cat(sprintf("%-9s Model3 identical = %s\n", nm,
#               identical(as.character(a$Model3), as.character(b$Model3))))
# }
###############################################################################
# 本轮到此为止：样条 / KM / 时依 AUC / 校准 / 阈值 / 中介 / 亚组交互
# 下一轮统一从同一个 des_all 出发，并统一 time_years、复用 *_q、
# Methods 调整集写 full_cti 的 11 个变量。
###############################################################################
###############################################################################
# 本轮到此为止：样条 / KM / AUC / 中介 / 亚组交互段下一轮再统一换 svy* 版本
###############################################################################
################################################################################
# CHARLS 亚组分析与交互作用检验（移除 na.omit，确保非空输出）
# 输出：Subgroup_interaction_xxx_Charls_AllCause.xlsx
################################################################################
library(dplyr)
library(survival)
library(openxlsx)

#--------------------------------------------------------------------------------
# 1. 构建分析数据集（仅过滤结局缺失，不过滤协变量）
#--------------------------------------------------------------------------------
sub_dat <- charls %>%
  mutate(
    surv_time = fu_time,
    death     = ifelse(surv_status == "Non_survivors", 1, 0),
    
    # 人口学
    gender_f   = gender,
    age_group  = factor(ifelse(age < 60, "<60", ">=60"), levels = c("<60", ">=60")),
    
    # 身体指标
    bmi_cat    = factor(ifelse(bmi < 30, "<30", ">=30"), levels = c("<30", ">=30")),
    
    # 临床状态（CHARLS: 0=No,1=Yes）
    diab_cat   = factor(diabetes, levels = c(0, 1), labels = c("No", "Yes")),
    hyper_cat  = factor(hyperten, levels = c(0, 1), labels = c("No", "Yes")),
    cvd_cat    = factor(ifelse(hx_heart == 1 | hx_stroke == 1, "Yes", "No"),
                        levels = c("No", "Yes")),
    
    # 社会与行为
    residence  = resid_rural,
    edu_bin    = factor(edu_bin, levels = c("<=High school", ">High school")),
    income_level = factor(income_level, levels = c("Low", "High")),
    marital_yn = factor(marital_yn, levels = c("No", "Yes")),
    smoke_yn   = factor(smoke_yn, levels = c("No", "Yes")),
    drink_yn   = alcohol_consumption,
    
    # 暴露（per 1-SD）
    cti_sd      = (cti - mean(cti, na.rm = TRUE)) / sd(cti, na.rm = TRUE),
    cti_bmi_sd  = (cti_bmi - mean(cti_bmi, na.rm = TRUE)) / sd(cti_bmi, na.rm = TRUE),
    cti_wc_sd   = (cti_wc - mean(cti_wc, na.rm = TRUE)) / sd(cti_wc, na.rm = TRUE),
    cti_whtr_sd = (cti_whtr - mean(cti_whtr, na.rm = TRUE)) / sd(cti_whtr, na.rm = TRUE)
  ) %>%
  filter(!is.na(surv_time), !is.na(death))   # 只保证结局完整

cat("总样本量（结局完整）：", nrow(sub_dat), "\n")
cat("死亡事件数：", sum(sub_dat$death), "\n")

#--------------------------------------------------------------------------------
# 2. 亚组列表（12个，含 Sex / Diabetes / Hypertension）
#--------------------------------------------------------------------------------
subgroups <- list(
  "Age (years)"          = "age_group",
  "Sex"                 = "gender_f",
  "BMI (kg/m²)"         = "bmi_cat",
  "Diabetes"            = "diab_cat",
  "Hypertension"        = "hyper_cat",
  "Residence"           = "residence",
  "Education"           = "edu_bin",
  "Income"              = "income_level",
  "Marital status"      = "marital_yn",
  "Smoking"             = "smoke_yn",
  "Alcohol consumption" = "drink_yn",
  "CVD history"         = "cvd_cat"
)

exposures <- data.frame(
  name  = c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR"),
  sdvar = c("cti_sd", "cti_bmi_sd", "cti_wc_sd", "cti_whtr_sd"),
  stringsAsFactors = FALSE
)

#--------------------------------------------------------------------------------
# 3. Model 3 协变量（与 doc2 一致）
#--------------------------------------------------------------------------------
base_cov <- c("age", "gender_f", "residence")
full_cti <- c(base_cov, "edu_bin", "total_consumption", "smoke_yn", "drink_yn",
              "bmi", "hyperten", "diabetes", "dyslipid", "creatinine")
full_cti_bmi <- c(base_cov, "edu_bin", "total_consumption", "smoke_yn", "drink_yn",
                  "hyperten", "diabetes", "dyslipid", "creatinine")

cov_map <- list(
  "cti_sd"     = full_cti,
  "cti_wc_sd"  = full_cti,
  "cti_whtr_sd"= full_cti,
  "cti_bmi_sd" = full_cti_bmi
)

#--------------------------------------------------------------------------------
# 4. 提取 HR / CI / P
#--------------------------------------------------------------------------------
extract_hr <- function(model, term) {
  if (is.null(model)) return(c(NA, NA, NA, NA))
  s <- summary(model)
  if (is.null(s$coefficients) || !(term %in% rownames(s$coefficients)))
    return(c(NA, NA, NA, NA))
  coef_row <- s$coefficients[term, , drop = TRUE]
  conf_row <- s$conf.int[term, , drop = TRUE]
  hr  <- as.numeric(conf_row["exp(coef)"])
  cil <- as.numeric(conf_row["lower .95"])
  ciu <- as.numeric(conf_row["upper .95"])
  p   <- as.numeric(coef_row["Pr(>|z|)"])
  c(hr, cil, ciu, p)
}

#--------------------------------------------------------------------------------
# 5. 主循环
#--------------------------------------------------------------------------------
for (i in 1:nrow(exposures)) {
  exp_name <- exposures$name[i]
  exp_sd   <- exposures$sdvar[i]
  cov_use_full <- cov_map[[exp_sd]]
  
  result_df <- data.frame(
    Variable = character(),
    Subgroup = character(),
    `N(%)` = character(),
    `HR (95% CI)` = character(),
    P = character(),
    `P for interaction` = character(),
    stringsAsFactors = FALSE
  )
  
  for (sub_name in names(subgroups)) {
    sub_var <- subgroups[[sub_name]]
    sub_dat[[sub_var]] <- factor(sub_dat[[sub_var]])
    counts <- table(sub_dat[[sub_var]], useNA = "no")
    
    if (length(counts) == 0) {
      cat("注意：亚组变量", sub_var, "无有效水平，已跳过\n")
      next
    }
    
    total <- sum(counts)
    n_pct <- sapply(names(counts), function(lvl) {
      cnt <- counts[lvl]
      pct <- cnt / total * 100
      sprintf("%d (%.1f%%)", cnt, pct)
    })
    
    # ---- 5.1 交互作用 P ----
    form_int <- as.formula(paste0("Surv(surv_time, death) ~ ",
                                  exp_sd, " * ", sub_var))
    mod_int <- tryCatch(
      suppressWarnings(coxph(form_int, data = sub_dat)),
      error = function(e) NULL
    )
    
    p_int_str <- ""
    if (!is.null(mod_int)) {
      int_rows <- grep(":", rownames(summary(mod_int)$coefficients), value = TRUE)
      if (length(int_rows) > 0) {
        p_int_val <- summary(mod_int)$coefficients[int_rows[1], "Pr(>|z|)"]
        p_int_str <- ifelse(p_int_val < 0.001, "<0.001",
                            sprintf("%.3f", p_int_val))
      }
    }
    
    # ---- 5.2 逐亚组层 Model 3 ----
    for (lvl in names(counts)) {
      sub_co <- sub_dat %>% filter(.data[[sub_var]] == lvl)
      cov_adj <- setdiff(cov_use_full, sub_var)
      form_sub <- as.formula(paste0("Surv(surv_time, death) ~ ",
                                    exp_sd, " + ", paste(cov_adj, collapse = " + ")))
      
      mod_sub <- tryCatch(
        suppressWarnings(coxph(form_sub, data = sub_co)),
        error = function(e) NULL
      )
      hr_res <- extract_hr(mod_sub, exp_sd)
      
      if (!any(is.na(hr_res))) {
        hr_str <- sprintf("%.3f (%.3f-%.3f)", hr_res[1], hr_res[2], hr_res[3])
        p_str  <- ifelse(hr_res[4] < 0.001, "<0.001", sprintf("%.3f", hr_res[4]))
      } else {
        hr_str <- "-"
        p_str  <- "-"
      }
      
      if (lvl == names(counts)[1]) {
        result_df <- rbind(result_df, data.frame(
          Variable = sub_name,
          Subgroup = lvl,
          `N(%)` = n_pct[lvl],
          `HR (95% CI)` = hr_str,
          P = p_str,
          `P for interaction` = p_int_str,
          stringsAsFactors = FALSE
        ))
      } else {
        result_df <- rbind(result_df, data.frame(
          Variable = "",
          Subgroup = lvl,
          `N(%)` = n_pct[lvl],
          `HR (95% CI)` = hr_str,
          P = p_str,
          `P for interaction` = "",
          stringsAsFactors = FALSE
        ))
      }
    }
  }
  
  out_file <- paste0("2Subgroup_interaction_", exp_name, "_Charls_AllCause.xlsx")
  write.xlsx(result_df, out_file, overwrite = TRUE)
  cat("已生成：", out_file, "\n")
}

library(dplyr)
library(survival)

# 1. 数据准备（同前，仅过滤结局缺失）
sub_dat <- charls %>%
  mutate(
    surv_time = fu_time,
    death     = ifelse(surv_status == "Non_survivors", 1, 0),
    gender_f   = gender, 
    age_group  = factor(ifelse(age < 60, "<60", ">=60"), levels = c("<60", ">=60")),
    bmi_cat    = factor(ifelse(bmi < 30, "<30", ">=30"), levels = c("<30", ">=30")),
    diab_cat   = diabetes,
    hyper_cat  = hyperten,
    cvd_cat    = factor(ifelse(hx_heart == 1 | hx_stroke == 1, "Yes", "No"),
                        levels = c("No", "Yes")),
    residence  = resid_rural,
    edu_bin    = edu_bin,
    income_level = income_level,
    marital_yn = marital_yn,
    smoke_yn   = smoke_yn, 
    drink_yn   = drink_yn,
    cti_sd      = (cti - mean(cti, na.rm = TRUE)) / sd(cti, na.rm = TRUE),
    cti_bmi_sd  = (cti_bmi - mean(cti_bmi, na.rm = TRUE)) / sd(cti_bmi, na.rm = TRUE),
    cti_wc_sd   = (cti_wc - mean(cti_wc, na.rm = TRUE)) / sd(cti_wc, na.rm = TRUE),
    cti_whtr_sd = (cti_whtr - mean(cti_whtr, na.rm = TRUE)) / sd(cti_whtr, na.rm = TRUE)
  ) %>%
  filter(!is.na(surv_time), !is.na(death))

# 2. 亚组与暴露映射
subgroups <- list(
  "Age (years)"          = "age_group",
  "Sex"                 = "gender_f",
  "BMI (kg/m²)"         = "bmi_cat",
  "Diabetes"            = "diab_cat",
  "Hypertension"        = "hyper_cat",
  "Residence"           = "residence",
  "Education"           = "edu_bin",
  "Income"              = "income_level",
  "Marital status"      = "marital_yn",
  "Smoking"             = "smoke_yn",
  "Alcohol consumption" = "drink_yn",
  "CVD history"         = "cvd_cat"
)

exposures <- list(
  "CTI"      = "cti_sd",
  "CTI_BMI"  = "cti_bmi_sd",
  "CTI_WC"   = "cti_wc_sd",
  "CTI_WHtR" = "cti_whtr_sd"
)

# 协变量（Model 3，与 doc2 一致）
base_cov <- c("age", "gender_f", "residence")
full_cti <- c(base_cov, "edu_bin", "total_consumption", "smoke_yn", "drink_yn",
              "hyperten", "diabetes", "dyslipid", "creatinine")
full_cti_bmi <- c(base_cov, "edu_bin", "total_consumption", "smoke_yn", "drink_yn",
                  "hyperten", "diabetes", "dyslipid", "creatinine")

cov_map <- list(
  "cti_sd"     = full_cti,
  "cti_bmi_sd" = full_cti_bmi,
  "cti_wc_sd"  = full_cti,
  "cti_whtr_sd"= full_cti
)

# 3. 循环打印 ----------------------------------------------------------
for (exp_name in names(exposures)) {
  exp_sd <- exposures[[exp_name]]
  cov_use_full <- cov_map[[exp_sd]]
  
  cat("\n==============================================\n")
  cat("暴露变量:", exp_name, "(标准化后:", exp_sd, ")\n")
  cat("==============================================\n")
  
  for (sub_name in names(subgroups)) {
    sub_var <- subgroups[[sub_name]]
    sub_dat[[sub_var]] <- factor(sub_dat[[sub_var]])
    counts <- table(sub_dat[[sub_var]], useNA = "no")
    
    cat("\n--- 亚组:", sub_name, "---\n")
    
    # （可选）打印全数据交互 P
    form_int <- as.formula(paste0("Surv(surv_time, death) ~ ", exp_sd, " * ", sub_var))
    mod_int <- tryCatch(suppressWarnings(coxph(form_int, data = sub_dat)),
                        error = function(e) NULL)
    if (!is.null(mod_int)) {
      int_rows <- grep(":", rownames(summary(mod_int)$coefficients), value = TRUE)
      if (length(int_rows) > 0) {
        p_int <- summary(mod_int)$coefficients[int_rows[1], "Pr(>|z|)"]
        p_int_txt <- ifelse(p_int < 0.001, "<0.001", sprintf("%.3f", p_int))
        cat("  交互作用 P =", p_int_txt, "\n")
      }
    }
    
    # 逐层 HR & P
    for (lvl in names(counts)) {
      n <- counts[lvl]
      sub_co <- sub_dat %>% filter(.data[[sub_var]] == lvl)
      cov_adj <- setdiff(cov_use_full, sub_var)
      form_sub <- as.formula(paste0(
        "Surv(surv_time, death) ~ ", exp_sd, " + ", paste(cov_adj, collapse = " + ")
      ))
      
      mod <- tryCatch(suppressWarnings(coxph(form_sub, data = sub_co)),
                      error = function(e) NULL)
      
      if (is.null(mod)) {
        cat(sprintf("  %s (N=%d): 模型未拟合 -> 填 \"-\"\n", lvl, n))
        next
      }
      
      s <- summary(mod)
      if (is.null(s$coefficients) || !(exp_sd %in% rownames(s$coefficients))) {
        cat(sprintf("  %s (N=%d): 无法提取系数 -> 填 \"-\"\n", lvl, n))
        next
      }
      
      hr  <- exp(coef(mod)[exp_sd])
      cil <- exp(confint(mod, exp_sd)[1])
      ciu <- exp(confint(mod, exp_sd)[2])
      p   <- s$coefficients[exp_sd, "Pr(>|z|)"]
      
      hr_str <- sprintf("%.3f (%.3f-%.3f)", hr, cil, ciu)
      p_str  <- ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
      
      cat(sprintf("  %s (N=%d): HR = %s, P = %s\n", lvl, n, hr_str, p_str))
    }
  }
}

library(survival)

library(survival)

# 1. 标准化暴露（修正 cti_whtr_sd 的列名错误）
charls$cti_sd      <- (charls$cti - mean(charls$cti, na.rm = TRUE)) / sd(charls$cti, na.rm = TRUE)
charls$cti_bmi_sd  <- (charls$cti_bmi - mean(charls$cti_bmi, na.rm = TRUE)) / sd(charls$cti_bmi, na.rm = TRUE)
charls$cti_wc_sd   <- (charls$cti_wc - mean(charls$cti_wc, na.rm = TRUE)) / sd(charls$cti_wc, na.rm = TRUE)
charls$cti_whtr_sd <- (charls$cti_whtr - mean(charls$cti_whtr, na.rm = TRUE)) / sd(charls$cti_whtr, na.rm = TRUE)

# 2. 创建亚组变量（按真实编码）
charls$age_g   <- ifelse(charls$age < 60, "<60", ">=60")
charls$sex_g   <- charls$gender          # "Male"/"Female"
charls$bmi_g   <- ifelse(charls$bmi < 30, "<30", ">=30")
charls$diab_g  <- charls$diabetes        # "No"/"Yes"
charls$hyp_g   <- charls$hyperten        # "No"/"Yes"
charls$cvd_g   <- ifelse(charls$hx_heart == 1 | charls$hx_stroke == 1, "Yes", "No")

# 3. 亚组清单（名称、变量名、水平）
sub_list <- list(
  list(name = "Age (years)",          var = "age_g",   levels = c("<60", ">=60")),
  list(name = "Sex",                  var = "sex_g",   levels = c("Male", "Female")),
  list(name = "BMI (kg/m²)",          var = "bmi_g",   levels = c("<30", ">=30")),
  list(name = "Diabetes",             var = "diab_g",  levels = c("No", "Yes")),
  list(name = "Hypertension",         var = "hyp_g",   levels = c("No", "Yes")),
  list(name = "Residence",            var = "residence", levels = c("Rural", "Urban")),
  list(name = "Education",            var = "edu_bin", levels = c("<=High school", ">High school")),
  list(name = "Income",               var = "income_level", levels = c("Low", "High")),
  list(name = "Marital status",       var = "marital_yn", levels = c("No", "Yes")),
  list(name = "Smoking",              var = "smoke_yn", levels = c("No", "Yes")),
  list(name = "Alcohol consumption",  var = "drink_yn", levels = c("No", "Yes")),
  list(name = "CVD history",          var = "cvd_g",   levels = c("No", "Yes"))
)

exposures <- list(
  "CTI"      = "cti_sd",
  "CTI_BMI"  = "cti_bmi_sd",
  "CTI_WC"   = "cti_wc_sd",
  "CTI_WHtR" = "cti_whtr_sd"
)

# 4. 打印函数（仅暴露，无协变量，与the analyst之前成功的年龄分组一致）
print_one <- function(exp_name, exp_var) {
  cat("\n==========================================\n")
  cat(" 暴露变量:", exp_name, "\n")
  cat("==========================================\n")
  for (s in sub_list) {
    cat("\n---", s$name, "---\n")
    for (lvl in s$levels) {
      cond <- paste0(s$var, " == '", lvl, "'")
      sub <- subset(charls, eval(parse(text = cond)))
      if (nrow(sub) == 0) {
        cat("  ", lvl, ": 无数据\n")
        next
      }
      form <- as.formula(paste0("Surv(fu_time, surv_status == 'Non_survivors') ~ ", exp_var))
      fit <- coxph(form, data = sub)
      hr  <- exp(coef(fit))
      cil <- exp(confint(fit, exp_var))[1]
      ciu <- exp(confint(fit, exp_var))[2]
      p   <- summary(fit)$coefficients[exp_var, "Pr(>|z|)"]
      cat(sprintf("  %s: HR = %.3f (%.3f-%.3f), P = %s\n",
                  lvl, hr, cil, ciu,
                  ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))))
    }
  }
}

# 5. 执行：四个暴露全部打出
for (en in names(exposures)) {
  print_one(en, exposures[[en]])
}

################################################################################
# CHARLS 亚组分析与交互作用检验（Model 3 调整版，12 个亚组完整）
# 输出：Subgroup_interaction_xxx_Charls_AllCause.xlsx
################################################################################
library(dplyr)
library(survival)
library(openxlsx)

#--------------------------------------------------------------------------------
# 1. 数据准备（使用正确的字符编码）
#--------------------------------------------------------------------------------
sub_dat <- charls %>%
  mutate(
    surv_time = fu_time,
    death     = ifelse(surv_status == "Non_survivors", 1, 0),
    
    # 四个标准化暴露
    cti_sd      = (cti - mean(cti, na.rm = TRUE)) / sd(cti, na.rm = TRUE),
    cti_bmi_sd  = (cti_bmi - mean(cti_bmi, na.rm = TRUE)) / sd(cti_bmi, na.rm = TRUE),
    cti_wc_sd   = (cti_wc - mean(cti_wc, na.rm = TRUE)) / sd(cti_wc, na.rm = TRUE),
    cti_whtr_sd = (cti_whtr - mean(cti_whtr, na.rm = TRUE)) / sd(cti_whtr, na.rm = TRUE),
    # ---- ★ 新增 8 个标准化暴露 ----
    cti_absi_sd = (CTI_ABSI - mean(CTI_ABSI, na.rm = TRUE)) / sd(CTI_ABSI, na.rm = TRUE),
    cti_rfm_sd  = (CTI_RFM  - mean(CTI_RFM,  na.rm = TRUE)) / sd(CTI_RFM,  na.rm = TRUE),
    cti_bri_sd  = (CTI_BRI  - mean(CTI_BRI,  na.rm = TRUE)) / sd(CTI_BRI,  na.rm = TRUE),
    cti_lap_sd  = (CTI_LAP  - mean(CTI_LAP,  na.rm = TRUE)) / sd(CTI_LAP,  na.rm = TRUE),
    cti_vai_sd  = (CTI_VAI  - mean(CTI_VAI,  na.rm = TRUE)) / sd(CTI_VAI,  na.rm = TRUE),
    cti_bfp_sd  = (CTI_BFP  - mean(CTI_BFP,  na.rm = TRUE)) / sd(CTI_BFP,  na.rm = TRUE),
    cti_cvai_sd = (CTI_CVAI - mean(CTI_CVAI, na.rm = TRUE)) / sd(CTI_CVAI, na.rm = TRUE),
    cti_wwi_sd  = (CTI_WWI  - mean(CTI_WWI,  na.rm = TRUE)) / sd(CTI_WWI,  na.rm = TRUE),
    
    
    # 12 个亚组变量（因子化）
    age_group   = factor(ifelse(age < 60, "<60", ">=60"), levels = c("<60", ">=60")),
    gender_f    = factor(gender, levels = c("Male", "Female")),
    bmi_cat     = factor(ifelse(bmi < 30, "<30", ">=30"), levels = c("<30", ">=30")),
    diab_cat    = factor(diabetes, levels = c("No", "Yes")),
    hyper_cat   = factor(hyperten, levels = c("No", "Yes")),
    cvd_cat     = factor(ifelse(hx_heart == 1 | hx_stroke == 1, "Yes", "No"),
                         levels = c("No", "Yes")),
    residence   = factor(residence),
    edu_bin     = factor(edu_bin, levels = c("<=High school", ">High school")),
    income_level= factor(income_level, levels = c("Low", "High")),
    marital_yn  = factor(marital_yn, levels = c("No", "Yes")),
    smoke_yn    = factor(smoke_yn, levels = c("No", "Yes")),
    drink_yn    = factor(drink_yn, levels = c("No", "Yes"))
  ) %>%
  filter(!is.na(surv_time), !is.na(death))

cat("分析样本量：", nrow(sub_dat), "，死亡事件：", sum(sub_dat$death), "\n")

#--------------------------------------------------------------------------------
# 2. 亚组与暴露定义
#--------------------------------------------------------------------------------
subgroups <- list(
  "Age (years)"          = "age_group",
  "Sex"                 = "gender_f",
  "BMI (kg/m²)"         = "bmi_cat",
  "Diabetes"            = "diab_cat",
  "Hypertension"        = "hyper_cat",
  "Residence"           = "residence",
  "Education"           = "edu_bin",
  "Income"              = "income_level",
  "Marital status"      = "marital_yn",
  "Smoking"             = "smoke_yn",
  "Alcohol consumption" = "drink_yn",
  "CVD history"         = "cvd_cat"
)

exposures <- data.frame(
  name  = c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
            "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
            "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI"),
  sdvar = c("cti_sd", "cti_bmi_sd", "cti_wc_sd", "cti_whtr_sd",
            "cti_absi_sd", "cti_rfm_sd", "cti_bri_sd", "cti_lap_sd",
            "cti_vai_sd", "cti_bfp_sd", "cti_cvai_sd", "cti_wwi_sd"),
  stringsAsFactors = FALSE
)

# Model 3 协变量（来自 doc2）
base_cov <- c("age", "gender_f", "residence")
full_cti <- c(base_cov, "edu_bin", "total_consumption", "smoke_yn", "drink_yn",
              "hyperten", "diabetes", "dyslipid", "creatinine")
full_cti_bmi <- c(base_cov, "edu_bin", "total_consumption", "smoke_yn", "drink_yn",
                  "hyperten", "diabetes", "dyslipid", "creatinine")

cov_map <- list(
  "cti_sd"      = full_cti,
  "cti_wc_sd"   = full_cti,
  "cti_whtr_sd" = full_cti,
  "cti_absi_sd" = full_cti,
  "cti_rfm_sd"  = full_cti,
  "cti_bri_sd"  = full_cti,
  "cti_lap_sd"  = full_cti,
  "cti_vai_sd"  = full_cti,
  "cti_bfp_sd"  = full_cti,
  "cti_cvai_sd" = full_cti,
  "cti_wwi_sd"  = full_cti,
  "cti_bmi_sd"  = full_cti_bmi   # ← BMI 指标单独用不含 bmi 的协变量集
)

#--------------------------------------------------------------------------------
# 3. 提取 HR 的辅助函数
#--------------------------------------------------------------------------------
extract_hr <- function(model, term) {
  if (is.null(model)) return(c(NA, NA, NA, NA))
  s <- summary(model)
  if (is.null(s$coefficients) || !(term %in% rownames(s$coefficients)))
    return(c(NA, NA, NA, NA))
  coef_row <- s$coefficients[term, , drop = TRUE]
  conf_row <- s$conf.int[term, , drop = TRUE]
  hr  <- as.numeric(conf_row["exp(coef)"])
  cil <- as.numeric(conf_row["lower .95"])
  ciu <- as.numeric(conf_row["upper .95"])
  p   <- as.numeric(coef_row["Pr(>|z|)"])
  c(hr, cil, ciu, p)
}

#--------------------------------------------------------------------------------
# 4. 主循环：生成四个 Excel
#--------------------------------------------------------------------------------
for (i in 1:nrow(exposures)) {
  exp_name <- exposures$name[i]
  exp_sd   <- exposures$sdvar[i]
  cov_use_full <- cov_map[[exp_sd]]
  
  result_df <- data.frame(
    Variable = character(),
    Subgroup = character(),
    `N(%)` = character(),
    `HR (95% CI)` = character(),
    P = character(),
    `P for interaction` = character(),
    stringsAsFactors = FALSE
  )
  
  for (sub_name in names(subgroups)) {
    sub_var <- subgroups[[sub_name]]
    sub_dat[[sub_var]] <- factor(sub_dat[[sub_var]])
    counts <- table(sub_dat[[sub_var]], useNA = "no")
    total <- sum(counts)
    n_pct <- sapply(names(counts), function(lvl) {
      cnt <- counts[lvl]
      pct <- cnt / total * 100
      sprintf("%d (%.1f%%)", cnt, pct)
    })
    
    # 4.1 全数据交互作用 P
    form_int <- as.formula(paste0("Surv(surv_time, death) ~ ",
                                  exp_sd, " * ", sub_var))
    mod_int <- tryCatch(suppressWarnings(coxph(form_int, data = sub_dat)),
                        error = function(e) NULL)
    p_int_str <- ""
    if (!is.null(mod_int)) {
      int_rows <- grep(":", rownames(summary(mod_int)$coefficients), value = TRUE)
      if (length(int_rows) > 0) {
        p_int_val <- summary(mod_int)$coefficients[int_rows[1], "Pr(>|z|)"]
        p_int_str <- ifelse(p_int_val < 0.001, "<0.001",
                            sprintf("%.3f", p_int_val))
      }
    }
    
    # 4.2 逐亚组层 Model 3
    for (lvl in names(counts)) {
      sub_co <- sub_dat %>% filter(.data[[sub_var]] == lvl)
      cov_adj <- setdiff(cov_use_full, sub_var)
      form_sub <- as.formula(paste0("Surv(surv_time, death) ~ ",
                                    exp_sd, " + ", paste(cov_adj, collapse = " + ")))
      mod_sub <- tryCatch(suppressWarnings(coxph(form_sub, data = sub_co)),
                          error = function(e) NULL)
      hr_res <- extract_hr(mod_sub, exp_sd)
      
      if (!any(is.na(hr_res))) {
        hr_str <- sprintf("%.3f (%.3f-%.3f)", hr_res[1], hr_res[2], hr_res[3])
        p_str  <- ifelse(hr_res[4] < 0.001, "<0.001", sprintf("%.3f", hr_res[4]))
      } else {
        hr_str <- "-"
        p_str  <- "-"
      }
      
      if (lvl == names(counts)[1]) {
        result_df <- rbind(result_df, data.frame(
          Variable = sub_name,
          Subgroup = lvl,
          `N(%)` = n_pct[lvl],
          `HR (95% CI)` = hr_str,
          P = p_str,
          `P for interaction` = p_int_str,
          stringsAsFactors = FALSE
        ))
      } else {
        result_df <- rbind(result_df, data.frame(
          Variable = "",
          Subgroup = lvl,
          `N(%)` = n_pct[lvl],
          `HR (95% CI)` = hr_str,
          P = p_str,
          `P for interaction` = "",
          stringsAsFactors = FALSE
        ))
      }
    }
  }
  
  out_file <- paste0("Subgroup_interaction_", exp_name, "_Charls_AllCause.xlsx")
  write.xlsx(result_df, out_file, overwrite = TRUE)
  cat("已生成：", out_file, "\n")
}
###############################################################################
# CHARLS · 亚组分析与交互作用检验 · survey-weighted 版（B 域 46,028.8 人年）
#
# 【本脚本做什么 / 不做什么】
#   · 不重跑 Cox 主循环，不覆盖 Cox_weighted/ 下任何文件；产物写到 Subgroup_weighted/
#   · 独立可跑：只需工作目录下的 charls_merged_weighted.csv
#   · 与 B 方案第 1–8 节口径逐字一致（时间轴、类型转换、*_sd、design、统一域）
#
# 【相对旧亚组代码的 8 处修正】
#  ① surv_time: fu_time(119 月名义列) -> time_years(逐人实际访谈年月)
#  ② death: surv_status 派生        -> event
#  ③ coxph(普通未加权)              -> survey::svycoxph(410 PSU / 52 strata / bio_weight2)
#  ④ 交互检验: 未调整模型里取第一个 ":" 项的普通 z P
#              -> 完整 Model 3 调整 + design-based Wald (survey::regTermTest)
#  ⑤ 逐层模型显式 drop 与分层变量共线的协变量（旧 setdiff 用亚组新名，名字对不上）
#  ⑥ 全样本 5453/610              -> 单一完整病例域 5295/589
#  ⑦ 暴露复用 B 的 *_sd(winsorize→标准化)，12 个指标全覆盖，不再大小写混用 / 只 4 个
#  ⑧ 每张表新增 N 与 Deaths 两列（审稿人要求）+ 交互 P 的 BH-FDR
#
# 【输出】Subgroup_weighted/
#   12 张 2Subgroup_interaction_<指数>_Charls_AllCause_Weighted.xlsx
#   Subgroup_interaction_footnote.txt
#   Subgroup_interaction_summary.csv（12 暴露 × 12 亚组交互 P 汇总，便于核对）
###############################################################################

library(survival)
library(dplyr)
library(survey)
library(openxlsx)
options(survey.lonely.psu = "adjust")

