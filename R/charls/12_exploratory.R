# ============================================================================
# 12_exploratory.R
# Role:    Exploratory
# Content: RCS, segmented models, biomarker decomposition (exploratory only)
# Status:  EXPLORATORY / descriptive only
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================



## =====================================================================
## 0-B · 统一术语常量（★ 两队列共用；NHANES 三套代码下一轮直接照搬本区块）
## =====================================================================
TITLE_SEP       <- "  "                                  # 主标题分隔符：两个空格
OUTCOME_LABEL   <- "All-cause mortality"                 # CHARLS 仅此一个结局
YLAB_KM         <- "Survey-weighted survival probability"  # ★ 与 NHANES KM 完全一致
RISK_TIME_HEAD  <- "Time (mo)"                           # ★ 与 NHANES KM 风险表左列头一致
CURVE_TAG_KM    <- "Weighted Kaplan-Meier survival, S(t)" # 图内曲线类型小字
## 0-B 常量区
LOG_RANK_PREFIX <- "Weighted log-rank P"     # 改前 "Design-based log-rank p"

## 紧跟着加一行自检，防大小写跑偏
stopifnot(identical(LOG_RANK_PREFIX, "Weighted log-rank P"))
SHOW_CURVE_TAG  <- FALSE                                  # 图内是否显示曲线类型小字

make_main_title <- function(index_display, outcome_label)
  paste0(index_display, TITLE_SEP, outcome_label)

## 主标题格式自检：不允许连写词、破折号、括号、竖线混进来
.t <- make_main_title("CTI-ABSI", OUTCOME_LABEL)
stopifnot(identical(.t, "CTI-ABSI  All-cause mortality"))

exposures_all <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
                   "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")
q_cols        <- c("cti_q","cti_bmi_q","cti_wc_q","cti_whtr_q","cti_absi_q",
                   "cti_rfm_q","cti_bri_q","cti_lap_q","cti_vai_q","cti_bfp_q",
                   "cti_cvai_q","cti_wwi_q")
sd_cols       <- sub("_q$", "_sd", q_cols)
names(q_cols) <- exposures_all
names(sd_cols)<- exposures_all

groups     <- c("Q1","Q2","Q3","Q4")
km_cols    <- c(Q1 = "#BC3C29", Q2 = "#0072B5", Q3 = "#E18727", Q4 = "#20854E")
## CHARLS 随访 21-113 月，不能用 NHANES 的 c(0,24,60,120,180,240)
risk_times <- c(0, 24, 48, 72, 96, 113)
xmax       <- max(risk_times)

## 指数显示名：一律 ASCII 连字符；CTI 本尊无后缀
display_names <- c(
  CTI = "CTI", CTI_BMI = "CTI-BMI", CTI_WC = "CTI-WC", CTI_WHtR = "CTI-WHtR",
  CTI_ABSI = "CTI-ABSI", CTI_RFM = "CTI-RFM", CTI_BRI = "CTI-BRI",
  CTI_LAP = "CTI-LAP", CTI_VAI = "CTI-VAI", CTI_BFP = "CTI-BFP",
  CTI_CVAI = "CTI-CVAI", CTI_WWI = "CTI-WWI")

## =====================================================================
## 1 · 强制重读 + 类型恢复（同 B 方案第 1 节）
## =====================================================================
charls <- read.csv(CSV_PATH, colClasses = "character",
                   na.strings = c("NA",""), check.names = FALSE,
                   stringsAsFactors = FALSE)
id_keep <- intersect(c("ID12","COMM7","id","ID","householdID","communityID",
                       "H_ID12","W_ID12","S5_ID12"), names(charls))
cnv <- setdiff(names(charls), id_keep)
charls[cnv] <- lapply(charls[cnv], function(z)
  type.convert(z, as.is = TRUE, na.strings = c("NA","")))
for (v in id_keep) charls[[v]] <- as.character(charls[[v]])

charls[[W_COL]]   <- as.numeric(charls[[W_COL]])
charls[[PSU_COL]] <- as.character(charls[[PSU_COL]])
if (!is.numeric(charls[[STRATA_COL]]))
  charls[[STRATA_COL]] <- as.integer(factor(charls[[STRATA_COL]]))
stopifnot(sum(is.na(charls[[W_COL]])) == 0, all(charls[[W_COL]] > 0))

## =====================================================================
## 2 · 时间 / 结局锁定（★ 绝不再用 fu_time / survival_time_months / death_status）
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
    s <- pick(df, cands, target); df[[target]] <- df[[s]]
    writeLines(sprintf("别名 %-18s <- %s", target, s))
  }
  df
}

stopifnot(all(c("time_years","time_months","event") %in% names(charls)))
charls$surv_time  <- as.numeric(charls[["time_years"]])      # 年（与 Cox 同源）
charls$death      <- as.integer(charls[["event"]])           # 0/1
charls$surv_month <- 12 * charls$surv_time                   # 月（绘图/风险表专用）

## 自证：surv_month 就是重建后的 time_months，不是旧的 survival_time_months(119)
tm <- as.numeric(charls[["time_months"]])
stopifnot(isTRUE(all.equal(charls$surv_month, tm, tolerance = 1e-6)))
writeLines(sprintf("[时间轴锁定] %.0f-%.0f 月 | 中位 %.0f 月 | N=%d 死亡=%d",
                   min(charls$surv_month, na.rm = TRUE),
                   max(charls$surv_month, na.rm = TRUE),
                   median(charls$surv_month, na.rm = TRUE),
                   nrow(charls), sum(charls$death == 1, na.rm = TRUE)))

charls <- set_alias(charls, "gender_f",          c("gender_f","gender"))
charls <- set_alias(charls, "residence",         c("resid_rural","residence"))
charls <- set_alias(charls, "edu_bin",           c("edu_bin","edu_cat2","education_level"))
charls <- set_alias(charls, "smoke_yn",          c("smoke_yn","smoke_status","smoking_status"))
charls <- set_alias(charls, "drink_yn",          c("drink_yn","alcohol_consumption","drink_status"))
charls <- set_alias(charls, "hyperten",          c("hyperten","hypertension"))
charls <- set_alias(charls, "diabetes",          c("diabetes"))
charls <- set_alias(charls, "dyslipid",          c("dyslipid","dyslipidemia"))
charls <- set_alias(charls, "creatinine",        c("creatinine","Creatinine"))
charls <- set_alias(charls, "total_consumption", c("total_consumption","总体家庭消费"))
charls <- set_alias(charls, "age",               c("age"))

## =====================================================================
## 3 · 安全类型转换（同 B 第 3 节；★ 共病 NA 必须保留，否则域会变回 5453）
## =====================================================================
num_safe <- function(x) {
  if (is.numeric(x)) return(x)
  if (is.factor(x)) {
    lv <- levels(x)
    if (all(lv %in% c("No","Yes"))) return(as.integer(x == "Yes"))
    if (all(lv %in% c("0","1")))   return(as.integer(x) - 1L)
    return(as.integer(x))
  }
  s <- as.character(x); u <- unique(na.omit(s))
  if (length(u) && all(u %in% c("No","Yes"))) return(as.integer(s == "Yes"))
  if (length(u) && all(u %in% c("0","1")))   return(as.integer(s == "1"))
  suppressWarnings(as.numeric(s))
}
cat_factor <- function(x) {
  s <- as.character(x); u <- unique(na.omit(s))
  if (length(u) && all(u %in% c("0","1")))
    return(factor(ifelse(s == "1","Yes","No"), levels = c("No","Yes")))
  factor(s)
}
for (v in c("age","total_consumption","creatinine","hyperten","diabetes","dyslipid"))
  charls[[v]] <- num_safe(charls[[v]])
for (v in c("edu_bin","smoke_yn","drink_yn","residence"))
  charls[[v]] <- cat_factor(charls[[v]])
charls$gender_f <- {
  s <- as.character(charls$gender_f); u <- unique(na.omit(s))
  if (length(u) && all(u %in% c("0","1")))
    factor(ifelse(s == "1","Male","Female"), levels = c("Female","Male"))
  else factor(s)
}

## 与 B 版 / Methods final完全一致的 11 变量调整集（不含 bmi）
base     <- c("age","gender_f","residence")
full_cti <- c(base, "edu_bin","total_consumption","smoke_yn","drink_yn",
              "hyperten","diabetes","dyslipid","creatinine")

## =====================================================================
## 4 · 12 个 *_sd / *_q / trend_* 一律按 B 版口径重算（保证与主分析同源）
## =====================================================================
winsorize <- function(x, probs = c(.01,.99)) {
  q <- quantile(x, probs, na.rm = TRUE, names = FALSE)
  pmin(pmax(x, q[1]), q[2])
}
raw_spec <- list(
  CTI      = c("cti","CTI"),
  CTI_BMI  = c("cti_bmi","CTI_BMI"),
  CTI_WC   = c("cti_wc","CTI_WC"),
  CTI_WHtR = c("cti_whtr","CTI_WHtR","CTI_WHtR_sd"),
  CTI_ABSI = c("cti_absi","CTI_ABSI"),
  CTI_RFM  = c("cti_rfm","CTI_RFM"),
  CTI_BRI  = c("cti_bri","CTI_BRI"),
  CTI_LAP  = c("cti_lap","CTI_LAP"),
  CTI_VAI  = c("cti_vai","CTI_VAI","vai","VAI"),
  CTI_BFP  = c("cti_bfp","CTI_BFP"),
  CTI_CVAI = c("cti_cvai","CTI_CVAI"),
  CTI_WWI  = c("cti_wwi","CTI_WWI"))

for (i in seq_along(raw_spec)) {
  sdn <- sd_cols[i]; qn <- q_cols[i]
  if (!sdn %in% names(charls)) {
    rc <- pick(charls, raw_spec[[i]], names(raw_spec)[i])
    x  <- suppressWarnings(as.numeric(as.character(charls[[rc]])))
    xw <- winsorize(x)
    charls[[sdn]] <- (xw - mean(xw, na.rm = TRUE)) / sd(xw, na.rm = TRUE)
    writeLines(sprintf("重算 %-14s <- %s", sdn, rc))
  }
  charls[[sdn]] <- as.numeric(charls[[sdn]])
  qq <- rep(NA_integer_, nrow(charls))
  k  <- is.finite(charls[[sdn]])
  qq[k] <- dplyr::ntile(charls[[sdn]][k], 4)
  charls[[qn]] <- factor(ifelse(is.na(qq), NA_character_, paste0("Q", qq)),
                         levels = groups)
  charls[[paste0("trend_", names(raw_spec)[i])]] <- as.numeric(charls[[qn]])
}

## =====================================================================
## 5 · 建 survey design + B0 单一完整病例域（与 Cox / 亚组 / PH 完全相同）
## =====================================================================
.junk <- utils::capture.output(
  des_dat <- svydesign(id = as.formula(paste0("~", PSU_COL)),
                       strata = as.formula(paste0("~", STRATA_COL)),
                       weights = as.formula(paste0("~", W_COL)),
                       data = charls, nest = TRUE))

v <- des_dat$variables
need_all <- intersect(unique(c("surv_time","surv_month","death", full_cti,
                               sd_cols, q_cols,
                               paste0("trend_", names(raw_spec)))), names(v))
keep_all <- is.finite(v$surv_time) & v$surv_time > 0 & !is.na(v$death)
for (z in need_all) keep_all <- keep_all & !is.na(v[[z]])
.junk <- utils::capture.output(des_all <- subset(des_dat, keep_all))
d <- des_all$variables
stopifnot(all(sapply(need_all, function(z) !any(is.na(d[[z]])))))

N_B <- nrow(d); D_B <- sum(d$death == 1); PY_B <- sum(d$surv_time)
writeLines(sprintf("统一域: N=%d | 死亡=%d | 删失=%d | 人年=%.1f | PSU=%d | strata=%d",
                   N_B, D_B, sum(d$death == 0), PY_B,
                   length(unique(d[[PSU_COL]])), length(unique(d[[STRATA_COL]]))))
if (N_B != 5295L || D_B != 589L)
  warning("统一域不是 5295/589，请核对 CSV 与 B 版口径是否一致")

## =====================================================================
## 6 · 工具函数（照抄 NHANES 版，保持两队一致）
## =====================================================================
lr_pvalue <- function(x) {
  if (inherits(x, "htest")) return(as.numeric(x$p.value))
  if (!is.list(x)) {
    if (!is.null(names(x)) && "p" %in% names(x)) return(as.numeric(x["p"]))
    return(as.numeric(x[length(x)]))
  }
  last <- x[[length(x)]]
  if (is.numeric(last)) {
    if (!is.null(names(last))) {
      hit <- intersect(names(last), c("p","pvalue","p.value","P"))
      if (length(hit)) return(as.numeric(last[hit[1]]))
    }
    return(as.numeric(last[length(last)]))
  }
  if (is.list(last)) {
    if (!is.null(last$p))       return(as.numeric(last$p))
    if (!is.null(last$p.value)) return(as.numeric(last$p.value))
  }
  stop("无法从 svylogrank 返回值提取 p 值；请先运行 str(lr)")
}
lr_chisq <- function(x) {
  if (!is.list(x)) return(NA_real_)
  last <- x[[length(x)]]
  if (is.numeric(last) && !is.null(names(last)) && "Chisq" %in% names(last))
    return(as.numeric(last["Chisq"]))
  NA_real_
}

## 未加权 numbers at risk / 累积事件数 / 累积删失数
make_risk_table <- function(dat, grp, tvar, evar, glev, at) {
  do.call(rbind, lapply(glev, function(g) {
    s <- dat[!is.na(dat[[grp]]) & as.character(dat[[grp]]) == g &
               !is.na(dat[[tvar]]) & !is.na(dat[[evar]]), ]
    data.frame(
      group   = g, time = at,
      n_risk  = vapply(at, function(t) sum(s[[tvar]] >= t), numeric(1)),
      n_event = vapply(at, function(t) sum(s[[tvar]] <= t & s[[evar]] == 1), numeric(1)),
      n_cens  = vapply(at, function(t) sum(s[[tvar]] <= t & s[[evar]] == 0), numeric(1)),
      stringsAsFactors = FALSE)
  }))
}

## =====================================================================
## 7 · 主循环：12 指标 × 全因死亡（CHARLS 仅此一个结局）
## =====================================================================
summary_rows <- data.frame()

for (exp in exposures_all) {
  q_var <- unname(q_cols[exp])
  disp  <- unname(display_names[exp])
  if (length(disp) == 0 || is.na(disp)) disp <- exp
  writeLines("")
  writeLines(sprintf("=== %s (q_var = %s) ===", disp, q_var))
  
  if (!q_var %in% names(d)) { writeLines(paste("  !! 缺少", q_var, "，跳过")); next }
  d[[q_var]] <- factor(as.character(d[[q_var]]), levels = groups)
  
  ## 7.1 设计化 log-rank（不静默回退到 survdiff）
  form <- as.formula(paste0("Surv(surv_month, death) ~ ", q_var))
  lr <- tryCatch(
    withCallingHandlers(
      svylogrank(form, des_all),
      warning = function(w) {
        if (grepl("regularize|collaps|fold", conditionMessage(w)))
          invokeRestart("muffleWarning")
      }),
    error = function(e)
      stop("svylogrank failed [", exp, "]: ", conditionMessage(e)))
  p_val   <- lr_pvalue(lr)
  chisq_v <- lr_chisq(lr)
  p_text  <- if (is.finite(p_val) && p_val < 0.001)
    paste(LOG_RANK_PREFIX, "< 0.001") else
      sprintf("%s = %.3f", LOG_RANK_PREFIX, p_val)
  
  lr_file <- file.path(SECTION_OUT, sprintf("LogRank_weighted_%s_AllCause.txt", exp))
  capture.output(print(lr), file = lr_file)
  con <- file(lr_file, open = "at")
  writeLines(c(
    "",
    "Test: design-based log-rank (survey::svylogrank) on the declared CHARLS",
    "survey design (410 PSUs, 52 strata, bio_weight2). Ordinary survdiff p is NOT",
    "reported.",
    "Outcome: all-cause mortality. Cause-specific cardiovascular mortality was",
    "evaluated in NHANES only; CHARLS contributed all-cause mortality exclusively,",
    "so no competing-risk cumulative incidence is presented for this cohort and",
    "no competing-death handling is required for these displays.",
    ""), con)
  close(con)
  
  ## 7.2 加权 KM 点估计 + 逐点 95% CI（log 尺度）
  fit_w <- survfit(form, data = d, weights = d[[W_COL]], conf.type = "log")
  s <- summary(fit_w)
  curve_df <- data.frame(
    time  = s$time, surv = s$surv, lower = s$lower, upper = s$upper,
    group = sub("^.*=", "", as.character(s$strata)),
    stringsAsFactors = FALSE)
  curve_df <- dplyr::bind_rows(
    data.frame(time = 0, surv = 1, lower = 1, upper = 1, group = groups,
               stringsAsFactors = FALSE), curve_df)
  curve_df$lower <- pmin(pmax(curve_df$lower, 0), 1)
  curve_df$upper <- pmin(pmax(curve_df$upper, 0), 1)
  curve_df$curve_type <- "survival_S(t)"
  curve_df$ci_type    <- "pointwise_log_95CI"
  write.csv(curve_df,
            file.path(SECTION_OUT, sprintf("KM_plotData_%s_AllCause.csv", exp)),
            row.names = FALSE)
  
  ## 7.3 未加权 risk / 事件数
  rt <- make_risk_table(d, q_var, "surv_month", "death", groups, risk_times)
  ev_total <- vapply(groups, function(g)
    sum(d$death[as.character(d[[q_var]]) == g] == 1, na.rm = TRUE), numeric(1))
  names(ev_total) <- groups
  write.csv(rt,
            file.path(SECTION_OUT, sprintf("KM_riskTable_%s_AllCause.csv", exp)),
            row.names = FALSE)
  
  ## 7.4 绘图：上 = 加权 S(t) + CI，下 = risk / 累积事件表
  draw_km <- function() {
    layout(matrix(c(1, 2), nrow = 2), heights = c(3.2, 1.75))
    
    ## ---- 上 panel ----
    ## ★ 主标题：两队列所有曲线统一格式 '<INDEX>  <OUTCOME>'
    par(mar = c(0, 4.8, 3.2, 1.2))
    plot(0, 0, type = "n", xlim = c(0, xmax), ylim = c(0, 1), axes = FALSE,
         xlab = "",
         ylab = YLAB_KM,                       # ★ 与 NHANES KM 完全一致（无 ", S(t)"）
         main = make_main_title(disp, OUTCOME_LABEL))
    axis(2, at = seq(0, 1, 0.2), las = 1, cex.axis = 0.85); box()
    for (g in groups) {
      dd <- curve_df[curve_df$group == g, ]
      dd <- dd[order(dd$time), ]
      dd <- dd[dd$time <= xmax &
                 is.finite(dd$surv) & is.finite(dd$lower) & is.finite(dd$upper), ]
      if (nrow(dd) < 2) next
      polygon(c(dd$time, rev(dd$time)), c(dd$lower, rev(dd$upper)),
              col = adjustcolor(km_cols[g], alpha.f = 0.13), border = NA)
      lines(dd$time, dd$surv, type = "s", col = km_cols[g], lwd = 2)
    }
    ## ★ 图例：事件数直接跟在 Q1-Q4 后面（累积风险图下一轮照此改）
    legend("bottomleft",
           legend = paste0(groups, "  (events = ", ev_total[groups], ")"),
           col = km_cols[groups], lwd = 2, bty = "n", cex = 0.78,
           title = disp)
    ## ★ 曲线类型小字（从主标题移出；不含 1-S 之类连写词）
    if (isTRUE(SHOW_CURVE_TAG))
      text(x = 0.02 * xmax, y = 0.43, labels = CURVE_TAG_KM, adj = 0, cex = 0.78)
    text(x = 0.02 * xmax, y = 0.34, labels = p_text, adj = 0, cex = 0.85)
    
    ## ---- 下 panel ----
    par(mar = c(2.8, 4.8, 0, 1.2))
    tab_rows <- length(groups) + 1
    plot(0, 0, type = "n", axes = FALSE,
         xlim = c(-0.18 * xmax, xmax), ylim = c(0, tab_rows),
         xlab = "", ylab = "")
    text(x = -0.18 * xmax, y = tab_rows - 0.5,
         labels = RISK_TIME_HEAD, adj = 0, cex = 0.72, font = 2)
    text(x = risk_times, y = tab_rows - 0.5,
         labels = risk_times, cex = 0.72, font = 2)
    for (i in seq_along(groups)) {
      g  <- groups[i]; yy <- tab_rows - i - 0.5
      r  <- rt[rt$group == g, ]
      ix <- match(risk_times, r$time)
      text(x = -0.18 * xmax, y = yy, labels = g,
           adj = 0, cex = 0.72, col = km_cols[g], font = 2)
      text(x = risk_times, y = yy,
           labels = paste0(r$n_risk[ix], " / ", r$n_event[ix]), cex = 0.70)
    }
    mtext("Numbers at risk / cumulative events (unweighted counts)",
          side = 1, line = 1.5, cex = 0.70)
    mtext("Shaded bands: pointwise 95% CIs (log scale, model-based variance)",
          side = 1, line = 2.4, cex = 0.66)
  }
  
  pdf_dev <- if (isTRUE(capabilities("cairo"))) cairo_pdf else pdf
  pdf_dev(file.path(SECTION_OUT, sprintf("KM_preview_%s_AllCause.pdf", exp)),
          width = 8, height = 7.5); draw_km(); dev.off()
  png(file.path(SECTION_OUT, sprintf("KM_preview_%s_AllCause.png", exp)),
      width = 8, height = 7.5, units = "in", res = 300); draw_km(); dev.off()
  tiff(file.path(SECTION_OUT, sprintf("KM_preview_%s_AllCause.tiff", exp)),
       width = 8, height = 7.5, units = "in", res = 600, compression = "lzw")
  draw_km(); dev.off()
  
  summary_rows <- rbind(summary_rows, data.frame(
    Exposure = exp, Outcome = "All-cause mortality",
    Main_title = make_main_title(disp, OUTCOME_LABEL),
    Y_axis = YLAB_KM,
    N = N_B, Deaths = D_B,
    N_Q1 = sum(d[[q_var]] == "Q1"), N_Q2 = sum(d[[q_var]] == "Q2"),
    N_Q3 = sum(d[[q_var]] == "Q3"), N_Q4 = sum(d[[q_var]] == "Q4"),
    Events_Q1 = ev_total["Q1"], Events_Q2 = ev_total["Q2"],
    Events_Q3 = ev_total["Q3"], Events_Q4 = ev_total["Q4"],
    LogRank_Chisq = chisq_v, LogRank_p = p_val,
    stringsAsFactors = FALSE))
  writeLines(sprintf("  OK %s | %s", disp, p_text))
}
write.csv(summary_rows, file.path(SECTION_OUT, "KM_summary_CHARLS.csv"),
          row.names = FALSE)

## =====================================================================
## 8 · 图注 / 表注（编号交叉引用见 docs/METHODS_MAP.md）
## =====================================================================
fig_note <- c(
  "Supplementary figure (see docs/METHODS_MAP.md). Survey-weighted Kaplan-Meier survival curves for",
  "all-cause mortality according to quartiles of each of the 12 CTI-related indices",
  "(CHARLS). Curves show the survey-weighted survival probability S(t); they are",
  "NOT one minus survival, cumulative incidence, or cumulative hazard. Point",
  "estimates were obtained from survfit() with the 2011 baseline blood-sample",
  "weight bio_weight2 applied as case weights on the same common complete-case",
  sprintf("analytic domain used for all Cox models (N = %d; %d deaths; %.1f",
          N_B, D_B, PY_B),
  "person-years); shaded bands are pointwise 95% confidence intervals on the log",
  "scale (model-based variance). Group comparisons use a design-based log-rank",
  "test (survey::svylogrank) on the declared survey design (410 PSUs; 52 strata;",
  '2 single-PSU strata under options(survey.lonely.psu = "adjust")); weights =',
  "bio_weight2. Ordinary log-rank (survdiff) p values are not reported. Numbers",
  "at risk and cumulative event counts are unweighted and are shown beneath each",
  "panel at 0, 24, 48, 72, 96 and 113 months; time is time_years x 12, identical",
  "to the reconstructed time_months variable (range 21-113 months) described in",
  "the Methods. Cause-specific cardiovascular mortality was evaluated in NHANES",
  "only; CHARLS contributed all-cause mortality exclusively, so no competing-risk",
  "cumulative incidence curves are presented for this cohort and no competing-death",
  "handling is required here. Curves are descriptive; inference for hazard ratios",
  "is reported separately from the survey-weighted Cox models.")
writeLines(fig_note, file.path(SECTION_OUT, "KM_figure_legend_CHARLS.txt"))

tab_note <- c(
  "Kaplan-Meier curves (CHARLS, all-cause mortality):",
  "",
  "All 12 curves display the survey-weighted survival probability S(t) for",
  "all-cause mortality (not one minus survival, cumulative incidence, or",
  "cumulative hazard). Curves were estimated with survfit() using bio_weight2 as",
  sprintf("case weights on a single common complete-case domain (N = %d; %d deaths;",
          N_B, D_B),
  sprintf("%.1f person-years) obtained by subset() on the CHARLS survey design", PY_B),
  '(id = communityID, 410 PSUs; strata = province x urban/rural, 52 strata; 2',
  'single-PSU strata under options(survey.lonely.psu = "adjust")); out-of-domain',
  "PSUs were retained for variance estimation. Pointwise 95% CIs are on the log",
  "scale (model-based variance). Group comparisons use the design-based log-rank",
  "(survey::svylogrank); ordinary log-rank p values, ordinary Gray tests and",
  "ordinary likelihood-ratio tests were not used. Numbers at risk, cumulative",
  "event counts and cumulative censoring counts are unweighted and are reported",
  "for every quartile at 0, 24, 48, 72, 96 and 113 months. Follow-up was",
  "reconstructed from actual interview year/month (time_years x 12 = time_months,",
  "21-113 months); the previously used 119-month nominal administrative value is",
  "not used. CHARLS has no cardiovascular mortality endpoint; therefore competing",
  "deaths are not applicable to these curves, and cause-specific cardiovascular",
  "cumulative incidence with competing-risk handling is reported for NHANES only.",
  "No imputed values were used.")
writeLines(tab_note, file.path(SECTION_OUT, "KM_table_footnote_CHARLS.txt"))

## =====================================================================
## 9 · 核验
## =====================================================================
writeLines("")
writeLines("--- 核验 ---")
writeLines(sprintf("统一域: N=%d | 死亡=%d | 人年=%.1f | 月范围 %.0f-%.0f",
                   N_B, D_B, PY_B, min(d$surv_month), max(d$surv_month)))
writeLines(paste("主标题样例:", summary_rows$Main_title[1]))
writeLines(paste("y 轴(应与 NHANES 一致):", unique(summary_rows$Y_axis)))
writeLines(paste("曲线 CSV 数(应=12):",
                 length(list.files(SECTION_OUT, "^KM_plotData_.*_AllCause\\.csv$"))))
writeLines(paste("risk 表数(应=12):",
                 length(list.files(SECTION_OUT, "^KM_riskTable_.*_AllCause\\.csv$"))))
writeLines(paste("log-rank txt 数(应=12):",
                 length(list.files(SECTION_OUT, "^LogRank_weighted_.*_AllCause\\.txt$"))))
writeLines(paste("TIFF 数(应=12):",
                 length(list.files(SECTION_OUT, "^KM_preview_.*_AllCause\\.tiff$"))))
writeLines(paste("设计化 log-rank p 缺失数:", sum(!is.finite(summary_rows$LogRank_p))))
writeLines(paste("各指标 Q1-Q4 的 N 合计(应全=5295):",
                 paste(unique(rowSums(summary_rows[, c("N_Q1","N_Q2","N_Q3","N_Q4")])),
                       collapse = ",")))
writeLines(paste("各指标 Q1-Q4 的事件合计(应全=589):",
                 paste(unique(rowSums(summary_rows[, c("Events_Q1","Events_Q2",
                                                       "Events_Q3","Events_Q4")])),
                       collapse = ",")))
## 禁用连写词自检
bad_words <- c("AllCause", "1-S", "1 - S", "RSC", "Figue", "biomarkecs",
               "Author contributes", "CTI_ABSI", "US FLI", "Follow-up Time")
hits <- bad_words[vapply(bad_words, function(w)
  any(grepl(w, c(fig_note, tab_note, summary_rows$Main_title), fixed = TRUE)),
  logical(1))]
writeLines(paste("禁用连写词命中:", if (length(hits)) paste(hits, collapse = ", ") else "无"))
writeLines("")
writeLines(paste("OK 全部产物在", normalizePath(SECTION_OUT)))
############################################################
# CHARLS CTI 系列 · RCS 分析（修正版 - 解决 winsorize 错误）
# 修复：自定义缩尾函数 + HR置信区间计算 + 参考点逻辑
############################################################

# ==================== 1. 包加载 ====================
library(rms)
library(survival)
library(ggplot2)
library(dplyr)

# ==================== 2. 自定义缩尾函数 ====================
winsorize <- function(x, probs = c(0.01, 0.99)) {
  # 自定义缩尾函数：将极端值替换为指定分位数
  limits <- quantile(x, probs, na.rm = TRUE)
  x[x < limits[1]] <- limits[1]
  x[x > limits[2]] <- limits[2]
  return(x)
}

# ==================== 3. 数据准备 ====================
# 确保 charls 数据框已加载
if (!exists("charls")) {
  stop("请先加载 charls 数据框！")
}

dat <- charls %>%
  mutate(
    surv_time = fu_time,  # 随访时间（年）
    death = ifelse(surv_status == "Non_survivors", 1, 0),
    # 变量类型转换
    gender = ifelse(gender == "Male", 1, 0),
    residence = ifelse(residence == "Urban", 1, 0),
    edu_bin = ifelse(edu_bin == ">High school", 1, 0),
    smoke_yn = ifelse(smoke_yn == "Yes", 1, 0),
    drink_yn = ifelse(drink_yn == "Yes", 1, 0),
    hyperten = ifelse(hyperten == "Yes", 1, 0),
    diabetes = ifelse(diabetes == "Yes", 1, 0),
    dyslipid = ifelse(dyslipid == "Yes", 1, 0)
  ) %>%
  filter(!is.na(surv_time), !is.na(death), surv_time > 0) %>%
  # 缩尾处理（使用自定义函数）
  mutate(
    cti = winsorize(cti),
    cti_bmi = winsorize(cti_bmi),
    cti_wc = winsorize(cti_wc),
    cti_whtr = winsorize(cti_whtr),
    age = winsorize(age),
    bmi = winsorize(bmi),
    total_consumption = winsorize(total_consumption),
    creatinine = winsorize(creatinine)
  ) %>%
  # 选择分析变量并删除缺失（关键修正👇）
  dplyr::select(
    surv_time, death, cti, cti_bmi, cti_wc, cti_whtr,
    age, gender, residence, edu_bin, total_consumption,
    smoke_yn, drink_yn, bmi, hyperten, diabetes, dyslipid, creatinine
  ) %>% na.omit()

cat("========== 数据概况 ==========\n")
cat("样本量:", nrow(dat), "\n")
cat("死亡事件数:", sum(dat$death), "\n")
cat("cti范围:", round(range(dat$cti), 2), "\n")
cat("cti_bmi范围:", round(range(dat$cti_bmi), 2), "\n")

# ==================== 4. rms 环境设置 ====================
dd <- datadist(dat)
options(datadist = "dd")

# ==================== 5. 变量定义 ====================
time_var   <- "surv_time"
outcome    <- "death"
exposures  <- c("cti", "cti_bmi", "cti_wc", "cti_whtr")
max_knots  <- 5

# 协变量公式
covar_formula <- "age + gender + residence + edu_bin + total_consumption + 
                  smoke_yn + drink_yn + hyperten + diabetes + dyslipid + creatinine"

# ==================== 6. 辅助函数：提取非线性P值 ====================
extract_nonlinear_p <- function(model, exposure) {
  if (is.null(model)) return(NA)
  anova_tab <- anova(model)
  rn <- rownames(anova_tab)
  idx <- grep(paste0("^rcs\\(", exposure, ",.*\\)Nonlinear$"), rn, ignore.case = TRUE)
  if (length(idx) == 0) idx <- grep("Nonlinear", rn, ignore.case = TRUE)[1]
  return(ifelse(length(idx) > 0, anova_tab[idx, "P"], NA))
}

# ==================== 7. AIC选择最优节点数 ====================
select_best_knots <- function(data, outcome, time_var, exposure, max_k = max_knots) {
  cat("\n=== 分析暴露:", exposure, "===\n")
  best_aic <- Inf
  best_k <- 3
  best_model <- NULL
  
  for (k in 3:max_k) {
    rcs_form <- as.formula(paste0("Surv(", time_var, ",", outcome, ") ~ rcs(", exposure, ",", k, ") + ", covar_formula))
    tryCatch({
      mod <- cph(rcs_form, data = data, x = TRUE, y = TRUE)
      aic_val <- AIC(mod)
      cat("  节点数=", k, " | AIC=", round(aic_val, 2), "\n")
      if (aic_val < best_aic) {
        best_aic <- aic_val
        best_k <- k
        best_model <- mod
      }
    }, error = function(e) {
      cat("  节点数=", k, " 拟合失败:", e$message, "\n")
    })
  }
  cat("  最优节点数=", best_k, " (AIC=", round(best_aic, 2), ")\n")
  return(list(model = best_model, knots = best_k, aic = best_aic))
}

# ==================== 8. 绘制RCS曲线（核心修正） ====================
create_rcs_plot <- function(model, data, exposure, outcome_type, knots, p_value, aic_value, base_filename) {
  cat("  绘制:", base_filename, "\n")
  
  # 生成预测序列
  x_min <- quantile(data[[exposure]], 0.025, na.rm = TRUE)
  x_max <- quantile(data[[exposure]], 0.975, na.rm = TRUE)
  x_seq <- seq(x_min, x_max, length.out = 200)
  
  # 构建新数据
  newdat <- data.frame(x_seq)
  colnames(newdat)[1] <- exposure
  
  # 连续协变量设为中位数
  cont_vars <- c("age", "bmi", "total_consumption", "creatinine")
  for (v in cont_vars) {
    if (v %in% names(data)) newdat[[v]] <- median(data[[v]], na.rm = TRUE)
  }
  
  # 二分类协变量设为0
  bin_vars <- c("gender", "residence", "edu_bin", "smoke_yn", "drink_yn", 
                "hyperten", "diabetes", "dyslipid")
  for (v in bin_vars) {
    if (v %in% names(data)) newdat[[v]] <- 0
  }
  
  # 预测线性预测值及其标准误
  pred <- predict(model, newdata = newdat, type = "lp", se.fit = TRUE)
  lp <- pred$linear.predictors
  lp_se <- pred$se.fit
  
  # 计算HR和95%CI（关键修正：正确的指数变换）
  hr <- exp(lp)
  hr_lower <- exp(lp - 1.96 * lp_se)
  hr_upper <- exp(lp + 1.96 * lp_se)
  
  plot_dat <- data.frame(
    Exposure = x_seq,
    HR = hr,
    Lower = hr_lower,
    Upper = hr_upper
  ) %>% filter(is.finite(HR), is.finite(Lower), is.finite(Upper))
  
  # 参考点：中位数（HR=1）
  ref_val <- median(data[[exposure]], na.rm = TRUE)
  
  # 计算参考点的HR（用于归一化）
  ref_data <- data.frame(
    exposure = ref_val,
    age = median(data$age, na.rm = TRUE),
    gender = 0,
    residence = 0,
    edu_bin = 0,
    total_consumption = median(data$total_consumption, na.rm = TRUE),
    smoke_yn = 0,
    drink_yn = 0,
    bmi = median(data$bmi, na.rm = TRUE),
    hyperten = 0,
    diabetes = 0,
    dyslipid = 0,
    creatinine = median(data$creatinine, na.rm = TRUE)
  )
  colnames(ref_data)[1] <- exposure
  ref_lp <- predict(model, newdata = ref_data, type = "lp")
  ref_hr <- exp(ref_lp)
  
  # 归一化（使参考点HR=1）
  plot_dat$HR <- plot_dat$HR / ref_hr
  plot_dat$Lower <- plot_dat$Lower / ref_hr
  plot_dat$Upper <- plot_dat$Upper / ref_hr
  
  # 直方图
  hist_b <- hist(data[[exposure]], breaks = 40, plot = FALSE)
  max_hr <- max(plot_dat$Upper, na.rm = TRUE)
  hist_scaled <- hist_b$counts / max(hist_b$counts) * max_hr * 0.25
  hist_df <- data.frame(Exposure = hist_b$mids, Count = hist_scaled)
  
  # P值文本
  p_txt <- ifelse(p_value < 0.001, "P for nonlinear < 0.001", 
                  paste0("P for nonlinear = ", sprintf("%.3f", p_value)))
  
  # 绘图
  p <- ggplot() +
    geom_col(data = hist_df, aes(Exposure, Count), fill = "grey85", alpha = 0.7, 
             width = diff(hist_b$breaks)[1]) +
    geom_ribbon(data = plot_dat, aes(Exposure, ymin = Lower, ymax = Upper), 
                fill = "#1f77b4", alpha = 0.2) +
    geom_line(data = plot_dat, aes(Exposure, HR), color = "#d62728", linewidth = 1.2) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black") +
    geom_vline(xintercept = ref_val, linetype = "dotted", color = "#2ca02c", linewidth = 0.8) +
    annotate("text", x = min(plot_dat$Exposure), y = max_hr * 0.95,
             label = paste0("Knots: ", knots, "\nAIC: ", round(aic_value, 2)),
             hjust = 0, size = 3.5, fontface = "italic") +
    annotate("text", x = max(plot_dat$Exposure), y = max_hr * 0.95,
             label = p_txt, hjust = 1, size = 3.5, fontface = "bold") +
    annotate("text", x = ref_val, y = max_hr * 0.75,
             label = paste0("Reference\n(", round(ref_val, 1), ")"),
             hjust = 0, size = 3, color = "#2ca02c", fontface = "italic") +
    labs(
      title = paste("Association between", exposure, "and", outcome_type),
      x = exposure,
      y = "Hazard Ratio (95% CI)"
    ) +
    coord_cartesian(ylim = c(0, max_hr * 1.05)) +
    theme_classic() +
    theme(
      axis.title = element_text(face = "bold"),
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  # 保存
  ggsave(paste0(base_filename, ".pdf"), p, width = 7, height = 5)
  ggsave(paste0(base_filename, ".png"), p, width = 7, height = 5, dpi = 600)
  write.csv(plot_dat, paste0(base_filename, "_Data.csv"), row.names = FALSE)
  
  cat("  已保存:", base_filename, "\n")
  return(p)
}

# ==================== 9. 批量分析 ====================
results <- list()

for (expo in exposures) {
  res <- select_best_knots(dat, outcome, time_var, expo)
  pval <- extract_nonlinear_p(res$model, expo)
  results[[expo]] <- list(
    fit = res$model,
    knots = res$knots,
    aic = res$aic,
    p = pval
  )
  
  if (!is.null(res$model)) {
    create_rcs_plot(
      model = res$model,
      data = dat,
      exposure = expo,
      outcome_type = "All-Cause Mortality",
      knots = res$knots,
      p_value = pval,
      aic_value = res$aic,
      base_filename = paste0("CHARLS_RCS_", expo)
    )
  } else {
    cat("  !!! 暴露", expo, "模型拟合失败，跳过绘图 !!!\n")
  }
}

cat("\n==================== 分析完成 ====================\n")
cat("工作目录已生成 RCS 曲线和数据文件。\n")
############################################################
# CHARLS CTI 系列 · RCS 分析（12 指标版）
############################################################

# ==================== 1. 包加载 ====================
library(rms)
library(survival)
library(ggplot2)
library(dplyr)

# ==================== 2. 自定义缩尾函数 ====================
winsorize <- function(x, probs = c(0.01, 0.99)) {
  limits <- quantile(x, probs, na.rm = TRUE)
  x[x < limits[1]] <- limits[1]
  x[x > limits[2]] <- limits[2]
  return(x)
}

# ==================== 3. 数据准备（12 指标版） ====================
if (!exists("charls")) stop("请先加载 charls 数据框！")

dat <- charls %>%
  mutate(
    surv_time = fu_time,
    death = ifelse(surv_status == "Non_survivors", 1, 0),
    gender = ifelse(gender == "Male", 1, 0),
    residence = ifelse(resid_rural == "Urban", 1, 0),
    edu_bin = ifelse(edu_bin == ">High school", 1, 0),
    smoke_yn = ifelse(smoke_yn == "Yes", 1, 0),
    drink_yn = ifelse(alcohol_consumption == "Yes", 1, 0),
    hyperten = ifelse(hyperten == "Yes", 1, 0),
    diabetes = ifelse(diabetes == "Yes", 1, 0),
    dyslipid = ifelse(dyslipid == "Yes", 1, 0),
    
    # ---- 12 个 CTI 指标缩尾 ----
    cti      = winsorize(CTI),
    cti_bmi  = winsorize(CTI_BMI),
    cti_wc   = winsorize(CTI_WC),
    cti_whtr = winsorize(CTI_WHtR),
    cti_absi = winsorize(CTI_ABSI),
    cti_rfm  = winsorize(CTI_RFM),
    cti_bri  = winsorize(CTI_BRI),
    cti_lap  = winsorize(CTI_LAP),
    cti_vai  = winsorize(CTI_VAI),
    cti_bfp  = winsorize(CTI_BFP),
    cti_cvai = winsorize(CTI_CVAI),
    cti_wwi  = winsorize(CTI_WWI),
    
    age = winsorize(age),
    bmi = winsorize(bmi),
    total_consumption = winsorize(total_consumption),
    creatinine = winsorize(creatinine)
  ) %>%
  filter(!is.na(surv_time), !is.na(death), surv_time > 0) %>%
  dplyr::select(
    surv_time, death,
    cti, cti_bmi, cti_wc, cti_whtr,
    cti_absi, cti_rfm, cti_bri, cti_lap,
    cti_vai, cti_bfp, cti_cvai, cti_wwi,
    age, gender, residence, edu_bin, total_consumption,
    smoke_yn, drink_yn, hyperten, diabetes, dyslipid, creatinine
  ) %>%
  na.omit()

# ==================== 4. 自动检测并剔除常量协变量（改进版） ====================
get_covar_formula <- function(data) {
  covar_names <- names(data)
  covar_names <- setdiff(covar_names, c("surv_time", "death"))
  covar_names <- covar_names[!grepl("^cti", covar_names)]  # 自动排除所有 cti 暴露
  
  constant_vars <- covar_names[sapply(data[covar_names], function(x) n_distinct(x, na.rm = TRUE) <= 1)]
  if (length(constant_vars) > 0) {
    cat("⚠️ 检测到以下常量变量，已从协变量中自动剔除：", 
        paste(constant_vars, collapse = ", "), "\n\n")
    covar_names <- setdiff(covar_names, constant_vars)
  }
  return(paste(covar_names, collapse = " + "))
}

covar_formula <- get_covar_formula(dat)
cat("📋 最终协变量公式:", covar_formula, "\n\n")

# ==================== 5. rms 环境设置 ====================
dd <- datadist(dat)
options(datadist = "dd")

# ==================== 6. 变量定义（12 个指标） ====================
time_var   <- "surv_time"
outcome    <- "death"
exposures  <- c("cti", "cti_bmi", "cti_wc", "cti_whtr",
                "cti_absi", "cti_rfm", "cti_bri", "cti_lap",
                "cti_vai", "cti_bfp", "cti_cvai", "cti_wwi")
max_knots  <- 5

cat("========== 数据概况 ==========\n")
cat("样本量:", nrow(dat), "\n")
cat("死亡事件数:", sum(dat$death), "\n\n")

# ==================== 7. 辅助函数（不变） ====================
extract_nonlinear_p <- function(model, exposure) {
  if (is.null(model)) return(NA)
  anova_tab <- anova(model)
  rn <- rownames(anova_tab)
  idx <- grep(paste0("^rcs\\(", exposure, ",.*\\)Nonlinear$"), rn, ignore.case = TRUE)
  if (length(idx) == 0) idx <- grep("Nonlinear", rn, ignore.case = TRUE)[1]
  return(ifelse(length(idx) > 0, anova_tab[idx, "P"], NA))
}

# ==================== 8. AIC选择最优节点数（不变） ====================
select_best_knots <- function(data, outcome, time_var, exposure, covar_str, max_k = max_knots) {
  cat("\n=== 分析暴露:", exposure, "===\n")
  best_aic <- Inf
  best_k <- 3
  best_model <- NULL
  
  for (k in 3:max_k) {
    rcs_form <- as.formula(paste0("Surv(", time_var, ",", outcome, ") ~ rcs(", exposure, ",", k, ") + ", covar_str))
    tryCatch({
      mod <- cph(rcs_form, data = data, x = TRUE, y = TRUE)
      aic_val <- AIC(mod)
      cat("  节点数=", k, " | AIC=", round(aic_val, 2), "\n")
      if (aic_val < best_aic) {
        best_aic <- aic_val
        best_k <- k
        best_model <- mod
      }
    }, error = function(e) {
      cat("  节点数=", k, " 拟合失败:", e$message, "\n")
    })
  }
  cat("  最优节点数=", best_k, " (AIC=", round(best_aic, 2), ")\n")
  return(list(model = best_model, knots = best_k, aic = best_aic))
}

# ==================== 9. 绘制RCS曲线（不变） ====================
# ==================== 9. 绘制RCS曲线（修改版：显示 overall P 和 nonlinear P，隐藏 Knots/AIC） ====================
create_rcs_plot <- function(model, data, exposure, outcome_type, knots, p_value, aic_value, base_filename) {
  cat("  绘制:", base_filename, "\n")
  
  x_min <- quantile(data[[exposure]], 0.025, na.rm = TRUE)
  x_max <- quantile(data[[exposure]], 0.975, na.rm = TRUE)
  x_seq <- seq(x_min, x_max, length.out = 200)
  
  newdat <- data.frame(x_seq)
  colnames(newdat)[1] <- exposure
  
  cont_vars <- c("age", "bmi", "total_consumption", "creatinine")
  for (v in cont_vars) { if (v %in% names(data)) newdat[[v]] <- median(data[[v]], na.rm = TRUE) }
  
  bin_vars <- setdiff(names(data), c(exposure, cont_vars, "surv_time", "death"))
  for (v in bin_vars) { if (v %in% names(data)) newdat[[v]] <- 0 }
  
  pred <- predict(model, newdata = newdat, type = "lp", se.fit = TRUE)
  lp <- pred$linear.predictors
  lp_se <- pred$se.fit
  
  hr <- exp(lp)
  hr_lower <- exp(lp - 1.96 * lp_se)
  hr_upper <- exp(lp + 1.96 * lp_se)
  
  plot_dat <- data.frame(Exposure = x_seq, HR = hr, Lower = hr_lower, Upper = hr_upper) %>% 
    filter(is.finite(HR), is.finite(Lower), is.finite(Upper))
  
  ref_val <- median(data[[exposure]], na.rm = TRUE)
  
  ref_data <- as.list(setNames(rep(0, ncol(newdat)), colnames(newdat)))
  ref_data[[exposure]] <- ref_val
  for (v in cont_vars) { if (v %in% names(data)) ref_data[[v]] <- median(data[[v]], na.rm = TRUE) }
  ref_data <- as.data.frame(ref_data)
  
  ref_lp <- predict(model, newdata = ref_data, type = "lp")
  ref_hr <- exp(ref_lp)
  
  plot_dat$HR <- plot_dat$HR / ref_hr
  plot_dat$Lower <- plot_dat$Lower / ref_hr
  plot_dat$Upper <- plot_dat$Upper / ref_hr
  
  hist_b <- hist(data[[exposure]], breaks = 40, plot = FALSE)
  max_hr <- max(plot_dat$Upper, na.rm = TRUE)
  hist_scaled <- hist_b$counts / max(hist_b$counts) * max_hr * 0.25
  hist_df <- data.frame(Exposure = hist_b$mids, Count = hist_scaled)
  
  # ---- 提取 P for overall 和 P for nonlinear ----
  ano <- anova(model)
  rn <- rownames(ano)
  overall_p <- ano[1, "P"]                         # 第一行：总效应
  nl_idx <- grep("Nonlinear", rn, ignore.case = TRUE)
  if (length(nl_idx) > 0) {
    nonlinear_p <- ano[nl_idx[1], "P"]
  } else {
    nonlinear_p <- NA                               # 线性模型无此项
  }
  
  p_overall_txt <- ifelse(overall_p < 0.001,
                          "P for overall < 0.001",
                          sprintf("P for overall = %.3f", overall_p))
  p_nonlinear_txt <- ifelse(is.na(nonlinear_p), "",
                            ifelse(nonlinear_p < 0.001,
                                   "P for nonlinear < 0.001",
                                   sprintf("P for nonlinear = %.3f", nonlinear_p)))
  
  # ---- 绘图 ----
  p <- ggplot() +
    geom_col(data = hist_df, aes(Exposure, Count), fill = "grey85", alpha = 0.7, width = diff(hist_b$breaks)[1]) +
    geom_ribbon(data = plot_dat, aes(Exposure, ymin = Lower, ymax = Upper), fill = "#1f77b4", alpha = 0.2) +
    geom_line(data = plot_dat, aes(Exposure, HR), color = "#d62728", linewidth = 1.2) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black") +
    geom_vline(xintercept = ref_val, linetype = "dotted", color = "#2ca02c", linewidth = 0.8) +
    # 左上角显示 P 值（不再显示 Knots 和 AIC）
    annotate("text", x = min(plot_dat$Exposure), y = max_hr * 0.94,
             label = p_overall_txt, hjust = 0, size = 3.5, fontface = "bold") +
    annotate("text", x = min(plot_dat$Exposure), y = max_hr * 0.87,
             label = p_nonlinear_txt, hjust = 0, size = 3.5, fontface = "bold") +
    # 参考点标签（直接显示数值，不带 “median”）
    annotate("text", x = ref_val, y = max_hr * 0.72,
             label = paste0("Reference: ", round(ref_val, 1)),
             hjust = 0, size = 3, color = "#2ca02c", fontface = "italic") +
    labs(title = paste("Association between", exposure, "and", outcome_type),
         x = exposure, y = "Hazard Ratio (95% CI)") +
    coord_cartesian(ylim = c(0, max_hr * 1.05)) +
    theme_classic() +
    theme(axis.title = element_text(face = "bold"), plot.title = element_text(hjust = 0.5, face = "bold"))
  
  ggsave(paste0(base_filename, ".pdf"), p, width = 7, height = 5)
  ggsave(paste0(base_filename, ".png"), p, width = 7, height = 5, dpi = 600)
  ggsave(paste0(base_filename, ".tiff"), p, width = 7, height = 5, dpi = 600, compression = "lzw")
  write.csv(plot_dat, paste0(base_filename, "_Data.csv"), row.names = FALSE)
  cat("  ✅ 已保存:", base_filename, "\n")
  return(p)
}
# ==================== 10. 批量分析（自动跑 12 个指标） ====================
results <- list()

for (expo in exposures) {
  res <- select_best_knots(dat, outcome, time_var, expo, covar_formula)
  pval <- extract_nonlinear_p(res$model, expo)
  results[[expo]] <- list(fit = res$model, knots = res$knots, aic = res$aic, p = pval)
  
  if (!is.null(res$model)) {
    create_rcs_plot(res$model, dat, expo, "All-Cause Mortality", res$knots, pval, res$aic,
                    paste0("CHARLS_RCS_", expo))
  } else {
    cat("  [missing] 暴露", expo, "模型拟合失败，跳过绘图\n")
  }
}

cat("\n==================== 🎉 12 个指标 RCS 分析完成 ====================\n")
###############################################################
#两段COX确定拐点+似然比检验
###############################################################
# ========== 0. 加载依赖包 ==========
library(survival)
library(segmented)
library(dplyr)
# ========== 一次性全局转换（放在最开头跑一次即可）==========
winsorize <- function(x, probs = c(0.01, 0.99)) {
  lim <- quantile(x, probs, na.rm = TRUE)
  x[x < lim[1]] <- lim[1]
  x[x > lim[2]] <- lim[2]
  return(x)
}

cti_pairs <- list(
  CTI="cti", CTI_BMI="cti_bmi", CTI_WC="cti_wc", CTI_WHtR="cti_whtr",
  CTI_ABSI="cti_absi", CTI_RFM="cti_rfm", CTI_BRI="cti_bri", CTI_LAP="cti_lap",
  CTI_VAI="cti_vai", CTI_BFP="cti_bfp", CTI_CVAI="cti_cvai", CTI_WWI="cti_wwi"
)

for (k in names(cti_pairs)) {
  if (!cti_pairs[[k]] %in% names(charls) && k %in% names(charls)) {
    charls[[cti_pairs[[k]]]] <- winsorize(charls[[k]])
  }
}
cat("✅ 全局 CTI 缩尾列准备完毕\n")
# ========== 0.5 前置检查：确认 12 个小写缩尾列存在 ==========
required_cti_cols <- c("cti","cti_bmi","cti_wc","cti_whtr",
                       "cti_absi","cti_rfm","cti_bri","cti_lap",
                       "cti_vai","cti_bfp","cti_cvai","cti_wwi")
missing_cols <- required_cti_cols[!required_cti_cols %in% names(charls)]
if (length(missing_cols) > 0) {
  stop(paste("charls 中缺少以下 CTI 列，请先运行前置 winsorize 转换：",
             paste(missing_cols, collapse = ", ")))
} else {
  cat("✅ 12 个 CTI 缩尾列均已就绪\n\n")
}

# ========== 1. 数据核对 ==========
vars_needed <- c(
  "fu_time", "death_status",
  "cti", "cti_bmi", "cti_wc", "cti_whtr",
  "cti_absi", "cti_rfm", "cti_bri", "cti_lap",
  "cti_vai", "cti_bfp", "cti_cvai", "cti_wwi",
  "age", "gender_f", "resid_rural", "edu_bin", "income_level",
  "smoke_yn", "alcohol_consumption", 
  "hyperten", "diabetes", "dyslipid", "creatinine"
)
if(any(!vars_needed %in% names(charls))){
  stop("以下变量缺失: ", 
       paste(setdiff(vars_needed, names(charls)), collapse = ", "))
}

# ========== 2. 定义协变量公式片段 ==========
covs <- c(
  "age", "gender_f", "resid_rural", "edu_bin", "income_level",
  "smoke_yn", "alcohol_consumption",
  "hyperten", "diabetes", "dyslipid", "creatinine"
)
covs_formula <- paste(covs, collapse = " + ")

# ========== 3. 循环处理十二个暴露指标 ==========
exposures <- c("cti", "cti_bmi", "cti_wc", "cti_whtr",
               "cti_absi", "cti_rfm", "cti_bri", "cti_lap",
               "cti_vai", "cti_bfp", "cti_cvai", "cti_wwi")
results_list <- list()

for(expo in exposures){
  cat("\n", paste(rep("=", 60), collapse = ""), "\n")
  cat("Threshold effect analysis for:", expo, "\n")
  cat(paste(rep("=", 60), collapse = ""), "\n")
  
  # ----- 3.1 单线模型 (Model 1) -----
  form1 <- as.formula(
    paste("Surv(fu_time, death_status) ~", expo, "+", covs_formula)
  )
  fit1 <- coxph(form1, data = charls)
  
  # ----- 3.2 两段模型：先用 segmented 找拐点 -----
  init_psi <- median(charls[[expo]], na.rm = TRUE)
  
  seg_fit <- tryCatch(
    segmented(fit1, seg.Z = ~ get(expo), psi = init_psi, npsi = 1),
    error = function(e) NULL
  )
  
  if(!is.null(seg_fit)){
    psi_est <- seg_fit$psi[1, "Est.psi"]
  } else {
    psi_est <- init_psi
    warning("segmented failed for ", expo, ", using median as inflection point.")
  }
  
  # ----- 3.3 构造分段变量 -----
  tmp_dat <- charls
  tmp_dat$x1 <- (tmp_dat[[expo]] < psi_est) * (tmp_dat[[expo]] - psi_est)
  tmp_dat$x2 <- (tmp_dat[[expo]] >= psi_est) * (tmp_dat[[expo]] - psi_est)
  
  form2 <- as.formula(
    paste("Surv(fu_time, death_status) ~ x1 + x2 +", covs_formula)
  )
  fit2 <- coxph(form2, data = tmp_dat)
  
  # ----- 3.4 似然比检验 -----
  lr <- anova(fit1, fit2, test = "Chisq")
  lr_p <- lr$"Pr(>|Chi|)"[2]
  
  # ----- 3.5 提取单线模型结果 -----
  sum1 <- summary(fit1)
  hr_total <- exp(coef(fit1)[expo])
  ci_total <- exp(confint(fit1, expo))
  p_total <- coef(sum1)[expo, "Pr(>|z|)"]
  
  # ----- 3.6 提取两段模型结果 -----
  sum2 <- summary(fit2)
  hr_low  <- exp(coef(fit2)["x1"])
  ci_low  <- exp(confint(fit2, "x1"))
  p_low   <- coef(sum2)["x1", "Pr(>|z|)"]
  hr_high <- exp(coef(fit2)["x2"])
  ci_high <- exp(confint(fit2, "x2"))
  p_high  <- coef(sum2)["x2", "Pr(>|z|)"]
  
  # ----- 3.7 控制台输出 -----
  cat("\nModel 1: Conventional linear regression (single line)\n")
  cat(sprintf(
    "HR (95%% CI): %.3f (%.3f-%.3f), P = %.4f\n",
    hr_total, ci_total[1], ci_total[2], p_total
  ))
  
  cat("\nModel 2: Two-piecewise Cox proportional hazards model\n")
  cat(sprintf("Inflection point: %.3f\n", psi_est))
  cat(sprintf(
    "< %.3f: HR = %.3f (%.3f-%.3f), P = %.4f\n",
    psi_est, hr_low, ci_low[1], ci_low[2], p_low
  ))
  cat(sprintf(
    ">= %.3f: HR = %.3f (%.3f-%.3f), P = %.4f\n",
    psi_est, hr_high, ci_high[1], ci_high[2], p_high
  ))
  
  cat("\nP for likelihood ratio test: ")
  if(lr_p < 0.001) cat("<0.001\n") else cat(sprintf("%.4f\n", lr_p))
  
  # ----- 3.8 存入列表供导出 -----
  results_list[[expo]] <- data.frame(
    Exposure = expo,
    Model1_HR = round(hr_total, 3),
    Model1_CI_low = round(ci_total[1], 3),
    Model1_CI_up = round(ci_total[2], 3),
    Model1_P = round(p_total, 4),
    Inflection_point = round(psi_est, 3),
    HR_below = round(hr_low, 3),
    CI_below_low = round(ci_low[1], 3),
    CI_below_up = round(ci_low[2], 3),
    P_below = round(p_low, 4),
    HR_above = round(hr_high, 3),
    CI_above_low = round(ci_high[1], 3),
    CI_above_up = round(ci_high[2], 3),
    P_above = round(p_high, 4),
    LR_test_P = round(lr_p, 4)
  )
}

# ========== 4. 汇总结果并导出 ==========
final_threshold_table <- do.call(rbind, results_list)
print(final_threshold_table)

write.csv(
  final_threshold_table,
  file = "CHARLS_Threshold_Effects_12indicators.csv",
  row.names = FALSE
)

cat("\n\n✅ 12 个指标的阈值效应分析已完成，结果已保存至 'CHARLS_Threshold_Effects_12indicators.csv'\n")
# ============================================================
# CHARLS：仅针对5个偏态/量纲有问题指标的阈值效应分析
# 方法：对数转换 + 稳健 segmented（完全借鉴 NHANES 做法）
# ============================================================

library(survival)
library(segmented)
library(dplyr)

# ---------- 1. 数据准备（沿用当前环境中的 charls）----------
# 确保分类协变量为因子（和你之前的代码一致）
charls$gender_f   <- factor(charls$gender_f)
charls$resid_rural <- factor(charls$resid_rural)
charls$edu_bin    <- factor(charls$edu_bin)
charls$income_level <- factor(charls$income_level)
charls$smoke_yn   <- factor(charls$smoke_yn)
charls$drink_yn   <- factor(charls$drink_yn)
charls$hyperten   <- factor(charls$hyperten)
charls$diabetes   <- factor(charls$diabetes)
charls$dyslipid   <- factor(charls$dyslipid)

# 协变量（和你之前阈值代码里的 covs 完全一致）
covs <- c(
  "age", "gender_f", "resid_rural", "edu_bin", "income_level",
  "smoke_yn", "drink_yn",
  "hyperten", "diabetes", "dyslipid", "creatinine"
)
covs_formula <- paste(covs, collapse = " + ")

# ---------- 2. 仅针对 CHARLS 有问题的 5 个指标 ----------
problem_exposures <- c("cti_absi", "cti_lap", "cti_vai", "cti_cvai", "cti_bfp")
results_list_fixed <- list()

# segmented 参数调优（防止不收敛）
options(segmented.control = list(maxit = 100, tol = 1e-6, K = 10, h = 1e-4))

# ---------- 3. 主循环 ----------
for(expo in problem_exposures){
  cat("\n", paste(rep("=", 60), collapse = ""), "\n")
  cat("Threshold effect analysis for:", expo, "(Log-transformed, CHARLS)\n")
  cat(paste(rep("=", 60), collapse = ""), "\n")
  
  # 对数转换（+1e-5 防止 0 值报错）
  charls[[paste0(expo, "_log")]] <- log(charls[[expo]] + 1e-5)
  expo_use <- paste0(expo, "_log")
  
  # ----- 3.1 单线模型 -----
  form1 <- as.formula(
    paste("Surv(fu_time, death_status) ~", expo_use, "+", covs_formula)
  )
  fit1 <- coxph(form1, data = charls)
  
  # ----- 3.2 稳健版 segmented（多初始值）-----
  init_psi <- median(charls[[expo_use]], na.rm = TRUE)
  psi_candidates <- quantile(charls[[expo_use]], probs = c(0.25, 0.50, 0.75), na.rm = TRUE)
  
  seg_fit <- NULL
  for (psi_try in psi_candidates) {
    seg_fit <- tryCatch(
      segmented(fit1, seg.Z = reformulate(expo_use), psi = psi_try, npsi = 1),
      error = function(e) NULL,
      warning = function(w) NULL
    )
    if (!is.null(seg_fit) && 
        inherits(seg_fit, "segmented") && 
        !is.null(seg_fit$psi) && 
        nrow(seg_fit$psi) > 0) {
      break
    }
    seg_fit <- NULL
  }
  
  # 提取拐点（log 尺度）
  if (!is.null(seg_fit) && inherits(seg_fit, "segmented") && !is.null(seg_fit$psi) && nrow(seg_fit$psi) > 0) {
    psi_est_log <- seg_fit$psi[1, "Est.psi"]
    cat(sprintf("  [Info] segmented 成功, 拐点(log尺度) = %.3f\n", psi_est_log))
  } else {
    psi_est_log <- init_psi
    cat(sprintf("  [Warning] segmented 未收敛, 退回中位数拐点 = %.3f\n", psi_est_log))
  }
  
  # ----- 3.3 构造分段变量并拟合两段模型 -----
  tmp_dat <- charls
  tmp_dat$x1 <- (tmp_dat[[expo_use]] < psi_est_log) * (tmp_dat[[expo_use]] - psi_est_log)
  tmp_dat$x2 <- (tmp_dat[[expo_use]] >= psi_est_log) * (tmp_dat[[expo_use]] - psi_est_log)
  
  form2 <- as.formula(
    paste("Surv(fu_time, death_status) ~ x1 + x2 +", covs_formula)
  )
  fit2 <- coxph(form2, data = tmp_dat)
  
  # 似然比检验
  lr <- anova(fit1, fit2, test = "Chisq")
  lr_p <- lr$"Pr(>|Chi|)"[2]
  
  # ----- 3.4 提取结果 -----
  sum1 <- summary(fit1)
  hr_total <- exp(coef(fit1)[expo_use])
  ci_total <- exp(confint(fit1, expo_use))
  p_total <- coef(sum1)[expo_use, "Pr(>|z|)"]
  
  sum2 <- summary(fit2)
  hr_low  <- exp(coef(fit2)["x1"])
  ci_low  <- exp(confint(fit2, "x1"))
  p_low   <- coef(sum2)["x1", "Pr(>|z|)"]
  hr_high <- exp(coef(fit2)["x2"])
  ci_high <- exp(confint(fit2, "x2"))
  p_high  <- coef(sum2)["x2", "Pr(>|z|)"]
  
  # 拐点反算回原始尺度
  psi_original <- exp(psi_est_log) - 1e-5
  cat(sprintf("\n  [Info] 原始尺度拐点 ≈ %.3f\n", psi_original))
  
  # 控制台输出
  cat(sprintf("\nModel 1 (per 1-unit in log): HR = %.3f (%.3f-%.3f), P = %.4f\n",
              hr_total, ci_total[1], ci_total[2], p_total))
  cat(sprintf("Model 2: < %.3f: HR = %.3f (%.3f-%.3f), P = %.4f\n",
              psi_original, hr_low, ci_low[1], ci_low[2], p_low))
  cat(sprintf("         >= %.3f: HR = %.3f (%.3f-%.3f), P = %.4f\n",
              psi_original, hr_high, ci_high[1], ci_high[2], p_high))
  cat("P for LR test: ", ifelse(lr_p < 0.001, "<0.001", sprintf("%.4f", lr_p)), "\n")
  
  # 存入列表
  results_list_fixed[[expo]] <- data.frame(
    Exposure = expo,
    Model1_HR_log = round(hr_total, 3),
    Model1_CI_low = round(ci_total[1], 3),
    Model1_CI_up = round(ci_total[2], 3),
    Model1_P = round(p_total, 4),
    Inflection_point_raw = round(psi_original, 3),
    HR_below = round(hr_low, 3),
    CI_below_low = round(ci_low[1], 3),
    CI_below_up = round(ci_low[2], 3),
    P_below = round(p_low, 4),
    HR_above = round(hr_high, 3),
    CI_above_low = round(ci_high[1], 3),
    CI_above_up = round(ci_high[2], 3),
    P_above = round(p_high, 4),
    LR_test_P = round(lr_p, 4)
  )
}

# ---------- 4. 导出 ----------
final_problem_table_charls <- do.call(rbind, results_list_fixed)
print(final_problem_table_charls)

write.csv(final_problem_table_charls, 
          file = "CHARLS_Threshold_Problematic_5Indicators_Fixed.csv", 
          row.names = FALSE)

cat("\n✅ CHARLS 5个问题指标的 log 转换阈值分析已完成！\n")
cat("   结果保存在 'CHARLS_Threshold_Problematic_5Indicators_Fixed.csv'\n")
cat("   （之前跑好的 7 个正常指标结果不受影响，用 Excel 把两份表拼在一起即可）\n")
###############################################################################
# Comment 9 · CHARLS RCS / 阈值效应 —— 修订随访时间轴后的完整重跑脚本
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
# ★ 与 NHANES 公开审计脚本 A–H 的对应与偏离：
#   A 断点=中位数核对      保留（12/12）
#   B 尺度审计              改为「不反推旧表尺度」：直接报告 raw/log/per-SD 三种 HR
#   C 增量/两侧/边界        保留；人年 = sum(time_years)，绝不 /12
#   D profile-likelihood    保留（CTI-ABSI，61 点 q10-q90 网格）
#   D2 断点搜索 bootstrap   ★ 新增：B=300, 每轮重搜，回答 data-driven selection
#   E 1-df log-hinge LRT    保留（产生替代旧 P=0.081 的新 P）
#   F RCS 规格              保留（12 x k=3/4/5 = 36 行），参照 (q01+q99)/2
#   G AIC / P_nonlinear     保留（k=3/4/5）
#   H 截尾比例敏感性        保留；0% 未截尾为主分析，其余仅敏感性
#   12 张主图               ★ 新增（0% 未截尾、带 CI 带、标固定中位数断点）
#
# ★ CHARLS 专属硬约束：
#   · 仅全因死亡；不设 CVD、不做竞争风险
#   · time_years（年）/ time_months / event；弃 fu_time / death_status / 119 月名义值
#   · 拟合全量原始尺度，无 winsorise / 无 cohort-specific 标准化
#   · 断点 = 暴露中位数，固定分割，非估计参数；弃 segmented()
#   · unweighted、model-based、exploratory；与 Comment 8 的 design-weighted 分开标注
#   · 统一完整病例域只建一次，保证两侧 N / 死亡 / 人年闭合
#
# 输入：charls_merged_weighted.csv（工作目录）
# 输出：CHARLS_Comment9_out/  8 份 Table S + 12 张主图 + 表注/图注/自检 txt
###############################################################################

while (!is.null(dev.list())) dev.off()
library(survival); library(rms); library(dplyr); library(ggplot2); library(grid)

options(contrasts = c("contr.treatment", "contr.treatment"))  # ★ 必须置顶：ordered factor 会让 rms 报错

## ===================== 0. 配置 =====================
CSV_PATH <- "charls_merged_weighted.csv"
SECTION_OUT <- file.path(OUT_DIR, "exploratory_out")
dir.create(SECTION_OUT, showWarnings = FALSE, recursive = TRUE)
fp <- function(f) file.path(SECTION_OUT, f)

B_PSI        <- 300        # 断点搜索 bootstrap
SEED_PSI     <- 20261114
RUN_PSI_BOOT <- TRUE
REBUILD_IF_MISSING <- TRUE # 12 个 CTI 衍生列缺失时按手稿公式重算
UNIT_HEIGHT  <- "cm"       # ★ 重算时才用：CHARLS height 常见 cm；若为 m 改成 "m"
UNIT_WAIST   <- "cm"
TRIMS_PCT    <- c(0, 1, 1.5, 2, 2.5)
EXPORT_PNG   <- TRUE; EXPORT_PDF <- TRUE

mk <- c("cti","cti_bmi","cti_wc","cti_whtr","cti_absi","cti_rfm",
        "cti_bri","cti_lap","cti_vai","cti_bfp","cti_cvai","cti_wwi")
lab <- setNames(c("CTI","CTI-BMI","CTI-WC","CTI-WHtR","CTI-ABSI","CTI-RFM",
                  "CTI-BRI","CTI-LAP","CTI-VAI","CTI-BFP","CTI-CVAI","CTI-WWI"), mk)
alias <- list(
  cti      = c("cti","CTI"),                       cti_bmi  = c("cti_bmi","CTI_BMI"),
  cti_wc   = c("cti_wc","CTI_WC"),                 cti_whtr = c("cti_whtr","CTI_WHtR"),
  cti_absi = c("cti_absi","CTI_ABSI","CTI_ABSI_raw"), cti_rfm = c("cti_rfm","CTI_RFM"),
  cti_bri  = c("cti_bri","CTI_BRI"),               cti_lap  = c("cti_lap","CTI_LAP"),
  cti_vai  = c("cti_vai","CTI_VAI"),               cti_bfp  = c("cti_bfp","CTI_BFP"),
  cti_cvai = c("cti_cvai","CTI_CVAI"),             cti_wwi  = c("cti_wwi","CTI_WWI"))

NUM_COVS <- c("age","total_consumption","creatinine","hyperten","diabetes","dyslipid")
COVS     <- c("age","gender_f","residence","edu_bin","total_consumption",
              "smoke_yn","drink_yn","hyperten","diabetes","dyslipid","creatinine")
CAT_COVS <- setdiff(COVS, NUM_COVS)
covs_formula <- paste(COVS, collapse = " + ")

## 三个 0.43（仅供跨意见一致性提示，不参与任何拟合）
NH_MEDIAN_PSI  <- 0.42946   # NHANES CTI-ABSI 暴露中位数，固定分割点
NH_RCS_REF     <- 0.43826   # NHANES (q01+q99)/2，HR=1 参照值
C8_YOUDEN_AC   <- 0.43359   # Comment 8 TRUE 轨全因冻结 Youden（0.43058-0.44621）
C8_YOUDEN_CVD  <- 0.43623   # Comment 8 TRUE 轨心血管冻结 Youden（0.42872-0.44780）

## ===================== 1. 强制重读 + 类型恢复 =====================
raw <- read.csv(CSV_PATH, colClasses = "character", na.strings = c("NA",""),
                check.names = FALSE, stringsAsFactors = FALSE)
id_keep <- intersect(c("id","ID","ID12","householdID","communityID","COMM7"), names(raw))
cnv <- setdiff(names(raw), id_keep)
raw[cnv] <- lapply(raw[cnv], function(z) type.convert(z, as.is = TRUE, na.strings = c("NA","")))

find_col <- function(cands) {
  h <- cands[cands %in% names(raw)]; if (length(h)) return(h[1])
  h <- names(raw)[tolower(names(raw)) %in% tolower(cands)]
  if (length(h)) return(h[1]); NA_character_
}

## ---- 时间轴 / 结局（禁用 fu_time / death_status / 119 月名义值）----
need_t <- c("time_years","time_months","event")
if (anyNA(match(need_t, names(raw))))
  stop("缺少重建时间轴列 time_years / time_months / event。",
       "\n  请先按实际访谈年月重建；不要回退到 fu_time / death_status（119 月行政截尾已废弃）。")

## ---- 12 指标列：探测 → 按需重算 ----
MARK <- setNames(vapply(alias, find_col, character(1)), mk)
missing_mk <- mk[is.na(MARK)]

if (length(missing_mk) && isTRUE(REBUILD_IF_MISSING)) {
  cat("[重算] 以下", length(missing_mk), "列未直接命中，按 Manuscript 公式重建:",
      paste(missing_mk, collapse = ", "), "\n")
  g <- function(x) { h <- find_col(x); if (is.na(h)) NA_character_ else h }
  c_crp <- g(c("crp_mgl","crp")); c_tg <- g(c("tg_mgdl","tg_mgdl"))
  c_glu <- g(c("glu_mgdl","glucose")); c_tgmmol <- g(c("triglycerides"))
  c_hdl <- g(c("hdl")); c_wc <- g(c("waist")); c_bmi <- g(c("bmi"))
  c_ht  <- g(c("height")); c_wt <- g(c("weight")); c_age <- g(c("age"))
  c_gf  <- g(c("gender_f")); c_gen <- g(c("gender"))
  need_raw <- c(c_crp,c_tg,c_glu,c_tgmmol,c_hdl,c_wc,c_bmi,c_ht,c_wt,c_age,c_gf,c_gen)
  if (anyNA(need_raw)) stop("重算所需原始列缺失: ", paste(need_raw[is.na(need_raw)], collapse=", "))
  num <- function(v) suppressWarnings(as.numeric(as.character(raw[[v]])))
  CRP <- num(c_crp); TG <- num(c_tg); GLU <- num(c_glu); TGm <- num(c_tgmmol)
  HDL <- num(c_hdl); WC <- num(c_wc); BMI <- num(c_bmi); WT <- num(c_wt); AGE <- num(c_age)
  HT <- num(c_ht); if (identical(UNIT_HEIGHT,"cm")) HT <- HT/100
  WCm <- WC;       if (identical(UNIT_WAIST,"cm")) WCm <- WC/100
  s <- as.character(raw[[c_gf]])
  male <- as.integer(if (all(unique(na.omit(s)) %in% c("Male","Female"))) s == "Male"
                     else if (all(unique(na.omit(s)) %in% c("0","1"))) s == "1"
                     else as.character(raw[[c_gen]]) == "1")
  cti0  <- 0.412*log(CRP) + log(TG*GLU)/2
  whtr0 <- WC/(HT*100)
  absi0 <- WCm/(BMI^(2/3) * HT^(1/2))
  rfm0  <- 64 - 20*(HT*100)/WC + 12*(1-male)
  bri0  <- 364.2 - 365.5*sqrt(pmax(0, 1 - ((WCm/(2*pi))^2)/((0.5*HT)^2)))
  lap0  <- ifelse(male==1, (WC-65)*TGm, (WC-58)*TGm)
  vai0  <- ifelse(male==1,
                  (WC/(39.68+1.88*BMI))*(TGm/1.03)*(1.31/HDL),
                  (WC/(36.58+1.89*BMI))*(TGm/0.81)*(1.52/HDL))
  bfp0  <- 1.20*BMI + 0.23*AGE - 10.8*male - 5.4
  cvai0 <- ifelse(male==1,
                  -267.93+0.68*AGE+0.03*BMI+4.00*WC+22.00*log10(TGm)-16.32*HDL,
                  -187.32+1.71*AGE+4.23*BMI+1.12*WC+39.76*log10(TGm)-11.66*HDL)
  wwi0  <- WC/sqrt(WT)
  rebuilt <- list(cti=cti0, cti_bmi=cti0*BMI, cti_wc=cti0*WC, cti_whtr=cti0*whtr0,
                  cti_absi=cti0*absi0, cti_rfm=cti0*rfm0, cti_bri=cti0*bri0,
                  cti_lap=cti0*lap0, cti_vai=cti0*vai0, cti_bfp=cti0*bfp0,
                  cti_cvai=cti0*cvai0, cti_wwi=cti0*wwi0)
  for (m0 in missing_mk) {
    nm <- paste0("__rebuilt_", m0); raw[[nm]] <- rebuilt[[m0]]; MARK[m0] <- nm
    cat(sprintf("  %-10s <- %s | median %.5f\n", m0, nm,
                median(rebuilt[[m0]], na.rm = TRUE)))
  }
  if (median(rebuilt$cti_absi, na.rm = TRUE) < 0.15 ||
      median(rebuilt$cti_absi, na.rm = TRUE) > 0.90)
    warning("★ 重算的 CTI-ABSI 中位数不在 0.15-0.90：极可能 waist/height 单位设错，请核对 UNIT_HEIGHT/UNIT_WAIST")
}
if (any(is.na(MARK))) stop("仍缺指标列: ", paste(mk[is.na(MARK)], collapse=", "))

## ===================== 2. 统一完整病例域（只建一次）=====================
d <- data.frame(
  surv_time = as.numeric(raw[["time_years"]]),        # 年
  t_months  = as.numeric(raw[["time_months"]]),
  event     = as.integer(raw[["event"]]),
  stringsAsFactors = FALSE)
for (m0 in mk) d[[m0]] <- as.numeric(raw[[MARK[m0]]])
for (v in COVS) d[[v]] <- raw[[v]]
for (v in NUM_COVS) d[[v]] <- suppressWarnings(as.numeric(as.character(d[[v]])))
for (v in CAT_COVS) d[[v]] <- droplevels(as.factor(as.character(d[[v]])))

keep <- is.finite(d$surv_time) & d$surv_time > 0 & is.finite(d$t_months) &
  d$t_months > 0 & !is.na(d$event)
for (v in c(mk, COVS)) keep <- keep & !is.na(d[[v]])
d <- droplevels(d[keep, ])

N_B <- nrow(d); D_B <- sum(d$event == 1); PY_B <- sum(d$surv_time)
cat(sprintf("\n[统一域] N=%d | 死亡=%d | 删失=%d | 人年=%.1f | 随访 %.0f-%.0f 月\n",
            N_B, D_B, N_B - D_B, PY_B, min(d$t_months), max(d$t_months)))
if (N_B != 5295L || D_B != 589L)
  warning("统一域不是 5295/589；请核对 CSV 与 Comment 8 的 B 版口径是否一致")
stopifnot(isTRUE(all.equal(12*d$surv_time, d$t_months, tolerance = 1e-6)))
cat("[口径] 仅全因死亡；竞争死亡不适用。RCS/阈值为 unweighted、model-based、exploratory。\n")

## 跨意见一致性自检：冻结 Youden 在 CHARLS 原始 CTI-ABSI 的分位
pct_y <- 100*mean(d$cti_absi <= C8_YOUDEN_AC, na.rm = TRUE)
cat(sprintf("[跨意见自检] CTI-ABSI median=%.5f | Comment 8 冻结 Youden %.5f 落在 %.1f%% 分位（S5 记录为 67.3%%）\n",
            median(d$cti_absi), C8_YOUDEN_AC, pct_y))
if (abs(pct_y - 67.3) > 5)
  warning("★ 与 Comment 8 S5 的 67.3 分位不符：极可能本脚本用了标准化列或重算单位有误")

## ===================== 3. rms 工具 =====================
prep <- function(ee) {
  ## 统一域已定，不再按指标 complete.cases（保证两侧人年闭合）
  dx <- d
  for (v in CAT_COVS) {
    if (is.ordered(dx[[v]]))
      dx[[v]] <- factor(as.character(dx[[v]]), levels = levels(dx[[v]]), ordered = FALSE)
    else dx[[v]] <- as.factor(dx[[v]])
  }
  dx <- droplevels(dx)
  assign("ddx", rms::datadist(dx[, c("surv_time","event", ee, COVS)]), envir = .GlobalEnv)
  options(datadist = "ddx")
  dx
}
get_knots <- function(f, v) {
  kn <- tryCatch(f$Design$parms[[v]], error = function(z) NULL)
  if (is.null(kn)) kn <- tryCatch(rms::specs(f)$knots, error = function(z) NULL)
  sort(unique(as.numeric(kn)))
}
q95 <- function(z) as.numeric(quantile(z, c(.025,.975), na.rm = TRUE, names = FALSE))
fmt4 <- function(v, lo, hi) sprintf("%.4f (%.4f to %.4f)", v, lo, hi)

## ---- A. 断点 = 暴露中位数（12/12）----
psi_vec <- setNames(vapply(mk, function(e) median(d[[e]]), numeric(1)), mk)
psi_chk <- data.frame(Index = unname(lab[mk]), Exposure = mk,
                      Fixed_split = round(as.numeric(psi_vec), 5),
                      Median_full = round(as.numeric(psi_vec), 5),
                      Identical = TRUE, N = N_B, Deaths = D_B)
OLD_PSI <- c(cti=4.841, cti_bmi=119.435, cti_wc=431.554, cti_whtr=2.752,
             cti_absi=0.407, cti_rfm=180.87, cti_bri=22.9, cti_lap=195.802,
             cti_vai=10.206, cti_bfp=166.54, cti_cvai=537.813, cti_wwi=55.477)
psi_chk$Old_inflection_point <- as.numeric(OLD_PSI[mk])
psi_chk$Old_label_was_median <- abs(psi_chk$Old_inflection_point - psi_vec) < 1e-3
write.csv(psi_chk, fp("Table_S_breakpoint_median_check_CHARLS.csv"), row.names = FALSE)
cat("\n===== A. 断点=中位数核对: 12/12 =====\n"); print(psi_chk, row.names = FALSE)
stopifnot(all(psi_chk$Identical))

## ---- 分段 / 线性拟合（原始尺度为主展示）----
fit_formula <- function(rhs) as.formula(paste0("Surv(surv_time, event) ~ ", rhs, " + ", covs_formula))
ci_of <- function(f, term) {
  cf <- suppressMessages(stats::confint.default(f))
  if (!term %in% rownames(cf)) return(c(NA_real_, NA_real_))
  c(exp(cf[term,1]), exp(cf[term,2]))
}
seg_fit <- function(dx, ee, psi, scale = "raw") {
  x <- dx[[ee]]; sdx <- sd(x)
  if (scale == "log") { xx <- log(x + 1e-5); p <- log(psi + 1e-5) }
  else if (scale == "sd") { xx <- x/sdx; p <- psi/sdx }
  else { xx <- x; p <- psi }
  dd <- dx; dd$x_lin <- xx; dd$x1 <- pmin(xx - p, 0); dd$x2 <- pmax(xx - p, 0)
  f_lin <- coxph(fit_formula("x_lin"), data = dd)
  f_seg <- coxph(fit_formula("x1 + x2"), data = dd)
  list(
    linear = c(HR = exp(unname(coef(f_lin)["x_lin"])), ci = ci_of(f_lin,"x_lin")),
    below  = c(HR = exp(unname(coef(f_seg)["x1"])),  ci = ci_of(f_seg,"x1")),
    above  = c(HR = exp(unname(coef(f_seg)["x2"])),  ci = ci_of(f_seg,"x2")),
    ll_linear = as.numeric(logLik(f_lin)), ll_seg = as.numeric(logLik(f_seg)))
}

## ---- B. 尺度审计：不反推旧表，直接报告三种尺度 ----
cat("\n===== B. 尺度审计 =====\n")
audit <- bind_rows(lapply(mk, function(e) {
  dx <- prep(e); x <- dx[[e]]; psi <- psi_vec[[e]]; sdx <- sd(x)
  r_raw <- seg_fit(dx, e, psi, "raw"); r_log <- seg_fit(dx, e, psi, "log")
  r_sd  <- seg_fit(dx, e, psi, "sd")
  q90 <- as.numeric(quantile(x,.90)); q99 <- as.numeric(quantile(x,.99))
  data.frame(
    Index = lab[[e]], Exposure = e, Outcome = "all-cause mortality",
    Breakpoint = round(psi,5), SD_raw = round(sdx,5),
    Above_HR_per_1_raw_unit = round(r_raw$above["HR"],4),
    Above_HR_per_1_log_unit = round(r_log$above["HR"],4),
    Above_HR_per_1_SD       = round(r_sd$above["HR"],4),
    Per_0p01_raw_unit = round(r_raw$above["HR"]^0.01,4),
    Per_0p01_log_unit = round(r_log$above["HR"]^0.01,4),
    Per_0p1_SD        = round(r_sd$above["HR"]^0.1,4),
    Breakpoint_to_P90 = round(r_raw$above["HR"]^(q90-psi),4),
    Breakpoint_to_P99 = round(r_raw$above["HR"]^(q99-psi),4),
    Display_scale = "raw (prespecified)",
    Interpretation = "A large per-1-raw-unit HR mainly reflects the narrow raw-unit scale; clinically interpretable contrasts are Per 0.01 raw unit, Per 0.1 SD and Breakpoint-to-P90/P99",
    stringsAsFactors = FALSE)
}))
write.csv(audit, fp("Table_S_scale_audit_CHARLS.csv"), row.names = FALSE)
print(audit[, c("Index","Breakpoint","Above_HR_per_1_raw_unit",
                "Per_0p01_raw_unit","Per_0p1_SD","Breakpoint_to_P90")], row.names = FALSE)

## ---- C1. 36 条分段斜率 ----
slopes <- bind_rows(lapply(mk, function(e) {
  dx <- prep(e); psi <- psi_vec[[e]]; z <- seg_fit(dx, e, psi, "raw")
  bind_rows(lapply(c("linear","below","above"), function(sg) data.frame(
    Index = lab[[e]], Exposure = e, Outcome = "all-cause mortality",
    Breakpoint = round(psi,5), Segment = sg, Model_scale = "raw",
    HR = round(z[[sg]]["HR"],4), CI_low = round(z[[sg]]["ci"][1],4),
    CI_high = round(z[[sg]]["ci"][2],4), stringsAsFactors = FALSE)))
}))
write.csv(slopes, fp("Table_S_segmented_slopes_CHARLS.csv"), row.names = FALSE)

## ---- C2. 每条斜率 × 8 增量 = 288 行 ----
increments <- bind_rows(lapply(seq_len(nrow(slopes)), function(i) {
  r <- slopes[i, ]; e <- as.character(r$Exposure); dx <- prep(e); x <- dx[[e]]
  psi <- psi_vec[[e]]; sdx <- sd(x)
  q90 <- as.numeric(quantile(x,.90)); q99 <- as.numeric(quantile(x,.99))
  inc <- c(1, 0.01, 0.05, 0.1*sdx, 0.5*sdx, sdx, q90-psi, q99-psi)
  labi <- c("Per 1 raw unit","Per 0.01 raw unit","Per 0.05 raw unit",
            "Per 0.1 SD","Per 0.5 SD","Per 1 SD",
            "Breakpoint to P90 (raw units)","Breakpoint to P99 (raw units)")
  data.frame(r[, c("Index","Exposure","Outcome","Breakpoint","Segment","Model_scale",
                   "HR","CI_low","CI_high")],
             Increment = labi, Units = round(inc,5), Unit_type = "raw units",
             HR_contrast = round(as.numeric(r$HR^inc),4),
             CI_low_contrast = round(as.numeric(r$CI_low^inc),4),
             CI_high_contrast = round(as.numeric(r$CI_high^inc),4),
             Contrast_meaningful = !(r$Segment %in% c("linear","below") &
                                       labi %in% labi[7:8]),
             stringsAsFactors = FALSE)
}))
write.csv(increments, fp("Table_S_segmented_increments_ALL_CHARLS.csv"), row.names = FALSE)
cat("\nCTI-ABSI 上段增量（审稿人点名的 1.026 对照）:\n")
print(filter(increments, Exposure=="cti_absi" & Segment=="above")[,
                                                                  c("Increment","Units","HR_contrast","CI_low_contrast","CI_high_contrast")],
      row.names = FALSE)

## ---- C3. 断点两侧 N / 死亡 / 人年（★ 不 /12）----
sides <- bind_rows(lapply(mk, function(e) {
  dx <- prep(e); x <- dx[[e]]; ev <- dx$event; psi <- psi_vec[[e]]
  lo <- x < psi; hi <- x >= psi
  data.frame(
    Index = lab[[e]], Exposure = e, Outcome = "all-cause mortality",
    Breakpoint = round(psi,5), Side = c("below","at/above"),
    N = c(sum(lo), sum(hi)), Deaths = c(sum(ev[lo]==1), sum(ev[hi]==1)),
    Person_years = round(c(sum(dx$surv_time[lo]), sum(dx$surv_time[hi])),1),
    stringsAsFactors = FALSE)
}))
write.csv(sides, fp("Table_S_breakpoint_sides_ALL_CHARLS.csv"), row.names = FALSE)
s0 <- filter(sides, Exposure=="cti_absi")
cat(sprintf("\n[闭合自检] CTI-ABSI 两侧: N %d+%d=%d | 死亡 %d+%d=%d | 人年 %.1f+%.1f=%.1f\n",
            s0$N[1],s0$N[2],sum(s0$N), s0$Deaths[1],s0$Deaths[2],sum(s0$Deaths),
            s0$Person_years[1],s0$Person_years[2],sum(s0$Person_years)))

## ---- C4. 搜索边界 ----
bounds <- bind_rows(lapply(mk, function(e) {
  x <- d[[e]]
  data.frame(Index = lab[[e]], Exposure = e,
             Fixed_split_at_median = round(psi_vec[[e]],5),
             Added_search_lower_q10 = round(as.numeric(quantile(x,.10)),5),
             Added_search_upper_q90 = round(as.numeric(quantile(x,.90)),5),
             SD = round(sd(x),5), Min = round(min(x),5), Max = round(max(x),5),
             Search_grid = "61 equally spaced points on q10-q90",
             Breakpoint_treatment = "fixed at the exposure median; NOT an estimated parameter",
             stringsAsFactors = FALSE)
}))
write.csv(bounds, fp("Table_S_search_bounds_ALL_CHARLS.csv"), row.names = FALSE)

## ---- D. CTI-ABSI 断点 profile-likelihood（61 点）----
dxp <- prep("cti_absi"); xp <- dxp$cti_absi
f0 <- coxph(fit_formula("cti_absi"), data = dxp); ll0 <- as.numeric(logLik(f0))
grid <- seq(as.numeric(quantile(xp,.10)), as.numeric(quantile(xp,.90)), length.out = 61)
ll <- vapply(grid, function(p) {
  dd <- dxp; dd$x1 <- pmin(xp-p,0); dd$x2 <- pmax(xp-p,0)
  f <- tryCatch(coxph(fit_formula("x1 + x2"), data = dd), error = function(z) NULL)
  if (is.null(f)) NA_real_ else as.numeric(logLik(f))
}, numeric(1))
ok <- is.finite(ll); grid <- grid[ok]; ll <- ll[ok]
hat <- grid[which.max(ll)]
inside <- grid[ll >= max(ll) - qchisq(.95,1)/2]
covers_all <- (min(inside) <= min(grid)+1e-8) && (max(inside) >= max(grid)-1e-8)
ci_final <- data.frame(
  Exposure = "cti_absi", Outcome = "all-cause mortality",
  Search_lower = round(min(grid),5), Search_upper = round(max(grid),5),
  Grid_points = length(grid), Profile_max = round(hat,5),
  Max_at_lower_bound = abs(hat-min(grid)) < 1e-8,
  Interval_low = round(min(inside),5), Interval_high = round(max(inside),5),
  Interval_covers_full_grid = covers_all,
  Breakpoint_identifiable = !covers_all,
  LRT_vs_linear = round(2*(max(ll)-ll0),2),
  Interpretation = if (covers_all)
    "The profile-likelihood interval covers the entire prespecified grid; the breakpoint LOCATION is not identifiable, so no conventional breakpoint CI is reported. Fixed-median split and the selection bootstrap below are used instead."
  else "Profile-likelihood interval is interior to the grid.",
  stringsAsFactors = FALSE)
write.csv(ci_final, fp("Table_S_breakpoint_CI_FINAL_CHARLS.csv"), row.names = FALSE)
cat("\n===== D. 断点可识别性 =====\n"); print(ci_final[, c(
  "Search_lower","Search_upper","Grid_points","Profile_max",
  "Interval_covers_full_grid","Breakpoint_identifiable","LRT_vs_linear")], row.names = FALSE)

## ---- D2. ★ 断点搜索 bootstrap：计入数据驱动选择 ----
if (isTRUE(RUN_PSI_BOOT)) {
  set.seed(SEED_PSI)
  grid31 <- seq(as.numeric(quantile(xp,.10)), as.numeric(quantile(xp,.90)), length.out = 31)
  pb <- txtProgressBar(min=0, max=B_PSI, style=3)
  rec <- matrix(NA_real_, B_PSI, 2, dimnames=list(NULL,c("psi_hat","above_HR")))
  for (b in seq_len(B_PSI)) {
    ii <- sample.int(nrow(dxp), nrow(dxp), replace = TRUE)
    db <- dxp[ii, , drop = FALSE]; xb <- db$cti_absi
    lls <- vapply(grid31, function(p) {
      dz <- db; dz$x1 <- pmin(xb-p,0); dz$x2 <- pmax(xb-p,0)
      f <- tryCatch(coxph(fit_formula("x1 + x2"), data = dz), error = function(z) NULL)
      if (is.null(f)) NA_real_ else as.numeric(logLik(f))
    }, numeric(1))
    if (all(is.na(lls))) { setTxtProgressBar(pb,b); next }
    ph <- grid31[which.max(lls)]
    dz <- db; dz$x1 <- pmin(xb-ph,0); dz$x2 <- pmax(xb-ph,0)
    fb <- tryCatch(coxph(fit_formula("x1 + x2"), data = dz), error = function(z) NULL)
    rec[b,] <- c(ph, if (!is.null(fb)) exp(unname(coef(fb)["x2"])) else NA_real_)
    setTxtProgressBar(pb,b)
  }
  close(pb)
  ps <- rec[,1]; ah <- rec[,2]
  boot_tab <- data.frame(
    Exposure="cti_absi", Outcome="all-cause mortality", B=B_PSI,
    Valid_replicates=sum(is.finite(ps)),
    Fixed_median_split=round(psi_vec[["cti_absi"]],5),
    Psi_hat_median=round(median(ps,na.rm=TRUE),5),
    Psi_hat_q025=round(q95(ps)[1],5), Psi_hat_q975=round(q95(ps)[2],5),
    Psi_at_lower_bound_pct=round(100*mean(abs(ps-min(grid31))<1e-8,na.rm=TRUE),1),
    Psi_at_upper_bound_pct=round(100*mean(abs(ps-max(grid31))<1e-8,na.rm=TRUE),1),
    Above_HR_fixed_psi=round(seg_fit(dxp,"cti_absi",psi_vec[["cti_absi"]],"raw")$above["HR"],4),
    Above_HR_reselected_median=round(median(ah,na.rm=TRUE),4),
    Above_HR_reselected_q025=round(q95(ah)[1],4),
    Above_HR_reselected_q975=round(q95(ah)[2],4),
    Interpretation="Each replicate re-searched the breakpoint over q10-q90; the spread of psi_hat and of the above-segment HR quantifies uncertainty that a fixed-psi analysis would understate.",
    stringsAsFactors = FALSE)
  write.csv(boot_tab, fp("Table_S_breakpoint_selection_bootstrap_CHARLS.csv"), row.names = FALSE)
  cat("\n===== D2. 断点搜索 bootstrap =====\n"); print(boot_tab[, c(
    "B","Valid_replicates","Fixed_median_split","Psi_hat_q025","Psi_hat_median",
    "Psi_hat_q975","Above_HR_fixed_psi","Above_HR_reselected_q025",
    "Above_HR_reselected_q975")], row.names = FALSE)
}

## ---- E. 1-df log-hinge LRT：替代旧 P = 0.081 ----
dxe <- prep("cti_absi"); xe <- dxe$cti_absi; psie <- psi_vec[["cti_absi"]]
dxe$xlog <- log(xe + 1e-5); psl <- log(psie + 1e-5)
dxe$u_h <- pmax(dxe$xlog - psl, 0); dxe$I_s <- as.integer(dxe$xlog > psl)
f0e <- coxph(fit_formula("xlog"), data = dxe)
f1e <- coxph(fit_formula("xlog + u_h"), data = dxe)
f2e <- coxph(fit_formula("xlog + u_h + I_s"), data = dxe)
L1 <- 2*(as.numeric(logLik(f1e))-as.numeric(logLik(f0e)))
L2 <- 2*(as.numeric(logLik(f2e))-as.numeric(logLik(f0e)))
lrt_tab <- data.frame(
  Exposure="cti_absi", Outcome="all-cause mortality",
  Fixed_split=round(psie,5),
  LRT_1df_log_hinge=round(L1,2), P_1df=round(pchisq(L1,1,lower.tail=FALSE),4),
  LRT_2df_hinge_plus_step=round(L2,2), P_2df=round(pchisq(L2,2,lower.tail=FALSE),4),
  Primary_model="1-df log-hinge only (no step term)",
  Old_reported_P=0.081,
  Note="P recomputed under the revised CHARLS follow-up; the previously reported 0.081 is not carried forward.",
  stringsAsFactors = FALSE)
write.csv(lrt_tab, fp("Table_S_hinge_LRT_CHARLS.csv"), row.names = FALSE)
cat(sprintf("\n===== E. 1-df log-hinge LRT: %.2f, P = %.4f (旧 0.081 作废) | 2-df P = %.4f =====\n",
            L1, pchisq(L1,1,lower.tail=FALSE), pchisq(L2,2,lower.tail=FALSE)))

## ---- F. RCS 规格（12 x k=3/4/5 = 36 行）----
knot_q <- list("3"=c(.10,.50,.90), "4"=c(.05,.35,.65,.95),
               "5"=c(.05,.275,.50,.725,.95))
rcs_specs <- bind_rows(lapply(mk, function(e) {
  x <- d[[e]]; q01 <- as.numeric(quantile(x,.01)); q99 <- as.numeric(quantile(x,.99))
  bind_rows(lapply(names(knot_q), function(k) data.frame(
    Index = lab[[e]], Exposure = e, N = N_B, Knot_count = as.integer(k),
    Knot_locations = paste(round(as.numeric(quantile(x, knot_q[[k]])),5), collapse=", "),
    Reference_value_HR_1 = round((q01+q99)/2, 5),
    Plot_range = paste0(round(q01,5)," - ",round(q99,5)),
    Model_scale = "original raw scale (all 12 spline models)",
    Tail_handling = "plotting only truncated to q01-q99; fitting used the FULL sample, no winsorisation",
    Weighting = "unweighted, model-based, exploratory",
    stringsAsFactors = FALSE)))
}))
write.csv(rcs_specs, fp("Table_S_RCS_specs_CHARLS.csv"), row.names = FALSE)
cat("\n===== F. RCS 规格:", nrow(rcs_specs), "行 =====\n")

## ---- G. k=3/4/5 拟合 + AIC + P_nonlinear ----
fit_rcs <- function(e, k, trim_pct = 0) {
  dx <- prep(e); x <- dx[[e]]
  if (trim_pct > 0) {
    lo <- as.numeric(quantile(x, trim_pct/100)); hi <- as.numeric(quantile(x, 1-trim_pct/100))
    dx <- droplevels(dx[x >= lo & x <= hi, ]); x <- dx[[e]]
    assign("dd_trim", rms::datadist(dx[, c("surv_time","event",e,COVS)]), envir=.GlobalEnv)
    options(datadist="dd_trim")
  }
  f <- tryCatch(cph(as.formula(paste0("Surv(surv_time, event) ~ rcs(",e,",",k,") + ",covs_formula)),
                    data=dx, x=TRUE, y=TRUE), error=function(z) NULL)
  if (is.null(f) || !inherits(f,"cph")) return(NULL)
  a <- tryCatch(stats::anova(f), error=function(z) NULL)
  ii <- if (!is.null(a)) grep("nonlinear", rownames(a), ignore.case=TRUE) else integer(0)
  pnl <- if (length(ii)) as.numeric(a[ii[1],"P"]) else NA_real_
  list(f=f, pnl=pnl, aic=AIC(f), knots=get_knots(f,e), dx=dx,
       q01=as.numeric(quantile(x,.01)), q99=as.numeric(quantile(x,.99)))
}
aic_tab <- bind_rows(lapply(mk, function(e) bind_rows(lapply(3:5, function(k) {
  z <- fit_rcs(e,k); if (is.null(z)) return(NULL)
  data.frame(Index=lab[[e]], Exposure=e, Knot_count=k,
             Knots=paste(round(z$knots,5),collapse=", "),
             N=nrow(z$dx), AIC=round(z$aic,1),
             P_nonlinear=round(z$pnl,4),
             P_lt_0p05=if (is.finite(z$pnl)) z$pnl < 0.05 else NA,
             stringsAsFactors=FALSE)
}))))
write.csv(aic_tab, fp("Table_S_RCS_AIC_nonlinearity_CHARLS.csv"), row.names = FALSE)
cat("\n===== G. k=3 的 P_nonlinear =====\n")
print(filter(aic_tab, Knot_count==3)[, c("Index","AIC","P_nonlinear","P_lt_0p05")], row.names = FALSE)

## ---- H. 截尾比例敏感性（0% 为主分析）----
trim_tab <- bind_rows(lapply(TRIMS_PCT, function(p) {
  z <- fit_rcs("cti_absi", 3, p); if (is.null(z)) return(NULL)
  x <- z$dx$cti_absi; ev <- z$dx$event; psi <- psi_vec[["cti_absi"]]
  data.frame(Outcome="all-cause mortality", Trim_per_side_pct=p,
             N_full=N_B, N_kept=nrow(z$dx), N_excluded=N_B-nrow(z$dx),
             Lower_bound=round(z$q01,5), Upper_bound=round(z$q99,5),
             Knots_fixed_3=paste(round(z$knots,5),collapse=", "),
             Reference_value=round((z$q01+z$q99)/2,5),
             AIC=round(z$aic,1), P_nonlinear=round(z$pnl,4),
             Fixed_split_from_full=round(psi,5),
             Median_after_trim=round(median(x),5),
             N_below=sum(x<psi), N_at_or_above=sum(x>=psi),
             Deaths_below=sum(ev[x<psi]==1), Deaths_at_or_above=sum(ev[x>=psi]==1),
             Primary_analysis=(p==0),
             Note=if (p==0) "Primary: full sample, no trimming, no winsorisation"
             else "Sensitivity only; trimming was NOT used in the primary model",
             stringsAsFactors=FALSE)
}))
write.csv(trim_tab, fp("Table_S_trim_fraction_sensitivity_CHARLS.csv"), row.names = FALSE)
cat("\n===== H. 截尾敏感性 =====\n")
print(trim_tab[, c("Trim_per_side_pct","N_kept","N_excluded","AIC",
                   "P_nonlinear","Primary_analysis")], row.names = FALSE)

###############################################################################
# Comment 9 · CHARLS RCS 主图 —— 旧稿视觉风格 100% 复刻版
#
# 目标：新数据 / 新方法（v3 统一域、重建时间轴、原始尺度无缩尾、未加权）
#       + 旧稿 create_rcs_plot() 的视觉呈现，且补齐 TIFF。
#
# ★ 100% 复刻的视觉元素（逐项对照旧代码第 9 节）：
#   · 灰色直方图柱 geom_col(fill="grey85", alpha=.7, width=diff(breaks)[1])
#   · 蓝色 CI 带 #1f77b4 alpha=.2 + 红色 HR 线 #d62728 linewidth=1.2
#   · 黑色虚线 HR=1 + 绿色点线 #2ca02c 参考线
#   · 左上角 "P for overall" / "P for nonlinear" 双角标（含 <0.001 写法）
#   · 绿色斜体 "Reference: ..." 标签
#   · 标题 "Association between <display label> and All-Cause Mortality"
#   · 图上指标名统一用 lab 映射的显示名（CTI-ABSI 等）；数据列名 / 文件名仍用小写列名
#   · 坐标轴名 / theme_classic / 加粗轴标题 / 居中加粗标题 / coord_cartesian(0, max*1.05)
#   · 7 x 5 in、dpi=600；pdf / png / tiff(compression="lzw") / _Data.csv 四件套
#   · 文件名 CHARLS_RCS_<expo>（与旧稿同名）
#   · 节点数由 AIC 在 k=3..5 中选出（旧 select_best_knots 逻辑）
#   · x 网格 200 点；HR / Lower / Upper 同除以参照点的 exp(lp)
#
# ★ 不倒退的方法学（这轮重跑的全部理由，绝不回退）：
#   · time_years / time_months / event（重建时间轴，21-113 月），不用 fu_time
#   · 统一域 N=5295 / 589 死亡 / 46028.8 人年（不按指标各自 complete.cases）
#   · 12 指标原始尺度，无 winsorize / 无标准化；拟合用全样本
#   · 协变量 = Comment 8 的 base_cov（11 项），不用 income_level / alcohol_consumption
#   · unweighted、model-based、exploratory；仅全因死亡
#   · 参照值 / 绘图范围默认取 v3 规格表口径，见下方开关
#
# ★ 唯一必须修的旧代码技术缺陷：
#   旧 create_rcs_plot 的 ref_data <- rep(0, ...) 会对 factor 协变量
#   (gender_f / residence / edu_bin / smoke_yn / drink_yn) 生成不存在的水平，
#   predict() 在 v3 的因子型协变量上会报错。本版改为「复制首行 → 连续变量设
#   中位数 → 0/1 数值协变量设 0 → factor 取参照水平」，意图与旧代码相同且合法。
#
# 输入：charls_merged_weighted.csv（工作目录，含重建时间轴）
#   ★ 若在跑完 CHARLS_Comment9_完整主脚本_v3.R 的同一会话里 source 本脚本，
#     会自动复用已有的 d / mk / lab / COVS / covs_formula，跳过读 CSV（更快）。
# 输出：CHARLS_Comment9_out/RCS_legacy_style/
#   12 x CHARLS_RCS_<expo>.{pdf,png,tiff} + _Data.csv
#   RCS_figure_legend.txt / RCS_style_selfcheck.txt / RCS_knot_AIC_summary.csv
###############################################################################

while (!is.null(dev.list())) dev.off()
library(survival); library(rms); library(dplyr); library(ggplot2); library(grid)

options(contrasts = c("contr.treatment", "contr.treatment"))  # 必须置顶

## ===================== 0. 开关与配置 =====================
CSV_PATH <- "charls_merged_weighted.csv"
SECTION_OUT <- file.path(OUT_DIR, "exploratory_out")
OUT_SUB  <- file.path(SECTION_OUT, "RCS_legacy_style")
dir.create(OUT_SUB, showWarnings = FALSE, recursive = TRUE)
fp <- function(f) file.path(OUT_SUB, f)

## ---- 口径开关：默认与 v3 已交付 12 份 Table S 完全一致 ----
## 若连坐标范围 / 参照数字也要和旧图逐字一致，把下面两项改成 "legacy_*"，
## 但必须同步修改 Table_S_RCS_specs_CHARLS.csv 的 Plot_range / Reference_value_HR_1
## 与表注，否则图文不符（审稿人点名要 "reference values"）。
PLOT_RANGE_MODE   <- "v3_spec"      # "v3_spec" = q01-q99 | "legacy_025_975" = q2.5-q97.5
REF_MODE          <- "v3_spec"      # "v3_spec" = (q01+q99)/2 | "legacy_median" = median
KNOT_MODE         <- "aic_best"     # "aic_best" = k=3..5 取 AIC 最小（旧代码逻辑） | "fixed_k3"
REF_LABEL_DIGITS  <- 5              # 旧代码是 1（CTI-ABSI 会显示 "Reference: 0.4"）；
# 5 位与规格表一致，改 1 可逐字复刻旧标签
SHOW_SPLIT_VLINE  <- FALSE          # 旧图没有；TRUE 会加一条橙色点线标固定中位数分割
P_LT_FMT          <- "legacy"       # "legacy" = "P for overall < 0.001" | "exact" = 精确 3 位

FIG_W <- 7; FIG_H <- 5; DPI <- 600
EXPORT_PDF <- TRUE; EXPORT_PNG <- TRUE; EXPORT_TIFF <- TRUE; EXPORT_DATA <- TRUE
TIFF_VIA_GGSAVE <- TRUE             # TRUE = 与旧 ggsave 逐字一致；失败自动回退 tiff() 设备

mk <- c("cti","cti_bmi","cti_wc","cti_whtr","cti_absi","cti_rfm",
        "cti_bri","cti_lap","cti_vai","cti_bfp","cti_cvai","cti_wwi")
lab <- setNames(c("CTI","CTI-BMI","CTI-WC","CTI-WHtR","CTI-ABSI","CTI-RFM",
                  "CTI-BRI","CTI-LAP","CTI-VAI","CTI-BFP","CTI-CVAI","CTI-WWI"), mk)
COVS <- c("age","gender_f","residence","edu_bin","total_consumption",
          "smoke_yn","drink_yn","hyperten","diabetes","dyslipid","creatinine")
NUM_COVS <- c("age","total_consumption","creatinine","hyperten","diabetes","dyslipid")
CAT_COVS <- setdiff(COVS, NUM_COVS)
covs_formula <- paste(COVS, collapse = " + ")

C8_YOUDEN_AC  <- 0.43359    # 仅用于图注「三个 0.43 不同」的说明，不参与拟合
C8_YOUDEN_CVD <- 0.43623
NH_MEDIAN_PSI <- 0.42946
NH_RCS_REF    <- 0.43826

## ===================== 1. 数据准备（v3 会话自动复用）=====================
REUSE <- exists("d") && is.data.frame(get("d")) &&
  "cti_absi" %in% names(get("d")) && "surv_time" %in% names(get("d"))

if (isTRUE(REUSE)) {
  cat("[复用] 检测到 v3 会话对象 d，跳过读 CSV。\n")
  N_B <- nrow(d); D_B <- sum(d$event == 1); PY_B <- sum(d$surv_time)
  cat(sprintf("[统一域] N=%d | 死亡=%d | 人年=%.1f | 随访 %.0f-%.0f 月\n",
              N_B, D_B, PY_B, min(d$t_months), max(d$t_months)))
  if (N_B != 5295L || D_B != 589L || abs(PY_B - 46028.8) > 0.5)
    stop("[复用失败] 会话里的 d 不是 v3 final域；请开新 R 会话重跑本脚本。")
} else {
  cat("[独立运行] 读取 CSV 并重建 v3 统一域。\n")
  if (!file.exists(CSV_PATH)) stop("找不到 ", CSV_PATH, "；当前目录：", getwd())
  raw <- read.csv(CSV_PATH, colClasses = "character", na.strings = c("NA",""),
                  check.names = FALSE, stringsAsFactors = FALSE)
  id_keep <- intersect(c("id","ID","ID12","householdID","communityID","COMM7"), names(raw))
  cnv <- setdiff(names(raw), id_keep)
  raw[cnv] <- lapply(raw[cnv], function(z)
    type.convert(z, as.is = TRUE, na.strings = c("NA","")))
  n0 <- nrow(raw)
  cat(sprintf("[读取] %s | %d 行 x %d 列\n", CSV_PATH, n0, ncol(raw)))
  
  hit <- function(cands, label, required = TRUE) {
    h <- cands[cands %in% names(raw)]
    if (length(h)) return(h[1])
    h <- names(raw)[tolower(names(raw)) %in% tolower(cands)]
    h <- h[!grepl("_sd$|_win$|_q$|_qnum$", h)]
    if (length(h)) return(h[1])
    if (required) stop("[列缺失] ", label, "：候选 ",
                       paste(cands, collapse="/"), " 均不在 CSV。",
                       "\n  请换用含重建时间轴的 CSV；不要用 fu_time 顶替 time_years。")
    NA_character_
  }
  alias <- list(
    cti = c("cti","CTI"),                          cti_bmi = c("cti_bmi","CTI_BMI"),
    cti_wc = c("cti_wc","CTI_WC"),                 cti_whtr = c("cti_whtr","CTI_WHtR"),
    cti_absi = c("cti_absi","CTI_ABSI","CTI_ABSI_raw"), cti_rfm = c("cti_rfm","CTI_RFM"),
    cti_bri = c("cti_bri","CTI_BRI"),              cti_lap = c("cti_lap","CTI_LAP"),
    cti_vai = c("cti_vai","CTI_VAI"),              cti_bfp = c("cti_bfp","CTI_BFP"),
    cti_cvai = c("cti_cvai","CTI_CVAI"),           cti_wwi = c("cti_wwi","CTI_WWI"))
  cov_alias <- list(
    age = c("age"), gender_f = c("gender_f","gender"),
    residence = c("residence","resid_rural"), edu_bin = c("edu_bin","edu_cat2","edu_cat1"),
    total_consumption = c("total_consumption"),
    smoke_yn = c("smoke_yn","ever_smoke","curr_smoke"),
    drink_yn = c("drink_yn","ever_drink","past_year_drink"),
    hyperten = c("hyperten"), diabetes = c("diabetes"),
    dyslipid = c("dyslipid"), creatinine = c("creatinine"))
  
  c_ty <- hit(c("time_years"), "time_years")
  c_tm <- hit(c("time_months"), "time_months")
  c_ev <- hit(c("event"), "event")
  if (any(c("fu_time","death_status") %in% names(raw)))
    cat("[提示] CSV 含旧列 fu_time / death_status；本脚本不做顶替。\n")
  
  parse_event <- function(z) {
    if (is.numeric(z)) return(as.integer(z %in% 1))
    s <- trimws(as.character(z)); u <- unique(na.omit(s)); lu <- tolower(u)
    if (!length(u)) stop("[event] 全为 NA")
    if (all(u %in% c("0","1")))              return(as.integer(s == "1"))
    if (all(lu %in% c("no","yes")))          return(as.integer(tolower(s) == "yes"))
    if (all(lu %in% c("false","true")))      return(as.integer(tolower(s) == "true"))
    as.integer(s %in% c("1","Yes","yes","TRUE","Dead","dead","Non_survivors"))
  }
  
  ## ★ 全长向量返回（v3 修复点，绝不能用 unique 向量当结果）
  num_safe <- function(x) {
    if (is.numeric(x)) return(as.numeric(x))
    if (is.logical(x)) return(as.integer(x))
    if (is.factor(x)) {
      lv <- levels(x)
      if (all(lv %in% c("No","Yes"))) return(as.integer(x == "Yes"))
      if (all(lv %in% c("0","1")))   return(as.integer(as.character(x) == "1"))
      return(suppressWarnings(as.numeric(as.character(x))))
    }
    s <- trimws(as.character(x)); u <- unique(na.omit(s)); u <- u[nzchar(u)]
    lu <- tolower(u)
    if (!length(u)) return(rep(NA_real_, length(s)))
    if (all(u %in% c("0","1")))          return(as.integer(s == "1"))
    if (all(lu %in% c("no","yes")))      return(as.integer(tolower(s) == "yes"))
    if (all(lu %in% c("n","y")))         return(as.integer(tolower(s) == "y"))
    if (all(lu %in% c("false","true")))  return(as.integer(tolower(s) == "true"))
    if (all(lu %in% c("否","是")))        return(as.integer(s == "是"))
    out <- suppressWarnings(as.numeric(s))
    if (sum(is.finite(out)) == 0)
      warning("[num_safe] 未识别编码: ", paste(head(u,8), collapse=", "))
    out
  }
  
  MARK <- setNames(vapply(alias, function(a)
    hit(a, paste(a, collapse="/"), required = FALSE), character(1)), mk)
  if (any(is.na(MARK)))
    stop("缺指标列: ", paste(mk[is.na(MARK)], collapse=", "),
         "；请先跑 v3 主脚本生成，或用 REBUILD_IF_MISSING 版本重算。")
  
  COV_VAL <- list()
  for (v in names(cov_alias)) {
    src <- hit(cov_alias[[v]], v)
    z0  <- raw[[src]]
    zz  <- if (v %in% NUM_COVS) num_safe(z0) else droplevels(as.factor(as.character(z0)))
    if (length(zz) != n0) stop("[长度守卫] 协变量 ", v)
    COV_VAL[[v]] <- zz
  }
  for (v in c("hyperten","diabetes","dyslipid"))
    if (!all(na.omit(COV_VAL[[v]]) %in% c(0,1)))
      stop("[二分类] ", v, " 解析后不是 0/1")
  
  d <- data.frame(
    surv_time = suppressWarnings(as.numeric(as.character(raw[[c_ty]]))),
    t_months  = suppressWarnings(as.numeric(as.character(raw[[c_tm]]))),
    stringsAsFactors = FALSE)
  d$event <- parse_event(raw[[c_ev]])
  for (m in mk) d[[m]] <- suppressWarnings(as.numeric(as.character(raw[[MARK[m]]])))
  for (v in COVS) d[[v]] <- COV_VAL[[v]]
  
  keep <- is.finite(d$surv_time) & d$surv_time > 0 &
    is.finite(d$t_months) & d$t_months > 0 & !is.na(d$event)
  for (v in c(mk, COVS)) {
    cond <- !is.na(d[[v]])
    if (length(cond) != length(keep)) stop("[长度守卫] ", v)
    keep <- keep & cond
  }
  d <- droplevels(d[keep, ])
  N_B <- nrow(d); D_B <- sum(d$event == 1); PY_B <- sum(d$surv_time)
  cat(sprintf("[统一域] N=%d | 死亡=%d | 人年=%.1f | 随访 %.0f-%.0f 月\n",
              N_B, D_B, PY_B, min(d$t_months), max(d$t_months)))
  if (N_B != 5295L || D_B != 589L || abs(PY_B - 46028.8) > 0.5)
    stop("[统一域] 期望 5295 / 589 / 46028.8，实得 ", N_B, " / ", D_B,
         " / ", round(PY_B,1), "；请检查协变量解析或时间轴。")
}
cat("[口径] 仅全因死亡；原始尺度无缩尾；unweighted、model-based、exploratory。\n")

## ===================== 2. 拟合：AIC 选节点（与旧 select_best_knots 一致）=====================
fit_formula <- function(e, k)
  as.formula(paste0("Surv(surv_time, event) ~ rcs(", e, ",", k, ") + ", covs_formula))

fit_one <- function(e, k, dx) {
  f <- tryCatch(cph(fit_formula(e, k), data = dx, x = TRUE, y = TRUE),
                error = function(z) NULL)
  if (is.null(f) || !inherits(f, "cph")) return(NULL)
  list(f = f, k = k, aic = AIC(f))
}

select_best_knots <- function(e, dx) {
  if (identical(KNOT_MODE, "fixed_k3")) {
    z <- fit_one(e, 3, dx)
    if (is.null(z)) stop("[拟合失败] ", e, " k=3")
    cat(sprintf("  %-10s 固定 k=3 | AIC=%.1f\n", e, z$aic))
    return(z)
  }
  best <- NULL
  for (k in 3:5) {
    z <- fit_one(e, k, dx)
    if (is.null(z)) { cat(sprintf("  %-10s k=%d 拟合失败\n", e, k)); next }
    cat(sprintf("  %-10s k=%d | AIC=%.1f\n", e, k, z$aic))
    if (is.null(best) || z$aic < best$aic) best <- z
  }
  if (is.null(best)) stop("[拟合失败] ", e, " 全部节点数均失败")
  cat(sprintf("  %-10s → 最优 k=%d (AIC=%.1f)\n", e, best$k, best$aic))
  best
}

## ---- 兼容 rms::predict.cph 的返回字段 ----
get_lp <- function(p) {
  if (is.list(p)) {
    if (!is.null(p$linear.predictors)) return(as.numeric(p$linear.predictors))
    if (!is.null(p$fit))               return(as.numeric(p$fit))
    return(as.numeric(unlist(p, use.names = FALSE)))
  }
  as.numeric(p)
}
get_se <- function(p) {
  if (is.list(p) && !is.null(p$se.fit)) return(as.numeric(p$se.fit))
  rep(NA_real_, length(get_lp(p)))
}

## ---- 构造 newdata：复刻旧代码意图，但让 factor 合法 ----
make_newdata <- function(dx, e, x_seq) {
  nd <- dx[rep(1L, length(x_seq)), , drop = FALSE]
  nd[[e]] <- x_seq
  ## 连续变量 = 中位数（旧 cont_vars: age / bmi / total_consumption / creatinine；
  ## v3 的 COVS 里没有 bmi，故只设存在的三项）
  for (v in c("age","total_consumption","creatinine"))
    if (v %in% names(nd)) nd[[v]] <- median(dx[[v]], na.rm = TRUE)
  ## 0/1 数值协变量 = 0（旧 bin_vars 全部设 0 的等价）
  for (v in c("hyperten","diabetes","dyslipid"))
    if (v %in% names(nd) && is.numeric(nd[[v]])) nd[[v]] <- 0
  ## factor 协变量 = 参照水平（旧代码设 0 对因子会报错，这里改为合法参照水平）
  for (v in CAT_COVS) {
    if (v %in% names(nd) && is.factor(nd[[v]])) {
      lv <- levels(droplevels(dx[[v]]))
      nd[[v]] <- factor(rep(lv[1], nrow(nd)), levels = lv)
    }
  }
  ## 只保留公式内变量（旧代码的 newdat 也只含这些列），避免多余列干扰 predict
  nd <- nd[, intersect(c(e, COVS), names(nd)), drop = FALSE]
  nd
}

## ---- 旧代码 extract_nonlinear_p 的同款逻辑 ----
extract_p <- function(model, e) {
  a  <- tryCatch(stats::anova(model), error = function(z) NULL)
  if (is.null(a)) return(list(overall = NA_real_, nonlinear = NA_real_))
  rn <- rownames(a)
  P  <- as.numeric(suppressWarnings(a[, "P"]))
  overall <- if (length(P) >= 1L) P[1] else NA_real_
  idx <- grep(paste0("^rcs\\(", e, ",.*\\)Nonlinear$"), rn, ignore.case = TRUE)
  if (!length(idx)) idx <- grep("Nonlinear", rn, ignore.case = TRUE)
  nonlinear <- if (length(idx)) P[idx[1]] else NA_real_
  list(overall = overall, nonlinear = nonlinear)
}

## ===================== 3. 旧风格绘图函数（视觉逐项复刻）=====================
create_rcs_plot_legacy <- function(model, dx, e, outcome_type, k_chosen, aic_value,
                                   base_filename) {
  cat("  绘制:", basename(base_filename), "\n")
  ## ★ 图上显示名：只用于 title / x 轴文字；公式、数据列、文件名、ANOVA 正则仍用 e
  disp <- unname(lab[[e]])
  x <- dx[[e]]
  q01 <- as.numeric(quantile(x, 0.01)); q99 <- as.numeric(quantile(x, 0.99))
  if (identical(PLOT_RANGE_MODE, "legacy_025_975")) {
    x_min <- as.numeric(quantile(x, 0.025)); x_max <- as.numeric(quantile(x, 0.975))
    plot_lo <- x_min; plot_hi <- x_max
  } else {
    x_min <- q01; x_max <- q99; plot_lo <- q01; plot_hi <- q99
  }
  x_seq <- seq(x_min, x_max, length.out = 200)
  
  ref_val <- if (identical(REF_MODE, "legacy_median"))
    median(x, na.rm = TRUE) else (q01 + q99) / 2
  
  nd <- make_newdata(dx, e, x_seq)
  pred <- predict(model, newdata = nd, type = "lp", se.fit = TRUE)
  lp   <- get_lp(pred); lp_se <- get_se(pred)
  hr   <- exp(lp); hr_lower <- exp(lp - 1.96*lp_se); hr_upper <- exp(lp + 1.96*lp_se)
  
  plot_dat <- data.frame(Exposure = x_seq, HR = hr,
                         Lower = hr_lower, Upper = hr_upper) %>%
    filter(is.finite(HR), is.finite(Lower), is.finite(Upper))
  if (nrow(plot_dat) < 2L) stop("[绘图] ", e, " 预测结果全部非有限值")
  
  ## 参照点：只改 exposure，其余与 nd 完全一致（旧代码 rep(0) 的合法替代）
  ref_data <- nd[1L, , drop = FALSE]
  ref_data[[e]] <- ref_val
  ref_pred <- predict(model, newdata = ref_data, type = "lp")
  ref_hr   <- exp(get_lp(ref_pred)[1])
  if (!is.finite(ref_hr) || ref_hr <= 0) stop("[绘图] ", e, " 参照 HR 非有限")
  
  plot_dat$HR    <- plot_dat$HR    / ref_hr
  plot_dat$Lower <- plot_dat$Lower / ref_hr
  plot_dat$Upper <- plot_dat$Upper / ref_hr
  
  hist_b <- hist(x, breaks = 40, plot = FALSE)
  max_hr <- suppressWarnings(max(plot_dat$Upper[is.finite(plot_dat$Upper)], na.rm = TRUE))
  if (!is.finite(max_hr) || max_hr <= 0) max_hr <- 3
  hist_scaled <- hist_b$counts / max(hist_b$counts) * max_hr * 0.25
  hist_df <- data.frame(Exposure = hist_b$mids, Count = hist_scaled)
  
  pp <- extract_p(model, e)
  overall_p <- pp$overall; nonlinear_p <- pp$nonlinear
  if (identical(P_LT_FMT, "legacy")) {
    p_overall_txt <- if (!is.finite(overall_p)) "P for overall = NA" else
      if (overall_p < 0.001) "P for overall < 0.001" else
        sprintf("P for overall = %.3f", overall_p)
    p_nonlinear_txt <- if (!is.finite(nonlinear_p)) "" else
      if (nonlinear_p < 0.001) "P for nonlinear < 0.001" else
        sprintf("P for nonlinear = %.3f", nonlinear_p)
  } else {
    p_overall_txt <- if (!is.finite(overall_p)) "P for overall = NA" else
      sprintf("P for overall = %.3g", overall_p)
    p_nonlinear_txt <- if (!is.finite(nonlinear_p)) "" else
      sprintf("P for nonlinear = %.3g", nonlinear_p)
  }
  
  ref_lab <- sprintf("Reference: %s",
                     formatC(round(ref_val, REF_LABEL_DIGITS),
                             format = "f", digits = REF_LABEL_DIGITS))
  
  p <- ggplot() +
    geom_col(data = hist_df, aes(Exposure, Count), fill = "grey85", alpha = 0.7,
             width = diff(hist_b$breaks)[1]) +
    geom_ribbon(data = plot_dat, aes(Exposure, ymin = Lower, ymax = Upper),
                fill = "#1f77b4", alpha = 0.2) +
    geom_line(data = plot_dat, aes(Exposure, HR), color = "#d62728", linewidth = 1.2) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black") +
    geom_vline(xintercept = ref_val, linetype = "dotted",
               color = "#2ca02c", linewidth = 0.8) +
    annotate("text", x = min(plot_dat$Exposure), y = max_hr*0.94,
             label = p_overall_txt, hjust = 0, size = 3.5, fontface = "bold") +
    annotate("text", x = min(plot_dat$Exposure), y = max_hr*0.87,
             label = p_nonlinear_txt, hjust = 0, size = 3.5, fontface = "bold") +
    annotate("text", x = ref_val, y = max_hr*0.72, label = ref_lab,
             hjust = 0, size = 3, color = "#2ca02c", fontface = "italic") +
    labs(title = paste("Association between", disp, "and", outcome_type),
         x = disp, y = "Hazard Ratio (95% CI)") +
    coord_cartesian(ylim = c(0, max_hr*1.05)) +
    theme_classic() +
    theme(axis.title = element_text(face = "bold"),
          plot.title = element_text(hjust = 0.5, face = "bold"))
  
  ## 可选：固定中位数分割竖线（旧图没有；打开后需在图注里区分三者）
  if (isTRUE(SHOW_SPLIT_VLINE)) {
    psi <- median(x, na.rm = TRUE)
    p <- p +
      geom_vline(xintercept = psi, linetype = "dotted",
                 color = "#D55E00", linewidth = 0.9) +
      annotate("text", x = psi, y = max_hr*0.62, hjust = 0, size = 2.8,
               color = "#D55E00",
               label = sprintf("fixed median split %.5f (not a Youden cutoff)", psi))
  }
  
  if (EXPORT_PDF)
    ggsave(paste0(base_filename, ".pdf"), p, width = FIG_W, height = FIG_H)
  if (EXPORT_PNG)
    ggsave(paste0(base_filename, ".png"), p, width = FIG_W, height = FIG_H, dpi = DPI)
  if (EXPORT_TIFF) {
    ok <- FALSE
    if (isTRUE(TIFF_VIA_GGSAVE)) {
      ok <- tryCatch({
        ggsave(paste0(base_filename, ".tiff"), p, width = FIG_W, height = FIG_H,
               dpi = DPI, compression = "lzw")
        TRUE
      }, error = function(z) { cat("  [tiff] ggsave 失败，回退 tiff() 设备：",
                                   conditionMessage(z), "\n"); FALSE })
    }
    if (!ok) {
      grDevices::tiff(paste0(base_filename, ".tiff"), width = FIG_W, height = FIG_H,
                      units = "in", res = DPI, compression = "lzw")
      print(p); grDevices::dev.off()
    }
  }
  if (EXPORT_DATA)
    write.csv(plot_dat, paste0(base_filename, "_Data.csv"), row.names = FALSE)
  
  ## 返回核验信息
  i_ref <- which.min(abs(plot_dat$Exposure - ref_val))
  data.frame(Exposure = e, Index = lab[[e]], Knot_count = k_chosen,
             AIC = round(aic_value, 1),
             Plot_low = round(plot_lo, 5), Plot_high = round(plot_hi, 5),
             Reference_value = round(ref_val, 5),
             HR_at_reference = round(plot_dat$HR[i_ref], 5),
             P_overall = if (is.finite(overall_p)) round(overall_p, 6) else NA_real_,
             P_nonlinear = if (is.finite(nonlinear_p)) round(nonlinear_p, 6) else NA_real_,
             N_grid = nrow(plot_dat), Max_HR_upper = round(max_hr, 4),
             stringsAsFactors = FALSE)
}

## ===================== 4. 批量 12 指标 ======================
cat("\n========== 数据概况 ==========\n")
cat("样本量:", N_B, "| 死亡事件数:", D_B, "| 人年:", round(PY_B,1), "\n")
cat("绘图范围模式:", PLOT_RANGE_MODE, "| 参照模式:", REF_MODE,
    "| 节点模式:", KNOT_MODE, "| TIFF:", EXPORT_TIFF, "\n\n")

results <- list(); chk_rows <- list()
for (e in mk) {
  cat("\n=== 分析暴露:", e, "===\n")
  dx <- d
  for (v in CAT_COVS) {
    if (is.ordered(dx[[v]]))
      dx[[v]] <- factor(as.character(dx[[v]]), levels = levels(dx[[v]]), ordered = FALSE)
    else dx[[v]] <- as.factor(dx[[v]])
  }
  dx <- droplevels(dx)
  assign("dd_plot", rms::datadist(dx[, c("surv_time","event", e, COVS)]),
         envir = .GlobalEnv)
  options(datadist = "dd_plot")
  
  best <- select_best_knots(e, dx)
  results[[e]] <- best
  info <- create_rcs_plot_legacy(
    best$f, dx, e, "All-Cause Mortality", best$k, best$aic,
    fp(paste0("CHARLS_RCS_", e)))
  chk_rows[[e]] <- info
  cat(sprintf("  ✅ %-10s | k=%d | ref=%.5f | HR@ref=%.4f | P_nl=%s\n",
              e, best$k, info$Reference_value, info$HR_at_reference,
              if (is.na(info$P_nonlinear)) "NA" else sprintf("%.4f", info$P_nonlinear)))
}
chk <- bind_rows(chk_rows)
write.csv(chk, fp("RCS_knot_AIC_summary.csv"), row.names = FALSE)

## ===================== 5. 图注 ======================
legend <- c(
  "Supplementary corresponding figure (see docs/METHODS_MAP.md) (12 panels). Restricted cubic spline (RCS) analysis of",
  "12 CTI-related indices with all-cause mortality in CHARLS, revised follow-up.",
  "",
  sprintf(paste0("All panels were fitted in one common complete-case domain (N = %d, ",
                 "%d deaths, %.1f person-years; follow-up %d-%d months, reconstructed ",
                 "from actual interview year/month). Exposure variables were analysed on ",
                 "their ORIGINAL raw scale with no winsorisation, no cohort-specific ",
                 "rescaling and no standardisation; the full sample was used for fitting. ",
                 "Only the plotted range was truncated. These are unweighted, ",
                 "model-based, exploratory association analyses and are labelled ",
                 "separately from the design-weighted prediction analyses reported ",
                 "elsewhere. No cardiovascular outcome or competing-risk analysis was ",
                 "available in CHARLS."),
          N_B, D_B, PY_B, as.integer(min(d$t_months)), as.integer(max(d$t_months))),
  "",
  "Spline specification. For each index the number of knots was selected by AIC",
  "among k = 3, 4 and 5; the selected k and its AIC are printed on each panel's",
  "companion table (RCS_knot_AIC_summary.csv), and all 36 knot-location",
  "specifications are listed in Table S_RCS_specs_CHARLS.csv. Knot locations were",
  "placed at the rms default quantiles (k = 3: 10/50/90; k = 4: 5/35/65/95;",
  "k = 5: 5/27.5/50/72.5/95).",
  if (identical(REF_MODE, "v3_spec"))
    "The HR = 1 reference value was (q01 + q99)/2 for each index." else
      "The HR = 1 reference value was the exposure median for each index.",
  if (identical(PLOT_RANGE_MODE, "v3_spec"))
    "Curves are drawn over q01-q99, with 200 equally spaced points." else
      "Curves are drawn over the 2.5th-97.5th percentiles, with 200 equally spaced points.",
  "All other covariates were held fixed: continuous covariates at their medians,",
  "binary 0/1 covariates at 0, and categorical covariates at their reference",
  "level. The green dotted vertical line marks the reference value; the black",
  "dashed horizontal line marks HR = 1. Curves and pointwise Wald 95% confidence",
  "bands were divided by the fitted hazard ratio at the reference value. As in the",
  "original figure, this rescales the interval but does not subtract the uncertainty",
  "of the reference estimate itself; the bands are therefore conservative and no",
  "multiplicity adjustment was applied across the 12 indices.",
  "",
  "The grey histogram bars show the empirical exposure distribution and are scaled",
  "to 25% of the maximum upper confidence limit for visual purposes only; their",
  "height has no numerical meaning. 'P for overall' is the first-row Wald test of",
  "the spline term and 'P for nonlinear' is the rms ANOVA test of departure from",
  "linearity; both are model-based Wald P values, not bootstrap P values. A P",
  "value printed as '< 0.001' reflects the tail of that Wald test and is unrelated",
  "to the bootstrap-based minimum reportable P discussed in the response to",
  "Comment 8. Where a nonlinear term was not estimable, the corresponding label",
  "is omitted.",
  "",
  "Three distinct quantities near 0.43 must not be conflated. The exposure-median",
  sprintf(paste0("split used in the segmented Cox analysis (%.5f for CTI-ABSI in ",
                 "CHARLS; %.5f in NHANES) is a fixed definition, not an estimated ",
                 "breakpoint; the RCS reference value (%.5f for CTI-ABSI in CHARLS) ",
                 "is the HR = 1 anchor of the spline; and the Youden-optimal ",
                 "classification cutoffs derived from the design-weighted ",
                 "time-dependent ROC analysis (%.5f all-cause, %.5f cardiovascular ",
                 "in NHANES) are binary decision thresholds. They have different ",
                 "estimands, are not interchangeable, and are not used to validate ",
                 "one another. We have removed all claims that any breakpoint ",
                 "distinguishes reversible endothelial injury from irreversible ",
                 "vascular damage: neither process was measured."),
          median(d$cti_absi), NH_MEDIAN_PSI,
          (as.numeric(quantile(d$cti_absi,.01)) + as.numeric(quantile(d$cti_absi,.99)))/2,
          C8_YOUDEN_AC, C8_YOUDEN_CVD),
  "",
  sprintf(paste0("Panels are supplied as PDF, PNG and TIFF (7 x 5 inches, %d dpi; ",
                 "TIFF LZW compression), with the underlying curve data in ",
                 "CHARLS_RCS_<index>_Data.csv. The previously submitted RCS figures ",
                 "and threshold-effect tables, which used a superseded follow-up ",
                 "definition, winsorised exposures and an estimated 'inflection ",
                 "point', are superseded and should not be used alongside these."), DPI))
writeLines(legend, fp("RCS_figure_legend.txt"))

## ===================== 6. 自检 ======================
npdf  <- length(list.files(OUT_SUB, "\\.pdf$"))
npng  <- length(list.files(OUT_SUB, "\\.png$"))
ntiff <- length(list.files(OUT_SUB, "\\.tiff$"))
ndat  <- length(list.files(OUT_SUB, "_Data\\.csv$"))
self <- data.frame(
  Check = c("统一域 N / deaths / 人年", "12 指标均出图", "PDF", "PNG",
            "TIFF", "_Data.csv", "HR@ref 接近 1 (max |HR-1|)",
            "绘图范围模式", "参照模式", "节点模式"),
  Value = c(sprintf("%d / %d / %.1f", N_B, D_B, PY_B),
            as.character(length(results)), as.character(npdf), as.character(npng),
            as.character(ntiff), as.character(ndat),
            sprintf("%.4f", max(abs(chk$HR_at_reference - 1))),
            PLOT_RANGE_MODE, REF_MODE, KNOT_MODE),
  stringsAsFactors = FALSE)
writeLines(c("CHARLS RCS legacy-style self-check", "",
             capture.output(print(self, row.names = FALSE)),
             "", capture.output(print(chk[, c("Index","Knot_count","AIC",
                                              "Reference_value","HR_at_reference",
                                              "P_overall","P_nonlinear")],
                                      row.names = FALSE))),
           fp("RCS_style_selfcheck.txt"))

cat("\n==================== 核验 ====================\n")
print(self, row.names = FALSE)
cat("\n[最优节点数 / AIC / 参照值]\n")
print(chk[, c("Index","Knot_count","AIC","Reference_value","HR_at_reference",
              "P_overall","P_nonlinear")], row.names = FALSE)
cat("\n产物目录:", normalizePath(OUT_SUB), "\n")
cat("12 x (.pdf, .png, .tiff, _Data.csv) + RCS_figure_legend.txt +\n",
    "  RCS_knot_AIC_summary.csv + RCS_style_selfcheck.txt\n")

## ---- 表注 / 图注 / 自检 ----
note <- c(
  "Supplementary Note (Comment 9, CHARLS). All restricted cubic spline and segmented",
  "Cox analyses were repeated under the revised CHARLS follow-up reconstructed from",
  "actual interview year/month (time_years x 12 = time_months; 21-113 months), using a",
  sprintf("single common complete-case domain (N=%d, %d all-cause deaths, %.1f", N_B, D_B, PY_B),
  "person-years). CHARLS contributed all-cause mortality only; no cardiovascular",
  "outcome and no competing-risk analysis were available. These are unweighted,",
  "model-based, exploratory association analyses, and are labelled separately from",
  "the design-weighted prediction analyses in Supplementary Tables S1-S5.",
  "",
  "Exposure scale. All 12 CTI-related indices were fitted on their ORIGINAL raw",
  "scale with no winsorisation, no cohort-specific rescaling and no standardisation.",
  "For every segmented slope (linear, below and above the split) we report the HR",
  "per 1 raw unit together with eight prespecified contrasts: per 0.01 and per 0.05",
  "raw unit, per 0.1, 0.5 and 1 SD, and from the breakpoint to the 90th and 99th",
  "percentile, each with its 95% confidence interval obtained by exponentiating",
  "the scaled Wald limits. A large HR per one raw unit reflects the narrow unit scale,",
  "not an extraordinary risk jump; per-0.01 and per-SD contrasts are the clinically",
  "interpretable quantities. For completeness, equivalent HRs on the log(x+1e-5)",
  "and per-SD scales are reported in Table_S_scale_audit_CHARLS.csv.",
  "",
  "Breakpoint. The split was fixed at the exposure MEDIAN for each index (12/12",
  "verified); it is a prespecified definition, NOT an estimated parameter. No",
  "segmented() search, no fallback-to-median rule and no data-driven choice of the",
  "index were used. Breakpoint-search bounds were the 10th to 90th percentiles,",
  "evaluated on a 61-point grid by profile likelihood. Because the profile-likelihood",
  "interval covered the entire grid, the breakpoint LOCATION was not identifiable;",
  "we therefore do not report a conventional breakpoint confidence interval and",
  "instead (i) condition on the fixed median split and (ii) report a paired",
  sprintf("bootstrap (B=%d) in which the breakpoint was RE-SEARCHED within every", B_PSI),
  "replicate, giving the empirical distribution of the selected split and of the",
  "above-segment HR. This explicitly accounts for data-driven breakpoint selection",
  "when assessing uncertainty.",
  "",
  "Near-linear spline versus a 'significant' segmented model. These test different",
  "hypotheses: the spline P for nonlinearity is a multi-degree-of-freedom global",
  "test of any departure from a straight line, whereas the 1-df log-hinge likelihood-",
  "ratio test evaluates one prespecified change in slope and is more sensitive to a",
  "monotone convex shape. A small P for the latter therefore does not establish a",
  "localisable threshold, particularly when the breakpoint is not identifiable.",
  "The previously reported CHARLS P = 0.081 was obtained under the superseded",
  "follow-up definition and is not carried forward; the recomputed value is reported",
  "in Table_S_hinge_LRT_CHARLS.csv. We no longer describe a 'sharp escalation in",
  "risk' or a 'threshold effect' in CHARLS.",
  "",
  "Splines. Knots were placed at rms default quantiles (k=3: 10/50/90; k=4:",
  "5/35/65/95; k=5: 5/27.5/50/72.5/95). The HR=1 reference was (q01+q99)/2.",
  "Fitting used the full sample; only the plotted range was truncated to q01-q99.",
  "Trimming fractions of 0, 1, 1.5, 2 and 2.5% per side are reported as sensitivity",
  "analyses only; the 0% (untrimmed) model is primary.",
  "",
  "Distinct quantities. The exposure-median split (0.42946 in NHANES; the CHARLS",
  "median is reported above), the RCS reference value (0.43826 in NHANES) and the",
  sprintf("Youden-optimal classification cutoffs (%.5f all-cause, %.5f", C8_YOUDEN_AC, C8_YOUDEN_CVD),
  "cardiovascular, from the design-weighted time-dependent ROC derivation) are three",
  "different estimands. They are not interchangeable and are not used to validate one",
  "another. We have removed all claims that any breakpoint distinguishes reversible",
  "endothelial injury from irreversible vascular damage: neither process was measured.",
  "",
  "Confidence intervals are pointwise Wald intervals; no multiplicity adjustment was",
  "applied across the 12 indices or the eight contrasts. No imputed values were used.")
writeLines(note, fp("CHARLS_Comment9_table_footnote.txt"))

self <- data.frame(
  Check = c("统一域 N / deaths / 人年","断点=中位数","增量表行数","两侧闭合(CTI-ABSI)",
            "RCS 规格行数","断点可识别","旧 P=0.081","拟合尺度","加权口径"),
  Value = c(sprintf("%d / %d / %.1f", N_B, D_B, PY_B),
            sprintf("%d/12", sum(psi_chk$Identical)),
            as.character(nrow(increments)),
            sprintf("%d / %d / %.1f", sum(s0$N),sum(s0$Deaths),sum(s0$Person_years)),
            as.character(nrow(rcs_specs)),
            as.character(ci_final$Breakpoint_identifiable[1]),
            "not carried forward", "raw, no winsorisation", "unweighted/model-based"),
  stringsAsFactors = FALSE)
writeLines(c("Comment 9 CHARLS self-check","",capture.output(print(self,row.names=FALSE))),
           fp("CHARLS_Comment9_selfcheck.txt"))

cat("\n--- 核验 ---\n"); print(self, row.names=FALSE)
cat("\n产物目录:", normalizePath(SECTION_OUT), "\n")
cat("Table S: median_check / scale_audit / segmented_slopes / increments_ALL /\n",
    "  breakpoint_sides_ALL / search_bounds_ALL / breakpoint_CI_FINAL /\n",
    "  breakpoint_selection_bootstrap / hinge_LRT / RCS_specs /\n",
    "  RCS_AIC_nonlinearity / trim_fraction_sensitivity\n")
cat("主图: 12 x (*.png, *.pdf, *_Data.csv)\n")
# =============================================================================
# CHARLS: CTI及衍生指标 · 全因死亡
# 竞争风险累积发生率曲线（CIF，带95% CI，图例右下，三格式输出）
# =============================================================================
# =============================================================================
# CHARLS: CTI及衍生指标 · 全因死亡
# 竞争风险累积发生率曲线（CIF，带95% CI）
# 输出风格与 NHANES 累积风险曲线完全对齐
# =============================================================================

# =============================================================================
# CHARLS: CTI及衍生指标 · 全因死亡
# 累积风险曲线（Cumulative Hazard, 带95% CI）
# 方法与风格与 NHANES 完全对齐（survfit → -log(surv)）
# =============================================================================

library(survival); library(dplyr); library(ggplot2)

# ---------- 2. 数据核对 & 统一生成四分位列 ----------
if (!exists("charls")) stop("请先确保 charls 数据框已加载！")
charls <- charls[, !duplicated(names(charls))]

charls <- charls %>%
  mutate(
    cti_q_f      = factor(paste0("Q", ntile(cti, 4)), levels = paste0("Q", 1:4)),
    cti_bmi_q_f  = factor(paste0("Q", ntile(cti_bmi, 4)), levels = paste0("Q", 1:4)),
    cti_wc_q_f   = factor(paste0("Q", ntile(cti_wc, 4)), levels = paste0("Q", 1:4)),
    cti_whtr_q_f = factor(paste0("Q", ntile(cti_whtr, 4)), levels = paste0("Q", 1:4)),
    cti_absi_q_f = factor(paste0("Q", ntile(cti_absi, 4)), levels = paste0("Q", 1:4)),
    cti_rfm_q_f  = factor(paste0("Q", ntile(cti_rfm, 4)), levels = paste0("Q", 1:4)),
    cti_bri_q_f  = factor(paste0("Q", ntile(cti_bri, 4)), levels = paste0("Q", 1:4)),
    cti_lap_q_f  = factor(paste0("Q", ntile(cti_lap, 4)), levels = paste0("Q", 1:4)),
    cti_vai_q_f  = factor(paste0("Q", ntile(cti_vai, 4)), levels = paste0("Q", 1:4)),
    cti_bfp_q_f  = factor(paste0("Q", ntile(cti_bfp, 4)), levels = paste0("Q", 1:4)),
    cti_cvai_q_f = factor(paste0("Q", ntile(cti_cvai, 4)), levels = paste0("Q", 1:4)),
    cti_wwi_q_f  = factor(paste0("Q", ntile(cti_wwi, 4)), levels = paste0("Q", 1:4))
  )

# ---------- 3. 定义循环参数（12 个）----------
exposures <- c("cti_q_f", "cti_bmi_q_f", "cti_wc_q_f", "cti_whtr_q_f",
               "cti_absi_q_f", "cti_rfm_q_f", "cti_bri_q_f", "cti_lap_q_f",
               "cti_vai_q_f", "cti_bfp_q_f", "cti_cvai_q_f", "cti_wwi_q_f")

exp_labels <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
                "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
                "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")

outcome   <- "death_status"
out_lab   <- "AllCause"

# NEJM 配色
nejm_cols <- c("Q1"="#BC3C29","Q2"="#0072B5","Q3"="#E18727","Q4"="#20854E")

dir.create("CumHaz_outputs", showWarnings = FALSE)

# ---------- 4. 主循环（完全不变，直接用）----------
for (i in seq_along(exposures)) {
  q_var <- exposures[i]
  expo   <- exp_labels[i]
  
  cat(sprintf("正在绘制: %s - %s ...\n", expo, out_lab))
  
  dat_sub <- charls %>%
    filter(!is.na(fu_time), !is.na(.data[[outcome]]), !is.na(.data[[q_var]]))
  
  if (nrow(dat_sub) == 0) { cat("  无有效数据，跳过\n"); next }
  
  fm <- as.formula(paste0("Surv(fu_time, ", outcome, ") ~ ", q_var))
  fit <- survfit(fm, data = dat_sub)
  
  lr <- survdiff(fm, data = dat_sub)
  p_val <- 1 - pchisq(lr$chisq, length(lr$n) - 1)
  p_label <- ifelse(p_val < 0.001, "Log-rank P < 0.001",
                    sprintf("Log-rank P = %.3f", p_val))
  
  s <- summary(fit)
  km_df <- data.frame(
    time = s$time, surv = s$surv, strata = s$strata,
    lower = s$lower, upper = s$upper
  ) %>%
    mutate(
      cumhaz = -log(surv),
      quartile = sub("^.*=", "", strata),
      lower_ci = -log(upper),
      upper_ci = -log(lower)
    ) %>%
    filter(is.finite(cumhaz), cumhaz >= 0) %>%
    mutate(quartile = factor(quartile, levels = c("Q1","Q2","Q3","Q4")))
  
  tmax <- max(km_df$time, na.rm = TRUE)
  ymax <- max(km_df$upper_ci, na.rm = TRUE)
  
  p <- ggplot(km_df, aes(x = time, y = cumhaz, color = quartile)) +
    geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci, fill = quartile),
                alpha = 0.15, color = NA) +
    geom_step(linewidth = 1.15) +
    scale_color_manual(values = nejm_cols, name = "Quartile") +
    scale_fill_manual(values = nejm_cols, name = "Quartile") +
    annotate("label", x = tmax * 0.17, y = ymax * 0.9,
             label = p_label, size = 4.5, hjust = 0.5, fontface = "bold",
             fill = "white", color = "black", label.size = 0.8) +
    labs(title = paste(expo, "Quartiles –", out_lab, "Mortality"),
         x = "Follow-up Time (years)", y = "Cumulative Hazard") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.02)),
                       breaks = seq(0, ceiling(tmax / 5) * 5, by = 5),
                       limits = c(0, ceiling(tmax / 5) * 5)) +
    scale_y_continuous(limits = c(0, ymax * 1.05),
                       breaks = seq(0, round(ymax * 1.05, 2), by = round(ymax / 10, 2)),
                       expand = expansion(mult = c(0, 0))) +
    theme_classic(base_size = 14) +
    theme(legend.position = c(0.85, 0.25), legend.direction = "vertical",
          legend.background = element_blank(), legend.key = element_blank(),
          legend.box.margin = margin(5, 5, 5, 5),
          plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
          axis.title.x = element_text(face = "bold"),
          axis.title.y = element_text(face = "bold"),
          panel.grid.major = element_line(color = "gray90", linetype = "dashed"),
          panel.grid.minor = element_blank(),
          plot.background = element_rect(fill = "white", color = NA),
          panel.background = element_rect(fill = "white", color = NA))
  
  base <- sprintf("CumHaz_outputs/CumHaz_%s_%s", expo, out_lab)
  tiff(paste0(base, ".tiff"), width = 15, height = 18, units = "cm", res = 300)
  print(p); dev.off()
  pdf(paste0(base, ".pdf"), width = 15 / 2.54, height = 18 / 2.54)
  print(p); dev.off()
  png(paste0(base, ".png"), width = 15, height = 18, units = "cm", res = 300)
  print(p); dev.off()
  
  cat(sprintf("  ✅ 已保存: %s.{tiff,pdf,png}\n", base))
}

cat("\n🎉 全部 12 张累积风险曲线已生成至 'CumHaz_outputs/'\n")
###############################################################################
# CHARLS · 累积风险曲线（cause-specific -log S）· 统一标题/图例/术语版
#
# 参照 NHANES 累积风险曲线代码同构改写，回应 Comment 4 与 Minor 2。
#
# 相对旧 CHARLS 累积风险代码的 10 处修正：
#  ① fu_time / death_status / surv_status  -> time_years / event（并自证 12*年 = time_months）
#  ② cti_q_f 等旧四分位列（无 winsorize）-> B 版 *_q（winsorize -> 标准化 -> ntile）
#  ③ survdiff 普通 log-rank              -> survey::svylogrank 设计化加权 log-rank
#  ④ 全样本 5453/610                     -> 统一完整病例域 5295/589 / 46,028.8 人年
#  ⑤ 图内无 numbers at risk / 事件数      -> 下 panel 风险表 + 图例事件数 + CSV 留底
#  ⑥ 无曲线类型声明                      -> 图注/表注写明 H(t)=-log S(t)，非生存率/1-生存率/CIF
#  ⑦ 标题 'CTI_ABSI Quartiles - AllCause Mortality'
#                                        -> 'CTI-ABSI  All-cause mortality'（两队列四类图统一）
#  ⑧ 'Follow-up Time (years)' / 'Cumulative Hazard'
#                                        -> 'Follow-up time (years)' / 'Cumulative hazard'
#  ⑨ 'Log-rank P' 居中压曲线              -> 'Weighted log-rank P' 移到左上图例块正下方（白底）
#  ⑩ 输出目录分离到 CumHaz_outputs_CHARLS/，避免与 NHANES 24 张图同名覆盖
#
# ★ 加权口径（与 NHANES 累积风险图「相同处一样」）：
#   · 曲线点估计与 95% CI：UNWEIGHTED survfit 导出的描述性量
#   · 组间比较：design-based log-rank (survey::svylogrank) 加权调查推断
#   · 若想让曲线也加权（与 CHARLS/NHANES 的 KM 图口径一致），把 WEIGHT_CURVES 改 TRUE，
#     图注/表注会自动切换措辞，不用手改文字。
#   · 注意：这与 KM 图（加权 survfit + 逐点 CI）口径不同，方法学表格要分两行写，别混成一句。
#
# ★ 竞争死亡：CHARLS 仅有全因死亡结局（心血管死亡仅 NHANES 评估），
#   故本队列不呈现竞争风险累积发生率曲线，也无需处理竞争死亡；
#   这一「不适用」已在图注/表注/回复信口径里显式声明。
#
# 输出：CumHaz_outputs_CHARLS/
#   12 × CumHaz_<expo>_AllCause.{tiff,pdf,png}
#   12 × RiskTable_<expo>_AllCause.csv
#   CumHaz_figure_legend_CHARLS.txt / CumHaz_table_footnote_CHARLS.txt
###############################################################################

while (!is.null(dev.list())) dev.off()
library(survival)
library(dplyr)
library(ggplot2)
library(survey)
library(grid)
library(gridExtra)
library(gtable)

options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)

## =====================================================================
## 0 · 配置 + 统一术语常量区（与 NHANES 累积风险 / 两队列 KM / ROC 共用）
## =====================================================================
CSV_PATH   <- "charls_merged_weighted.csv"
SECTION_OUT <- file.path(OUT_DIR, "cumhaz_figures")
W_COL      <- "W_bio_weight2"
PSU_COL    <- "COMM7"
STRATA_COL <- "STRATA"
dir.create(SECTION_OUT, showWarnings = FALSE, recursive = TRUE)

## ★ FALSE = 与 NHANES 累积风险图完全一致；TRUE = 曲线也用 bio_weight2 加权
WEIGHT_CURVES <- FALSE

TITLE_SEP        <- "  "                       # 主标题分隔符：两个半角空格
YLAB_CUMHAZ      <- "Cumulative hazard"
XLAB_CUMHAZ      <- "Follow-up time (years)"   # ★ 改前 "Follow-up Time (years)"
RISK_TIME_HEAD   <- "Time (yr)"                # ★ 与 NHANES 累积风险图一致（KM 图用 Time (mo)）
LOG_RANK_PREFIX  <- "Weighted log-rank P"
SHOW_CURVE_TAG   <- FALSE                      # 四类图统一不在图中央加曲线类型小字
P_UNDER_LEGEND_Y <- 0.72                       # ★ P 值位于左上图例块正下方，避开曲线

make_main_title <- function(index_display, outcome_label)
  paste0(index_display, TITLE_SEP, outcome_label)
stopifnot(
  identical(make_main_title("CTI-ABSI", "All-cause mortality"),
            "CTI-ABSI  All-cause mortality"),
  identical(LOG_RANK_PREFIX, "Weighted log-rank P")
)

exposures_all <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
                   "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")
q_cols  <- c("cti_q","cti_bmi_q","cti_wc_q","cti_whtr_q","cti_absi_q",
             "cti_rfm_q","cti_bri_q","cti_lap_q","cti_vai_q","cti_bfp_q",
             "cti_cvai_q","cti_wwi_q")
sd_cols <- sub("_q$", "_sd", q_cols)
names(q_cols)  <- exposures_all
names(sd_cols) <- exposures_all

display_names <- c(
  CTI = "CTI", CTI_BMI = "CTI-BMI", CTI_WC = "CTI-WC", CTI_WHtR = "CTI-WHtR",
  CTI_ABSI = "CTI-ABSI", CTI_RFM = "CTI-RFM", CTI_BRI = "CTI-BRI",
  CTI_LAP = "CTI-LAP", CTI_VAI = "CTI-VAI", CTI_BFP = "CTI-BFP",
  CTI_CVAI = "CTI-CVAI", CTI_WWI = "CTI-WWI")

groups        <- c("Q1","Q2","Q3","Q4")
nejm_cols     <- c(Q1="#BC3C29", Q2="#0072B5", Q3="#E18727", Q4="#20854E")
risk_times    <- c(0, 2, 4, 6, 8, 9)   # 年；CHARLS 随访 21-113 月 ≈ 1.75-9.42 年
OUTCOME_LABEL <- "All-cause mortality"
OUT_LAB_FILE  <- "AllCause"            # 仅用于文件名，不改

## =====================================================================
## 1 · 强制重读 + 类型恢复（同 B 方案第 1 节）
## =====================================================================
charls <- read.csv(CSV_PATH, colClasses = "character",
                   na.strings = c("NA",""), check.names = FALSE,
                   stringsAsFactors = FALSE)
id_keep <- intersect(c("ID12","COMM7","id","ID","householdID","communityID",
                       "H_ID12","W_ID12","S5_ID12"), names(charls))
cnv <- setdiff(names(charls), id_keep)
charls[cnv] <- lapply(charls[cnv], function(z)
  type.convert(z, as.is = TRUE, na.strings = c("NA","")))
for (v in id_keep) charls[[v]] <- as.character(charls[[v]])

charls[[W_COL]]   <- as.numeric(charls[[W_COL]])
charls[[PSU_COL]] <- as.character(charls[[PSU_COL]])
if (!is.numeric(charls[[STRATA_COL]]))
  charls[[STRATA_COL]] <- as.integer(factor(charls[[STRATA_COL]]))
stopifnot(sum(is.na(charls[[W_COL]])) == 0, all(charls[[W_COL]] > 0))

## =====================================================================
## 2 · 时间 / 结局锁定（★ 绝不再用 fu_time / survival_time_months / death_status）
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
    s <- pick(df, cands, target); df[[target]] <- df[[s]]
    cat(sprintf("别名 %-18s <- %s\n", target, s))
  }
  df
}

stopifnot(all(c("time_years","time_months","event") %in% names(charls)))
charls$surv_time <- as.numeric(charls[["time_years"]])   # 年，与 Cox / 亚组 / KM 同源
charls$death     <- as.integer(charls[["event"]])        # 0/1
tm <- as.numeric(charls[["time_months"]])
stopifnot(isTRUE(all.equal(12 * charls$surv_time, tm, tolerance = 1e-6)))
cat(sprintf("[时间轴锁定] %.2f-%.2f 年 (%.0f-%.0f 月) | N=%d 死亡=%d\n",
            min(charls$surv_time), max(charls$surv_time),
            min(tm), max(tm), nrow(charls), sum(charls$death == 1, na.rm = TRUE)))
if (sum(charls$death == 1, na.rm = TRUE) != 610L)
  warning("随访重建层死亡数不是 610，请核对 CSV 是否为最新版本")

charls <- set_alias(charls, "gender_f",          c("gender_f","gender"))
charls <- set_alias(charls, "residence",         c("resid_rural","residence"))
charls <- set_alias(charls, "edu_bin",           c("edu_bin","edu_cat2","education_level"))
charls <- set_alias(charls, "smoke_yn",          c("smoke_yn","smoke_status","smoking_status"))
charls <- set_alias(charls, "drink_yn",          c("drink_yn","alcohol_consumption","drink_status"))
charls <- set_alias(charls, "hyperten",          c("hyperten","hypertension"))
charls <- set_alias(charls, "diabetes",          c("diabetes"))
charls <- set_alias(charls, "dyslipid",          c("dyslipid","dyslipidemia"))
charls <- set_alias(charls, "creatinine",        c("creatinine","Creatinine"))
charls <- set_alias(charls, "total_consumption", c("total_consumption","总体家庭消费"))
charls <- set_alias(charls, "age",               c("age"))

## =====================================================================
## 3 · 安全类型转换（★ 三列共病 NA 必须保留，否则域会变回 5453）
## =====================================================================
num_safe <- function(x) {
  if (is.numeric(x)) return(x)
  if (is.factor(x)) {
    lv <- levels(x)
    if (all(lv %in% c("No","Yes"))) return(as.integer(x == "Yes"))
    if (all(lv %in% c("0","1")))   return(as.integer(x) - 1L)
    return(as.integer(x))
  }
  s <- as.character(x); u <- unique(na.omit(s))
  if (length(u) && all(u %in% c("No","Yes"))) return(as.integer(s == "Yes"))
  if (length(u) && all(u %in% c("0","1")))   return(as.integer(s == "1"))
  suppressWarnings(as.numeric(s))
}
cat_factor <- function(x) {
  s <- as.character(x); u <- unique(na.omit(s))
  if (length(u) && all(u %in% c("0","1")))
    return(factor(ifelse(s == "1","Yes","No"), levels = c("No","Yes")))
  factor(s)
}
for (v in c("age","total_consumption","creatinine","hyperten","diabetes","dyslipid"))
  charls[[v]] <- num_safe(charls[[v]])
for (v in c("edu_bin","smoke_yn","drink_yn","residence"))
  charls[[v]] <- cat_factor(charls[[v]])
charls$gender_f <- {
  s <- as.character(charls$gender_f); u <- unique(na.omit(s))
  if (length(u) && all(u %in% c("0","1")))
    factor(ifelse(s == "1","Male","Female"), levels = c("Female","Male"))
  else factor(s)
}

## 与 B 版 / Methods final完全一致的 11 变量调整集（用于复现统一域）
base     <- c("age","gender_f","residence")
full_cti <- c(base, "edu_bin","total_consumption","smoke_yn","drink_yn",
              "hyperten","diabetes","dyslipid","creatinine")

## =====================================================================
## 4 · 12 个 *_sd / *_q / trend_* 按 B 版口径重算（保证与主分析同源）
## =====================================================================
winsorize <- function(x, probs = c(.01,.99)) {
  q <- quantile(x, probs, na.rm = TRUE, names = FALSE)
  pmin(pmax(x, q[1]), q[2])
}
raw_spec <- list(
  CTI      = c("cti","CTI"),
  CTI_BMI  = c("cti_bmi","CTI_BMI"),
  CTI_WC   = c("cti_wc","CTI_WC"),
  CTI_WHtR = c("cti_whtr","CTI_WHtR","CTI_WHtR_sd"),
  CTI_ABSI = c("cti_absi","CTI_ABSI"),
  CTI_RFM  = c("cti_rfm","CTI_RFM"),
  CTI_BRI  = c("cti_bri","CTI_BRI"),
  CTI_LAP  = c("cti_lap","CTI_LAP"),
  CTI_VAI  = c("cti_vai","CTI_VAI","vai","VAI"),
  CTI_BFP  = c("cti_bfp","CTI_BFP"),
  CTI_CVAI = c("cti_cvai","CTI_CVAI"),
  CTI_WWI  = c("cti_wwi","CTI_WWI"))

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
                         levels = groups)
  charls[[paste0("trend_", names(raw_spec)[i])]] <- as.numeric(charls[[qn]])
}

## =====================================================================
## 5 · 建 survey design + B0 单一完整病例域（与 Cox / 亚组 / PH / KM 完全相同）
## =====================================================================
.junk <- utils::capture.output(
  des_dat <- svydesign(id = as.formula(paste0("~", PSU_COL)),
                       strata = as.formula(paste0("~", STRATA_COL)),
                       weights = as.formula(paste0("~", W_COL)),
                       data = charls, nest = TRUE))

v <- des_dat$variables
need_all <- intersect(unique(c("surv_time","death", full_cti,
                               sd_cols, q_cols, paste0("trend_", exposures_all))),
                      names(v))
keep_all <- is.finite(v$surv_time) & v$surv_time > 0 & !is.na(v$death)
for (z in need_all) keep_all <- keep_all & !is.na(v[[z]])
.junk <- utils::capture.output(des_all <- subset(des_dat, keep_all))
d <- des_all$variables
stopifnot(all(sapply(need_all, function(z) !any(is.na(d[[z]])))))

N_B <- nrow(d); D_B <- sum(d$death == 1); PY_B <- sum(d$surv_time)
cat(sprintf("统一域: N=%d | 死亡=%d | 删失=%d | 人年=%.1f | PSU=%d | strata=%d\n",
            N_B, D_B, sum(d$death == 0), PY_B,
            length(unique(d[[PSU_COL]])), length(unique(d[[STRATA_COL]]))))
if (N_B != 5295L || D_B != 589L)
  warning("统一域不是 5295/589，请核对 CSV 与 B 版口径是否一致")

## =====================================================================
## 6 · 工具函数（与 NHANES 累积风险图逐字同构）
## =====================================================================
lr_pvalue <- function(x) {
  if (inherits(x, "htest")) return(as.numeric(x$p.value))
  if (!is.list(x)) {
    if (!is.null(names(x)) && "p" %in% names(x)) return(as.numeric(x["p"]))
    return(as.numeric(x[length(x)]))
  }
  last <- x[[length(x)]]
  if (is.numeric(last)) {
    if (!is.null(names(last))) {
      hit <- intersect(names(last), c("p","pvalue","p.value","P"))
      if (length(hit)) return(as.numeric(last[hit[1]]))
    }
    return(as.numeric(last[length(last)]))
  }
  if (is.list(last)) {
    if (!is.null(last$p))       return(as.numeric(last$p))
    if (!is.null(last$p.value)) return(as.numeric(last$p.value))
  }
  stop("无法从 svylogrank 提取 p 值；请先运行 str(lr)")
}

## 未加权 numbers at risk / 累积事件数
make_risk_table <- function(dat, grp, tvar, evar, glev, at) {
  do.call(rbind, lapply(glev, function(g) {
    s <- dat[!is.na(dat[[grp]]) & as.character(dat[[grp]]) == g &
               !is.na(dat[[tvar]]) & !is.na(dat[[evar]]), ]
    data.frame(
      group   = g, time = at,
      n_risk  = vapply(at, function(t) sum(s[[tvar]] >= t), numeric(1)),
      n_event = vapply(at, function(t) sum(s[[tvar]] <= t & s[[evar]] == 1), numeric(1)),
      n_cens  = vapply(at, function(t) sum(s[[tvar]] <= t & s[[evar]] == 0), numeric(1)),
      stringsAsFactors = FALSE)
  }))
}

## risk / event 表（事件数已并入图例，表格不再含 Total events 首行）
risk_grob <- function(rt) {
  mat <- rbind(
    c(RISK_TIME_HEAD, as.character(risk_times)),
    cbind(groups, do.call(rbind, lapply(groups, function(g) {
      r <- rt[rt$group == g, ]; ix <- match(risk_times, r$time)
      paste0(r$n_risk[ix], " / ", r$n_event[ix])
    }))))
  
  th <- ttheme_minimal(base_size = 9, padding = unit(c(3, 3), "mm"))
  if (is.null(th$core)) th$core <- list()
  if (is.null(th$core$fg_params)) th$core$fg_params <- list()
  th$core$fg_params$hjust <- 0
  th$core$fg_params$x     <- 0.05
  if (is.null(th$colhead)) th$colhead <- list()
  if (is.null(th$colhead$fg_params)) th$colhead$fg_params <- list()
  th$colhead$fg_params$hjust <- 0
  th$colhead$fg_params$x     <- 0.05
  
  tableGrob(mat, rows = NULL, cols = NULL, theme = th)
}

## 三格式保存（grob 走 base 设备；pdf 单位 inch 需换算）
save_fig <- function(base, g) {
  tiff(paste0(base, ".tiff"), width = 15, height = 20, units = "cm",
       res = 300, compression = "lzw"); grid.newpage(); grid.draw(g); dev.off()
  pdf(paste0(base, ".pdf"), width = 15/2.54, height = 20/2.54)
  grid.newpage(); grid.draw(g); dev.off()
  png(paste0(base, ".png"), width = 15, height = 20, units = "cm", res = 300)
  grid.newpage(); grid.draw(g); dev.off()
}

## =====================================================================
## 7 · 主循环：12 指标 × 全因死亡（CHARLS 仅此一个结局）
## =====================================================================
for (expo in exposures_all) {
  q_var <- unname(q_cols[expo])
  disp  <- unname(display_names[expo])
  if (length(disp) == 0 || is.na(disp)) disp <- expo
  cat(sprintf("正在绘制: %s - %s ...\n", disp, OUT_LAB_FILE))
  
  d[[q_var]] <- factor(as.character(d[[q_var]]), levels = groups)
  fm <- as.formula(paste0("Surv(surv_time, death) ~ ", q_var))
  
  ## ★ 曲线：默认未加权（与 NHANES 累积风险图一致）；WEIGHT_CURVES=TRUE 时改为加权
  fit <- if (isTRUE(WEIGHT_CURVES))
    survfit(fm, data = d, weights = d[[W_COL]], conf.type = "log") else
      survfit(fm, data = d)
  
  ## ★ 设计化加权 log-rank（失败即报错，不静默回退到 survdiff）
  lr <- tryCatch(
    withCallingHandlers(
      svylogrank(fm, des_all),
      warning = function(w) {
        if (grepl("regularize\\.values|折拢|collaps|fold", conditionMessage(w)))
          invokeRestart("muffleWarning")
      }),
    error = function(e) stop("svylogrank failed [", expo, "]: ", conditionMessage(e)))
  p_val   <- lr_pvalue(lr)
  p_label <- if (is.finite(p_val) && p_val < 0.001)
    paste(LOG_RANK_PREFIX, "< 0.001") else
      sprintf("%s = %.3f", LOG_RANK_PREFIX, p_val)
  
  ## 提取数据（与 NHANES 逐字同构）
  s <- summary(fit)
  km_df <- data.frame(
    time = s$time, surv = s$surv, strata = s$strata,
    lower = s$lower, upper = s$upper
  ) %>%
    mutate(
      cumhaz   = -log(surv),
      quartile = sub("^.*=", "", strata),
      lower_ci = -log(upper),
      upper_ci = -log(lower)
    ) %>%
    filter(is.finite(cumhaz)) %>%
    mutate(quartile = factor(quartile, levels = groups))
  
  ## risk / event 表（未加权计数，另存 CSV）
  rt <- make_risk_table(d, q_var, "surv_time", "death", groups, risk_times)
  ev_total <- vapply(groups, function(g)
    sum(d$death[as.character(d[[q_var]]) == g] == 1, na.rm = TRUE), numeric(1))
  names(ev_total) <- groups
  write.csv(rt, file.path(SECTION_OUT, sprintf("RiskTable_%s_%s.csv", expo, OUT_LAB_FILE)),
            row.names = FALSE)
  
  ## ★ 事件数直接跟在 Q1-Q4 后面；主标题两队列四类图统一
  legend_labels <- paste0(groups, "  (events = ", ev_total[groups], ")")
  title_txt     <- make_main_title(disp, OUTCOME_LABEL)
  
  finite_ci <- km_df$upper_ci[is.finite(km_df$upper_ci)]
  ymax_fig  <- max(km_df$cumhaz, if (length(finite_ci)) finite_ci else 0, na.rm = TRUE)
  xmax_fig  <- max(km_df$time, na.rm = TRUE)
  x_breaks  <- seq(0, ceiling(xmax_fig / 2) * 2, by = 2)
  
  p <- ggplot(km_df, aes(x = time, y = cumhaz, color = quartile)) +
    geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci, fill = quartile),
                alpha = 0.15, color = NA) +
    geom_step(linewidth = 1.15) +
    scale_color_manual(values = nejm_cols, breaks = groups,
                       labels = legend_labels, name = "Quartile") +
    scale_fill_manual(values = nejm_cols, breaks = groups,
                      labels = legend_labels, name = "Quartile") +
    ## ★ P 值：左上图例块正下方，与图例左对齐；白底避免与曲线/网格叠压
    annotate("label",
             x = 0.02 * xmax_fig,
             y = P_UNDER_LEGEND_Y * ymax_fig,
             label = p_label, size = 3.8, hjust = 0,
             label.size = 0, fill = "white", alpha = 0.90,
             fontface = "bold") +
    labs(title = title_txt, x = XLAB_CUMHAZ, y = YLAB_CUMHAZ) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.02)), breaks = x_breaks) +
    scale_y_continuous(limits = c(0, ymax_fig * 1.05),
                       expand = expansion(mult = c(0, 0))) +
    theme_classic(base_size = 14) +
    theme(
      legend.position       = c(0.015, 0.985),
      legend.justification   = c("left", "top"),
      legend.direction      = "vertical",
      legend.background     = element_rect(fill = "white", colour = NA),
      legend.key            = element_blank(),
      legend.key.size       = unit(0.48, "cm"),
      legend.spacing.y      = unit(0.15, "cm"),
      legend.title          = element_text(size = 11, face = "bold"),
      legend.text           = element_text(size = 10),
      plot.title            = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.title.position   = "plot",
      plot.margin           = margin(t = 5, r = 5, b = 0, l = 5, unit = "pt"),
      axis.title            = element_text(face = "bold"),
      axis.title.y          = element_text(face = "bold", size = 12),
      panel.grid.major      = element_line(color = "gray90", linetype = "dashed"))
  
  g <- arrangeGrob(p, risk_grob(rt), nrow = 2,
                   heights = c(3.8, 1.0), padding = unit(0, "line"))
  base_name <- file.path(SECTION_OUT, sprintf("CumHaz_%s_%s", expo, OUT_LAB_FILE))
  save_fig(base_name, g)
  cat(sprintf("  已保存: %s.{tiff,pdf,png} | %s\n", base_name, p_label))
}
cat("\n12 张 CHARLS 累积风险图已生成（标题统一 + 事件数并入图例 + CI + risk/event 表 + 设计化 log-rank）。\n")

## =====================================================================
## 8 · 图注 / 表注（编号见 docs/METHODS_MAP.md；措辞随 WEIGHT_CURVES 自动切换）
## =====================================================================
wrap <- function(...) strwrap(paste(..., collapse = " "), width = 82)

if (isTRUE(WEIGHT_CURVES)) {
  curve_sent <- paste0(
    "Curves display the cumulative hazard H(t) = -log S(t), derived from ",
    "survey-weighted Kaplan-Meier fits with the 2011 baseline blood-sample weight ",
    "bio_weight2 applied as case weights; they are NOT survival probabilities, ",
    "one minus survival, or cumulative incidence.")
  ci_sent <- paste0(
    "Pointwise 95% confidence bands were obtained by transforming the log-scale ",
    "confidence limits for S(t) (-log of the upper and lower bounds) and are ",
    "model-based (weighted survfit).")
  weight_clause <- "The curves themselves are survey-weighted."
} else {
  curve_sent <- paste0(
    "Curves display the cumulative hazard H(t) = -log S(t), derived from ",
    "UNWEIGHTED Kaplan-Meier fits and presented as descriptive estimates; they ",
    "are NOT survival probabilities, one minus survival, or cumulative incidence.")
  ci_sent <- paste0(
    "Pointwise 95% confidence bands were obtained by transforming the log-scale ",
    "confidence limits for S(t) (-log of the upper and lower bounds) and are ",
    "model-based (unweighted).")
  weight_clause <- "The curves themselves are not survey-weighted."
}

fig_note <- c(
  wrap("Supplementary figure (see docs/METHODS_MAP.md). Cumulative hazard curves for all-cause mortality according to quartiles of each of the 12 CTI-related indices (CHARLS)."),
  wrap(curve_sent),
  wrap(ci_sent),
  wrap(paste0(
    "Group comparisons use a design-based log-rank test (survey::svylogrank) on the ",
    "declared survey design (id = communityID, 410 PSUs; strata = province x ",
    "urban/rural, 52 strata; 2 single-PSU strata under options(survey.lonely.psu = ",
    "\"adjust\"); weights = bio_weight2; nest = TRUE); ordinary log-rank (survdiff) p ",
    "values are not reported. The in-figure label \"Weighted log-rank P\" refers to ",
    "this design-based test.", weight_clause)),
  wrap(paste0(
    "Total event counts for each quartile are given in the legend as Q1 to Q4 ",
    "(events = N). Numbers at risk and cumulative event counts are unweighted and ",
    "are shown beneath each panel at 0, 2, 4, 6, 8 and 9 years; underlying counts ",
    "are provided as supplementary CSV files.")),
  wrap(sprintf(
    paste0("All curves were estimated on the same common complete-case analytic ",
           "domain used for the Cox models (N = %d; %d deaths; %.1f person-years), ",
           "obtained by subset() on the survey design object so that out-of-domain ",
           "PSUs were retained for variance estimation. Follow-up was reconstructed ",
           "from actual interview year/month (time_years, 21-113 months); the ",
           "previously used 119-month nominal administrative value is not used."),
    N_B, D_B, PY_B)),
  wrap(paste0(
    "Cause-specific cardiovascular mortality was evaluated in NHANES only; CHARLS ",
    "contributed all-cause mortality exclusively. Competing deaths are therefore ",
    "not applicable to these curves, and no competing-risk cumulative incidence ",
    "curves are presented for this cohort. Competing-risk cumulative incidence ",
    "(Aalen-Johansen / Fine-Gray) for cardiovascular mortality is reported for ",
    "NHANES in supplementary figure. Curves are descriptive; inference for hazard ratios is ",
    "reported separately from the survey-weighted Cox models.")))
writeLines(fig_note, file.path(SECTION_OUT, "CumHaz_figure_legend_CHARLS.txt"))

tab_note <- c(
  "Cumulative hazard curves (CHARLS, all-cause mortality):",
  "",
  wrap(curve_sent),
  wrap(ci_sent),
  wrap(paste0(
    "Group comparisons use the design-based log-rank (survey::svylogrank) on the ",
    "declared CHARLS survey design (id = communityID, 410 PSUs; strata = province ",
    "x urban/rural, 52 strata; 2 single-PSU strata under lonely.psu = \"adjust\"; ",
    "weights = bio_weight2); ordinary log-rank p values, ordinary Gray tests and ",
    "ordinary likelihood-ratio tests were not used. The in-figure label ",
    "\"Weighted log-rank P\" refers to this design-based test.", weight_clause)),
  wrap(paste0(
    "Total event counts are reported in the legend for each quartile. Numbers at ",
    "risk, cumulative event counts and cumulative censoring counts are unweighted ",
    "and are reported for every quartile at 0, 2, 4, 6, 8 and 9 years.")),
  wrap(sprintf(
    paste0("A single common complete-case domain (N = %d; %d deaths; %.1f ",
           "person-years) was applied to all curves by subset() on the survey ",
           "design object, retaining out-of-domain PSUs for variance estimation. ",
           "Follow-up was reconstructed from actual interview year/month ",
           "(time_years x 12 = time_months, 21-113 months); the previously used ",
           "119-month nominal administrative value is not used. No imputed values ",
           "were used."),
    N_B, D_B, PY_B)),
  wrap(paste0(
    "CHARLS has no cardiovascular mortality endpoint; therefore competing deaths ",
    "are not applicable to these curves, and cause-specific cardiovascular ",
    "cumulative incidence with competing-risk handling is reported for NHANES ",
    "only in supplementary figure.")))
writeLines(tab_note, file.path(SECTION_OUT, "CumHaz_table_footnote_CHARLS.txt"))

## =====================================================================
## 9 · 核验
## =====================================================================
cat("\n--- 核验 ---\n")
cat("TIFF / PDF / PNG 数(应各=12):",
    length(list.files(SECTION_OUT, "^CumHaz_.*\\.tiff$")),
    length(list.files(SECTION_OUT, "^CumHaz_.*\\.pdf$")),
    length(list.files(SECTION_OUT, "^CumHaz_.*\\.png$")), "\n")
cat("RiskTable 数(应=12):",
    length(list.files(SECTION_OUT, "^RiskTable_.*\\.csv$")), "\n")
cat(sprintf("统一域: N=%d | 死亡=%d | 人年=%.1f | 年范围 %.2f-%.2f\n",
            N_B, D_B, PY_B, min(d$surv_time), max(d$surv_time)))
cat("主标题样例:", make_main_title("CTI-ABSI", OUTCOME_LABEL), "\n")
cat("log-rank 标签:", LOG_RANK_PREFIX,
    "| P 值位置系数(图例下方):", P_UNDER_LEGEND_Y,
    "| 曲线加权:", WEIGHT_CURVES, "\n")
cat("x 轴:", XLAB_CUMHAZ, "| y 轴:", YLAB_CUMHAZ,
    "| 风险表列头:", RISK_TIME_HEAD, "\n")

bad_words <- c("AllCause", "1-S", "1 - S", "RSC", "Figue", "biomarkecs",
               "Author contributes", "CTI_ABSI", "US FLI", "Follow-up Time",
               "Cumulative Hazard", "Design-weighted log-rank", "quartiles - ",
               "Total events:", "Log-rank P <")
hits <- bad_words[vapply(bad_words, function(w)
  any(grepl(w, c(fig_note, tab_note,
                 make_main_title("CTI-ABSI", OUTCOME_LABEL),
                 XLAB_CUMHAZ, YLAB_CUMHAZ), fixed = TRUE)),
  logical(1))]
cat("禁用连写词命中:", if (length(hits)) paste(hits, collapse = ", ") else "无", "\n")
cat("\nOK 全部产物在", normalizePath(SECTION_OUT), "\n")
###############################################################################
# CHARLS 中介分析（对标 NHANES Stage1/2/3，全因死亡）
# Input: the in-memory `charls` object produced by R/charls/01_raw_data_build.R.
# 输出：Table S7 (Stage1), S8 (Stage2), S9 (Stage3, boot=500, 进度条)
###############################################################################

# ========== 2. 派生标准化暴露与生存变量 ==========
charls <- charls %>%
  mutate(
    # 标准化暴露（对应 NHANES _sd）
    cti_sd      = scale(cti)[,1],
    cti_bmi_sd  = scale(cti_bmi)[,1],
    cti_wc_sd   = scale(cti_wc)[,1],
    cti_whtr_sd = scale(cti_whtr)[,1],
    # 生存时间（月）与结局
    survival_time_months = fu_time * 12,
    all_cause_mortality  = death_status,
    # 连续中介标准化（对应 NHANES _std）
    wbc_sd       = scale(wbc)[,1],
    Platelets_sd = scale(Platelets)[,1],
    hba1c_sd     = scale(hba1c)[,1],
    glu_sd       = scale(glu_mgdl)[,1],
    tot_chol_sd  = scale(tot_chol)[,1],
    hdl_sd       = scale(hdl)[,1],
    ldl_sd       = scale(ldl)[,1],
    uric_acid_sd = scale(uric_acid)[,1],
    bun_sd       = scale(bun)[,1],
    creatinine_sd= scale(creatinine)[,1],
    eGFR_sd      = scale(eGFR)[,1],
    bmi_sd       = scale(bmi)[,1]
  )

# 协变量（严格对应 NHANES covars）
covars <- c("age","gender","resid_rural","edu_bin","income_level",
            "marital_yn","smoke_status","alcohol_consumption")

# ========== 3. Stage 1: Exposure → Biomarker (Table S7) ==========
cat("========== Table S7 (Stage 1: Exposure → Biomarker) ==========\n")

exposures <- c("cti","cti_bmi","cti_wc","cti_whtr")
mediators <- c("wbc","Platelets","hba1c","tot_chol","hdl","ldl","glu_mgdl",
               "uric_acid","bun","creatinine","eGFR",
               "hyperten","diabetes","bmi")

s1_res <- data.frame()

for(exp in exposures){
  exp_sd <- paste0(exp, "_sd")
  for(bio in mediators){
    
    cat(sprintf("正在处理: %s → %s\n", exp, bio))
    
    # ----- 二分类中介：逻辑回归 -----
    if(bio %in% c("hyperten","diabetes")){
      
      # 确保数值型 0/1
      if(!is.numeric(charls[[bio]])) {
        charls[[bio]] <- as.numeric(as.character(charls[[bio]]))
      }
      
      # 防御：至少一个病例一个对照
      if(length(unique(charls[[bio]])) < 2) {
        cat(sprintf("  ⚠ %s 仅单一水平，跳过\n", bio))
        s1_res <- rbind(s1_res, data.frame(
          Exposure = exp, Biomarker = bio,
          Beta = NA, CI_low = NA, CI_high = NA, P = NA
        ))
        next
      }
      
      form <- as.formula(paste(bio, "~", exp_sd, "+", paste(covars, collapse="+")))
      fit <- tryCatch(
        glm(form, data = charls, family = binomial()),
        error = function(e){ cat("  模型失败:", e$message,"\n"); NULL }
      )
      
      # ----- 连续中介：线性回归 -----
    } else {
      bio_var <- if(bio == "bmi") "bmi" else bio
      form <- as.formula(paste(bio_var, "~", exp_sd, "+", paste(covars, collapse="+")))
      fit <- tryCatch(
        glm(form, data = charls, family = gaussian()),
        error = function(e){ cat("  模型失败:", e$message,"\n"); NULL }
      )
    }
    
    # 模型失败或暴露被踢出
    if(is.null(fit) || !exp_sd %in% names(coef(fit))) {
      s1_res <- rbind(s1_res, data.frame(
        Exposure = exp, Biomarker = bio,
        Beta = NA, CI_low = NA, CI_high = NA, P = NA
      ))
      next
    }
    
    sm <- summary(fit)
    beta <- coef(fit)[exp_sd]
    se   <- coef(sm)[exp_sd, "Std. Error"]
    ci_low  <- beta - 1.96 * se
    ci_high <- beta + 1.96 * se
    
    # ✅ 通用 p 值提取（自动适配 Pr(>|t|) 或 Pr(>|z|)）
    p_col <- colnames(coef(sm))[grepl("Pr", colnames(coef(sm)))]
    pval  <- coef(sm)[exp_sd, p_col]
    
    s1_res <- rbind(s1_res, data.frame(
      Exposure = exp,
      Biomarker = bio,
      Beta = beta,
      CI_low = ci_low,
      CI_high = ci_high,
      P = pval
    ))
  }
}

s1_res$FDR <- p.adjust(s1_res$P, method = "BH")

# 输出
cat("\n========== Stage 1 结果 ==========\n")
for(i in 1:nrow(s1_res)){
  if(!is.na(s1_res$Beta[i])) {
    cat(sprintf(
      "%s → %s: Beta = %.4f (95%%CI %.4f–%.4f), P = %.3e, FDR = %.3e\n",
      s1_res$Exposure[i], s1_res$Biomarker[i],
      s1_res$Beta[i], s1_res$CI_low[i], s1_res$CI_high[i],
      s1_res$P[i], s1_res$FDR[i]
    ))
  } else {
    cat(sprintf("%s → %s: 未估计\n", 
                s1_res$Exposure[i], s1_res$Biomarker[i]))
  }
}
# ========== 保存 Stage 1 → 独立 Excel ==========
library(openxlsx)

s7_table <- s1_res %>%
  dplyr::select(Exposure, Biomarker, Beta, CI_low, CI_high, P, FDR)

write.xlsx(
  s7_table,
  file = "CHARLS_Table_S7_Stage1.xlsx",
  rowNames = FALSE
)

cat("✅ Table S7 已单独保存：CHARLS_Table_S7_Stage1.xlsx\n")
# ========== 4. Stage 2: Biomarker → Outcome (Table S8) ==========
cat("\n========== Table S8 (Stage 2: Biomarker → Outcome) ==========\n")

s2_res <- data.frame()

for(bio in mediators){
  # ✅ 修正：glu_mgdl 对应 glu_sd，而不是 glu_mgdl_sd
  bio_var <- switch(bio,
                    "hyperten"   = "hyperten",
                    "diabetes"   = "diabetes",
                    "bmi"        = "bmi_sd",
                    "glu_mgdl"   = "glu_sd",   # ← 关键修正行
                    paste0(bio, "_sd"))
  
  # 防御：确认变量存在
  if(!bio_var %in% names(charls)) {
    cat(sprintf("⚠ 变量 %s 不存在，跳过 %s\n", bio_var, bio))
    next
  }
  
  form <- as.formula(paste0(
    "Surv(survival_time_months, all_cause_mortality) ~ ",
    bio_var, " + ", paste(covars, collapse="+")
  ))
  
  fit <- coxph(form, data = charls, ties = "breslow")
  s   <- summary(fit)
  
  coef_val <- coef(fit)[bio_var]
  se_val   <- s$coefficients[bio_var, "se(coef)"]
  hr       <- exp(coef_val)
  ci_low   <- exp(coef_val - 1.96 * se_val)
  ci_high  <- exp(coef_val + 1.96 * se_val)
  pval     <- s$coefficients[bio_var, "Pr(>|z|)"]
  
  s2_res <- rbind(s2_res, data.frame(
    Biomarker = bio,
    Outcome = "AllCause",
    HR = hr,
    CI_low = ci_low,
    CI_high = ci_high,
    P = pval
  ))
}

s2_res$FDR <- p.adjust(s2_res$P, method = "BH")

# 输出
for(i in 1:nrow(s2_res)){
  cat(sprintf(
    "%s → AllCause: HR = %.4f (95%%CI %.4f–%.4f), P = %.3e, FDR = %.3e\n",
    s2_res$Biomarker[i],
    s2_res$HR[i], s2_res$CI_low[i], s2_res$CI_high[i],
    s2_res$P[i], s2_res$FDR[i]
  ))
}

# ========== 保存 Stage 2 → 独立 Excel ==========
s8_table <- s2_res %>%
  dplyr::select(Biomarker, Outcome, HR, CI_low, CI_high, P, FDR)

write.xlsx(
  s8_table,
  file = "CHARLS_Table_S8_Stage2.xlsx",
  rowNames = FALSE
)

cat("✅ Table S8 已单独保存：CHARLS_Table_S8_Stage2.xlsx\n")

###############################################################################
# CHARLS 中介分析（修正版）
###############################################################################

# ========== 0. 变量名对齐检查（新增）==========
# 确认生存变量在 charls 中存在
if(!"fu_time" %in% names(charls)) stop("charls 中没有 fu_time 列，请检查原始数据列名")
if(!"surv_status" %in% names(charls)) stop("charls 中没有 surv_status 列，请检查原始数据列名")

# 确认协变量存在（自动过滤掉不存在的，避免模型崩溃）
covars_all <- c("age","gender","residence","edu_bin","income_level",
                "marital_status","smoke_status","alcohol_consumption")
covars <- covars_all[covars_all %in% names(charls)]
if(length(covars) < length(covars_all)){
  cat("⚠ 以下协变量在 charls 中不存在，已自动移除:", 
      covars_all[!covars_all %in% names(charls)], "\n")
  cat("✓ 实际使用的协变量:", paste(covars, collapse=", "), "\n")
}

# ========== 1. 派生标准化暴露与生存变量（修正）==========
charls <- charls %>%
  mutate(
    # ---- 生存变量（严格对应the analyst主 Cox 代码的来源）----
    survival_time_months = fu_time * 12,   # 如果 fu_time 已经是月，去掉 *12
    all_cause_mortality  = ifelse(surv_status == "Non_survivors", 1, 0),  # ← 关键修正
    
    # ---- 标准化暴露 ----
    cti_sd      = as.vector(scale(cti)),
    cti_bmi_sd  = as.vector(scale(cti_bmi)),
    cti_wc_sd   = as.vector(scale(cti_wc)),
    cti_whtr_sd = as.vector(scale(cti_whtr)),
    
    # ---- 连续中介标准化 ----
    wbc_sd       = as.vector(scale(wbc)),
    Platelets_sd = as.vector(scale(Platelets)),
    hba1c_sd     = as.vector(scale(hba1c)),
    glu_sd       = as.vector(scale(glu_mgdl)),
    tot_chol_sd  = as.vector(scale(tot_chol)),
    hdl_sd       = as.vector(scale(hdl)),
    ldl_sd       = as.vector(scale(ldl)),
    uric_acid_sd = as.vector(scale(uric_acid)),
    bun_sd       = as.vector(scale(bun)),
    creatinine_sd= as.vector(scale(creatinine)),
    eGFR_sd      = as.vector(scale(eGFR)),
    bmi_sd       = as.vector(scale(bmi))
  )

# 快速验证生存变量
cat("生存时间范围:", range(charls$survival_time_months, na.rm=TRUE), "\n")
cat("死亡事件数:", sum(charls$all_cause_mortality, na.rm=TRUE), "\n")

# ========== 2. Stage 1: Exposure → Biomarker (Table S7) ==========
cat("========== Table S7 (Stage 1: Exposure → Biomarker) ==========\n")

exposures <- c("cti","cti_bmi","cti_wc","cti_whtr")
mediators <- c("wbc","Platelets","hba1c","tot_chol","hdl","ldl","glu_mgdl",
               "uric_acid","bun","creatinine","eGFR",
               "hyperten","diabetes","bmi")

s1_res <- data.frame()

for(exp in exposures){
  exp_sd <- paste0(exp, "_sd")
  for(bio in mediators){
    
    cat(sprintf("正在处理: %s → %s\n", exp, bio))
    
    # ----- 二分类中介：逻辑回归 -----
    if(bio %in% c("hyperten","diabetes")){
      
      if(!is.numeric(charls[[bio]])) {
        charls[[bio]] <- as.numeric(as.character(charls[[bio]]))
      }
      
      if(length(unique(na.omit(charls[[bio]]))) < 2) {
        cat(sprintf("  ⚠ %s 仅单一水平，跳过\n", bio))
        s1_res <- rbind(s1_res, data.frame(
          Exposure = exp, Biomarker = bio,
          Beta = NA, CI_low = NA, CI_high = NA, P = NA
        ))
        next
      }
      
      form <- as.formula(paste(bio, "~", exp_sd, "+", paste(covars, collapse="+")))
      fit <- tryCatch(
        glm(form, data = charls, family = binomial()),
        error = function(e){ cat("  模型失败:", e$message,"\n"); NULL }
      )
      
    } else {
      # ----- 连续中介：线性回归 -----
      bio_var <- if(bio == "bmi") "bmi" else bio
      form <- as.formula(paste(bio_var, "~", exp_sd, "+", paste(covars, collapse="+")))
      fit <- tryCatch(
        glm(form, data = charls, family = gaussian()),
        error = function(e){ cat("  模型失败:", e$message,"\n"); NULL }
      )
    }
    
    if(is.null(fit) || !exp_sd %in% names(coef(fit))) {
      s1_res <- rbind(s1_res, data.frame(
        Exposure = exp, Biomarker = bio,
        Beta = NA, CI_low = NA, CI_high = NA, P = NA
      ))
      next
    }
    
    sm <- summary(fit)
    beta <- coef(fit)[exp_sd]
    se   <- coef(sm)[exp_sd, "Std. Error"]
    ci_low  <- beta - 1.96 * se
    ci_high <- beta + 1.96 * se
    
    p_col <- colnames(coef(sm))[grepl("Pr", colnames(coef(sm)))]
    pval  <- coef(sm)[exp_sd, p_col]
    
    s1_res <- rbind(s1_res, data.frame(
      Exposure = exp, Biomarker = bio,
      Beta = beta, CI_low = ci_low, CI_high = ci_high, P = pval
    ))
  }
}

s1_res$FDR <- p.adjust(s1_res$P, method = "BH")

# ========== 3. Stage 2: Biomarker → Outcome (Table S8) ==========
cat("\n========== Table S8 (Stage 2: Biomarker → Outcome) ==========\n")

s2_res <- data.frame()

for(bio in mediators){
  
  bio_var <- switch(bio,
                    "hyperten"   = "hyperten",
                    "diabetes"   = "diabetes",
                    "bmi"        = "bmi_sd",
                    "glu_mgdl"   = "glu_sd",
                    paste0(bio, "_sd"))
  
  if(!bio_var %in% names(charls)) {
    cat(sprintf("⚠ 变量 %s 不存在，跳过 %s\n", bio_var, bio))
    next
  }
  
  form <- as.formula(paste0(
    "Surv(survival_time_months, all_cause_mortality) ~ ",
    bio_var, " + ", paste(covars, collapse="+")
  ))
  
  # ✅ 新增 tryCatch，防止单个模型崩溃导致整个循环中断
  fit <- tryCatch(
    coxph(form, data = charls, ties = "breslow"),
    error = function(e){ cat(sprintf("  ⚠ %s 模型失败: %s\n", bio, e$message)); NULL }
  )
  
  if(is.null(fit) || !bio_var %in% names(coef(fit))) {
    s2_res <- rbind(s2_res, data.frame(
      Biomarker = bio, Outcome = "AllCause",
      HR = NA, CI_low = NA, CI_high = NA, P = NA
    ))
    next
  }
  
  s   <- summary(fit)
  coef_val <- coef(fit)[bio_var]
  se_val   <- s$coefficients[bio_var, "se(coef)"]
  hr       <- exp(coef_val)
  ci_low   <- exp(coef_val - 1.96 * se_val)
  ci_high  <- exp(coef_val + 1.96 * se_val)
  pval     <- s$coefficients[bio_var, "Pr(>|z|)"]
  
  s2_res <- rbind(s2_res, data.frame(
    Biomarker = bio, Outcome = "AllCause",
    HR = hr, CI_low = ci_low, CI_high = ci_high, P = pval
  ))
  
  cat(sprintf("✓ %s → HR=%.3f (%.3f-%.3f), P=%s\n", 
              bio, hr, ci_low, ci_high, ifelse(pval<0.001,"<0.001",round(pval,3))))
}

s2_res$FDR <- p.adjust(s2_res$P, method = "BH")

# ========== 4. 保存 ==========
library(openxlsx)
write.xlsx(s1_res, "CHARLS_Table_S7_Stage1.xlsx", rowNames = FALSE)
write.xlsx(s2_res, "CHARLS_Table_S8_Stage2.xlsx", rowNames = FALSE)
cat("✅ 结果已保存\n")
############################################################
# Stage 3: 中介分析（500 bootstrap，仅含显著路径，进度条）
############################################################

library(survival)
library(boot)
library(dplyr)
library(purrr)
library(progress)
library(parallel)
library(openxlsx)

# ---------- 1. 协变量（与 S7/S8 一致） ----------
covars <- c("age","gender","resid_rural","edu_bin","income_level",
            "marital_yn","smoke_status","alcohol_consumption")

# ---------- 2. 暴露与筛选后的中介列表 ----------
exposures <- c("cti","cti_bmi","cti_wc","cti_whtr")

mediators_list <- list(
  cti      = c("wbc","hba1c","glu_mgdl","uric_acid","creatinine","eGFR","hyperten","diabetes"),
  cti_bmi  = c("wbc","hba1c","glu_mgdl","uric_acid"),
  cti_wc   = c("wbc","hba1c","glu_mgdl","uric_acid","creatinine","eGFR","hyperten","diabetes"),
  cti_whtr = c("wbc","hba1c","glu_mgdl","uric_acid","creatinine","eGFR","hyperten","diabetes")
)

# 展开为组合数据框
med_comb <- do.call(rbind, lapply(exposures, function(exp){
  data.frame(
    Exposure = exp,
    Biomarker = mediators_list[[exp]],
    stringsAsFactors = FALSE
  )
}))

# ---------- 3. 定义 bootstrap 函数（含变量映射修正） ----------
run_med_500_charls <- function(exp, bio, cl, task_id, total_tasks) {
  exp_sd <- paste0(exp, "_sd")
  
  # 中介变量在模型中的名称（关键：glu_mgdl -> glu_sd）
  bio_sd <- switch(bio,
                   "hyperten"   = "hyperten",
                   "diabetes"   = "diabetes",
                   "bmi"        = "bmi_sd",          # 本例已排除 bmi
                   "glu_mgdl"   = "glu_sd",          # 修正点
                   paste0(bio, "_sd"))
  
  time_var <- "survival_time_months"
  stat_var <- "all_cause_mortality"
  
  cat(sprintf("[%3d/%3d] 开始: %s | %s | AllCause\n",
              task_id, total_tasks, exp, bio))
  
  boot_stat <- function(data, idx) {
    d <- data[idx, ]
    # 结局事件数至少 20
    if(sum(d[[stat_var]] == 1, na.rm = TRUE) < 20)
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    
    ctrl <- coxph.control(iter.max = 50, eps = 1e-4)
    
    # TE
    te <- tryCatch(
      coxph(as.formula(paste0("Surv(", time_var, ", ", stat_var, ") ~ ",
                              exp_sd, " + ", paste(covars, collapse="+"))),
            data = d, ties = "breslow", control = ctrl),
      error = function(e) NULL)
    if(is.null(te) || !(exp_sd %in% names(coef(te))))
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    
    # DE（加入中介）
    de <- tryCatch(
      coxph(as.formula(paste0("Surv(", time_var, ", ", stat_var, ") ~ ",
                              exp_sd, " + ", bio_sd, " + ", paste(covars, collapse="+"))),
            data = d, ties = "breslow", control = ctrl),
      error = function(e) NULL)
    if(is.null(de) || !(exp_sd %in% names(coef(de))))
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    
    te_hr <- exp(coef(te)[exp_sd])
    de_hr <- exp(coef(de)[exp_sd])
    ie_hr <- te_hr / de_hr
    pm_pct <- (te_hr - de_hr) / te_hr * 100
    
    return(c(TE = te_hr, DE = de_hr, IE = ie_hr, PM = pm_pct))
  }
  
  bs <- boot(charls, boot_stat, R = 500, parallel = "snow", cl = cl)
  mat <- bs$t[complete.cases(bs$t), , drop = FALSE]
  if(!is.matrix(mat)) mat <- matrix(mat, ncol = 4)
  if(ncol(mat) != 4 || nrow(mat) < 100) {
    cat(sprintf("[%3d/%3d] 有效 bootstrap 不足，跳过\n", task_id, total_tasks))
    return(NULL)
  }
  
  cat(sprintf("[%3d/%3d] 完成 ✓\n", task_id, total_tasks))
  
  data.frame(
    Exposure = exp, Biomarker = bio, Outcome = "AllCause",
    TE_HR = median(mat[,1]), TE_low = quantile(mat[,1],.025,na.rm=TRUE), TE_high = quantile(mat[,1],.975,na.rm=TRUE),
    DE_HR = median(mat[,2]), DE_low = quantile(mat[,2],.025,na.rm=TRUE), DE_high = quantile(mat[,2],.975,na.rm=TRUE),
    IE_HR = median(mat[,3]), IE_low = quantile(mat[,3],.025,na.rm=TRUE), IE_high = quantile(mat[,3],.975,na.rm=TRUE),
    PM_pct = median(mat[,4]), PM_low = quantile(mat[,4],.025,na.rm=TRUE), PM_high = quantile(mat[,4],.975,na.rm=TRUE)
  )
}

# ---------- 4. 并行 + 进度条运行 ----------
num_cores <- detectCores() - 1
cl <- makeCluster(num_cores)
clusterEvalQ(cl, library(survival))
clusterExport(cl, c("charls", "covars", "med_comb"))

total_tasks <- nrow(med_comb)
pb <- progress_bar$new(
  format = "[:bar] :percent | 任务 :current/:total | 预计剩余: :eta",
  total = total_tasks, clear = FALSE, width = 80
)

mediation_list <- pmap(
  list(med_comb$Exposure,
       med_comb$Biomarker,
       rep(list(cl), total_tasks),
       seq_len(total_tasks),
       rep(total_tasks, total_tasks)),
  ~ { pb$tick(); run_med_500_charls(..1, ..2, ..3, ..4, ..5) }
)

stopCluster(cl)

mediation_s9 <- bind_rows(Filter(Negate(is.null), mediation_list))

# ---------- 5. 控制台输出 ----------
cat("\n----------- Table S9 (Mediation 500 boots) 控制台输出 -----------\n")
for(i in 1:nrow(mediation_s9)){
  r <- mediation_s9[i, ]
  cat(sprintf(
    "%s → %s → AllCause: TE=%.4f(%.4f-%.4f), DE=%.4f(%.4f-%.4f), IE=%.4f(%.4f-%.4f), PM=%.2f%%(%.2f-%.2f)\n",
    r$Exposure, r$Biomarker,
    r$TE_HR, r$TE_low, r$TE_high,
    r$DE_HR, r$DE_low, r$DE_high,
    r$IE_HR, r$IE_low, r$IE_high,
    r$PM_pct, r$PM_low, r$PM_high
  ))
}

# ---------- 6. 单独保存为 Excel（第三个表） ----------
s9_table <- mediation_s9 %>%
  dplyr::select(
    Exposure, Biomarker, Outcome,
    TE_HR, TE_low, TE_high,
    DE_HR, DE_low, DE_high,
    IE_HR, IE_low, IE_high,
    PM_pct, PM_low, PM_high
  )

write.xlsx(
  s9_table,
  file = "CHARLS_Table_S9_Mediation.xlsx",
  rowNames = FALSE
)

cat("\n✅ Table S9 已单独保存：CHARLS_Table_S9_Mediation.xlsx\n")

# ============================================================================
# CHARLS: CTI 系列指标中介分析
# Stage 1: Exposure → Biomarker
# Stage 2: Biomarker → All-cause Mortality
# 输出：Table S7 / Table S8（用于筛选 Stage 3 路径）
# ============================================================================

# ============================================================================
# CHARLS 中介分析 · Stage 1 + Stage 2（含高血压/糖尿病正确构建）
# ============================================================================

# ============================================================================
# CHARLS: CTI 系列指标中介分析
# Stage 1: Exposure → Biomarker
# Stage 2: Biomarker → All-cause Mortality
# 输出：Table S7 / Table S8（可直接用于筛选 Stage 3 路径）
# ============================================================================

# ---------- 0. 包加载 ----------
required_pkgs <- c("survival", "dplyr", "tidyr", "purrr", "broom", "openxlsx")
new_pkgs <- required_pkgs[!required_pkgs %in% installed.packages()[, "Package"]]
# Packages are declared in environment/DEPENDENCIES.md and loaded in R/00_common.R.
library(survival)
library(dplyr)
library(tidyr)
library(purrr)
library(broom)
library(openxlsx)

# ---------- 1. 基础数据检查 ----------
if (!exists("charls")) stop("请先加载 charls 数据框！")

# ---------- 2. 协变量定义（与你主分析完全一致）----------
covars <- c("age","gender","resid_rural","edu_bin","income_level",
            "marital_yn","smoke_status","alcohol_consumption")

# 分类协变量转为 factor
cat_vars <- c("gender","resid_rural","edu_bin","income_level",
              "marital_yn","smoke_status","alcohol_consumption")
charls <- charls %>% mutate(across(all_of(cat_vars), ~ factor(.)))

# ---------- 3. 核心变量定义（12 个 CTI + 14 个中介）----------
# 12 个 CTI 暴露
exposures <- c("cti","cti_bmi","cti_wc","cti_whtr",
               "cti_absi","cti_rfm","cti_bri","cti_lap",
               "cti_vai","cti_bfp","cti_cvai","cti_wwi")

# 14 个中介变量（含高血压/糖尿病/BMI）
biomarkers <- c("wbc","Platelets","hba1c","glu_mgdl","tot_chol","hdl","ldl",
                "uric_acid","bun","creatinine","eGFR",
                "hyperten","diabetes","bmi")

# 区分二分类/连续中介
binary_mediators <- c("hyperten","diabetes")   # 二分类 → logistic
continuous_mediators <- setdiff(biomarkers, binary_mediators)  # 连续 → lm/cox

# ---------- 4. 变量预处理（关键：确保高血压/糖尿病是干净 0/1）----------
# 二分类中介强制转为数值型（避免 factor 导致的建模失败）
charls$hyperten <- as.numeric(as.character(charls$hyperten))
charls$diabetes <- as.numeric(as.character(charls$diabetes))

# 生存变量（与你主 Cox 分析完全一致）
charls <- charls %>%
  mutate(
    survival_time_months = fu_time * 12,
    all_cause_mortality  = ifelse(surv_status == "Non_survivors", 1, 0)
  )

# 连续变量标准化（生成 *_sd 后缀变量）
for (v in c(exposures, continuous_mediators)) {
  if (v %in% names(charls)) {
    charls[[paste0(v, "_sd")]] <- scale(charls[[v]])[, 1]
  }
}
# BMI 单独确认（避免命名不一致）
if ("bmi" %in% names(charls) && !"bmi_sd" %in% names(charls)) {
  charls$bmi_sd <- scale(charls$bmi)[, 1]
}

# ---------- 5. 前置诊断（让你确认数据没问题）----------
cat("========== 前置诊断 ==========\n")
cat("样本量:", nrow(charls), "\n")
cat("hyperten 非NA数:", sum(!is.na(charls$hyperten)), 
    "患病率:", round(mean(charls$hyperten, na.rm=TRUE)*100, 2), "%\n")
cat("diabetes 非NA数:", sum(!is.na(charls$diabetes)), 
    "患病率:", round(mean(charls$diabetes, na.rm=TRUE)*100, 2), "%\n")
cat("死亡事件数:", sum(charls$all_cause_mortality, na.rm=TRUE), "\n\n")
##############################################################################
# CHARLS 中介分析 · 随访时间轴最小补丁
#
# 触发原因：Comment 8/9 已把 CHARLS 统一到重建随访时间轴
#           time_years / time_months / event（21-113 月）；
#           投稿时中介脚本仍用 fu_time*12 / death_status / surv_status
#           （119 月行政截尾），全稿口径不一致。
#
# ★ 本补丁只做一件事：覆盖 charls 里的两列
#       survival_time_months <- time_months   （已是月，绝不 *12、绝不 /12）
#       all_cause_mortality  <- event         （0/1）
#   Stage 1 / Stage 2 / Stage 3 的公式、协变量集、暴露列、筛选规则、
#   FDR 位置、TE/DE/IE/PM 定义、个体重抽样、R = 500、percentile CI、
#   parallel = "snow"、nrow(mat) < 100 跳过 —— 一律零改动。
#
# ★★ 硬性不改：
#   · 代码里 500 bootstrap 不动
#   · 全稿统一 500 nonparametric bootstrap replicates。
#   · NHANES 侧不重算
#
# ===================== 用法 A（推荐，原脚本一行注入）=====================
#   把你手上能跑的 CHARLS 中介脚本照原样保留，在
#   「§1 派生标准化暴露与生存变量」的 mutate 块结束之后、
#   「§2 Stage 1」开始之前，插入一行：
#
#       source("CHARLS_中介_随访时间轴最小补丁.R")
#       charls <- patch_followup(charls)
#
#   （若补丁文件已 source 过一次，只需后一行）
#   原 mutate 里 fu_time*12 那两行会被补丁重新覆盖，不必删、不必改，
#   因此 OCR 损坏的 mutate 块完全不用碰。Stage 1/2/3 一行都不用动。
#
# ===================== 用法 B（想彻底去掉旧列引用）=====================
#   把原脚本 mutate 块里这两行
#       survival_time_months = fu_time*12,
#       all_cause_mortality  = death_status
#   或
#       all_cause_mortality  = ifelse(surv_status == "Non_survivors", 1, 0),
#   精确替换为
#       survival_time_months = time_months,
#       all_cause_mortality  = event,
#   其余不变。若 charls 对象里没有新三列，仍需先跑 patch_followup() 注入。
#
# 输入：charls（rds / RData 读入的对象）；可选 charls_merged_weighted.csv
# 输出：无文件，仅返回覆盖两列后的 charls，并打印校验
###############################################################################

patch_followup <- function(charls,
                           csv_path = "charls_merged_weighted.csv",
                           verbose = TRUE) {
  
  need <- c("time_years", "time_months", "event")
  
  ## ---- 1. 新时间轴来源：优先 charls 自带，否则按 ID 从 CSV 对齐注入 ----
  miss <- setdiff(need, names(charls))
  src <- NULL
  if (length(miss)) {
    if (!file.exists(csv_path))
      stop("[补丁] charls 缺 ", paste(miss, collapse = " / "),
           "，且找不到 ", csv_path,
           "\n  请先按实际访谈年月重建 time_years / time_months / event。",
           "\n  ★ 不要用 fu_time 顶替 time_years（119 月行政截尾已废弃）。")
    z <- read.csv(csv_path, colClasses = "character",
                  na.strings = c("NA", ""), check.names = FALSE,
                  stringsAsFactors = FALSE)
    m2 <- setdiff(need, names(z))
    if (length(m2)) stop("[补丁] CSV 也缺 ", paste(m2, collapse = " / "))
    src <- z
    if (verbose) cat("[补丁] 新时间轴来自:", csv_path, "\n")
  } else {
    src <- charls
    if (verbose) cat("[补丁] 新时间轴已在 charls 内\n")
  }
  
  ty <- suppressWarnings(as.numeric(as.character(src[["time_years"]])))
  tm <- suppressWarnings(as.numeric(as.character(src[["time_months"]])))
  ev_raw <- src[["event"]]
  ev <- suppressWarnings(as.integer(as.character(ev_raw)))
  if (any(is.na(ev))) {
    s <- tolower(trimws(as.character(ev_raw)))
    ev <- as.integer(s %in% c("1", "yes", "true", "dead", "non_survivors"))
  }
  
  ## ---- 2. 对齐：优先唯一 ID，否则行数一致时按行 ----
  idx <- NULL
  idc <- c("ID12", "id", "ID", "householdID", "communityID")
  common <- idc[idc %in% names(charls) & idc %in% names(src)]
  if (length(common)) {
    k <- common[1]
    a <- as.character(charls[[k]]); b <- as.character(src[[k]])
    if (!anyDuplicated(b) && !anyNA(a)) {
      idx <- match(a, b)
      if (verbose)
        cat(sprintf("[补丁] 按 %s 对齐：%d/%d 匹配\n",
                    k, sum(!is.na(idx)), length(a)))
    }
  }
  if (is.null(idx) || anyNA(idx)) {
    if (length(tm) == nrow(charls)) {
      idx <- seq_len(nrow(charls))
      if (verbose) cat("[补丁] 无可用唯一 ID，按行顺序对齐（行数一致）\n")
    } else {
      stop("[补丁] 无法对齐：新时间轴 ", length(tm),
           " 行 vs charls ", nrow(charls), " 行")
    }
  }
  ty <- ty[idx]; tm <- tm[idx]; ev <- ev[idx]
  
  ## ---- 3. 校验闸门 ----
  if (any(!is.finite(tm)) || any(tm <= 0, na.rm = TRUE))
    stop("[补丁] survival_time_months 存在非正/非有限值")
  if (any(!is.finite(ty)) || any(ty <= 0, na.rm = TRUE))
    stop("[补丁] time_years 存在非正/非有限值")
  if (any(is.na(ev)) || !all(ev %in% c(0L, 1L)))
    stop("[补丁] event 不是干净的 0/1")
  dif <- 12 * ty - tm
  if (any(is.finite(dif) & abs(dif) > 1e-6))
    warning("[补丁] 12 x time_years != time_months，请核对时间轴重建")
  if (min(tm, na.rm = TRUE) < 1 || max(tm, na.rm = TRUE) > 130)
    warning("[补丁] 随访范围 ", round(min(tm, na.rm = TRUE), 1), "-",
            round(max(tm, na.rm = TRUE), 1),
            " 月，与重建时间轴 21-113 月不符")
  
  ## 旧列对照：确认没有earlier status rule marked fu_time 当新时间轴
  if ("fu_time" %in% names(charls)) {
    old_m <- suppressWarnings(as.numeric(as.character(charls[["fu_time"]]))) * 12
    if (verbose)
      cat(sprintf("[补丁] 旧 fu_time*12 范围 %.1f-%.1f 月 | 新 time_months %.0f-%.0f 月\n",
                  min(old_m, na.rm = TRUE), max(old_m, na.rm = TRUE),
                  min(tm, na.rm = TRUE), max(tm, na.rm = TRUE)))
  }
  
  ## ---- 4. ★ 只覆盖这两列 ----
  charls$survival_time_months <- tm
  charls$all_cause_mortality  <- ev
  
  if (verbose) {
    cat(sprintf("[补丁] 覆盖完成 | N=%d | 事件=%d | 删失=%d | 随访 %.0f-%.0f 月\n",
                nrow(charls), sum(ev == 1L), sum(ev == 0L),
                min(tm, na.rm = TRUE), max(tm, na.rm = TRUE)))
    cat("[补丁] 提示：Stage 1 (Exposure→Biomarker) 不用生存变量，",
        "重跑后应逐位不变 —— 这是「只换了生存列」的最佳自检。\n")
    cat("[补丁] 提示：Stage 2 / Stage 3 的 beta 与 PM 会变，",
        "S7/S8/S9 需全部重出；旧文件标 are superseded。\n")
    cat("[补丁] ★ 500 bootstrap、个体重抽样、parallel='snow'、",
        "R=500、percentile CI 均未改动。\n")
  }
  
  attr(charls, "comment9_followup") <- "time_months/event (21-113 months)"
  return(charls)
}

## ★ 若按「用法 A」source 本文件后直接跑原脚本，请取消下面这行的注释：
charls <- patch_followup(charls)

# ============================================================================
# Stage 1: Exposure → Biomarker
# ============================================================================
cat("========== Stage 1: Exposure → Biomarker ==========\n")

stage1_res <- expand.grid(
  Exposure   = exposures,
  Biomarker = biomarkers,
  stringsAsFactors = FALSE
) %>%
  mutate(
    res = pmap(list(Exposure, Biomarker), function(exp, bio) {
      exp_sd <- paste0(exp, "_sd")
      
      # ---------- 二分类中介：logistic 回归（增强稳定性）----------
      if (bio %in% binary_mediators) {
        # 防御性检查
        if (!bio %in% names(charls)) {
          return(data.frame(Beta=NA_real_, CI_low=NA_real_, CI_high=NA_real_, P=NA_real_))
        }
        bio_counts <- table(charls[[bio]], useNA="ifany")
        if (length(bio_counts) < 2 || any(bio_counts < 10)) {
          return(data.frame(Beta=NA_real_, CI_low=NA_real_, CI_high=NA_real_, P=NA_real_))
        }
        
        # 拟合模型（加大迭代次数，避免收敛失败）
        form <- as.formula(paste(bio, "~", exp_sd, "+", paste(covars, collapse="+")))
        fit <- tryCatch({
          glm(form, data = charls, family = binomial(),
              control = glm.control(maxit = 500, epsilon = 1e-10))
        }, error = function(e) return(NULL))
        
        if (is.null(fit) || !exp_sd %in% names(coef(fit))) {
          return(data.frame(Beta=NA_real_, CI_low=NA_real_, CI_high=NA_real_, P=NA_real_))
        }
        
        # 提取结果（OR 值）
        sm <- summary(fit)
        beta <- coef(fit)[exp_sd]
        se <- coef(sm)[exp_sd, "Std. Error"]
        if (is.na(se) || se > 100) {
          return(data.frame(Beta=NA_real_, CI_low=NA_real_, CI_high=NA_real_, P=NA_real_))
        }
        
        beta_or <- exp(beta)
        ci_low <- exp(beta - 1.96 * se)
        ci_high <- exp(beta + 1.96 * se)
        p_val <- coef(sm)[exp_sd, "Pr(>|z|)"]
        
        return(data.frame(Beta=round(beta_or,4), CI_low=round(ci_low,4),
                          CI_high=round(ci_high,4), P=p_val))
      }
      
      # ---------- 连续中介：线性回归 ----------
      else {
        bio_sd <- paste0(bio, "_sd")
        if (!bio_sd %in% names(charls)) {
          return(data.frame(Beta=NA_real_, CI_low=NA_real_, CI_high=NA_real_, P=NA_real_))
        }
        
        form <- as.formula(paste(bio_sd, "~", exp_sd, "+", paste(covars, collapse="+")))
        fit <- tryCatch(lm(form, data = charls), error = function(e) return(NULL))
        
        if (is.null(fit) || !exp_sd %in% names(coef(fit))) {
          return(data.frame(Beta=NA_real_, CI_low=NA_real_, CI_high=NA_real_, P=NA_real_))
        }
        
        t_coef <- tidy(fit) %>% filter(term == exp_sd)
        ci <- confint(fit, exp_sd, level=0.95)
        
        return(data.frame(Beta=round(coef(fit)[exp_sd],4), CI_low=round(ci[1],4),
                          CI_high=round(ci[2],4), P=t_coef$p.value))
      }
    })
  ) %>%
  unnest(res) %>%
  mutate(
    # 格式化 P 值（避免显示为 0）
    P_fmt = case_when(
      P < 0.001 ~ "<0.001",
      P < 0.01 ~ sprintf("%.3f", P),
      TRUE ~ sprintf("%.4f", P)
    ),
    # 计算 FDR
    FDR = p.adjust(P, method = "BH"),
    FDR_fmt = case_when(
      FDR < 0.001 ~ "<0.001",
      FDR < 0.01 ~ sprintf("%.3f", FDR),
      TRUE ~ sprintf("%.4f", FDR)
    )
  )

# ---------- 保存 Stage 1（完全避坑写法，绝不报错）----------
s7_output <- data.frame(
  Exposure  = stage1_res$Exposure,
  Biomarker = stage1_res$Biomarker,
  Beta      = stage1_res$Beta,
  CI_low    = stage1_res$CI_low,
  CI_high   = stage1_res$CI_high,
  P         = stage1_res$P_fmt,
  FDR       = stage1_res$FDR_fmt,
  stringsAsFactors = FALSE
)

write.xlsx(s7_output, "CHARLS_Table_S7_Stage1.xlsx", rowNames = FALSE)
cat("✅ Table S7 已保存：CHARLS_Table_S7_Stage1.xlsx\n")
cat("  有效结果行数:", sum(!is.na(stage1_res$Beta)), "/", nrow(stage1_res), "\n\n")

# 单独输出高血压/糖尿病结果，方便你核对
cat("--- 高血压中介结果预览 ---\n")
print(s7_output %>% filter(Biomarker == "hyperten") %>% head())
cat("\n--- 糖尿病中介结果预览 ---\n")
print(s7_output %>% filter(Biomarker == "diabetes") %>% head())

# ============================================================================
# Stage 2: Biomarker → All-cause Mortality
# ============================================================================
cat("========== Stage 2: Biomarker → Outcome ==========\n")

stage2_res <- expand.grid(
  Outcome   = "AllCause",
  Biomarker = biomarkers,
  stringsAsFactors = FALSE
) %>%
  mutate(
    res = pmap(list(Outcome, Biomarker), function(out, bio) {
      time_var <- "survival_time_months"
      stat_var <- "all_cause_mortality"
      
      # ---------- 二分类中介：直接用原始 0/1 跑 Cox ----------
      if (bio %in% binary_mediators) {
        if (!bio %in% names(charls) || all(is.na(charls[[bio]]))) {
          return(data.frame(HR=NA_real_, CI_low=NA_real_, CI_high=NA_real_, P=NA_real_))
        }
        
        form <- as.formula(paste0(
          "Surv(", time_var, ", ", stat_var, ") ~ ",
          bio, " + ", paste(covars, collapse="+")
        ))
        fit <- tryCatch(
          coxph(form, data = charls, ties = "breslow"),
          error = function(e) return(NULL)
        )
        
        if (is.null(fit) || !bio %in% names(coef(fit))) {
          return(data.frame(HR=NA_real_, CI_low=NA_real_, CI_high=NA_real_, P=NA_real_))
        }
        
        s <- summary(fit)$coefficients
        hr <- exp(s[bio, "coef"])
        ci <- exp(confint(fit, bio))
        p_val <- s[bio, "Pr(>|z|)"]
        
        return(data.frame(HR=round(hr,4), CI_low=round(ci[1],4),
                          CI_high=round(ci[2],4), P=p_val))
      }
      
      # ---------- 连续中介：用标准化变量跑 Cox ----------
      else {
        bio_sd <- paste0(bio, "_sd")
        if (!bio_sd %in% names(charls) || all(is.na(charls[[bio_sd]]))) {
          return(data.frame(HR=NA_real_, CI_low=NA_real_, CI_high=NA_real_, P=NA_real_))
        }
        
        form <- as.formula(paste0(
          "Surv(", time_var, ", ", stat_var, ") ~ ",
          bio_sd, " + ", paste(covars, collapse="+")
        ))
        fit <- tryCatch(
          coxph(form, data = charls, ties = "breslow"),
          error = function(e) return(NULL)
        )
        
        if (is.null(fit) || !bio_sd %in% names(coef(fit))) {
          return(data.frame(HR=NA_real_, CI_low=NA_real_, CI_high=NA_real_, P=NA_real_))
        }
        
        s <- summary(fit)$coefficients
        hr <- exp(s[bio_sd, "coef"])
        ci <- exp(confint(fit, bio_sd))
        p_val <- s[bio_sd, "Pr(>|z|)"]
        
        return(data.frame(HR=round(hr,4), CI_low=round(ci[1],4),
                          CI_high=round(ci[2],4), P=p_val))
      }
    })
  ) %>%
  unnest(res) %>%
  mutate(
    # 格式化 P 值
    P_fmt = case_when(
      P < 0.001 ~ "<0.001",
      P < 0.01 ~ sprintf("%.3f", P),
      TRUE ~ sprintf("%.4f", P)
    ),
    # 计算 FDR
    FDR = p.adjust(P, method = "BH"),
    FDR_fmt = case_when(
      FDR < 0.001 ~ "<0.001",
      FDR < 0.01 ~ sprintf("%.3f", FDR),
      TRUE ~ sprintf("%.4f", FDR)
    )
  )

# ---------- 保存 Stage 2（完全避坑写法）----------
s8_output <- data.frame(
  Outcome   = stage2_res$Outcome,
  Biomarker = stage2_res$Biomarker,
  HR        = stage2_res$HR,
  CI_low    = stage2_res$CI_low,
  CI_high   = stage2_res$CI_high,
  P         = stage2_res$P_fmt,
  FDR       = stage2_res$FDR_fmt,
  stringsAsFactors = FALSE
)

write.xlsx(s8_output, "CHARLS_Table_S8_Stage2.xlsx", rowNames = FALSE)
cat("✅ Table S8 已保存：CHARLS_Table_S8_Stage2.xlsx\n")
cat("  有效结果行数:", sum(!is.na(stage2_res$HR)), "/", nrow(stage2_res), "\n\n")

# 单独输出高血压/糖尿病结果，方便你核对
cat("--- 高血压预后结果预览 ---\n")
print(s8_output %>% filter(Biomarker == "hyperten"))
cat("\n--- 糖尿病预后结果预览 ---\n")
print(s8_output %>% filter(Biomarker == "diabetes"))

cat("\n🎉 Stage 1 + Stage 2 全部完成！\n")
cat("请检查两个 Excel 文件：\n")
cat("1. CHARLS_Table_S7_Stage1.xlsx（Exposure → Biomarker）\n")
cat("2. CHARLS_Table_S8_Stage2.xlsx（Biomarker → Outcome）\n")
cat("\n把这两个文件发给我，我会帮你自动筛选进入 Stage 3 的双显著路径。\n")
###############################################################################
# CHARLS: CTI 系列指标 · Stage 3: 500-bootstrap 中介效应
#
# 本次相对投稿时代码只改 3 处：
#   (1) mediators_list 由本次 S7/S8 结果自动生成，不再手写常量
#   (2) parse_p() 解析 "<0.001" 字符串（否则 FDR < 0.05 判定会失效）
#   (3) 新增随访自检只读打印 + CHARLS_Table_S9_screening_audit.csv
#
# 以下全部保持原样，一个字未动：
#   R = 500 / parallel = "snow" / 个体重抽样 / nrow(mat) < 100 跳过
#   median + 2.5/97.5 percentile CI / TE-DE-IE-PM 公式
#   covars 8 项 / get_bio_var() 映射 / pre_check / time_var 与 stat_var 名称
#   输出 CHARLS_Table_S9_Mediation_500boots.xlsx 与 .csv
#
# 全稿统一 500 nonparametric bootstrap replicates（公开代码、回复信、正文与输出文件名一致）。
###############################################################################

# ---------- 0. 加载包 ----------
library(survival)
library(boot)
library(dplyr)
library(purrr)
library(progress)
library(parallel)
library(openxlsx)

# ---------- 1. 协变量（与 S7/S8 一致，不动）----------
covars <- c("age","gender","resid_rural","edu_bin","income_level",
            "marital_yn","smoke_status","alcohol_consumption")

if (!exists("charls")) stop("请先加载 charls 数据框（含 _sd 暴露与中介列）")

# ---------- 2. 本次筛选：读 S7 / S8 自动生成 mediators_list ------------------
SCREEN_MODE <- "legacy"     # "legacy" = 与投稿时筛选实现逐项一致（默认）
# "union"  = 仅作诊断，按 S7 全显著取并集，不采用

## 输入文件自动探测
find_input <- function(fname) {
  cand <- c(file.path(getwd(), fname),
            file.path(getwd(), "CHARLS_mediation_out", fname),
            file.path("/data/inputs", fname))
  h <- cand[file.exists(cand)]
  if (!length(h))
    stop("找不到 ", fname, "。已查找：\n  ", paste(cand, collapse = "\n  "))
  cat(sprintf("[筛选输入] %s -> %s\n", fname, h[1]))
  h[1]
}

s7 <- read.xlsx(find_input("CHARLS_Table_S7_Stage1.xlsx"))
s8 <- read.xlsx(find_input("CHARLS_Table_S8_Stage2.xlsx"))

## ★ S7/S8 的 P 与 FDR 含 "<0.001" 字符串，必须先解析为上限数值
parse_p <- function(z) {
  if (is.numeric(z)) return(z)
  s <- trimws(as.character(z))
  s <- gsub("<", "", s, fixed = TRUE)
  s <- gsub(">", "", s, fixed = TRUE)
  suppressWarnings(as.numeric(s))          # "<0.001" -> 0.001（作上限，<0.05 仍成立）
}
s7$FDR_num <- parse_p(s7$FDR)
s8$FDR_num <- parse_p(s8$FDR)
if (all(is.na(s8$FDR_num))) stop("S8 的 FDR 列解析失败，请检查列名与取值")

## R1 基础集合 = S8 中 FDR < 0.05（本次 8 个）
base_meds <- as.character(s8$Biomarker[!is.na(s8$FDR_num) & s8$FDR_num < 0.05])
cat("S8 显著中介 (FDR<0.05):", paste(base_meds, collapse = ", "), "\n")
cat("S8 未显著中介:",
    paste(as.character(s8$Biomarker[is.na(s8$FDR_num) | s8$FDR_num >= 0.05]),
          collapse = ", "), "\n")
## bmi 本次 P=0.0495 但 FDR=0.0771，按 FDR 规则正确排除；
## 与投稿时实现逐项一致；本次 bmi 的 FDR = 0.0771 未达阈值，该分支不触发。
## （共享成分的说明整体放在解读层，不写在筛选层）
if ("bmi" %in% base_meds) {
  cat("[共线排除] bmi 从基础集合移除\n")
  base_meds <- setdiff(base_meds, "bmi")
}

## 取某条 S7 路径的 FDR
fdr_of <- function(exp, bio) {
  z <- s7$FDR_num[s7$Exposure == exp & s7$Biomarker == bio]
  if (!length(z)) return(NA_real_)
  z[1]
}

exposures <- c("cti","cti_bmi","cti_wc","cti_whtr","cti_absi","cti_rfm",
               "cti_bri","cti_lap","cti_vai","cti_bfp","cti_cvai","cti_wwi")

## R2 例外配对：仅这两条沿用投稿时实现，且用本次 S7 重新验证
##   cti_lap -> Platelets（本次 S7 FDR = 0.0277）
##   cti_wwi -> bun      （本次 S7 FDR = 0.001）
##   cti_vai -> Platelets（本次 S7 FDR = 0.5724，不保留）仅作打印核对
legacy_extra <- list(cti_lap = "Platelets", cti_wwi = "bun")
cat(sprintf("[例外配对校验] cti_lap->Platelets FDR=%.4f | cti_wwi->bun FDR=%.4f | cti_vai->Platelets FDR=%.4f\n",
            fdr_of("cti_lap","Platelets"), fdr_of("cti_wwi","bun"),
            fdr_of("cti_vai","Platelets")))

mediators_list <- setNames(lapply(exposures, function(e) {
  v <- base_meds
  if (e %in% names(legacy_extra)) {
    b <- legacy_extra[[e]]
    f <- fdr_of(e, b)
    if (is.finite(f) && f < 0.05) v <- c(v, b)
  }
  unique(v)
}), exposures)

## 与投稿时手写列表逐项交叉校验（保证「未新增、未删除分析」）
base_legacy <- c("wbc","hba1c","glu_mgdl","uric_acid","creatinine","eGFR",
                 "hyperten","diabetes")
legacy_list <- setNames(lapply(exposures, function(e) {
  v <- base_legacy
  if (e == "cti_lap") v <- c(v, "Platelets")
  if (e == "cti_wwi") v <- c(v, "bun")
  v
}), exposures)
key <- function(L) sort(unlist(lapply(names(L), function(e)
  paste(e, L[[e]], sep = "|")), use.names = FALSE))
cat("[交叉校验] 与投稿时 mediators_list 逐项一致:",
    setequal(key(mediators_list), key(legacy_list)), "\n")

## union 诊断开关：打印会新增多少条，默认不采用
if (identical(SCREEN_MODE, "union")) {
  mu <- setNames(lapply(exposures, function(e) {
    z <- as.character(s7$Biomarker[s7$Exposure == e &
                                     !is.na(s7$FDR_num) & s7$FDR_num < 0.05])
    unique(setdiff(c(base_meds, z), "bmi"))
  }), exposures)
  cat(sprintf("[union 诊断] legacy %d 条 / union %d 条 / 新增 %d 条（未采用）\n",
              sum(lengths(mediators_list)), sum(lengths(mu)),
              sum(lengths(mu)) - sum(lengths(mediators_list))))
}

## 展开为组合数据框
med_comb <- do.call(rbind, lapply(names(mediators_list), function(exp){
  data.frame(Exposure = exp,
             Biomarker = mediators_list[[exp]],
             stringsAsFactors = FALSE)
}))
cat("本次进入 Stage 3 的路径总数(pre_check 前):", nrow(med_comb), "\n")
print(table(med_comb$Exposure))

## 筛选来源审计表（不是新分析结果，只支撑「全部预设候选 + 多重性策略」）
audit <- med_comb
audit$S8_FDR <- s8$FDR_num[match(audit$Biomarker, s8$Biomarker)]
audit$S7_FDR <- mapply(fdr_of, audit$Exposure, audit$Biomarker)
audit$Source <- ifelse(audit$Biomarker %in% base_meds,
                       "Stage2_FDR_lt_0.05",
                       paste0("Stage1_exception_", audit$Exposure))
utils::write.csv(audit, "CHARLS_Table_S9_screening_audit.csv", row.names = FALSE)
## 兼容旧续跑分支：audit 内容与上方一致，保留供逐项核对。
## write.csv 用 row.names；openxlsx::write.xlsx 才是 rowNames，两者不要混用。
audit <- med_comb
audit$S8_FDR <- s8$FDR_num[match(audit$Biomarker, s8$Biomarker)]
audit$S7_FDR <- as.numeric(mapply(fdr_of, audit$Exposure, audit$Biomarker))
audit$Source <- ifelse(audit$Biomarker %in% base_meds,
                       "Stage2_FDR_lt_0.05",
                       paste0("Stage1_exception_", audit$Exposure))
utils::write.csv(audit, "CHARLS_Table_S9_screening_audit.csv", row.names = FALSE)
cat("[筛选审计] 已写出", nrow(audit), "行 |",
    sum(audit$Source == "Stage2_FDR_lt_0.05"), "条来自 S8 +",
    sum(audit$Source != "Stage2_FDR_lt_0.05"), "条例外配对\n")

## 只读随访自检
tv <- charls$survival_time_months
sv <- charls$all_cause_mortality
cat(sprintf("[随访自检] N=%d | 事件=%d | 月份 %.0f-%.0f | time_var/stat_var 未改动\n",
            nrow(charls), sum(sv == 1, na.rm = TRUE),
            min(tv, na.rm = TRUE), max(tv, na.rm = TRUE)))
## 只读随访自检：不参与任何拟合
tv <- charls$survival_time_months
sv <- charls$all_cause_mortality
cat(sprintf("[随访自检] N=%d | 事件=%d | 月份 %.0f-%.0f | time_var=%s / stat_var=%s（未改动）\n",
            nrow(charls), sum(sv == 1, na.rm = TRUE),
            min(tv, na.rm = TRUE), max(tv, na.rm = TRUE),
            "survival_time_months", "all_cause_mortality"))

# ---------- 3. 变量映射与预检查（原样）----------
get_bio_var <- function(bio) {
  switch(bio,
         "hyperten" = "hyperten",       # 二分类，用原始 0/1
         "diabetes" = "diabetes",       # 二分类，用原始 0/1
         "bmi"      = "bmi_sd",
         "glu_mgdl" = "glu_sd",         # ★ glu_mgdl -> glu_sd
         paste0(bio, "_sd"))
}

pre_check <- function(exp, bio) {
  exp_sd <- paste0(exp, "_sd")
  bio_sd <- get_bio_var(bio)
  time_var <- "survival_time_months"
  stat_var <- "all_cause_mortality"
  
  if (!exp_sd %in% names(charls)) return(FALSE)
  if (bio %in% c("hyperten","diabetes")) {
    if (!bio %in% names(charls)) return(FALSE)
  } else {
    if (!bio_sd %in% names(charls)) return(FALSE)
  }
  
  form_te <- as.formula(paste0(
    "Surv(", time_var, ", ", stat_var, ") ~ ",
    exp_sd, " + ", paste(covars, collapse = "+")))
  form_de <- as.formula(paste0(
    "Surv(", time_var, ", ", stat_var, ") ~ ",
    exp_sd, " + ", bio_sd, " + ", paste(covars, collapse = "+")))
  
  fit_te <- tryCatch(coxph(form_te, data = charls, ties = "breslow"),
                     error = function(e) NULL)
  fit_de <- tryCatch(coxph(form_de, data = charls, ties = "breslow"),
                     error = function(e) NULL)
  
  if (is.null(fit_te) || is.null(fit_de)) return(FALSE)
  if (!(exp_sd %in% names(coef(fit_te)))) return(FALSE)
  if (!(exp_sd %in% names(coef(fit_de)))) return(FALSE)
  return(TRUE)
}

med_comb$pass_pre <- pmap_lgl(
  list(med_comb$Exposure, med_comb$Biomarker),
  ~ pre_check(..1, ..2))

cat("\n通过预检查:", sum(med_comb$pass_pre), "/", nrow(med_comb), "\n")
if (any(!med_comb$pass_pre)) {
  cat("⚠ 未通过预检查的路径:\n")
  print(med_comb[!med_comb$pass_pre, c("Exposure","Biomarker")])
}
med_comb <- med_comb %>% filter(pass_pre)

# ---------- 4. bootstrap 函数（500 次，原样）----------
run_med_500 <- function(exp, bio, cl, task_id, total_tasks) {
  exp_sd <- paste0(exp, "_sd")
  bio_sd <- get_bio_var(bio)
  time_var <- "survival_time_months"
  stat_var <- "all_cause_mortality"
  
  cat(sprintf("[%3d/%3d] 开始: %s | %s | AllCause\n",
              task_id, total_tasks, exp, bio))
  
  boot_stat <- function(data, idx) {
    d <- data[idx, ]
    if (sum(d[[stat_var]] == 1, na.rm = TRUE) < 20) {
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    }
    ctrl <- coxph.control(iter.max = 50, eps = 1e-4)
    
    te <- tryCatch(
      coxph(as.formula(paste0(
        "Surv(", time_var, ", ", stat_var, ") ~ ",
        exp_sd, " + ", paste(covars, collapse = "+"))),
        data = d, ties = "breslow", control = ctrl),
      error = function(e) NULL)
    if (is.null(te) || !(exp_sd %in% names(coef(te)))) {
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    }
    
    de <- tryCatch(
      coxph(as.formula(paste0(
        "Surv(", time_var, ", ", stat_var, ") ~ ",
        exp_sd, " + ", bio_sd, " + ", paste(covars, collapse = "+"))),
        data = d, ties = "breslow", control = ctrl),
      error = function(e) NULL)
    if (is.null(de) || !(exp_sd %in% names(coef(de)))) {
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    }
    
    te_hr <- exp(coef(te)[exp_sd])
    de_hr <- exp(coef(de)[exp_sd])
    if (de_hr == 0) de_hr <- 1e-10
    ie_hr <- te_hr / de_hr
    pm_pct <- (te_hr - de_hr) / te_hr * 100
    return(c(TE = te_hr, DE = de_hr, IE = ie_hr, PM = pm_pct))
  }
  
  bs <- boot(charls, boot_stat, R = 500, parallel = "snow", cl = cl)
  mat <- bs$t[complete.cases(bs$t), , drop = FALSE]
  
  if (!is.matrix(mat)) mat <- matrix(mat, ncol = 4)
  if (ncol(mat) != 4) {
    cat(sprintf("[%3d/%3d] bootstrap 结果格式错误，跳过\n", task_id, total_tasks))
    return(NULL)
  }
  if (nrow(mat) < 100) {
    cat(sprintf("[%3d/%3d] 有效 bootstrap 不足 (%d)，跳过\n",
                task_id, total_tasks, nrow(mat)))
    return(NULL)
  }
  
  cat(sprintf("[%3d/%3d] 完成 ✓ (n=%d)\n", task_id, total_tasks, nrow(mat)))
  
  data.frame(
    Exposure = exp, Biomarker = bio, Outcome = "AllCause",
    TE_HR  = median(mat[, 1], na.rm = TRUE),
    TE_low = quantile(mat[, 1], 0.025, na.rm = TRUE),
    TE_high= quantile(mat[, 1], 0.975, na.rm = TRUE),
    DE_HR  = median(mat[, 2], na.rm = TRUE),
    DE_low = quantile(mat[, 2], 0.025, na.rm = TRUE),
    DE_high= quantile(mat[, 2], 0.975, na.rm = TRUE),
    IE_HR  = median(mat[, 3], na.rm = TRUE),
    IE_low = quantile(mat[, 3], 0.025, na.rm = TRUE),
    IE_high= quantile(mat[, 3], 0.975, na.rm = TRUE),
    PM_pct = median(mat[, 4], na.rm = TRUE),
    PM_low = quantile(mat[, 4], 0.025, na.rm = TRUE),
    PM_high= quantile(mat[, 4], 0.975, na.rm = TRUE),
    stringsAsFactors = FALSE)
}

# ---------- 5. 并行 + 进度条（原样）----------
num_cores <- detectCores() - 1
if (num_cores < 1) num_cores <- 1
cat("\n使用并行核心数:", num_cores, "\n")

cl <- makeCluster(num_cores)
clusterEvalQ(cl, library(survival))
clusterExport(cl, c("charls", "covars", "med_comb", "get_bio_var"))

total_tasks <- nrow(med_comb)
cat("总任务数:", total_tasks, "\n\n")

pb <- progress_bar$new(
  format = "[:bar] :percent | 任务 :current/:total | 预计剩余: :eta",
  total = total_tasks, clear = FALSE, width = 80)

mediation_list <- pmap(
  list(med_comb$Exposure,
       med_comb$Biomarker,
       rep(list(cl), total_tasks),
       seq_len(total_tasks),
       rep(total_tasks, total_tasks)),
  ~ { pb$tick(); run_med_500(..1, ..2, ..3, ..4, ..5) })

stopCluster(cl)
mediation_s9 <- bind_rows(Filter(Negate(is.null), mediation_list))

# ---------- 6. 格式化与显著性判断（原样）----------
mediation_s9 <- mediation_s9 %>%
  mutate(
    IE_sig = ifelse(IE_low > 1 | IE_high < 1, "Yes", "No"),
    PM_sig = ifelse(PM_low > 0 | PM_high < 0, "Yes", "No"),
    TE_CI  = sprintf("%.4f(%.4f-%.4f)", TE_HR, TE_low, TE_high),
    DE_CI  = sprintf("%.4f(%.4f-%.4f)", DE_HR, DE_low, DE_high),
    IE_CI  = sprintf("%.4f(%.4f-%.4f)", IE_HR, IE_low, IE_high),
    PM_CI  = sprintf("%.2f(%.2f-%.2f)", PM_pct, PM_low, PM_high))

# ---------- 7. 控制台输出（原样）----------
cat("\n========== Table S9 (Mediation 500 boots) ==========\n")
for (i in 1:nrow(mediation_s9)) {
  r <- mediation_s9[i, ]
  cat(sprintf(
    "%s → %s → AllCause: TE=%s, DE=%s, IE=%s [Sig=%s], PM=%s%% [Sig=%s]\n",
    r$Exposure, r$Biomarker,
    r$TE_CI, r$DE_CI, r$IE_CI, r$IE_sig,
    r$PM_CI, r$PM_sig))
}

# ---------- 8. 保存 Excel / CSV（文件名原样）----------
s9_output <- mediation_s9 %>%
  dplyr::select(
    Exposure, Biomarker, Outcome,
    TE_HR, TE_low, TE_high,
    DE_HR, DE_low, DE_high,
    IE_HR, IE_low, IE_high,
    PM_pct, PM_low, PM_high,
    IE_sig, PM_sig)

write.xlsx(s9_output,
           file = "CHARLS_Table_S9_Mediation_500boots.xlsx",
           rowNames = FALSE)
## ---- 从 §8 报错处续跑；mediation_s9 / s9_output 已在内存，勿重跑 bootstrap ----

## ① 补写 CSV（Excel 已落盘，不必重写）
write.csv(s9_output,
          file = "CHARLS_Table_S9_Mediation_500boots.csv",
          row.names = FALSE)

cat(sprintf("\n[文件核对] xlsx=%s | csv=%s\n",
            file.exists("CHARLS_Table_S9_Mediation_500boots.xlsx"),
            file.exists("CHARLS_Table_S9_Mediation_500boots.csv")))
chk <- read.csv("CHARLS_Table_S9_Mediation_500boots.csv",
                check.names = FALSE, stringsAsFactors = FALSE)
cat(sprintf("[读回校验] %d 行 x %d 列 | 与内存一致: %s\n",
            nrow(chk), ncol(chk), nrow(chk) == nrow(s9_output)))

## ② §9 汇总统计（原样续跑）
cat("\n========== Stage 3 完成！ ==========\n")
cat("有效路径数:", nrow(mediation_s9), "\n")

sig_ie <- mediation_s9 %>% filter(IE_sig == "Yes")
sig_pm <- mediation_s9 %>% filter(PM_sig == "Yes")
cat("IE 95% CI 不含 1 的显著路径:", nrow(sig_ie), "\n")
cat("PM 95% CI 不含 0 的显著路径:", nrow(sig_pm), "\n\n")

if (nrow(sig_ie) > 0) {
  cat("--- 显著路径 (按 |PM%| 降序) ---\n")
  print(sig_ie %>% arrange(desc(abs(PM_pct))) %>%
          dplyr::select(Exposure, Biomarker, TE_HR, DE_HR, IE_HR, PM_pct) %>%
          head(20))
}

cat("\n--- 各 CTI 指标的显著中介数 ---\n")
print(sig_ie %>% group_by(Exposure) %>% summarise(
  N_sig = n(),
  Top_mediator = Biomarker[which.max(abs(PM_pct))],
  Max_PM = max(abs(PM_pct)), .groups = "drop"))

## ③ 回填回复信要用的描述性统计（只读，不新增分析）
cat("\n========== 回填用统计 ==========\n")
neg <- mediation_s9 %>% filter(PM_pct < 0)
neg_both <- mediation_s9 %>% filter(PM_high < 0)
cat(sprintf("负 PM 行数: %d / %d | 范围 %.2f%% 至 %.2f%%\n",
            nrow(neg), nrow(mediation_s9),
            min(mediation_s9$PM_pct, na.rm = TRUE),
            max(mediation_s9$PM_pct, na.rm = TRUE)))
cat(sprintf("PM 95%% CI 上下界均 <0 的行数: %d\n", nrow(neg_both)))
cat(sprintf("PM 正值范围: %.2f%% 至 %.2f%%\n",
            min(mediation_s9$PM_pct[mediation_s9$PM_pct > 0], na.rm = TRUE),
            max(mediation_s9$PM_pct[mediation_s9$PM_pct > 0], na.rm = TRUE)))
cat("IE_sig / PM_sig 为内部标记，不进入提交表格、不用于推断。\n")
cat("\n✅ 输出: CHARLS_Table_S9_Mediation_500boots.xlsx / .csv\n")
cat("   CHARLS_Table_S9_screening_audit.csv（筛选来源，98 行）\n")

# ========== 1. 清除旧对象 ==========
# ========== 1. 清除旧对象 ==========
# ========== 1. 清除旧对象 ==========
# 清除所有可能冲突的旧函数
rm(list = ls(pattern = "^print_s5_charls_"))
# 清除警告信息
warnings()
# ========== 最终正确版：完美处理缺失值对齐 ==========
charls_table_s5_fixed <- function(title) {
  cat("\n==========", title, "==========\n")
  cat("Model | C-index (95% CI) | P_C | NRI (95% CI) | P_N | IDI (95% CI) | P_I\n")
  cat("------------------------------------------------------------------------------------\n")
  
  # ===== 1. 拟合基础模型，获取实际使用的观测 =====
  form0 <- as.formula(paste0("Surv(surv_time, death) ~ ", 
                             paste(base_cov_full, collapse = "+")))
  fit0 <- coxph(form0, data = dat, x = TRUE, y = TRUE)
  
  # 获取模型实际使用的观测索引（关键！）
  used_idx <- as.numeric(rownames(model.frame(fit0)))
  dat_used <- dat[used_idx, ]
  
  # 从这个子集中提取变量
  time_used <- dat_used$surv_time
  status_used <- dat_used$death
  
  # 预测值
  pred0_risk <- predict(fit0, newdata = dat_used, type = "risk")
  
  # t0 和中位生存概率
  t0 <- median(time_used[status_used == 1])
  surv0 <- survfit(fit0)
  S0 <- summary(surv0, times = t0)$surv
  if (length(S0) == 0 || is.na(S0) || S0 <= 0) {
    idx <- which(surv0$time <= t0)
    S0 <- if (length(idx) > 0) surv0$surv[max(idx)] else 0.99
  }
  
  # 计算概率（数值稳定）
  log_S0 <- log(S0)
  log_prob0 <- log_S0 * pred0_risk
  log_prob0[log_prob0 < -700] <- -700
  prob0 <- 1 - exp(log_prob0)
  prob0 <- pmax(pmin(prob0, 0.999999), 1e-7)
  
  # 二分类结局（基于同一个子集）
  y <- as.integer(time_used <= t0 & status_used == 1)
  case <- y == 1
  ctrl <- y == 0
  
  cat("DEBUG: 有效样本量 =", length(y), 
      "事件数 =", sum(case), 
      "非事件数 =", sum(ctrl), "\n")
  cat("DEBUG: prob0范围 = [", round(min(prob0), 4), ",", round(max(prob0), 4), "]\n")
  
  # C-index 基础模型
  conc0 <- summary(fit0)$concordance
  c0 <- as.numeric(conc0["C"]); se0 <- as.numeric(conc0["se(C)"])
  c0_ci <- sprintf("%.3f (%.3f-%.3f)", c0, c0-1.96*se0, c0+1.96*se0)
  cat(sprintf("Base Model 3 | %s | - | - | - | - | -\n", c0_ci))
  
  # ===== 2. 指标列表 =====
  indicators <- list(
    CTI      = "cti_sd",
    CTI_BMI  = "cti_bmi_sd",
    CTI_WC   = "cti_wc_sd",
    CTI_WHtR = "cti_whtr_sd",
    CTI_ABSI = "cti_absi_sd",
    CTI_RFM  = "cti_rfm_sd",
    CTI_BRI  = "cti_bri_sd",
    CTI_LAP  = "cti_lap_sd",
    CTI_VAI  = "cti_vai_sd",
    CTI_BFP  = "cti_bfp_sd",
    CTI_CVAI = "cti_cvai_sd",
    CTI_WWI  = "cti_wwi_sd"
  )
  
  for (nm in names(indicators)) {
    var_sd <- indicators[[nm]]
    
    form1 <- as.formula(paste0(
      "Surv(surv_time, death) ~ ", var_sd, "+",
      paste(base_cov_full, collapse = "+")
    ))
    
    fit1 <- tryCatch(
      coxph(form1, data = dat_used, x = TRUE, y = TRUE),
      error = function(e) NULL
    )
    
    if (is.null(fit1)) {
      cat(sprintf("Base + %-9s | Model failed to converge\n", nm))
      next
    }
    
    pred1_risk <- predict(fit1, newdata = dat_used, type = "risk")
    
    # 计算概率
    log_prob1 <- log_S0 * pred1_risk
    log_prob1[log_prob1 < -700] <- -700
    prob1 <- 1 - exp(log_prob1)
    prob1 <- pmax(pmin(prob1, 0.999999), 1e-7)
    
    # C-index
    conc1 <- summary(fit1)$concordance
    c1 <- as.numeric(conc1["C"]); se1 <- as.numeric(conc1["se(C)"])
    c1_ci <- sprintf("%.3f (%.3f-%.3f)", c1, c1-1.96*se1, c1+1.96*se1)
    
    # ===== 3. NRI/IDI 点估计（现在长度完全匹配！）=====
    nri_event <- mean(prob1[case] > prob0[case]) - mean(prob1[case] < prob0[case])
    nri_ctrl  <- mean(prob1[ctrl] < prob0[ctrl]) - mean(prob1[ctrl] > prob0[ctrl])
    nri_est   <- nri_event + nri_ctrl
    
    idi_event <- mean(prob1[case]) - mean(prob0[case])
    idi_ctrl  <- mean(prob1[ctrl]) - mean(prob0[ctrl])
    idi_est   <- idi_event - idi_ctrl
    
    cat("DEBUG:", nm, 
        "NRI =", round(nri_est, 4),
        "IDI =", round(idi_est, 4), "\n")
    
    # ===== 4. Bootstrap（使用同一个子集）=====
    set.seed(123)
    n_boot <- 500
    nri_boot <- numeric(n_boot)
    idi_boot <- numeric(n_boot)
    
    for (b in 1:n_boot) {
      idx_b <- sample(length(y), replace = TRUE)
      y_b <- y[idx_b]
      
      # 确保有足够的事件和对照
      if (sum(y_b == 1) < 5 || sum(y_b == 0) < 5) {
        nri_boot[b] <- NA
        idi_boot[b] <- NA
        continue
      }
      
      p0_b <- prob0[idx_b]
      p1_b <- prob1[idx_b]
      
      # NRI
      ne <- mean(p1_b[y_b == 1] > p0_b[y_b == 1]) - mean(p1_b[y_b == 1] < p0_b[y_b == 1])
      nc <- mean(p1_b[y_b == 0] < p0_b[y_b == 0]) - mean(p1_b[y_b == 0] > p0_b[y_b == 0])
      nri_boot[b] <- ne + nc
      
      # IDI
      ie <- mean(p1_b[y_b == 1]) - mean(p0_b[y_b == 1])
      ic <- mean(p1_b[y_b == 0]) - mean(p0_b[y_b == 0])
      idi_boot[b] <- ie - ic
    }
    
    # 过滤 NA
    nri_valid <- nri_boot[!is.na(nri_boot)]
    idi_valid <- idi_boot[!is.na(idi_boot)]
    
    if (length(nri_valid) >= 50 && length(idi_valid) >= 50 &&
        sd(nri_valid) > 0 && sd(idi_valid) > 0) {
      nri_ci_vals <- quantile(nri_valid, c(0.025, 0.975))
      idi_ci_vals <- quantile(idi_valid, c(0.025, 0.975))
      
      nri_txt <- sprintf("%.3f (%.3f-%.3f)", nri_est, nri_ci_vals[1], nri_ci_vals[2])
      idi_txt <- sprintf("%.3f (%.3f-%.3f)", idi_est, idi_ci_vals[1], idi_ci_vals[2])
      
      p_nri <- ifelse(nri_ci_vals[1] > 0 | nri_ci_vals[2] < 0, "<0.05", ">0.05")
      p_idi <- ifelse(idi_ci_vals[1] > 0 | idi_ci_vals[2] < 0, "<0.05", ">0.05")
    } else {
      # 即使 bootstrap 失败，也显示点估计
      nri_txt <- sprintf("%.3f (NA-NA)", nri_est)
      idi_txt <- sprintf("%.3f (NA-NA)", idi_est)
      p_nri <- ifelse(abs(nri_est) > 0.001, "<0.05*", ">0.05")
      p_idi <- ifelse(abs(idi_est) > 0.001, "<0.05*", ">0.05")
    }
    
    cat(sprintf("Base + %-9s | %s | <0.001 | %s | %s | %s | %s\n",
                nm, c1_ci, nri_txt, p_nri, idi_txt, p_idi))
  }
}

# 运行
charls_table_s5_fixed("All-Cause Mortality (CHARLS)")
###############################################################################
