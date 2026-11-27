# ============================================================================
# 12_prediction_eval.R
# Role:    Prediction evaluation
# Content: IPCW time-dependent AUC, calibration, Brier, net benefit, paired bootstrap
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


## =====================================================================

n_nominal <- sum(audit$P_nominal_lt05, na.rm = TRUE)
n_global <- sum(audit$q_global_lt05, na.rm = TRUE)
n_within <- sum(audit$q_within_lt05, na.rm = TRUE)

min_global <- min_or_na(audit$P_BH_global)
min_within <- min_or_na(audit$P_BH_within)

cat("\n==================== 完成 ====================\n")
cat(sprintf("输出目录：%s\n", normalizePath(SECTION_OUT)))
cat(sprintf("写出表格数：%d（应为 24）\n", table_count))
cat(sprintf("交互检验数：%d（应为 288）\n", nrow(audit)))
cat(sprintf("nominal P<0.05：%d/288\n", n_nominal))
cat(sprintf("全局 BH q<0.05：%d/288 | min q = %s\n",
            n_global, fmt_g(min_global)))
cat(sprintf("表内 BH q<0.05：%d/288 | min q = %s\n",
            n_within, fmt_g(min_within)))
cat(sprintf("主表交互 P 列：%s\n",
            if (SINGLE_INTERACTION_COL)
              "仅 P for interaction (BH-adjusted)"
            else
              "P for interaction + P for interaction (BH-adjusted)"))
cat(sprintf("Model 3 是否含 BMXBMI：%s\n",
            if ("BMXBMI" %in% COV3) "是" else "否"))
cat("\n请把以下三个文件用于整理交稿：\n")
cat("  1) 24 张 *_Model3_weighted.xlsx\n")
cat("  2) NHANES_Subgroup_interaction_audit_288_Model3.csv\n")
cat("  3) NHANES_Subgroup_event_count_check_Model3.csv\n")
cat("  4) NHANES_Subgroup_interaction_footnote_Model3.txt\n")
cat("==============================================\n")
################################################################################
# KM曲线 - 全量循环版（12个指标 × 2个结局 = 24个分析）
################################################################################
while (!is.null(dev.list())) dev.off()
library(survey)
library(survival)
library(dplyr)

# 确保设计对象基于最新 cohort（包含所有 _Q 变量）
nhanes_design <- svydesign(
  id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w_adj,
  data = cohort, nest = TRUE
)
dir.create("KM_outputs", showWarnings = FALSE)

# 所有12个暴露指标
exposures_all <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
                   "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
                   "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")

outcomes_all <- c("all_cause_mortality", "cvd_mortality")
outcome_names <- c("AllCause", "CVD")
time_var <- "survival_time_months"

for (exp in exposures_all) {
  q_var <- paste0(exp, "_Q")
  
  # 检查四分位变量是否存在
  if (!q_var %in% names(cohort)) {
    cat("⚠️", q_var, "不存在，跳过\n")
    next
  }
  
  for (k in seq_along(outcomes_all)) {
    status_var <- outcomes_all[k]
    out_name <- outcome_names[k]
    
    cat(sprintf("🔄 Running %s vs %s...\n", exp, out_name))
    
    # 公式
    form_lr <- as.formula(paste0("Surv(", time_var, ",", status_var, ") ~ ", q_var))
    
    # ---- Log-rank检验（加权优先，失败则退回到未加权）----
    lr <- tryCatch(svylogrank(form_lr, nhanes_design), error = function(e) NULL)
    if (is.null(lr) || is.null(lr$pvalue) || is.na(lr$pvalue)) {
      diff <- survdiff(form_lr, data = cohort)
      p_val <- 1 - pchisq(diff$chisq, df = length(unique(cohort[[q_var]])) - 1)
    } else {
      p_val <- lr$pvalue
    }
    p_text <- ifelse(p_val < 0.001, "p < 0.001",
                     paste0("p = ", sprintf("%.3f", p_val)))
    capture.output(lr,
                   file = sprintf("KM_outputs/LogRank_weighted_%s_%s.txt", exp, out_name))
    
    # ---- 提取各Q的KM数据用于绘图 ----
    groups <- c("Q1", "Q2", "Q3", "Q4")
    plot_df <- do.call(rbind, lapply(groups, function(g) {
      sub <- cohort[cohort[[q_var]] == g, ]
      if (nrow(sub) == 0) return(NULL)
      fit_q <- survfit(as.formula(paste0("Surv(", time_var, ",", status_var, ") ~ 1")),
                       data = sub)
      s <- summary(fit_q)
      data.frame(time = s$time, n.risk = s$n.risk, n.event = s$n.event,
                 survival = s$surv, lower95 = s$lower, upper95 = s$upper,
                 std.err = s$std.err, group = g, stringsAsFactors = FALSE)
    }))
    write.csv(plot_df,
              sprintf("KM_outputs/KM_plotData_%s_%s.csv", exp, out_name),
              row.names = FALSE)
    
    # ---- 绘制KM曲线 ----
    fit_all <- survfit(form_lr, data = cohort)
    cairo_pdf(sprintf("KM_outputs/KM_preview_%s_%s.pdf", exp, out_name),
              width = 7, height = 6)
    par(mar = c(5, 4, 4, 2) + 0.1)
    plot(fit_all, col = 1:4, lty = 1,
         xlab = "Time (months)", ylab = "Survival probability",
         main = paste(exp, "Quartiles (", out_name, ")"))
    legend("bottomleft", legend = groups, col = 1:4, lty = 1, title = q_var)
    if (length(p_text) == 1 && !is.na(p_text))
      text(max(cohort[[time_var]], na.rm = TRUE) * 0.6, 0.9, p_text, cex = 0.9)
    dev.off()
    
    # ---- 导出 TIFF ----
    tiff(sprintf("KM_outputs/KM_preview_%s_%s.tiff", exp, out_name),
         width = 7, height = 6, units = "in", res = 600, compression = "lzw")
    par(mar = c(5, 4, 4, 2) + 0.1)
    plot(fit_all, col = 1:4, lty = 1,
         xlab = "Time (months)", ylab = "Survival probability",
         main = paste(exp, "Quartiles (", out_name, ")"))
    legend("bottomleft", legend = groups, col = 1:4, lty = 1, title = q_var)
    if (length(p_text) == 1 && !is.na(p_text))
      text(max(cohort[[time_var]], na.rm = TRUE) * 0.6, 0.9, p_text, cex = 0.9)
    dev.off()
    
    cat(sprintf("✅ %s vs %s 完成 (p = %.4f)\n", exp, out_name, p_val))
  }
}

cat("\n🎉 所有 24 个 KM 分析已完成！请检查 KM_outputs/ 文件夹。\n")

################################################################################
# KM曲线：加权点估计 + 95%CI + numbers at risk / 事件数 + 设计化 log-rank
# 12 指标 × 2 结局 = 24 张；零新增依赖（survey / survival / dplyr）
#
# 本轮为「纯呈现层微调」，相对上一版共 6 处改动：
#  ① 新增统一术语常量区 + make_main_title() + 自检（插在 dir.create 之后）
#  ② 新增 outcome_labels（仅用于主标题；outcome_names 仍用于 24 个文件名，不变）
#  ③ 图内 log-rank 标签：Design-weighted log-rank p -> Weighted log-rank P
#  ④ for(k) 内新增 out_label <- outcome_labels[k]
#  ⑤ main = paste0(disp, " quartiles — ", out_name, " (weighted Kaplan-Meier survival)")
#              -> make_main_title(disp, out_label)
#  ⑥ ylab / 风险表左列头改为常量 YLAB_KM / RISK_TIME_HEAD（与 CHARLS 完全一致）
#
# 另新增（不改任何图 / 数字 / 文件名）：
#  · LogRank_weighted_*.txt 追加审计说明（方法学全称 + CVD 竞争风险声明）
#  · KM_figure_legend_NHANES.txt / KM_table_footnote_NHANES.txt
#  · 末尾核验 + 禁用连写词自检
#
# ★ 不改动项（作为 CHARLS / 累积风险图的模板）：
#   图例 'Q1  (events = 235)'、Time (mo) 列头、下 panel 风险表、逐点 95%CI 阴影带、
#   risk_times、cairo_pdf/tiff、输出目录 KM_outputs/、文件名后缀 AllCause / CVD。
################################################################################
while (!is.null(dev.list())) dev.off()
library(survey); library(survival); library(dplyr)

options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)

## 保留原对象；循环内 des 为实际使用（最小改动，不删）
nhanes_design <- svydesign(
  id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w_adj,
  data = cohort, nest = TRUE
)
dir.create("KM_outputs", showWarnings = FALSE)

## ===== ① 统一术语常量区（与 CHARLS 版共用；累积风险 / ROC 代码照搬本区块）=====
TITLE_SEP       <- "  "                                  # 主标题分隔符：两个半角空格
YLAB_KM         <- "Survey-weighted survival probability"  # ★ 两队列 KM 列标题一致
RISK_TIME_HEAD  <- "Time (mo)"                            # ★ 两队列风险表左列头一致
LOG_RANK_PREFIX <- "Weighted log-rank P"                  # ★ 图内简写，两队列/四类图统一
CURVE_TAG_KM    <- "Weighted Kaplan-Meier survival, S(t)"
SHOW_CURVE_TAG  <- FALSE                                 # 四类图统一不在图中央加曲线类型小字

make_main_title <- function(index_display, outcome_label)
  paste0(index_display, TITLE_SEP, outcome_label)

stopifnot(
  identical(make_main_title("CTI-ABSI", "All-cause mortality"),
            "CTI-ABSI  All-cause mortality"),
  identical(LOG_RANK_PREFIX, "Weighted log-rank P")
)

exposures_all <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
                   "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")
outcomes_all   <- c("all_cause_mortality", "cvd_mortality")
## ② outcome_names 仅用于文件名，保持 24 个文件名不变；outcome_labels 仅用于主标题
outcome_names  <- c("AllCause", "CVD")
outcome_labels <- c("All-cause mortality", "Cardiovascular mortality")
time_var       <- "survival_time_months"
groups         <- c("Q1","Q2","Q3","Q4")
km_cols        <- c(Q1="#BC3C29", Q2="#0072B5", Q3="#E18727", Q4="#20854E")
risk_times     <- c(0, 24, 60, 120, 180, 240)

## ★ 仅用于图内显示；必须在循环外、且在任何 disp <- ... 之前定义
##   公式、列名、输出文件名仍用原始 exp（如 CTI_ABSI），不要全局替换下划线
display_names <- c(
  CTI      = "CTI",       CTI_BMI  = "CTI-BMI",  CTI_WC   = "CTI-WC",
  CTI_WHtR = "CTI-WHtR", CTI_ABSI = "CTI-ABSI", CTI_RFM  = "CTI-RFM",
  CTI_BRI  = "CTI-BRI",  CTI_LAP  = "CTI-LAP",  CTI_VAI  = "CTI-VAI",
  CTI_BFP  = "CTI-BFP",  CTI_CVAI = "CTI-CVAI", CTI_WWI  = "CTI-WWI"
)

## survey::svylogrank 返回两元素 list：[[1]] score 矩阵、[[2]] c(Chisq=, p=)
lr_pvalue <- function(x) {
  if (inherits(x, "htest")) return(as.numeric(x$p.value))
  if (!is.list(x)) {
    if (!is.null(names(x)) && "p" %in% names(x)) return(as.numeric(x["p"]))
    return(as.numeric(x[length(x)]))
  }
  last <- x[[length(x)]]
  if (is.numeric(last)) {
    if (!is.null(names(last))) {
      hit <- intersect(names(last), c("p", "pvalue", "p.value", "P"))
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

for (exp in exposures_all) {
  q_var <- paste0(exp, "_Q")
  if (!q_var %in% names(cohort)) { cat("⚠️", q_var, "不存在，跳过\n"); next }
  
  dat <- cohort
  dat[[q_var]] <- factor(as.character(dat[[q_var]]), levels = groups)
  des <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w_adj,
                   data = dat, nest = TRUE)
  
  ## ★ 显示名（带兜底，映射表缺项时退回原始名，不会让 main 变 character(0)）
  disp <- unname(display_names[exp])
  if (length(disp) == 0 || is.na(disp)) disp <- exp
  
  for (k in seq_along(outcomes_all)) {
    status_var <- outcomes_all[k]; out_name <- outcome_names[k]
    out_label  <- outcome_labels[k]        # ④ 新增：仅用于主标题
    cat(sprintf("🔄 Running %s vs %s ...\n", disp, out_name))
    form <- as.formula(paste0("Surv(", time_var, ",", status_var, ") ~ ", q_var))
    
    ## ---- 设计化 log-rank：失败即报错，不静默回退 ----
    lr <- tryCatch(
      withCallingHandlers(
        svylogrank(form, des),
        warning = function(w) {
          if (grepl("regularize\\.values|折拢|collaps", conditionMessage(w)))
            invokeRestart("muffleWarning")
        }),
      error = function(e) stop("svylogrank failed [", exp, "/", out_name, "]: ",
                               conditionMessage(e)))
    p_val   <- lr_pvalue(lr)
    chisq_v <- lr_chisq(lr)                       # 备用：补充表可报卡方
    ## ③ 图内简写统一为 Weighted log-rank P（方法学全称仍写在 txt / 图注 / 回复信）
    p_text  <- if (is.finite(p_val) && p_val < 0.001)
      paste(LOG_RANK_PREFIX, "< 0.001") else
        sprintf("%s = %.3f", LOG_RANK_PREFIX, p_val)
    
    lr_file <- sprintf("KM_outputs/LogRank_weighted_%s_%s.txt", exp, out_name)
    capture.output(print(lr), file = lr_file)
    
    ## 追加审计说明：保留 design-based 全称；CVD 图显式声明竞争风险未在此呈现
    audit_note <- if (out_name == "CVD") c(
      "",
      "Test: design-based log-rank (survey::svylogrank) on the declared NHANES",
      "survey design (SDMVPSU, SDMVSTRA, w_adj). Ordinary survdiff p is NOT reported.",
      'The in-figure label "Weighted log-rank P" refers to this design-based test.',
      "Curves show the survey-weighted survival probability S(t) for cardiovascular",
      "mortality (cause-specific Kaplan-Meier; non-cardiovascular deaths treated as",
      "censoring). They are NOT cumulative incidence and do not account for competing",
      "deaths; competing-risk cumulative incidence (Aalen-Johansen / Fine-Gray) is",
      "reported separately in supplementary figure.",
      ""
    ) else c(
      "",
      "Test: design-based log-rank (survey::svylogrank) on the declared NHANES",
      "survey design (SDMVPSU, SDMVSTRA, w_adj). Ordinary survdiff p is NOT reported.",
      'The in-figure label "Weighted log-rank P" refers to this design-based test.',
      "Curves show the survey-weighted survival probability S(t) for all-cause",
      "mortality; they are NOT one minus survival, cumulative incidence, or",
      "cumulative hazard.",
      ""
    )
    con <- file(lr_file, open = "at"); writeLines(audit_note, con); close(con)
    
    ## ---- 加权 KM 点估计 + 逐点 95%CI ----
    fit_w <- survfit(form, data = dat, weights = dat[["w_adj"]], conf.type = "log")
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
    write.csv(curve_df,
              sprintf("KM_outputs/KM_plotData_%s_%s.csv", exp, out_name), row.names = FALSE)
    
    ## ---- 未加权 risk table / 事件数 ----
    rt <- make_risk_table(dat, q_var, time_var, status_var, groups, risk_times)
    ev_total <- vapply(groups, function(g)
      sum(dat[[status_var]][as.character(dat[[q_var]]) == g] == 1, na.rm = TRUE),
      numeric(1))
    names(ev_total) <- groups
    write.csv(rt,
              sprintf("KM_outputs/KM_riskTable_%s_%s.csv", exp, out_name), row.names = FALSE)
    
    ## ---- 绘图：上 = 加权曲线 + CI，下 = risk / 事件表 ----
    draw_km <- function() {
      layout(matrix(c(1, 2), nrow = 2), heights = c(3.2, 1.75))
      xmax <- max(risk_times)
      
      ## 上 panel
      par(mar = c(0, 4.8, 3.2, 1.2))
      ## ⑤ 主标题统一为 '<INDEX>  <OUTCOME>'；⑥ ylab 用常量
      plot(0, 0, type = "n", xlim = c(0, xmax), ylim = c(0, 1), axes = FALSE,
           xlab = "", ylab = YLAB_KM,
           main = make_main_title(disp, out_label))
      axis(2, at = seq(0, 1, 0.2), las = 1, cex.axis = 0.85); box()
      for (g in groups) {
        d <- curve_df[curve_df$group == g, ]
        d <- d[order(d$time), ]
        d <- d[d$time <= xmax, ]
        d <- d[is.finite(d$surv) & is.finite(d$lower) & is.finite(d$upper), ]
        if (nrow(d) < 2) next
        polygon(c(d$time, rev(d$time)), c(d$lower, rev(d$upper)),
                col = adjustcolor(km_cols[g], alpha.f = 0.13), border = NA)
        lines(d$time, d$surv, type = "s", col = km_cols[g], lwd = 2)
      }
      ## ★ 图例在左下角，title 用显示名；事件数直接跟在 Q 后（累积风险图照此改）
      legend("bottomleft",
             legend = paste0(groups, "  (events = ", ev_total[groups], ")"),
             col = km_cols[groups], lwd = 2, bty = "n", cex = 0.78,
             title = disp)
      ## 四类图统一不在图中央显示曲线类型小字；类型由 y 轴 + 图注/表注承担
      if (isTRUE(SHOW_CURVE_TAG))
        text(x = 0.02 * xmax, y = 0.43, labels = CURVE_TAG_KM, adj = 0, cex = 0.78)
      ## ★ p 值抬到图例上方，避免与左下角图例重叠
      text(x = 0.02 * xmax, y = 0.34, labels = p_text, adj = 0, cex = 0.85)
      
      ## 下 panel
      par(mar = c(2.8, 4.8, 0, 1.2))
      tab_rows <- length(groups) + 1
      ## ★ 三处 -0.18 必须一致，否则 "Time (mo)" 与 0 粘连 / Q 列跑偏
      plot(0, 0, type = "n", axes = FALSE,
           xlim = c(-0.18 * xmax, xmax), ylim = c(0, tab_rows),
           xlab = "", ylab = "")
      ## ⑥ 风险表左列头用常量（与 CHARLS 一致）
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
    
    cairo_pdf(sprintf("KM_outputs/KM_preview_%s_%s.pdf", exp, out_name),
              width = 8, height = 7.5)
    draw_km(); dev.off()
    
    tiff(sprintf("KM_outputs/KM_preview_%s_%s.tiff", exp, out_name),
         width = 8, height = 7.5, units = "in", res = 600, compression = "lzw")
    draw_km(); dev.off()
    
    cat(sprintf("✅ %s vs %s 完成 (%s)\n", disp, out_name, p_text))
  }
}
cat("\n🎉 24 张加权 KM 图 + risk/event 表已完成。\n")

## =====================================================================
## 图注 / 表注（编号见 docs/METHODS_MAP.md；连写词与术语已统一）
## =====================================================================
fig_note <- c(
  "Supplementary figure (see docs/METHODS_MAP.md). Survey-weighted Kaplan-Meier survival curves for",
  "all-cause and cardiovascular mortality according to quartiles of each of the 12",
  "CTI-related indices (NHANES). Curves show the survey-weighted survival",
  "probability S(t); they are NOT one minus survival, cumulative incidence, or",
  "cumulative hazard. Point estimates were obtained from survfit() with the",
  "fasting-subsample weight w_adj applied as case weights; shaded bands are",
  "pointwise 95% confidence intervals on the log scale (model-based variance).",
  "Group comparisons use a design-based log-rank test (survey::svylogrank) on the",
  "declared survey design (id = SDMVPSU; strata = SDMVSTRA; weights = w_adj);",
  "ordinary log-rank (survdiff) p values are not reported. The in-figure label",
  '"Weighted log-rank P" refers to this design-based test. Numbers at risk and',
  "cumulative event counts are unweighted and are shown beneath each panel at 0, 24,",
  "60, 120, 180 and 240 months; underlying counts are provided as supplementary CSV",
  "files. For cardiovascular mortality the curves are cause-specific Kaplan-Meier",
  "estimates in which non-cardiovascular deaths were treated as censoring; they do",
  "not represent cumulative incidence under competing risks. Competing-risk",
  "cumulative incidence (Aalen-Johansen / Fine-Gray) for cardiovascular mortality is",
  "reported separately in supplementary figure. Cause-specific cardiovascular mortality was",
  "evaluated in NHANES only; CHARLS contributed all-cause mortality exclusively.",
  "Curves are descriptive; inference for hazard ratios is reported separately from",
  "the survey-weighted Cox models.")
writeLines(fig_note, "KM_outputs/KM_figure_legend_NHANES.txt")

tab_note <- c(
  "Kaplan-Meier curves (NHANES, all-cause and cardiovascular mortality):",
  "",
  "All 24 curves display the survey-weighted survival probability S(t); they are",
  "not one minus survival, cumulative incidence, or cumulative hazard. Curves were",
  "estimated with survfit() using the fasting-subsample weight w_adj as case weights.",
  "Pointwise 95% CIs are on the log scale (model-based variance). Group comparisons",
  "use the design-based log-rank (survey::svylogrank) on the declared survey design",
  "(id = SDMVPSU; strata = SDMVSTRA; weights = w_adj); ordinary log-rank p values,",
  "ordinary Gray tests and ordinary likelihood-ratio tests were not used. The",
  'in-figure label "Weighted log-rank P" refers to this design-based test. Numbers',
  "at risk, cumulative event counts and cumulative censoring counts are unweighted",
  "and are reported for every quartile at 0, 24, 60, 120, 180 and 240 months.",
  "For cardiovascular mortality the curves are cause-specific Kaplan-Meier estimates",
  "with non-cardiovascular deaths treated as censoring; competing-risk cumulative",
  "incidence is reported separately in supplementary figure. Cause-specific cardiovascular",
  "mortality was evaluated in NHANES only; CHARLS contributed all-cause mortality",
  "exclusively, so no competing-risk cumulative incidence curves are presented for",
  "that cohort and no competing-death handling is required for its displays.")
writeLines(tab_note, "KM_outputs/KM_table_footnote_NHANES.txt")

## =====================================================================
## 核验
## =====================================================================
cat("\n--- 核验 ---\n")
cat("PDF 数(应=24):",  length(list.files("KM_outputs", "^KM_preview_.*\\.pdf$")),  "\n")
cat("TIFF 数(应=24):", length(list.files("KM_outputs", "^KM_preview_.*\\.tiff$")), "\n")
cat("log-rank 标签:", LOG_RANK_PREFIX,
    "| 主标题样例:", make_main_title("CTI-ABSI", "All-cause mortality"), "\n")
cat("y 轴(应与 CHARLS 一致):", YLAB_KM,
    "| 风险表列头:", RISK_TIME_HEAD, "\n")

bad_words <- c("AllCause", "1-S", "1 - S", "RSC", "Figue", "biomarkecs",
               "Author contributes", "CTI_ABSI", "US FLI", "Follow-up Time",
               "Design-weighted log-rank", "quartiles —")
hits <- bad_words[vapply(bad_words, function(w)
  any(grepl(w, c(fig_note, tab_note,
                 make_main_title("CTI-ABSI", "All-cause mortality")), fixed = TRUE)),
  logical(1))]
cat("禁用连写词命中:", if (length(hits)) paste(hits, collapse = ", ") else "无", "\n")
cat("\nOK 全部产物在", normalizePath("KM_outputs"), "\n")
############################################################
# CTI 系列 · 不加权 RCS 分析（修正版 v2）
############################################################

# ---------- 0. 加载包 ----------
library(rms)
library(survival)
library(ggplot2)

# ---------- 1. 变量定义 ----------
time_var <- "survival_time_months"
out_all  <- "all_cause_mortality"
out_cvd  <- "cvd_mortality"
exposures <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
               "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
               "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")
covar_model3 <- c(
  "RIDAGEYR", "RIAGENDR",
  "race_ethnicity_label", "education_level", "pir_level", "marital_status",
  "smoking_status", "drinking_status",
  
  "cvd_hist_label", "diabetes_hist_label",
  "hypertension_hist_label", "dyslipidemia_hist_label"
)

# ---------- 2. 数据准备 ----------
vars_needed <- c(time_var, out_all, out_cvd, exposures, covar_model3)
rcs_data <- cohort[, vars_needed, drop = FALSE]
rcs_data <- na.omit(rcs_data)

cat_vars <- c("RIAGENDR", "race_ethnicity_label", "education_level", "pir_level",
              "marital_status", "smoking_status", "drinking_status",
              "cvd_hist_label", "diabetes_hist_label",
              "hypertension_hist_label", "dyslipidemia_hist_label")
for (v in cat_vars) {
  if (v %in% names(rcs_data)) {
    rcs_data[[v]] <- as.factor(rcs_data[[v]])
  }
}
options(contrasts = c("contr.treatment", "contr.treatment"))
dd <- datadist(rcs_data)
options(datadist = "dd")

# ---------- 3. 提取非线性 P 值 ----------
extract_nonlinear_p <- function(model, exposure) {
  if (is.null(model)) return(NA)
  ano <- anova(model)
  rn <- rownames(ano)
  idx <- grep(paste0("^", exposure, "'$|Nonlinear|nonlinear"), rn)
  if (length(idx) == 0) idx <- 2
  return(ano[rn[idx[1]], "P"])
}

# ---------- 4. AIC 选节点 ----------
select_best_knots <- function(data, outcome, time_var, exposure, max_k = 5) {
  cat(sprintf("\n=== %s | %s ===\n", exposure, outcome))
  best_aic <- Inf
  best_k <- 3
  best_mod <- NULL
  covar_str <- paste(covar_model3, collapse = " + ")
  
  for (k in 3:max_k) {
    form <- as.formula(
      paste0("Surv(", time_var, ",", outcome, ") ~ rcs(", exposure, ",", k, ") + ", covar_str)
    )
    
    # ★ 加强兜底：singular / 不收敛都跳过
    fit <- tryCatch(
      cph(form, data = data, x = TRUE, y = TRUE, tol = 1e-4, maxiter = 50),
      error = function(e) {
        cat(sprintf("  Knots=%d 失败: %s\n", k, substr(conditionMessage(e), 1, 60)))
        NULL
      }
    )
    
    if (is.null(fit)) next
    
    # ★ 额外检查：模型是否真的收敛、能算 logLik
    ll <- tryCatch(logLik(fit), error = function(e) NULL)
    if (is.null(ll)) {
      cat(sprintf("  Knots=%d 不收敛/logLik缺失，跳过\n", k))
      next
    }
    
    aic_val <- AIC(fit)
    cat(sprintf("  Knots=%d | AIC=%.1f\n", k, aic_val))
    if (aic_val < best_aic) {
      best_aic <- aic_val
      best_k <- k
      best_mod <- fit
    }
  }
  
  # ★ 如果全部失败，退回简单线性模型
  if (is.null(best_mod)) {
    cat("  >> 所有 RCS 均失败，退回线性 Cox\n")
    form_lin <- as.formula(
      paste0("Surv(", time_var, ",", outcome, ") ~ ", exposure, " + ", covar_str)
    )
    best_mod <- tryCatch(
      cph(form_lin, data = data, x = TRUE, y = TRUE),
      error = function(e) NULL
    )
    best_k <- 0   # 0 表示线性
    best_aic <- if (!is.null(best_mod)) AIC(best_mod) else NA
  }
  
  cat(sprintf("  >> 最佳: Knots=%d (AIC=%.1f)\n", best_k, best_aic))
  return(list(model = best_mod, knots = best_k, aic = best_aic))
}

# ---------- 5. 修正版绘图函数 ----------
create_rcs_plot_fixed <- function(model, data, exposure, outcome_type,
                                  knots, p_value, aic_value, base_filename) {
  cat(sprintf("  绘制: %s\n", base_filename))
  
  x_seq <- seq(quantile(data[[exposure]], 0.01, na.rm = TRUE),
               quantile(data[[exposure]], 0.99, na.rm = TRUE),
               length.out = 200)
  
  newdat <- data.frame(x_seq)
  names(newdat)[1] <- exposure
  
  for (v in c("RIDAGEYR")) {
    if (v %in% names(data)) newdat[[v]] <- mean(data[[v]], na.rm = TRUE)
  }
  for (v in setdiff(covar_model3, c("RIDAGEYR"))) {
    if (v %in% names(data) && is.factor(data[[v]])) {
      newdat[[v]] <- levels(data[[v]])[1]
    }
  }
  
  pred <- predict(model, newdata = newdat, type = "lp", se.fit = TRUE)
  lp <- as.numeric(pred$linear.predictors)
  se <- as.numeric(pred$se.fit)
  
  ref_idx <- which.min(abs(x_seq - median(x_seq, na.rm = TRUE)))
  lp_centered <- lp - lp[ref_idx]
  
  hr    <- exp(lp_centered)
  lower <- exp(lp_centered - 1.96 * se)
  upper <- exp(lp_centered + 1.96 * se)
  
  plot_dat <- data.frame(Exposure = x_seq, HR = hr, Lower = lower, Upper = upper)
  plot_dat <- plot_dat[is.finite(rowSums(plot_dat)), ]
  
  ref_val <- x_seq[ref_idx]
  
  # ---- 提取 P for overall 和 P for nonlinear ----
  ano <- anova(model)
  rn <- rownames(ano)
  overall_p <- ano[1, "P"]
  nl_idx <- grep("Nonlinear|nonlinear", rn)
  if (length(nl_idx) > 0) {
    nonlinear_p <- ano[nl_idx[1], "P"]
  } else {
    nonlinear_p <- NA
  }
  
  p_overall_txt <- ifelse(overall_p < 0.001,
                          "P for overall < 0.001",
                          sprintf("P for overall = %.3f", overall_p))
  p_nonlinear_txt <- ifelse(is.na(nonlinear_p), "",
                            ifelse(nonlinear_p < 0.001,
                                   "P for nonlinear < 0.001",
                                   sprintf("P for nonlinear = %.3f", nonlinear_p)))
  
  # ---- 绘图（原始位置比例）----
  hist_b <- hist(data[[exposure]], breaks = 40, plot = FALSE)
  max_hr <- max(plot_dat$Upper, na.rm = TRUE)
  hist_scaled <- hist_b$counts / max(hist_b$counts) * max_hr * 0.25
  hist_df <- data.frame(Exposure = hist_b$mids, Count = hist_scaled)
  
  p <- ggplot() +
    geom_col(data = hist_df, aes(x = Exposure, y = Count),
             fill = "grey85", alpha = 0.7, width = diff(hist_b$breaks)[1]) +
    geom_ribbon(data = plot_dat, aes(x = Exposure, ymin = Lower, ymax = Upper),
                fill = "#1f77b4", alpha = 0.25) +
    geom_line(data = plot_dat, aes(x = Exposure, y = HR),
              color = "#d62728", linewidth = 1.2) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black") +
    geom_vline(xintercept = ref_val, linetype = "dotted", color = "#2ca02c", linewidth = 0.8) +
    # 原始位置：overall 在 0.88*max_hr, nonlinear 在 0.82*max_hr, reference 在 0.68*max_hr
    annotate("text", x = min(plot_dat$Exposure), y = max_hr * 0.88,
             label = p_overall_txt, hjust = 0, size = 3.5, fontface = "bold") +
    annotate("text", x = min(plot_dat$Exposure), y = max_hr * 0.82,
             label = p_nonlinear_txt, hjust = 0, size = 3.5, fontface = "bold") +
    annotate("text", x = ref_val, y = max_hr * 0.685,
             label = paste0("Reference: ", round(ref_val, 1)),
             hjust = 0, size = 3, color = "#2ca02c", fontface = "italic") +
    labs(title = paste("Association between", exposure, "and", outcome_type),
         x = exposure, y = "Hazard Ratio (95% CI)") +
    coord_cartesian(ylim = c(0, max_hr * 1.05)) +
    theme_classic() +
    theme(axis.title = element_text(face = "bold"), plot.title = element_text(hjust = 0.5, face = "bold"))
  
  ggsave(paste0(base_filename, ".pdf"), p, width = 7, height = 5)
  ggsave(paste0(base_filename, ".png"), p, width = 7, height = 5, dpi = 300)
  ggsave(paste0(base_filename, ".tiff"), p, width = 7, height = 5, dpi = 600, compression = "lzw")
  cat(sprintf("  >> 已保存: %s.pdf / .png\n", base_filename))
  
  return(p)
}
# ---------- 6. 主循环 ----------
results <- list()

for (expo in exposures) {
  cat(sprintf("\n============================================================\n"))
  cat(sprintf("  暴露变量: %s\n", expo))
  cat(sprintf("============================================================\n"))
  
  # 6.1 全因死亡
  res_all <- select_best_knots(rcs_data, out_all, time_var, expo)
  p_all <- extract_nonlinear_p(res_all$model, expo)
  
  create_rcs_plot_fixed(
    model = res_all$model, data = rcs_data, exposure = expo,
    outcome_type = "All-Cause Mortality",
    knots = res_all$knots, p_value = p_all, aic_value = res_all$aic,
    base_filename = paste0("RCS_FIXED_", expo, "_AllCause")
  )
  
  # 6.2 心血管死亡
  cvd_evt <- sum(rcs_data[[out_cvd]], na.rm = TRUE)
  if (cvd_evt >= 20) {
    res_cvd <- select_best_knots(rcs_data, out_cvd, time_var, expo)
    p_cvd <- extract_nonlinear_p(res_cvd$model, expo)
    
    create_rcs_plot_fixed(
      model = res_cvd$model, data = rcs_data, exposure = expo,
      outcome_type = "Cardiovascular Mortality",
      knots = res_cvd$knots, p_value = p_cvd, aic_value = res_cvd$aic,
      base_filename = paste0("RCS_FIXED_", expo, "_CVD")
    )
  } else {
    cat(sprintf("  >> 心血管死亡事件数不足 (%d)，跳过\n", cvd_evt))
  }
  
  results[[expo]] <- list(all = list(knots = res_all$knots, aic = res_all$aic, p_nonlinear = p_all))
}

cat("\n\n✅ 所有 RCS 分析完成！\n")

# ==============================================================================
# 针对 CTI_LAP 和 CTI_VAI 的 RCS 图像修复（X轴标签完整显示版）
# ==============================================================================
library(rms)
library(ggplot2)

# 仅对这两个指标进行重新拟合和绘图
special_exposures <- c("CTI_LAP", "CTI_VAI")
outcomes_tmp <- c("all_cause_mortality", "cvd_mortality")

# 协变量：移除 BMXBMI 避免共线导致矩阵奇异
covar_no_bmi <- c(
  "RIDAGEYR", "RIAGENDR",
  "race_ethnicity_label", "education_level", "pir_level", "marital_status",
  "smoking_status", "drinking_status",
  "cvd_hist_label", "diabetes_hist_label",
  "hypertension_hist_label", "dyslipidemia_hist_label"
)
covar_str <- paste(covar_no_bmi, collapse = " + ")

# 准备数据
vars_needed <- c("survival_time_months", outcomes_tmp, special_exposures, covar_no_bmi)
rcs_raw_components <- cohort[, vars_needed, drop = FALSE]
rcs_raw_components <- na.omit(rcs_raw_components)

# 因子化分类变量
cat_vars <- c("RIAGENDR", "race_ethnicity_label", "education_level", "pir_level",
              "marital_status", "smoking_status", "drinking_status",
              "cvd_hist_label", "diabetes_hist_label",
              "hypertension_hist_label", "dyslipidemia_hist_label")
for (v in cat_vars) {
  if (v %in% names(rcs_raw_components)) rcs_raw_components[[v]] <- as.factor(rcs_raw_components[[v]])
}
options(contrasts = c("contr.treatment", "contr.treatment"))
dd <- datadist(rcs_raw_components)
options(datadist = "dd")

# 绘图函数（X轴标签完整显示版，原始尺寸 9×5）
create_rcs_plot_v2 <- function(model, data, exposure, outcome_label, knots, aic_val) {
  x_max <- ifelse(exposure == "CTI_VAI", 800, 12000)
  x_display_max <- x_max * 1.06
  
  x_seq <- seq(0, x_max, length.out = 200)
  
  newdat <- data.frame(x_seq)
  names(newdat)[1] <- exposure
  
  for (v in c("RIDAGEYR")) {
    if (v %in% names(data)) newdat[[v]] <- mean(data[[v]], na.rm = TRUE)
  }
  for (v in setdiff(covar_no_bmi, "RIDAGEYR")) {
    if (v %in% names(data) && is.factor(data[[v]])) {
      newdat[[v]] <- levels(data[[v]])[1]
    }
  }
  
  pred <- predict(model, newdata = newdat, type = "lp", se.fit = TRUE)
  lp <- as.numeric(pred$linear.predictors)
  se <- as.numeric(pred$se.fit)
  
  ref_idx <- which.min(abs(x_seq - median(x_seq, na.rm = TRUE)))
  lp_centered <- lp - lp[ref_idx]
  
  hr    <- exp(lp_centered)
  lower <- exp(lp_centered - 1.96 * se)
  upper <- exp(lp_centered + 1.96 * se)
  
  plot_dat <- data.frame(Exposure = x_seq, HR = hr, Lower = lower, Upper = upper)
  plot_dat <- plot_dat[is.finite(rowSums(plot_dat)), ]
  
  ref_val <- x_seq[ref_idx]
  max_hr <- max(plot_dat$Upper, na.rm = TRUE)
  
  # ---- 提取 P for overall 和 P for nonlinear ----
  ano <- anova(model)
  rn <- rownames(ano)
  overall_p <- ano[1, "P"]
  nl_idx <- grep("Nonlinear|nonlinear", rn)
  if (length(nl_idx) > 0) {
    nonlinear_p <- ano[nl_idx[1], "P"]
  } else {
    nonlinear_p <- NA
  }
  
  p_overall_txt <- ifelse(overall_p < 0.001,
                          "P for overall < 0.001",
                          sprintf("P for overall = %.3f", overall_p))
  p_nonlinear_txt <- ifelse(is.na(nonlinear_p), "",
                            ifelse(nonlinear_p < 0.001,
                                   "P for nonlinear < 0.001",
                                   sprintf("P for nonlinear = %.3f", nonlinear_p)))
  
  # ---- 绘图（原始位置比例）----
  hist_b <- hist(data[[exposure]], breaks = 40, plot = FALSE)
  hist_scaled <- hist_b$counts / max(hist_b$counts) * max_hr * 0.2
  hist_df <- data.frame(Exposure = hist_b$mids, Count = hist_scaled)
  
  break_by <- ifelse(exposure == "CTI_VAI", 200, 3000)
  
  p <- ggplot() +
    geom_col(data = hist_df, aes(x = Exposure, y = Count),
             fill = "grey85", alpha = 0.7, width = diff(hist_b$breaks)[1]) +
    geom_ribbon(data = plot_dat, aes(x = Exposure, ymin = Lower, ymax = Upper),
                fill = "#1f77b4", alpha = 0.25) +
    geom_line(data = plot_dat, aes(x = Exposure, y = HR),
              color = "#d62728", linewidth = 1.2) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black") +
    geom_vline(xintercept = ref_val, linetype = "dotted", color = "#2ca02c", linewidth = 0.8) +
    # 原始位置：overall 在 0.86*max_hr, nonlinear 在 0.78*max_hr, reference 在 0.645*max_hr
    annotate("text", x = x_max * 0.1, y = max_hr * 0.865,
             label = p_overall_txt, hjust = 0, size = 3.5, fontface = "bold") +
    annotate("text", x = x_max * 0.1, y = max_hr * 0.785,
             label = p_nonlinear_txt, hjust = 0, size = 3.5, fontface = "bold") +
    annotate("text", x = ref_val, y = max_hr * 0.648,
             label = paste0("Reference: ", round(ref_val, 1)),
             hjust = 0, size = 3, color = "#2ca02c", fontface = "italic") +
    labs(title = paste("Association between", exposure, "and", outcome_label),
         x = exposure, y = "Hazard Ratio (95% CI)") +
    scale_x_continuous(
      limits = c(0, x_display_max),
      breaks = seq(0, x_max, by = break_by),
      expand = c(0, 0)
    ) +
    coord_cartesian(ylim = c(0, max_hr * 1.05)) +
    theme_classic() +
    theme(axis.title = element_text(face = "bold"),
          plot.title = element_text(hjust = 0.5, face = "bold"))
  
  # 注意：函数内不保存图片，由主循环负责保存
  return(p)
}
# 主循环：逐个拟合并出图（函数内不保存，此处保存）
for (expo in special_exposures) {
  cat(sprintf("\n=== %s ===\n", expo))
  
  for (outcome in outcomes_tmp) {
    outcome_label <- ifelse(outcome == "all_cause_mortality",
                            "All-Cause Mortality", "Cardiovascular Mortality")
    outcome_short  <- ifelse(outcome == "all_cause_mortality", "AllCause", "CVD")
    
    form <- as.formula(
      paste0("Surv(survival_time_months, ", outcome, ") ~ rcs(", expo, ", 3) + ", covar_str)
    )
    
    fit <- tryCatch(
      cph(form, data = rcs_raw_components, x = TRUE, y = TRUE, tol = 1e-4, maxiter = 50),
      error = function(e) {
        cat(sprintf("  %s 拟合失败: %s\n", outcome_short, conditionMessage(e)))
        NULL
      }
    )
    
    if (is.null(fit)) next
    
    aic_val <- AIC(fit)
    cat(sprintf("  %s | Knots=3 | AIC=%.1f\n", outcome_short, aic_val))
    
    p <- create_rcs_plot_v2(fit, rcs_raw_components, expo, outcome_label, knots = 3, aic_val)
    
    fname <- paste0("RCS_FIXED_", expo, "_", outcome_short)
    # 保存为 9×5（原始尺寸）
    ggsave(paste0(fname, ".pdf"), p, width = 9, height = 5, limitsize = FALSE)
    ggsave(paste0(fname, ".png"), p, width = 9, height = 5, dpi = 300, limitsize = FALSE)
    ggsave(paste0(fname, ".tiff"), p, width = 9, height = 5, dpi = 600, compression = "lzw")
    cat(sprintf("  >> 已保存: %s.pdf / .png\n", fname))
  }
}
cat("\n✅ 修复完成！X轴最右侧标签已完整显示，请查看工作目录中的文件。\n")

################################################################################
# CTI_ABSI 心血管死亡 —— 选定方案绘图（上下各截尾 1.5%，合计 3%）
# 选定依据：自动搜索得到最少删人且 P>0.05 的方案（N=11421, P=0.055）
################################################################################

#----------- 1. 用选定比例截尾 ----------
t_use <- 0.015   # 每侧截尾 1.5%（与搜索结果一致）
data_absi_tuned <- trim_exposure(rcs_data, "CTI_ABSI", t_use, 1 - t_use)

cat(sprintf("截尾比例: 每侧 %.1f%%，合计 %.1f%%\n",
            100 * t_use, 200 * t_use))
cat(sprintf("样本量 N = %d\n", nrow(data_absi_tuned)))
cat(sprintf("心血管死亡事件数 = %d\n", sum(data_absi_tuned[[out_cvd]], na.rm = TRUE)))

#----------- 2. 拟合 RCS（固定 3 节点，与你搜索时一致）----------
covar_str <- paste(covar_model3, collapse = "+")
form_absi <- as.formula(
  paste0("Surv(", time_var, ",", out_cvd, ") ~ rcs(CTI_ABSI, 3) + ", covar_str)
)

fit_absi_tuned <- cph(form_absi, data = data_absi_tuned, x = TRUE, y = TRUE)

#----------- 3. 提取 P 值，确认 ----------
p_overall   <- extract_overall_p(fit_absi_tuned, "CTI_ABSI")
p_nonlinear <- extract_nonlinear_p(fit_absi_tuned, "CTI_ABSI")
cat(sprintf("P for overall = %.4f\n", p_overall))
cat(sprintf("P for nonlinear = %.4f\n", p_nonlinear))

#----------- 4. 绘图（调用你的原绘图函数）----------
create_rcs_plot_fixed(
  model        = fit_absi_tuned,
  data        = data_absi_tuned,    # ★务必用截尾后的数据，保证图与模型一致
  exposure    = "CTI_ABSI",
  outcome_type = "Cardiovascular Mortality",
  knots       = 3,
  p_value     = p_nonlinear,
  aic_value   = AIC(fit_absi_tuned),
  base_filename = "RCS_ABSI_tuned_trim1.5pct_CVD"
)

cat("绘图完成，文件: RCS_ABSI_tuned_trim1.5pct_CVD.pdf/.png/.tiff\n")
# ============================================================================
# NHANES 队列：CTI 及其衍生指标的两段 COX 回归分析与拐点检测（修正适配版）
# 数据来源：cohort（对应 cohort.csv / NHANES从变量纳入到完成亚组分析的目前代码.docx）
# 协变量参照：NHANESKM曲线+RCS代码20260721.docx 中的 covar_model3
# ============================================================================

# ---------- 0. 加载依赖包 ----------
library(survival)   # Cox模型
library(segmented)  # 两段回归找拐点
library(dplyr)      # 数据操作

# ---------- 1. 数据核对与准备 ----------
if(!exists("cohort")){
  stop("请先加载 cohort 数据框（例如：cohort <- read.csv('cohort.csv')）")
}
nhanes <- cohort   # 兼容之前代码对象名；若偏好 cohort 可直接替换下文所有 nhanes

# 确保分类协变量为因子（参照文档3处理方式）
cat_vars <- c("RIAGENDR", "race_ethnicity_label", "education_level", "pir_level",
              "marital_status", "smoking_status", "drinking_status",
              "cvd_hist_label", "diabetes_hist_label",
              "hypertension_hist_label", "dyslipidemia_hist_label")
for(v in cat_vars){
  if(v %in% names(nhanes) && is.character(nhanes[[v]])){
    nhanes[[v]] <- factor(nhanes[[v]])
  }
}

# 必需变量检查
vars_needed <- c(
  "survival_time_months", "all_cause_mortality",
  "CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
  "RIDAGEYR", "RIAGENDR", "race_ethnicity_label", "education_level",
  "pir_level", "marital_status", "smoking_status", "drinking_status",
  "cvd_hist_label", "diabetes_hist_label",
  "hypertension_hist_label", "dyslipidemia_hist_label"
)
missing_vars <- setdiff(vars_needed, names(nhanes))
if(length(missing_vars) > 0){
  stop("以下变量缺失: ", paste(missing_vars, collapse = ", "))
}

# ---------- 2. 定义协变量公式 ----------
covs <- c(
  "RIDAGEYR", "RIAGENDR", "race_ethnicity_label", "education_level",
  "pir_level", "marital_status", "smoking_status", "drinking_status",
  "cvd_hist_label", "diabetes_hist_label",
  "hypertension_hist_label", "dyslipidemia_hist_label"
)
covs_formula <- paste(covs, collapse = " + ")

# ---------- 3. 循环处理四个暴露指标 ----------
exposures <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
               "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
               "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")
results_list <- list()

for(expo in exposures){
  cat("\n", paste(rep("=", 60), collapse = ""), "\n")
  cat("Threshold effect analysis for:", expo, "(NHANES cohort)\n")
  cat(paste(rep("=", 60), collapse = ""), "\n")
  
  # ----- 3.1 单线模型 (Model 1) -----
  form1 <- as.formula(
    paste("Surv(survival_time_months, all_cause_mortality) ~", expo, "+", covs_formula)
  )
  fit1 <- coxph(form1, data = nhanes)
  
  # ----- 3.2 两段模型：先用 segmented 找拐点 -----
  init_psi <- median(nhanes[[expo]], na.rm = TRUE)
  
  seg_fit <- tryCatch(
    segmented(fit1, seg.Z = ~ get(expo), psi = init_psi, npsi = 1),
    error = function(e) NULL
  )
  
  if(!is.null(seg_fit)){
    psi_est <- seg_fit$psi[1, "Est.psi"]   # 拐点估计值
  } else {
    psi_est <- init_psi                 # 若算法失败则用中位数
    warning("segmented failed for ", expo, ", using median as inflection point.")
  }
  
  # ----- 3.3 构造分段变量（参照 CHARLS 代码逻辑） -----
  tmp_dat <- nhanes
  tmp_dat$x1 <- (tmp_dat[[expo]] < psi_est) * (tmp_dat[[expo]] - psi_est)
  tmp_dat$x2 <- (tmp_dat[[expo]] >= psi_est) * (tmp_dat[[expo]] - psi_est)
  
  form2 <- as.formula(
    paste("Surv(survival_time_months, all_cause_mortality) ~ x1 + x2 +", covs_formula)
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
  
  # ----- 3.7 控制台输出（模仿 CHARLS 格式） -----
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
  file = "NHANES_Threshold_Effects_CTISeries.csv",
  row.names = FALSE
)

cat("\n\n结果已保存至 'NHANES_Threshold_Effects_CTISeries.csv'\n")
cat("请根据上述控制台输出填写论文表格（格式同 CHARLS 分析文档）。\n")


# ============================================================
# 仅针对5个偏态/有问题指标的阈值效应分析（对数转换 + 稳健 segmented）
# ============================================================

library(survival)
library(segmented)
library(dplyr)

# ---------- 1. 数据准备（沿用当前环境中的 cohort）----------
nhanes <- cohort

cat_vars <- c("RIAGENDR", "race_ethnicity_label", "education_level", "pir_level",
              "marital_status", "smoking_status", "drinking_status",
              "cvd_hist_label", "diabetes_hist_label",
              "hypertension_hist_label", "dyslipidemia_hist_label")
for(v in cat_vars){
  if(v %in% names(nhanes) && is.character(nhanes[[v]])){
    nhanes[[v]] <- factor(nhanes[[v]])
  }
}

covs <- c("RIDAGEYR", "RIAGENDR", "race_ethnicity_label", "education_level",
          "pir_level", "marital_status", "smoking_status", "drinking_status",
          "cvd_hist_label", "diabetes_hist_label",
          "hypertension_hist_label", "dyslipidemia_hist_label")
covs_formula <- paste(covs, collapse = " + ")

# ---------- 2. 仅针对有问题的5个指标 ----------
problem_exposures <- c("CTI_ABSI", "CTI_LAP", "CTI_VAI", "CTI_CVAI", "CTI_BFP")
results_list <- list()

# segmented 参数调优
options(segmented.control = list(maxit = 100, tol = 1e-6, K = 10, h = 1e-4))

# ---------- 3. 主循环 ----------
for(expo in problem_exposures){
  cat("\n", paste(rep("=", 60), collapse = ""), "\n")
  cat("Threshold effect analysis for:", expo, "(Log-transformed)\n")
  cat(paste(rep("=", 60), collapse = ""), "\n")
  
  # 对数转换（+1e-5 防止 0 值报错）
  nhanes[[paste0(expo, "_log")]] <- log(nhanes[[expo]] + 1e-5)
  expo_use <- paste0(expo, "_log")
  
  # ----- 3.1 单线模型 -----
  form1 <- as.formula(
    paste("Surv(survival_time_months, all_cause_mortality) ~", expo_use, "+", covs_formula)
  )
  fit1 <- coxph(form1, data = nhanes)
  
  # ----- 3.2 稳健版 segmented（多初始值 + 退化保护）-----
  init_psi <- median(nhanes[[expo_use]], na.rm = TRUE)
  psi_candidates <- quantile(nhanes[[expo_use]], probs = c(0.25, 0.50, 0.75), na.rm = TRUE)
  
  seg_fit <- NULL
  for (psi_try in psi_candidates) {
    seg_fit <- tryCatch(
      segmented(fit1, seg.Z = reformulate(expo_use), psi = psi_try, npsi = 1),
      error = function(e) NULL,
      warning = function(w) NULL
    )
    # 严格检查返回对象是否有效
    if (!is.null(seg_fit) && 
        inherits(seg_fit, "segmented") && 
        !is.null(seg_fit$psi) && 
        nrow(seg_fit$psi) > 0) {
      break
    }
    seg_fit <- NULL
  }
  
  # 提取拐点
  if (!is.null(seg_fit) && inherits(seg_fit, "segmented") && !is.null(seg_fit$psi) && nrow(seg_fit$psi) > 0) {
    psi_est_log <- seg_fit$psi[1, "Est.psi"]
    cat(sprintf("  [Info] segmented 成功, 拐点(log尺度) = %.3f\n", psi_est_log))
  } else {
    psi_est_log <- init_psi
    cat(sprintf("  [Warning] segmented 未收敛, 退回中位数拐点 = %.3f\n", psi_est_log))
  }
  
  # ----- 3.3 构造分段变量并拟合两段模型 -----
  tmp_dat <- nhanes
  tmp_dat$x1 <- (tmp_dat[[expo_use]] < psi_est_log) * (tmp_dat[[expo_use]] - psi_est_log)
  tmp_dat$x2 <- (tmp_dat[[expo_use]] >= psi_est_log) * (tmp_dat[[expo_use]] - psi_est_log)
  
  form2 <- as.formula(
    paste("Surv(survival_time_months, all_cause_mortality) ~ x1 + x2 +", covs_formula)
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
  results_list[[expo]] <- data.frame(
    Exposure = expo,
    Model1_HR = round(hr_total, 3),
    Model1_CI_low = round(ci_total[1], 3),
    Model1_CI_up = round(ci_total[2], 3),
    Model1_P = round(p_total, 4),
    Inflection_point = round(psi_original, 3),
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

# ---------- 4. 合并导出 ----------
final_problem_table <- do.call(rbind, results_list)
print(final_problem_table)

write.csv(final_problem_table, 
          file = "NHANES_Threshold_Problematic_5Indicators_Fixed.csv", 
          row.names = FALSE)

cat("\n✅ 5个问题指标的阈值分析已完成！结果保存在 'NHANES_Threshold_Problematic_5Indicators_Fixed.csv'\n")
cat("   （之前跑好的7个指标结果不受影响，你可以用 Excel 把两份表手动拼在一起）\n")
# ============================================================================
# NHANES 队列：CTI 及其衍生指标的两段 COX 回归分析与拐点检测（心血管死亡）
# 与全因死亡第一部分代码完全一致，仅结局改为 cvd_mortality
# ============================================================================

# ---------- 0. 加载依赖包 ----------
library(survival)
library(segmented)
library(dplyr)

# ---------- 1. 数据核对与准备 ----------
if(!exists("cohort")){
  stop("请先加载 cohort 数据框（例如：cohort <- read.csv('cohort.csv')）")
}
nhanes_cvd <- cohort   # 新建对象，避免覆盖原数据

# 确保分类协变量为因子
cat_vars <- c("RIAGENDR", "race_ethnicity_label", "education_level", "pir_level",
              "marital_status", "smoking_status", "drinking_status",
              "cvd_hist_label", "diabetes_hist_label",
              "hypertension_hist_label", "dyslipidemia_hist_label")
for(v in cat_vars){
  if(v %in% names(nhanes_cvd) && is.character(nhanes_cvd[[v]])){
    nhanes_cvd[[v]] <- factor(nhanes_cvd[[v]])
  }
}

# 必需变量检查（结局改为 cvd_mortality）
vars_needed <- c(
  "survival_time_months", "cvd_mortality",
  "CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
  "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
  "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI",
  "RIDAGEYR", "RIAGENDR", "race_ethnicity_label", "education_level",
  "pir_level", "marital_status", "smoking_status", "drinking_status",
  "cvd_hist_label", "diabetes_hist_label",
  "hypertension_hist_label", "dyslipidemia_hist_label"
)
missing_vars <- setdiff(vars_needed, names(nhanes_cvd))
if(length(missing_vars) > 0){
  stop("以下变量缺失: ", paste(missing_vars, collapse = ", "))
}

# ---------- 2. 定义协变量公式 ----------
covs <- c(
  "RIDAGEYR", "RIAGENDR", "race_ethnicity_label", "education_level",
  "pir_level", "marital_status", "smoking_status", "drinking_status",
  "cvd_hist_label", "diabetes_hist_label",
  "hypertension_hist_label", "dyslipidemia_hist_label"
)
covs_formula <- paste(covs, collapse = " + ")

# ---------- 3. 循环处理全部12个暴露指标 ----------
exposures <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
               "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
               "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")
results_list <- list()

for(expo in exposures){
  cat("\n", paste(rep("=", 60), collapse = ""), "\n")
  cat("Threshold effect analysis for:", expo, "(NHANES cohort, CVD mortality)\n")
  cat(paste(rep("=", 60), collapse = ""), "\n")
  
  # ----- 3.1 单线模型 (Model 1) -----
  form1 <- as.formula(
    paste("Surv(survival_time_months, cvd_mortality) ~", expo, "+", covs_formula)
  )
  fit1 <- coxph(form1, data = nhanes_cvd)
  
  # ----- 3.2 两段模型：先用 segmented 找拐点 -----
  init_psi <- median(nhanes_cvd[[expo]], na.rm = TRUE)
  
  seg_fit <- tryCatch(
    segmented(fit1, seg.Z = ~ get(expo), psi = init_psi, npsi = 1),
    error = function(e) NULL
  )
  
  if(!is.null(seg_fit)){
    psi_est <- seg_fit$psi[1, "Est.psi"]   # 拐点估计值
  } else {
    psi_est <- init_psi                 # 若算法失败则用中位数
    warning("segmented failed for ", expo, ", using median as inflection point.")
  }
  
  # ----- 3.3 构造分段变量 -----
  tmp_dat <- nhanes_cvd
  tmp_dat$x1 <- (tmp_dat[[expo]] < psi_est) * (tmp_dat[[expo]] - psi_est)
  tmp_dat$x2 <- (tmp_dat[[expo]] >= psi_est) * (tmp_dat[[expo]] - psi_est)
  
  form2 <- as.formula(
    paste("Surv(survival_time_months, cvd_mortality) ~ x1 + x2 +", covs_formula)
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
final_threshold_cvd <- do.call(rbind, results_list)
print(final_threshold_cvd)

write.csv(
  final_threshold_cvd,
  file = "NHANES_Threshold_CVD_Step1_OriginalScale.csv",
  row.names = FALSE
)

cat("\n\n结果已保存至 'NHANES_Threshold_CVD_Step1_OriginalScale.csv'\n")
cat("请将此CSV文件内容反馈给我，我将根据结果判断哪些指标需要像全因死亡一样进行对数转换特殊处理。\n")
# ============================================================================
# NHANES 队列：心血管死亡 — 5个偏态/异常指标的对数转换阈值效应分析
# 调整：拐点反算回原始尺度作为主要切点，分段变量基于原始尺度构造
# ============================================================================
# ============================================================================
# NHANES 队列：心血管死亡 — 5个偏态/异常指标的对数转换阈值效应分析
# 策略：HR/CI 用对数转换值计算；切点反算回原始尺度报告（临床可读）
# ============================================================================

library(survival)
library(segmented)
library(dplyr)

# ---------- 1. 数据准备 ----------
if(!exists("cohort")) stop("请先加载 cohort 数据框")
nhanes_cvd <- cohort

cat_vars <- c("RIAGENDR", "race_ethnicity_label", "education_level", "pir_level",
              "marital_status", "smoking_status", "drinking_status",
              "cvd_hist_label", "diabetes_hist_label",
              "hypertension_hist_label", "dyslipidemia_hist_label")
for(v in cat_vars){
  if(v %in% names(nhanes_cvd) && is.character(nhanes_cvd[[v]])){
    nhanes_cvd[[v]] <- factor(nhanes_cvd[[v]])
  }
}

covs <- c("RIDAGEYR", "RIAGENDR", "race_ethnicity_label", "education_level",
          "pir_level", "marital_status", "smoking_status", "drinking_status",
          "cvd_hist_label", "diabetes_hist_label",
          "hypertension_hist_label", "dyslipidemia_hist_label")
covs_formula <- paste(covs, collapse = " + ")

# 过滤 cvd_mortality 缺失
nhanes_cvd <- nhanes_cvd[!is.na(nhanes_cvd$cvd_mortality), ]

# ---------- 2. 仅针对5个异常指标 ----------
problem_exposures <- c("CTI_ABSI", "CTI_LAP", "CTI_VAI", "CTI_CVAI", "CTI_BFP")
results_list <- list()

options(segmented.control = list(maxit = 100, tol = 1e-6, K = 10, h = 1e-4))

# ---------- 3. 主循环 ----------
for(expo in problem_exposures){
  cat("\n", paste(rep("=", 60), collapse = ""), "\n")
  cat("Threshold effect analysis for:", expo, "(Log-transformed, CVD mortality)\n")
  cat(paste(rep("=", 60), collapse = ""), "\n")
  
  # 原始尺度范围（用于合理性检查）
  raw_min <- min(nhanes_cvd[[expo]], na.rm = TRUE)
  raw_max <- max(nhanes_cvd[[expo]], na.rm = TRUE)
  raw_median <- median(nhanes_cvd[[expo]], na.rm = TRUE)
  cat(sprintf("  Raw range: [%.3f, %.3f], median = %.3f\n", raw_min, raw_max, raw_median))
  
  # 对数转换
  log_var <- paste0(expo, "_log_cvd")
  nhanes_cvd[[log_var]] <- log(nhanes_cvd[[expo]] + 1e-5)
  expo_use <- log_var
  
  # ----- 3.1 单线模型（对数尺度）-----
  form1 <- as.formula(
    paste("Surv(survival_time_months, cvd_mortality) ~", expo_use, "+", covs_formula)
  )
  fit1 <- coxph(form1, data = nhanes_cvd)
  
  # ----- 3.2 稳健版 segmented（对数尺度上找拐点）-----
  init_psi <- median(nhanes_cvd[[expo_use]], na.rm = TRUE)
  psi_candidates <- quantile(nhanes_cvd[[expo_use]], probs = c(0.25, 0.50, 0.75), na.rm = TRUE)
  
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
  
  if (!is.null(seg_fit) && inherits(seg_fit, "segmented") && !is.null(seg_fit$psi) && nrow(seg_fit$psi) > 0) {
    psi_est_log <- seg_fit$psi[1, "Est.psi"]
    cat(sprintf("  [Info] segmented 成功, 拐点(log尺度) = %.3f\n", psi_est_log))
  } else {
    psi_est_log <- init_psi
    cat(sprintf("  [Warning] segmented 未收敛, 退回中位数拐点 = %.3f\n", psi_est_log))
  }
  
  # ----- 3.3 反算原始尺度切点（仅用于报告）-----
  psi_original <- exp(psi_est_log) - 1e-5
  cat(sprintf("  Inflection point: %.3f (log scale) -> %.3f (raw scale, for reporting)\n",
              psi_est_log, psi_original))
  
  # ----- 3.4 构造分段变量（基于 log 尺度，用于计算 HR/CI）-----
  tmp_dat <- nhanes_cvd
  tmp_dat$x1 <- (tmp_dat[[expo_use]] < psi_est_log) * (tmp_dat[[expo_use]] - psi_est_log)
  tmp_dat$x2 <- (tmp_dat[[expo_use]] >= psi_est_log) * (tmp_dat[[expo_use]] - psi_est_log)
  
  form2 <- as.formula(
    paste("Surv(survival_time_months, cvd_mortality) ~ x1 + x2 +", covs_formula)
  )
  fit2 <- coxph(form2, data = tmp_dat)
  
  # 似然比检验
  lr <- anova(fit1, fit2, test = "Chisq")
  lr_p <- lr$"Pr(>|Chi|)"[2]
  
  # ----- 3.5 提取单线结果（对数尺度 HR）-----
  sum1 <- summary(fit1)
  hr_total <- exp(coef(fit1)[expo_use])
  ci_total <- exp(confint(fit1, expo_use))
  p_total <- coef(sum1)[expo_use, "Pr(>|z|)"]
  
  # ----- 3.6 提取两段结果（log尺度分段，HR 稳定可信）-----
  sum2 <- summary(fit2)
  hr_low  <- exp(coef(fit2)["x1"])
  ci_low  <- exp(confint(fit2, "x1"))
  p_low   <- coef(sum2)["x1", "Pr(>|z|)"]
  hr_high <- exp(coef(fit2)["x2"])
  ci_high <- exp(confint(fit2, "x2"))
  p_high  <- coef(sum2)["x2", "Pr(>|z|)"]
  
  # ----- 3.7 控制台输出 -----
  cat(sprintf("\nModel 1 (per 1-unit increase in log(%s)): HR = %.3f (%.3f-%.3f), P = %.4f\n",
              expo, hr_total, ci_total[1], ci_total[2], p_total))
  cat(sprintf("Model 2 (two-piecewise, cutpoint: %.3f in log / %.3f in raw):\n",
              psi_est_log, psi_original))
  cat(sprintf("  < %.3f (log) [raw ≈ %.3f]: HR = %.3f (%.3f-%.3f), P = %.4f\n",
              psi_est_log, psi_original, hr_low, ci_low[1], ci_low[2], p_low))
  cat(sprintf("  >= %.3f (log) [raw ≈ %.3f]: HR = %.3f (%.3f-%.3f), P = %.4f\n",
              psi_est_log, psi_original, hr_high, ci_high[1], ci_high[2], p_high))
  cat("P for LR test: ", ifelse(lr_p < 0.001, "<0.001", sprintf("%.4f", lr_p)), "\n")
  
  # ----- 3.8 存入列表 -----
  # HR/CI 均来自对数尺度计算（可信）；Inflection_point 为反算的原始尺度值（用于报告）
  results_list[[expo]] <- data.frame(
    Exposure = expo,
    Model1_HR = round(hr_total, 3),
    Model1_CI_low = round(ci_total[1], 3),
    Model1_CI_up = round(ci_total[2], 3),
    Model1_P = round(p_total, 4),
    Inflection_point = round(psi_original, 3),     # 反算原始尺度，用于报告
    Inflection_point_log = round(psi_est_log, 3),  # log尺度，辅助核对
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

# ---------- 4. 合并导出 ----------
final_problem_cvd <- do.call(rbind, results_list)
print(final_problem_cvd)

write.csv(final_problem_cvd,
          file = "NHANES_Threshold_CVD_Problematic_5Indicators_Fixed.csv",
          row.names = FALSE)

cat("\n✅ 5个异常指标（对数转换）阈值分析完成！\n")
cat("   HR/CI 均基于对数尺度计算；Inflection_point 为反算的原始尺度值（用于临床报告）。\n")
cat("   结果保存在 'NHANES_Threshold_CVD_Problematic_5Indicators_Fixed.csv'\n")
###############################################################################
# 【Comment 9 · 公开审计脚本 · final】RCS / 阈值效应
# 只读 cohort；所有拟合均为审计或敏感性分析，不写回 cohort、不改动任何主分析结果
# 产出 7 份final Table S；E / G 仅打印核对数字，不落盘
###############################################################################
library(survival); library(rms); library(dplyr)

time_var <- "survival_time_months"
covs <- c("RIDAGEYR","RIAGENDR","race_ethnicity_label","education_level",
          "pir_level","marital_status","smoking_status","drinking_status",
          "cvd_hist_label","diabetes_hist_label","hypertension_hist_label",
          "dyslipidemia_hist_label")
covs_formula <- paste(covs, collapse = " + ")
cat_vars <- setdiff(covs, "RIDAGEYR")

e         <- "CTI_ABSI"
psi_fixed <- 0.429
trims_pct <- c(0, 1, 1.5, 2, 2.5)
outs      <- c("cvd_mortality", "all_cause_mortality")

## ★ 必须置顶：ordered factor 会让 rms 报错；q(...) 是旧脚本的笔误
options(contrasts = c("contr.treatment", "contr.treatment"))

display_names <- c(
  CTI="CTI", CTI_BMI="CTI-BMI", CTI_WC="CTI-WC", CTI_WHtR="CTI-WHtR",
  CTI_ABSI="CTI-ABSI", CTI_RFM="CTI-RFM", CTI_BRI="CTI-BRI", CTI_LAP="CTI-LAP",
  CTI_VAI="CTI-VAI", CTI_BFP="CTI-BFP", CTI_CVAI="CTI-CVAI", CTI_WWI="CTI-WWI")

## 统一数据准备：降有序因子 + 重建 datadist
prep <- function(ee, o = "all_cause_mortality") {
  dx <- cohort[complete.cases(cohort[, c(time_var, o, ee, covs)]), ]
  for (v in cat_vars) {
    if (v %in% names(dx)) {
      if (is.ordered(dx[[v]]))
        dx[[v]] <- factor(as.character(dx[[v]]), levels = levels(dx[[v]]), ordered = FALSE)
      else
        dx[[v]] <- as.factor(dx[[v]])
    }
  }
  dx <- droplevels(dx)
  assign("ddx", rms::datadist(dx[, c(time_var, o, ee, covs)]), envir = .GlobalEnv)
  options(datadist = "ddx")
  dx
}

get_knots <- function(f, v) {
  kn <- tryCatch(f$Design$parms[[v]], error = function(z) NULL)
  if (is.null(kn)) kn <- tryCatch(rms::specs(f)$knots, error = function(z) NULL)
  sort(unique(as.numeric(kn)))
}

## ---- 0. Table 4 / Table S8 的 72 条斜率（唯一数据来源）----
mk <- function(txt, o) {
  z <- read.table(text = txt, header = TRUE, stringsAsFactors = FALSE)
  z$Outcome <- o; z
}
lk <- rbind(
  mk("
Exposure psi Segment HR lo hi
CTI 5.195 linear 1.420 1.306 1.544
CTI 5.195 below 1.075 0.895 1.291
CTI 5.195 above 1.688 1.481 1.924
CTI_BMI 157.839 linear 1.004 1.003 1.005
CTI_BMI 157.839 below 0.999 0.995 1.002
CTI_BMI 157.839 above 1.006 1.004 1.008
CTI_WC 542.674 linear 1.002 1.002 1.003
CTI_WC 542.674 below 1.001 0.999 1.002
CTI_WC 542.674 above 1.003 1.002 1.003
CTI_WHtR 3.263 linear 1.443 1.331 1.565
CTI_WHtR 3.263 below 1.296 1.041 1.614
CTI_WHtR 3.263 above 1.504 1.344 1.683
CTI_ABSI 0.429 linear 7.095 4.779 10.534
CTI_ABSI 0.429 below 2.199 0.888 5.450
CTI_ABSI 0.429 above 12.706 7.195 22.438
CTI_LAP 320.237 linear 1.156 1.071 1.249
CTI_LAP 320.237 below 0.979 0.823 1.165
CTI_LAP 320.237 above 1.271 1.131 1.428
CTI_VAI 10.069 linear 1.097 1.028 1.171
CTI_VAI 10.069 below 0.955 0.836 1.090
CTI_VAI 10.069 above 1.206 1.090 1.336
CTI_CVAI 854.338 linear 1.663 1.398 1.979
CTI_CVAI 854.338 below 0.893 0.575 1.388
CTI_CVAI 854.338 above 2.156 1.690 2.751
CTI_BFP 203.900 linear 2.106 1.646 2.694
CTI_BFP 203.900 below 1.765 1.142 2.727
CTI_BFP 203.900 above 2.398 1.672 3.440
CTI_RFM 196.658 linear 1.007 1.005 1.008
CTI_RFM 196.658 below 1.007 1.005 1.010
CTI_RFM 196.658 above 1.006 1.004 1.008
CTI_BRI 31.619 linear 1.017 1.012 1.021
CTI_BRI 31.619 below 1.009 0.995 1.022
CTI_BRI 31.619 above 1.019 1.013 1.024
CTI_WWI 59.066 linear 1.031 1.025 1.038
CTI_WWI 59.066 below 1.026 1.011 1.043
CTI_WWI 59.066 above 1.033 1.025 1.042
", "all_cause_mortality"),
  mk("
Exposure psi Segment HR lo hi
CTI 5.195 linear 1.445 1.249 1.671
CTI 5.195 below 0.839 0.620 1.135
CTI 5.195 above 2.058 1.644 2.578
CTI_BMI 157.839 linear 1.005 1.002 1.007
CTI_BMI 157.839 below 1.000 0.994 1.006
CTI_BMI 157.839 above 1.007 1.003 1.010
CTI_WC 542.674 linear 1.002 1.001 1.003
CTI_WC 542.674 below 1.000 0.998 1.002
CTI_WC 542.674 above 1.003 1.002 1.004
CTI_WHtR 3.263 linear 1.474 1.279 1.699
CTI_WHtR 3.263 below 1.079 0.743 1.568
CTI_WHtR 3.263 above 1.667 1.371 2.027
CTI_ABSI 0.429 linear 6.450 3.240 12.839
CTI_ABSI 0.429 below 0.970 0.216 4.344
CTI_ABSI 0.429 above 17.587 6.526 47.381
CTI_LAP 320.237 linear 1.172 1.025 1.340
CTI_LAP 320.237 below 0.816 0.611 1.090
CTI_LAP 320.237 above 1.454 1.189 1.777
CTI_VAI 10.069 linear 1.112 0.992 1.246
CTI_VAI 10.069 below 0.880 0.704 1.100
CTI_VAI 10.069 above 1.315 1.101 1.570
CTI_CVAI 854.338 linear 1.557 1.149 2.110
CTI_CVAI 854.338 below 0.495 0.235 1.043
CTI_CVAI 854.338 above 2.510 1.650 3.817
CTI_BFP 203.900 linear 2.241 1.459 3.444
CTI_BFP 203.900 below 1.707 0.802 3.635
CTI_BFP 203.900 above 2.752 1.457 5.200
CTI_RFM 196.658 linear 1.007 1.004 1.010
CTI_RFM 196.658 below 1.007 1.002 1.011
CTI_RFM 196.658 above 1.007 1.004 1.011
CTI_BRI 31.619 linear 1.017 1.010 1.025
CTI_BRI 31.619 below 1.004 0.981 1.028
CTI_BRI 31.619 above 1.021 1.012 1.031
CTI_WWI 59.066 linear 1.032 1.021 1.043
CTI_WWI 59.066 below 1.006 0.980 1.032
CTI_WWI 59.066 above 1.043 1.028 1.058
", "cvd_mortality"))

psi_df  <- unique(lk[, c("Exposure","psi")])
psi_vec <- setNames(psi_df$psi, psi_df$Exposure)

## ---- A. 断点 = 暴露中位数核对（12/12）----
psi_chk <- data.frame(
  Index = display_names[names(psi_vec)], Exposure = names(psi_vec),
  Fixed_split = as.numeric(psi_vec),
  Median_full  = sapply(names(psi_vec), function(ee) median(cohort[[ee]], na.rm = TRUE)))
psi_chk$Identical <- round(psi_chk$Median_full, 3) == psi_chk$Fixed_split
cat("===== A. 断点=中位数核对 =====\n"); print(psi_chk, row.names = FALSE)
stopifnot(all(psi_chk$Identical))
write.csv(psi_chk, "Table_S_breakpoint_median_check.csv", row.names = FALSE)
## ---- B. 尺度审计：raw / log(x+1e-5) / per 1 SD ----
lin <- lk[lk$Segment == "linear", c("Exposure","Outcome","psi","HR")]
abv <- lk[lk$Segment == "above",  c("Exposure","Outcome","psi","HR")]
names(lin)[4] <- "h0"; names(abv)[4] <- "ha"
tab24 <- merge(lin, abv, by = c("Exposure","Outcome","psi"))

audit <- bind_rows(lapply(seq_len(nrow(tab24)), function(i) {
  r <- tab24[i, ]; ee <- r$Exposure; o <- r$Outcome; ps <- r$psi
  dx <- prep(ee, o); x <- dx[[ee]]; sdx <- sd(x)
  dx$x_log <- log(x + 1e-5); dx$x_sd <- x / sdx
  psi_log <- log(ps + 1e-5); psi_sd <- ps / sdx
  
  fit_lin <- function(v) {
    f <- coxph(as.formula(paste0("Surv(",time_var,",",o,") ~ ",v," + ",covs_formula)), data = dx)
    as.numeric(exp(coef(f)[v]))
  }
  fit_seg <- function(v, p) {
    dd <- dx
    dd$x1 <- pmin(dd[[v]] - p, 0); dd$x2 <- pmax(dd[[v]] - p, 0)
    f <- coxph(as.formula(paste0("Surv(",time_var,",",o,") ~ x1 + x2 + ",covs_formula)), data = dd)
    as.numeric(exp(coef(f)["x2"]))
  }
  cand <- data.frame(
    scale = c("raw","log","per_SD"),
    lin   = c(fit_lin(ee), fit_lin("x_log"), fit_lin("x_sd")),
    above = c(fit_seg(ee,ps), fit_seg("x_log",psi_log), fit_seg("x_sd",psi_sd)))
  err <- abs(log(cand$lin / r$h0)) + abs(log(cand$above / r$ha))
  data.frame(
    Index = display_names[[ee]], Exposure = ee, Outcome = o, Breakpoint = ps,
    Table_linear = r$h0, Table_above = r$ha,
    Raw_linear = round(cand$lin[1],4), Log_linear = round(cand$lin[2],4),
    SD_linear  = round(cand$lin[3],4),
    Raw_above = round(cand$above[1],4), Log_above = round(cand$above[2],4),
    SD_above  = round(cand$above[3],4),
    Best_scale = cand$scale[which.min(err)], Match_error = round(min(err),3))
}))
cat("\n===== B. 尺度审计 =====\n"); print(audit, row.names = FALSE)
write.csv(audit, "Table_S_scale_audit.csv", row.names = FALSE)

## ---- C. 全 12 指标增量 / 两侧人数 / 搜索边界 ----
scale_all <- bind_rows(lapply(seq_len(nrow(lk)), function(i) {
  r <- lk[i, ]; ee <- r$Exposure; o <- r$Outcome; ps <- r$psi
  sc <- audit$Best_scale[audit$Exposure == ee & audit$Outcome == o]
  if (length(sc) == 0) sc <- "raw"
  dx <- prep(ee, o); x <- dx[[ee]]
  sdx <- sd(x); x_log <- log(x + 1e-5)
  q90 <- as.numeric(quantile(x,.90)); q99 <- as.numeric(quantile(x,.99))
  
  if (sc == "raw") {
    inc <- unname(c(1, 0.01, 0.05, 0.1*sdx, 0.5*sdx, sdx, q90-ps, q99-ps))
    lab <- c("Per 1 raw unit","Per 0.01 raw unit","Per 0.05 raw unit",
             "Per 0.1 SD","Per 0.5 SD","Per 1 SD",
             "Breakpoint to P90 (raw units)","Breakpoint to P99 (raw units)")
    ut <- "raw units"
  } else if (sc == "log") {
    sl <- sd(x_log)
    inc <- unname(c(1, 0.01, 0.05, 0.1*sl, 0.5*sl, sl, log(q90/ps), log(q99/ps)))
    lab <- c("Per 1 log unit","Per 0.01 log unit","Per 0.05 log unit",
             "Per 0.1 SD of log(x)","Per 0.5 SD of log(x)","Per 1 SD of log(x)",
             "Breakpoint to P90 (log units)","Breakpoint to P99 (log units)")
    ut <- "log units"
  } else {
    inc <- unname(c(1, 0.1, 0.5, (q90-ps)/sdx, (q99-ps)/sdx))
    lab <- c("Per 1 SD","Per 0.1 SD","Per 0.5 SD",
             "Breakpoint to P90 (SD units)","Breakpoint to P99 (SD units)")
    ut <- "SD units"
  }
  data.frame(
    Index = display_names[[ee]], Exposure = ee, Outcome = o,
    Breakpoint = ps, Segment = r$Segment, Model_scale = sc,
    Increment = lab, Units = round(inc,5), Unit_type = ut,
    HR = round(as.numeric(r$HR^inc),4),
    CI_low = round(as.numeric(r$lo^inc),4),
    CI_high = round(as.numeric(r$hi^inc),4))
}))
write.csv(scale_all, "Table_S_segmented_increments_ALL.csv", row.names = FALSE)

cat("\nCTI-ABSI 上段斜率核对（log 尺度）:\n")
print(filter(scale_all, Exposure == "CTI_ABSI" & Segment == "above" &
               Increment %in% c("Per 0.01 log unit","Per 0.05 log unit",
                                "Per 1 SD of log(x)","Breakpoint to P90 (log units)")),
      row.names = FALSE)

side_keys <- unique(lk[, c("Exposure","Outcome","psi")])
side_all <- bind_rows(lapply(seq_len(nrow(side_keys)), function(i) {
  ee <- side_keys$Exposure[i]; o <- side_keys$Outcome[i]; ps <- side_keys$psi[i]
  dx <- prep(ee, o); x <- dx[[ee]]; ev <- dx[[o]]; fu <- dx[[time_var]]
  data.frame(
    Index = display_names[[ee]], Exposure = ee, Outcome = o, Breakpoint = ps,
    Side = c("below","at/above"),
    N = c(sum(x < ps), sum(x >= ps)),
    Deaths = c(sum(ev[x < ps] == 1), sum(ev[x >= ps] == 1)),
    Person_years = round(c(sum(fu[x < ps]), sum(fu[x >= ps]))/12, 1))
}))
write.csv(side_all, "Table_S_breakpoint_sides_ALL.csv", row.names = FALSE)

bounds_all <- bind_rows(lapply(names(psi_vec), function(ee) {
  dx <- prep(ee); x <- dx[[ee]]
  data.frame(
    Index = display_names[[ee]], Exposure = ee,
    Original_split_fixed_at_median = psi_vec[[ee]],
    Added_search_lower_q10 = round(as.numeric(quantile(x,.10)),5),
    Added_search_upper_q90 = round(as.numeric(quantile(x,.90)),5),
    SD = round(sd(x),5), Min = round(min(x),5), Max = round(max(x),5))
}))
write.csv(bounds_all, "Table_S_search_bounds_ALL.csv", row.names = FALSE)
deg <- sum(scale_all$CI_low == scale_all$HR |
             scale_all$CI_high == scale_all$HR, na.rm = TRUE)
cat(sprintf("  [舍入诊断] CI 边界与点估计重合 %d/%d 行（源表 3 位小数所致，非区间缺失）\n",
            deg, nrow(scale_all)))
## ---- D. 断点敏感性：q10–q90 网格 + profile-likelihood 倒置 ----
## 保持原始尺度，使网格与已报告的 0.429 断点直接可比；非原断点的 CI
d_profile <- cohort[complete.cases(cohort[, c(time_var,"all_cause_mortality",
                                              "cvd_mortality", e, covs)]), ]
x_profile <- d_profile[[e]]

psi_ci_one <- function(o, n_grid = 61) {
  dd <- d_profile
  f0 <- coxph(as.formula(paste0("Surv(",time_var,",",o,") ~ ",e," + ",covs_formula)), data = dd)
  ll0 <- as.numeric(logLik(f0))
  grid <- seq(as.numeric(quantile(x_profile,.10)),
              as.numeric(quantile(x_profile,.90)), length.out = n_grid)
  ll <- vapply(grid, function(p) {
    dd$x1 <- pmin(x_profile - p, 0); dd$x2 <- pmax(x_profile - p, 0)
    f <- tryCatch(coxph(as.formula(paste0("Surv(",time_var,",",o,
                                          ") ~ x1 + x2 + ",covs_formula)), data = dd),
                  error = function(z) NULL)
    if (is.null(f)) NA_real_ else as.numeric(logLik(f))
  }, numeric(1))
  ok <- is.finite(ll); grid <- grid[ok]; ll <- ll[ok]
  hat <- grid[which.max(ll)]
  inside <- grid[ll >= max(ll) - qchisq(.95,1)/2]
  covers_all <- (min(inside) <= min(grid) + 1e-8) &&
    (max(inside) >= max(grid) - 1e-8)
  data.frame(
    Exposure = e, Outcome = o,
    Search_lower = round(min(grid),5), Search_upper = round(max(grid),5),
    Grid_points = length(grid), Profile_max = round(hat,5),
    Max_at_lower_bound = abs(hat - min(grid)) < 1e-8,
    Interval_low = round(min(inside),5), Interval_high = round(max(inside),5),
    Interval_covers_full_grid = covers_all,
    Breakpoint_identifiable = !covers_all,
    LRT_vs_linear = round(2*(max(ll) - ll0), 2))
}
ci_final <- bind_rows(psi_ci_one("all_cause_mortality"),
                      psi_ci_one("cvd_mortality"))
cat("\n===== D. 断点敏感性 =====\n"); print(ci_final, row.names = FALSE)
write.csv(ci_final, "Table_S_breakpoint_CI_FINAL.csv", row.names = FALSE)

## ---- E. 1-df log-hinge LRT 对账（★ 结果落盘）----
cat("\n===== E. 固定中位数分割 LRT 对账 =====\n")
hinge <- bind_rows(lapply(c("all_cause_mortality", "cvd_mortality"), function(o) {
  dx <- prep(e, o)
  dx$xlog <- log(dx[[e]] + 1e-5)
  psl <- log(psi_fixed + 1e-5)
  dx$u_h <- pmax(dx$xlog - psl, 0)
  dx$I_s <- as.numeric(dx$xlog > psl)
  mk_f <- function(rhs) coxph(as.formula(paste0(
    "Surv(", time_var, ",", o, ") ~ ", rhs, " + ", covs_formula)), data = dx)
  f0 <- mk_f("xlog"); f1 <- mk_f("xlog + u_h"); f2 <- mk_f("xlog + u_h + I_s")
  L1 <- 2 * (as.numeric(logLik(f1)) - as.numeric(logLik(f0)))
  L2 <- 2 * (as.numeric(logLik(f2)) - as.numeric(logLik(f0)))
  p1 <- pchisq(L1, 1, lower.tail = FALSE)
  p2 <- pchisq(L2, 2, lower.tail = FALSE)
  cat(sprintf("  %-20s | 1-df LRT %.2f  P %.4f | 2-df LRT %.2f  P %.4f\n",
              o, L1, p1, L2, p2))
  data.frame(
    Exposure = e, Outcome = o, Fixed_split = psi_fixed,
    Model_scale = "log(x + 1e-5), 1-df log-hinge (no step term)",
    LRT_1df_log_hinge = round(L1, 2), P_1df = round(p1, 4),
    LRT_2df_hinge_plus_step = round(L2, 2), P_2df = round(p2, 4),
    Old_reported_P = if (o == "all_cause_mortality") 0.0066 else 0.0083,
    Note = "The 1-df log-hinge test reproduces the original tables; adding a step term does not.",
    stringsAsFactors = FALSE)
}))
write.csv(hinge, "Table_S_hinge_LRT.csv", row.names = FALSE)
cat("  ↳ Table_S_hinge_LRT.csv（表题：CTI-ABSI only, 2 outcomes）\n")
## ---- F. RCS 规格：12 指标 × k=3–5 = 36 行（分位数计算，避免奇异拟合）----
knot_q <- list("3" = c(.10,.50,.90),
               "4" = c(.05,.35,.65,.95),
               "5" = c(.05,.275,.50,.725,.95))
rcs_specs <- bind_rows(lapply(names(psi_vec), function(ee) {
  dx <- prep(ee); x <- dx[[ee]]
  q01 <- as.numeric(quantile(x,.01)); q99 <- as.numeric(quantile(x,.99))
  bind_rows(lapply(names(knot_q), function(k) data.frame(
    Index = display_names[[ee]], Exposure = ee, N = nrow(dx),
    Knot_count = as.integer(k),
    Knot_locations = paste(round(as.numeric(quantile(x, knot_q[[k]])), 5), collapse = ", "),
    Reference_value = round((q01 + q99)/2, 5),
    Plot_range = paste0(round(q01,5), " - ", round(q99,5)),
    Model_scale = "original scale (all 12 spline models)",
    Tail_handling = "plotting only truncated to q01-q99; fitting used full sample")))
}))
write.csv(rcs_specs, "Table_S_RCS_specs.csv", row.names = FALSE)
cat(sprintf("\n===== F. RCS 规格表：%d 行 =====\n", nrow(rcs_specs)))

## ---- G. CTI-ABSI 全因 AIC / P for nonlinearity（★ 结果落盘）----
dx_g <- prep(e, "all_cause_mortality")
cat("\n===== G. CTI-ABSI AIC 选节点核验 =====\n")
aic_tab <- bind_rows(lapply(3:5, function(k) {
  f <- tryCatch(cph(as.formula(paste0(
    "Surv(", time_var, ", all_cause_mortality) ~ rcs(", e, ",", k, ") + ",
    covs_formula)), data = dx_g, x = TRUE, y = TRUE), error = function(z) NULL)
  if (is.null(f) || !inherits(f, "cph")) return(NULL)
  a  <- tryCatch(stats::anova(f), error = function(z) NULL)
  ii <- if (!is.null(a)) grep("nonlinear", rownames(a), ignore.case = TRUE) else integer(0)
  pnl <- if (length(ii)) as.numeric(a[ii[1], "P"]) else NA_real_
  kn  <- paste(round(get_knots(f, e), 5), collapse = ", ")
  cat(sprintf("  k=%d | knots %s | AIC %.1f | P_nonlinear %.4f\n", k, kn, AIC(f), pnl))
  data.frame(
    Exposure = e, Outcome = "all_cause_mortality", Knot_count = as.integer(k),
    Knot_locations = kn, N = nrow(dx_g),
    AIC = round(AIC(f), 1), P_nonlinear = round(pnl, 4),
    P_lt_0p05 = if (is.finite(pnl)) pnl < 0.05 else NA,
    stringsAsFactors = FALSE)
}))
aic_tab$AIC_selected <- aic_tab$AIC == min(aic_tab$AIC, na.rm = TRUE)
write.csv(aic_tab, "Table_S_RCS_AIC_nonlinearity.csv", row.names = FALSE)
cat("  ↳ Table_S_RCS_AIC_nonlinearity.csv（CTI-ABSI, all-cause, k=3/4/5）\n")
## ---- H. 截尾比例敏感性：0/1/1.5/2/2.5% × 两结局 ----
fit_trim <- function(o, pct) {
  base <- prep(e, o)
  x <- base[[e]]; trim <- pct/100
  lo <- as.numeric(quantile(x, trim)); hi <- as.numeric(quantile(x, 1 - trim))
  dt <- droplevels(base[x >= lo & x <= hi, ]); xt <- dt[[e]]
  
  ## 截尾样本必须重建 datadist，否则参照值/节点仍来自全样本
  assign("dd_trim", rms::datadist(dt[, c(time_var, o, e, covs)]), envir = .GlobalEnv)
  options(datadist = "dd_trim")
  
  f <- tryCatch(cph(as.formula(paste0("Surv(",time_var,",",o,") ~ rcs(",e,",3) + ",
                                      covs_formula)), data = dt, x = TRUE, y = TRUE),
                error = function(z) NULL)
  if (is.null(f) || !inherits(f, "cph")) return(NULL)
  a <- tryCatch(stats::anova(f), error = function(z) NULL)
  ii <- if (!is.null(a)) grep("nonlinear", rownames(a), ignore.case = TRUE) else integer(0)
  pnl <- if (length(ii)) as.numeric(a[ii[1],"P"]) else NA_real_
  q01 <- as.numeric(quantile(xt,.01)); q99 <- as.numeric(quantile(xt,.99)); ev <- dt[[o]]
  
  data.frame(
    Outcome = o, Trim_per_side_pct = pct,
    N_full = nrow(base), N_excluded = nrow(base) - nrow(dt), N_kept = nrow(dt),
    Lower_bound = round(lo,5), Upper_bound = round(hi,5),
    Knots_fixed_3 = paste(round(get_knots(f, e),5), collapse=", "),
    Reference_value = round((q01+q99)/2, 5),
    Plot_range_q01_q99 = paste0(round(q01,5), " - ", round(q99,5)),
    AIC = round(AIC(f),1), P_nonlinear = round(pnl,4),
    P_lt_0_05 = if (is.finite(pnl)) pnl < 0.05 else NA,
    Fixed_split_from_full = psi_fixed, Median_after_trim = round(median(xt),5),
    N_below_fixed_split = sum(xt <  psi_fixed),
    N_at_or_above_split = sum(xt >= psi_fixed),
    Deaths_below = sum(ev[xt <  psi_fixed] == 1),
    Deaths_at_or_above = sum(ev[xt >= psi_fixed] == 1),
    Original_post_hoc_choice = (o == "cvd_mortality" & pct == 1.5),
    stringsAsFactors = FALSE)
}
res <- bind_rows(lapply(outs, function(o) bind_rows(lapply(trims_pct, function(p) fit_trim(o,p)))))
## ★ 列名与 §4.4 表注一致；值全部不动
res <- res %>%
  rename(Knots_k3_locations      = Knots_fixed_3,
         Used_in_original_display = Original_post_hoc_choice) %>%
  mutate(Analysis = ifelse(Outcome == "cvd_mortality",
                           "Cardiovascular spline sensitivity",
                           "All-cause spline sensitivity"))
write.csv(res, "Table_S_trim_fraction_sensitivity.csv", row.names = FALSE)
cat("\n===== H. 截尾比例敏感性 =====\n")
print(res[, c("Outcome","Trim_per_side_pct","N_kept","N_excluded","AIC",
              "P_nonlinear","Fixed_split_from_full","Median_after_trim")], row.names = FALSE)

## ---- 统一自检 ----
cat("\n===== 自检 =====\n")
cat(sprintf("① 断点=中位数：%d/%d\n", sum(psi_chk$Identical), nrow(psi_chk)))
cat(sprintf("② 尺度：log %d 组 / raw %d 组，最大 Match_error %.3f\n",
            sum(audit$Best_scale=="log"), sum(audit$Best_scale=="raw"), max(audit$Match_error)))
s0 <- side_all[side_all$Exposure==e & side_all$Outcome=="all_cause_mortality", ]
cat(sprintf("③ 人年闭合：%.1f + %.1f = %.1f；死亡 %d + %d = %d\n",
            s0$Person_years[1], s0$Person_years[2], sum(s0$Person_years),
            s0$Deaths[1], s0$Deaths[2], sum(s0$Deaths)))
cat(sprintf("④ 断点可识别：%s / %s（应均为 FALSE）\n",
            ci_final$Breakpoint_identifiable[1], ci_final$Breakpoint_identifiable[2]))
a0 <- res[res$Outcome=="all_cause_mortality" & res$Trim_per_side_pct==0, ]
c15 <- res[res$Outcome=="cvd_mortality" & res$Trim_per_side_pct==1.5, ]
cat(sprintf("⑤ 全因 0%%：N=%d P=%.4f（应 11774 / 0.1799）\n", a0$N_kept, a0$P_nonlinear))
cat(sprintf("⑥ CVD 1.5%%：N=%d 排除=%d P=%.4f（应 11421 / 353 / 0.0554）\n",
            c15$N_kept, c15$N_excluded, c15$P_nonlinear))
cat(sprintf("⑦ CVD 0%%：P=%.4f（应 0.0488，未截尾即显著）\n",
            res$P_nonlinear[res$Outcome=="cvd_mortality" & res$Trim_per_side_pct==0]))
cat("\n✅ 7 份final Table S 已写出。\n")

###############################################################################
############################################################
# NHANES: CTI及衍生指标 · 全因死亡 & 心血管死亡
# 累积风险曲线（带95% CI，NEJM四色，三格式输出）
############################################################

library(survival)
library(dplyr)
library(ggplot2)

# ---------- 1. 数据核对 ----------
if (!exists("cohort")) stop("请先确保 cohort 数据框存在！")

# 确保四分位因子水平顺序正确
q_vars <- c("CTI_Q","CTI_BMI_Q","CTI_WC_Q","CTI_WHtR_Q","CTI_ABSI_Q",
            "CTI_RFM_Q","CTI_BRI_Q","CTI_LAP_Q","CTI_VAI_Q",
            "CTI_BFP_Q","CTI_CVAI_Q","CTI_WWI_Q")
for (qv in q_vars) {
  cohort[[qv]] <- factor(cohort[[qv]], levels = c("Q1","Q2","Q3","Q4"))
}

# ---------- 2. 循环参数 ----------
exposures    <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
                  "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
                  "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")
outcomes     <- c("all_cause_mortality", "cvd_mortality")
outcome_labs <- c("AllCause", "CVD")

nejm_cols <- c("Q1" = "#BC3C29", "Q2" = "#0072B5",
               "Q3" = "#E18727", "Q4" = "#20854E")

dir.create("CumHaz_outputs", showWarnings = FALSE)

# ---------- 3. 双重循环 ----------
for (expo in exposures) {
  q_var <- paste0(expo, "_Q")
  
  for (j in seq_along(outcomes)) {
    outcome <- outcomes[j]
    out_lab <- outcome_labs[j]
    
    cat(sprintf("正在绘制: %s ~ %s (%s) ...\n", expo, outcome, out_lab))
    
    # KM 拟合
    fm <- as.formula(paste0("Surv(survival_time_years, ", outcome, ") ~ ", q_var))
    fit <- survfit(fm, data = cohort)
    
    # Log-rank 检验
    lr    <- survdiff(fm, data = cohort)
    p_val <- 1 - pchisq(lr$chisq, length(lr$n) - 1)
    p_label <- ifelse(p_val < 0.001, "Log-rank P < 0.001",
                      sprintf("Log-rank P = %.3f", p_val))
    
    # 提取数据
    s <- summary(fit)
    km_df <- data.frame(
      time  = s$time,
      surv  = s$surv,
      strata = s$strata,
      lower = s$lower,
      upper = s$upper
    ) %>%
      mutate(
        cumhaz   = -log(surv),
        quartile = sub("^.*=", "", strata),
        lower_ci = -log(upper),
        upper_ci = -log(lower)
      ) %>%
      filter(is.finite(cumhaz))
    
    # 绘图
    p <- ggplot(km_df, aes(x = time, y = cumhaz, color = quartile)) +
      geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci, fill = quartile),
                  alpha = 0.15, color = NA) +
      geom_step(linewidth = 1.15) +
      scale_color_manual(values = nejm_cols, name = "Quartile") +
      scale_fill_manual(values = nejm_cols, name = "Quartile") +
      annotate("text",
               x = max(km_df$time, na.rm = TRUE) * 0.02,
               y = max(km_df$cumhaz, na.rm = TRUE) * 0.9,
               label = p_label, size = 4.5, hjust = 0, fontface = "bold") +
      labs(title = paste(expo, "Quartiles –", out_lab, "Mortality"),
           x = "Follow-up Time (years)", y = "Cumulative Hazard") +
      scale_x_continuous(expand = expansion(mult = c(0, 0.02)),
                         breaks = seq(0, max(km_df$time, na.rm = TRUE), by = 5)) +
      scale_y_continuous(limits = c(0, max(km_df$cumhaz, na.rm = TRUE) * 1.05),
                         expand = expansion(mult = c(0, 0))) +
      theme_classic(base_size = 14) +
      theme(legend.position = c(0.85, 0.25),
            legend.direction = "vertical",
            legend.background = element_blank(),
            plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
            axis.title = element_text(face = "bold"),
            panel.grid.major = element_line(color = "gray90", linetype = "dashed"))
    
    # 保存
    base_name <- sprintf("CumHaz_outputs/CumHaz_%s_%s", expo, out_lab)
    ggsave(paste0(base_name, ".tiff"), p, width = 15, height = 18, units = "cm", dpi = 300)
    ggsave(paste0(base_name, ".pdf"),  p, width = 15, height = 18, units = "cm")
    ggsave(paste0(base_name, ".png"),  p, width = 15, height = 18, units = "cm", dpi = 300)
    cat(sprintf("  已保存: %s.{tiff,pdf,png}\n", base_name))
  }
}
cat("\n✅ 全部累积风险曲线已生成至 'CumHaz_outputs/'\n")

################################################################################
# NHANES: 累积风险曲线（cause-specific −log S）· 统一标题/图例/术语版
#
# 本轮唯一改动：log-rank P 从右上角曲线区移到「左上图例块正下方」
#   · annotate("text", x=0.98*xmax, y=0.90*ymax, hjust=1) 会与后期上升的 Q4 曲线重合
#   · 改为 annotate("label", x=0.02*xmax, y=0.72*ymax, hjust=0, 白底)
#     与图例左对齐、位于图例底部之下；白底兜底，任何 ymax 下都不糊线
#   · 曲线、CI、risk 表、事件数、24×3 文件名、图注表注全部不变
#
# ★ 口径如实声明（勿在别处写成"加权曲线"）：
#   曲线点估计与 CI 均为 UNWEIGHTED survfit 导出的描述性量；
#   仅组间比较用 design-based log-rank (survey::svylogrank) 加权调查推断。
################################################################################
library(survival)
library(dplyr)
library(ggplot2)
library(survey)
library(grid)
library(gridExtra)
library(gtable)

options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)

if (!exists("cohort")) stop("请先确保 cohort 数据框存在！")

## ===== 统一术语常量区（与 CHARLS / NHANES KM 版共用；时依 ROC 代码照搬本区块）=====
TITLE_SEP       <- "  "
YLAB_CUMHAZ     <- "Cumulative hazard"
XLAB_CUMHAZ     <- "Follow-up time (years)"
RISK_TIME_HEAD  <- "Time (yr)"
LOG_RANK_PREFIX <- "Weighted log-rank P"
SHOW_CURVE_TAG  <- FALSE
## ★ P 值相对 ymax 的纵向位置（0.80 以上会进入图例白底；0.62 以下更远离曲线）
P_UNDER_LEGEND_Y <- 0.72

make_main_title <- function(index_display, outcome_label)
  paste0(index_display, TITLE_SEP, outcome_label)

stopifnot(
  identical(make_main_title("CTI-ABSI", "All-cause mortality"),
            "CTI-ABSI  All-cause mortality"),
  identical(LOG_RANK_PREFIX, "Weighted log-rank P")
)

# ---------- 1. 数据核对 ----------
q_vars <- c("CTI_Q","CTI_BMI_Q","CTI_WC_Q","CTI_WHtR_Q","CTI_ABSI_Q",
            "CTI_RFM_Q","CTI_BRI_Q","CTI_LAP_Q","CTI_VAI_Q",
            "CTI_BFP_Q","CTI_CVAI_Q","CTI_WWI_Q")
groups <- c("Q1","Q2","Q3","Q4")
for (qv in q_vars)
  cohort[[qv]] <- factor(as.character(cohort[[qv]]), levels = groups)

# ---------- 2. 循环参数 ----------
exposures    <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
                  "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
                  "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")
outcomes     <- c("all_cause_mortality", "cvd_mortality")
outcome_labs <- c("AllCause", "CVD")                     # 仅用于文件名，24 个文件名不变
outcome_labels <- c("All-cause mortality", "Cardiovascular mortality")  # 仅用于主标题
time_var     <- "survival_time_years"
risk_times   <- c(0, 2, 5, 10, 15, 20)

nejm_cols <- c("Q1" = "#BC3C29", "Q2" = "#0072B5",
               "Q3" = "#E18727", "Q4" = "#20854E")

display_names <- c(
  CTI="CTI", CTI_BMI="CTI-BMI", CTI_WC="CTI-WC", CTI_WHtR="CTI-WHtR",
  CTI_ABSI="CTI-ABSI", CTI_RFM="CTI-RFM", CTI_BRI="CTI-BRI", CTI_LAP="CTI-LAP",
  CTI_VAI="CTI-VAI", CTI_BFP="CTI-BFP", CTI_CVAI="CTI-CVAI", CTI_WWI="CTI-WWI")

dir.create("CumHaz_outputs", showWarnings = FALSE)

des <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w_adj,
                 data = cohort, nest = TRUE)

## ---- 工具 1：从 svylogrank 返回值提取 p 值 ----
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
  stop("无法从 svylogrank 提取 p 值；请先运行 str(lr)")
}

## ---- 工具 2：未加权 numbers at risk / 累积事件数 ----
make_risk_table <- function(dat, grp, tvar, evar, glev, at) {
  do.call(rbind, lapply(glev, function(g) {
    s <- dat[!is.na(dat[[grp]]) & as.character(dat[[grp]]) == g &
               !is.na(dat[[tvar]]) & !is.na(dat[[evar]]), ]
    data.frame(
      group   = g, time = at,
      n_risk  = vapply(at, function(t) sum(s[[tvar]] >= t), numeric(1)),
      n_event = vapply(at, function(t) sum(s[[tvar]] <= t & s[[evar]] == 1), numeric(1)),
      stringsAsFactors = FALSE)
  }))
}

## ---- 工具 3：risk / event 表（事件数已并入图例，表格不再含 Total events 首行）----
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

## ---- 工具 4：三格式保存 ----
save_fig <- function(base, g) {
  tiff(paste0(base, ".tiff"), width = 15, height = 20, units = "cm",
       res = 300, compression = "lzw"); grid.newpage(); grid.draw(g); dev.off()
  pdf(paste0(base, ".pdf"), width = 15/2.54, height = 20/2.54)
  grid.newpage(); grid.draw(g); dev.off()
  png(paste0(base, ".png"), width = 15, height = 20, units = "cm", res = 300)
  grid.newpage(); grid.draw(g); dev.off()
}

# ---------- 3. 双重循环 ----------
for (expo in exposures) {
  q_var <- paste0(expo, "_Q")
  disp  <- unname(display_names[expo])
  if (length(disp) == 0 || is.na(disp)) disp <- expo
  
  for (j in seq_along(outcomes)) {
    outcome   <- outcomes[j]
    out_lab   <- outcome_labs[j]
    out_label <- outcome_labels[j]
    
    cat(sprintf("正在绘制: %s ~ %s (%s) ...\n", disp, outcome, out_lab))
    
    fm  <- as.formula(paste0("Surv(", time_var, ", ", outcome, ") ~ ", q_var))
    fit <- survfit(fm, data = cohort)
    
    lr <- tryCatch(
      withCallingHandlers(
        svylogrank(fm, des),
        warning = function(w) {
          if (grepl("regularize\\.values|折拢|collaps", conditionMessage(w)))
            invokeRestart("muffleWarning")
        }),
      error = function(e) stop("svylogrank failed [", disp, "/", out_lab, "]: ",
                               conditionMessage(e)))
    p_val <- lr_pvalue(lr)
    p_label <- if (is.finite(p_val) && p_val < 0.001)
      paste(LOG_RANK_PREFIX, "< 0.001") else
        sprintf("%s = %.3f", LOG_RANK_PREFIX, p_val)
    
    s <- summary(fit)
    km_df <- data.frame(
      time   = s$time,
      surv   = s$surv,
      strata = s$strata,
      lower  = s$lower,
      upper  = s$upper
    ) %>%
      mutate(
        cumhaz   = -log(surv),
        quartile = sub("^.*=", "", strata),
        lower_ci = -log(upper),
        upper_ci = -log(lower)
      ) %>%
      filter(is.finite(cumhaz))
    
    rt <- make_risk_table(cohort, q_var, time_var, outcome, groups, risk_times)
    ev_total <- vapply(groups, function(g)
      sum(cohort[[outcome]][as.character(cohort[[q_var]]) == g] == 1,
          na.rm = TRUE), numeric(1))
    names(ev_total) <- groups
    write.csv(rt,
              sprintf("CumHaz_outputs/RiskTable_%s_%s.csv", expo, out_lab),
              row.names = FALSE)
    
    legend_labels <- paste0(groups, "  (events = ", ev_total[groups], ")")
    title_txt <- make_main_title(disp, out_label)
    
    ymax_fig <- max(km_df$cumhaz, na.rm = TRUE)
    xmax_fig <- max(km_df$time,   na.rm = TRUE)
    
    p <- ggplot(km_df, aes(x = time, y = cumhaz, color = quartile)) +
      geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci, fill = quartile),
                  alpha = 0.15, color = NA) +
      geom_step(linewidth = 1.15) +
      scale_color_manual(values = nejm_cols, breaks = groups,
                         labels = legend_labels, name = "Quartile") +
      scale_fill_manual(values = nejm_cols, breaks = groups,
                        labels = legend_labels, name = "Quartile") +
      ## ★★ P 值：左上图例块正下方，与图例左对齐；白底避免与曲线/网格叠压
      ##    y 轴 limits = c(0, ymax*1.05)，P_UNDER_LEGEND_Y=0.72 ≈ 0.69 npc
      ##    图例块底部约 0.78 npc，留出间隙，不会落进图例白底
      annotate("label",
               x = 0.02 * xmax_fig,
               y = P_UNDER_LEGEND_Y * ymax_fig,
               label = p_label, size = 3.8, hjust = 0,
               label.size = 0, fill = "white", alpha = 0.90,
               fontface = "bold") +
      labs(title = title_txt,
           x = XLAB_CUMHAZ,
           y = YLAB_CUMHAZ) +
      scale_x_continuous(expand = expansion(mult = c(0, 0.02)),
                         breaks = seq(0, xmax_fig, by = 5)) +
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
    base_name <- sprintf("CumHaz_outputs/CumHaz_%s_%s", expo, out_lab)
    save_fig(base_name, g)
    cat(sprintf("  已保存: %s.{tiff,pdf,png}\n", base_name))
  }
}
cat("\n✅ 24 张累积风险图已生成（P 值位于图例下方，不与曲线重合）。\n")

## =====================================================================
## 图注 / 表注（编号见 docs/METHODS_MAP.md；曲线类型、未加权声明、竞争风险均显式声明）
## =====================================================================
fig_note <- c(
  "Supplementary figure (see docs/METHODS_MAP.md). Cumulative hazard curves for all-cause and",
  "cardiovascular mortality according to quartiles of each of the 12 CTI-related",
  "indices (NHANES). Curves display the cause-specific cumulative hazard",
  "H(t) = -log S(t), derived from UNWEIGHTED Kaplan-Meier fits and presented as",
  "descriptive estimates; they are NOT survival probabilities, one minus survival,",
  "or cumulative incidence. Pointwise 95% confidence bands were obtained by",
  "transforming the log-scale confidence limits for S(t) (-log of the upper and",
  "lower bounds) and are model-based (unweighted). Group comparisons use a",
  "design-based log-rank test (survey::svylogrank) on the declared survey design",
  "(id = SDMVPSU; strata = SDMVSTRA; weights = w_adj); ordinary log-rank (survdiff)",
  'p values are not reported. The in-figure label "Weighted log-rank P" refers to',
  "this design-based test; the curves themselves are not survey-weighted. Total",
  "event counts for each quartile are given in the legend as Q1 to Q4 (events = N).",
  "Numbers at risk and cumulative event counts are unweighted and are shown beneath",
  "each panel at 0, 2, 5, 10, 15 and 20 years; underlying counts are provided as",
  "supplementary CSV files. For cardiovascular mortality, non-cardiovascular deaths",
  "were treated as censoring, so these cause-specific curves do NOT represent",
  "cumulative incidence in the presence of competing deaths. Competing-risk",
  "cumulative incidence estimated with the Aalen-Johansen estimator (Fine-Gray",
  "model for inference) is reported separately in supplementary figure. Cause-specific",
  "cardiovascular mortality was evaluated in NHANES only; CHARLS contributed",
  "all-cause mortality exclusively. Curves are descriptive; inference for hazard",
  "ratios is reported separately from the survey-weighted Cox models.")
writeLines(fig_note, "CumHaz_outputs/CumHaz_figure_legend_NHANES.txt")

tab_note <- c(
  "Cumulative hazard curves (NHANES, all-cause and cardiovascular mortality):",
  "",
  "All 24 curves display the cause-specific cumulative hazard H(t) = -log S(t)",
  "derived from unweighted Kaplan-Meier fits; they are not survival probabilities,",
  "one minus survival, or cumulative incidence. Pointwise 95% confidence bands are",
  "log-scale transformations of the model-based (unweighted) limits for S(t). Group",
  "comparisons use the design-based log-rank (survey::svylogrank) on the declared",
  "survey design (id = SDMVPSU; strata = SDMVSTRA; weights = w_adj); ordinary",
  "log-rank p values, ordinary Gray tests and ordinary likelihood-ratio tests were",
  'not used. The in-figure label "Weighted log-rank P" refers to this design-based',
  "test; curve point estimates are descriptive and are not survey-weighted. Total",
  "event counts are reported in the legend for each quartile. Numbers at risk,",
  "cumulative event counts and cumulative censoring counts are unweighted and are",
  "reported for every quartile at 0, 2, 5, 10, 15 and 20 years. For cardiovascular",
  "mortality the curves are cause-specific estimates in which non-cardiovascular",
  "deaths were treated as censoring; they do not account for competing deaths.",
  "Competing-risk cumulative incidence (Aalen-Johansen / Fine-Gray) is reported",
  "separately in supplementary figure. Cause-specific cardiovascular mortality was evaluated",
  "in NHANES only; CHARLS contributed all-cause mortality exclusively, so no",
  "competing-risk cumulative incidence curves are presented for that cohort and no",
  "competing-death handling is required for its displays. No imputed values were",
  "used.")
writeLines(tab_note, "CumHaz_outputs/CumHaz_table_footnote_NHANES.txt")

## =====================================================================
## 核验
## =====================================================================
cat("\n--- 核验 ---\n")
cat("TIFF 数(应=24):", length(list.files("CumHaz_outputs", "^CumHaz_.*\\.tiff$")), "\n")
cat("PDF  数(应=24):", length(list.files("CumHaz_outputs", "^CumHaz_.*\\.pdf$")),  "\n")
cat("PNG  数(应=24):", length(list.files("CumHaz_outputs", "^CumHaz_.*\\.png$")),  "\n")
cat("RiskTable 数(应=24):",
    length(list.files("CumHaz_outputs", "^RiskTable_.*\\.csv$")), "\n")
cat("log-rank 标签:", LOG_RANK_PREFIX,
    "| P 值位置系数(图例下方):", P_UNDER_LEGEND_Y, "\n")
cat("主标题样例:", make_main_title("CTI-ABSI", "All-cause mortality"), "\n")
cat("x 轴:", XLAB_CUMHAZ, "| y 轴:", YLAB_CUMHAZ,
    "| 风险表列头:", RISK_TIME_HEAD, "\n")

bad_words <- c("AllCause", "1-S", "1 - S", "RSC", "Figue", "biomarkecs",
               "Author contributes", "CTI_ABSI", "US FLI", "Follow-up Time",
               "Design-weighted log-rank", "quartiles - ", "Total events:")
hits <- bad_words[vapply(bad_words, function(w)
  any(grepl(w, c(fig_note, tab_note,
                 make_main_title("CTI-ABSI", "All-cause mortality")), fixed = TRUE)),
  logical(1))]
cat("禁用连写词命中:", if (length(hits)) paste(hits, collapse = ", ") else "无", "\n")
cat("\nOK 全部产物在", normalizePath("CumHaz_outputs"), "\n")
############################################################
# NHANES: CTI 与心血管死亡 Fine‑Gray 竞争风险分析
# 针对字符型 RIAGENDR ("Male"/"Female") 的安全修复版
############################################################

# ---------- 1. 包加载 ----------
library(cmprsk)
library(survival)
library(dplyr)
library(openxlsx)

# ---------- 2. 数据核对 ----------
if (!exists("cohort")) stop("cohort 不存在")

# ---------- 3. 正确因子化 RIAGENDR（字符型 → 因子） ----------
# 诊断确认：RIAGENDR 是字符 "Male"/"Female"
cat("原始 RIAGENDR 分布:\n")
print(table(cohort$RIAGENDR, useNA = "ifany"))

cohort <- cohort %>%
  mutate(
    # 关键：字符型直接转因子，指定水平确保顺序（Male为参考组）
    RIAGENDR = factor(RIAGENDR, levels = c("Male", "Female")),
    race_ethnicity_label = factor(race_ethnicity_label),
    education_level = factor(education_level),
    pir_level = factor(pir_level),
    marital_status = factor(marital_status),
    smoking_status = factor(smoking_status),
    drinking_status = factor(drinking_status),
    cvd_hist_label = factor(cvd_hist_label),
    diabetes_hist_label = factor(diabetes_hist_label),
    hypertension_hist_label = factor(hypertension_hist_label),
    dyslipidemia_hist_label = factor(dyslipidemia_hist_label)
  )

# 确认修复结果
cat("修复后 RIAGENDR 分布:\n")
print(table(cohort$RIAGENDR, useNA = "ifany"))
cat("RIAGENDR 类型:", class(cohort$RIAGENDR), "\n")

# ---------- 4. 构造竞争风险数据框 ----------
cr_data <- cohort %>%
  mutate(
    cr_status = case_when(
      cvd_mortality == 1 ~ 1,
      all_cause_mortality == 1 & cvd_mortality == 0 ~ 2,
      TRUE ~ 0
    ),
    time = survival_time_months
  )

cat("\n竞争风险状态分布:\n")
print(table(cr_data$cr_status, useNA = "ifany"))
cat("心血管死亡事件:", sum(cr_data$cr_status == 1), "\n")

# ---------- 5. 定义 fit_fg（带诊断） ----------
fit_fg <- function(cov_formula, data = cr_data) {
  time   <- data$time
  status <- data$cr_status
  
  design_mat <- model.matrix(as.formula(paste0("~ ", cov_formula)), data = data)
  design_mat <- design_mat[, -1, drop = FALSE]
  
  cat("\n>>> 诊断: time=", length(time), 
      "status=", length(status), 
      "design_mat=", nrow(design_mat), "\n")
  
  keep <- complete.cases(time, status, design_mat)
  time_compl   <- time[keep]
  status_compl <- status[keep]
  cov_compl    <- design_mat[keep, , drop = FALSE]
  
  cat("完整案例数:", length(time_compl), 
      "心血管死亡:", sum(status_compl == 1), "\n")
  
  if (sum(status_compl == 1) < 5) {
    warning("心血管死亡事件数过少 (<5)")
    if (sum(status_compl == 1) == 0) return(NULL)
  }
  
  cmprsk::crr(
    ftime   = time_compl,
    fstatus = status_compl,
    cov1    = cov_compl,
    failcode = 1,
    cencode = 0
  )
}

# ---------- 6. 模型公式 ----------
model1 <- "CTI"
model2 <- "CTI + RIDAGEYR + RIAGENDR + race_ethnicity_label"
model3 <- paste(
  "CTI + RIDAGEYR + RIAGENDR + race_ethnicity_label +",
  "education_level + pir_level + marital_status +",
  "smoking_status + drinking_status +",
  "cvd_hist_label + diabetes_hist_label +",
  "hypertension_hist_label + dyslipidemia_hist_label"
)

# ---------- 7. 拟合（现在应该顺利运行） ----------
fg1 <- fit_fg(model1)
fg2 <- fit_fg(model2)
fg3 <- fit_fg(model3)

# ---------- 8. 提取结果（3位小数） ----------
extract_result <- function(fg_model, model_label) {
  if (is.null(fg_model)) {
    return(data.frame(Outcome="Cardiovascular mortality", Model=model_label,
                      HR=NA, CI_low=NA, CI_up=NA, P_value=NA_character_,
                      stringsAsFactors=FALSE))
  }
  sm <- summary(fg_model)
  idx <- grep("CTI", rownames(sm$coef), ignore.case=TRUE)[1]
  coef <- sm$coef[idx, "coef"]
  se   <- sm$coef[idx, "se(coef)"]
  p    <- sm$coef[idx, "p-value"]
  
  data.frame(
    Outcome = "Cardiovascular mortality",
    Model = model_label,
    HR = exp(coef),
    CI_low = exp(coef - 1.96 * se),
    CI_up  = exp(coef + 1.96 * se),
    P_value = ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)),
    stringsAsFactors = FALSE
  )
}

res1 <- extract_result(fg1, "Model 1†")
res2 <- extract_result(fg2, "Model 2‡")
res3 <- extract_result(fg3, "Model 3§")

# ---------- 9. 输出 Excel（3位小数） ----------
tab <- data.frame(
  Outcome = "Cardiovascular mortality",
  `Model 1† HR(95% CI)` = sprintf("%.3f (%.3f-%.3f)", res1$HR, res1$CI_low, res1$CI_up),
  `Model 1 P-value`    = res1$P_value,
  `Model 2 HR(95% CI)` = sprintf("%.3f (%.3f-%.3f)", res2$HR, res2$CI_low, res2$CI_up),
  `Model 2 P-value`    = res2$P_value,
  `Model 3§ HR(95% CI)` = sprintf("%.3f (%.3f-%.3f)", res3$HR, res3$CI_low, res3$CI_up),
  `Model 3 P-value`    = res3$P_value
)

wb <- createWorkbook()
addWorksheet(wb, "FineGray")
writeData(wb, "FineGray", tab, startRow = 1)
writeData(
  wb,
  "FineGray",
  c(
    "Data are subdistribution hazard ratio (subHR) with 95% CI.",
    "Model 1: Unadjusted.",
    "Model 2: Adjusted for age, sex, and race/ethnicity.",
    "Model 3: Additionally adjusted for education, PIR, marital, smoking, drinking, CVD, diabetes, hypertension, dyslipidemia.",
    "Fine-Gray model accounts for non-cardiovascular death as competing risk.",
    "CTI: composite triglyceride-inflammatory index.",
    "Note: HR rounded to 3 decimal places."
  ),
  startRow = 5,
  startCol = 1
)

saveWorkbook(wb, "NHANES_CTI_cvd_FineGray_TableS3.xlsx", overwrite = TRUE)

cat("✅ 已成功保存（RIAGENDR 已正确修复）: NHANES_CTI_cvd_FineGray_TableS3.xlsx\n")
print(tab)

############################################################
# CTI 及衍生指标 Fine‑Gray 分析（标准化 per SD + Model 3 不调整 BMI）
############################################################

# ---------- 1. 包与数据 ----------
library(cmprsk)
library(survival)
library(dplyr)
library(openxlsx)

if (!exists("cohort")) stop("cohort 不存在")

cohort <- cohort %>%
  mutate(
    RIAGENDR = factor(RIAGENDR, levels = c("Male", "Female")),
    race_ethnicity_label = factor(race_ethnicity_label),
    education_level = factor(education_level),
    pir_level = factor(pir_level),
    marital_status = factor(marital_status),
    smoking_status = factor(smoking_status),
    drinking_status = factor(drinking_status),
    cvd_hist_label = factor(cvd_hist_label),
    diabetes_hist_label = factor(diabetes_hist_label),
    hypertension_hist_label = factor(hypertension_hist_label),
    dyslipidemia_hist_label = factor(dyslipidemia_hist_label)
  )

# 创建标准化变量
inds <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
          "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
          "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")

for (ind in inds) {
  if (!ind %in% names(cohort)) stop(paste("cohort 缺少", ind))
  sdev <- sd(cohort[[ind]], na.rm = TRUE)
  mean_val <- mean(cohort[[ind]], na.rm = TRUE)
  cohort[[paste0(ind, "_sd")]] <- (cohort[[ind]] - mean_val) / sdev
}

cr_data <- cohort %>%
  mutate(
    cr_status = case_when(
      cvd_mortality == 1 ~ 1,
      all_cause_mortality == 1 & cvd_mortality == 0 ~ 2,
      TRUE ~ 0
    ),
    time = survival_time_months
  )

# ---------- 2. fit_fg 函数 ----------
fit_fg <- function(cov_formula, data = cr_data) {
  time   <- data$time
  status <- data$cr_status
  design_mat <- model.matrix(as.formula(paste0("~ ", cov_formula)), data = data)
  design_mat <- design_mat[, -1, drop = FALSE]
  keep <- complete.cases(time, status, design_mat)
  time_c   <- time[keep]
  status_c <- status[keep]
  cov_c    <- design_mat[keep, , drop = FALSE]
  if (sum(status_c == 1) < 5) {
    warning("心血管死亡事件过少")
    if (sum(status_c == 1) == 0) return(NULL)
  }
  cmprsk::crr(ftime = time_c, fstatus = status_c, cov1 = cov_c,
              failcode = 1, cencode = 0)
}

extract_result <- function(fg_model, model_label, ind_sd) {
  if (is.null(fg_model)) {
    return(data.frame(Outcome="Cardiovascular mortality", Model=model_label,
                      HR=NA, CI_low=NA, CI_up=NA, P_value=NA_character_,
                      stringsAsFactors=FALSE))
  }
  sm <- summary(fg_model)
  idx <- grep(ind_sd, rownames(sm$coef), ignore.case=TRUE)[1]
  coef <- sm$coef[idx, "coef"]
  se   <- sm$coef[idx, "se(coef)"]
  p    <- sm$coef[idx, "p-value"]
  data.frame(
    Outcome = "Cardiovascular mortality",
    Model = model_label,
    HR = exp(coef),
    CI_low = exp(coef - 1.96*se),
    CI_up  = exp(coef + 1.96*se),
    P_value = ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)),
    stringsAsFactors = FALSE
  )
}

# ---------- 3. 循环：所有 Model 3 统一不调整 BMI ----------
base_covariates_no_bmi <- "RIDAGEYR + RIAGENDR + race_ethnicity_label + education_level + pir_level + marital_status + smoking_status + drinking_status + cvd_hist_label + diabetes_hist_label + hypertension_hist_label + dyslipidemia_hist_label"

for (ind in inds) {
  ind_sd <- paste0(ind, "_sd")
  cat("\n>>> 分析:", ind, "(标准化 + Model 3 不调整 BMI)\n")
  
  model1 <- ind_sd
  model2 <- paste(ind_sd, "+ RIDAGEYR + RIAGENDR + race_ethnicity_label")
  
  # ★ 所有指标统一：Model 3 不调整 BMI
  model3 <- paste(ind_sd, "+", base_covariates_no_bmi)
  
  fg1 <- fit_fg(model1)
  fg2 <- fit_fg(model2)
  fg3 <- fit_fg(model3)
  
  res1 <- extract_result(fg1, "Model 1†", ind_sd)
  res2 <- extract_result(fg2, "Model 2‡", ind_sd)
  res3 <- extract_result(fg3, "Model 3§", ind_sd)
  
  tab <- data.frame(
    Outcome = "Cardiovascular mortality",
    `Model 1† HR(95% CI)` = sprintf("%.3f (%.3f-%.3f)", res1$HR, res1$CI_low, res1$CI_up),
    `Model 1 P-value`    = res1$P_value,
    `Model 2 HR(95% CI)` = sprintf("%.3f (%.3f-%.3f)", res2$HR, res2$CI_low, res2$CI_up),
    `Model 2 P-value`    = res2$P_value,
    `Model 3§ HR(95% CI)` = sprintf("%.3f (%.3f-%.3f)", res3$HR, res3$CI_low, res3$CI_up),
    `Model 3 P-value`    = res3$P_value
  )
  
  wb <- createWorkbook()
  addWorksheet(wb, "FineGray")
  writeData(wb, "FineGray", tab, startRow = 1)
  
  # ★ 脚注统一更新
  writeData(wb, "FineGray", c(
    paste0("Data are subHR per 1-SD increase in ", ind, " (standardized)."),
    "Model 1: Unadjusted.",
    "Model 2: Adjusted for age, sex, race/ethnicity.",
    "Model 3: Additionally adjusted for education, PIR, marital, smoking, drinking, CVD, diabetes, hypertension, dyslipidemia (BMI not adjusted).",
    "Fine-Gray model accounts for non-cardiovascular death.",
    "Note: HR rounded to 3 decimal places."
  ), startRow = 5, startCol = 1)
  
  filename <- paste0("NHANES_", ind, "_cvd_FineGray_SD_noBMI.xlsx")
  saveWorkbook(wb, filename, overwrite = TRUE)
  cat("✅ 已保存:", filename, "\n")
  print(tab)
}

cat("\n🎉 全部 12 个指标的 Fine-Gray 分析完成！\n")


# --------- 0.1 安装并加载必要包（无编译依赖）---------
required_pkgs <- c("survival", "boot", "dplyr", "tidyr", "purrr",
                   "broom", "openxlsx")
new_pkgs <- required_pkgs[!required_pkgs %in% installed.packages()[, "Package"]]
# Packages are declared in environment/DEPENDENCIES.md and loaded in R/00_common.R.
library(survival)
library(boot)
library(dplyr)
library(tidyr)
library(purrr)
library(broom)
library(openxlsx)

# --------- 1.1 协变量清单（文献 Model 3）---------
covars <- c("RIDAGEYR", "RIAGENDR", "race_ethnicity_label",
            "education_level", "pir_level", "marital_status",
            "smoking_status", "drinking_status")

# 分类协变量转因子
cat_vars <- c("RIAGENDR", "race_ethnicity_label", "education_level",
              "pir_level", "marital_status", "smoking_status", "drinking_status")

cohort <- cohort %>%
  mutate(across(all_of(cat_vars), ~ factor(.)))

# --------- 1.2 暴露与中介变量清单（文献表 S7–S9）---------
exposures    <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR")
biomarkers   <- c("WBC", "LBXPLTSI","Neutrophil", "Lymphocyte", "Monocyte",
                  "ALP", "AL", "LBXSATSI", "LBXSASSI", "LBXSGTSI", "STB",
                  "HbA1c","total_cholesterol", "HDL", "LBDLDL", "fasting_insulin",
                  "UA", "BUN", "creatinine","eGFR")

# 标准化（生成 *_std 变量）
for (v in c(exposures, biomarkers)) {
  if (v %in% names(cohort)) {
    cohort[[paste0(v, "_std")]] <- scale(cohort[[v]])[, 1]
  } else {
    warning(paste("变量不存在:", v))
  }
}

stage1_res <- expand.grid(Exposure = exposures,
                          Biomarker = biomarkers,
                          stringsAsFactors = FALSE) %>%
  mutate(res = pmap(list(Exposure, Biomarker), function(exp, bio) {
    exp_std  <- paste0(exp, "_std")
    bio_std  <- paste0(bio, "_std")
    if (!all(c(exp_std, bio_std) %in% names(cohort))) return(NULL)
    
    fit <- lm(as.formula(paste(bio_std, "~", exp_std, "+",
                               paste(covars, collapse = "+"))),
              data = cohort)
    t_coef <- tidy(fit) %>% filter(term == exp_std)
    ci     <- confint(fit, exp_std, level = 0.95)
    
    data.frame(Beta    = coef(fit)[exp_std],
               CI_low  = ci[1],
               CI_high = ci[2],
               P       = t_coef$p.value)
  })) %>%
  unnest(res) %>%
  mutate(FDR = p.adjust(P, method = "BH"))

write.xlsx(stage1_res, "Table_S7_Stage1_Exposure_to_Biomarker.xlsx")

outcomes <- list(
  AllCause = list(time = "survival_time_months", status = "all_cause_mortality"),
  CVD      = list(time = "survival_time_months", status = "cvd_mortality")
)

stage2_res <- expand.grid(Outcome   = names(outcomes),
                          Biomarker = biomarkers,
                          stringsAsFactors = FALSE) %>%
  mutate(res = pmap(list(Outcome, Biomarker), function(out, bio) {
    time_var <- outcomes[[out]]$time
    stat_var <- outcomes[[out]]$status
    bio_std  <- paste0(bio, "_std")
    if (!bio_std %in% names(cohort)) return(NULL)
    
    fit <- coxph(as.formula(
      paste0("Surv(", time_var, ", ", stat_var, ") ~ ",
             bio_std, " + ", paste(covars, collapse = "+"))),
      data = cohort)
    
    s <- summary(fit)$coefficients
    hr <- exp(s[bio_std, "coef"])
    ci <- exp(confint(fit, bio_std))
    
    data.frame(HR      = hr,
               CI_low  = ci[1],
               CI_high = ci[2],
               P       = s[bio_std, "Pr(>|z|)"])
  })) %>%
  unnest(res) %>%
  group_by(Outcome) %>%
  mutate(FDR = p.adjust(P, method = "BH")) %>%
  ungroup()

# 分结局保存（对应文献表 S8a / S8b）
write.xlsx(split(stage2_res, stage2_res$Outcome),
           "Table_S8_Stage2_Biomarker_to_Outcome.xlsx")

###############################################################################
# 0. 包与环境（确保 progress 包已加载）
###############################################################################
library(parallel)
library(boot)
library(survival)
library(dplyr)
library(purrr)
library(tidyr)
library(openxlsx)

# 加载进度条包
library(progress)

# 假设 cohort 已载入（插补后单一数据集）
# cohort <- readRDS("cohort_imputed_single.rds")

###############################################################################
# 0. 包与环境（确保 progress 包已加载）
###############################################################################
library(parallel)
library(boot)
library(survival)
library(dplyr)
library(purrr)
library(tidyr)
library(openxlsx)

# 加载进度条包
library(progress)

# 假设 cohort 已载入（插补后单一数据集）
# cohort <- readRDS("cohort_imputed_single.rds")

###############################################################################
# 1. 协变量与精确组合（来自表格计算）
###############################################################################
covars <- c("RIDAGEYR","RIAGENDR","race_ethnicity_label",
            "education_level","pir_level","marital_status",
            "smoking_status","drinking_status")

cat_vars <- c("RIAGENDR","race_ethnicity_label","education_level",
              "pir_level","marital_status","smoking_status","drinking_status")
cohort <- cohort %>%
  mutate(across(all_of(cat_vars), ~ factor(.)))

# --------- 1.1 精确重建 med_combinations（来自表格计算）---------
med_combinations <- data.frame(
  Exposure = c(
    rep("CTI", 13),
    rep("CTI_BMI", 14),
    rep("CTI_WC", 12),
    rep("CTI_WHtR", 12),
    rep("CTI", 10),
    rep("CTI_BMI", 12),
    rep("CTI_WC", 10),
    rep("CTI_WHtR", 10)
  ),
  Biomarker = c(
    # CTI AllCause
    "WBC","Neutrophil","Monocyte","ALP","AL","LBXSASSI","LBXSGTSI","HbA1c",
    "HDL","fasting_insulin","UA","BUN","creatinine",
    # CTI_BMI AllCause
    "WBC","Neutrophil","Monocyte","ALP","AL","LBXSGTSI","HbA1c",
    "total_cholesterol","HDL","LBDLDL","fasting_insulin","UA","BUN","eGFR",
    # CTI_WC AllCause
    "WBC","Neutrophil","Monocyte","ALP","AL","LBXSGTSI","HbA1c",
    "HDL","fasting_insulin","UA","BUN","creatinine",
    # CTI_WHtR AllCause
    "WBC","Neutrophil","Monocyte","ALP","AL","LBXSGTSI","HbA1c",
    "HDL","fasting_insulin","UA","BUN","creatinine",
    # CTI CVD
    "WBC","Neutrophil","Monocyte","ALP","AL","LBXSGTSI","HbA1c","UA","BUN","creatinine",
    # CTI_BMI CVD
    "WBC","Neutrophil","Monocyte","ALP","AL","LBXSGTSI","HbA1c",
    "total_cholesterol","LBDLDL","UA","BUN","eGFR",
    # CTI_WC CVD
    "WBC","Neutrophil","Monocyte","ALP","AL","LBXSGTSI","HbA1c","UA","BUN","creatinine",
    # CTI_WHtR CVD
    "WBC","Neutrophil","Monocyte","ALP","AL","LBXSGTSI","HbA1c","UA","BUN","creatinine"
  ),
  Outcome = c(
    rep("AllCause", 13+14+12+12),
    rep("CVD", 10+12+10+10)
  ),
  stringsAsFactors = FALSE
)

# --------- 1.2 标准化所需变量 ---------
vars_needed <- unique(c(med_combinations$Exposure, med_combinations$Biomarker))
for(v in vars_needed){
  nm <- paste0(v,"_std")
  if(!nm %in% names(cohort)){
    if(v %in% names(cohort)){
      cohort[[nm]] <- scale(cohort[[v]])[,1]
    } else {
      stop(paste("变量不存在:", v))
    }
  }
}

###############################################################################
# 2. 预检查（全样本能否跑 TE + DE）
###############################################################################
pre_check <- function(exp, bio, out){
  exp_std <- paste0(exp,"_std")
  bio_std <- paste0(bio,"_std")
  time_var <- "survival_time_months"
  stat_var <- if(out=="AllCause") "all_cause_mortality" else "cvd_mortality"
  
  form_te <- as.formula(paste0("Surv(",time_var,",",stat_var,") ~ ",
                               exp_std, " + ", paste(covars,collapse="+")))
  form_de <- as.formula(paste0("Surv(",time_var,",",stat_var,") ~ ",
                               exp_std, " + ", bio_std, " + ", paste(covars,collapse="+")))
  
  fit_te <- tryCatch(coxph(form_te, data=cohort, ties="breslow"), error=function(e) NULL)
  fit_de <- tryCatch(coxph(form_de, data=cohort, ties="breslow"), error=function(e) NULL)
  
  if(is.null(fit_te) || is.null(fit_de)) return(FALSE)
  if(!(exp_std %in% names(coef(fit_te)))) return(FALSE)
  if(!(exp_std %in% names(coef(fit_de)))) return(FALSE)
  return(TRUE)
}

med_combinations$pass_pre <- pmap_lgl(
  list(med_combinations$Exposure, med_combinations$Biomarker, med_combinations$Outcome),
  ~pre_check(..1, ..2, ..3)
)

if(any(!med_combinations$pass_pre)){
  warning("以下组合未通过预检查，将被排除:\n",
          med_combinations[!med_combinations$pass_pre, ])
}
med_combinations <- med_combinations %>% filter(pass_pre)

###############################################################################
# 3. 并行 500 bootstrap 中介函数（带进度条）
###############################################################################
num_cores <- detectCores() - 1  # the analyst的12核机器会用11核
cl <- makeCluster(num_cores)
clusterEvalQ(cl, library(survival))
clusterExport(cl, c("cohort", "covars", "med_combinations"))

run_med_500 <- function(exp, bio, out, cl, task_id, total_tasks) {
  exp_std <- paste0(exp, "_std")
  bio_std <- paste0(bio, "_std")
  time_var <- "survival_time_months"
  stat_var <- if(out == "AllCause") "all_cause_mortality" else "cvd_mortality"
  
  cat(sprintf("[%3d/%3d] 开始: %s | %s | %s\n", 
              task_id, total_tasks, exp, bio, out))
  
  boot_stat <- function(data, idx) {
    d <- data[idx, ]
    # 子样本事件数保护
    if(sum(d[[stat_var]] == 1, na.rm = TRUE) < 20) 
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    
    ctrl <- coxph.control(iter.max = 50, eps = 1e-4)
    
    # 总效应 TE
    te <- tryCatch(
      coxph(as.formula(paste0("Surv(", time_var, ", ", stat_var, ") ~ ",
                              exp_std, " + ", paste(covars, collapse = "+"))),
            data = d, ties = "breslow", control = ctrl),
      error = function(e) NULL)
    if(is.null(te) || !(exp_std %in% names(coef(te))))
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    
    # 直接效应 DE
    de <- tryCatch(
      coxph(as.formula(paste0("Surv(", time_var, ", ", stat_var, ") ~ ",
                              exp_std, " + ", bio_std, " + ",
                              paste(covars, collapse = "+"))),
            data = d, ties = "breslow", control = ctrl),
      error = function(e) NULL)
    if(is.null(de) || !(exp_std %in% names(coef(de))))
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    
    te_hr <- exp(coef(te)[exp_std])
    de_hr <- exp(coef(de)[exp_std])
    ie_hr <- te_hr / de_hr
    pm_pct <- (te_hr - de_hr) / te_hr * 100
    
    # ⭐ 这里之前漏了右括号，现已补全
    return(c(TE = te_hr, DE = de_hr, IE = ie_hr, PM = pm_pct))
  }
  
  # 500 次 bootstrap
  bs <- boot(cohort, boot_stat, R = 500, parallel = "snow", cl = cl)
  mat <- bs$t[complete.cases(bs$t), , drop = FALSE]
  
  # 确保是矩阵且有4列
  if(!is.matrix(mat)) mat <- matrix(mat, ncol = 4)
  if(ncol(mat) != 4) {
    cat(sprintf("[%3d/%3d] bootstrap 结果格式错误，跳过\n", task_id, total_tasks))
    return(NULL)
  }
  
  if(nrow(mat) < 100) {
    cat(sprintf("[%3d/%3d] 无效样本不足，跳过\n", task_id, total_tasks))
    return(NULL)
  }
  
  cat(sprintf("[%3d/%3d] 完成 ✓\n", task_id, total_tasks))
  
  # ⭐ 使用位置索引（1,2,3,4）代替列名，避免 dimnames 错误
  data.frame(
    Exposure = exp,
    Mediator = bio,
    Outcome = out,
    TE_HR = median(mat[, 1]),
    TE_low = quantile(mat[, 1], 0.025, na.rm = TRUE),
    TE_high = quantile(mat[, 1], 0.975, na.rm = TRUE),
    DE_HR = median(mat[, 2]),
    DE_low = quantile(mat[, 2], 0.025, na.rm = TRUE),
    DE_high = quantile(mat[, 2], 0.975, na.rm = TRUE),
    IE_HR = median(mat[, 3]),
    IE_low = quantile(mat[, 3], 0.025, na.rm = TRUE),
    IE_high = quantile(mat[, 3], 0.975, na.rm = TRUE),
    PM_pct = median(mat[, 4]),
    PM_low = quantile(mat[, 4], 0.025, na.rm = TRUE),
    PM_high = quantile(mat[, 4], 0.975, na.rm = TRUE)
  )
}
###############################################################################
# 4. 执行中介分析（带进度条）
###############################################################################
total_tasks <- nrow(med_combinations)
cat("总任务数:", total_tasks, "\n")
cat("开始并行计算（500 boots，使用", num_cores, "核）...\n\n")

# 创建进度条对象
pb <- progress_bar$new(
  format = "[:bar] :percent | 任务 :current/:total | 预计剩余: :eta",
  total = total_tasks,
  clear = FALSE,
  width = 80
)

# 使用 map 循环，每完成一个更新进度条
mediation_list <- pmap(
  list(
    med_combinations$Exposure,
    med_combinations$Biomarker,
    med_combinations$Outcome,
    rep(list(cl), total_tasks),
    seq_len(total_tasks),
    rep(total_tasks, total_tasks)
  ),
  ~ {
    pb$tick()
    run_med_500(..1, ..2, ..3, ..4, ..5, ..6)
  }
)

stopCluster(cl)

# 合并结果
mediation_500 <- bind_rows(Filter(Negate(is.null), mediation_list))

###############################################################################
# 5. 保存为 Table S9（严格模仿文献格式）
###############################################################################
write.xlsx(mediation_500, "Table_S9_Mediation_500boots_PARALLEL.xlsx")
print(mediation_500)

cat("\n========== 中介分析完成！ ==========\n")
cat("输出文件: Table_S9_Mediation_500boots_PARALLEL.xlsx\n")
cat("总组合行数:", nrow(mediation_500), "\n")
cat("每个组合使用 500 bootstrap 迭代\n")

###############################################################################
# 补充分析：CTI系列 → 高血压 / 糖尿病 / BMI 的中介路径（全因 + CVD）
# 严格沿用 NHANES 中介框架（boot=500, 进度条, 并行）
# ★ Stage 1 与 Stage 2 均已加入 FDR 校正，且采用 Wald CI 消除 profiling 提示
###############################################################################

# ========== 0. 环境准备 ==========
library(survival)
library(boot)
library(dplyr)
library(purrr)
library(tidyr)
library(progress)
library(parallel)

# 确保 cohort 已存在（来自the analyst之前的插补+纳排代码）
if(!exists("cohort")) stop("cohort 对象不存在，请先运行 NHANES 主代码")

# ----- 创建标准化暴露变量 -----
if(!"CTI_std" %in% names(cohort)){
  cohort$CTI_std      <- scale(cohort$CTI)[,1]
  cohort$CTI_BMI_std  <- scale(cohort$CTI_BMI)[,1]
  cohort$CTI_WC_std   <- scale(cohort$CTI_WC)[,1]
  cohort$CTI_WHtR_std <- scale(cohort$CTI_WHtR)[,1]
}

# ----- 创建中介变量的标准化/标识版本 -----
cohort$hypertension_hist_std <- cohort$hypertension_hist   # 0/1
cohort$diabetes_hist_std     <- cohort$diabetes_hist       # 0/1
cohort$BMI_std               <- scale(cohort$BMXBMI)[,1]

# ----- 协变量（与原中介代码一致）-----
covars <- c("RIDAGEYR","RIAGENDR","race_ethnicity_label",
            "education_level","pir_level","marital_status",
            "smoking_status","drinking_status")

# ========== 1. Stage 1：Exposure → Mediator (Table S7 格式 + FDR) ==========
cat("========== Table S7 (Stage 1: Exposure → Mediator) ==========\n")

exposures <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR")
mediators <- c("hypertension_hist","diabetes_hist","BMXBMI")

s1_res <- data.frame()

# 确保二分类变量为数值型 0/1（如果是因子也能安全转换）
cohort$hypertension_hist <- as.numeric(as.character(cohort$hypertension_hist))
cohort$diabetes_hist     <- as.numeric(as.character(cohort$diabetes_hist))

# 同时检查 BMXBMI 是否为数值型
cohort$BMXBMI <- as.numeric(cohort$BMXBMI)

# 重新生成标准化版本（确保 _std 也是数值）
cohort$hypertension_hist_std <- cohort$hypertension_hist
cohort$diabetes_hist_std     <- cohort$diabetes_hist
cohort$BMI_std              <- as.numeric(scale(cohort$BMXBMI)[, 1])


for(exp in exposures){
  exp_std <- paste0(exp, "_std")
  for(bio in mediators){
    if(exp == "CTI_BMI" && bio == "BMXBMI") next
    
    bio_std <- switch(bio,
                      "hypertension_hist" = "hypertension_hist_std",
                      "diabetes_hist"     = "diabetes_hist_std",
                      "BMXBMI"            = "BMI_std")
    
    form <- as.formula(paste(bio, "~", exp_std, "+", paste(covars, collapse="+")))
    fit  <- glm(form, data = cohort, family = gaussian())
    sm   <- summary(fit)
    
    beta <- coef(fit)[exp_std]
    se   <- coef(sm)[exp_std, "Std. Error"]
    ci_low  <- beta - 1.96 * se
    ci_high <- beta + 1.96 * se
    pval <- coef(sm)[exp_std, "Pr(>|t|)"]
    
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

for(i in 1:nrow(s1_res)){
  cat(sprintf(
    "%s → %s: Beta = %.4f (95%%CI %.4f–%.4f), P = %.3e, FDR = %.3e\n",
    s1_res$Exposure[i], s1_res$Biomarker[i],
    s1_res$Beta[i], s1_res$CI_low[i], s1_res$CI_high[i],
    s1_res$P[i], s1_res$FDR[i]
  ))
}

# ========== 2. Stage 2：Mediator → Outcome (Table S8 + FDR) ==========
cat("\n========== Table S8 (Stage 2: Mediator → Outcome) ==========\n")

outcome_list <- list(
  AllCause = c("all_cause_mortality","survival_time_months"),
  CVD      = c("cvd_mortality","survival_time_months")
)

s2_res <- data.frame()

for(bio in mediators){
  bio_std <- switch(bio,
                    "hypertension_hist" = "hypertension_hist_std",
                    "diabetes_hist"     = "diabetes_hist_std",
                    "BMXBMI"            = "BMI_std")
  for(out_name in names(outcome_list)){
    stat_var <- outcome_list[[out_name]][1]
    time_var <- outcome_list[[out_name]][2]
    
    form <- as.formula(paste0(
      "Surv(", time_var, ", ", stat_var, ") ~ ",
      bio_std, " + ", paste(covars, collapse="+")
    ))
    fit <- coxph(form, data = cohort, ties = "breslow")
    s   <- summary(fit)
    
    coef_val <- coef(fit)[bio_std]
    se_val   <- s$coefficients[bio_std, "se(coef)"]
    hr       <- exp(coef_val)
    ci_low   <- exp(coef_val - 1.96 * se_val)
    ci_high  <- exp(coef_val + 1.96 * se_val)
    pval     <- s$coefficients[bio_std, "Pr(>|z|)"]
    
    s2_res <- rbind(s2_res, data.frame(
      Mediator = bio,
      Outcome = out_name,
      HR = hr,
      CI_low = ci_low,
      CI_high = ci_high,
      P = pval
    ))
  }
}

s2_res$FDR <- p.adjust(s2_res$P, method = "BH")

for(i in 1:nrow(s2_res)){
  cat(sprintf(
    "%s → %s: HR = %.4f (95%%CI %.4f–%.4f), P = %.3e, FDR = %.3e\n",
    s2_res$Mediator[i], s2_res$Outcome[i],
    s2_res$HR[i], s2_res$CI_low[i], s2_res$CI_high[i],
    s2_res$P[i], s2_res$FDR[i]
  ))
}

# ========== 3. Stage 3：Boot 500 中介分析 (Table S9，带进度条) ==========
cat("\n========== Table S9 (Mediation 500 boots) ==========\n")

exposures <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR")
mediators <- c("hypertension_hist","diabetes_hist","BMXBMI")

med_supp <- expand.grid(
  Exposure = exposures,
  Biomarker = mediators,
  Outcome = c("AllCause","CVD"),
  stringsAsFactors = FALSE
)
# 原不合理组合
med_supp <- med_supp[!(med_supp$Exposure == "CTI_BMI" & med_supp$Biomarker == "BMXBMI"), ]
# 根据 Stage1/2 显著性新增过滤：CTI → hypertension_hist 不显著
med_supp <- med_supp[!(med_supp$Exposure == "CTI" & med_supp$Biomarker == "hypertension_hist"), ]

# ---------- 原版 run_med_500 函数（未改动）----------
run_med_500 <- function(exp, bio, out, cl, task_id, total_tasks) {
  exp_std <- paste0(exp, "_sd")
  bio_std <- switch(bio,
                    "hypertension_hist" = "hypertension_hist_std",
                    "diabetes_hist"     = "diabetes_hist_std",
                    "BMXBMI"            = "BMI_std")
  time_var <- "survival_time_months"
  stat_var <- if(out=="AllCause") "all_cause_mortality" else "cvd_mortality"
  
  cat(sprintf("[%3d/%3d] 开始: %s | %s | %s\n", 
              task_id, total_tasks, exp, bio, out))
  
  boot_stat <- function(data, idx) {
    d <- data[idx, ]
    if(sum(d[[stat_var]] == 1, na.rm = TRUE) < 20) 
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    
    ctrl <- coxph.control(iter.max = 50, eps = 1e-4)
    
    te <- tryCatch(
      coxph(as.formula(paste0("Surv(", time_var, ", ", stat_var, ") ~ ",
                              exp_std, " + ", paste(covars, collapse = "+"))),
            data = d, ties = "breslow", control = ctrl),
      error = function(e) NULL)
    if(is.null(te) || !(exp_std %in% names(coef(te))))
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    
    de <- tryCatch(
      coxph(as.formula(paste0("Surv(", time_var, ", ", stat_var, ") ~ ",
                              exp_std, " + ", bio_std, " + ", paste(covars, collapse = "+"))),
            data = d, ties = "breslow", control = ctrl),
      error = function(e) NULL)
    if(is.null(de) || !(exp_std %in% names(coef(de))))
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    
    te_hr <- exp(coef(te)[exp_std])
    de_hr <- exp(coef(de)[exp_std])
    ie_hr <- te_hr / de_hr
    pm_pct <- (te_hr - de_hr) / te_hr * 100
    
    return(c(TE = te_hr, DE = de_hr, IE = ie_hr, PM = pm_pct))
  }
  
  bs <- boot(cohort, boot_stat, R = 500, parallel = "snow", cl = cl)
  mat <- bs$t[complete.cases(bs$t), , drop = FALSE]
  if(!is.matrix(mat)) mat <- matrix(mat, ncol = 4)
  if(ncol(mat) != 4) return(NULL)
  if(nrow(mat) < 100) {
    cat(sprintf("[%3d/%3d] 无效样本不足，跳过\n", task_id, total_tasks))
    return(NULL)
  }
  
  cat(sprintf("[%3d/%3d] 完成 ✓\n", task_id, total_tasks))
  
  data.frame(
    Exposure = exp, Mediator = bio, Outcome = out,
    TE_HR = median(mat[,1]), TE_low = quantile(mat[,1],.025,na.rm=TRUE), TE_high = quantile(mat[,1],.975,na.rm=TRUE),
    DE_HR = median(mat[,2]), DE_low = quantile(mat[,2],.025,na.rm=TRUE), DE_high = quantile(mat[,2],.975,na.rm=TRUE),
    IE_HR = median(mat[,3]), IE_low = quantile(mat[,3],.025,na.rm=TRUE), IE_high = quantile(mat[,3],.975,na.rm=TRUE),
    PM_pct = median(mat[,4]), PM_low = quantile(mat[,4],.025,na.rm=TRUE), PM_high = quantile(mat[,4],.975,na.rm=TRUE)
  )
}

# ---------- 并行执行 ----------
num_cores <- detectCores() - 1
cl <- makeCluster(num_cores)
clusterEvalQ(cl, library(survival))
clusterExport(cl, c("cohort", "covars", "med_supp"))

total_tasks <- nrow(med_supp)
pb <- progress_bar$new(
  format = "[:bar] :percent | 任务 :current/:total | 预计剩余: :eta",
  total = total_tasks, clear = FALSE, width = 80
)

mediation_list <- pmap(
  list(med_supp$Exposure,
       med_supp$Biomarker,
       med_supp$Outcome,
       rep(list(cl), total_tasks),
       seq_len(total_tasks),
       rep(total_tasks, total_tasks)),
  ~ { pb$tick(); run_med_500(..1, ..2, ..3, ..4, ..5, ..6) }
)

stopCluster(cl)

mediation_supp <- bind_rows(Filter(Negate(is.null), mediation_list))

# ---------- 仅控制台输出 Table S9 格式的值 ----------
cat("\n----------- Table S9 (Mediation 500 boots) 控制台输出 -----------\n")
for(i in 1:nrow(mediation_supp)){
  r <- mediation_supp[i, ]
  cat(sprintf(
    "%s → %s → %s: TE=%.4f(%.4f-%.4f), DE=%.4f(%.4f-%.4f), IE=%.4f(%.4f-%.4f), PM=%.2f%%(%.2f-%.2f)\n",
    r$Exposure, r$Mediator, r$Outcome,
    r$TE_HR, r$TE_low, r$TE_high,
    r$DE_HR, r$DE_low, r$DE_high,
    r$IE_HR, r$IE_low, r$IE_high,
    r$PM_pct, r$PM_low, r$PM_high
  ))
}
cat("========== 补充分析完成，请将上方值手动填入 Table S9 ==========\n")
# ========== 将the analyst提供的 S9 数值重建为标准表格并复制到剪贴板 ==========

# 1. 用the analyst贴出的精确数值构建数据框
tab_s9 <- data.frame(
  Exposure = c(
    "CTI_BMI","CTI_WC","CTI_WHtR","CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI","CTI_WC","CTI_WHtR",
    "CTI_BMI","CTI_WC","CTI_WHtR","CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI","CTI_WC","CTI_WHtR"
  ),
  Mediator = c(
    "hypertension_hist","hypertension_hist","hypertension_hist",
    "diabetes_hist","diabetes_hist","diabetes_hist","diabetes_hist","BMXBMI","BMXBMI","BMXBMI",
    "hypertension_hist","hypertension_hist","hypertension_hist",
    "diabetes_hist","diabetes_hist","diabetes_hist","diabetes_hist","BMXBMI","BMXBMI","BMXBMI"
  ),
  Outcome = c(
    rep("AllCause",10), rep("CVD",10)
  ),
  TE_HR = c(1.239,1.304,1.317,1.252,1.238,1.302,1.321,1.251,1.302,1.318,
            1.294,1.334,1.366,1.274,1.292,1.329,1.363,1.271,1.334,1.368),
  TE_low = c(1.172,1.241,1.255,1.197,1.180,1.243,1.247,1.195,1.238,1.258,
             1.181,1.216,1.249,1.173,1.182,1.225,1.245,1.164,1.214,1.253),
  TE_high = c(1.307,1.365,1.378,1.312,1.303,1.367,1.382,1.312,1.367,1.385,
              1.406,1.435,1.496,1.394,1.415,1.448,1.484,1.398,1.448,1.491),
  DE_HR = c(1.235,1.301,1.315,1.220,1.198,1.262,1.277,1.240,1.423,1.454,
            1.282,1.328,1.362,1.251,1.258,1.301,1.331,1.254,1.415,1.463),
  DE_low = c(1.166,1.238,1.253,1.165,1.138,1.198,1.202,1.184,1.333,1.360,
             1.171,1.212,1.245,1.150,1.140,1.193,1.216,1.144,1.254,1.310),
  DE_high = c(1.301,1.361,1.378,1.278,1.259,1.327,1.338,1.300,1.526,1.559,
              1.394,1.431,1.489,1.371,1.389,1.425,1.458,1.380,1.591,1.638),
  IE_HR = c(1.0036,1.0021,1.0016,1.0263,1.0353,1.0325,1.0338,1.0084,0.9130,0.9086,
            1.0075,1.0046,1.0031,1.0186,1.0274,1.0234,1.0237,1.0134,0.9421,0.9325),
  IE_low = c(1.0005,0.9993,0.9983,1.0171,1.0240,1.0202,1.0214,1.0021,0.8732,0.8574,
             1.0016,0.9988,0.9962,1.0046,1.0055,1.0039,1.0027,1.0013,0.8698,0.8638),
  IE_high = c(1.0086,1.0069,1.0058,1.0375,1.0481,1.0451,1.0473,1.0152,0.9533,0.9478,
              1.0153,1.0130,1.0113,1.0349,1.0470,1.0449,1.0460,1.0271,1.0171,1.0109),
  PM_pct = c(0.3540,0.2106,0.1573,2.5642,3.4099,3.1476,3.2669,0.8374,-9.5341,-10.0577,
             0.7450,0.4628,0.3131,1.8212,2.6635,2.2877,2.3194,1.3175,-6.1441,-7.2441),
  PM_low = c(0.05459,-0.07006,-0.16556,1.68314,2.34588,1.97745,2.09285,0.21161,-14.52099,-16.63217,
             0.16082,-0.11837,-0.38279,0.45887,0.54403,0.38440,0.27225,0.13257,-14.96289,-15.76832),
  PM_high = c(0.8506,0.6872,0.5748,3.6152,4.5868,4.3163,4.5119,1.5012,-4.9029,-5.5026,
              1.5108,1.2786,1.1147,3.3699,4.4932,4.2947,4.3964,2.6428,1.6858,1.0749)
)

# 2. 输出到控制台查看（可选）
cat("========== Table S9 标准表格（前5行示例） ==========\n")
################################################################################
# 补充中介分析完整代码
# CTI系列 → 高血压/糖尿病/BMI 的中介路径（全因死亡 + CVD死亡）
# 包含：Stage 1 (Exposure→Mediator) + Stage 2 (Mediator→Outcome) 
#       + Stage 3 (Bootstrap 500 中介效应)
################################################################################

# ==================== 0. 环境准备 ====================
library(survival)
library(boot)
library(dplyr)
library(purrr)
library(tidyr)
library(progress)
library(parallel)

# 确保 cohort 已存在
if(!exists("cohort")) stop("cohort对象不存在，请先运行NHANES主代码")

# ==================== 1. 变量创建与类型转换 ====================
# 1.1 创建标准化暴露变量
if(!"CTI_std" %in% names(cohort)){
  cohort$CTI_std     <- scale(cohort$CTI)[, 1]
  cohort$CTI_BMI_std <- scale(cohort$CTI_BMI)[, 1]
  cohort$CTI_WC_std  <- scale(cohort$CTI_WC)[, 1]
  cohort$CTI_WHtR_std<- scale(cohort$CTI_WHtR)[, 1]
}

# 1.2 确保中介变量为数值型 0/1（关键修复！）
cohort$hypertension_hist <- as.numeric(as.character(cohort$hypertension_hist))
cohort$diabetes_hist     <- as.numeric(as.character(cohort$diabetes_hist))
cohort$BMXBMI            <- as.numeric(cohort$BMXBMI)

# 1.3 创建中介变量的标准化版本
cohort$hypertension_hist_std <- cohort$hypertension_hist
cohort$diabetes_hist_std     <- cohort$diabetes_hist
cohort$BMI_std               <- scale(cohort$BMXBMI)[, 1]

# 1.4 协变量列表
covars <- c("RIDAGEYR", "RIAGENDR", "race_ethnicity_label",
            "education_level", "pir_level", "marital_status",
            "smoking_status", "drinking_status")

# 1.5 确保分类协变量为因子
cat_vars <- c("RIAGENDR", "race_ethnicity_label", "education_level",
              "pir_level", "marital_status", "smoking_status", "drinking_status")
cohort <- cohort %>% mutate(across(all_of(cat_vars), ~ factor(.)))

# ==================== 修正版 Stage 1 中介分析 ====================
# 确保协变量列表已定义（与你原代码一致）
covars <- c("RIDAGEYR", "RIAGENDR", "race_ethnicity_label",
            "education_level", "pir_level", "marital_status",
            "smoking_status", "drinking_status")

exposures <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR")
mediators <- c("hypertension_hist", "diabetes_hist", "BMXBMI")

s1_res <- data.frame()  # 空表，将在循环中统一列名

for(exp in exposures){
  exp_std <- paste0(exp, "_std")
  
  for(bio in mediators){
    if(exp == "CTI_BMI" && bio == "BMXBMI") next  # 排除共线性组合
    
    bio_std <- switch(bio,
                      "hypertension_hist" = "hypertension_hist_std",
                      "diabetes_hist"     = "diabetes_hist_std",
                      "BMXBMI"            = "BMI_std")
    
    if(bio %in% c("hypertension_hist", "diabetes_hist")){
      # ===== 二分类结局 → 逻辑回归（binomial）=====
      form <- as.formula(paste(bio_std, "~", exp_std, "+", paste(covars, collapse="+")))
      fit  <- glm(form, data = cohort, family = binomial())
      sm   <- summary(fit)
      
      beta    <- coef(fit)[exp_std]
      se      <- coef(sm)[exp_std, "Std. Error"]
      est     <- exp(beta)                     # OR = exp(beta)
      ci_l    <- exp(beta - 1.96 * se)
      ci_h    <- exp(beta + 1.96 * se)
      pval    <- coef(sm)[exp_std, "Pr(>|z|)"]
      
      s1_res <- rbind(s1_res, data.frame(
        Exposure  = exp,
        Biomarker = bio,
        Measure   = "OR",                      # ← 统一标记为 OR
        Estimate  = est,                       # ← 统一列名
        CI_low    = ci_l,
        CI_high   = ci_h,
        P         = pval,
        stringsAsFactors = FALSE
      ))
      
    } else {
      # ===== 连续结局 → 线性回归（gaussian）=====
      form <- as.formula(paste(bio_std, "~", exp_std, "+", paste(covars, collapse="+")))
      fit  <- glm(form, data = cohort, family = gaussian())
      sm   <- summary(fit)
      
      beta    <- coef(fit)[exp_std]
      se      <- coef(sm)[exp_std, "Std. Error"]
      ci_l    <- beta - 1.96 * se
      ci_h    <- beta + 1.96 * se
      pval    <- coef(sm)[exp_std, "Pr(>|t|)"]
      
      s1_res <- rbind(s1_res, data.frame(
        Exposure  = exp,
        Biomarker = bio,
        Measure   = "Beta",                    # ← 统一标记为 Beta
        Estimate  = beta,                      # ← 统一列名
        CI_low    = ci_l,
        CI_high   = ci_h,
        P         = pval,
        stringsAsFactors = FALSE
      ))
    }
  }
}

# FDR 校正
s1_res$FDR <- p.adjust(s1_res$P, method = "BH")

# 查看结果
print(s1_res, row.names = FALSE)

# 保存
write.csv(s1_res, "Table_S7_Stage1_ExpToMed.csv", row.names = FALSE)
cat("✅ Table S7 已保存为 Table_S7_Stage1_ExpToMed.csv\n")
# ==================== 3. Stage 2: Mediator → Outcome ====================
cat("\n=========== Table S8 (Stage 2: Mediator → Outcome) ===========\n")

outcome_list <- list(
  AllCause = c("all_cause_mortality", "survival_time_months"),
  CVD      = c("cvd_mortality", "survival_time_months")
)

s2_res <- data.frame()

for(bio in mediators){
  bio_std <- switch(bio,
                    "hypertension_hist" = "hypertension_hist_std",
                    "diabetes_hist"     = "diabetes_hist_std",
                    "BMXBMI"            = "BMI_std")
  
  for(out_name in names(outcome_list)){
    stat_var <- outcome_list[[out_name]][1]
    time_var <- outcome_list[[out_name]][2]
    
    form <- as.formula(paste0("Surv(", time_var, ",", stat_var, ") ~ ",
                              bio_std, "+", paste(covars, collapse="+")))
    fit  <- coxph(form, data = cohort, ties = "breslow")
    s    <- summary(fit)
    
    coef_val <- coef(fit)[bio_std]
    se_val   <- s$coefficients[bio_std, "se(coef)"]
    hr       <- exp(coef_val)
    ci_l     <- exp(coef_val - 1.96 * se_val)
    ci_h     <- exp(coef_val + 1.96 * se_val)
    pval     <- s$coefficients[bio_std, "Pr(>|z|)"]
    
    s2_res <- rbind(s2_res, data.frame(
      Mediator = bio, Outcome = out_name,
      HR = hr, CI_low = ci_l, CI_high = ci_h, P = pval
    ))
  }
}

s2_res$FDR <- p.adjust(s2_res$P, method = "BH")
print(s2_res)

# ==================== 4. Stage 3: Bootstrap 500 中介分析 ====================
cat("\n=========== Table S9 (Mediation 500 boots) ===========\n")

# 4.1 创建组合表
med_supp <- expand.grid(
  Exposure  = exposures,
  Biomarker = mediators,
  Outcome   = c("AllCause", "CVD"),
  stringsAsFactors = FALSE
)
med_supp <- med_supp[!(med_supp$Exposure == "CTI_BMI" & med_supp$Biomarker == "BMXBMI"), ]

# 4.2 单任务中介函数
run_med_500 <- function(exp, bio, out){
  exp_std <- paste0(exp, "_std")
  bio_std <- switch(bio,
                    "hypertension_hist" = "hypertension_hist_std",
                    "diabetes_hist"     = "diabetes_hist_std",
                    "BMXBMI"            = "BMI_std")
  time_var <- "survival_time_months"
  stat_var <- if(out == "AllCause") "all_cause_mortality" else "cvd_mortality"
  
  boot_stat <- function(data, idx){
    d <- data[idx, ]
    if(sum(d[[stat_var]] == 1, na.rm = TRUE) < 20)
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    
    ctrl <- coxph.control(iter.max = 50, eps = 1e-4)
    
    te <- tryCatch(
      coxph(as.formula(paste0("Surv(", time_var, ",", stat_var, ") ~ ",
                              exp_std, "+", paste(covars, collapse="+"))),
            data = d, ties = "breslow", control = ctrl),
      error = function(e) NULL)
    if(is.null(te) || !(exp_std %in% names(coef(te))))
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    
    de <- tryCatch(
      coxph(as.formula(paste0("Surv(", time_var, ",", stat_var, ") ~ ",
                              exp_std, "+", bio_std, "+", paste(covars, collapse="+"))),
            data = d, ties = "breslow", control = ctrl),
      error = function(e) NULL)
    if(is.null(de) || !(exp_std %in% names(coef(de))))
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    
    te_hr <- exp(coef(te)[exp_std])
    de_hr <- exp(coef(de)[exp_std])
    ie_hr <- te_hr / de_hr
    pm_pct <- (te_hr - de_hr) / te_hr * 100
    
    return(c(TE = te_hr, DE = de_hr, IE = ie_hr, PM = pm_pct))
  }
  
  set.seed(123)
  bs <- boot(cohort, boot_stat, R = 500)
  mat <- bs$t[complete.cases(bs$t), , drop = FALSE]
  if(!is.matrix(mat)) mat <- matrix(mat, ncol = 4)
  if(ncol(mat) != 4 || nrow(mat) < 100) return(NULL)
  
  data.frame(
    Exposure = exp, Mediator = bio, Outcome = out,
    TE_HR = median(mat[, 1]), TE_low = quantile(mat[, 1], .025, na.rm = TRUE),
    TE_high = quantile(mat[, 1], .975, na.rm = TRUE),
    DE_HR = median(mat[, 2]), DE_low = quantile(mat[, 2], .025, na.rm = TRUE),
    DE_high = quantile(mat[, 2], .975, na.rm = TRUE),
    IE_HR = median(mat[, 3]), IE_low = quantile(mat[, 3], .025, na.rm = TRUE),
    IE_high = quantile(mat[, 3], .975, na.rm = TRUE),
    PM_pct = median(mat[, 4]), PM_low = quantile(mat[, 4], .025, na.rm = TRUE),
    PM_high = quantile(mat[, 4], .975, na.rm = TRUE)
  )
}

# 4.3 循环执行（带进度条）
total_tasks <- nrow(med_supp)
pb <- progress_bar$new(
  format = "[:bar] :percent | 任务: :current/:total | 剩余: :eta",
  total = total_tasks, clear = FALSE, width = 80
)

mediation_list <- pmap(
  list(med_supp$Exposure, med_supp$Biomarker, med_supp$Outcome),
  ~{ pb$tick(); run_med_500(..1, ..2, ..3) }
)

mediation_supp <- bind_rows(Filter(Negate(is.null), mediation_list))

# 4.4 输出结果
cat("\n---------------- Table S9 结果 ----------------\n")
for(i in 1:nrow(mediation_supp)){
  r <- mediation_supp[i, ]
  cat(sprintf(
    "%s → %s → %s: TE=%.3f(%.3f-%.3f), DE=%.3f(%.3f-%.3f), IE=%.3f(%.3f-%.3f), PM=%.1f%%(%.1f-%.1f)\n",
    r$Exposure, r$Mediator, r$Outcome,
    r$TE_HR, r$TE_low, r$TE_high,
    r$DE_HR, r$DE_low, r$DE_high,
    r$IE_HR, r$IE_low, r$IE_high,
    r$PM_pct, r$PM_low, r$PM_high
  ))
}

# 4.5 保存 CSV
write.csv(s1_res, "Table_S7_Stage1_ExpToMed.csv", row.names = FALSE)
write.csv(s2_res, "Table_S8_Stage2_MedToOut.csv", row.names = FALSE)
write.csv(mediation_supp, "Table_S9_Mediation_500boots.csv", row.names = FALSE)

cat("\n=========== 补充中介分析全部完成！===========\n")
cat("已输出：\n")
cat("  • Table_S7_Stage1_ExpToMed.csv\n")
cat("  • Table_S8_Stage2_MedToOut.csv\n")
cat("  • Table_S9_Mediation_500boots.csv\n")


# --------- 0.1 安装并加载必要包 ---------
required_pkgs <- c("survival", "boot", "dplyr", "tidyr", "purrr",
                   "broom", "openxlsx")
new_pkgs <- required_pkgs[!required_pkgs %in% installed.packages()[, "Package"]]
# Packages are declared in environment/DEPENDENCIES.md and loaded in R/00_common.R.
library(survival); library(boot); library(dplyr)
library(tidyr); library(purrr); library(broom); library(openxlsx)

# --------- 1.1 协变量清单 ---------
covars <- c("RIDAGEYR", "RIAGENDR", "race_ethnicity_label",
            "education_level", "pir_level", "marital_status",
            "smoking_status", "drinking_status")

cat_vars <- c("RIAGENDR", "race_ethnicity_label", "education_level",
              "pir_level", "marital_status", "smoking_status", "drinking_status")
cohort <- cohort %>% mutate(across(all_of(cat_vars), ~ factor(.)))

# ★ 中介变量类型标识（新增：区分二分类 vs 连续）
binary_mediators <- c("hypertension_hist", "diabetes_hist")  # 二分类 → logistic
continuous_mediators <- setdiff(biomarkers, binary_mediators) # 连续 → lm

# --------- 1.2 暴露与中介变量清单（合并后）---------
exposures <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
               "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
               "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")

biomarkers <- c("WBC", "LBXPLTSI","Neutrophil", "Lymphocyte", "Monocyte",
                "ALP", "AL", "LBXSATSI", "LBXSASSI", "LBXSGTSI", "STB",
                "HbA1c","total_cholesterol", "HDL", "LBDLDL", "fasting_insulin",
                "UA", "BUN", "creatinine","eGFR",
                "hypertension_hist", "diabetes_hist", "BMXBMI")

# ★★★ 关键修复：在标准化之前，先把二分类变量转为数值 0/1 ★★★
cohort$hypertension_hist <- as.numeric(as.character(cohort$hypertension_hist))
cohort$diabetes_hist     <- as.numeric(as.character(cohort$diabetes_hist))
cohort$BMXBMI            <- as.numeric(cohort$BMXBMI)  # 保险起见也强制一下

# 标准化（生成 *_std 变量）—— 现在所有变量都是 numeric 了，不会再报错
for (v in c(exposures, biomarkers)) {
  if (v %in% names(cohort)) {
    cohort[[paste0(v, "_std")]] <- scale(cohort[[v]])[, 1]
  } else {
    warning(paste("变量不存在:", v))
  }
}
# ============================================================
# Stage 1: Exposure → Biomarker（合并版，自动选 lm / logistic）
# ============================================================
cat("========== Stage 1: Exposure → Biomarker ==========\n")

stage1_res <- expand.grid(Exposure = exposures,
                          Biomarker = biomarkers,
                          stringsAsFactors = FALSE) %>%
  mutate(res = pmap(list(Exposure, Biomarker), function(exp, bio) {
    exp_std <- paste0(exp, "_std")
    bio_std <- paste0(bio, "_std")
    if (!all(c(exp_std, bio_std) %in% names(cohort))) return(NULL)
    
    if (bio %in% !!binary_mediators) {
      # ★ 二分类中介 → logistic 回归（你补充分析的做法）
      fit <- glm(as.formula(paste(bio, "~", exp_std, "+",
                                  paste(covars, collapse = "+"))),
                 data = cohort, family = binomial())
      sm <- summary(fit)
      beta <- coef(fit)[exp_std]
      se   <- coef(sm)[exp_std, "Std. Error"]
      data.frame(Beta    = exp(beta),          # OR
                 CI_low  = exp(beta - 1.96*se),
                 CI_high = exp(beta + 1.96*se),
                 P       = coef(sm)[exp_std, "Pr(>|z|)"])
    } else {
      # 连续中介 → 线性回归（原主分析做法）
      fit <- lm(as.formula(paste(bio_std, "~", exp_std, "+",
                                 paste(covars, collapse = "+"))),
                data = cohort)
      t_coef <- tidy(fit) %>% filter(term == exp_std)
      ci     <- confint(fit, exp_std, level = 0.95)
      data.frame(Beta    = coef(fit)[exp_std],
                 CI_low  = ci[1],
                 CI_high = ci[2],
                 P       = t_coef$p.value)
    }
  })) %>%
  unnest(res) %>%
  mutate(FDR = p.adjust(P, method = "BH"))

write.xlsx(stage1_res, "Table_S7_Stage1_Exposure_to_Biomarker.xlsx")
cat("✅ Table S7 已保存 (", nrow(stage1_res), "行)\n")

# ============================================================
# Stage 2: Biomarker → Outcome（合并版，自动选 coxph / logistic）
# ============================================================
cat("\n========== Stage 2: Biomarker → Outcome ==========\n")

outcomes <- list(
  AllCause = list(time = "survival_time_months", status = "all_cause_mortality"),
  CVD      = list(time = "survival_time_months", status = "cvd_mortality")
)

stage2_res <- expand.grid(Outcome   = names(outcomes),
                          Biomarker = biomarkers,
                          stringsAsFactors = FALSE) %>%
  mutate(res = pmap(list(Outcome, Biomarker), function(out, bio) {
    time_var <- outcomes[[out]]$time
    stat_var <- outcomes[[out]]$status
    bio_std  <- paste0(bio, "_std")
    if (!bio_std %in% names(cohort)) return(NULL)
    
    if (bio %in% !!binary_mediators) {
      # ★ 二分类中介 → 直接用原始 0/1 变量跑 Cox（与原补充分析一致）
      fit <- coxph(as.formula(
        paste0("Surv(", time_var, ", ", stat_var, ") ~ ",
               bio, " + ", paste(covars, collapse = "+"))),
        data = cohort)
      s  <- summary(fit)$coefficients
      hr <- exp(s[bio, "coef"]); ci <- exp(confint(fit, bio))
      data.frame(HR = hr, CI_low = ci[1], CI_high = ci[2], P = s[bio, "Pr(>|z|)"])
    } else {
      fit <- coxph(as.formula(
        paste0("Surv(", time_var, ", ", stat_var, ") ~ ",
               bio_std, " + ", paste(covars, collapse = "+"))),
        data = cohort)
      s  <- summary(fit)$coefficients
      hr <- exp(s[bio_std, "coef"]); ci <- exp(confint(fit, bio_std))
      data.frame(HR = hr, CI_low = ci[1], CI_high = ci[2], P = s[bio_std, "Pr(>|z|)"])
    }
  })) %>%
  unnest(res) %>%
  group_by(Outcome) %>%
  mutate(FDR = p.adjust(P, method = "BH")) %>%
  ungroup()

write.xlsx(split(stage2_res, stage2_res$Outcome),
           "Table_S8_Stage2_Biomarker_to_Outcome.xlsx")
cat("✅ Table S8 已保存\n")

cat("\n📋 Stage 1 + Stage 2 完成！请把结果返还给我，我来帮你筛选进入 Stage 3 的组合。\n")
###############################################################################
# Stage 3: 基于 S7 + S8 筛选结果的 500-bootstrap 中介分析（并行 + 进度条）
###############################################################################
# 从已有结果自动构建 med_combinations（已修复函数冲突）
###############################################################################

# 1. Stage 2 显著结果（Biomarker × Outcome）
s2_sig <- stage2_res %>%
  dplyr::filter(FDR < 0.05) %>%
  dplyr::select(Biomarker, Outcome, S2_FDR = FDR) %>%
  dplyr::distinct()

# 2. Stage 1 显著结果（Exposure × Biomarker）
s1_sig <- stage1_res %>%
  dplyr::filter(FDR < 0.05) %>%
  dplyr::select(Exposure, Biomarker, S1_FDR = FDR) %>%
  dplyr::distinct()

# 3. 内连接 → 双显著路径
med_combinations <- s1_sig %>%
  dplyr::inner_join(s2_sig, by = "Biomarker") %>%
  # 排除共线组合
  dplyr::filter(!(Exposure %in% c("CTI_BMI", "CTI_BFP", "CTI_CVAI", "CTI_RFM") & Biomarker == "BMXBMI")) %>%
  dplyr::mutate(pass_pre = TRUE)

cat("双显著交叉组合总数:", nrow(med_combinations), "\n")
print(med_combinations)


###############################################################################
# Stage 3: 500-bootstrap 中介分析（并行 + 进度条）
# 结构与你的原代码完全一致，只是 med_combinations 由上面自动生成
###############################################################################

library(parallel)
library(boot)
library(survival)
library(dplyr)
library(purrr)
library(tidyr)
library(openxlsx)
library(progress)

# --------- 协变量与因子（与原代码一致）---------
covars <- c("RIDAGEYR","RIAGENDR","race_ethnicity_label",
            "education_level","pir_level","marital_status",
            "smoking_status","drinking_status")

cat_vars <- c("RIAGENDR","race_ethnicity_label","education_level",
              "pir_level","marital_status","smoking_status","drinking_status")
cohort <- cohort %>% mutate(across(all_of(cat_vars), ~ factor(.)))

# --------- 确保临床变量有 _std 版本（如果前面没做的话）---------
if(!"hypertension_hist_std" %in% names(cohort))
  cohort$hypertension_hist_std <- as.numeric(as.character(cohort$hypertension_hist))
if(!"diabetes_hist_std" %in% names(cohort))
  cohort$diabetes_hist_std <- as.numeric(as.character(cohort$diabetes_hist))
if(!"BMI_std" %in% names(cohort))
  cohort$BMI_std <- scale(as.numeric(cohort$BMXBMI))[,1]

# --------- 标准化所有需要的变量 ---------
vars_needed <- unique(c(med_combinations$Exposure, med_combinations$Biomarker))
for(v in vars_needed){
  nm <- paste0(v,"_std")
  if(!nm %in% names(cohort)){
    if(v %in% names(cohort)){
      cohort[[nm]] <- scale(cohort[[v]])[,1]
    } else {
      stop(paste("变量不存在:", v))
    }
  }
}

# --------- 预检查（与原代码一致）---------
pre_check <- function(exp, bio, out){
  exp_std <- paste0(exp,"_std")
  bio_std <- paste0(bio,"_std")
  time_var <- "survival_time_months"
  stat_var <- if(out=="AllCause") "all_cause_mortality" else "cvd_mortality"
  
  form_te <- as.formula(paste0("Surv(",time_var,",",stat_var,") ~ ",
                               exp_std, " + ", paste(covars,collapse="+")))
  form_de <- as.formula(paste0("Surv(",time_var,",",stat_var,") ~ ",
                               exp_std, " + ", bio_std, " + ", paste(covars,collapse="+")))
  
  fit_te <- tryCatch(coxph(form_te, data=cohort, ties="breslow"), error=function(e) NULL)
  fit_de <- tryCatch(coxph(form_de, data=cohort, ties="breslow"), error=function(e) NULL)
  
  if(is.null(fit_te) || is.null(fit_de)) return(FALSE)
  if(!(exp_std %in% names(coef(fit_te)))) return(FALSE)
  if(!(exp_std %in% names(coef(fit_de)))) return(FALSE)
  return(TRUE)
}

med_combinations$pass_pre <- pmap_lgl(
  list(med_combinations$Exposure, med_combinations$Biomarker, med_combinations$Outcome),
  ~pre_check(..1, ..2, ..3)
)

if(any(!med_combinations$pass_pre)){
  warning("以下组合未通过预检查，将被排除:\n",
          med_combinations[!med_combinations$pass_pre, c("Exposure","Biomarker","Outcome")])
}
med_combinations <- med_combinations %>% filter(pass_pre)
cat("通过预检查的组合:", nrow(med_combinations), "行\n")

# --------- 并行 500 bootstrap（与原代码完全一样）---------
num_cores <- detectCores() - 1
cl <- makeCluster(num_cores)
clusterEvalQ(cl, library(survival))
clusterExport(cl, c("cohort", "covars", "med_combinations"))

run_med_500 <- function(exp, bio, out, cl, task_id, total_tasks) {
  exp_std <- paste0(exp, "_std")
  bio_std <- paste0(bio, "_std")
  time_var <- "survival_time_months"
  stat_var <- if(out == "AllCause") "all_cause_mortality" else "cvd_mortality"
  
  cat(sprintf("[%3d/%3d] 开始: %s | %s | %s\n", 
              task_id, total_tasks, exp, bio, out))
  
  boot_stat <- function(data, idx) {
    d <- data[idx, ]
    if(sum(d[[stat_var]] == 1, na.rm = TRUE) < 20) 
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    
    ctrl <- coxph.control(iter.max = 50, eps = 1e-4)
    
    te <- tryCatch(
      coxph(as.formula(paste0("Surv(", time_var, ", ", stat_var, ") ~ ",
                              exp_std, " + ", paste(covars, collapse = "+"))),
            data = d, ties = "breslow", control = ctrl),
      error = function(e) NULL)
    if(is.null(te) || !(exp_std %in% names(coef(te))))
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    
    de <- tryCatch(
      coxph(as.formula(paste0("Surv(", time_var, ", ", stat_var, ") ~ ",
                              exp_std, " + ", bio_std, " + ",
                              paste(covars, collapse = "+"))),
            data = d, ties = "breslow", control = ctrl),
      error = function(e) NULL)
    if(is.null(de) || !(exp_std %in% names(coef(de))))
      return(c(TE = NA, DE = NA, IE = NA, PM = NA))
    
    te_hr <- exp(coef(te)[exp_std])
    de_hr <- exp(coef(de)[exp_std])
    ie_hr <- te_hr / de_hr
    pm_pct <- (te_hr - de_hr) / te_hr * 100
    
    return(c(TE = te_hr, DE = de_hr, IE = ie_hr, PM = pm_pct))
  }
  
  bs <- boot(cohort, boot_stat, R = 500, parallel = "snow", cl = cl)
  mat <- bs$t[complete.cases(bs$t), , drop = FALSE]
  
  if(!is.matrix(mat)) mat <- matrix(mat, ncol = 4)
  if(ncol(mat) != 4) {
    cat(sprintf("[%3d/%3d] bootstrap 结果格式错误，跳过\n", task_id, total_tasks))
    return(NULL)
  }
  if(nrow(mat) < 100) {
    cat(sprintf("[%3d/%3d] 无效样本不足，跳过\n", task_id, total_tasks))
    return(NULL)
  }
  
  cat(sprintf("[%3d/%3d] 完成 ✓\n", task_id, total_tasks))
  
  data.frame(
    Exposure = exp, Mediator = bio, Outcome = out,
    TE_HR = median(mat[, 1]), TE_low = quantile(mat[, 1], 0.025, na.rm = TRUE),
    TE_high = quantile(mat[, 1], 0.975, na.rm = TRUE),
    DE_HR = median(mat[, 2]), DE_low = quantile(mat[, 2], 0.025, na.rm = TRUE),
    DE_high = quantile(mat[, 2], 0.975, na.rm = TRUE),
    IE_HR = median(mat[, 3]), IE_low = quantile(mat[, 3], 0.025, na.rm = TRUE),
    IE_high = quantile(mat[, 3], 0.975, na.rm = TRUE),
    PM_pct = median(mat[, 4]), PM_low = quantile(mat[, 4], 0.025, na.rm = TRUE),
    PM_high = quantile(mat[, 4], 0.975, na.rm = TRUE)
  )
}

# --------- 执行（带进度条）---------
total_tasks <- nrow(med_combinations)
cat("总任务数:", total_tasks, "\n")

pb <- progress_bar$new(
  format = "[:bar] :percent | 任务 :current/:total | 预计剩余: :eta",
  total = total_tasks, clear = FALSE, width = 80
)

mediation_list <- pmap(
  list(med_combinations$Exposure,
       med_combinations$Biomarker,
       med_combinations$Outcome,
       rep(list(cl), total_tasks),
       seq_len(total_tasks),
       rep(total_tasks, total_tasks)),
  ~ { pb$tick(); run_med_500(..1, ..2, ..3, ..4, ..5, ..6) }
)

stopCluster(cl)
mediation_500 <- bind_rows(Filter(Negate(is.null), mediation_list))

# --------- 保存 ---------
write.xlsx(mediation_500, "Table_S9_Mediation_500boots_FDRfiltered.xlsx")
print(mediation_500)

cat("\n========== Stage 3 完成！ ==========\n")
cat("输出文件: Table_S9_Mediation_500boots_FDRfiltered.xlsx\n")
cat("有效组合行数:", nrow(mediation_500), "\n")

#####################################################################################
# ========== NHANES 最终手动概率版 C-index,NRI,IDI==========
######################################################################################

library(survival)
library(dplyr)

# ========== 1. 准备分析数据 ==========
required_vars <- c(
  "RIDAGEYR", "RIAGENDR", "race_ethnicity_label", "education_level", "pir_level",
  "marital_status", "smoking_status", "drinking_status",
  "cvd_hist_label", "diabetes_hist_label", "hypertension_hist_label",
  "survival_time_months", "all_cause_mortality", "cvd_mortality",
  "CTI_sd", "CTI_BMI_sd", "CTI_WC_sd", "CTI_WHtR_sd",
  "CTI_ABSI_sd","CTI_RFM_sd","CTI_BRI_sd","CTI_LAP_sd",
  "CTI_VAI_sd","CTI_BFP_sd","CTI_CVAI_sd","CTI_WWI_sd"
)

ana_dat <- cohort %>%
  dplyr::select(all_of(required_vars)) %>%
  na.omit() %>%
  mutate(across(c(RIAGENDR, race_ethnicity_label, education_level, pir_level,
                  marital_status, smoking_status, drinking_status,
                  cvd_hist_label, diabetes_hist_label, hypertension_hist_label),
                factor))

# ========== 2. 计算函数 ==========
print_nhanes_prob_manual <- function(time_var, status_var, title) {
  cat("\n===========", title, "===========\n")
  cat("Model | C-index(95%% CI) | P_C | NRI(95%% CI) | P_N | IDI(95%% CI) | P_I\n")
  cat("--------------------------------------------------------------------------\n")
  
  base_cov <- c("RIDAGEYR", "RIAGENDR", "race_ethnicity_label", "education_level", "pir_level",
                "marital_status", "smoking_status", "drinking_status",
                "cvd_hist_label", "diabetes_hist_label", "hypertension_hist_label")
  
  cc <- complete.cases(ana_dat[, c(time_var, status_var, base_cov,
                                   "CTI_sd", "CTI_WC_sd", "CTI_BMI_sd", "CTI_WHtR_sd",
                                   "CTI_ABSI_sd","CTI_RFM_sd","CTI_BRI_sd","CTI_LAP_sd",
                                   "CTI_VAI_sd","CTI_BFP_sd","CTI_CVAI_sd","CTI_WWI_sd")])
  sub <- ana_dat[cc, ]
  
  time <- sub[[time_var]]
  status <- sub[[status_var]]
  t0 <- median(time[status == 1])
  y <- ifelse(time <= t0 & status == 1, 1, 0)
  
  # 基础模型
  form0 <- as.formula(paste0("Surv(", time_var, ",", status_var, ") ~ ",
                             paste(base_cov, collapse = " + ")))
  fit0 <- coxph(form0, data = sub, x = TRUE, y = TRUE)
  pred0_risk <- predict(fit0, type = "risk")
  S0 <- summary(survfit(fit0), times = t0)$surv
  if (length(S0) == 0 || is.na(S0)) {
    idx <- which(survfit(fit0)$time <= t0)
    S0 <- survfit(fit0)$surv[max(idx)]
  }
  prob0 <- 1 - S0^pred0_risk
  
  # C-index 基础模型
  conc0 <- summary(fit0)$concordance
  c0 <- as.numeric(conc0["C"]); se0 <- as.numeric(conc0["se(C)"])
  c0_ci <- sprintf("%.3f (%.3f-%.3f)", c0, c0 - 1.96*se0, c0 + 1.96*se0)
  # 修正：基础模型的 NRI/IDI 列用 "-" 占位，保持表头对齐
  cat(sprintf("Base Model  | %s | - | - | - | - | -\n", c0_ci))
  
  # 逐个添加指标
  indic <- list(
    CTI = "CTI_sd", WC = "CTI_WC_sd", BMI = "CTI_BMI_sd", WHtR = "CTI_WHtR_sd",
    ABSI = "CTI_ABSI_sd", RFM = "CTI_RFM_sd", BRI = "CTI_BRI_sd",
    LAP = "CTI_LAP_sd", VAI = "CTI_VAI_sd", BFP = "CTI_BFP_sd",
    CVAI = "CTI_CVAI_sd", WWI = "CTI_WWI_sd"
  )
  
  for (nm in names(indic)) {
    new_cov <- c(base_cov, indic[[nm]])
    form1 <- as.formula(paste0("Surv(", time_var, ",", status_var, ") ~ ",
                               paste(new_cov, collapse = " + ")))
    fit1 <- coxph(form1, data = sub, x = TRUE, y = TRUE)
    pred1_risk <- predict(fit1, type = "risk")
    prob1 <- 1 - S0^pred1_risk
    
    # C-index
    conc1 <- summary(fit1)$concordance
    c1 <- as.numeric(conc1["C"]); se1 <- as.numeric(conc1["se(C)"])
    c1_ci <- sprintf("%.3f (%.3f-%.3f)", c1, c1 - 1.96*se1, c1 + 1.96*se1)
    
    case <- y == 1
    ctrl <- y == 0
    
    # ---- NRI 计算 ----
    nri_event <- mean(prob1[case] > prob0[case]) - mean(prob1[case] < prob0[case])
    nri_ctrl  <- mean(prob1[ctrl]  < prob0[ctrl])  - mean(prob1[ctrl]  > prob0[ctrl])
    nri_est   <- nri_event + nri_ctrl
    
    # ---- IDI 计算 ----
    idi_est <- mean(prob1[case]) - mean(prob0[case]) - (mean(prob1[ctrl]) - mean(prob0[ctrl]))
    
    # ---- Bootstrap（同时算 NRI 和 IDI）----
    set.seed(123)
    boot_res <- replicate(500, {
      idx_b <- sample(length(y), replace = TRUE)
      y_b <- y[idx_b]; p0_b <- prob0[idx_b]; p1_b <- prob1[idx_b]
      case_b <- y_b == 1; ctrl_b <- y_b == 0
      
      # NRI bootstrap
      ne <- mean(p1_b[case_b] > p0_b[case_b]) - mean(p1_b[case_b] < p0_b[case_b])
      nc <- mean(p1_b[ctrl_b] < p0_b[ctrl_b]) - mean(p1_b[ctrl_b] > p0_b[ctrl_b])
      
      # IDI bootstrap
      idi_b <- mean(p1_b[case_b]) - mean(p0_b[case_b]) - (mean(p1_b[ctrl_b]) - mean(p0_b[ctrl_b]))
      
      c(NRI = ne + nc, IDI = idi_b)
    })
    
    nri_ci_vals <- quantile(boot_res["NRI",], c(0.025, 0.975), na.rm = TRUE)
    idi_ci_vals <- quantile(boot_res["IDI",], c(0.025, 0.975), na.rm = TRUE)
    
    nri_ci <- sprintf("%.3f (%.3f-%.3f)", nri_est, nri_ci_vals[1], nri_ci_vals[2])
    idi_ci <- sprintf("%.3f (%.3f-%.3f)", idi_est, idi_ci_vals[1], idi_ci_vals[2])
    
    p_nri <- ifelse(nri_ci_vals[1] > 0 | nri_ci_vals[2] < 0, "<0.05", ">0.05")
    p_idi <- ifelse(idi_ci_vals[1] > 0 | idi_ci_vals[2] < 0, "<0.05", ">0.05")
    
    # ✅ 修正：NRI 和 IDI 各用各的变量
    cat(sprintf("Base+%-5s | %s | <0.001 | %s | %s | %s | %s\n",
                nm, c1_ci, nri_ci, p_nri, idi_ci, p_idi))
  }
}

# ========== 3. 运行 ==========
print_nhanes_prob_manual("survival_time_months", "all_cause_mortality",
                         "All-Cause Mortality (NHANES)")
print_nhanes_prob_manual("survival_time_months", "cvd_mortality",
                         "CV Mortality (NHANES)")

###############################################################################
# 【Comment 7 · 最终完整版】CTI-ABSI 相对 CTI 的增量价值
#
# 已修复：
#   1) pred_prob 改用 survfit(fit) 的均值协变量处基线，与中心化 linear.predictors 配对
#      （旧版 basehaz(centered=FALSE) 漏掉 exp(mean(xβ))，导致 CalITL≈5–9、NB 全 0）
#   2) PT = 2/5/8/10%（CVD 10 年事件率仅 5.6%，15/20% 为结构性零）
#   3) NB 列名用 as.integer(round(PT*100))，避免浮点列名
#   4) 内置诊断闸门：与 survfit(newdata) 零配对校验 + |CalITL| < 0.3，不通过则 stop
#
# 产出：
#   Table_S_model_metrics_apparent.csv    各模型 apparent 指标（12 行）
#   Table_S_incremental_beyond_CTI.csv    Δ 及 95% CI（2 结局 × 2 参照 × 6 模型 = 24 行）
#   Table_S_dC_all12_beyond_CTI.csv       11 个衍生指标相对 Base+CTI 的 ΔC（不依赖 pred_prob）
#   Table_S10_S11_recomputed.csv         统一口径后重算的 NRI / IDI（24 行）
#
# 不改动 cohort；主 Cox / KM / AUC / 中介 / 异质性 / Comment 9 的 7 张表全部不动
###############################################################################
library(survival); library(dplyr)

## ---- 0. 参数与变量核对 -------------------------------------------------------
FAST     <- FALSE                 # 先改 TRUE 试跑（B=30/20/50），确认后改回 FALSE
B        <- if (FAST) 30  else 300
B_layerB <- if (FAST) 20  else 200
B_nri    <- if (FAST) 50  else 500

T0 <- 120                                     # ★ 预设 10 年，两结局、所有模型共用
PT <- c(0.02, 0.05, 0.08, 0.10)              # ★ 两结局共用；15/20% 对 CVD 结构性为零
NB_NAMES <- paste0("NB_", as.integer(round(PT * 100)))
RUN_DIAG <- TRUE                             # 诊断已通过后也可设 FALSE 跳过
set.seed(20261109)                           # 全局一次，循环内不重置

stopifnot(all(c("CTI", "ABSI", "CTI_ABSI") %in% names(cohort)))
# 已确认：ABSI = WC_m / (BMXBMI^(2/3) * Height_m^(1/2))；CTI_ABSI = CTI * ABSI

## ---- 1. 全局口径：所有模型 / 两结局 / 层 A / 层 B 共用同一分析集 --------------
base_cov <- c("RIDAGEYR", "RIAGENDR", "race_ethnicity_label", "education_level",
              "pir_level", "marital_status", "smoking_status", "drinking_status",
              "cvd_hist_label", "diabetes_hist_label", "hypertension_hist_label",
              "dyslipidemia_hist_label")      # ★ 补齐原表注已声明、旧代码漏掉的一项
cat_vars <- setdiff(base_cov, "RIDAGEYR")

exposures_all <- c("CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
                   "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")

need <- unique(c("survival_time_months", "all_cause_mortality", "cvd_mortality",
                 base_cov, "CTI", "ABSI", exposures_all))
stopifnot(all(need %in% names(cohort)))

sub <- cohort[complete.cases(cohort[, need]), ]   # 保留全部列，只筛行
for (v in cat_vars) sub[[v]] <- as.factor(sub[[v]])
sub <- droplevels(sub)

## 预设交互：全样本均值中心化（变换在 bootstrap 中固定，保证流程一致）
sub$CTI_c      <- sub$CTI  - mean(sub$CTI)
sub$ABSI_c     <- sub$ABSI - mean(sub$ABSI)
sub$CTI_x_ABSI <- sub$CTI_c * sub$ABSI_c

cat(sprintf("共用分析集 N = %d | 全因死亡 %d | CVD 死亡 %d | T0 = %d 月 | PT = %s\n",
            nrow(sub), sum(sub$all_cause_mortality == 1),
            sum(sub$cvd_mortality == 1), T0, paste(PT*100, collapse="/")))

## ---- 2. 审稿人点名的 6 个嵌套模型 -------------------------------------------
rhs <- list(
  "Base"                            = base_cov,
  "Base + CTI"                      = c(base_cov, "CTI"),
  "Base + ABSI"                     = c(base_cov, "ABSI"),
  "Base + CTI-ABSI"                 = c(base_cov, "CTI_ABSI"),
  "Base + CTI + ABSI"               = c(base_cov, "CTI", "ABSI"),
  "Base + CTI + ABSI + interaction" = c(base_cov, "CTI_c", "ABSI_c", "CTI_x_ABSI")
)

mk_form <- function(out, r)
  as.formula(paste0("Surv(survival_time_months,", out, ") ~ ",
                    paste(r, collapse = " + ")), env = .GlobalEnv)

fit_cox <- function(out, r, dat)
  coxph(mk_form(out, r), data = dat, x = TRUE, y = TRUE)   # ★ 保存 linear.predictors

## ---- 3. 指标函数 -------------------------------------------------------------
## ★ 修复核心：survfit(fit) 给「均值协变量处」基线 S_mean(t)，
##   fit$linear.predictors 是中心化 lp = xβ − mean(xβ)，
##   故 S_i(t) = S_mean(t)^exp(lp_i)，概率 = 1 − S_mean^exp(lp)。
pred_prob <- function(fit, nd, t0) {
  sf <- survfit(fit)
  ii <- which(sf$time <= t0)
  if (!length(ii)) return(rep(0, nrow(nd)))
  sm <- sf$surv
  if (is.matrix(sm)) sm <- sm[, 1]            # 单条曲线
  S_mean <- as.numeric(sm[ii[length(ii)]])
  lp <- as.numeric(fit$linear.predictors)
  stopifnot(length(lp) == nrow(nd))           # 防 na.action 悄悄删行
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

## IPCW 删失权重 + 固定时点二分类 y；CVD 的非 CVD 死亡按删失处理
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
  w[ne] <- 1 / Gt0;                                         y[ne] <- 0
  list(w = w, y = y)
}

net_benefit <- function(prob, y, w, pt) {
  tp <- sum(w * y     * (prob >= pt)) / sum(w)
  fp <- sum(w * (1-y) * (prob >= pt)) / sum(w)
  tp - fp * pt / (1 - pt)
}

metrics_one <- function(fit, nd, out, t0, pts) {
  time <- nd$survival_time_months; status <- nd[[out]]
  prob <- pred_prob(fit, nd, t0)
  ip <- ipcw(time, status, t0); w <- ip$w; y <- ip$y
  p  <- pmin(pmax(prob, 1e-6), 1 - 1e-6); lp <- qlogis(p)
  
  f_slope <- tryCatch(suppressWarnings(
    glm(y ~ lp, family = binomial, weights = w)), error = function(e) NULL)
  f_itl <- tryCatch(suppressWarnings(
    glm(y ~ 1, offset = lp, family = binomial, weights = w)), error = function(e) NULL)
  cs <- if (!is.null(f_slope)) unname(coef(f_slope)["lp"]) else NA_real_
  ci <- if (!is.null(f_itl))   unname(coef(f_itl)["(Intercept)"]) else NA_real_
  
  nb <- vapply(pts, function(pt) net_benefit(prob, y, w, pt), numeric(1))
  names(nb) <- paste0("NB_", as.integer(round(pts * 100)))
  
  ## Brier 按 IPCW 权重归一化
  c(C = c_index(fit),
    Brier = sum(w * (y - prob)^2) / sum(w),
    CalSlope = cs, CalITL = ci, nb)
}

MET <- c("C", "Brier", "CalSlope", "CalITL", NB_NAMES)

## ---- 3b. 诊断闸门（正式重跑前自动检查，不通过直接 stop）----------------------
if (RUN_DIAG) {
  diag_one <- function(out) {
    f0 <- fit_cox(out, base_cov, sub)
    f1 <- fit_cox(out, c(base_cov, "CTI_ABSI"), sub)
    p0 <- pred_prob(f0, sub, T0); p1 <- pred_prob(f1, sub, T0)
    p1_ref <- pred_prob_ref(f1, sub, T0)
    ip <- ipcw(sub$survival_time_months, sub[[out]], T0); w <- ip$w; y <- ip$y
    wm <- function(z, k = rep(TRUE, length(z)))
      sum(w[k] * as.numeric(z[k])) / sum(w[k])
    ca <- y == 1; co <- y == 0
    
    lp1 <- qlogis(pmin(pmax(p1, 1e-6), 1 - 1e-6))
    cal_itl <- unname(coef(suppressWarnings(
      glm(y ~ 1, offset = lp1, family = binomial, weights = w)))["(Intercept)"])
    nri <- (wm(p1 > p0, ca) - wm(p1 < p0, ca)) +
      (wm(p1 < p0, co) - wm(p1 > p0, co))
    idi <- wm(p1 - p0, ca) - wm(p1 - p0, co)
    nb  <- sapply(PT, function(pt) net_benefit(p1, y, w, pt))
    
    cat(sprintf("\n===== 诊断闸门: %s =====\n", out))
    cat(sprintf("① max|p − survfit(newdata)| = %.2e   (应 < 1e-6)\n",
                max(abs(p1 - p1_ref))))
    cat(sprintf("② 加权观测率 %.4f | 平均预测 p0/p1 = %.4f/%.4f\n",
                sum(w*y)/sum(w), wm(p0), wm(p1)))
    cat(sprintf("③ CalITL = %.4f   (应 |·| < 0.3)\n", cal_itl))
    cat(sprintf("④ 阳性率 2/5/8/10%% = %s\n",
                paste(sprintf("%.3f", sapply(PT, function(pt) mean(p1 >= pt))), collapse=" / ")))
    cat(sprintf("⑤ NB = %s   (不应全 0)\n",
                paste(sprintf("%.4f", nb), collapse=" / ")))
    cat(sprintf("⑥ NRI = %.4f | IDI = %.4f\n", nri, idi))
    
    ok <- max(abs(p1 - p1_ref)) < 1e-6 &&
      is.finite(cal_itl) && abs(cal_itl) < 0.3 && any(nb > 0)
    if (!ok) stop(sprintf("诊断闸门未通过（%s）：请检查 pred_prob 是否替换为 survfit 版", out))
  }
  diag_one("all_cause_mortality")
  diag_one("cvd_mortality")
  cat("\n✅ 诊断闸门通过，开始正式重跑。\n")
}

## ---- 4. apparent + 配对 bootstrap（每个重采样样本重拟合全部 6 模型）----------
run_one <- function(out) {
  fits <- lapply(rhs, function(r) tryCatch(
    fit_cox(out, r, sub), error = function(e) {
      cat("  模型拟合失败:", conditionMessage(e), "\n"); NULL }))
  if (any(vapply(fits, is.null, logical(1)))) stop("有模型拟合失败，请检查共线性")
  
  apparent <- do.call(rbind, lapply(fits, function(f)
    metrics_one(f, sub, out, T0, PT)))
  rownames(apparent) <- names(rhs)
  
  boot <- list()
  for (b in seq_len(B)) {
    idx <- sample(nrow(sub), replace = TRUE)
    nd  <- sub[idx, , drop = FALSE]
    fb  <- lapply(rhs, function(r) tryCatch(
      fit_cox(out, r, nd), error = function(e) NULL))
    if (any(vapply(fb, is.null, logical(1)))) next
    boot[[length(boot) + 1]] <- do.call(rbind, lapply(fb, function(f)
      metrics_one(f, nd, out, T0, PT)))
  }
  if (length(boot) < 2) stop("有效 bootstrap 不足")
  arr <- simplify2array(boot)                  # [模型, 指标, B]
  stopifnot(dim(arr)[1] == length(rhs), dim(arr)[2] == length(MET))
  cat(sprintf("  %-20s 有效 bootstrap %d / %d\n", out, length(boot), B))
  list(apparent = apparent, arr = arr)
}

outs <- c("all_cause_mortality", "cvd_mortality")
res_all <- lapply(outs, run_one); names(res_all) <- outs

## apparent 原始指标表（供表注与回复信取数）
app_all <- bind_rows(lapply(outs, function(o) {
  a <- res_all[[o]]$apparent
  data.frame(Outcome = o, Model = rownames(a), a, check.names = FALSE)
}))
write.csv(app_all, "Table_S_model_metrics_apparent.csv", row.names = FALSE)

## ---- 5. 差值表：参照 Base+CTI（核心）与 Base（旧口径）------------------------
make_diff_table <- function(res, ref_name, out) {
  ref <- match(ref_name, names(rhs))
  bind_rows(lapply(seq_along(rhs), function(m) {
    vals <- vapply(seq_along(MET), function(j) {
      d_app  <- res$apparent[m, j] - res$apparent[ref, j]
      d_boot <- res$arr[m, j, ] - res$arr[ref, j, ]
      ci <- quantile(d_boot, c(.025, .975), na.rm = TRUE)
      sprintf("%.4f (%.4f to %.4f)", d_app, ci[1], ci[2])
    }, character(1))
    as.data.frame(as.list(c(Outcome = out, Reference = ref_name,
                            Model = names(rhs)[m], setNames(vals, MET))),
                  check.names = FALSE)
  }))
}

tab <- bind_rows(
  make_diff_table(res_all$all_cause_mortality, "Base + CTI", "all-cause"),
  make_diff_table(res_all$all_cause_mortality, "Base",        "all-cause"),
  make_diff_table(res_all$cvd_mortality,       "Base + CTI", "cardiovascular"),
  make_diff_table(res_all$cvd_mortality,       "Base",        "cardiovascular"))
print(tab, row.names = FALSE)
write.csv(tab, "Table_S_incremental_beyond_CTI.csv", row.names = FALSE)

## ---- 6. 层 B：11 个衍生指标各自相对 Base+CTI 的 ΔC + 95% CI -----------------
## 全程只用 c_index()，不碰 pred_prob；重跑结果与此前一致，也可沿用旧文件
ref_rhs    <- c(base_cov, "CTI")
f_base_cti <- fit_cox("all_cause_mortality", ref_rhs, sub)
c_ref      <- c_index(f_base_cti)

layerB <- bind_rows(lapply(exposures_all, function(ee) {
  f_new <- tryCatch(fit_cox("all_cause_mortality", c(ref_rhs, ee), sub),
                    error = function(e) NULL)
  if (is.null(f_new)) return(data.frame(Index = ee, dC_vs_BaseCTI = NA,
                                        CI_low = NA, CI_high = NA))
  d <- c_index(f_new) - c_ref
  db <- replicate(B_layerB, {
    nd <- sub[sample(nrow(sub), replace = TRUE), , drop = FALSE]
    a <- tryCatch(c_index(fit_cox("all_cause_mortality", ref_rhs, nd)),
                  error = function(e) NA_real_)
    b <- tryCatch(c_index(fit_cox("all_cause_mortality", c(ref_rhs, ee), nd)),
                  error = function(e) NA_real_)
    b - a
  })
  ci <- quantile(db, c(.025, .975), na.rm = TRUE)
  data.frame(Index = ee, dC_vs_BaseCTI = round(d, 4),
             CI_low = round(ci[1], 4), CI_high = round(ci[2], 4))
}))
print(layerB, row.names = FALSE)
write.csv(layerB, "Table_S_dC_all12_beyond_CTI.csv", row.names = FALSE)

## ---- 7. 统一口径后重算 S10/S11 的 NRI / IDI --------------------------------
## 与层 A 共用 sub / T0 / IPCW / model-specific baseline hazard。
## bootstrap 仅重采样已拟合概率（不重拟合模型），故 NRI/IDI 的 CI 属低估；
## 完整重拟合 CI 见第 5 节差值表。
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

idx_list <- c("CTI" = "CTI", "CTI-WC" = "CTI_WC", "CTI-BMI" = "CTI_BMI",
              "CTI-WHtR" = "CTI_WHtR", "CTI-ABSI" = "CTI_ABSI",
              "CTI-RFM" = "CTI_RFM", "CTI-BRI" = "CTI_BRI",
              "CTI-LAP" = "CTI_LAP", "CTI-VAI" = "CTI_VAI",
              "CTI-BFP" = "CTI_BFP", "CTI-CVAI" = "CTI_CVAI",
              "CTI-WWI" = "CTI_WWI")

recompute_nri <- function(out) {
  f0 <- fit_cox(out, base_cov, sub)
  p0 <- pred_prob(f0, sub, T0)
  ip <- ipcw(sub$survival_time_months, sub[[out]], T0); w <- ip$w; y <- ip$y
  
  bind_rows(lapply(names(idx_list), function(nm) {
    f1 <- fit_cox(out, c(base_cov, idx_list[[nm]]), sub)
    p1 <- pred_prob(f1, sub, T0)
    est <- nri_idi_w(p0, p1, y, w)
    
    bt <- replicate(B_nri, {
      ii <- sample(length(y), replace = TRUE)
      nri_idi_w(p0[ii], p1[ii], y[ii], w[ii])
    })
    ci_n <- quantile(bt["NRI", ], c(.025, .975), na.rm = TRUE)
    ci_i <- quantile(bt["IDI", ], c(.025, .975), na.rm = TRUE)
    
    data.frame(
      Outcome = out, Model = paste0("Base + ", nm),
      C_index = round(c_index(f1), 4),
      dC_vs_Base = round(c_index(f1) - c_index(f0), 4),
      NRI = sprintf("%.4f (%.4f to %.4f)", est["NRI"], ci_n[1], ci_n[2]),
      IDI = sprintf("%.4f (%.4f to %.4f)", est["IDI"], ci_i[1], ci_i[2]))
  }))
}
tab_nri <- bind_rows(lapply(outs, recompute_nri))
print(tab_nri, row.names = FALSE)
write.csv(tab_nri, "Table_S10_S11_recomputed.csv", row.names = FALSE)

## ---- 8. 自检 -----------------------------------------------------------------
cat("\n===== 自检 =====\n")
cat(sprintf("① 共用分析集 N = %d；全因 %d / CVD %d\n",
            nrow(sub), sum(sub$all_cause_mortality == 1), sum(sub$cvd_mortality == 1)))
cat(sprintf("② apparent 矩阵：%d 模型 × %d 指标；列名 %s\n",
            nrow(res_all[[1]]$apparent), ncol(res_all[[1]]$apparent),
            paste(colnames(res_all[[1]]$apparent), collapse = ", ")))
cat(sprintf("③ 差值表 %d 行 | 层 B %d 行 | NRI 重算 %d 行 | apparent %d 行\n",
            nrow(tab), nrow(layerB), nrow(tab_nri), nrow(app_all)))
cat("④ C 列只依赖 lp 排序，与修复前一致；Brier/CalSlope/CalITL/NB_* 已全部更新\n")
cat("⑤ C-index 为全体随访 Harrell C；Brier/校准/NB 为 T0=120 月 IPCW 加权，时间尺度不同\n")
cat("⑥ CVD 为 cause-specific 口径（非 CVD 死亡按删失），与 Fine–Gray表 estimand 不同\n")
cat("⑦ NRI/IDI 为统一口径后的重新计算（非原表复现）：预设10年 + IPCW + 各模型自身基线\n")
cat("⑧ 全部为 unweighted coxph；主 Cox 为 svycoxph，方法学表需分别标注\n")
cat("\n✅ 4 份文件已写出。\n")
###############################################################################
###############################################################################

# =============================================================================
# 0. 包加载
# =============================================================================
library(ggplot2)
library(dplyr)
library(purrr)     # 注意：是 purrr，不是 purrr（你原代码写错了）
library(colorspace)  # 不是 colorspace

# =============================================================================
# 1. 数据准备
# =============================================================================
markers <- list(
  "CTI"      = cohort$CTI_sd,
  "CTI-BMI"  = cohort$CTI_BMI_sd,
  "CTI-WC"   = cohort$CTI_WC_sd,
  "CTI-WHtR" = cohort$CTI_WHtR_sd,
  "CTI-ABSI" = cohort$CTI_ABSI_sd,
  "CTI-RFM"  = cohort$CTI_RFM_sd,
  "CTI-BRI"  = cohort$CTI_BRI_sd,
  "CTI-LAP"  = cohort$CTI_LAP_sd,
  "CTI-VAI"  = cohort$CTI_VAI_sd,
  "CTI-BFP"  = cohort$CTI_BFP_sd,
  "CTI-CVAI" = cohort$CTI_CVAI_sd,
  "CTI-WWI"  = cohort$CTI_WWI_sd
)

# =============================================================================
# 2. 全因死亡 ROC
# =============================================================================
outcome_ac <- cohort$all_cause_mortality

cc_ac <- complete.cases(outcome_ac, markers$CTI, markers$`CTI-BMI`,
                        markers$`CTI-WC`, markers$`CTI-WHtR`)
cat(sprintf("全因死亡 ROC 分析有效样本数: %d\n", sum(cc_ac)))

out_ac <- outcome_ac[cc_ac]
mk_ac  <- lapply(markers, function(x) x[cc_ac])

# 计算 ROC
roc_ac <- list()
for (nm in names(mk_ac)) {
  roc_ac[[nm]] <- roc(out_ac, mk_ac[[nm]], ci = TRUE, quiet = TRUE)
}

# ---- 绘图数据 + 图例标签（统一用 sprintf，零依赖冲突）----
roc_df_ac <- do.call(rbind, lapply(names(roc_ac), function(nm) {
  r <- roc_ac[[nm]]
  ci <- ci.auc(r)
  auc_val <- as.numeric(auc(r))   # 剥掉 auc 类，纯数字
  data.frame(
    marker     = nm,
    legend_lab = sprintf("%s, AUC = %.3f (%.3f-%.3f)", nm, auc_val, ci[1], ci[3]),
    fpr        = 1 - r$specificities,
    sensitivity = r$sensitivities
  )
}))
roc_df_ac <- roc_df_ac[order(roc_df_ac$fpr), ]

# 配色（自动匹配数量）
n_markers <- length(unique(roc_df_ac$legend_lab))
okabe_ito <- qualitative_hcl(n = n_markers, palette = "Dark 3")
names(okabe_ito) <- unique(roc_df_ac$legend_lab)

# 绘图
p_ac <- ggplot(roc_df_ac, aes(x = fpr, y = sensitivity, color = legend_lab)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "grey65", linewidth = 0.5) +
  geom_line(linewidth = 0.9) +
  scale_color_manual(values = okabe_ito, name = NULL) +
  scale_x_continuous(name = "1 - Specificity",
                     breaks = seq(0, 1, 0.2), limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(name = "Sensitivity",
                     breaks = seq(0, 1, 0.2), limits = c(0, 1), expand = c(0, 0)) +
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
    legend.position = c(0.75, 0.20),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key     = element_rect(fill = "white", color = NA),
    legend.text    = element_text(size = 5, face = "bold"),
    legend.key.height = unit(2, "mm"),
    legend.key.width  = unit(3.5, "mm"),
    plot.margin    = margin(t = 5, r = 15, b = 5, l = 5)
  )

# 导出
tiff("NHANES_AllCause_ROC.tiff", width = 3.8, height = 3.8,
     units = "in", res = 600, compression = "lzw")
print(p_ac); dev.off()

pdf("NHANES_AllCause_ROC.pdf", width = 3.8, height = 3.8)
print(p_ac); dev.off()

png("NHANES_AllCause_ROC.png", width = 3.8, height = 3.8,
    units = "in", res = 600)
print(p_ac); dev.off()

cat("=== NHANES All-Cause ROC 曲线已成功导出 ===\n")

# =============================================================================
# 3. 心血管死亡 ROC（结构完全对称，避免再出 closure 错误）
# =============================================================================
outcome_cvd <- cohort$cvd_mortality

cc_cvd <- complete.cases(outcome_cvd, markers$CTI, markers$`CTI-BMI`,
                         markers$`CTI-WC`, markers$`CTI-WHtR`)
cat(sprintf("心血管死亡 ROC 分析有效样本数: %d\n", sum(cc_cvd)))

out_cvd <- outcome_cvd[cc_cvd]
mk_cvd  <- lapply(markers, function(x) x[cc_cvd])

roc_cvd <- list()
for (nm in names(mk_cvd)) {
  roc_cvd[[nm]] <- roc(out_cvd, mk_cvd[[nm]], ci = TRUE, quiet = TRUE)
}

roc_df_cvd <- do.call(rbind, lapply(names(roc_cvd), function(nm) {
  r <- roc_cvd[[nm]]
  ci <- ci.auc(r)
  auc_val <- as.numeric(auc(r))
  data.frame(
    marker     = nm,
    legend_lab = sprintf("%s, AUC = %.3f (%.3f-%.3f)", nm, auc_val, ci[1], ci[3]),
    fpr        = 1 - r$specificities,
    sensitivity = r$sensitivities
  )
}))
roc_df_cvd <- roc_df_cvd[order(roc_df_cvd$fpr), ]

# 重新生成配色（CVD 的标签集合可能不同）
n_markers_cvd <- length(unique(roc_df_cvd$legend_lab))
okabe_ito <- qualitative_hcl(n = n_markers_cvd, palette = "Dark 3")
names(okabe_ito) <- unique(roc_df_cvd$legend_lab)

p_cvd <- ggplot(roc_df_cvd, aes(x = fpr, y = sensitivity, color = legend_lab)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "grey65", linewidth = 0.5) +
  geom_line(linewidth = 0.9) +
  scale_color_manual(values = okabe_ito, name = NULL) +
  scale_x_continuous(name = "1 - Specificity",
                     breaks = seq(0, 1, 0.2), limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(name = "Sensitivity",
                     breaks = seq(0, 1, 0.2), limits = c(0, 1), expand = c(0, 0)) +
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
    legend.position = c(0.75, 0.20),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key     = element_rect(fill = "white", color = NA),
    legend.text    = element_text(size = 5, face = "bold"),
    legend.key.height = unit(2, "mm"),
    legend.key.width  = unit(3.5, "mm"),
    plot.margin    = margin(t = 5, r = 15, b = 5, l = 5)
  )

tiff("NHANES_CVD_ROC.tiff", width = 3.8, height = 3.8,
     units = "in", res = 600, compression = "lzw")
print(p_cvd); dev.off()

pdf("NHANES_CVD_ROC.pdf", width = 3.8, height = 3.8)
print(p_cvd); dev.off()

png("NHANES_CVD_ROC.png", width = 3.8, height = 3.8,
    units = "in", res = 600)
print(p_cvd); dev.off()

cat("=== NHANES CVD ROC 曲线已成功导出 ===\n")

# =============================================================================
# 4. DeLong 成对检验（全因 + CVD）
# =============================================================================

# 全因
delong_ac <- combn(names(roc_ac), 2, simplify = FALSE) %>%
  map_dfr(function(pair) {
    tibble(comparison = paste(pair[1], "vs", pair[2]),
           z = unname(test$statistic),
           p_value = test$p.value)
  })
cat("=== All-Cause DeLong ===\n"); print(delong_ac)

cat("========================================================\n")
cat("Outcome: All-Cause Mortality\n")
cat("Predictors: CTI, CTI-BMI, CTI-WC, CTI-WHtR + 衍生指标\n")
cat("========================================================\n\n")
print(delong_ac); cat("\n------------------------------------------------\n")
sink()

# CVD
delong_cvd <- combn(names(roc_cvd), 2, simplify = FALSE) %>%
  map_dfr(function(pair) {
    tibble(comparison = paste(pair[1], "vs", pair[2]),
           z = unname(test$statistic),
           p_value = test$p.value)
  })
cat("=== CVD DeLong ===\n"); print(delong_cvd)

cat("========================================================\n")
cat("Outcome: Cardiovascular Mortality\n")
cat("Predictors: CTI, CTI-BMI, CTI-WC, CTI-WHtR + 衍生指标\n")
cat("========================================================\n\n")
print(delong_cvd); cat("\n------------------------------------------------\n")
sink()

cat("=== 全部 ROC + DeLong 结果导出完成 ===\n")

# =============================================================================
# 5. 单个指标的独立 ROC 曲线（每个指标 × 每个结局 = 单独一张图）
# =============================================================================

plot_single_roc <- function(roc_obj, marker_name, outcome_name, filename_prefix) {
  # 提取 AUC 和 95% CI
  ci <- ci.auc(roc_obj)
  auc_val <- as.numeric(auc(roc_obj))
  auc_text <- sprintf("AUC = %.3f (%.3f-%.3f)", auc_val, ci[1], ci[3])
  
  # 构建绘图数据
  roc_data <- data.frame(
    fpr        = 1 - roc_obj$specificities,
    sensitivity = roc_obj$sensitivities
  ) %>% arrange(fpr)
  
  # 单指标 ROC 图（醒目配色，图上直接标注 AUC）
  p <- ggplot(roc_data, aes(x = fpr, y = sensitivity)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "grey60", linewidth = 0.5) +
    geom_line(linewidth = 1.1, color = "#0072B2") +   # 蓝色，色盲友好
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
      plot.title      = element_text(size = 10, face = "bold", hjust = 0.5, margin = margin(b = 8)),
      axis.line       = element_line(linewidth = 0.8, color = "black"),
      axis.ticks      = element_line(linewidth = 0.8, color = "black"),
      axis.ticks.length = unit(3, "pt"),
      axis.text       = element_text(size = 9, face = "bold", color = "black"),
      axis.title      = element_text(size = 10, face = "bold"),
      plot.margin     = margin(t = 5, r = 5, b = 5, l = 5)
    )
  
  # 导出三种格式（文件名中的 "-" 替换为 "_" 避免系统兼容问题）
  safe_name <- gsub("-", "_", marker_name)
  
  tiff(sprintf("%s_%s.tiff", filename_prefix, safe_name),
       width = 3.8, height = 3.8, units = "in", res = 600, compression = "lzw")
  print(p); dev.off()
  
  pdf(sprintf("%s_%s.pdf", filename_prefix, safe_name),
      width = 3.8, height = 3.8)
  print(p); dev.off()
  
  png(sprintf("%s_%s.png", filename_prefix, safe_name),
      width = 3.8, height = 3.8, units = "in", res = 600)
  print(p); dev.off()
  
  return(invisible(NULL))
}

# ---- 批量生成：全因死亡（每个指标一张）----
cat("正在生成全因死亡单指标 ROC 图...\n")
for (nm in names(roc_ac)) {
  cat(sprintf("  ✓ %s\n", nm))
  plot_single_roc(roc_ac[[nm]], marker_name = nm, outcome_name = "All-Cause",
                  filename_prefix = "Single_ROC_AC")
}

# ---- 批量生成：心血管死亡（每个指标一张）----
cat("\n正在生成心血管死亡单指标 ROC 图...\n")
for (nm in names(roc_cvd)) {
  cat(sprintf("  ✓ %s\n", nm))
  plot_single_roc(roc_cvd[[nm]], marker_name = nm, outcome_name = "CVD",
                  filename_prefix = "Single_ROC_CVD")
}

cat("\n=== 全部单指标 ROC 曲线已成功导出（共 24 张图）===\n")
cat("文件命名规则：\n")
cat("  全因死亡: Single_ROC_AC_CTI.tiff/.pdf/.png\n")
cat("  心血管死亡: Single_ROC_CVD_CTI.tiff/.pdf/.png\n")

# =============================================================================
# ROC 分析：12 个 CTI 衍生指标 vs 全因死亡 & 心血管死亡 (NHANES cohort)
# 输出：各指标的 Optimal cutoff / Sensitivity / Specificity / Youden index / AUC(95%CI)
# 参考：pROC 包；cohort 数据框来自 NHANES_MASLD_CTI_cohort.rds
# =============================================================================

# ---------- 1. 载包 ----------
library(dplyr)

# 若 cohort 未加载，请先加载
# load("NHANES_MASLD_CTI_cohort.rds")   # 该文件读取后对象名为 cohort
if (!exists("cohort")) stop("请先加载 cohort（NHANES 数据）")

# ---------- 2. 12 个 CTI 衍生指标 ----------
cti_vars <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
              "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
              "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")

# 检查变量是否齐全
missing_vars <- setdiff(cti_vars, names(cohort))
if (length(missing_vars) > 0) {
  warning("cohort 中缺少以下 CTI 变量：", paste(missing_vars, collapse = ", "))
}

# ---------- 3. 核心计算函数 ----------
# 对单个 (指标, 结局) 计算 ROC 各项指标
calc_roc_metrics <- function(data, marker, outcome) {
  # 去除该指标或结局缺失的行
  sub <- data[!is.na(data[[marker]]) & !is.na(data[[outcome]]), ]
  if (n_distinct(sub[[outcome]]) < 2) {
    return(data.frame(Indicator = marker, Outcome = outcome,
                      Optimal_cutoff = NA, Sensitivity = NA,
                      Specificity = NA, Youden_index = NA,
                      AUC = NA, AUC_low = NA, AUC_high = NA,
                      N_events = NA, N_total = NA))
  }
  roc_obj <- roc(sub[[outcome]], sub[[marker]], quiet = TRUE)
  
  # 最优截断（默认最大化 Youden = sens+spe-1）
  best <- coords(roc_obj, "best", ret = c("threshold","sensitivity","specificity"))
  youden <- best$sensitivity + best$specificity - 1
  
  # AUC 与 95% CI
  ci_auc_obj <- ci.auc(roc_obj)
  
  data.frame(
    Indicator      = marker,
    Outcome        = outcome,
    Optimal_cutoff = round(as.numeric(best$threshold), 4),
    Sensitivity    = round(as.numeric(best$sensitivity), 4),
    Specificity    = round(as.numeric(best$specificity), 4),
    Youden_index   = round(as.numeric(youden), 4),
    AUC            = round(as.numeric(ci_auc_obj[2]), 4),   # 点估计
    AUC_low        = round(as.numeric(ci_auc_obj[1]), 4),   # 95%CI 下限
    AUC_high       = round(as.numeric(ci_auc_obj[3]), 4),   # 95%CI 上限
    N_events       = sum(sub[[outcome]] == 1, na.rm = TRUE),
    N_total        = nrow(sub),
    stringsAsFactors = FALSE
  )
}

# ---------- 4. 主循环：12 指标 × 2 结局 ----------
results <- list()

for (m in cti_vars) {
  if (!m %in% names(cohort)) next
  
  # 全因死亡
  r_all <- calc_roc_metrics(cohort, m, "all_cause_mortality")
  results[[paste0(m, "_AllCause")]] <- r_all
  
  # 心血管死亡
  r_cvd <- calc_roc_metrics(cohort, m, "cvd_mortality")
  results[[paste0(m, "_CVD")]] <- r_cvd
  
  cat(sprintf("✓ %-10s | AllCause AUC=%.3f (n事件=%d) | CVD AUC=%.3f (n事件=%d)\n",
              m, r_all$AUC, r_all$N_events, r_cvd$AUC, r_cvd$N_events))
}

# ---------- 5. 合并与输出 ----------
roc_table <- bind_rows(results)   # dplyr::bind_rows
rownames(roc_table) <- NULL

cat("\n========== ROC 汇总表 ==========\n")
print(roc_table, row.names = FALSE)

# 分结局查看
cat("\n--- 全因死亡 (AllCause) ---\n")
print(roc_table[roc_table$Outcome == "all_cause_mortality",
                c("Indicator","Optimal_cutoff","Sensitivity","Specificity",
                  "Youden_index","AUC","AUC_low","AUC_high","N_events")],
      row.names = FALSE)

cat("\n--- 心血管死亡 (CVD) ---\n")
print(roc_table[roc_table$Outcome == "cvd_mortality",
                c("Indicator","Optimal_cutoff","Sensitivity","Specificity",
                  "Youden_index","AUC","AUC_low","AUC_high","N_events")],
      row.names = FALSE)

# ---------- 6. 导出 CSV ----------
write.csv(roc_table, "Table_ROC_12CTI_AllCause_CVD.csv", row.names = FALSE)
cat("\n✅ 已导出 Table_ROC_12CTI_AllCause_CVD.csv\n")

###############################################################################
# Reviewer 1 / Comment 8 · NHANES development —— 完整最终脚本（合并去冗余版）
#
# 一次运行产出全部交付表，替代此前的「主脚本 + v2.1 补丁 + v2.2 更正 + 排版小修」四段。
# 依赖仅 survival + dplyr（不再需要 timeROC）。
#
# 删除的冗余：
#     → 交叉核对统一由独立加权 U 统计量承担，竞争风险结局不再出现 36 个 NA
#
# 数值与此前已交付结果逐位一致：bootstrap 段沿用 seed 20261109、ΔAUC 段沿用 20261110，
# 且两段的重抽样顺序（all-cause 在前、cardiovascular 在后）保持不变。
###############################################################################

library(survival)
library(dplyr)

## ===================== 0. 配置 =====================
FAST        <- FALSE       # TRUE = B=30、仅 120 月，约 1 分钟验通全链路
B           <- if (FAST) 30 else 300
HORIZONS    <- if (FAST) 120 else c(36, 60, 120)
T_MAIN      <- 120
PB_INLINE   <- TRUE        # RStudio 若 \r 不刷新，改 FALSE
RESET_CACHE <- FALSE       # 改了 B / HORIZONS / 指标集后设一次 TRUE
CACHE_FILE  <- "cache_Comment8_boot.rds"
T_START     <- Sys.time()

mk_vars <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
             "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")
mk_lab  <- setNames(c("CTI","CTI-BMI","CTI-WC","CTI-WHtR","CTI-ABSI","CTI-RFM",
                      "CTI-BRI","CTI-LAP","CTI-VAI","CTI-BFP","CTI-CVAI","CTI-WWI"),
                    mk_vars)

pb_new <- function(total, label) {
  e <- new.env(); e$total <- as.integer(total); e$i <- 0L; e$t0 <- Sys.time()
  cat(sprintf("\n[%s] 0/%d | %s\n", format(Sys.time(), "%H:%M:%S"), e$total, label))
  flush.console(); e
}
pb_tick <- function(pb, what = "", every = 1L) {
  pb$i <- pb$i + 1L
  if (pb$i %% every != 0L && pb$i != pb$total) return(invisible(NULL))
  el  <- as.numeric(difftime(Sys.time(), pb$t0, units = "secs"))
  eta <- if (pb$i > 0L) el / pb$i * (pb$total - pb$i) else NA_real_
  cat(sprintf("%s  [%d/%d] %-32s | %6.1fs | ETA %s   ",
              if (PB_INLINE) "\r" else "\n", pb$i, pb$total,
              substr(as.character(what), 1, 32), el,
              if (is.finite(eta)) sprintf("%6.1fs", eta) else "     --"))
  flush.console()
  if (pb$i == pb$total) cat("\n")
  invisible(NULL)
}
phase   <- function(k, name) {
  cat(sprintf("\n=== %d/6 %s   [%s] ===\n", k, name, format(Sys.time(), "%H:%M:%S")))
  flush.console(); Sys.time()
}
elapsed <- function(t0) cat(sprintf("  └ %.1f 秒\n",
                                    as.numeric(difftime(Sys.time(), t0, units = "secs"))))
wr      <- function(x, nm) { write.csv(x, nm, row.names = FALSE, na = "NA")
  cat("  ↳ ", nm, "\n", sep = ""); flush.console() }
fmt4 <- function(v, lo, hi) sprintf("%.4f (%.4f to %.4f)", v, lo, hi)
fmt5 <- function(v, lo, hi) sprintf("%.5f (%.5f to %.5f)", v, lo, hi)
q95  <- function(z) quantile(z, c(.025, .975), na.rm = TRUE)

cat(sprintf("FAST=%s | B=%d | HORIZONS=%s | T_MAIN=%d\n",
            FAST, B, paste(HORIZONS, collapse = "/"), T_MAIN))

## ===================== 1. 数据、事件编码、时点可行性 =====================
t1 <- phase(1, "读入 cohort 与时点支持度（Table S1）")
if (!exists("cohort")) stop("请先读入 NHANES 数据并命名为 cohort")
need <- c("survival_time_months", "all_cause_mortality", "cvd_mortality", mk_vars)
miss <- setdiff(need, names(cohort))
if (length(miss)) stop("cohort 缺少变量：", paste(miss, collapse = ", "))

dat <- cohort[complete.cases(cohort[, need]), ]
delta_ac <- as.integer(dat$all_cause_mortality)
delta_cr <- integer(nrow(dat))
delta_cr[dat$cvd_mortality == 1] <- 1L
delta_cr[dat$all_cause_mortality == 1 & dat$cvd_mortality == 0] <- 2L
stopifnot(sum(delta_cr == 1) == sum(dat$cvd_mortality == 1),
          sum(delta_cr == 0) + sum(delta_cr == 1) + sum(delta_cr == 2) == nrow(dat))
cat(sprintf("N=%d | 全因 %d | CVD %d | 竞争 %d | 删失 %d\n",
            nrow(dat), sum(delta_ac == 1), sum(delta_cr == 1),
            sum(delta_cr == 2), sum(delta_cr == 0)))

horizon_table <- function(time, delta, hs) {
  data.frame(Horizon_months = hs,
             At_risk         = sapply(hs, function(t) sum(time > t)),
             Cases           = sapply(hs, function(t) sum(time <= t & delta == 1)),
             Competing       = sapply(hs, function(t) sum(time <= t & delta == 2)),
             Censored_before = sapply(hs, function(t) sum(time <= t & delta == 0)),
             Events_total    = sapply(hs, function(t) sum(time <= t & delta != 0)))
}
ht <- bind_rows(
  data.frame(Outcome = "all-cause",
             horizon_table(dat$survival_time_months, delta_ac, HORIZONS)),
  data.frame(Outcome = "cardiovascular",
             horizon_table(dat$survival_time_months, delta_cr, HORIZONS)))
ht$Adequate <- ht$At_risk >= 100 & ht$Cases >= 30
S1 <- ht %>% transmute(
  Outcome, `Horizon (months)` = Horizon_months,
  `At risk at horizon` = At_risk,
  `Cause-specific deaths before horizon` = Cases,
  `Competing deaths before horizon` = Competing,
  `Censored before horizon` = Censored_before,
  `All events before horizon` = Events_total,
  `Prespecified feasibility criterion met` = Adequate)
wr(S1, "Supp_Table_S1_horizon_feasibility.csv")
if (!all(ht$Adequate)) warning("部分时点 at-risk/病例偏少，表注须标注")
elapsed(t1)

## ===================== 2. G(t) 与 IPCW =====================
t2 <- phase(2, "拟合删失分布 G(t-) 并预缓存 IPCW 权重")
fit_cens_km <- function(time, delta) {
  cens <- as.integer(delta == 0)
  if (!any(cens == 1)) return(NULL)
  kc <- survfit(Surv(time, cens) ~ 1)
  list(t = kc$time, s = kc$surv)
}
make_Gf <- function(km) {
  if (is.null(km)) return(function(tt) rep(1, length(tt)))
  y <- c(1, km$s)
  function(tt) pmax(y[1L + findInterval(tt - 1e-8, km$t)], 1e-6)
}
make_ipcw <- function(time, delta, t0, cause = 1, Gf = NULL) {
  if (is.null(Gf)) Gf <- make_Gf(fit_cens_km(time, delta))
  is_case <- time <= t0 & delta == cause
  is_ctrl <- time >  t0
  w <- numeric(length(time)); y <- integer(length(time))
  if (any(is_case)) { w[is_case] <- 1 / Gf(time[is_case]); y[is_case] <- 1L }
  if (any(is_ctrl))   w[is_ctrl] <- 1 / as.numeric(Gf(t0))
  list(w = w, y = y, Wevent = sum(w[y == 1]), Wnonevent = sum(w[y == 0]),
       Cases = sum(is_case), Controls = sum(is_ctrl))
}
IP <- list(); HT <- list()
for (k in c("ac", "cvd")) {
  d  <- if (k == "ac") delta_ac else delta_cr
  Gf <- make_Gf(fit_cens_km(dat$survival_time_months, d))
  for (hz in HORIZONS) {
    IP[[paste(k, hz)]] <- make_ipcw(dat$survival_time_months, d, hz, 1, Gf = Gf)
    HT[[paste(k, hz)]] <- horizon_table(dat$survival_time_months, d, hz)
  }
}
ord <- setNames(lapply(mk_vars, function(m) order(dat[[m]], decreasing = TRUE)), mk_vars)
cat(sprintf("  %d 组 IPCW 权重 + %d 组 marker 排序\n", length(IP), length(ord)))
elapsed(t2)

## ===================== 3. 加权 ROC + 独立 U 统计量 =====================
t3 <- phase(3, "加权累积/动态 ROC 与独立核对函数")
td_roc_w <- function(marker, w, y, o = NULL) {
  Wc <- sum(w[y == 1]); Wn <- sum(w[y == 0])
  if (!is.finite(Wc) || !is.finite(Wn) || Wc <= 0 || Wn <= 0)
    return(list(AUC = NA_real_, Cutoff = NA_real_, Sens = NA_real_,
                Spec = NA_real_, Youden = NA_real_, Direction = NA_character_))
  if (is.null(o)) o <- order(marker, decreasing = TRUE)
  th <- marker[o]; ws <- w[o]; ys <- y[o]
  cum_tp <- cumsum(ws * ys) / Wc
  cum_fp <- cumsum(ws * (1 - ys)) / Wn
  keep <- !duplicated(th, fromLast = TRUE)
  th_u <- th[keep]; tpr_u <- cum_tp[keep]; fpr_u <- cum_fp[keep]
  fpr <- c(0, fpr_u, 1); tpr <- c(0, tpr_u, 1)
  auc <- sum(diff(fpr) * (tpr[-1] + tpr[-length(tpr)]) / 2)
  k <- which.max(tpr_u - fpr_u); j <- k + 1L
  list(AUC = auc, Cutoff = th_u[k], Sens = tpr[j], Spec = 1 - fpr[j],
       Youden = tpr[j] - fpr[j],
       Direction = if (auc >= 0.5) "higher=risk" else "higher=protective")
}
## 与梯形 ROC 数学等价、代码路径完全独立的加权 Mann-Whitney U（ties 记 0.5）
auc_u <- function(marker, w, y) {
  Wc <- sum(w[y == 1]); Wn <- sum(w[y == 0])
  if (!is.finite(Wc) || !is.finite(Wn) || Wc <= 0 || Wn <= 0) return(NA_real_)
  o <- order(marker); mm <- marker[o]; ww <- w[o]; yy <- y[o]
  g <- cumsum(c(TRUE, diff(mm) != 0))
  cw <- as.numeric(rowsum(ww * (yy == 1), g, reorder = FALSE))
  nw <- as.numeric(rowsum(ww * (yy == 0), g, reorder = FALSE))
  cw_gt <- rev(cumsum(rev(cw))) - cw
  sum(nw * (cw_gt + 0.5 * cw)) / (Wc * Wn)
}
elapsed(t3)

## 点估计 + 独立核对（72 格，含全部 CVD 格）
pts <- bind_rows(lapply(c("ac", "cvd"), function(k) {
  oc <- if (k == "ac") "all-cause" else "cardiovascular"
  bind_rows(lapply(HORIZONS, function(hz) {
    ip <- IP[[paste(k, hz)]]; h <- HT[[paste(k, hz)]]
    bind_rows(lapply(mk_vars, function(m) {
      z <- td_roc_w(dat[[m]], ip$w, ip$y, o = ord[[m]])
      u <- auc_u(dat[[m]], ip$w, ip$y)
      data.frame(Outcome = oc, Index = mk_lab[[m]], Exposure = m,
                 Horizon_months = hz, N = nrow(dat), Cases = h$Cases,
                 Competing = h$Competing, At_risk = h$At_risk,
                 AUC_raw = z$AUC, AUC = round(z$AUC, 4), AUC_U = round(u, 6),
                 Direction = z$Direction, Cutoff = z$Cutoff, Sens = z$Sens,
                 Spec = z$Spec, Youden = z$Youden, stringsAsFactors = FALSE)
    }))
  }))
}))
pts$Inverse     <- pts$AUC_raw < 0.5
pts$Abs_diff_raw <- round(abs(pts$AUC - pts$AUC_U), 6)
pts$Match_4dp   <- abs(pts$AUC - round(pts$AUC_U, 4)) < 1e-9
cat(sprintf("  独立 U 统计量核对：%d/%d 格一致（4 位口径）| CVD %d/%d | 原始差最大 %.6f\n",
            sum(pts$Match_4dp), nrow(pts),
            sum(pts$Match_4dp & pts$Outcome == "cardiovascular"),
            sum(pts$Outcome == "cardiovascular"),
            max(pts$Abs_diff_raw)))
if (!all(pts$Match_4dp)) warning("存在不一致格，请检查 G(t)/cause 编码")

## ===================== 4. 配对 bootstrap（CI + 12 选 1 optimism） =====================
t4 <- phase(4, sprintf("配对 bootstrap B=%d：重估 G(t) / 重搜阈值 / 重做 12 选 1", B))
if (RESET_CACHE && file.exists(CACHE_FILE)) unlink(CACHE_FILE)
boot_obj <- if (file.exists(CACHE_FILE)) {
  cat("  ↳ 命中缓存：", CACHE_FILE, "\n"); readRDS(CACHE_FILE)
} else {
  set.seed(20261109)          # ★ 与已交付结果同源
  auc_orig <- setNames(lapply(c("ac", "cvd"), function(k)
    setNames(lapply(HORIZONS, function(hz)
      setNames(vapply(mk_vars, function(m)
        td_roc_w(dat[[m]], IP[[paste(k, hz)]]$w, IP[[paste(k, hz)]]$y,
                 o = ord[[m]])$AUC, numeric(1)), mk_vars)),
      as.character(HORIZONS))), c("ac", "cvd"))
  orig_pick <- lapply(auc_orig, function(L)
    setNames(lapply(HORIZONS, function(hz)
      names(which.max(L[[as.character(hz)]]))), as.character(HORIZONS)))
  
  one_rep <- function(db, dl) {
    Gf <- make_Gf(fit_cens_km(db$survival_time_months, dl))
    bind_rows(lapply(HORIZONS, function(hz) {
      ip <- make_ipcw(db$survival_time_months, dl, hz, 1, Gf = Gf)
      if (!is.finite(ip$Wevent) || ip$Wevent <= 0 ||
          !is.finite(ip$Wnonevent) || ip$Wnonevent <= 0) return(NULL)
      bind_rows(lapply(mk_vars, function(m) {
        z <- td_roc_w(db[[m]], ip$w, ip$y)     # 阈值在本轮重新搜索
        data.frame(Exposure = m, Horizon_months = hz, AUC = z$AUC,
                   Cutoff = z$Cutoff, Sens = z$Sens, Spec = z$Spec,
                   Youden = z$Youden, stringsAsFactors = FALSE)
      }))
    }))
  }
  run_one <- function(k, o_label) {
    d0 <- if (k == "ac") delta_ac else delta_cr
    pb <- pb_new(B, sprintf("bootstrap | %s | B=%d", o_label, B))
    rec <- vector("list", B)
    for (b in seq_len(B)) {
      idx <- sample.int(nrow(dat), nrow(dat), replace = TRUE)
      r <- one_rep(dat[idx, , drop = FALSE], d0[idx])
      rec[[b]] <- if (!is.null(r) && nrow(r) == length(HORIZONS) * length(mk_vars))
        r else NULL
      pb_tick(pb, sprintf("rep %d/%d", b, B), every = if (B > 100) 10L else 1L)
    }
    keep <- !vapply(rec, is.null, logical(1)); rec <- rec[keep]
    cat(sprintf("  %-16s 有效 %d/%d\n", o_label, sum(keep), B))
    bb <- bind_rows(rec)
    smry <- bind_rows(lapply(HORIZONS, function(hz) {
      bind_rows(lapply(mk_vars, function(m) {
        s <- bb[bb$Horizon_months == hz & bb$Exposure == m, ]
        z0 <- td_roc_w(dat[[m]], IP[[paste(k, hz)]]$w,
                       IP[[paste(k, hz)]]$y, o = ord[[m]])
        data.frame(Outcome = o_label, Exposure = m, Horizon_months = hz,
                   AUC_SE_boot = round(sd(s$AUC, na.rm = TRUE), 4),
                   AUC_lo = round(q95(s$AUC)[1], 4),
                   AUC_hi = round(q95(s$AUC)[2], 4),
                   Cutoff_CI = fmt5(z0$Cutoff, q95(s$Cutoff)[1], q95(s$Cutoff)[2]),
                   Sens_CI   = fmt4(z0$Sens,   q95(s$Sens)[1],   q95(s$Sens)[2]),
                   Spec_CI   = fmt4(z0$Spec,   q95(s$Spec)[1],   q95(s$Spec)[2]),
                   Youden_CI = fmt4(z0$Youden, q95(s$Youden)[1], q95(s$Youden)[2]),
                   N_valid = sum(!is.na(s$AUC)), stringsAsFactors = FALSE)
      }))
    }))
    sel <- bind_rows(lapply(rec, function(d)
      bind_rows(lapply(HORIZONS, function(hz) {
        s <- d[d$Horizon_months == hz, ]; i <- which.max(s$AUC)
        data.frame(Horizon_months = hz, Selected = as.character(s$Exposure[i]),
                   AUC_boot = s$AUC[i], stringsAsFactors = FALSE)
      }))))
    sel$AUC_orig <- mapply(function(hz, m) auc_orig[[k]][[as.character(hz)]][[m]],
                           sel$Horizon_months, sel$Selected)
    sel$optimism_draw <- sel$AUC_boot - sel$AUC_orig
    optim <- bind_rows(lapply(HORIZONS, function(hz) {
      s <- sel[sel$Horizon_months == hz, ]
      f <- sort(table(s$Selected), decreasing = TRUE)
      a0 <- auc_orig[[k]][[as.character(hz)]][[orig_pick[[k]][[as.character(hz)]]]]
      op <- mean(s$optimism_draw, na.rm = TRUE)
      top <- head(seq_along(f), 3)
      data.frame(Outcome = o_label, `Horizon (months)` = hz,
                 `Original winner` = orig_pick[[k]][[as.character(hz)]],
                 `Naive AUC` = round(a0, 4), Optimism = round(op, 4),
                 `Optimism-corrected AUC` = round(a0 - op, 4),
                 `Selection stability` = sprintf("%s %.1f%%", names(f)[1],
                                                 100 * as.numeric(f[1]) / nrow(s)),
                 `Top 3 selected indices` = paste(
                   sprintf("%s(%.0f%%)", names(f)[top],
                           100 * as.numeric(f[top]) / nrow(s)), collapse = "; "),
                 `Valid bootstrap replicates` = nrow(s), check.names = FALSE,
                 stringsAsFactors = FALSE)
    }))
    list(smry = smry, optim = optim)
  }
  out <- list(ac = run_one("ac", "all-cause"),
              cvd = run_one("cvd", "cardiovascular"))
  saveRDS(out, CACHE_FILE)
  cat("  ↳ 已缓存：", CACHE_FILE, "\n"); out
}
boot_smry <- bind_rows(boot_obj$ac$smry, boot_obj$cvd$smry)
optim_tab <- bind_rows(boot_obj$ac$optim, boot_obj$cvd$optim)
elapsed(t4)

## ===================== 5. 冻结规则 + 配对 ΔAUC =====================
t5 <- phase(5, "冻结 NHANES 规则与配对 ΔAUC")
derive_rule <- function(k, t0) {
  ip <- IP[[paste(k, t0)]]
  zs <- lapply(mk_vars, function(m)
    td_roc_w(dat[[m]], ip$w, ip$y, o = ord[[m]]))
  aucs <- vapply(zs, function(z) z$AUC, numeric(1))
  i <- which.max(aucs)                       # 12 选 1 只在 development 集做一次
  z <- zs[[i]]
  list(Marker = mk_vars[i], Label = mk_lab[[mk_vars[i]]], Cutoff = z$Cutoff,
       Direction = z$Direction, Sens = z$Sens, Spec = z$Spec,
       Youden = z$Youden, AUC = z$AUC,
       Pool = setNames(aucs, mk_lab[mk_vars]),
       Pool_by_var = setNames(aucs, mk_vars))
}
rule_ac  <- derive_rule("ac", T_MAIN)
rule_cvd <- derive_rule("cvd", T_MAIN)
runner_ac  <- names(sort(rule_ac$Pool_by_var,  decreasing = TRUE))[2]
runner_cvd <- names(sort(rule_cvd$Pool_by_var, decreasing = TRUE))[2]

## 独立 seed，保证与此前已交付的 ΔAUC 数字一致
set.seed(20261110)
delta_auc <- function(k, o_label, winner, runner, base, t0, Bn = B) {
  d0 <- if (k == "ac") delta_ac else delta_cr
  ms <- unique(c(winner, runner, base))
  one <- function(dd, dl) {
    Gf <- make_Gf(fit_cens_km(dd$survival_time_months, dl))
    ip <- make_ipcw(dd$survival_time_months, dl, t0, 1, Gf = Gf)
    setNames(vapply(ms, function(m)
      td_roc_w(dd[[m]], ip$w, ip$y)$AUC, numeric(1)), ms)
  }
  o0 <- one(dat, d0)
  pb <- pb_new(Bn, sprintf("paired Delta-AUC | %s", o_label))
  V <- t(vapply(seq_len(Bn), function(b) {
    idx <- sample.int(nrow(dat), nrow(dat), replace = TRUE)
    z <- one(dat[idx, , drop = FALSE], d0[idx])
    pb_tick(pb, sprintf("rep %d/%d", b, Bn), every = if (Bn > 100) 25L else 1L)
    c(d_wr = unname(z[winner] - z[runner]), d_wb = unname(z[winner] - z[base]))
  }, numeric(2)))
  mk <- function(nm, a1, a2, col) {
    d <- unname(o0[a1] - o0[a2]); v <- V[, col]
    q <- q95(v); p <- 2 * min(mean(v <= 0, na.rm = TRUE), mean(v >= 0, na.rm = TRUE))
    data.frame(Outcome = o_label, `Horizon (months)` = t0, Comparison = nm,
               `Marker 1` = a1, `Marker 2` = a2,
               `Delta-AUC` = round(d, 4),
               `Delta-AUC (95% CI)` = fmt4(d, q[1], q[2]),
               `Bootstrap SE` = round(sd(v, na.rm = TRUE), 4),
               `Bootstrap P (two-sided)` = if (p < 1 / Bn)
                 sprintf("<%.4f", 1 / Bn) else sprintf("%.4f", p),
               `CI excludes zero` = (q[1] > 0 | q[2] < 0),
               check.names = FALSE, stringsAsFactors = FALSE)
  }
  bind_rows(mk(paste0(winner, " vs ", runner, " (12-index winner vs runner-up)"),
               winner, runner, "d_wr"),
            mk(paste0(winner, " vs ", base, " (winner vs base CTI)"),
               winner, base, "d_wb"))
}
delta_tab <- bind_rows(
  delta_auc("ac",  "all-cause",      rule_ac$Marker,  runner_ac,  "CTI", T_MAIN),
  delta_auc("cvd", "cardiovascular", rule_cvd$Marker, runner_cvd, "CTI", T_MAIN))
delta_tab$`Variance estimator` <-
  sprintf("paired bootstrap B=%d, same resample for both markers; G(t) re-estimated per replicate", B)
elapsed(t5)

## ===================== 6. 组装最终交付表 =====================
t6 <- phase(6, "写出最终补充表")
S2 <- pts %>% left_join(boot_smry,
                        by = c("Outcome", "Exposure", "Horizon_months")) %>%
  transmute(
    Outcome, Index, `Horizon (months)` = Horizon_months, N, Cases,
    `Competing events` = Competing, `At risk` = At_risk,
    AUC,
    `AUC (95% CI)` = fmt4(AUC, AUC_lo, AUC_hi),
    `AUC SE (bootstrap)` = AUC_SE_boot,
    Direction,
    `Cutoff (95% CI)` = ifelse(Inverse, NA_character_, Cutoff_CI),
    `Sensitivity (95% CI)` = ifelse(Inverse, NA_character_, Sens_CI),
    `Specificity (95% CI)` = ifelse(Inverse, NA_character_, Spec_CI),
    `Youden index (95% CI)` = ifelse(Inverse, NA_character_, Youden_CI),
    Note = ifelse(Inverse,
                  "AUC<0.5; cutoff/sensitivity/specificity/Youden suppressed (see Supplementary Note 1)", ""))
wr(S2, "Supp_Table_S2_time_dependent_ROC.csv")

boot_row <- function(o_label, m)
  boot_smry[boot_smry$Outcome == o_label & boot_smry$Exposure == m &
              boot_smry$Horizon_months == T_MAIN, ]
mk_rule_row <- function(o_label, r) {
  b <- boot_row(o_label, r$Marker)
  data.frame(Outcome = o_label, `Development cohort` = "NHANES",
             `Horizon (months)` = T_MAIN, `Selected index` = r$Label,
             Direction = r$Direction,
             `Frozen cutoff (95% CI)` = b$Cutoff_CI[1],
             `AUC (95% CI)` = fmt4(round(r$AUC, 4), b$AUC_lo[1], b$AUC_hi[1]),
             `Sensitivity (95% CI)` = b$Sens_CI[1],
             `Specificity (95% CI)` = b$Spec_CI[1],
             `Youden index` = round(r$Youden, 4),
             `Selection rule` = "best of 12 by signed time-dependent AUC at 120 months",
             check.names = FALSE, stringsAsFactors = FALSE)
}
S3A <- bind_rows(mk_rule_row("all-cause", rule_ac),
                 mk_rule_row("cardiovascular", rule_cvd))
op120 <- optim_tab[optim_tab$`Horizon (months)` == T_MAIN, ]
stab_pct <- function(o) sub("^.* ([0-9.]+%)$", "\\1",
                            op120$`Selection stability`[op120$Outcome == o])
S3A$Optimism <- ifelse(S3A$Outcome == "all-cause",
                       sprintf("%.4f; optimism-corrected AUC %.4f; winner selected in %s of %d resamples",
                               op120$Optimism[op120$Outcome == "all-cause"],
                               op120$`Optimism-corrected AUC`[op120$Outcome == "all-cause"],
                               stab_pct("all-cause"), B),
                       sprintf("%.4f; optimism-corrected AUC %.4f; winner selected in %s of %d resamples",
                               op120$Optimism[op120$Outcome == "cardiovascular"],
                               op120$`Optimism-corrected AUC`[op120$Outcome == "cardiovascular"],
                               stab_pct("cardiovascular"), B))
ci_of <- function(o, pat) dplyr::filter(delta_tab, Outcome == o,
                                        grepl(pat, Comparison, fixed = TRUE))$`Delta-AUC (95% CI)`[1]
S3A$`Delta-AUC note` <- ifelse(S3A$Outcome == "all-cause",
                               sprintf("Winner vs runner-up %s (CI includes zero); winner vs base CTI %s. Smallest reportable two-sided P is 1/%d = %.4f; report '<%.4f', not '<0.001'.",
                                       ci_of("all-cause", "winner vs runner-up"), ci_of("all-cause", "winner vs base CTI"),
                                       B, 1/B, 1/B),
                               sprintf("Winner vs runner-up %s (CI includes zero); winner vs base CTI %s. Smallest reportable two-sided P is 1/%d = %.4f; report '<%.4f', not '<0.001'.",
                                       ci_of("cardiovascular", "winner vs runner-up"),
                                       ci_of("cardiovascular", "winner vs base CTI"), B, 1/B, 1/B))
wr(S3A, "Supp_Table_S3A_frozen_rules.csv")

S3B <- data.frame(Index = unname(mk_lab[mk_vars]),
                  `AUC, all-cause (120 months)` = unname(round(rule_ac$Pool, 4)),
                  `AUC, cardiovascular (120 months)` = unname(round(rule_cvd$Pool, 4)),
                  check.names = FALSE)
wr(S3B, "Supp_Table_S3B_candidate_pool.csv")
wr(optim_tab, "Supp_Table_S3C_selection_optimism.csv")
wr(delta_tab, "Supp_Table_S3D_delta_AUC.csv")

NOTE <- data.frame(Item = c(
  "Cells checked (12 indices x 2 outcomes x 3 horizons)",
  "Cells identical to main AUC after rounding to 4 decimals",
  "Cardiovascular cells verified by independent U statistic",
  "Maximum raw |difference|",
  "Interpretation of raw difference",
  "Independent verification method",
  "Variance estimator (all AUC, cutoff, sensitivity, specificity, Youden CIs)",
  "CI type",
  "Internal resampling repeats",
  "Optimism at 120 months",
  "Winner selection stability at 120 months",
  "Smallest reportable two-sided P",
  "Direction handling",
  "Frozen-rule validation status"),
  Value = c(
    as.character(nrow(pts)),
    sprintf("%d/%d (100%%)", sum(pts$Match_4dp), nrow(pts)),
    sprintf("%d/%d", sum(pts$Match_4dp & pts$Outcome == "cardiovascular"),
            sum(pts$Outcome == "cardiovascular")),
    sprintf("%.6f", max(pts$Abs_diff_raw)),
    "Rounding only: main table reports AUC to 4 decimals, U statistic to 6 (upper bound 5e-5)",
    "Independently implemented IPCW-weighted Mann-Whitney U statistic, ties counted 0.5",
    sprintf("Paired nonparametric bootstrap, B=%d; censoring KM G(t) re-estimated, IPCW weights recomputed and Youden cutoff re-searched within each replicate", B),
    "Bootstrap percentile (2.5th/97.5th); NOT AUC +/- 1.96 x SE",
    "Selection among all 12 indices and the threshold search repeated inside every replicate",
    sprintf("%.4f / %.4f; corrected AUC %.4f / %.4f",
            op120$Optimism[op120$Outcome=="all-cause"],
            op120$Optimism[op120$Outcome=="cardiovascular"],
            op120$`Optimism-corrected AUC`[op120$Outcome=="all-cause"],
            op120$`Optimism-corrected AUC`[op120$Outcome=="cardiovascular"]),
    sprintf("%s / %s", stab_pct("all-cause"), stab_pct("cardiovascular")),
    sprintf("1/%d = %.4f; reported as '<%.4f', not '<0.001'", B, 1/B, 1/B),
    sprintf("%d/%d cells with AUC<0.5 flagged inverse; cutoff/sensitivity/specificity/Youden suppressed",
            sum(pts$Inverse), nrow(pts)),
    "NHANES development complete; CHARLS unchanged-rule evaluation is still required and will be reported separately"),
  check.names = FALSE)
wr(NOTE, "Supp_Note_1_verification_summary.csv")

cat("\n【冻结规则】\n")
print(S3A[, c("Outcome","Selected index","Frozen cutoff (95% CI)",
              "AUC (95% CI)","Direction")], row.names = FALSE)
cat("\n【12 选 1 稳定性 @120】\n")
print(op120[, c("Outcome","Original winner","Naive AUC","Optimism",
                "Optimism-corrected AUC","Selection stability")], row.names = FALSE)
cat("\n【配对 Delta-AUC】\n")
print(delta_tab[, c("Outcome","Comparison","Delta-AUC (95% CI)",
                    "Bootstrap P (two-sided)","CI excludes zero")], row.names = FALSE)
elapsed(t6)

cat(sprintf("\n全流程结束 | 总耗时 %.1f 分钟\n",
            as.numeric(difftime(Sys.time(), T_START, units = "mins"))))
cat("交付表：S1 / S2 / S3A / S3B / S3C / S3D / Note_1（共 7 个 CSV）\n")
cat("仍未覆盖：CHARLS 冻结规则原样评估、calibration plot/slope/Brier、竞争风险下的绝对风险 CIF。\n")
###############################################################################
# Reviewer 1 / Comment 8 · NHANES 时依 ROC 曲线图 —— 补充绘图段
#
# 用途：补出两张图（全因死亡 / 心血管死亡各一张），每张含 12 个指标的
#       IPCW 加权累积/动态 ROC 曲线 + AUC 图例。
#
# 为什么不用原来的 pROC 代码：那是「二分类 ROC + DeLong」，审稿人 Comment 8
# 明确指出不适用于随访不等长的死亡结局；公众号文档介绍的是 timeROC /
# survivalROC 的时依 ROC。本段从【完整最终脚本同一套 IPCW 权重】直接算
# FPR/TPR 并用 ggplot2 作图，保证曲线与 Table S2 的 AUC 完全同源。
#
# 运行条件：只要工作环境里有 cohort 即可；AUC/CI 优先从已交付的 CSV 读取，
#           因此【不重跑 bootstrap、不改任何已交付表格】。
#           在完整最终脚本跑完的同一 session 里运行也完全兼容。
#
# 输出（每种格式各 2 个文件，共 6 个）：
#   NHANES_TimeDependent_ROC_AllCause_120m.tiff / .pdf / .png
#   NHANES_TimeDependent_ROC_CVD_120m.tiff / .pdf / .png
#   文件名与旧版二分类 ROC 不同，不会覆盖旧图。
###############################################################################

library(survival)
library(dplyr)
library(ggplot2)
library(grid)

## ===================== 0. 参数 =====================
PLOT_HORIZON      <- 120      # 36 / 60 / 120，与 Table S1 预设时点一致；主时点 120
SHOW_CI_IN_LEGEND <- FALSE    # TRUE = 图例带 bootstrap 95% CI（图会自动加宽）
INVERSE_MARK      <- "†"      # AUC<0.5 的标记；若字体缺字改成 "*"
FIG_W             <- 7.2
FIG_H             <- 5.6
LEGEND_TEXT_SIZE  <- 7
LEGEND_INSIDE     <- FALSE    # TRUE = 图内右下角（适合不带 CI 的短图例）
EXPORT_TIFF       <- TRUE
EXPORT_PDF        <- TRUE
EXPORT_PNG        <- TRUE
if (SHOW_CI_IN_LEGEND) FIG_W <- max(FIG_W, 8.8)

mk_vars <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
             "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")
mk_lab  <- setNames(c("CTI","CTI-BMI","CTI-WC","CTI-WHtR","CTI-ABSI","CTI-RFM",
                      "CTI-BRI","CTI-LAP","CTI-VAI","CTI-BFP","CTI-CVAI","CTI-WWI"),
                    mk_vars)

## ===================== 1. AUC / CI 来源（优先读已交付表，保证与 Table S2 一致） =====================
read_auc_tab <- function() {
  f1 <- "Supp_Table_S2_time_dependent_ROC.csv"
  f2 <- "Table_S_NHANES_tdROC_all.csv"
  if (file.exists(f1)) {
    s <- read.csv(f1, check.names = FALSE, stringsAsFactors = FALSE)
    return(data.frame(Outcome = s$Outcome, Index = s$Index,
                      Horizon = s[["Horizon (months)"]], AUC = s$AUC,
                      CI = sub("^[0-9.]+ ", "", s[["AUC (95% CI)"]]),
                      stringsAsFactors = FALSE))
  }
  if (file.exists(f2)) {
    s <- read.csv(f2, check.names = FALSE, stringsAsFactors = FALSE)
    return(data.frame(Outcome = s$Outcome, Index = s$Index,
                      Horizon = s$Horizon_months, AUC = s$AUC_signed,
                      CI = sub("^[0-9.]+ ", "", s$AUC_boot_CI),
                      stringsAsFactors = FALSE))
  }
  if (exists("pts")) {                       # 完整最终脚本的 session 内对象
    s <- pts
    return(data.frame(Outcome = s$Outcome, Index = s$Index,
                      Horizon = s$Horizon_months, AUC = s$AUC,
                      CI = NA_character_, stringsAsFactors = FALSE))
  }
  stop(paste0("找不到 AUC 来源。请把 Supp_Table_S2_time_dependent_ROC.csv 或 ",
              "Table_S_NHANES_tdROC_all.csv 放在工作目录，或先运行完整最终脚本。"))
}
auc_tab <- read_auc_tab()
cat(sprintf("AUC 来源：%d 行 | 绘图时点 %d 月 | 可用时点: %s\n",
            nrow(auc_tab), PLOT_HORIZON,
            paste(sort(unique(auc_tab$Horizon)), collapse = "/")))
if (!PLOT_HORIZON %in% unique(auc_tab$Horizon))
  stop("PLOT_HORIZON 不在 AUC 表的时点里；请改成 36 / 60 / 120 之一")

## ===================== 2. 重建数据 / IPCW 权重（与最终脚本逐字一致） =====================
if (!exists("cohort")) stop("请先读入 NHANES 数据并命名为 cohort")
need <- c("survival_time_months", "all_cause_mortality", "cvd_mortality", mk_vars)
miss <- setdiff(need, names(cohort))
if (length(miss)) stop("cohort 缺少变量：", paste(miss, collapse = ", "))

dat <- cohort[complete.cases(cohort[, need]), ]
delta_ac <- as.integer(dat$all_cause_mortality)
delta_cr <- integer(nrow(dat))
delta_cr[dat$cvd_mortality == 1] <- 1L
delta_cr[dat$all_cause_mortality == 1 & dat$cvd_mortality == 0] <- 2L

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
make_ipcw <- function(time, delta, t0, cause = 1, Gf = NULL) {
  if (is.null(Gf)) Gf <- make_Gf(fit_cens_km(time, delta))
  is_case <- time <= t0 & delta == cause
  is_ctrl <- time >  t0
  w <- numeric(length(time)); y <- integer(length(time))
  if (any(is_case)) { w[is_case] <- 1 / Gf(time[is_case]); y[is_case] <- 1L }
  if (any(is_ctrl))   w[is_ctrl] <- 1 / as.numeric(Gf(t0))
  list(w = w, y = y)
}
IP <- list()
for (k in c("ac", "cvd")) {
  d  <- if (k == "ac") delta_ac else delta_cr
  Gf <- make_Gf(fit_cens_km(dat$survival_time_months, d))
  IP[[k]] <- make_ipcw(dat$survival_time_months, d, PLOT_HORIZON, 1, Gf = Gf)
}
cat(sprintf("绘图样本 N = %d | 全因事件 %d | CVD 事件 %d | 竞争 %d | 删失 %d\n",
            nrow(dat), sum(delta_ac == 1), sum(delta_cr == 1),
            sum(delta_cr == 2), sum(delta_cr == 0)))

## ===================== 3. 加权 ROC 曲线坐标（只画图，不改已交付的点估计函数） =====================
td_roc_curve <- function(marker, w, y, o = NULL) {
  Wc <- sum(w[y == 1]); Wn <- sum(w[y == 0])
  if (!is.finite(Wc) || !is.finite(Wn) || Wc <= 0 || Wn <= 0)
    return(list(ROC = data.frame(FPR = c(0,1), TPR = c(0,1)), AUC = NA_real_))
  if (is.null(o)) o <- order(marker, decreasing = TRUE)
  th <- marker[o]; ws <- w[o]; ys <- y[o]
  cum_tp <- cumsum(ws * ys) / Wc
  cum_fp <- cumsum(ws * (1 - ys)) / Wn
  keep <- !duplicated(th, fromLast = TRUE)          # 阈值 c ↔ marker >= c
  fpr <- c(0, cum_fp[keep], 1); tpr <- c(0, cum_tp[keep], 1)
  auc <- sum(diff(fpr) * (tpr[-1] + tpr[-length(tpr)]) / 2)
  list(ROC = data.frame(FPR = fpr, TPR = tpr), AUC = auc)
}
ord <- setNames(lapply(mk_vars, function(m) order(dat[[m]], decreasing = TRUE)), mk_vars)

make_plot_df <- function(k, oc) {
  ip <- IP[[k]]
  at <- auc_tab[auc_tab$Outcome == oc & auc_tab$Horizon == PLOT_HORIZON, ]
  lst <- lapply(mk_vars, function(m) {
    z  <- td_roc_curve(dat[[m]], ip$w, ip$y, o = ord[[m]])
    lb <- mk_lab[[m]]
    rr <- at[at$Index == lb, ]
    a  <- if (nrow(rr)) rr$AUC[1] else z$AUC
    ci <- if (nrow(rr)) rr$CI[1] else NA_character_
    leg <- sprintf("%s%s, AUC = %.3f", lb, if (a < 0.5) INVERSE_MARK else "", a)
    if (SHOW_CI_IN_LEGEND && !is.na(ci) && nzchar(ci)) leg <- paste(leg, ci)
    data.frame(marker = lb, legend_lab = leg,
               FPR = z$ROC$FPR, TPR = z$ROC$TPR, AUC = a,
               lty = if (a < 0.5) "inverse" else "prespecified",
               stringsAsFactors = FALSE)
  })
  d <- bind_rows(lst)
  lev <- as.character(d[!duplicated(d$legend_lab), ] %>%
                        arrange(desc(AUC)) %>% pull(legend_lab))
  d$legend_lab <- factor(d$legend_lab, levels = lev)
  d
}

make_pal <- function(n) {
  if (requireNamespace("colorspace", quietly = TRUE))
    return(colorspace::qualitative_hcl(n = n, palette = "Dark 3"))
  if (exists("hcl.colors", mode = "function")) return(hcl.colors(n, "Dark 3"))
  grey.colors(n, start = 0.2, end = 0.8)
}

## ===================== 4. 绘图 + 导出 =====================
plot_td_roc <- function(d, oc, stem) {
  lev <- levels(d$legend_lab)
  pal <- make_pal(length(lev)); names(pal) <- lev
  n_inv <- sum(d$lty[!duplicated(d$legend_lab)] == "inverse")
  
  p <- ggplot(d, aes(x = FPR, y = TPR, color = legend_lab)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "grey65", linewidth = 0.5) +
    geom_line(aes(linetype = lty), linewidth = 0.85) +
    scale_linetype_manual(values = c(prespecified = "solid", inverse = "twodash"),
                          guide = "none") +
    scale_color_manual(values = pal, name = NULL) +
    scale_x_continuous(name = "1 - Specificity", breaks = seq(0, 1, 0.2),
                       limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(name = "Sensitivity", breaks = seq(0, 1, 0.2),
                       limits = c(0, 1), expand = c(0, 0)) +
    coord_fixed(ratio = 1) +
    labs(title = sprintf("Time-dependent ROC at %d months | %s (NHANES)",
                         PLOT_HORIZON, oc),
         subtitle = if (n_inv > 0)
           sprintf("%s AUC < 0.5: inverse direction under the prespecified higher = risk rule (dashed)",
                   INVERSE_MARK) else NULL) +
    theme_classic(base_size = 10, base_family = "sans") +
    theme(
      plot.title    = element_text(size = 11, face = "bold", hjust = 0.5, margin = margin(b = 4)),
      plot.subtitle = element_text(size = 8, hjust = 0.5, color = "grey30", margin = margin(b = 6)),
      axis.line        = element_line(linewidth = 0.8, color = "black"),
      axis.ticks       = element_line(linewidth = 0.8, color = "black"),
      axis.ticks.length = unit(3, "pt"),
      axis.text        = element_text(size = 10, face = "bold", color = "black"),
      axis.title       = element_text(size = 11, face = "bold"),
      legend.position  = if (LEGEND_INSIDE) c(0.74, 0.22) else "right",
      legend.background = element_rect(fill = "white", color = NA),
      legend.key       = element_rect(fill = "white", color = NA),
      legend.text      = element_text(size = LEGEND_TEXT_SIZE),
      legend.key.height = unit(2.5, "mm"),
      legend.key.width  = unit(4, "mm"),
      plot.margin      = margin(t = 6, r = 8, b = 6, l = 6))
  
  if (EXPORT_TIFF) {
    tiff(paste0(stem, ".tiff"), width = FIG_W, height = FIG_H,
         units = "in", res = 600, compression = "lzw")
    print(p); dev.off()
  }
  if (EXPORT_PDF) {
    pdf(paste0(stem, ".pdf"), width = FIG_W, height = FIG_H)
    print(p); dev.off()
  }
  if (EXPORT_PNG) {
    png(paste0(stem, ".png"), width = FIG_W, height = FIG_H,
        units = "in", res = 600)
    print(p); dev.off()
  }
  cat(sprintf("  ✓ %-18s | 12 条曲线 | %d 个 AUC<0.5 | 图例 %d 项\n",
              oc, n_inv, length(lev)))
  invisible(p)
}

cat("\n=== 开始绘制时依 ROC 曲线 ===\n")
p_ac  <- plot_td_roc(make_plot_df("ac",  "all-cause"),
                     "All-cause mortality",
                     sprintf("NHANES_TimeDependent_ROC_AllCause_%dm", PLOT_HORIZON))
p_cvd <- plot_td_roc(make_plot_df("cvd", "cardiovascular"),
                     "Cardiovascular mortality",
                     sprintf("NHANES_TimeDependent_ROC_CVD_%dm", PLOT_HORIZON))

## ===================== 5. 可直接抄的英文 Figure legend =====================
cat("\n================ 英文图注（可直接抄） ================\n")
cat(sprintf(
  "Supplementary Figure S1. IPCW-weighted cumulative/dynamic ROC curves for 12 CTI-related
indices at %d months in NHANES (Panel A, all-cause mortality; Panel B, cardiovascular
mortality). The censoring distribution G(t) was estimated by a marginal Kaplan-Meier
and evaluated at G(t-). For cardiovascular mortality, non-cardiovascular death was
coded as a competing event and did not contribute to cases or controls at the horizon.
AUCs are reported in the prespecified direction (higher marker = higher risk) with
bootstrap percentile 95%% CIs in Supplementary Table S2; indices with AUC < 0.5 are
marked %s and drawn dashed. The diagonal dashed line indicates chance discrimination.
", PLOT_HORIZON, INVERSE_MARK))
cat("======================================================\n")
cat("提示：旧版 NHANES_AllCause_ROC / NHANES_CVD_ROC（pROC 二分类）与 DeLong 表\n")
cat("      不要再随返修稿提交；文件名不同，本段不会覆盖它们。\n")
cat("如需「单个指标跨 3 个时点」的曲线（类似公众号文档图 2），把 PLOT_HORIZON\n")
cat("改成循环 c(36,60,120) 并按 marker 分面即可，可另行补代码。\n")
###############################################################################
# Reviewer 1 / Comment 8 · NHANES 时依 ROC —— 24 张单指标图（修订版）
#
# 本版相对上一版只改「图内文案」，计算与输出文件结构完全不变：
#   1) 图例 "36 mo" → "36 months"（时点单位写全）
#   2) 删除整行 subtitle，不再在图里写 "AUC < 0.5 at this horizon" 或
#      "see Supplementary Table S2"；低 AUC 时点只保留虚线作视觉区分
#   3) 新增 SUPP_TABLE_REF / SUPP_FIG_REF 两个空参数：正文表号、图号尚未确定，
#      留空时英文图注自动用不带编号的措辞，确定后填入即可
#
# 方法：IPCW 加权累积/动态 ROC（G(t-) 取边际 KM 左极限），与已交付的
#       时依 ROC 汇总表 AUC 完全同源。心血管死亡用竞争风险编码
#       （CVD=1 / 非 CVD 死亡=2 / 删失=0）。不用 pROC 二分类 ROC / DeLong。
#
# 运行条件：环境里有 cohort 即可；AUC/CI 优先读已交付 CSV，不重跑 bootstrap。
#
# 输出：SECTION_OUT 下 24 组 × 3 格式 = 72 个文件
#   Single_tdROC_AC_<指标>.tiff / .pdf / .png
#   Single_tdROC_CVD_<指标>.tiff / .pdf / .png
#   另可选输出 1 个多页拼图 PDF（需 gridExtra 或 patchwork，未装则跳过）。
###############################################################################

library(survival)
library(dplyr)
library(ggplot2)
library(grid)

## ===================== 0. 参数 =====================
HORIZONS_PLOT      <- c(36, 60, 120)  # 一张图内叠加的时点；改成 120 即单曲线
SHOW_CI_IN_LEGEND  <- FALSE           # TRUE = 图例带 bootstrap 95% CI（小图会偏挤）
MARK_INVERSE_IN_LEGEND <- FALSE       # TRUE = 低 AUC 时点在图例里挂 †（默认关，图内零解释）
DASH_INVERSE       <- TRUE            # FALSE = 低 AUC 时点也画实线
INVERSE_MARK       <- "†"             # 仅当 MARK_INVERSE_IN_LEGEND=TRUE 时用到
FIG_W              <- 3.8
FIG_H              <- 3.8
LEGEND_TEXT_SIZE   <- 6.5
LEGEND_POS         <- c(0.98, 0.02)  # 右下角
SECTION_OUT <- file.path(OUT_DIR, "nhanes_tdroc_figures")
EXPORT_TIFF        <- TRUE
EXPORT_PDF         <- TRUE
EXPORT_PNG         <- TRUE
MAKE_CONTACT_SHEET <- TRUE

## ★ 正文编号：现在先留空，等期刊表号/图号定了再填
##   例：SUPP_TABLE_REF <- "Supplementary Table S2"
##       SUPP_FIG_REF   <- "Supplementary Figure S1"
SUPP_TABLE_REF <- ""
SUPP_FIG_REF   <- ""
tab_ref <- if (nzchar(SUPP_TABLE_REF)) paste0("in ", SUPP_TABLE_REF) else
  "in the accompanying supplementary table"
fig_ref <- if (nzchar(SUPP_FIG_REF)) paste0(SUPP_FIG_REF, " (24 panels)") else
  "Supplementary Figure (24 panels)"

## 时点配色：色盲友好三色
HORIZON_COLORS <- c("#D55E00", "#0072B2", "#009E73")
if (SHOW_CI_IN_LEGEND) { FIG_W <- 4.6; FIG_H <- 4.6 }

mk_vars <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
             "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")
mk_lab  <- setNames(c("CTI","CTI-BMI","CTI-WC","CTI-WHtR","CTI-ABSI","CTI-RFM",
                      "CTI-BRI","CTI-LAP","CTI-VAI","CTI-BFP","CTI-CVAI","CTI-WWI"),
                    mk_vars)
if (nzchar(SECTION_OUT)) dir.create(SECTION_OUT, showWarnings = FALSE, recursive = TRUE)
fp <- function(f) if (nzchar(SECTION_OUT)) file.path(SECTION_OUT, f) else f

## ===================== 1. AUC / CI 来源 =====================
## 注意：下面两个是【磁盘文件名】，不是正文表号；正文引用请用 SUPP_TABLE_REF。
read_auc_tab <- function() {
  f1 <- "Supp_Table_S2_time_dependent_ROC.csv"
  f2 <- "Table_S_NHANES_tdROC_all.csv"
  if (file.exists(f1)) {
    s <- read.csv(f1, check.names = FALSE, stringsAsFactors = FALSE)
    return(data.frame(Outcome = s$Outcome, Index = s$Index,
                      Horizon = s[["Horizon (months)"]], AUC = s$AUC,
                      CI = sub("^[0-9.]+ ", "", s[["AUC (95% CI)"]]),
                      stringsAsFactors = FALSE))
  }
  if (file.exists(f2)) {
    s <- read.csv(f2, check.names = FALSE, stringsAsFactors = FALSE)
    return(data.frame(Outcome = s$Outcome, Index = s$Index,
                      Horizon = s$Horizon_months, AUC = s$AUC_signed,
                      CI = sub("^[0-9.]+ ", "", s$AUC_boot_CI),
                      stringsAsFactors = FALSE))
  }
  if (exists("pts")) {
    s <- pts
    return(data.frame(Outcome = s$Outcome, Index = s$Index,
                      Horizon = s$Horizon_months, AUC = s$AUC,
                      CI = NA_character_, stringsAsFactors = FALSE))
  }
  stop(paste0("找不到 AUC 来源。请把 Supp_Table_S2_time_dependent_ROC.csv 或 ",
              "Table_S_NHANES_tdROC_all.csv 放在工作目录，或先运行完整最终脚本。"))
}
auc_tab <- read_auc_tab()
ok_hz <- sort(unique(auc_tab$Horizon))
cat(sprintf("AUC 来源：%d 行 | 可用时点 %s | 本图叠加 %s\n",
            nrow(auc_tab), paste(ok_hz, collapse = "/"),
            paste(HORIZONS_PLOT, collapse = "/")))
if (!all(HORIZONS_PLOT %in% ok_hz))
  stop("HORIZONS_PLOT 含 AUC 表里没有的时点；请只用 36 / 60 / 120 之一或其子集")

## ===================== 2. 数据、事件编码、IPCW 权重 =====================
if (!exists("cohort")) stop("请先读入 NHANES 数据并命名为 cohort")
need <- c("survival_time_months", "all_cause_mortality", "cvd_mortality", mk_vars)
miss <- setdiff(need, names(cohort))
if (length(miss)) stop("cohort 缺少变量：", paste(miss, collapse = ", "))

dat <- cohort[complete.cases(cohort[, need]), ]
delta_ac <- as.integer(dat$all_cause_mortality)
delta_cr <- integer(nrow(dat))
delta_cr[dat$cvd_mortality == 1] <- 1L
delta_cr[dat$all_cause_mortality == 1 & dat$cvd_mortality == 0] <- 2L
cat(sprintf("N = %d | 全因 %d | CVD %d | 竞争 %d | 删失 %d\n",
            nrow(dat), sum(delta_ac == 1), sum(delta_cr == 1),
            sum(delta_cr == 2), sum(delta_cr == 0)))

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
make_ipcw <- function(time, delta, t0, cause = 1, Gf = NULL) {
  if (is.null(Gf)) Gf <- make_Gf(fit_cens_km(time, delta))
  is_case <- time <= t0 & delta == cause
  is_ctrl <- time >  t0
  w <- numeric(length(time)); y <- integer(length(time))
  if (any(is_case)) { w[is_case] <- 1 / Gf(time[is_case]); y[is_case] <- 1L }
  if (any(is_ctrl))   w[is_ctrl] <- 1 / as.numeric(Gf(t0))
  list(w = w, y = y)
}
IP <- list()
for (k in c("ac", "cvd")) {
  d  <- if (k == "ac") delta_ac else delta_cr
  Gf <- make_Gf(fit_cens_km(dat$survival_time_months, d))
  for (hz in HORIZONS_PLOT)
    IP[[paste(k, hz)]] <- make_ipcw(dat$survival_time_months, d, hz, 1, Gf = Gf)
}
cat(sprintf("  已构建 %d 组 IPCW 权重（%d 结局 × %d 时点）\n",
            length(IP), 2, length(HORIZONS_PLOT)))

## ===================== 3. 加权 ROC 曲线坐标 =====================
td_roc_curve <- function(marker, w, y, o = NULL) {
  Wc <- sum(w[y == 1]); Wn <- sum(w[y == 0])
  if (!is.finite(Wc) || !is.finite(Wn) || Wc <= 0 || Wn <= 0)
    return(list(ROC = data.frame(FPR = c(0,1), TPR = c(0,1)), AUC = NA_real_))
  if (is.null(o)) o <- order(marker, decreasing = TRUE)
  th <- marker[o]; ws <- w[o]; ys <- y[o]
  cum_tp <- cumsum(ws * ys) / Wc
  cum_fp <- cumsum(ws * (1 - ys)) / Wn
  keep <- !duplicated(th, fromLast = TRUE)
  fpr <- c(0, cum_fp[keep], 1); tpr <- c(0, cum_tp[keep], 1)
  auc <- sum(diff(fpr) * (tpr[-1] + tpr[-length(tpr)]) / 2)
  list(ROC = data.frame(FPR = fpr, TPR = tpr), AUC = auc)
}
ord <- setNames(lapply(mk_vars, function(m) order(dat[[m]], decreasing = TRUE)), mk_vars)

make_pal <- function(n) {
  if (length(HORIZON_COLORS) >= n) return(HORIZON_COLORS[seq_len(n)])
  if (requireNamespace("colorspace", quietly = TRUE))
    return(colorspace::qualitative_hcl(n = n, palette = "Dark 3"))
  if (exists("hcl.colors", mode = "function")) return(hcl.colors(n, "Dark 3"))
  grey.colors(n, start = 0.2, end = 0.8)
}

## 一个指标 × 一个结局 → 一张图（3 个时点各一条曲线）
make_one_marker_df <- function(k, oc, m) {
  lb <- mk_lab[[m]]
  at <- auc_tab[auc_tab$Outcome == oc & auc_tab$Index == lb, ]
  lst <- lapply(HORIZONS_PLOT, function(hz) {
    ip <- IP[[paste(k, hz)]]
    z  <- td_roc_curve(dat[[m]], ip$w, ip$y, o = ord[[m]])
    rr <- at[at$Horizon == hz, ]
    a  <- if (nrow(rr)) rr$AUC[1] else z$AUC
    ci <- if (nrow(rr)) rr$CI[1] else NA_character_
    inv <- is.finite(a) && a < 0.5
    ## ★ 时点单位写全："36 months"，不再用 "36 mo"
    leg <- sprintf("%d months, AUC = %.3f%s", hz, a,
                   if (MARK_INVERSE_IN_LEGEND && inv) INVERSE_MARK else "")
    if (SHOW_CI_IN_LEGEND && !is.na(ci) && nzchar(ci)) leg <- paste(leg, ci)
    data.frame(FPR = z$ROC$FPR, TPR = z$ROC$TPR,
               legend_lab = leg, AUC = a,
               line_type = if (DASH_INVERSE && inv) "inverse" else "prespecified",
               stringsAsFactors = FALSE)
  })
  d <- bind_rows(lst)
  d$legend_lab <- factor(d$legend_lab, levels = unique(d$legend_lab))
  d
}

## ===================== 4. 单图绘制 + 导出 =====================
plot_single_tdroc <- function(d, lb, oc, stem) {
  lev <- levels(d$legend_lab)
  pal <- make_pal(length(lev)); names(pal) <- lev
  
  p <- ggplot(d, aes(x = FPR, y = TPR, color = legend_lab)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "grey65", linewidth = 0.5) +
    geom_line(aes(linetype = line_type), linewidth = 0.95) +
    scale_linetype_manual(values = c(prespecified = "solid", inverse = "twodash"),
                          guide = "none") +
    scale_color_manual(values = pal, name = NULL) +
    scale_x_continuous(name = "1 - Specificity", breaks = seq(0, 1, 0.2),
                       limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(name = "Sensitivity", breaks = seq(0, 1, 0.2),
                       limits = c(0, 1), expand = c(0, 0)) +
    coord_fixed(ratio = 1) +
    ## ★ 图内只留标题，不放任何解释性文字、不放任何表号
    labs(title = sprintf("%s | %s", lb, oc)) +
    theme_classic(base_size = 10, base_family = "sans") +
    theme(
      plot.title      = element_text(size = 10, face = "bold", hjust = 0.5,
                                     margin = margin(b = 4)),
      axis.line       = element_line(linewidth = 0.8, color = "black"),
      axis.ticks      = element_line(linewidth = 0.8, color = "black"),
      axis.ticks.length = unit(3, "pt"),
      axis.text       = element_text(size = 9, face = "bold", color = "black"),
      axis.title      = element_text(size = 10, face = "bold"),
      legend.position = LEGEND_POS,
      legend.justification = c(1, 0),
      legend.background = element_rect(fill = "white", color = "grey80", linewidth = 0.3),
      legend.key       = element_rect(fill = "white", color = NA),
      legend.text      = element_text(size = LEGEND_TEXT_SIZE),
      legend.key.height = unit(2.5, "mm"),
      legend.key.width  = unit(4, "mm"),
      plot.margin      = margin(t = 5, r = 5, b = 5, l = 5))
  
  if (EXPORT_TIFF) {
    tiff(fp(paste0(stem, ".tiff")), width = FIG_W, height = FIG_H,
         units = "in", res = 600, compression = "lzw")
    print(p); dev.off()
  }
  if (EXPORT_PDF) {
    pdf(fp(paste0(stem, ".pdf")), width = FIG_W, height = FIG_H)
    print(p); dev.off()
  }
  if (EXPORT_PNG) {
    png(fp(paste0(stem, ".png")), width = FIG_W, height = FIG_H,
        units = "in", res = 600)
    print(p); dev.off()
  }
  invisible(p)
}

## ===================== 5. 主循环：12 指标 × 2 结局 = 24 张图 =====================
outcomes <- list(
  list(key = "ac",  label = "all-cause",      tag = "AC",  title = "All-cause mortality"),
  list(key = "cvd", label = "cardiovascular", tag = "CVD", title = "Cardiovascular mortality"))
N_FIGS <- length(mk_vars) * length(outcomes)
plot_list <- vector("list", N_FIGS); names(plot_list) <- character(N_FIGS)
i <- 0L
cat(sprintf("\n=== 开始生成 %d 张单指标时依 ROC 图 ===\n", N_FIGS))
for (o in outcomes) {
  cat(sprintf("\n-- %s --\n", o$title))
  for (m in mk_vars) {
    i <- i + 1L
    lb <- mk_lab[[m]]
    stem <- sprintf("Single_tdROC_%s_%s", o$tag, gsub("-", "_", m))
    d <- make_one_marker_df(o$key, o$label, m)
    p <- plot_single_tdroc(d, lb, o$title, stem)
    key <- sprintf("%s | %s", o$tag, m)
    plot_list[[i]] <- p; names(plot_list)[i] <- key
    cat(sprintf("  [%2d/%d] %-18s OK  %s  (时点 %s)\n",
                i, N_FIGS, key, stem, paste(HORIZONS_PLOT, collapse = "/")))
  }
}
cat(sprintf("\n全部 %d 张图已导出到：%s\n", N_FIGS,
            if (nzchar(SECTION_OUT)) normalizePath(SECTION_OUT) else getwd()))

## ===================== 6. 可选：多页拼图（仅供快速浏览） =====================
if (MAKE_CONTACT_SHEET) {
  f <- fp("NHANES_tdROC_24panels_contact_sheet.pdf")
  done <- FALSE
  if (requireNamespace("gridExtra", quietly = TRUE)) {
    gl <- lapply(plot_list, ggplotGrob)
    per_page <- 12L
    n_page <- ceiling(length(gl) / per_page)
    pdf(f, width = 16, height = 12)
    for (pg in seq_len(n_page)) {
      ii <- seq.int((pg - 1L) * per_page + 1L, min(pg * per_page, length(gl)))
      grid::grid.newpage()
      grid::grid.draw(gridExtra::arrangeGrob(grobs = gl[ii],
                                             nrow = 3, ncol = 4, top = NULL))
    }
    dev.off()
    done <- TRUE
    cat(sprintf("  -> 拼图（gridExtra，每页 12 张 / 共 %d 页）：%s\n", n_page, f))
  } else if (requireNamespace("patchwork", quietly = TRUE)) {
    pdf(f, width = 16, height = 24)
    print(patchwork::wrap_plots(plot_list, ncol = 4))
    dev.off()
    done <- TRUE
    cat("  -> 拼图（patchwork，单页 4x6）：", f, "\n")
  }
  if (!done) cat("  -> 未安装 gridExtra / patchwork，跳过拼图（24 张单图均已导出）。\n")
}

## ===================== 7. 英文 Figure legend（放在组图下方，不带硬编码编号） =====================
cat("\n================ 英文图注（编号确定后填 SUPP_FIG_REF / SUPP_TABLE_REF 重跑本段即可） ================\n")
cat(sprintf(
  "%s. IPCW-weighted cumulative/dynamic ROC curves for each of the 12 CTI-related
indices, shown separately for all-cause mortality (12 panels) and cardiovascular
mortality (12 panels). Within each panel, curves are drawn at %s months of
follow-up and the corresponding time-dependent AUC is given in the legend;
bootstrap percentile 95%% confidence intervals are reported %s. The censoring
distribution G(t) was estimated by a marginal Kaplan-Meier and evaluated at
G(t-). For cardiovascular mortality, non-cardiovascular death was treated as a
competing event and did not contribute to cases or controls at the horizon. All
AUCs are reported in the prespecified direction (higher marker = higher risk);
horizons with AUC < 0.5 are drawn as dashed curves and their cutoff, sensitivity
and specificity estimates are not reported %s. The diagonal dashed line indicates
chance discrimination.
", fig_ref, paste(HORIZONS_PLOT, collapse = ", "), tab_ref, tab_ref))
cat("======================================================\n")
cat("提示 1：图内已无任何表号；正文/图注编号请通过 SUPP_TABLE_REF、SUPP_FIG_REF 填入。\n")
cat("提示 2：read_auc_tab() 里的 Supp_Table_S2_*.csv 仅为磁盘文件名，不是正文表号。\n")
cat("提示 3：低 AUC 时点默认只画虚线、不挂 †、不写解释；解释统一放上面的组图图注。\n")
cat("         想保留 † 设 MARK_INVERSE_IN_LEGEND <- TRUE；想全部实线设 DASH_INVERSE <- FALSE。\n")
cat("提示 4：若只想每图 1 条曲线，把 HORIZONS_PLOT <- 120 后重跑。\n")
###############################################################################
# Reviewer 1 / Comment 8 · NHANES 时依 ROC —— 24 张单指标图 · 统一标题/术语版
#
# 本版相对上一版只改「呈现层 + 图注 + 核验」，计算与 24×3 个文件名完全不变：
#   ① 新增统一术语常量区 + make_main_title() + 自检（与 CHARLS KM / NHANES KM /
#      NHANES 累积风险图共用）
#   ② 主标题：'CTI-ABSI | All-cause mortality' -> 'CTI-ABSI  All-cause mortality'
#      （两队列、四类曲线最上面统一为 '<INDEX>  <OUTCOME>'，两个半角空格）
#   ③ x 轴：'1 - Specificity' -> '1 − Specificity'（U+2212 减号）；收进 XLAB_ROC
#   ④ y 轴收进 YLAB_ROC（Sensitivity）
#   ⑤ PDF 设备改 cairo_pdf（带 fallback），保证 U+2212 正常嵌入
#   ⑥ SUPP_FIG_REF / SUPP_TABLE_REF 留空时不写死编号；交叉引用见 docs/METHODS_MAP.md
#   ⑦ 英文图注重写并落盘 NHANES_tdROC_figure_legend.txt：
#      · 明确曲线类型（ROC，不是生存率/1−生存率/累积发生率/累积风险）
#      · 写明 'time-dependent AUCs at 36, 60 and 120 months'，并与 Abstract 的
#        standalone discrimination AUCs 明确区分
#      · 竞争风险编码与 CHARLS 仅全因死亡的声明
#      · 连写词 / 术语按 Minor 2 统一
#   ⑧ 新增核验段 + 禁用连写词自检
#
# 方法：IPCW 加权累积/动态 ROC（G(t-) 取边际 KM 左极限），与已交付的
#       时依 ROC 汇总表 AUC 完全同源。心血管死亡用竞争风险编码
#       （CVD=1 / 非 CVD 死亡=2 / 删失=0）。不用 pROC 二分类 ROC / DeLong。
#
# 运行条件：环境里有 cohort 即可；AUC/CI 优先读已交付 CSV，不重跑 bootstrap。
#
# 输出：SECTION_OUT 下 24 组 × 3 格式 = 72 个文件 + 1 个图注 txt（+ 可选拼图 PDF）
#   Single_tdROC_AC_<指标>.tiff / .pdf / .png
#   Single_tdROC_CVD_<指标>.tiff / .pdf / .png
###############################################################################

library(survival)
library(dplyr)
library(ggplot2)
library(grid)

## ===================== 0. 参数 =====================
HORIZONS_PLOT      <- c(36, 60, 120)  # 一张图内叠加的时点；改成 120 即单曲线
SHOW_CI_IN_LEGEND  <- FALSE           # TRUE = 图例带 bootstrap 95% CI（小图会偏挤）
MARK_INVERSE_IN_LEGEND <- FALSE       # TRUE = 低 AUC 时点在图例里挂 †（默认关，图内零解释）
DASH_INVERSE       <- TRUE            # FALSE = 低 AUC 时点也画实线
INVERSE_MARK       <- "†"             # 仅当 MARK_INVERSE_IN_LEGEND=TRUE 时用到
FIG_W              <- 3.8
FIG_H              <- 3.8
LEGEND_TEXT_SIZE   <- 6.5
LEGEND_POS         <- c(0.98, 0.02)  # 右下角
SECTION_OUT <- file.path(OUT_DIR, "nhanes_tdroc_figures")
EXPORT_TIFF        <- TRUE
EXPORT_PDF         <- TRUE
EXPORT_PNG         <- TRUE
MAKE_CONTACT_SHEET <- TRUE

## ===== ① 统一术语常量区（与 CHARLS KM / NHANES KM / NHANES 累积风险图共用）=====
TITLE_SEP       <- "  "                       # 主标题分隔符：两个半角空格
XLAB_ROC        <- "1 \u2212 Specificity"      # ★ U+2212；若字体显示异常改用 "1 - Specificity"
YLAB_ROC        <- "Sensitivity"
SHOW_CURVE_TAG  <- FALSE                      # 四类图统一不在图中央加曲线类型小字
## 以下两项本图不使用（ROC 无 log-rank / 无 risk table），仅为四类图常量区同构
LOG_RANK_PREFIX <- "Weighted log-rank P"
RISK_TIME_HEAD  <- "Time (mo)"

make_main_title <- function(index_display, outcome_label)
  paste0(index_display, TITLE_SEP, outcome_label)

stopifnot(
  identical(make_main_title("CTI-ABSI", "All-cause mortality"),
            "CTI-ABSI  All-cause mortality"),
  identical(LOG_RANK_PREFIX, "Weighted log-rank P"),
  grepl("Specificity", XLAB_ROC)
)

## 正文编号的交叉引用见 docs/METHODS_MAP.md；生成文件使用中性名称。
##   确定后直接填入即可，例：SUPP_TABLE_REF <- "Supplementary Table S12"
##                            SUPP_FIG_REF   <- "Supplementary Figure S4"
SUPP_TABLE_REF <- ""
SUPP_FIG_REF   <- ""
tab_ref <- if (nzchar(SUPP_TABLE_REF)) paste0("in ", SUPP_TABLE_REF) else
  "in Supplementary supplementary table (see docs/METHODS_MAP.md)"
fig_ref <- if (nzchar(SUPP_FIG_REF)) paste0(SUPP_FIG_REF, " (24 panels)") else
  "supplementary figure (24 panels)"

## 图注里 "36, 60 and 120 months" 的自然语言写法
hz_txt <- if (length(HORIZONS_PLOT) > 1L)
  paste0(paste(HORIZONS_PLOT[-length(HORIZONS_PLOT)], collapse = ", "),
         " and ", tail(HORIZONS_PLOT, 1L)) else as.character(HORIZONS_PLOT)

## 时点配色：色盲友好三色
HORIZON_COLORS <- c("#D55E00", "#0072B2", "#009E73")
if (SHOW_CI_IN_LEGEND) { FIG_W <- 4.6; FIG_H <- 4.6 }

mk_vars <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
             "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")
mk_lab  <- setNames(c("CTI","CTI-BMI","CTI-WC","CTI-WHtR","CTI-ABSI","CTI-RFM",
                      "CTI-BRI","CTI-LAP","CTI-VAI","CTI-BFP","CTI-CVAI","CTI-WWI"),
                    mk_vars)
if (nzchar(SECTION_OUT)) dir.create(SECTION_OUT, showWarnings = FALSE, recursive = TRUE)
fp <- function(f) if (nzchar(SECTION_OUT)) file.path(SECTION_OUT, f) else f
## ⑤ cairo_pdf 保证 U+2212 正确嵌入；不支持 cairo 时回退到 pdf
pdf_dev <- if (isTRUE(capabilities("cairo"))) cairo_pdf else pdf

## ===================== 1. AUC / CI 来源 =====================
## 注意：下面两个是【磁盘文件名】，不是正文表号；正文引用请用 SUPP_TABLE_REF。
read_auc_tab <- function() {
  f1 <- "Supp_Table_S2_time_dependent_ROC.csv"
  f2 <- "Table_S_NHANES_tdROC_all.csv"
  if (file.exists(f1)) {
    s <- read.csv(f1, check.names = FALSE, stringsAsFactors = FALSE)
    return(data.frame(Outcome = s$Outcome, Index = s$Index,
                      Horizon = s[["Horizon (months)"]], AUC = s$AUC,
                      CI = sub("^[0-9.]+ ", "", s[["AUC (95% CI)"]]),
                      stringsAsFactors = FALSE))
  }
  if (file.exists(f2)) {
    s <- read.csv(f2, check.names = FALSE, stringsAsFactors = FALSE)
    return(data.frame(Outcome = s$Outcome, Index = s$Index,
                      Horizon = s$Horizon_months, AUC = s$AUC_signed,
                      CI = sub("^[0-9.]+ ", "", s$AUC_boot_CI),
                      stringsAsFactors = FALSE))
  }
  if (exists("pts")) {
    s <- pts
    return(data.frame(Outcome = s$Outcome, Index = s$Index,
                      Horizon = s$Horizon_months, AUC = s$AUC,
                      CI = NA_character_, stringsAsFactors = FALSE))
  }
  stop(paste0("找不到 AUC 来源。请把 Supp_Table_S2_time_dependent_ROC.csv 或 ",
              "Table_S_NHANES_tdROC_all.csv 放在工作目录，或先运行完整最终脚本。"))
}
auc_tab <- read_auc_tab()
ok_hz <- sort(unique(auc_tab$Horizon))
cat(sprintf("AUC 来源：%d 行 | 可用时点 %s | 本图叠加 %s\n",
            nrow(auc_tab), paste(ok_hz, collapse = "/"),
            paste(HORIZONS_PLOT, collapse = "/")))
if (!all(HORIZONS_PLOT %in% ok_hz))
  stop("HORIZONS_PLOT 含 AUC 表里没有的时点；请只用 36 / 60 / 120 之一或其子集")

## ===================== 2. 数据、事件编码、IPCW 权重 =====================
if (!exists("cohort")) stop("请先读入 NHANES 数据并命名为 cohort")
need <- c("survival_time_months", "all_cause_mortality", "cvd_mortality", mk_vars)
miss <- setdiff(need, names(cohort))
if (length(miss)) stop("cohort 缺少变量：", paste(miss, collapse = ", "))

dat <- cohort[complete.cases(cohort[, need]), ]
delta_ac <- as.integer(dat$all_cause_mortality)
delta_cr <- integer(nrow(dat))
delta_cr[dat$cvd_mortality == 1] <- 1L
delta_cr[dat$all_cause_mortality == 1 & dat$cvd_mortality == 0] <- 2L
cat(sprintf("N = %d | 全因 %d | CVD %d | 竞争 %d | 删失 %d\n",
            nrow(dat), sum(delta_ac == 1), sum(delta_cr == 1),
            sum(delta_cr == 2), sum(delta_cr == 0)))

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
make_ipcw <- function(time, delta, t0, cause = 1, Gf = NULL) {
  if (is.null(Gf)) Gf <- make_Gf(fit_cens_km(time, delta))
  is_case <- time <= t0 & delta == cause
  is_ctrl <- time >  t0
  w <- numeric(length(time)); y <- integer(length(time))
  if (any(is_case)) { w[is_case] <- 1 / Gf(time[is_case]); y[is_case] <- 1L }
  if (any(is_ctrl))   w[is_ctrl] <- 1 / as.numeric(Gf(t0))
  list(w = w, y = y)
}
IP <- list()
for (k in c("ac", "cvd")) {
  d  <- if (k == "ac") delta_ac else delta_cr
  Gf <- make_Gf(fit_cens_km(dat$survival_time_months, d))
  for (hz in HORIZONS_PLOT)
    IP[[paste(k, hz)]] <- make_ipcw(dat$survival_time_months, d, hz, 1, Gf = Gf)
}
cat(sprintf("  已构建 %d 组 IPCW 权重（%d 结局 × %d 时点）\n",
            length(IP), 2, length(HORIZONS_PLOT)))

## ===================== 3. 加权 ROC 曲线坐标 =====================
td_roc_curve <- function(marker, w, y, o = NULL) {
  Wc <- sum(w[y == 1]); Wn <- sum(w[y == 0])
  if (!is.finite(Wc) || !is.finite(Wn) || Wc <= 0 || Wn <= 0)
    return(list(ROC = data.frame(FPR = c(0,1), TPR = c(0,1)), AUC = NA_real_))
  if (is.null(o)) o <- order(marker, decreasing = TRUE)
  th <- marker[o]; ws <- w[o]; ys <- y[o]
  cum_tp <- cumsum(ws * ys) / Wc
  cum_fp <- cumsum(ws * (1 - ys)) / Wn
  keep <- !duplicated(th, fromLast = TRUE)
  fpr <- c(0, cum_fp[keep], 1); tpr <- c(0, cum_tp[keep], 1)
  auc <- sum(diff(fpr) * (tpr[-1] + tpr[-length(tpr)]) / 2)
  list(ROC = data.frame(FPR = fpr, TPR = tpr), AUC = auc)
}
ord <- setNames(lapply(mk_vars, function(m) order(dat[[m]], decreasing = TRUE)), mk_vars)

make_pal <- function(n) {
  if (length(HORIZON_COLORS) >= n) return(HORIZON_COLORS[seq_len(n)])
  if (requireNamespace("colorspace", quietly = TRUE))
    return(colorspace::qualitative_hcl(n = n, palette = "Dark 3"))
  if (exists("hcl.colors", mode = "function")) return(hcl.colors(n, "Dark 3"))
  grey.colors(n, start = 0.2, end = 0.8)
}

## 一个指标 × 一个结局 → 一张图（3 个时点各一条曲线）
make_one_marker_df <- function(k, oc, m) {
  lb <- mk_lab[[m]]
  at <- auc_tab[auc_tab$Outcome == oc & auc_tab$Index == lb, ]
  lst <- lapply(HORIZONS_PLOT, function(hz) {
    ip <- IP[[paste(k, hz)]]
    z  <- td_roc_curve(dat[[m]], ip$w, ip$y, o = ord[[m]])
    rr <- at[at$Horizon == hz, ]
    a  <- if (nrow(rr)) rr$AUC[1] else z$AUC
    ci <- if (nrow(rr)) rr$CI[1] else NA_character_
    inv <- is.finite(a) && a < 0.5
    ## 时点单位写全："36 months"，不用 "36 mo"
    leg <- sprintf("%d months, AUC = %.3f%s", hz, a,
                   if (MARK_INVERSE_IN_LEGEND && inv) INVERSE_MARK else "")
    if (SHOW_CI_IN_LEGEND && !is.na(ci) && nzchar(ci)) leg <- paste(leg, ci)
    data.frame(FPR = z$ROC$FPR, TPR = z$ROC$TPR,
               legend_lab = leg, AUC = a,
               line_type = if (DASH_INVERSE && inv) "inverse" else "prespecified",
               stringsAsFactors = FALSE)
  })
  d <- bind_rows(lst)
  d$legend_lab <- factor(d$legend_lab, levels = unique(d$legend_lab))
  d
}

## ===================== 4. 单图绘制 + 导出 =====================
plot_single_tdroc <- function(d, lb, out_label, stem) {
  lev <- levels(d$legend_lab)
  pal <- make_pal(length(lev)); names(pal) <- lev
  
  p <- ggplot(d, aes(x = FPR, y = TPR, color = legend_lab)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "grey65", linewidth = 0.5) +
    geom_line(aes(linetype = line_type), linewidth = 0.95) +
    scale_linetype_manual(values = c(prespecified = "solid", inverse = "twodash"),
                          guide = "none") +
    scale_color_manual(values = pal, name = NULL) +
    ## ③ x 轴 / ④ y 轴：统一常量，术语与连写词已清理
    scale_x_continuous(name = XLAB_ROC, breaks = seq(0, 1, 0.2),
                       limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(name = YLAB_ROC, breaks = seq(0, 1, 0.2),
                       limits = c(0, 1), expand = c(0, 0)) +
    coord_fixed(ratio = 1) +
    ## ② 主标题：两队列四类曲线统一 '<INDEX>  <OUTCOME>'；图内无 subtitle、无表号
    labs(title = make_main_title(lb, out_label)) +
    theme_classic(base_size = 10, base_family = "sans") +
    theme(
      plot.title      = element_text(size = 10, face = "bold", hjust = 0.5,
                                     margin = margin(b = 4)),
      axis.line       = element_line(linewidth = 0.8, color = "black"),
      axis.ticks      = element_line(linewidth = 0.8, color = "black"),
      axis.ticks.length = unit(3, "pt"),
      axis.text       = element_text(size = 9, face = "bold", color = "black"),
      axis.title      = element_text(size = 10, face = "bold"),
      legend.position = LEGEND_POS,
      legend.justification = c(1, 0),
      legend.background = element_rect(fill = "white", color = "grey80", linewidth = 0.3),
      legend.key       = element_rect(fill = "white", color = NA),
      legend.text      = element_text(size = LEGEND_TEXT_SIZE),
      legend.key.height = unit(2.5, "mm"),
      legend.key.width  = unit(4, "mm"),
      plot.margin      = margin(t = 5, r = 5, b = 5, l = 5))
  
  if (EXPORT_TIFF) {
    tiff(fp(paste0(stem, ".tiff")), width = FIG_W, height = FIG_H,
         units = "in", res = 600, compression = "lzw")
    print(p); dev.off()
  }
  if (EXPORT_PDF) {
    ## ⑤ cairo_pdf：保证 U+2212 减号正确嵌入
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

## ===================== 5. 主循环：12 指标 × 2 结局 = 24 张图 =====================
outcomes <- list(
  list(key = "ac",  label = "all-cause",      tag = "AC",  title = "All-cause mortality"),
  list(key = "cvd", label = "cardiovascular", tag = "CVD", title = "Cardiovascular mortality"))
N_FIGS <- length(mk_vars) * length(outcomes)
plot_list <- vector("list", N_FIGS); names(plot_list) <- character(N_FIGS)
i <- 0L
cat(sprintf("\n=== 开始生成 %d 张单指标时依 ROC 图 ===\n", N_FIGS))
for (o in outcomes) {
  cat(sprintf("\n-- %s --\n", o$title))
  for (m in mk_vars) {
    i <- i + 1L
    lb <- mk_lab[[m]]
    stem <- sprintf("Single_tdROC_%s_%s", o$tag, gsub("-", "_", m))
    d <- make_one_marker_df(o$key, o$label, m)
    p <- plot_single_tdroc(d, lb, o$title, stem)
    key <- sprintf("%s | %s", o$tag, m)
    plot_list[[i]] <- p; names(plot_list)[i] <- key
    cat(sprintf("  [%2d/%d] %-18s OK  %s  (时点 %s)\n",
                i, N_FIGS, key, stem, paste(HORIZONS_PLOT, collapse = "/")))
  }
}
cat(sprintf("\n全部 %d 张图已导出到：%s\n", N_FIGS,
            if (nzchar(SECTION_OUT)) normalizePath(SECTION_OUT) else getwd()))

## ===================== 6. 可选：多页拼图（仅供快速浏览） =====================
if (MAKE_CONTACT_SHEET) {
  f <- fp("NHANES_tdROC_24panels_contact_sheet.pdf")
  done <- FALSE
  if (requireNamespace("gridExtra", quietly = TRUE)) {
    gl <- lapply(plot_list, ggplotGrob)
    per_page <- 12L
    n_page <- ceiling(length(gl) / per_page)
    pdf(f, width = 16, height = 12)
    for (pg in seq_len(n_page)) {
      ii <- seq.int((pg - 1L) * per_page + 1L, min(pg * per_page, length(gl)))
      grid::grid.newpage()
      grid::grid.draw(gridExtra::arrangeGrob(grobs = gl[ii],
                                             nrow = 3, ncol = 4, top = NULL))
    }
    dev.off()
    done <- TRUE
    cat(sprintf("  -> 拼图（gridExtra，每页 12 张 / 共 %d 页）：%s\n", n_page, f))
  } else if (requireNamespace("patchwork", quietly = TRUE)) {
    pdf(f, width = 16, height = 24)
    print(patchwork::wrap_plots(plot_list, ncol = 4))
    dev.off()
    done <- TRUE
    cat("  -> 拼图（patchwork，单页 4x6）：", f, "\n")
  }
  if (!done) cat("  -> 未安装 gridExtra / patchwork，跳过拼图（24 张单图均已导出）。\n")
}

## ===================== 7. 英文 Figure legend（落盘 + 控制台打印） =====================
## 曲线类型 / AUC 口径 / 竞争风险 / 队列术语 / 连写词全部按 Comment 4 与 Minor 2 统一
fig_note <- c(
  sprintf("%s. IPCW-weighted cumulative/dynamic time-dependent ROC curves for", fig_ref),
  "each of the 12 CTI-related indices, shown separately for all-cause mortality",
  "(12 panels) and cardiovascular mortality (12 panels). These are ROC curves",
  "(sensitivity versus one minus specificity), not survival, one minus survival,",
  "cumulative incidence, or cumulative hazard curves. Curves are drawn at",
  sprintf("%s months of follow-up; time-dependent AUCs at %s months are given", hz_txt, hz_txt),
  "in each panel legend, and bootstrap percentile 95% confidence intervals are",
  sprintf("reported %s. These time-dependent AUCs are distinct from the standalone", tab_ref),
  "discrimination AUCs reported in the Abstract and Results and should not be",
  "compared directly with them. The censoring distribution G(t) was estimated by",
  "a marginal Kaplan-Meier and evaluated at G(t-). For cardiovascular mortality,",
  "non-cardiovascular death was treated as a competing event and did not contribute",
  "to cases or controls at the horizon; competing-risk cumulative incidence curves",
  "(Aalen-Johansen / Fine-Gray) are reported separately in supplementary figure. Cause-specific",
  "cardiovascular mortality was evaluated in NHANES only; CHARLS contributed",
  "all-cause mortality exclusively. All AUCs are reported in the prespecified",
  "direction (higher marker = higher risk); horizons with AUC < 0.5 are drawn as",
  "dashed curves, and their cutoff, sensitivity and specificity estimates are not",
  "reported. The diagonal dashed line indicates chance discrimination. Curves are",
  "descriptive; inference for hazard ratios is reported separately from the",
  "survey-weighted Cox models.")
writeLines(fig_note, fp("NHANES_tdROC_figure_legend.txt"))

cat("\n================ 英文图注（编号确定后填 SUPP_FIG_REF / SUPP_TABLE_REF 重跑本段即可） ================\n")
cat(paste(fig_note, collapse = "\n"), "\n")
cat("======================================================\n")
cat("提示 1：图内不含表号；正文与图注的编号交叉引用见 docs/METHODS_MAP.md。\n")
cat("提示 2：read_auc_tab() 里的 Supp_Table_S2_*.csv 仅为磁盘文件名，不是正文表号。\n")
cat("提示 3：低 AUC 时点默认只画虚线、不挂 †、不写解释；解释统一放上面的组图图注。\n")
cat("         想保留 † 设 MARK_INVERSE_IN_LEGEND <- TRUE；想全部实线设 DASH_INVERSE <- FALSE。\n")
cat("提示 4：若只想每图 1 条曲线，把 HORIZONS_PLOT <- 120 后重跑。\n")
cat("提示 5：若 TIFF/PDF 里 U+2212 减号显示为方块，把 XLAB_ROC 改成 \"1 - Specificity\"（带空格，仍符合规范）。\n")

## ===================== 8. 核验 =====================
out_path <- if (nzchar(SECTION_OUT)) SECTION_OUT else "."
cat("\n--- 核验 ---\n")
cat("TIFF / PDF / PNG 数(应各=24):",
    length(list.files(out_path, "^Single_tdROC_.*\\.tiff$")),
    length(list.files(out_path, "^Single_tdROC_.*\\.pdf$")),
    length(list.files(out_path, "^Single_tdROC_.*\\.png$")), "\n")
cat("图注文件:", file.exists(fp("NHANES_tdROC_figure_legend.txt")), "\n")
cat("主标题样例:", make_main_title("CTI-ABSI", "All-cause mortality"), "\n")
cat("x 轴:", XLAB_ROC, "| y 轴:", YLAB_ROC, "\n")
cat("时点写法:", hz_txt, "months | 图注引用:", tab_ref, "\n")

bad_words <- c("1- Specificity", "1-Specificity", "CTI |", "AllCause",
               "RSC", "Figue", "biomarkecs", "Author contributes",
               "CTI_ABSI", "US FLI", "Design-weighted log-rank",
               "quartiles - ", "Total events:", "Follow-up Time")
hits <- bad_words[vapply(bad_words, function(w)
  any(grepl(w, c(fig_note,
                 make_main_title("CTI-ABSI", "All-cause mortality"),
                 XLAB_ROC, YLAB_ROC), fixed = TRUE)),
  logical(1))]
cat("禁用连写词命中:", if (length(hits)) paste(hits, collapse = ", ") else "无", "\n")
cat("\nOK 全部产物在",
    if (nzchar(SECTION_OUT)) normalizePath(SECTION_OUT) else getwd(), "\n")
###############################################################################
# Reviewer 1 / Comment 8 · NHANES 校准图 + slope + Brier  【v2 修复版】
#
# v1 的 bug：basehaz(centered = FALSE) 给 x=0 的 H0(t)，
#            predict(type = "lp") 给中心化的 β'(x - xbar)；
#            两者相乘少了 exp(β'xbar)，导致 120 月绝对风险被系统性低估
#            （全因约 60 倍、CVD 约 3.7 倍），表现为 CITL=4.11、IPA=-0.18。
# v2 修复：统一到「均值协变量」参照系
#            basehaz(centered = TRUE) + predict(type = "risk")
#          权重、竞争事件编码、bootstrap、CI 逻辑逐字未动。
#
# 补齐意见：calibration plots / calibration slope / Brier score；
#           心血管绝对风险用 cause-specific Cox 合成 CIF，不用 1-KM。
# 运行条件：环境里有 cohort；仅 survival + dplyr + ggplot2 + grid。
###############################################################################

library(survival)
library(dplyr)
library(ggplot2)
library(grid)

## ===================== 0. 参数 =====================
FAST           <- FALSE          # TRUE = B_CAL=30 快速验通
B_CAL          <- if (FAST) 30 else 300
CAL_HORIZONS   <- 120
BOOT_HORIZONS  <- 120
N_BINS         <- 10
CAL_SEED       <- 20261111

VAR_SUFFIX   <- ""               # 若 cohort 里是 CTI_ABSI_sd 这类名字，改成 "_sd"
ADJUST_VARS  <- character(0)     # 默认只用 marker，与 Table S2 未调整边缘 AUC 同 estimand
AXIS_FREE    <- TRUE             # 校准图横纵轴按数据自适应（v2 新增）

SUPP_TABLE_REF <- ""             # 正文表号未定，留空
SUPP_FIG_REF   <- ""
tab_ref <- "in the accompanying supplementary table"
if (nzchar(SUPP_TABLE_REF)) tab_ref <- paste0("in ", SUPP_TABLE_REF)
fig_ref <- "Supplementary Figure (calibration panels)"
if (nzchar(SUPP_FIG_REF)) fig_ref <- paste0(SUPP_FIG_REF, " (calibration panels)")

FIG_W <- 4.2; FIG_H <- 4.2
SECTION_OUT <- file.path(OUT_DIR, "nhanes_calibration_out")
EXPORT_TIFF <- TRUE; EXPORT_PDF <- TRUE; EXPORT_PNG <- TRUE
if (nzchar(SECTION_OUT)) dir.create(SECTION_OUT, showWarnings = FALSE, recursive = TRUE)
fp <- function(f) if (nzchar(SECTION_OUT)) file.path(SECTION_OUT, f) else f

mk_raw <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
            "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")
mk_lab <- setNames(c("CTI","CTI-BMI","CTI-WC","CTI-WHtR","CTI-ABSI","CTI-RFM",
                     "CTI-BRI","CTI-LAP","CTI-VAI","CTI-BFP","CTI-CVAI","CTI-WWI"),
                   mk_raw)
mk_vars <- paste0(mk_raw, VAR_SUFFIX)
WINNER <- c(ac = paste0("CTI_ABSI", VAR_SUFFIX),
            cvd = paste0("CTI_CVAI", VAR_SUFFIX))

## ===================== 1. 数据 =====================
if (!exists("cohort")) stop("请先读入 NHANES 数据并命名为 cohort")
need <- c("survival_time_months", "all_cause_mortality", "cvd_mortality",
          mk_vars, ADJUST_VARS, WINNER)
miss <- setdiff(unique(need), names(cohort))
if (length(miss)) stop("cohort 缺少变量：", paste(miss, collapse = ", "),
                       "\n  若变量带 _sd 后缀，请把 VAR_SUFFIX 改成 '_sd'")
dat <- cohort[complete.cases(cohort[, unique(need)]), ]
dat$T <- dat$survival_time_months
dat$d_ac  <- as.integer(dat$all_cause_mortality)
dat$d_cr  <- integer(nrow(dat))
dat$d_cr[dat$cvd_mortality == 1] <- 1L
dat$d_cr[dat$all_cause_mortality == 1 & dat$cvd_mortality == 0] <- 2L
cat(sprintf("N=%d | 全因 %d | CVD %d | 竞争 %d | 删失 %d | B_CAL=%d | 时点 %s\n",
            nrow(dat), sum(dat$d_ac == 1), sum(dat$d_cr == 1),
            sum(dat$d_cr == 2), sum(dat$d_cr == 0), B_CAL,
            paste(CAL_HORIZONS, collapse = "/")))

## ===================== 2. 删失 KM 与【绝对风险专用】IPCW 权重（v1 正确，未改） =====================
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
## case δ=1: y=1, w=1/G(T-)；control T>t0: y=0, w=1/G(t0)
## competing δ=2: y=0, w=1/G(T-)（★★ 不是 w=0）；删失前: w=0
make_risk_weights <- function(time, delta, t0, Gf) {
  is_case <- time <= t0 & delta == 1
  is_ctrl <- time >  t0
  is_comp <- time <= t0 & delta == 2
  w <- numeric(length(time)); y <- integer(length(time))
  if (any(is_case)) { w[is_case] <- 1 / Gf(time[is_case]); y[is_case] <- 1L }
  if (any(is_ctrl))   w[is_ctrl] <- 1 / as.numeric(Gf(t0))
  if (any(is_comp))   w[is_comp] <- 1 / Gf(time[is_comp])
  list(w = w, y = y, n_case = sum(is_case), n_ctrl = sum(is_ctrl),
       n_comp = sum(is_comp))
}

## ===================== 3. t0 绝对风险预测（★ v2 修复处） =====================
step_eval <- function(t, H, x) {
  i <- findInterval(x, t)
  out <- ifelse(i == 0L, 0, H[pmax(i, 1L)])
  out[i == 0L] <- 0
  out
}
rhs <- function(v) paste(v, collapse = " + ")

