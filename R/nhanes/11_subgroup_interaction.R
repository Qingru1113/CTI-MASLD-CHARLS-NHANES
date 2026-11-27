# ============================================================================
# 11_subgroup_interaction.R
# Role:    Interaction
# Content: 288 formal interaction tests, design-based joint Wald, BH
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


## 0 · 用户开关
## =====================================================================

# Output files are written under SECTION_OUT defined in R/00_common.R.

## ★ 按你上传的「加权多变量 Cox 输出 Excel」主循环 covar_model3：不含 BMXBMI。
##   Earlier versions included a BMI term in Model 3; the frozen set does not.
ADD_BMXBMI <- FALSE

## TRUE  = 主表只放一个 P for interaction 列，且放 BH-adjusted
## FALSE = 主表同时放 nominal P 和 BH-adjusted P
SINGLE_INTERACTION_COL <- TRUE

if (!dir.exists(SECTION_OUT)) dir.create(SECTION_OUT, recursive = TRUE, showWarnings = FALSE)

## =====================================================================
## 1 · 基础对象与检查
## =====================================================================

if (!exists("cohort") || !is.data.frame(cohort)) {
  stop("当前环境中找不到 cohort。请先运行主 Cox 前的数据准备、插补和权重合并代码。")
}

exposures <- c(
  "CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
  "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
  "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI"
)
exp_sd_all <- paste0(exposures, "_sd")

outcomes <- c("all_cause_mortality", "cvd_mortality")
outcome_labels <- c("All-cause mortality", "Cardiovascular mortality")
outcome_short <- c("AllCause", "CVD")

## NHANES 主 Cox 输出 Excel 段的 Model 3：
## covar_model3 = covar_model2
##   + race_ethnicity_label + education_level + pir_level + marital_status
##   + smoking_status + drinking_status
##   + cvd_hist_label + diabetes_hist_label + hypertension_hist_label
##   + dyslipidemia_hist_label
COV3 <- c(
  "RIDAGEYR", "RIAGENDR",
  "race_ethnicity_label", "education_level", "pir_level", "marital_status",
  "smoking_status", "drinking_status",
  "cvd_hist_label", "diabetes_hist_label",
  "hypertension_hist_label", "dyslipidemia_hist_label"
)

if (ADD_BMXBMI) {
  COV3 <- append(COV3, "BMXBMI", after = which(COV3 == "drinking_status"))
}

cat("\n[Model 3 协变量集]\n")
print(COV3)

## 基础必需列检查
need_base <- unique(c(
  "survival_time_months",
  outcomes,
  "SDMVPSU", "SDMVSTRA", "w_adj",
  exp_sd_all,
  COV3,
  "BMXBMI",                  # 用于构造 bmi_group；是否进入 Model 3 由 ADD_BMXBMI 决定
  "RIDAGEYR", "RIAGENDR",
  "race_ethnicity_label", "education_level", "pir_level",
  "marital_status", "smoking_status", "drinking_status",
  "hypertension_hist_label", "diabetes_hist_label",
  "cvd_hist_label", "dyslipidemia_hist_label"
))

miss_base <- setdiff(need_base, names(cohort))
if (length(miss_base)) {
  stop("cohort 缺少以下必需列：\n", paste(miss_base, collapse = "\n"))
}

w_check <- suppressWarnings(as.numeric(as.character(cohort$w_adj)))
if (any(!is.finite(w_check) | w_check <= 0)) {
  stop("w_adj 存在非正值或缺失；请先核对合并空腹子样本权重。")
}

obs_events <- setNames(
  vapply(outcomes, function(o) {
    as.integer(sum(cohort[[o]] == 1, na.rm = TRUE))
  }, integer(1)),
  outcomes
)

cat("\n[结局事件数核对]\n")
print(obs_events)
if (!isTRUE(obs_events[["all_cause_mortality"]] == 2056L)) {
  warning("all_cause_mortality 事件数不是 2056，请核对 cohort 是否为主 Cox 分析对象。")
}
if (!isTRUE(obs_events[["cvd_mortality"]] == 687L)) {
  warning("cvd_mortality 事件数不是 687，请核对 cohort 是否为主 Cox 分析对象。")
}

## =====================================================================
## 2 · 构造亚组变量（沿用原 NHANES 亚组代码口径）
## =====================================================================

cohort$age_group <- ifelse(
  is.na(cohort$RIDAGEYR), NA_character_,
  ifelse(cohort$RIDAGEYR < 65, "<65", ">=65")
)

cohort$race_group <- case_when(
  is.na(cohort$race_ethnicity_label) ~ NA_character_,
  as.character(cohort$race_ethnicity_label) == "Non-Hispanic White" ~ "Non-Hispanic White",
  as.character(cohort$race_ethnicity_label) == "Non-Hispanic Black" ~ "Non-Hispanic Black",
  TRUE ~ "Other"
)

cohort$edu_group <- ifelse(
  is.na(cohort$education_level), NA_character_,
  ifelse(as.character(cohort$education_level) == "≤High school",
         "≤High school", ">High school")
)

cohort$pir_group <- ifelse(
  is.na(cohort$pir_level), NA_character_,
  ifelse(as.character(cohort$pir_level) == "<1.3", "<1.3", "≥1.3")
)

cohort$marital_group <- ifelse(
  is.na(cohort$marital_status), NA_character_,
  ifelse(as.character(cohort$marital_status) == "Married",
         "Married", "Not married")
)

cohort$smoke_group <- ifelse(
  is.na(cohort$smoking_status), NA_character_,
  ifelse(as.character(cohort$smoking_status) == "Yes", "Yes", "No")
)

cohort$drink_group <- ifelse(
  is.na(cohort$drinking_status), NA_character_,
  ifelse(as.character(cohort$drinking_status) == "No", "No", "Yes")
)

cohort$bmi_group <- ifelse(
  is.na(cohort$BMXBMI), NA_character_,
  ifelse(cohort$BMXBMI < 30, "<30", "≥30")
)

## 对关键标签做轻量核对
check_levels <- function(v, expected, label = v) {
  u <- unique(na.omit(as.character(cohort[[v]])))
  miss <- setdiff(expected, u)
  if (length(miss)) {
    warning(sprintf("[标签核对] %s 缺少预期水平：%s；实际水平：%s",
                    label, paste(miss, collapse = ", "),
                    paste(u, collapse = ", ")))
  }
}
check_levels("RIAGENDR", c("Male", "Female"), "Sex")
check_levels("hypertension_hist_label", c("No", "Yes"), "Hypertension")
check_levels("diabetes_hist_label", c("No", "Yes"), "Diabetes")
check_levels("cvd_hist_label", c("No", "Yes"), "CVD history")

## =====================================================================
## 3 · 亚组定义 + 共线协变量 drop 映射
## =====================================================================

## 若 Model 3 含 BMXBMI，且按 BMI 分层，则移除连续 BMXBMI，避免同义/共线；
## 若 Model 3 不含 BMXBMI，则无需 drop。
bmi_drop <- if (ADD_BMXBMI && "BMXBMI" %in% COV3) "BMXBMI" else character(0)

subgroup_list <- list(
  age_group = list(
    label = "Age (years)",
    levels = c("<65", ">=65"),
    drop = character(0)          # 与 CHARLS 一致：保留连续年龄项
  ),
  RIAGENDR = list(
    label = "Sex",
    levels = c("Male", "Female"),
    drop = "RIAGENDR"
  ),
  race_group = list(
    label = "Race/Ethnicity",
    levels = c("Non-Hispanic White", "Non-Hispanic Black", "Other"),
    drop = "race_ethnicity_label"
  ),
  edu_group = list(
    label = "Education",
    levels = c("≤High school", ">High school"),
    drop = "education_level"
  ),
  pir_group = list(
    label = "PIR",
    levels = c("<1.3", "≥1.3"),
    drop = "pir_level"
  ),
  marital_group = list(
    label = "Marital status",
    levels = c("Married", "Not married"),
    drop = "marital_status"
  ),
  smoke_group = list(
    label = "Smoking",
    levels = c("No", "Yes"),
    drop = "smoking_status"
  ),
  drink_group = list(
    label = "Alcohol consumption",
    levels = c("No", "Yes"),
    drop = "drinking_status"
  ),
  bmi_group = list(
    label = "BMI (kg/m²)",
    levels = c("<30", "≥30"),
    drop = bmi_drop
  ),
  hypertension_hist_label = list(
    label = "Hypertension",
    levels = c("No", "Yes"),
    drop = "hypertension_hist_label"
  ),
  diabetes_hist_label = list(
    label = "Diabetes",
    levels = c("No", "Yes"),
    drop = "diabetes_hist_label"
  ),
  cvd_hist_label = list(
    label = "CVD history",
    levels = c("No", "Yes"),
    drop = "cvd_hist_label"
  )
)

subgroup_vars <- names(subgroup_list)
miss_sub <- setdiff(subgroup_vars, names(cohort))
if (length(miss_sub)) {
  stop("cohort 缺少以下亚组变量：", paste(miss_sub, collapse = ", "))
}

for (sg_name in names(subgroup_list)) {
  sg_drop <- subgroup_list[[sg_name]]$drop
  bad_drop <- setdiff(sg_drop, COV3)
  if (length(bad_drop)) {
    warning(sprintf("[drop 核对] %s 的 drop 项不在 COV3：%s",
                    sg_name, paste(bad_drop, collapse = ", ")))
  }
}

label_to_sg <- setNames(
  names(subgroup_list),
  vapply(subgroup_list, function(z) z$label, character(1))
)

## =====================================================================
## 4 · 重建设计对象（必须在所有派生列之后）
## =====================================================================

nhanes_design <- svydesign(
  id      = ~SDMVPSU,
  strata  = ~SDMVSTRA,
  weights = ~w_adj,
  data    = cohort,
  nest    = TRUE
)

total_n <- nrow(cohort)
cat(sprintf("\n[设计对象] N = %d | PSU/strata 已按 SDMVPSU / SDMVSTRA 声明\n", total_n))

## =====================================================================
## 5 · 工具函数
## =====================================================================

fmt_p <- function(p) {
  if (length(p) != 1L || !is.finite(p)) return("")
  if (p < 0.001) "<0.001" else sprintf("%.3f", p)
}

fmt_g <- function(x) {
  if (length(x) != 1L || !is.finite(x)) return("NA")
  formatC(x, format = "g", digits = 4)
}

min_or_na <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) min(x) else NA_real_
}

fmt_hr_ci <- function(h) {
  if (all(is.finite(h[c("hr", "lo", "hi")]))) {
    sprintf("%.3f (%.3f-%.3f)",
            h[["hr"]], h[["lo"]], h[["hi"]])
  } else {
    "-"
  }
}

## 逐层 Cox：HR/CI/P 同源，优先用 robust SE；P 由 coef/se 手算
extract_hr <- function(fit, exp_var) {
  out <- c(hr = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_)
  if (is.null(fit)) return(out)
  
  s <- tryCatch(summary(fit), error = function(e) NULL)
  if (is.null(s) || is.null(s$coefficients)) return(out)
  
  cf <- s$coefficients
  idx <- which(rownames(cf) == exp_var)
  if (!length(idx)) {
    cat(sprintf("  !! 未找到暴露系数 %s；可用行名：%s\n",
                exp_var, paste(head(rownames(cf), 8), collapse = ", ")))
    return(out)
  }
  
  cn <- colnames(cf)
  bcol <- if ("coef" %in% cn) "coef" else cn[1]
  
  se_candidates <- unique(c(
    "robust se",
    "se(coef)",
    grep("^se\\(coef\\)$", cn, value = TRUE, ignore.case = TRUE),
    grep("^(se|std)", cn, value = TRUE, ignore.case = TRUE)
  ))
  se_col <- se_candidates[se_candidates %in% cn]
  
  if (!length(se_col)) {
    warning("找不到 SE 列；系数表列名：", paste(cn, collapse = " | "))
    return(out)
  }
  
  b  <- suppressWarnings(as.numeric(cf[idx[1], bcol]))
  se <- suppressWarnings(as.numeric(cf[idx[1], se_col[1]]))
  
  if (!is.finite(b) || !is.finite(se) || se <= 0) return(out)
  
  p <- 2 * pnorm(-abs(b / se))
  
  c(
    hr = exp(b),
    lo = exp(b - 1.96 * se),
    hi = exp(b + 1.96 * se),
    p  = p
  )
}

## 正式交互检验：design-based joint Wald
## 不使用第二段脚本里的 max(Pr(>|z|))，以保证 Race/Ethnicity 为 2 df joint test
wald_p <- function(fit, trm) {
  if (is.null(fit)) return(NA_real_)
  
  p <- tryCatch({
    tt <- regTermTest(fit, trm, method = "Wald")
    as.numeric(tt$p)[1]
  }, error = function(e) NA_real_)
  
  if (!is.finite(p)) {
    warning(sprintf("[交互检验失败] term = %s；该检验 P 将记为 NA", trm))
  }
  
  p
}

make_rhs_cov <- function(covars) {
  if (length(covars)) paste0(" + ", paste(covars, collapse = " + ")) else ""
}

## =====================================================================
## 6 · 主循环：12 暴露 × 2 结局 × 12 亚组 = 288 次交互检验
## =====================================================================

audit_list <- list()
event_check_list <- list()
table_count <- 0L

for (ei in seq_along(exposures)) {
  exp_label <- exposures[ei]
  exp_sd <- paste0(exp_label, "_sd")
  
  for (oj in seq_along(outcomes)) {
    outcome <- outcomes[oj]
    outcome_label <- outcome_labels[oj]
    o_short <- outcome_short[oj]
    table_id <- paste0(exp_label, "_", o_short)
    
    cat(sprintf("\n===== Processing: %s × %s =====\n", exp_label, outcome_label))
    
    all_results_list <- list()
    p_by_sg <- setNames(
      rep(NA_real_, length(subgroup_list)),
      names(subgroup_list)
    )
    
    for (sg_name in names(subgroup_list)) {
      sg <- subgroup_list[[sg_name]]
      sg_label <- sg$label
      sg_levels <- sg$levels
      sg_drop <- sg$drop
      df_int <- length(sg_levels) - 1L
      
      ## 6.1 与该亚组对应的 Model 3 调整集
      covars <- setdiff(COV3, sg_drop)
      rhs_cov <- make_rhs_cov(covars)
      
      ## 6.2 正式交互检验：全队列 + exp × factor(subgroup) + Model 3 调整集
      fml_int <- as.formula(paste0(
        "Surv(survival_time_months, ", outcome, ") ~ ",
        exp_sd, " * factor(", sg_name, ")",
        rhs_cov
      ))
      
      fit_int <- tryCatch(
        svycoxph(fml_int, design = nhanes_design),
        error = function(e) {
          cat(sprintf("  [交互模型失败] %s: %s\n", sg_name, conditionMessage(e)))
          NULL
        }
      )
      
      trm_int <- paste0(exp_sd, ":factor(", sg_name, ")")
      p_int <- wald_p(fit_int, trm_int)
      p_by_sg[sg_name] <- p_int
      
      ## audit 行：精确 P、df、table_id
      audit_list[[length(audit_list) + 1L]] <- data.frame(
        table_id = table_id,
        exposure = exp_label,
        outcome = outcome_label,
        outcome_short = o_short,
        subgroup_var = sg_name,
        subgroup_label = sg_label,
        df = as.integer(df_int),
        P_exact = p_int,
        stringsAsFactors = FALSE
      )
      
      ## 6.3 逐层 Cox + N / Events / HR / CI / P
      for (level in sg_levels) {
        idx <- which(
          !is.na(cohort[[sg_name]]) &
            as.character(cohort[[sg_name]]) == level
        )
        
        if (!length(idx)) next
        
        n_total <- length(idx)
        n_events <- as.integer(sum(cohort[[outcome]][idx], na.rm = TRUE))
        
        if (n_events < 5) {
          cat(sprintf("  Skip %s = %s（Events = %d < 5）\n",
                      sg_label, level, n_events))
          next
        }
        
        ## 与旧 NHANES 亚组代码一致：逐层重建设计对象
        ## 注意：这不会保留域外 PSU；表注会如实说明。
        sub_design <- tryCatch(
          svydesign(
            id = ~SDMVPSU,
            strata = ~SDMVSTRA,
            weights = ~w_adj,
            data = cohort[idx, ],
            nest = TRUE
          ),
          error = function(e) NULL
        )
        
        if (is.null(sub_design)) next
        
        fml_lvl <- as.formula(paste0(
          "Surv(survival_time_months, ", outcome, ") ~ ",
          exp_sd,
          rhs_cov
        ))
        
        fit_lvl <- tryCatch(
          svycoxph(fml_lvl, design = sub_design),
          error = function(e) {
            cat(sprintf("  [逐层模型失败] %s = %s: %s\n",
                        sg_label, level, conditionMessage(e)))
            NULL
          }
        )
        
        h <- extract_hr(fit_lvl, exp_sd)
        
        hr_ci <- fmt_hr_ci(h)
        p_str <- fmt_p(h[["p"]])
        n_pct <- sprintf("%d (%.1f%%)", n_total, 100 * n_total / total_n)
        
        all_results_list[[length(all_results_list) + 1L]] <- data.frame(
          Variable = sg_label,
          Subgroup = level,
          `N (unweighted %)` = n_pct,
          Events = n_events,
          `HR (95% CI)` = hr_ci,
          P = p_str,
          `P for interaction` = "",
          `P for interaction (BH-adjusted)` = "",
          stringsAsFactors = FALSE,
          check.names = FALSE
        )
      }
    }
    
    if (!length(all_results_list)) {
      warning("本表没有任何可输出行：", table_id)
      next
    }
    
    ## 6.4 每张 exposure-outcome 表内 12 个亚组做 BH-FDR
    p_adj <- setNames(
      rep(NA_real_, length(p_by_sg)),
      names(p_by_sg)
    )
    ok_p <- is.finite(p_by_sg)
    
    if (any(ok_p)) {
      p_adj[ok_p] <- p.adjust(p_by_sg[ok_p], method = "BH")
    } else {
      warning("本表所有交互 P 均为 NA：", table_id)
    }
    if (any(!ok_p)) {
      warning("本表存在 NA 交互 P，BH 仅在有限 P 子集内进行：", table_id)
    }
    
    ## 6.5 把 nominal / BH-adjusted 交互 P 写回每一行
    for (r in seq_along(all_results_list)) {
      sg_lbl <- as.character(all_results_list[[r]]$Variable)
      sg_name <- unname(label_to_sg[sg_lbl])
      
      if (is.na(sg_name)) next
      
      all_results_list[[r]]$`P for interaction` <-
        fmt_p(p_by_sg[[sg_name]])
      
      all_results_list[[r]]$`P for interaction (BH-adjusted)` <-
        fmt_p(p_adj[[sg_name]])
    }
    
    out <- dplyr::bind_rows(all_results_list)
    
    ## 6.6 输出列：默认只保留 BH-adjusted 交互 P
    if (SINGLE_INTERACTION_COL) {
      out$`P for interaction` <- NULL
      col_order <- c(
        "Variable",
        "Subgroup",
        "N (unweighted %)",
        "Events",
        "HR (95% CI)",
        "P",
        "P for interaction (BH-adjusted)"
      )
    } else {
      col_order <- c(
        "Variable",
        "Subgroup",
        "N (unweighted %)",
        "Events",
        "HR (95% CI)",
        "P",
        "P for interaction",
        "P for interaction (BH-adjusted)"
      )
    }
    
    out <- out[, col_order]
    
    filename <- file.path(
      SECTION_OUT,
      paste0("Subgroup_interaction_", exp_label, "_", o_short,
             "_Model3_weighted.xlsx")
    )
    writexl::write_xlsx(out, filename)
    table_count <- table_count + 1L
    
    ## 6.7 事件数核对：每个亚组变量各层 Events 之和
    ec <- aggregate(Events ~ Variable, data = out, FUN = sum)
    ec$table_id <- table_id
    ec$exposure <- exp_label
    ec$outcome <- outcome_label
    ec$Expected_events <- as.integer(obs_events[[outcome]])
    ec$Delta <- ec$Events - ec$Expected_events
    ec <- ec[, c("table_id", "exposure", "outcome", "Variable",
                 "Events", "Expected_events", "Delta")]
    event_check_list[[length(event_check_list) + 1L]] <- ec
    
    cat(sprintf("  Saved: %s | rows = %d | nominal<0.05 = %d/12 | within-BH q<0.05 = %d/12\n",
                basename(filename),
                nrow(out),
                sum(is.finite(p_by_sg) & p_by_sg < 0.05),
                sum(is.finite(p_adj) & p_adj < 0.05)))
  }
}

## =====================================================================
## 7 · 288 行 audit：精确 P + 全局 BH + 表内 BH
## =====================================================================

audit <- dplyr::bind_rows(audit_list)

expected_tests <- length(exposures) * length(outcomes) * length(subgroup_list)
stopifnot(nrow(audit) == expected_tests)

ok_all <- is.finite(audit$P_exact)

audit$P_BH_global <- NA_real_
audit$P_BH_global[ok_all] <- p.adjust(audit$P_exact[ok_all], method = "BH")

audit$P_BH_within <- NA_real_
for (tid in unique(audit$table_id)) {
  ii <- which(audit$table_id == tid & is.finite(audit$P_exact))
  if (length(ii)) {
    audit$P_BH_within[ii] <- p.adjust(audit$P_exact[ii], method = "BH")
  }
}

audit$P_nominal_lt05 <- is.finite(audit$P_exact) & audit$P_exact < 0.05
audit$q_global_lt05 <- is.finite(audit$P_BH_global) & audit$P_BH_global < 0.05
audit$q_within_lt05 <- is.finite(audit$P_BH_within) & audit$P_BH_within < 0.05

write.csv(
  audit,
  file.path(SECTION_OUT, "NHANES_Subgroup_interaction_audit_288_Model3.csv"),
  row.names = FALSE
)

event_check_all <- dplyr::bind_rows(event_check_list)
write.csv(
  event_check_all,
  file.path(SECTION_OUT, "NHANES_Subgroup_event_count_check_Model3.csv"),
  row.names = FALSE
)

bad_event <- event_check_all[
  is.finite(event_check_all$Delta) & event_check_all$Delta != 0,
]
if (nrow(bad_event)) {
  warning("部分亚组变量的 Events 合计不等于该结局总事件数；见 event_count_check 文件。若该亚组变量存在缺失，此差异可能是预期现象。")
}

## =====================================================================
## 8 · 表注文件
## =====================================================================

cov3_txt <- paste(COV3, collapse = " + ")

note <- c(
  "Subgroup and interaction analyses (NHANES, survey-weighted, fully adjusted Model 3):",
  "",
  "All stratum-specific and interaction models were fitted as survey-weighted Cox regressions using the combined fasting-subsample weights (WTSAF4YR × 2/8 for 1999–2002 and WTSAF2YR × 1/8 for the remaining six cycles), with SDMVPSU as primary sampling units and SDMVSTRA as strata.",
  "",
  sprintf("The fully adjusted Model 3 covariate set was identical to that used in the primary NHANES weighted Cox models: %s. Covariates defining or collinear with the stratifying variable were removed from the corresponding subgroup-specific and interaction models.",
          cov3_txt),
  "",
  "All-cause mortality and cardiovascular mortality were analysed separately. Cardiovascular mortality was modelled as a cause-specific outcome, with non-cardiovascular deaths censored; this is distinct from cumulative-incidence prediction analyses.",
  "",
  "Each of the 24 long-format tables corresponds to one exposure–outcome combination and reports stratum rows from 12 prespecified subgroup variables. Race/Ethnicity has three levels and all other subgroup variables are binary. N (unweighted %) and Events are unweighted counts and unweighted proportions of the 11,774-participant analytic sample; they are distinct from the survey-weighted percentages reported in the baseline characteristics table. If a subgroup variable had missing values, the corresponding stratum percentages may not sum to 100% and the stratum Events may sum to fewer than all cohort events; these differences are documented in the event-count check file.",
  "",
  "Hazard ratios and 95% confidence intervals were derived from design-based robust standard errors, and within-stratum P values were computed from the same coefficient/SE pair; model-based Wald P columns were not used. Subgroup-specific survey designs were reconstructed within each stratum, so out-of-domain PSUs were not retained for variance estimation; this differs from the CHARLS subgroup approach.",
  "",
  "Formal interaction tests were performed by adding the standardised exposure × subgroup product term to the full-cohort fully adjusted Model 3 and testing it with a design-based joint Wald test. Binary subgroup variables were tested with 1 degree of freedom; the three-level Race/Ethnicity variable was tested as a 2-degree-of-freedom joint effect. The same interaction P value is repeated within each subgroup variable block. Across the 24 tables there were 288 formal interaction tests.",
  "",
  "Interaction P values were obtained from exact model-based tests before rounding. Benjamini–Hochberg FDR correction was computed across the 12 subgroup tests within each exposure–outcome table; this is the primary correction family and matches the CHARLS within-exposure approach. A second, global correction across all 288 NHANES interaction tests was also computed. Exact unadjusted P values, global BH-adjusted values and within-table BH-adjusted values are provided in the 288-row audit table.",
  "",
  if (SINGLE_INTERACTION_COL) {
    "Only P for interaction (BH-adjusted) is shown in the main tables; unadjusted interaction P values and global 288-test BH-adjusted values are provided in the audit table."
  } else {
    "Both unadjusted P for interaction and P for interaction (BH-adjusted) are shown in the main tables; global 288-test BH-adjusted values are provided in the audit table."
  },
  "",
  "Interaction analyses are exploratory. Nominal or FDR-significant interaction P values are not used to nominate a preferred index, to claim robust effect modification, or as evidence of cross-population transportability. The primary NHANES analysis used multiple imputation with Rubin's rules; subgroup analyses were performed on the same analytic cohort used for the primary Cox models.",
  "",
  "Table numbering is recorded in docs/METHODS_MAP.md; generated files use neutral names."
)

writeLines(
  note,
  file.path(SECTION_OUT, "NHANES_Subgroup_interaction_footnote_Model3.txt")
)

## =====================================================================
## 9 · 总结输出
