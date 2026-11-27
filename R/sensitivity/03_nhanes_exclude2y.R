# ============================================================================
# 03_nhanes_exclude2y.R
# Role:    Sensitivity / heterogeneity
# Content: NHANES exclusion of deaths within 2 years
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


# ============================================================
# NHANES敏感性分析：排除两年内死亡（保持MASLD定义不变）
# ★ 已扩展至全部12个CTI指标
# ============================================================

# --------- 0. 加载必要包 ---------
library(survival)
library(survey)
library(dplyr)
library(purrr)
library(tidyr)
library(writexl)

# --------- 1. 加载已完成的cohort数据 ---------
if(!exists("cohort")) {
  if(file.exists("cohort_imputed_single.rds")) {
    cohort <- readRDS("cohort_imputed_single.rds")
    cat("✓ 已加载 cohort_imputed_single.rds\n")
  } else if(file.exists("NHANES_MASLD_CTI_cohort.rds")) {
    cohort <- readRDS("NHANES_MASLD_CTI_cohort.rds")
    cat("✓ 已加载 NHANES_MASLD_CTI_cohort.rds\n")
  } else {
    stop("未找到cohort数据，请先运行主分析代码")
  }
}

cohort_original <- cohort

# --------- 2. 排除两年内死亡 ---------
cat("\n========== 敏感性分析：排除两年内死亡 ==========\n")
cat(sprintf("原始cohort人数: %d\n", nrow(cohort)))

if(!"survival_time_months" %in% names(cohort)) {
  stop("cohort中缺少survival_time_months变量")
}

cohort <- cohort %>%
  mutate(
    survived_beyond_2years = ifelse(survival_time_months >= 24, 1, 0),
    died_within_2years = ifelse(survival_time_months < 24 & all_cause_mortality == 1, 1, 0)
  )

n_died_within_2y <- sum(cohort$died_within_2years == 1, na.rm = TRUE)
n_survived_beyond_2y <- sum(cohort$survived_beyond_2years == 1, na.rm = TRUE)

cat(sprintf("两年内死亡人数: %d (%.1f%%)\n", n_died_within_2y, n_died_within_2y/nrow(cohort)*100))
cat(sprintf("生存超过2年人数: %d (%.1f%%)\n", n_survived_beyond_2y, n_survived_beyond_2y/nrow(cohort)*100))

cohort_sens <- cohort %>% filter(died_within_2years == 0)

cat(sprintf("排除后cohort人数: %d (排除%d人)\n", nrow(cohort_sens), n_died_within_2y))

cat("\n结局事件数变化:\n")
cat(sprintf("全因死亡 - 原始: %d, 排除后: %d (减少%d)\n",
            sum(cohort$all_cause_mortality == 1, na.rm = TRUE),
            sum(cohort_sens$all_cause_mortality == 1, na.rm = TRUE),
            sum(cohort$all_cause_mortality == 1, na.rm = TRUE) -
              sum(cohort_sens$all_cause_mortality == 1, na.rm = TRUE)))
cat(sprintf("心血管死亡 - 原始: %d, 排除后: %d (减少%d)\n",
            sum(cohort$cvd_mortality == 1, na.rm = TRUE),
            sum(cohort_sens$cvd_mortality == 1, na.rm = TRUE),
            sum(cohort$cvd_mortality == 1, na.rm = TRUE) -
              sum(cohort_sens$cvd_mortality == 1, na.rm = TRUE)))

# --------- 3. 重新计算权重 ---------
cat("\n--------- 重新计算权重 ---------\n")

required_weight_vars <- c("SDMVPSU", "SDMVSTRA", "WTSAF2YR", "WTSAF4YR", "cycle")
missing_vars <- setdiff(required_weight_vars, names(cohort_sens))
if(length(missing_vars) > 0) {
  stop(paste("缺少权重相关变量:", paste(missing_vars, collapse = ", ")))
}

total_cycles <- 8
cohort_sens <- cohort_sens %>%
  mutate(
    is_9902 = cycle %in% c("1999-2000", "2001-2002"),
    w_adj = case_when(
      is_9902 & !is.na(WTSAF4YR) ~ WTSAF4YR * (2/total_cycles),
      !is_9902 & !is.na(WTSAF2YR) ~ WTSAF2YR * (1/total_cycles),
      TRUE ~ NA_real_
    )
  ) %>%
  filter(!is.na(w_adj), w_adj > 0)

cat(sprintf("加权后样本量: %.0f\n", sum(cohort_sens$w_adj)))

# --------- 4. 重新计算CTI四分位数和标准化（★ 核心修改：扩展至12个指标）---------
cat("\n--------- 重新计算CTI四分位数 ---------\n")

# ★★★ 修改点1：exposures 扩展为全部12个指标 ★★★
exposures <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
               "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
               "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")

# ★★★ 修改点2：安全检查，确保所有原始列都存在 ★★★
missing_exp <- setdiff(exposures, names(cohort_sens))
if(length(missing_exp) > 0) {
  stop(paste("cohort_sens中缺少以下暴露变量:", paste(missing_exp, collapse = ", "),
             "\n请确保主分析中已将这些指标加入cohort"))
}

for(exp in exposures) {
  q_var <- paste0(exp, "_Q")

  q_cuts <- quantile(cohort_sens[[exp]], probs = c(0.25, 0.5, 0.75), na.rm = TRUE)

  cohort_sens[[q_var]] <- cut(
    cohort_sens[[exp]],
    breaks = c(-Inf, q_cuts, Inf),
    labels = c("Q1", "Q2", "Q3", "Q4"),
    include.lowest = TRUE
  )

  cohort_sens[[paste0(exp, "_Q_num")]] <- as.numeric(cohort_sens[[q_var]])

  cat(sprintf("%s 四分位数分界点: Q1<%.3f, Q2<%.3f, Q3<%.3f\n",
              exp, q_cuts[1], q_cuts[2], q_cuts[3]))
}

# ★★★ 修改点3：标准化扩展为全部12个指标 ★★★
cohort_sens <- cohort_sens %>%
  mutate(across(all_of(exposures),    # 用 all_of() 更安全
                ~ (. - mean(., na.rm = TRUE)) / sd(., na.rm = TRUE),
                .names = "{.col}_sd"))

cat("\n✓ 全部12个指标的四分位数和标准化已完成\n")

# --------- 5. 创建新的survey设计对象 ---------
cat("\n--------- 创建survey设计对象 ---------\n")

options(survey.lonely.psu = "adjust")
options(survey.adjust.domain.lonely = TRUE)

nhanes_design_sens <- svydesign(
  id = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~w_adj,
  data = cohort_sens,
  nest = TRUE
)

cat(sprintf("设计对象创建成功: %d 个PSU, %d 个strata\n",
            length(unique(cohort_sens$SDMVPSU)),
            length(unique(cohort_sens$SDMVSTRA))))

# --------- 6. 定义协变量（不变）---------
covar_model2 <- "RIDAGEYR + RIAGENDR"
covar_model3 <- paste(
  covar_model2,
  "+ race_ethnicity_label + education_level + pir_level + marital_status",
  "+ smoking_status + drinking_status",
  "+ cvd_hist_label + diabetes_hist_label + hypertension_hist_label + dyslipidemia_hist_label"
)

# --------- 7. 运行Cox回归（无需修改，循环自动适配12个指标）---------
cat("\n========== 运行Cox回归分析 ==========\n")

results_sens <- list()
outcomes <- c("all_cause_mortality", "cvd_mortality")
outcome_labels <- c("All-cause mortality", "Cardiovascular mortality")

extract_cox_results <- function(model, row_index = 1) {
  if(is.null(model)) return(c(HR = NA, CI_low = NA, CI_high = NA, P = NA))
  s <- summary(model)
  if(is.null(s$coefficients) || nrow(s$coefficients) < row_index) {
    return(c(HR = NA, CI_low = NA, CI_high = NA, P = NA))
  }
  coef_row <- s$coefficients[row_index, , drop = FALSE]
  conf_row <- s$conf.int[row_index, , drop = FALSE]
  hr <- as.numeric(conf_row[1, "exp(coef)"])
  ci_low <- as.numeric(conf_row[1, "lower .95"])
  ci_high <- as.numeric(conf_row[1, "upper .95"])
  p_val <- as.numeric(coef_row[1, "Pr(>|z|)"])
  return(c(HR = hr, CI_low = ci_low, CI_high = ci_high, P = p_val))
}

format_result <- function(res) {
  if(is.na(res["HR"])) return("-")
  p_str <- ifelse(is.na(res["P"]), "",
                  ifelse(res["P"] < 0.001, "<0.001", sprintf("%.3f", res["P"])))
  sprintf("%.3f (%.3f-%.3f), %s", res["HR"], res["CI_low"], res["CI_high"], p_str)
}

for(exp in exposures) {
  exp_sd <- paste0(exp, "_sd")
  q_var <- paste0(exp, "_Q")
  q_num <- paste0(exp, "_Q_num")

  cat(sprintf("\n================== %s ==================\n", exp))

  for(j in seq_along(outcomes)) {
    outcome <- outcomes[j]
    outcome_label <- outcome_labels[j]

    cat(sprintf("\n--- %s | %s ---\n", exp, outcome_label))

    # 连续变量
    formulas_cont <- list(
      Model1 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd)),
      Model2 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd, " + ", covar_model2)),
      Model3 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd, " + ", covar_model3))
    )

    models_cont <- lapply(formulas_cont, function(f) {
      tryCatch(svycoxph(f, design = nhanes_design_sens), error = function(e) NULL)
    })

    cat("连续变量 (per 1-SD):\n")
    for(model_name in names(models_cont)) {
      res <- extract_cox_results(models_cont[[model_name]], 1)
      cat(sprintf("  %s: %s\n", model_name, format_result(res)))
    }

    # 四分位数
    formulas_q <- list(
      Model1 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ factor(", q_var, ")")),
      Model2 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ factor(", q_var, ") + ", covar_model2)),
      Model3 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ factor(", q_var, ") + ", covar_model3))
    )

    models_q <- lapply(formulas_q, function(f) {
      tryCatch(svycoxph(f, design = nhanes_design_sens), error = function(e) NULL)
    })

    cat("四分位数 (参考: Q1):\n")
    for(q in c("Q2", "Q3", "Q4")) {
      cat(sprintf("  %s:\n", q))
      for(model_name in names(models_q)) {
        m <- models_q[[model_name]]
        if(is.null(m)) { cat(sprintf("    %s: -\n", model_name)); next }
        s <- summary(m)
        if(is.null(s$coefficients)) { cat(sprintf("    %s: -\n", model_name)); next }
        row_idx <- grep(q, rownames(s$coefficients), fixed = TRUE)
        if(length(row_idx) == 0) { cat(sprintf("    %s: -\n", model_name)); next }
        res <- extract_cox_results(m, row_idx[1])
        cat(sprintf("    %s: %s\n", model_name, format_result(res)))
      }
    }

    # 趋势检验
    formulas_trend <- list(
      Model1 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", q_num)),
      Model2 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", q_num, " + ", covar_model2)),
      Model3 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", q_num, " + ", covar_model3))
    )

    models_trend <- lapply(formulas_trend, function(f) {
      tryCatch(svycoxph(f, design = nhanes_design_sens), error = function(e) NULL)
    })

    cat("趋势检验:\n")
    for(model_name in names(models_trend)) {
      m <- models_trend[[model_name]]
      if(is.null(m)) { cat(sprintf("  %s: -\n", model_name)); next }
      s <- summary(m)
      if(is.null(s$coefficients) || nrow(s$coefficients) == 0) { cat(sprintf("  %s: -\n", model_name)); next }
      p_val <- s$coefficients[1, "Pr(>|z|)"]
      p_str <- ifelse(p_val < 0.001, "<0.001", sprintf("%.3f", p_val))
      cat(sprintf("  %s: P for trend = %s\n", model_name, p_str))
    }

    results_sens[[paste(exp, outcome, sep = "_")]] <- list(
      exposure = exp, outcome = outcome,
      models_cont = models_cont, models_q = models_q, models_trend = models_trend
    )
  }
}

# --------- 8. 生成结果表格（无需修改，自动适配12×2=24个组合）---------
cat("\n========== 生成结果表格 ==========\n")

create_summary_table <- function(exp, outcome) {
  res <- results_sens[[paste(exp, outcome, sep = "_")]]
  cont_results <- lapply(res$models_cont, function(m) extract_cox_results(m, 1))

  q_results <- list()
  q_var <- paste0(exp, "_Q")
  for(q in c("Q2", "Q3", "Q4")) {
    q_results[[q]] <- list()
    for(model_name in names(res$models_q)) {
      m <- res$models_q[[model_name]]
      if(!is.null(m)) {
        s <- summary(m)
        row_idx <- grep(q, rownames(s$coefficients), fixed = TRUE)
        if(length(row_idx) > 0) {
          q_results[[q]][[model_name]] <- extract_cox_results(m, row_idx[1])
        } else {
          q_results[[q]][[model_name]] <- c(HR = NA, CI_low = NA, CI_high = NA, P = NA)
        }
      } else {
        q_results[[q]][[model_name]] <- c(HR = NA, CI_low = NA, CI_high = NA, P = NA)
      }
    }
  }

  df <- data.frame(Variable = character(), Model1 = character(),
                   Model2 = character(), Model3 = character(), stringsAsFactors = FALSE)

  df <- rbind(df, data.frame(Variable = paste0(exp, " (per 1-SD)"),
                             Model1 = format_result(cont_results[[1]]),
                             Model2 = format_result(cont_results[[2]]),
                             Model3 = format_result(cont_results[[3]]), stringsAsFactors = FALSE))
  df <- rbind(df, data.frame(Variable = "Q1 (Reference)",
                             Model1 = "1.00 (Reference)", Model2 = "1.00 (Reference)", Model3 = "1.00 (Reference)", stringsAsFactors = FALSE))
  for(q in c("Q2", "Q3", "Q4")) {
    df <- rbind(df, data.frame(Variable = q,
                               Model1 = format_result(q_results[[q]][["Model1"]]),
                               Model2 = format_result(q_results[[q]][["Model2"]]),
                               Model3 = format_result(q_results[[q]][["Model3"]]), stringsAsFactors = FALSE))
  }

  trend_p_strs <- list(Model1 = "-", Model2 = "-", Model3 = "-")
  if(!is.null(res$models_trend)) {
    for(mdl_name in names(res$models_trend)) {
      m <- res$models_trend[[mdl_name]]
      if(!is.null(m)) {
        s <- summary(m)
        if(!is.null(s$coefficients) && nrow(s$coefficients) > 0) {
          p_val <- s$coefficients[1, "Pr(>|z|)"]
          trend_p_strs[[mdl_name]] <- ifelse(p_val < 0.001, "<0.001", sprintf("%.3f", p_val))
        }
      }
    }
  }
  df <- rbind(df, data.frame(Variable = "P for trend",
                             Model1 = trend_p_strs[["Model1"]],
                             Model2 = trend_p_strs[["Model2"]],
                             Model3 = trend_p_strs[["Model3"]], stringsAsFactors = FALSE))
  return(df)
}

# 生成单独表格（12指标 × 2结局 = 24个文件）
for(exp in exposures) {
  for(outcome in outcomes) {
    outcome_name <- ifelse(outcome == "all_cause_mortality", "AllCause", "CVD")
    filename <- paste0("Sensitivity_Exclude2yr_", exp, "_", outcome_name, ".xlsx")
    df <- create_summary_table(exp, outcome)
    write_xlsx(df, filename)
    cat(sprintf("已保存: %s\n", filename))
  }
}

# 生成合并表格
all_results_list <- list()
for(exp in exposures) {
  for(outcome in outcomes) {
    outcome_name <- ifelse(outcome == "all_cause_mortality", "AllCause", "CVD")
    df <- create_summary_table(exp, outcome)
    df$Exposure <- exp
    df$Outcome <- outcome_name
    all_results_list[[paste(exp, outcome_name)]] <- df
  }
}

combined_results <- do.call(rbind, all_results_list)
write_xlsx(combined_results, "Sensitivity_Exclude2yr_Combined.xlsx")
cat("\n✓ 已保存合并表格: Sensitivity_Exclude2yr_Combined.xlsx\n")
cat("✓✓✓ 敏感性分析全部完成！共生成 24 个单独表格 + 1 个合并表格 ✓✓✓\n")
