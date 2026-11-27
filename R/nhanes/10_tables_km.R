# ============================================================================
# 10_tables_km.R
# Role:    Descriptive / Survival
# Content: baseline tables, weighted KM, cumulative hazard
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


single_hr <- sapply(seq_len(k), function(i) {
  f <- as.formula(paste0("Surv(survival_time_months, ", pool_tab$Outcome[i],
                         ") ~ ", mk_rhs(pool_tab$Exposure[i], pool_tab$Model[i])))
  as.numeric(exp(coef(fit_one(f, full_datasets[[1]]))[1]))
})

###############################################################################
###############################################################################
# 最终修正：分类变量简化 + 缺失填充，确保基线表无缺失
###############################################################################

# ----- 0. 修复 RIAGENDR（从原始数据恢复） -----
# 修复 RIAGENDR
if ("GEN.data" %in% ls()) {
  # 如果 cohort 中有 RIAGENDR，先移除（使用 base R）
  if ("RIAGENDR" %in% names(cohort)) {
    cohort <- cohort[, !names(cohort) %in% "RIAGENDR"]
  }
  # 合并 GEN.data 中的 RIAGENDR
  cohort <- merge(cohort, GEN.data[, c("SEQN", "RIAGENDR")], by = "SEQN", all.x = TRUE)
} else {
  stop("GEN.data 不存在，请提供包含 SEQN 和 RIAGENDR 的原始数据框")
}

# 确保 RIAGENDR 为 1 或 2，无缺失
cohort$RIAGENDR <- ifelse(cohort$RIAGENDR %in% c(1,2), cohort$RIAGENDR, NA)
cohort$RIAGENDR <- factor(cohort$RIAGENDR, levels = c(1,2), labels = c("Male", "Female"))
cat("RIAGENDR 缺失数：", sum(is.na(cohort$RIAGENDR)), "\n")

cohort <- cohort %>%
  mutate(
    race_ethnicity_label = factor(race_ethnicity_label, levels = c("Mexican American", "Other Hispanic","Non-Hispanic White",
                                                                   "Non-Hispanic Black","Other Race"))
  )
# ----- 1. 简化吸烟状况（仅依赖 SMQ020） -----
# SMQ020: 1=Yes, 2=No （是否吸过100支烟）
# 插补后 SMQ020 应无缺失（缺失仅9个，已插补）
cohort <- cohort %>%
  mutate(
    smoking_status = case_when(
      SMQ020 == 1 ~ "Yes",   # 曾经或现在吸烟
      SMQ020 == 2 ~ "No",    # 从不吸烟
      TRUE ~ NA_character_
    ),
    smoking_status = factor(smoking_status, levels = c("No", "Yes"))
  )

# ----- 2. 简化饮酒状况（仅依赖 ALQ110） -----
# ALQ110: 1=Yes, 2=No （是否喝过至少12杯酒）
# 注意：ALQ110 缺失较多（7958），但二次插补中我们未插补它，需要处理。
# 如果 ALQ110 仍有很多缺失，可以考虑使用 ALQ130（饮酒频率）或干脆移除。
# 这里我们使用 ALQ110，并对缺失进行快速插补（使用 mice 的 pmm 方法）
if (sum(is.na(cohort$ALQ110)) > 0) {
  library(mice)
  # 准备插补数据
  imp_data_drink <- cohort[, c("ALQ110", "RIDAGEYR", "RIAGENDR", "BMXBMI", 
                               "LBXGLU", "LBXTR", "CRP", "all_cause_mortality")]
  imp_data_drink$ALQ110 <- as.factor(imp_data_drink$ALQ110)
  imp_drink <- mice(imp_data_drink, m = 1, maxit = 5, method = "logreg", seed = 999, printFlag = FALSE)
  cohort$ALQ110 <- as.numeric(as.character(complete(imp_drink, 1)$ALQ110))
  cat("ALQ110 插补完成，缺失数：", sum(is.na(cohort$ALQ110)), "\n")
}

cohort <- cohort %>%
  mutate(
    drinking_status = case_when(
      ALQ110 == 1 ~ "Yes",
      ALQ110 == 2 ~ "No",
      TRUE ~ NA_character_
    ),
    drinking_status = factor(drinking_status, levels = c("No", "Yes"))
  )

# ----- 3. 合并症仅依赖自我报告 -----

# 3.1 心血管病史（MCQ160B-F 自我报告）
cohort <- cohort %>%
  mutate(
    cvd_hist_label = case_when(
      MCQ160B == 1 | MCQ160C == 1 | MCQ160D == 1 | MCQ160E == 1 | MCQ160F == 1 ~ "Yes",
      MCQ160B %in% c(1,2) & MCQ160C %in% c(1,2) & MCQ160D %in% c(1,2) & 
        MCQ160E %in% c(1,2) & MCQ160F %in% c(1,2) ~ "No",
      TRUE ~ NA_character_
    ),
    cvd_hist_label = factor(cvd_hist_label, levels = c("No", "Yes"))
  )

# 3.2 糖尿病史（仅 DIQ010 自我报告）
cohort <- cohort %>%
  mutate(
    diabetes_hist_label = case_when(
      DIQ010 == 1 ~ "Yes",
      DIQ010 == 2 ~ "No",
      TRUE ~ NA_character_
    ),
    diabetes_hist_label = factor(diabetes_hist_label, levels = c("No", "Yes"))
  )

# 3.3 高血压史（仅 BPQ020 自我报告）
cohort <- cohort %>%
  mutate(
    hypertension_hist_label = case_when(
      BPQ020 == 1 ~ "Yes",
      BPQ020 == 2 ~ "No",
      TRUE ~ NA_character_
    ),
    hypertension_hist_label = factor(hypertension_hist_label, levels = c("No", "Yes"))
  )

# 3.4 血脂异常史（仅 BPQ090D 自我报告）
cohort <- cohort %>%
  mutate(
    dyslipidemia_hist_label = case_when(
      dyslipidemia_hist == 1 ~ "Yes",
      dyslipidemia_hist == 0 ~ "No",
      TRUE ~ NA_character_
    ),
    dyslipidemia_hist_label = factor(dyslipidemia_hist_label, levels = c("No", "Yes"))
  )

# ----- 4. 检查所有分类变量缺失情况 -----
cat("\n最终分类变量缺失情况：\n")
final_cat_vars <- c("RIAGENDR", "race_ethnicity_label", "education_level", "pir_level",
                    "marital_status", "smoking_status", "drinking_status",
                    "cvd_hist_label", "diabetes_hist_label", "hypertension_hist_label", 
                    "dyslipidemia_hist_label")
for (v in final_cat_vars) {
  n_miss <- sum(is.na(cohort[[v]]))
  cat(v, ":", n_miss, "missing\n")
}

# 如果仍有缺失（例如 race_ethnicity_label 或 education_level 等），进行最后一次快速插补
vars_still_missing <- final_cat_vars[sapply(cohort[final_cat_vars], function(x) sum(is.na(x)) > 0)]
if (length(vars_still_missing) > 0) {
  cat("仍有缺失的变量：", vars_still_missing, "\n")
  # 对这些变量进行快速插补（使用多项式回归或逻辑回归）
  library(mice)
  imp_data_final <- cohort[, c(vars_still_missing, "RIDAGEYR", "RIAGENDR", "BMXBMI", 
                               "LBXGLU", "LBXTR", "CRP", "all_cause_mortality")]
  # 确保因子类型
  for (v in vars_still_missing) {
    imp_data_final[[v]] <- as.factor(imp_data_final[[v]])
  }
  imp_final <- mice(imp_data_final, m = 1, maxit = 5, seed = 777, printFlag = FALSE)
  completed_final <- complete(imp_final, 1)
  for (v in vars_still_missing) {
    cohort[[v]] <- completed_final[[v]]
  }
  cat("最终插补完成。\n")
}

# 再次检查
cat("\n最终缺失情况（二次检查）：\n")
for (v in final_cat_vars) {
  n_miss <- sum(is.na(cohort[[v]]))
  cat(v, ":", n_miss, "missing\n")
}

###############################################################################
# 修正版：加权基线表（按全因死亡状态分组）
# 分类变量：显示未加权计数（n）+ 加权百分比（%）
# 连续变量：显示加权中位数（Q1-Q3）
# 输出：Excel文件
###############################################################################

library(survey)
library(dplyr)
library(writexl)


# ----- 2. 创建survey设计对象 -----
nhanes_design <- svydesign(
  id = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~w_adj,
  data = cohort,
  nest = TRUE
)

# ----- 3. 定义变量列表 -----
continuous_vars <- c(
  "RIDAGEYR", "BMXBMI", "BMXWAIST",
  "LBXGLU", "LBXTR", "HDL", "LBXGH", "total_cholesterol", "LBDLDL",
  "CRP", "fasting_insulin",
  "LBXSATSI", "LBXSASSI", "LBXSGTSI", "LBXPLTSI", "creatinine", "LBXWBCSI", "LBXHGB",
  "US_FLI", "eGFR", "FIB4","ALP", "AL", "STB", "UA", "BUN", "Neutrophil", "Lymphocyte", "Monocyte", 
  "survival_time_months",
  # ... 其他变量 ...
  "CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
  "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
  "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI"
)
categorical_vars <- c(
  "RIAGENDR", "race_ethnicity_label", "education_level", "pir_level",
  "marital_status", "smoking_status", "drinking_status",
  "cvd_hist_label", "diabetes_hist_label", "hypertension_hist_label", "dyslipidemia_hist_label"
)

# ----- 4. 辅助函数 -----
# 连续变量：加权中位数(IQR)
weighted_median_iqr <- function(var, design) {
  formula <- as.formula(paste0("~", var))
  q <- svyquantile(formula, design, quantiles = c(0.25, 0.5, 0.75), na.rm = TRUE, ci = FALSE)
  vals <- as.numeric(coef(q))
  sprintf("%.2f (%.2f-%.2f)", vals[2], vals[1], vals[3])
}

# 分类变量：返回未加权计数 + 加权百分比
unweighted_n_weighted_pct <- function(var, design) {
  data <- design$variables
  n_unweighted <- table(data[[var]], useNA = "no")  # 未加权计数
  formula <- as.formula(paste0("~", var))
  wt <- svytable(formula, design, na.rm = TRUE)      # 加权频数
  pct <- round(prop.table(wt) * 100, 1)               # 加权百分比
  levels_names <- names(n_unweighted)
  result <- sapply(levels_names, function(lvl) {
    cnt <- n_unweighted[lvl]
    pc <- pct[lvl]
    sprintf("%.0f (%.2f)", cnt, pc)
  })
  return(result)
}

# ----- 5. 构建结果表 -----
table1_results <- data.frame(
  Variable = character(),
  Level = character(),
  Total = character(),
  Survivors = character(),
  Non_survivors = character(),
  P_value = character(),
  stringsAsFactors = FALSE
)

# 样本量行（未加权）
n_total <- nrow(cohort)
n_surv <- sum(cohort$all_cause_mortality == 0, na.rm = TRUE)
n_nonsurv <- sum(cohort$all_cause_mortality == 1, na.rm = TRUE)
table1_results <- rbind(table1_results, data.frame(
  Variable = "Sample size", Level = "",
  Total = as.character(n_total),
  Survivors = as.character(n_surv),
  Non_survivors = as.character(n_nonsurv),
  P_value = "", stringsAsFactors = FALSE
))

# 连续变量
for (var in continuous_vars) {
  if (!var %in% names(cohort)) next
  total_str <- weighted_median_iqr(var, nhanes_design)
  
  surv_design <- subset(nhanes_design, all_cause_mortality == 0)
  nonsurv_design <- subset(nhanes_design, all_cause_mortality == 1)
  
  surv_str <- weighted_median_iqr(var, surv_design)
  nonsurv_str <- weighted_median_iqr(var, nonsurv_design)
  
  formula_test <- as.formula(paste0(var, " ~ all_cause_mortality"))
  test <- svyranktest(formula_test, design = nhanes_design, test = "KruskalWallis")
  p_val <- ifelse(test$p.value < 0.001, "<0.001", sprintf("%.3f", test$p.value))
  
  table1_results <- rbind(table1_results, data.frame(
    Variable = var, Level = "",
    Total = total_str, Survivors = surv_str, Non_survivors = nonsurv_str,
    P_value = p_val, stringsAsFactors = FALSE
  ))
}

# 分类变量（修正版：未加权计数 + 加权百分比）
for (var in categorical_vars) {
  if (!var %in% names(cohort)) next
  if (!is.factor(cohort[[var]]) || nlevels(cohort[[var]]) < 2) {
    cat("Warning:", var, "is not a factor or has <2 levels, skipping.\n")
    next
  }
  
  total_vec <- unweighted_n_weighted_pct(var, nhanes_design)
  
  surv_design <- subset(nhanes_design, all_cause_mortality == 0)
  nonsurv_design <- subset(nhanes_design, all_cause_mortality == 1)
  
  surv_vec <- unweighted_n_weighted_pct(var, surv_design)
  nonsurv_vec <- unweighted_n_weighted_pct(var, nonsurv_design)
  
  formula_test <- as.formula(paste0("~", var, " + all_cause_mortality"))
  test <- tryCatch(svychisq(formula_test, design = nhanes_design, statistic = "Chisq"),
                   error = function(e) NULL)
  p_val <- ifelse(is.null(test), "", ifelse(test$p.value < 0.001, "<0.001", sprintf("%.3f", test$p.value)))
  
  levels_names <- levels(cohort[[var]])
  for (i in seq_along(levels_names)) {
    level <- levels_names[i]
    total_str <- total_vec[i]
    surv_str <- surv_vec[i]
    nonsurv_str <- nonsurv_vec[i]
    
    if (i == 1) {
      table1_results <- rbind(table1_results, data.frame(
        Variable = var, Level = level,
        Total = total_str, Survivors = surv_str, Non_survivors = nonsurv_str,
        P_value = p_val, stringsAsFactors = FALSE
      ))
    } else {
      table1_results <- rbind(table1_results, data.frame(
        Variable = "", Level = level,
        Total = total_str, Survivors = surv_str, Non_survivors = nonsurv_str,
        P_value = "", stringsAsFactors = FALSE
      ))
    }
  }
}

# ----- 6. 输出Excel -----
write_xlsx(table1_results, "weighted_table1_survivors_vs_nonsurvivors.xlsx")
cat("加权基线表已保存为: weighted_table1_survivors_vs_nonsurvivors.xlsx\n")
###############################################################################
# 修正版：加权基线表（按CTI及衍生指标四分位数分组）
# 分类变量：显示未加权计数（n）+ 加权百分比（%）
# 连续变量：显示加权中位数（Q1-Q3）
# 输出：4个Excel文件
###############################################################################

library(survey)
library(dplyr)
library(writexl)
# 1. 重新创建设计对象（基于最新的 cohort）
nhanes_design <- svydesign(
  id = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~w_adj,
  data = cohort,
  nest = TRUE
)

# 2. 重新创建四分位数分组（使用加权分位数）
exposures <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
               "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
               "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")
for (exp in exposures) {
  q_var <- paste0(exp, "_Q")
  q_cuts <- svyquantile(as.formula(paste0("~", exp)), 
                        design = nhanes_design, 
                        quantiles = c(0.25, 0.5, 0.75), 
                        na.rm = TRUE, ci = FALSE)
  cuts <- as.numeric(coef(q_cuts))
  cohort[[q_var]] <- cut(cohort[[exp]], 
                         breaks = c(-Inf, cuts, Inf), 
                         labels = c("Q1", "Q2", "Q3", "Q4"),
                         include.lowest = TRUE)
  cat("Updated", q_var, "\n")
}

# ----- 1. 确保cohort已包含所有变量并已插补，四分位数变量已创建（代码略，同前） -----

# 确保分类变量为因子（若还未转换）
categorical_vars <- c(
  "RIAGENDR", "race_ethnicity_label", "education_level", "pir_level",
  "marital_status", "smoking_status", "drinking_status",
  "cvd_hist_label", "diabetes_hist_label", "hypertension_hist_label", "dyslipidemia_hist_label"
)
for (v in categorical_vars) {
  if (v %in% names(cohort) && !is.factor(cohort[[v]])) {
    cohort[[v]] <- as.factor(cohort[[v]])
  }
}

# 重新创建设计对象
nhanes_design <- svydesign(
  id = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~w_adj,
  data = cohort,
  nest = TRUE
)

# ----- 2. 辅助函数 -----

# 连续变量：加权中位数（Q1-Q3）
weighted_median_iqr <- function(var, design) {
  formula <- as.formula(paste0("~", var))
  q <- svyquantile(formula, design, quantiles = c(0.25, 0.5, 0.75), na.rm = TRUE, ci = FALSE)
  vals <- as.numeric(coef(q))
  sprintf("%.2f (%.2f-%.2f)", vals[2], vals[1], vals[3])
}

# 分类变量：返回未加权计数 + 加权百分比
unweighted_n_weighted_pct <- function(var, design) {
  # 未加权计数（样本实际人数）
  data <- design$variables
  n_unweighted <- table(data[[var]], useNA = "no")  # 忽略缺失值（NA不计入）
  
  # 加权百分比
  formula <- as.formula(paste0("~", var))
  wt <- svytable(formula, design, na.rm = TRUE)
  pct <- round(prop.table(wt) * 100, 1)
  
  # 确保水平顺序一致
  levels_names <- names(n_unweighted)
  result <- sapply(levels_names, function(lvl) {
    cnt <- n_unweighted[lvl]
    pc <- pct[lvl]
    sprintf("%d (%.2f)", cnt, pc)
  })
  return(result)
}

# 生成单个暴露变量的基线表
generate_table1 <- function(exp_var, design, cont_vars, cat_vars) {
  q_var <- paste0(exp_var, "_Q")
  
  res <- data.frame(
    Characteristics = character(),
    Level = character(),
    Total = character(),
    Q1 = character(),
    Q2 = character(),
    Q3 = character(),
    Q4 = character(),
    P_value = character(),
    stringsAsFactors = FALSE
  )
  
  # 样本量行（未加权）
  n_total <- nrow(design$variables)
  n_by_q <- sapply(levels(design$variables[[q_var]]), function(lvl) sum(design$variables[[q_var]] == lvl, na.rm = TRUE))
  res <- rbind(res, data.frame(
    Characteristics = "Sample size", Level = "",
    Total = as.character(n_total),
    Q1 = as.character(n_by_q[1]), Q2 = as.character(n_by_q[2]),
    Q3 = as.character(n_by_q[3]), Q4 = as.character(n_by_q[4]),
    P_value = "", stringsAsFactors = FALSE
  ))
  
  # 连续变量
  for (var in cont_vars) {
    if (!var %in% names(design$variables)) next
    total_str <- weighted_median_iqr(var, design)
    q_str <- sapply(levels(design$variables[[q_var]]), function(lvl) {
      sub_design <- subset(design, get(q_var) == lvl)
      weighted_median_iqr(var, sub_design)
    })
    formula_test <- as.formula(paste0(var, " ~ ", q_var))
    test <- tryCatch(svyranktest(formula_test, design = design, test = "KruskalWallis"),
                     error = function(e) NULL)
    p_val <- ifelse(is.null(test), "", ifelse(test$p.value < 0.001, "<0.001", sprintf("%.3f", test$p.value)))
    res <- rbind(res, data.frame(
      Characteristics = var, Level = "",
      Total = total_str,
      Q1 = q_str[1], Q2 = q_str[2], Q3 = q_str[3], Q4 = q_str[4],
      P_value = p_val, stringsAsFactors = FALSE
    ))
  }
  
  # 分类变量（修正版：未加权计数 + 加权百分比）
  for (var in cat_vars) {
    if (!var %in% names(design$variables)) next
    if (!is.factor(design$variables[[var]]) || nlevels(design$variables[[var]]) < 2) next
    
    # 总体的未加权计数+加权百分比
    total_vec <- unweighted_n_weighted_pct(var, design)
    
    # 按四分位数分组
    q_vecs <- sapply(levels(design$variables[[q_var]]), function(lvl) {
      sub_design <- subset(design, get(q_var) == lvl)
      unweighted_n_weighted_pct(var, sub_design)
    }, simplify = FALSE)
    
    # 检验
    formula_test <- as.formula(paste0("~", var, " + ", q_var))
    test <- tryCatch(svychisq(formula_test, design = design, statistic = "Chisq"),
                     error = function(e) NULL)
    p_val <- ifelse(is.null(test), "", ifelse(test$p.value < 0.001, "<0.001", sprintf("%.3f", test$p.value)))
    
    levels_names <- levels(design$variables[[var]])
    for (i in seq_along(levels_names)) {
      level <- levels_names[i]
      total_str <- total_vec[i]
      q1_str <- q_vecs[[1]][i]
      q2_str <- q_vecs[[2]][i]
      q3_str <- q_vecs[[3]][i]
      q4_str <- q_vecs[[4]][i]
      
      if (i == 1) {
        res <- rbind(res, data.frame(
          Characteristics = var, Level = level,
          Total = total_str,
          Q1 = q1_str, Q2 = q2_str, Q3 = q3_str, Q4 = q4_str,
          P_value = p_val, stringsAsFactors = FALSE
        ))
      } else {
        res <- rbind(res, data.frame(
          Characteristics = "", Level = level,
          Total = total_str,
          Q1 = q1_str, Q2 = q2_str, Q3 = q3_str, Q4 = q4_str,
          P_value = "", stringsAsFactors = FALSE
        ))
      }
    }
  }
  
  return(res)
}

# ----- 3. 定义变量并循环生成4张表 -----
continuous_vars <- c(
  "RIDAGEYR", "BMXBMI", "BMXWAIST",
  "LBXGLU", "LBXTR", "HDL", "LBXGH", "total_cholesterol", "LBDLDL",
  "CRP", "fasting_insulin",
  "LBXSATSI", "LBXSASSI", "LBXSGTSI", "LBXPLTSI", "creatinine", "LBXWBCSI", "LBXHGB",
  "US_FLI", "eGFR", "FIB4","ALP", "AL", "STB", "UA", "BUN", "Neutrophil", "Lymphocyte", "Monocyte", 
  "survival_time_months"
)

exposures <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
               "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
               "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")
for (exp in exposures) {
  cat("Generating table for", exp, "...\n")
  tbl <- generate_table1(exp, nhanes_design, continuous_vars, categorical_vars)
  filename <- paste0("Table1_", exp, "_quartiles_corrected.xlsx")
  write_xlsx(tbl, filename)
  cat("Saved:", filename, "\n")
}

cat("All 4 corrected tables generated!\n")


# ----- 2. 重新创建设计对象 -----
nhanes_design <- svydesign(
  id = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~w_adj,
  data = cohort,
  nest = TRUE
)

# ----- 3. 重新运行 Cox 回归（打印版） -----
# 直接复制之前的打印版代码（略，但我会在下方提供完整版）
# 为了节省篇幅，请运行之前我提供的打印版代码（从“加权多变量Cox回归 - 结果打印版”开始）
# 或者直接运行下面这段精简版：

library(survey)
library(dplyr)

exposures <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
               "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
               "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")
outcomes <- c("all_cause_mortality", "cvd_mortality")
outcome_labels <- c("All-cause mortality", "Cardiovascular mortality")

covar_model2 <- "RIDAGEYR + RIAGENDR"
covar_model3 <- paste(covar_model2,
                      "+ race_ethnicity_label + education_level + pir_level + marital_status",
                      "+ smoking_status + drinking_status",
                      "+ cvd_hist_label + diabetes_hist_label + hypertension_hist_label + dyslipidemia_hist_label"
                     )

extract_cox_generic <- function(model, row_index = 1) {
  if (is.null(model)) return(c(HR = NA, CI_low = NA, CI_high = NA, P = NA))
  s <- summary(model)
  if (is.null(s$coefficients) || nrow(s$coefficients) < row_index) return(c(HR = NA, CI_low = NA, CI_high = NA, P = NA))
  coef_row <- s$coefficients[row_index, , drop = FALSE]
  conf_row <- s$conf.int[row_index, , drop = FALSE]
  hr <- as.numeric(conf_row[1, "exp(coef)"])
  ci_low <- as.numeric(conf_row[1, "lower .95"])
  ci_high <- as.numeric(conf_row[1, "upper .95"])
  p_val <- as.numeric(coef_row[1, "Pr(>|z|)"])
  return(c(HR = hr, CI_low = ci_low, CI_high = ci_high, P = p_val))
}

format_result <- function(res) {
  if (is.na(res["HR"])) return("-")
  p_str <- ifelse(is.na(res["P"]), "", ifelse(res["P"] < 0.001, "<0.001", sprintf("%.3f", res["P"])))
  sprintf("%.3f (%.3f-%.3f), %s", res["HR"], res["CI_low"], res["CI_high"], p_str)
}

for (exp in exposures) {
  exp_sd <- paste0(exp, "_sd")
  q_var <- paste0(exp, "_Q")
  if (!q_var %in% names(cohort)) {
    q_cuts <- svyquantile(as.formula(paste0("~", exp)), design = nhanes_design, 
                          quantiles = c(0.25, 0.5, 0.75), na.rm = TRUE, ci = FALSE)
    cuts <- as.numeric(coef(q_cuts))
    cohort[[q_var]] <- cut(cohort[[exp]], breaks = c(-Inf, cuts, Inf), 
                           labels = c("Q1", "Q2", "Q3", "Q4"), include.lowest = TRUE)
  }
  
  for (j in seq_along(outcomes)) {
    outcome <- outcomes[j]
    outcome_label <- outcome_labels[j]
    
    cat("\n========================================================\n")
    cat(sprintf("  %s vs %s\n", exp, outcome_label))
    cat("========================================================\n")
    
    # 连续变量
    formulas_cont <- list(
      Model1 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd)),
      Model2 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd, " + ", covar_model2)),
      Model3 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd, " + ", covar_model3))
    )
    models_cont <- lapply(formulas_cont, function(f) tryCatch(svycoxph(f, design = nhanes_design), error = function(e) NULL))
    
    cat("\nContinuous (per 1-SD):\n")
    for (model_name in names(models_cont)) {
      res <- extract_cox_generic(models_cont[[model_name]], 1)
      cat(sprintf("  %s: %s\n", model_name, format_result(res)))
    }
    
    # 四分位数
    formulas_q <- list(
      Model1 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ factor(", q_var, ")")),
      Model2 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ factor(", q_var, ") + ", covar_model2)),
      Model3 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ factor(", q_var, ") + ", covar_model3))
    )
    models_q <- lapply(formulas_q, function(f) tryCatch(svycoxph(f, design = nhanes_design), error = function(e) NULL))
    
    cat("\nQuartiles (reference: Q1):\n")
    for (q in c("Q2", "Q3", "Q4")) {
      cat(sprintf("  %s:\n", q))
      for (model_name in names(models_q)) {
        m <- models_q[[model_name]]
        if (is.null(m)) { cat(sprintf("    %s: -\n", model_name)); next }
        s <- summary(m)
        if (is.null(s$coefficients)) { cat(sprintf("    %s: -\n", model_name)); next }
        row_idx <- grep(q, rownames(s$coefficients), fixed = TRUE)
        if (length(row_idx) == 0) { cat(sprintf("    %s: -\n", model_name)); next }
        res <- extract_cox_generic(m, row_idx[1])
        cat(sprintf("    %s: %s\n", model_name, format_result(res)))
      }
    }
    
    # P for trend
    q_num <- as.numeric(cohort[[q_var]])
    cohort$.temp_q_num <- q_num
    formulas_trend <- list(
      Model1 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ .temp_q_num")),
      Model2 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ .temp_q_num + ", covar_model2)),
      Model3 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ .temp_q_num + ", covar_model3))
    )
    models_trend <- lapply(formulas_trend, function(f) tryCatch(svycoxph(f, design = nhanes_design), error = function(e) NULL))
    
    cat("\n  P for trend:\n")
    for (model_name in names(models_trend)) {
      m <- models_trend[[model_name]]
      if (is.null(m)) { cat(sprintf("    %s: -\n", model_name)); next }
      s <- summary(m)
      if (is.null(s$coefficients) || nrow(s$coefficients) == 0) { cat(sprintf("    %s: -\n", model_name)); next }
      p_val <- s$coefficients[1, "Pr(>|z|)"]
      p_str <- ifelse(is.na(p_val), "", ifelse(p_val < 0.001, "<0.001", sprintf("%.3f", p_val)))
      cat(sprintf("    %s: %s\n", model_name, p_str))
    }
    cohort$.temp_q_num <- NULL
  }
}
cat("\n=== All results printed ===\n")


###############################################################################
# 加权多变量Cox回归 - 输出8个Excel文件
# 每个文件包含连续变量和四分位数（Q1-Q4）的Model1/2/3的HR(95%CI)和P值
# 包含P for trend
###############################################################################

library(survey)
library(dplyr)
library(writexl)

# 创建设计对象（假设cohort已准备好）
nhanes_design <- svydesign(
  id = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~w_adj,
  data = cohort,
  nest = TRUE
)

# 定义暴露和结局
exposures <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
               "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
               "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")
outcomes <- c("all_cause_mortality", "cvd_mortality")
outcome_labels <- c("All-cause mortality", "Cardiovascular mortality")

# 模型协变量
covar_model2 <- "RIDAGEYR + RIAGENDR"
covar_model3 <- paste(covar_model2,
                      "+ race_ethnicity_label + education_level + pir_level + marital_status",
                      "+ smoking_status + drinking_status", 
                      "+ cvd_hist_label + diabetes_hist_label + hypertension_hist_label + dyslipidemia_hist_label")

# 辅助函数：提取Cox结果
extract_cox_generic <- function(model, row_index = 1) {
  if (is.null(model)) return(c(HR = NA, CI_low = NA, CI_high = NA, P = NA))
  s <- summary(model)
  if (is.null(s$coefficients) || nrow(s$coefficients) < row_index) return(c(HR = NA, CI_low = NA, CI_high = NA, P = NA))
  coef_row <- s$coefficients[row_index, , drop = FALSE]
  conf_row <- s$conf.int[row_index, , drop = FALSE]
  hr <- as.numeric(conf_row[1, "exp(coef)"])
  ci_low <- as.numeric(conf_row[1, "lower .95"])
  ci_high <- as.numeric(conf_row[1, "upper .95"])
  p_val <- as.numeric(coef_row[1, "Pr(>|z|)"])
  return(c(HR = hr, CI_low = ci_low, CI_high = ci_high, P = p_val))
}

# 格式化HR(95%CI), P
format_hr_ci_p <- function(hr, ci_low, ci_high, p) {
  if (is.na(hr)) return("-")
  p_str <- ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
  sprintf("%.3f (%.3f-%.3f), %s", hr, ci_low, ci_high, p_str)
}

# ===== 预创建所有数值型四分位变量（只需运行一次）=====
exposures <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
               "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
               "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")

for (exp in exposures) {
  q_var <- paste0(exp, "_Q")
  if (q_var %in% names(cohort)) {
    cohort[[paste0(exp, "_Q_num")]] <- as.numeric(cohort[[q_var]])  # Q1=1, Q2=2, Q3=3, Q4=4
  }
}

# 一次性重建设计对象（此后所有分析都用这个最新的）
nhanes_design <- svydesign(
  id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w_adj,
  data = cohort, nest = TRUE
)

cat("✅ 设计对象已更新，变量数:", ncol(nhanes_design$variables), "\n")

# 主循环
for (exp in exposures) {
  exp_sd <- paste0(exp, "_sd")
  q_var <- paste0(exp, "_Q")
  
  # 确保四分位数变量存在
  if (!q_var %in% names(cohort)) {
    q_cuts <- svyquantile(as.formula(paste0("~", exp)), design = nhanes_design, 
                          quantiles = c(0.25, 0.5, 0.75), na.rm = TRUE, ci = FALSE)
    cuts <- as.numeric(coef(q_cuts))
    cohort[[q_var]] <- cut(cohort[[exp]], breaks = c(-Inf, cuts, Inf), 
                           labels = c("Q1", "Q2", "Q3", "Q4"), include.lowest = TRUE)
  }
  
  for (j in seq_along(outcomes)) {
    outcome <- outcomes[j]
    outcome_label <- outcome_labels[j]
    
    # 创建结果数据框
    results_df <- data.frame(
      Variable = character(),
      Model1 = character(),
      Model2 = character(),
      Model3 = character(),
      stringsAsFactors = FALSE
    )
    
    # ---- 连续变量 ----
    formulas_cont <- list(
      Model1 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd)),
      Model2 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd, " + ", covar_model2)),
      Model3 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd, " + ", covar_model3))
    )
    models_cont <- lapply(formulas_cont, function(f) tryCatch(svycoxph(f, design = nhanes_design), error = function(e) NULL))
    
    cont_row <- data.frame(Variable = paste0(exp, " (per 1-SD)"), stringsAsFactors = FALSE)
    for (model_name in names(models_cont)) {
      res <- extract_cox_generic(models_cont[[model_name]], 1)
      cont_row[[model_name]] <- format_hr_ci_p(res["HR"], res["CI_low"], res["CI_high"], res["P"])
    }
    results_df <- rbind(results_df, cont_row)
    
    # ---- 四分位数 ----
    formulas_q <- list(
      Model1 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ factor(", q_var, ")")),
      Model2 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ factor(", q_var, ") + ", covar_model2)),
      Model3 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ factor(", q_var, ") + ", covar_model3))
    )
    models_q <- lapply(formulas_q, function(f) tryCatch(svycoxph(f, design = nhanes_design), error = function(e) NULL))
    
    # Q1参考行
    q1_row <- data.frame(Variable = "Q1", Model1 = "1.00 (Reference)", Model2 = "1.00 (Reference)", Model3 = "1.00 (Reference)", stringsAsFactors = FALSE)
    results_df <- rbind(results_df, q1_row)
    
    for (q in c("Q2", "Q3", "Q4")) {
      q_row <- data.frame(Variable = q, stringsAsFactors = FALSE)
      for (model_name in names(models_q)) {
        m <- models_q[[model_name]]
        if (is.null(m)) {
          q_row[[model_name]] <- "-"
          next
        }
        s <- summary(m)
        if (is.null(s$coefficients)) {
          q_row[[model_name]] <- "-"
          next
        }
        row_idx <- grep(q, rownames(s$coefficients), fixed = TRUE)
        if (length(row_idx) == 0) {
          q_row[[model_name]] <- "-"
          next
        }
        res <- extract_cox_generic(m, row_idx[1])
        q_row[[model_name]] <- format_hr_ci_p(res["HR"], res["CI_low"], res["CI_high"], res["P"])
      }
      results_df <- rbind(results_df, q_row)
    }
    
    # ---- P for trend ----
    # 将四分位数作为连续变量（1,2,3,4）
    # ---- P for trend ----
    # 使用预创建的 _Q_num 列（已在设计对象中）
    num_var <- paste0(exp, "_Q_num")
    formulas_trend <- list(
      Model1 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", num_var)),
      Model2 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", num_var, " + ", covar_model2)),
      Model3 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", num_var, " + ", covar_model3))
    )
    models_trend <- lapply(formulas_trend, function(f) tryCatch(svycoxph(f, design = nhanes_design), error = function(e) NULL))
    
    trend_row <- data.frame(Variable = "P for trend", stringsAsFactors = FALSE)
    for (model_name in names(models_trend)) {
      m <- models_trend[[model_name]]
      if (is.null(m)) {
        trend_row[[model_name]] <- "-"
        next
      }
      s <- summary(m)
      if (is.null(s$coefficients) || nrow(s$coefficients) == 0) {
        trend_row[[model_name]] <- "-"
        next
      }
      p_val <- s$coefficients[1, "Pr(>|z|)"]
      p_str <- ifelse(is.na(p_val), "", ifelse(p_val < 0.001, "<0.001", sprintf("%.3f", p_val)))
      trend_row[[model_name]] <- p_str
    }
    results_df <- rbind(results_df, trend_row)
    
    # ---- 输出Excel ----
    filename <- paste0("Cox_", exp, "_", ifelse(outcome == "all_cause_mortality", "AllCause", "CVD"), ".xlsx")
    write_xlsx(results_df, filename)
    cat("Saved:", filename, "\n")
  }
}
cat("\nAll 8 files generated successfully!\n")

# 首先加载必要的包
library(survey)
library(survival)
library(dplyr)

# 检查关键变量是否存在
cat("=== 数据检查 ===\n")
cat("survival_time_months 存在:", "survival_time_months" %in% names(cohort), "\n")
cat("all_cause_mortality 存在:", "all_cause_mortality" %in% names(cohort), "\n")
cat("cvd_mortality 存在:", "cvd_mortality" %in% names(cohort), "\n")

for (exp in exposures) {
  q_var <- paste0(exp, "_Q")
  cat(q_var, "存在:", q_var %in% names(cohort), "\n")
}

# 检查设计对象
cat("\n=== 设计对象检查 ===\n")
cat("nhanes_design 类别:", class(nhanes_design), "\n")
if(exists("nhanes_design")) {
  cat("设计对象变量数:", ncol(nhanes_design$variables), "\n")
  cat("设计对象观测数:", nrow(nhanes_design$variables), "\n")
}

# 修复版趋势P值计算
cat("\n╔", rep("═", 68), "╗\n", sep = "")
cat("║", sprintf("%-68s", "NHANES Weighted Cox: P for trend (all 8 combinations)"), "║\n")
cat("╠", rep("═", 68), "╣\n", sep = "")

for (exp in exposures) {
  q_var <- paste0(exp, "_Q")
  if (!q_var %in% names(cohort)) {
    cat("║", sprintf("%-68s", paste("WARNING: Skip", exp, "-", q_var, "not found")), "║\n")
    next
  }
  
  # 创建数值型四分位变量
  cohort$q_num_temp <- as.numeric(as.character(cohort[[q_var]]))
  
  # ★ 关键修复：强制更新设计对象，让它"看到"新变量
  nhanes_design <- svydesign(
    id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w_adj,
    data = cohort, nest = TRUE
  )
  
  for (outcome in outcomes) {
    if (!outcome %in% names(cohort)) {
      cat("║", sprintf("%-68s", paste("WARNING: Skip", outcome, "not found")), "║\n")
      next
    }
    
    outcome_short <- ifelse(outcome == "all_cause_mortality", "All-cause", "CVD")
    cat("║", sprintf("%-28s", paste(exp, outcome_short)), "║\n", sep = "")
    
    # 使用正确的公式构建方式
    safe_svycoxph <- function(formula_str) {
      tryCatch({
        f <- as.formula(formula_str)
        svycoxph(f, design = nhanes_design)
      }, error = function(e) {
        cat("║ Error:", substr(conditionMessage(e), 1, 50), "... ║\n")
        NULL
      })
    }
    
    # Model1: 未调整
    m1 <- safe_svycoxph(paste0("Surv(survival_time_months, ", outcome, ") ~ q_num_temp"))
    p1 <- if(!is.null(m1) && !is.null(summary(m1)$coefficients)) {
      summary(m1)$coefficients[1, "Pr(>|z|)"]
    } else NA
    
    # Model2: 年龄+性别调整
    m2 <- safe_svycoxph(paste0("Surv(survival_time_months, ", outcome, ") ~ q_num_temp + RIDAGEYR + RIAGENDR"))
    p2 <- if(!is.null(m2) && !is.null(summary(m2)$coefficients)) {
      summary(m2)$coefficients[1, "Pr(>|z|)"]
    } else NA
    
    # Model3: 完全调整
    m3 <- safe_svycoxph(paste0("Surv(survival_time_months, ", outcome, ") ~ q_num_temp + ", covar_model3))
    p3 <- if(!is.null(m3) && !is.null(summary(m3)$coefficients)) {
      summary(m3)$coefficients[1, "Pr(>|z|)"]
    } else NA
    
    # 格式化输出
    fmt_p <- function(p) {
      if(is.na(p)) return("Failed")
      if(p < 0.001) return("<0.001")
      sprintf("%.3f", p)
    }
    
    cat(sprintf("║   Model1: %-10s Model2: %-10s Model3: %-10s ║\n",
                fmt_p(p1), fmt_p(p2), fmt_p(p3)))
    
    # 同时显示精确值供手动录入
    if(!is.na(p1) || !is.na(p2) || !is.na(p3)) {
      cat(sprintf("║   Raw: M1=%.4f, M2=%.4f, M3=%.4f ║\n",
                  ifelse(is.na(p1), 0, p1),
                  ifelse(is.na(p2), 0, p2),
                  ifelse(is.na(p3), 0, p3)))
    }
    
    cat("╟", rep("─", 68), "╢\n", sep = "")
  }
}

cat("╚", rep("═", 68), "╝\n", sep = "")

# ============================================================================
# 依据 NHANES 代码文档调整：重新创建四分位数数值变量并更新调查设计
# ============================================================================

# ---------- 0. 确保包与对象 ----------
library(survey)
library(dplyr)

# 若 nhanes_design 已存在但陈旧，我们稍后会用最新 cohort 重建
if(!exists("cohort")) stop("cohort 不存在，请先运行纳排与插补代码")
if(!exists("nhanes_design")) {
  nhanes_design <- svydesign(
    id = ~SDMVPSU,
    strata = ~SDMVSTRA,
    weights = ~w_adj,
    data = cohort,
    nest = TRUE
  )
}

# ---------- 1. 为四个暴露创建因子四分位与数值四分位 ----------
exposures <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
               "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
               "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")
outcomes <- c("all_cause_mortality", "cvd_mortality")

# 协变量公式（直接从the analyst文档中复制）
covar_model2 <- "RIDAGEYR + RIAGENDR"
covar_model3 <- paste(covar_model2,
                      "+ race_ethnicity_label + education_level + pir_level + marital_status",
                      "+ smoking_status + drinking_status",
                      "+ cvd_hist_label + diabetes_hist_label + hypertension_hist_label + dyslipidemia_hist_label")

for (exp in exposures) {
  q_var <- paste0(exp, "_Q")
  num_var <- paste0(exp, "_Q_num")
  
  # 若因子四分位不存在，用 svyquantile 创建（the analyst文档的标准做法）
  if(!q_var %in% names(cohort)) {
    q_cuts <- svyquantile(as.formula(paste0("~", exp)), design = nhanes_design,
                          quantiles = c(0.25, 0.5, 0.75), na.rm = TRUE, ci = FALSE)
    cuts <- as.numeric(coef(q_cuts))
    cohort[[q_var]] <- cut(cohort[[exp]], breaks = c(-Inf, cuts, Inf),
                           labels = c("Q1","Q2","Q3","Q4"), include.lowest = TRUE)
  }
  
  # 创建数值型四分位变量（1,2,3,4）—— 正确转换因子
  cohort[[num_var]] <- as.numeric(cohort[[q_var]])  # 不再产生 NA
}

# ---------- 2. 必须用更新后的 cohort 重新创建设计对象 ----------
nhanes_design <- svydesign(
  id = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~w_adj,
  data = cohort,
  nest = TRUE
)

# ---------- 3. 运行趋势 P 值计算（美化输出版） ----------
cat("\n╔", rep("═", 68), "╗\n", sep = "")
cat("║", sprintf("%-68s", "NHANES Weighted Cox: P for trend (all 8 combinations)"), "║\n")
cat("╠", rep("═", 68), "╣\n", sep = "")

for (exp in exposures) {
  num_var <- paste0(exp, "_Q_num")
  for (outcome in outcomes) {
    outcome_short <- ifelse(outcome == "all_cause_mortality", "All-cause", "CVD")
    cat("║", sprintf("%-28s", paste(exp, outcome_short)), "║\n", sep = "")
    
    safe_svycoxph <- function(formula_str) {
      tryCatch({
        f <- as.formula(formula_str)
        svycoxph(f, design = nhanes_design)
      }, error = function(e) {
        cat("║ Error:", substr(conditionMessage(e), 1, 50), "... ║\n")
        NULL
      })
    }
    
    # Model1: 未调整
    m1 <- safe_svycoxph(paste0("Surv(survival_time_months, ", outcome, ") ~ ", num_var))
    p1 <- if(!is.null(m1) && !is.null(summary(m1)$coefficients)) {
      summary(m1)$coefficients[1, "Pr(>|z|)"]
    } else NA
    
    # Model2: 年龄+性别调整
    m2 <- safe_svycoxph(paste0("Surv(survival_time_months, ", outcome, ") ~ ", 
                               num_var, " + RIDAGEYR + RIAGENDR"))
    p2 <- if(!is.null(m2) && !is.null(summary(m2)$coefficients)) {
      summary(m2)$coefficients[1, "Pr(>|z|)"]
    } else NA
    
    # Model3: 完全调整
    m3 <- safe_svycoxph(paste0("Surv(survival_time_months, ", outcome, ") ~ ", 
                               num_var, " + ", covar_model3))
    p3 <- if(!is.null(m3) && !is.null(summary(m3)$coefficients)) {
      summary(m3)$coefficients[1, "Pr(>|z|)"]
    } else NA
    
    fmt_p <- function(p) {
      if(is.na(p)) return("Failed")
      if(p < 0.001) return("<0.001")
      sprintf("%.3f", p)
    }
    
    cat(sprintf("║   Model1: %-10s Model2: %-10s Model3: %-10s ║\n",
                fmt_p(p1), fmt_p(p2), fmt_p(p3)))
    
    if(!is.na(p1) || !is.na(p2) || !is.na(p3)) {
      cat(sprintf("║   Raw: M1=%.4f, M2=%.4f, M3=%.4f ║\n",
                  ifelse(is.na(p1), 0, p1),
                  ifelse(is.na(p2), 0, p2),
                  ifelse(is.na(p3), 0, p3)))
    }
    
    cat("╟", rep("─", 68), "╢\n", sep = "")
  }
}
cat("╚", rep("═", 68), "╝\n", sep = "")
###############################################################################
# 比例风险假设检验（未加权近似） - 用于加权Cox回归的PH假设评估
# 使用未加权coxph模型进行cox.zph检验
# 输出：控制台打印 + 文本文件
###############################################################################

library(survival)

# 定义暴露和结局
exposures <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
               "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
               "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")
outcomes <- c("all_cause_mortality", "cvd_mortality")
outcome_labels <- c("All-cause mortality", "Cardiovascular mortality")

# 模型协变量（与加权模型一致）
covar_model2 <- "RIDAGEYR + RIAGENDR"
covar_model3 <- paste(covar_model2,
                      "+ race_ethnicity_label + education_level + pir_level + marital_status",
                      "+ smoking_status + drinking_status",
                      "+ cvd_hist_label + diabetes_hist_label + hypertension_hist_label + dyslipidemia_hist_label")

# 打开文本文件记录结果
sink("PH_assumption_test_results_unweighted.txt")
cat("========================================================\n")
cat("比例风险假设检验结果（未加权coxph近似）\n")
cat("========================================================\n\n")

for (exp in exposures) {
  exp_sd <- paste0(exp, "_sd")
  
  for (j in seq_along(outcomes)) {
    outcome <- outcomes[j]
    outcome_label <- outcome_labels[j]
    
    cat("\n########################################################\n")
    cat(sprintf("  %s vs %s\n", exp, outcome_label))
    cat("########################################################\n\n")
    
    formulas <- list(
      Model1 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd)),
      Model2 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd, " + ", covar_model2)),
      Model3 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd, " + ", covar_model3))
    )
    
    for (model_name in names(formulas)) {
      cat(sprintf("--- %s ---\n", model_name))
      
      # 拟合未加权coxph
      fit <- tryCatch(coxph(formulas[[model_name]], data = cohort), error = function(e) NULL)
      if (is.null(fit)) {
        cat("  模型拟合失败。\n\n")
        next
      }
      
      # PH检验
      ph_test <- tryCatch(cox.zph(fit), error = function(e) NULL)
      if (is.null(ph_test)) {
        cat("  PH检验失败。\n\n")
        next
      }
      
      # 输出全局检验
      tab <- ph_test$table
      if (is.null(tab) || nrow(tab) == 0) {
        cat("  无法获取检验表格。\n\n")
        next
      }
      
      # 全局检验（最后一行）
      global_row <- tab[nrow(tab), , drop = FALSE]
      p_col <- grep("p", colnames(tab), ignore.case = TRUE, value = TRUE)[1]
      if (is.na(p_col)) p_col <- ncol(tab)
      global_p <- as.numeric(global_row[1, p_col])
      cat(sprintf("  全局检验 P = %.4f\n", global_p))
      
      # 各协变量检验
      cat("  各协变量检验：\n")
      for (i in 1:(nrow(tab) - 1)) {
        var_name <- rownames(tab)[i]
        row_i <- tab[i, , drop = FALSE]
        rho_col <- grep("rho", colnames(tab), ignore.case = TRUE, value = TRUE)[1]
        chisq_col <- grep("chisq|chi.sq", colnames(tab), ignore.case = TRUE, value = TRUE)[1]
        p_col_i <- p_col
        rho <- if (!is.na(rho_col) && rho_col %in% colnames(tab)) as.numeric(row_i[1, rho_col]) else NA
        chisq <- if (!is.na(chisq_col) && chisq_col %in% colnames(tab)) as.numeric(row_i[1, chisq_col]) else NA
        p_val <- as.numeric(row_i[1, p_col_i])
        cat(sprintf("    %s: rho=%s, chi-sq=%s, P=%.4f\n", var_name,
                    ifelse(is.na(rho), "NA", sprintf("%.4f", rho)),
                    ifelse(is.na(chisq), "NA", sprintf("%.4f", chisq)),
                    p_val))
      }
      cat("\n")
    }
  }
}

cat("========================================================\n")
cat("检验结束。\n")
sink()

cat("PH检验结果已保存到: PH_assumption_test_results_unweighted.txt\n")

# 绘制主要模型的残差图（未加权）
cat("绘制Schoenfeld残差图...\n")
main_formula <- as.formula("Surv(survival_time_months, all_cause_mortality) ~ CTI_WC_sd + RIDAGEYR + RIAGENDR + race_ethnicity_label + education_level + pir_level + marital_status + smoking_status + drinking_status + BMXBMI + cvd_hist_label + diabetes_hist_label + hypertension_hist_label + dyslipidemia_hist_label")
fit_main <- coxph(main_formula, data = cohort)
ph_main <- cox.zph(fit_main)
png("PH_residuals_CTI_WC_AllCause_Model3_unweighted.png", width = 800, height = 600)
par(mfrow = c(3, 4))
plot(ph_main, resid = FALSE)
dev.off()
cat("残差图已保存: PH_residuals_CTI_WC_AllCause_Model3_unweighted.png\n")


########针对PH假设检验结果对年龄进行分层COX############
library(survey)
library(dplyr)

# 确保设计对象存在
nhanes_design <- svydesign(
  id = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~w_adj,
  data = cohort,
  nest = TRUE
)

# 定义暴露变量和结局
exposures <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
               "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
               "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")
outcomes <- c("all_cause_mortality", "cvd_mortality")
outcome_labels <- c("All-cause mortality", "Cardiovascular mortality")

# 模型协变量（不含年龄，因为分层后年龄已控制）
base_covars <- "RIAGENDR + race_ethnicity_label + education_level + pir_level + marital_status + smoking_status + drinking_status + cvd_hist_label + diabetes_hist_label + hypertension_hist_label + dyslipidemia_hist_label"

# 年龄分层阈值（可根据需要修改）
age_cutoff <- 65

# 创建年龄分组变量
cohort$age_group <- ifelse(cohort$RIDAGEYR < age_cutoff, 
                           paste0("<", age_cutoff), 
                           paste0("≥", age_cutoff))

# 重新创建设计对象（包含新变量）
nhanes_design <- svydesign(
  id = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~w_adj,
  data = cohort,
  nest = TRUE
)

# 打开文本文件记录结果
sink("Cox_age_stratified_results.txt")
cat("========================================================\n")
cat(sprintf("按年龄分层（%s岁）的加权Cox回归结果\n", age_cutoff))
cat("========================================================\n\n")

for (age_strata in unique(cohort$age_group)) {
  cat(sprintf("\n========== 年龄组: %s ==========\n", age_strata))
  sub_design <- subset(nhanes_design, age_group == age_strata)
  
  for (outcome in outcomes) {
    outcome_label <- ifelse(outcome == "all_cause_mortality", "All-cause mortality", "Cardiovascular mortality")
    cat(sprintf("\n--- %s ---\n", outcome_label))
    
    for (exp in exposures) {
      exp_sd <- paste0(exp, "_sd")
      
      # Model2: 年龄 + 性别（注意：分层后年龄仍在组内变异，但PH假设已改善，可保留年龄作为协变量）
      formula_m2 <- as.formula(paste0(
        "Surv(survival_time_months, ", outcome, ") ~ ", exp_sd, " + RIDAGEYR + RIAGENDR"
      ))
      fit_m2 <- tryCatch(svycoxph(formula_m2, design = sub_design), error = function(e) NULL)
      
      # Model3: 完全调整
      formula_m3 <- as.formula(paste0(
        "Surv(survival_time_months, ", outcome, ") ~ ", exp_sd, " + RIDAGEYR + ", base_covars
      ))
      fit_m3 <- tryCatch(svycoxph(formula_m3, design = sub_design), error = function(e) NULL)
      
      # 提取暴露变量的HR
      extract_hr <- function(fit) {
        if (is.null(fit)) return("Failed")
        s <- summary(fit)
        if (nrow(s$coefficients) == 0) return("No coefficient")
        coef_row <- s$coefficients[1, ]
        hr <- exp(coef_row["coef"])
        se <- coef_row["se(coef)"]
        ci_low <- exp(coef_row["coef"] - 1.96 * se)
        ci_high <- exp(coef_row["coef"] + 1.96 * se)
        p <- coef_row["Pr(>|z|)"]
        p_str <- ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
        sprintf("HR=%.3f (%.3f-%.3f), %s", hr, ci_low, ci_high, p_str)
      }
      
      cat(sprintf("  %s:\n", exp))
      cat(sprintf("    Model2: %s\n", extract_hr(fit_m2)))
      cat(sprintf("    Model3: %s\n", extract_hr(fit_m3)))
    }
  }
}

sink()
cat(sprintf("结果已保存到: Cox_age_stratified_results.txt\n"))

###############################################################################
# 亚组分析与交互作用检验（最终工作版）
# 暴露：CTI, CTI_BMI, CTI_WC, CTI_WHtR（连续变量 per 1-SD）
# 结局：全因死亡(all_cause_mortality), 心血管死亡(cvd_mortality)
# 输出：每个暴露×结局组合一个Excel文件
# 格式：Variable, Subgroup, N(%), HR (95% CI), P, P for interaction
###############################################################################

###############################################################################
# 亚组分析与交互作用检验（修复版）
# ★ 修复点：P 值统一由 coef/se 手算，弃用 survey summary 的 Pr(>|z|) 列
#           解决"CI 不含1 但 P>0.05"的矛盾；增加一致性自检
###############################################################################

library(survey)
library(dplyr)
library(writexl)

options(survey.lonely.psu = "adjust")

exposures <- c("CTI_sd", "CTI_BMI_sd", "CTI_WC_sd", "CTI_WHtR_sd",
               "CTI_ABSI_sd", "CTI_RFM_sd", "CTI_BRI_sd", "CTI_LAP_sd",
               "CTI_VAI_sd", "CTI_BFP_sd", "CTI_CVAI_sd", "CTI_WWI_sd")
exposure_labels <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
                     "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
                     "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")
outcomes <- c("all_cause_mortality", "cvd_mortality")
outcome_labels <- c("All-cause mortality", "Cardiovascular mortality")

base_covars <- c("RIDAGEYR", "RIAGENDR")

# ★ 若要与 RCS 主分析(截尾 N=11421)一致，先截尾：
# cohort <- cohort[cohort$CTI_ABSI >= q_low & cohort$CTI_ABSI <= q_high, ]

# ---- 1. 定义亚组变量 ----
cohort$age_group <- ifelse(cohort$RIDAGEYR < 65, "<65", ">=65")
cohort$race_group <- case_when(
  cohort$race_ethnicity_label == "Non-Hispanic White" ~ "Non-Hispanic White",
  cohort$race_ethnicity_label == "Non-Hispanic Black" ~ "Non-Hispanic Black",
  TRUE ~ "Other"
)
cohort$edu_group   <- ifelse(cohort$education_level == "≤High school", "≤High school", ">High school")
cohort$pir_group   <- ifelse(cohort$pir_level == "<1.3", "<1.3", "≥1.3")
cohort$marital_group <- ifelse(cohort$marital_status == "Married", "Married", "Not married")
cohort$smoke_group <- ifelse(cohort$smoking_status == "Yes", "Yes", "No")
cohort$drink_group <- ifelse(cohort$drinking_status == "No", "No", "Yes")
cohort$bmi_group   <- ifelse(cohort$BMXBMI < 30, "<30", "≥30")

subgroup_list <- list(
  age_group = list(label = "Age (years)", levels = c("<65", ">=65"), is_covar = FALSE),
  RIAGENDR = list(label = "Sex", levels = c("Male", "Female"), is_covar = TRUE),
  race_group = list(label = "Race/Ethnicity", levels = c("Non-Hispanic White", "Non-Hispanic Black", "Other"), is_covar = FALSE),
  edu_group = list(label = "Education", levels = c("≤High school", ">High school"), is_covar = FALSE),
  pir_group = list(label = "PIR", levels = c("<1.3", "≥1.3"), is_covar = FALSE),
  marital_group = list(label = "Marital status", levels = c("Married", "Not married"), is_covar = FALSE),
  smoke_group = list(label = "Smoking", levels = c("No", "Yes"), is_covar = FALSE),
  drink_group = list(label = "Alcohol consumption", levels = c("No", "Yes"), is_covar = FALSE),
  bmi_group = list(label = "BMI (kg/m²)", levels = c("<30", "≥30"), is_covar = FALSE),
  hypertension_hist_label = list(label = "Hypertension", levels = c("No", "Yes"), is_covar = TRUE),
  diabetes_hist_label = list(label = "Diabetes", levels = c("No", "Yes"), is_covar = TRUE),
  cvd_hist_label = list(label = "CVD history", levels = c("No", "Yes"), is_covar = TRUE)
)
total_n <- nrow(cohort)

# ---- 辅助函数：稳健提取 HR / CI / P ----
extract_hr <- function(fit, exp_var) {
  s  <- summary(fit)
  rn <- rownames(s$coefficients)
  idx <- grep(paste0("^", exp_var, "$"), rn)   # 精确匹配
  if (length(idx) == 0) {
    cat(sprintf("  !! %s 未找到，可用行名: %s\n", exp_var, paste(rn, collapse = ", ")))
    return(NULL)
  }
  idx <- idx[1]
  b  <- as.numeric(s$coefficients[idx, "coef"])
  se <- as.numeric(s$coefficients[idx, "se(coef)"])
  list(
    hr      = exp(b),
    ci_low  = exp(b - 1.96 * se),
    ci_high = exp(b + 1.96 * se),
    p       = 2 * pnorm(-abs(b / se))    # ★ 手算，与 CI 同源
  )
}

# ---- 2. 主循环 ----
for (e_idx in seq_along(exposures)) {
  exp_var <- exposures[e_idx]
  exp_label <- exposure_labels[e_idx]
  
  for (o_idx in seq_along(outcomes)) {
    outcome <- outcomes[o_idx]
    outcome_label <- outcome_labels[o_idx]
    cat(sprintf("\nProcessing: %s vs %s\n", exp_label, outcome_label))
    
    nhanes_design <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA,
                               weights = ~w_adj, data = cohort, nest = TRUE)
    
    all_results_list <- list()
    
    for (sg_name in names(subgroup_list)) {
      sg_info   <- subgroup_list[[sg_name]]
      sg_label  <- sg_info$label
      sg_levels <- sg_info$levels
      is_covar  <- sg_info$is_covar
      
      covars <- if (is_covar) setdiff(base_covars, sg_name) else base_covars
      covar_string <- paste(covars, collapse = " + ")
      cat(sprintf("\n--- Subgroup: %s ---\n", sg_label))
      
      for (level in sg_levels) {
        idx <- which(cohort[[sg_name]] == level & !is.na(cohort[[sg_name]]))
        if (length(idx) == 0) next
        n_total  <- length(idx)
        n_events <- sum(cohort[[outcome]][idx], na.rm = TRUE)
        if (n_events < 5) { cat(sprintf("  Skip '%s' (events=%d)\n", level, n_events)); next }
        
        sub_design <- tryCatch(
          svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w_adj,
                    data = cohort[idx, ], nest = TRUE),
          error = function(e) NULL
        )
        if (is.null(sub_design)) { cat(sprintf("  Cannot create design for '%s'\n", level)); next }
        
        fit <- tryCatch(
          svycoxph(as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ",
                                     exp_var, " + ", covar_string)), design = sub_design),
          error = function(e) { cat(sprintf("  Model failed for '%s': %s\n", level, conditionMessage(e))); NULL }
        )
        if (is.null(fit)) next
        
        res <- extract_hr(fit, exp_var)
        if (is.null(res)) next
        hr <- res$hr; ci_low <- res$ci_low; ci_high <- res$ci_high; p <- res$p
        
        # ★ 一致性自检
        if ((ci_low > 1 | ci_high < 1) & p > 0.05) {
          cat(sprintf("  ⚠ 一致性告警 %s: HR=%.3f CI=(%.3f,%.3f) P=%.4f\n",
                      level, hr, ci_low, ci_high, p))
        }
        
        hr_ci <- sprintf("%.3f (%.3f-%.3f)", hr, ci_low, ci_high)
        p_str <- ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
        n_pct <- sprintf("%d (%.1f%%)", n_total, n_total / total_n * 100)
        cat(sprintf("  '%s': HR=%.3f, P=%s\n", level, hr, p_str))
        
        all_results_list <- append(all_results_list, list(list(
          Variable = sg_label, Subgroup = level, `N(%)` = n_pct,
          `HR (95% CI)` = hr_ci, P = p_str, `P for interaction` = ""
        )))
      }
      
      # ---- 交互作用检验（全体，联合 Wald）----
      fit_interact <- tryCatch(
        svycoxph(as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ",
                                   exp_var, " * factor(", sg_name, ") + ", covar_string)),
                 design = nhanes_design),
        error = function(e) { cat(sprintf("  Interaction failed %s: %s\n", sg_name, conditionMessage(e))); NULL }
      )
      p_interact <- NA
      if (!is.null(fit_interact)) {
        p_interact <- tryCatch({
          tt <- regTermTest(fit_interact, paste0(exp_var, ":factor(", sg_name, ")"), method = "Wald")
          tt$p
        }, error = function(e) NA)
      }
      if (!is.na(p_interact)) {
        p_int_str <- ifelse(p_interact < 0.001, "<0.001", sprintf("%.3f", p_interact))
        for (i in seq_along(all_results_list)) {
          if (all_results_list[[i]]$Variable == sg_label) {
            all_results_list[[i]]$`P for interaction` <- p_int_str
          }
        }
      }
    }
    
    all_results <- if (length(all_results_list) > 0) bind_rows(all_results_list) else data.frame()
    filename <- paste0("Subgroup_interaction_", exp_label, "_",
                       ifelse(outcome == "all_cause_mortality", "AllCause", "CVD"), ".xlsx")
    write_xlsx(all_results, filename)
    cat(sprintf("\nSaved: %s (%d rows)\n", filename, nrow(all_results)))
  }
}
cat("\nAll subgroup analysis files generated.\n")
###############################################################################
# 刷新设计对象 + 输出 P for interaction（变量名全部不变）
###############################################################################

library(survey)
options(survey.lonely.psu = "adjust")

# ★ 关键一步：用当前 cohort（已含所有亚组列）重新创建设计对象
nhanes_design <- svydesign(
  id      = ~SDMVPSU,
  strata  = ~SDMVSTRA,
  weights = ~w_adj,
  data    = cohort,
  nest    = TRUE
)
cat("✓ nhanes_design 已刷新\n\n")

# ---------- 参数 ----------
exposures <- c("CTI_sd", "CTI_BMI_sd", "CTI_WC_sd", "CTI_WHtR_sd",
               "CTI_ABSI_sd", "CTI_RFM_sd", "CTI_BRI_sd", "CTI_LAP_sd",
               "CTI_VAI_sd", "CTI_BFP_sd", "CTI_CVAI_sd", "CTI_WWI_sd")
exposure_labels <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
                     "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
                     "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")
outcomes <- c("all_cause_mortality", "cvd_mortality")
outcome_labels <- c("All-cause", "CVD")
base_covars <- c("RIDAGEYR", "RIAGENDR")

subgroup_list <- list(
  age_group = list(covar = FALSE),
  RIAGENDR = list(covar = TRUE),
  race_group = list(covar = FALSE),
  edu_group = list(covar = FALSE),
  pir_group = list(covar = FALSE),
  marital_group = list(covar = FALSE),
  smoke_group = list(covar = FALSE),
  drink_group = list(covar = FALSE),
  bmi_group = list(covar = FALSE),
  hypertension_hist_label = list(covar = TRUE),
  diabetes_hist_label = list(covar = TRUE),
  cvd_hist_label = list(covar = TRUE)
)

# ---------- 辅助函数 ----------
get_p_int <- function(fit, ev) {
  if (is.null(fit)) return(NA)
  sm <- summary(fit)
  rn <- rownames(sm$coefficients)
  hit <- rn[grepl(":", rn) & grepl(ev, rn)]
  if (length(hit) == 0) return(NA)
  max(sm$coefficients[hit, "Pr(>|z|)"], na.rm = TRUE)
}

# ---------- 主循环 ----------
for (ei in seq_along(exposures)) {
  ev <- exposures[ei]; el <- exposure_labels[ei]
  for (oi in seq_along(outcomes)) {
    ov <- outcomes[oi]; ol <- outcome_labels[oi]
    cat(sprintf("===== %s × %s =====\n", el, ol))
    
    for (sg in names(subgroup_list)) {
      cv <- if (subgroup_list[[sg]]$covar) setdiff(base_covars, sg) else base_covars
      cv_str <- paste(cv, collapse = " + ")
      
      fml <- as.formula(sprintf(
        "Surv(survival_time_months, %s) ~ %s * factor(%s) + %s",
        ov, ev, sg, cv_str
      ))
      
      fit <- tryCatch(svycoxph(fml, design = nhanes_design), error = function(e) NULL)
      p <- get_p_int(fit, ev)
      
      if (is.na(p)) {
        cat(sprintf("  %-25s FAILED\n", sg))
      } else {
        p_txt <- ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
        cat(sprintf("  %-25s P = %s\n", sg, p_txt))
      }
    }
    cat("\n")
  }
}
cat("Done.\n")
###############################################################################
# NHANES · 亚组分析与交互作用检验 · 与主 Cox Model 3 完全调整一致版
#
# 本脚本做什么：
#   · 使用当前环境中的 cohort / w_adj / SDMVPSU / SDMVSTRA
#   · 不重新纳排、不重新插补、不重建权重
#   · 亚组内 Cox 与交互模型均使用 NHANES 主 Cox 的 Model 3 调整集
#   · 增加 Events 列
#   · 交互检验：design-based joint Wald，regTermTest(method="Wald")
#   · BH-FDR：每张 exposure-outcome 表内 12 个亚组；另存全局 288 次 BH
#   · 主表默认只放 BH-adjusted 交互 P
#
# 输出目录：
#   Subgroup_interaction_Model3_weighted/
#     - 24 张 xlsx
#     - NHANES_Subgroup_interaction_audit_288_Model3.csv
#     - NHANES_Subgroup_event_count_check_Model3.csv
#     - NHANES_Subgroup_interaction_footnote_Model3.txt
###############################################################################

library(survey)
library(survival)
library(dplyr)
library(writexl)

options(survey.lonely.psu = "adjust")
options(stringsAsFactors = FALSE)

## =====================================================================
