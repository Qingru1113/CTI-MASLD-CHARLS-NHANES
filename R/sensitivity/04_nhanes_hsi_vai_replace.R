# ============================================================================
# 04_nhanes_hsi_vai_replace.R
# Role:    Sensitivity / heterogeneity
# Content: NHANES HSI>36 / VAI>=2 alternative case definitions (12-index version)
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


library(dplyr)
library(survey)
library(mice)
library(survival)
library(cmprsk)

# 若 step3 尚未读入
step3_sens <- NHANES_step3_after_liver_excl

# ==================== 关键修正：重新计算正确的 HSI ====================
# 先检查关键变量是否存在
stopifnot(all(c("LBXSATSI", "LBXSASSI", "BMXBMI", "RIAGENDR", "DIQ010") %in% names(step3_sens)))

# 计算 ALT/AST 比值
step3_sens <- step3_sens %>%
  mutate(
    alt_ast_ratio = LBXSATSI / LBXSASSI,
    # 文献标准 HSI 公式
    HSI_correct = 8 * alt_ast_ratio + BMXBMI +
      ifelse(DIQ010 == 1, 2, 0) +  # 糖尿病+2
      ifelse(RIAGENDR == "Female" | RIAGENDR == 2, 2, 0),  # 女性+2

    # 同时修正 VAI（确保使用正确单位）
    # 注意：the analyst的 TG 是 mg/dL，HDL 需要确认单位
    VAI_male = (BMXWAIST / (39.68 + 1.88 * BMXBMI)) * (LBXTR / 1.03) * (1.31 / HDL),
    VAI_female = (BMXWAIST / (36.58 + 1.89 * BMXBMI)) * (LBXTR / 0.81) * (1.52 / HDL),
    VAI_correct = ifelse(RIAGENDR == "Male" | RIAGENDR == 1, VAI_male, VAI_female)
  )

# 查看修正后的分布
cat("修正后 HSI 描述统计:\n")
print(summary(step3_sens$HSI_correct))
cat("HSI > 36 的人数:", sum(step3_sens$HSI_correct > 36, na.rm = TRUE), "\n")
cat("HSI > 36 且 metabolic_any == 1 的人数:",
    sum(step3_sens$HSI_correct > 36 & step3_sens$metabolic_any == 1, na.rm = TRUE), "\n")

cat("\n修正后 VAI 描述统计:\n")
print(summary(step3_sens$VAI_correct))
cat("VAI >= 2 的人数:", sum(step3_sens$VAI_correct >= 2, na.rm = TRUE), "\n")
cat("VAI >= 2 且 metabolic_any == 1 的人数:",
    sum(step3_sens$VAI_correct >= 2 & step3_sens$metabolic_any == 1, na.rm = TRUE), "\n")

# 用修正后的变量定义 MASLD
step3_sens <- step3_sens %>%
  mutate(
    masld_hsi = ifelse(HSI_correct > 36 & metabolic_any == 1, 1, 0),
    masld_vai = ifelse(VAI_correct >= 2 & metabolic_any == 1, 1, 0)
  )

# 检查新定义下的人数
cat("\n=== 修正后 MASLD 定义人数 ===")
cat("\nHSI 定义:", sum(step3_sens$masld_hsi, na.rm = TRUE))
cat("\nVAI 定义:", sum(step3_sens$masld_vai, na.rm = TRUE))
cat("\n原 US-FLI 定义:", sum(step3_sens$US_FLI >= 30 & step3_sens$metabolic_any == 1, na.rm = TRUE))

# =========== 离群值缩尾处理（1%~99%）===========
# 定义缩尾函数
winsorize <- function(x, probs = c(0.01, 0.99)) {
  limits <- quantile(x, probs, na.rm = TRUE)
  x[x < limits[1]] <- limits[1]
  x[x > limits[2]] <- limits[2]
  return(x)
}

# 对构成 CTI 的原始变量进行缩尾（覆盖原列，变量名不变）
# 注意：NHANES 中变量名为 CRP, LBXTR(TG), LBXGLU(FBG)
step3_sens$CRP     <- winsorize(step3_sens$CRP)
step3_sens$TG   <- winsorize(step3_sens$TG)
step3_sens$FBG  <- winsorize(step3_sens$FBG)

# 如果你想同时对 BMI 和 腰围 也缩尾（可选，预防后续衍生指标异常）
step3_sens$BMXBMI   <- winsorize(step3_sens$BMXBMI)
step3_sens$BMXWAIST <- winsorize(step3_sens$BMXWAIST)

cat("✓ 已完成原始变量缩尾处理，后续 CTI 系列指标将基于干净数据计算。\n")


# ---------------------------------------------------------------------------
# Earlier 4-index version removed; the 12-index version below is authoritative.
# See docs/VERSION_HISTORY.md.
# ---------------------------------------------------------------------------

# ==================== 前置：确保 step3_sens 包含所有需要的成分变量 ====================
# （如果已经在环境中算好了 VAI_correct 等，这步可跳过）
# 确保 RIAGENDR 是数值或因子均可，下面公式里用 1/2 判断

# ==================== 敏感性分析函数（已扩展至12个指标）==============================

run_sensitivity_fixed_safe <- function(base_data, masld_var, sens_name) {

  cat("\n========== 敏感性分析:", sens_name, "==========\n")

  ## 1. 纳排
  step4 <- base_data %>% filter(.data[[masld_var]] == 1)
  cat(sprintf("Step4 新MASLD人数: %d\n", nrow(step4)))

  step5 <- step4 %>% filter(eligstat == 1)
  step6 <- step5 %>% filter(complete.cases(CRP, LBXTR, LBXGLU, BMXBMI, BMXWAIST, BMXHT))
  step7 <- step6 %>% filter(!is.na(mortstat), !is.na(permth_exm))

  cohort <- step7
  cat(sprintf("最终 cohort 人数: %d (全因死亡:%d, 心血管死亡:%d)\n",
              nrow(cohort),
              sum(cohort$all_cause_mortality, na.rm=TRUE),
              sum(cohort$cvd_mortality, na.rm=TRUE)))

  ## 2. 权重
  if ("w_adj" %in% names(cohort)) {
    cat("✓ 使用已有 w_adj\n")
  } else if (all(c("WTSAF2YR","WTSAF4YR","cycle") %in% names(cohort))) {
    cat("✓ 计算 w_adj\n")
    cohort <- cohort %>%
      mutate(
        is_9902 = cycle %in% c("1999-2000","2001-2002"),
        w_adj = case_when(
          is_9902 & !is.na(WTSAF4YR) ~ WTSAF4YR * (2/8),
          !is_9902 & !is.na(WTSAF2YR) ~ WTSAF2YR * (1/8),
          TRUE ~ NA_real_
        )
      )
  }

  cohort <- cohort %>% filter(!is.na(w_adj), w_adj > 0)

  ## 3. 多重插补（不变）
  vars_to_impute <- c(
    "education_level","pir_level","marital_status",
    "smoking_status","drinking_status",
    "BMXBMI","BMXWAIST",
    "LBXSATSI","LBXSASSI","LBXPLTSI","creatinine","fasting_insulin",
    "total_cholesterol","LBXWBCSI","LBXSGTSI","LBXHGB","LBDLDL","CRP",
    "ALP","AL","STB","UA","BUN","Neutrophil","Lymphocyte","Monocyte",
    "HDL",
    "cvd_hist","diabetes_hist","hypertension_hist","dyslipidemia_hist"
  )
  vars_to_impute <- vars_to_impute[vars_to_impute %in% names(cohort)]

  impute_data <- cohort[vars_to_impute]
  for(v in names(impute_data)) {
    if(is.character(impute_data[[v]])) impute_data[[v]] <- as.factor(impute_data[[v]])
  }

  set.seed(12345)
  imp <- mice(impute_data, m=5, maxit=20, printFlag=FALSE)
  cohort_imp <- complete(imp, 1)

  for(v in vars_to_impute) {
    if(v %in% names(cohort_imp)) cohort[[v]] <- cohort_imp[[v]]
  }

  # 确保 TG 和 FBG 变量名与你的数据一致
  # 原代码用 TG 和 FBG，如果你的数据是 LBXTR 和 LBXGLU，在这里统一：
  if(!"TG" %in% names(cohort)) cohort$TG <- cohort$LBXTR
  if(!"FBG" %in% names(cohort)) cohort$FBG <- cohort$LBXGLU

  ## 4. ★★★ CTI 及全部12个衍生指标计算 ★★★
  cohort <- cohort %>%
    mutate(
      # ---- 基础 CTI ----
      CTI = 0.412 * log(CRP) + log(TG * FBG) / 2,

      # ---- 简单乘积类（4个）----
      CTI_BMI  = CTI * BMXBMI,
      CTI_WC   = CTI * BMXWAIST,
      CTI_WHtR = CTI * (BMXWAIST / BMXHT),
      WWI      = BMXWAIST / sqrt(BMXBMI),          # 腰围调整指数
      CTI_WWI  = CTI * WWI,

      # ---- ABSI ----
      ABSI     = (BMXWAIST / 100) / (BMXBMI^(2/3) * (BMXHT/100)^(1/2)),
      CTI_ABSI = CTI * ABSI,

      # ---- RFM（Relative Fat Mass）----
      RFM      = ifelse(RIAGENDR == "Male" | RIAGENDR == 1 | RIAGENDR == "Male",
                        64 - 20 * (BMXHT / BMXWAIST),
                        76 - 20 * (BMXHT / BMXWAIST)),
      CTI_RFM  = CTI * RFM,

      # ---- BRI（Body Roundness Index）----
      BRI      = 364.2 - 365.5 * sqrt((BMXWAIST/100)^2 / (BMXHT/100) + 1),
      CTI_BRI  = CTI * BRI,

      # ---- LAP（Lipid Accumulation Product）----
      LAP      = ifelse(RIAGENDR == "Male" | RIAGENDR == 1 | RIAGENDR == "Male",
                        (BMXWAIST - 102) * (TG / 2.28),
                        (BMXWAIST - 65) * (TG / 2.28)),
      CTI_LAP  = CTI * LAP,

      # ---- VAI（Visceral Adiposity Index）----
      # 如果 base_data 里已有 VAI_correct 就直接用，否则现场算
      VAI_tmp  = ifelse(RIAGENDR == "Male" | RIAGENDR == 1 | RIAGENDR == "Male",
                        (BMXWAIST / (39.68 + 1.88 * BMXBMI)) * (TG / 1.03) * (1.31 / HDL),
                        (BMXWAIST / (36.58 + 1.89 * BMXBMI)) * (TG / 0.81) * (1.52 / HDL)),
      CTI_VAI  = CTI * ifelse(is.na(VAI_correct), VAI_tmp, VAI_correct),

      # ---- BFP（体脂百分比，Deurenberg简化公式）----
      BFP      = ifelse(RIAGENDR == "Male" | RIAGENDR == 1 | RIAGENDR == "Male",
                        1.20 * BMXBMI + 0.23 * RIDAGEYR - 16.2,
                        1.20 * BMXBMI + 0.23 * RIDAGEYR - 5.4),
      CTI_BFP  = CTI * BFP,

      # ---- CVAI（中国内脏脂肪指数）----
      CVAI     = ifelse(RIAGENDR == "Male" | RIAGENDR == 1 | RIAGENDR == "Male",
                        -267.93 + 4.46 * BMXWAIST + 4.63 * BMXBMI + 0.78 * RIDAGEYR,
                        -187.32 + 1.67 * BMXWAIST + 2.42 * BMXBMI + 1.12 * RIDAGEYR),
      CTI_CVAI = CTI * CVAI
    )

  ## 5. ★★★ 标准化（自动适配全部12个指标）★★★
  exposures_all <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
                     "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
                     "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")

  cohort <- cohort %>%
    mutate(across(all_of(exposures_all),
                  ~ (. - mean(., na.rm = TRUE)) / sd(., na.rm = TRUE),
                  .names = "{.col}_sd"))

  ## 6. 修复 RIAGENDR（不变）
  if(exists("GEN.data")) {
    cohort <- cohort %>%
      select(-RIAGENDR) %>%
      left_join(GEN.data[, c("SEQN","RIAGENDR")], by="SEQN")
  }
  cohort$RIAGENDR <- factor(cohort$RIAGENDR, levels=c(1,2), labels=c("Male","Female"))

  ## 7. Survey design（不变）
  nhanes_design <- svydesign(
    id = ~SDMVPSU,
    strata = ~SDMVSTRA,
    weights = ~w_adj,
    data = cohort,
    nest = TRUE
  )

  ## 8. 协变量（不变）
  covar_model2 <- "RIDAGEYR + RIAGENDR"
  covar_model3 <- paste(
    covar_model2,
    "+ race_ethnicity_label + education_level + pir_level + marital_status",
    "+ smoking_status + drinking_status",
    "+ cvd_hist_label + diabetes_hist_label + hypertension_hist_label + dyslipidemia_hist_label"
  )

  ## 9. ★★★ exposures 向量扩展 ★★★
  exposures <- exposures_all  # 直接使用上面定义的12个

  outcomes <- c("all_cause_mortality","cvd_mortality")

  ## 10. 安全提取 HR（不变）
  safe_extract_hr <- function(model, term_name) {
    if (is.null(model) || any(is.na(coef(model)))) {
      return(data.frame(HR = NA, CI_low = NA, CI_high = NA, P_value = NA))
    }
    s <- tryCatch(summary(model), error = function(e) NULL)
    if (is.null(s) || nrow(s$coefficients) == 0) {
      return(data.frame(HR = NA, CI_low = NA, CI_high = NA, P_value = NA))
    }
    if (!term_name %in% rownames(s$coefficients)) {
      return(data.frame(HR = NA, CI_low = NA, CI_high = NA, P_value = NA))
    }
    hr_val <- exp(coef(model)[term_name])
    ci_val <- extract_robust_ci(model, term_name)   # design-based robust SE
    p_val  <- s$coefficients[term_name, "Pr(>|z|)"]
    data.frame(HR = as.numeric(hr_val), CI_low = as.numeric(ci_val[1]),
               CI_high = as.numeric(ci_val[2]), P_value = as.numeric(p_val))
  }

  ## 11. 主循环（无需修改，自动遍历12个指标 × 2个结局 × 3个模型）
  results_list <- list()
  counter <- 1

  for(exp in exposures) {
    exp_sd <- paste0(exp, "_sd")
    for(outc in outcomes) {

      form1 <- as.formula(paste0("Surv(survival_time_months, ", outc, ") ~ ", exp_sd))
      form2 <- as.formula(paste0("Surv(survival_time_months, ", outc, ") ~ ", exp_sd, " + ", covar_model2))
      form3 <- as.formula(paste0("Surv(survival_time_months, ", outc, ") ~ ", exp_sd, " + ", covar_model3))

      m1 <- tryCatch(svycoxph(form1, design = nhanes_design), error = function(e) NULL)
      m2 <- tryCatch(svycoxph(form2, design = nhanes_design), error = function(e) NULL)
      m3 <- tryCatch(svycoxph(form3, design = nhanes_design), error = function(e) NULL)

      row1 <- cbind(
        data.frame(Sensitivity = sens_name, Exposure = exp, Outcome = outc, Model = "Model1",
                   stringsAsFactors = FALSE),
        safe_extract_hr(m1, exp_sd)
      )
      row2 <- cbind(
        data.frame(Sensitivity = sens_name, Exposure = exp, Outcome = outc, Model = "Model2",
                   stringsAsFactors = FALSE),
        safe_extract_hr(m2, exp_sd)
      )
      row3 <- cbind(
        data.frame(Sensitivity = sens_name, Exposure = exp, Outcome = outc, Model = "Model3",
                   stringsAsFactors = FALSE),
        safe_extract_hr(m3, exp_sd)
      )

      results_list[[counter]] <- row1; counter <- counter + 1
      results_list[[counter]] <- row2; counter <- counter + 1
      results_list[[counter]] <- row3; counter <- counter + 1
    }
  }

  results_df <- do.call(rbind, results_list)
  rownames(results_df) <- NULL

  cat("\n✅ Cox 回归完成（共", nrow(results_df), "行结果）\n")
  print(head(results_df, 12))

  return(list(cohort = cohort, results = results_df))
}

# ==================== 运行敏感性分析 ====================
sens_hsi <- run_sensitivity_fixed_safe(step3_sens, "masld_hsi", "HSI>36")
sens_vai <- run_sensitivity_fixed_safe(step3_sens, "masld_vai", "VAI>=2")

# 保存
saveRDS(sens_hsi$cohort, "NHANES_sensitivity_HSI_safe.rds")
saveRDS(sens_vai$cohort, "NHANES_sensitivity_VAI_safe.rds")
write.csv(sens_hsi$results, "sens_nhanes_hsi.csv", row.names = FALSE)
write.csv(sens_vai$results, "sens_nhanes_vai.csv", row.names = FALSE)

cat("\n=== 敏感性分析全部完成！===\n")
cat("每个定义生成", 12 * 2 * 3, "行回归结果（12指标 × 2结局 × 3模型）\n")


# ==================== 敏感性分析函数（输出格式与主分析完全一致）====================

run_sensitivity_with_tables <- function(base_data, masld_var, sens_name) {

  cat("\n========== 敏感性分析:", sens_name, "==========\n")

  # --------- 1. 纳排 ---------
  step4 <- base_data %>% filter(.data[[masld_var]] == 1)
  cat(sprintf("Step4 MASLD人数: %d\n", nrow(step4)))

  step5 <- step4 %>% filter(eligstat == 1)
  step6 <- step5 %>% filter(complete.cases(CRP, LBXTR, LBXGLU, BMXBMI, BMXWAIST, BMXHT))
  step7 <- step6 %>% filter(!is.na(mortstat), !is.na(permth_exm))

  cohort <- step7
  cat(sprintf("最终 cohort 人数: %d (全因死亡:%d, 心血管死亡:%d)\n",
              nrow(cohort),
              sum(cohort$all_cause_mortality, na.rm=TRUE),
              sum(cohort$cvd_mortality, na.rm=TRUE)))

  # --------- 2. 权重 ---------
  if ("w_adj" %in% names(cohort)) {
    cat("✓ 使用已有 w_adj\n")
  } else {
    cohort <- cohort %>%
      mutate(is_9902 = cycle %in% c("1999-2000","2001-2002"),
             w_adj = case_when(
               is_9902 & !is.na(WTSAF4YR) ~ WTSAF4YR * (2/8),
               !is_9902 & !is.na(WTSAF2YR) ~ WTSAF2YR * (1/8),
               TRUE ~ NA_real_
             ))
  }
  cohort <- cohort %>% filter(!is.na(w_adj), w_adj > 0)

  # --------- 3. 多重插补（不变）---------
  vars_to_impute <- c(
    "education_level","pir_level","marital_status",
    "smoking_status","drinking_status",
    "BMXBMI","BMXWAIST",
    "LBXSATSI","LBXSASSI","LBXPLTSI","creatinine","fasting_insulin",
    "total_cholesterol","LBXWBCSI","LBXSGTSI","LBXHGB","LBDLDL","CRP",
    "ALP","AL","STB","UA","BUN","Neutrophil","Lymphocyte","Monocyte",
    "HDL",
    "cvd_hist","diabetes_hist","hypertension_hist","dyslipidemia_hist"
  )
  vars_to_impute <- vars_to_impute[vars_to_impute %in% names(cohort)]

  impute_data <- cohort[vars_to_impute]
  for(v in names(impute_data)) { if(is.character(impute_data[[v]])) impute_data[[v]] <- as.factor(impute_data[[v]]) }

  set.seed(12345)
  imp <- mice(impute_data, m=5, maxit=20, printFlag=FALSE)
  cohort_imp <- complete(imp, 1)
  for(v in vars_to_impute) { if(v %in% names(cohort_imp)) cohort[[v]] <- cohort_imp[[v]] }

  if(!"TG" %in% names(cohort)) cohort$TG <- cohort$LBXTR
  if(!"FBG" %in% names(cohort)) cohort$FBG <- cohort$LBXGLU

  # --------- 4. CTI 及12个衍生指标 ---------
  cohort <- cohort %>%
    mutate(
      CTI = 0.412 * log(CRP) + log(TG * FBG) / 2,
      CTI_BMI  = CTI * BMXBMI,
      CTI_WC   = CTI * BMXWAIST,
      CTI_WHtR = CTI * (BMXWAIST / BMXHT),
      WWI      = BMXWAIST / sqrt(BMXBMI),
      CTI_WWI  = CTI * WWI,
      ABSI     = (BMXWAIST/100) / (BMXBMI^(2/3) * (BMXHT/100)^(1/2)),
      CTI_ABSI = CTI * ABSI,
      RFM      = ifelse(RIAGENDR == "Male"|RIAGENDR==1, 64 - 20*(BMXHT/BMXWAIST), 76 - 20*(BMXHT/BMXWAIST)),
      CTI_RFM  = CTI * RFM,
      BRI      = 364.2 - 365.5 * sqrt((BMXWAIST/100)^2/(BMXHT/100)+1),
      CTI_BRI  = CTI * BRI,
      LAP      = ifelse(RIAGENDR == "Male"|RIAGENDR==1, (BMXWAIST-102)*(TG/2.28), (BMXWAIST-65)*(TG/2.28)),
      CTI_LAP  = CTI * LAP,
      VAI_tmp  = ifelse(RIAGENDR == "Male"|RIAGENDR==1, (BMXWAIST/(39.68+1.88*BMXBMI))*(TG/1.03)*(1.31/HDL),
                        (BMXWAIST/(36.58+1.89*BMXBMI))*(TG/0.81)*(1.52/HDL)),
      CTI_VAI  = CTI * ifelse(is.na(VAI_correct), VAI_tmp, VAI_correct),
      BFP      = ifelse(RIAGENDR == "Male"|RIAGENDR==1, 1.20*BMXBMI+0.23*RIDAGEYR-16.2, 1.20*BMXBMI+0.23*RIDAGEYR-5.4),
      CTI_BFP  = CTI * BFP,
      CVAI     = ifelse(RIAGENDR == "Male"|RIAGENDR==1, -267.93+4.46*BMXWAIST+4.63*BMXBMI+0.78*RIDAGEYR,
                        -187.32+1.67*BMXWAIST+2.42*BMXBMI+1.12*RIDAGEYR),
      CTI_CVAI = CTI * CVAI
    )

  # --------- 5. 标准化 ---------
  exposures_all <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
                     "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")

  cohort <- cohort %>%
    mutate(across(all_of(exposures_all), ~ (. - mean(., na.rm=TRUE))/sd(., na.rm=TRUE), .names = "{.col}_sd"))

  # --------- 6. 创建四分位数（因子 + 数值）---------
  for (exp in exposures_all) {
    q_cuts <- quantile(cohort[[exp]], probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
    cohort[[paste0(exp, "_Q")]] <- cut(cohort[[exp]], breaks = c(-Inf, q_cuts, Inf),
                                       labels = c("Q1","Q2","Q3","Q4"), include.lowest = TRUE)
    cohort[[paste0(exp, "_Q_num")]] <- as.numeric(cohort[[paste0(exp, "_Q")]])
  }

  # --------- 7. 重建 survey design（必须在使用新变量后）---------
  nhanes_design <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w_adj, data = cohort, nest = TRUE)

  # --------- 8. 协变量（与主分析完全一致）---------
  covar_model2 <- "RIDAGEYR + RIAGENDR"
  covar_model3 <- paste(covar_model2,
                        "+ race_ethnicity_label + education_level + pir_level + marital_status",
                        "+ smoking_status + drinking_status",
                        "+ cvd_hist_label + diabetes_hist_label + hypertension_hist_label + dyslipidemia_hist_label")

  # --------- 9. 辅助函数（与主分析完全一致）---------
  extract_cox_generic <- function(model, row_index = 1) {
    if(is.null(model)) return(c(HR = NA, CI_low = NA, CI_high = NA, P = NA))
    s <- summary(model)
    if(is.null(s$coefficients) || nrow(s$coefficients) < row_index) return(c(HR = NA, CI_low = NA, CI_high = NA, P = NA))
    coef_row <- s$coefficients[row_index, , drop = FALSE]
    conf_row <- s$conf.int[row_index, , drop = FALSE]
    hr <- as.numeric(conf_row[1, "exp(coef)"])
    ci_low <- as.numeric(conf_row[1, "lower .95"])
    ci_high <- as.numeric(conf_row[1, "upper .95"])
    p_val <- as.numeric(coef_row[1, "Pr(>|z|)"])
    return(c(HR = hr, CI_low = ci_low, CI_high = ci_high, P = p_val))
  }

  format_hr_ci_p <- function(hr, ci_low, ci_high, p) {
    if(is.na(hr)) return("-")
    p_str <- ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
    sprintf("%.3f (%.3f-%.3f), %s", hr, ci_low, ci_high, p_str)
  }

  # --------- 10. 主循环：生成与主分析完全一致的表格 ---------
  outcomes <- c("all_cause_mortality", "cvd_mortality")

  for (exp in exposures_all) {
    exp_sd <- paste0(exp, "_sd")
    q_var <- paste0(exp, "_Q")
    num_var <- paste0(exp, "_Q_num")

    for (j in seq_along(outcomes)) {
      outcome <- outcomes[j]
      outcome_name <- ifelse(outcome == "all_cause_mortality", "AllCause", "CVD")

      # 初始化结果表
      results_df <- data.frame(Variable = character(), Model1 = character(),
                               Model2 = character(), Model3 = character(), stringsAsFactors = FALSE)

      # ---- 连续变量 (per 1-SD) ----
      formulas_cont <- list(
        Model1 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd)),
        Model2 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd, " + ", covar_model2)),
        Model3 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd, " + ", covar_model3))
      )
      models_cont <- lapply(formulas_cont, function(f) tryCatch(svycoxph(f, design = nhanes_design), error = function(e) NULL))

      cont_row <- data.frame(Variable = paste0(exp, " (per 1-SD)"), stringsAsFactors = FALSE)
      for (mn in names(models_cont)) {
        res <- extract_cox_generic(models_cont[[mn]], 1)
        cont_row[[mn]] <- format_hr_ci_p(res["HR"], res["CI_low"], res["CI_high"], res["P"])
      }
      results_df <- rbind(results_df, cont_row)

      # ---- 四分位数 ----
      formulas_q <- list(
        Model1 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ factor(", q_var, ")")),
        Model2 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ factor(", q_var, ") + ", covar_model2)),
        Model3 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ factor(", q_var, ") + ", covar_model3))
      )
      models_q <- lapply(formulas_q, function(f) tryCatch(svycoxph(f, design = nhanes_design), error = function(e) NULL))

      # Q1 参考行
      q1_row <- data.frame(Variable = "Q1", Model1 = "1.00 (Reference)", Model2 = "1.00 (Reference)", Model3 = "1.00 (Reference)", stringsAsFactors = FALSE)
      results_df <- rbind(results_df, q1_row)

      for (q in c("Q2", "Q3", "Q4")) {
        q_row <- data.frame(Variable = q, stringsAsFactors = FALSE)
        for (mn in names(models_q)) {
          m <- models_q[[mn]]
          if(is.null(m)) { q_row[[mn]] <- "-"; next }
          s <- summary(m)
          if(is.null(s$coefficients)) { q_row[[mn]] <- "-"; next }
          row_idx <- grep(q, rownames(s$coefficients), fixed = TRUE)
          if(length(row_idx) == 0) { q_row[[mn]] <- "-"; next }
          res <- extract_cox_generic(m, row_idx[1])
          q_row[[mn]] <- format_hr_ci_p(res["HR"], res["CI_low"], res["CI_high"], res["P"])
        }
        results_df <- rbind(results_df, q_row)
      }

      # ---- P for trend ----
      formulas_trend <- list(
        Model1 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", num_var)),
        Model2 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", num_var, " + ", covar_model2)),
        Model3 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", num_var, " + ", covar_model3))
      )
      models_trend <- lapply(formulas_trend, function(f) tryCatch(svycoxph(f, design = nhanes_design), error = function(e) NULL))

      trend_row <- data.frame(Variable = "P for trend", stringsAsFactors = FALSE)
      for (mn in names(models_trend)) {
        m <- models_trend[[mn]]
        if(is.null(m)) { trend_row[[mn]] <- "-"; next }
        s <- summary(m)
        if(is.null(s$coefficients) || nrow(s$coefficients) == 0) { trend_row[[mn]] <- "-"; next }
        p_val <- s$coefficients[1, "Pr(>|z|)"]
        trend_row[[mn]] <- ifelse(p_val < 0.001, "<0.001", sprintf("%.3f", p_val))
      }
      results_df <- rbind(results_df, trend_row)

      # ---- 输出 Excel ----
      filename <- paste0("Sensitivity_", sens_name, "_", exp, "_", outcome_name, ".xlsx")
      write_xlsx(results_df, filename)
      cat(sprintf("  ✓ 已保存: %s\n", filename))
    }
  }

  cat(sprintf("\n✅ %s 敏感性分析完成！共生成 %d 个表格文件\n", sens_name, length(exposures_all)*2))
  return(cohort)
}

# ==================== 运行 ====================
sens_hsi_cohort <- run_sensitivity_with_tables(step3_sens, "masld_hsi", "HSIgt36")
sens_vai_cohort <- run_sensitivity_with_tables(step3_sens, "masld_vai", "VAIge2")

# 保存 cohort（如需后续分析）
saveRDS(sens_hsi_cohort, "NHANES_sensitivity_HSI_cohort.rds")
saveRDS(sens_vai_cohort, "NHANES_sensitivity_VAI_cohort.rds")

cat("\n🎉 所有敏感性分析表格已生成！\n")
cat("文件命名规则: Sensitivity_{定义}_{指标}_{结局}.xlsx\n")
cat("示例: Sensitivity_HSIgt36_CTI_AllCause.xlsx\n")

###############################################################################
# CAP >= 248 dB/m 影像学定义 MASLD 敏感性分析（完整final版）
#
# 适用环境：当前 R 环境有 NHANES_step3_after_liver_excl / step3_sens，
#           但 step3_sens 不含 CAP 列；2017-2018 XPT 在本地目录。
#
# 已纳入的修正：
###############################################################################

options(survey.lonely.psu = "adjust", stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(dplyr)
  library(haven)
  library(survey)
  library(survival)
})
library(writexl)

CAP_CUT   <- 248                 # ★ 单一阈值
SENS      <- "CAPge248"
TIME_MIN  <- 0                  # 若 svycoxph 拒收 Surv(0,1)，改为 1 后在表注说明
DO_WINSOR <- TRUE               # step3_sens 已缩尾时，二次 1%/99% 缩尾不改变结果

BASE_1718 <- file.path(DATA_DIR, "nhanes")
OUT       <- file.path(getwd(), "Imaging_CAP248")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
if (!dir.exists(BASE_1718))
  stop("请把 BASE_1718 改成 2017-2018 XPT 文件所在目录：", BASE_1718)

## ===========================================================================
## 0. 基础对象与辅助函数
## ===========================================================================

if (exists("NHANES_step3_after_liver_excl"))
  step3_sens <- NHANES_step3_after_liver_excl
if (!exists("step3_sens"))
  stop("当前环境找不到 step3_sens / NHANES_step3_after_liver_excl")

to_num <- function(x) {
  if (inherits(x, "haven_labelled")) return(as.numeric(x))
  if (is.factor(x)) return(suppressWarnings(as.numeric(as.character(x))))
  suppressWarnings(as.numeric(x))
}
norm_sex <- function(x) {
  vals <- to_num(x)
  txt  <- suppressWarnings(as.character(x))
  out  <- rep(NA_character_, length(x))
  out[txt %in% c("Male","male","MALE","1")]     <- "Male"
  out[txt %in% c("Female","female","FEMALE","2")] <- "Female"
  out[is.na(out) & vals %in% 1] <- "Male"
  out[is.na(out) & vals %in% 2] <- "Female"
  factor(out, levels = c("Male","Female"))
}
bin1 <- function(x) ifelse(is.na(x), 0L, as.integer(x))

find_xpt <- function(stem) {
  f <- list.files(BASE_1718,
                  pattern = paste0("^", stem, "\\.(XPT|xpt)$"),
                  recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (length(f)) f[1] else NA_character_
}
read_xpt1 <- function(stem) {
  f <- find_xpt(stem)
  if (is.na(f)) stop("找不到 ", stem, ".XPT；请检查 BASE_1718")
  haven::read_xpt(f)
}

## ===========================================================================
## 1. 读取 2017-2018 CAP / 设计变量 / WTSAF2YR
## ===========================================================================

## 1.1 LUX_J：CAP 与检查状态
lux <- read_xpt1("LUX_J")
need_lux <- c("SEQN","LUXCAPM","LUAXSTAT")
if (length(setdiff(need_lux, names(lux))))
  stop("LUX_J 缺列：", paste(setdiff(need_lux, names(lux)), collapse=", "))

cap_j <- data.frame(
  SEQN         = to_num(lux$SEQN),
  img_LUXCAPM  = to_num(lux$LUXCAPM),
  img_LUAXSTAT = to_num(lux$LUAXSTAT),
  stringsAsFactors = FALSE
)
if ("LUXSIQRM" %in% names(lux)) cap_j$img_LUXSIQRM <- to_num(lux$LUXSIQRM)
if ("LUAPNME"  %in% names(lux)) cap_j$img_LUAPNME  <- as.character(lux$LUAPNME)

cap_j <- cap_j %>%
  mutate(
    CAP_available = is.finite(img_LUXCAPM),
    CAP_complete  = (img_LUAXSTAT == 1) & CAP_available
  ) %>%
  distinct(SEQN, .keep_all = TRUE)

## 1.2 DEMO_J：单周期 PSU / strata / 人口学
demo <- read_xpt1("DEMO_J")
need_demo <- c("SEQN","SDMVPSU","SDMVSTRA","RIDAGEYR","RIAGENDR")
if (length(setdiff(need_demo, names(demo))))
  stop("DEMO_J 缺列：", paste(setdiff(need_demo, names(demo)), collapse=", "))

demo_map <- data.frame(
  SEQN         = to_num(demo$SEQN),
  img_SDMVPSU  = to_num(demo$SDMVPSU),
  img_SDMVSTRA = to_num(demo$SDMVSTRA),
  img_RIDAGEYR = to_num(demo$RIDAGEYR),
  img_RIAGENDR = demo$RIAGENDR,
  stringsAsFactors = FALSE
)
if ("RIDRETH3" %in% names(demo)) demo_map$img_RIDRETH3 <- to_num(demo$RIDRETH3)
demo_map <- demo_map %>% distinct(SEQN, .keep_all = TRUE)

## 1.3 WTSAF2YR：优先常见空腹子样本文件，再扫描全部 _J.XPT
find_wtsaf2yr <- function() {
  cand <- c("GLU_J","INS_J","TRIGLY_J","HDL_J","TCHOL_J","BIOPRO_J")
  for (s in cand) {
    f <- find_xpt(s)
    if (!is.na(f)) {
      z <- haven::read_xpt(f)
      if (all(c("SEQN","WTSAF2YR") %in% names(z)))
        return(list(file = f, data = z[, c("SEQN","WTSAF2YR"), drop = FALSE]))
    }
  }
  fs <- list.files(BASE_1718, pattern = "(_J|_j)\\.(XPT|xpt)$",
                   recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  for (f in fs) {
    z <- haven::read_xpt(f)
    if (all(c("SEQN","WTSAF2YR") %in% names(z)))
      return(list(file = f, data = z[, c("SEQN","WTSAF2YR"), drop = FALSE]))
  }
  stop("未在 2017-2018 _J.XPT 中找到 WTSAF2YR；",
       "请确认用的是单周期空腹子样本文件，而不是 pre-pandemic PRP 权重文件")
}
wsrc <- find_wtsaf2yr()
cat("[权重] WTSAF2YR 来源文件：", basename(wsrc$file), "\n")

wtsaf <- wsrc$data
names(wtsaf)[names(wtsaf) == "WTSAF2YR"] <- "img_WTSAF2YR"
wtsaf$SEQN <- to_num(wtsaf$SEQN)
wtsaf$img_WTSAF2YR <- to_num(wtsaf$img_WTSAF2YR)
wtsaf <- wtsaf %>% distinct(SEQN, .keep_all = TRUE)

## ===========================================================================
## 1.4 构建 CAP.map 并 left_join（SEQN 重复修复版）
## ===========================================================================

if (!"SEQN" %in% names(step3_sens))
  stop("step3_sens 必须保留 SEQN，不能按行号合并 CAP")

step3_sens$SEQN <- to_num(step3_sens$SEQN)

## ① 删除 NA SEQN 占位行（本例为 0 行，保留作通用防护）
n_na <- sum(is.na(step3_sens$SEQN))
if (n_na > 0) {
  cat(sprintf("[SEQN] 删除 %d 行 SEQN=NA 的占位行\n", n_na))
  step3_sens <- step3_sens %>% filter(!is.na(SEQN))
}

## ② 右表唯一：left_join 膨胀只可能来自 CAP.map，这是唯一硬闸门
CAP.map <- demo_map %>%
  left_join(wtsaf, by = "SEQN") %>%
  left_join(cap_j, by = "SEQN") %>%
  mutate(
    img_weight_name = "WTSAF2YR",
    img_weight_ok   = !is.na(img_WTSAF2YR) & img_WTSAF2YR > 0,
    CAP_available   = ifelse(is.na(CAP_available), FALSE, CAP_available),
    CAP_complete    = ifelse(is.na(CAP_complete),  FALSE, CAP_complete)
  ) %>%
  distinct(SEQN, .keep_all = TRUE)

stopifnot(sum(is.na(CAP.map$SEQN)) == 0, !anyDuplicated(CAP.map$SEQN))
cat(sprintf("[右表] CAP.map 唯一 SEQN=%d | WTSAF2YR>0=%d | CAP完整=%d\n",
            nrow(CAP.map), sum(CAP.map$img_weight_ok, na.rm=TRUE),
            sum(CAP.map$CAP_complete, na.rm=TRUE)))

## ③ 左表：确认同 SEQN 是完整拷贝后才全局去重
sig_col <- function(z) if (is.numeric(z)) as.character(round(z, 6)) else as.character(z)
key <- intersect(c(
  "SEQN","cycle","eligstat","CRP","LBXTR","LBXGLU","TG","FBG",
  "BMXBMI","BMXWAIST","BMXHT","LBXSATSI","LBXSASSI","HDL","DIQ010",
  "metabolic_any","mortstat","permth_exm","survival_time_months",
  "all_cause_mortality","cvd_mortality","RIDAGEYR","RIAGENDR",
  "w_adj","WTSAF2YR","WTSAF4YR"), names(step3_sens))
sig <- do.call(paste, c(lapply(step3_sens[key], sig_col), sep = "|"))
n_conflict <- sum(vapply(split(sig, step3_sens$SEQN),
                         function(z) length(unique(z)) > 1L, logical(1)))

if (anyDuplicated(step3_sens$SEQN)) {
  if (n_conflict == 0) {
    n0 <- nrow(step3_sens)
    step3_sens <- step3_sens %>% distinct(SEQN, .keep_all = TRUE)
    cat(sprintf("[左表] %d → %d 行：同 SEQN 关键列完全一致，按 SEQN 安全去重 ✓\n",
                n0, nrow(step3_sens)))
  } else {
    cat(sprintf("[左表] %d 个 SEQN 存在不同内容 → 不全局去重；留到第 3 节确定性去重\n",
                n_conflict))
  }
}

## ④ 清理可能残留的旧影像列，避免 .x/.y
drop_img <- grep("^(img_|CAP_|STEATOSIS_|masld_cap|LUX|LUA)", names(step3_sens), value = TRUE)
if (length(drop_img)) {
  cat("[清理] 删除旧影像列：", paste(drop_img, collapse=", "), "\n")
  step3_sens <- step3_sens %>% select(-all_of(drop_img))
}

## ⑤ 左联 + 防膨胀
N_before <- nrow(step3_sens)
step3_sens <- step3_sens %>% left_join(CAP.map, by = "SEQN")
stopifnot(nrow(step3_sens) == N_before)
cat(sprintf("[合并] 行数 %d → %d（未膨胀）✓ | CAP完整=%d\n",
            N_before, nrow(step3_sens),
            sum(step3_sens$CAP_complete, na.rm=TRUE)))

## ⑥ cycle 兜底（仅用于打印/flow，不用于影像周期筛选）
if (!"cycle" %in% names(step3_sens)) {
  if ("SDDSRVYR" %in% names(step3_sens)) {
    step3_sens$cycle <- ifelse(to_num(step3_sens$SDDSRVYR) == 10,
                               "2017-2018", "other")
  } else {
    step3_sens$cycle <- NA_character_
  }
}
step3_sens$cycle <- as.character(step3_sens$cycle)

cat(sprintf("[CAP并入] step3_sens N=%d | 2017-2018 N=%d | WTSAF2YR>0=%d | CAP完整=%d\n",
            nrow(step3_sens),
            sum(step3_sens$cycle == "2017-2018", na.rm=TRUE),
            sum(step3_sens$cycle == "2017-2018" & step3_sens$img_weight_ok, na.rm=TRUE),
            sum(step3_sens$CAP_complete, na.rm=TRUE)))

## ===========================================================================
## 2. 统一变量名 / 性别 / 缩尾 / 生成 HSI·VAI·USFLI·CAP248 定义
## ===========================================================================

need_pre <- c(
  "eligstat","CRP","LBXTR","LBXGLU","BMXBMI","BMXWAIST","BMXHT",
  "LBXSATSI","LBXSASSI","DIQ010","HDL","metabolic_any",
  "mortstat","permth_exm","survival_time_months",
  "all_cause_mortality","cvd_mortality","RIDAGEYR"
)
miss_pre <- setdiff(need_pre, names(step3_sens))
if (length(miss_pre))
  stop("step3_sens 缺必要列：", paste(miss_pre, collapse=", "))

if (!"RIAGENDR" %in% names(step3_sens) && "img_RIAGENDR" %in% names(step3_sens))
  step3_sens$RIAGENDR <- step3_sens$img_RIAGENDR
if (!"RIAGENDR" %in% names(step3_sens)) stop("step3_sens 缺 RIAGENDR")
step3_sens$RIAGENDR <- norm_sex(step3_sens$RIAGENDR)

if (!"TG"  %in% names(step3_sens)) step3_sens$TG  <- step3_sens$LBXTR
if (!"FBG" %in% names(step3_sens)) step3_sens$FBG <- step3_sens$LBXGLU

winsorize <- function(x, probs = c(0.01, 0.99)) {
  x <- to_num(x)
  q <- quantile(x, probs, na.rm = TRUE, names = FALSE)
  x[x < q[1]] <- q[1]
  x[x > q[2]] <- q[2]
  x
}
if (isTRUE(DO_WINSOR)) {
  for (v in c("CRP","TG","FBG","BMXBMI","BMXWAIST"))
    step3_sens[[v]] <- winsorize(step3_sens[[v]])
}

has_usfli <- "US_FLI" %in% names(step3_sens)
step3_sens$masld_usfli <- if (has_usfli)
  bin1(step3_sens$US_FLI >= 30 & step3_sens$metabolic_any == 1) else NA_integer_

step3_sens <- step3_sens %>%
  mutate(
    alt_ast_ratio = LBXSATSI / LBXSASSI,

    ## 文献标准 HSI
    HSI_correct = 8 * alt_ast_ratio + BMXBMI +
      ifelse(DIQ010 == 1, 2, 0) +
      ifelse(RIAGENDR == "Female", 2, 0),

    ## VAI，性别特异
    VAI_male   = (BMXWAIST / (39.68 + 1.88 * BMXBMI)) * (TG / 1.03) * (1.31 / HDL),
    VAI_female = (BMXWAIST / (36.58 + 1.89 * BMXBMI)) * (TG / 0.81) * (1.52 / HDL),
    VAI_correct = ifelse(RIAGENDR == "Male", VAI_male, VAI_female),

    ## 旧替代定义：同样要求 metabolic_any == 1
    masld_hsi = bin1(HSI_correct > 36 & metabolic_any == 1),
    masld_vai = bin1(VAI_correct >= 2  & metabolic_any == 1),

    ## ★ 单一影像阈值 CAP >= 248 dB/m；仅完整 VCTE 检查者赋值
    steatosis_cap248 = ifelse(CAP_complete,
                              as.integer(img_LUXCAPM >= CAP_CUT),
                              NA_integer_),
    masld_cap248 = ifelse(
      is.na(steatosis_cap248), 0L,
      as.integer(!is.na(metabolic_any) & metabolic_any == 1 &
                   steatosis_cap248 == 1)
    )
  )

## ===========================================================================
## 3. 影像全框：以 DEMO_J 的 SEQN 锁定 2017-2018，保留 CAP 不可靠者
## ===========================================================================

img_seqn <- demo_map$SEQN
by_label <- sum(step3_sens$cycle == "2017-2018" &
                  step3_sens$SEQN %in% img_seqn, na.rm = TRUE)
by_seqn  <- sum(step3_sens$SEQN %in% img_seqn, na.rm = TRUE)
cat(sprintf("[周期锁定] cycle标签∩DEMO_J=%d | SEQN∈DEMO_J=%d | 差异=%d\n",
            by_label, by_seqn, by_seqn - by_label))

cap_full <- step3_sens %>%
  filter(
    SEQN %in% img_seqn,                    # ★ 不依赖 cycle 标签
    img_weight_ok == TRUE,
    eligstat == 1,
    complete.cases(CRP, TG, FBG, BMXBMI, BMXWAIST, BMXHT),
    !is.na(mortstat), !is.na(permth_exm),
    !is.na(all_cause_mortality), !is.na(cvd_mortality),
    is.finite(to_num(survival_time_months)),
    to_num(survival_time_months) >= TIME_MIN,
    to_num(RIDAGEYR) >= 20,
    !is.na(img_SDMVPSU), !is.na(img_SDMVSTRA)
  ) %>%
  mutate(
    img_cycle    = "2017-2018",
    CAP_complete = ifelse(is.na(CAP_complete), FALSE, CAP_complete),
    masld_cap248 = ifelse(is.na(masld_cap248), 0L, masld_cap248)
  )

for (v in c("mortstat","permth_exm","survival_time_months",
            "all_cause_mortality","cvd_mortality","RIDAGEYR"))
  cap_full[[v]] <- to_num(cap_full[[v]])

## 确定性去重（若 1.4 已全局去重，此处为空操作）
cap_full <- cap_full %>%
  arrange(
    SEQN,
    dplyr::desc(as.integer(CAP_complete %in% TRUE)),
    dplyr::desc(as.integer(!is.na(all_cause_mortality))),
    dplyr::desc(as.integer(!is.na(cvd_mortality))),
    dplyr::desc(as.integer(eligstat == 1)),
    dplyr::desc(as.integer(is.finite(to_num(img_LUXCAPM))))
  ) %>%
  distinct(SEQN, .keep_all = TRUE)

stopifnot(!anyDuplicated(cap_full$SEQN))
cat(sprintf("[cap_full] N=%d | CAP完整=%d | CAP248-MASLD=%d | 唯一SEQN ✓\n",
            nrow(cap_full),
            sum(cap_full$CAP_complete, na.rm=TRUE),
            sum(cap_full$masld_cap248 == 1, na.rm=TRUE)))

D_all <- sum(cap_full$all_cause_mortality == 1 &
               cap_full$masld_cap248 == 1 & cap_full$CAP_complete, na.rm = TRUE)
D_cvd <- sum(cap_full$cvd_mortality == 1 &
               cap_full$masld_cap248 == 1 & cap_full$CAP_complete, na.rm = TRUE)

flow <- data.frame(
  Step = c(
    "2017-2018 (unique SEQN in DEMO_J)",
    "eligstat=1 + CTI成分完整 + LMF + WTSAF2YR>0 + age>=20",
    "CAP完整检查 LUAXSTAT=1",
    "CAP>=248 + metabolic_any == 1",
    "CAP>=248 MASLD 亚组全因死亡",
    "CAP>=248 MASLD 亚组CVD死亡"
  ),
  N = c(
    length(unique(step3_sens$SEQN[step3_sens$SEQN %in% img_seqn])),
    nrow(cap_full),
    sum(cap_full$CAP_complete, na.rm = TRUE),
    sum(cap_full$masld_cap248 == 1, na.rm = TRUE),
    D_all, D_cvd
  )
)
## ★ flow 第一行口径固定为唯一 SEQN，防止旧对象续跑时再翻倍
flow$Step[1] <- "2017-2018 (unique SEQN in DEMO_J)"
flow$N[1]    <- length(unique(step3_sens$SEQN[step3_sens$SEQN %in% img_seqn]))
stopifnot(flow$N[1] == sum(step3_sens$cycle == "2017-2018", na.rm = TRUE))
write.csv(flow, file.path(OUT, "sens_CAP248_A0_sample_flow.csv"), row.names = FALSE)
cat("\n[A0] 样本流程：\n"); print(flow, row.names = FALSE)

## ===========================================================================
## 4. 在同一套公式下重算 12 个 CTI 衍生指标
##    ★ log(TG*FBG)/2 与主分析一致；旧注释「earlier specification」为笔误，已更正
## ===========================================================================

compute_cti12 <- function(df) {
  df %>%
    mutate(
      CTI = 0.412 * log(CRP) + log(TG * FBG) / 2,

      CTI_BMI  = CTI * BMXBMI,
      CTI_WC   = CTI * BMXWAIST,
      CTI_WHtR = CTI * (BMXWAIST / BMXHT),

      WWI      = BMXWAIST / sqrt(BMXBMI),
      CTI_WWI  = CTI * WWI,

      ABSI     = (BMXWAIST / 100) / (BMXBMI^(2/3) * (BMXHT / 100)^(1/2)),
      CTI_ABSI = CTI * ABSI,

      RFM      = ifelse(RIAGENDR == "Male",
                        64 - 20 * (BMXHT / BMXWAIST),
                        76 - 20 * (BMXHT / BMXWAIST)),
      CTI_RFM  = CTI * RFM,

      BRI      = 364.2 - 365.5 * sqrt((BMXWAIST / 100)^2 / (BMXHT / 100) + 1),
      CTI_BRI  = CTI * BRI,

      LAP      = ifelse(RIAGENDR == "Male",
                        (BMXWAIST - 102) * (TG / 2.28),
                        (BMXWAIST - 65)  * (TG / 2.28)),
      CTI_LAP  = CTI * LAP,

      VAI_tmp  = ifelse(RIAGENDR == "Male",
                        (BMXWAIST / (39.68 + 1.88 * BMXBMI)) * (TG / 1.03) * (1.31 / HDL),
                        (BMXWAIST / (36.58 + 1.89 * BMXBMI)) * (TG / 0.81) * (1.52 / HDL)),
      CTI_VAI  = CTI * ifelse(is.na(VAI_correct), VAI_tmp, VAI_correct),

      BFP      = ifelse(RIAGENDR == "Male",
                        1.20 * BMXBMI + 0.23 * RIDAGEYR - 16.2,
                        1.20 * BMXBMI + 0.23 * RIDAGEYR - 5.4),
      CTI_BFP  = CTI * BFP,

      CVAI     = ifelse(RIAGENDR == "Male",
                        -267.93 + 4.46 * BMXWAIST + 4.63 * BMXBMI + 0.78 * RIDAGEYR,
                        -187.32 + 1.67 * BMXWAIST + 2.42 * BMXBMI + 1.12 * RIDAGEYR),
      CTI_CVAI = CTI * CVAI
    )
}
cap_full <- compute_cti12(cap_full)

EXP12 <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR",
           "CTI_ABSI","CTI_RFM","CTI_BRI","CTI_LAP",
           "CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")

if (any(!is.finite(cap_full$CTI)))
  stop("CTI 出现非有限值，请检查 CRP / TG / FBG 是否存在 0 或负值")

## ===========================================================================
## 5. CAP248-MASLD 亚组内标准化 / 分位数；全框上建单周期 design
## ===========================================================================

standardize_cap <- function(df) {
  mask <- df$masld_cap248 == 1 & df$CAP_complete
  if (sum(mask, na.rm = TRUE) < 50)
    warning("CAP248 MASLD 亚组样本较小，后续 Cox 可能不稳定")
  for (e in EXP12) {
    x  <- to_num(df[[e]])
    mu <- mean(x[mask], na.rm = TRUE)
    s  <- sd(x[mask], na.rm = TRUE)
    if (!is.finite(s) || s <= 0) stop(e, " 在 CAP248 亚组内 SD 无效")
    df[[paste0(e, "_sd")]] <- (x - mu) / s
    qc <- quantile(x[mask], probs = c(0.25, 0.5, 0.75),
                   na.rm = TRUE, names = FALSE)
    qv <- cut(x, breaks = c(-Inf, qc, Inf),
              labels = c("Q1","Q2","Q3","Q4"), include.lowest = TRUE)
    df[[paste0(e, "_Q")]]     <- qv
    df[[paste0(e, "_Q_num")]] <- as.numeric(qv)
  }
  df
}
cap_full <- standardize_cap(cap_full)

des_cap_all <- svydesign(
  id      = ~img_SDMVPSU,
  strata  = ~img_SDMVSTRA,
  weights = ~img_WTSAF2YR,
  data    = cap_full,
  nest    = TRUE
)
des_complete <- subset(des_cap_all, CAP_complete == TRUE)
des_cap      <- subset(des_cap_all, masld_cap248 == 1)

cat(sprintf("[影像design] 全框 N=%d | CAP完整 N=%d | CAP248-MASLD N=%d | 权重=WTSAF2YR\n",
            nrow(cap_full), nrow(des_complete$variables), nrow(des_cap$variables)))

## ===========================================================================
## 6. A/B 层：定义一致性 / 暴露分布偏移 / VCTE 选择 / CAP 结局
## ===========================================================================

Wmean <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!sum(ok)) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}
Wsd <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (sum(ok) < 2) return(NA_real_)
  m <- Wmean(x[ok], w[ok])
  sqrt(sum(w[ok] * (x[ok] - m)^2) / sum(w[ok]))
}
Wq <- function(x, probs, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!sum(ok)) return(rep(NA_real_, length(probs)))
  x <- x[ok]; w <- w[ok]
  o <- order(x); x <- x[o]; w <- w[o]
  cw <- cumsum(w) / sum(w)
  approx(cw, x, probs, rule = 2, ties = "ordered")$y
}
W2x2 <- function(surr, gold, w) {
  ok <- !is.na(surr) & !is.na(gold) & is.finite(w) & w > 0
  a <- as.integer(surr[ok] == 1); b <- as.integer(gold[ok] == 1); ww <- w[ok]
  n00 <- sum(ww[a==0 & b==0]); n01 <- sum(ww[a==0 & b==1])
  n10 <- sum(ww[a==1 & b==0]); n11 <- sum(ww[a==1 & b==1])
  N  <- n00 + n01 + n10 + n11
  po <- (n00 + n11) / N
  pe <- ((n10+n11)/N)*((n01+n11)/N) + ((n00+n01)/N)*((n00+n10)/N)
  c(Weighted_N = N, N_unweighted = sum(ok),
    Kappa = (po-pe)/(1-pe),
    Sensitivity = n11/(n01+n11), Specificity = n00/(n00+n10),
    PPV = n11/(n10+n11),       NPV = n00/(n00+n01))
}

v <- des_complete$variables
W <- to_num(v$img_WTSAF2YR)

sur_defs <- list()
if ("US_FLI" %in% names(v) && "metabolic_any" %in% names(v))
  sur_defs$US_FLI <- bin1(v$US_FLI >= 30 & v$metabolic_any == 1)
if ("masld_hsi" %in% names(v)) sur_defs$HSI <- bin1(v$masld_hsi == 1)
if ("masld_vai" %in% names(v)) sur_defs$VAI <- bin1(v$masld_vai == 1)
tyg_candidates <- c("masld_tygwc","TyG_WC_case","masld_TyG_WC","TyGWC_case")
tyg_col <- intersect(tyg_candidates, names(v))[1]
if (!is.na(tyg_col)) sur_defs$TyG_WC <- bin1(to_num(v[[tyg_col]]) == 1)

gold <- bin1(v$masld_cap248 == 1)

## A1 定义一致性
A1 <- do.call(rbind, lapply(names(sur_defs), function(nm) {
  z <- W2x2(sur_defs[[nm]], gold, W)
  data.frame(
    Comparator = nm, CAP_cut_dBm = CAP_CUT,
    Weighted_N = round(as.numeric(z["Weighted_N"])),
    N_unweighted = as.numeric(z["N_unweighted"]),
    Kappa = round(as.numeric(z["Kappa"]), 3),
    Sensitivity = round(as.numeric(z["Sensitivity"]), 3),
    Specificity = round(as.numeric(z["Specificity"]), 3),
    PPV = round(as.numeric(z["PPV"]), 3),
    NPV = round(as.numeric(z["NPV"]), 3),
    row.names = NULL
  )
}))
write.csv(A1, file.path(OUT, "sens_CAP248_A1_definition_agreement.csv"), row.names = FALSE)
cat("\n[A1] 定义一致性：\n"); print(A1, row.names = FALSE)

## A2 暴露分布偏移（主力表）
ref_name <- if ("US_FLI" %in% names(sur_defs)) "US_FLI" else
  if (length(sur_defs)) names(sur_defs)[1] else NA_character_
g_ref <- if (!is.na(ref_name)) sur_defs[[ref_name]] == 1 else rep(FALSE, nrow(v))
g_cap <- gold == 1

A2 <- do.call(rbind, lapply(paste0(EXP12, "_sd"), function(e) {
  x <- to_num(v[[e]])
  m_ref <- Wmean(x[g_ref], W[g_ref]); m_cap <- Wmean(x[g_cap], W[g_cap])
  s_ref <- Wsd(x[g_ref],  W[g_ref]);  s_cap <- Wsd(x[g_cap],  W[g_cap])
  q_ref <- Wq(x[g_ref], c(.25,.5,.75), W[g_ref])
  q_cap <- Wq(x[g_cap], c(.25,.5,.75), W[g_cap])
  smd <- (m_cap - m_ref) / sqrt((s_ref^2 + s_cap^2) / 2)
  data.frame(
    Exposure = e, Reference_definition = ref_name,
    Mean_ref = round(m_ref, 4), Mean_CAP248 = round(m_cap, 4),
    SD_ref   = round(s_ref, 4),   SD_CAP248 = round(s_cap, 4),
    Median_ref = round(q_ref[2], 4), Median_CAP248 = round(q_cap[2], 4),
    IQR_ref = paste(round(q_ref[c(1,3)], 3), collapse = "-"),
    IQR_CAP248 = paste(round(q_cap[c(1,3)], 3), collapse = "-"),
    SMD_CAP248_vs_ref = round(smd, 4),
    stringsAsFactors = FALSE
  )
}))
write.csv(A2, file.path(OUT, "sens_CAP248_A2_exposure_distribution.csv"), row.names = FALSE)
cat("\n[A2] CTI / CTI_ABSI 分布偏移：\n")
print(A2[A2$Exposure %in% c("CTI_sd","CTI_ABSI_sd"), ], row.names = FALSE)

## A3 VCTE 可靠 vs 不可靠的加权比较
wa  <- to_num(cap_full$img_WTSAF2YR)
rel <- cap_full$CAP_complete
A3 <- do.call(rbind, lapply(c("RIDAGEYR","BMXBMI","BMXWAIST"), function(e) {
  if (!e %in% names(cap_full)) return(NULL)
  x <- to_num(cap_full[[e]])
  data.frame(
    Variable = e,
    Reliable_VCTE = round(Wmean(x[rel], wa[rel]), 2),
    Unreliable_or_not_done = round(Wmean(x[!rel], wa[!rel]), 2)
  )
}))
A3 <- rbind(A3, data.frame(
  Variable = "N (unweighted)",
  Reliable_VCTE = sum(rel, na.rm = TRUE),
  Unreliable_or_not_done = sum(!rel, na.rm = TRUE)
))
write.csv(A3, file.path(OUT, "sens_CAP248_A3_VCTE_selection.csv"), row.names = FALSE)
cat("\n[A3] VCTE 选择偏倚：\n"); print(A3, row.names = FALSE)

## B CAP 连续值与 CAP>=248 脂肪变作为结局
adj_vars <- intersect(c("RIDAGEYR","RIAGENDR","race_ethnicity_label"), names(v))
adj <- if (length(adj_vars)) paste(adj_vars, collapse = " + ") else "1"
B <- list()
for (e in c("CTI_sd","CTI_ABSI_sd")) {
  if (!e %in% names(v)) next
  f1 <- as.formula(paste("img_LUXCAPM ~", e, "+", adj))
  f2 <- as.formula(paste("I(steatosis_cap248 == 1) ~", e, "+", adj))
  m1 <- tryCatch(svyglm(f1, design = des_complete), error = function(z) NULL)
  m2 <- tryCatch(svyglm(f2, design = des_complete, family = quasibinomial()),
                 error = function(z) NULL)
  if (!is.null(m1)) {
    cf <- summary(m1)$coefficients
    B[[paste0(e,"_CAP")]] <- data.frame(
      Exposure = e, Outcome = "CAP dB/m, continuous",
      Beta_per_1SD = round(cf[e,"Estimate"], 3),
      SE = round(cf[e,"Std. Error"], 3),
      P  = signif(cf[e,"Pr(>|t|)"], 3))
  }
  if (!is.null(m2)) {
    cf <- summary(m2)$coefficients
    B[[paste0(e,"_steatosis")]] <- data.frame(
      Exposure = e, Outcome = "CAP>=248 steatosis",
      Beta_per_1SD = round(cf[e,"Estimate"], 3),
      OR = round(exp(cf[e,"Estimate"]), 3),
      SE = round(cf[e,"Std. Error"], 3),
      P  = signif(cf[e,"Pr(>|t|)"], 3))
  }
}
###############################################################################
# 最终补丁：NHANES CAP>=248 + >=1 CMRF 影像敏感性分析
# 从 B 层 rbind 报错处继续运行；不重读 XPT、不重跑 1.1-1.4
#
# 关键修正：
#   1. 不加入 TyG-WC；TyG-WC 是 CHARLS 代谢替代定义，不属于 NHANES 影像分析
#   2. NHANES imaging-defined MASLD = CAP>=248 + 至少 1 条 CMRF
#   3. 默认 CMRF 变量为 metabolic_any；若你数据中变量名不同，只改 CMRF_VAR
#   4. A1 只比较 NHANES 代谢替代定义：US_FLI / HSI / VAI
#   5. 修 A1 中 Weighted_N = 125,597,009 的展示问题
#   6. 修 B 层 rbind 列数不一致报错
#   7. 当前 D_all=10、D_cvd=5，明确不拟合死亡 Cox
###############################################################################

library(dplyr)
library(survey)
library(survival)

if (!exists("OUT"))       OUT <- file.path(getwd(), "Imaging_CAP248")
if (!exists("CAP_CUT"))   CAP_CUT <- 248
if (!exists("EXP12"))
  EXP12 <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR",
             "CTI_ABSI","CTI_RFM","CTI_BRI","CTI_LAP",
             "CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")

## ★ 如果你的「至少 1 条 CMRF」变量不是 metabolic_any，只改这一行
CMRF_VAR <- "metabolic_any"

to_num <- function(x) {
  if (inherits(x, "haven_labelled")) return(as.numeric(x))
  if (is.factor(x)) return(suppressWarnings(as.numeric(as.character(x))))
  suppressWarnings(as.numeric(x))
}
bin1 <- function(x) ifelse(is.na(x), 0L, as.integer(x))

## ---------------------------------------------------------------------------
## 0. 若上一版补丁已经生成了 TyG/TyG-WC 列，在 cap_full 内清掉，避免误用
##    不动 step3_sens，不动主 cohort
## ---------------------------------------------------------------------------

drop_tyg <- grep("^(TyG|TyG_WC|masld_tygwc)", names(cap_full), value = TRUE)
if (length(drop_tyg)) {
  cat("[清理] cap_full 中移除上一版误加的 TyG-WC 相关列：",
      paste(drop_tyg, collapse = ", "), "\n")
  cap_full <- cap_full %>% select(-all_of(drop_tyg))
}

if (!CMRF_VAR %in% names(cap_full))
  stop("cap_full 缺少 CMRF 变量 ", CMRF_VAR,
       "；请把 CMRF_VAR 改成你们数据中代表『至少 1 条 CMRF』的真实变量名")

cmrf_val <- to_num(cap_full[[CMRF_VAR]])
cat(sprintf("[CMRF] 变量=%s | 0=%d | 1=%d | NA=%d\n",
            CMRF_VAR,
            sum(cmrf_val == 0, na.rm = TRUE),
            sum(cmrf_val == 1, na.rm = TRUE),
            sum(is.na(cmrf_val))))

## ---------------------------------------------------------------------------
## 1. 明确重建 NHANES imaging-defined MASLD：
##    CAP_complete + CAP>=248 + >=1 CMRF
## ---------------------------------------------------------------------------

cap_full <- cap_full %>%
  mutate(
    cmrf_flag = as.integer(!is.na(to_num(.data[[CMRF_VAR]])) &
                             to_num(.data[[CMRF_VAR]]) == 1),

    steatosis_cap248 = ifelse(
      CAP_complete,
      as.integer(img_LUXCAPM >= CAP_CUT),
      NA_integer_
    ),

    ## ★ 本影像敏感性分析唯一的 MASLD 定义
    masld_cap248 = as.integer(
      CAP_complete %in% TRUE &
        !is.na(steatosis_cap248) &
        steatosis_cap248 == 1 &
        cmrf_flag == 1
    )
  )

cat(sprintf("[影像定义] CAP>=%d + >=1 CMRF：N=%d | CAP完整=%d | CAP脂肪变=%d | imaging-MASLD=%d\n",
            CAP_CUT,
            nrow(cap_full),
            sum(cap_full$CAP_complete, na.rm = TRUE),
            sum(cap_full$steatosis_cap248 == 1, na.rm = TRUE),
            sum(cap_full$masld_cap248 == 1, na.rm = TRUE)))

## 重建 survey design：仍用 2017-2018 单周期 WTSAF2YR，不用 w_adj
des_cap_all <- svydesign(
  id      = ~img_SDMVPSU,
  strata  = ~img_SDMVSTRA,
  weights = ~img_WTSAF2YR,
  data    = cap_full,
  nest    = TRUE
)
des_complete <- subset(des_cap_all, CAP_complete == TRUE)
des_cap      <- subset(des_cap_all, masld_cap248 == 1)

v <- des_complete$variables
W <- to_num(v$img_WTSAF2YR)

cat(sprintf("[补丁-design] 全框 N=%d | CAP完整 N=%d | imaging-MASLD N=%d | 权重=WTSAF2YR\n",
            nrow(cap_full),
            nrow(des_complete$variables),
            nrow(des_cap$variables)))

## ---------------------------------------------------------------------------
## 2. 加权工具函数
## ---------------------------------------------------------------------------

Wmean <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!sum(ok)) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}
Wsd <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (sum(ok) < 2) return(NA_real_)
  m <- Wmean(x[ok], w[ok])
  sqrt(sum(w[ok] * (x[ok] - m)^2) / sum(w[ok]))
}
Wq <- function(x, probs, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!sum(ok)) return(rep(NA_real_, length(probs)))
  x <- x[ok]; w <- w[ok]
  o <- order(x); x <- x[o]; w <- w[o]
  cw <- cumsum(w) / sum(w)
  approx(cw, x, probs, rule = 2, ties = "ordered")$y
}
Wsmd <- function(x, g, w) {
  m1 <- Wmean(x[g],  w[g])
  m0 <- Wmean(x[!g], w[!g])
  s1 <- Wsd(x[g],  w[g])
  s0 <- Wsd(x[!g], w[!g])
  den <- sqrt((s1^2 + s0^2) / 2)
  if (!is.finite(den) || den <= 0) return(NA_real_)
  (m1 - m0) / den
}

## ★ 修掉 Weighted_N = 125,597,009 的展示问题：
##   原始权重和只作为 population total 报告；κ/Se/Sp/PPV/NPV 用缩放权重计算
W2x2 <- function(surr, gold, w) {
  ok <- !is.na(surr) & !is.na(gold) & is.finite(w) & w > 0
  a  <- as.integer(surr[ok] == 1)
  b  <- as.integer(gold[ok] == 1)
  w0 <- w[ok]
  ww <- w0 / mean(w0)        # 缩放后 sum(ww) = N_unweighted；比例/κ 不变

  n00 <- sum(ww[a == 0 & b == 0])
  n01 <- sum(ww[a == 0 & b == 1])
  n10 <- sum(ww[a == 1 & b == 0])
  n11 <- sum(ww[a == 1 & b == 1])
  N   <- n00 + n01 + n10 + n11

  po <- (n00 + n11) / N
  pe <- ((n10 + n11)/N) * ((n01 + n11)/N) +
    ((n00 + n01)/N) * ((n00 + n10)/N)
  kappa <- if (is.finite(pe) && abs(1 - pe) > 1e-12) (po - pe)/(1 - pe) else NA_real_

  c(
    N_unweighted = length(a),
    Weighted_population_total = sum(w0),
    Kappa = kappa,
    Sensitivity = n11/(n01 + n11),
    Specificity = n00/(n00 + n10),
    PPV = n11/(n10 + n11),
    NPV = n00/(n00 + n01)
  )
}

## ---------------------------------------------------------------------------
## 3. 重写 A0 样本流程
## ---------------------------------------------------------------------------

if (!exists("img_seqn")) {
  if (exists("demo_map")) img_seqn <- demo_map$SEQN
  else stop("缺 img_seqn / demo_map，无法重建 flow")
}

n_2018 <- length(unique(step3_sens$SEQN[step3_sens$SEQN %in% img_seqn]))
n_wpos <- sum(step3_sens$SEQN %in% img_seqn &
                step3_sens$img_weight_ok %in% TRUE, na.rm = TRUE)

D_all <- sum(cap_full$all_cause_mortality == 1 &
               cap_full$masld_cap248 == 1 & cap_full$CAP_complete, na.rm = TRUE)
D_cvd <- sum(cap_full$cvd_mortality == 1 &
               cap_full$masld_cap248 == 1 & cap_full$CAP_complete, na.rm = TRUE)

flow <- data.frame(
  Step = c(
    "2017-2018 unique SEQN in DEMO_J / step3_sens",
    "Positive WTSAF2YR (2017-2018 fasting subsample)",
    "eligstat=1 + complete CTI components + LMF + age>=20",
    "Complete VCTE (LUAXSTAT=1)",
    "CAP>=248 dB/m",
    "CAP>=248 dB/m + >=1 CMRF (imaging-defined MASLD)",
    "Imaging-defined MASLD: all-cause deaths",
    "Imaging-defined MASLD: CVD deaths"
  ),
  N = c(
    n_2018,
    n_wpos,
    nrow(cap_full),
    sum(cap_full$CAP_complete, na.rm = TRUE),
    sum(cap_full$steatosis_cap248 == 1, na.rm = TRUE),
    sum(cap_full$masld_cap248 == 1, na.rm = TRUE),
    D_all, D_cvd
  ),
  stringsAsFactors = FALSE
)
write.csv(flow, file.path(OUT, "sens_CAP248_A0_sample_flow.csv"), row.names = FALSE)
cat("\n[A0] 样本流程（最终版）：\n")
print(flow, row.names = FALSE)

## ---------------------------------------------------------------------------
## 4. 重写 A1：只比较 NHANES 内替代定义，不含 TyG-WC
## ---------------------------------------------------------------------------

cmrf_ok <- !is.na(to_num(v[[CMRF_VAR]])) & to_num(v[[CMRF_VAR]]) == 1

sur_defs <- list()

## US-FLI：NHANES 主替代定义
if ("masld_usfli" %in% names(v)) {
  sur_defs$US_FLI <- bin1(to_num(v$masld_usfli) == 1)
} else if ("US_FLI" %in% names(v)) {
  sur_defs$US_FLI <- bin1(to_num(v$US_FLI) >= 30 & cmrf_ok)
}

## HSI / VAI：NHANES 敏感性替代定义
if ("masld_hsi" %in% names(v)) {
  sur_defs$HSI <- bin1(to_num(v$masld_hsi) == 1)
} else if ("HSI_correct" %in% names(v)) {
  sur_defs$HSI <- bin1(to_num(v$HSI_correct) > 36 & cmrf_ok)
}

if ("masld_vai" %in% names(v)) {
  sur_defs$VAI <- bin1(to_num(v$masld_vai) == 1)
} else if ("VAI_correct" %in% names(v)) {
  sur_defs$VAI <- bin1(to_num(v$VAI_correct) >= 2 & cmrf_ok)
}

stopifnot(length(sur_defs) >= 1)

## gold = CAP>=248 + >=1 CMRF；不是 CAP 单独脂肪变
gold <- bin1(v$masld_cap248 == 1)

A1 <- do.call(rbind, lapply(names(sur_defs), function(nm) {
  z <- W2x2(sur_defs[[nm]], gold, W)
  data.frame(
    Comparator = nm,
    CAP_cut_dBm = CAP_CUT,
    Definition_of_reference =
      paste0("imaging-defined MASLD: CAP>=", CAP_CUT, " dB/m + >=1 CMRF"),
    N_unweighted = as.integer(z["N_unweighted"]),
    Weighted_population_total_millions =
      round(as.numeric(z["Weighted_population_total"]) / 1e6, 2),
    Kappa       = round(as.numeric(z["Kappa"]), 3),
    Sensitivity = round(as.numeric(z["Sensitivity"]), 3),
    Specificity = round(as.numeric(z["Specificity"]), 3),
    PPV         = round(as.numeric(z["PPV"]), 3),
    NPV         = round(as.numeric(z["NPV"]), 3),
    row.names = NULL
  )
}))
write.csv(A1, file.path(OUT, "sens_CAP248_A1_definition_agreement.csv"), row.names = FALSE)
cat("\n[A1] 定义一致性（最终版：无 TyG-WC；gold = CAP>=248 + >=1 CMRF）：\n")
print(A1, row.names = FALSE)

## ---------------------------------------------------------------------------
## 5. 重写 A2：US-FLI 筛入者 vs imaging-defined MASLD 筛入者
## ---------------------------------------------------------------------------

ref_name <- if ("US_FLI" %in% names(sur_defs)) "US_FLI" else names(sur_defs)[1]
g_ref <- sur_defs[[ref_name]] == 1
g_cap <- gold == 1

A2 <- do.call(rbind, lapply(paste0(EXP12, "_sd"), function(e) {
  x <- to_num(v[[e]])
  m_ref <- Wmean(x[g_ref], W[g_ref]); m_cap <- Wmean(x[g_cap], W[g_cap])
  s_ref <- Wsd(x[g_ref],  W[g_ref]);  s_cap <- Wsd(x[g_cap],  W[g_cap])
  q_ref <- Wq(x[g_ref], c(.25, .5, .75), W[g_ref])
  q_cap <- Wq(x[g_cap], c(.25, .5, .75), W[g_cap])
  smd <- (m_cap - m_ref) / sqrt((s_ref^2 + s_cap^2) / 2)
  data.frame(
    Exposure = e,
    Reference_definition = ref_name,
    Comparison_definition = paste0("CAP>=", CAP_CUT, " + >=1 CMRF"),
    Mean_ref = round(m_ref, 4), Mean_CAP248_CMRF = round(m_cap, 4),
    SD_ref   = round(s_ref, 4),   SD_CAP248_CMRF = round(s_cap, 4),
    Median_ref = round(q_ref[2], 4), Median_CAP248_CMRF = round(q_cap[2], 4),
    IQR_ref = paste(round(q_ref[c(1,3)], 3), collapse = "-"),
    IQR_CAP248_CMRF = paste(round(q_cap[c(1,3)], 3), collapse = "-"),
    SMD_CAP248_CMRF_vs_ref = round(smd, 4),
    stringsAsFactors = FALSE
  )
}))
write.csv(A2, file.path(OUT, "sens_CAP248_A2_exposure_distribution.csv"), row.names = FALSE)

ord <- order(-abs(A2$SMD_CAP248_CMRF_vs_ref), na.last = TRUE)
cat(sprintf("\n[A2] |SMD|>0.1 的指标数 = %d | 最大 |SMD| = %.4f (%s)\n",
            sum(abs(A2$SMD_CAP248_CMRF_vs_ref) > 0.1, na.rm = TRUE),
            max(abs(A2$SMD_CAP248_CMRF_vs_ref), na.rm = TRUE),
            A2$Exposure[ord[1]]))
cat("[A2] |SMD| 最大的 5 个指标：\n")
print(head(A2[ord, ], 5), row.names = FALSE)
cat("\n[A2] CTI / CTI_ABSI：\n")
print(A2[A2$Exposure %in% c("CTI_sd","CTI_ABSI_sd"), ], row.names = FALSE)

## ---------------------------------------------------------------------------
## 6. 重写 A3：VCTE 可靠 vs 不可靠的加权比较
## ---------------------------------------------------------------------------

wa  <- to_num(cap_full$img_WTSAF2YR)
rel <- cap_full$CAP_complete

A3 <- do.call(rbind, lapply(c("RIDAGEYR","BMXBMI","BMXWAIST"), function(e) {
  if (!e %in% names(cap_full)) return(NULL)
  x <- to_num(cap_full[[e]])
  data.frame(
    Variable = e,
    Reliable_VCTE = round(Wmean(x[rel], wa[rel]), 2),
    Unreliable_or_not_done = round(Wmean(x[!rel], wa[!rel]), 2),
    SMD_reliable_minus_unreliable = round(Wsmd(x, rel, wa), 3),
    stringsAsFactors = FALSE
  )
}))

if ("RIAGENDR" %in% names(cap_full)) {
  f <- as.integer(cap_full$RIAGENDR == "Female")
  A3 <- rbind(A3, data.frame(
    Variable = "Female, weighted %",
    Reliable_VCTE = round(100 * Wmean(f[rel], wa[rel]), 1),
    Unreliable_or_not_done = round(100 * Wmean(f[!rel], wa[!rel]), 1),
    SMD_reliable_minus_unreliable = round(Wsmd(f, rel, wa), 3),
    stringsAsFactors = FALSE
  ))
}

A3 <- rbind(A3, data.frame(
  Variable = "N (unweighted)",
  Reliable_VCTE = sum(rel, na.rm = TRUE),
  Unreliable_or_not_done = sum(!rel, na.rm = TRUE),
  SMD_reliable_minus_unreliable = NA_real_,
  stringsAsFactors = FALSE
))
write.csv(A3, file.path(OUT, "sens_CAP248_A3_VCTE_selection.csv"),
          row.names = FALSE, na = "")
cat("\n[A3] VCTE 选择偏倚（最终版）：\n")
print(A3, row.names = FALSE)

## ---------------------------------------------------------------------------
## 7. 修 B 层 rbind 报错：连续 CAP + imaging-defined MASLD 二值结局
## ---------------------------------------------------------------------------

adj_vars <- intersect(c("RIDAGEYR","RIAGENDR","race_ethnicity_label"), names(v))
adj <- if (length(adj_vars)) paste(adj_vars, collapse = " + ") else "1"

B <- list()
for (e in c("CTI_sd","CTI_ABSI_sd")) {
  if (!e %in% names(v)) next

  f1 <- as.formula(paste("img_LUXCAPM ~", e, "+", adj))
  ## ★ 二值结局改为 imaging-defined MASLD：CAP>=248 + >=1 CMRF
  f2 <- as.formula(paste("I(masld_cap248 == 1) ~", e, "+", adj))

  m1 <- tryCatch(svyglm(f1, design = des_complete), error = function(z) NULL)
  m2 <- tryCatch(svyglm(f2, design = des_complete, family = quasibinomial()),
                 error = function(z) NULL)

  if (!is.null(m1)) {
    cf <- summary(m1)$coefficients
    B[[paste0(e, "_CAP_continuous")]] <- data.frame(
      Exposure = e,
      Outcome = "CAP, dB/m (continuous)",
      N_unweighted = nrow(v),
      Beta_per_1SD = round(cf[e, "Estimate"], 3),
      OR = NA_real_,
      SE = round(cf[e, "Std. Error"], 3),
      P  = signif(cf[e, "Pr(>|t|)"], 3),
      stringsAsFactors = FALSE
    )
  }

  if (!is.null(m2)) {
    cf <- summary(m2)$coefficients
    B[[paste0(e, "_imaging_MASLD")]] <- data.frame(
      Exposure = e,
      Outcome = paste0("Imaging-defined MASLD (CAP>=", CAP_CUT,
                       " dB/m + >=1 CMRF)"),
      N_unweighted = nrow(v),
      Beta_per_1SD = round(cf[e, "Estimate"], 3),
      OR = round(exp(cf[e, "Estimate"]), 3),
      SE = round(cf[e, "Std. Error"], 3),
      P  = signif(cf[e, "Pr(>|t|)"], 3),
      stringsAsFactors = FALSE
    )
  }
}

if (length(B)) {
  B_out <- dplyr::bind_rows(B)     # ★ 自动填 NA，不再列数不一致
  write.csv(B_out, file.path(OUT, "sens_CAP248_B_CAP_outcomes.csv"),
            row.names = FALSE, na = "")
  cat("\n[B] CAP / imaging-defined MASLD 结局关联（已修复 rbind）：\n")
  print(B_out, row.names = FALSE)
} else {
  cat("\n[B] 警告：未生成任何 svyglm 结果，请检查 f1/f2 公式与变量类型\n")
}

## ---------------------------------------------------------------------------
## 8. Cox 闸门：当前 D_all=10 / D_cvd=5，必然走「不拟合」分支
## ---------------------------------------------------------------------------

MIN_D_ALL <- 60
MIN_D_CVD <- 30
run_outcomes <- character()
if (D_all >= MIN_D_ALL) run_outcomes <- c(run_outcomes, "all_cause_mortality")
if (D_cvd >= MIN_D_CVD) run_outcomes <- c(run_outcomes, "cvd_mortality")

gate <- data.frame(
  CAP_cut_dBm = CAP_CUT,
  CMRF_definition = paste0(CMRF_VAR, " == 1 (>=1 CMRF)"),
  AllCauseDeaths = D_all,
  CVDDeaths = D_cvd,
  MIN_D_ALL = MIN_D_ALL,
  MIN_D_CVD = MIN_D_CVD,
  Outcomes_to_run = paste(run_outcomes, collapse = " | "),
  Note = "Public-use LMF follow-up through 2019-12-31; 2017-2018 baseline ~2 y",
  stringsAsFactors = FALSE
)
write.csv(gate, file.path(OUT, "sens_CAP248_Cox_gate.csv"), row.names = FALSE)
cat("\n[Cox闸门]\n")
print(gate, row.names = FALSE)

if (length(run_outcomes) == 0) {
  write.csv(
    data.frame(
      Reason = "CAP>=248 + >=1 CMRF imaging-defined MASLD subgroup has too few deaths for stable survey-weighted Cox models",
      AllCauseDeaths = D_all,
      CVDDeaths = D_cvd,
      Decision = "No mortality Cox model fitted",
      stringsAsFactors = FALSE
    ),
    file.path(OUT, "sens_CAP248_Cox_not_performed.csv"),
    row.names = FALSE
  )
  cat("[Cox闸门] 事件数不足 → 不拟合 Cox；仅保留 A/B 层结果 ✓\n")
} else {
  cat("[Cox闸门] 事件数达标；如需要，请运行原完整脚本第 7 节 else 分支输出 Cox 表格。\n")
}

cat("\n[最终补丁完成] 输出目录：", normalizePath(OUT), "\n")
cat("文件：", paste(sort(list.files(OUT)), collapse = " | "), "\n")

## ===========================================================================
## 7. 事件数闸门：足够才复刻 HSI/VAI 同结构的 Cox 表格
## ===========================================================================

MIN_D_ALL <- 60
MIN_D_CVD <- 30
run_outcomes <- character()
if (D_all >= MIN_D_ALL) run_outcomes <- c(run_outcomes, "all_cause_mortality")
if (D_cvd >= MIN_D_CVD) run_outcomes <- c(run_outcomes, "cvd_mortality")

gate <- data.frame(
  CAP_cut_dBm = CAP_CUT,
  AllCauseDeaths = D_all, CVDDeaths = D_cvd,
  MIN_D_ALL = MIN_D_ALL, MIN_D_CVD = MIN_D_CVD,
  Outcomes_to_run = paste(run_outcomes, collapse = " | "),
  Note = "Public-use LMF follow-up through 2019-12-31; 2017-2018 baseline ~2 y"
)
write.csv(gate, file.path(OUT, "sens_CAP248_Cox_gate.csv"), row.names = FALSE)
cat("\n[Cox闸门]\n"); print(gate, row.names = FALSE)

## 稳健提取：只用 svycoxph 的 design-based robust SE，禁止回退 model-based
extract_robust <- function(fit, term = NULL, row = 1) {
  bad <- c(HR = NA_real_, CI_low = NA_real_, CI_high = NA_real_, P = NA_real_)
  if (is.null(fit)) return(bad)
  cf <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
  if (is.null(cf) || nrow(cf) == 0) return(bad)
  rc <- grep("robust", colnames(cf), ignore.case = TRUE, value = TRUE)
  if (!length(rc)) {
    warning("未命中 robust SE 列，返回 NA；不回退 model-based")
    return(bad)
  }
  idx <- if (!is.null(term) && term %in% rownames(cf)) term else row
  b  <- suppressWarnings(as.numeric(cf[idx, "coef"]))
  se <- suppressWarnings(as.numeric(cf[idx, rc[1]]))
  p  <- suppressWarnings(as.numeric(cf[idx, "Pr(>|z|)"]))
  if (!all(is.finite(c(b, se))) || se <= 0) return(bad)
  c(HR = exp(b), CI_low = exp(b - 1.96*se), CI_high = exp(b + 1.96*se), P = p)
}
fmt_hr <- function(r) {
  hr <- r["HR"]; lo <- r["CI_low"]; hi <- r["CI_high"]; p <- r["P"]
  if (!is.finite(hr) || !is.finite(lo) || !is.finite(hi)) return("-")
  ps <- if (!is.finite(p)) "" else if (p < 0.001) "<0.001" else sprintf("%.3f", p)
  sprintf("%.3f (%.3f-%.3f), %s", hr, lo, hi, ps)
}
fmt_p <- function(p) {
  if (!is.finite(p)) return("-")
  if (p < 0.001) "<0.001" else sprintf("%.3f", p)
}

if (length(run_outcomes) == 0) {

  cat("[Cox闸门] 事件数不足 → 不拟合 Cox；仅保留 A/B 层结果\n")
  write.csv(
    data.frame(
      Reason = "CAP>=248 MASLD subgroup has too few deaths for stable survey-weighted Cox models",
      AllCauseDeaths = D_all, CVDDeaths = D_cvd,
      Decision = "No mortality Cox model fitted"
    ),
    file.path(OUT, "sens_CAP248_Cox_not_performed.csv"), row.names = FALSE
  )

} else {

  vcap <- des_cap$variables
  cov2_terms <- intersect(c("RIDAGEYR","RIAGENDR"), names(vcap))
  cov3_extra <- intersect(
    c("race_ethnicity_label","education_level","pir_level","marital_status",
      "smoking_status","drinking_status","cvd_hist_label","diabetes_hist_label",
      "hypertension_hist_label","dyslipidemia_hist_label"), names(vcap))
  covar_model2 <- paste(cov2_terms, collapse = " + ")
  covar_model3 <- paste(c(cov2_terms, cov3_extra), collapse = " + ")
  cat("[Cox] Model 3 协变量：", covar_model3, "\n")

  fit_cox <- function(f)
    tryCatch(suppressWarnings(svycoxph(f, design = des_cap)),
             error = function(e) NULL)

  long_list <- list()
  for (exp in EXP12) {
    exp_sd  <- paste0(exp, "_sd")
    q_var   <- paste0(exp, "_Q")
    num_var <- paste0(exp, "_Q_num")

    for (outcome in run_outcomes) {
      outcome_name <- ifelse(outcome == "all_cause_mortality", "AllCause", "CVD")
      results_df <- data.frame(
        Variable = character(), Model1 = character(),
        Model2 = character(), Model3 = character(),
        stringsAsFactors = FALSE)

      ## 连续 per 1-SD
      forms_cont <- list(
        Model1 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd)),
        Model2 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd, " + ", covar_model2)),
        Model3 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", exp_sd, " + ", covar_model3))
      )
      mods_cont <- lapply(forms_cont, fit_cox)
      cont_row <- data.frame(Variable = paste0(exp, " (per 1-SD)"),
                             stringsAsFactors = FALSE)
      for (mn in names(mods_cont)) {
        r <- extract_robust(mods_cont[[mn]], term = exp_sd)
        cont_row[[mn]] <- fmt_hr(r)
        long_list[[length(long_list) + 1]] <- data.frame(
          Sensitivity = SENS, Exposure = exp, Outcome = outcome_name,
          Model = mn, Analysis = "per 1-SD",
          HR = r["HR"], CI_low = r["CI_low"], CI_high = r["CI_high"], P = r["P"],
          row.names = NULL)
      }
      results_df <- rbind(results_df, cont_row)

      ## 四分位数
      forms_q <- list(
        Model1 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ factor(", q_var, ")")),
        Model2 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ factor(", q_var, ") + ", covar_model2)),
        Model3 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ factor(", q_var, ") + ", covar_model3))
      )
      mods_q <- lapply(forms_q, fit_cox)
      results_df <- rbind(results_df, data.frame(
        Variable = "Q1",
        Model1 = "1.00 (Reference)", Model2 = "1.00 (Reference)",
        Model3 = "1.00 (Reference)", stringsAsFactors = FALSE))

      for (q in c("Q2","Q3","Q4")) {
        q_row <- data.frame(Variable = q, stringsAsFactors = FALSE)
        for (mn in names(mods_q)) {
          m <- mods_q[[mn]]
          if (is.null(m)) { q_row[[mn]] <- "-"; next }
          cf <- tryCatch(summary(m)$coefficients, error = function(e) NULL)
          if (is.null(cf) || nrow(cf) == 0) { q_row[[mn]] <- "-"; next }
          ridx <- grep(q, rownames(cf), fixed = TRUE)
          if (!length(ridx)) { q_row[[mn]] <- "-"; next }
          q_row[[mn]] <- fmt_hr(extract_robust(m, row = ridx[1]))
        }
        results_df <- rbind(results_df, q_row)
      }

      ## P for trend
      forms_trend <- list(
        Model1 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", num_var)),
        Model2 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", num_var, " + ", covar_model2)),
        Model3 = as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", num_var, " + ", covar_model3))
      )
      mods_trend <- lapply(forms_trend, fit_cox)
      trend_row <- data.frame(Variable = "P for trend", stringsAsFactors = FALSE)
      for (mn in names(mods_trend)) {
        r <- extract_robust(mods_trend[[mn]], term = num_var)
        trend_row[[mn]] <- fmt_p(r["P"])
      }
      results_df <- rbind(results_df, trend_row)

      write_xlsx(
        results_df,
        file.path(OUT, paste0("Sensitivity_", SENS, "_", exp, "_", outcome_name, ".xlsx"))
      )
    }
  }
  if (length(long_list))
    write.csv(do.call(rbind, long_list),
              file.path(OUT, "sens_CAP248_Cox_continuous_long.csv"),
              row.names = FALSE)
  cat("[Cox] 已按 HSI/VAI 同结构输出；实际结局：",
      paste(run_outcomes, collapse = " | "), "\n")
}

cat("\n[完成] 输出目录：", normalizePath(OUT), "\n")
cat("文件：", paste(sort(list.files(OUT)), collapse = " | "), "\n")
## ===== 第 8 节续跑补丁（不重跑 1-7）=====
library(dplyr)

if (!exists("OUT"))      OUT <- file.path(getwd(), "Imaging_CAP248")
if (!exists("CAP_CUT"))  CAP_CUT <- 248
if (!exists("CMRF_VAR")) CMRF_VAR <- "metabolic_any"     # ★ 根因修复

## 从 cap_full 直接重算，不依赖前面是否跑过第 3 节
D_all <- sum(cap_full$all_cause_mortality == 1 &
               cap_full$masld_cap248 == 1 & cap_full$CAP_complete, na.rm = TRUE)
D_cvd <- sum(cap_full$cvd_mortality == 1 &
               cap_full$masld_cap248 == 1 & cap_full$CAP_complete, na.rm = TRUE)

MIN_D_ALL <- 60
MIN_D_CVD <- 30
run_outcomes <- character()
if (D_all >= MIN_D_ALL) run_outcomes <- c(run_outcomes, "all_cause_mortality")
if (D_cvd >= MIN_D_CVD) run_outcomes <- c(run_outcomes, "cvd_mortality")

gate <- data.frame(
  CAP_cut_dBm      = CAP_CUT,
  CMRF_definition  = paste0(CMRF_VAR, " == 1 (>=1 CMRF)"),
  AllCauseDeaths   = D_all,
  CVDDeaths        = D_cvd,
  MIN_D_ALL        = MIN_D_ALL,
  MIN_D_CVD        = MIN_D_CVD,
  Outcomes_to_run  = if (length(run_outcomes)) paste(run_outcomes, collapse=" | ") else "(none)",
  Note = "Public-use LMF follow-up through 2019-12-31; 2017-2018 baseline ~2 y",
  stringsAsFactors = FALSE
)
write.csv(gate, file.path(OUT, "sens_CAP248_Cox_gate.csv"), row.names = FALSE)
cat("\n[Cox闸门]\n"); print(gate, row.names = FALSE)

if (length(run_outcomes) == 0) {
  write.csv(
    data.frame(
      Reason = paste0("CAP>=", CAP_CUT, " + >=1 CMRF imaging-defined MASLD ",
                      "subgroup has too few deaths for stable survey-weighted Cox models"),
      AllCauseDeaths = D_all,
      CVDDeaths      = D_cvd,
      Decision       = "No mortality Cox model fitted",
      stringsAsFactors = FALSE
    ),
    file.path(OUT, "sens_CAP248_Cox_not_performed.csv"), row.names = FALSE
  )
  cat("[Cox闸门] 事件数不足 → 不拟合 Cox；仅保留 A/B 层结果 ✓\n")
} else {
  cat("[Cox闸门] 事件数达标；如需 Cox 表格请运行原完整脚本第 7 节 else 分支。\n")
}

## ===== 产物自检：确认 A0/A1/A2/A3 不是更早那版残留 =====
f <- function(nm) file.path(OUT, nm)
a0 <- read.csv(f("sens_CAP248_A0_sample_flow.csv"), check.names=FALSE, stringsAsFactors=FALSE)
a1 <- read.csv(f("sens_CAP248_A1_definition_agreement.csv"), check.names=FALSE, stringsAsFactors=FALSE)
a2 <- read.csv(f("sens_CAP248_A2_exposure_distribution.csv"), check.names=FALSE, stringsAsFactors=FALSE)
b  <- read.csv(f("sens_CAP248_B_CAP_outcomes.csv"), check.names=FALSE, stringsAsFactors=FALSE)

cat("\n[产物自检]\n")
cat("  A0 含 WTSAF2YR 步骤 :", any(grepl("WTSAF2YR", a0$Step)), "\n")
cat("  A1 Comparator       :", paste(a1$Comparator, collapse=" | "),
    "| 应仅 US_FLI / HSI / VAI\n")
cat("  A1 gold 列含 CMRF   :", any(grepl("CMRF", a1$Definition_of_reference)), "\n")
cat("  A2 行数             :", nrow(a2), "(应 12)\n")
cat("  B  行数 / Outcome   :", nrow(b), "|",
    paste(unique(b$Outcome), collapse=" ; "), "\n")

ok <- any(grepl("WTSAF2YR", a0$Step)) &&
  all(a1$Comparator %in% c("US_FLI","HSI","VAI")) &&
  any(grepl("CMRF", a1$Definition_of_reference)) &&
  nrow(a2) == 12L && nrow(b) == 4L

if (!ok) {
  cat("\n⚠️ 有文件仍是更早版本 → 请把早期版本『最终补丁』从 ## 0. 到 ## 7. 整段再跑一次（幂等，会覆盖），然后再跑本段。\n")
} else {
  cat("\n✅ 全部产物为最终版，可直接整理进补充材料。\n")
}
cat("\n[完成] 输出目录：", normalizePath(OUT), "\n")
cat("文件：", paste(sort(list.files(OUT)), collapse=" | "), "\n")

###############################################################################
# CAP248 影像敏感性分析：产物final整理（幂等，可反复跑）
# 依赖当前环境已有：cap_full / step3_sens / demo_map 或 img_seqn / OUT
###############################################################################
library(dplyr); library(survey)

OUT      <- if (exists("OUT")) OUT else file.path(getwd(), "Imaging_CAP248")
CAP_CUT  <- if (exists("CAP_CUT")) CAP_CUT else 248
CMRF_VAR <- if (exists("CMRF_VAR")) CMRF_VAR else "metabolic_any"
if (!exists("EXP12")) EXP12 <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI",
                                 "CTI_RFM","CTI_BRI","CTI_LAP","CTI_VAI",
                                 "CTI_BFP","CTI_CVAI","CTI_WWI")
dir.create(OUT, showWarnings=FALSE, recursive=TRUE)
f <- function(nm) file.path(OUT, nm)

to_num <- function(x) {
  if (inherits(x,"haven_labelled")) return(as.numeric(x))
  if (is.factor(x)) return(suppressWarnings(as.numeric(as.character(x))))
  suppressWarnings(as.numeric(x))
}
bin1 <- function(x) ifelse(is.na(x), 0L, as.integer(x))
stopifnot(exists("cap_full"), exists("step3_sens"))
img_seqn <- if (exists("img_seqn")) img_seqn else demo_map$SEQN

## ---- 0. 显式重建 imaging-defined MASLD（数值与现版等价，仅锁口径）--------
cap_full$steatosis_cap248 <- ifelse(
  cap_full$CAP_complete, as.integer(cap_full$img_LUXCAPM >= CAP_CUT), NA_integer_)
cmrf_vec <- to_num(cap_full[[CMRF_VAR]])
cap_full$masld_cap248 <- as.integer(
  cap_full$CAP_complete %in% TRUE &
    !is.na(cap_full$steatosis_cap248) & cap_full$steatosis_cap248 == 1 &
    !is.na(cmrf_vec) & cmrf_vec == 1)

des_cap_all <- svydesign(id=~img_SDMVPSU, strata=~img_SDMVSTRA,
                         weights=~img_WTSAF2YR, data=cap_full, nest=TRUE)
des_complete <- subset(des_cap_all, CAP_complete == TRUE)
des_cap      <- subset(des_cap_all, masld_cap248 == 1)
v <- des_complete$variables
W <- to_num(v$img_WTSAF2YR)

## ---- 1. 加权工具 -----------------------------------------------------------
Wmean <- function(x,w){ o<-is.finite(x)&is.finite(w)&w>0; if(!sum(o)) return(NA_real_)
sum(x[o]*w[o])/sum(w[o]) }
Wsd <- function(x,w){ o<-is.finite(x)&is.finite(w)&w>0; if(sum(o)<2) return(NA_real_)
m<-Wmean(x[o],w[o]); sqrt(sum(w[o]*(x[o]-m)^2)/sum(w[o])) }
Wq <- function(x,p,w){ o<-is.finite(x)&is.finite(w)&w>0
if(!sum(o)) return(rep(NA_real_,length(p))); x<-x[o]; w<-w[o]
i<-order(x); x<-x[i]; w<-w[i]; approx(cumsum(w)/sum(w),x,p,rule=2,ties="ordered")$y }
Wsmd <- function(x,g,w){ m1<-Wmean(x[g],w[g]); m0<-Wmean(x[!g],w[!g])
s1<-Wsd(x[g],w[g]); s0<-Wsd(x[!g],w[!g]); d<-sqrt((s1^2+s0^2)/2)
if(!is.finite(d)||d<=0) return(NA_real_); (m1-m0)/d }
fmt_iqr <- function(q) sprintf("[%.3f, %.3f]", q[1], q[3])

## ★ 缩放权重版：κ/比例不变，权重和单独报告，不再冒充样本量
W2x2 <- function(surr,gold,w){
  ok <- !is.na(surr)&!is.na(gold)&is.finite(w)&w>0
  a<-as.integer(surr[ok]==1); b<-as.integer(gold[ok]==1); w0<-w[ok]
  ww<-w0/mean(w0)
  n00<-sum(ww[a==0&b==0]); n01<-sum(ww[a==0&b==1])
  n10<-sum(ww[a==1&b==0]); n11<-sum(ww[a==1&b==1]); N<-n00+n01+n10+n11
  po<-(n00+n11)/N
  pe<-((n10+n11)/N)*((n01+n11)/N)+((n00+n01)/N)*((n00+n10)/N)
  k<-if(is.finite(pe)&&abs(1-pe)>1e-12)(po-pe)/(1-pe) else NA_real_
  c(N_unweighted=length(a), Weighted_population_total=sum(w0), Kappa=k,
    Sensitivity=n11/(n01+n11), Specificity=n00/(n00+n10),
    PPV=n11/(n10+n11), NPV=n00/(n00+n01)) }

## ---- 2. A0 样本流程（补 WTSAF2YR>0 与 CAP>=248 两步）---------------------
n_2018 <- length(unique(step3_sens$SEQN[step3_sens$SEQN %in% img_seqn]))
n_wpos <- sum(step3_sens$SEQN %in% img_seqn & step3_sens$img_weight_ok %in% TRUE, na.rm=TRUE)
D_all <- sum(cap_full$all_cause_mortality==1 & cap_full$masld_cap248==1 & cap_full$CAP_complete, na.rm=TRUE)
D_cvd <- sum(cap_full$cvd_mortality==1    & cap_full$masld_cap248==1 & cap_full$CAP_complete, na.rm=TRUE)

A0 <- data.frame(
  Step=c("2017-2018 unique SEQN in DEMO_J / step3_sens",
         "Positive WTSAF2YR (2017-2018 fasting subsample)",
         "eligstat=1 + complete CTI components + LMF + age>=20",
         "Complete VCTE (LUAXSTAT=1)",
         paste0("CAP>=",CAP_CUT," dB/m"),
         paste0("CAP>=",CAP_CUT," dB/m + >=1 CMRF (imaging-defined MASLD)"),
         "Imaging-defined MASLD: all-cause deaths",
         "Imaging-defined MASLD: CVD deaths"),
  N=c(n_2018,n_wpos,nrow(cap_full),
      sum(cap_full$CAP_complete,na.rm=TRUE),
      sum(cap_full$steatosis_cap248==1,na.rm=TRUE),
      sum(cap_full$masld_cap248==1,na.rm=TRUE), D_all,D_cvd),
  stringsAsFactors=FALSE)
write.csv(A0,f("sens_CAP248_A0_sample_flow.csv"),row.names=FALSE)
cat("[A0]\n"); print(A0,row.names=FALSE)
###############################################################################
# 续跑补丁：从第 3 节继续（修复 else 换行语法错误）
# 不重读 XPT、不重跑 0-2 节、不重跑 svyglm；覆盖写出 A1/A2/A3/B 为final版
###############################################################################
library(dplyr); library(survey)

## ---- 头部兜底：分段执行也不怕丢对象 ---------------------------------------
if (!exists("OUT"))      OUT <- file.path(getwd(), "Imaging_CAP248")
if (!exists("CAP_CUT"))  CAP_CUT <- 248
if (!exists("CMRF_VAR")) CMRF_VAR <- "metabolic_any"
if (!exists("EXP12")) EXP12 <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI",
                                 "CTI_RFM","CTI_BRI","CTI_LAP","CTI_VAI",
                                 "CTI_BFP","CTI_CVAI","CTI_WWI")
f <- function(nm) file.path(OUT, nm)
stopifnot(exists("cap_full"), exists("step3_sens"))

to_num <- function(x) {
  if (inherits(x,"haven_labelled")) return(as.numeric(x))
  if (is.factor(x)) return(suppressWarnings(as.numeric(as.character(x))))
  suppressWarnings(as.numeric(x))
}
bin1 <- function(x) ifelse(is.na(x), 0L, as.integer(x))

## 若 design 对象不在环境，重建（用现有 cap_full，不重算暴露）
if (!exists("v") || !exists("W") || !exists("des_complete")) {
  des_cap_all <- svydesign(id=~img_SDMVPSU, strata=~img_SDMVSTRA,
                           weights=~img_WTSAF2YR, data=cap_full, nest=TRUE)
  des_complete <- subset(des_cap_all, CAP_complete == TRUE)
  v <- des_complete$variables
  W <- to_num(v$img_WTSAF2YR)
  cat("[兜底] 已重建 des_complete / v / W\n")
}

## ---- 工具函数全部重定义（覆盖同名函数，无害）------------------------------
Wmean <- function(x,w){
  o <- is.finite(x) & is.finite(w) & w>0
  if(!sum(o)) return(NA_real_)
  sum(x[o]*w[o])/sum(w[o])
}
Wsd <- function(x,w){
  o <- is.finite(x) & is.finite(w) & w>0
  if(sum(o)<2) return(NA_real_)
  m <- Wmean(x[o],w[o])
  sqrt(sum(w[o]*(x[o]-m)^2)/sum(w[o]))
}
Wq <- function(x,p,w){
  o <- is.finite(x) & is.finite(w) & w>0
  if(!sum(o)) return(rep(NA_real_,length(p)))
  x <- x[o]; w <- w[o]
  i <- order(x); x <- x[i]; w <- w[i]
  approx(cumsum(w)/sum(w), x, p, rule=2, ties="ordered")$y
}
Wsmd <- function(x,g,w){
  m1 <- Wmean(x[g],w[g]);  m0 <- Wmean(x[!g],w[!g])
  s1 <- Wsd(x[g],w[g]);    s0 <- Wsd(x[!g],w[!g])
  d  <- sqrt((s1^2+s0^2)/2)
  if(!is.finite(d) || d<=0) return(NA_real_)
  (m1-m0)/d
}
fmt_iqr <- function(q) sprintf("[%.3f, %.3f]", q[1], q[3])

## ★ 缩放权重：κ/比例不变；权重和单独报告，不再冒充样本量
W2x2 <- function(surr,gold,w){
  ok <- !is.na(surr) & !is.na(gold) & is.finite(w) & w>0
  a  <- as.integer(surr[ok]==1); b <- as.integer(gold[ok]==1); w0 <- w[ok]
  ww <- w0/mean(w0)
  n00 <- sum(ww[a==0&b==0]); n01 <- sum(ww[a==0&b==1])
  n10 <- sum(ww[a==1&b==0]); n11 <- sum(ww[a==1&b==1])
  N   <- n00+n01+n10+n11
  po  <- (n00+n11)/N
  pe  <- ((n10+n11)/N)*((n01+n11)/N) + ((n00+n01)/N)*((n00+n10)/N)
  k   <- if (is.finite(pe) && abs(1-pe)>1e-12) (po-pe)/(1-pe) else NA_real_
  c(N_unweighted=length(a), Weighted_population_total=sum(w0), Kappa=k,
    Sensitivity=n11/(n01+n11), Specificity=n00/(n00+n10),
    PPV=n11/(n10+n11), NPV=n00/(n00+n01))
}

## ---- 3. A1 定义一致性：★ 全部改成独立 if + {}，无跨行 else ----------------
cmrf_ok <- !is.na(to_num(v[[CMRF_VAR]])) & to_num(v[[CMRF_VAR]]) == 1
sur <- list()

## US-FLI
if ("masld_usfli" %in% names(v)) {
  sur$US_FLI <- bin1(to_num(v$masld_usfli) == 1)
}
if (!"US_FLI" %in% names(sur) && "US_FLI" %in% names(v)) {
  sur$US_FLI <- bin1(to_num(v$US_FLI) >= 30 & cmrf_ok)
}
## HSI
if ("masld_hsi" %in% names(v)) {
  sur$HSI <- bin1(to_num(v$masld_hsi) == 1)
}
if (!"HSI" %in% names(sur) && "HSI_correct" %in% names(v)) {
  sur$HSI <- bin1(to_num(v$HSI_correct) > 36 & cmrf_ok)
}
## VAI（不加入 TyG-WC：它是 CHARLS 侧定义）
if ("masld_vai" %in% names(v)) {
  sur$VAI <- bin1(to_num(v$masld_vai) == 1)
}
if (!"VAI" %in% names(sur) && "VAI_correct" %in% names(v)) {
  sur$VAI <- bin1(to_num(v$VAI_correct) >= 2 & cmrf_ok)
}

stopifnot(length(sur) >= 1L)
cat("[A1] comparators:", paste(names(sur), collapse=" | "),
    "| US-FLI 来源:", ifelse("masld_usfli" %in% names(v),"masld_usfli","US_FLI>=30 & CMRF"), "\n")

## gold = 729 人（CAP>=248 + >=1 CMRF），不是 762
gold <- bin1(v$masld_cap248 == 1)
cat(sprintf("[A1] gold (imaging MASLD) = %d / %d 完整 VCTE\n",
            sum(gold==1), nrow(v)))

A1 <- do.call(rbind, lapply(names(sur), function(nm){
  z <- W2x2(sur[[nm]], gold, W)
  data.frame(
    Comparator = nm,
    CAP_cut_dBm = CAP_CUT,
    Definition_of_reference = paste0("imaging-defined MASLD: CAP>=",CAP_CUT," dB/m + >=1 CMRF"),
    N_unweighted = as.integer(z["N_unweighted"]),
    Weighted_population_total_millions =
      round(as.numeric(z["Weighted_population_total"])/1e6, 2),
    Kappa       = round(as.numeric(z["Kappa"]),3),
    Sensitivity = round(as.numeric(z["Sensitivity"]),3),
    Specificity = round(as.numeric(z["Specificity"]),3),
    PPV         = round(as.numeric(z["PPV"]),3),
    NPV         = round(as.numeric(z["NPV"]),3),
    row.names = NULL
  )
}))
write.csv(A1, f("sens_CAP248_A1_definition_agreement.csv"), row.names=FALSE)
cat("\n[A1] final：\n"); print(A1, row.names=FALSE)

## ---- 4. A2 暴露分布：列名带 CMRF，IQR 改区间格式 ---------------------------
ref <- if ("US_FLI" %in% names(sur)) "US_FLI" else names(sur)[1]
g_ref <- sur[[ref]] == 1
g_cap <- gold == 1

A2 <- do.call(rbind, lapply(paste0(EXP12,"_sd"), function(e){
  x  <- to_num(v[[e]])
  mr <- Wmean(x[g_ref],W[g_ref]); mc <- Wmean(x[g_cap],W[g_cap])
  sr <- Wsd(x[g_ref],W[g_ref]);   sc <- Wsd(x[g_cap],W[g_cap])
  qr <- Wq(x[g_ref],c(.25,.5,.75),W[g_ref]); qc <- Wq(x[g_cap],c(.25,.5,.75),W[g_cap])
  smd <- (mc-mr)/sqrt((sr^2+sc^2)/2)
  data.frame(
    Exposure=e, Reference_definition=ref,
    Comparison_definition=paste0("CAP>=",CAP_CUT," + >=1 CMRF"),
    Mean_ref=round(mr,4), Mean_CAP248_CMRF=round(mc,4),
    SD_ref=round(sr,4), SD_CAP248_CMRF=round(sc,4),
    Median_ref=round(qr[2],4), Median_CAP248_CMRF=round(qc[2],4),
    IQR_ref=fmt_iqr(qr), IQR_CAP248_CMRF=fmt_iqr(qc),
    SMD_CAP248_CMRF_vs_ref=round(smd,4), stringsAsFactors=FALSE
  )
}))
write.csv(A2, f("sens_CAP248_A2_exposure_distribution.csv"), row.names=FALSE)
cat(sprintf("\n[A2] 12 行 | |SMD|>0.1 的指标数=%d | 最大 |SMD|=%.4f (%s)\n",
            sum(abs(A2$SMD_CAP248_CMRF_vs_ref)>0.1, na.rm=TRUE),
            max(abs(A2$SMD_CAP248_CMRF_vs_ref), na.rm=TRUE),
            A2$Exposure[which.max(abs(A2$SMD_CAP248_CMRF_vs_ref))]))
print(A2[A2$Exposure %in% c("CTI_sd","CTI_ABSI_sd"), ], row.names=FALSE)

## ---- 5. A3：补 SMD 与 Female% ---------------------------------------------
wa  <- to_num(cap_full$img_WTSAF2YR)
rel <- cap_full$CAP_complete
A3 <- do.call(rbind, lapply(c("RIDAGEYR","BMXBMI","BMXWAIST"), function(e){
  if (!e %in% names(cap_full)) return(NULL)
  x <- to_num(cap_full[[e]])
  data.frame(
    Variable=e,
    Reliable_VCTE=round(Wmean(x[rel],wa[rel]),2),
    Unreliable_or_not_done=round(Wmean(x[!rel],wa[!rel]),2),
    SMD_reliable_minus_unreliable=round(Wsmd(x,rel,wa),3),
    stringsAsFactors=FALSE
  )
}))
if ("RIAGENDR" %in% names(cap_full)) {
  fe <- as.integer(cap_full$RIAGENDR == "Female")
  A3 <- rbind(A3, data.frame(
    Variable="Female, weighted %",
    Reliable_VCTE=round(100*Wmean(fe[rel],wa[rel]),1),
    Unreliable_or_not_done=round(100*Wmean(fe[!rel],wa[!rel]),1),
    SMD_reliable_minus_unreliable=round(Wsmd(fe,rel,wa),3),
    stringsAsFactors=FALSE
  ))
}
A3 <- rbind(A3, data.frame(
  Variable="N (unweighted)",
  Reliable_VCTE=sum(rel,na.rm=TRUE),
  Unreliable_or_not_done=sum(!rel,na.rm=TRUE),
  SMD_reliable_minus_unreliable=NA_real_,
  stringsAsFactors=FALSE
))
write.csv(A3, f("sens_CAP248_A3_VCTE_selection.csv"), row.names=FALSE, na="")
cat("\n[A3] final：\n"); print(A3, row.names=FALSE)

## ---- 6. B：修空 OR 字段，显式写 NA（不重跑 svyglm）------------------------
b <- read.csv(f("sens_CAP248_B_CAP_outcomes.csv"),
              check.names=FALSE, stringsAsFactors=FALSE)
if (!"OR" %in% names(b)) stop("B 表缺 OR 列，请检查文件")
b$OR <- suppressWarnings(as.numeric(b$OR))     # 空字段 / "NA" -> NA
stopifnot(nrow(b)==4L,
          all(c("Exposure","Outcome","N_unweighted","Beta_per_1SD","SE","P") %in% names(b)))

## 若想补 95% CI，改成 TRUE（会重跑 4 个轻量 svyglm，不重读数据）
ADD_CI <- FALSE
if (isTRUE(ADD_CI)) {
  adj <- paste(intersect(c("RIDAGEYR","RIAGENDR","race_ethnicity_label"),names(v)),
               collapse=" + ")
  b$CI_low <- NA_real_; b$CI_high <- NA_real_
  for (i in seq_len(nrow(b))) {
    e <- b$Exposure[i]; binary <- grepl("MASLD", b$Outcome[i])
    fm <- as.formula(paste(if (binary) "I(masld_cap248 == 1)" else "img_LUXCAPM",
                           "~", e, "+", adj))
    m <- tryCatch(svyglm(fm, design=des_complete,
                         family=if (binary) quasibinomial() else gaussian()),
                  error=function(z) NULL)
    if (is.null(m)) next
    ci <- tryCatch(confint(m)[e,], error=function(z) c(NA,NA))
    b$CI_low[i]  <- round(if (binary) exp(ci[1]) else ci[1], 3)
    b$CI_high[i] <- round(if (binary) exp(ci[2]) else ci[2], 3)
  }
}
write.csv(b, f("sens_CAP248_B_CAP_outcomes.csv"), row.names=FALSE, na="NA")
cat("\n[B] final | 连续结局两行 OR 应为 NA：",
    paste(is.na(b$OR[grepl("continuous",b$Outcome)]), collapse=" / "), "\n")
print(b, row.names=FALSE)

## ---- 7. final自检 -----------------------------------------------------------
if (!exists("A0"))
  A0 <- read.csv(f("sens_CAP248_A0_sample_flow.csv"),
                 check.names=FALSE, stringsAsFactors=FALSE)
A1r <- read.csv(f("sens_CAP248_A1_definition_agreement.csv"),
                check.names=FALSE, stringsAsFactors=FALSE)
A2r <- read.csv(f("sens_CAP248_A2_exposure_distribution.csv"),
                check.names=FALSE, stringsAsFactors=FALSE)
A3r <- read.csv(f("sens_CAP248_A3_VCTE_selection.csv"),
                check.names=FALSE, stringsAsFactors=FALSE)
br  <- read.csv(f("sens_CAP248_B_CAP_outcomes.csv"),
                check.names=FALSE, stringsAsFactors=FALSE)
gt  <- read.csv(f("sens_CAP248_Cox_gate.csv"),
                check.names=FALSE, stringsAsFactors=FALSE)

cat("\n========== final自检 ==========\n")
cat("A0 含 WTSAF2YR / CAP>=248 两步 :",
    any(grepl("WTSAF2YR",A0$Step)), "/", any(grepl("CAP>=248 dB/m$",A0$Step)), "\n")
cat("A1 Comparator                 :", paste(A1r$Comparator,collapse=" | "),
    "| 应仅 US_FLI/HSI/VAI\n")
cat("A1 已无 Weighted_N           :", !("Weighted_N" %in% names(A1r)), "\n")
cat("A1 权重和改列(百万人)        :",
    paste(unique(A1r$Weighted_population_total_millions),collapse=","), "\n")
cat("A2 行数 / 最大 |SMD|         :", nrow(A2r), "/",
    round(max(abs(A2r$SMD_CAP248_CMRF_vs_ref)),4), "\n")
cat("A3 含 SMD 列 / Female%       :",
    "SMD_reliable_minus_unreliable" %in% names(A3r), "/",
    any(grepl("Female",A3r$Variable)), "\n")
cat("B  行数 / N                  :", nrow(br), "/", paste(unique(br$N_unweighted),collapse=","), "\n")
cat("Cox 事件 / 结局              :", gt$AllCauseDeaths[1], "/", gt$CVDDeaths[1],
    "/", gt$Outcomes_to_run[1], "\n")

ok <- any(grepl("WTSAF2YR",A0$Step)) &&
  all(A1r$Comparator %in% c("US_FLI","HSI","VAI")) &&
  !("Weighted_N" %in% names(A1r)) &&
  nrow(A2r)==12L && nrow(br)==4L &&
  "SMD_reliable_minus_unreliable" %in% names(A3r) &&
  gt$Outcomes_to_run[1] == "(none)"
cat(if (ok) "\n✅ 全部 7 个文件均为final版，可整理进补充材料。\n"
    else "\n⚠️ 仍有旧版残留，请把本补丁整段再跑一次（幂等覆盖）。\n")
cat("文件：", paste(sort(list.files(OUT)),collapse=" | "), "\n")
