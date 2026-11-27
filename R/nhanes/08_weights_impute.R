# ============================================================================
# 08_weights_impute.R
# Role:    Survey design / Imputation
# Content: WTSAF4YR x 2/8 + WTSAF2YR x 1/8; mice m=5, maxit=20, seed 12345
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


#### 合并空腹权重（假设WTSAFYR.data已存在）
cohort <- cohort %>%
  left_join(
    WTSAFYR.data[, c("SEQN", "cycle", "WTSAF4YR", "WTSAF2YR")],
    by = c("SEQN", "cycle")
  )
# 检查合并后 cohort 中所有包含 WTSAF 的列名
grep("WTSAF", names(cohort), value = TRUE)
# 移除 cohort 中已有的 WTSAF 相关列（如果有）
cohort <- cohort %>%
  select(-matches("^WTSAF"))

# 重新合并
cohort <- cohort %>%
  left_join(
    WTSAFYR.data[, c("SEQN", "cycle", "WTSAF4YR", "WTSAF2YR")],
    by = c("SEQN", "cycle")
  )
# 计算调整后权重（8周期）
total_cycles <- 8
cohort <- cohort %>%
  mutate(
    is_9902 = cycle %in% c("1999-2000", "2001-2002"),
    w_adj = case_when(
      is_9902 & !is.na(WTSAF4YR) ~ WTSAF4YR * (2 / total_cycles),
      !is_9902 & !is.na(WTSAF2YR) ~ WTSAF2YR * (1 / total_cycles),
      TRUE ~ NA_real_
    )
  ) %>%
  filter(!is.na(w_adj), w_adj > 0)

# 加权总样本量（权重之和）
weighted_n <- sum(cohort$w_adj)
cat(sprintf("加权后总样本量: %.0f\n", weighted_n))

names(WTSAFYR.data)
cohort <- cohort %>% dplyr::select(-matches("^WTSAF"))
# 重新合并
cohort <- cohort %>%
  left_join(
    WTSAFYR.data[, c("SEQN", "cycle", "WTSAF4YR", "WTSAF2YR")],
    by = c("SEQN", "cycle")
  )

# 计算调整后权重
total_cycles <- 8
cohort <- cohort %>%
  mutate(
    is_9902 = cycle %in% c("1999-2000", "2001-2002"),
    w_adj = case_when(
      is_9902 & !is.na(WTSAF4YR) ~ WTSAF4YR * (2 / total_cycles),
      !is_9902 & !is.na(WTSAF2YR) ~ WTSAF2YR * (1 / total_cycles),
      TRUE ~ NA_real_
    )
  ) %>%
  filter(!is.na(w_adj), w_adj > 0)

# 查看加权后总样本量
weighted_n <- sum(cohort$w_adj)
cat(sprintf("加权后总样本量: %.0f\n", weighted_n))
###############################################################################
# 修正版多重插补代码：CTI衍生指标研究 - NHANES部分
# 原则：只插补原始协变量，不插补暴露/结局/设计/派生变量
# 插补后重新计算派生变量
###############################################################################

# 加载必要包
library(mice)
library(VIM)
library(ggplot2)
library(dplyr)
library(purrr)
library(tidyr)

# 设置随机种子以保证结果可重复
set.seed(12345)

# ----- 1. 选择需要插补的变量（仅原始协变量） -----
# 注意：不插补暴露变量（CTI, CTI_BMI, CTI_WC, CTI_WHtR及其衍生版本）
# 不插补结局变量（survival_time_months, all_cause_mortality, cvd_mortality）
# 不插补设计变量（SDMVPSU, SDMVSTRA, w_adj, cycle）
# 不插补派生变量（US_FLI, metabolic_any, eGFR, FIB-4, HSI, VAI等）

vars_to_impute <- c(
  # 人口学特征（因子）
  "education_level",      # 教育水平（有序因子）
  "pir_level",            # 家庭收入贫困比分层（有序因子）
  "marital_status",       # 婚姻状况（二分类因子）
  
  # 行为因素（因子）
  "smoking_status",       # 吸烟状况（三分类因子）
  "drinking_status",      # 饮酒状况（三分类因子）
  
  # 体格检查（连续）
  "BMXBMI",               # BMI
  "BMXWAIST",             # 腰围
  
  # 实验室检查（连续）
  "LBXSATSI",             # ALT
  "LBXSASSI",             # AST
  "LBXPLTSI",             # 血小板
  "creatinine",           # 肌酐
  "fasting_insulin",      # 空腹胰岛素
  "total_cholesterol",    # 总胆固醇
  "LBXWBCSI",             # 白细胞计数
  "LBXSGTSI",             # GGT
  "LBXHGB",               # 血红蛋白
  "LBDLDL",               # LDL
  "CRP",                  # C反应蛋白（已统一变量名）
  "ALP",
  "AL",
  "STB",
  "UA",
  "BUN",
  "Neutrophil",
  "Lymphocyte",
  "Monocyte",
  "HDL",
  # 合并症（二分类因子）
  "cvd_hist",             # 心血管病史
  "diabetes_hist",        # 糖尿病史
  "hypertension_hist",    # 高血压史
  "dyslipidemia_hist"     # 血脂异常史
)

# 辅助变量（用于预测，但不插补）
auxiliary_vars <- c(
  "RIAGENDR",             # 性别（因子）
  "RIDAGEYR",             # 年龄（连续，几乎无缺失）
  "RIDRETH3",             # 种族（因子，但2011年后才有，2011年前用RIDRETH1，需处理）
  "cycle",                # 周期（因子）
  "all_cause_mortality",  # 全因死亡结局（不插补）
  "cvd_mortality",        # 心血管死亡结局（不插补）
  "permth_exm",           # 生存时间（不插补）
  "SDMVPSU",              # 设计变量（不插补）
  "SDMVSTRA",             # 设计变量（不插补）
  "w_adj"                 # 权重（不插补）
)

# 确保只选择cohort中存在的列
all_vars <- c(vars_to_impute, auxiliary_vars)
existing_vars <- intersect(all_vars, names(cohort))

# 创建插补数据集
impute_data <- cohort[existing_vars]

# 检查变量类型并转换为适当格式
# 分类变量转为因子
categorical_vars <- c("education_level", "pir_level", "marital_status",
                      "smoking_status", "drinking_status",
                      "cvd_hist", "diabetes_hist", "hypertension_hist", "dyslipidemia_hist",
                      "RIAGENDR", "cycle")

for (var in categorical_vars) {
  if (var %in% names(impute_data)) {
    impute_data[[var]] <- as.factor(impute_data[[var]])
  }
}

# 数值变量确保为numeric
numeric_vars <- setdiff(names(impute_data), categorical_vars)
for (var in numeric_vars) {
  if (var %in% names(impute_data)) {
    impute_data[[var]] <- as.numeric(impute_data[[var]])
  }
}

# ----- 2. 分析缺失模式 -----
missing_proportions <- sapply(impute_data, function(x) {
  sum(is.na(x)) / length(x)
})

missing_df <- data.frame(
  variable = names(missing_proportions),
  missing_prop = missing_proportions,
  row.names = NULL
) %>%
  arrange(desc(missing_prop))

cat("变量缺失比例（按降序排列）:\n")
print(missing_df)

# 可选：可视化缺失模式
# md.pattern(impute_data)

# ----- 3. 设置插补方法 -----
init <- mice(impute_data, maxit = 0, printFlag = FALSE)
meth <- init$method
pred <- init$predictorMatrix

# 设置预测矩阵：所有变量都可用于预测其他变量，但结局和设计变量除外
pred[,] <- 1
diag(pred) <- 0

# 不让结局变量预测协变量（但可被协变量预测）
outcome_vars <- c("all_cause_mortality", "cvd_mortality", "permth_exm")
for (outcome in outcome_vars) {
  if (outcome %in% rownames(pred)) {
    pred[outcome, ] <- 0  # 结局变量不预测其他变量
  }
}

# 不让设计变量预测协变量
design_vars <- c("SDMVPSU", "SDMVSTRA", "w_adj", "cycle")
for (dv in design_vars) {
  if (dv %in% rownames(pred)) {
    pred[dv, ] <- 0
  }
}

# 设置插补方法
for (v in names(meth)) {
  if (v %in% c(outcome_vars, design_vars)) {
    meth[v] <- ""  # 不插补
  } else if (is.numeric(impute_data[[v]])) {
    meth[v] <- "pmm"  # 连续变量使用预测均值匹配
  } else if (is.factor(impute_data[[v]]) && nlevels(impute_data[[v]]) == 2) {
    meth[v] <- "logreg"  # 二分类变量使用逻辑回归
  } else if (is.factor(impute_data[[v]]) && nlevels(impute_data[[v]]) > 2) {
    meth[v] <- "polyreg"  # 多分类变量使用多项逻辑回归
  } else {
    meth[v] <- "pmm"  # 默认
  }
}

# ----- 4. 执行多重插补 -----
# m=5, maxit=20（可适当增加迭代次数以提高稳定性）
imp <- mice(impute_data, 
            method = meth, 
            predictorMatrix = pred, 
            m = 5, 
            maxit = 20,
            printFlag = TRUE,
            seed = 12345)

# ----- 5. 检查插补质量 -----
# 收敛图
png("convergence_plot.png", width = 1000, height = 800)
plot(imp)
dev.off()

# 关键变量的轨迹图
key_vars_trace <- c("BMXBMI", "LBXSATSI", "creatinine", "CRP", "fasting_insulin")
key_vars_trace <- key_vars_trace[key_vars_trace %in% names(impute_data)]
if (length(key_vars_trace) == 0) {
  key_vars_trace <- names(impute_data)[1:min(5, ncol(impute_data))]
}
png("trace_plot.png", width = 1000, height = 800)
plot(imp, key_vars_trace)
dev.off()

# 密度图比较插补值与观测值
png("density_plot.png", width = 1000, height = 800)
densityplot(imp, ~ BMXBMI + LBXSATSI + creatinine + CRP + fasting_insulin)
dev.off()

# ----- 6. 创建插补后数据集列表 -----
imputed_datasets <- list()
for (i in 1:5) {
  imputed_datasets[[i]] <- complete(imp, i)
}

# 同时创建单一插补数据集（用于快速预览）
data_imputed_single <- complete(imp, 1)

# ----- 7. 验证插补结果（比较插补前后分布） -----
compare_distributions <- function(var_name, original_data, imputed_data) {
  if (!var_name %in% names(original_data)) return(NULL)
  
  orig <- original_data[[var_name]]
  imp <- imputed_data[[var_name]]
  
  orig_non_na <- orig[!is.na(orig)]
  
  df <- data.frame(
    value = c(orig_non_na, imp),
    source = c(rep("Observed", length(orig_non_na)), rep("Imputed", length(imp)))
  )
  
  if (is.factor(df$value) || length(unique(df$value)) < 10) {
    p <- ggplot(df, aes(x = value, fill = source)) +
      geom_bar(position = "dodge") +
      labs(title = paste("Distribution of", var_name),
           x = var_name, y = "Count") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  } else {
    p <- ggplot(df, aes(x = value, fill = source)) +
      geom_density(alpha = 0.5) +
      labs(title = paste("Distribution of", var_name),
           x = var_name, y = "Density") +
      theme_minimal()
  }
  
  print(p)
  
  result <- list(
    observed = summary(orig_non_na),
    imputed = summary(imp)
  )
  
  if (is.numeric(orig_non_na) && is.numeric(imp)) {
    result$ks_test <- ks.test(orig_non_na, imp)$p.value
  }
  
  return(result)
}

key_vars_validate <- c("BMXBMI", "LBXSATSI", "creatinine", "CRP", "fasting_insulin","ALP",
                       "AL",
                       "STB",
                       "UA",
                       "BUN",
                       "Neutrophil",
                       "Lymphocyte",
                       "Monocyte")
validation_results <- list()

for (var in key_vars_validate) {
  if (var %in% names(impute_data)) {
    png(paste0("validation_", var, ".png"), width = 800, height = 600)
    validation_results[[var]] <- compare_distributions(var, impute_data, data_imputed_single)
    dev.off()
  }
}

cat("\n插补验证结果:\n")
print(validation_results)

# ----- 8. 将插补后的变量合并回原数据集（仅覆盖插补的协变量） -----
# 注意：只覆盖vars_to_impute中的变量，不覆盖暴露、结局、设计变量
for (v in vars_to_impute) {
  if (v %in% names(data_imputed_single)) {
    cohort[[v]] <- data_imputed_single[[v]]
  }
}

# 检查插补后是否还有缺失
cat("\n插补后缺失情况:\n")
post_impute_missing <- sapply(cohort[vars_to_impute], function(x) sum(is.na(x)))
print(post_impute_missing)

# ----- 9. 重新计算派生变量（基于插补后的原始变量） -----
# 注意：这些派生变量在插补前可能已有原始值，但插补后部分原始变量发生变化，
# 因此需要重新计算以确保一致性。但MASLD定义（masld）保持纳排时的原始定义不变。

# 9.1 重新计算US_FLI（使用插补后的原始变量）
# 注意：US_FLI公式中需要的变量：non_hispanic_black, mexican_american, RIDAGEYR, 
# LBXSGTSI, BMXWAIST, fasting_insulin, LBXGLU
# 其中LBXGLU（空腹血糖）在纳排时已要求完整，但插补后可能仍有缺失？实际上LBXGLU未在vars_to_impute中，所以保持不变。
# 如果LBXGLU未被插补，则直接使用原始值。
if (!"LBXGLU" %in% names(cohort)) {
  # 如果LBXGLU不在cohort中，尝试从原始数据合并（但通常已在）
  warning("LBXGLU不在cohort中，请检查变量名")
}

# 重新计算US_FLI
# ----- 9.1 重新计算 US_FLI（使用插补后的原始变量）-----
# 首先根据已有的种族标签创建必需的二分类哑变量
cohort <- cohort %>%
  mutate(
    non_hispanic_black = as.numeric(race_ethnicity_label == "Non-Hispanic Black"),
    mexican_american  = as.numeric(race_ethnicity_label == "Mexican American")
  )

# 检查必需变量
required_vars <- c("RIDAGEYR", "LBXSGTSI", "BMXWAIST", 
                   "fasting_insulin", "LBXGLU",
                   "non_hispanic_black", "mexican_american")
missing <- setdiff(required_vars, names(cohort))
if(length(missing) > 0){
  stop("US_FLI 计算缺失变量: ", paste(missing, collapse = ", "))
}

# 重新计算 US_FLI（标准公式）
cohort$US_FLI <- with(cohort, {
  linear_comb <- (-0.8073 * non_hispanic_black) +
    (0.3458 * mexican_american) +
    (0.0093 * RIDAGEYR) +
    (0.6151 * log(LBXSGTSI)) +
    (0.0249 * BMXWAIST) +
    (1.1792 * log(fasting_insulin)) +
    (0.8242 * log(LBXGLU)) -
    14.7812
  
  (exp(linear_comb) / (1 + exp(linear_comb))) * 100
})

# 验证
summary(cohort$US_FLI)

# 9.2 重新计算metabolic_any（基于插补后的变量）
# 注意：metabolic_any依赖于metabolic_risk_obesity, DM_final, metabolic_risk_hypertension, metabolic_risk_dyslipidemia
# 这些变量可能也需要根据插补后的值重新定义。但为了简化，我们可以直接使用插补后的cvd_hist等自报变量。
# 由于metabolic_any主要用于MASLD定义（已在纳排时固定），此处重新计算仅用于描述性统计或敏感性分析。
# 建议：如果后续分析中需要使用metabolic_any作为协变量，则重新计算；否则保留原始值。
# 这里我们选择重新计算，但注意DM_final等变量可能未在vars_to_impute中，需要先重新定义。
# 为避免循环依赖，我们在此跳过metabolic_any的重新计算，保留原始值。
# 实际上，metabolic_any在纳排时已用于定义MASLD，后续分析中作为协变量意义不大，通常直接用各组分。

# 9.3 重新计算eGFR（使用插补后的creatinine）
cohort$eGFR <- with(cohort, {
  if ("creatinine" %in% names(cohort) && "RIAGENDR" %in% names(cohort) && "RIDAGEYR" %in% names(cohort)) {
    gender <- ifelse(RIAGENDR == "MAle", "Male", "Female")
    k <- ifelse(gender == "Male", 0.9, 0.7)
    alpha <- ifelse(gender == "Male", -0.411, -0.329)
    scr_k <- creatinine / k
    141 * pmin(scr_k, 1)^alpha * pmax(scr_k, 1)^(-1.209) * 0.993^RIDAGEYR * ifelse(gender == "Female", 1.018, 1)
  } else {
    NA_real_
  }
})

# 9.4 重新计算FIB-4（使用插补后的ALT, AST, PLT）
cohort$FIB4 <- with(cohort, {
  if (all(c("RIDAGEYR", "LBXSASSI", "LBXPLTSI", "LBXSATSI") %in% names(cohort))) {
    (RIDAGEYR * LBXSASSI) / (LBXPLTSI * sqrt(LBXSATSI))
  } else {
    NA_real_
  }
})

# 9.5 重新计算HSI（用于敏感性分析）
cohort$HSI <- with(cohort, {
  if (all(c("LBXSATSI", "BMXBMI", "RIAGENDR", "DIQ010") %in% names(cohort))) {
    8 * (LBXSATSI / 40) + (BMXBMI / 100 * ifelse(RIAGENDR == 1, 1, 0)) + 
      ifelse(DIQ010 == 1, 2, 0) + ifelse(DIQ010 == 2, 0, 0)
  } else {
    NA_real_
  }
})

# 9.6 重新计算VAI（用于敏感性分析）
cohort$VAI_male <- with(cohort, {
  if (all(c("BMXWAIST", "BMXBMI", "LBXTR", "HDL") %in% names(cohort))) {
    (BMXWAIST / (39.68 + 1.88 * BMXBMI)) * (LBXTR / 1.03) * (1.31 / HDL)
  } else { NA_real_ }
})
cohort$VAI_female <- with(cohort, {
  if (all(c("BMXWAIST", "BMXBMI", "LBXTR", "HDL") %in% names(cohort))) {
    (BMXWAIST / (36.58 + 1.89 * BMXBMI)) * (LBXTR / 0.81) * (1.52 / HDL)
  } else { NA_real_ }
})
cohort$VAI <- ifelse(cohort$RIAGENDR == "Male", cohort$VAI_male, cohort$VAI_female)

# 清理临时变量
cohort$VAI_male <- NULL
cohort$VAI_female <- NULL

# 注意：CTI及其衍生指标（CTI_BMI, CTI_WC, CTI_WHtR）是基于原始暴露变量计算的，
# 而暴露变量（CRP, TG, FBG）在纳排时已要求完整，因此不需要重新计算。
# 但如果the analyst担心插补影响了CRP（CRP在vars_to_impute中），则需要重新计算CTI。
# 然而，CRP在纳排时已要求完整（Step6），所以插补后CRP不会改变（因为无缺失）。
# 同理，TG和FBG也未在vars_to_impute中，保持不变。
# 因此CTI及其衍生指标无需重新计算。
# ===== 9.6 重新计算 CTI 及全部衍生指标（修正版）=====

# 检查必需变量是否存在
req_vars <- c("CRP", "TG", "FBG", "HDL", "BMXBMI", "BMXWAIST", "BMXHT", "BMXWT", "RIAGENDR", "RIDAGEYR")
missing_vars <- setdiff(req_vars, names(cohort))
if (length(missing_vars) > 0) {
  stop("CTI 重新计算缺失变量: ", paste(missing_vars, collapse = ", "))
}

# ★ 确认单位后用：如果 TG/HDL 已是 mmol/L，把下面的 /88.57 和 *0.02586 去掉
# summary(cohort$TG); summary(cohort$HDL)

cohort <- cohort %>%
  mutate(
    ## ---------- 1. CTI（正确公式） ----------
    CTI = 0.412 * log(CRP) + log(TG * FBG) / 2,
    
    ## ---------- 2. 单位转换（TG/HDL: mg/dL → mmol/L） ----------
    TG_mmol  = TG / 88.57,
    HDL_mmol = HDL * 0.02586,
    Height_m = BMXHT / 100,
    WC_m     = BMXWAIST / 100,
    
    ## ---------- 3. 体型/代谢中间指标（修正性别为 "Male"/"Female"） ----------
    # ABSI
    ABSI = WC_m / ( (BMXBMI)^(2/3) * (Height_m)^(1/2) ),
    
    # RFM: gender=0 男, 1 女
    RFM = 64 - (20 * BMXHT / BMXWAIST) + (12 * ifelse(RIAGENDR == "Male", 0, 1)),
    
    # BRI
    BRI = 364.2 - 365.5 * sqrt(1 - ( (WC_m/(2*pi))^2 / (0.5*Height_m)^2 ) ),
    
    # LAP: 分性别
    LAP = ifelse(RIAGENDR == "Male",
                 (BMXWAIST - 65) * TG_mmol,
                 (BMXWAIST - 58) * TG_mmol),
    
    # VAI: 分性别
    VAI_male   = (BMXWAIST / (39.68 + 1.88*BMXBMI)) * (TG_mmol / 1.03) * (1.31 / HDL_mmol),
    VAI_female = (BMXWAIST / (36.58 + 1.89*BMXBMI)) * (TG_mmol / 0.81) * (1.52 / HDL_mmol),
    VAI = ifelse(RIAGENDR == "Male", VAI_male, VAI_female),
    
    # BFP: gender=1 男, 0 女
    BFP = 1.20 * BMXBMI + 0.23 * RIDAGEYR - 10.8 * ifelse(RIAGENDR == "Male", 1, 0) - 5.4,
    
    # CVAI: 分性别
    CVAI_male   = -267.93 + 0.68*RIDAGEYR + 0.03*BMXBMI + 4.00*BMXWAIST + 22.00*log10(TG_mmol) - 16.32*HDL_mmol,
    CVAI_female = -187.32 + 1.71*RIDAGEYR + 4.23*BMXBMI + 1.12*BMXWAIST + 39.76*log10(TG_mmol) - 11.66*HDL_mmol,
    CVAI = ifelse(RIAGENDR == "Male", CVAI_male, CVAI_female),
    
    # WWI
    WWI = BMXWAIST / sqrt(BMXWT),
    
    ## ---------- 4. 原有三个衍生指标 ----------
    CTI_BMI  = CTI * BMXBMI,
    CTI_WC   = CTI * BMXWAIST,
    CTI_WHtR = CTI * (BMXWAIST / BMXHT),
    
    ## ---------- 5. 新增八个 CTI 衍生指标 ----------
    CTI_ABSI  = CTI * ABSI,
    CTI_RFM   = CTI * RFM,
    CTI_BRI   = CTI * BRI,
    CTI_LAP   = CTI * LAP,
    CTI_VAI   = CTI * VAI,
    CTI_BFP   = CTI * BFP,
    CTI_CVAI  = CTI * CVAI,
    CTI_WWI   = CTI * WWI
  )

# ---------- 批量生成四分位数和标准化版本 ----------
exposures_all <- c("CTI", "CTI_BMI", "CTI_WC", "CTI_WHtR",
                   "CTI_ABSI", "CTI_RFM", "CTI_BRI", "CTI_LAP",
                   "CTI_VAI", "CTI_BFP", "CTI_CVAI", "CTI_WWI")

# 四分位数
for (exp in exposures_all) {
  q_var <- paste0(exp, "_Q")
  cohort[[q_var]] <- cut(cohort[[exp]],
                         breaks = quantile(cohort[[exp]], probs = 0:4/4, na.rm = TRUE),
                         labels = c("Q1", "Q2", "Q3", "Q4"),
                         include.lowest = TRUE)
}

# per 1-SD 标准化
cohort <- cohort %>%
  mutate(across(all_of(exposures_all),
                ~ (. - mean(., na.rm = TRUE)) / sd(., na.rm = TRUE),
                .names = "{.col}_sd"))

# 清理中间变量（可选，取消注释下方代码即可）
# cohort <- cohort %>% select(-TG_mmol, -HDL_mmol, -Height_m, -WC_m, 
#                            -VAI_male, -VAI_female, -CVAI_male, -CVAI_female)

# 查看新 CTI 描述统计
cat(">>> CTI 描述统计 <<<\n")
print(summary(cohort$CTI))
cat("CTI 中位数:", median(cohort$CTI, na.rm = TRUE), "\n")


# ----- 10. 保存插补对象和数据集 -----
saveRDS(cohort, "cohort_imputed_single.rds")
saveRDS(imputed_datasets, "cohort_imputed_multiple.rds")
saveRDS(imp, "mice_imputation_object.rds")

# 生成插补报告
sink("imputation_report.txt")
cat("多重插补报告\n")
cat("=============\n\n")
cat("生成时间:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
cat("数据集信息:\n")
cat("原始样本量:", nrow(cohort), "\n")
cat("插补变量数量:", length(vars_to_impute), "\n")
cat("插补数据集数量: 5\n")
cat("插补迭代次数: 20\n\n")
cat("变量缺失比例:\n")
print(missing_df)
cat("\n")
cat("使用的插补方法:\n")
for (v in names(meth)) {
  if (meth[v] != "") {
    cat(v, ":", meth[v], "\n")
  }
}
cat("\n")
cat("插补验证结果 (KS检验p值):\n")
for (var in key_vars_validate) {
  if (var %in% names(validation_results) && !is.null(validation_results[[var]]$ks_test)) {
    cat(var, ":", validation_results[[var]]$ks_test, "\n")
  }
}
cat("\n")
cat("插补后缺失值统计:\n")
print(post_impute_missing)
sink()

cat("插补完成！\n")
cat("- 单一插补数据集已保存为: cohort_imputed_single.rds\n")
cat("- 多重插补数据集已保存为: cohort_imputed_multiple.rds\n")
cat("- 插补对象已保存为: mice_imputation_object.rds\n")
cat("- 插补报告已保存为: imputation_report.txt\n")
cat("- 各种图表已保存为PNG文件\n")

###############################################################################
# 【补充段】多重插补的 Rubin 合并 —— 放在主 Cox 循环之前
# 只读 cohort / imp / imputed_datasets；不改动 cohort，不重新执行 mice()
###############################################################################
library(survey); library(survival); library(mice); library(dplyr)

