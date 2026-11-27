# ============================================================================
# 06_casedef_indices_outcome.R
# Role:    Case definition / Index construction / Outcome coding
# Content: US-FLI>=30 + >=1 CMRF; CTI and 11 derivatives; mortality outcomes
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


########## 第二部分：变量定义、纳排与多重插补 (CTI衍生指标研究版本) ##########
# 定义函数：计算eGFR (CKD-EPI 2009公式)
calc_egfr <- function(age, gender, creatinine) {
  k <- ifelse(gender == "Male", 0.9, 0.7)
  alpha <- ifelse(gender == "Male", -0.411, -0.329)
  scr_k <- creatinine / k
  eGFR_base <- 141 * pmin(scr_k, 1)^alpha * pmax(scr_k, 1)^-1.209 * 0.993^age
  ifelse(gender == "Male", eGFR_base, eGFR_base * 1.018)
}
# 加载必要的包
library(dplyr)
library(mice)

cat("=== 开始构建MASLD患者预后研究队列 ===\n")
cat(sprintf("初始数据集维度: %d 行, %d 列\n", nrow(data), ncol(data)))

#### 第一步：定义核心分析变量 (严格参照乳腺癌研究代码) ####
cat("\n=== 第一步：定义核心变量与MASLD状态 (参照乳腺癌研究) ===\n")

data <- data %>%
  mutate(
    ##### 1.1 计算US-FLI (美国脂肪肝指数) - 完全保留你原有的公式 #####
    US_FLI = (exp(0.953 * log(LBXTR) + 0.139 * BMXBMI + 0.718 * log(LBXSGTSI) + 0.053 * BMXWAIST - 15.745) /
                (1 + exp(0.953 * log(LBXTR) + 0.139 * BMXBMI + 0.718 * log(LBXSGTSI) + 0.053 * BMXWAIST - 15.745))) * 100,
    
    ##### 1.2 定义代谢风险因素 (完全保留你原有的定义) #####
    metabolic_risk_obesity = ifelse(BMXBMI >= 25, 1, 0),
    diab_diag_self = ifelse(DIQ010 == 1, 1, 0),
    diab_hba1c = ifelse(HbA1c >= 6.5, 1, 0),
    diab_fbg = ifelse(LBXGLU >= 126, 1, 0),
    diab_med = ifelse(DIQ070 == 1, 1, 0),
    DM_final = ifelse(diab_diag_self == 1 | diab_hba1c == 1 | diab_fbg == 1 | diab_med == 1, 1, 0),
    metabolic_risk_diabetes = DM_final,
    systolic_bp_avg = case_when(
      cycle %in% c("1999-2000", "2001-2002") ~ BPXSAR,
      TRUE ~ (BPXSY1 + BPXSY2 + BPXSY3 + BPXSY4) / 4
    ),
    diastolic_bp_avg = case_when(
      cycle %in% c("1999-2000", "2001-2002") ~ BPXDAR,
      TRUE ~ (BPXDI1 + BPXDI2 + BPXDI3 + BPXDI4) / 4
    ),
    metabolic_risk_hypertension = ifelse(BPQ020 == 1 | systolic_bp_avg >= 130 | diastolic_bp_avg >= 85, 1, 0),
    metabolic_risk_dyslipidemia = ifelse(BPQ090D == 1 | LBXTR >= 150 | LBDHDD < 40, 1, 0),
    metabolic_any = ifelse(metabolic_risk_obesity == 1 | metabolic_risk_diabetes == 1 | 
                             metabolic_risk_hypertension == 1 | metabolic_risk_dyslipidemia == 1, 1, 0),
    
    ##### 1.3 定义MASLD (完全保留你原有的定义) #####
    masld = ifelse(US_FLI >= 30 & metabolic_any == 1, 1, 0),
    
    ##### 1.4 定义本研究的核心暴露变量 (CTI及其衍生指标，替换原来的SHR/TyG-BMI) #####
    # CTI = 0.412 * ln(CRP) + ln(TG * FBG) / 2
    # 注意：你已统一CRP变量名为CRP，TG为LBXTR，FBG为LBXGLU
    CTI = 0.412 * log(CRP) + log(TG * FBG) / 2,
    CTI_BMI  = CTI * BMXBMI,
    CTI_WC   = CTI * BMXWAIST,
    CTI_WHtR = CTI * (BMXWAIST / BMXHT),
    
    ##### 1.5 定义生存结局变量 (修改心血管死亡定义，加入Cerebrovascular_diseases) #####
    survival_status = mortstat,
    survival_time_months = permth_exm,
    survival_time_years = survival_time_months / 12,
    # 全因死亡率
    all_cause_mortality = ifelse(survival_status == 1, 1, 0),
    # 心血管疾病死亡率 (心脏病 + 脑血管病，严格按你death表转换的变量)
    cvd_mortality = case_when(
      survival_status == 1 & (Diseases_of_heart == 1 | Cerebrovascular_diseases == 1) ~ 1,
      survival_status == 0 ~ 0,
      survival_status == 1 & (Diseases_of_heart == 0 & Cerebrovascular_diseases == 0) ~ 0,
      TRUE ~ NA_real_),
    # 计算其他变量
    # 计算eGFR
    eGFR = calc_egfr(RIDAGEYR, ifelse(RIAGENDR == 1, "Male", "Female"), LBXSCR),
    
    # 计算FIB-4
    FIB4 = (RIDAGEYR * LBXSASSI) / (LBXPLTSI * sqrt(LBXSATSI)),
    
    # 计算HSI (Hepatic Steatosis Index, 用于敏感性分析)
    HSI = 8 * (LBXSATSI/40) + (BMXBMI/100 * ifelse(RIAGENDR == 1, 1, 0)) + 
      (ifelse(DIQ010 == 1, 2, 0)) + (ifelse(DIQ010 == 2, 0, 0)),
    
    # 计算VAI (Visceral Adiposity Index, 用于敏感性分析)
    VAI_male = (BMXWAIST/(39.68 + 1.88*BMXBMI)) * (LBXTR/1.03) * (1.31/LBDHDD),
    VAI_female = (BMXWAIST/(36.58 + 1.89*BMXBMI)) * (LBXTR/0.81) * (1.52/LBDHDD),
    VAI = ifelse(RIAGENDR == 1, VAI_male, VAI_female)
  )

cat("✅ 核心变量定义完成 (CTI衍生指标替换，心血管死亡包含脑血管病)。\n")
cat(sprintf("  初步计算US-FLI ≥ 30的人数: %d\n", sum(data$US_FLI >= 30, na.rm = TRUE)))
cat(sprintf("  至少一项代谢风险(metabolic_any)人数: %d\n", sum(data$metabolic_any == 1, na.rm = TRUE)))
cat(sprintf("  确诊MASLD (masld==1) 人数: %d\n", sum(data$masld == 1, na.rm = TRUE)))

###############################################################################
###############################################################################
# 第二步：纳排流程（修正版，参照SHR/TyG研究的逻辑）
###############################################################################

cat("\n=== 开始纳排（逐步显示人数）===\n")

n_total <- nrow(data)
cat(sprintf("初始总人数: %d\n", n_total))

# 1. 年龄 >= 20岁
step1 <- data %>% filter(RIDAGEYR >= 20)
cat(sprintf("Step1 - 年龄>=20岁: %d (排除 %d)\n", nrow(step1), n_total - nrow(step1)))

# 2. 排除孕妇 (RIDEXPRG == 1)
step2 <- step1 %>% filter(is.na(RIDEXPRG) | RIDEXPRG != 1)
cat(sprintf("Step2 - 排除孕妇: %d (排除 %d)\n", nrow(step2), nrow(step1) - nrow(step2)))

# 3. 排除竞争性肝病（大量饮酒、病毒性肝炎、其他肝病）
step3 <- step2 %>%
  filter(heavy_drinker != 1 | is.na(heavy_drinker)) %>%
  filter(viral_hepatitis != 1 | is.na(viral_hepatitis)) %>%
  filter(other_liver_disease != 1 | is.na(other_liver_disease))
cat(sprintf("Step3 - 排除竞争性肝病: %d (排除 %d)\n", nrow(step3), nrow(step2) - nrow(step3)))
saveRDS(step3, "NHANES_step3_after_liver_excl.rds")
# 4. 纳入MASLD患者 (masld == 1)
step4 <- step3 %>% filter(masld == 1)
cat(sprintf("Step4 - 纳入MASLD患者: %d (排除 %d)\n", nrow(step4), nrow(step3) - nrow(step4)))

# 5. 可进入死亡随访 (eligstat == 1)
step5 <- step4 %>% filter(eligstat == 1)
cat(sprintf("Step5 - 可进入死亡随访: %d (排除 %d)\n", nrow(step5), nrow(step4) - nrow(step5)))

# 6. 排除CTI必需变量缺失 (CRP, LBXTR, LBXGLU, BMXBMI, BMXWAIST, BMXHT)
step6 <- step5 %>% filter(complete.cases(CRP, LBXTR, LBXGLU, BMXBMI, BMXWAIST, BMXHT))
cat(sprintf("Step6 - 排除CTI变量缺失: %d (排除 %d)\n", nrow(step6), nrow(step5) - nrow(step6)))

# 7. 排除结局变量缺失 (mortstat, permth_exm)
step7 <- step6 %>% filter(!is.na(mortstat), !is.na(permth_exm))
cat(sprintf("Step7 - 排除结局缺失: %d (排除 %d)\n", nrow(step7), nrow(step6) - nrow(step7)))

cohort <- step7
cat(sprintf("\n✅ 最终cohort人数: %d\n", nrow(cohort)))
cat(sprintf("全因死亡事件数: %d (%.1f%%)\n",
            sum(cohort$all_cause_mortality == 1),
            mean(cohort$all_cause_mortality == 1, na.rm = TRUE) * 100))
cat(sprintf("心血管死亡事件数: %d (%.1f%%)\n",
            sum(cohort$cvd_mortality == 1),
            mean(cohort$cvd_mortality == 1, na.rm = TRUE) * 100))
cat(sprintf("中位随访时间: %.1f 月\n", median(cohort$survival_time_months, na.rm = TRUE)))
