# ============================================================================
# 03_casedef_winsor.R
# Role:    Case definition / Index construction
# Content: TyG-WC 775/570 + >=1 CMRF; 1%/99% winsorisation; 12 indices
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


# =========== 离群值缩尾处理（1%~99%）===========
winsorize <- function(x, probs = c(0.01, 0.99)) {
  limits <- quantile(x, probs, na.rm = TRUE)
  x[x < limits[1]] <- limits[1]
  x[x > limits[2]] <- limits[2]
  return(x)
}

# 对构成 CTI 的原始变量进行缩尾（覆盖原列）
charls$crp  <- winsorize(charls$crp)
charls$triglycerides  <- winsorize(charls$triglycerides)
charls$glucose <- winsorize(charls$glucose)
charls$height<-winsorize(charls$height)
# 同时对 BMI 和 腰围 缩尾（预防 cti_bmi / cti_wc 异常）
charls$bmi   <- winsorize(charls$bmi)
charls$waist <- winsorize(charls$waist)

cat("✓ CHARLS 原始变量缩尾完成，后续 CTI 系列指标将基于干净数据。\n")
#=========================================================================
# 九、重新计算派生变量（基于插补后的原始变量 —— CHARLS 真实列名版）
#=========================================================================
# ========== 基于插补结果重新派生二分类变量 ==========
# ========== 基于插补结果重新派生二分类变量 ==========
charls <- charls %>%
  mutate(
    # 1. income_level 来自插补后的 total_consumption
    income_level = factor(
      ifelse(total_consumption <= quantile(total_consumption, 0.4, na.rm = TRUE),
             "Low", "High"),
      levels = c("Low", "High")
    ),
    
    # 2. smoke_yn: Never -> No; Former / Current -> Yes
    smoke_yn = factor(
      case_when(
        smoke_status == "Never"                ~ "No",
        smoke_status %in% c("Former", "Current") ~ "Yes",
        TRUE ~ NA_character_
      ),
      levels = c("No", "Yes")
    ),
    
    # 3. drink_yn: 优先用 drink_last_year（插补后满），其次用 drink_status
    drink_yn = factor(
      case_when(
        drink_last_year == 1 ~ "Yes",   # 去年饮酒
        drink_last_year %in% c(2,3) ~ "No",   # 去年没喝/已戒
        
        TRUE ~ NA_character_
      ),
      levels = c("No", "Yes")
    )
  )

# ===================================================
charls <- charls %>%
  mutate(
    #----- 0. 对数域保护（防止 ≤0） -----
    triglycerides = ifelse(triglycerides <= 0, 0.001, as.numeric(triglycerides)),
    glucose       = ifelse(glucose <= 0, 0.001, as.numeric(glucose)),
    crp           = ifelse(crp <= 0, 0.001, as.numeric(crp)),
    
    #----- 9.1 TyG 及其衍生 -----
    TyG = log(triglycerides * glucose / 2),
    TyG_WC = TyG * waist,
    TyG_BMI = TyG * bmi,
    whtr = waist / (height * 100),   # 腰高比：waist(cm) / height(cm)，height*100=cm
    TyG_WHtR = TyG * whtr,
    
    #----- 9.2 CTI及其衍生(earlier specification (v1, three-log form))-----
    CTI = 0.412 * log(crp) + log(triglycerides * glucose) / 2,
    cti_wc = CTI * waist,
    cti_bmi = CTI * bmi,
    cti_whtr = CTI * whtr,
    
    #----- 9.3 MASLD 标记（性别特异 TyG-WC 切点） -----
    # gender = 1 视为男性（与the analyst之前代码逻辑一致）
    MASLD = ifelse(gender == 1,
                   TyG_WC >= 775,   # 男性
                   TyG_WC >= 570),  # 女性
    masld_patient = MASLD,   # 覆盖原已存在的列
    
    #----- 9.4 VAI（敏感性分析，CHARLS 文献明确要求） -----
    VAI = case_when(
      gender == "Female" ~ (waist / (39.68 + 1.88 * bmi)) * (triglycerides / 1.03) * (1.28 / hdl),
      gender == "Male" ~ (waist / (36.58 + 1.38 * bmi)) * (triglycerides / 0.81) * (1.52 / hdl),
      TRUE ~ NA_real_
    ),
    
    #----- 9.5 旧列名同步（保证先前脚本不崩） -----
    `TYG-BMI` = TyG_BMI,   # 原数据里有带连字符的列
    cti       = CTI,       # 若原列叫 cti，确保更新
  )
# ============ 九、CTI 及全部12个衍生指标（CHARLS 单位修正版）============
charls <- charls %>%
  mutate(
    # ---- 对数域保护 ----
    triglycerides = ifelse(triglycerides <= 0, 0.001, as.numeric(triglycerides)),
    glucose      = ifelse(glucose      <= 0, 0.001, as.numeric(glucose)),
    crp          = ifelse(crp          <= 0, 0.001, as.numeric(crp)),
    
    # ---- 单位转换（供 LAP/VAI/CVAI 用）----
    TG_mmol   = triglycerides / 88.54,   # mg/dL -> mmol/L
    HDL_mmol  = hdl        / 38.67,   # mg/dL -> mmol/L
    waist_m   = waist / 100,            # cm -> m（供 ABSI/BRI）
    height_cm = height * 100,           # m  -> cm（供 WHtR/RFM）
    
    # ---- (1) 核心 CTI（原文公式）----
    CTI = 0.412 * log(crp) + log(triglycerides * glucose) / 2,
    
    # ---- (4-5) 基础体形指标 ----
    BMI  = weight / (height^2),
    WHtR = waist / height_cm,                              # WC(cm)/Ht(cm)
    ABSI = waist_m / (BMI^(2/3) * height^(1/2)),         # WC(m)/(BMI^(2/3)*Ht(m)^0.5)
    
    # ---- (7) RFM: 64-20*(H/WC)+12*gender；男=0,女=1 ----
    RFM = 64 - 20 * (height_cm / waist) + 12 * (gender == "Female" | gender == 2),
    
    # ---- (8) BRI ----
    BRI = 364.2 - 365.5 * sqrt(1 - (waist_m / (2*pi))^2 / (0.5*height)^2),
    
    # ---- (9) LAP: TG 用 mmol/L ----
    LAP = ifelse(gender == "Male" | gender == 1,
                 (waist - 102) * TG_mmol,
                 (waist -  65) * TG_mmol),
    
    # ---- (10) VAI ----
    VAI = ifelse(gender == "Male" | gender == 1,
                 (waist / (39.68 + 1.88 * BMI)) * (TG_mmol / 1.03) * (1.31 / HDL_mmol),
                 (waist / (36.58 + 1.89 * BMI)) * (TG_mmol / 0.81) * (1.52 / HDL_mmol)),
    
    # ---- (11) BFP ----
    BFP = 1.20 * BMI + 0.23 * age - 10.8 * (gender == "Male" | gender == 1) - 5.4,
    
    # ---- (12) CVAI ----
    CVAI = ifelse(gender == "Male" | gender == 1,
                  -267.93 + 0.68*age + 0.03*BMI + 4.00*waist + 22.00*log10(TG_mmol) - 16.32*HDL_mmol,
                  -187.32 + 1.71*age + 4.23*BMI + 1.12*waist + 39.76*log10(TG_mmol) - 11.66*HDL_mmol),
    
    # ---- (13) WWI ----
    WWI = waist / sqrt(weight)
  ) %>%
  # ---- (3) CTI × 各衍生 ----
mutate(
  CTI_BMI  = CTI * BMI,
  CTI_WC   = CTI * waist,        # WC 用 cm（与原文一致）
  CTI_WHtR = CTI * WHtR,
  CTI_ABSI = CTI * ABSI,
  CTI_RFM  = CTI * RFM,
  CTI_BRI  = CTI * BRI,
  CTI_LAP  = CTI * LAP,
  CTI_VAI  = CTI * VAI,
  CTI_BFP  = CTI * BFP,
  CTI_CVAI = CTI * CVAI,
  CTI_WWI  = CTI * WWI
)

# 同步小写别名（兼容你旧脚本里 cti / cti_bmi 等写法）
charls <- charls %>%
  mutate(
    cti      = CTI,
    cti_bmi  = CTI_BMI,
    cti_wc   = CTI_WC,
    cti_whtr = CTI_WHtR
  )

# 核对
print(summary(charls[c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
                       "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")]))
# ============ 12 个指标的标准化 + 四分位 ============
exposures_all <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR",
                   "CTI_ABSI","CTI_RFM","CTI_BRI","CTI_LAP",
                   "CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")

dat <- charls %>%
  mutate(
    surv_time = fu_time,
    death     = ifelse(surv_status == "Non_survivors", 1, 0),
    gender_f  = gender,
    residence = factor(residence),
    edu_bin   = factor(edu_bin, levels = c("<=High school", ">High school")),
    smoke_yn  = factor(smoke_yn, levels = c("No","Yes")),
    drink_yn  = factor(drink_yn, levels = c("No","Yes")),
    hyperten  = as.numeric(hyperten),
    diabetes  = as.numeric(diabetes),
    dyslipid  = as.numeric(dyslipid)
  ) %>%
  filter(!is.na(surv_time), !is.na(death)) %>%
  # ---- 标准化（per 1-SD）----
mutate(across(all_of(exposures_all),
              ~ (. - mean(., na.rm=TRUE)) / sd(., na.rm=TRUE),
              .names = "{.col}_sd")) %>%
  # ---- 四分位因子 ----
mutate(across(all_of(exposures_all),
              ~ factor(paste0("Q", ntile(., 4)), levels = paste0("Q",1:4)),
              .names = "{.col}_q"))

# 核对
sapply(paste0(exposures_all, "_sd"), function(v) v %in% names(dat))
sapply(paste0(exposures_all, "_q"),  function(v) v %in% names(dat))

