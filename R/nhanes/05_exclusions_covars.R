# ============================================================================
# 05_exclusions_covars.R
# Role:    Case definition
# Content: alcohol, viral hepatitis, other liver disease, pregnancy exclusions
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


########3.6 大量饮酒者定义 #####
# 定义大量饮酒者
data <- data %>%
  mutate(
    # 计算每日酒精摄入量（克）
    alcohol_intake_g = ALQ130 * 14,
    
    # 判断是否为大量饮酒者
    heavy_drinker = case_when(
      RIAGENDR == 1 & alcohol_intake_g >= 30 ~ 1, # 男性≥30克/天
      RIAGENDR == 2 & alcohol_intake_g >= 20 ~ 1, # 女性≥20克/天
      TRUE ~ 0 # 否则为0
    ),
    
    # 创建大量饮酒者标签
    heavy_drinker_label = ifelse(heavy_drinker == 1, "Yes", "No")
  )

# 检查大量饮酒者的患病率
heavy_drinker_summary <- data %>%
  summarise(
    total = n(),
    heavy_drinker_cases = sum(heavy_drinker, na.rm = TRUE),
    heavy_drinker_prevalence = mean(heavy_drinker, na.rm = TRUE) * 100,
    mean_alcohol_intake = mean(alcohol_intake_g, na.rm = TRUE)
  )

print(heavy_drinker_summary)

# 按性别查看大量饮酒者分布
heavy_drinker_by_gender <- data %>%
  group_by(RIAGENDR) %>%
  summarise(
    n = n(),
    heavy_drinker_cases = sum(heavy_drinker, na.rm = TRUE),
    heavy_drinker_prevalence = mean(heavy_drinker, na.rm = TRUE) * 100,
    mean_alcohol_intake = mean(alcohol_intake_g, na.rm = TRUE)
  )

print(heavy_drinker_by_gender)
#####3.7 定义病毒性肝炎 ####
# 定义有无病毒性肝炎
data <- data %>%
  mutate(
    # 将肝炎检测结果转换为二分类变量（阳性=1，其他=0）
    hepatitis_B = ifelse(LBDHBG == 1, 1, 0), # 乙肝表面抗原阳性
    hepatitis_C_ab = ifelse(LBDHCV == 1 | LBDHCI == 1, 1, 0), # 丙肝抗体阳性
    hepatitis_C_rna = ifelse(LBXHCR == 1, 1, 0), # 丙肝RNA阳性
    
    # 判断是否为病毒性肝炎（任一指标阳性）
    viral_hepatitis = ifelse(
      hepatitis_B == 1 | hepatitis_C_ab == 1 | hepatitis_C_rna == 1,
      1, 0
    ),
    
    # 创建病毒性肝炎标签
    viral_hepatitis_label = ifelse(viral_hepatitis == 1, "Yes", "No")
  )
#####3.8 定义其他肝病 #####
data <- data %>%
  mutate(
    non_alc_viral_liver = ifelse(MCQ160L == 1, 1, 0),
    
    # 直接计算liver_cancer，不创建临时变量
    liver_cancer = case_when(
      # 1999-2016年
      cycle %in% c("1999-2000", "2001-2002", "2003-2004", "2005-2006", 
                   "2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016") &
        (MCQ230A == 22 | MCQ230B == 22 | MCQ230C == 22 | MCQ230D == 22) ~ 1,
      # 2017-2018年
      cycle %in% c("2017-2018") &
        (MCQ230A == 22 | MCQ230B == 22 | MCQ230C == 22) ~ 1,
      TRUE ~ 0
    ),
    
    other_liver_disease = ifelse(non_alc_viral_liver == 1 | liver_cancer == 1, 1, 0),
    other_liver_disease_label = ifelse(other_liver_disease == 1, "Yes", "No")
  )
#####3.9.1 教育水平分层 ####
# 对教育水平进行分层
data <- data %>%
  mutate(
    # 将7(Refused)和9(Don't know)设为NA
    DMDEDUC2_clean = ifelse(DMDEDUC2 %in% c(7, 9), NA, DMDEDUC2),
    
    # 创建教育水平分层
    education_level = case_when(
      DMDEDUC2_clean %in% c(1, 2, 3) ~ "≤High school",      # 高中及以下
      DMDEDUC2_clean == 4 ~ "college",                      # 大学/大专
      DMDEDUC2_clean == 5 ~ ">college",                     # 大学以上
      TRUE ~ NA_character_                                  # 其他情况设为NA
    ),
    
    # 确保教育水平为有序因子
    education_level = factor(education_level, 
                             levels = c("≤High school", "college", ">college"),
                             ordered = TRUE)
  )
######3.9.2 家庭贫困收入比（PIR）分层#####
# 对PIR进行分层
data <- data %>%
  mutate(
    # 创建PIR分层
    pir_level = case_when(
      INDFMPIR < 1.3 ~ "<1.3",          # 低贫困收入比
      INDFMPIR >= 1.3 & INDFMPIR <= 3.5 ~ "1.3-3.5",  # 中等贫困收入比
      INDFMPIR > 3.5 ~ ">3.5",          # 高贫困收入比
      TRUE ~ NA_character_              # 缺失值设为NA
    ),
    
    # 确保PIR分层为有序因子
    pir_level = factor(pir_level, 
                       levels = c("<1.3", "1.3-3.5", ">3.5"),
                       ordered = TRUE)
  )
######3.9.3婚姻状况分层 #######
# 对婚姻状况进行分层（已处理缺失值）
data <- data %>%
  mutate(
    # 创建婚姻状况分层
    marital_status = case_when(
      DMDMARTL == 1 ~ "Married",          # 已婚
      DMDMARTL %in% c(2, 3, 4, 5, 6) ~ "Not married",  # 非已婚
      TRUE ~ NA_character_                # 其他情况设为NA（包括已处理的77和99）
    ),
    
    # 确保婚姻状况为因子
    marital_status = factor(marital_status, 
                            levels = c("Not married", "Married"))
  )
#####3.9.4吸烟状况分层 #####
# 对吸烟状况进行分层
data <- data %>%
  mutate(
    smoking_status = case_when(
      # 不吸烟者：SMQ020 == 2
      SMQ020 == 2 ~ "Never Smoker",
      
      # 以前吸烟者：SMQ020 == 1 且 SMQ040 == 3
      SMQ020 == 1 & SMQ040 == 3 ~ "Former Smoker",
      
      # 当前吸烟者：SMQ020 == 1 且 SMQ040 %in% c(1, 2)
      SMQ020 == 1 & SMQ040 %in% c(1, 2) ~ "Current Smoker",
      
      # 其他情况设为NA（包括已处理的7和9）
      TRUE ~ NA_character_
    ),
    
    # 将吸烟状况转换为有序因子
    smoking_status = factor(
      smoking_status,
      levels = c("Never Smoker", "Former Smoker", "Current Smoker"),
      ordered = FALSE
    )
  )
######3.9.5 饮酒状况分层#######
# 对饮酒状况进行分层
data <- data %>%
  mutate(
    drinking_status = case_when(
      # 1999-2016年的判断逻辑
      cycle %in% c("1999-2000", "2001-2002", "2003-2004", "2005-2006",
                   "2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016") ~ 
        case_when(
          # 从不饮酒：ALQ110 = 2 (否)
          ALQ110 == 2 ~ "Never",
          
          # 曾经饮酒：ALQ110 = 1 (是) 且 ALQ120Q = 0 (过去12个月未饮酒)
          ALQ110 == 1 & ALQ120Q == 0 ~ "Former",
          
          # 当前饮酒：ALQ110 = 1 (是) 且 ALQ120Q > 0 (过去12个月有饮酒)
          ALQ110 == 1 & ALQ120Q > 0 ~ "Current",
          
          # 其他情况设为NA
          TRUE ~ NA_character_
        ),
      
      # 2017-2018年的判断逻辑
      cycle %in% c("2017-2018") ~ 
        case_when(
          # 从不饮酒：ALQ111 = 2 (否)
          ALQ111 == 2 ~ "Never",
          
          # 曾经饮酒：ALQ111 = 1 (是) 且 ALQ121 = 0 (过去12个月未饮酒)
          ALQ111 == 1 & ALQ121 == 0 ~ "Former",
          
          # 当前饮酒：ALQ111 = 1 (是) 且 ALQ121 > 0 (过去12个月有饮酒)
          ALQ111 == 1 & ALQ121 > 0 ~ "Current",
          
          # 其他情况设为NA
          TRUE ~ NA_character_
        ),
      
      # 其他周期设为NA
      TRUE ~ NA_character_
    ),
    
    # 将饮酒状况转换为有序因子
    drinking_status = factor(
      drinking_status,
      levels = c("Never", "Former", "Current"),
      ordered = FALSE
    )
  )
#######3.9.7 心血管疾病史 ######
# 定义有无心血管疾病史
data <- data %>%
  mutate(
    # 检查每个心血管疾病变量是否为1（是）
    cvd_hist = case_when(
      # 如果MCQ160B, MCQ160C, MCQ160D, MCQ160E, MCQ160F中至少一个等于1
      MCQ160B == 1 | MCQ160C == 1 | MCQ160D == 1 | MCQ160E == 1 | MCQ160F == 1 ~ 1,
      
      # 如果所有变量都不是1，但有有效值（等于2表示"否"）
      MCQ160B %in% c(1, 2) & MCQ160C %in% c(1, 2) & MCQ160D %in% c(1, 2) & 
        MCQ160E %in% c(1, 2) & MCQ160F %in% c(1, 2) ~ 0,
      
      # 其他情况设为NA（有缺失值）
      TRUE ~ NA_real_
    ),
    
    # 创建心血管疾病史的标签变量
    cvd_hist_label = case_when(
      cvd_hist == 1 ~ "Yes",
      cvd_hist == 0 ~ "No",
      TRUE ~ "Missing/Unknown"
    ),
    
    # 将标签转换为因子
    cvd_hist_label = factor(cvd_hist_label, levels = c("No", "Yes", "Missing/Unknown"))
  )

######3.9.8 糖尿病史 (修改定义：自我报告或HbA1c≥6.5%或空腹血糖≥7.0 mmol/L) ######

# 定义有无糖尿病史
data <- data %>%
  mutate(
    # 判断糖尿病史 - 新定义：自我报告或HbA1c≥6.5%或空腹血糖≥7.0 mmol/L
    diabetes_hist = case_when(
      # 自我报告有糖尿病
      DIQ010 == 1 ~ 1,
      
      # 糖化血红蛋白(HbA1c) ≥ 6.5%
      HbA1c >= 6.5 ~ 1,
      
      # 空腹血糖 ≥ 7.0 mmol/L (126 mg/dL)
      # 注意：NHANES中空腹血糖单位是mg/dL，7.0 mmol/L = 126 mg/dL
      LBXGLU >= 126 ~ 1,
      
      # 自我报告没有糖尿病且实验室指标正常
      DIQ010 == 2 & HbA1c < 6.5 & LBXGLU < 126 ~ 0,
      
      # 其他情况设为NA（包括已处理的7和9）
      TRUE ~ NA_real_
    ),
    
    # 创建糖尿病史的标签变量
    diabetes_hist_label = case_when(
      diabetes_hist == 1 ~ "Yes",
      diabetes_hist == 0 ~ "No",
      TRUE ~ "Missing/Unknown"
    ),
    
    # 将标签转换为因子
    diabetes_hist_label = factor(diabetes_hist_label, levels = c("No", "Yes", "Missing/Unknown"))
  )

######3.9.9 高血压史 (修改定义：自我报告或测量血压≥140/90) ######

# 定义有无高血压史
data <- data %>%
  mutate(
    # 判断高血压史 - 新定义：自我报告或测量血压≥140/90
    hypertension_hist = case_when(
      # 自我报告有高血压
      BPQ020 == 1 ~ 1,
      
      # 测量血压达到高血压标准：收缩压≥140或舒张压≥90
      systolic_bp >= 140 | diastolic_bp >= 90 ~ 1,
      
      # 自我报告没有高血压且测量血压正常
      BPQ020 == 2 & systolic_bp < 140 & diastolic_bp < 90 ~ 0,
      
      # 其他情况设为NA（包括已处理的7和9）
      TRUE ~ NA_real_
    ),
    
    # 创建高血压史的标签变量
    hypertension_hist_label = case_when(
      hypertension_hist == 1 ~ "Yes",
      hypertension_hist == 0 ~ "No",
      TRUE ~ "Missing/Unknown"
    ),
    
    # 将标签转换为因子
    hypertension_hist_label = factor(hypertension_hist_label, levels = c("No", "Yes", "Missing/Unknown"))
  )

######3.9.10 高脂血症 (修改定义：自我报告或测量LDL≥130 mg/dL) ######

# 定义有无高脂血症史
data <- data %>%
  mutate(
    # 判断高脂血症史 - 新定义：自我报告或测量LDL≥130 mg/dL
    dyslipidemia_hist = case_when(
      # 自我报告有高脂血症（被建议服用降脂药）
      BPQ090D == 1 ~ 1,
      
      # 测量LDL胆固醇≥130 mg/dL
      LBDLDL >= 130 ~ 1,
      
      # 自我报告没有高脂血症且测量LDL正常
      BPQ090D == 2 & LBDLDL < 130 ~ 0,
      
      # 其他情况设为NA（包括已处理的7和9）
      TRUE ~ NA_real_
    ),
    
    # 创建高脂血症史的标签变量
    dyslipidemia_hist_label = case_when(
      dyslipidemia_hist == 1 ~ "Yes",
      dyslipidemia_hist == 0 ~ "No",
      TRUE ~ "Missing/Unknown"
    ),
    
    # 将标签转换为因子
    dyslipidemia_hist_label = factor(dyslipidemia_hist_label, levels = c("No", "Yes", "Missing/Unknown"))
  )

########3.9.14 总胆固醇合并 #########
# 合并总胆固醇值
data <- data %>%
  mutate(
    # 创建统一的总胆固醇变量
    total_cholesterol = case_when(
      # 1999-2000年：使用LBXSCH
      cycle == "1999-2000" ~ LBXSCH,
      
      # 2001-2018年：使用LBXTC
      cycle %in% c("2001-2002", "2003-2004", "2005-2006", "2007-2008", 
                   "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018") ~ LBXTC,
      
      # 其他情况设为NA
      TRUE ~ NA_real_
    )
  )
#######3.9.15 空腹胰岛素合并 #########
# 合并空腹胰岛素值
data <- data %>%
  mutate(
    # 创建统一的空腹胰岛素变量
    fasting_insulin = case_when(
      # 1999-2002年：使用LBXINSI
      cycle %in% c("1999-2000", "2001-2002") ~ LBXINSI,
      
      # 2003-2018年：使用LBDINSI
      cycle %in% c("2003-2004", "2005-2006", "2007-2008", "2009-2010", 
                   "2011-2012", "2013-2014", "2015-2016", "2017-2018") ~ LBDINSI,
      
      # 其他情况设为NA
      TRUE ~ NA_real_
    )
  )
#######3.9.16 CRP合并#########
#合并CRP值（统一单位为 mg/L）
data <- data %>%
  mutate(
    #创建统一的CRP变量
    CRP = case_when(
      # 1999-2014 周期：LBXCRP 为 mg/dL，乘以10转为 mg/L
      cycle %in% c("1999-2000","2001-2002","2003-2004","2005-2006",
                   "2007-2008","2009-2010","2011-2012","2013-2014") ~ LBXCRP * 10,
      # 2015-2018 周期：LBXHSCRP 已是 mg/L，直接沿用
      cycle %in% c("2015-2016","2017-2018") ~ LBXHSCRP,
      # 其他情况设为NA
      TRUE ~ NA_real_
    )
  )
#######3.9.16 TG合并 #########
data <- data %>%
  mutate(
    # 创建统一的CRP变量
    TG = case_when(
      
      cycle %in% c("1999-2000", "2001-2002","2003-2004", "2005-2006", "2007-2008", "2009-2010", 
                   "2011-2012", "2015-2016","2017-2018") ~ LBXTR,
      
      # 其他情况设为NA
      TRUE ~ NA_real_
    )
  )
#######3.9.16 FBG合并 #########
data <- data %>%
  mutate(
    
    FBG = case_when(
      
      cycle %in% c("1999-2000", "2001-2002","2003-2004", "2005-2006", "2007-2008", "2009-2010", 
                   "2011-2012", "2015-2016","2017-2018") ~ LBXGLU,
      
      # 其他情况设为NA
      TRUE ~ NA_real_
    )
  )
# ========= 新增：统一中介分析所需的生化与炎症细胞变量 =========
data <- data %>%
  mutate(
    # --- 肝功能 ---
    ALP = case_when(
      cycle == "1999-2000" ~ LBXSAPSI,
      cycle == "2001-2002" ~ LBDSAPSI,
      cycle %in% c("2003-2004","2005-2006","2007-2008",
                   "2009-2010","2015-2016","2017-2018") ~ LBXSAPSI,
      TRUE ~ NA_real_
    ),
    AL = LBXSAL,   # 白蛋白，各周期均为 LBXSAL
    STB = case_when(
      cycle == "1999-2000" ~ LBXSTB,
      cycle == "2001-2002" ~ LBDSTB,
      cycle %in% c("2003-2004","2005-2006","2007-2008",
                   "2009-2010","2015-2016","2017-2018") ~ LBXSTB,
      TRUE ~ NA_real_
    ),
    # --- 肾功能 ---
    UA  = LBXSUA,  # 尿酸
    BUN = LBXSBU,  # 尿素氮
    # --- 炎症细胞计数（单位：1000 cells/μL ≡ 10⁹/L，全周期等价，无需转换）---
    WBC        = LBXWBCSI,   # 白细胞
    Neutrophil = LBDNENO,    # 中性粒细胞
    Lymphocyte = LBDLYMNO,   # 淋巴细胞
    Monocyte   = LBDMONO     # 单核细胞
  )

# 标注单位备忘
attributes(data$WBC)$unit <- "1000 cells/μL (10^9/L)"
attributes(data$Neutrophil)$unit <- "1000 cells/μL (10^9/L)"
# ……其余类推
#########3.9.14 肌酐合并#########
# 合并肌酐值
data <- data %>%
  mutate(
    # 创建统一的肌酐变量
    creatinine = case_when(
      # 1999-2000年：使用LBXSCR
      cycle == "1999-2000" ~ LBXSCR,
      
      # 2001-2002年：使用LBDSCR
      cycle == "2001-2002" ~ LBDSCR,
      
      # 2003-2018年：使用LBXSCR
      cycle %in% c("2003-2004", "2005-2006", "2007-2008", "2009-2010", 
                   "2011-2012", "2013-2014", "2015-2016", "2017-2018") ~ LBXSCR,
      
      # 其他情况设为NA
      TRUE ~ NA_real_
    )
  )
