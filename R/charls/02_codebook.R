# ============================================================================
# 02_codebook.R
# Role:    Data import
# Content: 91 raw-column to analytic-name mappings
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


# ========== 0. 载包 ==========
library(dplyr)
library(Hmisc)

# ========== 1. 基数据 ==========
# `charls` is supplied by R/charls/01_raw_data_build.R (no in-memory object)

# ========== 2. 精确重命名（对照the analyst给的 colnames 逐个写） ==========
# ---- 人口学 / 中文列 ----
names(charls)[names(charls) == "ID"] <- "id"
names(charls)[names(charls) == "曾经喝酒"] <- "ever_drink"
names(charls)[names(charls) == "去年喝酒"] <- "past_year_drink"
names(charls)[names(charls) == "曾经吸烟"] <- "ever_smoke"
names(charls)[names(charls) == "现在吸烟"] <- "curr_smoke"
names(charls)[names(charls) == "满足MASLD的第一条件"] <- "masld_cond1"
names(charls)[names(charls) == "满足第二条件"] <- "masld_cond2"
names(charls)[names(charls) == "MASLD患者"] <- "masld_patient"
names(charls)[names(charls) == "教育分类1"] <- "edu_cat1"
names(charls)[names(charls) == "教育分类2"] <- "edu_cat2"
names(charls)[names(charls) == "婚姻状态"] <- "marital_status"
names(charls)[names(charls) == "身高"] <- "height"
names(charls)[names(charls) == "体重"] <- "weight"
names(charls)[names(charls) == "疾病史"] <- "disease_hist"
names(charls)[names(charls) == "用药史"] <- "med_hist"
names(charls)[names(charls) == "总体家庭消费"] <- "total_consumption"
names(charls)[names(charls) == "血压及生化指标"] <- "bp_biochem"
names(charls)[names(charls) == "平均收缩压"] <- "sbp_mean"
names(charls)[names(charls) == "平均舒张压"] <- "dbp_mean"
names(charls)[names(charls) == "死亡年份"] <- "death_year"
names(charls)[names(charls) == "死亡月份"] <- "death_month"
names(charls)[names(charls) == "Matching result from merge"] <- "match_result"

# ---- 生化指标（注意大小写！） ----
names(charls)[names(charls) == "Glucose"] <- "glucose"
names(charls)[names(charls) == "Triglycerides"] <- "triglycerides"
names(charls)[names(charls) == "C-Reactive Protein"] <- "crp"
names(charls)[names(charls) == "Creatinine"] <- "creatinine"
names(charls)[names(charls) == "White Blood Cell in Thousands"] <- "wbc"
names(charls)[names(charls) == "Blood Urea Nitrogen (BUN) (mg/dl)"] <- "bun"
names(charls)[names(charls) == "Total Cholesterol"] <- "tot_chol"
names(charls)[names(charls) == "Hdl Cholesterol"] <- "hdl"
names(charls)[names(charls) == "Ldl Cholesterol"] <- "ldl"
names(charls)[names(charls) == "Glycated Hemoglobin"] <- "hba1c"
names(charls)[names(charls) == "Uric Acid"] <- "uric_acid"
names(charls)[names(charls) == "Cystatin C"] <- "cystatin_c"
names(charls)[names(charls) == "h1rural:w1 lives in rural or urban"] <- "residence"

# ---- 血压测量 ----
names(charls)[names(charls) == "r1systo1:w1 r blood pressure measure (systolic) 1"] <- "sbp1"
names(charls)[names(charls) == "r1systo2:w1 r blood pressure measure (systolic) 2"] <- "sbp2"
names(charls)[names(charls) == "r1systo3:w1 r blood pressure measure (systolic) 3"] <- "sbp3"
names(charls)[names(charls) == "r1systo:w1 r average blood pressure measure (systolic) 2 & 3"] <- "sbp_avg23"
names(charls)[names(charls) == "r1diasto1:w1 r blood pressure measure (diastolic) 1"] <- "dbp1"
names(charls)[names(charls) == "r1diasto2:w1 r blood pressure measure (diastolic) 2"] <- "dbp2"
names(charls)[names(charls) == "r1diasto3:w1 r blood pressure measure (diastolic) 3"] <- "dbp3"
names(charls)[names(charls) == "r1diasto:w1 r average blood pressure measure (diastolic) 2 & 3"] <- "dbp_avg23"
names(charls)[names(charls) == "r1bpact30:w1 r did activity last 30 minutes that affects BP"] <- "bp_act30"

# ---- 疾病史 ----
names(charls)[names(charls) == "r1hibpe:w1 r Ever had high blood pressure"] <- "hx_hyper"
names(charls)[names(charls) == "r1diabe:w1 r ever had diabetes"] <- "hx_diab"
names(charls)[names(charls) == "r1cancre:w1 r ever had cancer"] <- "hx_cancer"
names(charls)[names(charls) == "r1lunge:w1 r ever had lung disease"] <- "hx_lung"
names(charls)[names(charls) == "r1hearte:w1 r ever had heart problem"] <- "hx_heart"
names(charls)[names(charls) == "r1stroke:w1 r ever had stroke"] <- "hx_stroke"
names(charls)[names(charls) == "r1psyche:w1 r ever had psych problem"] <- "hx_psych"
names(charls)[names(charls) == "r1arthre:w1 r ever had arthritis"] <- "hx_arthritis"
names(charls)[names(charls) == "r1dyslipe:w1 r ever had dyslipidemia"] <- "hx_dyslipid"
names(charls)[names(charls) == "r1livere:w1 r ever had liver disease"] <- "hx_liver"
names(charls)[names(charls) == "r1kidneye:w1 r ever had kidney disease"] <- "hx_kidney"
names(charls)[names(charls) == "r1digeste:w1 r ever had stomach/digestive disease"] <- "hx_digest"
names(charls)[names(charls) == "r1asthmae:w1 r ever had asthma"] <- "hx_asthma"
names(charls)[names(charls) == "r1memrye:w1 r ever had memory problem"] <- "hx_memory"

# ---- 用药史（修正拼错） ----
names(charls)[names(charls) == "r1rxhibp:w1 r takes modern meds for high blood pressure"] <- "rx_hyper"
names(charls)[names(charls) == "r1rxdiabi:w1 r takes insulin for diabetes"] <- "rx_insulin"
names(charls)[names(charls) == "r1rxdiab:w1 r takes modern meds for diabetes"] <- "rx_diab_modern"
names(charls)[names(charls) == "r1rxdiab_c:w1 r takes any meds for diabetes"] <- "rx_diab_any"
names(charls)[names(charls) == "r1cncrmeds:w1 r takes modern meds for cancer"] <- "rx_cancer_modern"
names(charls)[names(charls) == "r1cncrmeds_c:w1 r takes any meds for cancer"] <- "rx_cancer_any"
names(charls)[names(charls) == "r1cncrchem:w1 r chemotherapy cancer treatment"] <- "rx_chem"
names(charls)[names(charls) == "r1cncrsurg:w1 r surgery cancer treatment"] <- "rx_surg"
names(charls)[names(charls) == "r1cncrradn:w1 r radiation cancer treatment"] <- "rx_rad"
names(charls)[names(charls) == "r1rxlung:w1 r takes modern meds for lung condition"] <- "rx_lung_modern"
names(charls)[names(charls) == "r1rxlung_c:w1 r takes any meds for lung condition"] <- "rx_lung_any"
names(charls)[names(charls) == "r1rxheart:w1 r takes modern meds for heart problems"] <- "rx_heart_modern"
names(charls)[names(charls) == "r1rxheart_c:w1 r takes any meds for heart problems"] <- "rx_heart_any"
names(charls)[names(charls) == "r1rxstrok:w1 r takes modern meds for stroke"] <- "rx_strok_modern"
names(charls)[names(charls) == "r1rxstrok_c:w1 r takes any meds for stroke"] <- "rx_strok_any"
names(charls)[names(charls) == "r1rxpsych:w1 r takes meds for psych condition"] <- "rx_psych"
names(charls)[names(charls) == "r1trpsych:w1 r receives psychological treatment"] <- "rx_psych_treat"   # 正确拼写
names(charls)[names(charls) == "r1rxarthr:w1 r takes modern meds for arthritis"] <- "rx_arthr_modern"
names(charls)[names(charls) == "r1rxarthr_c:w1 r takes any meds for arthritis"] <- "rx_arthr_any"
names(charls)[names(charls) == "r1rxdyslip:w1 r takes modern meds for dyslipidemia"] <- "rx_dyslipid_modern"
names(charls)[names(charls) == "r1rxdyslip_c:w1 r takes any meds for dyslipidemia"] <- "rx_dyslipid_any"
names(charls)[names(charls) == "r1rxliver:w1 r takes modern meds for liver disease"] <- "rx_liver_modern"
names(charls)[names(charls) == "r1rxliver_c:w1 r takes any meds for liver disease"] <- "rx_liver_any"
names(charls)[names(charls) == "r1rxkidney:w1 r takes modern meds for kidney disease"] <- "rx_kidney_modern"
names(charls)[names(charls) == "r1rxkidney_c:w1 r takes any meds for kidney disease"] <- "rx_kidney_any"
names(charls)[names(charls) == "r1rxdigest:w1 r takes modern meds for digestive disease"] <- "rx_digest_modern"
names(charls)[names(charls) == "r1rxdigest_c:w1 r takes any meds for digestive disease"] <- "rx_digest_any"
names(charls)[names(charls) == "r1rxmemry:w1 r takes modern meds for memory problem"] <- "rx_memory_modern"
names(charls)[names(charls) == "r1rxmemry_c:w1 r takes any meds for memory problem"] <- "rx_memory_any"

# ---- 随访状态 ----
names(charls)[names(charls) == "r1iwstat:w1 r interview status"] <- "iwstat_w1"
names(charls)[names(charls) == "r2iwstat:w2 r interview status"] <- "iwstat_w2"
names(charls)[names(charls) == "r3iwstat:w3 r interview status"] <- "iwstat_w3"
names(charls)[names(charls) == "r4iwstat:w4 r interview status"] <- "iwstat_w4"
library(haven)

# 把所有带标签的变量全部转为纯数值（保留原始编码值，如 1/2/3...）
charls <- charls %>%
  mutate(across(where(is.labelled), ~ as.numeric(zap_labels(.))))
charls <- charls %>%
  mutate(
    gender = factor(gender, 
                    levels = c(0, 1), 
                    labels = c("Female", "Male")),
    gender_f = gender   # 以后都用 gender_f 作为因子协变量
  )
