# ============================================================================
# 07_quartiles.R
# Role:    Index construction
# Content: cohort-specific quartiles
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


#### 生成四分位数（后续Cox分类和KM曲线用）####
cohort <- cohort %>%
  mutate(
    CTI_Q   = cut(CTI,   breaks = quantile(CTI,   probs = 0:4/4, na.rm = TRUE),
                  labels = c("Q1","Q2","Q3","Q4"), include.lowest = TRUE),
    CTI_BMI_Q  = cut(CTI_BMI,  breaks = quantile(CTI_BMI,  probs = 0:4/4, na.rm = TRUE),
                     labels = c("Q1","Q2","Q3","Q4"), include.lowest = TRUE),
    CTI_WC_Q   = cut(CTI_WC,   breaks = quantile(CTI_WC,   probs = 0:4/4, na.rm = TRUE),
                     labels = c("Q1","Q2","Q3","Q4"), include.lowest = TRUE),
    CTI_WHtR_Q = cut(CTI_WHtR, breaks = quantile(CTI_WHtR, probs = 0:4/4, na.rm = TRUE),
                     labels = c("Q1","Q2","Q3","Q4"), include.lowest = TRUE)
  )

# 生成标准化版本（per 1-SD）
cohort <- cohort %>%
  mutate(across(c(CTI, CTI_BMI, CTI_WC, CTI_WHtR),
                ~ (. - mean(., na.rm = TRUE)) / sd(., na.rm = TRUE),
                .names = "{.col}_sd"))

cat("✅ 纳排完成，cohort已准备好进行Cox/KM/RCS分析。\n")
saveRDS(cohort, "NHANES_MASLD_CTI_cohort.rds")



