# ============================================================================
# 04_missing_codes.R
# Role:    Data cleaning
# Content: NHANES 7/77/99 special missing codes
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


#######3.数据清洗与变量定义#######
#######3.1 特殊缺失值处理 #######
replace_special_na <- function(df, cols, na_values = c(7, 9, 77, 99, 777, 999, 7777, 9999)) {
  for (col in cols) {
    if (col %in% names(df)) {
      df[[col]] <- ifelse(df[[col]] %in% na_values, NA, df[[col]])
    }
  }
  return(df)
}
# 假设这些变量需要处理特殊缺失值
na_cols <- c('MCQ220','MCQ230A','MCQ230B','MCQ230C','MCQ230D') # 请补充完整
data <- replace_special_na(data, na_cols, na_values = c(77,99))
na_cols <- c('ALQ130') # 请补充完整
data <- replace_special_na(data, na_cols, na_values = c(77,99,777,999))
na_cols <- c('LBDHCV') # 请补充完整
data <- replace_special_na(data, na_cols, na_values = c(5))
na_cols <- c('MCQ160L') # 请补充完整
data <- replace_special_na(data, na_cols, na_values = c(7,9))
na_cols <- c('DIQ070') # 请补充完整
data <- replace_special_na(data, na_cols, na_values = c(7,9))
na_cols <- c('BPQ050A') # 请补充完整
data <- replace_special_na(data, na_cols, na_values = c(7,9))
na_cols <- c('DMDEDUC2') # 请补充完整
data <- replace_special_na(data, na_cols, na_values = c(7,9))
na_cols <- c('DMDMARTL') # 请补充完整
data <- replace_special_na(data, na_cols, na_values = c(77,99))
na_cols <- c('SMQ020','SMQ040') # 请补充完整
data <- replace_special_na(data, na_cols, na_values = c(7,9))
na_cols <- c('ALQ110','ALQ111') # 请补充完整
data <- replace_special_na(data, na_cols, na_values = c(7,9))
na_cols <- c('ALQ120Q','ALQ121') # 请补充完整
data <- replace_special_na(data, na_cols, na_values = c(77,99,777,999))
na_cols <- c('MCQ160B','MCQ160C','MCQ160D','MCQ160E','MCQ160F') # 请补充完整
data <- replace_special_na(data, na_cols, na_values = c(7,9))
na_cols <- c('DIQ010','BPQ020') # 请补充完整
data <- replace_special_na(data, na_cols, na_values = c(7,9))
na_cols <- c('MCQ240E','MCD240A','MCD240B','MCD240C') # 请补充完整
data <- replace_special_na(data, na_cols, na_values = c(77777,99999))

