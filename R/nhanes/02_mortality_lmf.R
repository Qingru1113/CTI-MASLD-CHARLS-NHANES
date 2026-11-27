# ============================================================================
# 02_mortality_lmf.R
# Role:    Outcome coding
# Content: 2019 Public-Use LMF, fixed-width columns
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


######1.9 死亡数据 ######
# Packages are declared in environment/DEPENDENCIES.md and loaded in R/00_common.R.
# Read and combine the ten cycle-specific public-use LMF files.
# The 2019 Public-Use LMF is distributed by CDC as ten fixed-width .dat files,
# one per NHANES cycle (1999-2000 ... 2017-2018). Place all ten, unchanged,
# in NHANES_DIR (= $CTI_DATA_DIR/nhanes). No renaming is needed.
# base_path defaults to NHANES_DIR defined in config/paths.R (via R/00_common.R).
load_and_merge_death_data <- function(cycles_to_merge = NULL, base_path = NHANES_DIR) {
  # 加载必要包
  library(readr)
  library(dplyr)
  
  # 默认周期：1999–2018，每2年一个周期
  if (is.null(cycles_to_merge)) {
    years <- seq(1999, 2017, by = 2)
    cycles_to_merge <- paste0(years, "_", years + 1)
  }
  
  # Fail early with an actionable message instead of printing ten warnings
  # and silently returning an empty `death` object.
  expected_files <- file.path(
    base_path, paste0("NHANES_", cycles_to_merge, "_MORT_2019_PUBLIC.dat"))
  if (!any(file.exists(expected_files))) {
    stop(sprintf(
      "No 2019 Public-Use LMF .dat file found in %s.\nExpected %d files named like: %s\nDownload them from the CDC FTP directory (see README.md).\nSet CTI_DATA_DIR so that NHANES_DIR points at the folder containing these files.",
      base_path, length(expected_files), basename(expected_files)[1]))
  }
  missing_before <- expected_files[!file.exists(expected_files)]
  if (length(missing_before)) {
    message(sprintf("[LMF] %d of %d cycle files are absent and will be skipped: %s",
                    length(missing_before), length(expected_files),
                    paste(basename(missing_before), collapse = ", ")))
  }

  datasets_list <- list()
  
  for (cycle_label in cycles_to_merge) {
    # 构建文件名与路径
    file_name <- paste0("NHANES_", cycle_label, "_MORT_2019_PUBLIC.dat")
    file_path <- file.path(base_path, file_name)
    
    if (!file.exists(file_path)) {
      message(sprintf("[LMF] file not present, skipping: %s", file_path))
      next
    }
    
    # 读取固定宽度格式数据
    dsn <- read_fwf(
      file = file_path,
      col_types = "iiiiiiii",
      fwf_cols(
        SEQN         = c(1, 6),
        eligstat     = c(15, 15),
        mortstat     = c(16, 16),
        ucod_leading = c(17, 19),
        diabetes     = c(20, 20),
        hyperten     = c(21, 21),
        permth_int   = c(43, 45),
        permth_exm   = c(46, 48)
      ),
      na = c("", ".")
    )
    
    # 添加周期列 - 修改为与其他表格一致的格式
    dsn$cycle <- gsub("_", "-", cycle_label)  # 将下划线替换为连字符
    
    # 保存到列表
    datasets_list[[cycle_label]] <- dsn
    message(paste("✅ 成功读取：", cycle_label))
  }
  
  # 合并数据为一个名为 death 的数据框
  death <- bind_rows(datasets_list)
  if (nrow(death) == 0L) {
    stop("All LMF reads failed: `death` is empty. Check CTI_DATA_DIR / NHANES_DIR and the .dat filenames.")
  }
  message(sprintf("[LMF] %d records read from %d cycle file(s)", nrow(death), length(datasets_list)))
  
  # 假设 death 数据框已存在（将具体死因翻译出各个列）
  death <- death %>%
    mutate(
      Diseases_of_heart         = ifelse(ucod_leading == 001, 1, 0),
      Malignant_neoplasms       = ifelse(ucod_leading == 002, 1, 0),
      Chronic_respiratory       = ifelse(ucod_leading == 003, 1, 0),
      Accidents_unintentional   = ifelse(ucod_leading == 004, 1, 0),
      Cerebrovascular_diseases  = ifelse(ucod_leading == 005, 1, 0),
      Alzheimers_disease        = ifelse(ucod_leading == 006, 1, 0),
      Diabetes_mellitus         = ifelse(ucod_leading == 007, 1, 0),
      Influenza_pneumonia       = ifelse(ucod_leading == 008, 1, 0),
      Nephritis_nephrosis       = ifelse(ucod_leading == 009, 1, 0),
      All_other_causes          = ifelse(ucod_leading == 010, 1, 0)
    )
  
  assign("death", death, envir = .GlobalEnv)
  message("✅ 所有死亡数据已合并为对象：death，并添加了周期标识")
}

# 使用函数加载死亡数据
load_and_merge_death_data()

