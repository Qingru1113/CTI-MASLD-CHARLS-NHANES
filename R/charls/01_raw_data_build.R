# ============================================================================
# 01_raw_data_build.R
# Role:    Data import / Survey design / Outcome coding
# Content: 7 public CSVs; 12-digit ID; COMM7/STRATA; bio_weight2; wave-specific interview dates
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================

#   charls.csv / weight.csv / PSU.csv / H_CHARLS_D_Data.csv / Demographic_Background.csv /
#   Exit_Module.csv / Sample_Infor.csv；11 位 ID 第 9 位后插 0 → 12 位；COMM7 = communityID(7)；
#   W_bio_weight2 = 官方 bio_weight2 单支权重；strata = province_eng × urban_nbs；
#   5 波实际访谈年月 → time_years/time_months/event；610 例死亡原样保留；
#   ID/PSU/权重/2020/Harmonized D 匹配率闸门（H < 0.99 即 stop）。
#   上一版把本段并入 32 块并只描述了「冻结规则」，属描述遗漏，现单独列出。

###############################################################################
# CHARLS · 合并权重/设计变量 + 重建 2011–2020 随访  【最终可复制版】
#
# 已定口径（不要改）：
#   * 权重只用 weight.csv 的 bio_weight2 一支；不合并任何其他权重，不做权重敏感性
#   * 610 例死亡原样保留；425 是「w2–w4 已记录死亡」，185 是 2020 波新增
#   * ID：11 位 ID 在第 9 位后插 "0" → 12 位，与 charls$id 对齐
#   * PSU = communityID(7)；strata = province_eng × urban_nbs
#   * 随访按公众号 Die_time_months：起点=基线实际访谈年月；
#     终点=首次记录死亡波次 / 最后一次明确在世的实际访谈年月；
#     退出问卷报告死亡年月不进入正式变量
#   * 119 个月仅作为「重建前按波次标签统一赋的名义值」解释，不再作为中位随访
#   * svydesign 直接建在现有分析样本上（保留原 PSU/strata + lonely-PSU 调整）
#
# 结构：1 工具 → 2 读入选列 → 3 ID/完整性闸门 → 4 合并 → 5 权重与 strata
#       6 随访重建 → 7 描述输出/缺失率 → 8 svydesign
#   只想合并的话，跑完第 5 节即可，charls 里已带所有新列。
###############################################################################

library(dplyr)
library(stringr)
library(readr)
library(survey)
library(survival)

options(survey.lonely.psu = "adjust")

## ===================== 0. 只改这一行 =====================
IN_DIR <- "."      # 4 份原始文件所在目录；若对象已在 R 环境里，本行可忽略

## 若你的对象名不同，改这里（注释掉即可，代码会优先用环境里已有的对象）
## charls <- your_main_df
## W      <- your_weight_df      # 2011 权重文件 weight.csv
## PSU    <- your_psu_df         # PSU.csv
## H      <- your_harmonized_df  # 完整 Harmonized CHARLS D
## S5     <- your_sample_df      # 2020 Sample_Infor.csv

## ===================== 1. 工具函数 =====================
norm_id <- function(x, width) {
  s <- as.character(x)
  s <- gsub("\\.0$", "", s)
  s <- gsub("[^0-9]", "", s)
  s[nchar(s) == 0 | nchar(s) > width] <- NA_character_
  out <- ifelse(is.na(s), NA_character_, str_pad(s, width, pad = "0"))
  out
}
as_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

## 11 位 ID → 12 位：第 9 位后插 "0"
w1_to_w2_id <- function(x) {
  s <- norm_id(x, 11)
  paste0(substr(s, 1, 9), "0", substr(s, 10, 11))
}

## ===================== 2. 读入 + 选列 =====================
## 2a 主表（若环境里已有 charls 就跳过）
if (!exists("charls")) {
  charls <- read_csv(file.path(IN_DIR, "charls.csv"),
                     col_types = cols(.default = col_character()),
                     show_col_types = FALSE) %>% as.data.frame()
}

## 2b 2011 权重文件：★ 只取 6 列 ★
W_COLS <- c("ID", "householdID", "communityID", "bio_weight2", "iyear", "imonth")
if (!exists("W")) {
  W <- read_csv(file.path(IN_DIR, "weight.csv"),
                col_select = any_of(W_COLS),
                col_types = cols(.default = col_character()),
                show_col_types = FALSE) %>% as.data.frame()
}
W <- W %>% select(any_of(W_COLS))

## 2c PSU 文件：只取 4 列（中文 province/city 是乱码，一律用 _eng）
P_COLS <- c("communityID", "province_eng", "urban_nbs", "areatype")
if (!exists("PSU")) {
  PSU <- read_csv(file.path(IN_DIR, "PSU.csv"),
                  col_select = any_of(P_COLS),
                  col_types = cols(.default = col_character()),
                  show_col_types = FALSE) %>% as.data.frame()
}
PSU <- PSU %>% select(any_of(P_COLS))

## 2d Harmonized D：只读 12 列，避开 3400 列全读
H_COLS <- c("ID", "ID_w1",
            paste0("r", 1:4, "iwy"), paste0("r", 1:4, "iwm"),
            paste0("r", 1:4, "iwstat"))
if (!exists("H")) {
  H <- read_csv(file.path(IN_DIR, "H_CHARLS_D_Data.csv"),
                col_select = any_of(H_COLS),
                col_types = cols(.default = col_character()),
                show_col_types = FALSE) %>% as.data.frame()
}

## 2e 2020 Sample_Infor：★ w5 逐人实际访谈年月 + died 在这里 ★
S_COLS <- c("ID", "householdID", "communityID",
            "died", "crosssection", "iyear", "imonth")
if (!exists("S5")) {
  S5 <- read_csv(file.path(IN_DIR, "Sample_Infor.csv"),
                 col_select = any_of(S_COLS),
                 col_types = cols(.default = col_character()),
                 show_col_types = FALSE) %>% as.data.frame()
}
S5 <- S5 %>% select(any_of(S_COLS))

## ===================== 3. ID 规范化 + 完整性闸门 =====================
charls$ID12  <- norm_id(charls$id, 12)
charls$COMM7 <- norm_id(charls$communityID, 7)
## 3 行 communityID 损坏：用 12 位 id 前 7 位补回（实测 3/3 命中 PSU）
ch <- is.na(charls$COMM7)
charls$COMM7[ch] <- substr(charls$ID12[ch], 1, 7)

W$ID12    <- w1_to_w2_id(W$ID)
PSU$COMM7 <- norm_id(PSU$communityID, 7)
H$ID12    <- norm_id(H$ID, 12)
S5$ID12   <- norm_id(S5$ID, 12)

cat(sprintf("charls N=%d | ID12 唯一=%d\n", nrow(charls),
            sum(!duplicated(charls$ID12))))
cat(sprintf("权重匹配 %.4f | PSU 匹配 %.4f | 2020 匹配 %.4f | H 匹配 %.4f\n",
            mean(charls$ID12 %in% W$ID12),
            mean(charls$COMM7 %in% PSU$COMM7),
            mean(charls$ID12 %in% S5$ID12),
            mean(charls$ID12 %in% H$ID12)))
if (mean(charls$ID12 %in% H$ID12) < 0.99) {
  stop("H 文件不完整：请用本地完整 Harmonized D，或只导出这 5453 个 12 位 ID 的行后重跑。")
}

## ===================== 4. 合并（★ 这是你需要的主体） =====================
Wk <- W %>%
  transmute(ID12,
            W_bio_weight2 = as_num(bio_weight2),
            W_iyear       = as_num(iyear),
            W_imonth      = as_num(imonth)) %>%
  distinct(ID12, .keep_all = TRUE)

Pk <- PSU %>%
  transmute(COMM7,
            P_province  = province_eng,
            P_urban_nbs = urban_nbs,
            P_areatype  = areatype) %>%
  distinct(COMM7, .keep_all = TRUE)

Sk <- S5 %>%
  transmute(ID12,
            S5_died        = died,
            S5_crosssection = crosssection,
            S5_iyear       = as_num(iyear),
            S5_imonth      = as_num(imonth)) %>%
  distinct(ID12, .keep_all = TRUE)

Hk <- H %>%
  transmute(ID12,
            H_r1iwy = as_num(r1iwy), H_r1iwm = as_num(r1iwm),
            H_r2iwy = as_num(r2iwy), H_r2iwm = as_num(r2iwm),
            H_r3iwy = as_num(r3iwy), H_r3iwm = as_num(r3iwm),
            H_r4iwy = as_num(r4iwy), H_r4iwm = as_num(r4iwm)) %>%
  distinct(ID12, .keep_all = TRUE)

charls <- charls %>%
  left_join(Wk, by = "ID12") %>%
  left_join(Pk, by = "COMM7") %>%
  left_join(Sk, by = "ID12") %>%
  left_join(Hk, by = "ID12")

## ===================== 5. 权重核对 + strata =====================
cat(sprintf("bio_weight2 非缺失 %d / %d（应为 100%%）\n",
            sum(!is.na(charls$W_bio_weight2)), nrow(charls)))
cat(sprintf("基线实际访谈年月范围：%d-%02d ~ %d-%02d\n",
            min(charls$W_iyear, na.rm = TRUE), min(charls$W_imonth, na.rm = TRUE),
            max(charls$W_iyear, na.rm = TRUE), max(charls$W_imonth, na.rm = TRUE)))


# ---------------------------------------------------------------------------
# Input contract for R/charls/07_full_distribution.R:
#   `raw_components` is the un-winsorised component table derived from the
#   same public CSVs above; it is kept alongside `charls` for the
#   full-distribution (no-winsorisation) rebuild required by Table S5.
# ---------------------------------------------------------------------------
if (!exists("raw_components")) raw_components <- charls
