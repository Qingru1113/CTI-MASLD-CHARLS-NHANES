# ============================================================================
# 04_baseline_tables.R
# Role:    Descriptive
# Content: baseline characteristics and survival-status tables (descriptive only)
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


# ---- 1. 核心计算 ----
charls <- charls %>%
  mutate(
    # 对数域保护
    crp_mgl  = ifelse(crp <= 0, 0.001, as.numeric(crp)),
    tg_mgdl  = ifelse(triglycerides <= 0, 0.001, as.numeric(triglycerides)),
    glu_mgdl = ifelse(glucose <= 0, 0.001, as.numeric(glucose)),
    
    # 单位转换（供 LAP/VAI/CVAI 用）
    TG_mmol   = tg_mgdl / 88.54,        # mg/dL -> mmol/L
    HDL_mmol  = hdl / 38.67,            # mg/dL -> mmol/L
    waist_m   = waist / 100,            # cm -> m
    height_cm = height * 100,           # m  -> cm
    
    # (1) 核心 CTI
    CTI = 0.412 * log(crp_mgl) + log(tg_mgdl * glu_mgdl) / 2,
    
    # (4-5) 基础体形
    BMI  = weight / (height^2),
    WHtR = waist / height_cm,
    ABSI = waist_m / (BMI^(2/3) * height^(1/2)),
    
    # (7) RFM：64-20*(H/WC)+12*gender，男=0,女=1
    RFM = 64 - 20 * (height_cm / waist) + 12 * (gender == "Female"),
    
    # (8) BRI
    BRI = 364.2 - 365.5 * sqrt(1 - (waist_m / (2*pi))^2 / (0.5*height)^2),
    
    # (9) LAP —— 【修正为原文切点 65/58】----
    LAP = ifelse(gender == "Male",
                 (waist - 65) * TG_mmol,
                 (waist - 58) * TG_mmol),
    
    # (10) VAI
    VAI = ifelse(gender == "Male",
                 (waist / (39.68 + 1.88 * BMI)) * (TG_mmol / 1.03) * (1.31 / HDL_mmol),
                 (waist / (36.58 + 1.89 * BMI)) * (TG_mmol / 0.81) * (1.52 / HDL_mmol)),
    
    # (11) BFP：gender=1男,0女
    BFP = 1.20 * BMI + 0.23 * age - 10.8 * (gender == "Male") - 5.4,
    
    # (12) CVAI
    CVAI = ifelse(gender == "Male",
                  -267.93 + 0.68*age + 0.03*BMI + 4.00*waist + 22.00*log10(TG_mmol) - 16.32*HDL_mmol,
                  -187.32 + 1.71*age + 4.23*BMI + 1.12*waist + 39.76*log10(TG_mmol) - 11.66*HDL_mmol),
    
    # (13) WWI
    WWI = waist / sqrt(weight)
  ) %>%
  # (3) CTI × 各衍生
  mutate(
    CTI_BMI  = CTI * BMI,
    CTI_WC   = CTI * waist,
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

# ---- 2. 验证 LAP 负值是否已基本消失 ----
cat("LAP 负值比例:",
    round(mean(charls$LAP < 0, na.rm = TRUE) * 100, 3), "%\n")
cat("CTI_LAP 最小值:", round(min(charls$CTI_LAP, na.rm = TRUE), 3), "\n")
cat("CTI_LAP 最大值:", round(max(charls$CTI_LAP, na.rm = TRUE), 3), "\n")
# 预期：负值比例应 < 0.1%，CTI_LAP Min 应在 0 附近或很小正值

# ---- 3. Winsorize：对右偏严重的 4 个指标做 1%/99% 缩尾 ----
winsorize <- function(x, probs = c(0.01, 0.99)) {
  lim <- quantile(x, probs, na.rm = TRUE)
  x[x < lim[1]] <- lim[1]
  x[x > lim[2]] <- lim[2]
  return(x)
}

charls <- charls %>%
  mutate(
    CTI_LAP  = winsorize(CTI_LAP),   # 防极端右偏
    CTI_VAI  = winsorize(CTI_VAI),
    CTI_BFP  = winsorize(CTI_BFP),
    CTI_CVAI = winsorize(CTI_CVAI)
  )
###############################################################################
# 2.5 离群值处理（四分位/标准化之前，只做一次）
###############################################################################
# ---- 缩尾函数（支持自定义分位数）----
winsorize <- function(x, probs = c(0.01, 0.99)) {
  lim <- quantile(x, probs, na.rm = TRUE)
  x[x < lim[1]] <- lim[1]
  x[x > lim[2]] <- lim[2]
  return(x)
}

# ---- CTI-LAP 用 95% 缩尾 ----
charls$CTI_LAP <- winsorize(charls$CTI_LAP, probs = c(0.01, 0.99))

# ---- 其余三个维持 99% 缩尾 ----
charls$CTI_VAI  <- winsorize(charls$CTI_VAI,  probs = c(0.01, 0.99))
charls$CTI_BFP  <- winsorize(charls$CTI_BFP,  probs = c(0.01, 0.99))
charls$CTI_CVAI <- winsorize(charls$CTI_CVAI, probs = c(0.01, 0.99))

# ---- 核对结果 ----
sapply(charls[c("CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI")], 
       function(x) c(min = round(min(x, na.rm = TRUE), 1),
                     max = round(max(x, na.rm = TRUE), 1)))
# ---- 4. 标准化（per 1-SD）----
cti_12 <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
            "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")

charls <- charls %>%
  mutate(across(all_of(cti_12),
                ~ (. - mean(., na.rm = TRUE)) / sd(., na.rm = TRUE),
                .names = "{.col}_sd"))

# ---- 5. 四分位因子 ----
charls <- charls %>%
  mutate(across(all_of(cti_12),
                ~ cut2(., g = 4) %>% factor(),
                .names = "{.col}_q_f"))

# ---- 6. 最终核对 ----
cat("\n=== 12 个 CTI 衍生指标描述 ===\n")
print(summary(charls[cti_12]))

cat("\n=== 标准化变量是否齐全 ===\n")
print(all(sapply(paste0(cti_12, "_sd"), \(v) v %in% names(charls))))

cat("\n=== 四分位因子水平数 ===\n")
print(sapply(charls[paste0(cti_12, "_q_f")], \(x) nlevels(x)))
###############################################################################
# 3. 分类变量（慢病从原数值 0/1 转因子） -----------------------------------
###############################################################################


# 2. age_group（<60 vs >=60）
charls$age_group <- factor(
  ifelse(charls$age < 60, "<60", ">=60"),
  levels = c("<60", ">=60")
)


# 验证
sapply(charls[, c("gender","age_group","income_level","alcohol_consumption")], levels)
charls$resid_rural <- factor(charls$resid_rural)
###############################################################################
# 4. 变量清单 ----------------------------------------------------------------
###############################################################################
cont_vars <- c(
  "age","bmi","waist","glu_mgdl","tg_mgdl","hdl","hba1c",
  "tot_chol","ldl","crp_mgl","Platelets","creatinine","wbc",
  "Hemoglobin",
  # 12个CTI系列【原始值】（不是_sd）
  "CTI","CTI_BMI","CTI_WC","CTI_WHtR",
  "CTI_ABSI","CTI_RFM","CTI_BRI","CTI_LAP",
  "CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI",
  "fu_time","eGFR","bun","uric_acid"
)
# 注意：移除了原来的 "vai"（已包含在 CTI_VAI 里，或用 "VAI" 单独加回来也行）

cat_vars <- c("gender","resid_rural","edu_bin","age_group","income_level",
              "smoke_yn","alcohol_consumption","marital_yn",
              "hyperten","diabetes","dyslipid")

###############################################################################
# 0. 包（如已加载可跳过）-----------------------------------------------------
###############################################################################
library(dplyr)
library(Hmisc)
library(rstatix)
library(openxlsx)
library(purrr)


median_iqr <- function(x){
  q <- quantile(x, c(.25,.5,.75), na.rm = TRUE)
  sprintf("%.1f (%.1f-%.1f)", q[2], q[1], q[3])
}
cat_lines <- function(x){   # x 为因子
  lv <- levels(x)
  tb <- table(x, useNA = "no")
  tot <- sum(tb)
  if(tot == 0 || length(lv) == 0){
    return(setNames(rep("0 (0.0)", length(lv)), lv))  # ✅ 修复：rep 保证等长
  }
  cnt <- setNames(rep(0, length(lv)), lv)
  cnt[names(tb)] <- tb
  setNames(paste(cnt, sprintf("(%.1f)", 100*cnt/tot)), lv)
}

# ---------- 通用 CTI 四分位基线表 ----------
make_baseline_tbl <- function(data, group_var, group_levels, filename){
  
  ## 连续部分
  cont_df <- data.frame(
    Characteristics = cont_vars,
    Level = "",
    Total = sapply(data[cont_vars], median_iqr)
  )
  for(g in group_levels) cont_df[[g]] <- sapply(data[data[[group_var]]==g, cont_vars], median_iqr)
  cont_df$P_value <- sapply(cont_vars, function(v){
    d <- data[!is.na(data[[v]]) & !is.na(data[[group_var]]), c(v, group_var)]
    if(n_distinct(d[[group_var]]) < 2) return("")
    kw <- tryCatch(stats::kruskal.test(as.formula(paste(v, "~", group_var)), d),
                   error = function(e) NULL)
    if(is.null(kw)) "" else if(kw$p.value < .001) "<0.001" else sprintf("%.3f", kw$p.value)
  })
  
  ## 分类部分
  cat_df_list <- lapply(cat_vars, function(v){
    lv <- levels(data[[v]])
    lines <- cat_lines(data[[v]])
    grp <- lapply(group_levels, function(g){
      sub <- data[data[[group_var]] == g, ]
      cat_lines(sub[[v]])
    })
    names(grp) <- group_levels
    
    d2 <- data[!is.na(data[[v]]) & !is.na(data[[group_var]]), c(v, group_var)]
    p_val <- if(n_distinct(d2[[group_var]]) < 2) {
      ""
    } else {
      ch <- tryCatch(stats::chisq.test(table(d2[[v]], d2[[group_var]])),
                     error = function(e) NULL)
      if(is.null(ch)) "" else if(ch$p.value < .001) "<0.001" else sprintf("%.3f", ch$p.value)
    }
    
    df <- data.frame(
      Characteristics = c(v, rep("", length(lv)-1)),
      Level = lv,
      Total = lines[match(lv, names(lines))],
      stringsAsFactors = FALSE
    )
    for(g in group_levels) df[[g]] <- grp[[g]][match(lv, names(grp[[g]]))]
    df$P_value <- c(p_val, rep("", length(lv)-1))
    df
  })
  
  out <- rbind(cont_df, do.call(rbind, cat_df_list))
  write.xlsx(out, filename, overwrite = TRUE)
  cat("✅", filename, "\n")
  invisible(out)
}
# ---------- 生存状态表 ----------
surv_tbl <- function(data, filename){
  
  cont_df <- data.frame(
    Variable = cont_vars,
    Level = "",
    Total = sapply(data[cont_vars], median_iqr),
    Survivors = sapply(data[data$surv_status=="Survivors", cont_vars], median_iqr),
    Non_survivors = sapply(data[data$surv_status=="Non_survivors", cont_vars], median_iqr)
  )
  cont_df$P_value <- sapply(cont_vars, function(v){
    d <- data[!is.na(data[[v]]) & !is.na(data$surv_status), c(v,"surv_status")]
    if(n_distinct(d$surv_status) < 2) return("")
    kw <- tryCatch(stats::kruskal.test(as.formula(paste(v, "~ surv_status")), d),
                   error = function(e) NULL)
    if(is.null(kw)) "" else if(kw$p.value < .001) "<0.001" else sprintf("%.3f", kw$p.value)
  })
  
  cat_df_list <- lapply(cat_vars, function(v){
    lv <- levels(data[[v]])
    lines <- cat_lines(data[[v]])
    s_lines <- cat_lines(data[data$surv_status=="Survivors", ][[v]])
    n_lines <- cat_lines(data[data$surv_status=="Non_survivors", ][[v]])
    
    d2 <- data[!is.na(data[[v]]) & !is.na(data$surv_status), c(v,"surv_status")]
    p_val <- if(n_distinct(d2$surv_status) < 2) "" else {
      ch <- tryCatch(stats::chisq.test(table(d2[[v]], d2$surv_status)),
                     error = function(e) NULL)
      if(is.null(ch)) "" else if(ch$p.value < .001) "<0.001" else sprintf("%.3f", ch$p.value)
    }
    
    df <- data.frame(
      Variable = c(v, rep("", length(lv)-1)),
      Level = lv,
      Total = lines[match(lv, names(lines))],
      Survivors = s_lines[match(lv, names(s_lines))],
      Non_survivors = n_lines[match(lv, names(n_lines))],
      stringsAsFactors = FALSE
    )
    df$P_value <- c(p_val, rep("", length(lv)-1))
    df
  })
  
  out <- rbind(cont_df, do.call(rbind, cat_df_list))
  write.xlsx(out, filename, overwrite = TRUE)
  cat("✅", filename, "\n")
  invisible(out)
}

###############################################################################
# 4. 重新出表（请确保 charls 和 cat_vars/cont_vars 已存在）-----------------
###############################################################################
###############################################################################
# 4. 重新出表（12 个 CTI 指标 × 四分位基线表）------------------------------
###############################################################################
cti_q_vars <- c("CTI_q_f","CTI_BMI_q_f","CTI_WC_q_f","CTI_WHtR_q_f",
                "CTI_ABSI_q_f","CTI_RFM_q_f","CTI_BRI_q_f","CTI_LAP_q_f",
                "CTI_VAI_q_f","CTI_BFP_q_f","CTI_CVAI_q_f","CTI_WWI_q_f")

cti_labels <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR",
                "CTI_ABSI","CTI_RFM","CTI_BRI","CTI_LAP",
                "CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")

for (i in seq_along(cti_q_vars)) {
  make_baseline_tbl(
    charls,
    cti_q_vars[i],
    levels(charls[[cti_q_vars[i]]]),
    paste0("Table1_", cti_labels[i], "_quartiles.xlsx")
  )
}

surv_tbl(charls, "Table1_Survivors_vs_Non_survivors.xlsx")
cat("✅ 全部 13 张表已生成\n")


library(survival)
library(dplyr)
library(broom)

