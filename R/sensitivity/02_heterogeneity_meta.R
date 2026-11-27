# ============================================================================
# 02_heterogeneity_meta.R
# Role:    Sensitivity / heterogeneity
# Content: two-cohort heterogeneity: REML, HKSJ, prediction interval, common raw-unit delta
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


##############################################################################
# 环境 3 · Comment 6 两队列异质性重算（frozen version）
#
# 输入：CHARLS_estimates_for_meta.csv / NHANES_estimates_for_meta.csv
#       （各 36 行 = 12 暴露 × M3_weighted / M1_weighted / M1_unweighted）
# 原则：不重建 survey design、不拟合任何 Cox；只读 TE/seTE + 元数据
# 输出：12 行全因 meta（per-1-SD + 共同原始单位两套）
#       HKSJ 95% CI / prediction interval / τ² / 审计表 / 桥接表 / S4 power / 12 图
###############################################################################

library(meta)
library(ggplot2)
options(stringsAsFactors = FALSE)

## ---- 0. 目录与文件定位（无条件赋值，防会话污染）---------------------------
SECTION_OUT <- file.path(OUT_DIR, "heterogeneity_out")
dir.create(SECTION_OUT, showWarnings = FALSE, recursive = TRUE)

locate <- function(fname) {
  allf <- list.files(getwd(), recursive = TRUE, full.names = TRUE, include.dirs = FALSE)
  h <- allf[basename(allf) == fname]
  if (!length(h)) stop("找不到 ", fname, "；请确认已复制到两队列分析目录")
  if (length(h) > 1) cat("[提示] ", fname, " 有多个副本，取:", h[1], "\n")
  h[1]
}
f_ch <- locate("CHARLS_estimates_for_meta.csv")
f_nh <- locate("NHANES_estimates_for_meta.csv")

ch <- read.csv(f_ch, check.names = FALSE, stringsAsFactors = FALSE)
nh <- read.csv(f_nh, check.names = FALSE, stringsAsFactors = FALSE)

## ---- 1. ★ 审计闸门：单位 / 调整模型 / 分析样本 / SE 来源 ------------------
AUDIT_EXPECT <- list(
  CHARLS = list(N = 5295L, D = 589L, PY = 46028.8,
                N_alt = 5295L, D_alt = 589L,
                n_cov = 11L, anchor = c(CTI = 1.259, CTI_ABSI = 1.373)),
  NHANES = list(N = 11774L, D = 2056L, PY = 108259.2,
                N_alt = 11772L, D_alt = 2054L,          # 允许 >0 回退域
                n_cov = 12L, anchor = c(CTI = 1.253, CTI_ABSI = 1.289))
)

audit_gate <- function(z, coh) {
  e <- AUDIT_EXPECT[[coh]]
  m <- z[z$Model == "M3_weighted", ]
  cat(sprintf("\n[%s] M3 行数=%d | N=%d 死亡=%d 人年=%.1f | 随访 %s–%s %s\n",
              coh, nrow(m), m$N[1], m$Deaths[1], m$PersonYears[1],
              m$Follow_min[1], m$Follow_max[1], m$TimeUnit[1]))
  stopifnot(nrow(m) == 12L,
            all(m$Cohort == coh),
            all(m$Outcome == "AllCause"),
            all(is.finite(m$TE)), all(is.finite(m$seTE)), all(m$seTE > 0),
            all(grepl("robust", m$SE_column_used, ignore.case = TRUE)),
            all(m$SE_source == "design-based robust"),
            min(m$SD_R2, na.rm = TRUE) > 0.98,
            all(m$SD_frame_N == m$SD_frame_N[1]))

  ## 域：主分析域优先；若脚本曾回退到 >0，也接受并明确打印
  dom_ok <- (m$N[1] == e$N && m$Deaths[1] == e$D) ||
    (m$N[1] == e$N_alt && m$Deaths[1] == e$D_alt)
  if (!dom_ok) stop(coh, " 分析域与两个允许域都不符，请核对导出脚本")
  if (m$N[1] == e$N_alt) cat(sprintf("[%s] 注：使用 >0 回退域（2 例 0 月同月死亡被排除）\n", coh))
  stopifnot(abs(m$PersonYears[1] - e$PY) < 0.15)

  n_cov <- length(strsplit(m$Model3_covariates[1], " \\+ ")[[1]])
  stopifnot(n_cov == e$n_cov,
            !grepl("BMI|BMXBMI", m$Model3_covariates[1], ignore.case = TRUE))
  for (nm in names(e$anchor)) {
    hr <- m$HR[m$Exposure == nm]
    if (!length(hr) || abs(hr - e$anchor[nm]) > 0.02)
      stop(coh, " 锚点 ", nm, " = ", hr, "，与final主表不符")
  }
  cat(sprintf("       SE 源=%s | 权重=%s / %s / %s | 协变量=%d 个 | SD 框 N=%d（全随访层、未加权）\n",
              m$SE_column_used[1], m$WeightVar[1], m$PSU_Var[1], m$Strata_Var[1],
              n_cov, m$SD_frame_N[1]))
  cat(sprintf("       Winsorised=%s / R²=%.4f | 源框死亡=%d → power 用分析域 %d\n",
              m$Winsorised[1], m$SD_R2[1], m$SourceFrameDeaths[1], m$Deaths[1]))
  m
}
c3 <- audit_gate(ch, "CHARLS")
n3 <- audit_gate(nh, "NHANES")

## ★ CVD 提示（早期版本条件写反了，这里修正）
if (!any(as.logical(c3$CVD_available)))
  cat("\n[结局] CHARLS 无 CVD 特异死亡 → 仅生成 12 行 AllCause pooled；不生成 CVD 合并 ✓\n")
stopifnot(all(c3$Outcome == "AllCause"), all(n3$Outcome == "AllCause"))

## 对称性：两队列 SD 反推方式必须一致
stopifnot(all(as.logical(c3$Winsorised) == as.logical(n3$Winsorised[match(c3$Exposure, n3$Exposure)])))
cat("[对称性] 两队列 Winsorised / SD_R2 一致 ✓（共同原始单位措辞可用）\n")

## ---- 2. 审计表（逐 pooled estimate 的四维度，24 行）-----------------------
mk_sample <- function(m, coh) {
  if (coh == "CHARLS")
    sprintf("N=%d, %d deaths, %.1f person-years, %s–%s months (time scale in years)",
            m$N, m$Deaths, m$PersonYears, m$Follow_min, m$Follow_max)
  else
    sprintf("N=%d, %d deaths, %.1f person-years, %s–%s months",
            m$N, m$Deaths, m$PersonYears, m$Follow_min, m$Follow_max)
}
audit <- rbind(
  data.frame(Exposure = c3$Exposure, Cohort = "CHARLS",
             Exposure_unit = "per 1 cohort-specific SD (winsorised; NOT survey-weighted)",
             SD_raw = c3$SD_raw_winsorised, SD_frame_N = c3$SD_frame_N,
             Adjustment_model = paste0("Model 3: ", c3$Model3_covariates),
             Analytic_sample = mk_sample(c3, "CHARLS"),
             Weighting = paste(c3$WeightVar, c3$PSU_Var, c3$Strata_Var, sep=" / "),
             SE_source = paste0(c3$SE_column_used, " (svycoxph, design-based)"),
             Outcome = "All-cause mortality"),
  data.frame(Exposure = n3$Exposure, Cohort = "NHANES",
             Exposure_unit = "per 1 cohort-specific SD (winsorised; NOT survey-weighted)",
             SD_raw = n3$SD_raw_winsorised, SD_frame_N = n3$SD_frame_N,
             Adjustment_model = paste0("Model 3: ", n3$Model3_covariates),
             Analytic_sample = mk_sample(n3, "NHANES"),
             Weighting = paste(n3$WeightVar, n3$PSU_Var, n3$Strata_Var, sep=" / "),
             SE_source = paste0(n3$SE_column_used, " (svycoxph, design-based)"),
             Outcome = "All-cause mortality"))
write.csv(audit, file.path(SECTION_OUT, "heterogeneity_audit_unit_model_sample_se.csv"), row.names = FALSE)

## ---- 3. ★ 共同原始单位：Δ = 两队列标准化 SD 的几何平均 --------------------
msd <- merge(c3[, c("Exposure","SD_raw_winsorised")],
             n3[, c("Exposure","SD_raw_winsorised")], by = "Exposure",
             suffixes = c("_ch","_nh"))
msd <- msd[order(match(msd$Exposure, c3$Exposure)), ]
Delta <- sqrt(msd$SD_raw_winsorised_ch * msd$SD_raw_winsorised_nh)
cat(sprintf("\n[共同单位] SD_ch/SD_nh 比值 %.3f–%.3f | Δ %.4g–%.4g | k=Δ/SD 范围 %.3f–%.3f\n",
            min(msd$SD_raw_winsorised_ch/msd$SD_raw_winsorised_nh),
            max(msd$SD_raw_winsorised_ch/msd$SD_raw_winsorised_nh),
            min(Delta), max(Delta),
            min(Delta/msd$SD_raw_winsorised_ch), max(Delta/msd$SD_raw_winsorised_nh)))

## ---- 4. meta 工具 ----------------------------------------------------------
mk_meta <- function(TE, seTE)
  metagen(TE = TE, seTE = seTE, studlab = c("CHARLS","NHANES"), sm = "HR",
          method.tau = "REML", comb.fixed = TRUE, comb.random = TRUE)

## ★ HKSJ CI + prediction interval（k=2, df=1）直接计算，避免 meta 版本参数差异
## ★ k=2 下防止 HKSJ / PI 伪窄：IQWiG-style ad hoc floor
## std_lo / std_hi 为 metagen($lower.random / $upper.random)，是 logHR 尺度
hk_ci_pi <- function(TE, seTE, tau2, std_lo, std_hi, TE_pool = NULL, level = 0.95) {
  k <- length(TE)
  w <- 1 / (seTE^2 + tau2)
  m <- if (is.null(TE_pool)) sum(w * TE) / sum(w) else TE_pool
  se_classic <- sqrt(1 / sum(w))
  se_hk <- if (k > 1)
    sqrt(sum(w * (TE - m)^2) / (k - 1) / sum(w)) else se_classic

  tcrit <- qt(1 - (1 - level)/2, df = k - 1)     # k=2 → 12.706

  lo0  <- m - tcrit * se_hk
  hi0  <- m + tcrit * se_hk
  plo0 <- m - tcrit * sqrt(se_hk^2 + tau2)
  phi0 <- m + tcrit * sqrt(se_hk^2 + tau2)

  ## 若 HKSJ 比常规随机效应 CI 还窄，则保留常规 CI
  lo  <- min(lo0, std_lo)
  hi  <- max(hi0, std_hi)

  ## prediction interval 至少不窄于 floored HKSJ CI 与常规随机效应 CI
  plo <- min(plo0, lo, std_lo)
  phi <- max(phi0, hi, std_hi)

  list(
    TE = m, lo = lo, hi = hi,
    plo = plo, phi = phi,
    floor_applied = (lo0 > std_lo) || (hi0 < std_hi)
  )
}
tau2_of <- function(m) if (!is.null(m$tau2)) m$tau2 else m$tau^2
fmt3 <- function(hr, lo, hi) sprintf("%.3f (%.3f-%.3f)", hr, lo, hi)
fmt_p <- function(p) if (!is.finite(p)) "NA" else if (p < .001) "<0.001" else sprintf("%.3f", p)

## ---- 5. 12 行主表：per-1-SD 与 common 两套 --------------------------------
tab <- list(); forest <- list()
for (i in seq_len(nrow(msd))) {
  e  <- msd$Exposure[i]
  a  <- c3[c3$Exposure == e, ]; b <- n3[n3$Exposure == e, ]
  k_ch <- Delta[i] / a$SD_raw_winsorised
  k_nh <- Delta[i] / b$SD_raw_winsorised

  TE_sd  <- c(a$TE, b$TE);  se_sd  <- c(a$seTE, b$seTE)
  TE_du  <- c(a$TE*k_ch,  b$TE*k_nh)
  se_du  <- c(a$seTE*k_ch, b$seTE*k_nh)

  m_sd <- mk_meta(TE_sd, se_sd)
  m_du <- mk_meta(TE_du, se_du)
  t2du <- tau2_of(m_du)
  hk <- hk_ci_pi(
    TE_du, se_du, t2du,
    std_lo  = m_du$lower.random,     # logHR 尺度
    std_hi  = m_du$upper.random,     # logHR 尺度
    TE_pool = m_du$TE.random
  )

  z_sd <- (TE_sd[1]-TE_sd[2]) / sqrt(sum(se_sd^2))
  z_du <- (TE_du[1]-TE_du[2]) / sqrt(sum(se_du^2))

  tab[[e]] <- data.frame(
    Exposure = e, Outcome = "AllCause", N_Studies = 2,
    ## — 四维度审计（审稿人第一段）—
    Exposure_unit = "per 1 cohort-specific SD (NOT survey-weighted)",
    CHARLS_model3 = a$Model3_covariates, NHANES_model3 = b$Model3_covariates,
    CHARLS_sample = mk_sample(a,"CHARLS"), NHANES_sample = mk_sample(b,"NHANES"),
    SE_source = "design-based robust SE (svycoxph); not model-based",
    ## — per-1-SD 尺度 —
    CHARLS_HR_1SD = fmt3(a$HR, a$CI_low, a$CI_high),
    NHANES_HR_1SD = fmt3(b$HR, b$CI_low, b$CI_high),
    Q_1SD = round(m_sd$Q,2), Q_p_1SD = fmt_p(m_sd$pval.Q),
    I2_1SD = round(100*m_sd$I2,1), tau2_1SD = round(tau2_of(m_sd),5),
    Fixed_HR_1SD = fmt3(exp(m_sd$TE.fixed), exp(m_sd$lower.fixed), exp(m_sd$upper.fixed)),
    Random_HR_1SD = fmt3(exp(m_sd$TE.random), exp(m_sd$lower.random), exp(m_sd$upper.random)),
    Z_diff_1SD = round(z_sd,2), P_diff_1SD = fmt_p(2*pnorm(-abs(z_sd))),
    ## — 共同原始单位尺度（primary）—
    SD_CH = round(a$SD_raw_winsorised,5), SD_NH = round(b$SD_raw_winsorised,5),
    Common_Delta = round(Delta[i],5),
    CHARLS_HR_common = round(exp(TE_du[1]),4),
    NHANES_HR_common = round(exp(TE_du[2]),4),
    Q_common = round(m_du$Q,2), Q_p_common = fmt_p(m_du$pval.Q),
    I2_common = round(100*m_du$I2,1), tau2_common = round(t2du,5),
    Fixed_HR_common = fmt3(exp(m_du$TE.fixed), exp(m_du$lower.fixed), exp(m_du$upper.fixed)),
    Random_HR_common_REML = fmt3(exp(m_du$TE.random), exp(m_du$lower.random), exp(m_du$upper.random)),
    ## ★ 合并估计的不确定性
    Random_HR_HKSJ = fmt3(exp(hk$TE), exp(hk$lo), exp(hk$hi)),
    Prediction_interval = fmt3(exp(hk$TE), exp(hk$plo), exp(hk$phi)),
    Prediction_low = round(exp(hk$plo),3), Prediction_high = round(exp(hk$phi),3),
    Z_diff_common = round(z_du,2), P_diff_common = fmt_p(2*pnorm(-abs(z_du))),
    stringsAsFactors = FALSE)

  ## 森林图数据：两套尺度堆叠（12 × 2 × 3 = 72 行）
  for (sc in c("per 1-SD","common raw-unit")) {
    TE <- if (sc == "per 1-SD") TE_sd else TE_du
    se <- if (sc == "per 1-SD") se_sd else se_du
    mm <- if (sc == "per 1-SD") m_sd else m_du
    forest[[paste(e,sc)]] <- data.frame(
      Exposure = e, Scale = sc,
      Cohort = factor(c("CHARLS","NHANES","Pooled (Random)"),
                      levels = c("Pooled (Random)","NHANES","CHARLS")),
      HR = c(exp(TE[1]), exp(TE[2]), exp(mm$TE.random)),
      CI_low  = c(exp(TE[1]-1.96*se[1]), exp(TE[2]-1.96*se[2]), exp(mm$lower.random)),
      CI_high = c(exp(TE[1]+1.96*se[1]), exp(TE[2]+1.96*se[2]), exp(mm$upper.random)),
      I2 = round(100*mm$I2,1), Q_p = fmt_p(mm$pval.Q),
      tau2 = round(tau2_of(mm),5),
      Prediction_low = if (sc=="common raw-unit") exp(hk$plo) else NA,
      Prediction_high= if (sc=="common raw-unit") exp(hk$phi) else NA)
  }
  cat(sprintf("  %-9s 1SD %.3f/%.3f I²=%.1f%% | common %.3f/%.3f I²=%.1f%% | HKSJ %.2f–%.2f | PI %.2f–%.2f\n",
              e, a$HR, b$HR, 100*m_sd$I2,
              exp(TE_du[1]), exp(TE_du[2]), 100*m_du$I2,
              exp(hk$lo), exp(hk$hi), exp(hk$plo), exp(hk$phi)))
}
tab6  <- do.call(rbind, tab)
for6  <- do.call(rbind, forest)
write.csv(tab6, file.path(SECTION_OUT,"heterogeneity_model3_recalculated.csv"), row.names=FALSE)
write.csv(for6, file.path(SECTION_OUT,"heterogeneity_forest_data.csv"), row.names=FALSE)

## ---- 6. 12 张森林图（共同单位；不写 transportability）---------------------
for (e in msd$Exposure) {
  dd <- for6[for6$Exposure==e & for6$Scale=="common raw-unit", ]
  lim <- c(max(0.3, min(dd$CI_low, na.rm=TRUE)*0.9),
           min(3.5, max(dd$CI_high, na.rm=TRUE)*1.1))
  tt <- tab6[tab6$Exposure==e, ]
  p <- ggplot(dd, aes(x=HR, y=Cohort)) +
    geom_point(size=3.2, color="steelblue") +
    geom_errorbarh(aes(xmin=CI_low, xmax=CI_high), height=0.18, linewidth=0.8,
                   color="steelblue") +
    geom_vline(xintercept=1, linetype="dashed", color="gray40") +
    scale_x_log10(limits=lim, breaks=c(0.5,0.75,1,1.25,1.5,2,2.5,3)) +
    labs(title=paste0(e," — all-cause mortality (common raw-unit Δ = ",
                      sprintf("%.4g",tt$Common_Delta),")"),
         subtitle=paste0("REML | I²=",tt$I2_common,"%, Q P=",tt$Q_p_common,
                         ", τ²=",tt$tau2_common," | HKSJ 95% CI ",tt$Random_HR_HKSJ,
                         " | PI ",sprintf("%.2f",tt$Prediction_low),"–",
                         sprintf("%.2f",tt$Prediction_high),
                         "\nk=2: Q P is not evidence of homogeneity or transportability"),
         x="Hazard ratio (95% CI)", y="") +
    theme_bw(base_size=11)
  suppressWarnings(ggsave(file.path(SECTION_OUT, paste0("Forest_S6_common_",e,".png")),
                          p, width=8.5, height=4.6, dpi=200))
}

## ---- 7. 桥接表：解释旧 1.66/1.76/1.69/1.23/1.46 的来历 -------------------
bridge <- rbind(
  data.frame(Exposure=c3$Exposure, Cohort="CHARLS",
             M3_svy_robust = round(c3$HR,4),
             M1_weighted_robust = round(ch$HR[ch$Model=="M1_weighted"][match(c3$Exposure, ch$Exposure[ch$Model=="M1_weighted"])],4),
             M1_unweighted_modelbased = round(ch$HR[ch$Model=="M1_unweighted"][match(c3$Exposure, ch$Exposure[ch$Model=="M1_unweighted"])],4)),
  data.frame(Exposure=n3$Exposure, Cohort="NHANES",
             M3_svy_robust = round(n3$HR,4),
             M1_weighted_robust = round(nh$HR[nh$Model=="M1_weighted"][match(n3$Exposure, nh$Exposure[nh$Model=="M1_weighted"])],4),
             M1_unweighted_modelbased = round(nh$HR[nh$Model=="M1_unweighted"][match(n3$Exposure, nh$Exposure[nh$Model=="M1_unweighted"])],4)))
write.csv(bridge, file.path(SECTION_OUT,"heterogeneity_bridge_m3_m1.csv"), row.names=FALSE)

## 旧固定效应合并 1.68 的实测复现（用 M1u 的 TE/seTE）
legacy <- lapply(c("CTI","CTI_ABSI"), function(e) {
  a <- ch[ch$Model=="M1_unweighted" & ch$Exposure==e, ]
  b <- nh[nh$Model=="M1_unweighted" & nh$Exposure==e, ]
  mR <- metagen(TE=c(a$TE,b$TE), seTE=c(a$seTE,b$seTE), sm="HR",
                method.tau="REML", comb.fixed=TRUE, comb.random=TRUE)
  mD <- metagen(TE=c(a$TE,b$TE), seTE=c(a$seTE,b$seTE), sm="HR",
                method.tau="DL", comb.fixed=TRUE, comb.random=TRUE)
  data.frame(Exposure=e,
             CHARLS_M1u=round(a$HR,4), NHANES_M1u=round(b$HR,4),
             Fixed_reproduced=fmt3(exp(mR$TE.fixed),exp(mR$lower.fixed),exp(mR$upper.fixed)),
             Random_REML=fmt3(exp(mR$TE.random),exp(mR$lower.random),exp(mR$upper.random)),
             Random_DL=fmt3(exp(mD$TE.random),exp(mD$lower.random),exp(mD$upper.random)),
             I2_reproduced=round(100*mR$I2,1))
})
legacy <- do.call(rbind, legacy)
write.csv(legacy, file.path(SECTION_OUT,"heterogeneity_legacy_reproduction.csv"), row.names=FALSE)
cat("\n[桥接] 旧值复现：\n"); print(legacy, row.names=FALSE)

## ---- 8. Table S4 power：d = 分析域事件数；删掉 hr_vec 硬编码 ---------------
freedman <- function(d, hr, alpha=.05)
  round(100*(1-pnorm(qnorm(1-alpha/2) - sqrt(d*.25)*abs(log(hr)))), 1)
grid <- c(1.10,1.15,1.18,1.20,1.25)                 # 预设 target HR，非观测 HR
d_ch <- unique(c3$Deaths); d_nh <- unique(n3$Deaths)
s4 <- rbind(
  data.frame(Cohort="NHANES", N_Events=d_nh, Target_HR=grid,
             Power_pct=sapply(grid,function(h) freedman(d_nh,h))),
  data.frame(Cohort="CHARLS", N_Events=d_ch, Target_HR=grid,
             Power_pct=sapply(grid,function(h) freedman(d_ch,h))))
write.csv(s4, file.path(SECTION_OUT,"Table_S4_Post_hoc_Power_RECALCULATED.csv"), row.names=FALSE)
cat("\n[Table S4] CHARLS 事件数 =", d_ch, "（旧稿 610 作废）| NHANES =", d_nh, "\n")
print(s4, row.names=FALSE)

## 达到 80% 效力所需事件数（描述性）
p_cur <- freedman(d_ch, 1.18)/100
if (is.finite(p_cur) && p_cur > 0 && p_cur < 1) {
  d80 <- ceiling(d_ch * ((qnorm(.80)+qnorm(.975))/(qnorm(p_cur)+qnorm(.975)))^2)
  cat(sprintf("[S4] HR=1.18 时 CHARLS 达 80%% 效力约需 %d 事件（当前 %d）\n", d80, d_ch))
}

## ---- 9. 表注（中英）落盘 ---------------------------------------------------
en <- c(
  "supplementary table (see docs/METHODS_MAP.md). Recomputed two-cohort heterogeneity analysis (Comment 6).",
  "",
  "Audit of every pooled estimate. Each pooled HR combines exactly two",
  "survey-weighted Model 3 associations. CHARLS: svycoxph with bio_weight2 /",
  "PSU / strata, N = 5,295, 589 deaths, 46,028.8 person-years, 21-113 months",
  "(time scale in years), 11 covariates. NHANES: svycoxph with w_adj / SDMVPSU /",
  "SDMVSTRA, N = 11,774, 2,056 all-cause deaths, 108,259.2 person-years, 0-249",
  "months, 12 covariates. Both adjustment sets exclude BMI. All TE and seTE inputs",
  "came from design-based robust SEs, not model-based variances. See",
  "heterogeneity_audit_unit_model_sample_se.csv for the exposure unit, adjustment model,",
  "analytic sample and SE source of each of the 12 pooled estimates.",
  "",
  "Exposure scale. SDs and quartile cut-points were cohort-specific and were NOT",
  "survey-weighted; they were computed on each cohort's full follow-up frame",
  "(CHARLS 5,453; NHANES 11,774) with prespecified 1%/99% winsorisation. An HR per",
  "one cohort-specific SD therefore represents a different numerical contrast in",
  "the two populations. We added a common raw-unit contrast: for each index the",
  "common increment Delta is the geometric mean of the two cohorts' winsorised raw",
  "SDs, and each logHR and its robust SE were rescaled by Delta / SD_cohort before",
  "meta-analysis. Heterogeneity statistics were recomputed on this scale; they are",
  "not invariant to rescaling because the two cohorts have different raw SDs",
  "(SD_CHARLS / SD_NHANES ranged from 0.56 to 1.05 across the 12 indices). The",
  "column label SD_raw_winsorised denotes the raw-scale SD recovered from the exact",
  "linear relation between each raw and standardised column (R2 = 1.000 for all 12",
  "indices); the diagnostic flag Winsorised records whether an additional clipping",
  "step was needed, not whether the analytical exposure definition involved trimming.",
  "",
  "Heterogeneity and uncertainty. With only two cohorts (Q df = 1), Cochran's Q",
  "has very low power and I2 is imprecisely estimated. A non-significant Q P value",
  "does NOT establish homogeneity, absence of heterogeneity, or transportability;",
  "the previously reported I2 = 46.7% is not described as absence of heterogeneity.",
  "We report tau2 (REML), the random-effects pooled HR with its 95% CI, the",
  "Hartung-Knapp-adjusted 95% CI (t distribution with 1 df), and the prediction",
  "interval. With k = 2 these intervals are necessarily wide; no claim that the",
  "pooled effect is reliable, or that the underlying biology is highly",
  "transportable, is made. The between-cohort Z test is descriptive only.",
  "",
  "Cardiovascular mortality. CHARLS has no CVD-specific mortality outcome. The",
  "earlier table duplicated its all-cause estimates in the CHARLS CVD column and",
  "all 12 pooled cardiovascular estimates are therefore withdrawn. NHANES",
  "cardiovascular mortality (687 deaths, 11,087 censored) is reported as a",
  "single-cohort descriptive result only and is not meta-analysed.",
  "",
  "Superseded. The previously reported 1.66 / 1.76 / pooled 1.69 (CTI-ABSI),",
  "1.23 / 1.46 (CTI), I2 = 46.7%, all pooled cardiovascular estimates, and the",
  "post-hoc power table based on 610 CHARLS events were obtained from unadjusted,",
  "unweighted Cox models with model-based SEs under the superseded CHARLS follow-up.",
  "Refitting those models under the revised follow-up reproduced the old values",
  "(heterogeneity_legacy_reproduction.csv, heterogeneity_bridge_m3_m1.csv); they are not",
  "carried forward. Post-hoc power was recomputed with 589 CHARLS and 2,056 NHANES",
  "events using prespecified target HRs and is descriptive only; observed power",
  "was not used to support any inference.",
  "",
  "CHARLS follow-up is recorded in years and NHANES in months; NHANES person-years",
  "are sum(time)/12. Cox estimates are invariant to this monotone time rescaling.")
writeLines(en, file.path(SECTION_OUT,"heterogeneity_footnote_en.txt"))

zh <- c(
  "两队列异质性重算；补充表对应关系见 docs/METHODS_MAP.md。",
  "",
  "每个合并估计的审计：均由两个调查加权 Model 3 关联合并。CHARLS：svycoxph，",
  "bio_weight2 / PSU /  strata，N=5,295、589 例死亡、46,028.8 人年、21–113 月",
  "（时间尺度为年）、11 个协变量；NHANES：svycoxph，w_adj / SDMVPSU / SDMVSTRA，",
  "N=11,774、2,056 例全因死亡、108,259.2 人年、0–249 月、12 个协变量。两套均不含 BMI。",
  "全部 TE/seTE 来自 design-based robust SE，非 model-based 方差。逐条估计的暴露单位、",
  "调整模型、分析样本与 SE 来源见 heterogeneity_audit_unit_model_sample_se.csv。",
  "",
  "暴露尺度：SD 与四分位切点按队列分别计算、未作调查加权，在各自完整随访层",
  "（CHARLS 5,453；NHANES 11,774）上按预设 1%/99% 缩尾计算。故 per 1-SD 的 HR 在",
  "两人群代表不同的数值对比。补充共同原始单位对比：Δ 为两队列缩尾后原始 SD 的几何均值，",
  "各 logHR 与其 robust SE 先按 Δ/SD 换算再合并。两队列原始 SD 不同（比值 0.56–1.05），",
  "故 Q/I²/τ² 在换算后改变且方向不定，已重算。SD_raw_winsorised 为由 raw 与 _sd 列的",
  "精确线性关系（R²=1.000）反推的原始尺度 SD；Winsorised 仅是诊断标记，表示是否需额外夹尾。",
  "",
  "异质性与不确定性：仅 2 个队列（Q 自由度=1），Cochran Q 效力极低、I² 估计不精确。",
  "Q 的 P 不显著不能确立同质性、无异质性或可迁移性；旧稿 I²=46.7% 不再表述为「无异质性」。",
  "本报告 τ²（REML）、随机效应合并 HR 及 95% CI、Hartung–Knapp 校正 95% CI（df=1 的 t 分布）",
  "与预测区间。k=2 时区间必然很宽；不声称合并效应可靠或生物学机制高度可跨人群迁移。",
  "队列间 Z 检验仅为描述性。",
  "",
  "心血管死亡：CHARLS 无心血管特异死亡结局。旧表把全因估计复制到 CHARLS CVD 列，",
  "12 条合并心血管估计全部撤回；NHANES 心血管死亡（687 例死亡、11,087 删失）仅作单队列",
  "描述性结果，不作合并。",
  "",
  "作废内容：旧 1.66 / 1.76 / 合并 1.69（CTI-ABSI）、1.23 / 1.46（CTI）、I²=46.7%、",
  "全部合并心血管估计，以及基于 610 例 CHARLS 死亡的 post-hoc power 表，均来自未调整、",
  "未加权 Cox + model-based SE + 旧 CHARLS 随访。在重建随访下重拟合可复现这些旧值",
  "（见桥接表），但不沿用。power 已按 CHARLS 589 / NHANES 2,056 事件与预设 target HR 重算，",
  "仅作描述，不用于任何推断。",
  "",
  "CHARLS 随访以年记录、NHANES 以月记录；NHANES 人年为 sum(time)/12。Cox 估计对该单调",
  "时间变换不变。")
writeLines(zh, file.path(SECTION_OUT,"heterogeneity_footnote_zh.txt"))

## ---- 10. final闸门 ----------------------------------------------------------
cat("\n========== final闸门 ==========\n")
cat("主表 12 行:", nrow(tab6)==12,
    "| 1SD 与 common 的 I² 不同行数:", sum(abs(tab6$I2_1SD-tab6$I2_common)>0.05),
    "| prediction interval 可用:", sum(is.finite(tab6$Prediction_low)), "/12\n")
cat("锚点 CHARLS CTI-ABSI =", round(c3$HR[c3$Exposure=="CTI_ABSI"],4),
    "| NHANES =", round(n3$HR[n3$Exposure=="CTI_ABSI"],4),
    "（应为 1.373 / 1.289 量级；若见 1.7 说明模型未换成 Model 3）\n")
cat("输出目录:", normalizePath(SECTION_OUT), "\n")
cat("文件:", paste(sort(basename(list.files(SECTION_OUT))), collapse=" | "), "\n")
print(tab6[, c("Exposure","CHARLS_HR_1SD","NHANES_HR_1SD","Common_Delta",
               "I2_1SD","I2_common","Random_HR_common_REML",
               "Random_HR_HKSJ","Prediction_low","Prediction_high")], row.names=FALSE)
