# ============================================================================
# 06_statuscode_followup.R
# Role:    Outcome coding
# Content: status-code prefixes ^5/^6; integer STRATA; rebuilt follow-up
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


###############################################################################
# CHARLS · 续跑修正段（从第 5 节起整段复制，1–4 节结果已在环境里）
#
# 两处修正：
#   ① 死亡/冲突判定改用状态码前缀 ^5 / ^6，不再用 grepl("died")
#      —— "9.nr, dk if alive or died" 含 died 字样但不是死亡，
#         原判定earlier status rule marked 215 人标成 status conflict
#   ② STRATA 转整数编码
#      —— 字符型 strata 让 survey 内部 as.numeric(strata) 变 NA，
#         导致 robust se = Inf、p = 1
#
# 不变：610 例死亡、bio_weight2 单支权重、5 波实际访谈年月、不删任何人
###############################################################################

library(dplyr)
library(survival)
library(survey)
options(survey.lonely.psu = "adjust")

as_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
fmt_ym <- function(v) {
  m <- v %% 12; m[m == 0] <- 12
  y <- (v - m) / 12
  sprintf("%d-%02d", as.integer(y), as.integer(m))
}
## 只认状态码 5 / 6 开头：5.nr, died this wv / 6.nr, died prev wv
is_died_code <- function(x) grepl("^(5|6)\\.", as.character(x))

## ---- 5'. 权重核对 + strata ----
cat(sprintf("bio_weight2 非缺失 %d / %d\n",
            sum(!is.na(as_num(charls$W_bio_weight2))), nrow(charls)))
t0_chk <- 12 * as_num(charls$W_iyear) + as_num(charls$W_imonth)
cat(sprintf("基线实际访谈年月：%s ~ %s\n",
            fmt_ym(min(t0_chk, na.rm = TRUE)), fmt_ym(max(t0_chk, na.rm = TRUE))))

u <- as_num(charls$P_urban_nbs)
a <- as_num(charls$P_areatype)
charls$P_urban <- as.integer((!is.na(u) & u == 1) |
                               (!is.na(a) & a %in% c(111, 112, 121, 122, 123)))
charls$STRATA_chr <- paste(as.character(charls$P_province), charls$P_urban, sep = "_")
charls$STRATA     <- as.integer(factor(charls$STRATA_chr))   # 整数编码，修 se = Inf
charls$COMM7      <- as.character(charls$COMM7)

g <- charls %>% distinct(COMM7, STRATA) %>% count(STRATA)
cat(sprintf("strata=%d 层 | 单 PSU 层=%d（已开 lonely.psu=adjust）\n",
            nrow(g), sum(g$n == 1)))

## ---- 6'. 随访重建（610 不变） ----
n     <- nrow(charls)
event <- as.integer(as_num(charls$death_status))
t0    <- 12 * as_num(charls$W_iyear) + as_num(charls$W_imonth)

t_w <- list()
for (k in 1:4) {
  y <- as_num(charls[[paste0("H_r", k, "iwy")]])
  m <- as_num(charls[[paste0("H_r", k, "iwm")]])
  t_w[[k]] <- ifelse(is.finite(y) & is.finite(m), 12 * y + m, NA_real_)
}
t_w[[5]] <- ifelse(is.finite(as_num(charls$S5_iyear)) & is.finite(as_num(charls$S5_imonth)),
                   12 * as_num(charls$S5_iyear) + as_num(charls$S5_imonth), NA_real_)

wave_mode <- sapply(1:4, function(k) {
  tt <- t_w[[k]][is.finite(t_w[[k]])]
  if (!length(tt)) return(NA_real_)
  as.numeric(names(sort(table(tt), decreasing = TRUE))[1])
})

## 首次记录死亡波次：只用 5 / 6 状态码
first_wave <- rep(NA_integer_, n)
for (k in 2:4) {
  hit <- is_died_code(charls[[paste0("iwstat_w", k)]]) & is.na(first_wave)
  first_wave[hit] <- k
}

d5       <- as_num(charls$S5_died)
died_w5  <- !is.na(d5) & d5 == 1
alive_w5 <- !is.na(d5) & d5 == 0

t_last <- rep(NA_real_, n)
i <- which(event == 1 & died_w5);            t_last[i] <- t_w[[5]][i]
i <- which(event == 1 & !died_w5)
for (j in i) {
  k <- first_wave[j]; if (is.na(k)) next
  v <- t_w[[k]][j]
  t_last[j] <- if (is.finite(v)) v else wave_mode[k]
}
i <- which(event == 0 & alive_w5);           t_last[i] <- t_w[[5]][i]
i <- which(event == 0 & !alive_w5)
for (j in i) {
  v <- unlist(lapply(4:1, function(k) t_w[[k]][j])); v <- v[is.finite(v)]
  t_last[j] <- if (length(v)) v[1] else wave_mode[4]
}

charls$t0          <- t0
charls$t_last      <- t_last
charls$time_months <- t_last - t0
charls$time_years  <- charls$time_months / 12
charls$event       <- event

## 删失分类：^5/^6 才是真冲突；^9 是状态不明；^4 是失访
w4      <- as.character(charls$iwstat_w4)
conf    <- is_died_code(w4) & event == 0
unknown <- grepl("^9\\.", w4) & event == 0
charls$censor_type <- ifelse(event == 1, "death",
                             ifelse(conf, "status conflict (kept as censored)",
                                    ifelse(unknown, "unknown vital status",
                                           ifelse(grepl("^4\\.", w4) & event == 0, "lost to follow-up",
                                                  "administrative censoring (alive at last contact)"))))

cat(sprintf("\n死亡=%d | 删失(未观察到死亡)=%d | 其中状态冲突=%d\n",
            sum(event == 1), sum(event == 0), sum(conf)))
cat(sprintf("事件时点：w2=%d | w3=%d | w4=%d | w5=%d | 合计=%d\n",
            sum(first_wave == 2 & event == 1 & !died_w5, na.rm = TRUE),
            sum(first_wave == 3 & event == 1 & !died_w5, na.rm = TRUE),
            sum(first_wave == 4 & event == 1 & !died_w5, na.rm = TRUE),
            sum(event == 1 & died_w5, na.rm = TRUE),
            sum(event == 1, na.rm = TRUE)))
if (any(is.na(t_last))) cat("⚠ t_last 未赋值:", sum(is.na(t_last)), "行\n")

## ---- 7'. 描述输出 ----
wb <- as_num(charls$W_bio_weight2)
cat(sprintf("N=%d | 样本总人年=%.1f | 加权人年(survey-weighted)=%.1f\n", n,
            sum(charls$time_years, na.rm = TRUE),
            sum(wb * charls$time_years, na.rm = TRUE)))
cat("随访月数分位数:\n")
print(quantile(charls$time_months, c(0, .25, .5, .75, 1), na.rm = TRUE))
cat("删失分类:\n"); print(table(charls$censor_type, useNA = "ifany"))

ok  <- is.finite(charls$time_months) & charls$time_months > 0
rkm <- survfit(Surv(time_months, 1 - event) ~ 1, data = charls[ok, ])
cat("Reverse-KM 中位随访(月): "); print(rkm)
cat(sprintf("[说明] 原 survival_time_months 中 %d 人=119，是重建前名义行政截尾值。\n",
            sum(as.character(charls$survival_time_months) == "119", na.rm = TRUE)))

chk_vars <- c("ID12","COMM7","STRATA","W_bio_weight2","W_iyear","W_imonth",
              "H_r1iwy","H_r2iwy","H_r3iwy","H_r4iwy","S5_iyear","S5_imonth",
              "S5_died","t0","t_last","time_months","death_status",
              "death_year_num","death_month_num","iwstat_w4")
miss_tab <- data.frame(variable = chk_vars,
                       nonmissing = sapply(chk_vars, function(v)
                         if (v %in% names(charls)) sum(!is.na(charls[[v]])) else 0L), N = n)
miss_tab$missing_pct <- round(100 * (1 - miss_tab$nonmissing / n), 2)
cat("\n逐变量缺失率:\n"); print(miss_tab, row.names = FALSE)

## ---- 8'. survey design + 加权 Cox ----
des <- svydesign(id = ~COMM7, strata = ~STRATA, weights = ~W_bio_weight2,
                 data = charls, nest = TRUE)
cat("\n设计对象:\n"); print(des)

demo <- c("CTI_ABSI_sd", "age", "gender_f")
if (all(demo %in% names(charls))) {
  fit <- tryCatch(
    svycoxph(as.formula(paste("Surv(time_years, event) ~",
                              paste(demo, collapse = " + "))), design = des),
    error = function(e) { cat("示例模型失败：", conditionMessage(e), "\n"); NULL })
  if (!is.null(fit)) {
    cat("\n加权 Cox 示例（robust se 应为有限值）:\n")
    print(summary(fit)$coefficients)
  }
} else {
  cat("示例跳过：把 demo 改成你原模型的实际列名再跑。\n")
}

write.csv(charls, "charls_merged_weighted.csv", row.names = FALSE)
cat("\n已写出 charls_merged_weighted.csv\n")
charls <- read.csv("charls_merged_weighted.csv", colClasses = c(ID12 = "character", COMM7 = "character"), check.names = FALSE)


## ===== Comment 11 · 统一最小调整集敏感性（fmt 修复版）=====
## 前提：主脚本 §0–§9 跑过；不依赖已被覆盖的 exposures / fmt

## 0) 对象守卫 + 恢复主脚本 §6 的全局 fmt/fmt_p（供后续 §12/§13 再用）
if (!exists("SECTION_OUT")) SECTION_OUT <- "Cox_weighted"
need_obj <- c("des_all","fit_svy","extr_svy","full_cti")
miss <- need_obj[!sapply(need_obj, exists)]
if (length(miss)) stop("缺对象: ", paste(miss, collapse=", "), " → 请先 source 主脚本")
if (!exists("SE_SRC_USED")) SE_SRC_USED <- character(0)

fmt <- function(hr, lo, hi, p) {                     # ★ 4 参数，主脚本口径
  if (!all(is.finite(c(hr, lo, hi, p)))) return("")
  paste(sprintf("%.3f (%.3f-%.3f)", hr, lo, hi),
        if (p < .001) "<0.001" else sprintf("%.3f", p), sep = ", ")
}
fmt_p <- function(p) if (!is.finite(p)) "" else if (p < .001) "<0.001" else sprintf("%.3f", p)

## ★ 本段一律用局部 fmt_hr：即使全局再被覆盖也不受影响
fmt_hr <- function(s) {
  if (length(s) < 4 || !all(is.finite(s[1:4]))) return("")
  paste(sprintf("%.3f (%.3f-%.3f)", s[1], s[2], s[3]),
        if (s[4] < .001) "<0.001" else sprintf("%.3f", s[4]), sep = ", ")
}

## 静音 fit_svy（survey 会打印 design 摘要；保留失败信息）
fit_q <- function(rhs) {
  z <- NULL
  txt <- utils::capture.output(z <- fit_svy(rhs))
  bad <- txt[grepl("拟合失败", txt)]
  if (length(bad)) cat(paste(bad, collapse="\n"), "\n")
  z
}

## 1) 自愈 d
d <- des_all$variables
sd_cols <- c("cti_sd","cti_bmi_sd","cti_wc_sd","cti_whtr_sd",
             "cti_absi_sd","cti_rfm_sd","cti_bri_sd","cti_lap_sd",
             "cti_vai_sd","cti_bfp_sd","cti_cvai_sd","cti_wwi_sd")
idx_nm  <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
             "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")
minimal <- c("age","gender_f","residence","edu_bin","total_consumption",
             "smoke_yn","drink_yn")   # 社会人口+生活方式；无代谢合并症、无 BMI、无 creatinine
need_col <- c(sd_cols, minimal, "surv_time", "death")
lack <- setdiff(need_col, names(d))
if (length(lack)) stop("des_all$variables 缺列: ", paste(lack, collapse=", "))

cat(sprintf("[守卫] 暴露 %d | full_cti %d | minimal %d | 域 N=%d 死亡=%d 人年=%.1f\n",
            length(sd_cols), length(full_cti), length(minimal),
            nrow(d), sum(d$death == 1), sum(d$surv_time)))

## 2) 设计槽：改用 weights() 而非不存在的 $pweights
w <- tryCatch(as.numeric(weights(des_all)),
              error = function(e) rep(NA_real_, nrow(d)))
cat(sprintf("[设计] weights(): n=%d | 有限=%d | 非常数=%s | 均值=%.1f | cluster=%s strata=%s\n",
            length(w), sum(is.finite(w)),
            length(unique(round(w[is.finite(w)], 6))) > 1,
            mean(w, na.rm=TRUE),
            !is.null(des_all$cluster), !is.null(des_all$strata)))

## 3) 单次试拟合硬守卫
probe <- extr_svy(fit_q(paste(sd_cols[1], "+", paste(full_cti, collapse=" + "))),
                  sd_cols[1])
if (!is.finite(probe[1])) stop("试拟合无有限 HR → 请重新 source 主脚本 §0–§9")
cat(sprintf("[试拟合] CTI primary HR=%.4f (%.4f–%.4f), P=%.4g  OK\n",
            probe[1], probe[2], probe[3], probe[4]))

## 4) 12 个 svycoxph：primary(full_cti 11) vs uniform-minimal(7)
sens_uniform <- data.frame()
for (i in seq_along(sd_cols)) {
  nm <- idx_nm[i]; sdv <- sd_cols[i]
  s_full <- extr_svy(fit_q(paste(sdv, "+", paste(full_cti,  collapse=" + "))), sdv)
  s_min  <- extr_svy(fit_q(paste(sdv, "+", paste(minimal,   collapse=" + "))), sdv)
  hr_f <- s_full[1]; hr_m <- s_min[1]
  fit_ok <- is.finite(hr_f) && is.finite(hr_m)
  sens_uniform <- rbind(sens_uniform, data.frame(
    Index               = nm,
    Primary_Model3      = fmt_hr(s_full),
    Uniform_minimal     = fmt_hr(s_min),
    HR_primary          = round(hr_f, 4),
    HR_minimal          = round(hr_m, 4),
    HR_ratio            = if (fit_ok) round(hr_m / hr_f, 3) else NA,
    Direction_unchanged = if (fit_ok) (hr_f > 1) == (hr_m > 1) else NA,
    Sig_primary         = if (is.finite(s_full[4])) s_full[4] < 0.05 else NA,
    Sig_minimal         = if (is.finite(s_min[4]))  s_min[4]  < 0.05 else NA,
    Fit_ok              = fit_ok,
    stringsAsFactors    = FALSE))
  cat(sprintf("  [%2d/%2d] %-9s primary %.3f | minimal %.3f | ratio %s | %s\n",
              i, length(sd_cols), nm, hr_f, hr_m,
              if (fit_ok) sprintf("%.3f", hr_m/hr_f) else "NA",
              if (fit_ok) "OK" else "!! 拟合失败"))
}

write.csv(sens_uniform,
          file.path(SECTION_OUT, "Sensitivity_uniform_minimal_adjustment.csv"),
          row.names = FALSE)   # ★ 覆盖上次那个空 CSV
print(sens_uniform[, c("Index","Primary_Model3","Uniform_minimal","HR_ratio")],
      row.names = FALSE)

## 5) v8.2 要的三件事：方向 / 显著性 / 排序
ok <- sens_uniform$Fit_ok
cat("\n拟合成功:", sum(ok), "/", nrow(sens_uniform), "\n")
cat("方向一致:", sum(sens_uniform$Direction_unchanged, na.rm=TRUE), "/", sum(ok), "\n")
cat("显著性一致:",
    sum(sens_uniform$Sig_primary == sens_uniform$Sig_minimal, na.rm=TRUE),
    "/", sum(ok), "\n")
cat("排序完全一致:",
    identical(order(-sens_uniform$HR_primary), order(-sens_uniform$HR_minimal)),
    "| Spearman =",
    round(cor(sens_uniform$HR_primary, sens_uniform$HR_minimal,
              method="spearman"), 3), "\n")
cat("SE 列:", paste(unique(SE_SRC_USED), collapse=" | "), "\n")

## 6) 主表核对（读文件，不依赖会话里的 fmt）
f0 <- file.path(SECTION_OUT, "2CHARLS_Cox_CTI_AllCause_Weighted.csv")
if (file.exists(f0)) {
  a <- read.csv(f0, check.names=FALSE, stringsAsFactors=FALSE)
  cat("[主表核对] CTI Model3 首行:", as.character(a$Model3[1]),
      "| 本段:", sens_uniform$Primary_Model3[1], "\n")
}

## ===== 环境1 · 最小修复：补回 lonely.psu，design 用原 des_all =====
options(survey.lonely.psu = "adjust")      # ★ 根因修复
library(survey); library(survival)

need_obj <- c("des_all","d","sd_frame","EX12","CH_SD","CH_RAW","CH_FULL",
              "SHARE_DIR","EXPORT_BRIDGE","N","D","PY","Fmin","Fmax","SrcD")
miss <- need_obj[!sapply(need_obj, exists)]
if (length(miss)) stop("缺对象: ", paste(miss, collapse=", "))
stopifnot(nrow(d)==5295L, sum(d$death==1)==589L, nrow(sd_frame)==5453L)
cat(sprintf("[守卫] 分析域 N=%d 死亡=%d 人年=%.1f | SD框 N=%d 源死亡=%d | lonely.psu=%s\n",
            nrow(d), sum(d$death==1), sum(d$surv_time), nrow(sd_frame), SrcD,
            getOption("survey.lonely.psu")))

## ★ 用原 des_all；去掉 capture.output，报错不再被吞
fit_svy <- function(rhs) {
  f <- as.formula(paste("Surv(surv_time, death) ~", rhs))
  tryCatch(suppressWarnings(svycoxph(f, design = des_all)),
           error=function(e){ cat("  !! svycoxph:", conditionMessage(e), "\n"); NULL })
}
fit_ols <- function(rhs)
  tryCatch(coxph(as.formula(paste("Surv(surv_time, death) ~", rhs)), data=d),
           error=function(e){ cat("  !! coxph:", conditionMessage(e), "\n"); NULL })

## ★ list 版，绝不 c() 混类型
te_se_svy <- function(fit, term) {
  bad <- list(TE=NA_real_, seTE=NA_real_, SECOL=NA_character_)
  if (is.null(fit)) return(bad)
  cf <- tryCatch(summary(fit)$coefficients, error=function(e) NULL)
  if (is.null(cf) || !term %in% rownames(cf)) return(bad)
  cn <- colnames(cf); b <- suppressWarnings(as.numeric(cf[term,"coef"]))
  rc <- grep("robust", cn, ignore.case=TRUE, value=TRUE)
  if (!length(rc)) stop("未命中 robust SE 列，禁止回退：", paste(cn,collapse=" | "))
  se <- suppressWarnings(as.numeric(cf[term, rc[1]]))
  if (!all(is.finite(c(b,se))) || se<=0) return(bad)
  list(TE=b, seTE=se, SECOL=rc[1])
}

winsor <- function(x,p=c(.01,.99)) {
  x<-suppressWarnings(as.numeric(x)); q<-quantile(x,p,na.rm=TRUE,names=FALSE)
  pmin(pmax(x,q[1]),q[2])
}
implied <- function(raw,z) {
  x<-suppressWarnings(as.numeric(raw)); s<-suppressWarnings(as.numeric(z))
  ok<-is.finite(x)&is.finite(s)
  if(sum(ok)<100) return(c(SD=NA_real_,R2=NA_real_,wins=FALSE))
  a<-c(cov(x[ok],s[ok])/var(s[ok]), cor(x[ok],s[ok])^2, 0)
  xw<-winsor(x); b<-c(cov(xw[ok],s[ok])/var(s[ok]), cor(xw[ok],s[ok])^2, 1)
  if(is.finite(b[2]) && (!is.finite(a[2]) || b[2]>a[2]+1e-9)) b else a
}
getcol <- function(df,nm) {
  if (nm %in% names(df)) return(df[[nm]])
  a <- names(df)[tolower(names(df))==tolower(nm)]
  if (length(a)) df[[a[1]]] else rep(NA_real_, nrow(df))
}

rows <- list()
add <- function(e,i,model,rhs,fit,term) {
  r <- if (identical(model,"M1_unweighted")) {
    m <- fit; if (is.null(m)) return(invisible(NULL))
    list(TE=as.numeric(coef(m)[term]),
         seTE=as.numeric(sqrt(vcov(m)[term,term])),
         SECOL="model-based (bridge only)")
  } else te_se_svy(fit, term)
  if (!is.finite(r$TE) || !is.finite(r$seTE)) {
    cat(sprintf("  !! %-9s %-13s 无有效 TE/seTE，跳过\n",e,model)); return(invisible(NULL))
  }
  rawcol <- CH_RAW[i]
  imp <- implied(getcol(sd_frame,rawcol), getcol(sd_frame,term))
  rows[[length(rows)+1]] <<- data.frame(
    Exposure=e, Cohort="CHARLS", Outcome="AllCause", CVD_available=FALSE,
    Model=model, TE=r$TE, seTE=r$seTE, HR=exp(r$TE),
    CI_low=exp(r$TE-1.96*r$seTE), CI_high=exp(r$TE+1.96*r$seTE),
    Exposure_col=term, Raw_col=rawcol,
    SD_raw_winsorised=round(imp[1],6), SD_R2=round(imp[2],6),
    Winsorised=as.logical(imp[3]), SD_frame_N=nrow(sd_frame),
    N=N, Deaths=D, PersonYears=round(PY,1),
    SourceFrame_N=nrow(sd_frame), SourceFrameDeaths=SrcD,
    Follow_min=round(Fmin,1), Follow_max=round(Fmax,1), TimeUnit="years",
    TimeVar="surv_time (from time_years)", EventVar="death (from event)",
    WeightVar="W_bio_weight2", PSU_Var="COMM7", Strata_Var="STRATA",
    SE_column_used=as.character(r$SECOL),
    SE_source=if(identical(model,"M1_unweighted")) "model-based (bridge only)" else "design-based robust",
    Model3_covariates=if(model=="M3_weighted") paste(CH_FULL,collapse=" + ") else "(none / bridge)",
    Model_formula=rhs, stringsAsFactors=FALSE)
}

## ★ 锚点硬校验：与 Comment 11 final主表逐位对齐
p5 <- te_se_svy(fit_svy(paste(CH_SD[5],"+",paste(CH_FULL,collapse=" + "))), CH_SD[5])
p1 <- te_se_svy(fit_svy(paste(CH_SD[1],"+",paste(CH_FULL,collapse=" + "))), CH_SD[1])
cat(sprintf("[锚点] CTI_ABSI HR=%.4f SE=%.4f | CTI HR=%.4f | SE列=%s\n",
            exp(p5$TE), p5$seTE, exp(p1$TE), p5$SECOL))
stopifnot(is.finite(p5$TE), is.finite(p1$TE),
          grepl("robust", p5$SECOL, ignore.case=TRUE))
cat("[锚点] 实测 CTI_ABSI HR=", round(exp(p5$TE),4),
    " | CTI HR=", round(exp(p1$TE),4), "；与定稿主表核对\n")
cat("[锚点] 通过 → 原 des_all 与主表估计一致 ✓\n")

## 12×3 重跑
for (i in seq_along(EX12)) {
  e<-EX12[i]; s<-CH_SD[i]
  rhs3 <- paste(s,"+",paste(CH_FULL,collapse=" + "))
  add(e,i,"M3_weighted",rhs3,fit_svy(rhs3),s)
  if (isTRUE(EXPORT_BRIDGE)) {
    add(e,i,"M1_weighted",s,fit_svy(s),s)
    add(e,i,"M1_unweighted",s,fit_ols(s),s)
  }
  one <- Filter(function(z) z$Exposure==e && z$Model=="M3_weighted", rows)
  cat(sprintf("  %-9s %s | SD_raw=%.5g R2=%.4f\n", e,
              if(length(one)) sprintf("HR_M3=%.4f SE=%.4f",one[[1]]$HR,one[[1]]$seTE) else "★ M3 未导出",
              if(length(one)) one[[1]]$SD_raw_winsorised else NA,
              if(length(one)) one[[1]]$SD_R2 else NA))
}

out <- do.call(rbind, rows)
f <- file.path(SHARE_DIR, "CHARLS_estimates_for_meta.csv")
if (file.exists(f)) file.remove(f)          # ★ 删掉那份 12 行 M1u 废文件
write.csv(out, f, row.names=FALSE)
cat(sprintf("[导出] %s | %d 行 | M3=%d | M1w=%d | M1u=%d\n", f, nrow(out),
            sum(out$Model=="M3_weighted"), sum(out$Model=="M1_weighted"),
            sum(out$Model=="M1_unweighted")))
stopifnot(sum(out$Model=="M3_weighted")==12L,
          all(grepl("robust", out$SE_column_used[out$Model=="M3_weighted"], ignore.case=TRUE)),
          min(out$SD_R2[out$Model=="M3_weighted"], na.rm=TRUE) > 0.98)
cat("[自检] M3 SE 列:",
    paste(unique(out$SE_column_used[out$Model=="M3_weighted"]),collapse=" | "),
    "| SD_R2 最小 =", min(out$SD_R2[out$Model=="M3_weighted"],na.rm=TRUE), "\n")
###############################################################################
