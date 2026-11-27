# ============================================================================
# 09_rubin_primary_cox.R
# Role:    Imputation / Primary analysis
# Content: Rubin pooling T=Ubar+(1+1/m)B; survey-weighted Cox
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


## 1. 取回 5 个插补数据集（第 6 步已生成，这里只取不重建）

m <- length(imputed_datasets)
stopifnot(m >= 2, all(sapply(imputed_datasets, nrow) == nrow(cohort)))
cat(sprintf("插补数据集 m = %d；每个 n = %d\n", m, nrow(imputed_datasets[[1]])))

## 2. 把「未参与插补」的列贴回每个数据集
##    complete(imp,i) 只含 vars_to_impute + auxiliary_vars；
##    暴露、_sd、_Q、survival_time_months、*_hist_label、race_ethnicity_label 等必须补齐
extra <- cohort[, setdiff(names(cohort), names(imputed_datasets[[1]])), drop = FALSE]
full_datasets <- lapply(imputed_datasets, function(d) cbind(d, extra))
need <- c(paste0(c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
                   "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI"), "_sd"),
          "survival_time_months", "all_cause_mortality", "cvd_mortality")
if (length(setdiff(need, names(full_datasets[[1]]))))
  stop("缺少列（请先完成 _sd 生成段）：", paste(setdiff(need, names(full_datasets[[1]])), collapse = ", "))

## 3. 拟合器：与主分析同款（L3209 = svycoxph + nhanes_design，每个数据集重建 design）
##    若主表实际用的是普通 coxph，把 USE_SVY 改成 FALSE
USE_SVY <- TRUE
fit_one <- function(formula, dat) {
  if (USE_SVY) {
    des <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w_adj,
                     data = dat, nest = TRUE)
    svycoxph(formula, design = des)
  } else coxph(formula, data = dat)
}
## 若报 "lonely PSU" 错：在脚本最开头加 options(survey.lonely.psu = "adjust")
## （只影响方差计算，不改变回归系数）

## 4. Rubin 合并：Qbar = mean(Q_i)，T = Ubar + (1 + 1/m)B
pool_fit <- function(formula, dat_list, term = 1L) {
  Q <- U <- numeric(length(dat_list))
  for (i in seq_along(dat_list)) {
    fit <- fit_one(formula, dat_list[[i]])
    cf  <- coef(fit)
    j <- if (is.character(term)) grep(term, names(cf), fixed = TRUE)[1] else term
    if (is.na(j)) stop("找不到系数项：", term)
    Q[i] <- as.numeric(cf[j])
    U[i] <- if (!is.null(V)) as.numeric(V[j, j]) else summary(fit)$coefficients[j, 2]^2
  }
  m <- length(Q); Qb <- mean(Q); Ub <- mean(U); B <- var(Q)
  T <- Ub + (1 + 1/m) * B; z <- Qb / sqrt(T)
  data.frame(HR = exp(Qb),
             CI_low = exp(Qb - 1.96*sqrt(T)), CI_high = exp(Qb + 1.96*sqrt(T)),
             SE = sqrt(T), P = 2*pnorm(-abs(z)),
             U_within = Ub, B_between = B,
             FMI = ifelse(T > 0, (1 + 1/m)*B/T, 0),
             Q_sd = if (m > 1) sd(Q) else 0)
}

## 5. 主 Cox 家族：12 指标 × 2 结局 × 3 模型（连续 per-1-SD）
exposures <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
               "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")
outcomes  <- c("all_cause_mortality", "cvd_mortality")
cov2 <- "RIDAGEYR + RIAGENDR"
cov3 <- paste(cov2, "+ race_ethnicity_label + education_level + pir_level",
              "+ marital_status + smoking_status + drinking_status",
              "+ cvd_hist_label + diabetes_hist_label + hypertension_hist_label",
              "+ dyslipidemia_hist_label")
mk_rhs <- function(e, M) switch(M,
                                Model1 = paste0(e, "_sd"),
                                Model2 = paste0(e, "_sd + ", cov2),
                                Model3 = paste0(e, "_sd + ", cov3))

pool_rows <- list(); k <- 0
for (e in exposures) for (o in outcomes) for (M in c("Model1","Model2","Model3")) {
  f <- as.formula(paste0("Surv(survival_time_months, ", o, ") ~ ", mk_rhs(e, M)))
  k <- k + 1
  pool_rows[[k]] <- cbind(Exposure = e, Outcome = o, Model = M,
                          pool_fit(f, full_datasets, term = 1L))
}
pool_tab <- dplyr::bind_rows(pool_rows)
write.csv(pool_tab, "Table_S_Rubin_pooling.csv", row.names = FALSE)

## 6. 自检：pooled 与第 1 个插补集的差异（决定正文数字要不要动）
