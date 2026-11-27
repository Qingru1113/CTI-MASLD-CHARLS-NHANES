# ============================================================================
# 09_subgroup.R
# Role:    Interaction
# Content: 12 x 12 subgroups, design-based Wald
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


## =====================================================================
## 0 · 配置
## =====================================================================
CSV_PATH   <- "charls_merged_weighted.csv"
SECTION_OUT <- file.path(OUT_DIR, "Subgroup_weighted")
W_COL      <- "W_bio_weight2"
PSU_COL    <- "COMM7"
STRATA_COL <- "STRATA"

if (!dir.exists(SECTION_OUT)) dir.create(SECTION_OUT, recursive = TRUE, showWarnings = FALSE)
SE_SRC_USED <- character(0)

## =====================================================================
## 1 · 强制重读 + 类型恢复（同 B 第 1 节）
## =====================================================================
charls <- read.csv(CSV_PATH, colClasses = "character",
                   na.strings = c("NA", ""), check.names = FALSE,
                   stringsAsFactors = FALSE)

id_keep <- intersect(c("ID12", "COMM7", "id", "ID", "householdID", "communityID",
                       "H_ID12", "W_ID12", "S5_ID12"), names(charls))
cnv <- setdiff(names(charls), id_keep)
charls[cnv] <- lapply(charls[cnv], function(z)
  type.convert(z, as.is = TRUE, na.strings = c("NA", "")))
for (v in id_keep) charls[[v]] <- as.character(charls[[v]])

charls[[W_COL]]   <- as.numeric(charls[[W_COL]])
charls[[PSU_COL]] <- as.character(charls[[PSU_COL]])
if (!is.numeric(charls[[STRATA_COL]]))
  charls[[STRATA_COL]] <- as.integer(factor(charls[[STRATA_COL]]))
stopifnot(sum(is.na(charls[[W_COL]])) == 0)

## =====================================================================
## 2 · 时间 / 结局锁定 + 别名（同 B 第 2 节）
##     ★ 关键：绝不再用 fu_time / survival_time_months（旧 119 月名义列）
## =====================================================================
pick <- function(df, cands, label) {
  hit <- cands[cands %in% names(df)]
  if (length(hit)) return(hit[1])
  hit <- names(df)[tolower(names(df)) %in% tolower(cands)]
  hit <- hit[!grepl("_sd$|_win$|_q$|_q_f$|weight|^W_|^H_|^S5_|^P_",
                    hit, ignore.case = TRUE)]
  if (length(hit)) return(hit[1])
  stop("找不到列: ", label)
}
set_alias <- function(df, target, cands) {
  if (!target %in% names(df)) {
    s <- pick(df, cands, target)
    df[[target]] <- df[[s]]
    cat(sprintf("别名 %-18s <- %s\n", target, s))
  }
  df
}

stopifnot(all(c("time_years", "time_months", "event") %in% names(charls)))
charls$surv_time <- as.numeric(charls[["time_years"]])   # 单位：年
charls$death     <- as.integer(charls[["event"]])
if (sum(charls$death == 1, na.rm = TRUE) != 610L)
  warning("随访重建层死亡数不是 610，请核对 CSV 是否为最新版本")

charls <- set_alias(charls, "gender_f",          c("gender_f", "gender"))
charls <- set_alias(charls, "residence",         c("resid_rural", "residence"))
charls <- set_alias(charls, "edu_bin",           c("edu_bin", "edu_cat2", "education_level"))
charls <- set_alias(charls, "smoke_yn",          c("smoke_yn", "smoke_status", "smoking_status"))
charls <- set_alias(charls, "drink_yn",          c("drink_yn", "alcohol_consumption", "drink_status"))
charls <- set_alias(charls, "hyperten",          c("hyperten", "hypertension"))
charls <- set_alias(charls, "diabetes",          c("diabetes"))
charls <- set_alias(charls, "dyslipid",          c("dyslipid", "dyslipidemia"))
charls <- set_alias(charls, "creatinine",        c("creatinine", "Creatinine"))
charls <- set_alias(charls, "total_consumption", c("total_consumption", "总体家庭消费"))
charls <- set_alias(charls, "age",               c("age"))

charls$surv_time <- as.numeric(charls$surv_time)
charls$death     <- as.integer(charls$death)

## =====================================================================
## 3 · 安全类型转换（同 B 第 3 节）
## =====================================================================
num_safe <- function(x) {
  if (is.numeric(x)) return(x)
  if (is.factor(x)) {
    lv <- levels(x)
    if (all(lv %in% c("No", "Yes"))) return(as.integer(x == "Yes"))
    if (all(lv %in% c("0", "1")))   return(as.integer(x) - 1L)
    return(as.integer(x))
  }
  s <- as.character(x); u <- unique(na.omit(s))
  if (length(u) && all(u %in% c("No", "Yes"))) return(as.integer(s == "Yes"))
  if (length(u) && all(u %in% c("0", "1")))   return(as.integer(s == "1"))
  suppressWarnings(as.numeric(s))
}
cat_factor <- function(x) {
  s <- as.character(x); u <- unique(na.omit(s))
  if (length(u) && all(u %in% c("0", "1")))
    return(factor(ifelse(s == "1", "Yes", "No"), levels = c("No", "Yes")))
  factor(s)
}
for (v in c("age", "total_consumption", "creatinine",
            "hyperten", "diabetes", "dyslipid"))
  charls[[v]] <- num_safe(charls[[v]])
for (v in c("edu_bin", "smoke_yn", "drink_yn", "residence"))
  charls[[v]] <- cat_factor(charls[[v]])
charls$gender_f <- {
  s <- as.character(charls$gender_f); u <- unique(na.omit(s))
  if (length(u) && all(u %in% c("0", "1")))
    factor(ifelse(s == "1", "Male", "Female"), levels = c("Female", "Male"))
  else factor(s)
}

## ★ Model 3 调整集：与 B 方案 / Methods final完全一致（11 变量，不含 bmi/marital/income/CVD）
base     <- c("age", "gender_f", "residence")
full_cti <- c(base, "edu_bin", "total_consumption", "smoke_yn", "drink_yn",
              "hyperten", "diabetes", "dyslipid", "creatinine")

## =====================================================================
## 4 · 12 个暴露 *_sd / *_q / trend_* 重算（★ 与 B 第 4 节完全一致）
##     必须复用同一批 sd 列，否则亚组 HR 与主分析不可比
## =====================================================================
winsorize <- function(x, probs = c(.01, .99)) {
  q <- quantile(x, probs, na.rm = TRUE, names = FALSE)
  pmin(pmax(x, q[1]), q[2])
}
raw_spec <- list(
  CTI      = c("cti", "CTI"),
  CTI_BMI  = c("cti_bmi", "CTI_BMI"),
  CTI_WC   = c("cti_wc", "CTI_WC"),
  CTI_WHtR = c("cti_whtr", "CTI_WHtR", "CTI_WHtR_sd"),
  CTI_ABSI = c("cti_absi", "CTI_ABSI"),
  CTI_RFM  = c("cti_rfm", "CTI_RFM"),
  CTI_BRI  = c("cti_bri", "CTI_BRI"),
  CTI_LAP  = c("cti_lap", "CTI_LAP"),
  CTI_VAI  = c("cti_vai", "CTI_VAI", "vai", "VAI"),
  CTI_BFP  = c("cti_bfp", "CTI_BFP"),
  CTI_CVAI = c("cti_cvai", "CTI_CVAI"),
  CTI_WWI  = c("cti_wwi", "CTI_WWI")
)
sd_names <- c("cti_sd", "cti_bmi_sd", "cti_wc_sd", "cti_whtr_sd",
              "cti_absi_sd", "cti_rfm_sd", "cti_bri_sd", "cti_lap_sd",
              "cti_vai_sd", "cti_bfp_sd", "cti_cvai_sd", "cti_wwi_sd")
q_names <- sub("_sd$", "_q", sd_names)

for (i in seq_along(raw_spec)) {
  if (!sd_names[i] %in% names(charls)) {
    rc <- pick(charls, raw_spec[[i]], names(raw_spec)[i])
    x  <- suppressWarnings(as.numeric(as.character(charls[[rc]])))
    xw <- winsorize(x)
    charls[[sd_names[i]]] <- (xw - mean(xw, na.rm = TRUE)) / sd(xw, na.rm = TRUE)
    cat(sprintf("重算 %-14s <- %s\n", sd_names[i], rc))
  }
  charls[[sd_names[i]]] <- as.numeric(charls[[sd_names[i]]])
  qq <- rep(NA_integer_, nrow(charls))
  k  <- is.finite(charls[[sd_names[i]]])
  qq[k] <- dplyr::ntile(charls[[sd_names[i]]][k], 4)
  charls[[q_names[i]]] <- factor(ifelse(is.na(qq), NA_character_, paste0("Q", qq)),
                                 levels = paste0("Q", 1:4))
  charls[[paste0("trend_", names(raw_spec)[i])]] <- as.numeric(charls[[q_names[i]]])
}

exposures <- data.frame(
  name  = names(raw_spec),
  sdvar = sd_names,
  stringsAsFactors = FALSE
)

## =====================================================================
## 5 · 12 个亚组变量：统一编码为 0/1 数值
##     ★ 用数值而非因子，交互项名才是干净的 "<exp_sd>:<sg_col>"，
##       不含 ">=60" 这类特殊字符，regTermTest 才能稳定匹配
## =====================================================================
map_bin <- function(x, prefer = NULL) {
  s <- as.character(x)
  u <- unique(na.omit(s))
  if (!is.null(prefer) && all(prefer %in% u)) {
    return(as.integer(ifelse(s == prefer[1], 0L,
                             ifelse(s == prefer[2], 1L, NA_integer_))))
  }
  u2 <- sort(u)
  if (length(u2) == 2)
    return(as.integer(ifelse(s == u2[1], 0L,
                             ifelse(s == u2[2], 1L, NA_integer_))))
  rep(NA_integer_, length(s))
}
labels_of <- function(x, prefer = NULL) {
  s <- as.character(x); u <- unique(na.omit(s))
  if (!is.null(prefer) && all(prefer %in% u)) return(prefer)
  if (length(u) == 2) return(sort(u))
  c("Level 0", "Level 1")
}
get_src <- function(df, cands) {
  for (a in cands) if (a %in% names(df)) return(a)
  NA_character_
}
## 源列可能不在 CSV 里：缺失时给全 NA + warning，不中断脚本
num_src <- function(df, cands) {
  src <- get_src(df, cands)
  if (is.na(src)) {
    warning("亚组源列缺失: ", paste(cands, collapse = "/"), " -> 该亚组全 NA")
    return(rep(NA_real_, nrow(df)))
  }
  suppressWarnings(as.numeric(as.character(df[[src]])))
}
char_src <- function(df, cands) {
  src <- get_src(df, cands)
  if (is.na(src)) {
    warning("亚组源列缺失: ", paste(cands, collapse = "/"), " -> 该亚组全 NA")
    return(rep(NA_character_, nrow(df)))
  }
  as.character(df[[src]])
}

age_num <- num_src(charls, c("age"))
bmi_num <- num_src(charls, c("bmi", "BMI"))
charls$sg_age     <- ifelse(is.na(age_num), NA_integer_, as.integer(age_num >= 60))
charls$sg_bmi     <- ifelse(is.na(bmi_num), NA_integer_, as.integer(bmi_num >= 30))
charls$sg_sex     <- map_bin(char_src(charls, c("gender_f", "gender")), c("Female", "Male"))
charls$sg_diab    <- map_bin(char_src(charls, c("diabetes")),        c("No", "Yes"))
charls$sg_hyper   <- map_bin(char_src(charls, c("hyperten")),        c("No", "Yes"))
charls$sg_resid   <- map_bin(char_src(charls, c("residence", "resid_rural")))
charls$sg_edu     <- map_bin(char_src(charls, c("edu_bin")),
                             c("<=High school", ">High school"))
charls$sg_income  <- map_bin(char_src(charls, c("income_level")),    c("Low", "High"))
charls$sg_marital <- map_bin(char_src(charls, c("marital_yn")),      c("No", "Yes"))
charls$sg_smoke   <- map_bin(char_src(charls, c("smoke_yn")),        c("No", "Yes"))
charls$sg_drink   <- map_bin(char_src(charls, c("drink_yn")),        c("No", "Yes"))

h1 <- map_bin(char_src(charls, c("hx_heart", "heart_hist", "hx_chd")), c("No", "Yes"))
h2 <- map_bin(char_src(charls, c("hx_stroke", "stroke_hist", "hx_cva")), c("No", "Yes"))
charls$sg_cvd <- as.integer(ifelse(h1 == 1 | h2 == 1, 1L,
                                   ifelse(h1 == 0 & h2 == 0, 0L, NA_integer_)))

## sub_var -> 需从 Model 3 调整集移除的协变量（避免层内常数 / 完全共线）
sg_spec <- list(
  list(col = "sg_age",     label = "Age (years)",          drop = character(0)),
  list(col = "sg_sex",     label = "Sex",                  drop = "gender_f"),
  list(col = "sg_bmi",     label = "BMI (kg/m2)",          drop = character(0)),
  list(col = "sg_diab",    label = "Diabetes",             drop = "diabetes"),
  list(col = "sg_hyper",   label = "Hypertension",         drop = "hyperten"),
  list(col = "sg_resid",   label = "Residence",            drop = "residence"),
  list(col = "sg_edu",     label = "Education",            drop = "edu_bin"),
  list(col = "sg_income",  label = "Income",               drop = character(0)),
  list(col = "sg_marital", label = "Marital status",       drop = character(0)),
  list(col = "sg_smoke",   label = "Smoking",              drop = "smoke_yn"),
  list(col = "sg_drink",   label = "Alcohol consumption",  drop = "drink_yn"),
  list(col = "sg_cvd",     label = "CVD history",          drop = character(0))
)
sg_col_all <- vapply(sg_spec, `[[`, character(1), "col")

## 输出用水平标签（0 -> 第 1 个，1 -> 第 2 个）
## ★ 若某亚组实际编码与下表不符，打印出来的 N/事件数会异常，
##   请按上一节 map_bin 的 fallback 结果核对后手动改这里
sg_labels <- list(
  sg_age     = c("<60", ">=60"),
  sg_sex     = c("Female", "Male"),
  sg_bmi     = c("<30", ">=30"),
  sg_diab    = c("No", "Yes"),
  sg_hyper   = c("No", "Yes"),
  sg_resid   = labels_of(char_src(charls, c("residence", "resid_rural"))),
  sg_edu     = c("<=High school", ">High school"),
  sg_income  = c("Low", "High"),
  sg_marital = c("No", "Yes"),
  sg_smoke   = c("No", "Yes"),
  sg_drink   = c("No", "Yes"),
  sg_cvd     = c("No", "Yes")
)

## 打印每个亚组 0/1 两层的 N / 事件数，先核对再建模
cat("\n--- 亚组水平核对（全样本层，0 / 1 两层）---\n")
for (s in sg_spec) {
  c0 <- s$col
  cat(sprintf("%-22s levels = %-28s | 0: N=%4d D=%3d | 1: N=%4d D=%3d | NA=%3d\n",
              s$label, paste(sg_labels[[c0]], collapse = " / "),
              sum(charls[[c0]] == 0, na.rm = TRUE),
              sum(charls[[c0]] == 0 & charls$death == 1, na.rm = TRUE),
              sum(charls[[c0]] == 1, na.rm = TRUE),
              sum(charls[[c0]] == 1 & charls$death == 1, na.rm = TRUE),
              sum(is.na(charls[[c0]]))))
}

## =====================================================================
## 6 · 建 survey design + B0 单一完整病例域（5295 / 589）
##     ★ need_all 不含 sg_* 列：保持与主 Cox 完全相同的域，
##       亚组变量缺失者只在该亚组分析内部排除
## =====================================================================
.junk <- utils::capture.output(
  des_dat <- svydesign(id = as.formula(paste0("~", PSU_COL)),
                       strata = as.formula(paste0("~", STRATA_COL)),
                       weights = as.formula(paste0("~", W_COL)),
                       data = charls, nest = TRUE))

v  <- des_dat$variables
need_all <- intersect(unique(c("surv_time", "death", full_cti, sd_names,
                               q_names, paste0("trend_", names(raw_spec)))),
                      names(v))
keep_all <- is.finite(v$surv_time) & v$surv_time > 0 & !is.na(v$death)
for (z in need_all) keep_all <- keep_all & !is.na(v[[z]])
.junk <- utils::capture.output(des_all <- subset(des_dat, keep_all))
d <- des_all$variables
stopifnot(all(sapply(need_all, function(z) !any(is.na(d[[z]])))))

N_B  <- nrow(d)
D_B  <- sum(d$death == 1)
PY_B <- sum(d$surv_time)
cat(sprintf("\n统一域: N=%d | 死亡=%d | 删失=%d | 人年=%.1f | PSU=%d | strata=%d\n",
            N_B, D_B, sum(d$death == 0), PY_B,
            length(unique(d[[PSU_COL]])), length(unique(d[[STRATA_COL]]))))

## =====================================================================
## 7 · 工具函数（全部 design-based）
## =====================================================================
fmt <- function(hr, lo, hi) {
  if (!all(is.finite(c(hr, lo, hi)))) return("")
  sprintf("%.3f (%.3f-%.3f)", hr, lo, hi)
}
fmt_p <- function(p) if (!is.finite(p)) "" else if (p < .001) "<0.001" else sprintf("%.3f", p)

## A2 · robust SE 不静默回退（与 B 一致）
extr_svy <- function(fit, trm) {
  if (is.null(fit)) return(rep(NA_real_, 4))
  cf <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
  if (is.null(cf) || !trm %in% rownames(cf)) return(rep(NA_real_, 4))
  b  <- as.numeric(cf[trm, "coef"])
  cn <- colnames(cf)
  rc <- grep("robust", cn, ignore.case = TRUE, value = TRUE)
  if (length(rc)) {
    se <- as.numeric(cf[trm, rc[1]]); src <- rc[1]
  } else {
    alt <- grep("^(se|std)", cn, ignore.case = TRUE, value = TRUE)
    if (!length(alt)) stop("找不到 SE 列: ", paste(cn, collapse = " | "))
    se <- as.numeric(cf[trm, alt[1]]); src <- paste0("FALLBACK:", alt[1])
    warning("robust SE 未命中，改用 ", alt[1], "; term = ", trm)
  }
  SE_SRC_USED <<- unique(c(SE_SRC_USED, src))
  pc <- grep("Pr\\(|p\\.value|^p$", cn, ignore.case = TRUE, value = TRUE)
  p  <- if (length(pc)) suppressWarnings(as.numeric(cf[trm, pc[1]])) else NA_real_
  if (!all(is.finite(c(b, se))) || se <= 0) return(rep(NA_real_, 4))
  c(exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), p)
}

## ★ 正式交互检验：完整调整模型上的 design-based Wald
##   regTermTest(fit, trm, method="Wald") 用 survey 的 robust 协方差；
##   fallback 也用 robust se 手算 z，绝不用普通 coxph 的 naive P
wald_p <- function(fit, trm) {
  if (is.null(fit)) return(NA_real_)
  r <- tryCatch(as.numeric(regTermTest(fit, trm, method = "Wald")$p)[1],
                error = function(e) NA_real_)
  if (!is.finite(r)) {
    cf <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
    if (!is.null(cf) && trm %in% rownames(cf)) {
      rc <- grep("robust", colnames(cf), ignore.case = TRUE, value = TRUE)
      b  <- as.numeric(cf[trm, "coef"])
      se <- if (length(rc)) as.numeric(cf[trm, rc[1]]) else NA_real_
      if (is.finite(b) && is.finite(se) && se > 0)
        r <- 2 * pnorm(-abs(b / se))
    }
  }
  r
}

fit_on <- function(rhs, des) {
  f <- as.formula(paste("Surv(surv_time, death) ~", rhs))
  need <- intersect(all.vars(f), names(des$variables))
  bad <- need[sapply(need, function(z) any(is.na(des$variables[[z]])))]
  if (length(bad)) return(NULL)
  tryCatch(suppressWarnings(svycoxph(f, design = des)),
           error = function(e) NULL)
}

## subset 到「该亚组变量非缺失」或「某一层」，保留域外 PSU 用于方差估计
des_noNA <- function(des, col) {
  ex <- bquote(!is.na(.(as.name(col))))
  .junk <- utils::capture.output(
    out <- tryCatch(eval(bquote(subset(des, .(ex)))), error = function(e) NULL))
  out
}
des_level <- function(des, col, v) {
  ex <- bquote(!is.na(.(as.name(col))) & .(as.name(col)) == .(v))
  .junk <- utils::capture.output(
    out <- tryCatch(eval(bquote(subset(des, .(ex)))), error = function(e) NULL))
  out
}

## =====================================================================
## 8 · 主循环：12 暴露 × 12 亚组
##     每个亚组：1 个正式交互检验 + 2 层加权 Cox + N / Deaths
## =====================================================================
summary_rows <- data.frame()

for (i in seq_len(nrow(exposures))) {
  exp_name <- exposures$name[i]
  exp_sd   <- exposures$sdvar[i]
  res_list <- list()
  p_by_sg  <- numeric(0)
  
  for (s in sg_spec) {
    sg_col  <- s$col
    cov_adj <- setdiff(full_cti, s$drop)
    
    ## 8.1 正式交互检验：完整 Model 3 调整 + exp × subgroup + design-based Wald
    rhs_int <- paste0(exp_sd, " * ", sg_col, " + ",
                      paste(cov_adj, collapse = " + "))
    des_int <- des_noNA(des_all, sg_col)
    fit_int <- if (is.null(des_int)) NULL else fit_on(rhs_int, des_int)
    int_trm <- paste0(exp_sd, ":", sg_col)
    p_int   <- wald_p(fit_int, int_trm)
    p_by_sg <- c(p_by_sg, p_int)
    
    ## 8.2 逐层加权 Cox + 样本量 / 事件数
    n_valid <- sum(!is.na(d[[sg_col]]))
    lv      <- sg_labels[[sg_col]]
    for (v in c(0L, 1L)) {
      sel    <- !is.na(d[[sg_col]]) & d[[sg_col]] == v
      n_lvl  <- sum(sel)
      d_lvl  <- sum(d$death[sel] == 1)
      
      rhs_lvl <- paste(exp_sd, "+", paste(cov_adj, collapse = " + "))
      des_lvl <- des_level(des_all, sg_col, v)
      fit_lvl <- if (is.null(des_lvl)) NULL else fit_on(rhs_lvl, des_lvl)
      h       <- extr_svy(fit_lvl, exp_sd)
      
      res_list[[length(res_list) + 1L]] <- data.frame(
        Variable  = s$label,
        Subgroup  = lv[v + 1L],
        N         = n_lvl,
        Deaths    = d_lvl,
        `N (%)`   = if (n_valid > 0) sprintf("%d (%.1f%%)", n_lvl, 100 * n_lvl / n_valid) else "-",
        `HR (95% CI)` = if (all(is.finite(h[1:3]))) fmt(h[1], h[2], h[3]) else "-",
        P         = if (is.finite(h[4])) fmt_p(h[4]) else "-",
        `P for interaction` = if (is.finite(p_int)) fmt_p(p_int) else "-",
        stringsAsFactors = FALSE, check.names = FALSE)
    }
    
    summary_rows <- rbind(summary_rows, data.frame(
      Exposure = exp_name, Subgroup = s$label,
      N_valid = n_valid, Deaths_valid = sum(d$death[!is.na(d[[sg_col]])] == 1),
      P_interaction = if (is.finite(p_int)) fmt_p(p_int) else "-",
      stringsAsFactors = FALSE))
  }
  
  ## 每个暴露内 12 个交互检验做 BH-FDR（回应多重性质疑）
  p_fdr <- p.adjust(p_by_sg, method = "BH")
  fdr_map <- setNames(p_fdr, vapply(sg_spec, `[[`, character(1), "label"))
  
  out <- do.call(rbind, res_list)
  out$Variable <- as.character(out$Variable)
  out$`P for interaction (BH)` <- ""
  for (s in sg_spec) {
    j <- which(out$Variable == s$label)[1]
    if (!is.na(j) && length(j)) {
      out$`P for interaction (BH)`[j] <- fmt_p(fdr_map[[s$label]])
    }
  }
  first_rows <- !duplicated(out$Variable) & out$Variable != ""
  out$Variable[!first_rows] <- ""
  out$`P for interaction`[!first_rows] <- ""
  out$`P for interaction (BH)`[!first_rows] <- ""
  
  fn <- file.path(SECTION_OUT, paste0("2Subgroup_interaction_", exp_name,
                                  "_Charls_AllCause_Weighted.xlsx"))
  write.xlsx(out, fn, overwrite = TRUE)
  cat(sprintf("OK %-9s | 12 亚组 | 交互 P (nominal/BH) 已写入 %s\n",
              exp_name, basename(fn)))
}
write.csv(summary_rows,
          file.path(SECTION_OUT, "Subgroup_interaction_summary.csv"),
          row.names = FALSE)

## =====================================================================
## 9 · 表注（编号交叉引用见 docs/METHODS_MAP.md）
## =====================================================================
note <- c(
  "Subgroup and interaction analyses (CHARLS, survey-weighted):",
  "",
  "All models were fitted with survey::svycoxph on the design declared in the",
  "Methods (id = communityID, 410 PSUs; strata = province x urban/rural, 52 strata;",
  "2 single-PSU strata under options(survey.lonely.psu = \"adjust\"); weights = 2011",
  "baseline blood-sample weight bio_weight2; nest = TRUE). The same common complete-case",
  sprintf("domain as the primary analysis was used (N = %d; %d deaths; %.1f person-years).",
          N_B, D_B, PY_B),
  "Participants with missing subgroup variables were excluded only within that subgroup",
  "analysis; N and Deaths are unweighted counts and are reported for every subgroup.",
  "Hazard ratios and 95% CIs were computed as exp(beta +/- 1.96 * robust SE) and P values",
  "from the design-based Wald (z) test. Subgroup-specific models were fitted by subset()",
  "on the survey design object, retaining out-of-domain PSUs for variance estimation;",
  "covariates collinear with the stratifying variable were removed from each model.",
  "Formal interaction tests were performed on the FULLY ADJUSTED model (Model 3 covariates",
  "plus the exposure x subgroup product term), using a design-based Wald test",
  "(survey::regTermTest, method = \"Wald\") rather than an ordinary likelihood-ratio or",
  "ordinary Wald test. Because every subgroup variable is binary, each test has one degree",
  "of freedom. P for interaction (BH) gives Benjamini-Hochberg FDR-adjusted values across",
  "the 12 subgroups within each exposure. Interaction tests are exploratory; subgroup",
  "estimates with insufficient events are shown as '-'. All estimates are reported as",
  "follow-up-averaged hazard ratios. No imputed values were used.")
writeLines(note, file.path(SECTION_OUT, "Subgroup_interaction_footnote.txt"))

## =====================================================================
## 10 · 核验
## =====================================================================
cat("\n--- 核验 ---\n")
cat("SE 列:", paste(SE_SRC_USED, collapse = " | "), "\n")
if (any(grepl("FALLBACK", SE_SRC_USED)))
  warning("出现 FALLBACK：robust SE 未命中，勿交稿")
cat("亚组 xlsx 数(应=12):",
    length(list.files(SECTION_OUT, "^2Subgroup_interaction_.*_Weighted\\.xlsx$")), "\n")
cat(sprintf("统一域: N=%d | 死亡=%d | 人年=%.1f\n", N_B, D_B, PY_B))
cat(sprintf("交互检验总数(应=144): %d\n", nrow(summary_rows)))
cat("缺失交互 P 数:", sum(summary_rows$P_interaction == "-"), "\n")
cat("\nOK 全部产物在", normalizePath(SECTION_OUT), "\n")
# ========== CHARLS Kaplan–Meier 生存曲线 ==========
# 参考: 文档2 (NHANES KM) + 文档1 (CHARLS 数据结构)
# 前提: 已运行文档1全部代码，全局存在数据框 dat
#        dat 包含: surv_time, death, cti_q, cti_bmi_q, cti_wc_q, cti_whtr_q

# 清空图形设备
while (!is.null(dev.list())) dev.off()

# 载包
library(survival)
library(dplyr)

# 输出文件夹
dir.create("KM_outputs_CHARLS", showWarnings = FALSE)

# 暴露列表 (名称 = 四分位因子列名)
exposures <- list(
  CTI     = "cti_q",
  CTI_BMI = "cti_bmi_q",
  CTI_WC  = "cti_wc_q",
  CTI_WHtR= "cti_whtr_q",
  CTI_ABSI= "cti_absi_q",
  CTI_RFM = "cti_rfm_q",
  CTI_BRI = "cti_bri_q",
  CTI_LAP = "cti_lap_q",
  CTI_VAI = "cti_vai_q",
  CTI_BFP = "cti_bfp_q",
  CTI_CVAI= "cti_cvai_q",
  CTI_WWI = "cti_wwi_q"
)

time_var   <- "surv_time"   # 年，来自 fu_time
status_var<- "death"        # 0/1
out_name  <- "AllCause"

# 主循环
for (exp_name in names(exposures)) {
  q_var <- exposures[[exp_name]]
  cat("\n=== Processing", exp_name, "(variable:", q_var, ") ===\n")
  
  # 检查变量是否存在
  if (!q_var %in% names(dat)) {
    cat("  ⚠️ 变量", q_var, "不在 dat 中，跳过！\n")
    next
  }
  
  # 1. 公式 ----
  form_lr <- as.formula(
    paste0("Surv(", time_var, ", ", status_var, ") ~ ", q_var)
  )
  
  # 2. Log‑rank 检验 (非加权 survdiff) ----
  diff <- tryCatch(survdiff(form_lr, data = dat), error = function(e) NULL)
  if (is.null(diff)) {
    p_val <- NA
    cat("  Survdiff 拟合失败\n")
  } else {
    p_val <- 1 - pchisq(diff$chisq, 
                        df = length(unique(dat[[q_var]])) - 1)
  }
  p_text <- ifelse(!is.na(p_val) & p_val < 0.001, "p < 0.001",
                   ifelse(!is.na(p_val), 
                          paste0("p = ", sprintf("%.3f", p_val)), 
                          "p = NA"))
  
  # 保存 Log‑rank 文本
  sink(sprintf("KM_outputs_CHARLS/LogRank_%s_%s.txt", 
               exp_name, out_name))
  if (!is.null(diff)) {
    print(diff)
    cat("\nP-value:", p_val, "\n")
  } else {
    cat("Survdiff failed.\n")
  }
  sink()
  
  # 3. 各四分位组生存概览（用于绘图数据） ----
  groups <- levels(dat[[q_var]])   # 应为 "Q1" "Q2" "Q3" "Q4"
  if (is.null(groups)) groups <- unique(dat[[q_var]])
  
  plot_df <- do.call(rbind, lapply(groups, function(g) {
    sub <- dat[dat[[q_var]] == g, ]
    if (nrow(sub) == 0) return(NULL)
    fit_q <- survfit(
      as.formula(paste0("Surv(", time_var, ", ", status_var, ") ~ 1")),
      data = sub
    )
    s <- summary(fit_q)
    data.frame(
      time     = s$time,
      n.risk   = s$n.risk,
      n.event  = s$n.event,
      survival = s$surv,
      lower95  = s$lower,
      upper95  = s$upper,
      std.err  = s$std.err,
      group    = g,
      stringsAsFactors = FALSE
    )
  }))
  
  write.csv(
    plot_df,
    sprintf("KM_outputs_CHARLS/KM_plotData_%s_%s.csv", 
            exp_name, out_name),
    row.names = FALSE
  )
  
  # 4. 全体拟合 ----
  fit_all <- survfit(form_lr, data = dat)
  
  # 5. 绘制 KM 曲线 (PDF) ----
  pdf(sprintf("KM_outputs_CHARLS/KM_preview_%s_%s.pdf",
              exp_name, out_name),
      width = 7, height = 6)
  par(mar = c(5, 4, 4, 2) + 0.1)
  plot(fit_all,
       col  = 1:4,
       lty  = 1,
       xlab = "Time (years)",
       ylab = "Survival probability",
       main = paste(exp_name, "Quartiles (All-Cause Mortality)"))
  legend("bottomleft", legend = groups, col = 1:4, lty = 1,
         title = q_var)
  if (length(p_text) == 1 && !is.na(p_text)) {
    text(max(dat[[time_var]], na.rm = TRUE) * 0.6, 0.9,
         p_text, cex = 0.9)
  }
  dev.off()
  
  # 6. 另存 PNG ----
  png(sprintf("KM_outputs_CHARLS/KM_preview_%s_%s.png",
              exp_name, out_name),
      width = 7, height = 6, units = "in", res = 300)
  par(mar = c(5, 4, 4, 2) + 0.1)
  plot(fit_all,
       col  = 1:4,
       lty  = 1,
       xlab = "Time (years)",
       ylab = "Survival probability",
       main = paste(exp_name, "Quartiles (All-Cause Mortality)"))
  legend("bottomleft", legend = groups, col = 1:4, lty = 1,
         title = q_var)
  if (length(p_text) == 1 && !is.na(p_text)) {
    text(max(dat[[time_var]], na.rm = TRUE) * 0.6, 0.9,
         p_text, cex = 0.9)
  }
  dev.off()
  
  # 7. 另存 TIFF ----
  tiff(sprintf("KM_outputs_CHARLS/KM_preview_%s_%s.tiff",
               exp_name, out_name),
       width = 7, height = 6, units = "in", res = 600, compression = "lzw")
  par(mar = c(5, 4, 4, 2) + 0.1)
  plot(fit_all,
       col  = 1:4,
       lty  = 1,
       xlab = "Time (years)",
       ylab = "Survival probability",
       main = paste(exp_name, "Quartiles (All-Cause Mortality)"))
  legend("bottomleft", legend = groups, col = 1:4, lty = 1,
         title = q_var)
  if (length(p_text) == 1 && !is.na(p_text)) {
    text(max(dat[[time_var]], na.rm = TRUE) * 0.6, 0.9,
         p_text, cex = 0.9)
  }
  dev.off()
  
  cat("  √", exp_name, "vs", out_name, "完成\n")
}

cat("\n✅ 所有 CHARLS KM 分析已完成！请检查 KM_outputs_CHARLS/ 文件夹。\n")
cat("  包含: LogRank txt / KM_plotData csv / KM_preview pdf & png\n")
# ========== CHARLS Kaplan–Meier 生存曲线（修正版） ==========
# ========== CHARLS Kaplan–Meier 生存曲线（修正版） ==========
while (!is.null(dev.list())) dev.off()
library(survival)
library(dplyr)

dir.create("KM_outputs_CHARLS", showWarnings = FALSE)

exposures <- list(
  CTI     = "cti_q_f",
  CTI_BMI = "cti_bmi_q_f",
  CTI_WC  = "cti_wc_q_f",
  CTI_WHtR= "cti_whtr_q_f",
  CTI_ABSI= "cti_absi_q_f",
  CTI_RFM = "cti_rfm_q_f",
  CTI_BRI = "cti_bri_q_f",
  CTI_LAP = "cti_lap_q_f",
  CTI_VAI = "cti_vai_q_f",
  CTI_BFP = "cti_bfp_q_f",
  CTI_CVAI= "cti_cvai_q_f",
  CTI_WWI = "cti_wwi_q_f"
)

time_var   <- "fu_time"
status_var <- "death_status"
out_name   <- "AllCause"

for (exp_name in names(exposures)) {
  q_var <- exposures[[exp_name]]
  cat("\n=== Processing", exp_name, "(variable:", q_var, ") ===\n")
  
  if (!q_var %in% names(dat)) {
    cat("  ⚠️ 变量", q_var, "不在 dat 中，跳过！\n"); next
  }
  
  dat[[q_var]] <- as.factor(dat[[q_var]])
  form_lr <- as.formula(paste0("Surv(", time_var, ", ", status_var, ") ~ ", q_var))
  
  diff <- tryCatch(survdiff(form_lr, data = dat), error = function(e) NULL)
  if (is.null(diff)) { p_val <- NA; cat("  Survdiff 拟合失败\n")
  } else { p_val <- 1 - pchisq(diff$chisq, df = nlevels(dat[[q_var]]) - 1) }
  
  p_text <- ifelse(!is.na(p_val) & p_val < 0.001, "p < 0.001",
                   ifelse(!is.na(p_val), paste0("p = ", sprintf("%.3f", p_val)), "p = NA"))
  
  sink(sprintf("KM_outputs_CHARLS/LogRank_%s_%s.txt", exp_name, out_name))
  if (!is.null(diff)) { print(diff); cat("\nP-value:", p_val, "\n")
  } else cat("Survdiff failed.\n"); sink()
  
  groups <- levels(dat[[q_var]])
  plot_df <- do.call(rbind, lapply(groups, function(g) {
    sub <- dat[dat[[q_var]] == g, ]
    if (nrow(sub) == 0) return(NULL)
    fit_q <- survfit(as.formula(paste0("Surv(", time_var, ", ", status_var, ") ~ 1")), data = sub)
    s <- summary(fit_q)
    data.frame(time=s$time, n.risk=s$n.risk, n.event=s$n.event, survival=s$surv,
               lower95=s$lower, upper95=s$upper, std.err=s$std.err, group=g, stringsAsFactors=FALSE)
  }))
  write.csv(plot_df, sprintf("KM_outputs_CHARLS/KM_plotData_%s_%s.csv", exp_name, out_name), row.names=FALSE)
  
  fit_all <- survfit(form_lr, data = dat)
  
  # PDF
  pdf(sprintf("KM_outputs_CHARLS/KM_preview_%s_%s.pdf", exp_name, out_name), width=7, height=6)
  par(mar=c(5,4,4,2)+0.1)
  plot(fit_all, col=1:4, lty=1, xlab="Time (years)", ylab="Survival probability",
       main=paste(exp_name, "Quartiles (All-Cause Mortality)"))
  legend("bottomleft", legend=groups, col=1:4, lty=1, title=paste0(exp_name, "_Q"))
  if (length(p_text)==1 && !is.na(p_text)) text(max(dat[[time_var]],na.rm=TRUE)*0.6, 0.9, p_text, cex=0.9)
  dev.off()
  
  # PNG
  png(sprintf("KM_outputs_CHARLS/KM_preview_%s_%s.png", exp_name, out_name), width=7, height=6, units="in", res=300)
  par(mar=c(5,4,4,2)+0.1)
  plot(fit_all, col=1:4, lty=1, xlab="Time (years)", ylab="Survival probability",
       main=paste(exp_name, "Quartiles (All-Cause Mortality)"))
  legend("bottomleft", legend=groups, col=1:4, lty=1, title=paste0(exp_name, "_Q"))
  if (length(p_text)==1 && !is.na(p_text)) text(max(dat[[time_var]],na.rm=TRUE)*0.6, 0.9, p_text, cex=0.9)
  dev.off()
  
  # TIFF
  tiff(sprintf("KM_outputs_CHARLS/KM_preview_%s_%s.tiff", exp_name, out_name), width=7, height=6, units="in", res=600, compression="lzw")
  par(mar=c(5,4,4,2)+0.1)
  plot(fit_all, col=1:4, lty=1, xlab="Time (years)", ylab="Survival probability",
       main=paste(exp_name, "Quartiles (All-Cause Mortality)"))
  legend("bottomleft", legend=groups, col=1:4, lty=1, title=paste0(exp_name, "_Q"))
  if (length(p_text)==1 && !is.na(p_text)) text(max(dat[[time_var]],na.rm=TRUE)*0.6, 0.9, p_text, cex=0.9)
  dev.off()
  
  cat("  √", exp_name, "vs", out_name, "完成 (p =", round(p_val,4), ")\n")
}
cat("\n✅ 所有 CHARLS KM 分析已完成！请检查 KM_outputs_CHARLS/ 文件夹。\n")
###############################################################################
# CHARLS · 加权 Kaplan-Meier 生存曲线（统一标题 / 图例 / 术语版）
#
# 口径：B 域 5,295 / 589 死亡 / 46,028.8 人年；time_years x 12 = time_months
# 依据：Reviewer 1 · Comment 4（曲线类型 / 风险人数 / 事件数 / CI）
#       Reviewer 1 · Minor 2（拼写、连写词、术语统一）
# 配套规范：图表术语与标题统一规范.md（NHANES 三套曲线下一轮照此常量区改）
#
# 本轮相对上一版的 6 处改动
#  ① 主标题 -> 'CTI-ABSI  All-cause mortality'（两队列所有曲线统一格式）
#  ② 曲线类型声明从主标题移出，改为图内小字 + 图注/表注完整一句；
#     '1-S' 连写改为 'one minus survival'
#  ③ y 轴：', S(t)' 后缀删除，统一为 'Survey-weighted survival probability'
#  ④ 风险表左列头固化为 'Time (mo)'
#  ⑤ 图内 log-rank 文本统一为 'Design-based log-rank p ...'
#  ⑥ 图注/表注清理连写词；末尾加禁用词自检
#
# ★ 作为 NHANES 模板：图例 'Q1  (events = 235)' 事件数直接跟在 Q 后面，
#   不单独占图下方；下 panel 风险人数 / 累积事件数 / 逐点 95% CI 阴影带
#
# 输出目录 KM_outputs_CHARLS_weighted/ 会被覆盖；旧图作废、不进补充材料。
###############################################################################

while (!is.null(dev.list())) dev.off()
library(survey)
library(survival)
library(dplyr)
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)

## =====================================================================
## 0-A · 路径与设计
## =====================================================================
CSV_PATH   <- "charls_merged_weighted.csv"
SECTION_OUT <- file.path(OUT_DIR, "KM_outputs_CHARLS_weighted")
W_COL      <- "W_bio_weight2"
PSU_COL    <- "COMM7"
STRATA_COL <- "STRATA"
dir.create(SECTION_OUT, showWarnings = FALSE, recursive = TRUE)
