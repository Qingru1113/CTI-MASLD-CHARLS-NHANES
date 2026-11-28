# ============================================================================
# 13_competing_risk_calibration.R
# Role:    Prediction evaluation
# Content: Aalen-Johansen CIF for absolute risk; Fine-Gray; full-distribution rebuild
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


## 3a 全因：H_c(t0) 是「均值协变量处」累积风险，risk = exp(β'(x-xbar))
##          H(t0|x) = H_c(t0) * risk；p = 1 - exp(-H(t0|x))
predict_risk_ac <- function(dd, t0, marker, adj) {
  f  <- coxph(as.formula(paste("Surv(T, d_ac) ~", rhs(c(marker, adj)))),
              data = dd, x = TRUE, y = TRUE)
  bh <- basehaz(f, centered = TRUE)                # ★ v2: 原 centered = FALSE
  Hc <- step_eval(bh$time, bh$hazard, t0)
  rk <- predict(f, newdata = dd, type = "risk")   # ★ v2: 原 type = "lp" + exp()
  p  <- 1 - exp(-as.numeric(Hc) * rk)
  list(p = pmin(pmax(p, 1e-8), 1 - 1e-8), fit = f)
}

## 3b CVD：两个 cause-specific Cox → Aalen-Johansen CIF（不是 1-KM）
##   dΛ1(u|x) = r1 * dH1c(u)；S(u-|x) = exp(-r1*H1p - r2*H2p)
##   p1(t0|x) = Σ_{u≤t0} S(u-|x) * r1 * dH1c(u)
predict_risk_cvd <- function(dd, t0, marker, adj) {
  fo <- paste("~", rhs(c(marker, adj)))
  f1 <- coxph(as.formula(paste0("Surv(T, d_cr == 1) ", fo)),
              data = dd, x = TRUE, y = TRUE)
  f2 <- coxph(as.formula(paste0("Surv(T, d_cr == 2) ", fo)),
              data = dd, x = TRUE, y = TRUE)
  b1 <- basehaz(f1, centered = TRUE)              # ★ v2
  b2 <- basehaz(f2, centered = TRUE)              # ★ v2
  tt <- sort(unique(c(b1$time[b1$time <= t0], b2$time[b2$time <= t0])))
  if (!length(tt)) return(list(p = rep(0, nrow(dd)), fit = list(f1, f2)))
  H1 <- step_eval(b1$time, b1$hazard, tt)
  H2 <- step_eval(b2$time, b2$hazard, tt)
  dH1 <- diff(c(0, H1))
  H1p <- c(0, H1[-length(H1)])
  H2p <- c(0, H2[-length(H2)])
  r1 <- predict(f1, newdata = dd, type = "risk")  # ★ v2
  r2 <- predict(f2, newdata = dd, type = "risk")  # ★ v2
  out <- numeric(length(r1))
  for (s in seq(1L, length(r1), by = 1000L)) {
    ii <- s:min(s + 999L, length(r1))
    Spr <- exp(-outer(r1[ii], H1p) - outer(r2[ii], H2p))
    out[ii] <- r1[ii] * as.numeric(Spr %*% dH1)
  }
  list(p = pmin(pmax(out, 1e-8), 1 - 1e-8), fit = list(f1, f2))
}

predict_risk <- function(kind, dd, t0, adj) {
  if (kind == "ac") {
    predict_risk_ac(dd, t0, WINNER[["ac"]], adj)
  } else {
    predict_risk_cvd(dd, t0, WINNER[["cvd"]], adj)
  }
}

## 3c 官方路径核对：解析式 vs survfit(f, newdata=...) 在 t0 的 S（抽 300 人）
##     这一步与计算无关，只用来证明 centered/risk 已配套；应 < 1e-4
verify_risk_scaling <- function(dd, t0, marker, adj, n_chk = 300L) {
  ii <- seq_len(min(n_chk, nrow(dd)))
  f  <- coxph(as.formula(paste("Surv(T, d_ac) ~", rhs(c(marker, adj)))),
              data = dd, x = TRUE, y = TRUE)
  bh <- basehaz(f, centered = TRUE)
  Hc <- step_eval(bh$time, bh$hazard, t0)
  rk <- predict(f, newdata = dd[ii, , drop = FALSE], type = "risk")
  p_analytic <- 1 - exp(-as.numeric(Hc) * rk)
  sf <- survfit(f, newdata = dd[ii, , drop = FALSE])
  p_survfit  <- 1 - as.numeric(summary(sf, times = t0)$surv)
  md <- max(abs(p_analytic - p_survfit), na.rm = TRUE)
  cat(sprintf("  [核对] 解析式 vs survfit 官方路径 (n=%d) 最大差 = %.6f（应 < 1e-4）\n",
              length(ii), md))
  invisible(md)
}
verify_risk_scaling(dat, CAL_HORIZONS[1], WINNER[["ac"]], ADJUST_VARS)

## ===================== 4. 校准统计量（v1 正确，未改） =====================
cal_core <- function(p, w, y, breaks = NULL, nbin = N_BINS) {
  if (is.null(breaks))
    breaks <- unique(quantile(p, probs = seq(0, 1, length.out = nbin + 1L)))
  g <- cut(p, breaks = breaks, include.lowest = TRUE, labels = FALSE)
  nb <- max(g, na.rm = TRUE)
  pred <- obs <- W <- nn <- numeric(nb)
  for (j in seq_len(nb)) {
    i <- which(g == j)
    W[j] <- sum(w[i]); nn[j] <- length(i)
    pred[j] <- if (W[j] > 0) sum(w[i] * p[i]) / W[j] else NA_real_
    obs[j]  <- if (W[j] > 0) sum(w[i] * y[i]) / W[j] else NA_real_
  }
  pc  <- pmin(pmax(p, 1e-6), 1 - 1e-6)
  lp  <- qlogis(pc)
  keep <- w > 0
  fs  <- glm(y[keep] ~ lp[keep], family = binomial(), weights = w[keep])
  fi  <- glm(y[keep] ~ offset(lp[keep]), family = binomial(), weights = w[keep])
  slope <- unname(coef(fs)[2])
  citl  <- unname(coef(fi)[1])
  BS   <- mean(w * (y - p)^2)
  p0   <- sum(w * y) / sum(w)
  BS0  <- mean(w * (y - p0)^2)
  list(breaks = breaks, bin = seq_len(nb), pred = pred, obs = obs,
       W = W, n = nn, slope = slope, citl = citl,
       BS = BS, BS0 = BS0, IPA = 1 - BS / BS0)
}

## ===================== 5. 主分析：点估计 + 图 + bootstrap CI =====================
q95 <- function(z) quantile(z, c(.025, .975), na.rm = TRUE)
pb_new <- function(total, label) { e <- new.env(); e$total <- total; e$i <- 0L
e$t0 <- Sys.time(); cat(sprintf("\n[%s] 0/%d | %s\n",
                                format(Sys.time(), "%H:%M:%S"), total, label)); flush.console(); e }
pb_tick <- function(pb, what, every = 1L) {
  pb$i <- pb$i + 1L
  if (pb$i %% every != 0L && pb$i != pb$total) return(invisible(NULL))
  el <- as.numeric(difftime(Sys.time(), pb$t0, units = "secs"))
  cat(sprintf("\r  [%d/%d] %-26s | %6.1fs", pb$i, pb$total,
              substr(what, 1, 26), el)); flush.console()
  if (pb$i == pb$total) cat("\n"); invisible(NULL) }

one_setting <- function(kind, o_label, t0) {
  d0 <- if (kind == "ac") dat$d_ac else dat$d_cr
  Gf <- make_Gf(fit_cens_km(dat$T, d0))
  rw <- make_risk_weights(dat$T, d0, t0, Gf)
  pr <- predict_risk(kind, dat, t0, ADJUST_VARS)
  z  <- cal_core(pr$p, rw$w, rw$y)
  point <- list(z = z, rw = rw, p = pr$p)
  cat(sprintf("  预测风险范围 %.5f - %.5f | 加权观测率范围 %.5f - %.5f\n",
              min(pr$p), max(pr$p),
              min(z$obs, na.rm = TRUE), max(z$obs, na.rm = TRUE)))
  if (z$IPA < 0) warning("IPA 为负：模型 Brier 差于 null 模型，请检查风险尺度",
                         call. = FALSE)
  do_boot <- (t0 %in% BOOT_HORIZONS)
  if (do_boot) {
    set.seed(CAL_SEED + if (kind == "ac") 0L else 1L)
    pb <- pb_new(B_CAL, sprintf("calibration bootstrap | %s | %d mo", o_label, t0))
    S <- matrix(NA_real_, B_CAL, 4,
                dimnames = list(NULL, c("slope","citl","BS","IPA")))
    OB <- matrix(NA_real_, B_CAL, length(z$bin))
    every <- if (B_CAL > 100) 10L else 1L
    for (b in seq_len(B_CAL)) {
      idx <- sample.int(nrow(dat), nrow(dat), replace = TRUE)
      db <- dat[idx, , drop = FALSE]
      dl <- if (kind == "ac") db$d_ac else db$d_cr
      Gb <- make_Gf(fit_cens_km(db$T, dl))
      wb <- make_risk_weights(db$T, dl, t0, Gb)
      pb_r <- tryCatch(predict_risk(kind, db, t0, ADJUST_VARS)$p,
                       error = function(e) rep(NA_real_, nrow(db)))
      zb <- NULL
      if (!anyNA(pb_r))
        zb <- tryCatch(cal_core(pb_r, wb$w, wb$y, breaks = z$breaks),
                       error = function(e) NULL)
      if (!is.null(zb)) {
        S[b, ] <- c(zb$slope, zb$citl, zb$BS, zb$IPA)
        if (length(zb$obs) == ncol(OB)) OB[b, ] <- zb$obs
      }
      pb_tick(pb, sprintf("rep %d/%d", b, B_CAL), every = every)
    }
    point$S <- S; point$OB <- OB
  }
  point
}

metric_row <- function(kind, o_label, t0, o) {
  z <- o$z
  d0 <- dat$d_cr
  if (kind == "ac") d0 <- dat$d_ac
  ci <- function(col) {
    if (!is.null(o$S)) return(q95(o$S[, col]))
    c(NA, NA)
  }
  cs <- ci("slope"); cc <- ci("citl"); cb <- ci("BS"); cp <- ci("IPA")
  risk_model <- "cause-specific Cox x2 -> Aalen-Johansen CIF (NOT 1-KM)"
  if (kind == "ac") risk_model <- "Cox -> 1 - S(t0|x)"
  data.frame(
    Outcome = o_label, `Horizon (months)` = t0,
    N = nrow(dat),
    `Cause-specific events` = o$rw$n_case,
    `Competing events` = o$rw$n_comp,
    `Censored before horizon` = sum(dat$T <= t0 & d0 == 0),
    `Risk model` = risk_model,
    `Calibration-in-the-large (logit)` = round(z$citl, 4),
    `Intercept (95% CI)` = sprintf("%.4f (%.4f to %.4f)", z$citl, cc[1], cc[2]),
    `Calibration slope` = round(z$slope, 4),
    `Slope (95% CI)` = sprintf("%.4f (%.4f to %.4f)", z$slope, cs[1], cs[2]),
    `Brier score` = round(z$BS, 5),
    `Brier (95% CI)` = sprintf("%.5f (%.5f to %.5f)", z$BS, cb[1], cb[2]),
    `Brier (null model)` = round(z$BS0, 5),
    `Scaled Brier / IPA` = round(z$IPA, 4),
    `IPA (95% CI)` = sprintf("%.4f (%.4f to %.4f)", z$IPA, cp[1], cp[2]),
    `Variance estimator` = sprintf(
      "paired nonparametric bootstrap B=%d; censoring KM G(t), risk model, predicted CIF and calibration bins all re-estimated per replicate", B_CAL),
    `CI type` = "bootstrap percentile (2.5th/97.5th), NOT Wald",
    check.names = FALSE, stringsAsFactors = FALSE)
}

bin_rows <- function(o_label, t0, o) {
  z <- o$z
  ob_ci <- NULL
  if (!is.null(o$OB)) ob_ci <- apply(o$OB, 2, q95, simplify = TRUE)
  obs_ci_txt <- NA_character_
  if (!is.null(ob_ci))
    obs_ci_txt <- sprintf("%.5f (%.5f to %.5f)", z$obs, ob_ci[1, ], ob_ci[2, ])
  data.frame(
    Outcome = o_label, `Horizon (months)` = t0, Bin = z$bin,
    N = z$n, `Weighted N` = round(z$W, 1),
    `Mean predicted risk` = round(z$pred, 5),
    `Weighted observed risk` = round(z$obs, 5),
    `Observed risk (95% CI)` = obs_ci_txt,
    check.names = FALSE, stringsAsFactors = FALSE)
}

make_cal_plot <- function(o_label, t0, o, stem) {
  z <- o$z
  d <- data.frame(pred = z$pred, obs = z$obs)
  lim <- c(0, 1)
  if (AXIS_FREE) {
    hi <- max(c(z$pred, z$obs), na.rm = TRUE) * 1.10
    lim <- c(0, min(1, max(hi, 0.05)))
  }
  brk <- unique(round(seq(0, lim[2], length.out = 6), 3))
  p <- ggplot(d, aes(x = pred, y = obs)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "grey55", linewidth = 0.8) +
    geom_line(color = "#D55E00", linewidth = 1.1) +
    geom_point(color = "#0072B2", size = 2.4) +
    scale_x_continuous(name = "Predicted absolute risk",
                       breaks = brk, limits = lim, expand = c(0, 0)) +
    scale_y_continuous(name = "Observed absolute risk (censoring-adjusted)",
                       breaks = brk, limits = lim, expand = c(0, 0)) +
    coord_fixed(ratio = 1) +
    labs(title = sprintf("%s | %d months", o_label, t0)) +
    theme_classic(base_size = 10, base_family = "sans") +
    theme(
      plot.title = element_text(size = 10, face = "bold", hjust = 0.5,
                                margin = margin(b = 5)),
      axis.line = element_line(linewidth = 0.8, color = "black"),
      axis.ticks = element_line(linewidth = 0.8, color = "black"),
      axis.ticks.length = unit(3, "pt"),
      axis.text = element_text(size = 9, face = "bold", color = "black"),
      axis.title = element_text(size = 10, face = "bold"),
      plot.margin = margin(t = 5, r = 6, b = 5, l = 5))
  if (EXPORT_TIFF) {
    tiff(fp(paste0(stem, ".tiff")), width = FIG_W, height = FIG_H,
         units = "in", res = 600, compression = "lzw"); print(p); dev.off() }
  if (EXPORT_PDF) {
    pdf(fp(paste0(stem, ".pdf")), width = FIG_W, height = FIG_H)
    print(p); dev.off() }
  if (EXPORT_PNG) {
    png(fp(paste0(stem, ".png")), width = FIG_W, height = FIG_H,
        units = "in", res = 600); print(p); dev.off() }
  invisible(p)
}

settings <- list(
  list(kind = "ac",  label = "All-cause mortality",      tag = "AllCause"),
  list(kind = "cvd", label = "Cardiovascular mortality", tag = "CVD"))
all_metrics <- list(); all_bins <- list(); k <- 0L
for (t0 in CAL_HORIZONS) {
  for (s in settings) {
    k <- k + 1L
    cat(sprintf("\n=== %s | %d months ===\n", s$label, t0))
    o <- one_setting(s$kind, s$label, t0)
    all_metrics[[k]] <- metric_row(s$kind, s$label, t0, o)
    all_bins[[k]]    <- bin_rows(s$label, t0, o)
    make_cal_plot(s$label, t0, o,
                  sprintf("NHANES_Calibration_%s_%dm", s$tag, t0))
    cat(sprintf("  slope=%.3f  intercept(logit)=%.3f  Brier=%.5f  IPA=%.3f\n",
                o$z$slope, o$z$citl, o$z$BS, o$z$IPA))
  }
}
metrics <- bind_rows(all_metrics); bins <- bind_rows(all_bins)
write.csv(metrics, fp("Supp_Table_Calibration_metrics.csv"), row.names = FALSE, na = "NA")
write.csv(bins,    fp("Supp_Table_Calibration_bins.csv"),    row.names = FALSE, na = "NA")
cat(sprintf("\n已写出：%s / %s\n",
            fp("Supp_Table_Calibration_metrics.csv"),
            fp("Supp_Table_Calibration_bins.csv")))
print(metrics[, c("Outcome","Horizon (months)","Calibration slope","Slope (95% CI)",
                  "Brier score","Brier (95% CI)","Scaled Brier / IPA")],
      row.names = FALSE)

## ===================== 6. 英文图注 / 表注（编号留空） =====================
cat("\n================ 英文图注 / 表注 ================\n")
cat(sprintf(
  "%s. Calibration of the %d-month absolute risk predicted from the prespecified
index in NHANES, for all-cause mortality and cardiovascular mortality. Predicted
risk was 1 - S(t0|x) from a Cox model for all-cause death, and the Aalen-Johansen
cumulative incidence of cardiovascular death obtained by combining the two
cause-specific Cox models (cause 1 = CVD, cause 2 = non-cardiovascular death);
1 - Kaplan-Meier was not used. Observed risk in each of %d bins of predicted risk
was estimated with inverse-probability-of-censoring weights, with G(t) from a
marginal Kaplan-Meier of censoring evaluated at G(t-). Non-cardiovascular deaths
before the horizon were retained as y = 0 with weight 1/G(T-), i.e. treated as a
competing event rather than as censoring. Points show binned weighted observed
risk, the solid line the calibration curve and the dashed grey line perfect
calibration. Calibration-in-the-large, calibration slope, the IPCW Brier score
and the scaled Brier (IPA), each with paired-bootstrap percentile 95%% confidence
intervals (B = %d; G(t), the risk model, predicted CIF and calibration bins were
all re-estimated within every replicate), are reported %s. The variance estimator
for all intervals is the paired nonparametric bootstrap, not a DeLong or
influence-function Wald variance; this is the same estimator used for the paired
delta-AUC comparisons that replaced the previous all-P < 0.001 reporting.
", fig_ref, CAL_HORIZONS[1], N_BINS, B_CAL, tab_ref))
cat("==================================================\n")
cat("提示 1：v1 的 Supp_Table_Calibration_*.csv 会被本版覆盖，请勿拿 v1 结果写回复信。\n")
cat("提示 2：Weighted observed risk / Observed risk (95% CI) 两列应逐位不变；\n")
cat("        只有 Mean predicted risk、CITL、slope、Brier、IPA 与图会变。这是修对位置的标志。\n")

## ① 指标显示名（与 WINNER 同源，改 WINNER 时两张表自动同步）
index_disp <- function(kind) {
  nm <- WINNER[[kind]]
  if (nzchar(VAR_SUFFIX)) nm <- sub(paste0(VAR_SUFFIX, "$"), "", nm)
  if (nm %in% names(mk_lab)) unname(mk_lab[[nm]]) else nm
}

## ② metric_row()：新增 Index 列 + All-cause 措辞修正
metric_row <- function(kind, o_label, t0, o) {
  z  <- o$z
  d0 <- if (kind == "ac") dat$d_ac else dat$d_cr
  ci <- function(col) if (!is.null(o$S)) q95(o$S[, col]) else c(NA, NA)
  cs <- ci("slope"); cc <- ci("citl"); cb <- ci("BS"); cp <- ci("IPA")
  risk_model <- "cause-specific Cox x2 -> Aalen-Johansen CIF (NOT 1-KM)"
  if (kind == "ac") risk_model <- "Cox -> 1 - S(t0|x)"
  pred_txt <- if (kind == "ac") "predicted absolute risk" else "predicted CIF"
  
  data.frame(
    Outcome = o_label,
    Index   = index_disp(kind),                       # ★ 新增
    `Horizon (months)` = t0, N = nrow(dat),
    `Cause-specific events` = o$rw$n_case,
    `Competing events` = o$rw$n_comp,
    `Censored before horizon` = sum(dat$T <= t0 & d0 == 0),
    `Risk model` = risk_model,
    `Calibration-in-the-large (logit)` = round(z$citl, 4),
    `Intercept (95% CI)` = sprintf("%.4f (%.4f to %.4f)", z$citl, cc[1], cc[2]),
    `Calibration slope` = round(z$slope, 4),
    `Slope (95% CI)` = sprintf("%.4f (%.4f to %.4f)", z$slope, cs[1], cs[2]),
    `Brier score` = round(z$BS, 5),
    `Brier (95% CI)` = sprintf("%.5f (%.5f to %.5f)", z$BS, cb[1], cb[2]),
    `Brier (null model)` = round(z$BS0, 5),
    `Scaled Brier / IPA` = round(z$IPA, 4),
    `IPA (95% CI)` = sprintf("%.4f (%.4f to %.4f)", z$IPA, cp[1], cp[2]),
    `Variance estimator` = sprintf(
      "paired nonparametric bootstrap B=%d; censoring KM G(t), risk model, %s and calibration bins all re-estimated per replicate",
      B_CAL, pred_txt),
    `CI type` = "bootstrap percentile (2.5th/97.5th), NOT Wald",
    check.names = FALSE, stringsAsFactors = FALSE)
}

## ③ bin_rows()：签名必须加 kind，否则取不到指标名
bin_rows <- function(kind, o_label, t0, o) {
  z <- o$z
  ob_ci <- NULL
  if (!is.null(o$OB)) ob_ci <- apply(o$OB, 2, q95, simplify = TRUE)
  obs_ci_txt <- NA_character_
  if (!is.null(ob_ci))
    obs_ci_txt <- sprintf("%.5f (%.5f to %.5f)", z$obs, ob_ci[1, ], ob_ci[2, ])
  data.frame(
    Outcome = o_label,
    Index   = index_disp(kind),                       # ★ 新增
    `Horizon (months)` = t0, Bin = z$bin,
    N = z$n, `Weighted N` = round(z$W, 1),
    `Mean predicted risk` = round(z$pred, 5),
    `Weighted observed risk` = round(z$obs, 5),
    `Observed risk (95% CI)` = obs_ci_txt,
    check.names = FALSE, stringsAsFactors = FALSE)
}

## 主循环调用处
all_metrics[[k]] <- metric_row(s$kind, s$label, t0, o)
all_bins[[k]]    <- bin_rows(s$kind, s$label, t0, o)   # ★ 补 s$kind
if (isTRUE(DRAW_LEGACY_PLOT))                            # ★ 默认 FALSE
  make_cal_plot(s$label, t0, o, sprintf("NHANES_Calibration_%s_%dm", s$tag, t0))

## ⑥ 执行块：默认零重跑
if (isTRUE(REBUILD_FROM_SCRATCH)) run_full_rebuild() else patch_existing_csv()
notes <- build_notes(B_CAL, N_BINS, CAL_HORIZONS[1], tab_ref, fig_ref)
writeLines(notes$fig, fp("NHANES_calibration_figure_legend.txt"))
writeLines(notes$tab, fp("NHANES_calibration_table_footnote.txt"))
###############################################################################
# NHANES 校准表 · 加 Index 列【独立补丁 / 零依赖 / 可直接整段粘贴】
#
# 用途：给已交付的两张 CSV 补「指标名」列，并修 All-cause 行的措辞。
#   · 不重跑 bootstrap、不拟合模型、不出图、不需要 cohort
#   · 不依赖 dplyr / survival / ggplot2，只用 base R
#   · 不改动任何数值（CITL / slope / Brier / IPA / bins 逐格原样）
#   · 幂等：重复运行不会叠加出多个 Index 列
#
# 指标映射与校准脚本 WINNER 一致：
#   ac  -> CTI-ABSI   (All-cause mortality)
#   cvd -> CTI-CVAI   (Cardiovascular mortality)
#
# 运行：把下面整段一次粘贴进 R 控制台，或 source("NHANES_校准表_加Index列_独立补丁.R")
# 若两张 CSV 不在下面三个默认位置，改 CSV_DIR <- "你的目录" 即可。
###############################################################################

## ---- 0. 只在这里改路径（留空 = 自动查找） ----
CSV_DIR <- ""     # optional external CSV folder; defaults to the working directory

F_METRICS <- "Supp_Table_Calibration_metrics.csv"
F_BINS    <- "Supp_Table_Calibration_bins.csv"

## ---- 1. 定位两张 CSV ----
find_csv <- function(f) {
  cands <- character(0)
  if (nzchar(CSV_DIR)) cands <- c(cands, file.path(CSV_DIR, f))
  cands <- c(cands,
             file.path("NHANES_calibration_out", f),  # 校准脚本默认输出目录
             f,                                      # 当前工作目录
             file.path("..", f))
  hit <- cands[file.exists(cands)]
  if (!length(hit))
    stop("找不到 ", f, "：请把 CSV_DIR 设为两张 CSV 所在目录。\n",
         "已尝试：", paste(cands, collapse = " | "))
  normalizePath(hit[1])
}

fm <- find_csv(F_METRICS)
fb <- find_csv(F_BINS)
cat("[路径] metrics :", fm, "\n")
cat("[路径] bins    :", fb, "\n")

## ---- 2. 读入（保留原列名与原数值文本） ----
m <- read.csv(fm, check.names = FALSE, stringsAsFactors = FALSE)
b <- read.csv(fb, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(m) == 2L, nrow(b) == 20L,
          "Outcome" %in% names(m), "Outcome" %in% names(b))

## 备份原始数值，用于收尾逐格校验
## metrics 的 Variance estimator 会在第 5 步改措辞，故对比时排除该列
m_num_before <- m[, setdiff(names(m), c("Outcome", "Variance estimator")), drop = FALSE]
## bins 不改任何文本，除 Outcome 外全部纳入对比
b_num_before <- b[, setdiff(names(b), "Outcome"), drop = FALSE]

## ---- 3. 指标名映射 ----
INDEX_MAP <- c("All-cause mortality"      = "CTI-ABSI",
               "Cardiovascular mortality" = "CTI-CVAI")
lab <- function(x) unname(INDEX_MAP[as.character(x)])
stopifnot(!anyNA(lab(m$Outcome)), !anyNA(lab(b$Outcome)))

## ---- 4. 把 Index 插到 Outcome 之后（base R 版 relocate，幂等） ----
insert_after <- function(df, after, newcol, values) {
  df[[newcol]] <- NULL                      # 先删，保证幂等
  nm <- names(df)
  i  <- match(after, nm)
  stopifnot(!is.na(i))
  df[[newcol]] <- values                   # 临时加在末尾
  df[, c(nm[seq_len(i)], newcol, nm[setdiff(seq_along(nm), seq_len(i))]), drop = FALSE]
}

m <- insert_after(m, "Outcome", "Index", lab(m$Outcome))
b <- insert_after(b, "Outcome", "Index", lab(b$Outcome))

## ---- 5. All-cause 行：预测的是 1 - S(t0|x)，不是 CIF ----
if ("Variance estimator" %in% names(m)) {
  i <- m$Outcome == "All-cause mortality"
  m$`Variance estimator`[i] <- sub("predicted CIF", "predicted absolute risk",
                                   m$`Variance estimator`[i], fixed = TRUE)
}

## ---- 6. 校验：数值逐格未变 ----
stopifnot(
  identical(m$Index[m$Outcome == "All-cause mortality"],      "CTI-ABSI"),
  identical(m$Index[m$Outcome == "Cardiovascular mortality"], "CTI-CVAI"),
  sum(b$Index == "CTI-ABSI") == 10L,
  sum(b$Index == "CTI-CVAI") == 10L,
  identical(m[, setdiff(names(m), c("Outcome", "Index", "Variance estimator")), drop = FALSE],
            m_num_before),
  identical(b[, setdiff(names(b), c("Outcome", "Index")), drop = FALSE],
            b_num_before)
)

## ---- 7. 写回（覆盖原文件；如需留底，先把第 8 步的 out 路径改成同名前缀） ----
write.csv(m, fm, row.names = FALSE, na = "NA")
write.csv(b, fb, row.names = FALSE, na = "NA")

## ---- 8. 顺手写出final图注（英文，可直接贴进 Figure legend） ----
fig_note <- c(
  "Calibration of the 120-month absolute risk predicted from the prespecified index",
  "in NHANES, for all-cause mortality and cardiovascular mortality (two panels).",
  "Predicted risk was 1 - S(t0|x) from a Cox model for all-cause death, and the",
  "Aalen-Johansen cumulative incidence of cardiovascular death obtained by combining",
  "two cause-specific Cox models (cause 1 = cardiovascular death, cause 2 =",
  "non-cardiovascular death); 1 - Kaplan-Meier was not used. Observed risk in each",
  "of 10 bins of predicted risk was estimated with inverse-probability-of-censoring",
  "weights, with G(t) from an unweighted marginal Kaplan-Meier of censoring evaluated",
  "at G(t-). Non-cardiovascular deaths before the horizon were retained as y = 0 with",
  "weight 1/G(T-), i.e. treated as a competing event rather than as censoring.",
  "Evaluation weights were pure IPCW (no sampling weights were multiplied in); the",
  "Brier score was computed as mean(w * (y - p)^2), and Weighted N is a sum of",
  "analysis weights, not a number of participants. The 4,422 participants censored",
  "before 120 months were administratively censored (later NHANES cycles reaching",
  "the 2019 linked-mortality cut-off), not lost to follow-up.",
  "",
  "Blue points are binned weighted observed absolute risk and the vertical bars are",
  "paired-bootstrap percentile 95% confidence intervals for that observed rate. The",
  "dashed grey line denotes perfect calibration; no model-derived calibration curve",
  "is superimposed (the same presentation is used in CHARLS). Calibration is",
  "quantified by calibration-in-the-large, calibration slope, the Brier score and",
  "the scaled Brier (IPA), reported in the accompanying supplementary table, rather",
  "than by a curve re-fitted to the same binned points.",
  "",
  "The all-cause panel used CTI-ABSI and the cardiovascular panel used CTI-CVAI,",
  "each refitted as a single-marker model. These are apparent in-sample calibration",
  "assessments of the refitted marker, not evaluations of the frozen rule",
  "(Supplementary supplementary table (see docs/METHODS_MAP.md)), which selected CTI-ABSI for both outcomes under",
  "design-weighted derivation. No cutoff, Youden index or clinical threshold was",
  "searched in this calibration analysis.",
  "",
  "Uncertainty was quantified from 300 paired nonparametric bootstrap replicates per",
  "outcome (bootstrap percentile 95% confidence intervals; individual participants",
  "resampled with replacement). G(t), the risk model, predicted absolute risk (or the",
  "Aalen-Johansen cumulative incidence for the cardiovascular outcome) and the",
  "calibration bins were all re-estimated within every replicate. NHANES",
  "time-dependent AUC intervals used stratum-wise PSU-cluster resampling",
  "(SDMVSTRA:SDMVPSU); NHANES calibration intervals used paired individual",
  "resampling; CHARLS used paired stratum-wise PSU-cluster resampling. All are",
  "empirical bootstrap percentile variances, not DeLong or influence-function Wald",
  "variances; because the resampling units differ, they are not described as the",
  "same estimator.",
  "",
  "Calibration-in-the-large was small but positive in both NHANES outcomes, with",
  "confidence intervals excluding zero (all-cause 0.0062, 0.0002 to 0.0122;",
  "cardiovascular 0.0085, 0.0035 to 0.0129), indicating a very slight",
  "under-prediction on the logit scale; calibration-slope intervals crossed one and",
  "scaled Brier values were small (0.0474 and 0.0103). In CHARLS, by contrast, all",
  "calibration-in-the-large intervals crossed zero. Whether an interval crosses the",
  "diagonal is an informal visual check across ten correlated bins without",
  "multiplicity adjustment and does not constitute a formal test. Because the risk",
  "model was fitted and evaluated in the same NHANES data, these are apparent",
  "(in-sample) estimates, not independent validation of a fixed prediction rule."
)
out_fig <- file.path(dirname(fm), "NHANES_calibration_figure_legend_v3.txt")
writeLines(fig_note, out_fig)

cat("\n[完成] 两张表已加 Index 列，数值逐格未改动\n")
cat("  metrics: ", fm, " (2 行) ", paste(m$Index, collapse = " / "), "\n", sep = "")
cat("  bins   : ", fb, " (20 行，前 10 行 CTI-ABSI / 后 10 行 CTI-CVAI)\n", sep = "")
cat("  图注   : ", out_fig, "\n", sep = "")
cat("[提交版绘图开关] 第二段 _final2 脚本写死：CURVE_STYLE <- \"none\"\n")

###############################################################################
# Comment 8 · 校准图【final版 v2】—— 只读两个已交付 CSV，不重跑 bootstrap
# 提交版（定稿）：CURVE_STYLE 写死 "none"，只留点 + bootstrap 误差棒 + 对角虚线，
#   不叠加任何模型导出曲线（旧橙线混用了 offset 模型截距与自由斜率系数）。
#   图注用 NHANES_calibration_figure_legend_v3.txt；*_final2.png 为交付版。
# 历史开关（留作对照，不要改回）：
#   CURVE_STYLE = "slope" / "line" / "none"
#   CURVE_RANGE = "full" / "observed"（仅 slope 时生效）
###############################################################################

library(ggplot2)
library(dplyr)
library(grid)

IN_DIR      <- "NHANES_calibration_out"
SECTION_OUT <- file.path(OUT_DIR, "nhanes_calibration_out")
SUFFIX      <- "_final2"       # 想覆盖 _final 图就改成 "_final"
CURVE_STYLE <- "none"   # ★ 定稿：无叠加校准曲线
CURVE_RANGE <- "full"
FIG_W <- 4.2; FIG_H <- 4.2
EXPORT_TIFF <- TRUE; EXPORT_PDF <- TRUE; EXPORT_PNG <- TRUE

fp <- function(f) if (nzchar(IN_DIR))  file.path(IN_DIR,  f) else f
fo <- function(f) if (nzchar(SECTION_OUT)) file.path(SECTION_OUT, f) else f
if (nzchar(SECTION_OUT)) dir.create(SECTION_OUT, showWarnings = FALSE, recursive = TRUE)

b <- read.csv(fp("Supp_Table_Calibration_bins.csv"),
              check.names = FALSE, stringsAsFactors = FALSE)
m <- read.csv(fp("Supp_Table_Calibration_metrics.csv"),
              check.names = FALSE, stringsAsFactors = FALSE)

s <- as.character(b$`Observed risk (95% CI)`)
b$obs_lo <- as.numeric(sub(".*\\(([0-9.]+) to [0-9.]+\\).*", "\\1", s))
b$obs_hi <- as.numeric(sub(".*\\([0-9.]+ to ([0-9.]+)\\).*", "\\1", s))
if (anyNA(b$obs_lo) || anyNA(b$obs_hi))
  stop("观测率 CI 解析失败，请检查 `Observed risk (95% CI)` 列格式")

make_plot <- function(d, mm, label, stem) {
  hi  <- max(c(d$`Mean predicted risk`, d$`Weighted observed risk`,
               d$obs_hi), na.rm = TRUE)
  lim <- c(0, min(1, hi * 1.08))
  brk <- pretty(c(0, lim[2]), n = 5)
  brk <- brk[brk >= 0 & brk <= lim[2]]
  if (length(brk) < 2) brk <- seq(0, lim[2], length.out = 5)
  
  ## 底层：误差棒 + 点
  p <- ggplot(d, aes(x = `Mean predicted risk`, y = `Weighted observed risk`)) +
    geom_errorbar(aes(ymin = obs_lo, ymax = obs_hi), width = 0,
                  color = "#7DB7DE", linewidth = 0.8) +
    geom_point(color = "#0072B2", size = 2.4)
  
  ## 中层：校准曲线
  if (CURVE_STYLE == "line")
    p <- p + geom_line(color = "#D55E00", linewidth = 1.0)
  if (CURVE_STYLE == "slope") {
    citl  <- as.numeric(mm$`Calibration-in-the-large (logit)`[1])
    slope <- as.numeric(mm$`Calibration slope`[1])
    if (CURVE_RANGE == "full") {
      pg <- seq(1e-6, lim[2], length.out = 200)
    } else {
      pg <- seq(min(d$`Mean predicted risk`),
                max(d$`Mean predicted risk`), length.out = 200)
    }
    cdf <- data.frame(pred = pg, obs = plogis(citl + slope * qlogis(pg)))
    p <- p + geom_line(data = cdf, aes(x = pred, y = obs),
                       inherit.aes = FALSE,
                       color = "#D55E00", linewidth = 1.1, alpha = 0.9)
  }
  
  ## 顶层：完美校准参考线（最后画，保证可见）
  p <- p +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "grey45", linewidth = 1.0) +
    scale_x_continuous(name = "Predicted absolute risk",
                       breaks = brk, limits = lim, expand = c(0, 0)) +
    scale_y_continuous(name = "Observed absolute risk (censoring-adjusted)",
                       breaks = brk, limits = lim, expand = c(0, 0)) +
    coord_fixed(ratio = 1) +
    labs(title = sprintf("%s | %d months", label,
                         unique(d$`Horizon (months)`)[1])) +
    theme_classic(base_size = 10, base_family = "sans") +
    theme(
      plot.title        = element_text(size = 10, face = "bold", hjust = 0.5,
                                       margin = margin(b = 5)),
      axis.line         = element_line(linewidth = 0.8, color = "black"),
      axis.ticks        = element_line(linewidth = 0.8, color = "black"),
      axis.ticks.length = unit(3, "pt"),
      axis.text         = element_text(size = 9, face = "bold", color = "black"),
      axis.title        = element_text(size = 10, face = "bold"),
      legend.position   = "none",
      plot.margin       = margin(t = 5, r = 6, b = 5, l = 5))
  
  if (EXPORT_TIFF) {
    tiff(fo(paste0(stem, SUFFIX, ".tiff")), width = FIG_W, height = FIG_H,
         units = "in", res = 600, compression = "lzw"); print(p); dev.off() }
  if (EXPORT_PDF) {
    pdf(fo(paste0(stem, SUFFIX, ".pdf")), width = FIG_W, height = FIG_H)
    print(p); dev.off() }
  if (EXPORT_PNG) {
    png(fo(paste0(stem, SUFFIX, ".png")), width = FIG_W, height = FIG_H,
        units = "in", res = 600); print(p); dev.off() }
  cat(sprintf("  OK  %s%s | 轴 0-%.3f | %d 箱 | 曲线=%s | 范围=%s\n",
              stem, SUFFIX, lim[2], nrow(d), CURVE_STYLE, CURVE_RANGE))
  invisible(p)
}

spec <- list(
  list(label = "All-cause mortality",      tag = "AllCause"),
  list(label = "Cardiovascular mortality", tag = "CVD"))
for (q in spec) {
  d  <- b[b$Outcome == q$label, ]
  mm <- m[m$Outcome == q$label, ]
  hz <- unique(d$`Horizon (months)`)[1]
  make_plot(d, mm, q$label, sprintf("NHANES_Calibration_%s_%dm", q$tag, hz))
}

## 交付版图件清单（定稿要求 figure_manifest_NHANES.csv 随图交）
figure_manifest <- bind_rows(lapply(spec, function(q) {
  d  <- b[b$Outcome == q$label, ]
  hz <- unique(d$`Horizon (months)`)[1]
  stem <- sprintf("NHANES_Calibration_%s_%dm_final2", q$tag, hz)
  data.frame(
    Cohort = "NHANES", Outcome = q$label,
    Horizon_months = hz, Stem = stem,
    File_png = paste0(stem, ".png"),
    Curve_style = CURVE_STYLE, Figure = "Fig. S[#] (2 panels)",
    stringsAsFactors = FALSE)
}))
write.csv(figure_manifest, fo("figure_manifest_NHANES.csv"), row.names = FALSE)
cat("[交付清单] figure_manifest_NHANES.csv:", nrow(figure_manifest), "行\n")

## ===== 直接抄进 Figure legend =====
cat("\n", strrep("=", 62), "\n", sep = "")
cat("Figure legend（按当前开关打印）：\n\n")
cat("Blue points are binned observed absolute risk and vertical bars are paired-\n")
cat("bootstrap percentile 95% confidence intervals for that observed rate. The\n")
cat("dashed grey line denotes perfect calibration. ")
if (CURVE_STYLE == "none") {
  cat("\n")
} else {
  cat("The orange curve is the\n")
  cat("calibration curve implied by calibration-in-the-large and calibration slope\n")
  cat("reported in the accompanying supplementary table")
  if (CURVE_RANGE == "full") {
    cat(", drawn across the\ndisplayed range; values outside the observed predicted-risk range are\n")
    cat("model-based extrapolation and should not be read as data. ")
  } else {
    cat(", drawn only\nover the observed range of predicted risk. ")
  }
  cat("\n")
}
cat("Because the calibration model was fitted and evaluated in the same NHANES\n")
cat("data, these are apparent (in-sample) estimates, not independent validation.\n")
cat("Whether an interval crosses the diagonal is an informal visual check across ten\n")
cat("correlated bins without multiplicity adjustment and does not constitute a formal\n")
cat("test; calibration was assessed by calibration-in-the-large, slope and Brier score.\n")
cat(strrep("=", 62), "\n")
cat("提示：CURVE_STYLE 已按定稿写死 'none'；如需对照旧橙线版，另存副本后手动切换。\n")
cat("      当前仅留点 + 误差棒 + 对角虚线，为两队列同构的提交版画法。\n")
###############################################################################
# Reviewer 1 / Comment 8 · NHANES development —— survey-weighted 双轨改造版
#
# 用途（重要）：
#   本脚本不是「必须先跑」的前置条件。CHARLS 冻结规则评估代码已经可以运行。
#   本脚本用于回答：如果把 NHANES 预测性能指标从「纯 IPCW」统一为
#   「w_adj × IPCW」（与基线表 / 主 Cox / 加权 KM 同一 survey design），
#   冻结规则、全部补充表和下游文字会变多少。
#
# ★ 双轨设计：
#   USE_SURVEY_WEIGHTS <- FALSE  -> 完全等价于已交付的「完整最终脚本」
#        (纯 IPCW、个体 sample.int bootstrap、输出原文件名、seed 20261109/20261110)
#   USE_SURVEY_WEIGHTS <- TRUE   -> design-weighted 版
#        (w_adj × IPCW、层内 PSU 整群 bootstrap、输出 *_svy.csv、同样 seed)
#   两次各跑一遍，phase 7 自动生成 Table_S0_weighting_comparison.csv 作决策依据。
#
# ★ TRUE 时的 4 处实质改动（其余逐字沿用原脚本）：
#   ① need 不加入权重列（保持 N=11,774 与已交付一致），单独校验 w_adj/PSU/strata 列
#   ② make_ipcw(..., sw) 把 w_adj 乘入 case/control 权重；G(t) 仍用未加权边际 KM
#      （WEIGHTED_CENS_KM 可切换；默认 FALSE 与 CHARLS 完全同构）
#   ③ bootstrap 从 sample.int 个体重抽样改为「层内 PSU 整群重抽样」
#      ★ NHANES 的 SDMVPSU 通常为 1/2/3 且跨 strata 重复，故 PSU key 必须
#        用 paste(SDMVSTRA, SDMVPSU, sep=":")，不能只用 SDMVPSU
#   ④ ΔAUC 段同步换成整群重抽样；输出 *_svy.csv 不覆盖原表；RESET_CACHE 强制 TRUE
#
# ★ 加权对点估计的影响边界（数学上）：
#   AUC / Youden 最大点 / cutoff / sens / spec 对权重的「整体常数缩放」不变，
#   但会随个体间相对权重改变而变；bootstrap CI、optimism、ΔAUC 全部会变。
#   因此不要只看 cutoff 差多少，必须看 winner 是否仍是 CTI-ABSI / CTI-CVAI。
#
# ★ 采用加权版前必须同步的下游（见随附 md）：
#   S2/S3A/S3C/S3D/Note_1 全部换 _svy 版；tdROC 绘图脚本的 make_ipcw 加 sw；
#   校准段 make_risk_weights 加 sw 且 bootstrap 换整群；
#   CHARLS 冻结规则代码的 FROZEN_CUTOFF / _LO / _HI 常量改为新值；
#   两队列图注/表注里「NHANES IPCW only」改为「w_adj × IPCW」；
#   回复信、Methods 里所有预测性能数字重写。
###############################################################################

library(survival)
library(dplyr)

## ===================== 0. 配置 =====================
FAST              <- FALSE      # TRUE = B=30、仅 120 月，约 1 分钟验通
B                 <- if (FAST) 30 else 300
HORIZONS          <- if (FAST) 120 else c(36, 60, 120)
T_MAIN            <- 120
PB_INLINE         <- TRUE
RESET_CACHE       <- TRUE       # ★ 改了权重/重抽样方式，必须强制失效缓存

USE_SURVEY_WEIGHTS <- TRUE      # ★ 定稿 Option B：输出 *_svy 七份终版表；FALSE 轨仅留档
WEIGHT_COL         <- "w_adj"  # 与基线表 svydesign(weights = ~w_adj) 同一列
PSU_COL            <- "SDMVPSU"
STRATA_COL         <- "SDMVSTRA"
WEIGHTED_CENS_KM   <- FALSE    # TRUE = G(t) 用加权 KM（与 CHARLS 不同构，仅作敏感性）

OUT_SUFFIX <- if (USE_SURVEY_WEIGHTS) "_svy" else ""
CACHE_FILE <- if (USE_SURVEY_WEIGHTS)
  "cache_Comment8_boot_svy.rds" else "cache_Comment8_boot.rds"
T_START <- Sys.time()

mk_vars <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
             "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")
mk_lab  <- setNames(c("CTI","CTI-BMI","CTI-WC","CTI-WHtR","CTI-ABSI","CTI-RFM",
                      "CTI-BRI","CTI-LAP","CTI-VAI","CTI-BFP","CTI-CVAI","CTI-WWI"),
                    mk_vars)

cat(sprintf("FAST=%s | B=%d | HORIZONS=%s | T_MAIN=%d | SURVEY_WEIGHTS=%s | OUT='%s'\n",
            FAST, B, paste(HORIZONS, collapse = "/"), T_MAIN,
            USE_SURVEY_WEIGHTS, OUT_SUFFIX))

pb_new <- function(total, label) {
  e <- new.env(); e$total <- as.integer(total); e$i <- 0L; e$t0 <- Sys.time()
  cat(sprintf("\n[%s] 0/%d | %s\n", format(Sys.time(), "%H:%M:%S"), e$total, label))
  flush.console(); e
}
pb_tick <- function(pb, what = "", every = 1L) {
  pb$i <- pb$i + 1L
  if (pb$i %% every != 0L && pb$i != pb$total) return(invisible(NULL))
  el  <- as.numeric(difftime(Sys.time(), pb$t0, units = "secs"))
  eta <- if (pb$i > 0L) el / pb$i * (pb$total - pb$i) else NA_real_
  cat(sprintf("%s  [%d/%d] %-32s | %6.1fs | ETA %s   ",
              if (PB_INLINE) "\r" else "\n", pb$i, pb$total,
              substr(as.character(what), 1, 32), el,
              if (is.finite(eta)) sprintf("%6.1fs", eta) else "     --"))
  flush.console()
  if (pb$i == pb$total) cat("\n")
  invisible(NULL)
}
phase <- function(k, name) {
  cat(sprintf("\n=== %d/7 %s   [%s] ===\n", k, name, format(Sys.time(), "%H:%M:%S")))
  flush.console(); Sys.time()
}
elapsed <- function(t0) cat(sprintf("  └ %.1f 秒\n",
                                    as.numeric(difftime(Sys.time(), t0, units = "secs"))))
wr <- function(x, nm) {
  if (nzchar(OUT_SUFFIX)) nm <- sub("\\.csv$", paste0(OUT_SUFFIX, ".csv"), nm)
  write.csv(x, nm, row.names = FALSE, na = "NA")
  cat("  ↳ ", nm, "\n", sep = ""); flush.console()
}
fmt4 <- function(v, lo, hi) sprintf("%.4f (%.4f to %.4f)", v, lo, hi)
fmt5 <- function(v, lo, hi) sprintf("%.5f (%.5f to %.5f)", v, lo, hi)
q95  <- function(z) quantile(z, c(.025, .975), na.rm = TRUE)
num1 <- function(s) suppressWarnings(
  as.numeric(sub("^\\s*([-+]?[0-9]+\\.?[0-9]*).*$", "\\1", as.character(s)[1])))

## ===================== 1. 数据、事件编码、时点可行性 =====================
t1 <- phase(1, "读入 cohort 与时点支持度（Table S1）")
if (!exists("cohort")) stop("请先读入 NHANES 数据并命名为 cohort")
need <- c("survival_time_months", "all_cause_mortality", "cvd_mortality", mk_vars)
miss <- setdiff(need, names(cohort))
if (length(miss)) stop("cohort 缺少变量：", paste(miss, collapse = ", "))

## ★ 不把权重列放进 complete.cases，避免改变 N（基线表也是 na.rm 处理）
dat <- cohort[complete.cases(cohort[, need]), ]

design_cols <- c(WEIGHT_COL, PSU_COL, STRATA_COL)
if (isTRUE(USE_SURVEY_WEIGHTS)) {
  md <- setdiff(design_cols, names(dat))
  if (length(md)) stop("加权版缺少 survey design 列：", paste(md, collapse = ", "),
                       "\n  基线表用的是 svydesign(id=~SDMVPSU, strata=~SDMVSTRA, weights=~w_adj)。")
  w <- dat[[WEIGHT_COL]]
  if (!is.numeric(w) || anyNA(w) || any(!is.finite(w)) || any(w <= 0))
    stop("w_adj 存在 NA / 非正值；请先按基线表口径处理，不要静默删人。")
  if (anyNA(dat[[PSU_COL]]) || anyNA(dat[[STRATA_COL]]))
    stop("SDMVPSU / SDMVSTRA 存在 NA，无法做层内 PSU 整群重抽样。")
  cat(sprintf("  [design] w_adj: min %.2f / median %.2f / max %.2f | PSU(strata:psu) %d | strata %d\n",
              min(w), median(w), max(w),
              nrow(unique(dat[, c(STRATA_COL, PSU_COL)])),
              length(unique(dat[[STRATA_COL]]))))
  ## 可选：与基线表同一个 svydesign 复核（不参与计算）
  if (requireNamespace("survey", quietly = TRUE)) {
    des_chk <- survey::svydesign(
      id = as.formula(paste0("~", PSU_COL)),
      strata = as.formula(paste0("~", STRATA_COL)),
      weights = as.formula(paste0("~", WEIGHT_COL)),
      data = dat, nest = TRUE)
    cat(sprintf("  [design] svydesign 复核 N = %d（与 dat 一致）\n",
                nrow(des_chk$variables)))
  }
}
GET_SW <- function(dd) if (isTRUE(USE_SURVEY_WEIGHTS)) dd[[WEIGHT_COL]] else NULL

delta_ac <- as.integer(dat$all_cause_mortality)
delta_cr <- integer(nrow(dat))
delta_cr[dat$cvd_mortality == 1] <- 1L
delta_cr[dat$all_cause_mortality == 1 & dat$cvd_mortality == 0] <- 2L
stopifnot(sum(delta_cr == 1) == sum(dat$cvd_mortality == 1),
          sum(delta_cr == 0) + sum(delta_cr == 1) + sum(delta_cr == 2) == nrow(dat))
cat(sprintf("N=%d | 全因 %d | CVD %d | 竞争 %d | 删失 %d\n",
            nrow(dat), sum(delta_ac == 1), sum(delta_cr == 1),
            sum(delta_cr == 2), sum(delta_cr == 0)))

horizon_table <- function(time, delta, hs, sw = NULL) {
  if (is.null(sw)) sw <- rep(1, length(time))
  data.frame(
    Horizon_months = hs,
    At_risk         = sapply(hs, function(t) sum(time > t)),
    Cases           = sapply(hs, function(t) sum(time <= t & delta == 1)),
    Competing       = sapply(hs, function(t) sum(time <= t & delta == 2)),
    Censored_before = sapply(hs, function(t) sum(time <= t & delta == 0)),
    Events_total    = sapply(hs, function(t) sum(time <= t & delta != 0)),
    Weighted_at_risk = round(sapply(hs, function(t) sum(sw[time > t])), 1),
    Weighted_cases   = round(sapply(hs, function(t)
      sum(sw[time <= t & delta == 1])), 1))
}
ht <- bind_rows(
  data.frame(Outcome = "all-cause",
             horizon_table(dat$survival_time_months, delta_ac, HORIZONS, GET_SW(dat))),
  data.frame(Outcome = "cardiovascular",
             horizon_table(dat$survival_time_months, delta_cr, HORIZONS, GET_SW(dat))))
ht$Adequate <- ht$At_risk >= 100 & ht$Cases >= 30
S1 <- ht %>% transmute(
  Outcome, `Horizon (months)` = Horizon_months,
  `At risk at horizon` = At_risk,
  `Cause-specific deaths before horizon` = Cases,
  `Competing deaths before horizon` = Competing,
  `Censored before horizon` = Censored_before,
  `All events before horizon` = Events_total,
  `Weighted at risk` = Weighted_at_risk,
  `Weighted cause-specific deaths` = Weighted_cases,
  `Prespecified feasibility criterion met` = Adequate)
wr(S1, "Supp_Table_S1_horizon_feasibility.csv")
if (!all(ht$Adequate)) warning("部分时点 at-risk/病例偏少，表注须标注")
elapsed(t1)

## ===================== 2. G(t) 与 IPCW =====================
t2 <- phase(2, "拟合删失分布 G(t-) 并预缓存 IPCW 权重")
fit_cens_km <- function(time, delta, sw = NULL) {
  cens <- as.integer(delta == 0)
  if (!any(cens == 1)) return(NULL)
  ## 默认未加权边际 KM（与 CHARLS 完全同构）；TRUE 时改用 w_adj 加权 KM
  if (isTRUE(WEIGHTED_CENS_KM) && !is.null(sw))
    kc <- survfit(Surv(time, cens) ~ 1, weights = sw)
  else
    kc <- survfit(Surv(time, cens) ~ 1)
  list(t = kc$time, s = kc$surv)
}
make_Gf <- function(km) {
  if (is.null(km)) return(function(tt) rep(1, length(tt)))
  y <- c(1, km$s)
  function(tt) pmax(y[1L + findInterval(tt - 1e-8, km$t)], 1e-6)
}
## ★ 唯一的加权接口：sw 乘入 case / control 权重
make_ipcw <- function(time, delta, t0, cause = 1, Gf = NULL, sw = NULL) {
  if (is.null(Gf)) Gf <- make_Gf(fit_cens_km(time, delta, sw))
  if (is.null(sw)) sw <- rep(1, length(time))
  is_case <- time <= t0 & delta == cause
  is_ctrl <- time >  t0
  w <- numeric(length(time)); y <- integer(length(time))
  if (any(is_case)) { w[is_case] <- sw[is_case] / Gf(time[is_case]); y[is_case] <- 1L }
  if (any(is_ctrl))   w[is_ctrl] <- sw[is_ctrl] / as.numeric(Gf(t0))
  list(w = w, y = y, Wevent = sum(w[y == 1]), Wnonevent = sum(w[y == 0]),
       Cases = sum(is_case), Controls = sum(is_ctrl))
}
IP <- list(); HT <- list()
for (k in c("ac", "cvd")) {
  d  <- if (k == "ac") delta_ac else delta_cr
  Gf <- make_Gf(fit_cens_km(dat$survival_time_months, d, GET_SW(dat)))
  for (hz in HORIZONS) {
    IP[[paste(k, hz)]] <- make_ipcw(dat$survival_time_months, d, hz, 1,
                                    Gf = Gf, sw = GET_SW(dat))
    HT[[paste(k, hz)]] <- horizon_table(dat$survival_time_months, d, hz, GET_SW(dat))
  }
}
ord <- setNames(lapply(mk_vars, function(m) order(dat[[m]], decreasing = TRUE)), mk_vars)
cat(sprintf("  %d 组 IPCW 权重 + %d 组 marker 排序 | 权重方案 = %s\n",
            length(IP), length(ord),
            if (USE_SURVEY_WEIGHTS) "w_adj × IPCW" else "IPCW only"))
elapsed(t2)

## ===================== 3. 加权 ROC + 独立 U 统计量 =====================
t3 <- phase(3, "加权累积/动态 ROC 与独立核对函数")
td_roc_w <- function(marker, w, y, o = NULL) {
  Wc <- sum(w[y == 1]); Wn <- sum(w[y == 0])
  if (!is.finite(Wc) || !is.finite(Wn) || Wc <= 0 || Wn <= 0)
    return(list(AUC = NA_real_, Cutoff = NA_real_, Sens = NA_real_,
                Spec = NA_real_, Youden = NA_real_, Direction = NA_character_))
  if (is.null(o)) o <- order(marker, decreasing = TRUE)
  th <- marker[o]; ws <- w[o]; ys <- y[o]
  cum_tp <- cumsum(ws * ys) / Wc
  cum_fp <- cumsum(ws * (1 - ys)) / Wn
  keep <- !duplicated(th, fromLast = TRUE)
  th_u <- th[keep]; tpr_u <- cum_tp[keep]; fpr_u <- cum_fp[keep]
  fpr <- c(0, fpr_u, 1); tpr <- c(0, tpr_u, 1)
  auc <- sum(diff(fpr) * (tpr[-1] + tpr[-length(tpr)]) / 2)
  k <- which.max(tpr_u - fpr_u); j <- k + 1L
  list(AUC = auc, Cutoff = th_u[k], Sens = tpr[j], Spec = 1 - fpr[j],
       Youden = tpr[j] - fpr[j],
       Direction = if (auc >= 0.5) "higher=risk" else "higher=protective")
}
auc_u <- function(marker, w, y) {
  Wc <- sum(w[y == 1]); Wn <- sum(w[y == 0])
  if (!is.finite(Wc) || !is.finite(Wn) || Wc <= 0 || Wn <= 0) return(NA_real_)
  o <- order(marker); mm <- marker[o]; ww <- w[o]; yy <- y[o]
  g <- cumsum(c(TRUE, diff(mm) != 0))
  cw <- as.numeric(rowsum(ww * (yy == 1), g, reorder = FALSE))
  nw <- as.numeric(rowsum(ww * (yy == 0), g, reorder = FALSE))
  cw_gt <- rev(cumsum(rev(cw))) - cw
  sum(nw * (cw_gt + 0.5 * cw)) / (Wc * Wn)
}
elapsed(t3)

pts <- bind_rows(lapply(c("ac", "cvd"), function(k) {
  oc <- if (k == "ac") "all-cause" else "cardiovascular"
  bind_rows(lapply(HORIZONS, function(hz) {
    ip <- IP[[paste(k, hz)]]; h <- HT[[paste(k, hz)]]
    bind_rows(lapply(mk_vars, function(m) {
      z <- td_roc_w(dat[[m]], ip$w, ip$y, o = ord[[m]])
      u <- auc_u(dat[[m]], ip$w, ip$y)
      data.frame(Outcome = oc, Index = mk_lab[[m]], Exposure = m,
                 Horizon_months = hz, N = nrow(dat), Cases = h$Cases,
                 Competing = h$Competing, At_risk = h$At_risk,
                 Weighted_cases = h$Weighted_cases,
                 Weighted_at_risk = h$Weighted_at_risk,
                 AUC_raw = z$AUC, AUC = round(z$AUC, 4), AUC_U = round(u, 6),
                 Direction = z$Direction, Cutoff = z$Cutoff, Sens = z$Sens,
                 Spec = z$Spec, Youden = z$Youden, stringsAsFactors = FALSE)
    }))
  }))
}))
pts$Inverse      <- pts$AUC_raw < 0.5
pts$Abs_diff_raw <- round(abs(pts$AUC - pts$AUC_U), 6)
pts$Match_4dp    <- abs(pts$AUC - round(pts$AUC_U, 4)) < 1e-9
cat(sprintf("  独立 U 统计量核对：%d/%d 格一致（4 位口径）| CVD %d/%d | 原始差最大 %.6f\n",
            sum(pts$Match_4dp), nrow(pts),
            sum(pts$Match_4dp & pts$Outcome == "cardiovascular"),
            sum(pts$Outcome == "cardiovascular"),
            max(pts$Abs_diff_raw)))
if (!all(pts$Match_4dp)) warning("存在不一致格，请检查 G(t)/cause 编码/权重")

## ===================== 4. 配对 bootstrap（CI + 12 选 1 optimism） =====================
t4 <- phase(4, sprintf("配对 bootstrap B=%d：重估 G(t) / 重搜阈值 / 重做 12 选 1", B))
if (RESET_CACHE && file.exists(CACHE_FILE)) unlink(CACHE_FILE)

## ★ 重抽样器：FALSE = 个体（原版）；TRUE = 层内 PSU 整群（与 CHARLS 同构）
make_resampler <- function(dd, use_svy, psu_col, strata_col) {
  if (!isTRUE(use_svy))
    return(function() sample.int(nrow(dd), nrow(dd), replace = TRUE))
  st <- as.character(dd[[strata_col]])
  key <- paste(st, as.character(dd[[psu_col]]), sep = ":")  # ★ 必须带 strata
  pm  <- unique(data.frame(key = key, strata = st, stringsAsFactors = FALSE))
  by_str  <- split(pm$key, pm$strata)
  rows_by <- split(seq_len(nrow(dd)), key)
  cat(sprintf("  [resampler] 层内 PSU 整群 | %d 个 PSU(strata:psu) | %d 层\n",
              length(rows_by), length(by_str)))
  function() {
    picked <- unlist(lapply(by_str, function(z) sample(z, length(z), replace = TRUE)),
                     use.names = FALSE)
    unlist(rows_by[picked], use.names = FALSE)
  }
}
RESAMP <- make_resampler(dat, USE_SURVEY_WEIGHTS, PSU_COL, STRATA_COL)

boot_obj <- if (file.exists(CACHE_FILE)) {
  cat("  ↳ 命中缓存：", CACHE_FILE, "\n"); readRDS(CACHE_FILE)
} else {
  set.seed(20261109)          # 与已交付结果同源（重抽样机制不同但可复现）
  auc_orig <- setNames(lapply(c("ac", "cvd"), function(k)
    setNames(lapply(HORIZONS, function(hz)
      setNames(vapply(mk_vars, function(m)
        td_roc_w(dat[[m]], IP[[paste(k, hz)]]$w, IP[[paste(k, hz)]]$y,
                 o = ord[[m]])$AUC, numeric(1)), mk_vars)),
      as.character(HORIZONS))), c("ac", "cvd"))
  orig_pick <- lapply(auc_orig, function(L)
    setNames(lapply(HORIZONS, function(hz)
      names(which.max(L[[as.character(hz)]]))), as.character(HORIZONS)))
  
  one_rep <- function(db, dl) {
    Gf <- make_Gf(fit_cens_km(db$survival_time_months, dl, GET_SW(db)))
    bind_rows(lapply(HORIZONS, function(hz) {
      ip <- make_ipcw(db$survival_time_months, dl, hz, 1,
                      Gf = Gf, sw = GET_SW(db))
      if (!is.finite(ip$Wevent) || ip$Wevent <= 0 ||
          !is.finite(ip$Wnonevent) || ip$Wnonevent <= 0) return(NULL)
      bind_rows(lapply(mk_vars, function(m) {
        z <- td_roc_w(db[[m]], ip$w, ip$y)     # 阈值在本轮重新搜索
        data.frame(Exposure = m, Horizon_months = hz, AUC = z$AUC,
                   Cutoff = z$Cutoff, Sens = z$Sens, Spec = z$Spec,
                   Youden = z$Youden, stringsAsFactors = FALSE)
      }))
    }))
  }
  run_one <- function(k, o_label) {
    d0 <- if (k == "ac") delta_ac else delta_cr
    pb <- pb_new(B, sprintf("bootstrap | %s | B=%d", o_label, B))
    rec <- vector("list", B)
    for (b in seq_len(B)) {
      idx <- RESAMP()
      r <- one_rep(dat[idx, , drop = FALSE], d0[idx])
      rec[[b]] <- if (!is.null(r) && nrow(r) == length(HORIZONS) * length(mk_vars))
        r else NULL
      pb_tick(pb, sprintf("rep %d/%d", b, B), every = if (B > 100) 10L else 1L)
    }
    keep <- !vapply(rec, is.null, logical(1)); rec <- rec[keep]
    cat(sprintf("  %-16s 有效 %d/%d\n", o_label, sum(keep), B))
    bb <- bind_rows(rec)
    smry <- bind_rows(lapply(HORIZONS, function(hz) {
      bind_rows(lapply(mk_vars, function(m) {
        s <- bb[bb$Horizon_months == hz & bb$Exposure == m, ]
        z0 <- td_roc_w(dat[[m]], IP[[paste(k, hz)]]$w,
                       IP[[paste(k, hz)]]$y, o = ord[[m]])
        data.frame(Outcome = o_label, Exposure = m, Horizon_months = hz,
                   AUC_SE_boot = round(sd(s$AUC, na.rm = TRUE), 4),
                   AUC_lo = round(q95(s$AUC)[1], 4),
                   AUC_hi = round(q95(s$AUC)[2], 4),
                   Cutoff_CI = fmt5(z0$Cutoff, q95(s$Cutoff)[1], q95(s$Cutoff)[2]),
                   Sens_CI   = fmt4(z0$Sens,   q95(s$Sens)[1],   q95(s$Sens)[2]),
                   Spec_CI   = fmt4(z0$Spec,   q95(s$Spec)[1],   q95(s$Spec)[2]),
                   Youden_CI = fmt4(z0$Youden, q95(s$Youden)[1], q95(s$Youden)[2]),
                   N_valid = sum(!is.na(s$AUC)), stringsAsFactors = FALSE)
      }))
    }))
    sel <- bind_rows(lapply(rec, function(d)
      bind_rows(lapply(HORIZONS, function(hz) {
        s <- d[d$Horizon_months == hz, ]; i <- which.max(s$AUC)
        data.frame(Horizon_months = hz, Selected = as.character(s$Exposure[i]),
                   AUC_boot = s$AUC[i], stringsAsFactors = FALSE)
      }))))
    sel$AUC_orig <- mapply(function(hz, m) auc_orig[[k]][[as.character(hz)]][[m]],
                           sel$Horizon_months, sel$Selected)
    sel$optimism_draw <- sel$AUC_boot - sel$AUC_orig
    optim <- bind_rows(lapply(HORIZONS, function(hz) {
      s <- sel[sel$Horizon_months == hz, ]
      f <- sort(table(s$Selected), decreasing = TRUE)
      a0 <- auc_orig[[k]][[as.character(hz)]][[orig_pick[[k]][[as.character(hz)]]]]
      op <- mean(s$optimism_draw, na.rm = TRUE)
      top <- head(seq_along(f), 3)
      data.frame(Outcome = o_label, `Horizon (months)` = hz,
                 `Original winner` = orig_pick[[k]][[as.character(hz)]],
                 `Naive AUC` = round(a0, 4), Optimism = round(op, 4),
                 `Optimism-corrected AUC` = round(a0 - op, 4),
                 `Selection stability` = sprintf("%s %.1f%%", names(f)[1],
                                                 100 * as.numeric(f[1]) / nrow(s)),
                 `Top 3 selected indices` = paste(
                   sprintf("%s(%.0f%%)", names(f)[top],
                           100 * as.numeric(f[top]) / nrow(s)), collapse = "; "),
                 `Valid bootstrap replicates` = nrow(s), check.names = FALSE,
                 stringsAsFactors = FALSE)
    }))
    list(smry = smry, optim = optim)
  }
  out <- list(ac = run_one("ac", "all-cause"),
              cvd = run_one("cvd", "cardiovascular"))
  saveRDS(out, CACHE_FILE)
  cat("  ↳ 已缓存：", CACHE_FILE, "\n"); out
}
boot_smry <- bind_rows(boot_obj$ac$smry, boot_obj$cvd$smry)
optim_tab <- bind_rows(boot_obj$ac$optim, boot_obj$cvd$optim)
elapsed(t4)

## ===================== 5. 冻结规则 + 配对 ΔAUC =====================
t5 <- phase(5, "冻结 NHANES 规则与配对 ΔAUC")
derive_rule <- function(k, t0) {
  ip <- IP[[paste(k, t0)]]
  zs <- lapply(mk_vars, function(m)
    td_roc_w(dat[[m]], ip$w, ip$y, o = ord[[m]]))
  aucs <- vapply(zs, function(z) z$AUC, numeric(1))
  i <- which.max(aucs)                       # 12 选 1 只在 development 集做一次
  z <- zs[[i]]
  list(Marker = mk_vars[i], Label = mk_lab[[mk_vars[i]]], Cutoff = z$Cutoff,
       Direction = z$Direction, Sens = z$Sens, Spec = z$Spec,
       Youden = z$Youden, AUC = z$AUC,
       Pool = setNames(aucs, mk_lab[mk_vars]),
       Pool_by_var = setNames(aucs, mk_vars))
}
rule_ac  <- derive_rule("ac", T_MAIN)
rule_cvd <- derive_rule("cvd", T_MAIN)
runner_ac  <- names(sort(rule_ac$Pool_by_var,  decreasing = TRUE))[2]
runner_cvd <- names(sort(rule_cvd$Pool_by_var, decreasing = TRUE))[2]

set.seed(20261110)
delta_auc <- function(k, o_label, winner, runner, base, t0, Bn = B) {
  d0 <- if (k == "ac") delta_ac else delta_cr
  ms <- unique(c(winner, runner, base))
  one <- function(dd, dl) {
    Gf <- make_Gf(fit_cens_km(dd$survival_time_months, dl, GET_SW(dd)))
    ip <- make_ipcw(dd$survival_time_months, dl, t0, 1,
                    Gf = Gf, sw = GET_SW(dd))
    setNames(vapply(ms, function(m)
      td_roc_w(dd[[m]], ip$w, ip$y)$AUC, numeric(1)), ms)
  }
  o0 <- one(dat, d0)
  pb <- pb_new(Bn, sprintf("paired Delta-AUC | %s", o_label))
  V <- t(vapply(seq_len(Bn), function(b) {
    idx <- RESAMP()                         # ★ 与 bootstrap 段同一重抽样器
    z <- one(dat[idx, , drop = FALSE], d0[idx])
    pb_tick(pb, sprintf("rep %d/%d", b, Bn), every = if (Bn > 100) 25L else 1L)
    c(d_wr = unname(z[winner] - z[runner]), d_wb = unname(z[winner] - z[base]))
  }, numeric(2)))
  mk <- function(nm, a1, a2, col) {
    d <- unname(o0[a1] - o0[a2]); v <- V[, col]
    q <- q95(v); p <- 2 * min(mean(v <= 0, na.rm = TRUE), mean(v >= 0, na.rm = TRUE))
    data.frame(Outcome = o_label, `Horizon (months)` = t0, Comparison = nm,
               `Marker 1` = a1, `Marker 2` = a2,
               `Delta-AUC` = round(d, 4),
               `Delta-AUC (95% CI)` = fmt4(d, q[1], q[2]),
               `Bootstrap SE` = round(sd(v, na.rm = TRUE), 4),
               `Bootstrap P (two-sided)` = if (p < 1 / Bn)
                 sprintf("<%.4f", 1 / Bn) else sprintf("%.4f", p),
               `CI excludes zero` = (q[1] > 0 | q[2] < 0),
               check.names = FALSE, stringsAsFactors = FALSE)
  }
  bind_rows(mk(paste0(winner, " vs ", runner, " (12-index winner vs runner-up)"),
               winner, runner, "d_wr"),
            mk(paste0(winner, " vs ", base, " (winner vs base CTI)"),
               winner, base, "d_wb"))
}
delta_tab <- bind_rows(
  delta_auc("ac",  "all-cause",      rule_ac$Marker,  runner_ac,  "CTI", T_MAIN),
  delta_auc("cvd", "cardiovascular", rule_cvd$Marker, runner_cvd, "CTI", T_MAIN))
delta_tab$`Variance estimator` <- sprintf(
  "paired bootstrap B=%d, same resample for both markers; G(t) re-estimated per replicate; %s",
  B, if (USE_SURVEY_WEIGHTS)
    "PSUs resampled within strata; w_adj x IPCW weights" else
      "individual resampling; IPCW weights only")
elapsed(t5)

## ===================== 6. 组装最终交付表 =====================
t6 <- phase(6, "写出最终补充表")
S2 <- pts %>% left_join(boot_smry,
                        by = c("Outcome", "Exposure", "Horizon_months")) %>%
  transmute(
    Outcome, Index, `Horizon (months)` = Horizon_months, N, Cases,
    `Competing events` = Competing, `At risk` = At_risk,
    `Weighted cases` = Weighted_cases, `Weighted at risk` = Weighted_at_risk,
    AUC,
    `AUC (95% CI)` = fmt4(AUC, AUC_lo, AUC_hi),
    `AUC SE (bootstrap)` = AUC_SE_boot,
    Direction,
    `Cutoff (95% CI)` = ifelse(Inverse, NA_character_, Cutoff_CI),
    `Sensitivity (95% CI)` = ifelse(Inverse, NA_character_, Sens_CI),
    `Specificity (95% CI)` = ifelse(Inverse, NA_character_, Spec_CI),
    `Youden index (95% CI)` = ifelse(Inverse, NA_character_, Youden_CI),
    Note = ifelse(Inverse,
                  "AUC<0.5; cutoff/sensitivity/specificity/Youden suppressed (see Supplementary Note 1)", ""))
wr(S2, "Supp_Table_S2_time_dependent_ROC.csv")

boot_row <- function(o_label, m)
  boot_smry[boot_smry$Outcome == o_label & boot_smry$Exposure == m &
              boot_smry$Horizon_months == T_MAIN, ]
mk_rule_row <- function(o_label, r) {
  b <- boot_row(o_label, r$Marker)
  data.frame(Outcome = o_label, `Development cohort` = "NHANES",
             `Horizon (months)` = T_MAIN, `Selected index` = r$Label,
             Direction = r$Direction,
             `Frozen cutoff (95% CI)` = b$Cutoff_CI[1],
             `AUC (95% CI)` = fmt4(round(r$AUC, 4), b$AUC_lo[1], b$AUC_hi[1]),
             `Sensitivity (95% CI)` = b$Sens_CI[1],
             `Specificity (95% CI)` = b$Spec_CI[1],
             `Youden index` = round(r$Youden, 4),
             `Selection rule` = "best of 12 by signed time-dependent AUC at 120 months",
             `Weighting` = if (USE_SURVEY_WEIGHTS) "w_adj x IPCW" else "IPCW only",
             check.names = FALSE, stringsAsFactors = FALSE)
}
S3A <- bind_rows(mk_rule_row("all-cause", rule_ac),
                 mk_rule_row("cardiovascular", rule_cvd))
op120 <- optim_tab[optim_tab$`Horizon (months)` == T_MAIN, ]
stab_pct <- function(o) sub("^.* ([0-9.]+%)$", "\\1",
                            op120$`Selection stability`[op120$Outcome == o])
S3A$Optimism <- ifelse(S3A$Outcome == "all-cause",
                       sprintf("%.4f; optimism-corrected AUC %.4f; winner selected in %s of %d resamples",
                               op120$Optimism[op120$Outcome == "all-cause"],
                               op120$`Optimism-corrected AUC`[op120$Outcome == "all-cause"],
                               stab_pct("all-cause"), B),
                       sprintf("%.4f; optimism-corrected AUC %.4f; winner selected in %s of %d resamples",
                               op120$Optimism[op120$Outcome == "cardiovascular"],
                               op120$`Optimism-corrected AUC`[op120$Outcome == "cardiovascular"],
                               stab_pct("cardiovascular"), B))
ci_of <- function(o, pat) dplyr::filter(delta_tab, Outcome == o,
                                        grepl(pat, Comparison, fixed = TRUE))$`Delta-AUC (95% CI)`[1]
S3A$`Delta-AUC note` <- ifelse(S3A$Outcome == "all-cause",
                               sprintf("Winner vs runner-up %s (CI includes zero); winner vs base CTI %s. Smallest reportable two-sided P is 1/%d = %.4f; report '<%.4f', not '<0.001'.",
                                       ci_of("all-cause", "winner vs runner-up"), ci_of("all-cause", "winner vs base CTI"),
                                       B, 1/B, 1/B),
                               sprintf("Winner vs runner-up %s (CI includes zero); winner vs base CTI %s. Smallest reportable two-sided P is 1/%d = %.4f; report '<%.4f', not '<0.001'.",
                                       ci_of("cardiovascular", "winner vs runner-up"),
                                       ci_of("cardiovascular", "winner vs base CTI"), B, 1/B, 1/B))
wr(S3A, "Supp_Table_S3A_frozen_rules.csv")

S3B <- data.frame(Index = unname(mk_lab[mk_vars]),
                  `AUC, all-cause (120 months)` = unname(round(rule_ac$Pool, 4)),
                  `AUC, cardiovascular (120 months)` = unname(round(rule_cvd$Pool, 4)),
                  check.names = FALSE)
wr(S3B, "Supp_Table_S3B_candidate_pool.csv")
wr(optim_tab, "Supp_Table_S3C_selection_optimism.csv")
wr(delta_tab, "Supp_Table_S3D_delta_AUC.csv")

NOTE <- data.frame(Item = c(
  "Cells checked (12 indices x 2 outcomes x 3 horizons)",
  "Cells identical to main AUC after rounding to 4 decimals",
  "Cardiovascular cells verified by independent U statistic",
  "Maximum raw |difference|",
  "Interpretation of raw difference",
  "Independent verification method",
  "Analysis weights",
  "Variance estimator (all AUC, cutoff, sensitivity, specificity, Youden CIs)",
  "Bootstrap resampling unit",
  "CI type",
  "Internal resampling repeats",
  "Optimism at 120 months",
  "Winner selection stability at 120 months",
  "Smallest reportable two-sided P",
  "Direction handling",
  "Frozen-rule validation status"),
  Value = c(
    as.character(nrow(pts)),
    sprintf("%d/%d (100%%)", sum(pts$Match_4dp), nrow(pts)),
    sprintf("%d/%d", sum(pts$Match_4dp & pts$Outcome == "cardiovascular"),
            sum(pts$Outcome == "cardiovascular")),
    sprintf("%.6f", max(pts$Abs_diff_raw)),
    "Rounding only: main table reports AUC to 4 decimals, U statistic to 6 (upper bound 5e-5)",
    "Independently implemented IPCW-weighted Mann-Whitney U statistic, ties counted 0.5",
    if (USE_SURVEY_WEIGHTS)
      "w_adj (fasting-subsample weight) x IPCW; G(t-) from an unweighted marginal Kaplan-Meier"
    else "IPCW only; G(t-) from an unweighted marginal Kaplan-Meier",
    sprintf("Paired bootstrap, B=%d; censoring KM G(t) re-estimated, IPCW weights recomputed and Youden cutoff re-searched within each replicate", B),
    if (USE_SURVEY_WEIGHTS)
      sprintf("Primary sampling units resampled with replacement within each stratum (SDMVSTRA:SDMVPSU key); B=%d", B)
    else sprintf("Individual participants resampled with replacement; B=%d", B),
    "Bootstrap percentile (2.5th/97.5th); NOT AUC +/- 1.96 x SE",
    "Selection among all 12 indices and the threshold search repeated inside every replicate",
    sprintf("%.4f / %.4f; corrected AUC %.4f / %.4f",
            op120$Optimism[op120$Outcome=="all-cause"],
            op120$Optimism[op120$Outcome=="cardiovascular"],
            op120$`Optimism-corrected AUC`[op120$Outcome=="all-cause"],
            op120$`Optimism-corrected AUC`[op120$Outcome=="cardiovascular"]),
    sprintf("%s / %s", stab_pct("all-cause"), stab_pct("cardiovascular")),
    sprintf("1/%d = %.4f; reported as '<%.4f', not '<0.001'", B, 1/B, 1/B),
    sprintf("%d/%d cells with AUC<0.5 flagged inverse; cutoff/sensitivity/specificity/Youden suppressed",
            sum(pts$Inverse), nrow(pts)),
    "NHANES development complete; CHARLS unchanged-rule evaluation is still required and will be reported separately"),
  check.names = FALSE)
wr(NOTE, "Supp_Note_1_verification_summary.csv")

cat("\n【冻结规则】\n")
print(S3A[, c("Outcome","Selected index","Frozen cutoff (95% CI)",
              "AUC (95% CI)","Direction","Weighting")], row.names = FALSE)
cat("\n【12 选 1 稳定性 @120】\n")
print(op120[, c("Outcome","Original winner","Naive AUC","Optimism",
                "Optimism-corrected AUC","Selection stability")], row.names = FALSE)
cat("\n【配对 Delta-AUC】\n")
print(delta_tab[, c("Outcome","Comparison","Delta-AUC (95% CI)",
                    "Bootstrap P (two-sided)","CI excludes zero")], row.names = FALSE)
elapsed(t6)

## ===================== 7. 双轨对照 + 决策闸门 =====================
t7 <- phase(7, "双轨对照与采用加权版的决策闸门")
orig <- list(
  s3a = "Supp_Table_S3A_frozen_rules.csv",
  s3c = "Supp_Table_S3C_selection_optimism.csv",
  s3d = "Supp_Table_S3D_delta_AUC.csv")
rd0 <- function(f) if (file.exists(f))
  read.csv(f, check.names = FALSE, stringsAsFactors = FALSE) else NULL
o3a <- rd0(orig$s3a); o3c <- rd0(orig$s3c); o3d <- rd0(orig$s3d)

get_o <- function(df, outcome, col) {
  if (is.null(df) || !"Outcome" %in% names(df) || !col %in% names(df)) return(NA_character_)
  r <- df[grepl(outcome, df$Outcome, ignore.case = TRUE), ]
  if (!nrow(r)) return(NA_character_)
  as.character(r[[col]][1])
}
o_winner_ac  <- get_o(o3a, "all-cause", "Selected index")
o_cut_ac     <- num1(get_o(o3a, "all-cause", "Frozen cutoff (95% CI)"))
o_auc_ac     <- num1(get_o(o3a, "all-cause", "AUC (95% CI)"))
o_winner_cvd <- get_o(o3a, "cardiovascular", "Selected index")
o_cut_cvd    <- num1(get_o(o3a, "cardiovascular", "Frozen cutoff (95% CI)"))
o_op_ac      <- if (!is.null(o3c)) {
  r <- o3c[grepl("all-cause", o3c$Outcome, ignore.case = TRUE) &
             o3c$`Horizon (months)` == T_MAIN, ]
  if (nrow(r)) as.numeric(r$Optimism[1]) else NA_real_
} else NA_real_
o_d_ac <- if (!is.null(o3d)) {
  r <- o3d[grepl("all-cause", o3d$Outcome, ignore.case = TRUE) &
             grepl("runner-up", o3d$Comparison, fixed = TRUE), ]
  if (nrow(r)) as.character(r$`Delta-AUC (95% CI)`[1]) else NA_character_
} else NA_character_

n_op_ac <- as.numeric(op120$Optimism[op120$Outcome == "all-cause"])
n_d_ac  <- ci_of("all-cause", "winner vs runner-up")

cmp <- data.frame(
  Item = c("Analysis weights", "Bootstrap resampling",
           "AC winner @120", "AC frozen cutoff @120", "AC AUC @120",
           "AC optimism @120", "AC Delta-AUC vs runner-up",
           "CVD winner @120", "CVD frozen cutoff @120",
           "AC winner unchanged", "AC cutoff absolute change"),
  IPCW_only = c("IPCW only (no sampling weights)", "individual sample.int",
                o_winner_ac, if (is.na(o_cut_ac)) NA_character_ else sprintf("%.5f", o_cut_ac),
                if (is.na(o_auc_ac)) NA_character_ else sprintf("%.4f", o_auc_ac),
                if (is.na(o_op_ac)) NA_character_ else sprintf("%.4f", o_op_ac),
                o_d_ac, o_winner_cvd,
                if (is.na(o_cut_cvd)) NA_character_ else sprintf("%.5f", o_cut_cvd),
                NA_character_, NA_character_),
  Survey_weighted = c("w_adj x IPCW", "PSU resampled within strata",
                      mk_lab[[rule_ac$Marker]], sprintf("%.5f", rule_ac$Cutoff),
                      sprintf("%.4f", rule_ac$AUC),
                      if (is.na(n_op_ac)) NA_character_ else sprintf("%.4f", n_op_ac),
                      n_d_ac, mk_lab[[rule_cvd$Marker]],
                      sprintf("%.5f", rule_cvd$Cutoff),
                      as.character(identical(o_winner_ac, mk_lab[[rule_ac$Marker]])),
                      if (is.na(o_cut_ac)) NA_character_ else
                        sprintf("%.5f", abs(rule_ac$Cutoff - o_cut_ac))),
  stringsAsFactors = FALSE)
write.csv(cmp, "Table_S0_weighting_comparison.csv", row.names = FALSE, na = "NA")
cat("\n===== 双轨对照 =====\n"); print(cmp, row.names = FALSE)

winner_same <- is.na(o_winner_ac) || identical(o_winner_ac, mk_lab[[rule_ac$Marker]])
cut_diff    <- if (is.na(o_cut_ac)) NA_real_ else abs(rule_ac$Cutoff - o_cut_ac)
cat("\n===== 决策闸门 =====\n")
if (is.na(o_winner_ac)) {
  cat("  · 未找到原版 S3A，无法对照；请先用 USE_SURVEY_WEIGHTS <- FALSE 跑一遍。\n")
} else {
  cat(sprintf("  · AC winner 是否仍为 %s: %s\n", o_winner_ac,
              if (winner_same) "是 ✓" else "★ 否 —— 手稿结论必须重写"))
  cat(sprintf("  · AC frozen cutoff 位移: %.5f (%.5f -> %.5f)\n",
              cut_diff, o_cut_ac, rule_ac$Cutoff))
  if (!is.na(cut_diff) && cut_diff > 0.001)
    cat("  ★ cutoff 位移 > 0.001：CHARLS 冻结规则代码的 3 个常量必须同步更新。\n")
}
if (!winner_same)
  cat("  ★★ 12 选 1 的 winner 变了。若采用加权版，需重写：手稿 Results/Abstract 的\n",
      "     CTI-ABSI 主结论、CHARLS 冻结规则（index + cutoff）、全部图注与回复信。\n")
cat("  · 若不想推翻已交付结果：保持 USE_SURVEY_WEIGHTS <- FALSE，\n",
    "    只在 Methods / 表注写明「预测性能用 IPCW-only，主 Cox / 基线表用 survey-weighted，\n",
    "    两者为不同 estimand，分别标注」。上传的全流程代码里已有此既定做法。\n")

methods_note <- c(
  "Two mutually consistent Methods wordings (choose ONE):",
  "",
  "Option A - keep IPCW-only prediction metrics (RECOMMENDED if winner/cutoff changed):",
  "  Baseline characteristics, quartiles and the primary Cox models used the",
  "  NHANES complex survey design (id = SDMVPSU; strata = SDMVSTRA; weights = w_adj).",
  "  Time-dependent ROC, the Youden-optimal cutoff, calibration and their bootstrap",
  "  confidence intervals used inverse-probability-of-censoring weights only,",
  "  estimated from an unweighted marginal Kaplan-Meier G(t-), because these",
  "  prediction-performance estimands are defined conditionally on the analytic",
  "  cohort. These are different estimands from the survey-weighted hazard ratios",
  "  and are labelled separately in the methods table. CHARLS prediction metrics",
  "  additionally incorporated bio_weight2 to respect its complex survey design.",
  "",
  "Option B - adopt w_adj x IPCW throughout (only if the comparison table is clean):",
  "  All NHANES analyses used the declared survey design (id = SDMVPSU;",
  "  strata = SDMVSTRA; weights = w_adj). For time-dependent ROC, calibration and",
  "  the frozen-rule derivation, w_adj was multiplied into the case and control",
  "  IPCW weights; G(t) was estimated by an unweighted marginal Kaplan-Meier and",
  "  evaluated at G(t-). Primary sampling units were resampled with replacement",
  "  within each stratum in every bootstrap replicate, using the SDMVSTRA:SDMVPSU",
  "  key. CHARLS used bio_weight2 x IPCW weights with the same resampling scheme.",
  "",
  "Do NOT write 'identical estimand' unless both cohorts use the same weighting",
  "scheme and the same bootstrap resampling unit.",
  "",
  "Downstream files that MUST be updated if Option B is adopted:",
  "  1  Supp_Table_S1/S2/S3A/S3B/S3C/S3D/Note_1 -> use the *_svy.csv versions",
  "  2  tdROC plotting scripts -> make_ipcw(..., sw = dat[['w_adj']]); read *_svy S2",
  "  3  NHANES calibration script -> make_risk_weights(..., sw); Brier sum/sum; PSU bootstrap",
  "  4  CHARLS frozen-rule script -> FROZEN_CUTOFF / _LO / _HI (and possibly the index)",
  "  5  CHARLS tdROC / calibration legends -> replace 'NHANES IPCW only'",
  "  6  Response to Comment 8 -> all sensitivity/specificity/cutoff/optimism numbers",
  "  7  Manuscript Methods -> state which analyses used which weights",
  "  8  Supersede the pROC binary-ROC and DeLong outputs (already obsolete)")
writeLines(methods_note, "NHANES_weighting_methods_note.txt")

elapsed(t7)
cat(sprintf("\n全流程结束 | 总耗时 %.1f 分钟\n",
            as.numeric(difftime(Sys.time(), T_START, units = "mins"))))
cat("交付表：S1 / S2 / S3A / S3B / S3C / S3D / Note_1（共 7 个 CSV，带 _svy 后缀）\n")
cat("对照表：Table_S0_weighting_comparison.csv | 措辞：NHANES_weighting_methods_note.txt\n")
cat("提示：先用 USE_SURVEY_WEIGHTS <- FALSE 跑一遍生成原版表，再改 TRUE 跑一遍对照。\n")
###############################################################################
# Comment 11 · NHANES 统一最小调整集敏感性
# 与 CHARLS Sensitivity_uniform_minimal_adjustment.csv 拼成 24 行 supplementary table (see docs/METHODS_MAP.md)
#
# 只新增敏感性：不替换主表、不连锁下游、不改暴露定义、不碰 _Q / _Q_num / q_num_temp
# 局部命名一律 nh_*，不依赖会话里被覆盖的 exposures / fmt / SECTION_OUT
###############################################################################

library(survey)
library(survival)
library(dplyr)

if (!exists("cohort")) stop("找不到 cohort；请先运行纳排 / 插补 / 标准化段")

## ---- 0. 口径开关（三个决定都在这里）-------------------------------------
PRIMARY_COVARS <- c(          # ★ final主表 Model 3，逐字一致；不含 BMXBMI
  "RIDAGEYR", "RIAGENDR", "race_ethnicity_label", "education_level",
  "pir_level", "marital_status", "smoking_status", "drinking_status",
  "cvd_hist_label", "diabetes_hist_label", "hypertension_hist_label",
  "dyslipidemia_hist_label"
)
MINIMAL_COVARS <- c(          # PRIMARY 的严格子集：社会人口 + SES + 生活方式
  "RIDAGEYR", "RIAGENDR", "race_ethnicity_label", "education_level",
  "pir_level", "marital_status", "smoking_status", "drinking_status"
)
# 与 CHARLS minimal(7) 概念平行：CHARLS 用 residence/total_consumption 代替
# race/pir；CHARLS 主 Cox 无 marital_yn，故其 minimal 也不含 marital。
# 两者都不含代谢合并症、心血管病史、BMI、肌酐。

RUN_CVD_TOO          <- FALSE   # FALSE = 全因 12 行（总表 24 行）；TRUE = 24 行（总表 36 行）
STRICT_COMMON_DOMAIN <- TRUE    # TRUE = primary / minimal 共用同一 subset(design) 域
OUT_DIR_NH <- file.path(getwd(), "Cox_weighted")   # ★ 无条件赋值，防会话覆盖
dir.create(OUT_DIR_NH, showWarnings = FALSE, recursive = TRUE)

stopifnot(all(MINIMAL_COVARS %in% PRIMARY_COVARS))
cat(sprintf("[调整集] primary %d 个 | minimal %d 个 | 去掉: %s\n",
            length(PRIMARY_COVARS), length(MINIMAL_COVARS),
            paste(setdiff(PRIMARY_COVARS, MINIMAL_COVARS), collapse = ", ")))

## ---- 1. 局部暴露名 + 列守卫 ---------------------------------------------
nh_exps <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
             "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")
nh_sd   <- paste0(nh_exps, "_sd")

need <- c(nh_sd, PRIMARY_COVARS, "survival_time_months",
          "all_cause_mortality", "w_adj", "SDMVPSU", "SDMVSTRA")
if (isTRUE(RUN_CVD_TOO)) need <- c(need, "cvd_mortality")
lack <- setdiff(need, names(cohort))
if (length(lack))
  stop("cohort 缺列: ", paste(lack, collapse = ", "),
       "\n  _sd 列须沿用主表的标准化定义，本段不重算暴露。")

## ---- 2. 一次性重建 design + 统一域 --------------------------------------
invisible(utils::capture.output(
  base_design <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA,
                           weights = ~w_adj, data = cohort, nest = TRUE)))
v <- base_design$variables

keep <- is.finite(v$survival_time_months) & v$survival_time_months > 0 &
  !is.na(v$all_cause_mortality) & v$all_cause_mortality %in% c(0, 1)
if (isTRUE(RUN_CVD_TOO))
  keep <- keep & !is.na(v$cvd_mortality) & v$cvd_mortality %in% c(0, 1)
for (z in c(nh_sd, PRIMARY_COVARS, "w_adj", "SDMVPSU", "SDMVSTRA"))
  keep <- keep & !is.na(v[[z]])

if (isTRUE(STRICT_COMMON_DOMAIN)) {
  invisible(utils::capture.output(nh_des <- subset(base_design, keep)))
} else {
  nh_des <- base_design
  warning("STRICT_COMMON_DOMAIN=FALSE：两列模型样本可能不同，敏感性不可直接比较")
}
dd <- nh_des$variables

cat(sprintf("[NHANES 域] N=%d | 全因死亡=%d | 删失=%d | 人年=%.1f | 随访 %.0f-%.0f 月\n",
            nrow(dd), sum(dd$all_cause_mortality == 1),
            sum(dd$all_cause_mortality == 0),
            sum(dd$survival_time_months) / 12,       # ★ 月 → 人年，与 CHARLS（年）不同
            min(dd$survival_time_months), max(dd$survival_time_months)))
w <- suppressWarnings(as.numeric(weights(nh_des)))
cat(sprintf("[设计] weights(): n=%d | 有限=%d | 非常数=%s | PSU=%d | strata=%d\n",
            length(w), sum(is.finite(w)),
            length(unique(round(w[is.finite(w)], 6))) > 1,
            length(unique(dd$SDMVPSU)), length(unique(dd$SDMVSTRA))))

## ---- 3. 拟合 / 提取：CI 一律用 robust SE，不取 conf.int ------------------
NH_SE_SRC <- character(0)

nh_fit <- function(rhs, outcome) {
  f <- as.formula(paste0("Surv(survival_time_months, ", outcome, ") ~ ", rhs))
  z <- NULL
  invisible(utils::capture.output(
    z <- tryCatch(suppressWarnings(svycoxph(f, design = nh_des)),
                  error = function(e) {
                    cat("  !! 拟合失败:", conditionMessage(e), "\n"); NULL
                  })))
  z
}

nh_extract <- function(m, term) {
  bad <- c(HR = NA_real_, CI_low = NA_real_, CI_high = NA_real_, P = NA_real_)
  if (is.null(m)) return(bad)
  s <- tryCatch(summary(m), error = function(e) NULL)
  if (is.null(s)) return(bad)
  cf <- s$coefficients
  if (is.null(cf) || !term %in% rownames(cf)) return(bad)
  
  b  <- suppressWarnings(as.numeric(cf[term, "coef"]))
  cn <- colnames(cf)
  pc <- grep("^Pr", cn, value = TRUE)
  p  <- if (length(pc)) suppressWarnings(as.numeric(cf[term, pc[1]])) else NA_real_
  
  rc <- grep("robust", cn, ignore.case = TRUE, value = TRUE)   # ★ design-based SE
  if (length(rc)) {
    se <- suppressWarnings(as.numeric(cf[term, rc[1]])); src <- rc[1]
  } else {
    sc <- grep("se\\(coef\\)|^se$|std", cn, ignore.case = TRUE, value = TRUE)
    if (!length(sc)) return(bad)
    se <- suppressWarnings(as.numeric(cf[term, sc[1]]))
    src <- paste0("FALLBACK:", sc[1])
  }
  NH_SE_SRC <<- unique(c(NH_SE_SRC, src))
  if (!all(is.finite(c(b, se))) || se <= 0) return(bad)
  
  c(HR = exp(b), CI_low = exp(b - 1.96 * se), CI_high = exp(b + 1.96 * se), P = p)
}

nh_fmt <- function(s) {
  if (length(s) < 4 || !all(is.finite(s[1:4]))) return("-")
  paste(sprintf("%.3f (%.3f-%.3f)", s[1], s[2], s[3]),
        if (s[4] < 0.001) "<0.001" else sprintf("%.3f", s[4]), sep = ", ")
}

## ---- 4. 试拟合硬守卫 -----------------------------------------------------
out_vec <- if (isTRUE(RUN_CVD_TOO))
  c("all_cause_mortality", "cvd_mortality") else "all_cause_mortality"

probe <- nh_extract(
  nh_fit(paste(nh_sd[1], "+", paste(PRIMARY_COVARS, collapse = " + ")),
         out_vec[1]), nh_sd[1])
if (!is.finite(probe[1]))
  stop("试拟合无有限 HR → 检查 design / 权重 / 协变量类型，勿往下跑")
cat(sprintf("[试拟合] CTI primary HR=%.4f (%.4f–%.4f), P=%.4g  OK | SE 列=%s\n",
            probe[1], probe[2], probe[3], probe[4],
            paste(NH_SE_SRC, collapse = " | ")))
if (any(grepl("FALLBACK", NH_SE_SRC)))
  warning("robust SE 未命中：表注 'design-based SE' 口径需改，勿交稿")

## ---- 5. 12（或 24）个 svycoxph -----------------------------------------
sens_nh <- data.frame()
for (oc in out_vec) {
  oc_lab <- ifelse(oc == "all_cause_mortality", "All-cause", "CVD")
  for (i in seq_along(nh_exps)) {
    nm <- nh_exps[i]; sdv <- nh_sd[i]
    s_f <- nh_extract(nh_fit(paste(sdv, "+", paste(PRIMARY_COVARS, collapse = " + ")), oc), sdv)
    s_m <- nh_extract(nh_fit(paste(sdv, "+", paste(MINIMAL_COVARS, collapse = " + ")), oc), sdv)
    hr_f <- s_f[1]; hr_m <- s_m[1]
    fit_ok <- is.finite(hr_f) && is.finite(hr_m)
    sens_nh <- rbind(sens_nh, data.frame(
      Index               = nm,
      Outcome             = oc_lab,
      Primary_Model3      = nh_fmt(s_f),
      Uniform_minimal     = nh_fmt(s_m),
      HR_primary          = round(hr_f, 4),
      HR_minimal          = round(hr_m, 4),
      HR_ratio            = if (fit_ok) round(hr_m / hr_f, 3) else NA,
      Direction_unchanged = if (fit_ok) (hr_f > 1) == (hr_m > 1) else NA,
      Sig_primary         = if (is.finite(s_f[4])) s_f[4] < 0.05 else NA,
      Sig_minimal         = if (is.finite(s_m[4])) s_m[4] < 0.05 else NA,
      Fit_ok              = fit_ok,
      stringsAsFactors    = FALSE))
    cat(sprintf("  %-9s %-9s primary %.3f | minimal %.3f | ratio %s | %s\n",
                nm, oc_lab, hr_f, hr_m,
                if (fit_ok) sprintf("%.3f", hr_m / hr_f) else "NA",
                if (fit_ok) "OK" else "!! 拟合失败"))
  }
}

f_nh <- file.path(OUT_DIR_NH, "Sensitivity_uniform_minimal_adjustment_NHANES.csv")
write.csv(sens_nh, f_nh, row.names = FALSE)
cat(sprintf("[写出] %s | 存在=%s | %d 行 x %d 列\n",
            f_nh, file.exists(f_nh), nrow(sens_nh), ncol(sens_nh)))
print(sens_nh[, c("Index","Outcome","Primary_Model3","Uniform_minimal","HR_ratio")],
      row.names = FALSE)

## ---- 6. 三件事：方向 / 显著性 / 排序（分结局）----------------------------
for (oc_lab in unique(sens_nh$Outcome)) {
  z <- sens_nh %>% filter(Outcome == oc_lab); ok <- z$Fit_ok
  cat(sprintf("\n[%s] 拟合成功 %d/%d | 方向一致 %d/%d | 显著性一致 %d/%d\n",
              oc_lab, sum(ok), nrow(z),
              sum(z$Direction_unchanged, na.rm = TRUE), sum(ok),
              sum(z$Sig_primary == z$Sig_minimal, na.rm = TRUE), sum(ok)))
  cat(sprintf("       排序完全一致=%s | Spearman=%.3f | HR_ratio %.3f–%.3f\n",
              identical(order(-z$HR_primary), order(-z$HR_minimal)),
              cor(z$HR_primary, z$HR_minimal, method = "spearman"),
              min(z$HR_ratio, na.rm = TRUE), max(z$HR_ratio, na.rm = TRUE)))
}
cat("SE 列:", paste(unique(NH_SE_SRC), collapse = " | "), "\n")

## ---- 7. 主表核对（可选；readxl 不在就跳过）--------------------------------
f0 <- file.path(getwd(), "Cox_CTI_AllCause.xlsx")
if (file.exists(f0)) {
  a <- tryCatch(readxl::read_excel(f0), error = function(e) NULL)
  if (!is.null(a) && "Model3" %in% names(a))
    cat("[主表核对] CTI Model3 首行:", as.character(a$Model3[1]),
        "| 本段:", sens_nh$Primary_Model3[1], "\n")
} else cat("[主表核对] 未找到 Cox_CTI_AllCause.xlsx（不影响敏感性表）\n")


###############################################################################
# 环境 2 · NHANES → 跨队列导出（自包含修复版）
# 输出 36 行 × 33 列，字段与 CHARLS_estimates_for_meta.csv 完全同名同序
###############################################################################
options(survey.lonely.psu = "adjust")      # ★ 新会话必补
library(survey); library(survival)

## ---- 0. 配置 ---------------------------------------------------------------
## ★ 若本环境工作目录与 CHARLS 不同，直接改成 CHARLS 那份 CSV 所在的绝对路径：
## SHARE_DIR <- CHARLS_DIR
SHARE_DIR <- file.path(getwd(), "cross_cohort_export")
dir.create(SHARE_DIR, showWarnings = FALSE, recursive = TRUE)
EXPORT_BRIDGE <- TRUE                       # M1_weighted / M1_unweighted 桥接行

EX12 <- c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
          "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")
NH_SD <- paste0(EX12, "_sd")

## ★ final Model 3：12 变量，含 marital_status / cvd_hist_label，不含 BMXBMI
NH_FULL <- c("RIDAGEYR","RIAGENDR","race_ethnicity_label","education_level",
             "pir_level","marital_status","smoking_status","drinking_status",
             "cvd_hist_label","diabetes_hist_label","hypertension_hist_label",
             "dyslipidemia_hist_label")

if (!exists("cohort")) stop("缺 cohort：请先在本环境跑纳排 / 权重 / 标准化段")
need <- c(NH_SD, NH_FULL, "survival_time_months", "all_cause_mortality",
          "w_adj", "SDMVPSU", "SDMVSTRA")
lack <- setdiff(need, names(cohort))
if (length(lack)) stop("cohort 缺列: ", paste(lack, collapse=", "))
if (exists("covar_model3") && grepl("BMXBMI", paste(covar_model3, collapse="")))
  message("[诊断] 会话里的 covar_model3 含 BMXBMI（作废版）；本导出使用内置 12 变量final版")

## ---- 1. 工具 ---------------------------------------------------------------
winsor <- function(x, p=c(.01,.99)) {
  x <- suppressWarnings(as.numeric(x)); q <- quantile(x,p,na.rm=TRUE,names=FALSE)
  pmin(pmax(x,q[1]),q[2])
}
## 从 raw 与 _sd 的线性关系反推标准化 SD；R² 自检；记录是否需额外夹尾
implied <- function(raw, z) {
  x <- suppressWarnings(as.numeric(raw)); s <- suppressWarnings(as.numeric(z))
  ok <- is.finite(x) & is.finite(s)
  if (sum(ok) < 100) return(c(SD=NA_real_, R2=NA_real_, wins=FALSE))
  a <- c(cov(x[ok],s[ok])/var(s[ok]), cor(x[ok],s[ok])^2, 0)
  xw <- winsor(x); b <- c(cov(xw[ok],s[ok])/var(s[ok]), cor(xw[ok],s[ok])^2, 1)
  if (is.finite(b[2]) && (!is.finite(a[2]) || b[2] > a[2] + 1e-9)) b else a
}
getcol <- function(df, nm) {
  if (nm %in% names(df)) return(df[[nm]])
  a <- names(df)[tolower(names(df)) == tolower(nm)]
  if (length(a)) df[[a[1]]] else rep(NA_real_, nrow(df))
}

## ★ list 版：绝不 c() 混 numeric/character
te_se_svy <- function(fit, term) {
  bad <- list(TE=NA_real_, seTE=NA_real_, SECOL=NA_character_)
  if (is.null(fit)) return(bad)
  cf <- tryCatch(summary(fit)$coefficients, error=function(e) NULL)
  if (is.null(cf) || !term %in% rownames(cf)) return(bad)
  cn <- colnames(cf); b <- suppressWarnings(as.numeric(cf[term,"coef"]))
  rc <- grep("robust", cn, ignore.case=TRUE, value=TRUE)
  if (!length(rc)) stop("未命中 robust SE 列，禁止回退 model-based：", paste(cn,collapse=" | "))
  se <- suppressWarnings(as.numeric(cf[term, rc[1]]))
  if (!all(is.finite(c(b,se))) || se<=0) return(bad)
  list(TE=b, seTE=se, SECOL=rc[1])
}

## 只吞 design 摘要，真实报错显式打印
fit_on <- function(des, rhs, label="") {
  f <- as.formula(paste("Surv(survival_time_months, all_cause_mortality) ~", rhs))
  err <- NULL; z <- NULL
  invisible(utils::capture.output(
    z <- tryCatch(suppressWarnings(svycoxph(f, design=des)),
                  error=function(e){ err <<- conditionMessage(e); NULL })))
  if (!is.null(err)) cat(sprintf("  !! svycoxph %s: %s\n", label, err))
  z
}
fit_ols <- function(dd, rhs) {
  tryCatch(coxph(as.formula(paste("Surv(survival_time_months, all_cause_mortality) ~",rhs)),
                 data=dd),
           error=function(e){ cat("  !! coxph:", conditionMessage(e), "\n"); NULL })
}

## ---- 2. 域决策：优先 >=0（主表同源），失败才整体回退 >0，且明确打印 -------
build <- function(keep_zero) {
  v <- cohort
  k <- is.finite(v$survival_time_months) &
    !is.na(v$all_cause_mortality) & v$all_cause_mortality %in% c(0,1)
  k <- k & if (keep_zero) v$survival_time_months >= 0 else v$survival_time_months > 0
  for (z in c(NH_SD, NH_FULL, "w_adj","SDMVPSU","SDMVSTRA")) k <- k & !is.na(v[[z]])
  invisible(utils::capture.output(
    des <- svydesign(id=~SDMVPSU, strata=~SDMVSTRA, weights=~w_adj,
                     data=v[k,], nest=TRUE)))
  des
}
rhs_probe <- paste(NH_SD[5], "+", paste(NH_FULL, collapse=" + "))   # CTI_ABSI
try_domain <- function(keep_zero) {
  des <- build(keep_zero)
  r <- te_se_svy(fit_on(des, rhs_probe, if(keep_zero) ">=0" else ">0"), NH_SD[5])
  list(des=des, ok=is.finite(r$TE), hr=exp(r$TE))
}
t0 <- try_domain(TRUE)
if (t0$ok) {
  des <- t0$des; DOMAIN_LABEL <- ">=0 (主表同源)"
} else {
  cat("[域决策] >=0 域的 svycoxph 失败 → 尝试 >0 域\n")
  t1 <- try_domain(FALSE)
  if (!t1$ok) stop("两个域都拟合失败；请把上面的 !! svycoxph 报错贴回")
  des <- t1$des; DOMAIN_LABEL <- ">0 (回退：排除 2 例 0 月同月死亡)"
}
dd <- des$variables
cat(sprintf("[NHANES] %s | N=%d 死亡=%d 人年=%.1f 随访 %.0f-%.0f 月 | 探针 CTI_ABSI=%.4f\n",
            DOMAIN_LABEL, nrow(dd), sum(dd$all_cause_mortality==1),
            sum(dd$survival_time_months)/12,
            min(dd$survival_time_months), max(dd$survival_time_months), t0$hr))

## ---- 3. ★ 锚点硬校验：与 Comment 11 final主表对齐 -------------------------
p0 <- te_se_svy(fit_on(des, rhs_probe, "anchor"), NH_SD[5])
cat(sprintf("[锚点] CTI_ABSI HR=%.4f SE=%.4f | SE列=%s（期望 1.289 / robust se）\n",
            exp(p0$TE), p0$seTE, p0$SECOL))
stopifnot(is.finite(p0$TE), abs(exp(p0$TE) - 1.289) < 0.02,
          grepl("robust", p0$SECOL, ignore.case=TRUE))
cat("[锚点] 通过 ✓\n")

## ---- 4. 元数据（与 CHARLS 文件同名字段）-----------------------------------
N   <- nrow(dd)
D   <- sum(dd$all_cause_mortality == 1)
PY  <- sum(dd$survival_time_months) / 12
Fmin <- min(dd$survival_time_months); Fmax <- max(dd$survival_time_months)
SrcN <- nrow(cohort)
SrcD <- sum(cohort$all_cause_mortality == 1, na.rm=TRUE)

rows <- list()
add <- function(e, i, model, rhs, fit, term) {
  r <- if (identical(model, "M1_unweighted")) {
    m <- fit; if (is.null(m)) return(invisible(NULL))
    list(TE=as.numeric(coef(m)[term]),
         seTE=as.numeric(sqrt(vcov(m)[term,term])),
         SECOL="model-based (bridge only)")
  } else te_se_svy(fit, term)
  if (!is.finite(r$TE) || !is.finite(r$seTE)) {
    cat(sprintf("  !! %-9s %-13s 无有效 TE/seTE，跳过\n", e, model))
    return(invisible(NULL))
  }
  ## ★ SD 从全随访框 cohort 反推（与 CHARLS 的 5453 框对称），不是分析域 dd
  imp <- implied(getcol(cohort, e), getcol(cohort, term))
  rows[[length(rows)+1]] <<- data.frame(
    Exposure=e, Cohort="NHANES", Outcome="AllCause", CVD_available=TRUE,
    Model=model, TE=r$TE, seTE=r$seTE, HR=exp(r$TE),
    CI_low=exp(r$TE-1.96*r$seTE), CI_high=exp(r$TE+1.96*r$seTE),
    Exposure_col=term, Raw_col=e,
    SD_raw_winsorised=round(imp[1],6), SD_R2=round(imp[2],6),
    Winsorised=as.logical(imp[3]), SD_frame_N=SrcN,
    N=N, Deaths=D, PersonYears=round(PY,1),
    SourceFrame_N=SrcN, SourceFrameDeaths=SrcD,
    Follow_min=Fmin, Follow_max=Fmax, TimeUnit="months",
    TimeVar="survival_time_months", EventVar="all_cause_mortality",
    WeightVar="w_adj", PSU_Var="SDMVPSU", Strata_Var="SDMVSTRA",
    SE_column_used=as.character(r$SECOL),
    SE_source=if (identical(model,"M1_unweighted")) "model-based (bridge only)"
    else "design-based robust",
    Model3_covariates=if (model=="M3_weighted") paste(NH_FULL, collapse=" + ")
    else "(none / bridge)",
    Model_formula=rhs, stringsAsFactors=FALSE)
}

## ---- 5. 12 × 3 重跑 -------------------------------------------------------
for (i in seq_along(EX12)) {
  e <- EX12[i]; s <- NH_SD[i]
  rhs3 <- paste(s, "+", paste(NH_FULL, collapse=" + "))
  add(e, i, "M3_weighted",   rhs3, fit_on(des, rhs3, e), s)
  if (isTRUE(EXPORT_BRIDGE)) {
    add(e, i, "M1_weighted",   s, fit_on(des, s, paste(e,"M1w")), s)
    add(e, i, "M1_unweighted", s, fit_ols(dd, s), s)
  }
  one <- Filter(function(z) z$Exposure==e && z$Model=="M3_weighted", rows)
  cat(sprintf("  %-9s %s | SD_raw=%.5g R2=%.4f Wins=%s\n", e,
              if (length(one)) sprintf("HR_M3=%.4f SE=%.4f", one[[1]]$HR, one[[1]]$seTE)
              else "★ M3 未导出",
              if (length(one)) one[[1]]$SD_raw_winsorised else NA,
              if (length(one)) one[[1]]$SD_R2 else NA,
              if (length(one)) one[[1]]$Winsorised else NA))
}

## ---- 6. 写出 + 闸门 -------------------------------------------------------
out <- do.call(rbind, rows)
f <- file.path(SHARE_DIR, "NHANES_estimates_for_meta.csv")
if (file.exists(f)) {
  old <- tryCatch(read.csv(f, check.names=FALSE, stringsAsFactors=FALSE), error=function(e) NULL)
  if (!is.null(old) && (!"Model" %in% names(old) || sum(old$Model=="M3_weighted")==0))
    file.remove(f)                        # 删掉可能存在的 M3=0 废文件
}
write.csv(out, f, row.names=FALSE)
cat(sprintf("[导出] %s | %d 行 | M3=%d | M1w=%d | M1u=%d\n", f, nrow(out),
            sum(out$Model=="M3_weighted"), sum(out$Model=="M1_weighted"),
            sum(out$Model=="M1_unweighted")))
m3 <- out[out$Model=="M3_weighted", ]
stopifnot(nrow(m3)==12L,
          all(grepl("robust", m3$SE_column_used, ignore.case=TRUE)),
          all(m3$SE_source=="design-based robust"),
          min(m3$SD_R2, na.rm=TRUE) > 0.98,
          all(m3$N==N), all(m3$Deaths==D))
cat("[自检] M3 SE 列:", paste(unique(m3$SE_column_used), collapse=" | "),
    "| SD_R2 最小 =", min(m3$SD_R2, na.rm=TRUE),
    "| SD_frame_N =", m3$SD_frame_N[1], "\n")

## ---- 7. ★ 与 CHARLS 的 raw 基准对照（早期版本标记的对称性检查）--------------
fch <- file.path(SHARE_DIR, "CHARLS_estimates_for_meta.csv")
if (file.exists(fch)) {
  c3 <- read.csv(fch, check.names=FALSE, stringsAsFactors=FALSE)
  c3 <- c3[c3$Model=="M3_weighted", ]
  cmp <- data.frame(
    Exposure=m3$Exposure,
    CH_Wins=c3$Winsorised[match(m3$Exposure,c3$Exposure)],
    NH_Wins=m3$Winsorised,
    CH_R2=c3$SD_R2[match(m3$Exposure,c3$Exposure)],
    NH_R2=m3$SD_R2,
    CH_SD=c3$SD_raw_winsorised[match(m3$Exposure,c3$Exposure)],
    NH_SD=m3$SD_raw_winsorised)
  print(cmp, row.names=FALSE)
  cat("[对照] Winsorised 不一致行数:",
      sum(cmp$CH_Wins != cmp$NH_Wins, na.rm=TRUE),
      "| 若 >0，表注按『共同标准化增量』保守措辞，数值不改\n")
} else {
  cat("[对照] 未找到 CHARLS CSV（跑完请复制到同一 SHARE_DIR 再核）\n")
}
###############################################################################
# NHANES · Full-distribution sensitivity — LOCKED v3
# 审计锁定：cohort N=11774 | time=survival_time_years(年) | event=mortstat
#   weight=w_adj | PSU=SDMVPSU | STRA=SDMVSTRA | HDL=HDL | ht=BMXHT | CRP=CRP
# ★ data 全表已对 LBXTR/LBXGLU/BMXBMI/BMXWAIST/CRP 做 1%/99% 缩尾
#   BMXHT/HDL 未缩尾 → full 版从 *.data 子表回并原始值
###############################################################################
options(survey.lonely.psu="adjust", stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(dplyr);library(survey);library(survival)})
OUT<-file.path(getwd(),"full_distribution_NHANES");dir.create(OUT,showWarnings=FALSE,recursive=TRUE)

## ===== 0. 配置（审计值写死）=====
TIME<-"survival_time_years"; EVENT<-"mortstat"; WCOL<-"w_adj"
PSU<-"SDMVPSU"; STRA<-"SDMVSTRA"
COV3<-paste("RIDAGEYR","factor(RIAGENDR)","race_ethnicity_label","education_level",
            "pir_level","marital_status","smoking_status","drinking_status",
            "cvd_hist_label","diabetes_hist_label","hypertension_hist_label",
            "dyslipidemia_hist_label",sep=" + ")
PRIMARY_HR<-NULL   ## ★ 建议填已发表 Model 3 的 12 个 HR，用于验证 COV3 是否逐字对齐
VAI_OVERRIDE<-NULL ## cohort 若有主分析 VAI 列，填列名（如 "VAI" / "vai"）
EXP12<-c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
         "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")

## ===== 1. 函数 =====
num<-function(x){if(inherits(x,"haven_labelled"))return(as.numeric(x));
  if(is.factor(x))return(suppressWarnings(as.numeric(as.character(x))));
  suppressWarnings(as.numeric(x))}
clamp_flag<-function(x,label){
  x<-num(x);x<-x[is.finite(x)]
  if(!length(x)){cat(sprintf("  %-14s 全 NA\n",label));return(TRUE)}
  q<-quantile(x,c(.01,.99),na.rm=TRUE,names=FALSE);n<-length(x)
  f1<-sum(x==q[1])/n;f99<-sum(x==q[2])/n
  capped<-abs(max(x)-q[2])<1e-6||abs(min(x)-q[1])<1e-6
  flag<-(f1>0.005||f99>0.005)&&capped
  cat(sprintf("  %-14s n=%6d min=%9.3f p1=%9.3f p99=%9.3f max=%9.3f | =p1:%.2f%% =p99:%.2f%% %s\n",
              label,n,min(x),q[1],q[2],max(x),100*f1,100*f99,if(flag)"★ 已缩尾"else"✓ 原始"))
  flag
}
fetch_raw<-function(obj,col,id="SEQN"){
  if(!exists(obj,envir=.GlobalEnv))return(NULL)
  z<-get(obj,envir=.GlobalEnv)
  if(!is.data.frame(z)||!(id%in%names(z))||!(col%in%names(z)))return(NULL)
  z<-z[,unique(c(id,col)),drop=FALSE]
  z[!duplicated(z[[id]]),,drop=FALSE]           ## 防 SEQN 重复导致 join 扩行
}

## ===== 2. 对象 + 子表回并 ===================================================
stopifnot(exists("cohort",envir=.GlobalEnv))
MAIN<-get("cohort",envir=.GlobalEnv); N0<-nrow(MAIN)
stopifnot("SEQN"%in%names(MAIN),
          all(c(TIME,EVENT,WCOL,PSU,STRA,"cycle","CRP","LBXTR","LBXGLU",
                "BMXBMI","BMXWAIST","BMXHT","HDL","RIDAGEYR","RIAGENDR")%in%names(MAIN)))
cat("[对象] cohort N =",N0,"\n")

SPEC<-list(
  tg      =list(obj="TG.data",  col="LBXTR"),
  glu     =list(obj="FBG.data", col="LBXGLU"),
  bmi     =list(obj="BMI.data", col="BMXBMI"),
  wc      =list(obj="WC.data",  col="BMXWAIST"),
  crp_conv=list(obj="CRP.data", col="LBXCRP"),
  crp_hs  =list(obj="CRP.data", col="LBXHSCRP"))
d<-MAIN
for(k in names(SPEC)){
  z<-fetch_raw(SPEC[[k]]$obj,SPEC[[k]]$col)
  if(is.null(z)){cat("[子表缺] ",k," <- ",SPEC[[k]]$obj,"$",SPEC[[k]]$col,"\n",sep="");next}
  names(z)[names(z)==SPEC[[k]]$col]<-paste0(".",k)
  d<-left_join(d,z,by="SEQN");stopifnot(nrow(d)==N0)
  cat(sprintf("[回并] %-9s <- %s$%-10s | 非NA %d\n",k,SPEC[[k]]$obj,
              SPEC[[k]]$col,sum(!is.na(d[[paste0(".",k)]]))))
}
## 放在第 2 节 for(k in names(SPEC)) 循环之后、clamp_flag 之前
FALLBACK_NH <- list(tg="LBXTR", glu="LBXGLU", bmi="BMXBMI", wc="BMXWAIST")
for (k in names(FALLBACK_NH)) {
  rc <- paste0(".",k); raw <- num(d[[rc]]); base <- num(MAIN[[FALLBACK_NH[[k]]]])
  nna <- sum(is.na(raw))
  if (nna>0) cat(sprintf("[回退] .%-4s 子表 NA %d 行 -> cohort$%s 补齐\n",
                         k,nna,FALLBACK_NH[[k]]))
  d[[rc]] <- coalesce(raw, base)
}

miss<-setdiff(names(SPEC),sub("^\\.","",grep("^\\.",names(d),value=TRUE)))
if(length(miss))stop("★ 缺未缩尾组分：",paste(miss,collapse=", "),
                     "\n  请确认 TG.data/FBG.data/BMI.data/WC.data/CRP.data 在环境中；",
                     "若子表也已缩尾，须从原始 XPT 重读。full-distribution 不能建立在已缩尾值上。")

## ★ 硬闸门：子表必须未缩尾
cat("\n[原始组分 clamp 自检（子表应显示 ✓ 原始）]\n")
dirty<-character()
for(k in names(SPEC))if(clamp_flag(d[[paste0(".",k)]],paste0("RAW ",k)))dirty<-c(dirty,k)
if(length(dirty))stop("★ 子表仍带缩尾特征：",paste(dirty,collapse=", "),
                      " → 改从原始 XPT 重读后再跑")

## ===== 3. CRP 单位重建（1.8.19 口径）+ 周期匹配 ===========================
cy<-as.character(MAIN$cycle)
conv<-c("1999-2000","2001-2002","2003-2004","2005-2006","2007-2008","2009-2010")
hs  <-c("2015-2016","2017-2018")
stopifnot(sum(!is.na(d$.crp_conv)&!(cy%in%conv))==0,
          sum(!is.na(d$.crp_hs)  &!(cy%in%hs))==0)
d$.crp_full<-case_when(cy%in%conv~d$.crp_conv*10,cy%in%hs~d$.crp_hs,TRUE~NA_real_)
## 第 3 节 .crp_full 生成后追加一行
d$.crp_full <- coalesce(d$.crp_full, num(MAIN$CRP))
cat(sprintf("[周期]\n"));print(table(cy))
cat(sprintf("[CRP] full: min=%.3f max=%.3f | 主分析(缩尾) min=%.3f max=%.3f\n",
            min(d$.crp_full,na.rm=TRUE),max(d$.crp_full,na.rm=TRUE),
            min(num(MAIN$CRP),na.rm=TRUE),max(num(MAIN$CRP),na.rm=TRUE)))
stopifnot(sum(!is.finite(d$.crp_full))==0)

## ===== 4. 组分两套：FULL(子表原始) / WINS(data 已缩尾) =====================
common<-list(ht=num(MAIN$BMXHT),hdl=num(MAIN$HDL),
             age=num(MAIN$RIDAGEYR),sex=num(MAIN$RIAGENDR))
FULL<-c(list(crp=d$.crp_full,tg=d$.tg,glu=d$.glu,bmi=d$.bmi,wc=d$.wc),common)
WINS<-c(list(crp=num(MAIN$CRP),tg=num(MAIN$LBXTR),glu=num(MAIN$LBXGLU),
             bmi=num(MAIN$BMXBMI),wc=num(MAIN$BMXWAIST)),common)

## VAI：优先继承主分析列，保证两版唯一差异来自 5 个被缩尾组分
vsrc<-if(!is.null(VAI_OVERRIDE))VAI_OVERRIDE else
  intersect(c("VAI","vai","CTI_VAI_base"),names(MAIN))[1]
if(!is.na(vsrc)&&!is.null(vsrc)){FULL$vai<-num(MAIN[[vsrc]]);WINS$vai<-FULL$vai
cat("[VAI] 继承主分析列 ",vsrc,"\n",sep="")
}else{cat("[VAI] 未找到主分析列，两版各自用本版组分现场重算（请与主分析核对尺度）\n")}

## ===== 5. build12（_sd/_Q 在各自分布重算）=================================
build12<-function(base,cp,tag){
  crp<-pmax(cp$crp,1e-3);tg<-pmax(cp$tg,1e-6);glu<-pmax(cp$glu,1e-6)
  hdl<-pmax(cp$hdl,1e-6);bmi<-cp$bmi;w<-cp$wc;age<-cp$age
  hcm<-cp$ht;hm<-hcm/100;male<-cp$sex==1
  z<-base
  z$CTI<-0.412*log(crp)+log(tg*glu)/2
  z$CTI_BMI<-z$CTI*bmi; z$CTI_WC<-z$CTI*w; z$CTI_WHtR<-z$CTI*(w/hcm)
  wwi<-w/sqrt(bmi);z$CTI_WWI<-z$CTI*wwi
  absi<-(w/100)/(bmi^(2/3)*sqrt(hm));z$CTI_ABSI<-z$CTI*absi
  rfm<-ifelse(male,64-20*(hcm/w),76-20*(hcm/w));z$CTI_RFM<-z$CTI*rfm
  bri<-364.2-365.5*sqrt((w/100)^2/hm+1);z$CTI_BRI<-z$CTI*bri
  lap<-ifelse(male,(w-102)*(tg/2.28),(w-65)*(tg/2.28));z$CTI_LAP<-z$CTI*lap
  vai<-if(!is.null(cp$vai))cp$vai else
    ifelse(male,(w/(39.68+1.88*bmi))*(tg/1.03)*(1.31/hdl),
           (w/(36.58+1.89*bmi))*(tg/0.81)*(1.52/hdl))
  z$CTI_VAI<-z$CTI*vai
  bfp<-ifelse(male,1.20*bmi+0.23*age-16.2,1.20*bmi+0.23*age-5.4)
  z$CTI_BFP<-z$CTI*bfp
  cvai<-ifelse(male,-267.93+4.46*w+4.63*bmi+0.78*age,
               -187.32+1.67*w+2.42*bmi+1.12*age)
  z$CTI_CVAI<-z$CTI*cvai
  for (e in EXP12) {
    x  <- num(z[[e]])
    mu <- mean(x, na.rm=TRUE); s <- sd(x, na.rm=TRUE)
    z[[paste0(e,"_sd")]] <- if (is.finite(s) && s > 0) (x - mu)/s else NA_real_
    
    q <- quantile(x, c(.25,.5,.75), na.rm=TRUE, names=FALSE)
    br <- if (any(!is.finite(q))) NULL else unique(c(-Inf, q, Inf))
    k  <- if (is.null(br)) 0L else length(br) - 1L
    
    if (k < 4L) {
      ## 分位重复 / 非有限：_Q 置 NA，不产出误导性分组；_sd 不受影响
      z[[paste0(e,"_Q")]] <- NA
      warning(sprintf("%s: 四分位断点 %s，仅 %d 组 -> _Q 置 NA（_sd 正常）",
                      e,
                      if (is.null(br)) "含 NA/Inf" else paste(round(q,4),collapse="/"),
                      k))
    } else {
      z[[paste0(e,"_Q")]] <- cut(x, br, labels=c("Q1","Q2","Q3","Q4"),
                                 include.lowest=TRUE)
    }
  }
  return(z)   # build12 必须返回补齐 12 指标/_sd/_Q 的数据框
}
d_full<-build12(d,FULL,"FULL")
d_wins<-build12(d,WINS,"WINS(primary)")
cat(sprintf("[CTI 复现核对] WINS vs cohort$CTI max|diff| = %.3g\n",
            if("CTI"%in%names(MAIN))max(abs(d_wins$CTI-num(MAIN$CTI)),na.rm=TRUE) else NA_real_))

## ===== 6. 建模域（两版共用 keep → N/Deaths/PY 必须一致）==================
cov_terms<-trimws(unlist(strsplit(gsub("factor\\(([^)]*)\\)","\\1",COV3),"\\+")))
stopifnot(all(cov_terms%in%names(d_full)))
t<-num(d_full[[TIME]]);e<-num(d_full[[EVENT]]);wv<-num(d_full[[WCOL]])
mc<-unique(c(cov_terms,WCOL,PSU,STRA,paste0(EXP12,"_sd")))
keep<-complete.cases(d_full[,intersect(mc,names(d_full)),drop=FALSE])&
  complete.cases(d_wins[,intersect(mc,names(d_wins)),drop=FALSE])&
  is.finite(t)&t>0&e%in%c(0,1)&is.finite(wv)&wv>0&
  !is.na(d[[PSU]])&!is.na(d[[STRA]])
d_full<-d_full[keep,,drop=FALSE];d_wins<-d_wins[keep,,drop=FALSE]
d_full$.t<-t[keep];d_full$.e<-e[keep];d_wins$.t<-t[keep];d_wins$.e<-e[keep]
audit<-rbind(
  data.frame(Cohort="NHANES",Analysis="primary (full-table 1%/99% winsorisation)",
             N=nrow(d_wins),Deaths=sum(d_wins$.e==1),PersonYears=round(sum(d_wins$.t),1)),
  data.frame(Cohort="NHANES",Analysis="full distribution (unwinsorised subtables)",
             N=nrow(d_full),Deaths=sum(d_full$.e==1),PersonYears=round(sum(d_full$.t),1)))
cat("\n[审计] 缩尾是值替换、不删人 → 两行应逐位一致：\n");print(audit,row.names=FALSE)
stopifnot(audit$N[1]==audit$N[2], audit$Deaths[1]==audit$Deaths[2],
          abs(audit$PersonYears[1]-audit$PersonYears[2])<1)
cat(sprintf("[建模域] %d / %d / %.1f（相对 cohort 全对象减少 %d 行；两版共用 keep）\n",
            audit$N[1], audit$Deaths[1], audit$PersonYears[1], 11774-audit$N[1]))
## 全对象锚点单独校验
stopifnot(nrow(MAIN)==11774, sum(num(MAIN[[EVENT]])==1,na.rm=TRUE)==2056)
## ===== 7. svycoxph + design-based SE ======================================
extract<-function(m){bad<-c(HR=NA_real_,lo=NA_real_,hi=NA_real_,P=NA_real_)
if(is.null(m))return(bad);cf<-tryCatch(summary(m)$coefficients,error=function(z)NULL)
if(is.null(cf)||!nrow(cf))return(bad)
sc<-grep("robust|^se$|se\\(coef\\)|std",colnames(cf),ignore.case=TRUE,value=TRUE)[1]
bc<-intersect(c("coef","Estimate"),colnames(cf))[1]
if(is.na(sc)||is.na(bc))return(bad)
b<-as.numeric(cf[1,bc]);se<-as.numeric(cf[1,sc])
if(!is.finite(b)||!is.finite(se)||se<=0)return(bad)
c(HR=exp(b),lo=exp(b-1.96*se),hi=exp(b+1.96*se),P=2*pnorm(-abs(b/se)))}
fit_set<-function(z,term){
  des<-svydesign(id=as.formula(paste0("~",PSU)),strata=as.formula(paste0("~",STRA)),
                 weights=as.formula(paste0("~",WCOL)),data=z,nest=TRUE)
  f<-as.formula(paste0("Surv(.t,.e) ~ ",term," + ",COV3))
  extract(tryCatch(suppressWarnings(svycoxph(f,design=des)),error=function(e)NULL))}
res<-do.call(rbind,lapply(EXP12,function(ex){
  a<-fit_set(d_full,paste0(ex,"_sd"));b<-fit_set(d_wins,paste0(ex,"_sd"))
  hp<-if(!is.null(PRIMARY_HR)&&ex%in%names(PRIMARY_HR))PRIMARY_HR[[ex]] else b["HR"]
  data.frame(Cohort="NHANES",Exposure=ex,N=audit$N[2],Deaths=audit$Deaths[2],
             HR_full=round(a["HR"],3),CI_low=round(a["lo"],3),CI_high=round(a["hi"],3),P=signif(a["P"],3),
             HR_winsorised=round(b["HR"],3),HR_primary_input=round(hp,3),

             stringsAsFactors=FALSE)}))
write.csv(res, file.path(OUT,"full_distribution_NHANES.csv"),row.names=FALSE)
write.csv(audit,file.path(OUT,"full_distribution_NHANES_audit.csv"),row.names=FALSE)

## ★ COV3 复现校验：WINS 版应逐位复现已发表 HR
if(!is.null(PRIMARY_HR)){
  chk<-res[res$Exposure%in%names(PRIMARY_HR)&is.finite(res$HR_winsorised),]
  chk$dev<-100*(chk$HR_winsorised-unname(PRIMARY_HR[chk$Exposure]))/unname(PRIMARY_HR[chk$Exposure])
  cat("\n[COV3 复现校验] WINS 版 vs 已发表 HR 的偏差(%)：\n")
  print(chk[,c("Exposure","HR_winsorised","HR_primary_input","dev")],row.names=FALSE)
  if(any(abs(chk$dev)>2))warning("★ 偏差>2%：COV3 / w_adj / time 口径与final Model 3 不一致，先别交")
}
cat("\n[完成]\n")
