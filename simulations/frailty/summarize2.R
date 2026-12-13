# Tables from eval2.R: count calibration (raw and Monte Carlo-corrected slope),
# discrimination, next-event calibration, and Cox coefficients, by setting.
args <- commandArgs(TRUE)
files <- if (length(args)) args else list.files(".", "^eval2_.*\\.rds$")
read_setting <- function(pattern) {
  parts <- lapply(files[grepl(pattern, files)], readRDS)
  list(count = do.call(rbind, lapply(parts, `[[`, "count")),
       risk = do.call(rbind, lapply(parts, `[[`, "risk")),
       coefs = do.call(rbind, lapply(parts, `[[`, "coefs")))
}
mean_se <- function(x) sprintf("%.3f (%.3f)", mean(x), sd(x) / sqrt(length(x)))
order_methods <- c("current", "gap_history", "frailty_history")

for (setting in c("sd1", "sd0")) {
  s <- read_setting(paste0("^eval2_", setting))
  if (is.null(s$count)) next
  cat(sprintf("\n================ %s: %d reps ================\n", setting, length(unique(s$count$rep))))
  for (k in 2:3) {
    cat(sprintf("\n-- count in 6 months, at discharge %d (mean over reps, SE) --\n", k))
    d <- s$count[s$count$discharge == k, ]
    tab <- do.call(rbind, lapply(order_methods, function(m) {
      x <- d[d$method == m, ]
      data.frame(method = m, n = round(mean(x$n)), obs = sprintf("%.2f", mean(x$mean_obs)),
                 pred = sprintf("%.2f", mean(x$mean_pred)), slope = mean_se(x$slope),
                 slope_mc = mean_se(x$slope_mc), auc_ge2 = mean_se(x$auc_ge2), auc_death = mean_se(x$auc_death))
    }))
    print(tab, row.names = FALSE)
    w <- reshape(d[, c("rep", "method", "slope_mc")], idvar = "rep", timevar = "method", direction = "wide")
    cat(sprintf("paired slope_mc difference, frailty - current: %s; frailty - gap history: %s\n",
                mean_se(w$slope_mc.frailty_history - w$slope_mc.current),
                mean_se(w$slope_mc.frailty_history - w$slope_mc.gap_history)))
    cat(sprintf("\n-- next event within 1 month, at discharge %d --\n", k))
    r <- s$risk[s$risk$discharge == k, ]
    tab <- do.call(rbind, lapply(order_methods, function(m) {
      x <- r[r$method == m, ]
      data.frame(method = m, readm_obs = sprintf("%.3f", mean(x$obs_readm)), readm_pred = sprintf("%.3f", mean(x$pred_readm)),
                 readm_slope = mean_se(x$slope_readm), readm_auc = mean_se(x$auc_readm),
                 death_obs = sprintf("%.3f", mean(x$obs_death)), death_pred = sprintf("%.3f", mean(x$pred_death)),
                 death_slope = mean_se(x$slope_death), death_auc = mean_se(x$auc_death))
    }))
    print(tab, row.names = FALSE)
  }
  cat("\n-- Cox coefficients (truth: age 0.03 per year, sex 0.3, episode 0.25) --\n")
  print(aggregate(cbind(age, sex, episode) ~ method, s$coefs, mean), digits = 3, row.names = FALSE)
}
