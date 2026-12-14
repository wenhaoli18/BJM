# Tables from eval3.R (the history also in the longitudinal sub-model),
# paired with eval2.R's results for the same seeds (frailty SD 1).
args <- commandArgs(TRUE)
dir <- if (length(args)) args[1] else "."
read_all <- function(pattern, what) {
  files <- list.files(dir, pattern, full.names = TRUE)
  do.call(rbind, lapply(files, function(f) readRDS(f)[[what]]))
}
count <- rbind(read_all("^eval2_sd1_.*\\.rds$", "count"), read_all("^eval3_sd1_.*\\.rds$", "count"))
risk <- rbind(read_all("^eval2_sd1_.*\\.rds$", "risk"), read_all("^eval3_sd1_.*\\.rds$", "risk"))
reps <- sort(unique(count$rep[grepl("longhist", count$method)]))
count <- count[count$rep %in% reps, ]
risk <- risk[risk$rep %in% reps, ]
methods <- c("current", "current_longhist", "gap_history", "gap_history_longhist",
             "frailty_history", "frailty_history_longhist")
mean_se <- function(x) sprintf("%.3f (%.3f)", mean(x), sd(x) / sqrt(length(x)))
cat(sprintf("frailty SD 1, %d paired replicates\n", length(reps)))
for (k in 2:3) {
  cat(sprintf("\n-- discharge %d --\n", k))
  tab <- do.call(rbind, lapply(methods, function(m) {
    x <- count[count$discharge == k & count$method == m, ]
    y <- risk[risk$discharge == k & risk$method == m, ]
    data.frame(method = m, count_pred = sprintf("%.2f/%.2f", mean(x$mean_pred), mean(x$mean_obs)),
               count_slope_mc = mean_se(x$slope_mc), auc_ge2 = mean_se(x$auc_ge2), auc_death6 = mean_se(x$auc_death),
               readm_slope = mean_se(y$slope_readm), readm_auc = mean_se(y$auc_readm),
               death_slope = mean_se(y$slope_death), death_auc = mean_se(y$auc_death))
  }))
  print(tab, row.names = FALSE)
  w <- reshape(risk[risk$discharge == k, c("rep", "method", "slope_readm")], idvar = "rep",
               timevar = "method", direction = "wide")
  cat(sprintf("paired readmission slope, frailty with - without the history in the longitudinal model: %s\n",
              mean_se(w$slope_readm.frailty_history_longhist - w$slope_readm.frailty_history)))
  wc <- reshape(count[count$discharge == k, c("rep", "method", "slope_mc")], idvar = "rep",
                timevar = "method", direction = "wide")
  cat(sprintf("paired count slope_mc, frailty_longhist - current: %s; frailty_longhist - frailty: %s\n",
              mean_se(wc$slope_mc.frailty_history_longhist - wc$slope_mc.current),
              mean_se(wc$slope_mc.frailty_history_longhist - wc$slope_mc.frailty_history)))
}
