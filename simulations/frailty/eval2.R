# Larger evaluation: count prediction (with Monte Carlo-noise-corrected slope)
# and next-event prediction, for current / gap history / frailty + history.
source("count_eval.R")
args <- commandArgs(TRUE)
sd <- as.numeric(args[1]); n_train <- as.integer(args[2]); reps <- eval(parse(text = args[3]))
n_test <- as.integer(args[4]); tag <- args[5]
cal_slope <- function(p, y) { p <- pmin(pmax(p, 1e-6), 1 - 1e-6); unname(coef(glm(y ~ qlogis(p), family = binomial))[2]) }
out <- list(); risk_out <- list(); coefs <- list()
for (r in reps) {
  tr <- make_training(n_train, sd, seed = 7000 + r)
  fits <- list(current = fit_models(tr), gap_history = fit_models(tr, gap_history = TRUE),
               frailty_history = suppressWarnings(fit_models(tr, frailty = TRUE)))
  for (m in names(fits)) {
    b <- coef(fits[[m]]$surv_fit$coxph_fit)
    coefs[[length(coefs) + 1]] <- data.frame(rep = r, method = m, age = b[["age"]], sex = b[["sex"]], episode = b[["episode"]])
  }
  for (k in 2:3) {
    te <- make_test(n_test, sd, seed = 8000 + 10 * r + k, k = k)
    for (m in names(fits)) {
      fm <- fits[[m]]
      sf <- if (m == "frailty_history") updateFrailty(fm$surv_fit, te$history) else fm$surv_fit
      pr <- suppressWarnings(predictRecurrentCount(te$open, fm$long_fit, sf, prediction_time = 0,
              horizon = 6, time_variable = "time_in_episode", stay_lengths = fm$stay_lengths,
              n_sim = 200, max_stages = 30, seed = r))
      s <- pr$summary
      s$id <- as.numeric(sub(":.*", "", s[[1]]))
      s$mc_var <- apply(pr$counts, 1, var) / ncol(pr$counts)
      d <- merge(te$truth, s[, c("id", "mean_count", "p_ge2", "p_death", "mc_var")], by = "id")
      raw <- cov(d$obs_count, d$mean_count) / var(d$mean_count)
      corrected <- cov(d$obs_count, d$mean_count) / (var(d$mean_count) - mean(d$mc_var))
      out[[length(out) + 1]] <- data.frame(rep = r, discharge = k, method = m, n = nrow(d),
        mean_obs = mean(d$obs_count), mean_pred = mean(d$mean_count), slope = raw, slope_mc = corrected,
        auc_ge2 = auc(d$p_ge2, d$obs_count >= 2), auc_death = auc(d$p_death, d$obs_death))
      rk <- suppressWarnings(predictRisk(te$open, fm$long_fit, sf, prediction_time = 0, horizon = 1,
              time_variable = "time_in_episode", survival_variable_all = list(), survival_trans_function = list(),
              bandcount1 = 20, bandcount2 = 80))
      q <- data.frame(id = as.numeric(sub(":.*", "", names(rk$risk_prob_1))), p_readm = rk$risk_prob_1, p_death = rk$risk_prob_2)
      q <- merge(te$truth, q, by = "id")
      y1 <- q$next_gap <= 1 & q$next_status == 1; y2 <- q$next_gap <= 1 & q$next_status == 2
      risk_out[[length(risk_out) + 1]] <- data.frame(rep = r, discharge = k, method = m, n = nrow(q),
        obs_readm = mean(y1), pred_readm = mean(q$p_readm), slope_readm = cal_slope(q$p_readm, y1), auc_readm = auc(q$p_readm, y1),
        obs_death = mean(y2), pred_death = mean(q$p_death), slope_death = cal_slope(q$p_death, y2), auc_death = auc(q$p_death, y2))
    }
  }
  cat("rep", r, "done\n")
}
saveRDS(list(count = do.call(rbind, out), risk = do.call(rbind, risk_out), coefs = do.call(rbind, coefs)),
        sprintf("eval2_%s.rds", tag))
cat("finished\n")
