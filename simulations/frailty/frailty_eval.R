source("count_eval.R")
args <- commandArgs(TRUE); sd <- as.numeric(args[1]); reps <- as.integer(args[2])
with_baseline <- length(args) >= 3 && args[3] == "all"
out <- list(); coefs <- list()
for (r in seq_len(reps)) {
  tr <- make_training(500, sd, seed = 2000 + r)
  ff <- suppressWarnings(fit_models(tr, frailty = TRUE))
  fits <- list(frailty_history = ff)
  if (with_baseline) { fits$current <- fit_models(tr); fits$gap_history <- fit_models(tr, gap_history = TRUE) }
  b <- coef(ff$surv_fit$coxph_fit)
  coefs[[r]] <- data.frame(rep = r, age = b["age"], sex = b["sex"], episode = b["episode"], theta = ff$surv_fit$frailty$theta)
  for (k in 2:3) {
    te <- make_test(1000, sd, seed = 3000 + 10 * r + k, k = k)
    run <- function(fm, sfit) suppressWarnings(predictRecurrentCount(te$open, fm$long_fit, sfit, prediction_time = 0,
              horizon = 6, time_variable = "time_in_episode", stay_lengths = fm$stay_lengths,
              n_sim = 200, max_stages = 30, seed = r))
    arms <- list(frailty_history = run(ff, updateFrailty(ff$surv_fit, te$history)),
                 frailty_no_history = run(ff, ff$surv_fit),
                 naive_frailty_v032 = { s <- ff$surv_fit; s$frailty <- NULL; run(ff, s) })
    if (with_baseline) { arms$current <- run(fits$current, fits$current$surv_fit)
                         arms$gap_history <- run(fits$gap_history, fits$gap_history$surv_fit) }
    for (m in names(arms)) out[[length(out) + 1]] <- cbind(rep = r, discharge = k, method = m, score(arms[[m]]$summary, te$truth))
  }
  cat("rep", r, "done\n")
}
res <- do.call(rbind, out)
saveRDS(list(res = res, coefs = do.call(rbind, coefs)), sprintf("frailty_sd%g.rds", sd))
print(aggregate(cbind(n, mean_obs, mean_pred, slope, auc_ge2, auc_death) ~ method + discharge, res, mean), digits = 3)
print(colMeans(do.call(rbind, coefs)[, -1]))
