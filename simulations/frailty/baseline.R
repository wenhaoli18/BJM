source("count_eval.R")
args <- commandArgs(TRUE); sd <- as.numeric(args[1]); reps <- as.integer(args[2])
out <- list()
for (r in seq_len(reps)) {
  tr <- make_training(500, sd, seed = 2000 + r)
  fits <- list(current = fit_models(tr), gap_history = fit_models(tr, gap_history = TRUE))
  for (k in 2:3) {
    te <- make_test(1000, sd, seed = 3000 + 10 * r + k, k = k)
    for (m in names(fits)) {
      fm <- fits[[m]]
      pr <- suppressWarnings(predictRecurrentCount(te$open, fm$long_fit, fm$surv_fit, prediction_time = 0,
              horizon = 6, time_variable = "time_in_episode", stay_lengths = fm$stay_lengths,
              n_sim = 200, max_stages = 30, seed = r))
      out[[length(out) + 1]] <- cbind(rep = r, discharge = k, method = m, score(pr$summary, te$truth))
    }
  }
  cat("rep", r, "done\n")
}
res <- do.call(rbind, out)
saveRDS(res, sprintf("baseline_sd%g.rds", sd))
print(aggregate(cbind(n, mean_obs, mean_pred, slope, auc_ge2, auc_death) ~ method + discharge, res, mean), digits = 3)
