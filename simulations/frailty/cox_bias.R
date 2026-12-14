suppressPackageStartupMessages(library(BJM))
source("dgp.R")

one_rep <- function(rep, frailty_sd, n = 500) {
  tr <- make_training(n, frailty_sd, seed = 1000 + rep)
  built <- suppressMessages(buildRecurrentEpisodes(tr$events, tr$labs, time_variable_long = "t",
                                                   restart_variable = "discharge", lookback = Inf))
  ed <- built$episode_data
  ed$age_c <- (ed$age - 70) / 10
  ed$k1 <- ed$episode - 1
  f0 <- coxph(Surv(gap, event_any) ~ age_c + sex + k1, data = ed, ties = "breslow")
  fg <- coxph(Surv(gap, event_any) ~ age_c + sex + k1 + frailty(id), data = ed, ties = "breslow")
  fn <- coxph(Surv(gap, event_any) ~ age_c + sex + k1 + frailty(id, distribution = "gaussian"),
              data = ed, ties = "breslow")
  fh <- coxph(Surv(gap, event_any) ~ age_c + sex + k1 + first + mean_log_gap, data = ed, ties = "breslow")
  rbind(
    data.frame(rep = rep, model = "no frailty (current)", t(coef(f0)[c("age_c", "sex", "k1")])),
    data.frame(rep = rep, model = "gap history (article)", t(coef(fh)[c("age_c", "sex", "k1")])),
    data.frame(rep = rep, model = "gamma frailty", t(coef(fg)[c("age_c", "sex", "k1")])),
    data.frame(rep = rep, model = "gaussian frailty", t(coef(fn)[c("age_c", "sex", "k1")])))
}

for (sd in c(1, 0.5)) {
  res <- do.call(rbind, lapply(1:20, one_rep, frailty_sd = sd))
  agg <- aggregate(cbind(age_c, sex, k1) ~ model, res, mean)
  agg$age_rel <- agg$age_c / 0.3 - 1
  agg$sex_rel <- agg$sex / 0.3 - 1
  agg$k1_rel <- agg$k1 / 0.25 - 1
  cat(sprintf("\n== frailty SD %g, n = 500 patients, 20 reps (truth: age_c 0.3, sex 0.3, episode 0.25) ==\n", sd))
  print(agg[order(match(agg$model, unique(res$model))), ], digits = 3, row.names = FALSE)
}
