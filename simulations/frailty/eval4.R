# The frailty in both sub-models (longitudinalSub(frailty = )), against no
# frailty, the frailty in the survival sub-model only, and the true frailty
# known (an oracle with the true log frailty `b` among both sub-models'
# covariates). Settings: S1 log-normal frailty, SD 1, biomarker shifted by
# 0.8 per unit of log frailty; S2 the same without the shift; S3 gamma
# frailty with variance 0.7 and the shift; S4 without it; S5 the article's
# example data (log-normal, SD 0.5, with the shift); S0 no frailty.
# Two more arms put the patient's gap history (first, mean_log_gap) among
# the survival sub-model's covariates instead of a frailty (gaphist), and
# also among the longitudinal sub-model's (gaphist_both).
# These fit the biomarker model by longitudinalSub() on the episodes that
# ended in an event; the arms ending in `_em` (current_em, frailty_em,
# shared_em, oracle_em, gaphist_em, gaphist_both_em) fit the same models with
# fitBJM() on every episode, the open ones averaged over their unknown gap
# (and, with frailty(id), over the patient's frailty).
# Usage: Rscript eval4.R <setting> <rep> <arms, comma-separated> [tag [n_train]]
# e.g. Rscript eval4.R S1 1 current,frailty,shared,oracle, or with 300
# training patients instead of 2000: Rscript eval4.R S5 1 current,frailty,shared n300 300;
# the fitBJM() arms: Rscript eval4.R S1 1 current_em,frailty_em,shared_em,oracle_em,gaphist_em,gaphist_both_em em
# Writes results/eval4_<setting>_r<rep>[_<tag>].rds.
source("count_eval.R")
args <- commandArgs(TRUE)
setting <- args[1]; r <- as.integer(args[2]); arms <- strsplit(args[3], ",")[[1]]
tag <- if (length(args) >= 4) paste0("_", args[4]) else ""
n_train <- if (length(args) >= 5) as.integer(args[5]) else 2000
n_test <- 2000
settings <- list(
  S1 = list(frailty_sd = 1, frailty_dist = "lognormal", link = 0.8),
  S2 = list(frailty_sd = 1, frailty_dist = "lognormal", link = 0),
  S3 = list(frailty_sd = 0.7, frailty_dist = "gamma", link = 0.8),
  S4 = list(frailty_sd = 0.7, frailty_dist = "gamma", link = 0),
  S5 = list(frailty_sd = 0.5, frailty_dist = "lognormal", link = 0.8),
  S0 = list(frailty_sd = 0, frailty_dist = "lognormal", link = 0.8))
st <- settings[[setting]]
cal_slope <- function(p, y) { p <- pmin(pmax(p, 1e-6), 1 - 1e-6); unname(coef(glm(y ~ qlogis(p), family = binomial))[2]) }
LONG_FORM <- biomarker ~ time_in_episode + age + sex + gap + gap:time_in_episode

fit_arm <- function(tr, arm) {
  built <- suppressMessages(buildRecurrentEpisodes(tr$events, tr$labs, time_variable_long = "t",
                                                   restart_variable = "discharge", lookback = Inf))
  ep <- built$episode_data
  ld <- built$long_data[built$long_data$event_any == 1, ]
  stay_lengths <- with(tr$events, discharge[status == 1] - time[status == 1])
  em <- grepl("_em$", arm)
  arm <- sub("_em$", "", arm)
  history <- startsWith(arm, "gaphist")
  surv_form <- switch(arm,
    current = Surv(gap, event_any) ~ age + sex + episode,
    oracle = Surv(gap, event_any) ~ age + sex + episode + b,
    gaphist = , gaphist_both = Surv(gap, event_any) ~ age + sex + episode + first + mean_log_gap,
    Surv(gap, event_any) ~ age + sex + episode + frailty(id))
  cr_form <- if (history) event_type ~ gap + age + sex + episode + first + mean_log_gap else
    event_type ~ gap + age + sex + episode
  long_form <- switch(arm, shared = update(LONG_FORM, . ~ . + frailty_score), oracle = update(LONG_FORM, . ~ . + b),
                      gaphist_both = update(LONG_FORM, . ~ . + first + mean_log_gap), LONG_FORM)
  if (em) {
    t0 <- Sys.time()
    warned <- character(0)
    fit <- withCallingHandlers(
      fitBJM(ep, built$long_data, surv_form, long_form, ~ time_in_episode | episode_id, "time_in_episode",
             form_conditional_cr = cr_form),
      warning = function(w) { warned <<- c(warned, conditionMessage(w)); invokeRestart("muffleWarning") })
    return(list(surv_fit = fit$survival_fit_all, long_fit = fit$long_fit_all, stay_lengths = stay_lengths,
                em = list(iterations = fit$settings$iterations, converged = fit$settings$converged,
                          n_censored = fit$settings$n_censored, secs = as.numeric(Sys.time() - t0, units = "secs"),
                          warnings = paste(unique(warned), collapse = " | "))))
  }
  sf <- suppressWarnings(survivalSub(ep, surv_form, cr_form))
  lf <- if (arm == "shared") longitudinalSub(ld, long_form, ~ time_in_episode | episode_id, frailty = sf) else
    longitudinalSub(ld, long_form, ~ time_in_episode | episode_id)
  list(surv_fit = sf, long_fit = lf, stay_lengths = stay_lengths)
}

tr <- do.call(make_training, c(list(n = n_train, seed = 7000 + r), st))
fits <- lapply(setNames(arms, arms), function(a) fit_arm(tr, a))
info <- do.call(rbind, lapply(arms, function(a) {
  sf <- fits[[a]]$surv_fit; lf <- fits[[a]]$long_fit
  b <- coef(sf$coxph_fit); lfx <- nlme::fixef(lf$lfit[[1]])
  score <- intersect(c("frailty_score", "b"), names(lfx))
  data.frame(rep = r, method = a, age = b[["age"]], sex = b[["sex"]], episode = b[["episode"]],
             theta = if (is.null(sf$frailty)) NA else sf$frailty$theta, long_gap = lfx[["gap"]],
             long_score = if (length(score)) lfx[[score]] else NA,
             G11 = lf$Sigma_fit[1, 1],
             G11_unc = if (is.null(lf$frailty_link)) NA else lf$frailty_link$Sigma_uncorrected[1, 1],
             correction = if (is.null(lf$frailty_link)) NA else lf$frailty_link$correction,
             em_iterations = if (is.null(fits[[a]]$em)) NA else fits[[a]]$em$iterations,
             em_converged = if (is.null(fits[[a]]$em)) NA else fits[[a]]$em$converged,
             n_censored = if (is.null(fits[[a]]$em)) NA else fits[[a]]$em$n_censored,
             fit_secs = if (is.null(fits[[a]]$em)) NA else fits[[a]]$em$secs,
             fit_warnings = if (is.null(fits[[a]]$em)) NA else fits[[a]]$em$warnings)
}))
out <- list(); risk_out <- list()
for (k in 2:3) {
  te <- do.call(make_test, c(list(n = n_test, seed = 8000 + 10 * r + k, k = k), st))
  for (m in arms) {
    fm <- fits[[m]]
    sf <- fm$surv_fit
    if (!is.null(sf$frailty)) sf <- updateFrailty(sf, te$history)
    t0 <- Sys.time()
    pr <- suppressWarnings(predictRecurrentCount(te$open, fm$long_fit, sf, prediction_time = 0,
            horizon = 6, time_variable = "time_in_episode", stay_lengths = fm$stay_lengths,
            n_sim = 200, max_stages = 30, seed = r))
    t_count <- as.numeric(Sys.time() - t0, units = "secs")
    s <- pr$summary
    s$id <- as.numeric(sub(":.*", "", s[[1]]))
    s$mc_var <- apply(pr$counts, 1, var) / ncol(pr$counts)
    d <- merge(te$truth, s[, c("id", "mean_count", "p_ge2", "p_death", "mc_var")], by = "id")
    raw <- cov(d$obs_count, d$mean_count) / var(d$mean_count)
    corrected <- cov(d$obs_count, d$mean_count) / (var(d$mean_count) - mean(d$mc_var))
    out[[length(out) + 1]] <- data.frame(rep = r, discharge = k, method = m, n = nrow(d),
      mean_obs = mean(d$obs_count), mean_pred = mean(d$mean_count), slope = raw, slope_mc = corrected,
      auc_ge2 = auc(d$p_ge2, d$obs_count >= 2), auc_death = auc(d$p_death, d$obs_death), secs = t_count)
    t0 <- Sys.time()
    rk <- suppressWarnings(predictRisk(te$open, fm$long_fit, sf, prediction_time = 0, horizon = 1,
            time_variable = "time_in_episode", survival_variable_all = list(), survival_trans_function = list(),
            bandcount1 = 20, bandcount2 = 80))
    t_risk <- as.numeric(Sys.time() - t0, units = "secs")
    q <- data.frame(id = as.numeric(sub(":.*", "", names(rk$risk_prob_1))), p_readm = rk$risk_prob_1, p_death = rk$risk_prob_2)
    q <- merge(te$truth, q, by = "id")
    y1 <- q$next_gap <= 1 & q$next_status == 1; y2 <- q$next_gap <= 1 & q$next_status == 2
    risk_out[[length(risk_out) + 1]] <- data.frame(rep = r, discharge = k, method = m, n = nrow(q),
      obs_readm = mean(y1), pred_readm = mean(q$p_readm), slope_readm = cal_slope(q$p_readm, y1), auc_readm = auc(q$p_readm, y1),
      obs_death = mean(y2), pred_death = mean(q$p_death), slope_death = cal_slope(q$p_death, y2), auc_death = auc(q$p_death, y2),
      secs = t_risk)
  }
}
dir.create("results", showWarnings = FALSE)
saveRDS(list(setting = setting, tag = sub("^_", "", tag), n_train = n_train, count = do.call(rbind, out),
             risk = do.call(rbind, risk_out), info = info),
        sprintf("results/eval4_%s_r%d%s.rds", setting, r, tag))
cat("done", setting, r, "\n")
