# Is the shared frailty's next-event calibration in S3 (gamma frailty: the
# model is right) what the true model itself gives? Predicts the same test
# patients as eval4.R with the fitted model (`fitted`), with every parameter
# at its true value (`all_true`), and with only the survival or only the
# longitudinal sub-model's parameters true.
# Usage: Rscript true_check.R S3 <replicate>; writes results/true_S3_r<replicate>.rds.
source("count_eval.R")
args <- commandArgs(TRUE)
setting <- args[1]; r <- as.integer(args[2])
settings <- list(S3 = list(frailty_sd = 0.7, frailty_dist = "gamma", link = 0.8),
                 S4 = list(frailty_sd = 0.7, frailty_dist = "gamma", link = 0))
st <- settings[[setting]]
cal_slope <- function(p, y) { p <- pmin(pmax(p, 1e-6), 1 - 1e-6); unname(coef(glm(y ~ qlogis(p), family = binomial))[2]) }
tr <- do.call(make_training, c(list(n = 2000, seed = 7000 + r), st))
built <- suppressMessages(buildRecurrentEpisodes(tr$events, tr$labs, time_variable_long = "t",
                                                 restart_variable = "discharge", lookback = Inf))
ep <- built$episode_data
ld <- built$long_data[built$long_data$event_any == 1, ]
sf <- suppressWarnings(survivalSub(ep, Surv(gap, event_any) ~ age + sex + episode + frailty(id),
                                   event_type ~ gap + age + sex + episode))
lf <- longitudinalSub(ld, biomarker ~ time_in_episode + age + sex + gap + gap:time_in_episode + frailty_score,
                      ~ time_in_episode | episode_id, frailty = sf)
### the true model: hazard 0.25 t^1.2 exp(0.03 (age - 70) + 0.3 sex + 0.25 (episode - 1)) Z,
### Z ~ gamma(1/0.7, 1/0.7); death given the gap: logit -2 + 0.5 gap + 0.03 (age - 70) + 0.3 (episode - 1);
### biomarker 5 + 0.8 log Z + (-0.3) t + 0.4 gap - 0.5 gap t + 0.005 (age - 70) + 0.2 sex, G = diag(0.25, 0.09), sigma 0.4
sf_true <- sf
sf_true$coxph_fit$coefficients[c("age", "sex", "episode")] <- c(0.03, 0.3, 0.25)
grid <- seq(0, 200, by = 0.002)
sf_true$frailty$cum_basehaz <- data.frame(hazard = 0.25 * exp(-2.1 - 0.25) * grid^1.2, time = grid)
sf_true$frailty$theta <- 0.7
sf_true$glm_fit$coefficients[] <- 0
sf_true$glm_fit$coefficients[c("(Intercept)", "gap", "age", "sex", "episode")] <- c(-2 - 2.1 - 0.3, 0.5, 0.03, 0, 0.3)
lf_true <- lf
fx <- lf_true$lfit[[1]]$coefficients$fixed
fx[] <- 0
truth <- c("(Intercept)" = 5 - 0.35, time_in_episode = -0.3, age = 0.005, sex = 0.2, gap = 0.4,
           "time_in_episode:gap" = -0.5, "gap:time_in_episode" = -0.5, frailty_score = 0)
fx[intersect(names(fx), names(truth))] <- truth[intersect(names(fx), names(truth))]
lf_true$lfit[[1]]$coefficients$fixed <- fx
lf_true$lfit[[1]]$sigma <- 0.4
lf_true$Sigma_fit[] <- c(0.25, 0, 0, 0.09)
lf_true$frailty_link$coefficients[] <- st$link
lf_true$frailty_link$theta <- 0.7
variants <- list(fitted = list(sf = sf, lf = lf), all_true = list(sf = sf_true, lf = lf_true),
                 surv_true = list(sf = sf_true, lf = {x <- lf; x$frailty_link$theta <- 0.7; x}),
                 long_true = list(sf = sf, lf = {x <- lf_true; x$frailty_link$theta <- sf$frailty$theta; x}))
out <- list()
for (k in 2:3) {
  te <- do.call(make_test, c(list(n = 2000, seed = 8000 + 10 * r + k, k = k), st))
  for (v in names(variants)) {
    sfk <- updateFrailty(variants[[v]]$sf, te$history)
    rk <- suppressWarnings(predictRisk(te$open, variants[[v]]$lf, sfk, prediction_time = 0, horizon = 1,
            time_variable = "time_in_episode", survival_variable_all = list(), survival_trans_function = list(),
            bandcount1 = 20, bandcount2 = 80))
    q <- data.frame(id = as.numeric(sub(":.*", "", names(rk$risk_prob_1))), p = rk$risk_prob_1, pd = rk$risk_prob_2)
    q <- merge(te$truth, q, by = "id")
    y1 <- q$next_gap <= 1 & q$next_status == 1; y2 <- q$next_gap <= 1 & q$next_status == 2
    out[[length(out) + 1]] <- data.frame(setting = setting, rep = r, discharge = k, variant = v,
      slope = cal_slope(q$p, y1), auc = auc(q$p, y1), obs = mean(y1), pred = mean(q$p),
      slope_death = cal_slope(q$pd, y2), obs_death = mean(y2), pred_death = mean(q$pd))
  }
}
res <- do.call(rbind, out); saveRDS(res, sprintf("results/true_%s_r%d.rds", setting, r)); print(res, digits = 3)
