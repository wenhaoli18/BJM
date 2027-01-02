# Right-censored study where the biomarker depends on the event time; follow-up
# ends at 6, so about half the subjects are censored.
sim_right_censored <- function(n = 80, seed = 5) {
  set.seed(seed)
  x <- stats::rnorm(n)
  T <- (-log(stats::runif(n)) / (0.05 * exp(0.5 * x)))^(1 / 1.5)
  C <- pmin(stats::runif(n, 3, 6), 6)
  surv <- data.frame(id = seq_len(n), x = x, Tobs = pmin(T, C), status = as.numeric(T <= C))
  long <- do.call(rbind, lapply(seq_len(n), function(i) {
    v <- seq(0, surv$Tobs[i], by = 1)
    data.frame(id = i, year = v, x = x[i], Tobs = surv$Tobs[i], status = surv$status[i],
               y = 1 + 0.3 * v + 2 * exp(-T[i] / 3) + 0.4 * x[i] + stats::rnorm(1, 0, 0.5) +
                 stats::rnorm(length(v), 0, 0.3))
  }))
  list(surv = surv, long = long)
}

test_that("fitBJM imputes censored event times beyond censoring and uses everyone", {
  skip_on_cran()
  d <- sim_right_censored()
  # 80 subjects is too few for the Sigma_fit EM to meet its tolerance
  fit <- suppressWarnings(fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x,
                                 y ~ year + I(exp(-Tobs / 3)) + x, ~ year | id, "year",
                                 method = "sem", n_burnin = 2, n_imputations = 2, n_thin = 1,
                                 n_grid = 15, seed = 1))
  expect_s3_class(fit, "fitBJM")
  cens <- d$surv[d$surv$status == 0, ]
  expect_equal(rownames(fit$imputed_T), as.character(cens$id))
  expect_true(all(fit$imputed_T > cens$Tobs))
  expect_null(fit$imputed_D)
  expect_equal(unname(fit$long_fit_all_list[[1]]$lfit[[1]]$dims$ngrps[1]), nrow(d$surv))
  expect_equal(nrow(fit$trace), 4)
  expect_true(isTRUE(fit$long_fit_all$imputed_censored))
  printed <- capture.output(print(fit))
  expect_true(any(grepl(sprintf("%d censored with T imputed", nrow(cens)), printed)))

  # the fit plugs into predictRisk() without the complete-case warning
  old_opt <- options(BJM.check_complete_case = TRUE)
  on.exit(options(old_opt), add = TRUE)
  history <- d$long[d$long$id == cens$id[1] & d$long$year <= 2, ]
  history$Tobs <- NA_real_
  expect_no_warning(r <- predictRisk(history, fit$long_fit_all, fit$survival_fit_all, 2, 2, "year",
                                     NULL, NULL, bandcount1 = 10, bandcount2 = 10))
  expect_true(r$risk_prob_1 > 0 && r$risk_prob_1 < 1)

  ll <- observedLongLogLik(fit, d$surv, d$long, "year", n_grid = 15)
  expect_true(is.finite(ll))
})

test_that("fitBJM draws the event type of censored subjects under competing risks", {
  skip_on_cran()
  data(pbc3, envir = environment())
  ds <- pbc3[!duplicated(pbc3$id), ]
  fit <- suppressWarnings(fitBJM(
    ds, pbc3, Surv(years, status3) ~ age + sex,
    serBilir ~ year + age + I(exp(-years / 5)) + status4 + status4:I(exp(-years / 5)),
    ~ year | id, "year", form_conditional_cr = status4 ~ years + age + sex,
    method = "sem", n_burnin = 1, n_imputations = 2, n_thin = 1, n_grid = 10, seed = 2))
  cens <- ds[ds$status3 == 0, ]
  expect_true(all(fit$imputed_T > cens$years))
  expect_true(all(fit$imputed_D %in% c(0, 1)))
  expect_equal(dim(fit$imputed_D), c(nrow(cens), 2))
  # summary() reports the Rubin's-rules standard errors print() shows
  g <- fit$survival_fit_all$glm_fit
  invisible(capture.output(s <- summary(fit$survival_fit_all)))
  expect_equal(s$glm_summary$coefficients[, "Std. Error"], sqrt(diag(g$refit_info$vcov)))
  expect_equal(s$glm_summary$coefficients[, "Estimate"], coef(g))
  ll <- observedLongLogLik(fit, ds, pbc3, "year", n_grid = 10)
  expect_true(is.finite(ll))
})

test_that("fitBJM without censored subjects is the maximum-likelihood fit", {
  skip_on_cran()
  d <- sim_right_censored(n = 120, seed = 7)
  # every subject followed up to the event
  d$surv$status <- 1
  d$long$status <- 1
  f <- y ~ year + Tobs + x
  fit <- fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x, f, ~ 1 | id, "year")
  expect_s3_class(fit, "fitBJM")
  expect_equal(fit$settings$n_censored, 0)
  expect_true(fit$settings$converged)
  expect_equal(nrow(fit$posterior), 0)
  ref <- suppressWarnings(longitudinalSub(list(d$long), list(f), list(~ 1 | id)))
  expect_equal(fit$long_fit_all$lfit[[1]]$coefficients$fixed, ref$lfit[[1]]$coefficients$fixed,
               tolerance = 1e-6)
  expect_equal(unname(fit$long_fit_all$lfit[[1]]$sigma), ref$lfit[[1]]$sigma, tolerance = 1e-6)
  expect_equal(unname(fit$long_fit_all$Sigma_fit), unname(ref$Sigma_fit), tolerance = 1e-5)
  expect_equal(sqrt(diag(fit$long_fit_all$lfit[[1]]$varFix)), sqrt(diag(ref$lfit[[1]]$varFix)),
               tolerance = 1e-5)
  expect_equal(fit$loglik, as.numeric(logLik(ref$lfit[[1]])), tolerance = 1e-8)
  # the mixed models are this fit, so print() and plot() use them as usual
  expect_null(fit$long_fit_all$em_counts)
  expect_true(any(grepl("Log-likelihood", capture.output(print(fit$long_fit_all)))))
  expect_s3_class(plot(fit$long_fit_all, which = "residuals"), "ggplot")
  # nothing to impute: method = "sem" returns the fit on everyone
  sem <- fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x, f, ~ 1 | id, "year", method = "sem")
  expect_equal(sem$long_fit_all$lfit[[1]]$coefficients$fixed, ref$lfit[[1]]$coefficients$fixed)
  expect_null(sem$imputed_T)
  expect_true(any(grepl("nothing to impute", capture.output(print(sem)))))

  # with competing risks the event-type model is the one fit on everyone
  data(pbc3, envir = environment())
  ev <- pbc3[pbc3$status3 == 1, ]
  ds <- ev[!duplicated(ev$id), ]
  fit <- suppressWarnings(fitBJM(ds, ev, Surv(years, status3) ~ age + sex,
                                 serBilir ~ year + age + years + status4, ~ year | id, "year",
                                 form_conditional_cr = status4 ~ years + age + sex))
  ref <- longitudinalSub(ev, serBilir ~ year + age + years + status4, ~ year | id)
  sf <- survivalSub(ds, Surv(years, status3) ~ age + sex, status4 ~ years + age + sex)
  expect_equal(coef(fit$survival_fit_all$glm_fit), coef(sf$glm_fit), tolerance = 1e-6)
  expect_equal(fit$long_fit_all$lfit[[1]]$coefficients$fixed, ref$lfit[[1]]$coefficients$fixed,
               tolerance = 1e-4)
  expect_equal(fit$loglik - as.numeric(logLik(sf$glm_fit)), as.numeric(logLik(ref$lfit[[1]])),
               tolerance = 1e-6)
})

test_that("fitBJM passes interval-censored event times to fitIntervalBJM with method = \"sem\"", {
  skip_on_cran()
  d <- sim_right_censored(n = 60, seed = 3)
  # the event known only to lie between the last visit before it and the next one
  d$surv$L <- floor(d$surv$Tobs)
  d$surv$R <- ifelse(d$surv$status == 1, d$surv$L + 1, NA)
  d$surv$L[d$surv$status == 0] <- d$surv$Tobs[d$surv$status == 0]
  d$long <- d$long[d$long$year <= d$surv$L[match(d$long$id, d$surv$id)], ]
  form <- Surv(L, R, type = "interval2") ~ x
  # fitIntervalBJM() is deprecated and gives the same fit as fitBJM(method = "sem")
  expect_warning(direct <- suppressMessages(fitIntervalBJM(
    d$surv, d$long, form, "Tev", y ~ year + I(exp(-Tev / 3)) + x, ~ 1 | id, "year",
    n_burnin = 1, n_imputations = 2, n_thin = 1, n_grid = 10, seed = 4)), "deprecated")
  routed <- suppressMessages(suppressWarnings(fitBJM(
    d$surv, d$long, form, y ~ year + I(exp(-Tev / 3)) + x, ~ 1 | id, "year", event_time = "Tev",
    n_burnin = 1, n_imputations = 2, n_thin = 1, n_grid = 10, seed = 4)))
  expect_s3_class(routed, c("fitIntervalBJM", "fitBJM"), exact = TRUE)
  expect_identical(routed$imputed_T, direct$imputed_T)
  expect_equal(routed$long_fit_all$lfit[[1]]$coefficients, direct$long_fit_all$lfit[[1]]$coefficients)
  expect_equal(routed$time_variable, "year")
  # the stochastic-EM settings not given are fitIntervalBJM()'s own defaults
  thinned <- suppressMessages(suppressWarnings(fitBJM(
    d$surv, d$long, form, y ~ year + I(exp(-Tev / 3)) + x, ~ 1 | id, "year", event_time = "Tev",
    n_burnin = 1, n_imputations = 1, n_grid = 10, seed = 4)))
  expect_equal(thinned$settings$n_thin, formals(fitIntervalBJM)$n_thin)
  expect_equal(nrow(thinned$trace), 1 + formals(fitIntervalBJM)$n_thin)
  expect_error(fitBJM(d$surv, d$long, form, y ~ year + Tev, ~ 1 | id, "year"), "`event_time` must name")
  expect_error(fitBJM(d$surv, d$long, form, y ~ year + Tev, ~ 1 | id, "year", event_time = "Tev",
                      method = "sem", max_iter = 10),
               "`max_iter` does not apply to interval-censored event times with method = \"sem\"")
  expect_error(fitBJM(d$surv, d$long, form, y ~ year + Tev, ~ 1 | id, "year", event_time = "Tev",
                      method = "em", n_burnin = 2),
               "`n_burnin` apply to method = \"sem\" only")
  expect_error(fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x, y ~ year + Tobs, ~ 1 | id, "year",
                      event_time = "Tev"),
               "only for interval-censored")
  expect_error(fitBJM(d$surv, d$long, Surv(Tobs, status, type = "left") ~ x, y ~ year + Tobs, ~ 1 | id,
                      "year"),
               "must be Surv")
})

test_that("fitImputedBJM is a deprecated alias of fitBJM", {
  skip_on_cran()
  d <- sim_right_censored(n = 60, seed = 2)
  expect_warning(old <- fitImputedBJM(d$surv, d$long, Surv(Tobs, status) ~ x,
                                      y ~ year + I(exp(-Tobs / 3)) + x, ~ 1 | id, "year"),
                 "deprecated")
  new <- fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x, y ~ year + I(exp(-Tobs / 3)) + x, ~ 1 | id, "year")
  expect_s3_class(old, "fitBJM")
  expect_equal(old$long_fit_all$lfit[[1]]$coefficients$fixed, new$long_fit_all$lfit[[1]]$coefficients$fixed)
  expect_equal(old$loglik, new$loglik)
})

test_that("predict() on a fitBJM fit is predictRisk() and friends with the fit's settings", {
  skip_on_cran()
  data(pbc3, envir = environment())
  ds <- pbc3[!duplicated(pbc3$id), ]
  # pbc3's Tyears1, ..., Tyears4 are |years - c| for c = 1, 3, 5, 7
  trans <- survivalTrans(c(1, 3, 5, 7))
  # the functions out of order: caught when fitting, not only when predicting
  expect_error(fitBJM(ds, pbc3, Surv(years, status3) ~ age + sex, serBilir ~ year + Tyears2, ~ year | id,
                      "year", survival_variable_all = trans$survival_variable_all,
                      survival_trans_function = trans$survival_trans_function[c(2, 1, 3, 4)]),
               "Column `Tyears1`.*matches survival_trans_function\\[\\[2\\]\\]")
  fx <- list(serBilir ~ year + age + years + Tyears2 + status4, albumin ~ year + age + years + status4)
  fit <- suppressWarnings(fitBJM(ds, pbc3, Surv(years, status3) ~ age + sex, fx,
                                 list(~ year | id, ~ 1 | id), "year",
                                 form_conditional_cr = status4 ~ years + age + sex,
                                 survival_variable_all = trans$survival_variable_all,
                                 survival_trans_function = trans$survival_trans_function))
  expect_identical(fit$survival_variable_all, trans$survival_variable_all)
  full <- pbc3[pbc3$id %in% c(2, 7) & pbc3$year <= 3, ]
  full$years <- NA
  full$status4 <- NA
  ref <- predictRisk(full, fit$long_fit_all, fit$survival_fit_all, 3, 3, "year",
                     trans$survival_variable_all, trans$survival_trans_function, 10, 20)
  # the event time and type of a patient being predicted may be left out
  history <- full[, c("id", "year", "age", "sex", "serBilir", "albumin")]
  r <- predict(fit, newdata = history, prediction_time = 3, horizon = 3, bandcount1 = 10, bandcount2 = 20)
  expect_s3_class(r, "predictRisk.BJM")
  expect_equal(r$risk_prob_1, ref$risk_prob_1)
  expect_equal(r$risk_prob_2, ref$risk_prob_2)
  # one data frame per biomarker works too
  r_list <- predict(fit, newdata = list(history, history), prediction_time = 3, horizon = 3,
                    bandcount1 = 10, bandcount2 = 20)
  expect_equal(r_list$risk_prob_1, ref$risk_prob_1)

  l <- predict(fit, newdata = history, prediction_time = 3, horizon = 2, type = "longitudinal", bio_i = 2,
               bandcount2 = 20, bandcount3 = 50)
  l_ref <- predictLongitudinal(2, full, fit$long_fit_all, fit$survival_fit_all, 3, 2, "year",
                               trans$survival_variable_all, trans$survival_trans_function, 20, 50)
  expect_s3_class(l, "predictLongitudinal.BJM")
  expect_equal(l$Y_predict, l_ref$Y_predict)

  e <- predict(fit, newdata = history, prediction_time = 3, horizon = c(1, 3), type = "event_time_distribution")
  e_ref <- predictEventTime(full, fit$long_fit_all, fit$survival_fit_all, 3, c(1, 3), "year",
                            trans$survival_variable_all, trans$survival_trans_function)
  expect_s3_class(e, "predictEventTime.BJM")
  expect_equal(e$cdf, e_ref$cdf)

  expect_error(predict(fit, prediction_time = 3, horizon = 3), "newdata")
  expect_error(predict(fit, newdata = history, horizon = 3), "prediction_time")
})

test_that("predictPlot, riskPlot, performancePlot and calibrationPlot take a fitBJM fit", {
  skip_on_cran()
  data(pbc3, envir = environment())
  ds <- pbc3[!duplicated(pbc3$id), ]
  trans <- survivalTrans(c(1, 3, 5, 7))
  fit <- suppressWarnings(fitBJM(ds, pbc3, Surv(years, status3) ~ age + sex,
                                 list(serBilir ~ year + age + Tyears2, albumin ~ year + age + years),
                                 list(~ year | id, ~ 1 | id), "year",
                                 form_conditional_cr = status4 ~ years + age + sex,
                                 survival_variable_all = trans$survival_variable_all,
                                 survival_trans_function = trans$survival_trans_function))
  lf <- fit$long_fit_all
  sf <- fit$survival_fit_all
  built <- function(p) ggplot2::ggplot_build(p)$data
  patient <- pbc3[pbc3$id == 2, ]

  # the same plots as from the sub-models and the fit's settings
  a <- riskPlot(fit, patient, prediction_time = c(2, 3), horizon = 2, bio_i = 1,
                bandcount1 = 10, bandcount2 = 20)
  # the data first, as before the fit came first, still works
  expect_equal(built(a), built(riskPlot(patient, fit, prediction_time = c(2, 3), bio_i = 1, horizon = 2,
                                        bandcount1 = 10, bandcount2 = 20)))
  b <- riskPlot(patient, lf, sf, prediction_time = c(2, 3), bio_i = 1, horizon = 2, time_variable = "year",
                survival_variable_all = trans$survival_variable_all,
                survival_trans_function = trans$survival_trans_function, bandcount1 = 10, bandcount2 = 20)
  expect_equal(built(a), built(b))
  # the first argument is evaluated once, in the old form as in the new
  n_eval <- 0
  counted <- function(d) { n_eval <<- n_eval + 1; d }
  b <- riskPlot(counted(patient), lf, sf, prediction_time = c(2, 3), bio_i = 1, horizon = 2,
                time_variable = "year", survival_variable_all = trans$survival_variable_all,
                survival_trans_function = trans$survival_trans_function, bandcount1 = 10, bandcount2 = 20)
  expect_equal(n_eval, 1)
  expect_equal(built(a), built(b))
  a <- predictPlot(fit, patient, prediction_time = 3, horizon = c(1, 2), bio_i = 1,
                   bandcount1 = 10, bandcount2 = 20, bandcount3 = 50)
  b <- predictPlot(patient, lf, sf, prediction_time = 3, horizon = c(1, 2), time_variable = "year",
                   survival_variable_all = trans$survival_variable_all,
                   survival_trans_function = trans$survival_trans_function,
                   bio_his = 1, bio_pred = 1, bandcount1 = 10, bandcount2 = 20, bandcount3 = 50)
  expect_equal(built(a), built(b))

  # as for predict(), the event time and type of the patient may be left out
  history <- patient[patient$year <= 3, c("id", "year", "age", "sex", "serBilir", "albumin")]
  unknown <- history
  unknown$years <- NA_real_
  unknown$status4 <- NA_real_
  a <- riskPlot(fit, history, prediction_time = c(2, 3), bio_i = 2, horizon = 2,
                bandcount1 = 10, bandcount2 = 20)
  b <- riskPlot(unknown, lf, sf, prediction_time = c(2, 3), bio_i = 2, horizon = 2, time_variable = "year",
                survival_variable_all = trans$survival_variable_all,
                survival_trans_function = trans$survival_trans_function, bandcount1 = 10, bandcount2 = 20)
  expect_equal(built(a), built(b))
  expect_s3_class(predictPlot(fit, history, prediction_time = 3, horizon = 1, bandcount1 = 10,
                              bandcount2 = 20, prediction = FALSE), "ggplot")
  expect_error(predictPlot(fit, history, prediction_time = 3, prediction = NULL), "TRUE or FALSE")

  ev <- pbc3[pbc3$id %in% unique(pbc3$id)[1:80], ]
  # (too few transplantations among 80 subjects for every AUC)
  a <- suppressMessages(performancePlot(fit, ev, prediction_time = c(1, 3), horizon = 2,
                                        bandcount1 = 10, bandcount2 = 20))
  # with the fit first, the arguments can also be given by position
  expect_equal(a$data, suppressMessages(performancePlot(fit, ev, c(1, 3), 2, "model", 10, 20))$data)
  b <- suppressMessages(performancePlot(ev, lf, sf, c(1, 3), 2, "year", trans$survival_variable_all,
                                        trans$survival_trans_function, bandcount1 = 10, bandcount2 = 20))
  expect_equal(a$data, b$data)
  a <- calibrationPlot(fit, ev, prediction_time = 3, horizon = 2, n_groups = 3, bandcount1 = 10, bandcount2 = 20)
  b <- calibrationPlot(ev, lf, sf, 3, 2, "year", trans$survival_variable_all, trans$survival_trans_function,
                       n_groups = 3, bandcount1 = 10, bandcount2 = 20)
  expect_equal(a$data, b$data)

  # settings that agree with the fit's may be given, the transformations rebuilt included
  t2 <- survivalTrans(c(1, 3, 5, 7))
  b <- calibrationPlot(fit, ev, prediction_time = 3, horizon = 2, time_variable = "year",
                       survival_variable_all = t2$survival_variable_all,
                       survival_trans_function = t2$survival_trans_function,
                       n_groups = 3, bandcount1 = 10, bandcount2 = 20)
  expect_equal(a$data, b$data)
  # others are errors: with the data first, the third argument is
  # survival_fit_all, which the fit supplies
  expect_error(performancePlot(ev, fit, c(1, 3), 2), "leave it out and name the other arguments")
  expect_error(riskPlot(patient, fit, sf, prediction_time = 3, horizon = 2), "leave it out")
  expect_error(riskPlot(fit, patient, prediction_time = 3, horizon = 2, survival_fit_all = sf),
               "riskPlot\\(fit, data")
  expect_error(performancePlot(fit, ev, prediction_time = 3, horizon = 2, time_variable = "years"),
               "`time_variable` differs from the fit's")
  expect_error(calibrationPlot(fit, ev, prediction_time = 3, horizon = 2,
                               survival_variable_all = list("Tyears1")),
               "`survival_variable_all` differs from the fit's")
  expect_error(predictPlot(fit, patient, prediction_time = 3, horizon = 1,
                           survival_trans_function = t2$survival_trans_function[c(2, 1, 3, 4)]),
               "`survival_trans_function` differs from the fit's")
  expect_error(riskPlot(patient, list(lfit = 1), prediction_time = 3, horizon = 2),
               "longitudinalSub\\(\\) or fitBJM\\(\\)")
})

test_that("simulateTrajectory and predictRecurrentCount take a fitBJM fit", {
  skip_on_cran()
  data(pbc3, envir = environment())
  fit <- suppressWarnings(fitBJM(pbc3[!duplicated(pbc3$id), ], pbc3, Surv(years, status3) ~ age + sex,
                                 serBilir ~ year + age + I(exp(-years / 5)), ~ year | id, "year"))
  history <- pbc3[pbc3$id == 2 & pbc3$year <= 3, c("id", "year", "age", "sex", "serBilir")]
  a <- simulateTrajectory(fit, history, prediction_time = 3, times = c(3, 5), n_sim = 20, bandcount2 = 30, seed = 1)
  # the data first, then the fit, still works
  expect_equal(a, simulateTrajectory(history, fit, prediction_time = 3, times = c(3, 5), n_sim = 20,
                                     bandcount2 = 30, seed = 1))
  # with the fit first, the arguments can also be given by position
  expect_equal(a, simulateTrajectory(fit, history, 3, c(3, 5), 20, 30, seed = 1))
  unknown <- history
  unknown$years <- NA_real_
  b <- simulateTrajectory(unknown, fit$long_fit_all, fit$survival_fit_all, prediction_time = 3, times = c(3, 5),
                          time_variable = "year", survival_variable_all = NULL, survival_trans_function = NULL,
                          n_sim = 20, bandcount2 = 30, seed = 1)
  expect_s3_class(a, "simulateTrajectory.BJM")
  expect_equal(as.data.frame(a), as.data.frame(b))
  expect_error(simulateTrajectory(history, fit, fit$survival_fit_all, prediction_time = 3, times = 3),
               "leave it out")

  # episode data, five episodes without any measurement: fitBJM() fits every
  # episode, the open ones included
  set.seed(1)
  ev <- do.call(rbind, lapply(1:60, function(id) {
    k <- sample(1:3, 1)
    data.frame(id = id, time = cumsum(stats::rexp(k)), status = c(rep(1, k - 1), sample(c(0, 2), 1, prob = c(0.6, 0.4))),
               age = round(50 + stats::rnorm(1, sd = 8)), sex = id %% 2)
  }))
  ev <- rbind(ev, data.frame(id = 9999, time = c(0.8, 1.6), status = c(1, 0), age = 55, sex = 1))
  lo <- do.call(rbind, lapply(c(1:60, 9999), function(id) {
    tt <- seq(0, max(ev$time[ev$id == id]) + 0.2, by = 0.25)
    data.frame(id = id, year = tt, biomarker = stats::rnorm(length(tt)))
  }))
  built <- suppressMessages(buildRecurrentEpisodes(ev, lo, time_variable_long = "year"))
  expect_true(any(!built$episode_data$episode_id %in% built$long_data$episode_id))
  rfit <- fitBJM(built$episode_data, built$long_data, Surv(gap, event_any) ~ age + sex + episode,
                 biomarker ~ time_in_episode + age + sex + gap + gap * time_in_episode,
                 ~ time_in_episode | episode_id, "time_in_episode",
                 form_conditional_cr = event_type ~ gap + age + sex + episode)
  expect_true(rfit$settings$converged)
  open <- built$long_data[built$long_data$id == 9999 & built$long_data$event_any == 0, ]
  r1 <- predictRecurrentCount(open, rfit, prediction_time = max(open$time_in_episode), horizon = 3,
                              n_sim = 30, bandcount2 = 20, seed = 1)
  r2 <- predictRecurrentCount(open, rfit$long_fit_all, rfit$survival_fit_all,
                              prediction_time = max(open$time_in_episode), horizon = 3,
                              time_variable = "time_in_episode", n_sim = 30, bandcount2 = 20, seed = 1)
  expect_identical(r1$counts, r2$counts)
  expect_identical(r1$died, r2$died)
  # predict(type = "recurrent_count") is predictRecurrentCount() on the fit
  r3 <- predict(rfit, newdata = open, prediction_time = max(open$time_in_episode), horizon = 3,
                type = "recurrent_count", n_sim = 30, bandcount2 = 20, seed = 1)
  expect_s3_class(r3, "predictRecurrentCount.BJM")
  expect_identical(r3, r1)
  expect_error(predict(rfit, newdata = open, prediction_time = 0, horizon = c(1, 3), type = "recurrent_count"),
               "horizon")
})

test_that("predictRisk warns once when the longitudinal fit ignores many censored subjects", {
  fx <- setup_dp_fixture()
  old_opt <- options(BJM.check_complete_case = TRUE)
  old <- isTRUE(BJM:::bjm_state$warned_complete_case)
  on.exit({
    options(old_opt)
    assign("warned_complete_case", old, envir = BJM:::bjm_state)
  }, add = TRUE)
  assign("warned_complete_case", FALSE, envir = BJM:::bjm_state)
  call_predict <- function() {
    predictRisk(fx$data_predict_all, fx$long_fit_all, fx$survival_fit_all, 5, 2, "year",
                fx$survival_variable_all, fx$survival_trans_function,
                bandcount1 = 10, bandcount2 = 10)
  }
  expect_warning(call_predict(), "fitBJM")
  expect_no_warning(call_predict())
})

test_that("fitBJM refits the event-type model on the draws and accepts a survival fit", {
  skip_on_cran()
  data(pbc3, envir = environment())
  ds <- pbc3[!duplicated(pbc3$id), ]
  sf <- survivalSub(ds, Surv(years, status3) ~ age + sex, status4 ~ years + age + sex)
  fit <- suppressWarnings(fitBJM(
    ds, pbc3, Surv(years, status3) ~ age + sex,
    serBilir ~ year + age + I(exp(-years / 5)) + status4, ~ year | id, "year",
    survival_fit_all = sf, method = "sem", n_burnin = 1, n_imputations = 2, n_thin = 1, n_grid = 10,
    seed = 3))
  expect_true(fit$settings$refit_event_type)
  expect_length(fit$survival_fit_all_list, 2)
  # the event-type model now uses the censored subjects' drawn (T, D) too
  expect_equal(nobs(fit$survival_fit_all_list[[1]]$glm_fit), nrow(ds))
  expect_equal(stats::coef(fit$survival_fit_all$glm_fit),
               rowMeans(sapply(fit$survival_fit_all_list, function(f) stats::coef(f$glm_fit))))
  expect_true(any(grepl("^cr\\.", colnames(fit$trace))))
  # the marginal model is the one passed in
  expect_identical(fit$survival_fit_all$coxph_fit, sf$coxph_fit)
  # the drawn event times beyond the last observed event enter the refit capped
  expect_equal(fit$survival_fit_all$cr_time_cap, sf$cr_time_cap)
  expect_lte(max(fit$survival_fit_all_list[[1]]$glm_fit$data$years), sf$cr_time_cap)

  # the exact EM caps its states' event times in the event-type model too:
  # the same fit as when the cap is written into the formula
  em <- suppressWarnings(fitBJM(ds, pbc3, Surv(years, status3) ~ age + sex,
                                serBilir ~ year + age + I(exp(-years / 5)) + status4, ~ year | id, "year",
                                survival_fit_all = sf))
  expect_lte(max(em$survival_fit_all$glm_fit$data$years), sf$cr_time_cap)
  tau <- sf$cr_time_cap
  sf_manual <- survivalSub(ds, Surv(years, status3) ~ age + sex,
                           stats::as.formula(sprintf("status4 ~ pmin(years, %.10g) + age + sex", tau)),
                           cr_time_cap = Inf)
  em_manual <- suppressWarnings(fitBJM(ds, pbc3, Surv(years, status3) ~ age + sex,
                                       serBilir ~ year + age + I(exp(-years / 5)) + status4, ~ year | id,
                                       "year", survival_fit_all = sf_manual))
  expect_equal(unname(stats::coef(em$survival_fit_all$glm_fit)),
               unname(stats::coef(em_manual$survival_fit_all$glm_fit)), tolerance = 1e-6)
  expect_equal(em$loglik, em_manual$loglik, tolerance = 1e-8)
})

test_that("fitBJM handles an ordinal biomarker", {
  skip_on_cran()
  skip_if_not_installed("ordinal")
  data(pbc3, envir = environment())
  ds <- pbc3[!duplicated(pbc3$id), ]
  pbc3$hep <- factor(pbc3$hepatomegaly, ordered = TRUE)
  # the default method = "em" needs continuous biomarkers: falls back to "sem"
  expect_message(fit <- suppressWarnings(fitBJM(
    ds, pbc3, Surv(years, status3) ~ age,
    list(serBilir ~ year + I(exp(-years / 5)), hep ~ year + I(exp(-years / 5))),
    list(~ year | id, ~ 1 | id), "year", biomarker_type = c("continuous", "ordinal"),
    n_burnin = 1, n_imputations = 2, n_thin = 1, n_grid = 10, seed = 1)), "method = \"sem\"")
  expect_equal(fit$settings$method, "sem")
  expect_equal(fit$long_fit_all$biomarker_type, c("continuous", "ordinal"))
  expect_s3_class(fit$long_fit_all$lfit[[2]], "clmm")
  expect_equal(nrow(fit$trace), 3)
  history <- pbc3[pbc3$id == 2 & pbc3$year <= 3, ]
  history$years <- NA
  r <- predictRisk(history, fit$long_fit_all, fit$survival_fit_all, 3, 3, "year", NULL, NULL, 10, 10)
  e <- predictEventTime(history, fit$long_fit_all, fit$survival_fit_all, 3, 3, "year")
  expect_equal(unname(e$cdf[1, 1]), unname(r$risk_prob_1), tolerance = 0.02)
  expect_true(is.finite(observedLongLogLik(fit, ds, pbc3, "year", n_grid = 10)))
})

test_that("fitBJM's stochastic EM keeps an ordinal biomarker's spline basis", {
  skip_on_cran()
  skip_if_not_installed("ordinal")
  data(pbc3, envir = environment())
  ds <- pbc3[!duplicated(pbc3$id), ]
  pbc3$edema <- factor(pbc3$edema, ordered = TRUE)
  # the same model with the training basis (the rows clmm() is fit on) in columns
  ok <- !is.na(pbc3$edema) & !is.na(pbc3$year) & !is.na(pbc3$age)
  basis <- splines::ns(pbc3$year[ok], df = 2)
  pbc3$b1 <- pbc3$b2 <- NA_real_
  pbc3[ok, c("b1", "b2")] <- predict(basis, pbc3$year[ok])
  fit_one <- function(f) suppressMessages(suppressWarnings(fitBJM(
    ds, pbc3, Surv(years, status3) ~ age, list(f), list(~ 1 | id), "year",
    n_burnin = 1, n_imputations = 1, n_thin = 1, n_grid = 10, seed = 1)))
  # the imputations rebuilt ns() from each censored patient's rows, and for
  # a patient measured once it stopped: "all interior knots match left
  # boundary knot"
  fit <- fit_one(edema ~ splines::ns(year, df = 2) + age + I(exp(-years / 5)))
  fit_cols <- fit_one(edema ~ b1 + b2 + age + I(exp(-years / 5)))
  # the chains start from fits on the events, whose ns() basis differs from
  # the columns', but draw the same event times here
  expect_equal(unname(fit$long_fit_all$lfit[[1]]$beta), unname(fit_cols$long_fit_all$lfit[[1]]$beta),
               tolerance = 1e-6)
  expect_equal(unname(fit$long_fit_all$lfit[[1]]$alpha), unname(fit_cols$long_fit_all$lfit[[1]]$alpha),
               tolerance = 1e-6)
})

test_that("predictions beyond the survival model's follow-up warn once", {
  fx <- setup_dp_fixture()
  old_opt <- options(BJM.check_extrapolation = TRUE)
  old <- isTRUE(BJM:::bjm_state$warned_extrapolation)
  on.exit({
    options(old_opt)
    assign("warned_extrapolation", old, envir = BJM:::bjm_state)
  }, add = TRUE)
  assign("warned_extrapolation", FALSE, envir = BJM:::bjm_state)
  call_predict <- function(h) {
    predictRisk(fx$data_predict_all, fx$long_fit_all, fx$survival_fit_all, 5, h, "year",
                fx$survival_variable_all, fx$survival_trans_function, bandcount1 = 10, bandcount2 = 10)
  }
  expect_no_warning(call_predict(2))
  expect_warning(call_predict(12), "beyond the survival sub-model's last follow-up")
  expect_no_warning(call_predict(12))
})

test_that("fitBJM(method = 'em') is the ML fit when every censored subject is censored at the cap", {
  skip_on_cran()
  # administrative censoring at 6 = the cap: a censored subject's event time
  # enters the sub-model at 6 with certainty, so the EM must give the ML fit
  # of the data with those event times set to 6
  d <- sim_right_censored(n = 120, seed = 7)
  cens_ids <- d$surv$id[d$surv$status == 0]
  d$surv$Tobs[d$surv$status == 0] <- 6
  d$long <- d$long[d$long$year < d$surv$Tobs[match(d$long$id, d$surv$id)], ]
  d$long$Tobs <- d$surv$Tobs[match(d$long$id, d$surv$id)]
  f <- y ~ year + Tobs + x
  # the data have a random intercept only
  fit <- suppressWarnings(fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x, f, ~ 1 | id, "year"))
  expect_equal(fit$settings$method, "em")
  expect_true(fit$settings$converged)
  expect_equal(fit$settings$event_time_cap, 6)
  ref <- suppressWarnings(longitudinalSub(list(d$long), list(f), list(~ 1 | id)))
  expect_equal(fit$long_fit_all$lfit[[1]]$coefficients$fixed, ref$lfit[[1]]$coefficients$fixed,
               tolerance = 1e-4)
  expect_equal(unname(fit$long_fit_all$lfit[[1]]$sigma), ref$lfit[[1]]$sigma, tolerance = 1e-4)
  expect_equal(unname(fit$long_fit_all$Sigma_fit), unname(ref$Sigma_fit), tolerance = 1e-3)
  # standard errors from the observed information equal lme()'s ML ones here
  expect_equal(sqrt(diag(fit$long_fit_all$lfit[[1]]$varFix)), sqrt(diag(ref$lfit[[1]]$varFix)),
               tolerance = 1e-3)
  expect_equal(fit$loglik, as.numeric(logLik(ref$lfit[[1]])), tolerance = 1e-6)
})

test_that("fitBJM(method = 'em') increases the observed-data likelihood and holds T at the cap", {
  skip_on_cran()
  d <- sim_right_censored(n = 100, seed = 11)
  fit <- suppressWarnings(fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x,
                                 y ~ year + I(exp(-Tobs / 3)) + x, ~ 1 | id, "year"))
  expect_true(fit$settings$converged)
  expect_true(all(diff(fit$trace) > -1e-6))
  tau <- max(d$surv$Tobs)
  expect_equal(fit$settings$event_time_cap, tau)
  expect_equal(fit$long_fit_all$lfit[[1]]$event_time_cap, tau)
  # each censored subject's posterior over its event time sums to one, on (C, tau]
  post <- fit$posterior
  expect_equal(as.vector(tapply(post$weight, post$id, sum)), rep(1, sum(d$surv$status == 0)), tolerance = 1e-8)
  C <- d$surv$Tobs[match(post$id, d$surv$id)]
  expect_true(all(post$t > C - 1e-12 & post$t <= tau))
  # beyond the cap the longitudinal mean no longer changes with the event time
  h <- d$long[d$long$id == d$surv$id[1], ]
  mu <- BJM:::fixed_mean_grid(h, fit$long_fit_all$lfit[[1]], NULL, c(tau, tau + 1, tau + 10), "Tobs", NULL, NULL)
  expect_equal(mu[, 1], mu[, 2])
  expect_equal(mu[, 1], mu[, 3])
  # and agrees with the stochastic EM up to its Monte Carlo error
  sem <- suppressWarnings(fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x,
                                 y ~ year + I(exp(-Tobs / 3)) + x, ~ 1 | id, "year",
                                 method = "sem", n_burnin = 5, n_imputations = 10, n_grid = 30, seed = 1))
  se <- sqrt(diag(fit$long_fit_all$lfit[[1]]$varFix))
  expect_true(all(abs(fit$long_fit_all$lfit[[1]]$coefficients$fixed -
                        sem$long_fit_all$lfit[[1]]$coefficients$fixed) < se))
  printed <- capture.output(print(fit))
  expect_true(any(grepl("exact EM", printed)))
  expect_true(any(grepl("converged", printed)))
})

test_that("censored_cells() keeps the probability beyond the last follow-up for a larger cap", {
  d <- sim_right_censored(n = 150, seed = 3)
  cox <- survival::coxph(Surv(Tobs, status) ~ x, d$surv, ties = "breslow")
  cbh <- survival::basehaz(cox, centered = FALSE)[, c("hazard", "time")]
  tau <- max(cbh$time)
  C <- 4
  S <- function(t) exp(-(BJM:::cumulative_baseline_at(cbh, t) - BJM:::cumulative_baseline_at(cbh, C)))
  beyond <- S(tau)
  expect_gt(beyond, 0.2)
  # the default cap: unchanged, the probability beyond tau sits at tau
  at_tau <- BJM:::censored_cells(cbh, C, 1, tau, 40)
  expect_equal(sum(at_tau$p), 1)
  expect_equal(at_tau$p[at_tau$t == tau], beyond, tolerance = 1e-10)
  for (cap in c(tau + 3, 2 * tau, Inf)) {
    cells <- BJM:::censored_cells(cbh, C, 1, cap, 40)
    expect_equal(sum(cells$p), 1)
    expect_true(all(cells$t > C & cells$t <= cap))
    # it used to drop the stretch (tau, cap] and renormalize: with cap = Inf,
    # every censored subject was placed before tau
    expect_equal(sum(cells$p[cells$t > tau]), beyond, tolerance = 1e-8)
    if (is.finite(cap)) expect_equal(cells$p[cells$t == cap], S(cap), tolerance = 1e-8)
  }
  # a subject censored after the last jump still gets the extrapolated tail
  late <- BJM:::censored_cells(cbh, tau - 1e-6, 1, Inf, 40)
  expect_equal(sum(late$p), 1)
  expect_true(all(late$t > tau - 1e-6))
  expect_gt(length(late$t), 1)
})

test_that("fitBJM(method = 'em', event_time_cap = Inf) agrees with the stochastic EM", {
  skip_on_cran()
  # follow-up ends at 6 while most event times lie beyond it; the event-time
  # effect is bounded, so it is well defined there
  d <- sim_right_censored(n = 150, seed = 13)
  form <- y ~ year + I(exp(-Tobs / 3)) + x
  em <- suppressWarnings(fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x, form, ~ 1 | id, "year",
                                event_time_cap = Inf))
  expect_true(em$settings$converged)
  expect_equal(em$settings$event_time_cap, Inf)
  tau <- max(d$surv$Tobs)
  post <- em$posterior
  expect_equal(as.vector(tapply(post$weight, post$id, sum)), rep(1, sum(d$surv$status == 0)),
               tolerance = 1e-8)
  # posterior mass beyond the follow-up, which the EM used to drop
  expect_gt(sum(post$weight[post$t > tau]) / sum(d$surv$status == 0), 0.3)
  sem <- suppressWarnings(fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x, form, ~ 1 | id, "year",
                                 method = "sem", event_time_cap = Inf, n_burnin = 5,
                                 n_imputations = 10, n_grid = 30, seed = 1))
  se <- sqrt(diag(em$long_fit_all$lfit[[1]]$varFix))
  expect_true(all(abs(em$long_fit_all$lfit[[1]]$coefficients$fixed -
                        sem$long_fit_all$lfit[[1]]$coefficients$fixed) < se))
})

# As sim_right_censored(), with the biomarker depending on the backward time
# u = T - s: it rises as the event approaches.
sim_backward <- function(n = 150, seed = 7) {
  set.seed(seed)
  x <- stats::rnorm(n)
  T <- (-log(stats::runif(n)) / (0.05 * exp(0.5 * x)))^(1 / 1.5)
  C <- pmin(stats::runif(n, 3, 6), 6)
  surv <- data.frame(id = seq_len(n), x = x, Tobs = pmin(T, C), status = as.numeric(T <= C))
  long <- do.call(rbind, lapply(seq_len(n), function(i) {
    v <- seq(0, surv$Tobs[i], by = 0.5)
    data.frame(id = i, year = v, x = x[i], Tobs = surv$Tobs[i], status = surv$status[i],
               y = 1 + 0.1 * v + 2 * exp(-(T[i] - v) / 2) + 0.4 * x[i] + stats::rnorm(1, 0, 0.5) +
                 stats::rnorm(length(v), 0, 0.3))
  }))
  list(surv = surv, long = long)
}

test_that("backward_time_variables() finds the terms in T - s, not interactions", {
  f <- y ~ year + x + I(exp(-(Tobs - year) / 2)) + I(exp(-Tobs / 3)) + year:I(Tobs^2) + log(Tobs)
  expect_equal(BJM:::backward_time_variables(f, "Tobs", "year"), 4L)
  expect_true(BJM:::uses_event_time_directly(f, "Tobs", "year"))
  expect_false(BJM:::uses_event_time_directly(y ~ year + I(abs(Tobs - year - 1)), "Tobs", "year"))
  expect_length(BJM:::backward_time_variables(y ~ year + I(exp(-Tobs / 3)), "Tobs", "year"), 0)
  expect_length(BJM:::backward_time_variables(f, "Tobs", NULL), 0)
})

test_that("event_time_cap caps the backward time T - s, not T, in backward-time terms", {
  skip_on_cran()
  d <- sim_backward()
  form <- y ~ year + x + I(exp(-(Tobs - year) / 2)) + I(exp(-Tobs / 3))
  em <- suppressWarnings(fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x, form, ~ 1 | id, "year"))
  expect_true(em$settings$converged)
  tau <- em$settings$event_time_cap
  lf <- em$long_fit_all$lfit[[1]]
  expect_equal(lf$event_time_cap, tau)
  expect_equal(lf$event_time_cap_backward, "year")
  beta <- lf$coefficients$fixed
  # by hand: the backward-time term at min(T - s, tau), the T-only one at min(T, tau)
  h <- d$long[d$long$id == d$surv$id[d$surv$status == 0][1], ]
  grid <- c(tau / 2, tau, tau + 1, tau + max(h$year), tau + max(h$year) + 5)
  mu <- BJM:::fixed_mean_grid(h, lf, NULL, grid, "Tobs", NULL, NULL)
  by_hand <- sapply(grid, function(t) {
    beta[1] + beta[2] * h$year + beta[3] * h$x + beta[4] * exp(-pmin(t - h$year, tau) / 2) +
      beta[5] * exp(-min(t, tau) / 3)
  })
  expect_equal(unname(mu), unname(by_hand), tolerance = 1e-10)
  # it still changes beyond tau, and stops once T - s exceeds tau for every visit
  expect_true(any(abs(mu[, 3] - mu[, 2]) > 1e-6))
  expect_equal(mu[, 4], mu[, 5])
  # a censored subject's states run up to tau plus its last visit
  post <- em$posterior
  expect_equal(as.vector(tapply(post$weight, post$id, sum)), rep(1, sum(d$surv$status == 0)),
               tolerance = 1e-8)
  s_last <- tapply(d$long$year, d$long$id, max)[as.character(post$id)]
  expect_true(all(post$t <= tau + s_last + 1e-8))
  expect_true(any(post$t > tau + 1e-8))
  # the stochastic EM fills min(T, s + tau) when the formula uses T only
  # through the backward time, and agrees with the exact EM
  form_b <- y ~ year + x + I(exp(-(Tobs - year) / 2))
  em_b <- suppressWarnings(fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x, form_b, ~ 1 | id, "year"))
  sem_b <- suppressWarnings(fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x, form_b, ~ 1 | id, "year",
                                   method = "sem", n_burnin = 5, n_imputations = 10, n_grid = 30, seed = 1))
  expect_equal(sem_b$long_fit_all$lfit[[1]]$event_time_cap_backward, "year")
  se <- sqrt(diag(em_b$long_fit_all$lfit[[1]]$varFix))
  expect_true(all(abs(em_b$long_fit_all$lfit[[1]]$coefficients$fixed -
                        sem_b$long_fit_all$lfit[[1]]$coefficients$fixed) < se))
  # with T also used directly, "sem" cannot cap the two differently: it says so
  # and keeps min(T, tau) for every term, which prediction then matches
  expect_message(sem <- suppressWarnings(fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x, form, ~ 1 | id, "year",
                                                method = "sem", n_burnin = 1, n_imputations = 1, n_grid = 15,
                                                seed = 1)),
                 "both directly and through the backward time")
  expect_null(sem$long_fit_all$lfit[[1]]$event_time_cap_backward)
})

test_that("fitBJM(method = 'em') takes subjects with no measurement of a biomarker", {
  skip_on_cran()
  d <- sim_right_censored(n = 100, seed = 3)
  sf <- survivalSub(d$surv, Surv(Tobs, status) ~ x, NULL)
  f <- y ~ year + I(exp(-Tobs / 3)) + x
  # ten subjects without any measurement (the EM used to stop with a dimension
  # error): their f(Y | T) is 1, so with the same survival sub-model the fit is
  # the one without them
  no_rows <- 91:100
  expect_true(any(d$surv$status[no_rows] == 0))
  long <- d$long[!d$long$id %in% no_rows, ]
  with_them <- suppressWarnings(fitBJM(d$surv, long, Surv(Tobs, status) ~ x, f, ~ 1 | id, "year",
                                       survival_fit_all = sf))
  without <- suppressWarnings(fitBJM(d$surv[!d$surv$id %in% no_rows, ], long, Surv(Tobs, status) ~ x, f,
                                     ~ 1 | id, "year", survival_fit_all = sf))
  expect_equal(with_them$long_fit_all$lfit[[1]]$coefficients$fixed, without$long_fit_all$lfit[[1]]$coefficients$fixed)
  expect_equal(with_them$long_fit_all$lfit[[1]]$sigma, without$long_fit_all$lfit[[1]]$sigma)
  expect_equal(with_them$long_fit_all$Sigma_fit, without$long_fit_all$Sigma_fit)
  expect_equal(with_them$long_fit_all$lfit[[1]]$varFix, without$long_fit_all$lfit[[1]]$varFix)
  expect_equal(with_them$loglik, without$loglik)
  # a second biomarker never measured for 15 subjects
  set.seed(4)
  d$long$z <- 2 - 0.2 * d$long$year + stats::rnorm(100, 0, 0.5)[d$long$id] + stats::rnorm(nrow(d$long), 0, 0.3)
  d$long$z[d$long$id %in% 1:15] <- NA
  two <- suppressWarnings(fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x, list(f, z ~ year + I(exp(-Tobs / 3))),
                                 list(~ 1 | id, ~ 1 | id), "year"))
  expect_true(two$settings$converged)
  expect_equal(unname(two$long_fit_all$em_counts[[1]][["subjects"]]), 100)
  expect_equal(unname(two$long_fit_all$em_counts[[2]][["subjects"]]), 85)
  expect_true(all(diff(two$trace) > -1e-6))
})

test_that("an EM fit's longitudinal sub-model prints and plots what the EM fit", {
  skip_on_cran()
  d <- sim_right_censored(n = 80, seed = 5)
  fit <- suppressWarnings(fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x,
                                 y ~ year + I(exp(-Tobs / 3)) + x, ~ 1 | id, "year"))
  lf <- fit$long_fit_all
  # the mixed models still hold the starting fit on the subjects with an event
  expect_lt(lf$lfit[[1]]$dims$N, nrow(d$long))
  expect_equal(unname(lf$em_counts[[1]]), c(nrow(d$surv), nrow(d$long)))
  printed <- capture.output(print(lf))
  expect_true(any(grepl(sprintf("n \\(subjects\\) = %d,  N \\(observations\\) = %d, the censored included",
                                nrow(d$surv), nrow(d$long)), printed)))
  expect_true(any(grepl("exact EM", printed)))
  expect_false(any(grepl("Log-likelihood|AIC", printed)))
  summarized <- capture.output(summary(lf))
  expect_true(any(grepl(sprintf("subjects = %d,  observations = %d", nrow(d$surv), nrow(d$long)), summarized)))
  expect_false(any(grepl("Log-likelihood|AIC", summarized)))
  # plot() draws the EM fit's residuals and random effects, every row and
  # subject, the censored in a second color
  em <- lf$em_diagnostics
  expect_equal(nrow(em$residuals[[1]]), nrow(d$long))
  expect_equal(nrow(em$ranef[[1]]), nrow(d$surv))
  expect_equal(sum(!em$ranef[[1]]$event), sum(d$surv$status == 0))
  for (which in c("residuals", "qq", "ranef", "corr")) {
    p <- expect_silent(plot(lf, which = which))
    expect_s3_class(p, "ggplot")
  }
  built <- ggplot2::ggplot_build(plot(lf))
  expect_equal(nrow(built$data[[1]]), nrow(d$long))
  expect_equal(length(unique(built$data[[1]]$colour)), 2)
  expect_equal(nrow(ggplot2::ggplot_build(plot(lf, which = "ranef"))$data[[1]]), nrow(d$surv))
  # the stochastic EM refits the mixed models on everyone: every plot as usual
  sem <- suppressWarnings(fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x,
                                 y ~ year + I(exp(-Tobs / 3)) + x, ~ 1 | id, "year",
                                 method = "sem", n_burnin = 2, n_imputations = 1, seed = 1))
  expect_null(sem$long_fit_all$em_counts)
  expect_s3_class(plot(sem$long_fit_all, which = "residuals"), "ggplot")
})

test_that("an EM fit's residuals and random effects are the mixed model's, averaged over a censored T", {
  skip_on_cran()
  d <- sim_right_censored(n = 80, seed = 5)
  f <- y ~ year + I(exp(-Tobs / 3)) + x
  # without censoring: the lme fit's own (Pearson) residuals and random effects
  d0 <- d
  d0$surv$status <- 1
  fit0 <- suppressWarnings(fitBJM(d0$surv, d0$long, Surv(Tobs, status) ~ x, f, ~ 1 | id, "year"))
  em0 <- fit0$long_fit_all$em_diagnostics
  lm0 <- fit0$long_fit_all$lfit[[1]]
  expect_equal(em0$residuals[[1]]$resid, as.vector(residuals(lm0, type = "pearson")), tolerance = 1e-4)
  expect_equal(em0$residuals[[1]]$fitted, as.vector(fitted(lm0)), tolerance = 1e-6)
  re0 <- nlme::ranef(lm0)
  expect_equal(em0$ranef[[1]][["(Intercept)"]], re0[match(em0$ranef[[1]]$id, rownames(re0)), 1],
               tolerance = 1e-4)

  # with censoring: a censored subject's, by hand from the posterior weights
  fit <- suppressWarnings(fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x, f, ~ 1 | id, "year"))
  em <- fit$long_fit_all$em_diagnostics
  lf <- fit$long_fit_all$lfit[[1]]
  beta <- lf$coefficients$fixed
  s2 <- lf$sigma^2
  D <- as.numeric(fit$long_fit_all$Sigma_fit)
  i <- d$surv$id[d$surv$status == 0][1]
  post <- fit$posterior[fit$posterior$id == i, ]
  rows <- d$long[d$long$id == i, ]
  draw <- lapply(post$t, function(t) {
    rows$Tobs <- t
    mu <- drop(model.matrix(f, rows) %*% beta)
    b <- sum(rows$y - mu) / s2 / (1 / D + nrow(rows) / s2)
    list(b = b, resid = (rows$y - mu - b) / sqrt(s2))
  })
  expect_equal(em$ranef[[1]][em$ranef[[1]]$id == i, "(Intercept)"],
               sum(post$weight * vapply(draw, `[[`, numeric(1), "b")))
  expect_equal(em$residuals[[1]]$resid[em$residuals[[1]]$id == i],
               unname(drop(sapply(draw, `[[`, "resid") %*% post$weight)))
  expect_true(all(!em$residuals[[1]]$event[em$residuals[[1]]$id == i]))
})

test_that("fitBJM(method = 'em') fits competing risks and several biomarkers", {
  skip_on_cran()
  data(pbc3, envir = environment())
  ds <- pbc3[!duplicated(pbc3$id), ]
  fx <- list(serBilir ~ year + age + I(exp(-years / 5)) + status4 + status4:I(exp(-years / 5)),
             albumin ~ year + age + I(exp(-years / 5)) + status4)
  fit <- suppressWarnings(fitBJM(ds, pbc3, Surv(years, status3) ~ age + sex, fx,
                                 list(~ year | id, ~ year | id), "year",
                                 form_conditional_cr = status4 ~ years + age + sex))
  expect_true(fit$settings$converged)
  expect_true(all(diff(fit$trace) > -1e-6))
  expect_equal(dim(fit$long_fit_all$Sigma_fit), c(4, 4))
  expect_equal(fit$survival_fit_all$glm_fit$event_time_cap, max(ds$years))
  # the event-type model is fit to the events and the censored subjects' posterior (T, D)
  expect_false(isTRUE(all.equal(coef(fit$survival_fit_all$glm_fit),
                                coef(survivalSub(ds, Surv(years, status3) ~ age + sex,
                                                 status4 ~ years + age + sex)$glm_fit))))
  post <- fit$posterior
  expect_true(all(post$d %in% c(0, 1)))
  # the event-type model prints the events' counts and observed-information standard errors
  printed <- capture.output(print(fit$survival_fit_all))
  expect_true(any(grepl("Cause-1 events \\(status4 = 0\\) : 140", printed)))
  expect_true(any(grepl("standard errors from the observed information", printed)))
  # summary() and the forest plot report those standard errors too (the
  # glm's own, which treat the weighted states as data, are too small), and
  # the glm's call is short: do.call() used to put the states and the
  # weights in it, and summary() of the glm printed tens of thousands of lines
  g <- fit$survival_fit_all$glm_fit
  se <- sqrt(diag(g$refit_info$vcov))
  expect_true(all(se > sqrt(diag(vcov(g)))))
  invisible(capture.output(s <- summary(fit$survival_fit_all)))
  expect_equal(s$glm_summary$coefficients[, "Std. Error"], se)
  expect_equal(sqrt(diag(s$glm_summary$cov.unscaled)), se)
  or <- plot(fit$survival_fit_all)$data
  or <- or[or$model != "Survival model: hazard ratio", ]
  expect_equal(unname(log(or$upper / or$estimate) / stats::qnorm(0.975)), unname(se[-1]))
  expect_lt(length(capture.output(print(g$call))), 5)
  expect_lt(length(capture.output(print(summary(g)))), 60)
  # biomarkers that do not depend on the event type carry no information on
  # it: the censored subjects then add nothing, and Louis' standard errors are
  # those of the fit to the events
  fit_noD <- suppressWarnings(fitBJM(ds, pbc3, Surv(years, status3) ~ age + sex,
                                     serBilir ~ year + age + years, ~ 1 | id, "year",
                                     form_conditional_cr = status4 ~ years + age + sex))
  sf <- survivalSub(ds, Surv(years, status3) ~ age + sex, status4 ~ years + age + sex)
  expect_equal(coef(fit_noD$survival_fit_all$glm_fit), coef(sf$glm_fit), tolerance = 1e-5)
  expect_equal(sqrt(diag(fit_noD$survival_fit_all$glm_fit$refit_info$vcov)), sqrt(diag(vcov(sf$glm_fit))),
               tolerance = 1e-5)
  history <- pbc3[pbc3$id %in% c(2, 7) & pbc3$year <= 3, ]
  history$years <- NA
  history$status4 <- NA
  r <- predictRisk(history, fit$long_fit_all, fit$survival_fit_all, 3, 3, "year", NULL, NULL, 10, 10)
  expect_true(all(r$risk_prob_1 > 0 & r$risk_prob_1 < 1))
  expect_true(all(r$risk_prob_2 > 0 & r$risk_prob_2 < 1))
  expect_true(is.finite(observedLongLogLik(fit, ds, pbc3, "year", n_grid = 10)))
})

test_that("the refit event-type model keeps the basis its coefficients were estimated in", {
  skip_on_cran()
  data(pbc3, envir = environment())
  ds <- pbc3[!duplicated(pbc3$id), ]
  fx <- serBilir ~ year + age + I(exp(-years / 5)) + status4
  fit_cr <- function(form_cr, ...) {
    suppressWarnings(fitBJM(ds, pbc3, Surv(years, status3) ~ age + sex, fx, ~ year | id, "year",
                            form_conditional_cr = form_cr, ...))
  }
  history <- pbc3[pbc3$id == 2 & pbc3$year <= 5, ]
  risks <- function(fit) {
    unlist(predict(fit, newdata = history, prediction_time = 5, horizon = 3)[c("risk_prob_1", "risk_prob_2")])
  }
  # scale(age) is age reparametrized: the same fit, and the same predictions.
  # The EM estimated the coefficients on the starting glm's design, but its
  # refit glm recomputed scale()'s centre and scale from the weighted
  # states, and prediction used those with the same coefficients (the
  # transplantation risk was a third lower)
  em <- fit_cr(status4 ~ years + age + sex)
  em_scaled <- fit_cr(status4 ~ years + scale(age) + sex)
  # (up to the EM's convergence: SQUAREM's steps depend on the parametrization)
  expect_equal(em_scaled$loglik, em$loglik, tolerance = 1e-8)
  expect_equal(risks(em_scaled), risks(em), tolerance = 1e-4)
  # a spline of the event time keeps the knots of the fit to the events
  cr_ns <- status4 ~ splines::ns(years, df = 2) + age + sex
  predvars <- attr(stats::terms(survivalSub(ds, Surv(years, status3) ~ age + sex, cr_ns)$glm_fit), "predvars")
  expect_identical(attr(stats::terms(fit_cr(cr_ns)$survival_fit_all$glm_fit), "predvars"), predvars)
  # and so does the stochastic EM on every completed data set: recomputed
  # from each, the basis could differ between the imputations whose
  # coefficients are averaged
  sem <- fit_cr(cr_ns, method = "sem", n_burnin = 1, n_imputations = 2, n_grid = 10, seed = 1)
  for (f in c(sem$survival_fit_all_list, list(sem$survival_fit_all))) {
    expect_identical(attr(stats::terms(f$glm_fit), "predvars"), predvars)
  }
})

test_that("the EM's precomputed state sums equal rowsum_states()", {
  set.seed(3)
  state <- c(5L, 2L, 2L, 7L, 5L, 1L)
  x <- matrix(rnorm(12), 6)
  P <- state_sum_matrix(state, 8)
  expect_equal(state_sums(x, P), rowsum_states(x, state, 8))
  expect_equal(state_sums(x[, 1], P), rowsum_states(x[, 1], state, 8))
  expect_equal(state_sums(numeric(0), state_sum_matrix(integer(0), 3)), matrix(0, 3, 1))
})

test_that("the EM's non-convergence warning points at a nearly singular covariance", {
  expect_warning(em_not_converged_warning(10, diag(2)),
                 "did not converge in 10 iterations \\(max_iter\\); the last fit is returned\\.$")
  expect_warning(em_not_converged_warning(10, matrix(2)), "returned\\.$")
  expect_warning(em_not_converged_warning(10, diag(c(1, 1e-6))), "nearly singular")
  # a correlation of 0.998 between equal variances: condition number 999
  D <- matrix(c(1, 0.998, 0.998, 1), 2)
  expect_lt(kappa(D, exact = TRUE), 1e4)
  expect_warning(em_not_converged_warning(10, D), "nearly singular")
})

test_that("fitBJM() asks for a 0/1 event type, known for every subject with an event", {
  data(pbc3, envir = environment())
  d <- pbc3
  d$cause <- factor(ifelse(d$status4 == 1, "transplant", "death"))
  fit_with <- function(d, form_cr) {
    fitBJM(data_survival = d[!duplicated(d$id), ], data_fit_all = d,
           form_marginal_surv = Surv(years, status3) ~ age + sex, form_conditional_cr = form_cr,
           long_sub_fixed = list(serBilir ~ year + age + sex + years), long_sub_random = list(~ year | id),
           time_variable = "year")
  }
  # both used to fail with "The starting random-effects covariance is not
  # positive definite": the fit sets a censored subject's event type to 0 or 1
  expect_error(fit_with(d, cause ~ years + age + sex),
               "It is a factor with levels death, transplant \\(fitBJM\\(\\) sets a censored subject's event type")
  d$status4[d$id %in% c(4, 5)] <- NA
  expect_error(fit_with(d, status4 ~ years + age + sex),
               "The event type `status4` is missing for 2 subject\\(s\\) with an observed event")
})
