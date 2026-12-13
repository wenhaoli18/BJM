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

test_that("fitImputedBJM imputes censored event times beyond censoring and uses everyone", {
  skip_on_cran()
  d <- sim_right_censored()
  # 80 subjects is too few for the Sigma_fit EM to meet its tolerance
  fit <- suppressWarnings(fitImputedBJM(d$surv, d$long, Surv(Tobs, status) ~ x,
                                        y ~ year + I(exp(-Tobs / 3)) + x, ~ year | id, "year",
                                        method = "sem", n_burnin = 2, n_imputations = 2, n_thin = 1,
                                        n_grid = 15, seed = 1))
  expect_s3_class(fit, "fitImputedBJM")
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

test_that("fitImputedBJM draws the event type of censored subjects under competing risks", {
  skip_on_cran()
  data(pbc3, envir = environment())
  ds <- pbc3[!duplicated(pbc3$id), ]
  fit <- suppressWarnings(fitImputedBJM(
    ds, pbc3, Surv(years, status3) ~ age + sex,
    serBilir ~ year + age + I(exp(-years / 5)) + status4 + status4:I(exp(-years / 5)),
    ~ year | id, "year", form_conditional_cr = status4 ~ years + age + sex,
    method = "sem", n_burnin = 1, n_imputations = 2, n_thin = 1, n_grid = 10, seed = 2))
  cens <- ds[ds$status3 == 0, ]
  expect_true(all(fit$imputed_T > cens$years))
  expect_true(all(fit$imputed_D %in% c(0, 1)))
  expect_equal(dim(fit$imputed_D), c(nrow(cens), 2))
  ll <- observedLongLogLik(fit, ds, pbc3, "year", n_grid = 10)
  expect_true(is.finite(ll))
})

test_that("fitImputedBJM rejects interval-censored outcomes and data without censoring", {
  d <- sim_right_censored(n = 40)
  expect_error(fitImputedBJM(d$surv[d$surv$status == 1, ], d$long[d$long$status == 1, ],
                             Surv(Tobs, status) ~ x, y ~ year + Tobs, ~ year | id, "year"),
               "No censored subjects")
  d$surv$R <- ifelse(d$surv$status == 1, d$surv$Tobs, NA)
  expect_error(fitImputedBJM(d$surv, d$long, Surv(Tobs, R, type = "interval2") ~ x,
                             y ~ year + Tobs, ~ year | id, "year"),
               "fitIntervalBJM")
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
  expect_warning(call_predict(), "fitImputedBJM")
  expect_no_warning(call_predict())
})

test_that("fitImputedBJM refits the event-type model on the draws and accepts a survival fit", {
  skip_on_cran()
  data(pbc3, envir = environment())
  ds <- pbc3[!duplicated(pbc3$id), ]
  sf <- survivalSub(ds, Surv(years, status3) ~ age + sex, status4 ~ years + age + sex)
  fit <- suppressWarnings(fitImputedBJM(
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
})

test_that("fitImputedBJM handles an ordinal biomarker", {
  skip_on_cran()
  skip_if_not_installed("ordinal")
  data(pbc3, envir = environment())
  ds <- pbc3[!duplicated(pbc3$id), ]
  pbc3$hep <- factor(pbc3$hepatomegaly, ordered = TRUE)
  # the default method = "em" needs continuous biomarkers: falls back to "sem"
  expect_message(fit <- suppressWarnings(fitImputedBJM(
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

test_that("fitImputedBJM(method = 'em') is the ML fit when every censored subject is censored at the cap", {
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
  fit <- suppressWarnings(fitImputedBJM(d$surv, d$long, Surv(Tobs, status) ~ x, f, ~ 1 | id, "year"))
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

test_that("fitImputedBJM(method = 'em') increases the observed-data likelihood and holds T at the cap", {
  skip_on_cran()
  d <- sim_right_censored(n = 100, seed = 11)
  fit <- suppressWarnings(fitImputedBJM(d$surv, d$long, Surv(Tobs, status) ~ x,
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
  sem <- suppressWarnings(fitImputedBJM(d$surv, d$long, Surv(Tobs, status) ~ x,
                                        y ~ year + I(exp(-Tobs / 3)) + x, ~ 1 | id, "year",
                                        method = "sem", n_burnin = 5, n_imputations = 10, n_grid = 30, seed = 1))
  se <- sqrt(diag(fit$long_fit_all$lfit[[1]]$varFix))
  expect_true(all(abs(fit$long_fit_all$lfit[[1]]$coefficients$fixed -
                        sem$long_fit_all$lfit[[1]]$coefficients$fixed) < se))
  printed <- capture.output(print(fit))
  expect_true(any(grepl("exact EM", printed)))
  expect_true(any(grepl("converged", printed)))
})

test_that("fitImputedBJM(method = 'em') fits competing risks and several biomarkers", {
  skip_on_cran()
  data(pbc3, envir = environment())
  ds <- pbc3[!duplicated(pbc3$id), ]
  fx <- list(serBilir ~ year + age + I(exp(-years / 5)) + status4 + status4:I(exp(-years / 5)),
             albumin ~ year + age + I(exp(-years / 5)) + status4)
  fit <- suppressWarnings(fitImputedBJM(ds, pbc3, Surv(years, status3) ~ age + sex, fx,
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
  history <- pbc3[pbc3$id %in% c(2, 7) & pbc3$year <= 3, ]
  history$years <- NA
  history$status4 <- NA
  r <- predictRisk(history, fit$long_fit_all, fit$survival_fit_all, 3, 3, "year", NULL, NULL, 10, 10)
  expect_true(all(r$risk_prob_1 > 0 & r$risk_prob_1 < 1))
  expect_true(all(r$risk_prob_2 > 0 & r$risk_prob_2 < 1))
  expect_true(is.finite(observedLongLogLik(fit, ds, pbc3, "year", n_grid = 10)))
})
