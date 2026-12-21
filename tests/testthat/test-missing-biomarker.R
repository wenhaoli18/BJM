# A patient without any measurement of one biomarker is predicted from the
# biomarkers they have: the random effects of the unmeasured biomarker are
# integrated out by their joint distribution, which is exactly the model of
# the measured biomarkers alone (the matching block of Sigma_fit).

missing_fixture <- function() {
  data(pbc3, envir = environment())
  ds <- pbc3[!duplicated(pbc3$id), ]
  fixed <- list(serBilir ~ year + age + sex + I(exp(-years / 5)) + I(exp(-years / 5)):year,
                albumin ~ year + age + sex + I(exp(-years / 5)) + I(exp(-years / 5)):year)
  random <- list(~ year | id, ~ year | id)
  events <- pbc3[pbc3$status3 == 1, ]
  fit <- longitudinalSub(list(events, events), fixed, random)
  history <- pbc3[pbc3$id %in% c(2, 6) & pbc3$year <= 4, ]
  history$years <- NA
  history$status4 <- NA
  list(pbc3 = pbc3, ds = ds, fit = fit, history = history,
       surv = survivalSub(ds, Surv(years, status3) ~ age + sex, NULL),
       surv_cr = survivalSub(ds, Surv(years, status3) ~ age + sex, status4 ~ years + age + sex))
}

# the sub-model of biomarker k alone: its formulas, fit and block of Sigma_fit
biomarker_submodel <- function(fit, k) {
  out <- fit
  for (field in c("lfit", "long_sub_fixed", "long_sub_random", "xlevels", "biomarker_type", "thresholds")) {
    if (!is.null(fit[[field]])) out[[field]] <- fit[[field]][k]
  }
  q <- vapply(fit$long_sub_random, function(f)
    ncol(model.matrix(nlme::splitFormula(f, "|")[[1]], data.frame(year = 1))), numeric(1))
  idx <- unlist(split(seq_len(sum(q)), rep(seq_along(q), q))[k])
  out$Sigma_fit <- fit$Sigma_fit[idx, idx, drop = FALSE]
  out
}

test_that("a patient without one biomarker gets the risk of the model of the others", {
  old <- options(BJM.check_complete_case = FALSE)
  on.exit(options(old))
  f <- missing_fixture()
  p6 <- f$history[f$history$id == 6, ]
  no_albumin <- p6
  no_albumin$albumin <- NA
  no_bilirubin <- p6
  no_bilirubin$serBilir <- NA
  for (surv in list(f$surv, f$surv_cr)) {
    risk <- function(d, fit) predictRisk(d, fit, surv, 4, 2, "year", list(), list(), 10, 20)
    expect_no_warning(a <- risk(no_albumin, f$fit))
    b <- risk(p6, biomarker_submodel(f$fit, 1))
    expect_equal(a$risk_prob_1, b$risk_prob_1, tolerance = 1e-12)
    expect_equal(a$risk_prob_2, b$risk_prob_2, tolerance = 1e-12)
    a <- risk(no_bilirubin, f$fit)
    b <- risk(p6, biomarker_submodel(f$fit, 2))
    expect_equal(a$risk_prob_1, b$risk_prob_1, tolerance = 1e-12)
  }
  # with one data frame per biomarker, the patient may have no row at all
  a <- predictRisk(list(p6, p6[0, ]), f$fit, f$surv, 4, 2, "year", list(), list(), 10, 20)
  b <- predictRisk(p6, biomarker_submodel(f$fit, 1), f$surv, 4, 2, "year", list(), list(), 10, 20)
  expect_equal(a$risk_prob_1, b$risk_prob_1, tolerance = 1e-12)
  # alongside other patients, and in the event-time distribution too
  both <- f$history
  both$albumin[both$id == 6] <- NA
  out <- predictRisk(both, f$fit, f$surv, 4, 2, "year", list(), list(), 10, 20)
  expect_named(out$risk_prob_1, c("2", "6"))
  expect_true(all(out$risk_prob_1 > 0 & out$risk_prob_1 < 1))
  a <- predictEventTime(no_albumin, f$fit, f$surv, 4, c(1, 3), "year", n_grid = 40, n_tail = 20)
  b <- predictEventTime(p6, biomarker_submodel(f$fit, 1), f$surv, 4, c(1, 3), "year", n_grid = 40,
                        n_tail = 20)
  expect_equal(a$cdf, b$cdf, tolerance = 1e-12)
})

test_that("a patient without some biomarker is still reported without a row of the first data frame", {
  old <- options(BJM.check_complete_case = FALSE)
  on.exit(options(old))
  f <- missing_fixture()
  # patient 6 has rows only in the second biomarker's data: the survival
  # covariates are read from the first
  d <- list(f$history[f$history$id == 2, ], f$history)
  expect_warning(out <- predictRisk(d, f$fit, f$surv, 4, 2, "year", list(), list(), 10, 20),
                 "Patient\\(s\\) 6 have no row in data_predict_all\\[\\[1\\]\\]")
  expect_named(out$risk_prob_1, "2")
})

test_that("drop_missing_longitudinal() keeps one row of a missing biomarker, and is idempotent", {
  f <- missing_fixture()
  d <- f$history
  d$albumin[d$id == 6] <- NA
  d$serBilir[d$id == 2][2] <- NA                      # one missing value: just dropped
  d$age[d$id == 6 & d$year == max(d$year[d$id == 6])] <- NA
  out <- drop_missing_longitudinal(list(d, d), f$fit, c("years", "status4"), list())
  # the serBilir rows: every complete one
  expect_equal(nrow(out[[1]]), sum(!is.na(d$serBilir) & !is.na(d$age)))
  # the albumin rows of patient 6: one, their last with complete covariates,
  # with the biomarker missing
  kept <- out[[2]][out[[2]]$id == 6, ]
  expect_equal(nrow(kept), 1)
  expect_true(is.na(kept$albumin))
  expect_equal(kept$year, max(d$year[d$id == 6 & !is.na(d$age)]))
  # rows stay in order, and a second pass changes nothing
  expect_equal(drop_missing_longitudinal(out, f$fit, c("years", "status4"), list()), out)
  # a missing response column is an error, not a missing biomarker
  expect_error(drop_missing_longitudinal(list(d, d[setdiff(names(d), "albumin")]), f$fit,
                                         c("years", "status4"), list()),
               "has no column `albumin`")
})

test_that("predictLongitudinal() predicts a biomarker the patient has no measurement of", {
  old <- options(BJM.check_complete_case = FALSE)
  on.exit(options(old))
  f <- missing_fixture()
  p6 <- f$history[f$history$id == 6, ]
  no_albumin <- p6
  no_albumin$albumin <- NA
  # the other biomarker: as from its own model
  a <- predictLongitudinal(1, no_albumin, f$fit, f$surv, 4, 2, "year", list(), list(),
                           bandcount2 = 20, bandcount3 = 40)
  b <- predictLongitudinal(1, p6, biomarker_submodel(f$fit, 1), f$surv, 4, 2, "year", list(), list(),
                           bandcount2 = 20, bandcount3 = 40)
  expect_equal(a$Y_predict, b$Y_predict, tolerance = 1e-10)
  expect_equal(a$Y_density, b$Y_density, tolerance = 1e-10)
  # the missing biomarker itself: a proper density, the joint normal of the
  # serBilir measurements and the predicted albumin, given the event time
  a <- predictLongitudinal(2, no_albumin, f$fit, f$surv, 4, 2, "year", list(), list(),
                           bandcount2 = 20, bandcount3 = 40)
  expect_true(is.finite(a$Y_predict))
  expect_equal(sum(a$Y_density) * diff(a$Y_all[1:2]), 1, tolerance = 1e-3)
  y_new <- c(3.1, 3.6)
  l <- c(5, 9)
  dens <- conditionalYTBio(y_new, 6, 2, list(no_albumin, no_albumin), f$fit, l, "years", "year",
                           list(), list())[[1]]
  rows <- no_albumin
  rows$albumin <- y_new[1]
  rows$year[nrow(rows)] <- 6
  mu_1 <- fixed_mean_grid(p6, f$fit$lfit[[1]], f$fit$xlevels[[1]], l, "years", list(), list())
  mu_2 <- fixed_mean_grid(rows[nrow(rows), ], f$fit$lfit[[2]], f$fit$xlevels[[2]], l, "years", list(),
                          list())
  Z <- as.matrix(Matrix::bdiag(cbind(1, p6$year), cbind(1, 6)))
  V <- Z %*% f$fit$Sigma_fit %*% t(Z) +
    diag(c(rep(f$fit$lfit[[1]]$sigma^2, nrow(p6)), f$fit$lfit[[2]]$sigma^2))
  for (k in seq_along(l)) {
    for (j in seq_along(y_new)) {
      expect_equal(dens[[j]][k, 1], mvtnorm::dmvnorm(c(p6$serBilir, y_new[j]), c(mu_1[, k], mu_2[, k]), V,
                                                     log = TRUE), tolerance = 1e-10)
    }
  }
  # without any measurement: the covariates alone (with a warning)
  none <- no_albumin
  none$serBilir <- NA
  expect_warning(a <- predictLongitudinal(1, none, f$fit, f$surv, 4, 2, "year", list(), list(),
                                          bandcount2 = 20, bandcount3 = 40),
                 "their prediction uses their covariates alone")
  b <- suppressWarnings(predictLongitudinal(1, none, biomarker_submodel(f$fit, 1), f$surv, 4, 2, "year",
                                            list(), list(), bandcount2 = 20, bandcount3 = 40))
  expect_equal(a$Y_predict, b$Y_predict, tolerance = 1e-10)
})

test_that("the copula densities use the biomarkers a patient has", {
  skip_on_cran()
  skip_if_not_installed("ordinal")
  old <- options(BJM.check_complete_case = FALSE)
  on.exit(options(old))
  f <- missing_fixture()
  pb <- f$pbc3
  pb$albumin_cat <- cut(pb$albumin, stats::quantile(pb$albumin, c(0, 1 / 3, 2 / 3, 1), na.rm = TRUE),
                        include.lowest = TRUE, labels = c("low", "mid", "high"), ordered_result = TRUE)
  events <- pb[pb$status3 == 1, ]
  fit <- suppressWarnings(longitudinalSub(
    list(events, events),
    list(serBilir ~ year + age + sex + I(exp(-years / 5)) + I(exp(-years / 5)):year,
         albumin_cat ~ year + age + sex + I(exp(-years / 5))),
    list(~ year | id, ~ 1 | id)))
  p6 <- pb[pb$id == 6 & pb$year <= 4, ]
  p6$years <- NA
  p6$status4 <- NA
  no_ordinal <- p6
  no_ordinal$albumin_cat <- NA
  no_continuous <- p6
  no_continuous$serBilir <- NA
  risk <- function(d, fit) predictRisk(d, fit, f$surv_cr, 4, 2, "year", list(), list(), 10, 20)
  a <- risk(no_ordinal, fit)
  b <- risk(p6, biomarker_submodel(fit, 1))
  expect_equal(a$risk_prob_1, b$risk_prob_1, tolerance = 1e-10)
  expect_equal(a$risk_prob_2, b$risk_prob_2, tolerance = 1e-10)
  a <- risk(no_continuous, fit)
  b <- risk(p6, biomarker_submodel(fit, 2))
  expect_equal(a$risk_prob_1, b$risk_prob_1, tolerance = 1e-10)
  # the ordinal biomarker, predicted for a patient without the continuous one
  a <- predictLongitudinal(2, no_continuous, fit, f$surv_cr, 4, 2, "year", list(), list(), bandcount2 = 20)
  b <- predictLongitudinal(1, p6, biomarker_submodel(fit, 2), f$surv_cr, 4, 2, "year", list(), list(),
                           bandcount2 = 20)
  expect_equal(a$Y_density, b$Y_density, tolerance = 1e-10)
  # and for a patient without it
  a <- predictLongitudinal(2, no_ordinal, fit, f$surv_cr, 4, 2, "year", list(), list(), bandcount2 = 20)
  expect_equal(sum(a$Y_density), 1, tolerance = 1e-8)
})

test_that("the event-time draws and observedLongLogLik() use the biomarkers a subject has", {
  old <- options(BJM.check_complete_case = FALSE)
  on.exit(options(old))
  f <- missing_fixture()
  sub1 <- biomarker_submodel(f$fit, 1)
  # a censored subject without albumin
  id <- f$ds$id[f$ds$status3 == 0][1]
  rows <- f$pbc3[f$pbc3$id == id, ]
  no_albumin <- rows
  no_albumin$albumin <- NA
  bounds <- data.frame(id = as.character(id), L = rows$years[1], R = Inf)
  set.seed(1)
  a <- imputeEventTime(list(no_albumin, no_albumin), f$fit, f$surv, bounds, "year", n_grid = 15,
                       n_draws = 20)
  set.seed(1)
  b <- imputeEventTime(list(rows), sub1, f$surv, bounds, "year", n_grid = 15, n_draws = 20)
  expect_equal(a, b)
  # its contribution to the log-likelihood (it used to be left out)
  ll <- function(fit, data) {
    observedLongLogLik(list(long_fit_all = fit, survival_fit_all = f$surv), f$ds[f$ds$id == id, ], data,
                       "year", n_grid = 15)
  }
  expect_equal(ll(f$fit, list(no_albumin, no_albumin)), ll(sub1, list(rows)), tolerance = 1e-10)
  expect_true(ll(sub1, list(rows)) != 0)
})

test_that("a missing survival covariate gives NA with a warning that says so", {
  old <- options(BJM.check_complete_case = FALSE)
  on.exit(options(old))
  f <- missing_fixture()
  ref <- predictRisk(f$history, f$fit, f$surv, 4, 2, "year", list(), list(), 10, 20)
  h <- f$history
  h$age[h$id == 6] <- NA
  # age is a covariate of the biomarkers too, so patient 6 is left without a
  # usable measurement; they used to be reported as "predicted from the
  # survival sub-model alone" and then got NA without explanation
  expect_warning(risk <- predictRisk(h, f$fit, f$surv, 4, 2, "year", list(), list(), 10, 20),
                 "Patient\\(s\\) 6 have a missing value of a covariate of the survival sub-model \\(age\\)")
  expect_true(is.na(risk$risk_prob_1[["6"]]))
  # (the integration grid is shared by the patients, hence not exactly equal)
  expect_equal(risk$risk_prob_1[["2"]], ref$risk_prob_1[["2"]], tolerance = 1e-3)
  expect_warning(et <- predictEventTime(h, f$fit, f$surv, 4, 2, "year", list(), list(), n_grid = 20),
                 "missing value of a covariate")
  expect_true(all(is.na(et$cdf["6", ])) && all(is.na(et$quantile["6", ])))
  # nor is their biomarker said to be predicted from their covariates
  msgs <- character(0)
  withCallingHandlers(
    predictLongitudinal(1, h, f$fit, f$surv, 4, 2, "year", list(), list(), bandcount2 = 20, bandcount3 = 40),
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("Patient\\(s\\) 6 have a missing value of a covariate of the survival sub-model", msgs)))
  expect_false(any(grepl("covariates alone", msgs)))
})

test_that("a column missing from the prediction data is named in the error", {
  f <- missing_fixture()
  expect_error(predictRisk(f$history[names(f$history) != "sex"], f$fit, f$surv, 4, 2, "year", list(), list(),
                           10, 20),
               "not found in `data_predict_all\\[\\[1\\]\\]`: sex")
  surv_ascites <- survivalSub(f$ds, Surv(years, status3) ~ age + sex + ascites, NULL)
  expect_error(predictRisk(f$history[names(f$history) != "ascites"], f$fit, surv_ascites, 4, 2, "year",
                           list(), list(), 10, 20),
               "survival sub-model.*not found.*ascites")
})
