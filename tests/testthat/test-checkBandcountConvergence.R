# Exercises checkBandcountConvergence(), the lightweight "compare base vs.
# scaled bandcount" diagnostic added as an alternative to purely manual
# bandcount1/bandcount2/bandcount3 tuning.

test_that("checkBandcountConvergence rejects a predict_fun that is not predict/predictRisk/predictLongitudinal", {
  f <- setup_dp_fixture()

  expect_error(
    checkBandcountConvergence(predictPlot, f$data_predict_all, f$long_fit_all, f$survival_fit_all,
                               prediction_time = 5, horizon = 1, time_variable = "year",
                               f$survival_variable_all, f$survival_trans_function,
                               bandcount_args = list(bandcount1 = 10)),
    "must be .predict. \\(with a fitBJM\\(\\) fit\\), .predictRisk. or .predictLongitudinal."
  )
})

test_that("checkBandcountConvergence rejects an empty/unnamed bandcount_args", {
  f <- setup_dp_fixture()

  expect_error(
    checkBandcountConvergence(predictRisk, f$data_predict_all, f$long_fit_all, f$survival_fit_all,
                               prediction_time = 5, horizon = 1, time_variable = "year",
                               f$survival_variable_all, f$survival_trans_function,
                               bandcount_args = list()),
    "non-empty named list"
  )
})

test_that("checkBandcountConvergence rejects a bandcount_args name that isn't a bandcount argument of predict_fun", {
  f <- setup_dp_fixture()

  expect_error(
    checkBandcountConvergence(predictRisk, f$data_predict_all, f$long_fit_all, f$survival_fit_all,
                               prediction_time = 5, horizon = 1, time_variable = "year",
                               f$survival_variable_all, f$survival_trans_function,
                               bandcount_args = list(bandcount3 = 50)),
    "not bandcount argument"
  )
})

test_that("checkBandcountConvergence rejects multiplier <= 1", {
  f <- setup_dp_fixture()

  expect_error(
    checkBandcountConvergence(predictRisk, f$data_predict_all, f$long_fit_all, f$survival_fit_all,
                               prediction_time = 5, horizon = 1, time_variable = "year",
                               f$survival_variable_all, f$survival_trans_function,
                               bandcount_args = list(bandcount1 = 10, bandcount2 = 20), multiplier = 1),
    "`multiplier` must be greater than 1"
  )
})

test_that("checkBandcountConvergence runs predictRisk at base and scaled bandcount1/bandcount2 and compares risk_prob_1/2", {
  f <- setup_dp_fixture()

  check <- checkBandcountConvergence(
    predictRisk, f$data_predict_all, f$long_fit_all, f$survival_fit_all,
    prediction_time = 5, horizon = 1, time_variable = "year",
    f$survival_variable_all, f$survival_trans_function,
    bandcount_args = list(bandcount1 = 10, bandcount2 = 20)
  )

  expect_s3_class(check, "checkBandcountConvergence.BJM")
  expect_equal(check$base_bandcount, list(bandcount1 = 10, bandcount2 = 20))
  expect_equal(check$scaled_bandcount, list(bandcount1 = 20, bandcount2 = 40))
  expect_true(all(c("risk_prob_1", "risk_prob_2") %in% names(check$by_field)))
  expect_true(is.numeric(check$max_rel_diff))
  expect_true(is.logical(check$converged))
  expect_output(print(check), "Bandcount convergence check")
})

test_that("checkBandcountConvergence can isolate a single bandcount argument, holding the other fixed via ...", {
  f <- setup_dp_fixture()

  check <- checkBandcountConvergence(
    predictRisk, f$data_predict_all, f$long_fit_all, f$survival_fit_all,
    prediction_time = 5, horizon = 1, time_variable = "year",
    f$survival_variable_all, f$survival_trans_function,
    bandcount1 = 10,
    bandcount_args = list(bandcount2 = 20)
  )

  expect_equal(check$base_bandcount, list(bandcount2 = 20))
  expect_equal(check$scaled_bandcount, list(bandcount2 = 40))
})

test_that("checkBandcountConvergence works with predictLongitudinal (single bio_i), comparing Y_predict but not the bandcount3-sized Y_density/Y_all grid", {
  f <- setup_dp_fixture()

  check <- checkBandcountConvergence(
    predictLongitudinal, bio_i = 1, f$data_predict_all, f$long_fit_all, f$survival_fit_all,
    prediction_time = 5, horizon = 1, time_variable = "year",
    f$survival_variable_all, f$survival_trans_function,
    bandcount2 = 20,
    bandcount_args = list(bandcount3 = 50)
  )

  expect_equal(check$base_bandcount, list(bandcount3 = 50))
  expect_equal(check$scaled_bandcount, list(bandcount3 = 100))
  expect_true("Y_predict" %in% names(check$by_field))
  expect_false("Y_all" %in% names(check$by_field))
  expect_false("Y_density" %in% names(check$by_field))
})

test_that("checkBandcountConvergence rejects predictLongitudinal when bio_i names more than one biomarker", {
  f <- setup_dp_fixture()

  expect_error(
    checkBandcountConvergence(
      predictLongitudinal, bio_i = NULL, f$data_predict_all, f$long_fit_all, f$survival_fit_all,
      prediction_time = 5, horizon = 1, time_variable = "year",
      f$survival_variable_all, f$survival_trans_function,
      bandcount2 = 20,
      bandcount_args = list(bandcount3 = 50)
    ),
    "only supports checking one biomarker"
  )
})

test_that("checkBandcountConvergence checks predict() on a fitBJM fit", {
  skip_on_cran()
  data(pbc3, envir = environment())
  fit <- suppressWarnings(fitBJM(pbc3[!duplicated(pbc3$id), ], pbc3, Surv(years, status3) ~ age + sex,
                                 serBilir ~ year + age + I(exp(-years / 5)), ~ year | id, "year"))
  history <- pbc3[pbc3$id == 2 & pbc3$year <= 3, ]
  check <- checkBandcountConvergence(predict, fit, newdata = history, prediction_time = 3, horizon = 3,
                                     bandcount_args = list(bandcount1 = 10, bandcount2 = 20))
  expect_s3_class(check, "checkBandcountConvergence.BJM")
  expect_equal(check$base_result$risk_prob_1,
               predict(fit, newdata = history, prediction_time = 3, horizon = 3,
                       bandcount1 = 10, bandcount2 = 20)$risk_prob_1)
  expect_equal(check$scaled_result$risk_prob_1,
               predict(fit, newdata = history, prediction_time = 3, horizon = 3,
                       bandcount1 = 20, bandcount2 = 40)$risk_prob_1)
  # the same as the check on the sub-models
  sub <- checkBandcountConvergence(predictRisk, history, fit$long_fit_all, fit$survival_fit_all,
                                   prediction_time = 3, horizon = 3, time_variable = "year",
                                   survival_variable_all = NULL, survival_trans_function = NULL,
                                   bandcount_args = list(bandcount1 = 10, bandcount2 = 20))
  expect_equal(check$by_field, sub$by_field)
  # the fit may also be named, as predict()'s `object`
  named <- checkBandcountConvergence(predict, newdata = history, object = fit, prediction_time = 3, horizon = 3,
                                     bandcount_args = list(bandcount1 = 10, bandcount2 = 20))
  expect_equal(named$by_field, check$by_field)

  # type = "longitudinal" checks predictLongitudinal()'s bandcounts
  long <- checkBandcountConvergence(predict, fit, newdata = history, prediction_time = 3, horizon = 2,
                                    type = "longitudinal", bio_i = 1, bandcount2 = 20,
                                    bandcount_args = list(bandcount3 = 30))
  expect_true("Y_predict" %in% names(long$by_field))
  expect_error(checkBandcountConvergence(predict, fit, newdata = history, prediction_time = 3, horizon = 3,
                                         bandcount_args = list(bandcount3 = 30)),
               "not bandcount argument\\(s\\) of predict\\(type = \"risk\"\\), i.e. predictRisk\\(\\)")
  expect_error(checkBandcountConvergence(predict, fit, newdata = history, prediction_time = 3, horizon = 3,
                                         type = "event_time_distribution", bandcount_args = list(bandcount1 = 10)),
               "has no bandcounts")
  expect_error(checkBandcountConvergence(predict, fit$long_fit_all, newdata = history, prediction_time = 3,
                                         horizon = 3, bandcount_args = list(bandcount1 = 10)),
               "pass a fitBJM\\(\\) fit next")
})
