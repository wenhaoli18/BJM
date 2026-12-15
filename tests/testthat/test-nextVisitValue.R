# nextVisitValue(): value of a future measurement in the backward joint model

setup_nvv_fixture <- function() {
  data(pbc3, envir = environment())
  survival_fit_all <- survivalSub(pbc3[!duplicated(pbc3$id), ],
                                  Surv(years, status3) ~ age + sex, NULL)
  long_fit_all <- longitudinalSub(
    pbc3[pbc3$status3 == 1, ],
    list("long1" = serBilir ~ year + age + sex + years + years * year,
         "long2" = albumin ~ year + age + sex + years + years * year),
    list("long1" = ~ year | id, "long2" = ~ year | id))
  history <- pbc3[pbc3$id %in% c(2, 4, 5) & pbc3$year <= 3, ]
  history$years <- NA
  list(survival_fit_all = survival_fit_all, long_fit_all = long_fit_all, history = history,
       survival_variable_all = list("Tyears1", "Tyears2", "Tyears3", "Tyears4"),
       survival_trans_function = list(function(x) abs(x - 1), function(x) abs(x - 3),
                                      function(x) abs(x - 5), function(x) abs(x - 7)))
}

nvv_call <- function(fx, ...) {
  nextVisitValue(fx$history, fx$long_fit_all, fx$survival_fit_all, prediction_time = 3,
                 time_variable = "year", survival_variable_all = fx$survival_variable_all,
                 survival_trans_function = fx$survival_trans_function, ...)
}

test_that("nextVisitValue() returns one ranked row per patient and candidate", {
  fx <- setup_nvv_fixture()
  vv <- nvv_call(fx, times = c(3.5, 4, 5), threshold = 0.1, cost = c(albumin = 1, serBilir = 3),
                 visit_cost = 2, lambda = 0.001)
  expect_s3_class(vv, "nextVisitValue.BJM")
  expect_named(vv, c("id", "time", "markers", "n_markers", "value", "p_alive", "cost", "net"))
  expect_equal(nrow(vv), 3 * 3 * 3)
  expect_setequal(unique(vv$markers), c("serBilir", "albumin", "serBilir+albumin"))
  expect_true(all(vv$value >= 0))
  expect_true(all(vv$p_alive > 0 & vv$p_alive <= 1))
  ### named costs are matched to the biomarkers by name
  expect_equal(vv$cost, 2 + c(serBilir = 3, albumin = 1, "serBilir+albumin" = 4)[vv$markers],
               ignore_attr = TRUE)
  expect_equal(vv$net, vv$value - 0.001 * vv$cost)
  for (p in unique(vv$id)) expect_false(is.unsorted(-vv$net[vv$id == p]))
  ### p_alive decreases with the candidate time
  d <- vv[vv$id == "4" & vv$markers == "albumin", ]
  d <- d[order(d$time), ]
  expect_false(is.unsorted(-d$p_alive))
  expect_output(print(vv), "Patient 4")
})

test_that("the current risk agrees with predictRisk()", {
  fx <- setup_nvv_fixture()
  vv <- nvv_call(fx, times = 4, horizon = 1.5)
  pr <- predictRisk(fx$history, fx$long_fit_all, fx$survival_fit_all, prediction_time = 3,
                    horizon = 1.5, time_variable = "year",
                    survival_variable_all = fx$survival_variable_all,
                    survival_trans_function = fx$survival_trans_function,
                    bandcount1 = 400, bandcount2 = 400)
  expect_equal(attr(vv, "risk"), pr$risk_prob_1, tolerance = 5e-3)
})

test_that("each simulated measurement updates the risk as predictRisk() with it in the history", {
  fx <- setup_nvv_fixture()
  h <- fx$history[fx$history$id == 4, ]
  set.seed(11)
  r <- nvv_patient(list(h, h), list(h, h), fx$long_fit_all, fx$survival_fit_all, s = 3, times = 4,
                   sets = list(c(1L, 2L), 2L), horizon = 1, decision_times = c(4, 4.5),
                   criterion = "evsi", threshold = 0.2, n_grid = 400,
                   draws = list(U = c(0.2, 0.7), Z = matrix(stats::rnorm(4), 2, 2)),
                   survival_variable = "years", time_variable = "year",
                   survival_variable_all = fx$survival_variable_all,
                   survival_trans_function = fx$survival_trans_function, keep_draws = TRUE)
  for (cand in r$draws) {
    for (m in 1:2) {
      aug <- list(h, h)
      for (j in seq_along(cand$set)) {
        k <- cand$set[j]
        row <- h[nrow(h), ]
        row$year <- cand$time
        row[[c("serBilir", "albumin")[k]]] <- cand$ytil[m, j]
        aug[[k]] <- rbind(aug[[k]], row)
      }
      for (ti in seq_along(cand$taus)) {
        pr <- predictRisk(aug, fx$long_fit_all, fx$survival_fit_all,
                          prediction_time = cand$taus[ti], horizon = 1, time_variable = "year",
                          survival_variable_all = fx$survival_variable_all,
                          survival_trans_function = fx$survival_trans_function,
                          bandcount1 = 400, bandcount2 = 400)
        expect_equal(cand$risks[m, ti], unname(pr$risk_prob_1), tolerance = 2e-3)
      }
    }
  }
})

test_that("nextVisitValue() is reproducible and leaves the RNG state alone", {
  fx <- setup_nvv_fixture()
  set.seed(5)
  before <- .Random.seed
  a <- nvv_call(fx, times = c(3.5, 4.5), criterion = "var", n_draws = 50)
  expect_identical(.Random.seed, before)
  b <- nvv_call(fx, times = c(3.5, 4.5), criterion = "var", n_draws = 50)
  expect_identical(a, b)
  c2 <- nvv_call(fx, times = c(3.5, 4.5), criterion = "var", n_draws = 50, seed = 2)
  expect_false(identical(a$value, c2$value))
})

test_that("criteria and sets", {
  fx <- setup_nvv_fixture()
  for (crit in c("evsi", "var", "entropy")) {
    vv <- nvv_call(fx, times = 4, criterion = crit, sets = list("serBilir", c("albumin", "serBilir")))
    expect_setequal(unique(vv$markers), c("serBilir", "serBilir+albumin"))
    expect_true(all(vv$value >= 0))
  }
  ### the variance criterion: measuring bilirubin informs the risk of these
  ### patients, more for the one at high risk than the one at very low risk
  vv <- nvv_call(fx, times = 4, criterion = "var", sets = list(1))
  expect_true(all(vv$value > 0))
  expect_gt(vv$value[vv$id == "4"], vv$value[vv$id == "2"])
})

test_that("a patient without measurements is scored from the survival sub-model", {
  fx <- setup_nvv_fixture()
  new_patient <- data.frame(id = "new", year = 0, age = 50, sex = 1, serBilir = NA,
                            albumin = NA, years = NA)
  expect_warning(
    vv <- nextVisitValue(new_patient, fx$long_fit_all, fx$survival_fit_all, prediction_time = 0,
                   times = c(0.5, 1), time_variable = "year",
                   survival_variable_all = fx$survival_variable_all,
                   survival_trans_function = fx$survival_trans_function, criterion = "var"),
    "no biomarker measurement")
  expect_equal(nrow(vv), 2 * 3)
  expect_true(all(vv$value > 0))
})

test_that("nextVisitValue() checks its arguments", {
  fx <- setup_nvv_fixture()
  expect_error(nvv_call(fx, times = 2), "after prediction_time")
  expect_error(nvv_call(fx, times = 4, sets = list("ascites")), "must name biomarkers")
  expect_error(nvv_call(fx, times = 4, cost = c(1, 2, 3)), "length 1 or 2")
  expect_error(nvv_call(fx, times = 4, cost = c(albumin = 1)), "every biomarker")
  expect_error(nvv_call(fx, times = 4, threshold = 1), "threshold")
  expect_error(nvv_call(fx, times = 4, lambda = -1), "lambda")
  cr_fit <- survivalSub(pbc3[!duplicated(pbc3$id), ], Surv(years, status3) ~ age + sex,
                        status4 ~ years + age + sex)
  expect_error(nextVisitValue(fx$history, fx$long_fit_all, cr_fit, prediction_time = 3, times = 4,
                              time_variable = "year", survival_variable_all = fx$survival_variable_all,
                              survival_trans_function = fx$survival_trans_function),
               "competing risks")
})

test_that("nextVisitValue() takes a fitBJM fit", {
  skip_on_cran()
  data(pbc3, envir = environment())
  fit <- fitBJM(pbc3[!duplicated(pbc3$id), ], pbc3, Surv(years, status3) ~ age + sex,
                long_sub_fixed = list(serBilir ~ year + age + sex + I(exp(-years / 5)),
                                      albumin ~ year + age + sex + I(exp(-years / 5))),
                long_sub_random = list(~ year | id, ~ year | id), time_variable = "year")
  history <- pbc3[pbc3$id %in% c(2, 5) & pbc3$year <= 3, ]
  vv <- nextVisitValue(history, fit, prediction_time = 3, times = c(3.5, 4), horizon = 1)
  expect_equal(nrow(vv), 2 * 2 * 3)
  pr <- predict(fit, newdata = history, prediction_time = 3, horizon = 1)
  expect_equal(attr(vv, "risk"), pr$risk_prob_1, tolerance = 5e-3)
})
