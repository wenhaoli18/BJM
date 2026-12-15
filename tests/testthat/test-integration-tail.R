# The survival probability beyond the end of the event-time integration grid
# (integration_upper_bound(), prepare_infinity_grid()). With one year of
# follow-up the extrapolated baseline hazard is so flat that the grid ends at
# its cap, 20 x the follow-up, with up to half of a patient's conditional
# survival probability still beyond it. That probability used to be dropped:
# for patients without history, predictRisk() gave a mean 1-year risk of
# 0.093 against the survival sub-model's own 0.074, and simulateTrajectory()
# drew too few patients event-free.

data(pbc3, envir = environment())
tail_surv <- pbc3[!duplicated(pbc3$id), ]
tail_surv$t1 <- pmin(tail_surv$years, 1)
tail_surv$d1 <- as.numeric(tail_surv$status3 == 1 & tail_surv$years <= 1)
tail_long <- merge(pbc3[pbc3$year <= 1, c("id", "year", "serBilir", "age", "sex")],
                   tail_surv[c("id", "t1", "d1")], by = "id")
tail_fit <- suppressMessages(fitBJM(tail_surv, tail_long, Surv(t1, d1) ~ age + sex,
                                    long_sub_fixed = list(serBilir ~ year + age + sex + I(exp(-t1))),
                                    long_sub_random = list(~ year | id), time_variable = "year"))
tail_history <- tail_long[tail_long$id %in% tail_surv$id[1:12] & tail_long$year == 0,
                          c("id", "year", "serBilir", "age", "sex")]

test_that("the grid's open last cell holds the survival probability beyond the cap", {
  d <- list(tail_history)
  lf <- tail_fit$long_fit_all
  sf <- tail_fit$survival_fit_all
  ### the event-time cap makes the open cell exact: no warning
  expect_no_warning(upper <- integration_upper_bound(d, lf, sf, 1))
  expect_equal(upper, 20)
  grid <- prepare_infinity_grid(d, lf, sf, 1, upper, 20)
  expect_equal(tail(grid$predict.time.infinity.1, 2), c(upper, Inf))
  expect_equal(tail(grid$predict.time.infinity, 1), upper)
  ### every cell together: all the survival probability beyond the start
  S_1 <- c(marginal_survival(d, lf, sf, l_i = 1))
  expect_equal(unname(colSums(grid$S_T_all_infinity)), S_1)
  open <- grid$S_T_all_infinity[nrow(grid$S_T_all_infinity), ]
  expect_gt(max(open / S_1), 0.3)
})

test_that("without history, the risk is the survival sub-model's own", {
  no_history <- transform(tail_history, serBilir = NA_real_)
  first <- no_history[!duplicated(no_history$id), ]
  cx <- tail_fit$survival_fit_all$coxph_fit
  H_1 <- max(survival::basehaz(cx, centered = FALSE)$hazard)
  own <- 1 - exp(-H_1 * exp(predict(cx, newdata = first, type = "lp", reference = "zero")))
  expect_warning(risk <- predict(tail_fit, newdata = no_history, prediction_time = 0, horizon = 1),
                 "no biomarker measurement")
  expect_equal(unname(risk$risk_prob_1), unname(own), tolerance = 1e-8)
  dist <- suppressWarnings(predict(tail_fit, newdata = no_history, prediction_time = 0, horizon = 1,
                                   type = "event_time_distribution"))
  expect_equal(unname(dist$cdf[, 1]), unname(own), tolerance = 1e-8)
})

test_that("the risk does not depend on where the integration grid ends", {
  risk <- function() {
    unname(predict(tail_fit, newdata = tail_history, prediction_time = 0, horizon = 1)$risk_prob_1)
  }
  at_cap <- risk()
  ub <- integration_upper_bound
  local_mocked_bindings(integration_upper_bound = function(...) ub(..., max_multiple = 2000))
  expect_equal(risk(), at_cap, tolerance = 1e-6)
})

test_that("simulateTrajectory() draws event times beyond the grid from the survival sub-model", {
  new <- data.frame(id = "A", year = 0, age = 50, sex = 1, serBilir = NA_real_)
  S <- function(t) {
    c(marginal_survival(list(new), tail_fit$long_fit_all, tail_fit$survival_fit_all, l_i = t))
  }
  n <- 4000
  sims <- simulateTrajectory(new, tail_fit, prediction_time = 0, times = 0, n_sim = n, seed = 1)
  ### event-free through max_event_time, the last follow-up
  expect_equal(mean(sims$event == 0), S(1), tolerance = 4 * sqrt(S(1) * (1 - S(1)) / n) / S(1))

  sims <- simulateTrajectory(new, tail_fit, prediction_time = 0, times = 0, n_sim = n,
                             max_event_time = Inf, seed = 1)
  expect_true(all(sims$event == 1))
  expect_true(all(is.finite(sims$event_time)))
  ### within the grid, at its end (20) and beyond it
  for (t in c(1, 20, 60)) {
    expect_equal(mean(sims$event_time > t), S(t), tolerance = 4 * sqrt(S(t) * (1 - S(t)) / n) / S(t))
  }
})

test_that("without an event-time cap, a grid that ends early says so", {
  surv_fit <- survivalSub(tail_surv, Surv(t1, d1) ~ age + sex, NULL)
  events <- tail_long[tail_long$d1 == 1, ]
  long_fit <- longitudinalSub(list(events), list(serBilir ~ year + age + sex + I(exp(-t1))),
                              list(~ year | id))
  expect_warning(predictRisk(list(transform(tail_history, t1 = NA_real_)), long_fit, surv_fit,
                             prediction_time = 0, horizon = 1, time_variable = "year",
                             survival_variable_all = NULL, survival_trans_function = NULL,
                             bandcount1 = 10, bandcount2 = 20),
                 "no event-time cap")
})
