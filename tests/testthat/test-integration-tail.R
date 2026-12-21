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

# The cells of the integration grids are evaluated at their mean event time
# under the survival sub-model (cell_centers()). With the Breslow baseline,
# the probability of the cell holding the last event time sits at that time,
# while the cell also spans the stretch without events up to the last
# follow-up time; evaluated at its midpoint, the integrals did not converge.
# With the events after year 7 taken as censored, the risk at year 6 was off
# by up to 0.014 however fine the grid.
flat_data <- pbc3
flat_late <- flat_data$years > 7 & flat_data$status3 == 1
flat_data$status3[flat_late] <- 0
flat_surv <- flat_data[!duplicated(flat_data$id), ]
flat_fit <- suppressMessages(fitBJM(flat_surv, flat_data, Surv(years, status3) ~ age + sex,
                                    long_sub_fixed = list(serBilir ~ age + sex + year * I(exp(-years / 5))),
                                    long_sub_random = list(~ year | id), time_variable = "year"))
flat_ids <- head(unique(flat_data$id[flat_data$years > 6]), 12)
flat_history <- flat_data[flat_data$id %in% flat_ids & flat_data$year <= 6,
                          c("id", "year", "serBilir", "age", "sex")]
flat_bh <- survival::basehaz(flat_fit$survival_fit_all$coxph_fit, centered = FALSE)
flat_jumps <- flat_bh$time[diff(c(0, flat_bh$hazard)) > 0]

test_that("the risk is the exact integral over the Breslow event times", {
  lf <- flat_fit$long_fit_all
  sf <- flat_fit$survival_fit_all
  d <- list(transform(flat_history, years = NA_real_))
  s <- 6
  h <- 0.5
  t_last <- max(flat_bh$time)
  ### the cap is the last follow-up time: beyond it nothing depends on T
  expect_equal(lf$lfit[[1]]$event_time_cap, t_last)
  tj <- flat_jumps[flat_jumps > s]
  S <- marginal_survival(d, lf, sf, l_i = c(s, tj))
  mass <- -diff(S)
  log_f <- conditionalYT(d, lf, l_i = c(tj, t_last), "years", "year", NULL, NULL)[[1]]
  w <- exp(log_f - rep(apply(log_f, 2, max), each = nrow(log_f)))
  in_window <- tj <= s + h
  numerator <- colSums(w[seq_along(tj), , drop = FALSE][in_window, , drop = FALSE] * mass[in_window, , drop = FALSE])
  denominator <- colSums(w[seq_along(tj), , drop = FALSE] * mass) + w[length(tj) + 1, ] * S[length(tj) + 1, ]
  exact <- numerator / denominator
  risk <- predict(flat_fit, newdata = flat_history, prediction_time = s, horizon = h,
                  bandcount1 = 200, bandcount2 = 400)$risk_prob_1
  expect_equal(unname(risk[as.character(flat_ids)]), unname(exact), tolerance = 1e-8)
  ### and the default grids are close
  auto <- predict(flat_fit, newdata = flat_history, prediction_time = s, horizon = h)$risk_prob_1
  expect_lt(max(abs(auto[as.character(flat_ids)] - exact)), 1e-4)
})

test_that("a cell holding one event time is evaluated at it", {
  d <- list(transform(flat_history[flat_history$id == flat_ids[1], ], years = NA_real_))
  lf <- flat_fit$long_fit_all
  sf <- flat_fit$survival_fit_all
  t_jump <- max(flat_jumps)
  t_last <- max(flat_bh$time)
  edges <- c(t_jump - 0.01, t_jump + 3, 15, Inf)
  centers <- cell_centers(d, lf, sf, edges)
  expect_equal(centers[1], t_jump)
  ### no event time in the second cell: its probability is that of the
  ### extrapolated baseline past the table; the open cell at its lower edge
  expect_gt(centers[2], t_last)
  expect_lt(centers[2], 15)
  expect_equal(centers[3], 15)
})

test_that("event times are drawn at the Breslow event times within the follow-up", {
  lf <- flat_fit$long_fit_all
  sf <- flat_fit$survival_fit_all
  censored <- flat_surv[flat_surv$status3 == 0 & flat_surv$years < 6, ][1:5, ]
  set.seed(1)
  draws <- imputeEventTime(list(flat_data), lf, sf,
                           data.frame(id = as.character(censored$id), L = censored$years, R = Inf),
                           "year", n_draws = 200)
  within <- draws[draws <= max(flat_bh$time)]
  expect_gt(length(within), 20)
  expect_true(all(within %in% flat_jumps))
  expect_true(all(draws > rep(censored$years, 200)))

  sims <- simulateTrajectory(flat_history[flat_history$id %in% flat_ids[1:3], ], flat_fit,
                             prediction_time = 6, times = 6, n_sim = 300, seed = 2)
  events <- sims$event_time[sims$event == 1]
  expect_gt(length(events), 10)
  expect_true(all(events %in% flat_jumps))
})
