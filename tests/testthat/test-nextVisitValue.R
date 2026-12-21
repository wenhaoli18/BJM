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
  model <- nvv_model(fx$long_fit_all, fx$survival_fit_all, "year", fx$survival_variable_all,
                     fx$survival_trans_function)
  r <- nvv_patient(list(h, h), list(h, h), model, s = 3, times = 4,
                   sets = list(c(1L, 2L), 2L), horizon = 1, decision_times = c(4, 4.5),
                   criterion = "evsi", threshold = 0.2, cause = 1L, n_grid = 400,
                   draws = list(U = c(0.2, 0.7), Z = matrix(stats::rnorm(4), 2, 2)),
                   keep_draws = TRUE)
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
  expect_error(nvv_call(fx, times = 4, cause = 2), "no competing risk")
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

# ---- competing risks, ordinal biomarkers, interval censoring, shared frailty

### every simulated measurement updates the risk to the one predictRisk()
### gives with it added to the history
expect_draws_match_predictRisk <- function(data_list, long, surv, s, u, S, taus, time_variable,
                                           survival_variable_all, survival_trans_function,
                                           cause = 1L, n_draws = 2, tolerance = 3e-3) {
  data_list <- frailty_link_prepare(data_list, long, surv)
  model <- nvv_model(long, surv, time_variable, survival_variable_all, survival_trans_function)
  for (i in seq_along(data_list)) {
    for (v in c(model$survival_variable, model$event_type_variable)) {
      if (!v %in% names(data_list[[i]])) data_list[[i]][[v]] <- NA_real_
    }
  }
  set.seed(3)
  r <- nvv_patient(data_list, data_list, model, s = s, times = u, sets = list(S), horizon = 1,
                   decision_times = taus, criterion = "evsi", threshold = 0.2, cause = cause,
                   n_grid = 300, keep_draws = TRUE,
                   draws = list(U = (seq_len(n_draws) - 0.5) / n_draws,
                                Z = matrix(stats::rnorm(n_draws * model$M), n_draws, model$M)))
  pr0 <- predictRisk(data_list, long, surv, prediction_time = s, horizon = 1, time_variable = time_variable,
                     survival_variable_all = survival_variable_all,
                     survival_trans_function = survival_trans_function, bandcount1 = 300, bandcount2 = 300)
  expect_equal(r$risk, unname(pr0[[paste0("risk_prob_", cause)]]), tolerance = tolerance)
  cand <- r$draws[[1]]
  for (m in seq_len(n_draws)) {
    aug <- data_list
    for (j in seq_along(S)) {
      k <- S[j]
      row <- aug[[k]][nrow(aug[[k]]), ]
      row[[time_variable]] <- u
      name <- model$response[k]
      row[[name]] <- if (model$is_ordinal[k]) {
        factor(model$categories[[k]][cand$ytil[m, j]], levels = levels(row[[name]]), ordered = TRUE)
      } else cand$ytil[m, j]
      aug[[k]] <- rbind(aug[[k]], row)
    }
    for (ti in seq_along(cand$taus)) {
      pr <- predictRisk(aug, long, surv, prediction_time = cand$taus[ti], horizon = 1,
                        time_variable = time_variable, survival_variable_all = survival_variable_all,
                        survival_trans_function = survival_trans_function, bandcount1 = 300,
                        bandcount2 = 300)
      expect_equal(cand$risks[m, ti], unname(pr[[paste0("risk_prob_", cause)]]), tolerance = tolerance)
    }
  }
  invisible(r)
}

test_that("competing risks: the updated risk of either event type is predictRisk()'s", {
  fx <- setup_nvv_fixture()
  data(pbc3, envir = environment())
  surv <- survivalSub(pbc3[!duplicated(pbc3$id), ], Surv(years, status3) ~ age + sex,
                      status4 ~ years + age + sex)
  long <- longitudinalSub(pbc3[pbc3$status3 == 1, ],
                          list(serBilir ~ year + age + sex + years + years * year + status4,
                               albumin ~ year + age + sex + years + years * year),
                          list(~ year | id, ~ year | id))
  h <- pbc3[pbc3$id == 4 & pbc3$year <= 3, ]
  h$years <- NA
  h$status4 <- NA
  for (cause in 1:2) {
    expect_draws_match_predictRisk(list(h, h), long, surv, 3, 4, c(1L, 2L), c(4, 4.5), "year",
                                   fx$survival_variable_all, fx$survival_trans_function, cause = cause)
  }
  hist <- fx$history
  hist$status4 <- NA
  vv <- nextVisitValue(hist, long, surv, prediction_time = 3, times = c(3.5, 4), time_variable = "year",
                       survival_variable_all = fx$survival_variable_all,
                       survival_trans_function = fx$survival_trans_function, cause = 2, criterion = "var")
  pr <- predictRisk(hist, long, surv, prediction_time = 3, horizon = 1, time_variable = "year",
                    survival_variable_all = fx$survival_variable_all,
                    survival_trans_function = fx$survival_trans_function,
                    bandcount1 = 300, bandcount2 = 300)
  expect_equal(attr(vv, "risk"), pr$risk_prob_2, tolerance = 5e-3)
  expect_true(all(vv$value >= 0))
  expect_error(nextVisitValue(hist, long, surv, prediction_time = 3, times = 4, time_variable = "year",
                              survival_variable_all = fx$survival_variable_all,
                              survival_trans_function = fx$survival_trans_function, cause = 3),
               "1 or 2")
})

setup_nvv_ordinal <- function(random_ordinal = ~ 1 | id) {
  data(pbc3, envir = environment())
  d <- pbc3[pbc3$status3 == 1, ]
  breaks <- stats::quantile(d$albumin, c(0, 1 / 3, 2 / 3, 1), na.rm = TRUE)
  to_cat <- function(dd) {
    dd$albumin_cat <- cut(dd$albumin, breaks = breaks, include.lowest = TRUE,
                          labels = c("low", "mid", "high"), ordered_result = TRUE)
    dd
  }
  ### (clmm() can warn about a non-finite likelihood on its way to the fit)
  long <- suppressWarnings(longitudinalSub(list(to_cat(d), to_cat(d)),
                                           list(serBilir ~ year + age + sex + years,
                                                albumin_cat ~ year + age + sex + years),
                                           list(~ year | id, random_ordinal)))
  surv <- survivalSub(pbc3[!duplicated(pbc3$id), ], Surv(years, status3) ~ age + sex, NULL)
  h <- to_cat(pbc3[pbc3$id %in% c(4, 5) & pbc3$year <= 3, ])
  h$years <- NA
  list(long = long, surv = surv, history = h)
}

test_that("ordinal biomarkers: a measured category updates the risk as predictRisk() does", {
  skip_if_not_installed("ordinal")
  fx <- setup_nvv_fixture()
  ox <- setup_nvv_ordinal()
  h4 <- ox$history[ox$history$id == 4, ]
  for (S in list(2L, c(1L, 2L))) {
    expect_draws_match_predictRisk(list(h4, h4), ox$long, ox$surv, 3, 4, S, c(4, 4.5), "year",
                                   fx$survival_variable_all, fx$survival_trans_function)
  }
  vv <- nextVisitValue(ox$history, ox$long, ox$surv, prediction_time = 3, times = c(3.5, 4.5),
                       time_variable = "year", survival_variable_all = fx$survival_variable_all,
                       survival_trans_function = fx$survival_trans_function, criterion = "var",
                       n_draws = 100)
  expect_setequal(unique(vv$markers), c("serBilir", "albumin_cat", "serBilir+albumin_cat"))
  expect_true(all(vv$value >= 0))
  expect_true(all(vv$value[vv$markers == "albumin_cat"] > 0))
})

test_that("ordinal biomarkers with two ordinal random effects: exact by quadrature, as in predictRisk()", {
  skip_on_cran()
  skip_if_not_installed("ordinal")
  fx <- setup_nvv_fixture()
  ox <- setup_nvv_ordinal(~ year | id)
  h4 <- ox$history[ox$history$id == 4, ]
  for (S in list(2L, c(1L, 2L))) {
    expect_draws_match_predictRisk(list(h4, h4), ox$long, ox$surv, 3, 4, S, c(4, 4.5), "year",
                                   fx$survival_variable_all, fx$survival_trans_function)
  }
  expect_no_warning(
    vv <- nextVisitValue(h4, ox$long, ox$surv, prediction_time = 3, times = 4, time_variable = "year",
                         survival_variable_all = fx$survival_variable_all,
                         survival_trans_function = fx$survival_trans_function, criterion = "var",
                         sets = list(1, 2), n_draws = 20))
  expect_true(all(vv$value >= 0))
  pr <- predictRisk(h4, ox$long, ox$surv, prediction_time = 3, horizon = 1, time_variable = "year",
                    survival_variable_all = fx$survival_variable_all,
                    survival_trans_function = fx$survival_trans_function)
  expect_equal(attr(vv, "risk"), pr$risk_prob_1, tolerance = 5e-3)

  ### with three or more ordinal random effects the box probabilities are
  ### Monte Carlo, computed at 15 event times and interpolated: exercised here
  ### by treating the two random effects as needing pmvnorm()
  rank_one_factor <- latent_factor
  local_mocked_bindings(latent_factor = function(cov, max_rank = 2) rank_one_factor(cov, max_rank = 1))
  expect_warning(
    vv_mc <- nextVisitValue(h4, ox$long, ox$surv, prediction_time = 3, times = 4, time_variable = "year",
                            survival_variable_all = fx$survival_variable_all,
                            survival_trans_function = fx$survival_trans_function, criterion = "var",
                            sets = list(1, 2), n_draws = 20),
    "Monte Carlo")
  expect_true(all(vv_mc$value >= 0))
  expect_equal(attr(vv_mc, "risk"), pr$risk_prob_1, tolerance = 5e-3)
  expect_equal(vv_mc$value[order(vv_mc$markers)], vv$value[order(vv$markers)], tolerance = 0.05)
})

setup_nvv_interval <- function(method = "em") {
  set.seed(5)
  n <- 150
  x <- stats::rnorm(n)
  T <- (-log(stats::runif(n)) / (0.05 * exp(0.5 * x)))^(1 / 1.5)
  surv <- data.frame(id = seq_len(n), x = x, L = NA_real_, R = NA_real_)
  long <- list()
  for (i in seq_len(n)) {
    v <- c(0, cumsum(stats::runif(30, 1, 3)))
    v <- v[v < 12]
    if (T[i] > max(v)) {
      surv$L[i] <- max(v)
      obs <- v
    } else {
      k <- findInterval(T[i], v)
      surv$L[i] <- v[k]
      surv$R[i] <- v[k + 1]
      obs <- v[v <= T[i]]
    }
    long[[i]] <- data.frame(id = i, year = obs, x = x[i],
                            y = 1 + 0.3 * obs - 0.2 * T[i] + 0.4 * x[i] + stats::rnorm(1, 0, 0.5) +
                              stats::rnorm(length(obs), 0, 0.3))
  }
  long <- do.call(rbind, long)
  args <- list(surv, long, Surv(L, R, type = "interval2") ~ x, y ~ year + Tev + x, ~ year | id, "year",
               event_time = "Tev", method = method, seed = 1)
  if (method == "sem") args <- c(args, list(n_burnin = 2, n_imputations = 1, n_thin = 1))
  fit <- suppressWarnings(do.call(fitBJM, args))  # the EM may stop at max_iter on this small fit
  ids <- unique(long$id[long$year > 0 & long$year < 4])[1:3]
  hist <- long[long$id %in% ids & long$year <= 4, ]
  hist$Tev <- NA_real_
  list(fit = fit, hist = hist, ids = ids)
}

test_that("interval censoring: the posterior starts at the last visit, and a visit also detects the event", {
  skip_on_cran()
  ### fitBJM()'s exact EM (the default) and its stochastic EM (method = "sem")
  for (method in c("em", "sem")) {
  ix <- setup_nvv_interval(method)
  h1 <- ix$hist[ix$hist$id == ix$ids[1], ]
  expect_lt(max(h1$year), 4)
  ### after a visit at u, the risk is P(tau < T <= tau + 1 | T > u, history + y~)
  expect_draws_match_predictRisk(list(h1), ix$fit$long_fit_all, ix$fit$survival_fit_all, 4, 5, 1L,
                                 c(5, 5.5), "year", NULL, NULL)
  vv <- nextVisitValue(ix$hist, ix$fit, prediction_time = 4, times = c(4.5, 6), horizon = 1)
  expect_true("detection" %in% names(vv))
  expect_true(all(vv$detection >= 0 & vv$detection <= vv$value + 1e-12))
  pr <- predict(ix$fit, newdata = ix$hist, prediction_time = 4, horizon = 1)
  expect_equal(attr(vv, "risk"), pr$risk_prob_1, tolerance = 5e-3)
  ### p_alive is P(T > u | T > V), below the probability of no event by u
  ### counted from prediction_time
  expect_true(all(vv$p_alive < 1))
  ### with the variance criterion only the measurement is valued
  vv_var <- nextVisitValue(ix$hist, ix$fit, prediction_time = 4, times = c(4.5, 6), horizon = 1,
                           criterion = "var")
  expect_true(all(vv_var$detection == 0))
  }
})

test_that("shared frailty: the posterior integrates over the frailty as predictRisk() does", {
  lk <- make_link_fixture()
  for (pid in c(901, 903)) {
    h <- lk$open[lk$open$id == pid, ]
    expect_draws_match_predictRisk(list(h), lk$long_fit, lk$surv_history, 0.2, 0.6, 1L, c(0.6, 1),
                                   "time_in_episode", list(), list(), cause = 2L)
  }
  vv <- nextVisitValue(lk$open, lk$long_fit, lk$surv_history, prediction_time = 0.2, times = c(0.4, 1),
                       time_variable = "time_in_episode", survival_variable_all = list(),
                       survival_trans_function = list(), criterion = "var")
  expect_equal(nrow(vv), 3 * 2)
  expect_true(all(vv$value > 0))
  pr <- predictRisk(lk$open, lk$long_fit, lk$surv_history, 0.2, 1, "time_in_episode", list(), list())
  expect_equal(attr(vv, "risk"), pr$risk_prob_1, tolerance = 5e-3)
})
