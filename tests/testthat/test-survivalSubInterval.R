# Interval-censored survival sub-model (experimental).

# Weibull PH event times observed only between irregular visits.
simulate_interval_data <- function(n, seed = 1, gompertz = FALSE, first_visit = 0.5) {
  set.seed(seed)
  x1 <- stats::rnorm(n)
  x2 <- stats::rbinom(n, 1, 0.5)
  lp <- 0.5 * x1 - 0.7 * x2
  T <- if (gompertz) {
    log(1 + stats::rexp(n) / (0.08 * exp(lp))) / 0.25
  } else {
    (-log(stats::runif(n)) / (0.1 * exp(lp)))^(1 / 1.5)
  }
  C <- stats::runif(n, 2, 12)
  L <- R <- numeric(n)
  for (i in seq_len(n)) {
    v <- cumsum(c(stats::runif(1, first_visit, first_visit + 1), stats::runif(19, 0.5, 1.5)))
    v <- c(0, v[v < C[i]])
    if (T[i] > max(v)) {
      L[i] <- max(v)
      R[i] <- NA
    } else {
      k <- findInterval(T[i], v)
      L[i] <- v[k]
      R[i] <- v[k + 1]
    }
  }
  data.frame(id = seq_len(n), x1 = x1, x2 = x2, L = L, R = R)
}

test_that("an interval2 outcome is fit by the interval-censored PH model", {
  d <- simulate_interval_data(800)
  fit <- survivalSub(d, Surv(L, R, type = "interval2") ~ x1 + x2, NULL, event_time = "T")

  expect_s3_class(fit, "survivalSub.BJM")
  expect_null(fit$coxph_fit)
  expect_s3_class(fit$ic_fit, "icph.BJM")
  expect_true(is_interval_censored(fit))
  expect_identical(survival_time_variable(fit), "T")
  expect_equal(unname(fit$ic_fit$coefficients), c(0.5, -0.7), tolerance = 0.25)
  expect_equal(fit$ic_fit$n_right + fit$ic_fit$n_interval + fit$ic_fit$n_exact, 800)

  lp <- survival_lp(fit, d[1:3, ])
  expect_equal(lp, c(as.matrix(d[1:3, c("x1", "x2")]) %*% fit$ic_fit$coefficients))
  bh <- survival_cum_basehaz(fit)
  expect_named(bh, c("hazard", "time"))
  expect_false(is.unsorted(bh$hazard))
  expect_null(survival_patient_strata(fit, d))
})

test_that("terms whose basis depends on the data keep the training basis at prediction", {
  d <- simulate_interval_data(400)
  d$age <- 50 + 10 * d$x1
  fits <- lapply(list(Surv(L, R, type = "interval2") ~ splines::ns(age, df = 2) + x2,
                      Surv(L, R, type = "interval2") ~ poly(age, 2) + x2,
                      Surv(L, R, type = "interval2") ~ scale(age) + x2),
                 function(form) survivalSub(d, form, NULL, event_time = "T"))
  for (fit in fits) {
    lp <- survival_lp(fit, d)
    # one patient at a time, as predictRisk() predicts: ns() and scale()
    # were recomputed from that patient alone (NaN for scale()) and poly()
    # failed
    expect_equal(vapply(1:3, function(i) survival_lp(fit, d[i, ]), numeric(1)), lp[1:3])
  }
  # scale(age) is age reparametrized, up to the optimizer's precision
  plain <- survivalSub(d, Surv(L, R, type = "interval2") ~ age + x2, NULL, event_time = "T")
  expect_equal(fits[[3]]$ic_fit$coefficients[[1]] / sd(d$age), plain$ic_fit$coefficients[["age"]],
               tolerance = 0.02)
})

test_that("the piecewise-constant hazard model matches its closed form on exact data", {
  # one piece and no covariates: exponential MLE = events / total time
  set.seed(3)
  t <- stats::rexp(300, 0.4)
  d <- data.frame(L = t, R = t)
  fit <- icphFit(Surv(L, R, type = "interval2") ~ 1, d, "T", baseline = "piecewise", df = 1)
  expect_equal(fit$lambda, 300 / sum(t), tolerance = 1e-5)
})

test_that("the spline baseline with df = 1 is a Weibull model and fits a Weibull exactly", {
  # exact Weibull times: log H0 = log(0.1) + 1.5 log t, so the MLE of the
  # spline's intercept and (unscaled) slope estimate those
  set.seed(4)
  t <- (-log(stats::runif(2000)) / 0.1)^(1 / 1.5)
  d <- data.frame(L = t, R = t)
  fit <- icphFit(Surv(L, R, type = "interval2") ~ 1, d, "T", baseline = "spline", df = 1)
  expect_equal(fit$gamma[1], log(0.1), tolerance = 0.05)
  expect_equal(fit$gamma[2] / fit$base$scale[1], 1.5, tolerance = 0.05)
  # and its log hazard matches the derivative of its cumulative hazard
  h <- exp(fit$base$loghaz(c(1, 3), fit$gamma))
  eps <- 1e-6
  dH <- (fit$base$cumhaz(c(1, 3) + eps, fit$gamma) - fit$base$cumhaz(c(1, 3) - eps, fit$gamma)) / (2 * eps)
  expect_equal(h, dH, tolerance = 1e-6)
})

test_that("the spline baseline recovers an increasing hazard that the piecewise one flattens", {
  d <- simulate_interval_data(800, seed = 7)
  spline <- survivalSub(d, Surv(L, R, type = "interval2") ~ x1 + x2, NULL, event_time = "T")
  piecewise <- survivalSub(d, Surv(L, R, type = "interval2") ~ x1 + x2, NULL, event_time = "T",
                           baseline = "piecewise")
  expect_identical(spline$ic_fit$baseline, "spline")
  # the baseline choice barely moves the regression coefficients
  expect_equal(spline$ic_fit$coefficients, piecewise$ic_fit$coefficients, tolerance = 0.02)
  tt <- c(1, 3, 6)
  true_H0 <- 0.1 * tt^1.5
  err <- function(f) abs(cumulative_baseline_at(f$ic_fit$cum_basehaz, tt) - true_H0)
  expect_lt(err(spline)[1], err(piecewise)[1])
  expect_equal(cumulative_baseline_at(spline$ic_fit$cum_basehaz, tt), true_H0, tolerance = 0.25)
})

test_that("interval-censored fits reject invalid input", {
  d <- simulate_interval_data(200)
  d$type <- stats::rbinom(200, 1, 0.5)
  # the event-type model may use T only if T has been filled in
  expect_error(survivalSub(d, Surv(L, R, type = "interval2") ~ x1, type ~ T + x1, event_time = "T"),
               "interval censoring leaves unknown")
  d$type[which(!is.na(d$R))[1]] <- 2
  expect_error(survivalSub(d, Surv(L, R, type = "interval2") ~ x1, type ~ x1, event_time = "T"),
               "must be coded 0/1.*It is numeric with the values 0, 1, 2")
  d$type[which(!is.na(d$R))[1]] <- NA
  expect_error(survivalSub(d, Surv(L, R, type = "interval2") ~ x1, type ~ x1, event_time = "T"),
               "The event type `type` is missing for 1 subject")
  expect_error(survivalSub(d, Surv(L, R, type = "interval2") ~ x1, NULL), "event_time")
  expect_error(survivalSub(d, Surv(L, R, type = "interval2") ~ x1, NULL, event_time = "T", df = 0), "df")
  # an event by time 0 (present at a first visit at time 0) was never at risk
  d <- simulate_interval_data(200)
  d$L[1:2] <- d$R[1:2] <- 0
  expect_error(survivalSub(d, Surv(L, R, type = "interval2") ~ x1, NULL, event_time = "T"),
               "2 subject\\(s\\) have the event at time 0")
})

test_that("print, summary and plot work for an interval-censored fit", {
  d <- simulate_interval_data(200)
  fit <- survivalSub(d, Surv(L, R, type = "interval2") ~ x1 + x2, NULL, event_time = "T")
  expect_output(print(fit), "interval-censored")
  before <- sum(!is.na(d$R) & d$L == 0)
  expect_equal(fit$ic_fit$n_before_first_visit, before)
  expect_output(print(fit), sprintf("Events before first visit : %d \\(%.0f%% of events\\)",
                                    before, 100 * before / sum(!is.na(d$R))))
  s <- utils::capture.output(out <- summary(fit))
  expect_true(any(grepl("Spline knots", s)))
  pw <- survivalSub(d, Surv(L, R, type = "interval2") ~ x1 + x2, NULL, event_time = "T", baseline = "piecewise")
  expect_true(any(grepl("Baseline hazard by piece", utils::capture.output(summary(pw)))))
  expect_equal(rownames(out$ic_coefficients), c("x1", "x2"))
  expect_s3_class(plot(fit), "ggplot")
  expect_s3_class(plot(fit, which = "basehaz"), "ggplot")
})

test_that("fitIntervalBJM imputes event times inside each interval and fits f(Y | T)", {
  skip_on_cran()
  set.seed(5)
  n <- 80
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
    y <- 1 + 0.3 * obs - 0.2 * T[i] + 0.4 * x[i] + stats::rnorm(1, 0, 0.5) + stats::rnorm(length(obs), 0, 0.3)
    long[[i]] <- data.frame(id = i, year = obs, x = x[i], y = y)
  }
  long <- do.call(rbind, long)

  # 80 subjects is too few for the Sigma_fit EM to meet its tolerance
  fit <- suppressWarnings(fitBJM(surv, long, Surv(L, R, type = "interval2") ~ x, event_time = "Tev", method = "sem",
                        y ~ year + Tev + x, ~ year | id, "year",
                        survival_variable_all = list("Tev_1"),
                        survival_trans_function = list(function(t) abs(t - 1)),
                        n_burnin = 2, n_imputations = 2, n_thin = 1, n_grid = 15, seed = 1))

  expect_s3_class(fit, "fitIntervalBJM")
  # print() is a short summary (it used to dump every component, ~340 lines)
  printed <- capture.output(print(fit))
  expect_lt(length(printed), 40)
  expect_true(any(grepl("2 imputation\\(s\\) after 2 burn-in iterations, keeping every iteration", printed)))
  expect_true(any(grepl("pooled over the imputations", printed)))
  expect_equal(fit$settings$n_thin, 1)
  observed <- surv[!is.na(surv$R), ]
  expect_equal(rownames(fit$imputed_T), as.character(observed$id))
  inside <- fit$imputed_T > observed$L & fit$imputed_T <= observed$R
  expect_true(all(inside))
  expect_length(fit$long_fit_all_list, 2)
  expect_s3_class(fit$pooled, "poolLongitudinalSub.BJM")
  expect_equal(nrow(fit$trace), 4)
  expect_true("Tev" %in% names(nlme::fixef(fit$long_fit_all$lfit[[1]])))
  # long_fit_all, used for prediction, combines the imputations rather than
  # being the first of them
  expect_equal(nlme::fixef(fit$long_fit_all$lfit[[1]]),
               rowMeans(sapply(fit$long_fit_all_list, function(f) nlme::fixef(f$lfit[[1]]))))
  expect_equal(fit$long_fit_all$Sigma_fit,
               (fit$long_fit_all_list[[1]]$Sigma_fit + fit$long_fit_all_list[[2]]$Sigma_fit) / 2)

  # the fit plugs into the existing prediction functions
  hist <- long[long$id == observed$id[1] & long$year <= 2, ]
  hist$Tev <- NA_real_
  risk <- predictRisk(list(hist), fit$long_fit_all, fit$survival_fit_all,
                      prediction_time = 2, horizon = 2, time_variable = "year",
                      survival_variable_all = list("Tev_1"),
                      survival_trans_function = list(function(t) abs(t - 1)),
                      bandcount1 = 10, bandcount2 = 20)
  expect_true(risk$risk_prob_1 > 0 && risk$risk_prob_1 < 1)

  # several draws per subject, all inside the subject's interval
  bounds <- subject_intervals(surv, Surv(L, R, type = "interval2") ~ x, "id")
  bounds <- bounds[is.finite(bounds$R), ]
  long_filled <- fill_event_time(list(long[long$id %in% bounds$id, ]), "id", fit$imputed_T[, 1], "Tev",
                                 list("Tev_1"), list(function(t) abs(t - 1)))
  draws <- imputeEventTime(long_filled, fit$long_fit_all, fit$survival_fit_all, bounds, "year",
                           list("Tev_1"), list(function(t) abs(t - 1)), n_grid = 15, n_draws = 4)
  expect_equal(dim(draws), c(nrow(bounds), 4))
  expect_true(all(draws > bounds$L & draws <= bounds$R))

  # the seed makes the chain reproducible
  fit2 <- suppressWarnings(fitBJM(surv, long, Surv(L, R, type = "interval2") ~ x, event_time = "Tev", method = "sem",
                         y ~ year + Tev + x, ~ year | id, "year",
                         survival_variable_all = list("Tev_1"),
                         survival_trans_function = list(function(t) abs(t - 1)),
                         n_burnin = 2, n_imputations = 2, n_thin = 1, n_grid = 15, seed = 1))
  expect_equal(fit2$imputed_T, fit$imputed_T)

  # n_thin: every n_thin-th iteration after the burn-in is saved
  fit3 <- suppressWarnings(fitBJM(surv, long, Surv(L, R, type = "interval2") ~ x, event_time = "Tev", method = "sem",
                         y ~ year + Tev + x, ~ year | id, "year",
                         survival_variable_all = list("Tev_1"),
                         survival_trans_function = list(function(t) abs(t - 1)),
                         n_burnin = 1, n_imputations = 2, n_thin = 2, n_grid = 15, seed = 1))
  expect_equal(nrow(fit3$trace), 1 + 2 * 2)
  for (k in 1:2) {
    expect_equal(unlist(lapply(fit3$long_fit_all_list[[k]]$lfit, nlme::fixef)), fit3$trace[1 + 2 * k, ])
  }
  expect_error(fitBJM(surv, long, Surv(L, R, type = "interval2") ~ x, event_time = "Tev", method = "sem",
                              y ~ year + Tev + x, ~ year | id, "year", n_thin = 0),
               "n_thin")
})

test_that("the spline baseline stays increasing before the first visit", {
  # With no interval endpoint before the first visit, the likelihood does
  # not stop log H0 from sloping downwards below the lower boundary knot,
  # which unconstrained fits occasionally did (H0 rising towards t = 0).
  # seeds/sizes on which the unconstrained fit did go non-monotone
  for (case in list(c(10, 200), c(72, 200), c(76, 300))) {
    d <- simulate_interval_data(case[2], seed = case[1], gompertz = TRUE, first_visit = 2)
    fit <- expect_no_warning(survivalSub(d, Surv(L, R, type = "interval2") ~ x1 + x2, NULL,
                                         event_time = "T"))
    H0 <- fit$ic_fit$base$cumhaz(c(0.1, 0.5, 1, 2, 4, 8), fit$ic_fit$gamma)
    expect_false(is.unsorted(H0))
    expect_true(fit$ic_fit$base$monotone(fit$ic_fit$gamma))
  }
  base <- rp_baseline(c(1, 2, 3, 5, 8, 13), df = 3)
  expect_false(base$monotone(c(0, -1, 0, 0)))
})

test_that("lower_tail = 'weibull' extrapolates before the first endpoint with the Weibull slope", {
  # Below the lower boundary knot (the earliest interval endpoint) the
  # spline is pure extrapolation that never enters the likelihood, so the
  # two lower_tail choices must give the same fit everywhere else.
  d <- simulate_interval_data(300, seed = 10, gompertz = TRUE, first_visit = 2)
  f <- Surv(L, R, type = "interval2") ~ x1 + x2
  anchored <- icphFit(f, d, "T", lower_tail = "weibull")
  own <- icphFit(f, d, "T", lower_tail = "spline")
  weibull <- icphFit(f, d, "T", df = 1)

  expect_equal(anchored$loglik, own$loglik)
  expect_equal(anchored$coefficients, own$coefficients)
  kmin <- exp(anchored$base$knots[1])
  above <- c(kmin, 3, 6)
  expect_equal(anchored$base$cumhaz(above, anchored$gamma), own$base$cumhaz(above, own$gamma))

  below <- c(0.5, 1)
  slope <- diff(log(anchored$base$cumhaz(below, anchored$gamma))) / diff(log(below))
  expect_equal(slope, weibull$gamma[2] / weibull$base$scale[1])
  h <- exp(anchored$base$loghaz(below, anchored$gamma))
  eps <- 1e-6
  dH <- (anchored$base$cumhaz(below + eps, anchored$gamma) -
           anchored$base$cumhaz(below - eps, anchored$gamma)) / (2 * eps)
  expect_equal(h, dH, tolerance = 1e-6)
})

test_that("interval-censored predictions condition on being event-free at the last visit", {
  skip_on_cran()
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
  fit <- suppressWarnings(fitBJM(surv, long, Surv(L, R, type = "interval2") ~ x, event_time = "Tev", method = "sem",
                                         y ~ year + Tev + x, ~ year | id, "year",
                                         n_burnin = 2, n_imputations = 1, n_thin = 1, seed = 1))
  ids <- unique(long$id[long$year > 0 & long$year < 4])[1:4]
  hist <- long[long$id %in% ids & long$year <= 4, ]
  hist$Tev <- NA_real_
  last_visit <- tapply(hist$year, hist$id, max)
  expect_true(all(last_visit < 4))
  pr <- function(d, s, h, b) {
    predictRisk(list(d), fit$long_fit_all, fit$survival_fit_all, s, h, "year", NULL, NULL,
                bandcount1 = b, bandcount2 = b)
  }

  # the event may already have happened between the last visit V and s = 4,
  # so P(V < T <= 6 | T > V) splits into "already, undetected" + "in (4, 6]"
  at_4 <- pr(hist, 4, 2, 40)
  expect_true(all(at_4$prob_undetected_1 > 0 & at_4$prob_undetected_1 < 1))
  expect_output(print(at_4), "Already, undetected")
  # horizon = 0: no risk in the (empty) window, but the undetected mass is kept
  at_4_h0 <- pr(hist, 4, 0, 40)
  expect_equal(unname(at_4_h0$risk_prob_1), rep(0, length(ids)))
  # equal up to discretization: the tail grid starts at prediction_time + horizon
  expect_equal(at_4_h0$prob_undetected_1, at_4$prob_undetected_1, tolerance = 1e-3)
  for (i in as.character(ids)) {
    from_V <- pr(hist[hist$id == i, ], last_visit[[i]], 6 - last_visit[[i]], 200)
    expect_equal(unname(from_V$risk_prob_1), unname(at_4$prob_undetected_1[i] + at_4$risk_prob_1[i]),
                 tolerance = 5e-3)
  }

  # a patient without biomarker values: the survival sub-model alone, from
  # the last visit V (the same split into undetected + window)
  none <- hist[hist$id == ids[1], ]
  none$y <- NA
  V <- last_visit[[1]]
  out_none <- suppressWarnings(pr(none, 4, 2, 40))
  # probabilities of (V, 4], (4, 6] and beyond
  m <- marginalT(list(none[1, ]), fit$long_fit_all, fit$survival_fit_all, l_i = c(V, 4, 6, 1e4))[, 1]
  expect_equal(unname(out_none$prob_undetected_1), m[1] / sum(m), tolerance = 1e-3)
  expect_equal(unname(out_none$risk_prob_1), m[2] / sum(m), tolerance = 1e-3)

  # predicting at the last visit itself leaves nothing undetected
  one <- hist[hist$id == ids[1], ]
  expect_equal(unname(pr(one, last_visit[[1]], 2, 20)$prob_undetected_1), 0)

  # the biomarker's predictive density still integrates to one
  bio <- dynamicPredictionBio(1, list(hist), fit$long_fit_all, fit$survival_fit_all, 4, 1, "year",
                              NULL, NULL, bandcount2 = 20, bandcount3 = 200)
  expect_equal(unname(colSums(bio$Y_density) * diff(bio$Y_all)[1]), rep(1, length(ids)),
               tolerance = 0.02)

  # simulateTrajectory() only supports predicting at the last visit
  expect_error(simulateTrajectory(list(one), fit$long_fit_all, fit$survival_fit_all, 4, 5, "year",
                                  NULL, NULL, n_sim = 5, bandcount2 = 20),
               "last visit")
  expect_no_error(simulateTrajectory(list(one), fit$long_fit_all, fit$survival_fit_all,
                                     last_visit[[1]], last_visit[[1]] + 1, "year",
                                     NULL, NULL, n_sim = 5, bandcount2 = 20, seed = 1))
})

test_that("strata() gives each stratum its own baseline with shared coefficients", {
  # two strata with different Weibull baselines, a common effect of x1
  set.seed(11)
  n <- 1200
  x1 <- stats::rnorm(n)
  g <- stats::rbinom(n, 1, 0.5)
  T <- ifelse(g == 1,
              (-log(stats::runif(n)) / (0.1 * exp(0.5 * x1)))^(1 / 1.5),
              (-log(stats::runif(n)) / (0.2 * exp(0.5 * x1)))^(1 / 0.8))
  L <- R <- numeric(n)
  for (i in seq_len(n)) {
    v <- c(0, cumsum(stats::runif(20, 0.5, 1.5)))
    v <- v[v < stats::runif(1, 2, 12)]
    if (T[i] > max(v)) {
      L[i] <- max(v)
      R[i] <- NA
    } else {
      k <- findInterval(T[i], v)
      L[i] <- v[k]
      R[i] <- v[k + 1]
    }
  }
  d <- data.frame(id = seq_len(n), x1 = x1, g = g, L = L, R = R)
  fit <- survivalSub(d, Surv(L, R, type = "interval2") ~ x1 + strata(g), NULL, event_time = "T")
  ic <- fit$ic_fit

  expect_named(ic$coefficients, "x1")
  expect_equal(unname(ic$coefficients), 0.5, tolerance = 0.2)
  expect_equal(ic$strata_levels, c("g=0", "g=1"))
  bh <- survival_cum_basehaz(fit)
  expect_named(bh, c("hazard", "time", "strata"))
  expect_setequal(unique(bh$strata), c("g=0", "g=1"))
  tt <- c(1, 3, 6)
  H0 <- function(s) cumulative_baseline_at(bh[bh$strata == s, c("hazard", "time")], tt)
  expect_equal(H0("g=1"), 0.1 * tt^1.5, tolerance = 0.3)
  expect_equal(H0("g=0"), 0.2 * tt^0.8, tolerance = 0.3)

  # prediction code reads each patient's own stratum
  expect_equal(survival_patient_strata(fit, d[1:4, ]), paste0("g=", d$g[1:4]))
  m <- marginalT(list(d[1:4, ]), list(long_sub_random = list(~ 1 | id)), fit, l_i = c(1, 2, 3))
  for (j in 1:4) {
    s <- paste0("g=", d$g[j])
    S <- exp(-cumulative_baseline_at(bh[bh$strata == s, c("hazard", "time")], c(1, 2, 3)) *
               exp(ic$coefficients * d$x1[j]))
    expect_equal(m[, j], -diff(S))
  }

  # a stratum not seen in fitting is an error, as for a stratified Cox model
  expect_error(marginalT(list(transform(d[1, ], g = 5)), list(long_sub_random = list(~ 1 | id)), fit,
                         l_i = c(1, 2)), "Stratum")
  expect_output(print(fit), "Strata            : g=0, g=1")
  expect_true(any(grepl("Spline knots \\(time scale\\) \\[g=1\\]", utils::capture.output(summary(fit)))))
})

# Interval-censored competing risks: all-cause Weibull PH T, event type
# D | T ~ logistic(-1 + 0.3 T + 0.5 x) known once detected, and
# y | T, D = 1 + 0.3 t - 0.2 T + 0.5 D + 0.4 x + random intercept and slope
# + noise.
simulate_interval_cr <- function(n, seed, gap = c(1, 3)) {
  set.seed(seed)
  x <- stats::rnorm(n)
  T <- (-log(stats::runif(n)) / (0.05 * exp(0.5 * x)))^(1 / 1.5)
  D <- stats::rbinom(n, 1, stats::plogis(-1 + 0.3 * T + 0.5 * x))
  surv <- data.frame(id = seq_len(n), x = x, L = NA_real_, R = NA_real_, type = NA_real_, trueT = T)
  long <- list()
  for (i in seq_len(n)) {
    v <- c(0, cumsum(stats::runif(30, gap[1], gap[2])))
    v <- v[v < 12]
    if (T[i] > max(v)) {
      surv$L[i] <- max(v)
      obs <- v
    } else {
      k <- findInterval(T[i], v)
      surv$L[i] <- v[k]
      surv$R[i] <- v[k + 1]
      surv$type[i] <- D[i]
      obs <- v[v <= T[i]]
    }
    b <- stats::rnorm(2, 0, c(0.5, 0.1))
    long[[i]] <- data.frame(id = i, year = obs, x = x[i], type = surv$type[i],
                            y = 1 + 0.3 * obs - 0.2 * T[i] + 0.5 * D[i] + 0.4 * x[i] +
                              b[1] + b[2] * obs + stats::rnorm(length(obs), 0, 0.3))
  }
  list(surv = surv, long = do.call(rbind, long))
}

test_that("fitIntervalBJM handles competing risks with the event type known at detection", {
  skip_on_cran()
  d <- simulate_interval_cr(250, seed = 21)
  fit <- suppressWarnings(fitBJM(d$surv, d$long, Surv(L, R, type = "interval2") ~ x, event_time = "Tev", method = "sem",
                                         y ~ year + Tev + type + x, ~ year | id, "year",
                                         form_conditional_cr = type ~ Tev + x,
                                         n_burnin = 3, n_imputations = 2, n_thin = 1, seed = 1))
  observed <- d$surv[!is.na(d$surv$R), ]
  expect_true(all(fit$imputed_T > observed$L & fit$imputed_T <= observed$R))
  expect_length(fit$survival_fit_all_list, 2)
  expect_s3_class(fit$survival_fit_all$glm_fit, "glm")
  expect_equal(nrow(fit$survival_fit_all$glm_fit$data), nrow(observed))
  expect_true(all(c("cr.(Intercept)", "cr.Tev", "cr.x") %in% colnames(fit$trace)))
  # the event-type model used for prediction averages the imputations' fits
  expect_equal(stats::coef(fit$survival_fit_all$glm_fit),
               rowMeans(sapply(fit$survival_fit_all_list, function(f) stats::coef(f$glm_fit))))
  # rough recovery (the formal check is a simulation study)
  expect_equal(unname(stats::coef(fit$survival_fit_all$glm_fit)["Tev"]), 0.3, tolerance = 0.5)
  expect_equal(unname(nlme::fixef(fit$long_fit_all$lfit[[1]])[c("Tev", "type")]), c(-0.2, 0.5),
               tolerance = 0.3)

  # predictions: per event type, P(V < T <= 6, D = d | T > V) predicted at the
  # last visit V splits into "already, undetected" + "in (4, 6]" at s = 4
  ids <- unique(d$long$id[d$long$year > 0 & d$long$year < 4])[1:3]
  hist <- d$long[d$long$id %in% ids & d$long$year <= 4, ]
  hist$Tev <- NA_real_
  hist$type <- NA_real_
  last_visit <- tapply(hist$year, hist$id, max)
  pr <- function(h, s, hz, b) {
    predictRisk(list(h), fit$long_fit_all, fit$survival_fit_all, s, hz, "year", NULL, NULL,
                bandcount1 = b, bandcount2 = b)
  }
  at_4 <- pr(hist, 4, 2, 40)
  expect_false(is.null(at_4$prob_undetected_2))
  expect_output(print(at_4), "Cause 2 undetected")
  for (i in as.character(ids)) {
    from_V <- pr(hist[hist$id == i, ], last_visit[[i]], 6 - last_visit[[i]], 200)
    expect_equal(unname(from_V$risk_prob_1), unname(at_4$prob_undetected_1[i] + at_4$risk_prob_1[i]),
                 tolerance = 5e-3)
    expect_equal(unname(from_V$risk_prob_2), unname(at_4$prob_undetected_2[i] + at_4$risk_prob_2[i]),
                 tolerance = 5e-3)
  }

  bio <- dynamicPredictionBio(1, list(hist), fit$long_fit_all, fit$survival_fit_all, 4, 1, "year",
                              NULL, NULL, bandcount2 = 20, bandcount3 = 200)
  expect_equal(unname(colSums(bio$Y_density) * diff(bio$Y_all)[1]), rep(1, length(ids)),
               tolerance = 0.02)

  expect_error(fitBJM(d$surv, d$long, Surv(L, R, type = "interval2") ~ x, event_time = "Tev", method = "sem",
                              y ~ year + Tev + type + x, ~ year | id, "year",
                              form_conditional_cr = type ~ Tev + x, include_right_censored = TRUE),
               "not supported with competing risks")
})

test_that("beyond the data the baseline follows the fitted model, not a straight line", {
  d <- simulate_interval_data(600, seed = 3)
  form <- Surv(L, R, type = "interval2") ~ x1 + x2
  spline <- survivalSub(d, form, NULL, event_time = "Tev")$ic_fit
  up <- spline$max_followup
  tt <- up * c(1.5, 2, 3)
  # the spline baseline continues as a Weibull with the shape of the Weibull
  # (df = 1) fit; a line fitted to the whole table understated an increasing
  # hazard (in a Weibull simulation, 0.68 of the truth at twice the last
  # endpoint, against 0.96 now)
  weibull <- icphFit(form, d, "Tev", "spline", 1)
  shape <- weibull$gammas[[1]][2] / weibull$bases[[1]]$scale[1]
  H_up <- cumulative_baseline_at(spline$cum_basehaz, up)
  expect_equal(cumulative_baseline_at(spline$cum_basehaz, tt), H_up * (tt / up)^shape, tolerance = 5e-3)
  # the piecewise baseline continues with its last piece's hazard
  pw <- survivalSub(d, form, NULL, event_time = "Tev", baseline = "piecewise")$ic_fit
  H <- cumulative_baseline_at(pw$cum_basehaz, c(up, 2 * up))
  expect_equal(diff(H) / up, pw$lambda[length(pw$lambda)], tolerance = 5e-3)
  # the baseline plot stays within the data
  p <- plot(survivalSub(d, form, NULL, event_time = "Tev"), which = "basehaz")
  expect_lte(max(p$data$time), up)
})

test_that("fitIntervalBJM leaves out measurements at and after the detecting visit", {
  skip_on_cran()
  set.seed(7)
  n <- 80
  x <- stats::rnorm(n)
  T <- (-log(stats::runif(n)) / (0.05 * exp(0.5 * x)))^(1 / 1.5)
  surv <- data.frame(id = seq_len(n), x = x, L = NA_real_, R = NA_real_)
  long <- list()
  for (i in seq_len(n)) {
    v <- c(0, cumsum(stats::runif(30, 1, 3)))
    v <- v[v < 12]
    if (T[i] > max(v)) {
      surv$L[i] <- max(v)
      seen <- v
    } else {
      k <- findInterval(T[i], v)
      surv$L[i] <- v[k]
      surv$R[i] <- v[k + 1]
      seen <- v[seq_len(k + 1)]                     # including the detecting visit
    }
    long[[i]] <- data.frame(id = i, year = seen, x = x[i],
                            y = 1 + 0.3 * seen - 0.2 * T[i] + 0.4 * x[i] + 1 * (seen >= T[i]) +
                              stats::rnorm(length(seen), 0, 0.3))
  }
  long <- do.call(rbind, long)
  pre <- merge(long, surv[, c("id", "R")], by = "id")
  pre <- pre[is.na(pre$R) | pre$year < pre$R, names(long)]
  fit_ic <- function(d) {
    suppressWarnings(fitBJM(surv, d, Surv(L, R, type = "interval2") ~ x, event_time = "Tev", method = "sem",
                                    y ~ year + Tev + x, ~ year | id, "year",
                                    n_burnin = 1, n_imputations = 1, n_thin = 1, n_grid = 10, seed = 1))
  }
  expect_message(with_detection <- fit_ic(long), "Left out \\d+ longitudinal row")
  only_before <- fit_ic(pre)
  expect_equal(nlme::fixef(with_detection$long_fit_all$lfit[[1]]), nlme::fixef(only_before$long_fit_all$lfit[[1]]))
})

test_that("the baseline plot of an interval-censored fit names the event time", {
  d <- simulate_interval_data(200, seed = 4)
  fit <- survivalSub(d, Surv(L, R, type = "interval2") ~ x1 + x2, NULL, event_time = "Tev")
  # it showed "L", the lower end of the interval
  expect_equal(plot(fit, which = "basehaz")$labels$x, "Tev")
})

test_that("a piecewise baseline may have fewer pieces in one stratum than in another", {
  # stratum 1 sees every event between two fixed visits, so its cut points
  # tie and merge; each stratum's hazards must still be read from its own
  # block of parameters
  d <- simulate_interval_data(400, seed = 3)
  d$g <- rep(0:1, length.out = nrow(d))
  tied <- d$g == 1 & !is.na(d$R)
  d$L[tied] <- 1
  d$R[tied] <- 2
  d$L[d$g == 1 & is.na(d$R)] <- 2
  form <- Surv(L, R, type = "interval2") ~ x1 + strata(g)
  ic <- survivalSub(d, form, NULL, event_time = "T", baseline = "piecewise", df = 4)$ic_fit
  n_par <- vapply(ic$bases, `[[`, numeric(1), "n_par")
  expect_lt(n_par[2], n_par[1])
  expect_length(unlist(ic$gammas), sum(n_par))
  expect_true(all(is.finite(ic$coefficients)))
  # a regular schedule with few distinct visit times is fine for the
  # piecewise baseline (pieces merge) but too few knots for the spline
  d1 <- d[d$g == 1, ]
  expect_no_error(survivalSub(d1, Surv(L, R, type = "interval2") ~ x1, NULL, event_time = "T",
                              baseline = "piecewise", df = 6))
  expect_error(survivalSub(d1, Surv(L, R, type = "interval2") ~ x1, NULL, event_time = "T"),
               "smaller df")
})

test_that("fitBJM's exact EM fits interval-censored event times", {
  skip_on_cran()
  d <- simulate_interval_cr(300, seed = 7)
  form <- Surv(L, R, type = "interval2") ~ x
  # an exactly observed event time (L = R) has a single state
  exact <- which(!is.na(d$surv$R))[1:5]
  d$surv$R[exact] <- d$surv$L[exact] <- d$surv$trueT[exact]
  d$long <- d$long[d$long$year <= ifelse(is.na(d$surv$R), Inf, d$surv$L)[match(d$long$id, d$surv$id)], ]
  fit <- suppressMessages(fitBJM(d$surv, d$long, form, y ~ year + Tev + type + x, ~ year | id, "year",
                                 form_conditional_cr = type ~ Tev + x, event_time = "Tev"))
  expect_s3_class(fit, "fitBJM", exact = TRUE)
  expect_true(fit$settings$interval)
  expect_identical(fit$settings$method, "em")
  expect_true(fit$settings$converged)
  expect_equal(fit$settings$n_events, sum(!is.na(d$surv$R)))
  expect_equal(fit$settings$n_censored, sum(is.na(d$surv$R)))
  expect_false(fit$settings$include_right_censored)
  # the EM is deterministic and reproduces the generating values
  b <- nlme::fixef(fit$long_fit_all$lfit[[1]])
  expect_equal(unname(b), c(1, 0.3, -0.2, 0.5, 0.4), tolerance = 0.25)
  expect_equal(unname(stats::coef(fit$survival_fit_all$glm_fit)), c(-1, 0.3, 0.5), tolerance = 0.5)
  expect_true(all(is.finite(sqrt(diag(stats::vcov(fit$long_fit_all$lfit[[1]]))))))
  # the posterior of each detected subject lies within (L, R]
  post <- fit$posterior
  b_id <- d$surv[match(post$id, d$surv$id), ]
  inside <- is.na(b_id$R) | (post$t > b_id$L & post$t <= b_id$R)
  expect_true(all(inside))
  expect_false(any(post$id %in% d$surv$id[exact]))
  sums <- tapply(post$weight, post$id, sum)
  expect_equal(as.numeric(sums), rep(1, length(sums)), tolerance = 1e-8)
  expect_output(print(fit), "interval-censored")
  # predict() uses it as any interval-censored fit, with the undetected mass
  at <- with(d$surv, id[(is.na(R) & L >= 4) | (!is.na(R) & R > 4)])[1:4]
  h <- d$long[d$long$id %in% at & d$long$year <= 4, ]
  h$Tev <- NA
  h$type <- NA
  p <- predict(fit, h, prediction_time = 4, horizon = 2)
  expect_true(all(p$risk_prob_1 + p$risk_prob_2 + p$prob_undetected_1 + p$prob_undetected_2 <= 1 + 1e-8))
  expect_true(all(p$prob_undetected_1 >= 0))

  # the right-censored subjects enter when asked, summed over the event type
  all_in <- suppressMessages(fitBJM(d$surv, d$long, form, y ~ year + Tev + type + x, ~ year | id, "year",
                                    form_conditional_cr = type ~ Tev + x, event_time = "Tev",
                                    include_right_censored = TRUE))
  expect_true(all_in$settings$include_right_censored)
  expect_gt(all_in$settings$n_states, fit$settings$n_states)
  expect_true(any(is.na(d$surv$R[match(all_in$posterior$id, d$surv$id)])))

  # method = "sem" keeps the stochastic EM; without method, its settings select it
  sem <- suppressMessages(suppressWarnings(fitBJM(d$surv, d$long, form, y ~ year + Tev + x, ~ 1 | id, "year",
                                                  event_time = "Tev", n_burnin = 1, n_imputations = 1,
                                                  n_thin = 1, n_grid = 10, seed = 1)))
  expect_s3_class(sem, "fitIntervalBJM")
  em <- suppressMessages(fitBJM(d$surv, d$long, form, y ~ year + Tev + x, ~ 1 | id, "year", event_time = "Tev"))
  expect_equal(nlme::fixef(em$long_fit_all$lfit[[1]]), nlme::fixef(sem$long_fit_all$lfit[[1]]), tolerance = 0.1)
})

test_that("an ordinal biomarker with interval-censored event times uses the stochastic EM", {
  skip_on_cran()
  skip_if_not_installed("ordinal")
  set.seed(21)
  n <- 120
  x <- stats::rnorm(n)
  T <- (-log(stats::runif(n)) / (0.05 * exp(0.5 * x)))^(1 / 1.5)
  surv <- data.frame(id = seq_len(n), x = x, L = NA_real_, R = NA_real_)
  long <- list()
  for (i in seq_len(n)) {
    v <- c(0, cumsum(stats::runif(20, 0.5, 1.5)))
    v <- v[v < stats::runif(1, 4, 15)]
    if (T[i] > max(v)) {
      surv$L[i] <- max(v)
      obs <- v
    } else {
      k <- findInterval(T[i], v)
      surv$L[i] <- v[k]
      surv$R[i] <- v[k + 1]
      obs <- v[v <= T[i]]
    }
    z <- 0.3 * obs - 0.2 * T[i] + 0.4 * x[i] + stats::rnorm(1, 0, 0.7) + stats::rnorm(length(obs))
    long[[i]] <- data.frame(id = i, year = obs, x = x[i],
                            y = cut(z, c(-Inf, -0.5, 0.5, Inf), labels = c("a", "b", "c"), ordered_result = TRUE))
  }
  long <- do.call(rbind, long)
  # the trace of a clmm fit failed with "no applicable method for 'fixef'"
  expect_message(fit <- suppressWarnings(fitBJM(surv, long, Surv(L, R, type = "interval2") ~ x,
                                                y ~ year + Tev + x, ~ 1 | id, "year", event_time = "Tev",
                                                seed = 1)),
                 "using method = \"sem\"")
  expect_s3_class(fit, "fitIntervalBJM")
  expect_identical(unname(fit$long_fit_all$biomarker_type), "ordinal")
  expect_true(all(c("a|b", "b|c", "Tev") %in% colnames(fit$trace)))
  history <- long[long$id %in% with(surv, id[is.na(R) & L >= 4])[1:2] & long$year <= 4, ]
  history$Tev <- NA
  p <- predict(fit, history, prediction_time = 4, horizon = 2)
  expect_true(all(p$risk_prob_1 >= 0 & p$risk_prob_1 + p$prob_undetected_1 <= 1))
})
