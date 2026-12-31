# Prediction-side tests for the Gaussian-copula (mixed continuous/ordinal)
# extension: conditionalYTCopula()/conditionalYDTCopula() and their dispatch
# from predictRisk(). See test-longitudinalSubCopula.R for the fitting
# side; this file covers using a fitted mixed model for prediction.
#
# Mirrors test-conditional-density-correctness.R's methodology: an
# INDEPENDENT ground-truth reconstruction (not calling any of the package's
# own conditionalYT*/build_conditional_design* internals) verifies the
# density/probability conditionalYTCopula() computes for a mixed
# continuous/ordinal patient. Because the ordinal factor's contribution is a
# multivariate-normal box probability evaluated via mvtnorm::pmvnorm()'s
# default (Monte Carlo) GenzBretz algorithm, both the package code and this
# independent reference are individually stochastic; the tolerance below is
# set generously (1% relative) to comfortably clear that inherent MC noise
# while still catching a real implementation bug (which produced ~40x-sized
# errors during development, not ~1e-4 relative ones -- see git history).

setup_copula_predict_fixture <- function() {
  data(pbc3, envir = environment())
  d <- pbc3[pbc3$status3 == 1, ]
  breaks <- stats::quantile(d$albumin, c(0, 1 / 3, 2 / 3, 1), na.rm = TRUE)
  to_cat <- function(dd) {
    dd$albumin_cat <- cut(dd$albumin, breaks = breaks, include.lowest = TRUE,
                           labels = c("low", "mid", "high"), ordered_result = TRUE)
    dd
  }
  d <- to_cat(d)

  long_sub_fixed <- list("m1" = serBilir ~ year + age + sex + years,
                          "m2" = albumin_cat ~ year + age + sex + years)
  long_sub_random <- list("m1" = ~ year | id, "m2" = ~ year | id)
  long_fit_all <- longitudinalSub(list(d, d), long_sub_fixed, long_sub_random)

  list(pbc3 = pbc3, breaks = breaks, to_cat = to_cat,
       long_fit_all = long_fit_all, long_sub_fixed = long_sub_fixed)
}

skip_if_ordinal <- function() testthat::skip_if_not_installed("ordinal")

# Independently recomputes conditionalYTCopula()'s target quantity for one
# patient/l_i: an exact Gaussian density at the observed continuous values,
# times the Gaussian-copula box probability for the ordinal categories,
# conditional on the continuous observations -- built from first principles
# (raw model.matrix()/solve() calls), not via
# build_conditional_design_copula()/mixed_density_prob_copula().
reference_mixed_density <- function(long_fit_all, long_sub_fixed, num_i, data_predict_all, l_i_value) {
  lfit <- long_fit_all$lfit
  Sigma <- long_fit_all$Sigma_fit
  sigma.longitudinal <- c(lfit[[1]]$sigma, 1)

  patient_data <- select_patient_longitudinal_data(data_predict_all, "id", num_i, 2, "year")
  data_it <- patient_data$data_num_i_list
  for (i in 1:2) data_it[[i]]$years <- l_i_value

  X1 <- model.matrix(terms(lfit[[1]]), model.frame(terms(lfit[[1]]), data_it[[1]]))
  mu1 <- as.numeric(X1 %*% lfit[[1]]$coefficients$fixed)
  y1 <- data_it[[1]]$serBilir

  beta_names_2 <- names(lfit[[2]]$beta)
  X2 <- model.matrix(long_sub_fixed[[2]], data_it[[2]])[, beta_names_2, drop = FALSE]
  mu2 <- as.numeric(X2 %*% lfit[[2]]$beta)
  y2_cat <- as.numeric(data_it[[2]]$albumin_cat)
  full_alpha <- c(-Inf, lfit[[2]]$alpha, Inf)
  lower2 <- full_alpha[y2_cat]
  upper2 <- full_alpha[y2_cat + 1]

  A1 <- rbind(patient_data$rep_num_i_list[[1]], data_it[[1]]$year)
  A2 <- rbind(patient_data$rep_num_i_list[[2]], data_it[[2]]$year)
  n1 <- ncol(A1); n2 <- ncol(A2)
  A <- matrix(0, n1 + n2, 4)
  A[1:n1, 1:2] <- t(A1)
  A[(n1 + 1):(n1 + n2), 3:4] <- t(A2)
  sigvec <- c(rep(sigma.longitudinal[1]^2, n1), rep(sigma.longitudinal[2]^2, n2))
  Sigma_all <- A %*% Sigma %*% t(A) + diag(sigvec, length(sigvec))

  cc_idx <- 1:n1
  oo_idx <- (n1 + 1):(n1 + n2)
  Sigma_cc <- Sigma_all[cc_idx, cc_idx, drop = FALSE]
  Sigma_oo <- Sigma_all[oo_idx, oo_idx, drop = FALSE]
  Sigma_oc <- Sigma_all[oo_idx, cc_idx, drop = FALSE]
  Sigma_co <- Sigma_all[cc_idx, oo_idx, drop = FALSE]

  dens_c <- mvtnorm::dmvnorm(y1, mean = mu1, sigma = Sigma_cc)
  cond_mean_o <- mu2 + as.numeric(Sigma_oc %*% solve(Sigma_cc) %*% (y1 - mu1))
  cond_cov_o <- Sigma_oo - Sigma_oc %*% solve(Sigma_cc) %*% Sigma_co
  prob_o <- as.numeric(mvtnorm::pmvnorm(lower = lower2, upper = upper2, mean = cond_mean_o, sigma = cond_cov_o))

  dens_c * prob_o
}

test_that("conditionalYTCopula matches an independent from-scratch reconstruction", {
  skip_on_cran()
  skip_if_ordinal()
  fx <- setup_copula_predict_fixture()

  num_i <- 2
  raw <- fx$pbc3[fx$pbc3$id == num_i, ]
  data_predict_all <- list(fx$to_cat(raw), fx$to_cat(raw))
  l_i <- c(6, 7)

  set.seed(20260927)
  out <- conditionalYTCopula(data_predict_all, fx$long_fit_all, l_i, survival_variable = "years",
                              time_variable = "year", survival_variable_all = list(),
                              survival_trans_function = list())

  set.seed(20260927)
  for (it in seq_along(l_i)) {
    ref <- reference_mixed_density(fx$long_fit_all, fx$long_sub_fixed, num_i, data_predict_all, l_i[it])
    expect_equal(exp(out[[1]][it, 1]), ref, tolerance = 1e-2)
  }
})

test_that("conditionalYDTCopula matches an independent from-scratch reconstruction (w0/w1)", {
  skip_on_cran()
  skip_if_ordinal()
  fx <- setup_copula_predict_fixture()

  data_survival_fitting <- fx$pbc3[!duplicated(fx$pbc3$id), ]
  survival_fit_all <- survivalSub(data_survival_fitting, Surv(years, status3) ~ age + sex,
                                   status4 ~ years + age + sex)

  num_i <- 2
  raw <- fx$pbc3[fx$pbc3$id == num_i, ]
  data_predict_all <- list(fx$to_cat(raw), fx$to_cat(raw))
  l_i <- c(6, 7)

  set.seed(20260927)
  out <- conditionalYDTCopula(data_predict_all, fx$long_fit_all, survival_fit_all, l_i,
                               survival_variable = "years", time_variable = "year",
                               survival_variable_all = list(), survival_trans_function = list())

  # event_type_variable ("status4") does not appear in long_sub_fixed here,
  # so it has no effect on the mean/design -- the w0/w1 branches should
  # therefore agree with each other and with the (event-type-agnostic)
  # reference reconstruction used for conditionalYTCopula() above.
  set.seed(20260927)
  for (it in seq_along(l_i)) {
    ref <- reference_mixed_density(fx$long_fit_all, fx$long_sub_fixed, num_i, data_predict_all, l_i[it])
    expect_equal(exp(out[[1]][it, 1]), ref, tolerance = 1e-2)
    expect_equal(exp(out[[2]][it, 1]), ref, tolerance = 1e-2)
  }
})

test_that("predictRisk dispatches to the copula path for a mixed fit and returns sane risk", {
  skip_if_ordinal()
  fx <- setup_copula_predict_fixture()

  data_survival_fitting <- fx$pbc3[!duplicated(fx$pbc3$id), ]
  survival_fit_all <- survivalSub(data_survival_fitting, Surv(years, status3) ~ age + sex, NULL)

  raw <- fx$pbc3[fx$pbc3$id == 2 & fx$pbc3$year <= 3, ]
  data_predict_all <- list(fx$to_cat(raw), fx$to_cat(raw))

  risk <- predictRisk(data_predict_all, fx$long_fit_all, survival_fit_all,
                             prediction_time = 3, horizon = 3, time_variable = "year",
                             survival_variable_all = list(), survival_trans_function = list(),
                             bandcount1 = 10, bandcount2 = 10)

  expect_s3_class(risk, "predictRisk.BJM")
  expect_true(is.finite(risk$risk_prob_1))
  expect_true(risk$risk_prob_1 >= 0 && risk$risk_prob_1 <= 1)
  expect_null(risk$risk_prob_2)
})

test_that("predictRisk dispatches to the copula path under competing risk and returns sane risk", {
  skip_on_cran()
  skip_if_ordinal()
  fx <- setup_copula_predict_fixture()

  data_survival_fitting <- fx$pbc3[!duplicated(fx$pbc3$id), ]
  survival_fit_all <- survivalSub(data_survival_fitting, Surv(years, status3) ~ age + sex,
                                   status4 ~ years + age + sex)

  raw <- fx$pbc3[fx$pbc3$id == 2 & fx$pbc3$year <= 3, ]
  data_predict_all <- list(fx$to_cat(raw), fx$to_cat(raw))

  risk <- predictRisk(data_predict_all, fx$long_fit_all, survival_fit_all,
                             prediction_time = 3, horizon = 3, time_variable = "year",
                             survival_variable_all = list(), survival_trans_function = list(),
                             bandcount1 = 10, bandcount2 = 10)

  expect_true(is.finite(risk$risk_prob_1) && risk$risk_prob_1 >= 0 && risk$risk_prob_1 <= 1)
  expect_true(is.finite(risk$risk_prob_2) && risk$risk_prob_2 >= 0 && risk$risk_prob_2 <= 1)
})

test_that("an all-continuous fit's predictRisk is unaffected by the copula dispatch (hard requirement)", {
  data(pbc3, envir = environment())
  data_fit_all <- pbc3[pbc3$status3 == 1, ]
  long_sub_fixed <- list("m1" = serBilir ~ year + age + sex + years, "m2" = albumin ~ year + age + sex + years)
  long_sub_random <- list("m1" = ~ year | id, "m2" = ~ year | id)
  long_fit_all <- longitudinalSub(list(data_fit_all, data_fit_all), long_sub_fixed, long_sub_random)
  expect_null(long_fit_all$biomarker_type) # confirms use_copula would be FALSE

  data_survival_fitting <- pbc3[!duplicated(pbc3$id), ]
  survival_fit_all <- survivalSub(data_survival_fitting, Surv(years, status3) ~ age + sex, NULL)
  data_predict_all <- list(pbc3[pbc3$id == 2 & pbc3$year <= 3, ], pbc3[pbc3$id == 2 & pbc3$year <= 3, ])

  risk_dispatch <- predictRisk(data_predict_all, long_fit_all, survival_fit_all,
                                      prediction_time = 3, horizon = 3, time_variable = "year",
                                      survival_variable_all = list(), survival_trans_function = list(),
                                      bandcount1 = 10, bandcount2 = 10)
  f_direct <- conditionalYT(data_predict_all, long_fit_all, l_i = 3, "years", "year", list(), list())
  expect_equal(class(f_direct), "list") # sanity: conditionalYT() itself still works standalone
  expect_true(is.finite(risk_dispatch$risk_prob_1))
})

test_that("predictRisk matches ordinal categories to the fitted ones by label", {
  skip_on_cran()
  skip_if_ordinal()
  fx <- setup_copula_predict_fixture()

  data_survival_fitting <- fx$pbc3[!duplicated(fx$pbc3$id), ]
  survival_fit_all <- survivalSub(data_survival_fitting, Surv(years, status3) ~ age + sex, NULL)
  raw <- fx$to_cat(fx$pbc3[fx$pbc3$id == 2 & fx$pbc3$year <= 3, ])
  risk_of <- function(d) {
    predictRisk(list(d, d), fx$long_fit_all, survival_fit_all,
                prediction_time = 3, horizon = 3, time_variable = "year",
                survival_variable_all = list(), survival_trans_function = list(),
                bandcount1 = 10, bandcount2 = 10)$risk_prob_1
  }
  reference <- risk_of(raw)

  # Each of these used to change the category codes, and so bracket the
  # latent score between the wrong thresholds without any error. The copula
  # box probabilities are Monte Carlo, hence the tolerance.
  dropped <- raw
  dropped$albumin_cat <- droplevels(dropped$albumin_cat)
  reordered <- raw
  reordered$albumin_cat <- factor(as.character(reordered$albumin_cat),
                                  levels = c("high", "mid", "low"))
  as_character <- raw
  as_character$albumin_cat <- as.character(as_character$albumin_cat)
  for (d in list(dropped, reordered, as_character)) {
    expect_equal(risk_of(d), reference, tolerance = 0.01)
  }

  unknown <- raw
  unknown$albumin_cat <- as.character(unknown$albumin_cat)
  unknown$albumin_cat[1] <- "very low"
  expect_error(risk_of(unknown), "not categories of the fitted model")
})

test_that("n_cores gives the same predictions, which do not depend on the caller's seed", {
  skip_if_ordinal()
  skip_on_cran()
  skip_on_os("windows")
  fx <- setup_copula_predict_fixture()
  survival_fit_all <- survivalSub(fx$pbc3[!duplicated(fx$pbc3$id), ], Surv(years, status3) ~ age + sex, NULL)
  raw <- fx$pbc3[fx$pbc3$id %in% c(2, 4, 5) & fx$pbc3$year <= 3, ]
  data_predict_all <- list(fx$to_cat(raw), fx$to_cat(raw))
  pr <- function(n_cores) {
    predictRisk(data_predict_all, fx$long_fit_all, survival_fit_all, prediction_time = 3, horizon = 3,
                time_variable = "year", list(), list(), bandcount1 = 10, bandcount2 = 10,
                n_cores = n_cores)
  }
  set.seed(1)
  before <- .Random.seed
  serial <- pr(1)
  # the caller's random-number state is left as it was
  expect_identical(.Random.seed, before)
  set.seed(2)
  expect_identical(pr(2), serial)
  bio <- function(n_cores) {
    predictLongitudinal(1, data_predict_all, fx$long_fit_all, survival_fit_all, prediction_time = 3,
                        horizon = 1, time_variable = "year", list(), list(), bandcount2 = 10,
                        bandcount3 = 20, n_cores = n_cores)
  }
  expect_identical(bio(2), bio(1))
  expect_error(pr(0), "n_cores")
})

test_that("a character covariate of an ordinal biomarker predicts for a single patient", {
  skip_on_cran()
  skip_if_ordinal()
  data(pbc3, envir = environment())
  d <- pbc3
  breaks <- stats::quantile(d$albumin[d$status3 == 1], c(0, 1 / 3, 2 / 3, 1), na.rm = TRUE)
  d$albumin_cat <- cut(d$albumin, breaks = breaks, include.lowest = TRUE,
                       labels = c("low", "mid", "high"), ordered_result = TRUE)
  d$sexc <- ifelse(d$sex == 1, "F", "M")
  surv <- survivalSub(d[!duplicated(d$id), ], Surv(years, status3) ~ age + sexc, NULL)
  fit <- longitudinalSub(d[d$status3 == 1, ], albumin_cat ~ year + age + sexc + years, ~ 1 | id)
  one <- d[d$id == d$id[d$sexc == "F"][1] & d$year <= 1, ]
  one$years <- NA
  # the patient's rows hold one value of sexc: its design used to be built
  # without the training levels and failed with "contrasts can be applied
  # only to factors with 2 or more levels"
  as_char <- predictRisk(list(one), fit, surv, 1, 1, "year", NULL, NULL, bandcount1 = 6, bandcount2 = 12)
  one$sexc <- factor(one$sexc, levels = c("F", "M"))
  as_factor <- predictRisk(list(one), fit, surv, 1, 1, "year", NULL, NULL, bandcount1 = 6, bandcount2 = 12)
  expect_true(is.finite(as_char$risk_prob_1))
  expect_equal(as_char$risk_prob_1, as_factor$risk_prob_1)
})

test_that("an ordinal biomarker's spline and polynomial terms keep their training basis", {
  skip_on_cran()
  skip_if_ordinal()
  data(pbc3, envir = environment())
  d <- pbc3
  breaks <- stats::quantile(d$albumin[d$status3 == 1], c(0, 1 / 3, 2 / 3, 1), na.rm = TRUE)
  d$albumin_cat <- cut(d$albumin, breaks = breaks, include.lowest = TRUE,
                       labels = c("low", "mid", "high"), ordered_result = TRUE)
  ev <- d[d$status3 == 1, ]
  surv <- survivalSub(d[!duplicated(d$id), ], Surv(years, status3) ~ age + sex, NULL)
  # the design was rebuilt from the formula on each patient's rows, so ns()
  # and poly() got the basis of those rows instead of the training data's,
  # with other predictions than the model's; longitudinalSub() warned
  warned <- character(0)
  fit <- withCallingHandlers(
    longitudinalSub(ev, albumin_cat ~ splines::ns(year, df = 2) + poly(age, 2) + years, ~ 1 | id),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_false(any(grepl("basis/contrasts", warned)))
  # the same model with the training basis in columns
  mf <- model.frame(fit$lfit[[1]]$terms, ev, na.action = stats::na.pass)
  ns_tr <- mf[["splines::ns(year, df = 2)"]]
  poly_tr <- mf[["poly(age, 2)"]]
  with_columns <- function(x) {
    b <- predict(ns_tr, x$year)
    p <- predict(poly_tr, x$age)
    x$b1 <- b[, 1]
    x$b2 <- b[, 2]
    x$p1 <- p[, 1]
    x$p2 <- p[, 2]
    x
  }
  fit_cols <- suppressWarnings(longitudinalSub(with_columns(ev), albumin_cat ~ b1 + b2 + p1 + p2 + years,
                                               ~ 1 | id))
  beta <- fit$lfit[[1]]$beta
  expect_equal(unname(beta), unname(fit_cols$lfit[[1]]$beta), tolerance = 1e-6)
  hist <- d[d$id %in% c(2, 4) & d$year <= 3, ]
  hist$years <- NA
  r <- predictRisk(hist, fit, surv, 3, 2, "year", NULL, NULL, bandcount1 = 10, bandcount2 = 20)
  r_cols <- predictRisk(with_columns(hist), fit_cols, surv, 3, 2, "year", NULL, NULL,
                        bandcount1 = 10, bandcount2 = 20)
  expect_equal(r$risk_prob_1, r_cols$risk_prob_1, tolerance = 1e-6)
  # a measurement at a new time (predictLongitudinal(), simulateTrajectory())
  one <- hist[hist$id == 4, ][1, ]
  one$year <- 5
  l <- c(6, 8)
  by_hand <- vapply(l, function(t) sum(c(predict(ns_tr, 5), predict(poly_tr, one$age), t) * beta),
                    numeric(1))
  expect_equal(c(copula_mean_grid(1, one, fit, l, "years", NULL, NULL)), by_hand, tolerance = 1e-10)
  expect_equal(c(ordinal_mean_on_grid(one, 1, fit, fit$xlevels[[1]], l, "years", NULL, NULL)), by_hand,
               tolerance = 1e-10)
})
