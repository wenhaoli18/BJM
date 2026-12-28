test_that("survivalSub fits a marginal Cox model without competing risks", {
  data(pbc3, envir = environment())
  data_survival_fitting <- pbc3[!duplicated(pbc3$id), ]

  fit <- survivalSub(data_survival_fitting, Surv(years, status3) ~ age + sex, NULL)

  expect_s3_class(fit, "survivalSub.BJM")
  expect_length(fit, 6)
  expect_s3_class(fit[[1]], "coxph")
  expect_null(fit[[3]])
  expect_null(fit[[4]])
  expect_null(fit$cr_time_cap)
  expect_equal(names(coef(fit[[1]])), c("age", "sex"))
})

test_that("survivalSub fits the competing-risks logistic sub-model when requested", {
  data(pbc3, envir = environment())
  data_survival_fitting <- pbc3[!duplicated(pbc3$id), ]

  fit <- survivalSub(data_survival_fitting,
                      Surv(years, status3) ~ age + sex,
                      status4 ~ years + age + sex)

  expect_s3_class(fit, "survivalSub.BJM")
  expect_s3_class(fit[[3]], "glm")
  expect_identical(family(fit[[3]])$family, "binomial")
  # the GLM should only be fit on subjects who experienced the primary event
  expect_equal(nrow(fit[[3]]$data), sum(data_survival_fitting$status3 != 0))
})

test_that("the fitted coxph model does not depend on the caller's data variable being named data_survival_fitting", {
  data(pbc3, envir = environment())
  # Deliberately not named `data_survival_fitting` (survivalSub()'s own
  # parameter name), to catch model.frame.coxph() re-evaluating the fit's
  # captured call in the formula's environment, where this object would not
  # exist under any other name.
  surv_train_data <- pbc3[!duplicated(pbc3$id), ]

  fit <- survivalSub(surv_train_data, Surv(years, status3) ~ age + sex, NULL)

  expect_no_error(survival::basehaz(fit$coxph_fit, centered = FALSE))
})

test_that("print and summary methods run without error", {
  data(pbc3, envir = environment())
  data_survival_fitting <- pbc3[!duplicated(pbc3$id), ]
  fit <- survivalSub(data_survival_fitting, Surv(years, status3) ~ age + sex,
                      status4 ~ years + age + sex)

  expect_output(print(fit), "Cox PH")
  expect_output(summary(fit), "Baseline cumulative hazard")
})

test_that("the survival time may enter the event-type model through a transformation", {
  data(pbc3, envir = environment())
  d <- pbc3[!duplicated(pbc3$id), ]
  new <- pbc3[pbc3$id %in% c(2, 4, 7) & pbc3$year <= 3, ]
  new$years <- NA
  l_i <- c(1, 4, 6, 12, 30)
  first <- new[!duplicated(new$id), ]
  # conditionalDT() reads only the subject id from the longitudinal fit
  long <- list(long_sub_random = list(~ year | id))
  for (form in list(status4 ~ pmin(years, 5) + age, status4 ~ log(years) * age,
                    status4 ~ splines::ns(years, df = 2) + sex)) {
    # uncapped, so that l_i = 30 (beyond the last event) is the formula's own value
    fit <- survivalSub(d, Surv(years, status3) ~ age + sex, form, cr_time_cap = Inf)
    p <- conditionalDT(list(new), long, fit, l_i = l_i)
    expected <- sapply(seq_len(nrow(first)), function(j) {
      nd <- first[rep(j, length(l_i)), ]
      nd$years <- l_i
      stats::predict(fit$glm_fit, nd, type = "response")
    })
    expect_equal(unname(p[[2]]), unname(expected))
    expect_equal(p[[1]] + p[[2]], matrix(1, length(l_i), nrow(first)))
  }
  # held constant beyond 5 years
  fit <- survivalSub(d, Surv(years, status3) ~ age + sex, status4 ~ pmin(years, 5) + age)
  p <- conditionalDT(list(new), long, fit, l_i = c(5, 12, 30))
  expect_equal(p[[2]][1, ], p[[2]][3, ])
  # the linear and the general path agree
  lin <- survivalSub(d, Surv(years, status3) ~ age + sex, status4 ~ years + age)
  gen <- survivalSub(d, Surv(years, status3) ~ age + sex, status4 ~ I(years + 0) + age)
  expect_equal(unname(conditionalDT(list(new), long, lin, l_i = l_i)[[2]]),
               unname(conditionalDT(list(new), long, gen, l_i = l_i)[[2]]))
})

test_that("the event-type model's time effect is held constant beyond the last event time", {
  data(pbc3, envir = environment())
  d <- pbc3[!duplicated(pbc3$id), ]
  # follow-up cut at 3 years: 8 transplants, 59 deaths
  cut <- d
  cut$status3[cut$years > 3] <- 0
  cut$status4[cut$years > 3] <- NA
  cut$years <- pmin(cut$years, 3)
  tau <- max(cut$years[cut$status3 == 1])
  new <- pbc3[pbc3$id %in% c(2, 4, 7) & pbc3$year <= 3, ]
  new$years <- NA
  long <- list(long_sub_random = list(~ year | id))
  l_i <- c(1, 2.5, tau, 6, 12)

  expect_warning(auto <- survivalSub(cut, Surv(years, status3) ~ age + sex, status4 ~ years + age + sex),
                 "only 8 events of type status4 = 1")
  lin <- suppressWarnings(survivalSub(cut, Surv(years, status3) ~ age + sex, status4 ~ years + age + sex,
                                      cr_time_cap = Inf))
  expect_equal(auto$cr_time_cap, tau)
  expect_true(auto$cr_time_cap_auto)
  expect_equal(lin$cr_time_cap, Inf)
  # the fit is unchanged ...
  expect_equal(coef(auto$glm_fit), coef(lin$glm_fit))
  # ... and so is the prediction up to tau; beyond it, it is held at its value at tau
  p_auto <- conditionalDT(list(new), long, auto, l_i = l_i)
  p_lin <- conditionalDT(list(new), long, lin, l_i = l_i)
  expect_equal(p_auto[[2]][1:3, ], p_lin[[2]][1:3, ])
  expect_equal(p_auto[[2]][4, ], p_auto[[2]][3, ])
  expect_equal(p_auto[[2]][5, ], p_auto[[2]][3, ])
  expect_true(all(p_lin[[2]][5, ] > 2 * p_auto[[2]][5, ]))
  # the same as writing pmin(years, tau) by hand
  by_hand <- suppressWarnings(survivalSub(
    cut, Surv(years, status3) ~ age + sex,
    stats::as.formula(sprintf("status4 ~ pmin(years, %.17g) + age + sex", tau)), cr_time_cap = Inf))
  expect_equal(p_auto, conditionalDT(list(new), long, by_hand, l_i = l_i))
  expect_output(print(auto), "held constant beyond years = 2.968")

  # a spline, which ns() would extrapolate linearly, is held constant too
  spline <- suppressWarnings(survivalSub(cut, Surv(years, status3) ~ age + sex,
                                         status4 ~ splines::ns(years, df = 2) + age))
  p <- conditionalDT(list(new), long, spline, l_i = l_i)
  expect_equal(p[[2]][5, ], p[[2]][3, ])

  # a number sets the cap, and the model is fit on the capped time
  five <- survivalSub(d, Surv(years, status3) ~ age + sex, status4 ~ years + age + sex, cr_time_cap = 5)
  five_by_hand <- survivalSub(d, Surv(years, status3) ~ age + sex, status4 ~ pmin(years, 5) + age + sex,
                              cr_time_cap = Inf)
  expect_false(five$cr_time_cap_auto)
  expect_equal(unname(coef(five$glm_fit)), unname(coef(five_by_hand$glm_fit)))
  expect_equal(conditionalDT(list(new), long, five, l_i = l_i),
               conditionalDT(list(new), long, five_by_hand, l_i = l_i))

  # no cap when the model does not use the survival time
  expect_equal(survivalSub(d, Surv(years, status3) ~ age + sex, status4 ~ age + sex)$cr_time_cap, Inf)
  # a fit from an earlier version (no cr_time_cap) is not capped
  old <- auto
  old$cr_time_cap <- NULL
  old$cr_time_cap_auto <- NULL
  expect_equal(conditionalDT(list(new), long, old, l_i = l_i), p_lin)
  expect_error(survivalSub(d, Surv(years, status3) ~ age + sex, status4 ~ years, cr_time_cap = 0),
               "cr_time_cap")
  expect_error(survivalSub(d, Surv(years, status3) ~ age + sex, status4 ~ years, cr_time_cap = "none"),
               "cr_time_cap")
})

test_that("the full pbc3 data have enough events of each type not to warn", {
  data(pbc3, envir = environment())
  d <- pbc3[!duplicated(pbc3$id), ]
  expect_no_warning(fit <- survivalSub(d, Surv(years, status3) ~ age + sex, status4 ~ years + age + sex))
  expect_equal(fit$cr_time_cap, max(d$years[d$status3 == 1]))
})

test_that("the event rows come from the Surv() status, whatever its form", {
  data(pbc3, envir = environment())
  d <- pbc3[!duplicated(pbc3$id), ]
  ref <- survivalSub(d, Surv(years, status3) ~ age + sex, status4 ~ years + age + sex)

  # an expression as the status (previously "undefined columns selected")
  expr <- survivalSub(d, Surv(years, status3 == 1) ~ age + sex, status4 ~ years + age + sex)
  expect_equal(coef(expr$glm_fit), coef(ref$glm_fit))

  # 1 = censored / 2 = event coding (previously every subject entered the glm)
  d$status12 <- d$status3 + 1
  coded <- survivalSub(d, Surv(years, status12) ~ age + sex, status4 ~ years + age + sex)
  expect_equal(coef(coded$glm_fit), coef(ref$glm_fit))
})

test_that("print() counts cause 1 as the event type predictRisk() calls risk_prob_1", {
  data(pbc3, envir = environment())
  first <- pbc3[!duplicated(pbc3$id), ]
  fit <- survivalSub(first, Surv(years, status3) ~ age + sex, status4 ~ years + age + sex)
  printed <- capture.output(print(fit))
  # status4 = 0 is death (140 patients), the type risk_prob_1 refers to
  expect_true(any(grepl("Cause-1 events \\(status4 = 0\\) : 140", printed)))
  expect_true(any(grepl("Cause-2 events \\(status4 = 1\\) : 29", printed)))
  first$cause <- factor(ifelse(first$status4 == 1, "transplant", "death"))
  fit_factor <- survivalSub(first, Surv(years, status3) ~ age + sex, cause ~ years + age + sex)
  printed <- capture.output(print(fit_factor))
  expect_true(any(grepl("Cause-1 events \\(cause = death\\) : 140", printed)))
  expect_true(any(grepl("Cause-2 events \\(cause = transplant\\) : 29", printed)))
})

test_that("the event type must be a 0/1 column or a two-level factor", {
  data(pbc3, envir = environment())
  d <- pbc3[!duplicated(pbc3$id), ]
  form <- Surv(years, status3) ~ age + sex
  ref <- survivalSub(d, form, status4 ~ years + age + sex)
  d$type_lgl <- d$status4 == 1
  expect_equal(coef(survivalSub(d, form, type_lgl ~ years + age + sex)$glm_fit), coef(ref$glm_fit))
  d$type_fct <- factor(ifelse(d$status4 == 1, "transplant", "death"))
  expect_equal(coef(survivalSub(d, form, type_fct ~ years + age + sex)$glm_fit), coef(ref$glm_fit))
  # a 1/2 or a character coding failed inside glm() ("y values must be 0 <= y <= 1")
  d$type_12 <- d$status4 + 1
  expect_error(survivalSub(d, form, type_12 ~ years + age + sex),
               "must be coded 0/1.*It is numeric with the values 1, 2")
  d$type_chr <- as.character(d$type_fct)
  expect_error(survivalSub(d, form, type_chr ~ years + age + sex),
               "It is character with the values death, transplant")
  # glm() codes a factor as its first level against the rest, so a third
  # level was silently merged with the second
  d$type_3 <- factor(d$type_chr, levels = c("death", "transplant", "other"))
  expect_error(survivalSub(d, form, type_3 ~ years + age + sex),
               "It is a factor with levels death, transplant, other")
  # an expression as the response failed only at prediction time
  expect_error(survivalSub(d, form, I(status4 == 1) ~ years + age + sex),
               "must be the name of a column holding the event type")
  # censored subjects may have any value: their event type is unknown
  expect_true(all(is.na(d$status4[d$status3 == 0])))
})

test_that("print() and summary() show formulas without their environment", {
  data(pbc3, envir = environment())
  # formulas written inside a function (here, the test) carry its
  # environment, which print() of a formula showed as "<environment: 0x...>"
  s <- survivalSub(pbc3[!duplicated(pbc3$id), ], Surv(years, status3) ~ age + sex, status4 ~ years + age + sex)
  l <- longitudinalSub(list(pbc3[pbc3$status3 == 1, ]), list(serBilir ~ year + age), list(~ year | id))
  out <- capture.output(print(s), summary(s), print(l), summary(l))
  expect_true(any(grepl("Formula: Surv(years, status3) ~ age + sex", out, fixed = TRUE)))
  expect_true(any(grepl("Formula: serBilir ~ year + age", out, fixed = TRUE)))
  expect_false(any(grepl("<environment", out, fixed = TRUE)))
})
