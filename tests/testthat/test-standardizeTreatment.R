data(pbc3)
st_base <- pbc3[!duplicated(pbc3$id), ]
st_trans <- survivalTrans(c(1, 3, 5, 7))
st_fixed <- list("long1" = serBilir ~ year + drug + age + sex + (years) + (years) * year,
                 "long2" = albumin ~ year + drug + age + sex + (years) + (years) * year)
st_random <- list("long1" = ~ year | id, "long2" = ~ year | id)
st_long <- longitudinalSub(list(pbc3[pbc3$status2 == 1, ], pbc3[pbc3$status2 == 1, ]), st_fixed, st_random)
st_surv <- survivalSub(st_base, Surv(years, status2) ~ drug + age + sex, NULL)

standardize_st <- function(data = st_base, survival_fit_all = st_surv, ...) {
  standardizeTreatment(data, st_long, survival_fit_all, time_variable = "year",
                       survival_variable_all = st_trans$survival_variable_all,
                       survival_trans_function = st_trans$survival_trans_function, ...)
}

cox_standardized_survival <- function(fit, data, level, t) {
  data$drug <- factor(level, levels = levels(pbc3$drug))
  mean(summary(survival::survfit(fit$coxph_fit, newdata = data), times = t, extend = TRUE)$surv)
}

test_that("standardizeTreatment() returns risk, RMST and biomarker tables per level and time", {
  e <- standardize_st(treatment = "drug", times = c(2, 5))
  expect_s3_class(e, "standardizeTreatment.BJM")
  expect_equal(e$n, nrow(st_base))
  expect_equal(e$reference, "placebo")
  expect_named(e$risk, c("time", "level", "risk", "rmst"))
  expect_equal(nrow(e$risk), 4)
  expect_named(e$risk_contrast, c("time", "level", "reference", "risk_difference", "risk_ratio", "rmst_difference"))
  expect_equal(nrow(e$biomarker), 2 * 2 * 2)
  expect_equal(nrow(e$biomarker_contrast), 2 * 2)
  expect_output(print(e), "not causal")
})

test_that("the standardized risk is the average of the Cox model's survival curves", {
  e <- standardize_st(treatment = "drug", times = c(1, 4, 8))
  for (level in levels(pbc3$drug)) {
    r <- e$risk[e$risk$level == level, ]
    expected <- vapply(c(1, 4, 8), function(t) 1 - cox_standardized_survival(st_surv, st_base, level, t), numeric(1))
    expect_equal(r$risk, expected, tolerance = 1e-8)
  }
  placebo <- e$risk[e$risk$level == "placebo", ]
  treated <- e$risk[e$risk$level == "D-penicil", ]
  expect_equal(e$risk_contrast$risk_difference, treated$risk - placebo$risk)
  expect_equal(e$risk_contrast$risk_ratio, treated$risk / placebo$risk)
})

test_that("the RMST integrates the standardized survival curve", {
  e <- standardize_st(treatment = "drug", times = 6, bandcount = 400)
  grid <- seq(0, 6, length.out = 601)
  s <- vapply(grid, function(t) cox_standardized_survival(st_surv, st_base, "placebo", t), numeric(1))
  expected <- sum(diff(grid) * (s[-1] + s[-length(s)]) / 2)
  expect_equal(e$risk$rmst[e$risk$level == "placebo"], expected, tolerance = 1e-3)
})

test_that("a treatment in the longitudinal sub-models only leaves the risks equal", {
  surv_no_drug <- survivalSub(st_base, Surv(years, status2) ~ age + sex, NULL)
  expect_warning(e <- standardize_st(survival_fit_all = surv_no_drug, treatment = "drug", times = 3),
                 "not in the survival sub-model")
  expect_equal(e$risk_contrast$risk_difference, 0)
  ### with equal event-time distributions the biomarker difference is the
  ### drug coefficient alone
  beta <- vapply(st_long$lfit, function(f) nlme::fixef(f)[["drugD-penicil"]], numeric(1))
  expect_equal(e$biomarker_contrast$difference_alive, unname(beta), tolerance = 1e-8)
})

test_that("the event-free biomarker mean agrees with simulateTrajectory() draws", {
  patient <- st_base[st_base$id == 2, ]
  patient$serBilir <- NA
  patient$albumin <- NA
  e <- standardize_st(data = patient, treatment = "drug", times = 3, bandcount = 400)
  for (level in levels(pbc3$drug)) {
    p <- patient
    p$drug <- factor(level, levels = levels(pbc3$drug))
    p$year <- 0
    sims <- simulateTrajectory(p, st_long, st_surv, prediction_time = 0, times = 3, time_variable = "year",
                               st_trans$survival_variable_all, st_trans$survival_trans_function,
                               n_sim = 20000, bandcount2 = 200, seed = 1)
    b <- e$biomarker[e$biomarker$level == level, ]
    ### within four Monte Carlo standard errors
    alive <- !is.na(sims$serBilir)
    expect_lt(abs(b$p_event_free[1] - mean(alive)), 4 * sqrt(0.25 / length(alive)))
    for (v in c("serBilir", "albumin")) {
      se <- stats::sd(sims[[v]][alive]) / sqrt(sum(alive))
      expect_lt(abs(b$mean_alive[b$biomarker == v] - mean(sims[[v]][alive])), 4 * se)
    }
  }
})

test_that("with competing risks the cause-specific risks add up to the risk", {
  surv_cr <- survivalSub(st_base, Surv(years, status3) ~ drug + age + sex, status4 ~ years + drug + age + sex)
  long_cr <- longitudinalSub(list(pbc3[pbc3$status3 == 1, ], pbc3[pbc3$status3 == 1, ]),
                             lapply(st_fixed, function(f) update(f, . ~ . + status4)), st_random)
  e <- standardizeTreatment(st_base, long_cr, surv_cr, "drug", times = c(2, 6), time_variable = "year",
                            st_trans$survival_variable_all, st_trans$survival_trans_function)
  expect_true(all(c("risk_cause1", "risk_cause2") %in% names(e$risk)))
  expect_equal(e$risk$risk_cause1 + e$risk$risk_cause2, e$risk$risk, tolerance = 1e-8)
  expect_true(all(c("risk_cause1_difference", "risk_cause2_ratio") %in% names(e$risk_contrast)))
  expect_false(anyNA(e$biomarker$mean_alive))
})

test_that("levels, reference and numeric treatments are respected", {
  e <- standardize_st(treatment = "drug", times = 3, reference = "D-penicil")
  expect_equal(e$risk_contrast$level, "placebo")
  d <- st_base
  d$treated <- as.numeric(d$drug == "D-penicil")
  surv_num <- survivalSub(d, Surv(years, status2) ~ treated + age + sex, NULL)
  e_num <- standardize_st(data = d, survival_fit_all = surv_num, treatment = "treated", times = 3)
  expect_equal(e_num$levels, c(0, 1))
  e_fac <- standardize_st(treatment = "drug", times = 3)
  ### same fit up to coding: the same risks; biomarkers only use drug
  expect_equal(e_num$risk$risk, e_fac$risk$risk, tolerance = 1e-8)
})

test_that("patients with a missing covariate are dropped with a warning", {
  d <- st_base
  d$age[1:3] <- NA
  expect_warning(e <- standardize_st(data = d, treatment = "drug", times = 3), "3 patient")
  expect_equal(e$n, nrow(d) - 3)
  expect_false(anyNA(e$risk$risk))
})

test_that("standardizeTreatment() checks its inputs", {
  expect_error(standardize_st(treatment = "nope", times = 3), "no `nope` column")
  expect_error(standardize_st(treatment = "edema", times = 3), "none of the sub-models")
  expect_error(standardize_st(treatment = "year", times = 3), "not a baseline covariate")
  expect_error(standardize_st(data = pbc3, treatment = "drug", times = 3, reference = "x"), "`reference`")
  expect_error(standardize_st(treatment = "drug", times = 100), "between 0 and max_event_time")
  expect_error(standardize_st(treatment = "drug", times = 3, levels = "placebo"), "at least two")
  expect_error(standardize_st(treatment = "drug", times = 3, levels = c("placebo", "x")), "not levels")
  varying <- pbc3
  varying$drug[varying$id == 2 & varying$year > 1] <- "placebo"
  expect_error(standardize_st(data = varying, treatment = "drug", times = 3), "changes within patient")
})
