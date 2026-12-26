# Right-censored reference outputs guarding the interval-censoring refactor.
#
# The interval-censoring extension routes every read of the survival
# sub-model (linear predictor, baseline cumulative hazard, outcome variable
# names) through accessor functions instead of touching `coxph_fit`
# directly. For right-censored data those accessors must reproduce the
# pre-refactor numbers exactly, so this computes a broad set of outputs --
# with and without competing risks, a stratified Cox model, several
# patients at once -- and test-rightcensor-reference.R compares them with
# testdata/baseline_rightcensor.rds, generated from master before the
# refactor by running, from the package root:
#
#   devtools::load_all()
#   source("tests/testthat/helper-rightcensor-reference.R")
#   saveRDS(right_censor_reference_outputs(),
#           "tests/testthat/testdata/baseline_rightcensor.rds")
#
# The `bio` entries were regenerated the same way when dynamicPredictionBio()
# began conditioning on survival through prediction_time + horizon; nothing
# else in the reference changed.
# The `risk` entries were regenerated when predictRisk()'s denominator became
# the window integral plus the integral beyond the window; again nothing else
# changed.
# All entries were regenerated once more when the joint covariance EM got
# SQUAREM acceleration (changes below 1e-3 relative).
# The `printed` entry of the CR fit gained one line, in print() and in
# summary(), when survivalSub() began holding the event-type model's time
# effect constant beyond the last event time ("Time effect held constant
# beyond years = 13.89 (cr_time_cap)"); every numeric entry was unchanged
# within the test's tolerance, so only that entry was replaced.
# The `grid_edges` and `S_T_infinity` entries gained one more cell, the open
# cell beyond the integration grid (edge Inf; its mass is the survival
# probability left beyond the grid, at most 1e-4 of S(5) here), when
# prepare_infinity_grid() stopped dropping that probability. The finite
# edges and masses, and every other entry, moved by less than 1e-10
# relative, so only those two entries were replaced.
# The `risk`, `bio` and `traj` entries were regenerated when each
# integration cell began to be evaluated at its mean event time under the
# survival sub-model (cell_centers()) instead of its midpoint, and event
# times to be drawn from the survival sub-model within a cell
# (draw_within_cells()) instead of uniformly. At this test's coarse
# bandcounts the risks moved towards their fine-grid values (largest
# relative error 3.1%, 3.1% and 7.1% before, 0.4% after, for the noCR, CR
# and strata fits); the simulated trajectories are new random draws. Every
# other entry was unchanged within 1e-10 relative.
#
# Printed output is normalized (normalize_printed()) so it does not depend
# on the formula's environment address or on useFancyQuotes.
right_censor_reference_outputs <- function() {
  data(pbc3, envir = environment())
  surv_data <- pbc3[!duplicated(pbc3$id), ]

  fits <- list(
    noCR = survivalSub(surv_data, Surv(years, status3) ~ age + sex, NULL),
    CR = survivalSub(surv_data, Surv(years, status3) ~ age + sex, status4 ~ years + age + sex),
    strata = survivalSub(surv_data, Surv(years, status3) ~ age + strata(sex), NULL)
  )

  long_sub_fixed <- list(
    "long1" = serBilir ~ year + age + sex + (years) + (years) * year,
    "long2" = albumin ~ year + age + sex + (years) + (years) * year
  )
  long_sub_random <- list("long1" = ~ year | id, "long2" = ~ year | id)
  data_fit_all <- list(pbc3[pbc3$status3 == 1, ], pbc3[pbc3$status3 == 1, ])
  long_fit_all <- longitudinalSub(data_fit_all, long_sub_fixed, long_sub_random)

  survival_variable_all <- list("Tyears1", "Tyears2", "Tyears3", "Tyears4")
  survival_trans_function <- list(
    fun1 = function(x) abs(x - 1),
    fun2 = function(x) abs(x - 3),
    fun3 = function(x) abs(x - 5),
    fun4 = function(x) abs(x - 7)
  )

  # several patients at risk at year 5, history up to year 5
  ids <- head(surv_data$id[surv_data$years > 6], 5)
  history <- pbc3[pbc3$id %in% ids & pbc3$year <= 5, ]
  data_predict_all <- list(history, history)
  one_patient <- lapply(data_predict_all, function(d) d[d$id == ids[1], ])

  out <- list()
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    at_risk <- subset_at_risk(data_predict_all, "years", 5)
    upper <- integration_upper_bound(at_risk, long_fit_all, fit, 5, min_upper = 6)
    grid <- prepare_infinity_grid(at_risk, long_fit_all, fit, 5, upper, 15)
    out[[nm]] <- list(
      upper_bound = upper,
      grid_edges = grid$predict.time.infinity.1,
      S_T_infinity = grid$S_T_all_infinity,
      marginalT = marginalT(at_risk, long_fit_all, fit, l_i = seq(5, 6, by = 0.1)),
      risk = unclass(predictRisk(data_predict_all, long_fit_all, fit,
                                 prediction_time = 5, horizon = 1, time_variable = "year",
                                 survival_variable_all, survival_trans_function,
                                 bandcount1 = 10, bandcount2 = 20)),
      bio = dynamicPredictionBio(1, one_patient, long_fit_all, fit,
                                 prediction_time = 5, horizon = 1, time_variable = "year",
                                 survival_variable_all, survival_trans_function,
                                 bandcount2 = 20, bandcount3 = 30),
      traj = simulateTrajectory(one_patient, long_fit_all, fit,
                                prediction_time = 5, times = c(5.5, 6, 7), time_variable = "year",
                                survival_variable_all, survival_trans_function,
                                n_sim = 20, bandcount2 = 30, seed = 1),
      printed = normalize_printed(utils::capture.output(print(fit), summary(fit)))
    )
  }
  out
}

normalize_printed <- function(lines) {
  lines <- lines[!grepl("^<environment: ", lines)]
  gsub("\u2018|\u2019", "'", lines)
}
