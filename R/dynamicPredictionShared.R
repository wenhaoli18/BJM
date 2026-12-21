#' Drop longitudinal measurements taken after the prediction time
#'
#' @description Shared helper for \code{predictRisk},
#' \code{dynamicPredictionBio}, and \code{dynamicPredictionBioAll}: a dynamic
#' prediction at \code{prediction_time} may only condition on the history
#' observed up to \code{prediction_time}, so rows of \code{data_predict_all}
#' whose \code{time_variable} is later than that are removed, with a warning
#' saying how many. (\code{predictPlot}/\code{riskPlot} already truncate per
#' landmark time before calling these, so they never trigger the warning.)
#' Rows with a missing \code{time_variable} are kept, as before.
#' It is an error if no row is left: there is no history to condition on.
#' With \code{allow_empty = TRUE} (\code{predictRisk()}, which predicts a
#' patient without measurements from the survival sub-model alone) it is an
#' error only if \code{data_predict_all} had no row to begin with.
#'
#' @return \code{data_predict_all}, filtered per element.
#' @keywords internal
drop_after_prediction_time <- function(data_predict_all, time_variable, prediction_time,
                                       allow_empty = FALSE) {
  had_rows <- any(vapply(data_predict_all, nrow, integer(1)) > 0)
  n_dropped <- integer(length(data_predict_all))
  for (i in seq_along(data_predict_all)) {
    assert_vars_in_data(time_variable, data_predict_all[[i]],
                         "time_variable", sprintf("data_predict_all[[%d]]", i))
    t <- data_predict_all[[i]][[time_variable]]
    after <- !is.na(t) & t > prediction_time + 1e-8
    n_dropped[i] <- sum(after)
    data_predict_all[[i]] <- data_predict_all[[i]][!after, , drop = FALSE]
  }
  if (all(vapply(data_predict_all, nrow, integer(1)) == 0) && (!allow_empty || !had_rows)) {
    stop(sprintf(paste0(
      "data_predict_all has no measurement at or before prediction_time = %g (%s <= %g), ",
      "so there is no history to condition the prediction on."),
      prediction_time, time_variable, prediction_time), call. = FALSE)
  }
  if (any(n_dropped > 0)) {
    warning(sprintf(paste0(
      "Dropped measurements taken after prediction_time = %g (%s > %g) from data_predict_all: %s. ",
      "A dynamic prediction conditions only on the history up to prediction_time; ",
      "subset data_predict_all to %s <= prediction_time to silence this warning."),
      prediction_time, time_variable, prediction_time,
      paste(sprintf("%d row(s) in [[%d]]", n_dropped, seq_along(n_dropped))[n_dropped > 0], collapse = ", "),
      time_variable), call. = FALSE)
  }
  data_predict_all
}

#' Outcome variables of the survival sub-model
#'
#' @description The survival-time variable of \code{survival_fit_all} and,
#' with competing risks, its event-type variable (the response of
#' \code{form_conditional_cr}). Both are unknown for a patient still at risk
#' at \code{prediction_time}; the prediction functions integrate over them.
#'
#' @param survival_fit_all Output of \code{survivalSub()}.
#' @return A character vector of variable names.
#' @keywords internal
outcome_variables <- function(survival_fit_all) {
  out <- survival_time_variable(survival_fit_all)
  if (length(survival_fit_all$form_conditional_cr) != 0) {
    out <- c(out, all.vars(survival_fit_all$form_conditional_cr[[2]]))
  }
  out
}

#' Check that each biomarker's response column is present
#'
#' @description Errors if a data frame of \code{data_predict_all} has no
#'   column for the response of its biomarker. A biomarker that was not
#'   measured has the column, with \code{NA}.
#' @param data_predict_all List of data frames, one per biomarker.
#' @param response_names Response column of each biomarker
#'   (\code{longitudinal_response_names()}).
#' @keywords internal
check_response_columns <- function(data_predict_all, response_names) {
  for (i in seq_along(data_predict_all)) {
    if (!response_names[i] %in% names(data_predict_all[[i]])) {
      stop(sprintf(paste0(
        "data_predict_all[[%d]] has no column `%s`, the response of biomarker %d. Add it, ",
        "with NA where the biomarker was not measured."), i, response_names[i], i), call. = FALSE)
    }
  }
  invisible(NULL)
}

#' Drop prediction rows with a missing biomarker value or covariate
#'
#' @description Shared helper for \code{predictRisk},
#' \code{dynamicPredictionBio}, \code{dynamicPredictionBioAll} and the
#' fitting code: a patient's conditional density only involves the
#' measurements actually observed, so for each biomarker, rows of its
#' \code{data_predict_all} element with a missing response, or a missing
#' covariate/time/ID used by that biomarker's
#' \code{long_sub_fixed}/\code{long_sub_random} formulas, are removed.
#' Previously such a row put an \code{NA} into the stacked outcome vector
#' (or misaligned the design matrix) and made that patient's whole
#' prediction \code{NA}. The outcome variables (\code{survival_variable}:
#' the survival time and, with competing risks, the event type -- see
#' \code{outcome_variables()}) and \code{survival_variable_all} are not
#' checked: they are overwritten with each integration grid point / event
#' type before use, and are unknown (typically \code{NA}) for a patient
#' still at risk. The event type used to be checked, so with the event type
#' in \code{long_sub_fixed} every at-risk patient was dropped.
#'
#' A patient left without any measurement of some biomarker, but with
#' measurements of another, keeps one row of that biomarker's data, with
#' its response set to \code{NA}: their last row whose covariates are
#' complete (their last row if there is none). The densities skip it
#' (\code{select_patient_longitudinal_data()}), so the prediction uses the
#' biomarkers the patient has, the unmeasured biomarker's random effects
#' integrated out by their joint distribution; the row carries the
#' patient's covariates (those of the survival sub-model are read from
#' \code{data_predict_all[[1]]}) and, in
#' \code{select_patient_longitudinal_data_bio()}, those of a predicted
#' measurement of that biomarker. Such a patient used to get no prediction.
#' Rows keep their order, and running this on its own output returns the
#' same data, as \code{"auto"} bandcount tuning does.
#'
#' A patient without a measurement of any biomarker is dropped and named in
#' a warning, and so is one without any row in
#' \code{data_predict_all[[1]]} (whose survival covariates are unknown). It
#' is an error if that leaves no patient at all. With
#' \code{no_measurement_ok = TRUE} (\code{predictRisk()}), a patient
#' without a measurement of any biomarker is not reported: it is predicted
#' from the survival sub-model alone (see \code{prepare_risk_data()}), and
#' the error needs \code{n_other} (the patients without any row up to
#' \code{prediction_time}, already removed) to be 0 as well. With
#' \code{keep_unmeasured = TRUE} (\code{dynamicPredictionBio()}), such a
#' patient keeps one row of each biomarker's data, as above, and the
#' warning says that their prediction uses their covariates alone.
#'
#' @param survival_fit_all Optional: the survival sub-model, so that with
#'   \code{keep_unmeasured = TRUE} a patient whose survival covariates are
#'   missing too is not said to be predicted from their covariates: they
#'   get no prediction, and \code{warn_missing_survival_covariates()} says
#'   so.
#' @return \code{data_predict_all}, filtered per element.
#' @keywords internal
drop_missing_longitudinal <- function(data_predict_all, long_fit_all, survival_variable,
                                       survival_variable_all, no_measurement_ok = FALSE,
                                       n_other = 0, keep_unmeasured = FALSE,
                                       survival_fit_all = NULL) {
  id <- as.character(nlme::splitFormula(long_fit_all$long_sub_random[[1]], "|")[[2]])[2]
  response_names <- longitudinal_response_names(long_fit_all)
  ids_of <- function(d) as.character(d[[id]])
  all_ids <- unique(unlist(lapply(data_predict_all, ids_of)))
  all_ids <- all_ids[!is.na(all_ids)]
  check_response_columns(data_predict_all, response_names)
  ### per biomarker: complete measurements, and rows whose covariates
  ### (everything but the response) are complete
  checks <- lapply(seq_along(data_predict_all), function(i) {
    d <- data_predict_all[[i]]
    vars <- unique(c(all.vars(long_fit_all$long_sub_fixed[[i]]),
                     all.vars(long_fit_all$long_sub_random[[i]]), id))
    vars <- setdiff(vars, c(survival_variable, unlist(survival_variable_all)))
    ### a missing column used to surface later as "object 'x' not found"
    assert_vars_in_data(vars, d, sprintf("long_sub_fixed/long_sub_random of biomarker %d", i),
                        sprintf("data_predict_all[[%d]]", i))
    list(complete = rowSums(is.na(d[vars])) == 0,
         covariates = rowSums(is.na(d[setdiff(vars, response_names[i])])) == 0)
  })
  measured <- unique(unlist(lapply(seq_along(data_predict_all), function(i)
    ids_of(data_predict_all[[i]])[checks[[i]]$complete])))
  unmeasured <- setdiff(all_ids, measured)
  kept <- if (keep_unmeasured) all_ids else measured
  for (i in seq_along(data_predict_all)) {
    d <- data_predict_all[[i]]
    keep <- checks[[i]]$complete
    ### one row, with the response set to NA, for each patient kept who has
    ### no measurement of this biomarker
    lacking <- setdiff(intersect(kept, ids_of(d)), ids_of(d)[keep])
    if (length(lacking) > 0) {
      by_patient <- split(seq_len(nrow(d)), factor(ids_of(d), levels = lacking))
      placeholder <- vapply(by_patient, function(r) {
        usable <- r[checks[[i]]$covariates[r]]
        if (length(usable) > 0) usable[length(usable)] else r[length(r)]
      }, integer(1))
      keep[placeholder] <- TRUE
      d[[response_names[i]]][placeholder] <- NA
    }
    data_predict_all[[i]] <- d[keep, , drop = FALSE]
  }
  ### the survival sub-model's covariates are read from the first data frame
  no_first <- setdiff(kept, ids_of(data_predict_all[[1]]))
  unpredictable <- if (no_measurement_ok || keep_unmeasured) no_first else union(unmeasured, no_first)
  if (length(all_ids) > 0 && all(all_ids %in% unpredictable) && n_other == 0) {
    stop(paste0(
      "No patient in data_predict_all has a non-missing measurement of any biomarker (and of ",
      "the covariates its long_sub_fixed/long_sub_random formulas use) up to prediction_time",
      if (length(no_first) > 0) ", with a row in data_predict_all[[1]] for their survival covariates",
      ", so no prediction can be made."), call. = FALSE)
  }
  report <- setdiff(unpredictable, no_first)
  if (length(report) > 0) {
    warning(sprintf(paste0(
      "Patient(s) %s have no non-missing measurement of any biomarker up to prediction_time, ",
      "so no prediction can be made for them."),
      paste(report, collapse = ", ")), call. = FALSE)
  }
  if (length(no_first) > 0) {
    warning(sprintf(paste0(
      "Patient(s) %s have no row in data_predict_all[[1]], from which the survival sub-model's ",
      "covariates are read, so no prediction can be made for them."),
      paste(no_first, collapse = ", ")), call. = FALSE)
  }
  covariates_only <- if (keep_unmeasured) setdiff(unmeasured, no_first) else character(0)
  if (length(covariates_only) > 0 && !is.null(survival_fit_all)) {
    covariates_only <- setdiff(covariates_only,
                               missing_survival_covariates(data_predict_all, long_fit_all, survival_fit_all)$ids)
  }
  if (length(covariates_only) > 0) {
    warning(sprintf(paste0(
      "Patient(s) %s have no biomarker measurement up to prediction_time; their prediction ",
      "uses their covariates alone, given survival to prediction_time."),
      paste(covariates_only, collapse = ", ")), call. = FALSE)
  }
  data_predict_all
}

#' Recode ordinal biomarker responses onto the training categories
#'
#' @description Shared helper for \code{predictRisk},
#' \code{dynamicPredictionBio}, and \code{dynamicPredictionBioAll}. The
#' copula densities turn an ordinal response into its category code with
#' \code{as.numeric()} and index the fitted thresholds with it, and the
#' candidate categories of an ordinal \code{bio_i} are read off
#' \code{levels()}. Both used to come from the prediction data itself, so
#' any difference from the training categories -- unused levels dropped
#' (e.g. by \code{droplevels()} or subsetting and re-creating the factor),
#' a different level order, or a character column -- silently bracketed the
#' latent score between the wrong thresholds (in one check, a risk of 0.53
#' instead of 0.10). Each ordinal response is now rebuilt as an ordered
#' factor on the categories the \code{clmm()} fit was estimated with,
#' matching by label; a value that is not one of those categories is an
#' error. Missing values stay missing (\code{drop_missing_longitudinal()}
#' removes them afterwards).
#'
#' @return \code{data_predict_all}, with each ordinal response recoded.
#' @keywords internal
align_ordinal_levels <- function(data_predict_all, long_fit_all) {
  biomarker_type <- long_fit_all$biomarker_type
  if (is.null(biomarker_type)) return(data_predict_all)
  for (i in which(biomarker_type == "ordinal")) {
    resp_name <- all.vars(long_fit_all$long_sub_fixed[[i]])[1]
    training_levels <- long_fit_all$lfit[[i]]$y.levels
    if (is.null(training_levels) || !resp_name %in% names(data_predict_all[[i]])) next
    values <- as.character(data_predict_all[[i]][[resp_name]])
    unknown <- setdiff(unique(values[!is.na(values)]), training_levels)
    if (length(unknown) > 0) {
      stop(sprintf(paste0(
        "Ordinal biomarker '%s' in data_predict_all[[%d]] has value(s) %s that are not ",
        "categories of the fitted model (%s)."),
        resp_name, i, paste(sQuote(unknown, FALSE), collapse = ", "),
        paste(training_levels, collapse = " < ")), call. = FALSE)
    }
    data_predict_all[[i]][[resp_name]] <- factor(values, levels = training_levels, ordered = TRUE)
  }
  data_predict_all
}

#' Patient ids, in the order predictions are returned
#'
#' @description The density helpers (\code{marginalT()},
#' \code{conditionalYT()}, ...) all produce one column per patient, in order
#' of first appearance in \code{data_predict_all[[1]]}; this returns those
#' ids, as character, to name the returned predictions with.
#'
#' @return A character vector.
#' @keywords internal
prediction_patient_ids <- function(data_predict_all, long_fit_all) {
  num <- as.character(nlme::splitFormula(long_fit_all$long_sub_random[[1]], "|")[[2]])[2]
  unique(as.character(data_predict_all[[1]][[num]]))
}

#' Prediction data for \code{predictRisk()}, keeping patients without measurements
#'
#' @description Without any biomarker measurement up to
#' \code{prediction_time}, the longitudinal factor \eqn{f(Y \mid T)} of the
#' backward joint model is 1, and the predicted risk is that of the survival
#' sub-model alone given the patient's covariates. \code{predictRisk()}
#' predicts such patients that way instead of refusing them. This runs the
#' usual \code{drop_after_prediction_time()}, \code{align_ordinal_levels()}
#' and \code{drop_missing_longitudinal()}, then puts back one row per
#' patient left without any measurement: their earliest row, with the
#' biomarker set to \code{NA} and \code{time_variable} set to their last
#' visit up to \code{prediction_time} (\code{min(0, prediction_time)} if
#' there is none), which an interval-censored fit takes as the last time
#' they were known to be event-free. The covariates come from that row: the
#' survival sub-model's covariates are baseline values, one row per patient.
#' A warning names these patients. \code{split_no_measurement()} separates
#' them again; running this on its own output returns the same data, as
#' \code{"auto"} bandcount tuning does.
#'
#' A patient with measurements of some biomarkers but not of others is
#' predicted from the biomarkers they have (see
#' \code{drop_missing_longitudinal()}).
#'
#' @return \code{data_predict_all}, filtered, with the added rows in the
#'   position of each patient's earliest row.
#' @keywords internal
prepare_risk_data <- function(data_predict_all, long_fit_all, survival_fit_all, prediction_time,
                              time_variable, survival_variable_all) {
  id <- as.character(nlme::splitFormula(long_fit_all$long_sub_random[[1]], "|")[[2]])[2]
  row_key <- ".bjm_input_row"
  input <- lapply(data_predict_all, function(d) {
    d[[row_key]] <- seq_len(nrow(d))
    d
  })
  ids_of <- function(data) unique(unlist(lapply(data, function(d) as.character(d[[id]]))))
  input_ids <- ids_of(input)

  data <- drop_after_prediction_time(input, time_variable, prediction_time, allow_empty = TRUE)
  without_rows <- setdiff(input_ids, ids_of(data))
  data <- align_ordinal_levels(data, long_fit_all)
  data <- drop_missing_longitudinal(data, long_fit_all, outcome_variables(survival_fit_all),
                                    survival_variable_all, no_measurement_ok = TRUE,
                                    n_other = length(without_rows))
  no_measurement <- setdiff(input_ids, ids_of(data))

  if (length(no_measurement) > 0) {
    ### (a patient whose survival covariates are missing too gets NA; see
    ### warn_missing_survival_covariates() below)
    no_covariates <- missing_survival_covariates(
      lapply(input, function(d) d[as.character(d[[id]]) %in% no_measurement, , drop = FALSE]),
      long_fit_all, survival_fit_all)$ids
    from_survival <- setdiff(no_measurement, no_covariates)
    if (length(from_survival) > 0) {
      warning(sprintf(paste0(
        "Patient(s) %s have no biomarker measurement up to prediction_time; their risk is ",
        "predicted from the survival sub-model alone, given their covariates."),
        paste(from_survival, collapse = ", ")), call. = FALSE)
    }
    last_visit <- vapply(no_measurement, function(p) {
      t <- unlist(lapply(input, function(d) d[[time_variable]][as.character(d[[id]]) == p]))
      t <- t[!is.na(t) & t <= prediction_time + 1e-8]
      if (length(t) > 0) min(max(t), prediction_time) else min(0, prediction_time)
    }, numeric(1))
    for (i in seq_along(data)) {
      resp_name <- all.vars(long_fit_all$long_sub_fixed[[i]])[1]
      rows <- lapply(no_measurement, function(p) {
        d <- input[[i]][as.character(input[[i]][[id]]) == p, , drop = FALSE]
        if (nrow(d) == 0) return(NULL)
        d <- d[order(d[[time_variable]], na.last = TRUE)[1], , drop = FALSE]
        if (resp_name %in% names(d)) d[[resp_name]] <- data[[i]][[resp_name]][NA_integer_]
        d[[time_variable]] <- last_visit[[p]]
        d
      })
      added <- do.call(rbind, rows)
      if (!is.null(added)) {
        data[[i]] <- rbind(data[[i]], added)
        data[[i]] <- data[[i]][order(data[[i]][[row_key]]), , drop = FALSE]
      }
    }
  }
  data <- lapply(data, function(d) {
    d[[row_key]] <- NULL
    d
  })
  warn_missing_survival_covariates(data, long_fit_all, survival_fit_all)
  data
}

#' Patients whose survival covariates are missing
#'
#' @description The covariates of the survival sub-model (and, with
#' competing risks, of the event-type model) are read from each patient's
#' first row of \code{data_predict_all[[1]]}. A missing value there leaves
#' the patient without a prediction (\code{NA}), whatever their
#' measurements. \code{warn_missing_survival_covariates()} says so: a
#' patient whose only covariate rows also lacked a covariate of the
#' longitudinal sub-model used to be reported as "predicted from the
#' survival sub-model alone" and then got \code{NA} without explanation.
#' @return \code{missing_survival_covariates()}: a list with \code{ids} (the
#'   patients, as character) and \code{vars} (the covariates missing for
#'   them).
#' @keywords internal
missing_survival_covariates <- function(data_predict_all, long_fit_all, survival_fit_all) {
  id <- as.character(nlme::splitFormula(long_fit_all$long_sub_random[[1]], "|")[[2]])[2]
  d <- data_predict_all[[1]]
  d <- d[!duplicated(d[[id]]), , drop = FALSE]
  none <- list(ids = character(0), vars = character(0))
  if (nrow(d) == 0) return(none)
  vars <- if (is_interval_censored(survival_fit_all)) all.vars(survival_fit_all$ic_fit$terms) else
    all.vars(stats::delete.response(stats::terms(survival_fit_all$coxph_fit)))
  bad <- is.na(survival_lp(survival_fit_all, d))
  if (!is.null(survival_fit_all$glm_fit)) {
    cr_vars <- setdiff(all.vars(stats::delete.response(stats::terms(survival_fit_all$glm_fit))),
                       survival_time_variable(survival_fit_all))
    cr_vars <- intersect(cr_vars, names(d))
    bad <- bad | rowSums(is.na(d[cr_vars])) > 0
    vars <- c(vars, cr_vars)
  }
  if (!any(bad)) return(none)
  vars <- intersect(unique(vars), names(d))
  list(ids = as.character(d[[id]][bad]),
       vars = vars[colSums(is.na(d[bad, vars, drop = FALSE])) > 0])
}

#' @rdname missing_survival_covariates
warn_missing_survival_covariates <- function(data_predict_all, long_fit_all, survival_fit_all) {
  m <- missing_survival_covariates(data_predict_all, long_fit_all, survival_fit_all)
  if (length(m$ids) > 0) {
    warning(sprintf(paste0(
      "Patient(s) %s have a missing value of a covariate of the survival sub-model (%s) in their first ",
      "row of data_predict_all[[1]], so no prediction can be made for them (NA)."),
      paste(m$ids, collapse = ", "), paste(m$vars, collapse = ", ")), call. = FALSE)
  }
  invisible(m$ids)
}

#' Separate the patients \code{prepare_risk_data()} found without measurements
#'
#' @description A patient none of whose rows, in any biomarker's data, has
#' a complete measurement (\code{prepare_risk_data()} has already dropped
#' the incomplete rows of every other patient, but for the one row it keeps
#' of a biomarker a patient has no measurement of) is predicted from the
#' survival sub-model alone.
#'
#' @param survival_variable The outcome variables of the survival sub-model
#'   (\code{outcome_variables()}), which are not checked, as in
#'   \code{drop_missing_longitudinal()}.
#' @return A list: \code{measured}, \code{data_predict_all} without these
#'   patients, and \code{no_measurement}, a list with one row per such
#'   patient in each element (as \code{marginalT()} and friends read
#'   covariates from), or \code{NULL} if there is none.
#' @keywords internal
split_no_measurement <- function(data_predict_all, long_fit_all, survival_variable,
                                 survival_variable_all) {
  id <- as.character(nlme::splitFormula(long_fit_all$long_sub_random[[1]], "|")[[2]])[2]
  complete <- lapply(seq_along(data_predict_all), function(i) {
    d <- data_predict_all[[i]]
    vars <- unique(c(all.vars(long_fit_all$long_sub_fixed[[i]]),
                     all.vars(long_fit_all$long_sub_random[[i]]), id))
    vars <- setdiff(vars, c(survival_variable, unlist(survival_variable_all)))
    vars <- intersect(vars, names(d))
    rowSums(is.na(d[vars])) == 0
  })
  all_ids <- unique(unlist(lapply(data_predict_all, function(d) as.character(d[[id]]))))
  measured_ids <- unique(unlist(lapply(seq_along(data_predict_all), function(i)
    as.character(data_predict_all[[i]][[id]][complete[[i]]]))))
  no_measurement <- setdiff(all_ids, measured_ids)
  if (length(no_measurement) == 0) {
    return(list(measured = data_predict_all, no_measurement = NULL))
  }
  ### every row of the other patients, including the row kept for a
  ### biomarker one of them has no measurement of
  measured <- lapply(data_predict_all, function(d)
    d[as.character(d[[id]]) %in% measured_ids, , drop = FALSE])
  rows <- lapply(no_measurement, function(p) {
    for (d in data_predict_all) {
      r <- d[as.character(d[[id]]) == p, , drop = FALSE]
      if (nrow(r) > 0) return(r[1, , drop = FALSE])
    }
  })
  common <- Reduce(intersect, lapply(rows, names))
  covariate_rows <- do.call(rbind, lapply(rows, function(r) r[common]))
  list(measured = measured,
       no_measurement = rep(list(covariate_rows), length(data_predict_all)))
}

#' Log densities of an empty longitudinal history
#'
#' @description Stand-ins for \code{conditionalYT()}/\code{conditionalYDT()}
#' for patients without any measurement: \eqn{f(Y \mid T) = 1}, i.e. a log
#' density of 0 at every time (and event type), so \code{predictRisk()}
#' gives the survival sub-model's risk.
#'
#' @return A list of one (\code{conditionalYT_none()}) or two
#'   (\code{conditionalYDT_none()}) zero matrices, one row per time in
#'   \code{l_i} and one column per patient.
#' @keywords internal
conditionalYT_none <- function(data_predict_all, long_fit_all, l_i, ...) {
  n_patients <- length(prediction_patient_ids(data_predict_all, long_fit_all))
  list(matrix(0, length(l_i), n_patients))
}

#' @rdname conditionalYT_none
#' @keywords internal
conditionalYDT_none <- function(data_predict_all, long_fit_all, survival_fit_all, l_i, ...) {
  rep(conditionalYT_none(data_predict_all, long_fit_all, l_i), 2)
}

#' Restrict prediction data to patients still at risk
#'
#' @description Shared helper for \code{predictRisk} and
#' \code{dynamicPredictionBio}: drops rows whose survival-time variable is
#' below \code{prediction_time} from every biomarker's data frame. Rows
#' whose survival time is missing (e.g. a new patient whose event time is
#' not yet known) are kept: they are treated as at risk. It is an error if
#' that leaves no patient (it used to return an empty result from
#' \code{predictRisk()} without comment, and fail with an unrelated error in
#' \code{predictLongitudinal()}).
#'
#' With \code{allow_empty = TRUE} an empty result is returned instead (the
#' caller checks that some other patient is left).
#'
#' @return \code{data_predict_all}, filtered in place per element.
#' @keywords internal
subset_at_risk <- function(data_predict_all, survival_variable, prediction_time,
                           allow_empty = FALSE) {
  had_rows <- nrow(data_predict_all[[1]]) > 0 && !allow_empty
  for (i in seq_len(length(data_predict_all))) {
    s <- data_predict_all[[i]][[survival_variable]]
    data_predict_all[[i]] = data_predict_all[[i]][is.na(s) | s >= prediction_time, , drop = FALSE]
  }
  if (had_rows && nrow(data_predict_all[[1]]) == 0) {
    stop(sprintf(paste0(
      "No patient in data_predict_all is at risk at prediction_time = %g (every %s is below it), ",
      "so no prediction can be made. Set %s to NA for a patient whose event time is not yet known."),
      prediction_time, survival_variable, survival_variable), call. = FALSE)
  }
  data_predict_all
}

#' Upper limit of the prediction-to-infinity integration grid
#'
#' @description Shared helper for \code{predictRisk} and
#' \code{dynamicPredictionBio}. The denominator of a dynamic prediction
#' integrates over every event time after \code{prediction_time}, out to
#' infinity; the grid has to stop somewhere, and it should stop where the
#' probability left beyond it is negligible. So the upper limit is the
#' earliest time by which every at-risk patient's model-based conditional
#' survival \eqn{S(t \mid x) / S(s \mid x)}, \eqn{s} = \code{prediction_time},
#' has dropped below \code{tail_prob}, using the same (linearly
#' extrapolated, per-stratum) baseline cumulative hazard as
#' \code{marginalT()}. It never falls below \code{min_upper}.
#'
#' This replaces twice the largest \emph{observed survival time of the
#' patients being predicted}, which used each patient's own future outcome
#' (not available at \code{prediction_time}), stopped the integral early --
#' and inflated the risk -- for a patient whose event came soon after
#' \code{prediction_time}, and failed when that time was missing.
#'
#' Beyond the last time in the data \code{survivalSub()} was fit on, the
#' baseline hazard is an extrapolation; if it is so flat that the tail
#' criterion is not met by \code{max_multiple} times that last time, the
#' bound is capped there. The probability beyond the bound is not dropped:
#' \code{prepare_infinity_grid()} gives it one more, open cell, evaluated at
#' the bound. That is exact when the sub-models hold the event time at a cap
#' (\code{fitBJM()}'s \code{event_time_cap}) that the bound is past (see
#' \code{event_time_flat_after()}; the cap on the bound is raised to it), as
#' \eqn{f(Y \mid T)} and \eqn{P(D \mid T)} no longer change with \eqn{T}
#' there. Without such a cap it is an approximation, and a warning says so
#' when some patient's conditional survival at the bound is above
#' \code{warn_prob}. The mass used to be dropped instead, which inflated the
#' risk (and shrank the denominator of every other prediction on the grid)
#' whenever the cap bound, e.g. by a factor of 1.25 for a fit on one year of
#' follow-up in which 64\% of the conditional survival lay beyond the cap.
#'
#' @param data_predict_all At-risk prediction data (list of data frames).
#' @param long_fit_all Output of \code{longitudinalSub()} (for the id variable).
#' @param survival_fit_all Output of \code{survivalSub()}.
#' @param prediction_time The prediction (landmark) time.
#' @param min_upper The bound is at least this (e.g. \code{prediction_time +
#'   horizon}, so the denominator grid covers the prediction window).
#' @param tail_prob Remaining conditional survival probability treated as
#'   negligible.
#' @param max_multiple Cap, as a multiple of the last training time.
#' @param warn_prob Warn when, without an event-time cap in the sub-models,
#'   the bound leaves more than this conditional survival probability to the
#'   open cell beyond it for some patient.
#' @param setup Optional: \code{conditional_survival_setup()} for the
#'   patients, if already computed.
#' @return A single number.
#' @keywords internal
integration_upper_bound <- function(data_predict_all, long_fit_all, survival_fit_all,
                                    prediction_time, min_upper = prediction_time,
                                    tail_prob = 1e-4, max_multiple = 20, warn_prob = 0.01,
                                    setup = NULL) {
  if (is.null(setup)) setup <- conditional_survival_setup(data_predict_all, long_fit_all, survival_fit_all)
  needed <- unlist(lapply(setup$groups, function(g)
    tail_time(g$cum_basehaz, setup$lp[g$patients], prediction_time, tail_prob,
              frailty_params_subset(setup$frailty, g$patients))))
  needed <- needed[!is.na(needed)]

  ### with an event-time cap, the open cell beyond the bound is exact once
  ### the bound is past the time the sub-models stop depending on T
  flat_after <- event_time_flat_after(long_fit_all, survival_fit_all, min_upper)
  cap <- max(max_multiple * setup$last_time, min_upper, if (is.finite(flat_after)) flat_after)
  upper <- max(c(needed, min_upper))
  if (upper > cap) {
    ### only worth a warning when the conditional survival beyond the cap is
    ### material (it used to fire whenever it exceeded tail_prob, e.g. for
    ### an ordinary Weibull-like fit with 0.1% of the mass left at the cap),
    ### and only without an event-time cap, where evaluating the sub-models
    ### at the bound for every later event time is an approximation
    left <- if (is.finite(flat_after)) 0 else unlist(lapply(setup$groups, function(g) {
      H <- cumulative_baseline_at(g$cum_basehaz, c(prediction_time, cap))
      r <- exp(setup$lp[g$patients])
      frail <- frailty_params_subset(setup$frailty, g$patients)
      frailty_survival(diff(H) * r, frail$shape, frail$rate + H[1] * r)
    }))
    left <- max(c(left[is.finite(left)], 0))
    if (left > warn_prob) {
      warning(sprintf(paste0(
        "The survival sub-model's extrapolated baseline hazard is so flat that up to %.1f%% of ",
        "a patient's conditional survival probability lies beyond %g (%g x the last follow-up ",
        "time), where the integration grid ends; the longitudinal sub-model has no event-time cap ",
        "(see fitBJM()'s event_time_cap), so those event times are evaluated at %g."),
        100 * left, cap, max_multiple, cap), call. = FALSE)
    }
    upper <- cap
  }
  upper
}

#' Time after which the sub-models no longer depend on the event time
#'
#' @description With \code{fitBJM()}'s \code{event_time_cap} \eqn{\tau}, an
#' event time \eqn{T > \tau} enters the longitudinal sub-model at \eqn{\tau},
#' and a backward-time term at \eqn{\min(T - s, \tau)} for a visit at
#' \eqn{s} (see \code{capped_model_frame()}); the event-type model holds its
#' time effect at \code{cr_time_cap} or the event-time cap. Past the returned
#' time, \eqn{f(Y \mid T)} and \eqn{P(D \mid T)} are therefore constant in
#' \eqn{T}, so the part of an integral over \eqn{T} beyond it is the
#' integrand there times the survival probability.
#' @param long_fit_all,survival_fit_all The sub-models.
#' @param latest_visit The latest visit time the longitudinal densities are
#'   evaluated at (the history, or a predicted biomarker's time).
#' @return A single number, \code{Inf} if some sub-model has no cap.
#' @keywords internal
event_time_flat_after <- function(long_fit_all, survival_fit_all, latest_visit) {
  lfit <- long_fit_all$lfit
  if (is.null(lfit)) return(Inf)
  cap_of <- function(x) if (is.null(x) || !is.finite(x)) Inf else x
  caps <- vapply(lfit, function(f) cap_of(f$event_time_cap), numeric(1))
  backward <- any(vapply(lfit, function(f) !is.null(f$event_time_cap_backward), logical(1)))
  flat <- max(caps) + if (backward) max(latest_visit, 0) else 0
  if (length(survival_fit_all$form_conditional_cr) != 0) {
    flat <- max(flat, min(cap_of(survival_fit_all$cr_time_cap), cap_of(survival_fit_all$glm_fit$event_time_cap)))
  }
  flat
}

#' Per-patient pieces of the marginal survival model
#'
#' @description Shared by \code{integration_upper_bound()} and
#' \code{prepare_infinity_grid()}: each at-risk patient's Cox linear
#' predictor (\code{reference = "zero"}, \code{NA} if a covariate is
#' missing), and the patients grouped by the baseline cumulative hazard
#' they use (one group, or one per stratum of a stratified model).
#'
#' @return A list with \code{lp}, \code{groups} (each a list with
#' \code{cum_basehaz} and \code{patients}, indices into \code{lp}),
#' \code{last_time} (the last time in the data \code{survivalSub()} was fit on),
#' and \code{frailty} (each patient's gamma frailty shape and rate, see
#' \code{frailty_params()}; \code{NULL} without a frailty term).
#' @keywords internal
conditional_survival_setup <- function(data_predict_all, long_fit_all, survival_fit_all) {
  num <- as.character(nlme::splitFormula(long_fit_all$long_sub_random[[1]], "|")[[2]])[2]
  data.surv <- data_predict_all[[1]][!duplicated(data_predict_all[[1]][[num]]), , drop = FALSE]
  cum_basehaz_all <- survival_cum_basehaz(survival_fit_all)

  lp <- survival_lp(survival_fit_all, data.surv)
  patient_strata <- survival_patient_strata(survival_fit_all, data.surv)
  if (is.null(patient_strata)) {
    groups <- list(list(cum_basehaz = cum_basehaz_all[, c("hazard", "time")],
                        patients = seq_along(lp)))
  } else {
    groups <- lapply(intersect(unique(patient_strata), as.character(cum_basehaz_all$strata)), function(s)
      list(cum_basehaz = cum_basehaz_all[cum_basehaz_all$strata == s, c("hazard", "time")],
           patients = which(patient_strata == s)))
  }
  ### the last follow-up time (the baseline table of an interval-censored fit
  ### extends beyond it)
  list(lp = lp, groups = groups, last_time = survival_max_followup(survival_fit_all),
       frailty = frailty_params(survival_fit_all, data.surv))
}

#' Time by which conditional survival falls below a threshold
#'
#' @description Helper for \code{integration_upper_bound()}: for each linear
#' predictor in \code{lp}, the earliest time \eqn{t > s} with
#' \eqn{\exp(-(H_0(t) - H_0(s)) e^{lp}) <} \code{tail_prob}, where
#' \eqn{H_0} is the tabulated baseline cumulative hazard and, past its last
#' time, the same linear extrapolation \code{cumulative_baseline_at()} uses.
#' \code{Inf} if the extrapolated hazard is 0.
#'
#' @param cum_basehaz A data frame with columns \code{hazard} and \code{time}.
#' @param lp Linear predictors (\code{reference = "zero"}).
#' @param s The prediction time.
#' @param tail_prob The survival threshold.
#' @param frailty Optional gamma frailty shape and rate per element of
#'   \code{lp} (see \code{frailty_params()}): the conditional survival is
#'   then \eqn{((b + x(t)) / (b + x(s)))^{-a}}, \eqn{x = H_0 e^{lp}}, whose
#'   tail is heavier.
#' @return A numeric vector, one time per element of \code{lp}.
#' @keywords internal
tail_time <- function(cum_basehaz, lp, s, tail_prob, frailty = NULL) {
  cum_basehaz <- cum_basehaz[order(cum_basehaz$time), c("hazard", "time")]
  slope <- extrapolation_slope(cum_basehaz)
  last <- nrow(cum_basehaz)
  H_s <- cumulative_baseline_at(cum_basehaz, s)
  target <- if (is.null(frailty)) {
    H_s - log(tail_prob) / exp(lp)
  } else {
    r <- exp(lp)
    H_s + (frailty$rate + H_s * r) * expm1(-log(tail_prob) / frailty$shape) / r
  }
  after <- cum_basehaz$time > s
  vapply(target, function(h) {
    if (is.na(h)) return(NA_real_)
    hit <- which(after & cum_basehaz$hazard >= h)
    if (length(hit) > 0) return(cum_basehaz$time[hit[1]])
    if (slope <= 0) return(Inf)
    max(s, cum_basehaz$time[last]) +
      (h - max(H_s[1], cum_basehaz$hazard[last])) / slope
  }, numeric(1))
}

#' Build the prediction-to-infinity integration grid and marginal survival
#'
#' @description Shared helper for \code{predictRisk} and
#' \code{dynamicPredictionBio}: builds the numerical-integration grid from
#' \code{prediction_time} out to \code{upper_bound}, and evaluates the
#' marginal survival function \code{S(T)} over it.
#'
#' The \code{bandcount2 + 1} intervals are spaced by probability, not by
#' time: each holds an equal share of the at-risk patients' (averaged)
#' model-based conditional survival mass beyond \code{prediction_time}. The
#' upper bound sits far out in the tail (see
#' \code{integration_upper_bound()}), so equally spaced intervals would spend
#' most of the grid where there is almost no mass and converge more slowly
#' as \code{bandcount2} grows. The first interval starts exactly at
#' \code{prediction_time}; the previous equally spaced grid started half an
#' interval earlier, counting mass from before the prediction time. Each
#' grid point is its interval's mean event time under the survival
#' sub-model (see \code{cell_centers()}).
#'
#' After those intervals comes one more, open cell, from \code{upper_bound}
#' to infinity, holding the rest of the survival probability, \eqn{S(u \mid
#' x)} with \eqn{u} = \code{upper_bound}, at the grid point \eqn{u} (see
#' \code{integration_upper_bound()}: exact for a fit with an event-time cap).
#' It used to be left out, so every integral over the grid stopped at
#' \eqn{u}.
#'
#' @param setup Optional: \code{conditional_survival_setup()} for the
#'   patients, if already computed.
#' @return A list with \code{predict.time.infinity} (the grid points, one per
#' cell), \code{predict.time.infinity.1} (the cell edges, the last one
#' \code{Inf}), and \code{S_T_all_infinity} (each cell's survival
#' probability, one column per patient).
#' @keywords internal
prepare_infinity_grid <- function(data_predict_all, long_fit_all, survival_fit_all,
                                   prediction_time, upper_bound, bandcount2, setup = NULL) {
  n_intervals <- bandcount2 + 1
  if (is.null(setup)) setup <- conditional_survival_setup(data_predict_all, long_fit_all, survival_fit_all)
  edges <- equal_mass_edges(data_predict_all, long_fit_all, survival_fit_all,
                            prediction_time, upper_bound, n_intervals, setup = setup)
  S_edges <- marginal_survival(data_predict_all, long_fit_all, survival_fit_all, l_i = edges)
  predict.time.infinity.1 = c(edges, Inf)
  predict.time.infinity = cell_centers(data_predict_all, long_fit_all, survival_fit_all,
                                       predict.time.infinity.1, setup = setup)
  S_T_all_infinity = rbind(-diff(S_edges), S_edges[length(edges), , drop = FALSE])

  list(predict.time.infinity = predict.time.infinity,
       predict.time.infinity.1 = predict.time.infinity.1,
       S_T_all_infinity = S_T_all_infinity)
}

#' Points the cells of an event-time grid are evaluated at
#'
#' @description Each cell's midpoint, and for the open cell beyond the end
#' of the grid (an upper edge of \code{Inf}, see
#' \code{prepare_infinity_grid()}) its lower edge.
#' @param edges Increasing cell edges, the last possibly \code{Inf}.
#' @param lower,upper Alternatively, the cells' lower and upper edges.
#' @return One point per cell.
#' @keywords internal
cell_points <- function(edges, lower = edges[-length(edges)], upper = edges[-1]) {
  ifelse(is.finite(upper), (lower + upper) / 2, lower)
}

#' Event times the cells of an event-time grid are evaluated at
#'
#' @description The integrals over the event time weight the sub-models,
#' evaluated at one event time per cell, by the survival sub-model's
#' probability of the cell. That time is the cell's mean event time under
#' the survival sub-model: the at-risk patients' distributions given
#' survival to the grid's first edge, averaged over the patients (the EM
#' places its cells the same way, see \code{censored_cells()}). Within the
#' follow-up the Breslow baseline is a step function, so all of a cell's
#' probability sits at the event times in it, and a cell holding one event
#' time is evaluated exactly there. The midpoints used before
#' (\code{cell_points()}) could lie far from them: the cell holding the last
#' event time also spanned the stretch without events from it to the last
#' follow-up time, and as its edges are set by probability (see
#' \code{equal_mass_edges()}) it did not get narrower as the grid was
#' refined, so the integrals did not converge. In \code{pbc3} a risk was off
#' by up to 0.3\%, and by up to 3\% (0.014) with the events after year 7
#' taken as censored. A cell without probability keeps its midpoint, and
#' the open cell beyond the grid (an upper edge of \code{Inf}) its lower
#' edge.
#' @param data_predict_all,long_fit_all,survival_fit_all The patients and
#'   sub-models, as for \code{conditional_survival_setup()}.
#' @param edges Increasing cell edges, the last possibly \code{Inf}.
#' @param setup Optional: \code{conditional_survival_setup()} for them,
#'   if already computed.
#' @param n_fine Points of the fine grid beyond the baseline table, where
#'   the extrapolated baseline spreads the probability out.
#' @return One event time per cell.
#' @keywords internal
cell_centers <- function(data_predict_all, long_fit_all, survival_fit_all, edges, setup = NULL,
                         n_fine = 1000) {
  points <- cell_points(edges)
  last <- max(c(0, which(is.finite(edges[-1]))))
  if (last == 0 || edges[last + 1] <= edges[1]) return(points)
  from <- edges[1]
  hi <- edges[last + 1]
  if (is.null(setup)) setup <- conditional_survival_setup(data_predict_all, long_fit_all, survival_fit_all)
  num <- den <- numeric(length(edges) - 1)
  for (g in setup$groups) {
    usable <- is.finite(setup$lp[g$patients])
    if (!any(usable)) next
    r <- exp(setup$lp[g$patients][usable])
    frail <- frailty_params_subset(setup$frailty, g$patients[usable])
    cbh <- g$cum_basehaz[order(g$cum_basehaz$time), c("hazard", "time")]
    t_last <- cbh$time[nrow(cbh)]
    jumps <- cbh$time[c(cbh$hazard[1] > 0, diff(cbh$hazard) > 0)]
    ### every jump of the table is among the points t, so the probability of
    ### (t[m - 1], t[m]] sits at t[m]; beyond the table the extrapolated
    ### baseline spreads it out, and a fine grid's midpoints stand in for it
    t <- sort(unique(c(edges[seq_len(last + 1)], jumps[jumps > from & jumps < hi],
                       if (hi > t_last) seq(max(from, t_last), hi, length.out = n_fine + 1))))
    H <- cumulative_baseline_at(cbh, t)
    surv <- rowSums(frailty_survival(outer(pmax(H - H[1], 0), r), frail$shape, frail$rate + H[1] * r))
    mass <- pmax(-diff(surv), 0)
    right <- t[-1]
    at <- ifelse(right <= t_last, right, (right + t[-length(t)]) / 2)
    sums <- rowsum(cbind(at * mass, mass), findInterval(right, edges, left.open = TRUE))
    k <- as.integer(rownames(sums))
    num[k] <- num[k] + sums[, 1]
    den[k] <- den[k] + sums[, 2]
  }
  has_mass <- den > 0
  points[has_mass] <- num[has_mass] / den[has_mass]
  points
}

#' Event times drawn beyond the end of the event-time grid
#'
#' @description For a draw in the open cell of the event-time grid, from
#' \code{upper_bound} to infinity (see \code{prepare_infinity_grid()}):
#' event times from the survival sub-model given \eqn{T >}
#' \code{upper_bound}. The cell's weight evaluates the other sub-models at
#' its lower edge, so within it the event time follows the survival
#' sub-model alone. The baseline cumulative hazard (the same step
#' function and linear extrapolation as \code{cumulative_baseline_at()}) is
#' inverted (\code{invert_cum_basehaz()}) at \eqn{H_0(u) + E / (Z e^{lp})},
#' \eqn{E} standard exponential, \eqn{u} = \code{upper_bound}. The frailty
#' \eqn{Z} is 1 without a frailty term, the given \code{z}, or else a draw
#' from the patient's frailty distribution given survival to \eqn{u}
#' (gamma with shape \eqn{a} and rate \eqn{b + H_0(u) e^{lp}}). \code{Inf}
#' when the extrapolated hazard is 0 (the event never comes).
#' @param setup Output of \code{conditional_survival_setup()}.
#' @param patient The patient's index in \code{setup$lp}.
#' @param n The number of draws.
#' @param upper_bound The open cell's lower edge.
#' @param z Optional frailty values, one per draw.
#' @return \code{n} event times.
#' @keywords internal
draw_beyond_grid <- function(setup, patient, n, upper_bound, z = NULL) {
  g <- Find(function(g) patient %in% g$patients, setup$groups)
  if (is.null(g) || n == 0) return(rep(NA_real_, n))
  r <- exp(setup$lp[patient])
  H_u <- cumulative_baseline_at(g$cum_basehaz, upper_bound) * r
  if (is.null(z)) {
    frail <- frailty_params_subset(setup$frailty, patient)
    z <- if (is.null(frail)) rep(1, n) else stats::rgamma(n, shape = frail$shape, rate = frail$rate + H_u)
  }
  invert_cum_basehaz(g$cum_basehaz, (H_u + stats::rexp(n) / z) / r)
}

#' Event times drawn within cells of the event-time grid
#'
#' @description For draws that fell in finite cells \eqn{(a, b]} of the
#' event-time grid: event times from the survival sub-model given
#' \eqn{a < T \le b}. The baseline cumulative hazard is inverted
#' (\code{invert_cum_basehaz()}) at a draw from its distribution between
#' \eqn{H_0(a)} and \eqn{H_0(b)}. Within the follow-up the Breslow
#' baseline is a step function, so the draws are the cell's event times,
#' each with its probability; beyond it they are spread over the cell by the
#' extrapolated baseline. They used to be uniform over the cell, which put
#' some in a stretch without events (e.g. from the last event time to the
#' last follow-up time), where the survival sub-model has none. With a
#' frailty, the draws are given \code{z} (one per draw) or else averaged
#' over the patient's frailty distribution (see \code{frailty_params()}).
#' A cell without probability gives a uniform draw over it.
#' @param setup Output of \code{conditional_survival_setup()}.
#' @param patient The patient's index in \code{setup$lp}.
#' @param lower,upper The cells' edges, one pair per draw (finite).
#' @param z Optional frailty values, one per draw.
#' @return One event time per draw.
#' @keywords internal
draw_within_cells <- function(setup, patient, lower, upper, z = NULL) {
  u <- stats::runif(length(lower))
  uniform <- lower + u * (upper - lower)
  g <- Find(function(g) patient %in% g$patients, setup$groups)
  r <- exp(setup$lp[patient])
  if (length(lower) == 0 || is.null(g) || !is.finite(r)) return(uniform)
  H_lo <- cumulative_baseline_at(g$cum_basehaz, lower)
  H_hi <- cumulative_baseline_at(g$cum_basehaz, upper)
  frail <- frailty_params_subset(setup$frailty, patient)
  if (is.null(frail) || !is.null(z)) {
    ### the cumulative hazard given T > a: exponential with rate r z
    rz <- r * (if (is.null(z)) 1 else z)
    q <- -expm1(-rz * (H_hi - H_lo))
    h <- H_lo - log1p(-u * q) / rz
  } else {
    ### averaged over the gamma frailty: Lomax given T > a
    B <- frail$rate + r * H_lo
    q <- -expm1(-frail$shape * log1p(r * (H_hi - H_lo) / B))
    h <- H_lo + B / r * expm1(-log1p(-u * q) / frail$shape)
  }
  t <- invert_cum_basehaz(g$cum_basehaz, h)
  ifelse(is.finite(q) & q > 0 & is.finite(t), pmin(pmax(t, lower), upper), uniform)
}

#' Interval edges holding equal conditional survival mass
#'
#' @description Helper for \code{prepare_infinity_grid()}: \code{n_intervals
#' + 1} edges from \code{prediction_time} to \code{upper_bound} such that the
#' average, over at-risk patients, of \eqn{S(t \mid x) / S(s \mid x)} drops
#' by the same amount across every interval. Falls back to equally spaced
#' edges if no patient has a usable linear predictor.
#'
#' @param setup Optional: \code{conditional_survival_setup()} for the
#'   patients, if already computed.
#' @return A strictly increasing numeric vector of length \code{n_intervals + 1}.
#' @keywords internal
equal_mass_edges <- function(data_predict_all, long_fit_all, survival_fit_all,
                             prediction_time, upper_bound, n_intervals, setup = NULL) {
  uniform <- seq(prediction_time, upper_bound, length.out = n_intervals + 1)
  if (is.null(setup)) setup <- conditional_survival_setup(data_predict_all, long_fit_all, survival_fit_all)
  fine <- seq(prediction_time, upper_bound, length.out = max(2000, 20 * n_intervals))
  surv_sum <- 0
  n_used <- 0
  for (g in setup$groups) {
    lp <- setup$lp[g$patients]
    usable <- is.finite(lp)
    lp <- lp[usable]
    if (length(lp) == 0) next
    frail <- frailty_params_subset(setup$frailty, g$patients[usable])
    H <- cumulative_baseline_at(g$cum_basehaz, c(prediction_time, fine))
    dH <- pmax(H[-1] - H[1], 0)
    r <- exp(lp)
    surv_sum <- surv_sum + rowSums(frailty_survival(outer(dH, r), frail$shape, frail$rate + H[1] * r))
    n_used <- n_used + length(lp)
  }
  if (n_used == 0) return(uniform)
  G <- cummin(surv_sum / n_used)  # conditional survival, forced non-increasing
  if (G[1] - G[length(G)] <= 0) return(uniform)
  levels <- seq(G[1], G[length(G)], length.out = n_intervals + 1)
  keep <- !duplicated(G)  # approx() needs distinct x
  edges <- stats::approx(rev(G[keep]), rev(fine[keep]), xout = levels, ties = "ordered")$y
  edges[1] <- prediction_time
  edges[length(edges)] <- upper_bound
  ### guard against flat stretches of G producing repeated edges
  if (any(diff(edges) <= 0)) {
    edges <- sort(unique(c(edges, uniform)))
    edges <- edges[round(seq(1, length(edges), length.out = n_intervals + 1))]
  }
  edges
}

#' Per-patient shift for exponentiating log densities
#'
#' @description The conditional-density helpers (\code{conditionalYT()} and
#' relatives) return log densities, one column per patient. Every quantity
#' a prediction needs is a ratio of sums of those densities within one
#' patient, so any per-patient constant cancels: this returns, for each
#' patient, the largest finite log density across all the matrices given,
#' to subtract before exponentiating (see \code{exp_shifted()}). Without it
#' the densities -- whose scale is the determinant of a covariance matrix
#' that grows with the number of observations and with the biomarkers'
#' units -- underflowed to 0 or overflowed to \code{Inf}.
#'
#' @param ... Matrices of log densities, rows = grid points, columns =
#'   patients (all with the same columns).
#' @return A numeric vector, one shift per patient (\code{0} for a patient
#'   with no finite value).
#' @keywords internal
patient_log_shift <- function(...) {
  stacked <- do.call(rbind, list(...))
  apply(stacked, 2, function(x) {
    x <- x[is.finite(x)]
    if (length(x) == 0) 0 else max(x)
  })
}

#' Exponentiate log densities after a per-patient shift
#'
#' @param log_density A matrix of log densities, columns = patients.
#' @param shift Per-patient shifts, from \code{patient_log_shift()}.
#' @return \code{exp(log_density - shift)}, column-wise.
#' @keywords internal
exp_shifted <- function(log_density, shift) {
  exp(log_density - rep(shift, each = nrow(log_density)))
}

#' Normalize a risk-probability ratio into a valid probability
#'
#' @description Shared helper for \code{predictRisk} and
#' \code{dynamicPredictionBio}: divides summed predicted-event mass by
#' summed total mass and clamps the result to \code{[0, 1]}.
#'
#' @return A numeric vector of risk probabilities in \code{[0, 1]}.
#' @keywords internal
clamp_risk_prob <- function(numerator_sum, denominator_sum) {
  risk.prob <- numerator_sum / denominator_sum
  risk.prob[risk.prob > 1] = 1
  risk.prob[risk.prob < 0] = 0
  risk.prob
}

#' Compare two prediction results' plain numeric-vector fields
#'
#' @description Shared comparison logic for \code{checkBandcountConvergence()}
#' and the \code{"auto"} bandcount support in \code{predictRisk()}/
#' \code{dynamicPredictionBio()}: only plain numeric vectors (no \code{dim})
#' that have the same length in both results are compared. This naturally
#' skips fields whose *size* is itself controlled by the bandcount being
#' varied (e.g. \code{dynamicPredictionBio()}'s \code{Y_density} matrix and
#' \code{Y_all} grid, whose resolution is exactly what \code{bandcount3}
#' sets), while still comparing the actual per-patient estimates derived
#' from them (\code{risk_prob_1}/\code{risk_prob_2}, \code{Y_predict}).
#' @return A list with \code{max} (the largest relative change across all
#' comparable fields, or \code{NA} if none were comparable) and
#' \code{by_field} (a named numeric vector, one entry per comparable
#' field).
#' @keywords internal
max_relative_diff <- function(result_a, result_b) {
  is_comparable <- function(x) is.numeric(x) && is.null(dim(x))
  common_fields <- intersect(
    names(result_a)[vapply(result_a, is_comparable, logical(1))],
    names(result_b)[vapply(result_b, is_comparable, logical(1))]
  )
  by_field <- c()
  for (field in common_fields) {
    a <- result_a[[field]]
    b <- result_b[[field]]
    if (length(a) == 0 || length(a) != length(b)) next
    ### a predicted biomarker value is compared on the scale of its own
    ### predictive distribution: relative to |value| alone, a value near 0
    ### (e.g. a centred or log-scale biomarker) turned a negligible absolute
    ### change into a large "relative" one and auto-tuning never converged.
    scale <- if (field == "Y_predict") predictive_sd(result_b) else 0
    by_field[field] <- max(abs(a - b) / pmax(abs(a), scale, 1e-8), na.rm = TRUE)
  }
  list(max = if (length(by_field) == 0) NA_real_ else max(by_field), by_field = by_field)
}

#' Standard deviation of each patient's predictive distribution
#'
#' @description Helper for \code{max_relative_diff()}: from a
#' \code{dynamicPredictionBio()}-style result (\code{Y_density}, one column
#' per patient, tabulated on \code{Y_all}), the standard deviation of each
#' patient's predicted biomarker distribution. \code{0} if the result has no
#' density.
#'
#' @param result A prediction result.
#' @return A numeric vector, one per patient, or \code{0}.
#' @keywords internal
predictive_sd <- function(result) {
  if (is.null(result$Y_density) || is.null(result$Y_all)) return(0)
  y <- as.numeric(result$Y_all)
  apply(as.matrix(result$Y_density), 2, function(d) {
    w <- d / sum(d)
    if (!all(is.finite(w))) return(0)
    m <- sum(w * y)
    sqrt(sum(w * (y - m)^2))
  })
}

#' Starting values for "auto" bandcount doubling
#'
#' @description The built-in starting point \code{auto_tune_bandcount()}
#' doubles from for each bandcount argument. \code{bandcount1}/
#' \code{bandcount2}/\code{bandcount3} used to default to fixed numbers
#' (\code{10}, \code{40}, and \code{300} respectively, across
#' \code{predictRisk()}/\code{dynamicPredictionBio()}); those same
#' numbers are reused here as the starting point for auto-tuning, so that
#' the first call \code{auto_tune_bandcount()} makes matches what a caller
#' relying on the old fixed defaults would have gotten. This cannot instead
#' be read off \code{formals(predict_fun)}, because that default is now the
#' literal string \code{"auto"} itself. The \code{bandcount3} start was
#' lowered from 300 to 100 when its grid started covering only where the
#' predictive densities are not negligible (see
#' \code{continuous_value_grid()}): 100 points there are finer than 300
#' were over the old fixed, wide range.
#' @keywords internal
bandcount_auto_start <- c(bandcount1 = 10, bandcount2 = 40, bandcount3 = 100)

#' Auto-select "auto" bandcount arguments by doubling until convergence
#'
#' @description Shared implementation backing \code{bandcount1}/
#' \code{bandcount2}/\code{bandcount3 = "auto"} support in
#' \code{predictRisk()}/\code{dynamicPredictionBio()}, and the
#' bandcount pre-resolution done once, up front, by \code{predictPlot()}/
#' \code{riskPlot()} (so their internal horizon/landmark loops do not repeat
#' the auto-tuning search on every iteration).
#'
#' Starts every argument named in \code{auto_names} at its entry in
#' \code{bandcount_auto_start()}, doubles all of them together each round,
#' and compares consecutive results with \code{max_relative_diff()} until
#' the largest relative change drops below \code{tol}, or \code{max_rounds}
#' extra doublings have been tried -- a hard cap, so this never loops
#' indefinitely: at most \code{max_rounds + 1} calls to \code{predict_fun}
#' (the default \code{max_rounds = 2} means at most 3 calls). If the cap is
#' hit without converging, a warning is issued and the result/bandcount at
#' the largest value tried is returned anyway, rather than erroring, so
#' automated pipelines are not interrupted.
#'
#' @param predict_fun \code{predictRisk} or \code{dynamicPredictionBio}.
#' @param args A named list of all of \code{predict_fun}'s arguments
#' (typically \code{as.list(environment())} captured right after argument
#' validation, before any other local variables are created).
#' @param auto_names Character vector naming which element(s) of \code{args}
#' to auto-tune (e.g. \code{"bandcount1"}, or \code{c("bandcount1", "bandcount2")}).
#' @return A list with \code{result} (\code{predict_fun}'s return value at
#' the resolved bandcount) and \code{bandcount} (a named list of the
#' resolved numeric bandcount value(s), one per element of \code{auto_names}).
#' @keywords internal
auto_tune_bandcount <- function(predict_fun, args, auto_names, tol = 0.01, max_rounds = 2, multiplier = 2) {
  for (n in auto_names) {
    args[[n]] <- unname(bandcount_auto_start[n])
  }
  ### the caller has already warned about patients it cannot predict (or
  ### predicts without measurements) before getting here; the repeated
  ### predictions below would warn again, once per call
  predict_fun_quiet <- function(...) {
    withCallingHandlers(predict_fun(...), warning = function(w) {
      if (grepl("have no non-missing measurement", conditionMessage(w), fixed = TRUE) ||
          grepl("have no biomarker measurement up to", conditionMessage(w), fixed = TRUE) ||
          grepl("have no row in data_predict_all[[1]]", conditionMessage(w), fixed = TRUE) ||
          grepl("a missing value of a covariate of the survival sub-model", conditionMessage(w), fixed = TRUE) ||
          grepl("was fit with the frailty of a survival sub-model", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    })
  }

  prev_result <- do.call(predict_fun_quiet, args)
  round_i <- 0
  repeat {
    scaled_args <- args
    for (n in auto_names) scaled_args[[n]] <- scaled_args[[n]] * multiplier
    new_result <- do.call(predict_fun_quiet, scaled_args)
    round_i <- round_i + 1

    comparison <- max_relative_diff(prev_result, new_result)
    converged <- !is.na(comparison$max) && comparison$max < tol

    args <- scaled_args
    prev_result <- new_result

    if (converged || round_i >= max_rounds) {
      if (!converged) {
        warning(sprintf(paste0(
          "Auto-selected bandcount (%s) had not converged (max relative change %s) after ",
          "%d doubling(s) from the default; returning the result at the largest value tried ",
          "(%s). Pass an explicit, larger bandcount if you need tighter convergence, or use ",
          "checkBandcountConvergence() to investigate further."
        ), paste(auto_names, collapse = "/"),
           if (is.na(comparison$max)) "NA" else format(comparison$max, digits = 3),
           round_i,
           paste(sprintf("%s = %s", auto_names, unlist(args[auto_names])), collapse = ", ")
        ), call. = FALSE)
      }
      break
    }
  }
  list(result = prev_result, bandcount = args[auto_names])
}

#' Auto-select "auto" bandcount3 for a single biomarker's per-marker step
#'
#' @description \code{dynamicPredictionBioAll()}'s counterpart to
#' \code{auto_tune_bandcount()}: \code{bandcount3} only controls
#' \code{compute_bio_marker_step()}'s own candidate-value grid (\code{Y_all}),
#' not the shared step, so it is tuned per biomarker by re-calling
#' \code{compute_bio_marker_step()} directly against an already-computed
#' \code{shared} object (from \code{compute_bio_shared_step()}), rather than
#' re-running the whole \code{dynamicPredictionBio()} pipeline -- which would
#' recompute the shared denominator on every doubling round, for every
#' biomarker, exactly the redundant work \code{dynamicPredictionBioAll()} is
#' meant to avoid. Same doubling-until-stable check as
#' \code{auto_tune_bandcount()} (compares \code{Y_predict} via
#' \code{max_relative_diff()}, capped at \code{max_rounds} doublings, warns
#' instead of erroring if not converged by then).
#'
#' @param shared Output of \code{compute_bio_shared_step()}.
#' @inheritParams compute_bio_marker_step
#' @return A list with \code{result} (\code{compute_bio_marker_step()}'s
#' return value at the resolved \code{bandcount3}) and \code{bandcount3}
#' (the resolved numeric value).
#' @keywords internal
auto_tune_marker_bandcount3 <- function(shared, bio_i, long_fit_all, survival_fit_all,
                                         prediction_time, horizon, time_variable,
                                         survival_variable_all, survival_trans_function,
                                         tol = 0.01, max_rounds = 2, multiplier = 2) {
  bandcount3 <- unname(bandcount_auto_start["bandcount3"])
  prev_result <- compute_bio_marker_step(shared, bio_i, long_fit_all, survival_fit_all,
                                          prediction_time, horizon, time_variable,
                                          survival_variable_all, survival_trans_function, bandcount3)
  round_i <- 0
  repeat {
    bandcount3 <- bandcount3 * multiplier
    new_result <- compute_bio_marker_step(shared, bio_i, long_fit_all, survival_fit_all,
                                           prediction_time, horizon, time_variable,
                                           survival_variable_all, survival_trans_function, bandcount3)
    round_i <- round_i + 1

    comparison <- max_relative_diff(prev_result, new_result)
    converged <- !is.na(comparison$max) && comparison$max < tol

    prev_result <- new_result

    if (converged || round_i >= max_rounds) {
      if (!converged) {
        warning(sprintf(paste0(
          "Auto-selected bandcount3 for biomarker %d had not converged (max relative change %s) ",
          "after %d doubling(s) from the default; returning the result at the largest value tried ",
          "(bandcount3 = %s). Pass an explicit, larger bandcount3 if you need tighter convergence."
        ), bio_i,
           if (is.na(comparison$max)) "NA" else format(comparison$max, digits = 3),
           round_i, bandcount3
        ), call. = FALSE)
      }
      break
    }
  }
  list(result = prev_result, bandcount3 = bandcount3)
}

#' Integration grid between the last negative visit and the prediction time
#'
#' @description Interval-censored fits only. With interval censoring an
#' event is only detected at the next visit, so at \code{prediction_time}
#' \eqn{s} a patient is known to be event-free only up to their last visit
#' \eqn{V \le s} (taken to be the time of their last measurement up to
#' \eqn{s}), not up to \eqn{s} itself. Conditioning on \eqn{T > V} instead of
#' \eqn{T > s} adds the stretch \eqn{(V, s]} to the denominator of every
#' prediction. This builds, for each patient, \code{n} equal intervals
#' tiling their own \eqn{(V, s]} -- the stretch differs per patient, so the
#' grid does too -- and the survival model's probability of each.
#'
#' Returns \code{NULL} for a right-censored fit (an event is observed when it
#' happens, so \eqn{V = s}) and when every patient was seen at \eqn{s}, so
#' callers keep their right-censored code path unchanged.
#'
#' @param data_predict_all At-risk prediction data (list of data frames).
#' @param long_fit_all Output of \code{longitudinalSub()}.
#' @param survival_fit_all Output of \code{survivalSub()}.
#' @param prediction_time The prediction time \eqn{s}.
#' @param time_variable Visit-time column.
#' @param n Grid intervals per patient.
#' @return \code{NULL}, or a list with \code{last_visit} (\eqn{V}, one per
#'   patient), \code{mids} and \code{S} (\code{n} x patients matrices of
#'   the times the intervals are evaluated at, their mean event times (see
#'   \code{cell_centers()}), and their probabilities; zero probability for a
#'   patient with \eqn{V = s}), and \code{eval(fun)}, which calls
#'   \code{fun(data_j, l_i)} once per patient with a gap (\code{data_j} the
#'   patient's rows, \code{l_i} those times) and binds the resulting one-column results
#'   into an \code{n} x patients matrix (filled with \code{fill}, \code{-Inf}
#'   by default for log densities, for patients without a gap). \code{fun}
#'   may also return a (nested) list of such columns, in which case
#'   \code{eval()} returns the matching list of matrices.
#' @keywords internal
interval_gap_grid <- function(data_predict_all, long_fit_all, survival_fit_all,
                              prediction_time, time_variable, n) {
  if (!is_interval_censored(survival_fit_all)) return(NULL)
  id <- as.character(nlme::splitFormula(long_fit_all$long_sub_random[[1]], "|")[[2]])[2]
  patient_ids <- prediction_patient_ids(data_predict_all, long_fit_all)
  response_names <- longitudinal_response_names(long_fit_all)
  times <- do.call(rbind, lapply(seq_along(data_predict_all), function(i) {
    d <- data_predict_all[[i]]
    measured <- if (response_names[i] %in% names(d)) !is.na(d[[response_names[i]]]) else
      rep(FALSE, nrow(d))
    data.frame(id = as.character(d[[id]]), time = d[[time_variable]], measured = measured,
               stringsAsFactors = FALSE)
  }))
  ### the last measurement: not the row kept for a biomarker the patient
  ### has no measurement of (see drop_missing_longitudinal()), except for a
  ### patient without any measurement, whose one row prepare_risk_data() set
  ### to their last visit
  last_visit <- tapply(times$time[times$measured], times$id[times$measured], max)[patient_ids]
  any_row <- tapply(times$time, times$id, max)[patient_ids]
  last_visit[is.na(last_visit)] <- any_row[is.na(last_visit)]
  last_visit <- pmin(last_visit, prediction_time)
  has_gap <- last_visit < prediction_time
  if (!any(has_gap)) return(NULL)

  patient_data <- function(j) {
    lapply(data_predict_all, function(d) d[as.character(d[[id]]) == patient_ids[j], , drop = FALSE])
  }
  P <- length(patient_ids)
  mids <- matrix(prediction_time, n, P)
  S <- matrix(0, n, P)
  for (j in which(has_gap)) {
    edges <- seq(last_visit[j], prediction_time, length.out = n + 1)
    mids[, j] <- cell_centers(patient_data(j), long_fit_all, survival_fit_all, edges)
    S[, j] <- marginalT(patient_data(j), long_fit_all, survival_fit_all, l_i = edges)[, 1]
  }
  eval_gap <- function(fun, fill = -Inf) {
    cols <- lapply(seq_len(P), function(j) {
      if (has_gap[j]) fun(patient_data(j), mids[, j]) else NULL
    })
    template <- cols[[which(has_gap)[1]]]
    # bind the per-patient one-column results leaf by leaf, keeping the
    # (possibly nested) list structure fun returns
    combine <- function(get) {
      leaf <- get(template)
      if (is.list(leaf)) {
        return(lapply(seq_along(leaf), function(k) combine(function(x) get(x)[[k]])))
      }
      do.call(cbind, lapply(seq_len(P), function(j) {
        if (has_gap[j]) c(get(cols[[j]])) else rep(fill, n)
      }))
    }
    combine(identity)
  }
  list(last_visit = stats::setNames(last_visit, patient_ids), has_gap = has_gap,
       mids = mids, S = S, eval = eval_gap)
}
