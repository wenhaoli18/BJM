#' Filter longitudinal data down to a single patient
#'
#' @description Shared helper for the conditional densities
#' (\code{conditionalYT()}, \code{conditionalYDT()}, their copula versions
#' and \code{linked_long_terms()}): each biomarker's measurements of one
#' patient ID, i.e. the patient's rows of that biomarker's data whose
#' response is not missing. A biomarker the patient has no measurement of
#' contributes no rows, so the density is that of the measurements the
#' patient has: the joint distribution of the random effects integrates out
#' those of the unmeasured biomarker. (The row
#' \code{drop_missing_longitudinal()} keeps for such a patient has a
#' missing response and is skipped here.) A patient without any measurement
#' gets empty data frames, whose density is 1.
#'
#' @param response_names Each biomarker's response column
#'   (\code{longitudinal_response_names()}); \code{NULL} takes every row of
#'   the patient.
#' @return A list with \code{rep_num_i_list}, \code{data_num_i_list} and
#'   \code{rows}, the indices of the rows used in each biomarker's data
#'   frame.
#' @keywords internal
select_patient_longitudinal_data <- function(data.long, num, num_i, n_longitudinal, time_variable,
                                             response_names = NULL) {
  rows <- lapply(seq_len(n_longitudinal), function(i) {
    df <- data.long[[biomarker_frame(data.long, i)]]
    measured <- if (is.null(response_names)) TRUE else !is.na(df[[response_names[i]]])
    which(as.character(df[[num]]) == as.character(num_i) & measured)
  })
  data_num_i_list <- lapply(seq_len(n_longitudinal), function(i)
    data.long[[biomarker_frame(data.long, i)]][rows[[i]], , drop = FALSE])
  list(rep_num_i_list = lapply(rows, function(r) rep(1, length(r))),
       data_num_i_list = data_num_i_list, rows = rows)
}

#' Which data frame holds a biomarker's rows
#'
#' @description \code{data.long} has one data frame per biomarker, or a
#' single one for all of them.
#' @return An index into \code{data.long}.
#' @keywords internal
biomarker_frame <- function(data.long, i) {
  if (length(data.long) == 1) 1L else i
}

#' Response column of each biomarker
#'
#' @description The left-hand side of each \code{long_sub_fixed} formula.
#' @param long_fit_all Output of \code{longitudinalSub()} (or a fit's
#'   \code{long_fit_all}).
#' @return A character vector, one name per biomarker.
#' @keywords internal
longitudinal_response_names <- function(long_fit_all) {
  vapply(long_fit_all$long_sub_fixed, function(f) all.vars(f)[1], character(1))
}

#' Random-effects design matrix for one patient, across all biomarkers
#'
#' @description Shared helper for \code{build_conditional_design()},
#' \code{build_conditional_design_copula()}, and \code{process_variance_factor()}:
#' builds each biomarker's random-effects design from the left-hand side of
#' its own \code{long_sub_random} formula (e.g. \code{~ 1}, \code{~ year},
#' \code{~ year + I(year^2)}) and stacks them block-diagonally, matching the
#' block-diagonal \code{Sigma_fit} built by \code{longitudinalSub()}.
#' Previously this assumed every biomarker had either a random intercept
#' only, or a random intercept plus a slope on \code{time_variable}, so a
#' mix of the two (or any other random-effects formula) failed with
#' "non-conformable arguments".
#'
#' @param data_num_i_list One patient's data, one data frame per biomarker.
#' @param long_sub_random The list of random-effects formulas.
#' @param Sigma The random-effects covariance matrix (\code{Sigma_fit}).
#' @return A matrix with one row per observation (stacked across
#' biomarkers) and one column per random effect.
#' @keywords internal
random_effects_design <- function(data_num_i_list, long_sub_random, Sigma) {
  blocks <- lapply(seq_along(data_num_i_list), function(i) {
    ffk <- nlme::splitFormula(long_sub_random[[i]], "|")[[1]]
    mf <- model.frame(ffk, data_num_i_list[[i]], na.action = stats::na.pass)
    model.matrix(ffk, mf)
  })
  A_i <- as.matrix(Matrix::bdiag(blocks))
  if (ncol(A_i) != nrow(Sigma)) {
    stop(sprintf(
      "The random-effects formulas in long_fit_all$long_sub_random give %d random effect(s), but long_fit_all$Sigma_fit is %d x %d.",
      ncol(A_i), nrow(Sigma), ncol(Sigma)), call. = FALSE)
  }
  A_i
}

#' Build the per-patient longitudinal design matrices
#'
#' @description Shared helper for \code{conditionalYT} and \code{conditionalYDT}:
#' constructs the longitudinal outcome matrix, fixed-effect parameter matrix,
#' and random-effect variance-covariance pieces used by the conditional
#' density quadratic form, for a single patient.
#'
#' @return A list with \code{longitudinal_all_matrix}, \code{parameter_matrix},
#' and \code{cov_fac}, the patient's factored covariance from
#' \code{cov_factor()}.
#' @keywords internal
build_conditional_design <- function(rep_num_i_list, data_num_i_list, lfit, Sigma,
                                      sigma.longitudinal, time_variable, n_longitudinal,
                                      long_sub_random) {
  ####Initialize longitudinal matrix for all biomarkers
  longitudinal_all_matrix <- matrix(0, nrow = sum(sapply(data_num_i_list, nrow)), ncol = n_longitudinal)
  ####Constructing the longitudinal matrix for all biomarkers
  length_y = rep(0, n_longitudinal + 1)
  for (i in 1:n_longitudinal) {
    longname = as.character(formula(lfit[[i]]))[2]
    ### a biomarker the patient has no measurement of has no rows
    length_y[i + 1] = length_y[i] + nrow(data_num_i_list[[i]])
    longitudinal_all_matrix[length_y[i] + seq_len(nrow(data_num_i_list[[i]])), i] <-
      as.numeric(data_num_i_list[[i]][[longname]])
  }

  ####constructing the regression parameters' matrix
  n_lfit_total = 0
  for (i in seq_len(length(lfit))) {
    n_lfit_total = n_lfit_total + length(lfit[[i]]$coefficients$fixed)
  }
  ####Initialize the regression parameters' matrix
  parameter_matrix <- matrix(0, nrow = n_lfit_total, ncol = length(lfit))
  length_p = rep(0, n_longitudinal + 1)
  for (i in 1:n_longitudinal) {
    length_p[i + 1] = length_p[i] + length(lfit[[i]]$coefficients$fixed)
    parameter_matrix[c((length_p[i] + 1):length_p[i + 1]), i] <- lfit[[i]]$coefficients$fixed
  }

  A_i <- random_effects_design(data_num_i_list, long_sub_random, Sigma)

  Sigma_vector = c()
  for (i in 1:n_longitudinal) {
    Sigma_vector = c(Sigma_vector, rep(sigma.longitudinal[i]^2, dim(data_num_i_list[[i]])[1]))
  }
  ### Sigma_all = A_i %*% Sigma %*% t(A_i) + diag(Sigma_vector), factored
  ### once per patient without necessarily forming it (see cov_factor()).
  ### The log-determinant is kept on the log scale: det() overflows to Inf
  ### (and the density to 0) with many observations or large-scale markers.
  cov_fac <- cov_factor(A_i, Sigma, Sigma_vector)

  list(longitudinal_all_matrix = longitudinal_all_matrix,
       parameter_matrix = parameter_matrix,
       cov_fac = cov_fac)
}

#' Filter longitudinal data down to a single patient, substituting the
#' candidate biomarker prediction value
#'
#' @description Shared helper for \code{conditionalYTBio()},
#' \code{conditionalYDTBio()}, their copula versions and
#' \code{bio_density_prepare()}: each biomarker's measurements of one patient
#' ID (\code{select_patient_longitudinal_data()}), and for the biomarker
#' being predicted (\code{bio_i}), a row at \code{time_new} with each
#' candidate value in \code{Y_all} substituted in turn. That row is a copy
#' of the patient's last measurement of \code{bio_i}, or, for a patient
#' without one, of their last row of its data (kept by
#' \code{drop_missing_longitudinal()}), so the covariates of the predicted
#' measurement are the patient's latest.
#'
#' @return A list with \code{rep_num_i_list}, \code{data_num_i_list}, and
#' \code{Y_select_all} (a matrix of the substituted biomarker values, one
#' column per element of \code{Y_all}), or \code{NULL} if the patient has
#' no row at all in \code{bio_i}'s data (caller should skip the patient in
#' that case).
#' @keywords internal
select_patient_longitudinal_data_bio <- function(data.long, num, num_i, n_longitudinal, time_variable,
                                                  bio_i, time_new, Y_all, long_fit_all) {
  response_names <- longitudinal_response_names(long_fit_all)
  patient <- select_patient_longitudinal_data(data.long, num, num_i, n_longitudinal, time_variable,
                                              response_names)
  selected_data <- patient$data_num_i_list[[bio_i]]
  if (nrow(selected_data) == 0) {
    df <- data.long[[biomarker_frame(data.long, bio_i)]]
    selected_data <- df[which(as.character(df[[num]]) == as.character(num_i)), , drop = FALSE]
    if (nrow(selected_data) == 0) return(NULL)
    template <- selected_data[nrow(selected_data), , drop = FALSE]
    selected_data <- selected_data[0, , drop = FALSE]
  } else {
    template <- selected_data[nrow(selected_data), , drop = FALSE]
  }
  selected_data <- rbind(selected_data, template)
  last <- nrow(selected_data)
  selected_data[[time_variable]][last] <- time_new
  bio_i_name <- response_names[bio_i]
  Y_select_all <- c()
  for (Y_new in Y_all) {
    selected_data[[bio_i_name]][last] <- Y_new
    Y_select_all <- cbind(Y_select_all, unlist(selected_data[bio_i_name]))
  }
  rep_num_i_list <- patient$rep_num_i_list
  data_num_i_list <- patient$data_num_i_list
  rep_num_i_list[[bio_i]] <- rep(1, last)
  data_num_i_list[[bio_i]] <- selected_data
  list(rep_num_i_list = rep_num_i_list, data_num_i_list = data_num_i_list, Y_select_all = Y_select_all)
}

#' Build the longitudinal outcome matrix for all candidate biomarker values
#'
#' @description Shared helper for \code{conditionalYTBio} and
#' \code{conditionalYDTBio}: for each candidate value in \code{Y_all},
#' assembles the row of observed longitudinal outcomes across biomarkers,
#' substituting the candidate value for the biomarker being predicted.
#'
#' @return A matrix with \code{length(Y_all)} rows, one per candidate value.
#' @keywords internal
build_longitudinal_matrix_bio <- function(data_num_i_list, lfit, bio_i, Y_select_all, n_longitudinal, Y_all) {
  longitudinal_all_matrix <- c()
  for (Y_i in 1:length(Y_all)) {
    longitudinal_all_matrix_tran <- c()
    for (i in 1:n_longitudinal) {
      longname = as.character(formula(lfit[[i]]))[2]
      if (i == bio_i) {
        longitudinal_all_matrix_tran = c(longitudinal_all_matrix_tran, Y_select_all[, Y_i])
      } else {
        longitudinal_all_matrix_tran = c(longitudinal_all_matrix_tran, unlist(data_num_i_list[[i]][, longname]))
      }
    }
    longitudinal_all_matrix = rbind(longitudinal_all_matrix, longitudinal_all_matrix_tran)
  }
  longitudinal_all_matrix
}

#' Set a patient's survival-time columns to one integration grid point
#'
#' @description Sets the survival-time column and each
#' \code{survival_variable_all} column (through its
#' \code{survival_trans_function}) to their values at event time
#' \code{l}.
#'
#' @return \code{df}, updated.
#' @keywords internal
set_survival_columns <- function(df, survival_variable, l, survival_variable_all,
                                 survival_trans_function) {
  ### rep_len(): a data frame without rows (a biomarker a patient has no
  ### measurement of) cannot take a value of length 1
  n <- nrow(df)
  df[[survival_variable]] <- rep_len(l, n)
  for (surv_i in seq_along(survival_variable_all)) {
    df[[survival_variable_all[[surv_i]]]] <-
      rep_len(apply_survival_trans(survival_trans_function[[surv_i]], l, surv_i), n)
  }
  df
}

#' Set columns of a biomarker's prediction rows to fixed values
#'
#' @description The prediction code sets the event type to 0 (the first
#' type) or 1 (the second). If the biomarker's model has the event type
#' among its covariates as a two-level factor (which \code{survivalSub()}
#' allows), the code becomes the factor's first or second level, as in
#' \code{glm()}; set as a number, it made the model matrix fail with
#' "contrasts apply only to factors". Other columns, and columns the model
#' has as numbers, are set as they are.
#' @param data_i Prediction rows for the biomarker.
#' @param fixed_values Named list of the columns' values.
#' @param xlev_i The factor levels of the biomarker's fit, or \code{NULL}.
#' @return \code{data_i} with the columns set.
#' @keywords internal
set_fixed_columns <- function(data_i, fixed_values, xlev_i) {
  for (name in names(fixed_values)) {
    value <- fixed_values[[name]]
    lev <- xlev_i[[name]]
    if (!is.null(lev) && is.numeric(value)) value <- factor(lev[value + 1], levels = lev)
    data_i[[name]] <- value
  }
  data_i
}

#' A biomarker's fixed-effects mean at every integration grid point
#'
#' @description The longitudinal mean \eqn{X(t)\beta} depends on the event
#' time \eqn{t} only through the survival-time column and its
#' \code{survival_variable_all} transformations. This evaluates it for all
#' rows of \code{data_i} (all patients) at all grid points \code{l_i} with
#' one \code{model.frame()}/\code{model.matrix()} call on the rows stacked
#' once per grid point, instead of one call per patient and grid point,
#' whose fixed overhead dominated the run time of the prediction functions.
#' The terms, factor levels and contrasts are those of the fit, as in
#' \code{predict.lme()}, so the design matrix is the one the model was fit
#' with, including data-dependent bases such as \code{poly()} and
#' \code{splines::ns()}. Transformed terms such as \code{log(years)} are
#' evaluated at each grid point. Rows are processed in chunks of at most
#' \code{max_rows} stacked rows.
#'
#' @param data_i Prediction rows for the biomarker.
#' @param lfit_i The biomarker's fitted model (\code{terms},
#'   \code{contrasts}, \code{coefficients$fixed}).
#' @param xlev_i Its factor levels, or \code{NULL}.
#' @param l_i Grid of event times.
#' @param fixed_values Named list of further columns to set (e.g. the event
#'   type).
#' @param beta Fixed effects; by default those of \code{lfit_i}.
#' @param max_rows Largest number of stacked rows per chunk.
#' @return A \code{nrow(data_i)} x \code{length(l_i)} matrix; a row with a
#'   missing covariate is \code{NA}.
#' @keywords internal
fixed_mean_grid <- function(data_i, lfit_i, xlev_i, l_i, survival_variable,
                            survival_variable_all, survival_trans_function,
                            fixed_values = list(), beta = lfit_i$coefficients$fixed,
                            max_rows = 2e5) {
  n <- nrow(data_i)
  K <- length(l_i)
  out <- matrix(NA_real_, n, K)
  if (n == 0 || K == 0) return(out)
  ### a fit that holds the event-time effect constant beyond a cap (see
  ### fitBJM()'s event_time_cap) is evaluated at min(t, cap); its
  ### backward-time terms at u = min(t - s, cap)
  l_raw <- l_i
  l_i <- cap_event_time(l_i, lfit_i$event_time_cap)
  trans <- lapply(seq_along(survival_variable_all), function(surv_i)
    vapply(l_i, function(l) apply_survival_trans(survival_trans_function[[surv_i]], l, surv_i),
           numeric(1)))
  data_i <- set_fixed_columns(data_i, fixed_values, xlev_i)
  per_chunk <- max(1, floor(max_rows / n))
  for (start in seq(1, K, by = per_chunk)) {
    ks <- start:min(K, start + per_chunk - 1)
    stacked <- data_i[rep(seq_len(n), times = length(ks)), , drop = FALSE]
    stacked[[survival_variable]] <- rep(l_i[ks], each = n)
    for (surv_i in seq_along(survival_variable_all)) {
      stacked[[survival_variable_all[[surv_i]]]] <- rep(trans[[surv_i]][ks], each = n)
    }
    ### backward-time terms see u = t - s capped at the cap instead
    mf <- capped_model_frame(lfit_i$terms, stacked, rep(l_raw[ks], each = n), lfit_i, survival_variable,
                             xlev = xlev_i)
    X <- model.matrix(lfit_i$terms, mf, contrasts.arg = lfit_i$contrasts)
    out[, ks] <- matrix(X %*% beta, n, length(ks))
  }
  out
}

#' Hold the event time at a cap
#'
#' @description A sub-model fit by \code{fitBJM()} with an
#' \code{event_time_cap} \eqn{\tau} describes \eqn{T > \tau} by its value at
#' \eqn{\tau}: the biomarkers and the event type carry no information on
#' how far beyond the follow-up an event lies. Event times are therefore
#' entered as \eqn{\min(t, \tau)}; without a cap they are unchanged.
#' @param l_i Event times.
#' @param cap The cap, or \code{NULL}.
#' @return \code{l_i}, capped.
#' @keywords internal
cap_event_time <- function(l_i, cap) {
  if (is.null(cap) || !is.finite(cap)) l_i else pmin(l_i, cap)
}

#' Variables of a formula that are functions of the backward time
#'
#' @description A variable (a column of the model frame, such as
#' \code{I(exp(-(years - year)/2))} or \code{I(abs(years - year - 2))} from
#' \code{\link{backwardTimeBasis}}) whose expression uses both the
#' event-time variable and the measurement-time variable is taken to be a
#' function of the backward time \eqn{u = T - s}. An interaction of an
#' event-time term with a measurement-time term (\code{year:years}) is not:
#' each of its variables uses only one of the two.
#' @param terms_i A \code{terms} object (or formula).
#' @param survival_variable Name of the event-time variable.
#' @param time_variable Name of the measurement-time variable.
#' @return Indices into the variables of \code{terms_i} (the columns of its
#'   model frame), possibly empty.
#' @keywords internal
backward_time_variables <- function(terms_i, survival_variable, time_variable) {
  if (is.null(time_variable)) return(integer(0))
  vars <- as.list(attr(stats::terms(terms_i), "variables"))[-1]
  which(vapply(vars, function(v) all(c(survival_variable, time_variable) %in% all.vars(v)), logical(1)))
}

#' Does a formula use the event time other than through the backward time?
#'
#' @description \code{TRUE} when a variable of \code{formula_i} uses the
#' event-time variable directly without the measurement-time variable (as
#' in \code{years} or \code{log(years)}). The \code{survival_variable_all}
#' columns are separate columns and do not count.
#' @inheritParams backward_time_variables
#' @return A logical.
#' @keywords internal
uses_event_time_directly <- function(terms_i, survival_variable, time_variable) {
  vars <- as.list(attr(stats::terms(terms_i), "variables"))[-1]
  any(vapply(vars, function(v) {
    av <- all.vars(v)
    survival_variable %in% av && !(time_variable %in% av)
  }, logical(1)))
}

#' Model frame with the event time held at the cap
#'
#' @description The model frame of \code{terms_i} on \code{data}, whose
#' event-time column (and \code{survival_variable_all} columns) already hold
#' the capped event time \eqn{\min(t, \tau)}. When the fit records a
#' measurement-time variable \code{lfit_i$event_time_cap_backward}, the
#' columns that are functions of the backward time \eqn{u = t - s} (see
#' \code{backward_time_variables()}) are instead evaluated at
#' \eqn{\min(t, s + \tau)}, i.e. with \eqn{u} capped at \eqn{\tau}: an
#' event \eqn{T > \tau} keeps the backward-time pattern of the
#' trajectory up to a backward time \eqn{\tau} rather than having
#' \eqn{T - s} shrunk to \eqn{\tau - s}.
#' @param terms_i The fit's terms (or formula).
#' @param data Rows, with the capped event time filled in.
#' @param t The uncapped event time of each row.
#' @param lfit_i The fit (its \code{event_time_cap} and
#'   \code{event_time_cap_backward}).
#' @param ... Passed to \code{model.frame()} (\code{xlev}).
#' @return A model frame.
#' @keywords internal
capped_model_frame <- function(terms_i, data, t, lfit_i, survival_variable, ...) {
  mf <- model.frame(terms_i, data, na.action = stats::na.pass, ...)
  cap <- lfit_i$event_time_cap
  tv <- lfit_i$event_time_cap_backward
  if (is.null(cap) || !is.finite(cap) || is.null(tv)) return(mf)
  idx <- backward_time_variables(terms_i, survival_variable, tv)
  if (length(idx) == 0) return(mf)
  data[[survival_variable]] <- pmin(t, data[[tv]] + cap)
  mf_u <- model.frame(terms_i, data, na.action = stats::na.pass, ...)
  mf[idx] <- mf_u[idx]
  mf
}

#' Check that a longitudinal sub-model uses the event time
#'
#' @param formula_i The biomarker's fixed-effects formula.
#' @return Invisibly \code{TRUE}; an error naming biomarker \code{i}
#'   otherwise.
#' @keywords internal
assert_uses_event_time <- function(formula_i, i, survival_variable, survival_variable_all) {
  if (!any(c(survival_variable, unlist(survival_variable_all)) %in% all.vars(formula_i))) {
    stop(sprintf("The longitudinal sub-model for biomarker %d uses neither the survival-time variable `%s` nor any of its transformations (survival_variable_all); the backward joint model needs the event time as a covariate, directly or transformed, in every long_sub_fixed formula.", i, survival_variable), call. = FALSE)
  }
  invisible(TRUE)
}

#' One patient's stacked fixed-effects means at every grid point
#'
#' @description \code{fixed_mean_grid()} for each biomarker's rows of one
#' patient (\code{data_num_i_list}), stacked in biomarker order as in
#' \code{build_conditional_design()}.
#'
#' @return A matrix, one row per stacked observation and one column per
#'   grid point in \code{l_i}.
#' @keywords internal
patient_mean_grid <- function(data_num_i_list, long_fit_all, l_i, survival_variable,
                              survival_variable_all, survival_trans_function,
                              fixed_values = list()) {
  lfit <- long_fit_all$lfit
  do.call(rbind, lapply(seq_along(lfit), function(i) {
    xlev_i <- if (!is.null(long_fit_all$xlevels)) long_fit_all$xlevels[[i]] else NULL
    fixed_mean_grid(data_num_i_list[[i]], lfit[[i]], xlev_i, l_i, survival_variable,
                    survival_variable_all, survival_trans_function, fixed_values = fixed_values)
  }))
}

#' Log densities of every candidate outcome vector at every grid point
#'
#' @description For \code{conditionalYTBio()}/\code{conditionalYDTBio()}:
#' the log density of each row of \code{x} (one per candidate value of the
#' predicted biomarker) with mean \code{mu[, k]}, for every grid point
#' \code{k}, in one \code{cov_logdens()} call.
#'
#' @param fac The patient's factored covariance (\code{cov_factor()}).
#' @param x Matrix, one row per candidate value, one column per stacked
#'   observation.
#' @param mu Matrix of means, one row per stacked observation, one column
#'   per grid point.
#' @return A \code{nrow(x)} x \code{ncol(mu)} matrix.
#' @keywords internal
cov_logdens_grid <- function(fac, x, mu) {
  if (is.vector(x)) x <- matrix(x, ncol = length(x))
  if (ncol(x) != fac$N || nrow(mu) != fac$N) stop("x, mean and the covariance have non-conforming size")
  n_y <- nrow(x)
  K <- ncol(mu)
  E <- t(x)[, rep(seq_len(n_y), times = K), drop = FALSE] - mu[, rep(seq_len(K), each = n_y), drop = FALSE]
  matrix(cov_logdens(fac, E), n_y, K)
}
