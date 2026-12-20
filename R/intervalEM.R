#' Exact EM for interval-censored event times
#'
#' @description Internal engine of \code{fitBJM(method = "em")} with an
#' interval-censored \code{form_marginal_surv}. The survival sub-model is
#' fit once to the intervals (\code{survivalSub()}); the longitudinal
#' sub-model (and, with competing risks, the event-type model) then
#' maximizes the observed-data likelihood by the exact EM of
#' \code{censored_em()}, in which a subject whose event was detected in
#' \eqn{(L, R]} contributes \eqn{\log \sum_k p_k f(Y \mid t_k, D) P(D \mid
#' t_k)} over equal cells of \eqn{(L, R]} (\eqn{p_k} the survival
#' sub-model's probability of the cell given \eqn{L < T \le R}), a
#' right-censored subject the same over \eqn{(L, \infty)} (as in the
#' right-censored EM, summed over the event type), and a subject with
#' \eqn{L = R} its exact term. Only measurements up to \eqn{L} enter for a
#' subject with a detected event (see \code{drop_after_detection()}).
#'
#' @inheritParams fitBJM
#' @param include_right_censored Use the right-censored subjects.
#' @return A \code{"fitBJM"} object, as \code{fitBJM(method = "em")} returns
#'   for right-censored data, with \code{settings$interval = TRUE}.
#' @keywords internal
#' @noRd
fit_interval_em <- function(data_survival, data_fit_all, form_marginal_surv, event_time,
                            long_sub_fixed, long_sub_random, time_variable, form_conditional_cr,
                            survival_variable_all, survival_trans_function, event_time_cap,
                            n_grid, baseline, df, refit_event_type, max_iter, tol,
                            include_right_censored) {
  if (inherits(long_sub_fixed, "formula")) long_sub_fixed <- list(long_sub_fixed)
  if (inherits(long_sub_random, "formula")) long_sub_random <- list(long_sub_random)
  M <- length(long_sub_fixed)
  if (is.data.frame(data_fit_all)) data_fit_all <- rep(list(data_fit_all), M)
  id <- as.character(nlme::splitFormula(long_sub_random[[1]], "|")[[2]])[2]
  has_cr <- length(form_conditional_cr) != 0
  event_type <- if (has_cr) all.vars(form_conditional_cr[[2]])[1] else NULL
  refit_event_type <- has_cr && isTRUE(refit_event_type)

  bounds <- subject_intervals(data_survival, form_marginal_surv, id, event_type)
  if (anyDuplicated(bounds$id)) {
    stop(sprintf("`data_survival` must have one row per subject (`%s`).", id), call. = FALSE)
  }
  ### an event-type model that uses T needs the event time to start from:
  ### interval midpoints (the EM then refits it over the cells)
  mid <- ifelse(is.finite(bounds$R), (bounds$L + bounds$R) / 2, NA_real_)
  ds_all <- data_survival[match(bounds$id, as.character(data_survival[[id]])), , drop = FALSE]
  ds_all[[event_time]] <- mid
  survival_fit_all <- survivalSub(ds_all, form_marginal_surv, form_conditional_cr,
                                  event_time = event_time, baseline = baseline, df = df)

  n_right <- sum(!is.finite(bounds$R))
  use <- is.finite(bounds$R) | include_right_censored
  bounds <- bounds[use, , drop = FALSE]
  ds <- ds_all[use, , drop = FALSE]
  data_fit_all <- lapply(data_fit_all, function(d) d[as.character(d[[id]]) %in% bounds$id, , drop = FALSE])
  data_fit_all <- drop_after_detection(data_fit_all, bounds, id, time_variable)

  tau <- if (is.null(event_time_cap)) survival_max_followup(survival_fit_all) else event_time_cap
  if (!is.numeric(tau) || length(tau) != 1 || is.na(tau) || tau <= 0) {
    stop("`event_time_cap` must be a single positive number (or Inf for no cap).", call. = FALSE)
  }

  ### the starting fit: the detected subjects at their interval midpoints
  detected <- is.finite(bounds$R)
  T_start <- stats::setNames(mid[use][detected], bounds$id[detected])
  start_data <- fill_event_time(lapply(data_fit_all, function(d) d[as.character(d[[id]]) %in% names(T_start), ,
                                                                   drop = FALSE]),
                                id, T_start, event_time, survival_variable_all, survival_trans_function)
  start_fit <- tryCatch(suppressWarnings(longitudinalSub(start_data, long_sub_fixed, long_sub_random)),
                        error = function(e) e)
  if (inherits(start_fit, "error")) {
    stop(sprintf(paste0("longitudinalSub() failed on the subjects with a detected event at their interval ",
                        "midpoints: %s A simpler long_sub_random (e.g. ~ 1 | id) may help."),
                 conditionMessage(start_fit)), call. = FALSE)
  }
  start_fit <- set_event_time_cap(start_fit, tau, NULL, time_variable)

  data_all <- if (has_cr) {
    lapply(data_fit_all, function(d) { d[[event_type]][is.na(d[[event_type]])] <- 0; d })
  } else data_fit_all
  em <- censored_em(ds, data_all, id, bounds$L, as.numeric(detected), long_sub_fixed, long_sub_random,
                    if (has_cr) set_event_time_cap_glm(survival_fit_all, tau) else survival_fit_all,
                    event_time, event_type, refit_event_type, survival_variable_all,
                    survival_trans_function, tau, n_grid, max_iter, tol, start_fit,
                    time_variable = time_variable, upper = bounds$R)
  if (!em$converged) {
    warning(sprintf("The EM did not converge in %d iterations (max_iter); the last fit is returned.", max_iter),
            call. = FALSE)
  }
  out <- list(survival_fit_all = em$survival_fit_all, long_fit_all = em$long_fit_all,
              long_fit_all_list = list(em$long_fit_all), survival_fit_all_list = list(em$survival_fit_all),
              pooled = NULL, imputed_T = NULL, imputed_D = NULL, posterior = em$posterior,
              loglik = em$loglik, n_parameters = em$n_parameters, trace = em$trace,
              settings = list(method = "em", interval = TRUE, iterations = em$iterations,
                              converged = em$converged, n_states = em$n_states, event_time_cap = tau,
                              n_events = sum(detected), n_censored = n_right,
                              n_exact = sum(detected & bounds$R <= bounds$L),
                              include_right_censored = include_right_censored,
                              refit_event_type = refit_event_type),
              time_variable = time_variable, survival_variable_all = survival_variable_all,
              survival_trans_function = survival_trans_function)
  class(out) <- "fitBJM"
  out
}
