#' Value of the next visit: when to measure, and which biomarkers
#'
#' @description
#' For each at-risk patient, scores every candidate follow-up visit, i.e. a
#' time \eqn{u} in \code{times} and a set \eqn{S} of biomarkers measured at
#' it, by how much the measurement is expected to improve the decisions taken
#' with the patient's dynamic risk prediction (\code{\link{predictRisk}}) at
#' the decision times that follow it. The scores can be traded off against
#' the cost of the visit and of each biomarker, e.g. to find that "next time,
#' albumin alone is enough".
#'
#' The method is a preposterior analysis of the backward joint model. Given
#' the history \eqn{Y} up to \code{prediction_time} \eqn{s}, the event time
#' has the posterior \eqn{p(t \mid Y, T > s) \propto f(t) f(Y \mid T = t)},
#' evaluated on a grid of event times (\code{n_grid}), as in
#' \code{predictRisk()} (with competing risks, of the event time and type;
#' with a frailty shared with the longitudinal sub-model, of these and the
#' frailty). Given the event time, the longitudinal sub-model is (latent)
#' Gaussian, with a mean that depends on the event time and a covariance that
#' does not, so a future measurement \eqn{\tilde y} of the biomarkers
#' \eqn{S} at time \eqn{u} can be drawn, and its effect on the posterior
#' computed, exactly. So
#' \enumerate{
#'   \item \code{n_draws} future measurements are simulated from their
#'     predictive distribution given \eqn{Y} and survival past \eqn{u}
#'     (as \code{\link{simulateTrajectory}} would);
#'   \item each one updates the posterior of \eqn{T} exactly, by the
#'     density of \eqn{\tilde y} given the history at every grid point, so
#'     that the updated risk is the one \code{predictRisk()} gives with
#'     \eqn{\tilde y} added to the history;
#'   \item at every decision time \eqn{\tau \ge u} (\code{decision_times}),
#'     the expected utility of the decision with the updated risk is compared
#'     with that without the measurement, weighting each draw by its
#'     probability of surviving to \eqn{\tau}, and the gain is weighted by
#'     the probability \eqn{P(T > \tau \mid Y)} that the patient is still
#'     there to be decided for.
#' }
#' \code{value} is the sum of these gains over the decision times. The
#' "without" utility is that of the mixture of the same updated posteriors
#' (which is the current posterior), so each gain is a Jensen gap: never
#' negative, and with the Monte Carlo noise of the draws largely cancelling.
#'
#' @section Criteria:
#' \describe{
#'   \item{\code{"evsi"}}{(default) the expected value of sample
#'     information for the decision "intervene iff the risk within
#'     \code{horizon} exceeds \code{threshold}", with the net benefit
#'     \eqn{NB(p) = p - (1 - p) c / (1 - c)} of intervening, \eqn{c} =
#'     \code{threshold}, and 0 of not intervening (as in decision curve
#'     analysis). Its unit is that of the net benefit: true positives per
#'     patient. Use it when the risk is used for a decision with a known
#'     threshold.}
#'   \item{\code{"var"}}{the expected reduction in the variance of the
#'     predicted risk (the variance of the updated risk over the
#'     measurement's predictive distribution).}
#'   \item{\code{"entropy"}}{the expected reduction in the binary entropy
#'     (nats) of the event within the horizon, i.e. the mutual information
#'     between the measurement and that event.}
#' }
#'
#' @section Costs:
#' \code{net = value - lambda * (visit_cost + sum(cost[S]))}. \code{lambda}
#' converts cost into the unit of \code{value}: with \code{"evsi"}, a
#' \code{lambda} of 0.001 says that a cost of 1 is worth one true positive
#' per 1000 patients. With \code{lambda = 0} (the default) the candidates
#' are ranked by value alone. A schedule follows by taking the best
#' candidate (if its \code{net} is positive), measuring, and calling
#' \code{nextVisitValue()} again at that time with the new history.
#'
#' @section Assumptions:
#' The measurement at \eqn{u} is only taken if the patient is event-free at
#' \eqn{u}; \code{p_alive} is that probability. The new row for a
#' biomarker copies the patient's last row of that biomarker's data with
#' \code{time_variable} set to \eqn{u}, so covariates other than the time
#' are carried forward. The fitted parameters are taken as known (as in
#' \code{predictRisk()}); in simulations, propagating their uncertainty did
#' not improve the schedules.
#'
#' Fits from \code{\link{longitudinalSub}}/\code{\link{survivalSub}},
#' and \code{\link{fitBJM}} (including its interval-censored fits, by the
#' exact EM or by \code{method = "sem"}) are supported.
#'
#' @section Competing risks:
#' The decisions use the risk of the event type \code{cause} (1 for
#' \code{risk_prob_1} of \code{predictRisk()}, the first event type, 2 for
#' \code{risk_prob_2}, the competing one). The posterior is over the event
#' time and type, so a measurement is worth what it says about either.
#'
#' @section Ordinal biomarkers:
#' With ordinal biomarkers (the Gaussian copula of
#' \code{\link{longitudinalSub}}), a measurement of an ordinal biomarker is a
#' category: its latent score is drawn and cut by the thresholds (as in
#' \code{\link{simulateTrajectory}}), and the history's ordinal values enter
#' as box probabilities. The update uses the copula density of the history
#' with and without the new measurement, as \code{predictRisk()} evaluates
#' it. With one or two ordinal random effects (e.g. an ordinal biomarker
#' with a random intercept, or a random intercept and slope) the box
#' probabilities are computed by Gauss-Hermite quadrature, without noise,
#' as in \code{predictRisk()}; with three or more they are Monte Carlo
#' (\code{mvtnorm::pmvnorm()}), computed at 15 event times per simulated
#' measurement and interpolated in between, which takes seconds per
#' candidate, with a warning.
#'
#' @section Interval censoring:
#' With an interval-censored survival sub-model an event is only detected at
#' a visit, so the patient is known to be event-free only to their last
#' visit \eqn{V \le s}, and the posterior covers \eqn{T > V} (as in
#' \code{predictRisk()}, whose risk is then \eqn{P(\tau < T \le \tau + h
#' \mid T > V)}). A visit at \eqn{u} measures the biomarkers and also shows
#' whether the event has happened by \eqn{u}; after it, the decisions are
#' for the patients found event-free (weight \eqn{P(T > u)}), with the risk
#' \eqn{P(\tau < T \le \tau + h \mid T > u)}. With \code{"evsi"},
#' \code{value} therefore includes the value of that detection, reported on
#' its own in the column \code{detection}: \eqn{P(T > u) U(p_u) - U(p_0)}
#' per decision time, with \eqn{p_0} and \eqn{p_u} the risks without the
#' visit and after an event-free one (an intervention for a patient whose
#' event has already happened counts as one for a non-case). It does not
#' depend on the biomarkers measured; \code{value - detection} is the value
#' of the measurement. With \code{"var"} and \code{"entropy"} only the
#' measurement is valued.
#'
#' @section Shared frailty:
#' With a longitudinal sub-model that shares the survival sub-model's gamma
#' frailty (\code{longitudinalSub(frailty = )}), the posterior is over the
#' event time, type and log frailty on \code{predictRisk()}'s frailty nodes,
#' and a measurement also informs the frailty. Pass the survival sub-model
#' updated with the patient's earlier episodes (\code{\link{updateFrailty}}).
#' This is not supported together with an ordinal biomarker or an
#' interval-censored survival sub-model (nor is it by \code{predictRisk()}).
#'
#' @inheritParams predictRisk
#' @param long_fit_all Output of \code{\link{longitudinalSub}}, or a
#'   \code{\link{fitBJM}} fit (then leave out
#'   \code{survival_fit_all}, and
#'   \code{time_variable}, \code{survival_variable_all} and
#'   \code{survival_trans_function} may be left out).
#' @param prediction_time The current time \eqn{s}: the history up to it is
#'   conditioned on.
#' @param times Candidate times of the next visit, each after
#'   \code{prediction_time}.
#' @param sets Candidate sets of biomarkers to measure: a list of character
#'   vectors of biomarker names (the responses of the longitudinal
#'   sub-models, e.g. \code{"albumin"}) or of indices. By default every
#'   non-empty subset for up to 4 biomarkers, else each biomarker alone and
#'   all of them.
#' @param horizon Prediction horizon of the risk the decisions are based on.
#' @param decision_times Times at which the risk is used for a decision. By
#'   default \code{times}: the decisions taken at the candidate visit times.
#'   A measurement at \eqn{u} counts for the decision times \eqn{\ge u}.
#' @param criterion \code{"evsi"}, \code{"var"} or \code{"entropy"}; see
#'   the Criteria section.
#' @param threshold Risk threshold of the decision (\code{"evsi"} only).
#' @param cause With competing risks, the event type whose risk the
#'   decisions use: 1 (\code{risk_prob_1} of \code{predictRisk()}) or 2
#'   (\code{risk_prob_2}).
#' @param cost Cost of measuring each biomarker: one number for all, or one
#'   per biomarker (in order, or named by biomarker).
#' @param visit_cost Cost of the visit itself.
#' @param lambda Price of a unit of cost in units of \code{value}.
#' @param n_draws Number of simulated measurements per candidate time. The
#'   same random numbers are used for every candidate (common random
#'   numbers), so differences between candidates are estimated more
#'   precisely than the values themselves.
#' @param n_grid Number of event-time grid intervals spanning
#'   \code{prediction_time} to the last decision time plus \code{horizon};
#'   as many again, of equal prior probability, cover the tail beyond, to
#'   where the conditional survival becomes negligible.
#' @param seed Seed for the simulated measurements, so a call is
#'   reproducible; the caller's random-number state is left unchanged.
#'   \code{NULL} uses the current state.
#'
#' @return A data frame of class \code{"nextVisitValue.BJM"}, one row per
#' patient and candidate (time, set), sorted by patient and decreasing
#' \code{net}, with columns
#' \describe{
#'   \item{id}{patient id.}
#'   \item{time}{candidate visit time \eqn{u}.}
#'   \item{markers}{the biomarkers measured, joined by \code{"+"}.}
#'   \item{n_markers}{how many.}
#'   \item{value}{expected gain over the decision times (see above).}
#'   \item{detection}{only for an interval-censored survival sub-model: the
#'     part of \code{value} from detecting an event (see Interval
#'     censoring).}
#'   \item{p_alive}{\eqn{P(T > u \mid Y, T > s)} (given \eqn{T > V}, the
#'     last visit, when interval-censored).}
#'   \item{cost}{\code{visit_cost + sum(cost[S])}.}
#'   \item{net}{\code{value - lambda * cost}.}
#' }
#' The attribute \code{"risk"} holds each patient's current risk within
#' \code{horizon} of \code{prediction_time}, and \code{"settings"} the
#' arguments used.
#'
#' @seealso \code{\link{predictRisk}}, \code{\link{simulateTrajectory}}
#'
#' @examples
#' \donttest{
#' data(pbc3)
#' fit <- fitBJM(pbc3[!duplicated(pbc3$id), ], pbc3, Surv(years, status3) ~ age + sex,
#'               long_sub_fixed = list(serBilir ~ year + age + sex + I(exp(-years / 5)) +
#'                                       I(year * exp(-years / 5)),
#'                                     albumin ~ year + age + sex + I(exp(-years / 5))),
#'               long_sub_random = list(~ year | id, ~ year | id), time_variable = "year")
#'
#' # Patients 2, 5 and 8 at year 3: when should they be seen next, and
#' # what should be measured? The decision: intervene if the 1-year risk
#' # exceeds 10%. Bilirubin costs 3, albumin 1 and the visit 2; a cost of 1
#' # is worth one correct decision per 1000 patients.
#' history <- pbc3[pbc3$id %in% c(2, 5, 8) & pbc3$year <= 3, ]
#' vv <- nextVisitValue(history, fit, prediction_time = 3, times = 3 + c(0.5, 1, 1.5, 2),
#'                      horizon = 1, threshold = 0.1,
#'                      cost = c(serBilir = 3, albumin = 1), visit_cost = 2, lambda = 0.001)
#' vv
#'
#' # Without a decision threshold: the expected reduction in the variance of
#' # the risk, for bilirubin alone against both biomarkers
#' nextVisitValue(history, fit, prediction_time = 3, times = 3 + c(0.5, 1, 1.5, 2),
#'                criterion = "var", sets = list("serBilir", c("serBilir", "albumin")))
#' }
#' @export
nextVisitValue <- function(data_predict_all, long_fit_all, survival_fit_all,
                           prediction_time, times, time_variable,
                           survival_variable_all, survival_trans_function,
                           sets = NULL, horizon = 1, decision_times = NULL,
                           criterion = c("evsi", "var", "entropy"), threshold = 0.2, cause = 1,
                           cost = 1, visit_cost = 0, lambda = 0,
                           n_draws = 200, n_grid = 200, seed = 1) {
  if (inherits(long_fit_all, "fitBJM")) {
    parts <- fitBJM_parts(long_fit_all, survival_fit_all, time_variable, survival_variable_all,
                          survival_trans_function, "nextVisitValue")
    long_fit_all <- parts$long_fit_all
    survival_fit_all <- parts$survival_fit_all
    time_variable <- parts$time_variable
    survival_variable_all <- parts$survival_variable_all
    survival_trans_function <- parts$survival_trans_function
    data_predict_all <- add_unknown_outcome(data_predict_all, survival_fit_all, length(long_fit_all$lfit))
  }
  criterion <- match.arg(criterion)
  assert_class(long_fit_all, "longitudinalSub.BJM", "long_fit_all", "longitudinalSub() or fitBJM")
  assert_class(survival_fit_all, "survivalSub.BJM", "survival_fit_all", "survivalSub")
  nvv_assert_supported(long_fit_all, survival_fit_all)
  K <- length(long_fit_all$lfit)
  has_cr <- length(survival_fit_all$form_conditional_cr) != 0
  if (!is.numeric(cause) || length(cause) != 1 || !cause %in% (if (has_cr) 1:2 else 1)) {
    stop(if (has_cr) "`cause` must be 1 or 2 (the event type whose risk the decisions use)." else
      "`cause` must be 1: the survival sub-model has no competing risk.", call. = FALSE)
  }
  assert_data_list(data_predict_all, "data_predict_all", K, allow_bare_df = TRUE)
  if (!is.list(data_predict_all) || is.data.frame(data_predict_all)) {
    data_predict_all <- rep(list(data_predict_all), each = K)
  }
  assert_scalar_numeric(prediction_time, "prediction_time")
  assert_scalar_numeric(horizon, "horizon", positive = TRUE)
  assert_string(time_variable, "time_variable")
  if (!is.numeric(times) || length(times) == 0 || any(!is.finite(times)) ||
      any(times <= prediction_time)) {
    stop("`times` must be a non-empty numeric vector of finite times after prediction_time.",
         call. = FALSE)
  }
  times <- sort(unique(times))
  if (is.null(decision_times)) decision_times <- times
  if (!is.numeric(decision_times) || length(decision_times) == 0 ||
      any(!is.finite(decision_times)) || any(decision_times < prediction_time)) {
    stop("`decision_times` must be finite times at or after prediction_time.", call. = FALSE)
  }
  decision_times <- sort(unique(decision_times))
  if (!is.numeric(threshold) || length(threshold) != 1 || !(threshold > 0 && threshold < 1)) {
    stop("`threshold` must be a single number in (0, 1).", call. = FALSE)
  }
  assert_positive_integer(n_draws, "n_draws")
  assert_positive_integer(n_grid, "n_grid")
  for (x in c("visit_cost", "lambda")) {
    v <- get(x)
    if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v < 0) {
      stop(sprintf("`%s` must be a single non-negative number.", x), call. = FALSE)
    }
  }
  assert_survival_trans(survival_variable_all, survival_trans_function, probe_value = prediction_time)
  check_survival_trans_training(long_fit_all, survival_fit_all, survival_variable_all,
                                survival_trans_function)
  check_complete_case_fit(long_fit_all, survival_fit_all)
  check_beyond_followup(survival_fit_all, max(decision_times) + horizon)

  marker_names <- vapply(long_fit_all$long_sub_fixed, function(f) all.vars(f)[1], character(1))
  sets <- nvv_sets(sets, marker_names)
  cost <- nvv_cost(cost, marker_names)

  ### a longitudinal sub-model sharing the frailty: the frailty-score
  ### column is set to 0, and the frailty integrated over (see nvv_cells())
  data_predict_all <- frailty_link_prepare(data_predict_all, long_fit_all, survival_fit_all)
  model <- nvv_model(long_fit_all, survival_fit_all, time_variable, survival_variable_all,
                     survival_trans_function)
  survival_variable <- model$survival_variable
  for (i in seq_along(data_predict_all)) {
    assert_vars_in_data(time_variable, data_predict_all[[i]],
                         "time_variable", sprintf("data_predict_all[[%d]]", i))
    ### the outcomes are unknown for a patient at risk
    for (v in c(survival_variable, model$event_type_variable)) {
      if (!v %in% names(data_predict_all[[i]])) {
        data_predict_all[[i]][[v]] <- rep(NA_real_, nrow(data_predict_all[[i]]))
      }
    }
  }
  data_predict_all <- prepare_risk_data(data_predict_all, long_fit_all, survival_fit_all,
                                        prediction_time, time_variable, survival_variable_all)
  id <- as.character(nlme::splitFormula(long_fit_all$long_sub_random[[1]], "|")[[2]])[2]
  patient_order <- unique(unlist(lapply(data_predict_all, function(d) as.character(d[[id]]))))
  parts <- split_no_measurement(data_predict_all, long_fit_all, outcome_variables(survival_fit_all),
                                survival_variable_all)
  measured <- subset_at_risk(parts$measured, survival_variable, prediction_time,
                             allow_empty = !is.null(parts$no_measurement))
  no_measurement <- if (!is.null(parts$no_measurement)) {
    subset_at_risk(parts$no_measurement, survival_variable, prediction_time, allow_empty = TRUE)
  }

  if (!is.null(seed)) local_r_seed(seed)
  ### common random numbers: the same uniforms (event-time draws) and normals
  ### (measurement errors) for every patient and candidate
  draws <- list(U = (stats::runif(1) + seq_len(n_draws) - 1) / n_draws,
                Z = matrix(stats::rnorm(n_draws * K), n_draws, K))

  args <- list(model = model, s = prediction_time, times = times, sets = sets, horizon = horizon,
               decision_times = decision_times, criterion = criterion, threshold = threshold,
               cause = as.integer(cause), n_grid = n_grid, draws = draws)
  one_patient <- function(data, p, empty) {
    pdat <- lapply(data, function(d) d[as.character(d[[id]]) == p, , drop = FALSE])
    if (empty) pdat <- lapply(pdat, function(d) d[0, , drop = FALSE])
    do.call(nvv_patient, c(list(pdat = pdat, template = lapply(data, function(d)
      d[as.character(d[[id]]) == p, , drop = FALSE])), args))
  }
  measured_ids <- intersect(patient_order, unique(as.character(measured[[1]][[id]])))
  none_ids <- if (!is.null(no_measurement)) {
    intersect(patient_order, unique(as.character(no_measurement[[1]][[id]])))
  } else character(0)
  results <- list()
  for (p in intersect(patient_order, c(measured_ids, none_ids))) {
    results[[p]] <- if (p %in% measured_ids) one_patient(measured, p, FALSE) else
      one_patient(no_measurement, p, TRUE)
  }
  if (length(results) == 0) stop("No patient is at risk at prediction_time.", call. = FALSE)
  if (any(vapply(results, function(r) r$monte_carlo, logical(1)))) {
    warning(paste0(
      "Some ordinal box probabilities involve three or more ordinal random effects and are computed ",
      "by Monte Carlo (mvtnorm::pmvnorm()), at 15 event times per simulated measurement and ",
      "interpolated in between: this is slow, and the values carry its noise. A smaller n_draws ",
      "makes it faster."), call. = FALSE)
  }

  out <- do.call(rbind, lapply(names(results), function(p) {
    r <- results[[p]]$table
    r$cost <- visit_cost + vapply(strsplit(r$set, ","), function(S) sum(cost[as.integer(S)]),
                                  numeric(1))
    r$net <- r$value - lambda * r$cost
    r <- r[order(-r$net, r$time, r$n_markers), , drop = FALSE]
    cols <- c("time", "markers", "n_markers", "value", if (model$ic) "detection", "p_alive", "cost", "net")
    data.frame(id = rep(p, nrow(r)), r[cols], stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  attr(out, "risk") <- vapply(results, function(r) r$risk, numeric(1))
  attr(out, "settings") <- list(prediction_time = prediction_time, horizon = horizon,
                                criterion = criterion, threshold = threshold, cause = cause,
                                has_cr = has_cr, decision_times = decision_times, lambda = lambda,
                                n_draws = n_draws, n_grid = n_grid)
  class(out) <- c("nextVisitValue.BJM", "data.frame")
  out
}

#' Refuse fits \code{nextVisitValue()} does not handle
#'
#' @description The combinations \code{predictRisk()} does not predict
#' either: a frailty shared with the longitudinal sub-model together with an
#' ordinal biomarker, or with an interval-censored survival sub-model.
#' @keywords internal
nvv_assert_supported <- function(long_fit_all, survival_fit_all) {
  if (!is.null(long_fit_all$frailty_link)) {
    if (!is.null(long_fit_all$biomarker_type) && any(long_fit_all$biomarker_type == "ordinal")) {
      stop("nextVisitValue() does not support an ordinal biomarker together with a frailty shared with the survival sub-model.",
           call. = FALSE)
    }
    if (is_interval_censored(survival_fit_all)) {
      stop("nextVisitValue() does not support a frailty shared with an interval-censored survival sub-model.",
           call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' Candidate biomarker sets as index vectors
#' @keywords internal
nvv_sets <- function(sets, marker_names) {
  K <- length(marker_names)
  if (is.null(sets)) {
    if (K <= 4) {
      sets <- unlist(lapply(seq_len(K), function(k) utils::combn(K, k, simplify = FALSE)),
                     recursive = FALSE)
    } else {
      sets <- c(as.list(seq_len(K)), list(seq_len(K)))
    }
    return(sets)
  }
  if (!is.list(sets)) sets <- list(sets)
  out <- lapply(sets, function(S) {
    idx <- if (is.character(S)) match(S, marker_names) else as.integer(S)
    if (length(idx) == 0 || anyNA(idx) || any(idx < 1 | idx > K)) {
      stop(sprintf("Each element of `sets` must name biomarkers among %s (or give their indices).",
                   paste(marker_names, collapse = ", ")), call. = FALSE)
    }
    sort(unique(idx))
  })
  out[!duplicated(vapply(out, paste, character(1), collapse = ","))]
}

#' Per-biomarker costs
#' @keywords internal
nvv_cost <- function(cost, marker_names) {
  K <- length(marker_names)
  if (!is.numeric(cost) || any(!is.finite(cost)) || any(cost < 0)) {
    stop("`cost` must be non-negative numbers.", call. = FALSE)
  }
  if (length(cost) == 1 && is.null(names(cost))) return(rep(cost, K))
  if (!is.null(names(cost))) {
    if (!setequal(names(cost), marker_names)) {
      stop(sprintf("Named `cost` must name every biomarker: %s.", paste(marker_names, collapse = ", ")),
           call. = FALSE)
    }
    return(unname(cost[marker_names]))
  }
  if (length(cost) != K) {
    stop(sprintf("`cost` must have length 1 or %d (one per biomarker).", K), call. = FALSE)
  }
  cost
}

#' The event-time grid of \code{nextVisitValue()}
#'
#' @description Edges spanning \code{(s, end]}, \code{end} the last decision
#' time plus the horizon, in \code{n_grid} equal intervals, with the
#' prediction time and every candidate time, decision time and each of
#' these plus the horizon added as an edge (so each window is a union of whole intervals), and \code{n_grid}
#' intervals more out to \code{upper}, holding equal prior survival mass (as
#' \code{predictRisk()}'s tail grid, see \code{equal_mass_edges()}).
#' @keywords internal
nvv_grid <- function(surv_rows, long_fit_all, survival_fit_all, s, end, upper, n_grid, extra) {
  edges <- seq(s, end, length.out = n_grid + 1)
  if (upper > end * (1 + 1e-12)) {
    edges <- c(edges, equal_mass_edges(surv_rows, long_fit_all, survival_fit_all, end, upper,
                                       n_grid)[-1])
  }
  edges <- sort(unique(c(edges, extra[extra > s & extra <= max(edges)])))
  edges[c(TRUE, diff(edges) > 1e-10 * max(1, abs(s)))]
}

#' The model pieces \code{nextVisitValue()} works with
#'
#' @return A list: the two sub-models, the variable names, the event types
#'   (\code{d_values}, \code{NA} without competing risks), which biomarkers
#'   are ordinal, their thresholds, each biomarker's residual variance (1 for
#'   an ordinal one's latent score), the frailty link (or \code{NULL}) and
#'   whether the survival sub-model is interval-censored.
#' @keywords internal
nvv_model <- function(long_fit_all, survival_fit_all, time_variable, survival_variable_all,
                      survival_trans_function) {
  M <- length(long_fit_all$lfit)
  has_cr <- length(survival_fit_all$form_conditional_cr) != 0
  is_ordinal <- if (is.null(long_fit_all$biomarker_type)) rep(FALSE, M) else
    long_fit_all$biomarker_type == "ordinal"
  list(long = long_fit_all, surv = survival_fit_all, M = M,
       survival_variable = survival_time_variable(survival_fit_all),
       event_type_variable = if (has_cr) all.vars(survival_fit_all$form_conditional_cr[[2]]) else NULL,
       d_values = if (has_cr) c(0, 1) else NA, has_cr = has_cr,
       is_ordinal = is_ordinal, thresholds = long_fit_all$thresholds,
       categories = lapply(seq_len(M), function(i) long_fit_all$lfit[[i]]$y.levels),
       sigma2 = vapply(seq_len(M), function(i) if (is_ordinal[i]) 1 else long_fit_all$lfit[[i]]$sigma^2,
                       numeric(1)),
       response = vapply(seq_len(M), function(i) all.vars(long_fit_all$long_sub_fixed[[i]])[1], character(1)),
       link = long_fit_all$frailty_link, ic = is_interval_censored(survival_fit_all),
       time_variable = time_variable, survival_variable_all = survival_variable_all,
       survival_trans_function = survival_trans_function)
}

#' The posterior cells of \code{nextVisitValue()}
#'
#' @description The unknowns the history is informative about, on a grid:
#' the event-time interval \eqn{k}, the event type \eqn{d} (with competing
#' risks) and, with a frailty shared with the longitudinal sub-model, the
#' log frailty node \eqn{q} (see \code{frailty_link_nodes()}). Each cell's
#' log prior mass is that of \code{predictRisk()}: \eqn{\log [P(T \in I_k)
#' P(D = d \mid T)]}, or with the shared frailty \eqn{\log [\pi(c_q)
#' P(T \in I_k \mid c_q) P(D = d \mid T)]}.
#' @param surv_rows The patient's covariate rows (one per biomarker).
#' @param hist The patient's measurements (for the frailty nodes).
#' @param lower,upper The intervals' edges.
#' @param L0 The time the patient is known to be event-free to.
#' @param points The time each interval is evaluated at: its mean event time
#'   (\code{cell_centers()}).
#' @return A data frame with \code{k}, \code{d}, \code{kd} (the column of
#'   the means, \code{k + (d - 1) K}), \code{c} (the log frailty, 0 without
#'   the link), \code{t} (the time the interval is evaluated at) and
#'   \code{log_prior}.
#' @keywords internal
nvv_cells <- function(model, surv_rows, hist, lower, upper, L0, points) {
  K <- length(lower)
  mids <- points
  D <- length(model$d_values)
  if (is.null(model$link)) {
    log_t <- log(pmax(marginalT(surv_rows, model$long, model$surv, l_i = c(lower, upper[K]))[, 1], 0))
    log_type <- if (model$has_cr) {
      lapply(conditionalDT(surv_rows, model$long, model$surv, l_i = mids), function(x) log(x[, 1]))
    } else list(rep(0, K))
    cells <- data.frame(k = rep(seq_len(K), D), d = rep(seq_len(D), each = K), c = 0)
    cells$log_prior <- unlist(lapply(seq_len(D), function(j) log_t + log_type[[j]]))
  } else {
    has_rows <- all(vapply(hist, nrow, integer(1)) > 0)
    st <- linked_setup(surv_rows, if (has_rows) hist else NULL, model$long, model$surv, lower, upper, L0,
                       model$survival_variable, model$time_variable, model$survival_variable_all,
                       model$survival_trans_function, points = points)
    Q <- nrow(st$nodes$c)
    cells <- expand.grid(k = seq_len(K), d = seq_len(D), q = seq_len(Q))
    z <- exp(st$nodes$c[cells$q, 1])
    interval <- exp(-st$H_lo[cells$k, 1] * z) - exp(-st$H_hi[cells$k, 1] * z)
    log_type <- vapply(seq_len(nrow(cells)), function(r) st$log_type[[cells$d[r]]][cells$k[r], 1], numeric(1))
    cells$c <- st$nodes$c[cells$q, 1]
    cells$log_prior <- st$nodes$log_weight[cells$q, 1] + log(pmax(interval, 0)) + log_type
    cells$q <- NULL
  }
  cells$kd <- cells$k + (cells$d - 1) * K
  cells$t <- mids[cells$k]
  cells
}

#' \code{nextVisitValue()} for one patient
#'
#' @description The preposterior analysis of the Details of
#' \code{\link{nextVisitValue}} on the cells of \code{nvv_cells()}. Given a
#' cell, the stacked observations (the history and a new row per biomarker
#' at the candidate time) are latent Gaussian, \eqn{N(\mu_0 + x c, C)}, with
#' \eqn{C} the same in every cell and \eqn{x} the frailty-score
#' coefficients; a continuous biomarker is observed, an ordinal one only
#' known to lie between the thresholds of its category. Without ordinal
#' biomarkers the update by a new measurement is a Gaussian density in
#' closed form; with them it is the ratio of the copula densities
#' (\code{mixed_density_copula_prep()}) of the history with and without the
#' new measurement, and the measurement is drawn by first drawing the
#' history's latent ordinal scores (\code{rtmvnorm_box()}).
#' @param pdat The patient's history up to \code{s}, one data frame per
#'   biomarker (possibly with no rows).
#' @param template The patient's rows the new measurements are copied from.
#' @param model Output of \code{nvv_model()}.
#' @param cause The event type whose risk the decisions use (1 or 2).
#' @param draws Common random numbers: \code{U} (uniforms) and \code{Z}
#'   (\code{n_draws x M} normals).
#' @param keep_draws Also return each candidate's simulated measurements
#'   and updated risks (for testing).
#' @return A list: \code{table} (time, markers, n_markers, value,
#'   detection, p_alive, set), \code{risk} (the current risk),
#'   \code{monte_carlo} (whether a box probability used \code{pmvnorm()}),
#'   and \code{draws} if asked.
#' @keywords internal
nvv_patient <- function(pdat, template, model, s, times, sets, horizon, decision_times, criterion,
                        threshold, cause, n_grid, draws, keep_draws = FALSE) {
  long <- model$long
  M <- model$M
  ord <- model$is_ordinal
  any_ord <- any(ord)
  surv_rows <- lapply(template, function(d) d[1, , drop = FALSE])

  ### the time the patient is known to be event-free to: prediction_time,
  ### or, interval-censored, the last visit (see interval_gap_grid())
  L0 <- s
  if (model$ic) {
    tv <- unlist(lapply(template, function(d) d[[model$time_variable]]))
    tv <- tv[!is.na(tv)]
    L0 <- if (length(tv) > 0) min(max(tv), s) else min(0, s)
  }

  ### event-time grid and the posterior cells
  end <- max(c(s, decision_times, times)) + horizon
  upper_bound <- integration_upper_bound(surv_rows, long, model$surv, L0, min_upper = end)
  edges <- nvv_grid(surv_rows, long, model$surv, L0, end, upper_bound, n_grid,
                    c(s, s + horizon, times, decision_times, decision_times + horizon))
  lower <- edges[-length(edges)]
  upper <- edges[-1]
  ### each cell evaluated at its mean event time under the survival
  ### sub-model, as in predictRisk() (see cell_centers())
  mids <- cell_centers(surv_rows, long, model$surv, edges)
  cells <- nvv_cells(model, surv_rows, pdat, lower, upper, L0, mids)
  t_cell <- cells$t
  in_cause <- if (model$has_cr) cells$d == cause else rep(TRUE, nrow(cells))

  ### the stacked observations: each biomarker's history, then its new row
  n_hist <- vapply(pdat, nrow, integer(1))
  last_rows <- lapply(seq_len(M), function(i) {
    d <- if (n_hist[i] > 0) pdat[[i]] else template[[i]]
    d[nrow(d), , drop = FALSE]
  })
  augment <- function(u) {
    lapply(seq_len(M), function(i) {
      r <- last_rows[[i]]
      r[[model$time_variable]] <- u
      rbind(pdat[[i]], r)
    })
  }
  block_start <- cumsum(c(0, n_hist + 1))[seq_len(M)]
  hp <- unlist(lapply(seq_len(M), function(i) block_start[i] + seq_len(n_hist[i])))
  new_pos <- block_start + n_hist + 1
  row_marker <- rep(seq_len(M), n_hist + 1)
  row_ord <- ord[row_marker]
  x_all <- if (is.null(model$link)) rep(0, length(row_marker)) else
    unname(model$link$coefficients)[row_marker]
  ### the history's values: continuous ones observed, ordinal ones as boxes
  n_all <- length(row_marker)
  y_all <- lo_all <- hi_all <- rep(NA_real_, n_all)
  for (i in which(n_hist > 0)) {
    idx <- block_start[i] + seq_len(n_hist[i])
    values <- pdat[[i]][[model$response[i]]]
    if (ord[i]) {
      cat_i <- match(as.character(values), model$categories[[i]])
      bounds <- c(-Inf, model$thresholds[[i]], Inf)
      lo_all[idx] <- bounds[cat_i]
      hi_all[idx] <- bounds[cat_i + 1]
    } else {
      y_all[idx] <- values
    }
  }
  y_h <- y_all[hp]
  lo_h <- lo_all[hp]
  hi_h <- hi_all[hp]
  x_h <- x_all[hp]
  ord_h <- row_ord[hp]

  moments <- function(u) {
    aug <- augment(u)
    Z <- stacked_random_design(aug, long$long_sub_random)
    C <- Z %*% long$Sigma_fit %*% t(Z) + diag(model$sigma2[row_marker], n_all)
    mu0 <- do.call(cbind, lapply(model$d_values, function(dv)
      stacked_mean_on_grid(aug, long, mids, dv, model$survival_variable, model$event_type_variable,
                           model$survival_variable_all, model$survival_trans_function)))
    list(C = C, mu0 = mu0)
  }

  ### log f(history | cell) (only the history rows of the moments are used)
  m0 <- moments(times[1])
  monte_carlo <- FALSE
  if (length(hp) == 0) {
    ll <- rep(0, nrow(cells))
  } else if (!any_ord) {
    R_h <- chol(m0$C[hp, hp, drop = FALSE])
    A <- backsolve(R_h, y_h - m0$mu0[hp, , drop = FALSE], transpose = TRUE)
    b <- backsolve(R_h, x_h, transpose = TRUE)
    aa <- colSums(A^2)
    ab <- colSums(A * c(b))
    ll <- -0.5 * (aa[cells$kd] - 2 * cells$c * ab[cells$kd] + cells$c^2 * sum(b^2))
  } else {
    dens_h <- mixed_density_copula_prep(m0$C[hp, hp, drop = FALSE], which(!ord_h), which(ord_h))
    monte_carlo <- isTRUE(attr(dens_h, "monte_carlo"))
    ll_kd <- dens_h(m0$mu0[hp, , drop = FALSE], y_h, lo_h, hi_h)
    ll <- ll_kd[cells$kd]
  }
  logw <- cells$log_prior + ll
  logw[!is.finite(logw)] <- -Inf
  if (all(logw == -Inf)) stop("No event time has positive posterior weight.", call. = FALSE)
  w <- exp(logw - max(logw))
  w <- w / sum(w)
  mass <- function(keep) sum(w[keep])
  risk_now <- mass(t_cell > s & t_cell <= s + horizon & in_cause)

  utility <- switch(criterion,
    evsi = function(p) pmax(0, p - (1 - p) * threshold / (1 - threshold)),
    entropy = function(p) {
      p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
      p * log(p) + (1 - p) * log(1 - p)          # negative entropy
    },
    var = function(p) p^2)                       # E[p^2] - pbar^2 = variance

  n_draws <- length(draws$U)
  rows <- list()
  kept <- list()
  for (u in times) {
    mm <- if (u == times[1]) m0 else moments(u)
    alive_u <- t_cell > u
    p_alive <- mass(alive_u)
    taus <- decision_times[decision_times >= u - 1e-10]
    for (S in sets) {
      label <- paste(model$response[S], collapse = "+")
      add_row <- function(value, detection) {
        rows[[length(rows) + 1]] <<- data.frame(time = u, markers = label, n_markers = length(S),
                                                value = value, detection = detection, p_alive = p_alive,
                                                set = paste(S, collapse = ","))
      }
      if (p_alive <= 0 || length(taus) == 0) {
        add_row(0, 0)
        next
      }
      np <- new_pos[S]
      ord_n <- ord[S]
      C <- mm$C
      if (length(hp) > 0) {
        C_hh_inv <- chol2inv(chol(C[hp, hp, drop = FALSE]))
        G <- C[np, hp, drop = FALSE] %*% C_hh_inv
        V <- C[np, np, drop = FALSE] - G %*% C[hp, np, drop = FALSE]
      } else {
        G <- matrix(0, length(np), 0)
        V <- C[np, np, drop = FALSE]
      }
      RV <- chol((V + t(V)) / 2)

      ### draws: a cell from the posterior given T > u, then the (latent)
      ### measurement given the cell and the history
      wu <- ifelse(alive_u, w, 0) / p_alive
      jm <- pmin(findInterval(draws$U, cumsum(wu)) + 1L, max(which(wu > 0)))
      kd_m <- cells$kd[jm]
      y_full <- matrix(y_h, length(hp), n_draws)
      if (any(ord_h)) {
        ### the history's latent ordinal scores, per drawn cell
        cc <- which(!ord_h)
        oo <- which(ord_h)
        C_h <- C[hp, hp, drop = FALSE]
        G_o <- if (length(cc) > 0) C_h[oo, cc, drop = FALSE] %*% solve(C_h[cc, cc, drop = FALSE]) else
          matrix(0, length(oo), 0)
        V_lat <- C_h[oo, oo, drop = FALSE] - G_o %*% C_h[cc, oo, drop = FALSE]
        for (cell in unique(jm)) {
          which_m <- which(jm == cell)
          mu <- mm$mu0[hp, cells$kd[cell]]
          latent_mean <- mu[oo] + c(G_o %*% (y_h[cc] - mu[cc]))
          y_full[oo, which_m] <- rtmvnorm_box(length(which_m), latent_mean, V_lat, lo_h[oo], hi_h[oo])
        }
      }
      g_vec <- x_all[np] - c(G %*% x_h)
      mean_m <- mm$mu0[np, kd_m, drop = FALSE] + outer(g_vec, cells$c[jm])
      if (length(hp) > 0) mean_m <- mean_m + G %*% (y_full - mm$mu0[hp, kd_m, drop = FALSE])
      latent <- t(mean_m) + draws$Z[, seq_along(S), drop = FALSE] %*% RV      # n_draws x |S|
      ytil <- latent
      lo_n <- hi_n <- matrix(NA_real_, n_draws, length(S))
      for (j in which(ord_n)) {
        i <- S[j]
        cat_m <- findInterval(latent[, j], model$thresholds[[i]], left.open = TRUE) + 1
        bounds <- c(-Inf, model$thresholds[[i]], Inf)
        lo_n[, j] <- bounds[cat_m]
        hi_n[, j] <- bounds[cat_m + 1]
        ytil[, j] <- cat_m
      }

      ### log f(y~_m | history, cell) for every draw and every cell alive at u
      idx <- which(alive_u)
      if (!any_ord) {
        Bc <- backsolve(RV, mm$mu0[np, cells$kd[idx], drop = FALSE] +
                          (if (length(hp) > 0) G %*% (y_h - mm$mu0[hp, cells$kd[idx], drop = FALSE]) else 0) +
                          outer(g_vec, cells$c[idx]), transpose = TRUE)
        Ay <- backsolve(RV, t(ytil), transpose = TRUE)
        logf <- -0.5 * (outer(colSums(Ay^2), rep(1, length(idx))) - 2 * crossprod(Ay, Bc) +
                          outer(rep(1, n_draws), colSums(Bc^2)))
      } else {
        jp <- c(hp, np)
        jord <- c(ord_h, ord_n)
        dens_j <- mixed_density_copula_prep(C[jp, jp, drop = FALSE], which(!jord), which(jord))
        monte_carlo <- monte_carlo || isTRUE(attr(dens_j, "monte_carlo"))
        key <- apply(cbind(ytil), 1, paste, collapse = "\r")
        first <- which(!duplicated(key))
        n_u <- length(first)
        logf_u <- matrix(NA_real_, n_u, length(idx))
        mu_j <- mm$mu0[jp, cells$kd[idx], drop = FALSE]
        if (isTRUE(attr(dens_j, "monte_carlo"))) {
          logf_u <- nvv_logf_interpolated(dens_j, mixed_density_copula_prep(C[jp, jp, drop = FALSE],
                                                                            which(!jord), integer(0)),
                                          mu_j, y_h, lo_h, hi_h, ytil[first, , drop = FALSE],
                                          lo_n[first, , drop = FALSE], hi_n[first, , drop = FALSE], ord_n,
                                          cells$t[idx], cells$d[idx]) -
            matrix(ll[idx], n_u, length(idx), byrow = TRUE)
        }
        per_chunk <- max(1, floor(2e5 / length(idx)))
        if (!isTRUE(attr(dens_j, "monte_carlo"))) for (start in seq(1, n_u, by = per_chunk)) {
          us <- first[start:min(n_u, start + per_chunk - 1)]
          nc <- length(us)
          y_cols <- rbind(matrix(y_h, length(hp), nc), t(ifelse(matrix(ord_n, nc, length(S), byrow = TRUE),
                                                               NA_real_, ytil[us, , drop = FALSE])))
          lo_cols <- rbind(matrix(lo_h, length(hp), nc), t(lo_n[us, , drop = FALSE]))
          hi_cols <- rbind(matrix(hi_h, length(hp), nc), t(hi_n[us, , drop = FALSE]))
          rep_cell <- rep(seq_along(idx), times = nc)
          rep_u <- rep(seq_len(nc), each = length(idx))
          dj <- dens_j(mu_j[, rep_cell, drop = FALSE], y_cols[, rep_u, drop = FALSE],
                       lo_cols[, rep_u, drop = FALSE], hi_cols[, rep_u, drop = FALSE])
          logf_u[start - 1 + seq_len(nc), ] <- matrix(dj, nc, length(idx), byrow = TRUE) -
            matrix(ll[idx], nc, length(idx), byrow = TRUE)
        }
        logf <- logf_u[match(key, key[first]), , drop = FALSE]
      }
      lw <- sweep(logf, 2, log(w[idx]), "+")
      lw[!is.finite(lw)] <- -Inf
      lw <- lw - apply(lw, 1, max)
      W <- exp(lw)
      W <- W / rowSums(W)                                                   # n_draws x cells alive at u

      ### the gains at the decision times
      t_a <- t_cell[idx]
      c_a <- in_cause[idx]
      value <- 0
      detection <- 0
      risks <- matrix(NA_real_, n_draws, length(taus))
      for (ti in seq_along(taus)) {
        tau <- taus[ti]
        ### the patient is decided for while not known to have had the event:
        ### event-free at tau, or, interval-censored, at the visit u
        L <- if (model$ic) u else tau
        in_pop <- t_a > L
        win <- t_a > tau & t_a <= tau + horizon & c_a
        Sm <- rowSums(W[, in_pop, drop = FALSE])
        if (sum(Sm) <= 0) next
        p <- ifelse(Sm > 0, rowSums(W[, win, drop = FALSE]) / Sm, 0)
        risks[, ti] <- p
        a <- Sm / sum(Sm)
        pbar <- sum(a * p)
        gain <- sum(a * utility(p)) - utility(pbar)
        if (!(gain > 1e-12)) gain <- 0           # a Jensen gap: >= 0 up to rounding
        value <- value + mass(t_cell > L) * gain
        if (model$ic && criterion == "evsi") {
          ### the visit also detects an event in (L0, u]: the patient is then
          ### no longer decided for (exact, from the current posterior)
          win_all <- t_cell > tau & t_cell <= tau + horizon & in_cause
          p_u <- mass(win_all) / p_alive
          p_0 <- mass(win_all)
          detection <- detection + max(0, p_alive * utility(p_u) - utility(p_0))
        }
      }
      add_row(value + detection, detection)
      if (keep_draws) {
        kept[[length(kept) + 1]] <- list(time = u, set = S, ytil = ytil, taus = taus, risks = risks)
      }
    }
  }
  table <- do.call(rbind, rows)
  out <- list(table = table, risk = risk_now, monte_carlo = monte_carlo)
  if (keep_draws) out$draws <- kept
  out
}

#' Copula log densities with the Monte Carlo box probability interpolated
#'
#' @description With three or more ordinal random effects the ordinal box
#' probability is computed by \code{mvtnorm::pmvnorm()}, far too slowly for
#' every simulated measurement and cell. As \code{copula_logdens_grid()}
#' does over candidate values, the log box probability is computed exactly
#' at \code{n_exact} event times per event type and interpolated over the
#' event time by \code{interpolate_log_box()}; the continuous part of the
#' density is exact everywhere.
#' @param dens,dens_c \code{mixed_density_copula_prep()} of the joint rows,
#'   and of their continuous rows only.
#' @param mu Means, one column per cell.
#' @param ytil,lo_n,hi_n The distinct simulated measurements (values, and
#'   the boxes of the ordinal ones), one row each.
#' @param t,d Each cell's event time and type.
#' @return A matrix, one row per measurement and one column per cell.
#' @keywords internal
nvv_logf_interpolated <- function(dens, dens_c, mu, y_h, lo_h, hi_h, ytil, lo_n, hi_n, ord_n, t, d,
                                  n_exact = 15) {
  n_cells <- ncol(mu)
  exact <- unlist(lapply(unique(d), function(dd) {
    cols <- which(d == dd)
    cols <- cols[order(t[cols])]
    cols[unique(round(seq(1, length(cols), length.out = min(n_exact, length(cols)))))]
  }))
  out <- matrix(NA_real_, nrow(ytil), n_cells)
  for (m in seq_len(nrow(ytil))) {
    y <- c(y_h, ifelse(ord_n, NA_real_, ytil[m, ]))
    lo <- c(lo_h, lo_n[m, ])
    hi <- c(hi_h, hi_n[m, ])
    log_cont <- dens_c(mu, y, lo, hi)
    log_box <- rep(NA_real_, n_cells)
    log_box[exact] <- dens(mu[, exact, drop = FALSE], y, lo, hi) - log_cont[exact]
    for (dd in unique(d)) {
      cols <- which(d == dd)
      known <- intersect(exact, cols)
      log_box[cols] <- interpolate_log_box(t[known], log_box[known], t[cols])
    }
    out[m, ] <- log_cont + log_box
  }
  out
}

#' Print the best candidates of \code{nextVisitValue()}
#'
#' @param x Output of \code{\link{nextVisitValue}}.
#' @param n Number of candidates to show per patient.
#' @param ... Unused.
#' @return \code{x}, invisibly.
#' @export
print.nextVisitValue.BJM <- function(x, n = 5, ...) {
  st <- attr(x, "settings")
  cat(sprintf("Value of the next visit at prediction_time = %g (criterion \"%s\"%s, horizon %g, lambda %g)\n",
              st$prediction_time, st$criterion,
              if (st$criterion == "evsi") sprintf(", threshold %g", st$threshold) else "",
              st$horizon, st$lambda))
  risk <- attr(x, "risk")
  df <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  for (p in unique(df$id)) {
    d <- df[df$id == p, setdiff(names(df), "id"), drop = FALSE]
    cat(sprintf("\nPatient %s: current risk %.3f; best %d of %d candidates\n", p, risk[[p]],
                min(n, nrow(d)), nrow(d)))
    print(utils::head(d, n), row.names = FALSE, digits = 4)
    if (st$lambda > 0 && max(d$net) <= 0) {
      cat("No candidate visit is worth its cost (every net <= 0).\n")
    }
  }
  invisible(x)
}
