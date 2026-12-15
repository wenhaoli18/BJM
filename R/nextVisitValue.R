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
#' evaluated on a grid of event times (\code{n_grid}). Because the
#' longitudinal sub-model is Gaussian given \eqn{T}, a future measurement
#' \eqn{\tilde y} of the biomarkers \eqn{S} at time \eqn{u} is, given
#' \eqn{T = t > u} and \eqn{Y}, Gaussian, with a mean that depends on
#' \eqn{t} and a covariance that does not. So
#' \enumerate{
#'   \item \code{n_draws} future measurements are simulated from their
#'     predictive distribution given \eqn{Y} and survival past \eqn{u}
#'     (as \code{\link{simulateTrajectory}} would);
#'   \item each one updates the posterior of \eqn{T} exactly, by the
#'     Gaussian density of \eqn{\tilde y} at every grid point, which is the
#'     risk \code{predictRisk()} would give with \eqn{\tilde y} added to the
#'     history;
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
#' Supported are continuous biomarkers, a survival sub-model without
#' competing risks, right-censored data, and fits from
#' \code{\link{longitudinalSub}}/\code{\link{survivalSub}} or
#' \code{\link{fitBJM}}. Ordinal (copula) biomarkers, competing risks,
#' interval censoring and a frailty shared with the longitudinal sub-model
#' are not supported yet.
#'
#' @inheritParams predictRisk
#' @param long_fit_all Output of \code{\link{longitudinalSub}}, or a
#'   \code{\link{fitBJM}} fit (then leave out \code{survival_fit_all}, and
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
#'   \item{p_alive}{\eqn{P(T > u \mid Y, T > s)}.}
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
                           criterion = c("evsi", "var", "entropy"), threshold = 0.2,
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

  marker_names <- vapply(long_fit_all$lfit, function(f) as.character(formula(f))[2], character(1))
  sets <- nvv_sets(sets, marker_names)
  cost <- nvv_cost(cost, marker_names)

  survival_variable <- survival_time_variable(survival_fit_all)
  for (i in seq_along(data_predict_all)) {
    assert_vars_in_data(time_variable, data_predict_all[[i]],
                         "time_variable", sprintf("data_predict_all[[%d]]", i))
    if (!survival_variable %in% names(data_predict_all[[i]])) {
      data_predict_all[[i]][[survival_variable]] <- rep(NA_real_, nrow(data_predict_all[[i]]))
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

  args <- list(long_fit_all = long_fit_all, survival_fit_all = survival_fit_all,
               s = prediction_time, times = times, sets = sets, horizon = horizon,
               decision_times = decision_times, criterion = criterion, threshold = threshold,
               n_grid = n_grid, draws = draws, survival_variable = survival_variable,
               time_variable = time_variable, survival_variable_all = survival_variable_all,
               survival_trans_function = survival_trans_function)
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

  out <- do.call(rbind, lapply(names(results), function(p) {
    r <- results[[p]]$table
    r$cost <- visit_cost + vapply(strsplit(r$set, ","), function(S) sum(cost[as.integer(S)]),
                                  numeric(1))
    r$net <- r$value - lambda * r$cost
    r <- r[order(-r$net, r$time, r$n_markers), , drop = FALSE]
    data.frame(id = rep(p, nrow(r)), r[c("time", "markers", "n_markers", "value", "p_alive",
                                         "cost", "net")], stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  attr(out, "risk") <- vapply(results, function(r) r$risk, numeric(1))
  attr(out, "settings") <- list(prediction_time = prediction_time, horizon = horizon,
                                criterion = criterion, threshold = threshold,
                                decision_times = decision_times, lambda = lambda,
                                n_draws = n_draws, n_grid = n_grid)
  class(out) <- c("nextVisitValue.BJM", "data.frame")
  out
}

#' Refuse fits \code{nextVisitValue()} does not handle yet
#' @keywords internal
nvv_assert_supported <- function(long_fit_all, survival_fit_all) {
  assert_not_frailty_linked(long_fit_all)
  if (!is.null(long_fit_all$biomarker_type) && any(long_fit_all$biomarker_type != "continuous")) {
    stop("nextVisitValue() supports continuous biomarkers only, not ordinal (copula) ones.",
         call. = FALSE)
  }
  if (length(survival_fit_all$form_conditional_cr) != 0) {
    stop("nextVisitValue() does not support competing risks yet; fit survivalSub() without form_conditional_cr.",
         call. = FALSE)
  }
  if (is_interval_censored(survival_fit_all)) {
    stop("nextVisitValue() does not support interval-censored survival sub-models yet.", call. = FALSE)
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
#' time plus the horizon, in \code{n_grid} equal intervals, with every
#' candidate time, decision time and decision time plus horizon added as an
#' edge (so each window is a union of whole intervals), and \code{n_grid}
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

#' \code{nextVisitValue()} for one patient
#'
#' @param pdat The patient's history up to \code{s}, one data frame per
#'   biomarker (possibly with no rows).
#' @param template The patient's rows the new measurements are copied from.
#' @param draws Common random numbers: \code{U} (uniforms) and \code{Z}
#'   (\code{n_draws x K} normals).
#' @param keep_draws Also return each candidate's simulated measurements
#'   and updated risks (for testing).
#' @return A list: \code{table} (time, markers, n_markers, value,
#'   p_alive), \code{risk} (the current risk), and \code{draws} if asked.
#' @keywords internal
nvv_patient <- function(pdat, template, long_fit_all, survival_fit_all, s, times, sets, horizon,
                        decision_times, criterion, threshold, n_grid, draws, survival_variable,
                        time_variable, survival_variable_all, survival_trans_function,
                        keep_draws = FALSE) {
  lfit <- long_fit_all$lfit
  K <- length(lfit)
  surv_rows <- lapply(template, function(d) d[1, , drop = FALSE])

  ### event-time grid, prior masses f(t) on it (marginalT() reads the
  ### covariates from the first row), and posterior given the history
  end <- max(c(decision_times, times)) + horizon
  upper <- integration_upper_bound(surv_rows, long_fit_all, survival_fit_all, s, min_upper = end)
  edges <- nvv_grid(surv_rows, long_fit_all, survival_fit_all, s, end, upper, n_grid,
                    c(times, decision_times, decision_times + horizon))
  mids <- (edges[-1] + edges[-length(edges)]) / 2
  prior <- as.numeric(marginalT(surv_rows, long_fit_all, survival_fit_all, l_i = edges)[, 1])
  prior <- pmax(prior, 0)

  ### the history and one new row per biomarker at each candidate time
  sigma2 <- vapply(lfit, function(f) f$sigma^2, numeric(1))
  last_rows <- lapply(seq_len(K), function(k) {
    d <- if (nrow(pdat[[k]]) > 0) pdat[[k]] else template[[k]]
    d[nrow(d), , drop = FALSE]
  })
  augment <- function(u) {
    lapply(seq_len(K), function(k) {
      r <- last_rows[[k]]
      r[[time_variable]] <- u
      rbind(pdat[[k]], r)
    })
  }
  n_hist <- vapply(pdat, nrow, integer(1))
  ### stacked positions (biomarker blocks, history then the new row)
  block_start <- cumsum(c(0, n_hist + 1))[seq_len(K)]
  hist_pos <- unlist(lapply(seq_len(K), function(k) block_start[k] + seq_len(n_hist[k])))
  new_pos <- block_start + n_hist + 1
  y <- unlist(lapply(seq_len(K), function(k) pdat[[k]][[as.character(formula(lfit[[k]]))[2]]]))

  moments <- function(u) {
    aug <- augment(u)
    A <- random_effects_design(aug, long_fit_all$long_sub_random, long_fit_all$Sigma_fit)
    C <- A %*% long_fit_all$Sigma_fit %*% t(A) +
      diag(rep(sigma2, n_hist + 1), nrow(A))
    mu <- patient_mean_grid(aug, long_fit_all, mids, survival_variable, survival_variable_all,
                            survival_trans_function)
    list(C = C, mu = mu)
  }

  ### history log-likelihood on the grid (u only shapes the new rows)
  m0 <- moments(times[1])
  if (length(hist_pos) > 0) {
    C11 <- m0$C[hist_pos, hist_pos, drop = FALSE]
    R11 <- chol(C11)
    E <- backsolve(R11, y - m0$mu[hist_pos, , drop = FALSE], transpose = TRUE)
    loglik <- -0.5 * colSums(E^2)
  } else {
    loglik <- rep(0, length(mids))
  }
  logw <- log(prior) + loglik
  w <- exp(logw - max(logw[is.finite(logw)]))
  w[!is.finite(w)] <- 0
  w <- w / sum(w)
  surv_after <- function(t) sum(w[mids > t])
  risk_now <- sum(w[mids <= s + horizon])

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
    alive_u <- mids > u
    p_alive <- sum(w[alive_u])
    taus <- decision_times[decision_times >= u - 1e-10]
    for (S in sets) {
      label <- paste(vapply(lfit[S], function(f) as.character(formula(f))[2], character(1)),
                     collapse = "+")
      if (p_alive <= 0 || length(taus) == 0) {
        rows[[length(rows) + 1]] <- data.frame(time = u, markers = label, n_markers = length(S),
                                               value = 0, p_alive = p_alive,
                                               set = paste(S, collapse = ","))
        next
      }
      np <- new_pos[S]
      C22 <- mm$C[np, np, drop = FALSE]
      if (length(hist_pos) > 0) {
        C21 <- mm$C[np, hist_pos, drop = FALSE]
        G <- t(backsolve(R11, backsolve(R11, t(C21), transpose = TRUE)))   # C21 C11^-1
        mean_new <- mm$mu[np, , drop = FALSE] + G %*% (y - mm$mu[hist_pos, , drop = FALSE])
        V <- C22 - G %*% t(C21)
      } else {
        mean_new <- mm$mu[np, , drop = FALSE]
        V <- C22
      }
      RV <- chol((V + t(V)) / 2)
      ### draws: T from the posterior given T > u, then y~ | T, history
      wu <- ifelse(alive_u, w, 0) / p_alive
      ### (inverse CDF; findInterval() + 1 never lands on a zero-mass
      ### interval, except past the end through rounding, hence the max())
      jm <- pmin(findInterval(draws$U, cumsum(wu)) + 1L, max(which(wu > 0)))
      ytil <- t(mean_new[, jm, drop = FALSE]) + draws$Z[, seq_along(S), drop = FALSE] %*% RV
      ### updated posterior of T for every draw: w_j N(y~_m; mean_j, V), j alive at u
      idx <- which(alive_u)
      Rinv_ytil <- backsolve(RV, t(ytil), transpose = TRUE)                 # |S| x M
      Rinv_mean <- backsolve(RV, mean_new[, idx, drop = FALSE], transpose = TRUE)  # |S| x J
      quad <- outer(colSums(Rinv_ytil^2), rep(1, length(idx))) - 2 * crossprod(Rinv_ytil, Rinv_mean) +
        outer(rep(1, n_draws), colSums(Rinv_mean^2))
      lw <- sweep(-0.5 * quad, 2, log(w[idx]), "+")
      lw <- lw - apply(lw, 1, max)
      W <- exp(lw)
      W <- W / rowSums(W)                                                   # M x J_alive
      t_idx <- mids[idx]
      value <- 0
      risks <- matrix(NA_real_, n_draws, length(taus))
      for (ti in seq_along(taus)) {
        tau <- taus[ti]
        Sm <- rowSums(W[, t_idx > tau, drop = FALSE])                       # P(T > tau | T > u, y~)
        if (sum(Sm) <= 0) next
        num <- rowSums(W[, t_idx > tau & t_idx <= tau + horizon, drop = FALSE])
        p <- ifelse(Sm > 0, num / Sm, 0)
        risks[, ti] <- p
        a <- Sm / sum(Sm)
        pbar <- sum(a * p)
        gain <- sum(a * utility(p)) - utility(pbar)
        if (!(gain > 1e-12)) gain <- 0           # a Jensen gap: >= 0 up to rounding
        value <- value + surv_after(tau) * gain
      }
      rows[[length(rows) + 1]] <- data.frame(time = u, markers = label, n_markers = length(S),
                                             value = value, p_alive = p_alive,
                                             set = paste(S, collapse = ","))
      if (keep_draws) {
        kept[[length(kept) + 1]] <- list(time = u, set = S, ytil = ytil, taus = taus, risks = risks)
      }
    }
  }
  table <- do.call(rbind, rows)
  out <- list(table = table, risk = risk_now)
  if (keep_draws) out$draws <- kept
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
