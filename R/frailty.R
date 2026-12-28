#' Condition a frailty survival sub-model on each patient's earlier episodes
#'
#' @description
#' \strong{Experimental.} With recurrent events (see
#' \code{\link{buildRecurrentEpisodes}}), patients differ in how often they
#' recur for reasons their covariates do not capture: a \emph{frailty}. A gamma
#' frailty term in the survival sub-model,
#' \code{Surv(gap, event_any) ~ covariates + frailty(id)}, fit by
#' \code{\link{survivalSub}}, models it: the hazard of patient \eqn{i}'s
#' episodes is \eqn{Z_i \lambda_0(t) \exp(x^\top \beta)}, with \eqn{Z_i}
#' gamma distributed with mean 1 and variance \eqn{\theta}, the same for all
#' of the patient's episodes. The coefficients are then conditional on
#' \eqn{Z_i}: they are not attenuated by the frailty, and the effect of the
#' episode counter does not absorb the selection of frail patients into later
#' episodes.
#'
#' A patient's earlier episodes say how frail they are. Given them, \eqn{Z_i}
#' is gamma distributed with shape \eqn{a_i = 1/\theta + D_i} and rate
#' \eqn{b_i = 1/\theta + H_i}, where \eqn{D_i} is the number of earlier
#' episodes that ended in an event and \eqn{H_i = \sum_j \Lambda_0(g_{ij})
#' \exp(x_{ij}^\top \beta)} the cumulative hazard the patient was exposed to in
#' them. \code{updateFrailty()} computes this distribution for every patient in
#' \code{episode_history} and returns the survival sub-model with it attached
#' (or, given a \code{\link{fitBJM}} fit with a frailty, the fit, for
#' \code{predict()}). Passed to \code{\link{predictRisk}},
#' \code{\link{predictRecurrentCount}} or any other prediction function in
#' place of \code{survival_fit_all}, it
#' replaces the distribution of the open episode's length,
#' \eqn{S(t \mid x) = \exp(-\Lambda_0(t) e^{x^\top \beta})}, by its average
#' over the patient's frailty,
#' \deqn{S(t \mid x, \mathrm{history}) = (1 + \Lambda_0(t) e^{x^\top \beta} / b_i)^{-a_i},}
#' and \code{predictRecurrentCount()} carries the frailty on to the later
#' episodes it simulates. A patient who is not in \code{episode_history} --
#' for example one at their first discharge -- is given the population
#' distribution of the frailty (\eqn{a_i = b_i = 1/\theta}).
#'
#' @details
#' Patients are matched to their history by the frailty's grouping variable
#' (\code{id} in \code{frailty(id)}), which the prediction data must also have
#' (\code{buildRecurrentEpisodes()} keeps it). Give each prediction its own
#' \code{id} and its own history: predictions for the same patient at several
#' discharges have different histories.
#'
#' \code{episode_history} should hold each patient's episodes \emph{before} the
#' open one the prediction is made for, e.g.
#' \code{episodes$episode_data[episodes$episode_data$event_any == 1, ]} for the
#' output \code{episodes} of \code{buildRecurrentEpisodes()} on the patients'
#' data up to now. The open episode itself must be left out: prediction
#' already conditions on it lasting at least until \code{prediction_time}, and
#' counting it again would count that time twice. Rows whose episode did not
#' end in an event count as censored episodes, with a warning.
#'
#' Here the information about the frailty comes from the event times alone.
#' If the biomarker also depends on the frailty -- frailer patients have
#' different biomarker levels -- put \code{frailty_score} among the
#' biomarker's covariates, in \code{\link{fitBJM}} or in
#' \code{longitudinalSub(..., frailty = survival_fit_all)}, so that the
#' biomarker shares the frailty (see \code{\link{longitudinalSub}}):
#' \code{\link{predictRisk}} and \code{\link{predictRecurrentCount}} then
#' combine the history and the open episode's biomarkers in the frailty's
#' distribution. A longitudinal sub-model that describes the biomarker given
#' the episode's length only cannot: in the simulations of the
#' recurrent-events article, the history and the biomarker then pulled the
#' prediction of the next event in opposite directions, and it came out too
#' moderate. Only a gamma frailty is supported (\code{frailty(id)},
#' \code{survival}'s default, or \code{frailty.gamma(id)}).
#'
#' @param survival_fit_all A survival sub-model from \code{\link{survivalSub}}
#'   with a gamma frailty term, e.g. \code{Surv(gap, event_any) ~ age + sex +
#'   episode + frailty(id)}; or a \code{\link{fitBJM}} fit with one, whose
#'   survival sub-model is then updated.
#' @param episode_history The patients' earlier episodes, one row per episode,
#'   with the columns \code{form_marginal_surv} uses (the episode length and
#'   event indicator, the covariates and the frailty's grouping variable), as in
#'   the \code{episode_data} of \code{\link{buildRecurrentEpisodes}}. A history
#'   attached before is replaced.
#'
#' @return \code{survival_fit_all}, with each patient's frailty distribution
#'   in \code{$frailty$posterior} (columns \code{group}, \code{shape},
#'   \code{rate}, \code{n_episodes}, \code{n_events} and \code{mean}, the
#'   posterior mean of \eqn{Z_i}). For a \code{fitBJM} fit, the fit, with
#'   that in its survival sub-model, ready for \code{predict()}.
#'
#' @seealso \code{\link{buildRecurrentEpisodes}}, \code{\link{predictRecurrentCount}},
#'   \code{\link{predictRisk}}
#'
#' @examples
#' ## Recurrent events whose rate varies between patients (a gamma frailty)
#' set.seed(1)
#' data_events <- do.call(rbind, lapply(1:80, function(id) {
#'   z <- rgamma(1, shape = 2, rate = 2)           # the patient's frailty
#'   time <- cumsum(rexp(10, rate = 0.5 * z))      # times of their events
#'   k <- sum(time < 6)                            # follow-up ends at 6
#'   data.frame(id = id, time = c(time[seq_len(k)], 6), status = c(rep(1, k), 0),
#'              age = round(50 + rnorm(1, sd = 8)))
#' }))
#' built <- buildRecurrentEpisodes(data_events)
#' fit <- survivalSub(built$episode_data,
#'                    Surv(gap, event_any) ~ age + episode + frailty(id), NULL)
#' fit$frailty$theta                                # estimated frailty variance
#'
#' ## A new patient, in their 3rd episode after two short ones
#' history <- data.frame(id = 1001, gap = c(0.3, 0.4), event_any = 1, age = 55,
#'                       episode = 1:2)
#' updateFrailty(fit, history)$frailty$posterior    # mean > 1: frailer than average
#' @export
updateFrailty <- function(survival_fit_all, episode_history) {
  if (inherits(survival_fit_all, "fitBJM")) {
    fit <- survival_fit_all
    if (is.null(fit$survival_fit_all$frailty)) {
      stop(paste0("This fitBJM() fit has no frailty term: fit it with a gamma frailty in ",
                  "`form_marginal_surv`, e.g. Surv(gap, event_any) ~ age + episode + frailty(id)."),
           call. = FALSE)
    }
    fit$survival_fit_all <- updateFrailty(fit$survival_fit_all, episode_history)
    fit$survival_fit_all_list <- list(fit$survival_fit_all)
    return(fit)
  }
  assert_class(survival_fit_all, "survivalSub.BJM", "survival_fit_all", "survivalSub() or fitBJM")
  frail <- survival_fit_all$frailty
  if (is.null(frail)) {
    stop(paste0("`survival_fit_all` has no frailty term: fit it with survivalSub() and a gamma ",
                "frailty in `form_marginal_surv`, e.g. Surv(gap, event_any) ~ age + episode + frailty(id)."),
         call. = FALSE)
  }
  ### no earlier episodes for anyone (e.g. everyone at their first discharge)
  if (is.data.frame(episode_history) && nrow(episode_history) == 0) {
    survival_fit_all$frailty$posterior <- NULL
    return(survival_fit_all)
  }
  assert_data_frame(episode_history, "episode_history")
  form <- survival_fit_all$form_marginal_surv
  assert_vars_in_data(all.vars(form), episode_history, "form_marginal_surv", "episode_history")

  y <- eval(form[[2]], episode_history, environment(form))
  time <- y[, "time"]
  status <- y[, "status"]
  lp <- survival_lp(survival_fit_all, episode_history)
  h0 <- frailty_cum_basehaz_at(survival_fit_all, episode_history, time)
  hazard <- exp(lp) * h0
  group <- id_label(episode_history[[frail$variable]])
  bad <- is.na(time) | is.na(status) | is.na(hazard) | is.na(group)
  if (any(bad)) {
    stop(sprintf(paste0(
      "%d row(s) of `episode_history` have a missing episode length, event indicator, covariate ",
      "or `%s` (e.g. row %d): the frailty cannot be updated with them."),
      sum(bad), frail$variable, which(bad)[1]), call. = FALSE)
  }
  if (any(status == 0)) {
    warning(sprintf(paste0(
      "%d row(s) of `episode_history` did not end in an event and are counted as censored episodes. ",
      "Leave out the open episode each prediction is made for: prediction already conditions on it."),
      sum(status == 0)), call. = FALSE)
  }

  survival_fit_all$frailty$posterior <- frailty_posterior_from(frail$theta, group, status, hazard)
  survival_fit_all
}

#' Gamma frailty distribution of each group given its episodes
#'
#' @description Internal: the shape \eqn{1/\theta + D} and rate
#' \eqn{1/\theta + H} of each group's frailty given its episodes, from each
#' episode's group label, event indicator and cumulative hazard
#' \eqn{\Lambda_0(g) e^{x^\top \beta}}. \code{frailty_training_posterior()}
#' applies it to the episodes the survival sub-model was fit on (the rows
#' \code{coxph()} kept), giving each training patient's frailty given all of
#' their episodes.
#' @return A data frame with columns \code{group}, \code{shape}, \code{rate},
#'   \code{n_episodes}, \code{n_events} and \code{mean}.
#' @keywords internal
frailty_posterior_from <- function(theta, group, status, hazard) {
  prior <- 1 / theta
  groups <- unique(group)
  f <- factor(group, levels = groups)
  n_events <- c(tapply(status, f, sum))
  cum_hazard <- c(tapply(hazard, f, sum))
  shape <- prior + n_events
  rate <- prior + cum_hazard
  data.frame(group = groups, shape = unname(shape), rate = unname(rate),
             n_episodes = as.integer(table(f)), n_events = unname(n_events),
             mean = unname(shape / rate), stringsAsFactors = FALSE)
}

#' @rdname frailty_posterior_from
#' @param survival_fit_all A \code{survivalSub()} fit with a frailty term.
#' @param data The data it was fit on.
frailty_training_posterior <- function(survival_fit_all, data) {
  coxph_fit <- survival_fit_all$coxph_fit
  used <- seq_len(nrow(data))
  if (length(coxph_fit$na.action) > 0) used <- setdiff(used, as.integer(coxph_fit$na.action))
  d <- data[used, , drop = FALSE]
  y <- coxph_fit$y
  hazard <- exp(survival_lp(survival_fit_all, d)) * frailty_cum_basehaz_at(survival_fit_all, d, y[, "time"])
  frailty_posterior_from(survival_fit_all$frailty$theta, id_label(d[[survival_fit_all$frailty$variable]]),
                         y[, "status"], hazard)
}

#' Frailty term of a survival sub-model
#'
#' @description Internal helpers for a gamma frailty in the survival
#' sub-model. \code{frailty_term_label()} finds the term (\code{frailty()},
#' \code{frailty.gamma()}, \code{frailty.gaussian()} or \code{frailty.t()}) in
#' a formula; \code{frailty_setup()} reads what prediction needs off a fitted
#' \code{coxph()}: the grouping variable, the variance \eqn{\theta}, and the
#' Breslow baseline cumulative hazard \emph{with each group's estimated
#' frailty as an offset}. \code{survival::basehaz()} leaves the frailties
#' out, which on a frailty fit gives a baseline for the wrong model (in a
#' simulation, a third of the right one).
#' @keywords internal
frailty_term_label <- function(form) {
  specials <- c("frailty", "frailty.gamma", "frailty.gaussian", "frailty.t")
  tt <- stats::terms(form, specials = specials)
  idx <- unlist(attr(tt, "specials")[specials])
  if (length(idx) == 0) return(NULL)
  vars <- as.list(attr(tt, "variables"))[-1]
  labels <- vapply(vars[idx], function(v) paste(deparse(v), collapse = ""), character(1))
  if (length(labels) > 1) {
    stop("`form_marginal_surv` can have at most one frailty term.", call. = FALSE)
  }
  labels
}

#' @rdname frailty_term_label
frailty_check_term <- function(form) {
  label <- frailty_term_label(form)
  if (is.null(label)) return(NULL)
  call <- parse_term(label)
  fun <- as.character(call[[1]])
  distribution <- switch(fun,
    frailty.gamma = "gamma", frailty.gaussian = "gaussian", frailty.t = "t",
    {
      mc <- match.call(survival::frailty, call)
      d <- if (is.null(mc$distribution)) "gamma" else eval(mc$distribution, baseenv())
      c("gamma", "gaussian", "t")[pmatch(d, c("gamma", "gaussian", "t"))]
    })
  if (!identical(distribution, "gamma")) {
    stop(paste0("Only a gamma frailty is supported for prediction: use frailty(id) (survival's ",
                "default) or frailty.gamma(id)."), call. = FALSE)
  }
  variable <- all.vars(call[[2]])
  if (length(variable) != 1) {
    stop("The frailty term must group by a single variable, e.g. frailty(id).", call. = FALSE)
  }
  variable
}

#' @rdname frailty_term_label
frailty_setup <- function(coxph_fit, form) {
  variable <- frailty_check_term(form)
  if (is.null(variable)) return(NULL)
  y <- coxph_fit$y
  if (ncol(y) != 2) {
    stop("A frailty term needs a right-censored Surv(time, status) outcome.", call. = FALSE)
  }
  history <- coxph_fit$history[[1]]
  theta <- if (is.matrix(history$history)) history$history[nrow(history$history), 1] else history$theta
  ### a variance estimated at (nearly) 0 means no frailty; keep 1/theta finite
  theta <- max(theta, 1e-8)

  ### each episode's linear predictor with its group's estimated log frailty
  ### (for a gamma frailty, the log of its posterior mean at the fitted
  ### baseline: the EM solution coxph() converges to)
  if (is.null(coxph_fit$frail)) {
    stop(paste0("The frailty term was fit as a non-sparse penalty (5 or fewer groups); a frailty ",
                "needs more groups (patients) than that."), call. = FALSE)
  }
  x <- coxph_fit$x
  frail_col <- grep("^frailty(\\.[a-z]+)?\\(", colnames(x))
  if (length(frail_col) != 1) stop("Internal error: the frailty column of the Cox fit was not found.", call. = FALSE)
  b <- stats::coef(coxph_fit)
  b <- b[!is.na(b)]
  group_index <- x[, frail_col]
  lp_fixed <- if (length(b) > 0) c(x[, names(b), drop = FALSE] %*% b) else rep(0, nrow(x))
  eta <- lp_fixed + coxph_fit$frail[group_index]
  if (is.null(coxph_fit$strata)) {
    cum_basehaz <- breslow_basehaz(y[, "time"], y[, "status"], eta)
  } else {
    st <- as.character(coxph_fit$strata)
    cum_basehaz <- do.call(rbind, lapply(unique(st), function(s) {
      rows <- st == s
      cbind(breslow_basehaz(y[rows, "time"], y[rows, "status"], eta[rows]), strata = s)
    }))
    cum_basehaz$strata <- as.character(cum_basehaz$strata)
  }
  list(variable = variable, distribution = "gamma", theta = theta,
       n_groups = length(coxph_fit$frail), cum_basehaz = cum_basehaz, posterior = NULL)
}

#' Survival averaged over a gamma frailty
#'
#' @description \code{frailty_survival()}: given the conditional cumulative
#' hazard \code{x} \eqn{= \Lambda_0(t) e^{lp}} (a vector, or a matrix with one
#' column per patient), the survival probability \eqn{\exp(-x)} without a
#' frailty (\code{shape = NULL}), or averaged over a gamma(\code{shape},
#' \code{rate}) frailty, \eqn{(1 + x / \mathrm{rate})^{-\mathrm{shape}}}, with
#' one shape and rate per patient. Surviving to time \eqn{s} turns the rate
#' into \code{rate} \eqn{+ x(s)}, so the survival from \eqn{s} on is
#' \code{frailty_survival(x(t) - x(s), shape, rate + x(s))}.
#' @keywords internal
frailty_survival <- function(x, shape = NULL, rate = NULL) {
  if (is.null(shape)) return(exp(-x))
  if (is.matrix(x)) {
    exp(-sweep(log1p(sweep(x, 2, rate, "/")), 2, shape, "*"))
  } else {
    exp(-shape * log1p(x / rate))
  }
}

#' @describeIn frailty_survival Each patient's frailty distribution (shape and
#'   rate), from the history attached by \code{updateFrailty()} or the
#'   population distribution for a patient without one; \code{NULL} without a
#'   frailty term.
#' @param survival_fit_all Output of \code{survivalSub()}.
#' @param newdata One row per patient.
frailty_params <- function(survival_fit_all, newdata) {
  frail <- survival_fit_all$frailty
  if (is.null(frail)) return(NULL)
  n <- nrow(newdata)
  shape <- rate <- rep(1 / frail$theta, n)
  post <- frail$posterior
  if (!is.null(post) && nrow(post) > 0) {
    if (!frail$variable %in% names(newdata)) {
      stop(sprintf(paste0(
        "The prediction data have no `%s` column, which matches patients to the history attached by ",
        "updateFrailty()."), frail$variable), call. = FALSE)
    }
    m <- match(id_label(newdata[[frail$variable]]), post$group)
    known <- !is.na(m)
    shape[known] <- post$shape[m[known]]
    rate[known] <- post$rate[m[known]]
  }
  list(shape = shape, rate = rate)
}

#' @describeIn frailty_survival The patients in \code{cols} of \code{params}.
#' @param params Output of \code{frailty_params()}.
#' @param cols Indices of the patients to keep.
frailty_params_subset <- function(params, cols) {
  if (is.null(params)) return(NULL)
  list(shape = params$shape[cols], rate = params$rate[cols])
}

#' @describeIn frailty_survival Baseline cumulative hazard at \code{time} for
#'   each row of \code{newdata}, in its own stratum.
#' @param time Times, one per row of \code{newdata}.
frailty_cum_basehaz_at <- function(survival_fit_all, newdata, time) {
  cum_basehaz_by_strata(survival_fit_all, survival_patient_strata(survival_fit_all, newdata), time)
}

#' @describeIn frailty_survival Baseline cumulative hazard at \code{time}, in
#'   the stratum \code{strata} (\code{NULL}: not stratified); \code{time} may
#'   be a matrix with one row per element of \code{strata}.
#' @param strata Each patient's stratum, from \code{survival_patient_strata()}.
cum_basehaz_by_strata <- function(survival_fit_all, strata, time) {
  cum_basehaz_all <- survival_cum_basehaz(survival_fit_all)
  out <- time
  out[] <- NA_real_
  if (is.null(strata)) {
    out[] <- cumulative_baseline_at(cum_basehaz_all, c(time))
    return(out)
  }
  for (s in intersect(unique(strata), as.character(cum_basehaz_all$strata))) {
    rows <- which(strata == s)
    at <- if (is.matrix(time)) time[rows, , drop = FALSE] else time[rows]
    value <- cumulative_baseline_at(cum_basehaz_all[cum_basehaz_all$strata == s, c("hazard", "time")], c(at))
    if (is.matrix(time)) out[rows, ] <- value else out[rows] <- value
  }
  out
}

#' Invert a baseline cumulative hazard
#'
#' @description The smallest time \eqn{t} at which the Breslow step function
#' reaches \code{h} (so that \eqn{G = } \code{invert_cum_basehaz(H, E / r)}
#' with \eqn{E} standard exponential has survival function
#' \eqn{\exp(-r \Lambda_0(t))}), continued past the table's last time by the
#' same linear extrapolation \code{cumulative_baseline_at()} uses; \code{Inf}
#' where that extrapolation is flat.
#' @param cum_basehaz A data frame with columns \code{hazard} and \code{time}.
#' @param h Cumulative hazard values.
#' @keywords internal
invert_cum_basehaz <- function(cum_basehaz, h) {
  cb <- cum_basehaz[order(cum_basehaz$time), c("hazard", "time")]
  n <- nrow(cb)
  j <- findInterval(h, cb$hazard, left.open = TRUE) + 1L
  out <- cb$time[pmin(j, n)]
  beyond <- !is.na(h) & j > n
  if (any(beyond)) {
    slope <- extrapolation_slope(cb)
    out[beyond] <- if (slope > 0) cb$time[n] + (h[beyond] - cb$hazard[n]) / slope else Inf
  }
  out[is.na(h)] <- NA_real_
  out
}
