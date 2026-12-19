#' Predict the number of recurrent events in a window, by rolling episodes forward
#'
#' @description
#' \strong{Experimental.} For a patient at the start of (or partway through)
#' an episode of a gap-time recurrent-event model fit with
#' \code{\link{buildRecurrentEpisodes}}, predicts the distribution of the
#' \emph{number} of recurrences in \code{(prediction_time, prediction_time +
#' horizon]}, together with the probability of dying in it, by Monte Carlo:
#' every patient is simulated forward \code{n_sim} times, episode after
#' episode, until the window closes or the patient dies. \code{predictRisk()}
#' answers "is the \emph{next} event a recurrence or a terminal event, and
#' when"; this answers "how many recurrences". With a \code{\link{fitBJM}}
#' fit, \code{predict(fit, type = "recurrent_count")} (see
#' \code{\link{predict.fitBJM}}) calls this function.
#'
#' @details
#' Each simulated path goes as follows.
#' \enumerate{
#'   \item The \emph{current} (open) episode's event time and type are drawn
#'   with \code{\link{simulateTrajectory}}, from their posterior given the
#'   patient's biomarker history in that episode -- the same distribution
#'   \code{\link{predictRisk}} integrates, so the first step uses the
#'   biomarkers exactly as \code{predictRisk()} does.
#'   \item If the event is a terminal event inside the window, the path
#'   ends (the patient dies). If it is a recurrence inside the window, the
#'   count goes up by one; a stay length is then drawn (from
#'   \code{stay_lengths}) and the next episode starts at discharge. If the
#'   event (or the discharge) falls after the window closes, the path ends.
#'   \item Each \emph{later} episode is drawn the same way, but with no
#'   biomarker history -- the patient has not been observed in it yet -- so
#'   from the model's prior given the patient's covariates, with the episode
#'   counter advanced by \code{next_covariates}. Repeat until no path is
#'   still running, or \code{max_stages} episodes have been drawn.
#' }
#' \strong{A patient-level frailty.} Patients often differ in how often they
#' recur for reasons their covariates do not capture: a frailty. Without a
#' frailty term in the survival sub-model, only the first step uses anything
#' patient-specific beyond the covariates (the biomarkers), so the frailty is
#' not carried forward: the patients who reach later episodes are mostly the
#' frailer ones, the fitted effect of the episode counter absorbs that
#' selection, and rolled forward it makes the expected counts too extreme --
#' too high for the patients predicted to recur most, too low for those
#' predicted to recur least. Fit the survival sub-model with a gamma frailty,
#' \code{Surv(gap, event_any) ~ covariates + frailty(id)}, and pass it
#' through \code{\link{updateFrailty}} with each patient's earlier episodes.
#' Each simulated path then draws the patient's frailty from its distribution
#' given those episodes and the length drawn for the open one, and every later
#' episode is drawn from the hazard given that frailty (by inverting the
#' baseline cumulative hazard), with its type from the event-type model. See
#' \code{\link{updateFrailty}} and the recurrent-events article, which also
#' compares this with putting the observed gap history among the covariates.
#'
#' If the biomarker depends on the frailty too, put \code{frailty_score}
#' among its covariates, in \code{\link{fitBJM}} or in
#' \code{longitudinalSub(..., frailty = survival_fit_all)} (see
#' \code{\link{longitudinalSub}}). The first step then draws the open
#' episode's event time, its type and the patient's frailty jointly, from
#' their distribution given the earlier episodes and the open episode's
#' biomarkers, on the event-time grid \code{simulateTrajectory()} would use;
#' the later episodes are drawn given that frailty. Without the link, the
#' biomarker's information about the frailty is lost for the later episodes,
#' and in simulations the expected counts came out too extreme.
#'
#' The stay length is not part of the backward joint model, so it has to be
#' supplied. The default, \code{0}, means a recurrence takes no time (a
#' tumour recurrence, say); for hospitalizations pass observed stay lengths
#' (they are resampled with replacement), or, when stays differ between
#' patients or grow with each admission, a function that draws them (see
#' \code{stay_lengths}).
#'
#' @param data_predict The rows of the patients' \emph{open} episode, as
#'   \code{predictRisk()} takes them (for example the \code{long_data}
#'   rows of \code{buildRecurrentEpisodes()} for each patient's last
#'   episode, whose \code{gap} is \code{NA}): one \code{data.frame} used
#'   for every biomarker, or a list of data frames, one per biomarker, as
#'   \code{buildRecurrentEpisodes()} returns for a list \code{data_long}; one patient
#'   per \code{id}: more than one episode for the same patient is an error.
#'   A patient whose \code{gap} is not \code{NA} and lies below
#'   \code{prediction_time} counts as no longer at risk, and is an error too
#'   rather than a silent zero. The patient's last row (in the first data
#'   frame that has the patient) supplies the covariates of later episodes.
#' @param long_fit_all,survival_fit_all Fits from \code{\link{longitudinalSub}}
#'   and \code{\link{survivalSub}}, on episode data; or, as \code{long_fit_all},
#'   a \code{\link{fitBJM}} fit on episode data, whose longitudinal sub-model
#'   then uses the open (censored) episodes too. A fit also supplies
#'   \code{survival_fit_all}, \code{time_variable},
#'   \code{survival_variable_all} and \code{survival_trans_function}: leave
#'   them out and name the arguments that follow, as in the example, or call
#'   \code{predict(fit, newdata = data_predict, ...,}
#'   \code{type = "recurrent_count")}, which gives the same.
#'   A gamma frailty needs the sub-models (\code{fitBJM()} does not fit
#'   one): pass the survival sub-model through \code{\link{updateFrailty}}
#'   with the patients' earlier episodes (a patient past their first episode
#'   without them is given the population's frailty distribution, with a
#'   warning).
#' @param prediction_time The time (on the episode clock, as in
#'   \code{predictRisk()}) the prediction is made at: \code{0} at discharge.
#' @param horizon Length of the window after \code{prediction_time}, in the
#'   same time unit.
#' @param time_variable Name of the time variable of the longitudinal
#'   sub-model (e.g. \code{"time_in_episode"}); taken from a \code{fitBJM}
#'   fit.
#' @param survival_variable_all,survival_trans_function As in
#'   \code{\link{predictRisk}}; taken from a \code{fitBJM} fit.
#' @param episode_variable Name of the episode-counter covariate (default
#'   \code{"episode"}); used only by the default \code{next_covariates}, and
#'   ignored if the data has no such column.
#' @param next_covariates Optional \code{function(row, k)} returning the
#'   one-row covariate data frame of the episode \code{k} episodes after the
#'   open one (\code{k = 1, 2, ...}), given the patient's last row of
#'   \code{data_predict} as \code{row}. The default adds \code{k} to
#'   \code{episode_variable}, but not beyond the largest episode number in the
#'   data the survival sub-model was fit on: past it the fitted effect of the
#'   counter is an extrapolation (a hazard that grows with each earlier
#'   recurrence would be multiplied a hundredfold or more by episode 30), and
#'   the simulated paths would run on through ever shorter episodes.
#' @param stay_lengths A numeric vector of non-negative stay lengths (the
#'   time between a recurrence and the discharge that restarts the process),
#'   resampled with replacement. \code{0} (default): none. Or a
#'   \code{function(row, k, n)} returning \code{n} non-negative stay lengths
#'   for a patient whose episode \code{row} (a one-row data frame of its
#'   covariates; \code{k} episodes after the open one, so \code{0} for the
#'   open episode) has just ended in a recurrence in \code{n} of the
#'   simulated paths: to draw them from the stays of similar patients, say,
#'   or from a model of the stay length.
#' @param n_sim Paths simulated per patient.
#' @param max_stages Most episodes drawn per path (including the first);
#'   paths still running at the cap are counted as they stand, with a
#'   warning.
#' @param bandcount2 Event-time grid size passed to
#'   \code{\link{simulateTrajectory}}.
#' @param seed Optional integer seed; the caller's random number stream is
#'   left unchanged.
#'
#' @return An object of class \code{"predictRecurrentCount.BJM"}, a list with
#'   \describe{
#'   \item{summary}{One row per patient: \code{mean_count} (expected number
#'   of recurrences in the window), \code{p_count_0}, \code{p_count_1},
#'   \code{p_count_2}, \code{p_count_3plus}, \code{p_ge1}, \code{p_ge2}, and
#'   \code{p_death} (probability of dying in the window, outside hospital:
#'   a death during a stay is not part of the model, see
#'   \code{\link{buildRecurrentEpisodes}}).}
#'   \item{counts}{The raw draws: a patients x \code{n_sim} matrix of
#'   recurrence counts.}
#'   \item{died}{A patients x \code{n_sim} logical matrix: died in the window.}
#'   \item{horizon, prediction_time, n_sim}{As supplied.}
#'   \item{stages}{Most episodes drawn on any path.}
#'   \item{capped}{\code{TRUE} if some path was still running when
#'   \code{max_stages} stopped it (a warning, giving their share, is also
#'   given): its later recurrences are not counted, so the counts are
#'   slightly low.}
#'   \item{capped_fraction}{The share of all simulated paths stopped by
#'   \code{max_stages} (\code{0} if none).}
#'   }
#'
#' @seealso \code{\link{buildRecurrentEpisodes}}, \code{\link{predictRisk}},
#'   \code{\link{simulateTrajectory}}
#'
#' @examples
#' ## Simulated recurrent events and a biomarker. Subject 9999 is still at
#' ## risk in their 2nd episode, and is who we predict for.
#' set.seed(1)
#' n <- 60
#' data_events <- do.call(rbind, lapply(seq_len(n), function(id) {
#'   k <- sample(1:3, 1)
#'   data.frame(
#'     id = id, time = cumsum(rexp(k, rate = 1)),
#'     status = c(rep(1, k - 1), sample(c(0, 2), 1, prob = c(0.6, 0.4))),
#'     age = round(50 + rnorm(1, sd = 8)), sex = id %% 2
#'   )
#' }))
#' data_events <- rbind(data_events, data.frame(
#'   id = 9999, time = c(0.8, 1.6), status = c(1, 0), age = 55, sex = 1
#' ))
#' data_long <- do.call(rbind, lapply(c(seq_len(n), 9999), function(id) {
#'   tt <- seq(0, max(data_events$time[data_events$id == id]) + 0.2, by = 0.25)
#'   data.frame(id = id, year = tt, biomarker = rnorm(length(tt)))
#' }))
#' built <- buildRecurrentEpisodes(data_events, data_long, time_variable_long = "year")
#'
#' ## One survival "subject" per episode; the longitudinal sub-model is fit to
#' ## every episode, the open (censored) ones included
#' fit_recur <- fitBJM(
#'   built$episode_data, built$long_data,
#'   form_marginal_surv = Surv(gap, event_any) ~ age + sex + episode,
#'   form_conditional_cr = event_type ~ gap + age + sex + episode,
#'   long_sub_fixed = biomarker ~ time_in_episode + age + sex + gap + gap * time_in_episode,
#'   long_sub_random = ~ time_in_episode | episode_id,
#'   time_variable = "time_in_episode"
#' )
#'
#' ## The number of recurrences over the next 3 time units; predict(fit_recur,
#' ## newdata = open, ..., type = "recurrent_count") gives the same
#' open <- built$long_data[built$long_data$id == 9999 & built$long_data$event_any == 0, ]
#' counts <- predictRecurrentCount(
#'   open, fit_recur, prediction_time = max(open$time_in_episode), horizon = 3,
#'   n_sim = 50, bandcount2 = 30, seed = 1
#' )
#' counts
#' @keywords internal
#' @export
predictRecurrentCount <- function(data_predict, long_fit_all, survival_fit_all,
                                  prediction_time, horizon, time_variable,
                                  survival_variable_all = list(),
                                  survival_trans_function = list(),
                                  episode_variable = "episode",
                                  next_covariates = NULL,
                                  stay_lengths = 0,
                                  n_sim = 200, max_stages = 10,
                                  bandcount2 = 100, seed = NULL) {
  if (inherits(long_fit_all, "fitBJM")) {
    ### the event-time transformations have defaults here, which would reach
    ### fitBJM_parts() as given: pass on only the arguments actually given
    given <- list(fit = long_fit_all, caller = "predictRecurrentCount")
    if (!missing(survival_fit_all)) given["survival_fit_all"] <- list(survival_fit_all)
    if (!missing(time_variable)) given["time_variable"] <- list(time_variable)
    if (!missing(survival_variable_all)) given["survival_variable_all"] <- list(survival_variable_all)
    if (!missing(survival_trans_function)) given["survival_trans_function"] <- list(survival_trans_function)
    parts <- do.call(fitBJM_parts, given)
    long_fit_all <- parts$long_fit_all
    survival_fit_all <- parts$survival_fit_all
    time_variable <- parts$time_variable
    survival_variable_all <- parts$survival_variable_all
    survival_trans_function <- parts$survival_trans_function
    data_predict <- add_unknown_outcome(data_predict, survival_fit_all, length(long_fit_all$lfit))
  }
  assert_class(long_fit_all, "longitudinalSub.BJM", "long_fit_all", "longitudinalSub() or fitBJM")
  assert_class(survival_fit_all, "survivalSub.BJM", "survival_fit_all", "survivalSub")
  assert_data_list(data_predict, "data_predict", length(long_fit_all$lfit), allow_bare_df = TRUE)
  assert_scalar_numeric(prediction_time, "prediction_time")
  assert_scalar_numeric(horizon, "horizon", positive = TRUE)
  assert_string(time_variable, "time_variable")
  assert_string(episode_variable, "episode_variable")
  assert_positive_integer(n_sim, "n_sim")
  assert_positive_integer(max_stages, "max_stages")
  if (!is.function(stay_lengths) &&
      (!is.numeric(stay_lengths) || length(stay_lengths) == 0 || anyNA(stay_lengths) ||
       any(stay_lengths < 0))) {
    stop("`stay_lengths` must be a non-empty numeric vector of non-negative values, or a function(row, k, n).",
         call. = FALSE)
  }
  if (!is.null(next_covariates) && !is.function(next_covariates)) {
    stop("`next_covariates` must be NULL or a function(row, k).", call. = FALSE)
  }
  if (!is.null(seed)) local_r_seed(seed)

  id <- as.character(nlme::splitFormula(long_fit_all$long_sub_random[[1]], "|")[[2]])[2]
  ### one data frame per biomarker (a bare data frame is used for all)
  data_list <- if (is.data.frame(data_predict)) list(data_predict) else data_predict
  for (k in seq_along(data_list)) {
    assert_vars_in_data(c(id, time_variable), data_list[[k]], "the id / time variables",
                        if (is.data.frame(data_predict)) "data_predict" else sprintf("data_predict[[%d]]", k))
  }
  ### a longitudinal sub-model sharing the survival sub-model's frailty
  ### (longitudinalSub(frailty = )): check the pair, set the score's column
  linked <- !is.null(long_fit_all$frailty_link)
  data_list <- frailty_link_prepare(data_list, long_fit_all, survival_fit_all)
  id_chr_list <- lapply(data_list, function(d) as.character(d[[id]]))
  id_chr <- unlist(id_chr_list)
  if (anyNA(id_chr)) stop(sprintf("`%s` in `data_predict` must not contain missing values.", id), call. = FALSE)
  pids <- unique(id_chr)
  n_p <- length(pids)
  has_episode <- vapply(data_list, function(d) episode_variable %in% names(d), logical(1))
  if (any(has_episode)) {
    n_episodes <- tapply(unlist(lapply(data_list[has_episode], function(d) as.character(d[[episode_variable]]))),
                         unlist(id_chr_list[has_episode]), function(x) length(unique(x)))
    if (any(n_episodes > 1)) {
      stop(sprintf(paste0(
        "`data_predict` has more than one `%s` for %d patient(s) (e.g. %s). It must hold only each ",
        "patient's open episode, one `%s` per prediction -- predictions for the same patient at ",
        "several discharges need separate ids."),
        episode_variable, sum(n_episodes > 1), paste(first_n(names(n_episodes)[n_episodes > 1], 3), collapse = ", "), id),
        call. = FALSE)
    }
  }
  has_cr <- length(survival_fit_all$form_conditional_cr) != 0
  type_variable <- if (has_cr) all.vars(survival_fit_all$form_conditional_cr[[2]]) else NULL
  response_names <- vapply(long_fit_all$long_sub_fixed, function(f) all.vars(f)[1], character(1))
  survival_variable <- survival_time_variable(survival_fit_all)

  if (is.null(next_covariates)) {
    next_covariates <- default_next_covariates(episode_variable,
                                               training_episode_max(survival_fit_all, episode_variable))
  }

  draw_stage <- function(df, pred_time) {
    sim <- simulateTrajectory_submodels(df, long_fit_all, survival_fit_all,
                              prediction_time = pred_time, times = pred_time,
                              time_variable = time_variable,
                              survival_variable_all = survival_variable_all,
                              survival_trans_function = survival_trans_function,
                              n_sim = n_sim, bandcount2 = bandcount2,
                              max_event_time = Inf, truncate = FALSE)
    row_i <- match(as.character(sim[[id]]), pids)
    ev <- ty <- matrix(NA_real_, n_p, n_sim)
    ev[cbind(row_i, sim$sim)] <- sim$event_time
    ty[cbind(row_i, sim$sim)] <- if (has_cr) sim[[type_variable]] else 0
    list(event_time = ev, type = ty)
  }

  ### a later episode under a gamma frailty: its length by inverting the
  ### baseline cumulative hazard at E / (Z exp(lp)), E standard exponential,
  ### and its type from the event-type model at that length
  draw_stage_frailty <- function(rows, who, Z, active) {
    ev <- ty <- matrix(NA_real_, n_p, n_sim)
    lp <- survival_lp(survival_fit_all, rows)
    target <- matrix(stats::rexp(n_p * n_sim), n_p, n_sim) / (Z * exp(lp_rows_to_patients(lp, who)))
    cells <- which(active, arr.ind = TRUE)
    if (nrow(cells) == 0) return(list(event_time = ev, type = ty))
    row_of_cell <- match(cells[, 1], who)
    cum_basehaz_all <- survival_cum_basehaz(survival_fit_all)
    strata <- survival_patient_strata(survival_fit_all, rows)
    gap <- rep(NA_real_, nrow(cells))
    if (is.null(strata)) {
      gap <- invert_cum_basehaz(cum_basehaz_all, target[cells])
    } else {
      for (st in unique(strata[row_of_cell])) {
        k <- which(strata[row_of_cell] == st)
        gap[k] <- invert_cum_basehaz(cum_basehaz_all[cum_basehaz_all$strata == st, c("hazard", "time")],
                                     target[cells][k])
      }
    }
    ev[cells] <- gap
    ty[cells] <- 0
    if (has_cr) {
      finite <- which(is.finite(gap))
      if (length(finite) > 0) {
        d <- rows[row_of_cell[finite], , drop = FALSE]
        d[[survival_variable]] <- gap[finite]
        ty[cells[finite, , drop = FALSE]] <- stats::rbinom(length(finite), 1,
                                                           event_type_prob(survival_fit_all, d))
      }
    }
    list(event_time = ev, type = ty)
  }
  lp_rows_to_patients <- function(lp, who) {
    out <- rep(NA_real_, n_p)
    out[who] <- lp
    out
  }

  ## stage 1: the open episode, given its biomarkers (with a shared frailty,
  ## its event time, type and the frailty jointly)
  s1 <- if (linked) {
    draw_open_linked(if (is.data.frame(data_predict)) data_list[[1]] else data_list, long_fit_all,
                     survival_fit_all, prediction_time, time_variable, survival_variable_all,
                     survival_trans_function, n_sim, bandcount2, pids)
  } else {
    draw_stage(data_predict, prediction_time)
  }
  no_draw <- pids[rowSums(!is.na(s1$event_time)) == 0]
  if (length(no_draw) > 0) {
    stop(sprintf(paste0(
      "No prediction could be made for %d of %d patient(s) (e.g. %s). The usual cause is that their `%s` ",
      "is not NA and lies below `prediction_time`, which marks them as no longer at risk: for an open ",
      "episode it should be NA (buildRecurrentEpisodes() leaves it so)."),
      length(no_draw), n_p, paste(first_n(no_draw, 3), collapse = ", "), survival_variable), call. = FALSE)
  }
  ev_time <- s1$event_time - prediction_time      # time from the prediction time
  ev_type <- s1$type
  active <- !is.na(ev_time)
  count <- matrix(0L, n_p, n_sim)
  died <- matrix(FALSE, n_p, n_sim)
  ### each patient's last row, in the first data frame that has them; with
  ### data frames that differ in their columns, only the shared ones are kept
  last_rows <- lapply(pids, function(p) {
    for (k in seq_along(data_list)) {
      rows <- which(id_chr_list[[k]] == p)
      if (length(rows) > 0) return(data_list[[k]][max(rows), , drop = FALSE])
    }
  })
  shared <- Reduce(intersect, lapply(last_rows, names))
  last_rows <- lapply(last_rows, function(r) r[, shared, drop = FALSE])

  ### with a gamma frailty, each path draws the patient's frailty given their
  ### history and the open episode's drawn length, and carries it on to the
  ### later episodes, which are then drawn from the conditional hazard
  frail <- survival_fit_all$frailty
  if (!is.null(frail)) {
    last_df <- do.call(rbind, last_rows)
    if (any(has_episode) && episode_variable %in% names(last_df) && is.numeric(last_df[[episode_variable]])) {
      known <- if (is.null(frail$posterior) || !frail$variable %in% names(last_df)) rep(FALSE, n_p) else
        id_label(last_df[[frail$variable]]) %in% frail$posterior$group
      later <- !known & last_df[[episode_variable]] > 1
      if (any(later)) {
        warning(sprintf(paste0(
          "%d of %d patient(s) are past their first episode (`%s` > 1) but have no earlier episodes ",
          "attached to the survival sub-model: their frailty is taken from the population, ignoring their ",
          "history. Pass `survival_fit_all` through updateFrailty() with their earlier episodes."),
          sum(later), n_p, episode_variable), call. = FALSE)
      }
    }
    if (linked) {
      ### drawn with the open episode, given its biomarkers too
      Z <- s1$Z
    } else {
      lp_open <- survival_lp(survival_fit_all, last_df)
      frail_open <- frailty_params(survival_fit_all, last_df)
      ### the frailty given the history and the open episode's drawn length
      ### (on the episode clock): one more event, and its cumulative hazard
      g1 <- s1$event_time
      g1[is.na(g1)] <- 0
      h1 <- cum_basehaz_by_strata(survival_fit_all, survival_patient_strata(survival_fit_all, last_df), g1)
      Z <- matrix(stats::rgamma(n_p * n_sim, shape = frail_open$shape + 1,
                                rate = frail_open$rate + exp(lp_open) * h1), n_p, n_sim)
    }
  }

  stage <- 1L
  capped <- FALSE
  repeat {
    in_win <- active & ev_time <= horizon
    died[in_win & ev_type == 1] <- TRUE
    recur <- in_win & ev_type == 0
    count[recur] <- count[recur] + 1L
    stay <- draw_stays(stay_lengths, recur, last_rows, next_covariates, stage)
    start_next <- ev_time + stay
    active <- recur & start_next <= horizon
    if (!any(active, na.rm = TRUE)) break
    if (stage >= max_stages) { capped <- TRUE; break }
    stage <- stage + 1L

    ## a later episode: no biomarker history, covariates advanced by one more episode
    who <- which(rowSums(active) > 0)
    new_rows <- do.call(rbind, lapply(who, function(i) {
      row <- next_covariates(last_rows[[i]], stage - 1L)
      for (v in c(response_names, survival_variable, type_variable)) row[[v]] <- NA_real_
      row[[time_variable]] <- 0
      row
    }))
    s2 <- if (is.null(frail)) draw_stage(new_rows, 0) else
      draw_stage_frailty(new_rows, who, Z, active)
    if (any(active & is.na(s2$event_time))) {
      stop("A later episode could not be simulated for some patient(s); check that `data_predict`'s covariates ",
           "(including the episode counter) are complete.", call. = FALSE)
    }
    ev_time <- ifelse(active, start_next + s2$event_time, Inf)
    ev_type <- s2$type
    active[is.na(ev_time)] <- FALSE
  }
  capped_fraction <- if (capped) mean(active, na.rm = TRUE) else 0
  if (capped) {
    warning(sprintf(paste0(
      "%d of %d simulated paths (%s%%) were still running after `max_stages` = %d episodes; their ",
      "remaining recurrences are not counted. Raise `max_stages` if that share matters."),
      sum(active, na.rm = TRUE), length(active), format(signif(100 * capped_fraction, 2)), max_stages),
      call. = FALSE)
  }

  summ <- data.frame(
    id = pids,
    mean_count = rowMeans(count),
    p_count_0 = rowMeans(count == 0L), p_count_1 = rowMeans(count == 1L),
    p_count_2 = rowMeans(count == 2L), p_count_3plus = rowMeans(count >= 3L),
    p_ge1 = rowMeans(count >= 1L), p_ge2 = rowMeans(count >= 2L),
    p_death = rowMeans(died), stringsAsFactors = FALSE)
  names(summ)[1] <- id
  rownames(count) <- rownames(died) <- pids
  out <- list(summary = summ, counts = count, died = died, horizon = horizon,
              prediction_time = prediction_time, n_sim = n_sim, stages = stage, capped = capped,
              capped_fraction = capped_fraction)
  class(out) <- "predictRecurrentCount.BJM"
  out
}

## probability of event type 1 (the glm's response) for each row of `d`, which
## holds the survival time: the event-type model of survivalSub() evaluated
## as conditionalDT() does
event_type_prob <- function(survival_fit_all, d) {
  glm_fit <- survival_fit_all$glm_fit
  rhs <- stats::delete.response(stats::terms(glm_fit))
  mf <- model.frame(rhs, d, na.action = stats::na.pass, xlev = glm_fit$xlevels)
  stats::plogis(c(model.matrix(rhs, mf) %*% glm_fit$coefficients))
}

## first n elements (base R only: utils is not imported)
first_n <- function(x, n) x[seq_len(min(n, length(x)))]

#' Stay lengths after the recurrences of one stage
#'
#' @description For \code{predictRecurrentCount()}: the stay that follows
#' each recurrence, from a vector of stay lengths (resampled with
#' replacement) or from \code{stay_lengths(row, k, n)}, called once per
#' patient with the covariates of the episode that just ended.
#' @param stay_lengths The vector or the function.
#' @param recur Patients x paths: which paths just had a recurrence.
#' @param last_rows Each patient's open-episode row.
#' @param next_covariates The function giving a later episode's covariates.
#' @param stage The stage that just ended (1 for the open episode).
#' @return A patients x paths matrix of stay lengths (0 where there was no
#'   recurrence, for a function).
#' @keywords internal
#' @noRd
draw_stays <- function(stay_lengths, recur, last_rows, next_covariates, stage) {
  n_p <- nrow(recur)
  n_sim <- ncol(recur)
  if (!is.function(stay_lengths)) {
    # index with sample.int (sample(x) on a length-1 x draws from 1:x)
    return(matrix(stay_lengths[sample.int(length(stay_lengths), n_p * n_sim, replace = TRUE)], n_p, n_sim))
  }
  stay <- matrix(0, n_p, n_sim)
  for (i in which(rowSums(recur, na.rm = TRUE) > 0)) {
    hit <- which(recur[i, ] %in% TRUE)
    k <- stage - 1L
    row <- if (k == 0L) last_rows[[i]] else next_covariates(last_rows[[i]], k)
    d <- stay_lengths(row, k, length(hit))
    if (!is.numeric(d) || length(d) != length(hit) || anyNA(d) || any(d < 0)) {
      stop(sprintf(paste0("`stay_lengths(row, k, n)` must return n = %d non-negative numbers ",
                          "(patient %d, k = %d)."), length(hit), i, k), call. = FALSE)
    }
    stay[i, hit] <- d
  }
  stay
}

#' Default covariate update for the episodes after the open one
#'
#' @description Adds \code{k} to the episode counter, but never past
#' \code{cap}: the largest episode number in the data the survival
#' sub-model was fit on. Beyond it the model's effect of the counter is an
#' extrapolation, and a hazard that rises with each earlier recurrence, run
#' out to episode 30, multiplies the hazard many hundredfold, so paths drag
#' on through ever shorter episodes and the counts are inflated.
#' @keywords internal
default_next_covariates <- function(episode_variable, cap = Inf) {
  function(row, k) {
    if (episode_variable %in% names(row)) row[[episode_variable]] <- min(row[[episode_variable]] + k, cap)
    row
  }
}

#' Largest value of the episode counter the survival sub-model was fit on
#' @keywords internal
training_episode_max <- function(survival_fit_all, episode_variable) {
  x <- survival_fit_all$coxph_fit$x
  if (!is.null(x) && episode_variable %in% colnames(x)) max(x[, episode_variable]) else Inf
}

#' @export
print.predictRecurrentCount.BJM <- function(x, ...) {
  cat(sprintf("Predicted recurrences in (%g, %g], %d patient(s), %d simulated paths each\n",
              x$prediction_time, x$prediction_time + x$horizon, nrow(x$summary), x$n_sim))
  cat(sprintf("mean expected count %.3f; P(>=1) %.3f; P(>=2) %.3f; P(death) %.3f\n\n",
              mean(x$summary$mean_count), mean(x$summary$p_ge1), mean(x$summary$p_ge2),
              mean(x$summary$p_death)))
  print(x$summary[seq_len(min(6, nrow(x$summary))), , drop = FALSE], row.names = FALSE, digits = 3)
  if (nrow(x$summary) > 6) cat(sprintf("... %d more patient(s)\n", nrow(x$summary) - 6))
  invisible(x)
}
