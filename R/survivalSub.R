#' Fit the survival sub-model
#'
#' @description
#' Fits the survival building block used by \code{\link{predictRisk}}
#' and \code{\link{dynamicPredictionBio}}: a marginal Cox proportional-hazards
#' model (via \code{\link[survival]{coxph}}, with \code{x = TRUE, y = TRUE} so
#' the fit is self-contained for later prediction) for the time-to-event
#' outcome given \code{form_marginal_surv}, plus, optionally, a logistic
#' event-type/competing-risks model (via \code{\link[stats]{glm}} with
#' \code{family = binomial}) given \code{form_conditional_cr}. The
#' competing-risks model is fit only among subjects who experienced an event
#' (i.e. whose censoring indicator is non-zero), predicting which type of
#' event occurred conditional on an event having occurred. Together with
#' \code{\link{longitudinalSub}}, the object returned here forms the pair of
#' sub-models that dynamic prediction is built on.
#'
#' @param data_survival_fitting One row per subject, containing the
#'   time-to-event outcome, censoring/event-type indicator, and any baseline
#'   covariates referenced in \code{form_marginal_surv} or
#'   \code{form_conditional_cr}.
#' @param form_marginal_surv A survival formula, e.g.
#'   \code{Surv(time, status) ~ covariates}, passed to
#'   \code{\link[survival]{coxph}} to fit the marginal event-time model.
#' @param form_conditional_cr An optional formula for the competing-risks
#'   (event-type) model, e.g. \code{event_type ~ covariates}, passed to
#'   \code{\link[stats]{glm}} with \code{family = binomial}. Set to
#'   \code{NULL} when there is only a single event type (no competing
#'   risks). The survival time may enter as a plain term, through a
#'   transformation (e.g. a spline) or in an interaction. Beyond
#'   \code{cr_time_cap} its effect is held constant (see there). The
#'   response is the name of the event-type column, coded 0 for the first
#'   event type and 1 for the second (as a number or \code{TRUE}/\code{FALSE});
#'   with right-censored event times it may also be a two-level factor,
#'   whose first level is the first type.
#' @param cr_time_cap The event time beyond which the event-type model holds
#'   the effect of the survival time constant: the event-type probabilities
#'   at any later time are those at \code{cr_time_cap}, as if the formula
#'   had \code{pmin(time, cr_time_cap)} in place of \code{time}. Prediction
#'   integrates over event times beyond the last follow-up, where the
#'   fitted time effect would otherwise be extrapolated on the logit scale.
#'   In a temporal hold-out on \code{pbc3} (follow-up cut at 3 years; death
#'   against transplantation; \code{status4 ~ years + age + sex}; risks from
#'   time 0 by the survival sub-model alone), the predicted 8-10-year
#'   cumulative incidence of transplantation was 1.9-2.4 times the observed
#'   with the linear effect extrapolated and 0.91-1.01 times with it held
#'   constant; that of death, 0.57-0.70 and 0.86-0.93 times (all-cause,
#'   which the event-type model does not affect: 0.88-0.93 times).
#'   \code{"auto"} (default) uses the largest event time the model is fit on
#'   (for an interval-censored outcome, the largest right end of an observed
#'   event's interval), so the fit itself is unchanged and only the
#'   extrapolation is. A number sets the time instead; the model is then fit
#'   with the survival time capped there. \code{Inf} extrapolates the fitted
#'   time effect, as earlier versions of BJM did.
#' @param event_time Only for an interval-censored outcome: the name of the
#'   event-time column that the longitudinal sub-model's formulas use (the
#'   exact time is unknown, so it is not part of \code{form_marginal_surv}).
#' @param baseline Only for an interval-censored outcome: the baseline
#'   hazard, \code{"spline"} (default; Royston--Parmar spline for the log
#'   cumulative hazard in log time) or \code{"piecewise"}
#'   (piecewise-constant hazard).
#' @param df Only for an interval-censored outcome: spline degrees of
#'   freedom (default 3) or number of pieces (default 6).
#'
#' @details \strong{Interval censoring (experimental).} When
#'   \code{form_marginal_surv} is \code{Surv(L, R, type = "interval2") ~
#'   covariates} -- the event is only known to lie in \code{(L, R]}, with
#'   \code{R = NA} or \code{Inf} for right-censored subjects -- the marginal
#'   model is a proportional hazards model with a smooth spline (or
#'   piecewise-constant) baseline hazard fit by maximum likelihood (see
#'   \code{icphFit()}), stored as \code{ic_fit} in place of
#'   \code{coxph_fit}. A \code{strata()} term gives each stratum its own
#'   baseline hazard. With competing risks, the event type (0/1) is taken as
#'   known once the event is detected, and \code{form_conditional_cr} is fit
#'   among subjects with an observed event (finite \code{R}); if it uses the
#'   event time, that column must be filled for them, as
#'   \code{\link{fitIntervalBJM}} does with imputed times. Ordinary right-censored \code{Surv(time,
#'   status)} outcomes are fit with \code{coxph} exactly as before.
#'
#'   \strong{Frailty (experimental).} For recurrent episodes from
#'   \code{\link{buildRecurrentEpisodes}}, a gamma frailty shared by a
#'   patient's episodes, \code{Surv(gap, event_any) ~ covariates +
#'   frailty(id)}, is fit by \code{coxph()}'s penalized likelihood. Its
#'   coefficients are conditional on the frailty, and the baseline hazard is
#'   the Breslow estimate with each patient's fitted frailty as an offset
#'   (\code{survival::basehaz()} leaves it out). Prediction then averages
#'   over the frailty: over its population distribution for a patient with
#'   no earlier episodes, and over its distribution given the earlier
#'   episodes that \code{\link{updateFrailty}} attaches otherwise. Only a
#'   gamma frailty is supported.
#'
#'   \strong{Robust standard errors.} Without a frailty, a patient's
#'   episodes are treated as independent given the covariates, and the
#'   model-based standard errors are too small. With \code{cluster(id)} in
#'   the formula, as in \code{Surv(gap, event_any) ~ covariates +
#'   cluster(id)}, they are robust to the correlation within a patient:
#'   \code{coxph()}'s for the survival model, and a sandwich estimator
#'   summing the scores by patient for the event-type model (kept as
#'   \code{glm_fit$cluster_vcov}), as \code{print()} shows them;
#'   \code{\link{fitBJM}} (exact EM) gives the longitudinal sub-model's the same way.
#'   The estimates and the predictions do not change.
#'
#'   Events that happened before a subject's first visit (\code{L = 0}) only
#'   say that the event fell between time 0 and that visit. Before the
#'   earliest visit in the data there are no interval endpoints, so the
#'   baseline hazard there is extrapolated, not estimated, and
#'   \code{\link{fitIntervalBJM}} places these subjects' event times
#'   according to that extrapolation. \code{print()} reports how many events
#'   are of this kind: when they are a large share of all events (in
#'   simulations, around a third or more), results can depend noticeably on
#'   the assumed shape of the early hazard.
#'
#'   \strong{Few events of one type.} The event-type model is a logistic
#'   regression among the subjects with an event, so its precision is set by
#'   the rarer event type. With fewer than 10 events of one type,
#'   \code{survivalSub()} warns: no form of the model can then say how the
#'   chance of that type changes over time, and the predicted risk of each
#'   type (not the all-cause risk) is unreliable, more so beyond the last
#'   follow-up. In the \code{pbc3} hold-out of \code{cr_time_cap} (8
#'   transplants), bootstrap refits with the time effect held constant
#'   predicted a 10-year cumulative incidence of transplantation of 1.01
#'   times the observed in the median, but 95% of them lay between 0.41
#'   and 1.66 times, against 0.62-1.30 with the 29 transplants of the full
#'   follow-up. Leaving the time effect out (\code{status4 ~ age + sex})
#'   narrowed the range at the cost of bias (median 0.69). The information
#'   has to come from elsewhere: an external cohort with longer follow-up
#'   (\code{\link{survivalSubExternal}} fits the event-type model to both
#'   cohorts). With half of \code{pbc3} as the study (cut at 3 years, about
#'   4 transplants) and the other half as the external cohort, the range
#'   narrowed from 0.36-2.06 to 0.56-1.22 times the observed.
#' @return An object of class \code{"survivalSub.BJM"}, a named list with elements:
#' \describe{
#'   \item{coxph_fit}{The fitted \code{\link[survival]{coxph}} marginal survival model
#'   (\code{ic_fit}, an interval-censored PH fit, in its place for an
#'   interval-censored outcome).}
#'   \item{form_marginal_surv}{The \code{form_marginal_surv} formula, as supplied.}
#'   \item{glm_fit}{The fitted \code{\link[stats]{glm}} competing-risks (event type) model,
#'   or \code{NULL} if \code{form_conditional_cr} was not supplied.}
#'   \item{form_conditional_cr}{The \code{form_conditional_cr} formula, as supplied (or \code{NULL}).}
#'   \item{cr_time_cap}{The time beyond which the event-type model's time
#'   effect is held constant (\code{Inf} when it is not, or when the model
#'   does not use the survival time; \code{NULL} without competing risks).}
#'   \item{cr_time_cap_auto}{Whether \code{cr_time_cap} was \code{"auto"}, so
#'   that a refit of the event-type model on other data (e.g. by
#'   \code{\link{transportBJM}}) recomputes it there.}
#'   \item{frailty}{Only with a frailty term: its grouping \code{variable},
#'   \code{distribution} (\code{"gamma"}), variance \code{theta},
#'   \code{n_groups}, the baseline cumulative hazard \code{cum_basehaz} with
#'   the fitted frailties as offsets, the \code{posterior} that
#'   \code{\link{updateFrailty}} attaches (\code{NULL} until then), and
#'   \code{training}, each training patient's frailty distribution given all
#'   of their episodes (as in \code{posterior}), which
#'   \code{longitudinalSub(frailty = )} uses.}
#' }
#'
#' @examples 
#' 
#' data(pbc3)
#' 
#' data_survival_fitting =  pbc3[!duplicated(pbc3$id), ]
#' 
#' form_marginal_surv = Surv(years, status3) ~ age + sex
#' form_conditional_cr = NULL
#' 
#' survival_fit_all = survivalSub(data_survival_fitting, form_marginal_surv, 
#'                                form_conditional_cr)
#' 
#' @seealso \code{\link{plot.survivalSub.BJM}}: \code{plot()} of the fit draws a
#'   forest plot or the baseline cumulative hazard.
#' @export
survivalSub = function(data_survival_fitting, form_marginal_surv, form_conditional_cr,
                       event_time = NULL, baseline = c("spline", "piecewise"), df = NULL,
                       cr_time_cap = "auto"){

  assert_data_frame(data_survival_fitting, "data_survival_fitting")
  if (!inherits(form_marginal_surv, "formula")) {
    stop("`form_marginal_surv` must be a formula, e.g. Surv(time, status) ~ covariates.", call. = FALSE)
  }
  assert_vars_in_data(all.vars(form_marginal_surv), data_survival_fitting,
                       "form_marginal_surv", "data_survival_fitting")
  assert_cr_time_cap(cr_time_cap)
  if (is_interval_surv(form_marginal_surv, data_survival_fitting)) {
    if (!is.null(frailty_term_label(form_marginal_surv))) {
      stop("A frailty term is not supported with an interval-censored outcome.", call. = FALSE)
    }
    return(survivalSubInterval(data_survival_fitting, form_marginal_surv, form_conditional_cr,
                               event_time, baseline, df, cr_time_cap))
  }
  if (length(form_conditional_cr) != 0) {
    if (!inherits(form_conditional_cr, "formula")) {
      stop("`form_conditional_cr` must be a formula or NULL.", call. = FALSE)
    }
    assert_vars_in_data(all.vars(form_conditional_cr), data_survival_fitting,
                         "form_conditional_cr", "data_survival_fitting")
  }

  ### fit cox weibull model
  ### x = TRUE, y = TRUE make the fit self-contained: survfit.coxph()/basehaz()
  ### (called later, at prediction time, possibly in a different environment)
  ### skip re-deriving the model frame from the captured call + its formula's
  ### environment, which would otherwise fail whenever the caller's data
  ### object is not literally named `data_survival_fitting`.
  ### a frailty term is checked before the (slower) fit
  frailty_check_term(form_marginal_surv)
  if (!is.null(frailty_term_label(form_marginal_surv)) && !is.null(survival_cluster_expr(form_marginal_surv))) {
    stop(paste0("Use either a frailty term or cluster() in the survival formula, not both: the frailty ",
                "already models the correlation of a patient's episodes."), call. = FALSE)
  }
  coxph_fit = coxph(form_marginal_surv, data = data_survival_fitting, ties = "breslow",
                     x = TRUE, y = TRUE)
  ### subjects with an observed event, read off the evaluated Surv() object
  ### rather than a column named after its second argument: that name was
  ### not a column for e.g. Surv(time, status == 1), and Surv()'s own 0/1
  ### status also covers 1/2 (censored/event) and logical codings
  surv_y = eval(form_marginal_surv[[2]], data_survival_fitting, environment(form_marginal_surv))
  event_status = surv_y[, "status"]
  data.glm = data_survival_fitting[!is.na(event_status) & event_status != 0, , drop = FALSE]
  ##with or without competing risk
  if(length(form_conditional_cr) != 0){
    ## competing risks outcomes
    ## Vertical model, with the survival time held constant beyond the cap
    assert_event_type_coding(form_conditional_cr, eval(form_conditional_cr[[2]], data.glm))
    time_var = as.character(form_marginal_surv[[2]])[2]
    cap = resolve_cr_time_cap(cr_time_cap, form_conditional_cr, time_var, data.glm[[time_var]])
    glm_fit = fit_event_type_glm(form_conditional_cr, data.glm, time_var, cap)
    warn_few_event_type(glm_fit)
    ### with cluster(id) in the survival formula, standard errors robust to
    ### the correlation of a patient's episodes, as coxph() gives them
    cl = cluster_values(form_marginal_surv, data.glm)
    if (!is.null(cl)) glm_fit$cluster_vcov = glm_cluster_vcov(glm_fit, cl)
  }else{
    glm_fit = NULL
    cap = NULL
  }

  out <- list(coxph_fit = coxph_fit, form_marginal_surv = form_marginal_surv,
              glm_fit = glm_fit, form_conditional_cr = form_conditional_cr,
              cr_time_cap = cap, cr_time_cap_auto = identical(cr_time_cap, "auto"))
  cluster_expr <- survival_cluster_expr(form_marginal_surv)
  if (!is.null(cluster_expr)) out$cluster <- paste(deparse(cluster_expr), collapse = "")
  ### a gamma frailty (recurrent episodes): its variance and the baseline
  ### hazard with the fitted frailties as offsets (see updateFrailty())
  frailty <- frailty_setup(coxph_fit, form_marginal_surv)
  if (!is.null(frailty)) out$frailty <- frailty
  class(out) <- "survivalSub.BJM"
  ### each training patient's frailty given all of their episodes, for a
  ### longitudinal sub-model that shares the frailty (longitudinalSub(frailty = ))
  if (!is.null(frailty)) out$frailty$training <- frailty_training_posterior(out, data_survival_fitting)
  return(out)
}

#' Time cap of the event-type model
#'
#' @description Helpers for \code{survivalSub()}'s \code{cr_time_cap}: the
#' event-type model \eqn{P(D \mid T)} uses \eqn{\min(T, \tau)} in place of
#' the survival time \eqn{T}, so that beyond \eqn{\tau} -- by default the
#' largest event time it was fit on -- its time effect is held constant
#' instead of extrapolated. \code{resolve_cr_time_cap()} turns the argument
#' into \eqn{\tau} (\code{Inf} when the model does not use the survival
#' time); \code{fit_event_type_glm()} fits the model with the survival time
#' capped at \eqn{\tau} (no change to the data when \eqn{\tau} is the largest
#' event time), and every refit of the event-type model goes through it;
#' \code{cap_event_type_time()} caps the times at which
#' \code{conditionalDT()} evaluates the model.
#'
#' @param cr_time_cap \code{"auto"}, a positive number or \code{Inf}.
#' @param form_conditional_cr The event-type formula.
#' @param time_var Name of the survival-time variable.
#' @param event_times The survival times of the subjects the model is fit
#'   on (for an interval-censored outcome, the right ends of their intervals).
#' @param data Data of the subjects with an event.
#' @param cap A resolved cap, \code{Inf} or \code{NULL} for none.
#' @param l_i Times at which the model is evaluated.
#' @param survival_fit_all Output of \code{survivalSub()}; a fit from an
#'   earlier BJM version has no \code{cr_time_cap} and is not capped.
#' @name cr_time_cap_helpers
#' @keywords internal
NULL

#' @rdname cr_time_cap_helpers
assert_cr_time_cap <- function(cr_time_cap) {
  if (identical(cr_time_cap, "auto")) return(invisible(TRUE))
  if (!is.numeric(cr_time_cap) || length(cr_time_cap) != 1 || is.na(cr_time_cap) || cr_time_cap <= 0) {
    stop("`cr_time_cap` must be \"auto\", a positive number, or Inf.", call. = FALSE)
  }
  invisible(TRUE)
}

#' @rdname cr_time_cap_helpers
resolve_cr_time_cap <- function(cr_time_cap, form_conditional_cr, time_var, event_times) {
  if (!time_var %in% all.vars(form_conditional_cr[[3]])) return(Inf)
  if (!identical(cr_time_cap, "auto")) return(as.numeric(cr_time_cap))
  event_times <- event_times[is.finite(event_times)]
  if (length(event_times) == 0) Inf else max(event_times)
}

#' @rdname cr_time_cap_helpers
fit_event_type_glm <- function(form_conditional_cr, data, time_var, cap) {
  if (!is.null(cap) && is.finite(cap) && time_var %in% names(data)) {
    data[[time_var]] <- pmin(data[[time_var]], cap)
  }
  glm(form_conditional_cr, data, family = binomial)
}

#' @rdname cr_time_cap_helpers
cap_event_type_time <- function(l_i, survival_fit_all) {
  cap <- survival_fit_all$cr_time_cap
  if (is.null(cap) || !is.finite(cap)) return(l_i)
  pmin(l_i, cap)
}

#' Warn when the event-type model has few events of one type
#'
#' @description With fewer than \code{min_events} events of one type the
#' event-type model cannot estimate how the chance of that type changes
#' (with time or covariates), whatever its form; see \code{survivalSub()}.
#' @param glm_fit The fitted event-type model.
#' @param min_events Threshold.
#' @keywords internal
warn_few_event_type <- function(glm_fit, min_events = 10) {
  y <- glm_fit$y
  counts <- c(sum(y == 0), sum(y == 1))
  if (min(counts) >= min_events) return(invisible(FALSE))
  resp <- glm_fit$model[[1]]
  labels <- if (is.factor(resp)) levels(resp)[1:2] else c("0", "1")
  rare <- which.min(counts)
  warning(sprintf(paste0(
    "The event-type model has only %d events of type %s = %s (and %d of the other type): ",
    "its estimates, and the predicted risk of each event type, are unreliable whatever the form of the ",
    "model, more so beyond the last follow-up; the all-cause risk is not affected. ",
    "Consider an external cohort with longer follow-up (survivalSubExternal()) or a simpler event-type model."),
    counts[rare], deparse(glm_fit$formula[[2]]), labels[rare], counts[-rare]), call. = FALSE)
  invisible(TRUE)
}

#' Is the outcome of a survival formula interval-censored?
#' @keywords internal
is_interval_surv <- function(form_marginal_surv, data) {
  y <- eval(form_marginal_surv[[2]], data, environment(form_marginal_surv))
  inherits(y, "Surv") && attr(y, "type") %in% c("interval", "interval2")
}

#' Interval-censored branch of \code{survivalSub()}
#' @keywords internal
survivalSubInterval <- function(data_survival_fitting, form_marginal_surv, form_conditional_cr,
                                event_time, baseline, df, cr_time_cap = "auto") {
  baseline <- match.arg(baseline, c("spline", "piecewise"))
  if (is.null(df)) df <- if (baseline == "spline") 3 else 6
  assert_string(event_time, "event_time")
  if (!is.numeric(df) || length(df) != 1 || df < 1 || df != round(df)) {
    stop("`df` must be a single positive whole number.", call. = FALSE)
  }
  ic_fit <- icphFit(form_marginal_surv, data_survival_fitting, event_time, baseline, df)
  glm_fit <- NULL
  cap <- NULL
  if (length(form_conditional_cr) != 0) {
    ### the event time is only known to lie in (L, R]: cap at the largest R
    ### of an observed event, which every imputed event time stays below
    y <- eval(form_marginal_surv[[2]], data_survival_fitting, environment(form_marginal_surv))
    b <- interval_bounds(y)
    observed <- !is.na(b$L) & is.finite(b$R)
    if (inherits(form_conditional_cr, "formula")) {
      cap <- resolve_cr_time_cap(cr_time_cap, form_conditional_cr, event_time, b$R[observed])
    }
    glm_fit <- fit_event_type_interval(data_survival_fitting, form_marginal_surv, form_conditional_cr,
                                       event_time, cap)
    warn_few_event_type(glm_fit)
  } else {
    form_conditional_cr <- NULL
  }
  out <- list(ic_fit = ic_fit, form_marginal_surv = form_marginal_surv,
              glm_fit = glm_fit, form_conditional_cr = form_conditional_cr,
              cr_time_cap = cap, cr_time_cap_auto = identical(cr_time_cap, "auto"))
  class(out) <- "survivalSub.BJM"
  out
}

#' Event-type model for an interval-censored outcome
#'
#' @description The competing-risks part of \code{survivalSub()}: a logistic
#' model for the event type among subjects whose event was observed (finite
#' \code{R}). The event type is taken as known once the event is detected,
#' but the event time is not, so a model that uses it needs the
#' \code{event_time} column filled for those subjects (\code{fitIntervalBJM()}
#' fills it with imputed times and refits this model every iteration).
#' @param cap The fit's \code{cr_time_cap} (see \code{fit_event_type_glm()}).
#' @keywords internal
fit_event_type_interval <- function(data, form_marginal_surv, form_conditional_cr, event_time, cap = NULL) {
  if (!inherits(form_conditional_cr, "formula")) {
    stop("`form_conditional_cr` must be a formula or NULL.", call. = FALSE)
  }
  assert_vars_in_data(setdiff(all.vars(form_conditional_cr), event_time), data,
                      "form_conditional_cr", "data_survival_fitting")
  y <- eval(form_marginal_surv[[2]], data, environment(form_marginal_surv))
  b <- interval_bounds(y)
  event_rows <- !is.na(b$L) & is.finite(b$R)
  data_glm <- data[event_rows, , drop = FALSE]
  if (event_time %in% all.vars(form_conditional_cr) &&
      (!event_time %in% names(data_glm) || anyNA(data_glm[[event_time]]))) {
    stop(sprintf(paste0(
      "`form_conditional_cr` uses the event time `%s`, which interval censoring leaves unknown. ",
      "Fill it for every subject with an observed event, or let fitBJM() impute it."),
      event_time), call. = FALSE)
  }
  ### the column is read only once its name has been checked (lazy argument)
  assert_event_type_coding(form_conditional_cr, data_glm[[as.character(form_conditional_cr[[2]])]],
                           allow_factor = FALSE, allow_na = FALSE)
  fit_event_type_glm(form_conditional_cr, data_glm, event_time, cap)
}
