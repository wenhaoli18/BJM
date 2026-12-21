#' Fit the backward joint model to interval-censored event times
#'
#' @description \strong{Deprecated:} call \code{\link{fitBJM}} with
#' \code{method = "sem"} and the event-time column in \code{event_time};
#' \code{fitIntervalBJM()} still works, with a deprecation warning, and
#' gives the same fit. \code{fitBJM()} uses this stochastic EM when
#' \code{form_marginal_surv} is interval-censored and \code{method = "sem"}
#' (or one of \code{n_burnin}, \code{n_imputations}, \code{n_thin} is
#' given without \code{method}), and for ordinal biomarkers. By default (\code{method = "em"})
#' \code{fitBJM()} fits interval-censored data by an exact EM instead,
#' which in simulations gave the same estimates and standard errors about
#' 20 times faster, with no Monte Carlo error. This page describes the
#' stochastic EM and its fit.
#'
#' With interval censoring nobody's
#' event time \eqn{T} is known exactly -- only \eqn{L < T \le R} -- so the
#' longitudinal sub-model \eqn{f(Y \mid T)}, which has \eqn{T} as a
#' covariate, cannot be fit on the subjects with an observed event the way
#' it is for right-censored data. \code{fitIntervalBJM()} fills in \eqn{T}
#' by stochastic EM, then by multiple imputation:
#' \enumerate{
#'   \item fit the marginal survival model to the intervals
#'   (\code{survivalSub()} with \code{Surv(L, R, type = "interval2")}); it
#'   does not depend on \eqn{T}, so it is fit once;
#'   \item start every interval-censored \eqn{T} at its interval midpoint
#'   and fit \code{longitudinalSub()};
#'   \item draw each subject's \eqn{T} from
#'   \eqn{f(T \mid L < T \le R, Y, X) \propto f(Y \mid T, X) f(T \mid X)}
#'   on \eqn{(L, R]} (\code{imputeEventTime()}), refit
#'   \code{longitudinalSub()}, and repeat for \code{n_burnin} iterations;
#'   \item keep iterating, saving every \code{n_thin}-th draw and its
#'   \code{longitudinalSub()} fit until \code{n_imputations} are saved.
#' }
#' Step 3 uses the backward model's own factorization: \eqn{f(Y \mid T)}
#' on a grid of \eqn{T} is exactly what dynamic prediction already
#' computes (\code{conditionalYT()}), so each draw costs about one
#' \code{predictRisk()} call per subject.
#'
#' For a subject whose event was detected, only the longitudinal
#' measurements up to the last visit without the event (\eqn{L}) are used:
#' the one at the detecting visit \eqn{R} (and any later one) is taken after
#' the event, which \eqn{f(Y \mid T)} does not describe, and they are left out
#' with a message. As in the rest of the interval-censoring support, the
#' biomarker visits are taken to be the inspection visits, so no measurement
#' lies between \eqn{L} and \eqn{R}.
#'
#' By default only subjects whose event was observed (finite \eqn{R}) enter
#' the longitudinal fit: a complete-case fit, valid when censoring is
#' independent of \eqn{(T, Y)} given the covariates.
#' \code{include_right_censored = TRUE} also imputes \eqn{T \in (L,
#' \infty)} for right-censored subjects and uses them; their draws then rely
#' on the survival model's extrapolated tail, which is treated as known.
#' When the biomarker depends on \eqn{T} far beyond follow-up its standard
#' errors are not reliable: in simulations (300 subjects, 38\% right-censored,
#' biomarker linear in \eqn{T}) the pooled standard error of the event-time
#' coefficient was about half its empirical standard deviation (95\%
#' intervals covered 62\% of the time), and its estimates were not more
#' precise than the default's. With the exact EM of \code{fitBJM()} and a
#' backward-time term that fades away from the event, such as
#' \code{exp(-(Tev - year) / 3)}, the standard errors were accurate and the
#' estimates more precise.
#'
#' The saved draws come from one chain, so successive draws are correlated;
#' saving only every \code{n_thin}-th iteration makes them closer to
#' independent. They are drawn with the model parameters at their point
#' estimates, not from their posterior, so the between-imputation variance
#' in \code{pooled} can still be somewhat understated.
#'
#' For prediction, \code{long_fit_all} combines the imputations: its fixed
#' effects are the Rubin's-rules pooled estimates and its residual and
#' random-effects variances the averages over the imputations (see
#' \code{\link{poolLongitudinalSub}}), so a prediction does not depend on
#' which single imputation happened to come first. With competing risks the
#' event-type model of \code{survival_fit_all} likewise has its
#' coefficients averaged over the imputations.
#'
#' @param data_survival One row per subject: the interval endpoints, the
#'   survival covariates and the subject id.
#' @param data_fit_all As in \code{\link{longitudinalSub}}: one data frame
#'   per biomarker (or one shared data frame), long format, for every
#'   subject. The \code{event_time} column and the columns named in
#'   \code{survival_variable_all} are (re)filled from the imputed \eqn{T}.
#' @param form_marginal_surv \code{Surv(L, R, type = "interval2") ~
#'   covariates}.
#' @param event_time Name of the event-time column used in
#'   \code{long_sub_fixed}.
#' @param long_sub_fixed,long_sub_random As in \code{\link{longitudinalSub}}.
#' @param time_variable Name of the visit-time column.
#' @param survival_variable_all,survival_trans_function Transformed event-time
#'   columns, as in \code{\link{predictRisk}} (\code{NULL} if none).
#' @param form_conditional_cr Optional competing-risks (event-type) model, as
#'   in \code{\link{survivalSub}}, e.g. \code{type ~ Tev + x}. The event type
#'   (0/1, in \code{data_survival} and in every \code{data_fit_all} data
#'   frame, alongside the covariates of this formula) is taken as known once
#'   the event is detected; each subject's \eqn{T} is then drawn from
#'   \eqn{f(Y \mid T, D) P(D \mid T) f(T)}, and this model, which uses
#'   \eqn{T}, is refit on every draw.
#' @param n_burnin Stochastic-EM iterations before draws are saved.
#' @param n_imputations Number of saved draws (and longitudinal fits).
#' @param n_thin Iterations between saved draws (1 saves every iteration
#'   after the burn-in). Larger values make the saved draws less correlated
#'   at the cost of \code{n_burnin + n_imputations * n_thin} iterations in
#'   all.
#' @param n_grid Grid points per subject interval.
#' @param baseline,df Baseline hazard of the survival model (see
#'   \code{\link{survivalSub}}).
#' @param include_right_censored See Description.
#' @param seed Optional integer seed (the global RNG state is restored).
#'
#' @return An object of class \code{c("fitIntervalBJM", "fitBJM")}, so that
#'   \code{\link[=predict.fitBJM]{predict()}} makes dynamic predictions with
#'   it: a list with
#'   \code{survival_fit_all} (with competing risks, its event-type model has
#'   the coefficients averaged over the imputations, while the rest of that
#'   \code{glm} object, e.g. its standard errors, is the first imputation's
#'   fit; \code{survival_fit_all_list} has one fit per imputation);
#'   \code{long_fit_all_list} (one \code{longitudinalSub()} fit per
#'   imputation); \code{long_fit_all} (the imputations combined, see
#'   Description, for use with \code{predictRisk()} and friends);
#'   \code{pooled} (\code{\link{poolLongitudinalSub}} of the fits, when
#'   \code{n_imputations > 1}); \code{imputed_T} (a subjects x imputations
#'   matrix); \code{trace} (each iteration's fixed effects, to check
#'   the chain has settled); \code{settings} (the iteration settings); and
#'   \code{time_variable}, \code{survival_variable_all} and
#'   \code{survival_trans_function}, for \code{predict()}.
#'   \code{print()} shows a short summary. \code{\link{fitBJM}} calls
#'   \code{fitIntervalBJM()} for an interval-censored \code{form_marginal_surv}.
#' @examples
#' \donttest{
#' # simulated study: visits every 1-3 years, an event known only to lie
#' # between the last visit without it (L) and the first visit with it (R)
#' set.seed(1)
#' n <- 60
#' x <- rnorm(n)
#' event_time <- (-log(runif(n)) / (0.05 * exp(0.5 * x)))^(1 / 1.5)
#' surv <- data.frame(id = seq_len(n), x = x, L = NA_real_, R = NA_real_)
#' long <- list()
#' for (i in seq_len(n)) {
#'   visits <- c(0, cumsum(runif(30, 1, 3)))
#'   visits <- visits[visits < 12]
#'   if (event_time[i] > max(visits)) {
#'     surv$L[i] <- max(visits)
#'     seen <- visits
#'   } else {
#'     k <- findInterval(event_time[i], visits)
#'     surv$L[i] <- visits[k]
#'     surv$R[i] <- visits[k + 1]
#'     seen <- visits[visits <= event_time[i]]
#'   }
#'   long[[i]] <- data.frame(id = i, year = seen, x = x[i],
#'                           y = 1 + 0.3 * seen - 0.2 * event_time[i] + 0.4 * x[i] +
#'                             rnorm(1, 0, 0.5) + rnorm(length(seen), 0, 0.3))
#' }
#' long <- do.call(rbind, long)
#'
#' # the stochastic EM: fitBJM(method = "sem")
#' fit <- fitBJM(surv, long, Surv(L, R, type = "interval2") ~ x,
#'               long_sub_fixed = y ~ year + Tev + x, long_sub_random = ~ year | id,
#'               time_variable = "year", event_time = "Tev", method = "sem",
#'               n_burnin = 2, n_imputations = 2, n_thin = 1, n_grid = 15, seed = 1)
#' class(fit)
#' fit$pooled
#'
#' # dynamic prediction from patient 1's visits up to year 2
#' history <- long[long$id == 1 & long$year <= 2, ]
#' predict(fit, newdata = history, prediction_time = 2, horizon = 2,
#'         bandcount1 = 10, bandcount2 = 20)
#'
#' # fitBJM()'s default, the exact EM
#' fit3 <- fitBJM(surv, long, Surv(L, R, type = "interval2") ~ x,
#'                long_sub_fixed = y ~ year + Tev + x, long_sub_random = ~ year | id,
#'                time_variable = "year", event_time = "Tev")
#' nlme::fixef(fit3$long_fit_all$lfit[[1]])
#' }
#' @keywords internal
#' @export
fitIntervalBJM <- function(data_survival, data_fit_all, form_marginal_surv, event_time,
                           long_sub_fixed, long_sub_random, time_variable,
                           survival_variable_all = NULL, survival_trans_function = NULL,
                           form_conditional_cr = NULL,
                           n_burnin = 10, n_imputations = 5, n_thin = 5, n_grid = 40,
                           baseline = c("spline", "piecewise"), df = NULL,
                           include_right_censored = FALSE, seed = NULL) {
  .Deprecated(msg = paste0("fitIntervalBJM() is deprecated; use fitBJM(..., event_time = , ",
                           "method = \"sem\"), which gives the same fit."),
              package = "BJM")
  fit_interval_sem(data_survival, data_fit_all, form_marginal_surv, event_time,
                   long_sub_fixed, long_sub_random, time_variable,
                   survival_variable_all = survival_variable_all,
                   survival_trans_function = survival_trans_function,
                   form_conditional_cr = form_conditional_cr, n_burnin = n_burnin,
                   n_imputations = n_imputations, n_thin = n_thin, n_grid = n_grid,
                   baseline = baseline, df = df, include_right_censored = include_right_censored,
                   seed = seed)
}

#' The stochastic EM of interval-censored fitBJM(method = "sem")
#'
#' @description The fit described in \code{\link{fitIntervalBJM}}, which
#' \code{\link{fitBJM}} calls; takes the same arguments.
#' @inheritParams fitIntervalBJM
#' @return As \code{\link{fitIntervalBJM}}.
#' @keywords internal
fit_interval_sem <- function(data_survival, data_fit_all, form_marginal_surv, event_time,
                             long_sub_fixed, long_sub_random, time_variable,
                             survival_variable_all = NULL, survival_trans_function = NULL,
                             form_conditional_cr = NULL,
                             n_burnin = 10, n_imputations = 5, n_thin = 5, n_grid = 40,
                             baseline = c("spline", "piecewise"), df = NULL,
                             include_right_censored = FALSE, seed = NULL) {
  assert_positive_integer(n_thin, "n_thin")
  if (!is.null(seed)) local_r_seed(seed)
  if (inherits(long_sub_fixed, "formula")) long_sub_fixed <- list(long_sub_fixed)
  if (inherits(long_sub_random, "formula")) long_sub_random <- list(long_sub_random)
  M <- length(long_sub_fixed)
  if (is.data.frame(data_fit_all)) data_fit_all <- rep(list(data_fit_all), M)
  id <- as.character(nlme::splitFormula(long_sub_random[[1]], "|")[[2]])[2]

  has_cr <- length(form_conditional_cr) != 0
  if (has_cr && include_right_censored) {
    stop("include_right_censored = TRUE is not supported with competing risks (the event type of a right-censored subject is unknown).",
         call. = FALSE)
  }
  event_type <- if (has_cr) all.vars(form_conditional_cr[[2]])[1] else NULL
  bounds <- subject_intervals(data_survival, form_marginal_surv, id, event_type)
  # the event-type model needs an event time: start from interval midpoints
  with_event_time <- function(T_values) {
    ds <- data_survival
    ds[[event_time]] <- unname(T_values[as.character(ds[[id]])])
    ds
  }
  mid <- stats::setNames(ifelse(is.finite(bounds$R), (bounds$L + bounds$R) / 2, NA_real_), bounds$id)
  survival_fit_all <- survivalSub(with_event_time(mid), form_marginal_surv, form_conditional_cr,
                                  event_time = event_time, baseline = baseline, df = df)
  if (!is_interval_censored(survival_fit_all)) {
    stop("`form_marginal_surv` must have an interval-censored outcome, Surv(L, R, type = \"interval2\").",
         call. = FALSE)
  }
  refit_event_type <- function(T_values) {
    if (!has_cr) return(survival_fit_all)
    out <- survival_fit_all
    out$glm_fit <- fit_event_type_interval(with_event_time(T_values), form_marginal_surv,
                                           form_conditional_cr, event_time, survival_fit_all$cr_time_cap)
    out
  }
  use <- is.finite(bounds$R) | include_right_censored
  bounds <- bounds[use, , drop = FALSE]
  data_fit_all <- lapply(data_fit_all, function(d) d[as.character(d[[id]]) %in% bounds$id, , drop = FALSE])
  data_fit_all <- drop_after_detection(data_fit_all, bounds, id, time_variable)

  T_cur <- stats::setNames(ifelse(is.finite(bounds$R), (bounds$L + bounds$R) / 2, NA_real_), bounds$id)
  if (anyNA(T_cur)) {
    # right-censored subjects start one median residual life past L
    T_cur[is.na(T_cur)] <- bounds$L[is.na(T_cur)] +
      stats::median(bounds$R[is.finite(bounds$R)] - bounds$L[is.finite(bounds$R)])
  }

  # burn-in fits are thrown away, so their Sigma_fit EM convergence
  # warnings are muffled; the saved fits keep theirs
  fit_long <- function(T_values, quiet) {
    filled <- fill_event_time(data_fit_all, id, T_values, event_time,
                              survival_variable_all, survival_trans_function)
    withCallingHandlers(longitudinalSub(filled, long_sub_fixed, long_sub_random),
                        warning = function(w) {
                          if (quiet && grepl("Sigma_fit", conditionMessage(w))) invokeRestart("muffleWarning")
                        })
  }
  # each iteration's ordinal fits start from the previous iteration's
  local_clmm_warm_starts()
  # the starting fit can fail like any later one (nlme::lme() trouble with
  # a random-effect variance near zero): retry from event times drawn
  # uniformly within each interval
  long_fit_all <- tryCatch(fit_long(T_cur, quiet = TRUE), error = function(e) e)
  for (attempt in seq_len(5)) {
    if (!inherits(long_fit_all, "error")) break
    T_try <- T_cur
    finite <- is.finite(bounds$R) & bounds$R > bounds$L
    T_try[finite] <- stats::runif(sum(finite), bounds$L[finite], bounds$R[finite])
    long_fit_all <- tryCatch(fit_long(T_try, quiet = TRUE), error = function(e) e)
    if (!inherits(long_fit_all, "error")) T_cur <- T_try
  }
  if (inherits(long_fit_all, "error")) {
    stop(sprintf(paste0(
      "longitudinalSub() failed on the starting event times and on 5 random restarts: %s ",
      "This usually means a random-effect variance is close to zero; a simpler long_sub_random ",
      "(e.g. ~ 1 | id) may help."), conditionMessage(long_fit_all)), call. = FALSE)
  }

  # after the burn-in, every n_thin-th iteration is saved
  n_iter <- n_burnin + n_imputations * n_thin
  saved_index <- function(it) {
    k <- (it - n_burnin) / n_thin
    if (it > n_burnin && k == round(k)) k else NA_integer_
  }
  trace <- vector("list", n_iter)
  imputed_T <- matrix(NA_real_, nrow(bounds), n_imputations, dimnames = list(bounds$id, NULL))
  long_fit_all_list <- vector("list", n_imputations)
  survival_fit_all_list <- vector("list", n_imputations)
  for (it in seq_len(n_iter)) {
    # an unlucky draw occasionally makes nlme::lme() fail (e.g. "Singularity
    # in backsolve"); draw again from the same fit rather than abort the chain
    for (attempt in seq_len(5)) {
      T_new <- imputeEventTime(data_fit_all, long_fit_all, survival_fit_all, bounds, time_variable,
                               survival_variable_all, survival_trans_function, n_grid = n_grid)
      new_fit <- tryCatch(fit_long(T_new, quiet = is.na(saved_index(it))), error = function(e) e)
      if (!inherits(new_fit, "error")) break
    }
    if (inherits(new_fit, "error")) {
      stop(sprintf("longitudinalSub() failed on 5 successive imputations at iteration %d: %s",
                   it, conditionMessage(new_fit)), call. = FALSE)
    }
    T_cur <- T_new
    long_fit_all <- new_fit
    # the event-type model uses T too: refit it on the same draw
    survival_fit_all <- refit_event_type(T_cur)
    trace[[it]] <- c(unlist(lapply(long_fit_all$lfit, function(f) marker_estimates(f)$estimate)),
                     if (has_cr) stats::setNames(stats::coef(survival_fit_all$glm_fit),
                                                 paste0("cr.", names(stats::coef(survival_fit_all$glm_fit)))))
    k <- saved_index(it)
    if (!is.na(k)) {
      imputed_T[, k] <- T_cur[bounds$id]
      long_fit_all_list[[k]] <- long_fit_all
      survival_fit_all_list[[k]] <- survival_fit_all
    }
  }

  # predictions use the imputations combined, not whichever came first
  pooled <- if (n_imputations > 1) poolLongitudinalSub(long_fit_all_list)
  out <- list(survival_fit_all = pool_event_type_fit(survival_fit_all_list),
              long_fit_all_list = long_fit_all_list,
              survival_fit_all_list = survival_fit_all_list,
              long_fit_all = if (n_imputations > 1) pooled$long_fit_all else long_fit_all_list[[1]],
              pooled = pooled,
              imputed_T = imputed_T, trace = do.call(rbind, trace),
              settings = list(n_burnin = n_burnin, n_imputations = n_imputations, n_thin = n_thin,
                              include_right_censored = include_right_censored),
              # what predict() needs besides the two sub-models
              time_variable = time_variable, survival_variable_all = survival_variable_all,
              survival_trans_function = survival_trans_function)
  class(out) <- c("fitIntervalBJM", "fitBJM")
  out
}

#' Average the event-type model over the imputations
#'
#' @description With competing risks \code{fitIntervalBJM()} refits the
#' event-type \code{glm} on every imputation, since it uses the event time.
#' For prediction the coefficients are averaged over the imputations (the
#' Rubin's-rules point estimate); the rest of the returned \code{glm} object
#' is the first imputation's fit.
#'
#' @param survival_fit_all_list One \code{survivalSub.BJM} fit per imputation.
#' @return The first fit, with the averaged event-type coefficients.
#' @keywords internal
pool_event_type_fit <- function(survival_fit_all_list) {
  out <- survival_fit_all_list[[1]]
  if (is.null(out$glm_fit) || length(survival_fit_all_list) == 1) return(out)
  coefs <- vapply(survival_fit_all_list, function(f) stats::coef(f$glm_fit),
                  numeric(length(stats::coef(out$glm_fit))))
  out$glm_fit$coefficients <- rowMeans(matrix(coefs, nrow = length(stats::coef(out$glm_fit))))
  names(out$glm_fit$coefficients) <- names(stats::coef(survival_fit_all_list[[1]]$glm_fit))
  out
}

#' Draw interval-censored event times given the biomarker history
#'
#' @description \strong{Experimental.} One draw of each subject's event time
#' from \eqn{f(T \mid L < T \le R, Y, X) \propto f(Y \mid T, X) f(T \mid
#' X)}: \eqn{f(Y \mid T)} from the longitudinal sub-model on a grid of
#' \code{n_grid} intervals tiling \eqn{(L, R]} (\code{conditionalYT()}),
#' times the survival model's probability of each grid interval
#' (\code{marginalT()}); an interval is drawn with those weights and
#' \eqn{T} from the survival model within it (\code{draw_within_cells()};
#' it used to be uniform over the interval, which could put it where the
#' Breslow baseline has no event time). A right-censored subject (\eqn{R = \infty})
#' uses the same equal-probability grid from \eqn{L} out to the survival
#' model's tail as \code{predictRisk()}, with its open last cell: a draw
#' there is set to the cell's lower edge, where its density was evaluated
#' (for a fit with an event-time cap, every event time in the cell enters
#' the sub-models as that one does). A subject with \eqn{L = R} keeps
#' \eqn{T = L}. With competing risks, a subject whose event type \code{D}
#' is \code{NA} (right-censored) has \eqn{(T, D)} drawn jointly from
#' \eqn{f(Y \mid T, D) P(D \mid T) f(T)}. Used by
#' \code{\link{fitIntervalBJM}} and \code{\link{fitBJM}}.
#'
#' @param data_fit_all Longitudinal data, one data frame per biomarker.
#' @param long_fit_all Output of \code{longitudinalSub()}.
#' @param survival_fit_all Interval-censored output of \code{survivalSub()}.
#' @param bounds Data frame with columns \code{id}, \code{L}, \code{R}
#'   (and, with competing risks, the observed event type \code{D}).
#' @param time_variable,survival_variable_all,survival_trans_function As in
#'   \code{predictRisk()}.
#' @param n_grid Grid intervals per subject.
#' @param n_draws Independent draws per subject (the weights are computed
#'   once and reused).
#' @return A named numeric vector of draws, one per row of \code{bounds};
#'   with \code{n_draws > 1}, a matrix with one column per draw. With
#'   competing risks the event types (observed or drawn) are in its
#'   \code{"event_type"} attribute, in the same shape.
#' @keywords internal
imputeEventTime <- function(data_fit_all, long_fit_all, survival_fit_all, bounds, time_variable,
                            survival_variable_all = NULL, survival_trans_function = NULL,
                            n_grid = 40, n_draws = 1) {
  id <- as.character(nlme::splitFormula(long_fit_all$long_sub_random[[1]], "|")[[2]])[2]
  survival_variable <- survival_time_variable(survival_fit_all)
  use_copula <- !is.null(long_fit_all$biomarker_type) && any(long_fit_all$biomarker_type == "ordinal")
  conditionalYT_fun <- if (use_copula) conditionalYTCopula else conditionalYT
  conditionalYDT_fun <- if (use_copula) conditionalYDTCopula else conditionalYDT
  has_cr <- !is.null(survival_fit_all$glm_fit)
  if (has_cr && (is.null(bounds$D) || anyNA(bounds$D[is.finite(bounds$R)]))) {
    stop("With competing risks, `bounds` needs the event type D of every subject with an observed event.",
         call. = FALSE)
  }

  ### the baseline hazard is the same for every subject: tabulate it once
  survival_fit_all$cum_basehaz_cache <- survival_cum_basehaz(survival_fit_all)
  data_fit_all <- align_ordinal_levels(data_fit_all, long_fit_all)
  data_fit_all <- suppressWarnings(drop_missing_longitudinal(data_fit_all, long_fit_all, survival_variable,
                                                             survival_variable_all))
  out <- matrix(NA_real_, nrow(bounds), n_draws, dimnames = list(bounds$id, NULL))
  out_D <- if (has_cr) {
    matrix(rep(bounds$D, n_draws), nrow(bounds), n_draws, dimnames = list(bounds$id, NULL))
  }
  for (j in seq_len(nrow(bounds))) {
    L <- bounds$L[j]
    R <- bounds$R[j]
    if (is.finite(R) && R <= L) {
      out[j, ] <- L
      next
    }
    data_j <- lapply(data_fit_all, function(d) d[as.character(d[[id]]) == bounds$id[j], , drop = FALSE])
    has_rows <- vapply(data_j, nrow, integer(1)) > 0
    if (!any(has_rows)) {
      # nothing usable at all (not even covariates): uniform on the interval
      out[j, ] <- if (is.finite(R)) stats::runif(n_draws, L, R) else L
      next
    }
    # f(Y | T) of the biomarkers the subject has measurements of (see
    # select_patient_longitudinal_data()); the covariates are read from the
    # first data frame, so a subject without a row there has T drawn from the
    # survival model alone, with the covariates of another biomarker's rows
    use_y <- has_rows[1]
    if (!use_y) data_j <- rep(data_j[which(has_rows)[1]], length(data_j))
    tw <- subject_time_weights(data_j, use_y, long_fit_all, survival_fit_all, L, R,
                               if (has_cr) bounds$D[j], time_variable, survival_variable_all,
                               survival_trans_function, n_grid, conditionalYT_fun, conditionalYDT_fun)
    # one column per event type the draw may take (both for a right-censored
    # subject under competing risks, whose event type is unknown)
    w <- exp(tw$log_w - max(tw$log_w[is.finite(tw$log_w)]))
    w[!is.finite(w)] <- 0
    k <- if (sum(w) > 0) {
      sample.int(length(w), n_draws, replace = TRUE, prob = w)
    } else {
      sample.int(length(w), n_draws, replace = TRUE)
    }
    cell <- (k - 1) %% nrow(tw$log_w) + 1
    if (has_cr) out_D[j, ] <- tw$types[(k - 1) %/% nrow(tw$log_w) + 1]
    lower <- tw$edges[cell]
    upper <- tw$edges[cell + 1]
    inside <- is.finite(upper)
    out[j, ] <- lower
    if (any(inside)) out[j, inside] <- draw_within_cells(tw$setup, 1, lower[inside], upper[inside])
  }
  res <- if (n_draws == 1) stats::setNames(out[, 1], bounds$id) else out
  if (has_cr) attr(res, "event_type") <- if (n_draws == 1) stats::setNames(out_D[, 1], bounds$id) else out_D
  res
}

#' Grid weights of a subject's event time (and event type)
#'
#' @description \eqn{\log [f(Y \mid T, D) P(D \mid T) P(T \in \text{cell})]}
#' on a grid of cells tiling \eqn{(L, R]}, or \eqn{(L, \infty)} for
#' \eqn{R = \infty} (the equal-probability grid of \code{predictRisk()},
#' whose last cell is open and evaluated at its lower edge).
#' Without competing risks there is one column; with them one column per
#' event type in \code{types} -- the known one, or both when \code{D} is
#' \code{NA}. Shared by \code{imputeEventTime()} and
#' \code{observedLongLogLik()}.
#' @param edges Optional cell edges for a finite \eqn{(L, R]}, in place of
#'   \code{n_grid} equal cells.
#' @return A list with \code{edges}, \code{mass} (the survival model's cell
#'   probabilities), \code{log_w} (cells x types), \code{types} and
#'   \code{setup} (\code{conditional_survival_setup()} for the subject).
#'   The sub-models are evaluated at each cell's mean event time
#'   (\code{cell_centers()}).
#' @keywords internal
subject_time_weights <- function(data_j, use_y, long_fit_all, survival_fit_all, L, R, D,
                                 time_variable, survival_variable_all, survival_trans_function,
                                 n_grid, conditionalYT_fun = conditionalYT,
                                 conditionalYDT_fun = conditionalYDT, edges = NULL) {
  survival_variable <- survival_time_variable(survival_fit_all)
  setup <- conditional_survival_setup(data_j, long_fit_all, survival_fit_all)
  if (is.finite(R)) {
    if (is.null(edges)) edges <- seq(L, R, length.out = n_grid + 1)
    mass <- marginalT(data_j, long_fit_all, survival_fit_all, l_i = edges)[, 1]
    mids <- cell_centers(data_j, long_fit_all, survival_fit_all, edges, setup = setup)
  } else {
    upper <- integration_upper_bound(data_j, long_fit_all, survival_fit_all, L, min_upper = L,
                                     setup = setup)
    grid <- prepare_infinity_grid(data_j, long_fit_all, survival_fit_all, L, upper, n_grid - 1,
                                  setup = setup)
    edges <- grid$predict.time.infinity.1
    mass <- grid$S_T_all_infinity[, 1]
    mids <- grid$predict.time.infinity
  }
  log_mass <- log(pmax(mass, 0))
  if (is.null(survival_fit_all$glm_fit)) {
    log_f <- if (use_y) {
      conditionalYT_fun(data_j, long_fit_all, l_i = mids, survival_variable, time_variable,
                        survival_variable_all, survival_trans_function)[[1]][, 1]
    } else rep(0, length(mids))
    return(list(edges = edges, mass = mass, log_w = cbind(log_f + log_mass), types = NA, setup = setup))
  }
  # weight by P(D = d | T) and use f(Y | T, D = d)
  types <- if (is.null(D) || is.na(D)) c(0, 1) else D
  p_D <- conditionalDT(data_j, long_fit_all, survival_fit_all, l_i = mids)
  f_YD <- if (use_y) {
    conditionalYDT_fun(data_j, long_fit_all, survival_fit_all, l_i = mids, survival_variable,
                       time_variable, survival_variable_all, survival_trans_function)
  }
  log_w <- vapply(types, function(d) {
    (if (use_y) f_YD[[d + 1]][, 1] else 0) + log(pmax(p_D[[d + 1]][, 1], 0)) + log_mass
  }, numeric(length(mids)))
  list(edges = edges, mass = mass, log_w = matrix(log_w, length(mids)), types = types, setup = setup)
}

#' Interval endpoints per subject
#' @keywords internal
subject_intervals <- function(data_survival, form_marginal_surv, id, event_type = NULL) {
  assert_vars_in_data(c(id, event_type), data_survival, "the id and event-type variables", "data_survival")
  y <- eval(form_marginal_surv[[2]], data_survival, environment(form_marginal_surv))
  b <- interval_bounds(y)
  keep <- !is.na(b$L)
  out <- data.frame(id = as.character(data_survival[[id]])[keep], L = b$L[keep], R = b$R[keep],
                    stringsAsFactors = FALSE)
  if (!is.null(event_type)) out$D <- data_survival[[event_type]][keep]
  out
}

#' Write event times (and their transforms) into longitudinal data
#' @keywords internal
fill_event_time <- function(data_fit_all, id, T_values, event_time,
                            survival_variable_all = NULL, survival_trans_function = NULL) {
  lapply(data_fit_all, function(d) {
    d[[event_time]] <- unname(T_values[as.character(d[[id]])])
    for (k in seq_along(survival_variable_all)) {
      d[[survival_variable_all[[k]]]] <- vapply(d[[event_time]], survival_trans_function[[k]], numeric(1))
    }
    d
  })
}

#' Print a fitIntervalBJM fit
#'
#' @description A short summary of a \code{\link{fitIntervalBJM}} fit: the
#' imputation settings, the survival sub-model's hazard ratios and the
#' longitudinal sub-model's fixed effects (pooled over the imputations, with
#' the fraction of missing information). The components themselves are in
#' the returned list (e.g. \code{x$pooled}, \code{x$trace}).
#' @param x A \code{"fitIntervalBJM"} object.
#' @param digits Number of significant digits.
#' @param ... Not used.
#' @return \code{x}, invisibly.
#' @keywords internal
#' @export
print.fitIntervalBJM <- function(x, digits = 4, ...) {
  st <- x$settings
  ic <- x$survival_fit_all$ic_fit
  cat("\nInterval-censored backward joint model (fitIntervalBJM)\n\n")
  cat(sprintf("  Subjects in the survival model: %d (%d with the event in an interval, %d right-censored)\n",
              ic$n, ic$n_interval + ic$n_exact, ic$n_right))
  cat(sprintf("  Event times imputed for %d subjects", nrow(x$imputed_T)))
  if (!is.null(st)) {
    cat(sprintf("; %d imputation(s) after %d burn-in iterations, keeping %s",
                st$n_imputations, st$n_burnin,
                if (st$n_thin == 1) "every iteration" else sprintf("one in every %d iterations", st$n_thin)))
  }
  cat("\n\nSurvival sub-model (", ic$baseline, " baseline), hazard ratios:\n", sep = "")
  b <- ic$coefficients
  se <- sqrt(diag(ic$var))
  hr <- cbind(HR = exp(b), `lower .95` = exp(b - stats::qnorm(0.975) * se),
              `upper .95` = exp(b + stats::qnorm(0.975) * se))
  print(signif(hr, digits))
  if (!is.null(x$survival_fit_all$glm_fit)) {
    cat("\nEvent-type model (coefficients averaged over the imputations):\n")
    print(signif(stats::coef(x$survival_fit_all$glm_fit), digits))
  }
  if (!is.null(x$pooled)) {
    cat("\nLongitudinal sub-model, pooled over the imputations (Rubin's rules):\n")
    for (k in seq_along(x$pooled$pooled)) {
      tab <- x$pooled$pooled[[k]][, c("estimate", "std_error", "fmi")]
      cat(sprintf("\n  [%d] %s\n", k, names(x$pooled$pooled)[k]))
      print(signif(as.matrix(tab), digits))
    }
  } else {
    cat("\nLongitudinal sub-model (one imputation), fixed effects:\n")
    for (k in seq_along(x$long_fit_all$lfit)) print(signif(nlme::fixef(x$long_fit_all$lfit[[k]]), digits))
  }
  cat("\npredict(x, newdata, prediction_time, horizon) makes dynamic predictions; x$trace shows whether the chain has settled.\n")
  invisible(x)
}

#' Leave out measurements at and after the detecting visit
#'
#' @description \eqn{f(Y \mid T)} describes the biomarkers before the event,
#' so for a subject whose event was detected only the visits up to the last
#' negative one (\eqn{L}) enter; the detecting visit at \eqn{R} and any later
#' one are after the event. Kept, they biased the time trend and the
#' event-time effect. Used by both interval-censored fits.
#' @param data_fit_all Longitudinal data, one data frame per biomarker.
#' @param bounds Data frame with \code{id}, \code{L}, \code{R}.
#' @param id,time_variable Subject id and measurement-time columns.
#' @return \code{data_fit_all} without those rows (with a message saying how
#'   many were left out).
#' @keywords internal
#' @noRd
drop_after_detection <- function(data_fit_all, bounds, id, time_variable) {
  last_negative <- stats::setNames(ifelse(is.finite(bounds$R), bounds$L, Inf), bounds$id)
  n_dropped <- 0
  data_fit_all <- lapply(data_fit_all, function(d) {
    after <- d[[time_variable]] > last_negative[as.character(d[[id]])]
    after[is.na(after)] <- FALSE
    n_dropped <<- n_dropped + sum(after)
    d[!after, , drop = FALSE]
  })
  if (n_dropped > 0) {
    message(sprintf(paste0(
      "Left out %d longitudinal row(s) measured after the last visit without the event (L): ",
      "at or after the detecting visit they follow the event, which the longitudinal sub-model ",
      "does not describe."), n_dropped))
  }
  data_fit_all
}
