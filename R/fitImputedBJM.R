#' Fit the backward joint model with censored subjects in the longitudinal sub-model
#'
#' @description \strong{Experimental.} The usual right-censored fit estimates
#' the longitudinal sub-model \eqn{f(Y \mid T)} on the subjects with an
#' observed event only. That is valid when censoring is independent of
#' \eqn{(T, Y)}, but \eqn{f(Y \mid T)} is then learned only over the event
#' times seen among the events, which are the early ones when many subjects
#' are censored. Prediction needs \eqn{f(Y \mid T)} for every \eqn{T} after
#' the prediction time, so for a patient doing well it extrapolates the
#' event-time effect beyond the data. With a large censored fraction this
#' shifts the predictive distribution of \eqn{T} towards early events: risks
#' are overestimated, increasingly so at later landmarks, and in short
#' follow-up the ranking of patients can be lost too.
#'
#' \code{fitImputedBJM()} also uses the censored subjects, who carry the
#' information on long event times: a censored subject's history says that
#' \eqn{T > C} and how the biomarkers behaved until \eqn{C}. It maximizes the
#' observed-data likelihood of the longitudinal sub-model, in which a
#' censored subject contributes
#' \eqn{\int_C^\infty f(Y \mid t, X)\, dF(t \mid X) / S(C \mid X)} (with
#' competing risks, summed over the event type with \eqn{P(D \mid T)}), with
#' the survival sub-model fit once.
#'
#' \strong{\code{method = "em"}} (the default) maximizes it exactly. The
#' integral runs over the survival sub-model's own support (its Breslow jump
#' times after \eqn{C}, merged into at most \code{n_grid} cells); with
#' Gaussian biomarkers the random effects integrate out in closed form, so
#' the E-step needs no simulation and the EM (accelerated by SQUAREM)
#' converges to the maximum-likelihood fit: no Monte Carlo error, the same
#' result on every run, and standard errors of the fixed effects from the
#' observed information (Louis' method). The random-effects covariance is
#' estimated jointly across biomarkers, and with competing risks the
#' event-type model \eqn{P(D \mid T)} is refit in the same EM. Fit without
#' censoring it is the \code{nlme::lme()} maximum-likelihood fit.
#'
#' \strong{\code{method = "sem"}} fills in \eqn{T > C} by stochastic EM, then by
#' multiple imputation, as \code{\link{fitIntervalBJM}} does for interval
#' censoring: it draws each censored subject's \eqn{T} from
#' \eqn{f(T \mid T > C, Y, X) \propto f(Y \mid T, X) f(T \mid X)}
#' (\code{imputeEventTime()}; with competing risks \eqn{(T, D)} jointly),
#' refits \code{longitudinalSub()} on everyone, repeats for \code{n_burnin}
#' iterations, then saves every \code{n_thin}-th fit until
#' \code{n_imputations} are saved and pools them
#' (\code{\link{poolLongitudinalSub}}). It is needed for ordinal biomarkers
#' (\code{method = "em"} falls back to it), and gives Rubin's-rules standard
#' errors.
#'
#' \strong{Beyond the follow-up.} Nothing in the data says how
#' \eqn{f(Y \mid T)} or \eqn{P(D \mid T)} change with \eqn{T} beyond the last
#' follow-up time \eqn{\tau}: an event time there enters both sub-models at
#' \eqn{\tau} (\code{event_time_cap}), in the fit and in every prediction
#' made with it. Only the probability \eqn{S(\tau)} of the survival tail then
#' enters a censored subject's likelihood, and a prediction whose window ends
#' by \eqn{\tau} does not depend on how the survival sub-model extrapolates:
#' the denominator's integral beyond \eqn{\tau} is \eqn{f(Y \mid \tau)
#' S(\tau)}. Without the cap (\code{event_time_cap = Inf}) the event-time
#' effect of \code{long_sub_fixed} is extrapolated there instead, and a
#' term linear in \eqn{T} can drift.
#'
#' \strong{How well it works.} In simulations from a joint model in which the
#' biomarker drives the hazard (so that the backward model's
#' \eqn{f(Y \mid T)} is only an approximation), with 60\% of 500 subjects
#' censored by 2-6 years, the usual fit on the events with \code{years}
#' entering linearly overestimated the 2-year risk by 20, 27 and 40\% at
#' landmarks 1, 2 and 3 years, and its correlation with the true risk fell
#' to 0.68. With \code{method = "em"} the mean predicted risk was within
#' 0.3\% (natural spline in \eqn{T}) to 1.4\% (linear) of that of the same
#' model fit with every subject's true event time revealed, i.e. the bias
#' from censoring was gone; what remained (up to 6-9\% at landmark 3, and
#' calibration slopes above 1 for less flexible forms) was the same with the
#' true event times, from the form of \eqn{f(Y \mid T)}. A flexible
#' event-time effect such as \code{splines::ns(years, knots = ...)}, safe
#' once the censored subjects are in the fit, did best; compare forms with
#' \code{fit$loglik} (higher is better, penalized by \code{fit$n_parameters}).
#' The fit took about 2 seconds, against about 35 for \code{method = "sem"}.
#' On \code{pbc3} (landmarks 1-3 years, 3-year window), the usual fit
#' overestimates the cumulative incidence of death by 8-32\% in 5-fold
#' cross-validation and \code{method = "sem"} with \code{exp(-years / 5)} by
#' -1 to 7\%, with the same AUC.
#'
#' Predictions \strong{beyond} \eqn{\tau} still rest on the survival
#' sub-model's tail, which \code{survivalSub()} can only extrapolate; in
#' earlier simulations (stochastic EM, no cap) risks at 8-12 years with 3-5
#' years of follow-up were too low by 0.14-0.60, and unbiased to within 0.02
#' with a tail borrowed from an external cohort with longer follow-up
#' (\code{\link{survivalSubExternal}}), which can be passed in
#' \code{survival_fit_all}.
#'
#' @param data_survival One row per subject: event or censoring time, event
#'   indicator, the survival covariates and the subject id.
#' @param data_fit_all As in \code{\link{longitudinalSub}}: one data frame
#'   per biomarker (or one shared data frame), long format, for
#'   \strong{every} subject, with the event (or censoring) time in the
#'   column used in \code{long_sub_fixed}. The censored subjects' event-time
#'   column, event-type column and the columns named in
#'   \code{survival_variable_all} are (re)filled from the draws.
#' @param form_marginal_surv,form_conditional_cr As in
#'   \code{\link{survivalSub}}: \code{Surv(time, status) ~ covariates} and
#'   the optional event-type model. The event-time variable of
#'   \code{form_marginal_surv} must be the one used in \code{long_sub_fixed}.
#' @param long_sub_fixed,long_sub_random,biomarker_type As in
#'   \code{\link{longitudinalSub}} (\code{biomarker_type} for ordinal
#'   biomarkers).
#' @param time_variable Name of the visit-time column.
#' @param survival_variable_all,survival_trans_function Transformed event-time
#'   columns, as in \code{\link{predictRisk}} (\code{NULL} if none).
#' @param method \code{"em"} (default) for the exact maximum-likelihood fit,
#'   \code{"sem"} for stochastic EM and multiple imputation (see Description).
#' @param event_time_cap Event times beyond it enter the sub-models at it (see
#'   Description); by default the survival sub-model's last follow-up time.
#'   \code{Inf} for no cap.
#' @param max_iter,tol \code{method = "em"}: largest number of EM iterations,
#'   and the relative change in the log-likelihood taken as convergence.
#' @param n_burnin \code{method = "sem"}: stochastic-EM iterations before fits are saved. The chain
#'   starts from the fit on the subjects with an event, the one that
#'   overestimates risk, and with short follow-up needs a few iterations to
#'   leave it: in temporal hold-outs on \code{pbc2} cut at 3 years,
#'   predicted/observed was 1.15 after 1 iteration and settled at 1.06 after
#'   5; with 5 years of follow-up or on \code{prothro} 1 was enough.
#' @param n_imputations \code{method = "sem"}: number of saved fits. Predictions use their pooled
#'   coefficients; with enough burn-in, 1 and 3 imputations gave the same
#'   predictions on average, 3 with less Monte Carlo noise.
#' @param n_thin \code{method = "sem"}: iterations between saved fits. Consecutive fits are
#'   correlated, so for the pooled standard errors of the coefficients (Rubin's
#'   rules) a larger \code{n_thin} and more imputations are advisable; for
#'   prediction 1 is enough.
#' @param n_grid Cells (\code{"em"}) or grid points (\code{"sem"}) per censored
#'   subject for its event time.
#' @param baseline,df Baseline hazard of the survival model (see
#'   \code{\link{survivalSub}}).
#' @param survival_fit_all Optional right-censored survival sub-model to use
#'   instead of fitting one from \code{form_marginal_surv} and
#'   \code{form_conditional_cr}, e.g. from \code{\link{survivalSubExternal}}.
#'   \code{form_marginal_surv} is still used to read each subject's time and
#'   status in \code{data_survival}.
#' @param refit_event_type With competing risks, refit the event-type model
#'   on every draw (see Description); \code{FALSE} keeps the one fit on the
#'   subjects with an event.
#' @param seed Optional integer seed (the global RNG state is restored).
#'
#' @return An object of class \code{"fitImputedBJM"}. With \code{method = "em"}
#'   a list with \code{survival_fit_all} (with competing risks, the event-type
#'   model refit in the EM), \code{long_fit_all} (the maximum-likelihood fit,
#'   whose \code{varFix} are the observed-information covariances of the fixed
#'   effects), \code{long_fit_all_list} and \code{survival_fit_all_list} (the
#'   same, as one-element lists), \code{loglik} (the observed-data
#'   log-likelihood: the longitudinal sub-model and, with competing risks, the
#'   event-type model), \code{n_parameters}, \code{trace} (the log-likelihood
#'   by iteration), \code{posterior} (each censored subject's posterior over
#'   its event-time cells and event types) and \code{settings}. With
#'   \code{method = "sem"}, a list with
#'   \code{survival_fit_all} (with competing risks and
#'   \code{refit_event_type}, its event-type coefficients averaged over the
#'   imputations; \code{survival_fit_all_list} has one per imputation);
#'   \code{long_fit_all} (the imputations combined,
#'   for \code{predictRisk()} and friends); \code{long_fit_all_list} (one fit
#'   per imputation); \code{pooled} (\code{\link{poolLongitudinalSub}} of the
#'   fits, when \code{n_imputations > 1}); \code{imputed_T} (and, with
#'   competing risks, \code{imputed_D}), censored subjects x imputations;
#'   \code{trace} (each iteration's fixed effects, to check the chain has
#'   settled); and \code{settings}. \code{print()} shows a short summary.
#' @seealso \code{\link{observedLongLogLik}} to compare fits;
#'   \code{\link{fitIntervalBJM}} for interval-censored event times.
#' @examples
#' \donttest{
#' data(pbc3)
#' pbc3_surv <- pbc3[!duplicated(pbc3$id), ]
#' fit <- fitImputedBJM(pbc3_surv, pbc3, Surv(years, status3) ~ age + sex,
#'                      long_sub_fixed = serBilir ~ year + age + sex +
#'                        I(exp(-years / 5)) + I(year * exp(-years / 5)),
#'                      long_sub_random = ~ year | id, time_variable = "year")
#' fit
#'
#' # a natural spline in the event time instead; compare on the log-likelihood
#' fit_ns <- fitImputedBJM(pbc3_surv, pbc3, Surv(years, status3) ~ age + sex,
#'                         long_sub_fixed = serBilir ~ year + age + sex +
#'                           splines::ns(years, knots = c(2, 5)) +
#'                           year:splines::ns(years, knots = c(2, 5)),
#'                         long_sub_random = ~ year | id, time_variable = "year")
#' c(exp = fit$loglik - fit$n_parameters, ns = fit_ns$loglik - fit_ns$n_parameters)  # -AIC / 2
#'
#' # compare with the usual fit on the subjects with an event
#' usual <- longitudinalSub(pbc3[pbc3$status3 == 1, ],
#'                          list(serBilir ~ year + age + sex + years + years * year),
#'                          list(~ year | id))
#' observedLongLogLik(fit, pbc3_surv, pbc3, time_variable = "year")
#' observedLongLogLik(list(long_fit_all = usual, survival_fit_all = fit$survival_fit_all),
#'                    pbc3_surv, pbc3, time_variable = "year")
#'
#' history <- pbc3[pbc3$id == 2 & pbc3$year <= 3, ]
#' predictRisk(history, fit$long_fit_all, fit$survival_fit_all,
#'             prediction_time = 3, horizon = 3, time_variable = "year",
#'             survival_variable_all = NULL, survival_trans_function = NULL,
#'             bandcount1 = 10, bandcount2 = 10)
#' }
#' @export
fitImputedBJM <- function(data_survival, data_fit_all, form_marginal_surv,
                          long_sub_fixed, long_sub_random, time_variable,
                          form_conditional_cr = NULL,
                          survival_variable_all = NULL, survival_trans_function = NULL,
                          biomarker_type = NULL, method = c("em", "sem"), event_time_cap = NULL,
                          n_burnin = 5, n_imputations = 3, n_thin = 1, n_grid = 40,
                          baseline = c("spline", "piecewise"), df = NULL,
                          survival_fit_all = NULL, refit_event_type = TRUE, max_iter = 1000, tol = 1e-9,
                          seed = NULL) {
  method <- match.arg(method)
  assert_positive_integer(n_thin, "n_thin")
  assert_positive_integer(n_imputations, "n_imputations")
  if (!is.null(seed)) local_r_seed(seed)
  if (inherits(long_sub_fixed, "formula")) long_sub_fixed <- list(long_sub_fixed)
  if (inherits(long_sub_random, "formula")) long_sub_random <- list(long_sub_random)
  M <- length(long_sub_fixed)
  if (is.data.frame(data_fit_all)) data_fit_all <- rep(list(data_fit_all), M)
  id <- as.character(nlme::splitFormula(long_sub_random[[1]], "|")[[2]])[2]

  y <- eval(form_marginal_surv[[2]], data_survival, environment(form_marginal_surv))
  if (!inherits(y, "Surv") || attr(y, "type") != "right") {
    stop("`form_marginal_surv` must be Surv(time, status) ~ ... (right-censored); for interval censoring use fitIntervalBJM().",
         call. = FALSE)
  }
  if (is.null(survival_fit_all)) {
    survival_fit_all <- survivalSub(data_survival, form_marginal_surv, form_conditional_cr,
                                    baseline = baseline, df = df)
  } else {
    assert_class(survival_fit_all, "survivalSub.BJM", "survival_fit_all", "survivalSub")
    if (is_interval_censored(survival_fit_all)) {
      stop("`survival_fit_all` must be a right-censored fit; for interval censoring use fitIntervalBJM().",
           call. = FALSE)
    }
    form_conditional_cr <- survival_fit_all$form_conditional_cr
  }
  event_time <- survival_time_variable(survival_fit_all)
  has_cr <- length(form_conditional_cr) != 0
  event_type <- if (has_cr) all.vars(form_conditional_cr[[2]])[1] else NULL
  refit_event_type <- has_cr && isTRUE(refit_event_type)
  ids <- as.character(data_survival[[id]])
  status <- y[, "status"]
  keep <- !is.na(status) & !is.na(ids)
  event_ids <- ids[keep & status == 1]
  censored <- keep & status == 0
  if (!any(censored)) stop("No censored subjects: the usual fit already uses everyone.", call. = FALSE)
  bounds <- data.frame(id = ids[censored], L = y[censored, "time"], R = Inf, stringsAsFactors = FALSE)
  if (has_cr) bounds$D <- NA_real_

  ### beyond the cap the event time enters the sub-models at the cap (see
  ### Details): by default the last follow-up, beyond which nothing in the
  ### data says how f(Y | T) or P(D | T) change with T
  tau <- if (is.null(event_time_cap)) survival_max_followup(survival_fit_all) else event_time_cap
  if (!is.numeric(tau) || length(tau) != 1 || is.na(tau) || tau <= 0) {
    stop("`event_time_cap` must be a single positive number (or Inf for no cap).", call. = FALSE)
  }
  if (method == "em") {
    M_types <- resolve_biomarker_type(biomarker_type, data_fit_all, long_sub_fixed, M)
    if (any(M_types != "continuous")) {
      message("method = \"em\" needs continuous biomarkers; using method = \"sem\" for the ordinal one(s).")
      method <- "sem"
    }
  }

  data_event <- lapply(data_fit_all, function(d) d[as.character(d[[id]]) %in% event_ids, , drop = FALSE])
  data_cens <- lapply(data_fit_all, function(d) d[as.character(d[[id]]) %in% bounds$id, , drop = FALSE])
  # the event type is set inside the conditional densities; a placeholder
  # keeps the censored rows from being dropped as incomplete before the
  # first draw
  if (has_cr) data_cens <- lapply(data_cens, function(d) { d[[event_type]] <- 0; d })

  fill_cens <- function(T_values, D_values) {
    filled <- fill_event_time(data_cens, id, cap_event_time(T_values, tau), event_time,
                              survival_variable_all, survival_trans_function)
    if (has_cr) filled <- lapply(filled, function(d) {
      d[[event_type]] <- unname(D_values[as.character(d[[id]])])
      d
    })
    Map(rbind, data_event, filled)
  }
  # burn-in fits are thrown away, so their Sigma_fit EM convergence
  # warnings are muffled; the saved fits keep theirs
  fit_long <- function(data, quiet) {
    fit <- withCallingHandlers(longitudinalSub(data, long_sub_fixed, long_sub_random, biomarker_type),
                               warning = function(w) {
                                 if (quiet && grepl("Sigma_fit", conditionMessage(w))) invokeRestart("muffleWarning")
                               })
    set_event_time_cap(fit, tau)
  }
  # start from the usual fit on the events; with few events it can be
  # singular, so then start from everyone, the censored placed one median
  # event time past their censoring time (jittered on retries)
  long_fit_all <- tryCatch(fit_long(data_event, quiet = TRUE), error = function(e) e)
  if (inherits(long_fit_all, "error")) {
    first_error <- conditionMessage(long_fit_all)
    gap <- stats::median(y[keep & status == 1, "time"])
    for (attempt in seq_len(5)) {
      T_start <- stats::setNames(bounds$L + gap * (if (attempt == 1) 1 else stats::runif(nrow(bounds), 0.5, 1.5)),
                                 bounds$id)
      D_start <- if (has_cr) stats::setNames(stats::rbinom(nrow(bounds), 1, 0.5), bounds$id)
      long_fit_all <- tryCatch(fit_long(fill_cens(T_start, D_start), quiet = TRUE), error = function(e) e)
      if (!inherits(long_fit_all, "error")) break
    }
    if (inherits(long_fit_all, "error")) {
      stop(sprintf("longitudinalSub() failed on the subjects with an event (%s) and on 5 starts using everyone: %s",
                   first_error, conditionMessage(long_fit_all)), call. = FALSE)
    }
    message(sprintf(paste0("The longitudinal fit on the %d subjects with an event failed (%s); ",
                           "the chain starts from everyone instead."), length(event_ids), first_error))
  }

  if (method == "em") {
    data_all <- if (has_cr) lapply(data_fit_all, function(d) { d[[event_type]][is.na(d[[event_type]])] <- 0; d })
                else data_fit_all
    ds <- data_survival[keep, , drop = FALSE]
    em <- censored_em(ds, data_all, id, y[keep, "time"], status[keep], long_sub_fixed, long_sub_random,
                      if (has_cr) set_event_time_cap_glm(survival_fit_all, tau) else survival_fit_all,
                      event_time, event_type, refit_event_type, survival_variable_all,
                      survival_trans_function, tau, n_grid, max_iter, tol, long_fit_all)
    if (!em$converged) {
      cond_D <- kappa(em$long_fit_all$Sigma_fit, exact = TRUE)
      warning(sprintf(paste0("The EM did not converge in %d iterations (max_iter); the last fit is returned.%s"),
                      max_iter, if (cond_D > 1e4) paste0(
                        " The random-effects covariance is nearly singular (a variance near zero, or a ",
                        "correlation near +/-1), where EM is slow: a simpler long_sub_random may fit as well.") else ""),
              call. = FALSE)
    }
    out <- list(survival_fit_all = em$survival_fit_all, long_fit_all = em$long_fit_all,
                long_fit_all_list = list(em$long_fit_all), survival_fit_all_list = list(em$survival_fit_all),
                pooled = NULL, imputed_T = NULL, imputed_D = NULL, posterior = em$posterior,
                loglik = em$loglik, n_parameters = em$n_parameters, trace = em$trace,
                settings = list(method = "em", iterations = em$iterations, converged = em$converged,
                                n_states = em$n_states, event_time_cap = tau,
                                n_events = length(event_ids), n_censored = nrow(bounds),
                                refit_event_type = refit_event_type))
    class(out) <- "fitImputedBJM"
    return(out)
  }

  n_iter <- n_burnin + n_imputations * n_thin
  saved_index <- function(it) {
    k <- (it - n_burnin) / n_thin
    if (it > n_burnin && k == round(k)) k else NA_integer_
  }
  trace <- vector("list", n_iter)
  imputed_T <- matrix(NA_real_, nrow(bounds), n_imputations, dimnames = list(bounds$id, NULL))
  imputed_D <- if (has_cr) imputed_T
  long_fit_all_list <- vector("list", n_imputations)
  survival_fit_all_list <- rep(list(survival_fit_all), n_imputations)
  # the event-type model on the events and the censored with their drawn (T, D)
  refit_glm <- function(T_values, D_values) {
    d <- data_survival[keep, , drop = FALSE]
    cens <- match(bounds$id, ids[keep])
    d[[event_time]][cens] <- cap_event_time(unname(T_values[bounds$id]), tau)
    d[[event_type]][cens] <- unname(D_values[bounds$id])
    out <- survival_fit_all
    out$glm_fit <- stats::glm(form_conditional_cr, data = d, family = stats::binomial)
    set_event_time_cap_glm(out, tau)
  }
  # the survival model's tail warning would repeat for every censored subject
  # on every draw: collect it and report it once
  tail_mass <- 0
  draw <- function() {
    withCallingHandlers(
      imputeEventTime(data_cens, long_fit_all, survival_fit_all, bounds, time_variable,
                      survival_variable_all, survival_trans_function, n_grid = n_grid),
      warning = function(w) {
        msg <- conditionMessage(w)
        if (grepl("extrapolated baseline hazard is so flat", msg)) {
          tail_mass <<- max(tail_mass, as.numeric(sub(".*up to ([0-9.]+)%.*", "\\1", msg)), na.rm = TRUE)
          invokeRestart("muffleWarning")
        }
      })
  }
  for (it in seq_len(n_iter)) {
    # an unlucky draw occasionally makes nlme::lme() fail (e.g. "Singularity
    # in backsolve"); draw again from the same fit rather than abort the chain
    for (attempt in seq_len(5)) {
      T_new <- draw()
      D_new <- attr(T_new, "event_type")
      new_fit <- tryCatch(fit_long(fill_cens(T_new, D_new), quiet = is.na(saved_index(it))),
                          error = function(e) e)
      if (!inherits(new_fit, "error")) break
    }
    if (inherits(new_fit, "error")) {
      stop(sprintf("longitudinalSub() failed on 5 successive imputations at iteration %d: %s",
                   it, conditionMessage(new_fit)), call. = FALSE)
    }
    long_fit_all <- new_fit
    if (refit_event_type) survival_fit_all <- refit_glm(T_new, D_new)
    trace[[it]] <- c(unlist(lapply(long_fit_all$lfit, function(f) marker_estimates(f)$estimate)),
                     if (refit_event_type) stats::setNames(stats::coef(survival_fit_all$glm_fit),
                                                           paste0("cr.", names(stats::coef(survival_fit_all$glm_fit)))))
    k <- saved_index(it)
    if (!is.na(k)) {
      imputed_T[, k] <- T_new[bounds$id]
      if (has_cr) imputed_D[, k] <- D_new[bounds$id]
      long_fit_all_list[[k]] <- long_fit_all
      survival_fit_all_list[[k]] <- survival_fit_all
    }
  }

  if (tail_mass > 0) {
    warning(sprintf(paste0(
      "The survival sub-model's extrapolated baseline hazard is so flat that up to %.1f%% of a censored ",
      "subject's conditional survival probability lies beyond the integration cap (20 x the last follow-up); ",
      "the imputed event times ignore it. An external tail (survivalSubExternal()) can help."), tail_mass),
      call. = FALSE)
  }
  pooled <- if (n_imputations > 1) poolLongitudinalSub(long_fit_all_list)
  combined <- if (n_imputations > 1) pooled$long_fit_all else long_fit_all_list[[1]]
  combined <- set_event_time_cap(combined, tau)
  combined$imputed_censored <- TRUE
  out <- list(survival_fit_all = pool_event_type_fit(survival_fit_all_list), long_fit_all = combined,
              long_fit_all_list = long_fit_all_list, survival_fit_all_list = survival_fit_all_list,
              pooled = pooled,
              imputed_T = imputed_T, imputed_D = imputed_D, trace = do.call(rbind, trace),
              settings = list(method = "sem", n_burnin = n_burnin, n_imputations = n_imputations, n_thin = n_thin,
                              event_time_cap = tau,
                              n_events = length(event_ids), n_censored = nrow(bounds),
                              refit_event_type = refit_event_type))
  class(out) <- "fitImputedBJM"
  out
}

#' Observed-data log-likelihood of the longitudinal sub-model
#'
#' @description \strong{Experimental.} Compares longitudinal sub-models
#' fitted to the same right-censored data, e.g. different forms of the
#' event-time effect in \code{long_sub_fixed}, or a fit on the subjects with
#' an event against \code{\link{fitImputedBJM}}. A subject with an event
#' contributes \eqn{\log f(Y \mid T, D)} at the observed \eqn{T} (and event
#' type); a censored subject contributes
#' \eqn{\log \int_C^\infty \sum_d f(Y \mid t, d) P(d \mid t) \, dF(t) -
#' \log S(C)}, so the censored subjects count too. The factors
#' \eqn{f(T)} and \eqn{P(D \mid T)} of the events do not involve the
#' longitudinal sub-model and are left out, so only differences between fits
#' sharing \code{survival_fit_all} are meaningful. Higher is better; the fits
#' compared should have the same number of parameters, or the difference be
#' judged with that in mind.
#'
#' @param fit A \code{"fitImputedBJM"} object (its log-likelihood is averaged
#'   over the imputations' fits), or a list with \code{long_fit_all} and
#'   \code{survival_fit_all}.
#' @param data_survival,data_fit_all The data the fit was made on, as in
#'   \code{\link{fitImputedBJM}}: every subject, with the observed event or
#'   censoring time.
#' @param time_variable,survival_variable_all,survival_trans_function As in
#'   \code{\link{predictRisk}}.
#' @param n_grid Grid points per censored subject.
#' @return The log-likelihood (a number).
#' @export
observedLongLogLik <- function(fit, data_survival, data_fit_all, time_variable,
                               survival_variable_all = NULL, survival_trans_function = NULL,
                               n_grid = 40) {
  survival_fit_all <- fit$survival_fit_all
  fits <- if (inherits(fit, "fitImputedBJM")) fit$long_fit_all_list else list(fit$long_fit_all)
  assert_class(survival_fit_all, "survivalSub.BJM", "fit$survival_fit_all", "survivalSub")
  if (is_interval_censored(survival_fit_all)) {
    stop("observedLongLogLik() supports right-censored survival fits only.", call. = FALSE)
  }
  form <- survival_fit_all$form_marginal_surv
  y <- eval(form[[2]], data_survival, environment(form))
  event_time <- survival_time_variable(survival_fit_all)
  has_cr <- !is.null(survival_fit_all$glm_fit)
  event_type <- if (has_cr) all.vars(survival_fit_all$form_conditional_cr[[2]])[1]
  mean(vapply(fits, function(long_fit_all) {
    id <- as.character(nlme::splitFormula(long_fit_all$long_sub_random[[1]], "|")[[2]])[2]
    M <- length(long_fit_all$lfit)
    data_all <- if (is.data.frame(data_fit_all)) rep(list(data_fit_all), M) else data_fit_all
    ids <- as.character(data_survival[[id]])
    if (has_cr) data_all <- lapply(data_all, function(d) {
      d[[event_type]][is.na(d[[event_type]])] <- 0
      d
    })
    use_copula <- !is.null(long_fit_all$biomarker_type) && any(long_fit_all$biomarker_type == "ordinal")
    yt_fun <- if (use_copula) conditionalYTCopula else conditionalYT
    ydt_fun <- if (use_copula) conditionalYDTCopula else conditionalYDT
    data_all <- align_ordinal_levels(data_all, long_fit_all)
    data_all <- suppressWarnings(drop_missing_longitudinal(data_all, long_fit_all, event_time,
                                                           survival_variable_all))
    ll <- 0
    for (j in seq_along(ids)) {
      if (is.na(y[j, "status"])) next
      data_j <- lapply(data_all, function(d) d[as.character(d[[id]]) == ids[j], , drop = FALSE])
      if (!all(vapply(data_j, nrow, integer(1)) > 0)) next
      if (y[j, "status"] == 1) {
        log_f <- if (has_cr) {
          ydt_fun(data_j, long_fit_all, survival_fit_all, l_i = y[j, "time"], event_time,
                  time_variable, survival_variable_all,
                  survival_trans_function)[[data_survival[[event_type]][j] + 1]][1, 1]
        } else {
          yt_fun(data_j, long_fit_all, l_i = y[j, "time"], event_time, time_variable,
                 survival_variable_all, survival_trans_function)[[1]][1, 1]
        }
        ll <- ll + log_f
      } else {
        tw <- subject_time_weights(data_j, TRUE, long_fit_all, survival_fit_all, y[j, "time"], Inf,
                                   NA, time_variable, survival_variable_all, survival_trans_function,
                                   n_grid, yt_fun, ydt_fun)
        mx <- max(tw$log_w[is.finite(tw$log_w)])
        ll <- ll + mx + log(sum(exp(tw$log_w - mx))) - log(sum(pmax(tw$mass, 0)))
      }
    }
    ll
  }, numeric(1)))
}

#' Print a fitImputedBJM fit
#'
#' @description A short summary of a \code{\link{fitImputedBJM}} fit: the
#' imputation settings and the longitudinal sub-model's fixed effects
#' (pooled over the imputations, with the fraction of missing information).
#' @param x A \code{"fitImputedBJM"} object.
#' @param digits Number of significant digits.
#' @param ... Not used.
#' @return \code{x}, invisibly.
#' @keywords internal
#' @export
print.fitImputedBJM <- function(x, digits = 4, ...) {
  st <- x$settings
  if (identical(st$method, "em")) {
    cat("\nBackward joint model using the censored subjects (fitImputedBJM, exact EM)\n\n")
    cat(sprintf("  %d subjects with an event, %d censored; event time held constant beyond %g\n",
                st$n_events, st$n_censored, signif(st$event_time_cap, 4)))
    cat(sprintf("  EM %s after %d iterations; observed-data log-likelihood %.2f (%d parameters)\n",
                if (isTRUE(st$converged)) "converged" else "did NOT converge", st$iterations,
                x$loglik, as.integer(x$n_parameters)))
    cat("\nLongitudinal sub-model, fixed effects (maximum likelihood):\n")
    for (k in seq_along(x$long_fit_all$lfit)) {
      est <- marker_estimates(x$long_fit_all$lfit[[k]])
      cat(sprintf("\n  [%d] %s\n", k, as.character(formula(x$long_fit_all$lfit[[k]])[[2]])))
      print(signif(cbind(estimate = est$estimate, std_error = est$std_error), digits))
    }
    if (!is.null(x$survival_fit_all$glm_fit)) {
      cat("\nEvent-type model:\n")
      print(signif(stats::coef(x$survival_fit_all$glm_fit), digits))
    }
    cat("\nUse x$long_fit_all and x$survival_fit_all for prediction.\n")
    return(invisible(x))
  }
  cat("\nBackward joint model with imputed censored event times (fitImputedBJM)\n\n")
  cat(sprintf("  %d subjects with an event, %d censored with T imputed; %d imputation(s) after %d burn-in iterations, keeping %s\n",
              st$n_events, st$n_censored, st$n_imputations, st$n_burnin,
              if (st$n_thin == 1) "every iteration" else sprintf("one in every %d iterations", st$n_thin)))
  if (!is.null(x$pooled)) {
    cat("\nLongitudinal sub-model, pooled over the imputations (Rubin's rules):\n")
    for (k in seq_along(x$pooled$pooled)) {
      tab <- x$pooled$pooled[[k]][, c("estimate", "std_error", "fmi")]
      cat(sprintf("\n  [%d] %s\n", k, names(x$pooled$pooled)[k]))
      print(signif(as.matrix(tab), digits))
    }
  } else {
    cat("\nLongitudinal sub-model (one imputation), fixed effects:\n")
    for (k in seq_along(x$long_fit_all$lfit)) print(signif(marker_estimates(x$long_fit_all$lfit[[k]])$estimate, digits))
  }
  cat("\nUse x$long_fit_all and x$survival_fit_all for prediction; x$trace to check the chain has settled.\n")
  invisible(x)
}

#' Record an event-time cap on fitted sub-models
#' @description See \code{cap_event_time()}.
#' @param long_fit_all A \code{longitudinalSub()} fit.
#' @param survival_fit_all A \code{survivalSub()} fit.
#' @param tau The cap (nothing is recorded when it is infinite).
#' @return The fit, with the cap recorded.
#' @keywords internal
set_event_time_cap <- function(long_fit_all, tau) {
  if (!is.finite(tau)) return(long_fit_all)
  for (m in seq_along(long_fit_all$lfit)) long_fit_all$lfit[[m]]$event_time_cap <- tau
  long_fit_all$event_time_cap <- tau
  long_fit_all
}

#' @rdname set_event_time_cap
#' @keywords internal
set_event_time_cap_glm <- function(survival_fit_all, tau) {
  if (is.finite(tau) && !is.null(survival_fit_all$glm_fit)) survival_fit_all$glm_fit$event_time_cap <- tau
  survival_fit_all
}

bjm_state <- new.env(parent = emptyenv())

#' Warn once when a prediction reaches beyond the survival model's follow-up
#'
#' @description Called by \code{predictRisk()} and \code{predictEventTime()}:
#' past the last follow-up time of the survival sub-model its baseline hazard
#' is extrapolated, and risks there can be far off (see
#' \code{\link{fitImputedBJM}}). Warns once per session; set
#' \code{options(BJM.check_extrapolation = FALSE)} to silence it.
#' @param end The last time predicted (\code{prediction_time + horizon}).
#' @keywords internal
check_beyond_followup <- function(survival_fit_all, end) {
  if (!isTRUE(getOption("BJM.check_extrapolation", TRUE)) || isTRUE(bjm_state$warned_extrapolation) ||
      is_interval_censored(survival_fit_all)) return(invisible())
  last <- survival_max_followup(survival_fit_all)
  if (end > last * 1.0001) {
    bjm_state$warned_extrapolation <- TRUE
    warning(sprintf(paste0(
      "Predicting up to %g, beyond the survival sub-model's last follow-up time (%g): there its baseline ",
      "hazard is extrapolated, and long-term risks can be far off. A tail borrowed from an external cohort ",
      "with longer follow-up (survivalSubExternal()) is more reliable. (Shown once per session; ",
      "options(BJM.check_extrapolation = FALSE) turns it off.)"), end, signif(last, 4)), call. = FALSE)
  }
  invisible()
}

#' Warn once when the longitudinal sub-model ignores many censored subjects
#'
#' @description Called by \code{predictRisk()}: if the longitudinal fit has
#' no more subjects than the survival fit has events while at least 30\% of
#' the survival subjects are censored, it was most likely fit on the
#' subjects with an event only, and risks can be overestimated (see
#' \code{\link{fitImputedBJM}}). Warns once per session; set
#' \code{options(BJM.check_complete_case = FALSE)} to silence it.
#' @keywords internal
check_complete_case_fit <- function(long_fit_all, survival_fit_all) {
  if (!isTRUE(getOption("BJM.check_complete_case", TRUE)) || isTRUE(bjm_state$warned_complete_case) ||
      isTRUE(long_fit_all$imputed_censored) || is_interval_censored(survival_fit_all) ||
      is.null(survival_fit_all$coxph_fit)) return(invisible())
  n <- survival_fit_all$coxph_fit$n
  n_event <- survival_fit_all$coxph_fit$nevent
  n_long <- unname(long_fit_all$lfit[[1]]$dims$ngrps[1])
  if (is.null(n) || is.null(n_event) || is.null(n_long)) return(invisible())
  if (n_long <= n_event && (n - n_event) / n >= 0.3) {
    bjm_state$warned_complete_case <- TRUE
    warning(sprintf(paste0(
      "The longitudinal sub-model has %d subjects, no more than the %d with an event, while %.0f%% of the ",
      "%d subjects in the survival sub-model are censored. Fitted on the events only, f(Y | T) extrapolates ",
      "the event-time effect to the long event times of the censored, which can overestimate risk. ",
      "fitImputedBJM() fits it to every subject, the censored included. (Shown once per session; ",
      "options(BJM.check_complete_case = FALSE) turns it off.)"),
      n_long, n_event, 100 * (n - n_event) / n, n), call. = FALSE)
  }
  invisible()
}
