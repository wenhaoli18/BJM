#' Fit the backward joint model
#'
#' @description Fits both sub-models of the backward joint model
#' \eqn{f(T)\, f(Y \mid T)} and returns everything that dynamic prediction
#' needs (\code{\link[=predict.fitBJM]{predict()}}): the survival sub-model
#' \eqn{f(T \mid X)} (as \code{\link{survivalSub}}; with competing risks
#' also the event-type model \eqn{P(D \mid T)}) and the longitudinal
#' sub-model \eqn{f(Y \mid T)}, a mixed model per biomarker (as
#' \code{\link{longitudinalSub}}), fit to \strong{every} subject, the
#' censored included.
#'
#' \strong{Why the censored subjects.} Fitting \eqn{f(Y \mid T)} needs the
#' event time, so the usual fit (\code{longitudinalSub()} on the subjects
#' with an observed event) leaves the censored subjects out. That is valid
#' when censoring is independent of \eqn{(T, Y)}, but \eqn{f(Y \mid T)} is
#' then learned only over the event times seen among the events, which are
#' the early ones when many subjects are censored. Prediction needs
#' \eqn{f(Y \mid T)} for every \eqn{T} after the prediction time, so for a
#' patient doing well it extrapolates the event-time effect beyond the
#' data. With a large censored fraction this shifts the predictive
#' distribution of \eqn{T} towards early events: risks are overestimated,
#' increasingly so at later landmarks, and in short follow-up the ranking of
#' patients can be lost too.
#'
#' A censored subject's history says that \eqn{T > C} and how the biomarkers
#' behaved until \eqn{C}: the information on long event times.
#' \code{fitBJM()} maximizes the observed-data likelihood of the
#' longitudinal sub-model, in which a censored subject contributes
#' \eqn{\int_C^\infty f(Y \mid t, X)\, dF(t \mid X) / S(C \mid X)} (with
#' competing risks, summed over the event type with \eqn{P(D \mid T)}), with
#' the survival sub-model fit once. Without censored subjects this is the
#' usual maximum-likelihood fit of the longitudinal sub-model.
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
#' \strong{Interval-censored event times.} With
#' \code{form_marginal_surv = Surv(L, R, type = "interval2") ~ ...} the
#' event time is only known to lie between two visits, and \code{fitBJM()}
#' calls \code{\link{fitIntervalBJM}}, which imputes it by stochastic EM;
#' by default only the subjects whose event was detected enter the
#' longitudinal fit (see \code{include_right_censored}). It then needs
#' \code{event_time}, the name of the event-time column of
#' \code{long_sub_fixed}; \code{method = "em"}, \code{event_time_cap},
#' \code{biomarker_type}, \code{survival_fit_all}, \code{refit_event_type},
#' \code{max_iter} and \code{tol} do not apply, and \code{n_burnin},
#' \code{n_imputations} and \code{n_thin} take \code{fitIntervalBJM()}'s
#' defaults unless given.
#'
#' \strong{Recurrent events with a frailty.} On the episodes of
#' \code{\link{buildRecurrentEpisodes}}, \code{form_marginal_surv} can have a
#' gamma frailty, \code{Surv(gap, event_any) ~ covariates + frailty(id)}, for
#' patients who differ in how often they recur (see \code{\link{updateFrailty}}).
#' The subjects are still the episodes, so group the random effects by
#' episode (e.g. \code{~ time_in_episode | episode_id}); the frailty links
#' a patient's episodes. A censored (open) episode's length beyond its
#' censoring time is then averaged over its patient's frailty given all of
#' their episodes: a patient whose other gaps were short is expected to recur
#' sooner. With \code{frailty_score} among the covariates of a biomarker in
#' \code{long_sub_fixed}, the biomarker shares the frailty, as with
#' \code{longitudinalSub(frailty = )} (see \code{\link{longitudinalSub}}):
#' \code{fitBJM()} adds the column (each patient's expected log frailty given
#' all of their episodes) and takes the score's error variance off the random
#' intercept's, with the same two checks that the data can determine its
#' coefficient. For a censored episode, the score is that given each length
#' the EM averages over: a patient whose open episode ends soon is probably
#' frail. To predict, pass the fit
#' through \code{\link{updateFrailty}} with the earlier episodes of the
#' patients to predict for. With \code{frailty_score}, \code{predict()}
#' supports \code{type = "risk"} and \code{"recurrent_count"}. A frailty
#' needs \code{method = "em"} and continuous biomarkers.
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
#' A term in the backward time \eqn{u = T - s} (a term whose expression
#' uses both the event time and \code{time_variable}, such as
#' \code{I(exp(-(years - year)/2))} or those of
#' \code{\link{backwardTimeBasis}}) has its own follow-up: backward times
#' up to \eqn{\tau} are observed at every visit time \eqn{s}. Such a term
#' is evaluated at \eqn{\min(T - s, \tau)}, not at \eqn{\min(T, \tau) - s},
#' which would place every censored subject's visits at most \eqn{\tau - s}
#' before the event and so make their late visits look close to it. The
#' biomarker's mean then still changes with \eqn{T} up to \eqn{s + \tau}, so
#' the survival sub-model's extrapolated tail on \eqn{(\tau, \tau + s]}
#' enters the fit (a censored subject's EM states run up to \eqn{\tau}
#' plus its last visit time) and predictions within the follow-up. Terms in
#' \eqn{T} alone (\code{I(exp(-years/3))}, \code{log(years)}, and
#' interactions such as \code{year:years}) are held at \eqn{\min(T, \tau)}.
#' With \code{method = "sem"}, whose \code{nlme::lme()} fits see a single
#' event-time column, a formula that uses the event time both directly and
#' through the backward time keeps \eqn{\min(T, \tau)} for every term (with
#' a message); write the direct terms through \code{survival_variable_all}
#' to avoid this.
#'
#' \strong{Two-part model: long-term survivors.} Holding \eqn{f(Y \mid T)}
#' at \eqn{\tau} beyond it says that a patient whose event comes long after
#' the follow-up has the biomarkers of one whose event comes at \eqn{\tau}.
#' With \code{long_sub_lts}, the biomarkers of the long-term survivors
#' (\eqn{T > \tau}, \eqn{\tau} = \code{event_time_cap}) instead follow a
#' sub-model of their own, \eqn{f(Y \mid T > \tau, X)}: a mixed model per
#' biomarker with its own fixed effects, error variances and random-effects
#' covariance, and no event time or type in it (the two-part model of Li et
#' al., 2026). The main sub-model describes event times up to \eqn{\tau}
#' only, so none of its terms is capped. Its data are the subjects with an
#' event after \eqn{\tau} and those censored at or after it; in the EM, a
#' subject censored before \eqn{\tau} has the states of the main sub-model
#' up to \eqn{\tau} and one long-term survivor's state, of probability
#' \eqn{S(\tau \mid X) / S(C \mid X)}, and \code{fit$lts_weight} is each
#' subject's posterior probability of being one. \code{fit$loglik} is the
#' observed-data log-likelihood of the two sub-models together (and the
#' event-type model). It needs a finite \code{event_time_cap} (before which
#' the main sub-model has enough events, and after which enough subjects
#' are followed), \code{method = "em"}, continuous biomarkers and no
#' frailty. A prediction then describes the biomarkers given the event time
#' up to \eqn{\tau} and given only \eqn{T > \tau} beyond, so its window
#' must end by \eqn{\tau}: \code{predict()} with \code{type = "risk"} or
#' \code{"longitudinal"} and \code{prediction_time + horizon} at most
#' \eqn{\tau}, where the long-term survivors' sub-model takes the place of
#' \eqn{f(Y \mid \tau)} in the denominator. The other prediction types,
#' \code{\link{simulateTrajectory}}, \code{\link{transportBJM}} and
#' \code{\link{observedLongLogLik}} do not support it yet.
#'
#' \strong{How well it works.} In simulations from a joint model in which the
#' biomarker drives the hazard (so that the backward model's
#' \eqn{f(Y \mid T)} is only an approximation), with 60% of 500 subjects
#' censored by 2-6 years, the usual fit on the events with \code{years}
#' entering linearly overestimated the 2-year risk by 20, 27 and 40% at
#' landmarks 1, 2 and 3 years, and its correlation with the true risk fell
#' to 0.68. With \code{method = "em"} the mean predicted risk was within
#' 0.3% (natural spline in \eqn{T}) to 1.4% (linear) of that of the same
#' model fit with every subject's true event time revealed, i.e. the bias
#' from censoring was gone; what remained (up to 6-9% at landmark 3, and
#' calibration slopes above 1 for less flexible forms) was the same with the
#' true event times, from the form of \eqn{f(Y \mid T)}. A flexible
#' event-time effect such as \code{splines::ns(years, knots = ...)}, safe
#' once the censored subjects are in the fit, did best; compare forms with
#' \code{fit$loglik} (higher is better, penalized by \code{fit$n_parameters}).
#' The fit took about 2 seconds, against about 35 for \code{method = "sem"}.
#'
#' In 5-fold cross-validation on \code{pbc3} (three biomarkers, death with
#' transplantation competing, landmarks 1-3 years, 3-year window, 10 random
#' splits), predicted over observed cumulative incidence of death was 1.04,
#' 1.11 and 1.18 for the usual fit, and 0.95, 1.00 and 0.99 for
#' \code{fitBJM()} with \code{I(exp(-years / 5))} (0.93-1.00 with a natural
#' spline), with the same or slightly higher AUC. With \code{years} entering
#' linearly, \code{fitBJM()} underestimated instead (0.79-0.87), and its
#' log-likelihood was 22 below that of \code{exp(-years / 5)} at the same
#' number of parameters: biomarkers seldom keep changing at the same rate
#' however far away the event is. Compare forms on \code{fit$loglik}.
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
#'   indicator, the survival covariates and the subject id (the grouping
#'   variable of \code{long_sub_random}; for recurrent events, the episode).
#' @param data_fit_all As in \code{\link{longitudinalSub}}: one data frame
#'   per biomarker (or one shared data frame), long format, for
#'   \strong{every} subject, with the event (or censoring) time in the
#'   column used in \code{long_sub_fixed}. For a censored subject, the
#'   event-time column, the event-type column and the columns named in
#'   \code{survival_variable_all} are set by the fit.
#' @param form_marginal_surv,form_conditional_cr As in
#'   \code{\link{survivalSub}}: \code{Surv(time, status) ~ covariates} and
#'   the optional event-type model. The event-time variable of
#'   \code{form_marginal_surv} must be the one used in \code{long_sub_fixed}.
#'   \code{Surv(L, R, type = "interval2") ~ covariates} for interval-censored
#'   event times, and \code{+ frailty(id)} for a gamma frailty with recurrent
#'   events (see Description).
#' @param long_sub_fixed,long_sub_random,biomarker_type As in
#'   \code{\link{longitudinalSub}} (\code{biomarker_type} for ordinal
#'   biomarkers). With a frailty in \code{form_marginal_surv},
#'   \code{frailty_score} among a biomarker's covariates shares it with the
#'   biomarker (see Description).
#' @param time_variable Name of the visit-time column.
#' @param survival_variable_all,survival_trans_function Transformed event-time
#'   columns, as in \code{\link{predictRisk}} (\code{NULL} if none).
#' @param method \code{"em"} (default) for the exact maximum-likelihood fit,
#'   \code{"sem"} for stochastic EM and multiple imputation (see Description).
#' @param event_time_cap Event times beyond it enter the sub-models at it (see
#'   Description); by default the survival sub-model's last follow-up time.
#'   \code{Inf} for no cap. A cap beyond the last follow-up (or \code{Inf})
#'   makes the fit integrate over the survival sub-model's extrapolated tail
#'   up to the cap, so the fit then depends on that extrapolation.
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
#'   to every subject, the censored included (see Description); \code{FALSE}
#'   keeps the one fit on the subjects with an event.
#' @param seed Optional integer seed for \code{method = "sem"} (the global
#'   RNG state is restored).
#' @param event_time Interval-censored event times only: the name of the
#'   event-time column used in \code{long_sub_fixed}, as in
#'   \code{\link{fitIntervalBJM}}. With right censoring it is the time of
#'   \code{form_marginal_surv}, and need not be given.
#' @param include_right_censored Interval-censored event times only; see
#'   \code{\link{fitIntervalBJM}}.
#' @param long_sub_lts For the two-part model (see Description), the
#'   long-term survivors' fixed-effects formulas: one per biomarker (a
#'   formula for a single biomarker), each with that biomarker's response,
#'   and without the event time, its columns in
#'   \code{survival_variable_all} or the event type, e.g.
#'   \code{serBilir ~ year + age + sex}. \code{NULL} (default) for the usual
#'   model.
#' @param long_sub_lts_random The long-term survivors' random-effects
#'   formulas, grouped by the same subject id; by default
#'   \code{long_sub_random}.
#'
#' @return An object of class \code{"fitBJM"} (for interval-censored event
#'   times, of class \code{c("fitIntervalBJM", "fitBJM")}; see
#'   \code{\link{fitIntervalBJM}}). \code{predict()} uses it for dynamic
#'   prediction and \code{print()} shows a short summary. With
#'   \code{method = "em"} it is a list with \code{survival_fit_all} (with
#'   competing risks, the event-type model refit in the EM),
#'   \code{long_fit_all} (the maximum-likelihood fit, whose \code{varFix} are
#'   the observed-information covariances of the fixed effects, and whose
#'   \code{em_diagnostics} holds the fit's residuals and predicted random
#'   effects, by biomarker, which \code{plot(fit$long_fit_all)} draws),
#'   \code{long_fit_all_list} and \code{survival_fit_all_list} (the same, as
#'   one-element lists), \code{loglik} (the observed-data log-likelihood: the
#'   longitudinal sub-model and, with competing risks, the event-type model),
#'   \code{n_parameters}, \code{trace} (the log-likelihood by iteration),
#'   \code{posterior} (each censored subject's posterior over its event-time
#'   cells and event types; with a frailty, also the log frailty's mean,
#'   \code{score}, and \code{variance} given each cell), \code{settings}, and
#'   \code{time_variable},
#'   \code{survival_variable_all} and \code{survival_trans_function} (for
#'   \code{predict()}). With \code{frailty_score}, \code{long_fit_all} has
#'   the element \code{frailty_link}, as from
#'   \code{longitudinalSub(frailty = )}. With \code{long_sub_lts},
#'   \code{long_fit_all$lts} is the long-term survivors' sub-model (with its
#'   own \code{varFix}), \code{posterior} has a column \code{lts} marking
#'   the long-term survivor's state, \code{lts_weight} is each subject's
#'   posterior probability of an event after \eqn{\tau} (named by id; 0 or 1
#'   when known), and \code{settings$two_part} counts the subjects known to
#'   be long-term survivors (\code{n_known_lts}), the events
#'   (\code{n_events_before}) and censored subjects
#'   (\code{n_censored_before}) before \eqn{\tau}, and the expected number
#'   of long-term survivors among the latter
#'   (\code{expected_lts_censored}). With \code{method = "sem"}, a list with
#'   \code{survival_fit_all} (with competing risks and
#'   \code{refit_event_type}, its event-type coefficients averaged over the
#'   imputations; \code{survival_fit_all_list} has one per imputation);
#'   \code{long_fit_all} (the imputations combined); \code{long_fit_all_list}
#'   (one fit per imputation); \code{pooled}
#'   (\code{\link{poolLongitudinalSub}} of the fits, when
#'   \code{n_imputations > 1}); \code{imputed_T} (and, with competing risks,
#'   \code{imputed_D}), censored subjects x imputations; \code{trace} (each
#'   iteration's fixed effects, to check the chain has settled);
#'   \code{settings}; and the three elements for \code{predict()}.
#' @references Li, W., Wang, S., Yin, Z., Astor, B. C., Yang, W., Greene,
#' T. H., and Li, L. (2026). Backward joint model for the joint dynamic
#' prediction of time-to-event and longitudinal data: basic formulation and
#' new developments. \emph{Lifetime Data Analysis}, 32(3), 46.
#' \doi{10.1007/s10985-026-09725-x}
#' @seealso \code{\link{predict.fitBJM}} for dynamic prediction;
#'   \code{\link{observedLongLogLik}} to compare fits;
#'   \code{\link{survivalSub}} and \code{\link{longitudinalSub}} to fit the
#'   sub-models one at a time; \code{\link{plot.longitudinalSub.BJM}} for
#'   \code{plot(fit$long_fit_all)}; \code{\link{fitIntervalBJM}} for the
#'   method used with interval censoring.
#' @examples
#' \donttest{
#' data(pbc3)
#' pbc3_surv <- pbc3[!duplicated(pbc3$id), ]
#' fit <- fitBJM(pbc3_surv, pbc3, Surv(years, status3) ~ age + sex,
#'               long_sub_fixed = serBilir ~ year + age + sex +
#'                 I(exp(-years / 5)) + I(year * exp(-years / 5)),
#'               long_sub_random = ~ year | id, time_variable = "year")
#' fit
#'
#' # patient 2's risk of an event within 3 years of year 3, from the history up to year 3
#' history <- pbc3[pbc3$id == 2 & pbc3$year <= 3, ]
#' predict(fit, newdata = history, prediction_time = 3, horizon = 3)
#'
#' # a natural spline in the event time instead; compare on the log-likelihood
#' fit_ns <- fitBJM(pbc3_surv, pbc3, Surv(years, status3) ~ age + sex,
#'                  long_sub_fixed = serBilir ~ year + age + sex +
#'                    splines::ns(years, knots = c(2, 5)) +
#'                    year:splines::ns(years, knots = c(2, 5)),
#'                  long_sub_random = ~ year | id, time_variable = "year")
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
#' # the two-part model: the bilirubin of a patient whose event comes after
#' # 6 years follows a sub-model of its own; it predicts up to year 6
#' fit_tp <- fitBJM(pbc3_surv, pbc3, Surv(years, status3) ~ age + sex,
#'                  long_sub_fixed = serBilir ~ year + age + sex +
#'                    I(exp(-years / 5)) + I(year * exp(-years / 5)),
#'                  long_sub_random = ~ year | id, time_variable = "year",
#'                  event_time_cap = 6, long_sub_lts = serBilir ~ year + age + sex)
#' fit_tp
#' predict(fit_tp, newdata = history, prediction_time = 3, horizon = 3)
#' }
#' @export
fitBJM <- function(data_survival, data_fit_all, form_marginal_surv,
                   long_sub_fixed, long_sub_random, time_variable,
                   form_conditional_cr = NULL,
                   survival_variable_all = NULL, survival_trans_function = NULL,
                   biomarker_type = NULL, method = c("em", "sem"), event_time_cap = NULL,
                   n_burnin = 5, n_imputations = 3, n_thin = 1, n_grid = 40,
                   baseline = c("spline", "piecewise"), df = NULL,
                   survival_fit_all = NULL, refit_event_type = TRUE, max_iter = 1000, tol = 1e-9,
                   seed = NULL, event_time = NULL, include_right_censored = FALSE,
                   long_sub_lts = NULL, long_sub_lts_random = NULL) {
  method_given <- !missing(method)
  method <- match.arg(method)
  assert_positive_integer(n_thin, "n_thin")
  assert_positive_integer(n_imputations, "n_imputations")
  assert_string(time_variable, "time_variable")

  y <- eval(form_marginal_surv[[2]], data_survival, environment(form_marginal_surv))
  if (inherits(y, "Surv") && attr(y, "type") == "interval") {
    ### interval censoring: fitIntervalBJM() does the work, with its own
    ### defaults for the stochastic EM unless they were given here
    not_used <- c(`method = "em"` = method_given && method == "em", event_time_cap = !is.null(event_time_cap),
                  biomarker_type = !is.null(biomarker_type), survival_fit_all = !is.null(survival_fit_all),
                  refit_event_type = !missing(refit_event_type), max_iter = !missing(max_iter),
                  tol = !missing(tol), long_sub_lts = !is.null(long_sub_lts),
                  long_sub_lts_random = !is.null(long_sub_lts_random))
    if (any(not_used)) {
      stop(sprintf(paste0("%s %s not apply to interval-censored event times, which fitIntervalBJM() ",
                          "imputes by stochastic EM."),
                   paste0("`", names(not_used)[not_used], "`", collapse = ", "),
                   if (sum(not_used) == 1) "does" else "do"), call. = FALSE)
    }
    if (is.null(event_time)) {
      stop(paste0("With interval-censored event times, `event_time` must name the event-time column ",
                  "used in long_sub_fixed (the event time is not observed)."), call. = FALSE)
    }
    sem_default <- function(arg, value, given) if (given) value else formals(fitIntervalBJM)[[arg]]
    return(fitIntervalBJM(data_survival, data_fit_all, form_marginal_surv, event_time,
                          long_sub_fixed, long_sub_random, time_variable,
                          survival_variable_all = survival_variable_all,
                          survival_trans_function = survival_trans_function,
                          form_conditional_cr = form_conditional_cr,
                          n_burnin = sem_default("n_burnin", n_burnin, !missing(n_burnin)),
                          n_imputations = sem_default("n_imputations", n_imputations, !missing(n_imputations)),
                          n_thin = sem_default("n_thin", n_thin, !missing(n_thin)),
                          n_grid = n_grid, baseline = baseline, df = df,
                          include_right_censored = include_right_censored, seed = seed))
  }
  if (!inherits(y, "Surv") || attr(y, "type") != "right") {
    stop(paste0("`form_marginal_surv` must be Surv(time, status) ~ ... (right-censored) or ",
                "Surv(L, R, type = \"interval2\") ~ ... (interval-censored)."), call. = FALSE)
  }
  if (!is.null(seed)) local_r_seed(seed)
  assert_survival_trans(survival_variable_all, survival_trans_function,
                        probe_value = stats::median(y[, "time"], na.rm = TRUE))
  if (inherits(long_sub_fixed, "formula")) long_sub_fixed <- list(long_sub_fixed)
  if (inherits(long_sub_random, "formula")) long_sub_random <- list(long_sub_random)
  M <- length(long_sub_fixed)
  bare_data <- is.data.frame(data_fit_all)
  if (bare_data) data_fit_all <- rep(list(data_fit_all), M)
  id <- as.character(nlme::splitFormula(long_sub_random[[1]], "|")[[2]])[2]

  if (is.null(survival_fit_all)) {
    survival_fit_all <- survivalSub(data_survival, form_marginal_surv, form_conditional_cr,
                                    baseline = baseline, df = df)
  } else {
    assert_class(survival_fit_all, "survivalSub.BJM", "survival_fit_all", "survivalSub")
    if (is_interval_censored(survival_fit_all)) {
      stop(paste0("`survival_fit_all` must be a right-censored fit; for interval censoring, leave it out ",
                  "and give `form_marginal_surv` as Surv(L, R, type = \"interval2\") ~ ..."),
           call. = FALSE)
    }
    form_conditional_cr <- survival_fit_all$form_conditional_cr
  }
  time_of_surv <- survival_time_variable(survival_fit_all)
  if (!is.null(event_time) && !identical(event_time, time_of_surv)) {
    stop(sprintf(paste0("With right censoring the event time is `%s`, the time of form_marginal_surv; ",
                        "`event_time` is only for interval-censored event times."), time_of_surv),
         call. = FALSE)
  }
  event_time <- time_of_surv
  has_cr <- length(form_conditional_cr) != 0
  event_type <- if (has_cr) all.vars(form_conditional_cr[[2]])[1] else NULL

  ### a gamma frailty in the survival sub-model (recurrent events): the EM
  ### averages a censored episode over its patient's frailty, and
  ### `frailty_score` in long_sub_fixed shares the frailty with the biomarker,
  ### as in longitudinalSub(frailty = )
  frail <- survival_fit_all$frailty
  if (!is.null(frail)) frailty_link_assert_training(frail, "The survival sub-model")
  link_uses <- vapply(long_sub_fixed, function(f) frailty_link_variable %in% all.vars(f), logical(1))
  if (any(link_uses)) {
    if (is.null(frail)) {
      stop(sprintf(paste0(
        "`%s` in long_sub_fixed is the patient's expected log frailty, which needs a gamma frailty in ",
        "form_marginal_surv, e.g. Surv(gap, event_any) ~ age + episode + frailty(id)."),
        frailty_link_variable), call. = FALSE)
    }
    link_uses <- frailty_link_uses(long_sub_fixed, long_sub_random)
    data_fit_all <- lapply(seq_len(M), function(m) {
      frailty_link_add_score(data_fit_all[[m]], if (bare_data) "data_fit_all" else sprintf("data_fit_all[[%d]]", m),
                             frail, "fitBJM()")
    })
  }
  refit_event_type <- has_cr && isTRUE(refit_event_type)
  ids <- as.character(data_survival[[id]])
  status <- y[, "status"]
  keep <- !is.na(status) & !is.na(ids)
  repeated <- unique(ids[keep][duplicated(ids[keep])])
  if (length(repeated) > 0) {
    stop(sprintf(paste0(
      "`data_survival` must have one row per subject (`%s`, the grouping variable of long_sub_random), ",
      "but %d subject(s) have more than one (e.g. %s). With recurrent events the subjects are the ",
      "episodes: group by episode, e.g. ~ time_in_episode | episode_id; frailty(id) in form_marginal_surv links a ",
      "patient's episodes."), id, length(repeated), paste(first_n(repeated, 3), collapse = ", ")),
      call. = FALSE)
  }
  event_ids <- ids[keep & status == 1]
  censored <- keep & status == 0
  bounds <- data.frame(id = ids[censored], L = y[censored, "time"], R = rep(Inf, sum(censored)),
                       stringsAsFactors = FALSE)
  if (has_cr) bounds$D <- rep(NA_real_, nrow(bounds))
  # what predict() needs besides the two sub-models
  for_predict <- list(time_variable = time_variable, survival_variable_all = survival_variable_all,
                      survival_trans_function = survival_trans_function)

  ### beyond the cap the event time enters the sub-models at the cap (see
  ### Details): by default the last follow-up, beyond which nothing in the
  ### data says how f(Y | T) or P(D | T) change with T
  tau <- if (is.null(event_time_cap)) survival_max_followup(survival_fit_all) else event_time_cap
  if (!is.numeric(tau) || length(tau) != 1 || is.na(tau) || tau <= 0) {
    stop("`event_time_cap` must be a single positive number (or Inf for no cap).", call. = FALSE)
  }
  ### the two-part model (Li et al.): beyond tau the biomarkers follow the
  ### long-term survivors' own sub-model, f(Y | T > tau), instead of the main
  ### one held at tau
  two_part <- !is.null(long_sub_lts)
  if (!two_part && !is.null(long_sub_lts_random)) {
    stop("`long_sub_lts_random` is for the two-part model: give long_sub_lts too.", call. = FALSE)
  }
  if (two_part) {
    if (method != "em") stop("The two-part model (long_sub_lts) needs method = \"em\".", call. = FALSE)
    if (!is.null(frail)) {
      stop("The two-part model (long_sub_lts) does not support a survival sub-model with a frailty.", call. = FALSE)
    }
    if (is.null(event_time_cap) || !is.finite(tau)) {
      stop(paste0("The two-part model (long_sub_lts) needs `event_time_cap`, the time tau beyond which the ",
                  "long-term survivors' sub-model describes the biomarkers: a finite time within the follow-up, ",
                  "with enough subjects followed beyond it."), call. = FALSE)
    }
    lts_formulas <- two_part_formulas(long_sub_lts, long_sub_lts_random, long_sub_fixed, long_sub_random,
                                      c(event_time, event_type, unlist(survival_variable_all)), id)
    known_lts <- keep & ((status == 1 & y[, "time"] > tau) | (status == 0 & y[, "time"] >= tau))
    if (!any(known_lts)) {
      stop(sprintf(paste0("No subject is known to be event-free at event_time_cap = %g (an event after it, or ",
                          "censored at or after it), so the long-term survivors' sub-model has no data: ",
                          "choose an earlier event_time_cap."), tau), call. = FALSE)
    }
  }
  if (method == "em") {
    M_types <- resolve_biomarker_type(biomarker_type, data_fit_all, long_sub_fixed, M)
    if (two_part && any(M_types != "continuous")) {
      stop("The two-part model (long_sub_lts) needs continuous biomarkers.", call. = FALSE)
    }
    if (any(M_types != "continuous")) {
      if (!is.null(frail)) {
        stop("A survival sub-model with a frailty needs continuous biomarkers (method = \"em\").", call. = FALSE)
      }
      message("method = \"em\" needs continuous biomarkers; using method = \"sem\" for the ordinal one(s).")
      method <- "sem"
    }
  }
  if (!is.null(frail) && method != "em") {
    stop("A survival sub-model with a frailty needs method = \"em\".", call. = FALSE)
  }
  ### the frailty score must vary enough for its coefficient to be determined
  ### (see frailty_link_flat()); the biomarkers for which it does not are fit
  ### without it
  biomarkers <- vapply(long_sub_fixed, function(f) all.vars(f)[1], character(1))
  link_units_of <- function(uses) {
    frailty_link_units(data_fit_all, long_sub_fixed, long_sub_random, uses, frail, id,
                       exclude = c(event_time, event_type, unlist(survival_variable_all)))
  }
  if (any(link_uses)) {
    flat <- frailty_link_flat(link_units_of(link_uses), frail$theta)
    if (any(flat)) {
      warning(frailty_link_flat_message(flat, biomarkers, frail$theta), call. = FALSE)
      long_sub_fixed <- frailty_link_drop(long_sub_fixed, flat)
      link_uses <- link_uses & !flat
    }
  }

  data_event <- lapply(data_fit_all, function(d) d[as.character(d[[id]]) %in% event_ids, , drop = FALSE])
  data_cens <- lapply(data_fit_all, function(d) d[as.character(d[[id]]) %in% bounds$id, , drop = FALSE])
  # the event type is set inside the conditional densities; a placeholder
  # keeps the censored rows from being dropped as incomplete before the
  # first draw
  if (has_cr) data_cens <- lapply(data_cens, function(d) { d[[event_type]] <- rep(0, nrow(d)); d })

  ### backward-time terms see u = T - s capped at tau (see
  ### capped_model_frame()). nlme::lme() sees one event-time column, so with
  ### "sem" that column carries min(T, s + tau) for a biomarker whose formula
  ### uses the event time only through the backward time (and the
  ### survival_variable_all columns, which hold min(T, tau)); one that also
  ### uses it directly keeps min(T, tau) for every term.
  sem_backward <- vapply(seq_len(M), function(m) {
    if (!is.finite(tau) || length(backward_time_variables(long_sub_fixed[[m]], event_time, time_variable)) == 0) {
      return(FALSE)
    }
    direct <- uses_event_time_directly(long_sub_fixed[[m]], event_time, time_variable) ||
      uses_event_time_directly(nlme::splitFormula(long_sub_random[[m]], "|")[[1]], event_time, time_variable)
    if (direct && method == "sem") {
      message(sprintf(paste0("Biomarker %d: its formula uses the event time both directly and through the ",
                             "backward time, so with method = \"sem\" its backward-time terms see min(T, tau) - s ",
                             "rather than min(T - s, tau); method = \"em\" caps the backward time itself."), m))
    }
    !direct
  }, logical(1))
  fill_cens <- function(T_values, D_values) {
    filled <- fill_event_time(data_cens, id, cap_event_time(T_values, tau), event_time,
                              survival_variable_all, survival_trans_function)
    for (m in which(sem_backward)) {
      T_row <- unname(T_values[as.character(filled[[m]][[id]])])
      filled[[m]][[event_time]] <- pmin(T_row, filled[[m]][[time_variable]] + tau)
    }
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
    set_event_time_cap(fit, tau, if (method == "sem") sem_backward, time_variable)
  }
  # start from the usual fit on the events; with few events it can be
  # singular, so then start from everyone, the censored placed one median
  # event time past their censoring time (jittered on retries)
  ### (in the two-part model, the events up to tau: the main sub-model's own)
  data_event_start <- if (two_part) {
    early <- ids[keep & status == 1 & y[, "time"] <= tau]
    lapply(data_fit_all, function(d) d[as.character(d[[id]]) %in% early, , drop = FALSE])
  } else data_event
  start_long_fit <- function() {
    long_fit_all <- tryCatch(fit_long(data_event_start, quiet = TRUE), error = function(e) e)
    if (inherits(long_fit_all, "error") && nrow(bounds) > 0) {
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
                             "the fit starts from everyone instead."),
                      length(unique(as.character(data_event_start[[1]][[id]]))), first_error))
    }
    if (inherits(long_fit_all, "error")) {
      stop(sprintf("longitudinalSub() failed: %s", conditionMessage(long_fit_all)), call. = FALSE)
    }
    # the censored subjects' transformed event-time columns are computed by
    # survival_trans_function: the events' columns in the data must agree
    check_survival_trans_training(long_fit_all, survival_fit_all, survival_variable_all,
                                  survival_trans_function)
    long_fit_all
  }
  long_fit_all <- start_long_fit()
  ### the long-term survivors' sub-model starts from its fit on the subjects
  ### known to be event-free at tau (Li et al.'s complete-case estimate)
  lts <- NULL
  if (two_part) {
    lts_ids <- ids[known_lts]
    data_lts <- lapply(data_fit_all, function(d) d[as.character(d[[id]]) %in% lts_ids, , drop = FALSE])
    lts_start <- tryCatch(
      withCallingHandlers(longitudinalSub(data_lts, lts_formulas$long_sub_fixed, lts_formulas$long_sub_random),
                          warning = function(w) {
                            if (grepl("Sigma_fit", conditionMessage(w))) invokeRestart("muffleWarning")
                          }),
      error = function(e) e)
    if (inherits(lts_start, "error")) {
      stop(sprintf(paste0("The long-term survivors' sub-model (long_sub_lts) could not be fit on the %d subjects ",
                          "known to be event-free at event_time_cap = %g (%s): an earlier event_time_cap leaves ",
                          "more of them, or a simpler long_sub_lts may do."),
                   sum(known_lts), tau, conditionMessage(lts_start)), call. = FALSE)
    }
    lts <- c(lts_formulas, list(start_fit = lts_start))
  }

  if (method == "em") {
    data_all <- if (has_cr) lapply(data_fit_all, function(d) { d[[event_type]][is.na(d[[event_type]])] <- 0; d })
                else data_fit_all
    ds <- data_survival[keep, , drop = FALSE]
    run_em <- function(start) {
      censored_em(ds, data_all, id, y[keep, "time"], status[keep], long_sub_fixed, long_sub_random,
                  if (has_cr) set_event_time_cap_glm(survival_fit_all, tau) else survival_fit_all,
                  event_time, event_type, refit_event_type, survival_variable_all,
                  survival_trans_function, tau, n_grid, max_iter, tol, start,
                  time_variable = time_variable, lts = lts)
    }
    em <- run_em(long_fit_all)
    ### the frailty score's error variance comes off the random intercepts;
    ### a biomarker for which that would take nearly all of it is refit
    ### without the score (see frailty_link_correct())
    while (any(link_uses)) {
      done <- frailty_link_correct(em$long_fit_all, frailty_link_em_units(link_units_of(link_uses), em$posterior),
                                   link_uses, frail, biomarkers)
      if (!any(done$unsupported)) {
        em$long_fit_all <- done$fit
        break
      }
      warning(frailty_link_unsupported_message(done$unsupported, done$beta, biomarkers, frail$theta),
              call. = FALSE)
      long_sub_fixed <- frailty_link_drop(long_sub_fixed, done$unsupported)
      link_uses <- link_uses & !done$unsupported
      em <- run_em(start_long_fit())
    }
    if (!em$converged) {
      cond_D <- kappa(em$long_fit_all$Sigma_fit, exact = TRUE)
      warning(sprintf(paste0("The EM did not converge in %d iterations (max_iter); the last fit is returned.%s"),
                      max_iter, if (cond_D > 1e4) paste0(
                        " The random-effects covariance is nearly singular (a variance near zero, or a ",
                        "correlation near +/-1), where EM is slow: a simpler long_sub_random may fit as well.") else ""),
              call. = FALSE)
    }
    out <- c(list(survival_fit_all = em$survival_fit_all, long_fit_all = em$long_fit_all,
                  long_fit_all_list = list(em$long_fit_all), survival_fit_all_list = list(em$survival_fit_all),
                  pooled = NULL, imputed_T = NULL, imputed_D = NULL, posterior = em$posterior,
                  loglik = em$loglik, n_parameters = em$n_parameters, trace = em$trace,
                  settings = list(method = "em", iterations = em$iterations, converged = em$converged,
                                  n_states = em$n_states, event_time_cap = tau,
                                  n_events = length(event_ids), n_censored = nrow(bounds),
                                  refit_event_type = refit_event_type)),
             for_predict)
    if (two_part) {
      ### each subject's posterior probability of an event after tau
      out$lts_weight <- em$lts_weight
      early_cens <- keep & status == 0 & y[, "time"] < tau
      out$settings$two_part <- list(n_known_lts = sum(known_lts),
                                    n_events_before = sum(keep & status == 1 & y[, "time"] <= tau),
                                    n_censored_before = sum(early_cens),
                                    expected_lts_censored = sum(em$lts_weight[ids[early_cens]]))
    }
    class(out) <- "fitBJM"
    return(out)
  }

  if (nrow(bounds) == 0) {
    ### nothing to impute: the fit on everyone is the maximum-likelihood fit
    long_fit_all$imputed_censored <- TRUE
    if (has_cr) survival_fit_all <- set_event_time_cap_glm(survival_fit_all, tau)
    out <- c(list(survival_fit_all = survival_fit_all, long_fit_all = long_fit_all,
                  long_fit_all_list = list(long_fit_all), survival_fit_all_list = list(survival_fit_all),
                  pooled = NULL, imputed_T = NULL, imputed_D = NULL, trace = NULL,
                  settings = list(method = "sem", n_burnin = 0, n_imputations = 1, n_thin = 1,
                                  event_time_cap = tau, n_events = length(event_ids), n_censored = 0,
                                  refit_event_type = refit_event_type)),
             for_predict)
    class(out) <- "fitBJM"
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
    ### the drawn times lie beyond the censoring times, often beyond the
    ### event-type model's cr_time_cap: capped as at prediction, they do not
    ### tilt the time effect within the follow-up
    out$glm_fit <- fit_event_type_glm(form_conditional_cr, d, event_time, survival_fit_all$cr_time_cap)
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
      "subject's conditional survival probability lies beyond the end of the integration grid (20 x the ",
      "last follow-up); without an event-time cap (event_time_cap = Inf) the imputed event times there are ",
      "set to that end. An external tail (survivalSubExternal()) can help."), tail_mass),
      call. = FALSE)
  }
  pooled <- if (n_imputations > 1) poolLongitudinalSub(long_fit_all_list)
  combined <- if (n_imputations > 1) pooled$long_fit_all else long_fit_all_list[[1]]
  combined <- set_event_time_cap(combined, tau, sem_backward, time_variable)
  combined$imputed_censored <- TRUE
  survival_fit_pooled <- pool_event_type_fit(survival_fit_all_list)
  if (refit_event_type) {
    ### the glm's own summary counts the censored subjects' drawn types as
    ### events: keep the event counts and the Rubin's-rules covariance for print()
    coefs <- vapply(survival_fit_all_list, function(f) stats::coef(f$glm_fit),
                    numeric(length(stats::coef(survival_fit_pooled$glm_fit))))
    within <- Reduce(`+`, lapply(survival_fit_all_list, function(f) stats::vcov(f$glm_fit))) / n_imputations
    between <- if (n_imputations > 1) stats::cov(t(matrix(coefs, ncol = n_imputations))) else 0
    d_events <- data_survival[[event_type]][keep & status == 1]
    survival_fit_pooled$glm_fit$refit_info <- list(
      method = "sem", vcov = within + (1 + 1 / n_imputations) * between,
      event_counts = c(sum(d_events == 0), sum(d_events == 1)))
  }
  out <- c(list(survival_fit_all = survival_fit_pooled, long_fit_all = combined,
                long_fit_all_list = long_fit_all_list, survival_fit_all_list = survival_fit_all_list,
                pooled = pooled,
                imputed_T = imputed_T, imputed_D = imputed_D, trace = do.call(rbind, trace),
                settings = list(method = "sem", n_burnin = n_burnin, n_imputations = n_imputations, n_thin = n_thin,
                                event_time_cap = tau,
                                n_events = length(event_ids), n_censored = nrow(bounds),
                                refit_event_type = refit_event_type)),
           for_predict)
  class(out) <- "fitBJM"
  out
}

#' Dynamic prediction from a fitted backward joint model
#'
#' @description The \code{predict()} method for \code{\link{fitBJM}} fits.
#' For each patient in \code{newdata} still event-free at
#' \code{prediction_time}, given their biomarker history up to that time:
#' \describe{
#'   \item{\code{type = "risk"}}{the risk of the event in
#'   \code{(prediction_time, prediction_time + horizon]}, of each event type
#'   with competing risks;}
#'   \item{\code{type = "longitudinal"}}{the predictive distribution of the
#'   biomarkers at \code{prediction_time + horizon}, given survival to then;}
#'   \item{\code{type = "event_time_distribution"}}{the predictive
#'   distribution of the event time itself: its distribution function
#'   \eqn{P(T \le s + h \mid Y, T > s)} at one or more horizons \eqn{h}
#'   (with competing risks also the cumulative incidence of each type), and
#'   its quantiles, e.g. the median time to the event and a prediction
#'   interval for it. Beyond the survival sub-model's last follow-up the
#'   distribution rests on its extrapolated baseline hazard, so upper
#'   quantiles that fall there are only as good as that tail (see
#'   \code{\link{survivalSubExternal}}).}
#'   \item{\code{type = "recurrent_count"}}{(experimental) for recurrent
#'   events, with the model fit to episodes as
#'   \code{\link{buildRecurrentEpisodes}} lays them out (event type 0 a
#'   recurrence, 1 a terminal event): the distribution of the \emph{number}
#'   of recurrences in the window, and the probability of a terminal event
#'   in it, by simulating each patient forward, episode by episode.
#'   \code{newdata} then holds each patient's open episode, and
#'   \code{prediction_time} is on the episode clock (\code{0} at the
#'   episode's start).}
#' }
#' The fit supplies the two sub-models, the visit-time variable and the
#' event-time transformations, so they need not be passed again. A fit with
#' a frailty (recurrent events) first goes through
#' \code{\link{updateFrailty}} with the earlier episodes of the patients in
#' \code{newdata}. A two-part fit (\code{fitBJM(long_sub_lts = )}) predicts
#' \code{type = "risk"} and \code{"longitudinal"}, with
#' \code{prediction_time + horizon} at most its \code{event_time_cap}. The predictions are made by \code{\link{predictRisk}},
#' \code{\link{predictLongitudinal}}, \code{\link{predictEventTime}} and
#' \code{\link{predictRecurrentCount}}, which take the sub-models directly
#' and whose pages give every option and the details of the computation.
#'
#' @param object A \code{\link{fitBJM}} fit.
#' @param newdata The patients' longitudinal history, long format: one data
#'   frame (used for every biomarker) or a list with one per biomarker, as
#'   \code{data_predict_all} in \code{\link{predictRisk}}. Rows after
#'   \code{prediction_time} are left out, with a warning. The event-time
#'   column, unknown for a patient being predicted, can be left out (or
#'   \code{NA}); a patient whose recorded event time is before
#'   \code{prediction_time} is not predicted. With
#'   \code{type = "recurrent_count"}, the rows of each patient's open episode
#'   only (for example the \code{long_data} rows of
#'   \code{buildRecurrentEpisodes()} for the patient's last episode); the
#'   patient's last row supplies the covariates of the later episodes.
#' @param prediction_time The time at which the prediction is made.
#' @param horizon Length of the window after \code{prediction_time}; with
#'   \code{type = "event_time_distribution"}, one or more such lengths.
#' @param type What to predict; see Description.
#' @param ... Options of the prediction:
#'   \describe{
#'   \item{\code{bandcount1}, \code{bandcount2}}{(\code{"risk"};
#'   \code{bandcount2} also \code{"longitudinal"}) grid points of the
#'   numerical integration over the event time, within and beyond the
#'   window. The default, \code{"auto"}, doubles them until the result is
#'   stable, with a warning if it is not; fixed numbers are faster
#'   (\code{\link{checkBandcountConvergence}} helps choose them). With
#'   \code{"recurrent_count"}, \code{bandcount2} is the event-time grid of
#'   each simulated episode, 100 points by default.}
#'   \item{\code{bio_i}}{(\code{"longitudinal"}) which biomarkers, by
#'   position; \code{NULL}, the default, for all.}
#'   \item{\code{bandcount3}}{(\code{"longitudinal"}) points of the grid of
#'   biomarker values for the predicted density; \code{"auto"} by default.}
#'   \item{\code{probs}}{(\code{"event_time_distribution"}) probabilities
#'   of the quantiles; \code{c(0.1, 0.5, 0.9)} by default.}
#'   \item{\code{n_grid}, \code{n_tail}}{(\code{"event_time_distribution"})
#'   grid cells of the event time up to the last horizon or the last
#'   follow-up (200), and beyond it (100).}
#'   \item{\code{stay_lengths}}{(\code{"recurrent_count"}) the times from a
#'   recurrence to the start of the next episode (a discharge, say),
#'   resampled with replacement; \code{0}, the default, for none.}
#'   \item{\code{n_sim}, \code{max_stages}}{(\code{"recurrent_count"}) paths
#'   simulated per patient (200), and most episodes per path (10; a warning
#'   tells when paths are still running at it).}
#'   \item{\code{next_covariates}, \code{episode_variable}}{(\code{"recurrent_count"})
#'   the covariates of the later episodes: by default the episode counter,
#'   \code{"episode"}, goes up by one per episode, up to its largest value
#'   in the data the model was fit on.}
#'   \item{\code{seed}}{(\code{"recurrent_count"}) an optional seed, leaving
#'   the caller's random number stream unchanged.}
#'   \item{\code{n_cores}}{CPU cores, used with an ordinal biomarker.}
#'   }
#' @return For \code{"risk"}, a \code{"predictRisk.BJM"} object:
#'   \code{risk_prob_1}, and with competing risks \code{risk_prob_2} (the
#'   risks of event types 0 and 1), named by patient id. For
#'   \code{"longitudinal"}, a \code{"predictLongitudinal.BJM"} object (a list
#'   of them for several biomarkers), which \code{plot()} draws; see
#'   \code{\link{predictLongitudinal}} for its elements. For
#'   \code{"event_time_distribution"}, a \code{"predictEventTime.BJM"}
#'   object: \code{cdf} (patients x horizons), with competing risks
#'   \code{cif} (one such matrix per event type, summing to \code{cdf}),
#'   and \code{quantile} (patients x \code{probs}, in absolute time). For
#'   \code{"recurrent_count"}, a \code{"predictRecurrentCount.BJM"} object:
#'   \code{summary}, one row per patient with the expected number of
#'   recurrences in the window (\code{mean_count}), the probabilities of 0,
#'   1, 2 and 3 or more, and that of a terminal event (\code{p_death}); and
#'   the simulated paths (\code{counts}, \code{died}); see
#'   \code{\link{predictRecurrentCount}}.
#' @examples
#' \donttest{
#' data(pbc3)
#' pbc3_surv <- pbc3[!duplicated(pbc3$id), ]
#' fit <- fitBJM(pbc3_surv, pbc3, Surv(years, status3) ~ age + sex,
#'               long_sub_fixed = list(serBilir ~ year + age + sex + I(exp(-years / 5)) +
#'                                       year:I(exp(-years / 5)),
#'                                     albumin ~ year + age + sex + I(exp(-years / 5))),
#'               long_sub_random = list(~ year | id, ~ year | id), time_variable = "year",
#'               form_conditional_cr = status4 ~ years + age + sex)
#'
#' # two patients' visits up to year 3; their event times are not known yet
#' history <- pbc3[pbc3$id %in% c(2, 7) & pbc3$year <= 3, c("id", "year", "age", "sex",
#'                                                          "serBilir", "albumin")]
#' predict(fit, newdata = history, prediction_time = 3, horizon = 3)
#' predict(fit, newdata = history, prediction_time = 3, horizon = 3, type = "longitudinal",
#'         bio_i = 1)
#' predict(fit, newdata = history, prediction_time = 3, horizon = c(1, 3, 5),
#'         type = "event_time_distribution")
#' }
#' @export
predict.fitBJM <- function(object, newdata, prediction_time, horizon,
                           type = c("risk", "longitudinal", "event_time_distribution", "recurrent_count"),
                           ...) {
  type <- match.arg(type)
  if (missing(newdata) || is.null(newdata)) {
    stop("`newdata` must hold the longitudinal history of the patients to predict.", call. = FALSE)
  }
  if (missing(prediction_time) || missing(horizon)) {
    stop("`prediction_time` and `horizon` are needed.", call. = FALSE)
  }
  if (is.null(object$time_variable)) {
    stop("This fit does not record its time variable; refit it with fitBJM().", call. = FALSE)
  }
  long_fit_all <- object$long_fit_all
  survival_fit_all <- object$survival_fit_all
  if (!is.null(long_fit_all$frailty_link) && type %in% c("longitudinal", "event_time_distribution")) {
    stop(sprintf(paste0(
      "The longitudinal sub-model of this fit shares the frailty (`%s` in long_sub_fixed): predict() ",
      "supports type = \"risk\" and \"recurrent_count\" for it, not \"%s\"."),
      long_fit_all$frailty_link$variable, type), call. = FALSE)
  }
  if (type %in% c("event_time_distribution", "recurrent_count")) {
    assert_not_two_part(long_fit_all, sprintf("predict(type = \"%s\")", type))
  }
  newdata <- add_unknown_outcome(newdata, survival_fit_all, length(long_fit_all$lfit))
  switch(type,
         risk = predictRisk(newdata, long_fit_all, survival_fit_all, prediction_time = prediction_time,
                            horizon = horizon, time_variable = object$time_variable,
                            survival_variable_all = object$survival_variable_all,
                            survival_trans_function = object$survival_trans_function, ...),
         longitudinal = predictLongitudinal(data_predict_all = newdata, long_fit_all = long_fit_all,
                                            survival_fit_all = survival_fit_all,
                                            prediction_time = prediction_time, horizon = horizon,
                                            time_variable = object$time_variable,
                                            survival_variable_all = object$survival_variable_all,
                                            survival_trans_function = object$survival_trans_function, ...),
         event_time_distribution = predictEventTime(newdata, long_fit_all, survival_fit_all,
                                       prediction_time = prediction_time, horizons = horizon,
                                       time_variable = object$time_variable,
                                       survival_variable_all = object$survival_variable_all,
                                       survival_trans_function = object$survival_trans_function, ...),
         recurrent_count = predictRecurrentCount(newdata, long_fit_all, survival_fit_all,
                                                 prediction_time = prediction_time, horizon = horizon,
                                                 time_variable = object$time_variable,
                                                 survival_variable_all = object$survival_variable_all,
                                                 survival_trans_function = object$survival_trans_function,
                                                 ...))
}

#' Add the outcome columns a patient being predicted does not have yet
#'
#' @description A patient being predicted has not had the event yet: an
#' absent event-time column (and, with competing risks, event-type column)
#' is added as unknown (\code{NA}). Used by \code{predict()} and, given a
#' \code{\link{fitBJM}} fit, by \code{predictPlot()} and \code{riskPlot()}.
#' @param newdata One data frame, or a list with one per biomarker.
#' @param survival_fit_all The survival sub-model.
#' @param M The number of biomarkers: a single data frame is used for each.
#' @return A list of \code{M} data frames (anything else unchanged, for the
#'   prediction function's own checks to report).
#' @keywords internal
add_unknown_outcome <- function(newdata, survival_fit_all, M) {
  if (is.data.frame(newdata)) newdata <- rep(list(newdata), M)
  if (!is.list(newdata)) return(newdata)
  unknown <- c(survival_time_variable(survival_fit_all),
               if (!is.null(survival_fit_all$glm_fit)) all.vars(survival_fit_all$form_conditional_cr[[2]])[1])
  lapply(newdata, function(d) {
    if (is.data.frame(d)) for (v in setdiff(unknown, names(d))) d[[v]] <- rep(NA_real_, nrow(d))
    d
  })
}

#' Take the sub-models and settings from a fitBJM fit
#'
#' @description \code{predictPlot()}, \code{riskPlot()},
#' \code{performancePlot()} and \code{calibrationPlot()} take a
#' \code{\link{fitBJM}} fit in place of \code{long_fit_all}. The fit then
#' supplies \code{survival_fit_all}, which must be left out, and
#' \code{time_variable}, \code{survival_variable_all} and
#' \code{survival_trans_function}, which may be left out or given as in the
#' fit.
#' @param fit A \code{fitBJM} fit.
#' @param survival_fit_all,time_variable,survival_variable_all,survival_trans_function
#'   The caller's arguments, passed on whether missing or not.
#' @param caller The calling function's name, for the error message.
#' @return A list with \code{long_fit_all}, \code{survival_fit_all},
#'   \code{time_variable}, \code{survival_variable_all} and
#'   \code{survival_trans_function}.
#' @keywords internal
fitBJM_parts <- function(fit, survival_fit_all, time_variable, survival_variable_all,
                         survival_trans_function, caller) {
  if (!missing(survival_fit_all)) {
    stop(sprintf(paste0("`long_fit_all` is a fitBJM fit, which supplies survival_fit_all: leave it out and ",
                        "name the other arguments, e.g. %s(data, fit, prediction_time = ..., horizon = ...)."),
                 caller), call. = FALSE)
  }
  if (is.null(fit$time_variable)) {
    stop("This fit does not record its time variable; refit it with fitBJM().", call. = FALSE)
  }
  parts <- list(long_fit_all = fit$long_fit_all, survival_fit_all = fit$survival_fit_all,
                time_variable = fit$time_variable, survival_variable_all = fit$survival_variable_all,
                survival_trans_function = fit$survival_trans_function)
  differs <- function(arg) sprintf("`%s` differs from the fit's; with a fitBJM fit it can be left out.", arg)
  if (!missing(time_variable) && !identical(as.character(time_variable), parts$time_variable)) {
    stop(differs("time_variable"), call. = FALSE)
  }
  if (!missing(survival_variable_all) &&
      !identical(as.character(unlist(survival_variable_all)), as.character(unlist(parts$survival_variable_all)))) {
    stop(differs("survival_variable_all"), call. = FALSE)
  }
  if (!missing(survival_trans_function) &&
      !same_trans_functions(survival_trans_function, parts$survival_trans_function)) {
    stop(differs("survival_trans_function"), call. = FALSE)
  }
  parts
}

#' Whether two lists of event-time transformations agree
#'
#' @description Compares the functions by their values over a range of
#' event times, so that the same transformations built twice (e.g. by two
#' calls of \code{survivalTrans()}) agree.
#' @param a,b Lists of functions (or \code{NULL}).
#' @return \code{TRUE} or \code{FALSE}.
#' @keywords internal
same_trans_functions <- function(a, b) {
  if (length(a) != length(b)) return(FALSE)
  probe <- c(0.1, 0.5, 1, 2, 3, 5, 8, 13, 20)
  values <- function(f) tryCatch(vapply(probe, function(x) as.numeric(f(x))[1], numeric(1)),
                                 error = function(e) NULL)
  for (k in seq_along(a)) {
    va <- values(a[[k]])
    vb <- values(b[[k]])
    if (is.null(va) || is.null(vb) || !isTRUE(all.equal(va, vb))) return(FALSE)
  }
  TRUE
}

#' Observed-data log-likelihood of the longitudinal sub-model
#'
#' @description \strong{Experimental.} Compares longitudinal sub-models
#' fitted to the same right-censored data, e.g. different forms of the
#' event-time effect in \code{long_sub_fixed}, or a fit on the subjects with
#' an event against \code{\link{fitBJM}}. A subject with an event
#' contributes \eqn{\log f(Y \mid T, D)} at the observed \eqn{T} (and event
#' type); a censored subject contributes
#' \eqn{\log \int_C^\infty \sum_d f(Y \mid t, d) P(d \mid t) \, dF(t) -
#' \log S(C)}, so the censored subjects count too. \eqn{Y} is the subject's
#' measurements: a subject without any measurement of some biomarker
#' contributes those of the others (such a subject used to be left out). The
#' factors \eqn{f(T)} and \eqn{P(D \mid T)} of the events do not involve the
#' longitudinal sub-model and are left out, so only differences between fits
#' sharing \code{survival_fit_all} are meaningful. Higher is better; the fits
#' compared should have the same number of parameters, or the difference be
#' judged with that in mind.
#'
#' @param fit A \code{"fitBJM"} object (its log-likelihood is averaged
#'   over the imputations' fits), or a list with \code{long_fit_all} and
#'   \code{survival_fit_all}.
#' @param data_survival,data_fit_all The data the fit was made on, as in
#'   \code{\link{fitBJM}}: every subject, with the observed event or
#'   censoring time.
#' @param time_variable,survival_variable_all,survival_trans_function As in
#'   \code{\link{predictRisk}}.
#' @param n_grid Grid points per censored subject.
#' @return The log-likelihood (a number).
#' @keywords internal
#' @export
observedLongLogLik <- function(fit, data_survival, data_fit_all, time_variable,
                               survival_variable_all = NULL, survival_trans_function = NULL,
                               n_grid = 40) {
  survival_fit_all <- fit$survival_fit_all
  fits <- if (inherits(fit, "fitBJM")) fit$long_fit_all_list else list(fit$long_fit_all)
  if (any(vapply(fits, is_two_part, logical(1)))) {
    stop("observedLongLogLik() does not support a two-part fit (long_sub_lts); its $loglik is the observed-data log-likelihood.",
         call. = FALSE)
  }
  assert_class(survival_fit_all, "survivalSub.BJM", "fit$survival_fit_all", "survivalSub")
  if (is_interval_censored(survival_fit_all)) {
    stop("observedLongLogLik() supports right-censored survival fits only.", call. = FALSE)
  }
  if (!is.null(survival_fit_all$frailty)) {
    stop("observedLongLogLik() does not support a survival sub-model with a frailty; a fitBJM() fit has $loglik.",
         call. = FALSE)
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
      # the biomarkers the subject has measurements of (a subject without
      # any adds 0); the covariates are read from the first data frame
      if (nrow(data_j[[1]]) == 0) next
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

#' Print a fitBJM fit
#'
#' @description A short summary of a \code{\link{fitBJM}} fit: how it was
#' fit and the longitudinal sub-model's fixed effects (with
#' \code{method = "sem"}, pooled over the imputations, with the fraction of
#' missing information).
#' @param x A \code{"fitBJM"} object.
#' @param digits Number of significant digits.
#' @param ... Not used.
#' @return \code{x}, invisibly.
#' @keywords internal
#' @export
print.fitBJM <- function(x, digits = 4, ...) {
  st <- x$settings
  if (identical(st$method, "em")) {
    cat("\nBackward joint model (fitBJM, exact EM)\n\n")
    ### (in the two-part model, the long-term survivors' sub-model takes over
    ### beyond the cap instead; see below)
    cat(sprintf("  %d subjects with an event, %d censored%s\n", st$n_events, st$n_censored,
                if (is.null(st$two_part)) sprintf("; event time held constant beyond %g", signif(st$event_time_cap, 4))
                else ""))
    cat(sprintf("  EM %s after %d iterations; observed-data log-likelihood %.2f (%d parameters)\n",
                if (isTRUE(st$converged)) "converged" else "did NOT converge", st$iterations,
                x$loglik, as.integer(x$n_parameters)))
    frail <- x$survival_fit_all$frailty
    if (!is.null(frail)) {
      link <- x$long_fit_all$frailty_link
      cat(sprintf("  Gamma frailty by `%s` in the survival sub-model, variance %s%s\n", frail$variable,
                  format(signif(frail$theta, 3)),
                  if (is.null(link)) "" else sprintf("; shared with the biomarker through `%s`", link$variable)))
      if (!is.null(frail$posterior)) {
        cat(sprintf("  Earlier episodes attached by updateFrailty() for %d patient(s)\n", nrow(frail$posterior)))
      }
    }
    tp <- st$two_part
    if (!is.null(tp)) {
      cat(sprintf(paste0("  Two-part model: after %g the biomarkers follow the long-term survivors' sub-model ",
                         "(%d subjects known to be event-free at %g; of the %d censored before it, %.1f expected ",
                         "to be)\n"),
                  signif(st$event_time_cap, 4), as.integer(tp$n_known_lts), signif(st$event_time_cap, 4),
                  as.integer(tp$n_censored_before), tp$expected_lts_censored))
    }
    cat(sprintf("\nLongitudinal sub-model%s, fixed effects (maximum likelihood):\n",
                if (is.null(tp)) "" else sprintf(" for events up to %g", signif(st$event_time_cap, 4))))
    for (k in seq_along(x$long_fit_all$lfit)) {
      est <- marker_estimates(x$long_fit_all$lfit[[k]])
      cat(sprintf("\n  [%d] %s\n", k, as.character(formula(x$long_fit_all$lfit[[k]])[[2]])))
      print(signif(cbind(estimate = est$estimate, std_error = est$std_error), digits))
    }
    if (!is.null(tp)) {
      cat(sprintf("\nLong-term survivors' sub-model (events after %g), fixed effects (maximum likelihood):\n",
                  signif(st$event_time_cap, 4)))
      for (k in seq_along(x$long_fit_all$lts$lfit)) {
        est <- marker_estimates(x$long_fit_all$lts$lfit[[k]])
        cat(sprintf("\n  [%d] %s\n", k, as.character(formula(x$long_fit_all$lts$lfit[[k]])[[2]])))
        print(signif(cbind(estimate = est$estimate, std_error = est$std_error), digits))
      }
    }
    if (!is.null(x$survival_fit_all$glm_fit)) {
      cat("\nEvent-type model:\n")
      print(signif(stats::coef(x$survival_fit_all$glm_fit), digits))
    }
    cat("\npredict(x, newdata, prediction_time, horizon) makes dynamic predictions",
        if (!is.null(frail)) "; updateFrailty(x, earlier_episodes) first attaches the patients' earlier episodes",
        if (!is.null(tp)) sprintf(" up to %g (prediction_time + horizon)", signif(st$event_time_cap, 4)),
        ".\n", sep = "")
    return(invisible(x))
  }
  cat("\nBackward joint model with imputed censored event times (fitBJM, stochastic EM)\n\n")
  if (identical(st$n_censored, 0)) {
    cat(sprintf("  %d subjects, all with an event: nothing to impute\n", st$n_events))
  } else {
    cat(sprintf("  %d subjects with an event, %d censored with T imputed; %d imputation(s) after %d burn-in iterations, keeping %s\n",
                st$n_events, st$n_censored, st$n_imputations, st$n_burnin,
                if (st$n_thin == 1) "every iteration" else sprintf("one in every %d iterations", st$n_thin)))
  }
  if (!is.null(x$pooled)) {
    cat("\nLongitudinal sub-model, pooled over the imputations (Rubin's rules):\n")
    for (k in seq_along(x$pooled$pooled)) {
      tab <- x$pooled$pooled[[k]][, c("estimate", "std_error", "fmi")]
      cat(sprintf("\n  [%d] %s\n", k, names(x$pooled$pooled)[k]))
      print(signif(as.matrix(tab), digits))
    }
  } else {
    cat(sprintf("\nLongitudinal sub-model (%s), fixed effects:\n",
                if (identical(st$n_censored, 0)) "one fit" else "one imputation"))
    for (k in seq_along(x$long_fit_all$lfit)) print(signif(marker_estimates(x$long_fit_all$lfit[[k]])$estimate, digits))
  }
  cat("\npredict(x, newdata, prediction_time, horizon) makes dynamic predictions",
      if (!is.null(x$trace)) "; x$trace shows whether the chain has settled", ".\n", sep = "")
  invisible(x)
}

#' Record an event-time cap on fitted sub-models
#' @description See \code{cap_event_time()}.
#' @param long_fit_all A \code{longitudinalSub()} fit.
#' @param survival_fit_all A \code{survivalSub()} fit.
#' @param tau The cap (nothing is recorded when it is infinite).
#' @param backward For each biomarker, whether its backward-time terms see
#'   the backward time capped at \code{tau} (see
#'   \code{capped_model_frame()}); \code{NULL} for none.
#' @param time_variable The measurement-time variable.
#' @return The fit, with the cap recorded.
#' @keywords internal
set_event_time_cap <- function(long_fit_all, tau, backward = NULL, time_variable = NULL) {
  if (!is.finite(tau)) return(long_fit_all)
  for (m in seq_along(long_fit_all$lfit)) {
    long_fit_all$lfit[[m]]$event_time_cap <- tau
    long_fit_all$lfit[[m]]$event_time_cap_backward <- if (isTRUE(backward[m])) time_variable
  }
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
#' \code{\link{fitBJM}}). Warns once per session; set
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
#' no more subjects than the survival fit has events while at least 30% of
#' the survival subjects are censored, it was most likely fit on the
#' subjects with an event only, and risks can be overestimated (see
#' \code{\link{fitBJM}}). Warns once per session; set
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
      "fitBJM() fits it to every subject, the censored included. (Shown once per session; ",
      "options(BJM.check_complete_case = FALSE) turns it off.)"),
      n_long, n_event, 100 * (n - n_event) / n, n), call. = FALSE)
  }
  invisible()
}
