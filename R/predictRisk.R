#' Dynamic prediction function for future event risk
#'
#' @description
#' Combines a fitted longitudinal sub-model (\code{\link{longitudinalSub}})
#' and survival sub-model (\code{\link{survivalSub}}) into a backward joint
#' model prediction: for each at-risk subject at \code{prediction_time}, the
#' subject's observed longitudinal history up to that time is used to update
#' their individual random effects (empirical Bayes), which are then
#' integrated against the survival sub-model's hazard to give the predicted
#' probability of experiencing the event within
#' \code{(prediction_time, prediction_time + horizon]}, conditional on being
#' event-free at \code{prediction_time}. The numerator (event within the
#' window) is evaluated on a grid over the window whose resolution is
#' controlled by \code{bandcount1}; the denominator (survival to
#' \code{prediction_time}, used for normalization) is that same window
#' integral plus the integral beyond the window, evaluated on a grid
#' controlled by \code{bandcount2}; see Details.
#'
#' The prediction is conditional on the longitudinal history observed up to
#' \code{prediction_time}: rows of \code{data_predict_all} whose
#' \code{time_variable} is later than \code{prediction_time} are dropped,
#' with a warning, before predicting.
#'
#' A patient with no biomarker measurement up to \code{prediction_time}
#' (rows whose biomarker values are all \code{NA}, or only rows after
#' \code{prediction_time}, e.g. a \code{prediction_time} before the first
#' visit) has no history to condition on. The longitudinal factor
#' \eqn{f(Y \mid T)} of the model is then 1, and the patient's risk is that
#' of the survival sub-model alone, given the covariates in their earliest
#' row; a warning names these patients. The other patients' predictions do
#' not change. A patient with measurements of some biomarkers but none of
#' another is still not predicted (\code{NA}, with a warning).
#'
#' @param data_predict_all This involves a collection of \code{data.frame} objects for 
#' dynamic prediction, each corresponding to a distinct longitudinal outcome. 
#' These data frames should contain the variables specified in \code{long_sub_fixed} 
#' and \code{long_sub_random}. Utilizing a list structure 
#' allows for the incorporation of multiple longitudinal outcomes, 
#' each potentially following different measurement protocols. 
#' In instances where all longitudinal outcomes are recorded at identical
#' time points across patients, a singular \code{data.frame} object may
#' be used in a \code{list}. Alternatively, a single bare \code{data.frame}
#' (not wrapped in a list) may be supplied directly; it is then reused for
#' every longitudinal outcome. It is presumed that each data frame is
#' structured in a long format.
#'
#' @param long_fit_all Outputs from the model fitting process using the \code{nlme} package,
#' encompassing the results and parameters obtained from the analysis.
#' @param survival_fit_all Results and parameters generated from the model fitting 
#' procedure, utilizing the \code{coxph} function. These outputs include the comprehensive
#' findings and variables derived from the analysis.
#' @param prediction_time Time used to make the prediction.
#' @param horizon Prediction horizon: the length of the window after
#' \code{prediction_time}, \code{>= 0}.
#' @param time_variable The name of time variable in linear mixed model.
#' @param survival_variable_all The name of the transformed time-to-event outcomes variable.
#' The longitudinal sub-model must use the event time, directly or through one
#' of these transformations.
#' @param survival_trans_function The transformation function used for time-to-event outcomes,
#' in the order of \code{survival_variable_all}. They are checked against the
#' columns the longitudinal sub-model was fit on, and a mismatch (e.g. two
#' functions in the wrong order) is an error. \code{\link{survivalTrans}}
#' builds distances from fixed cut points.
#' @param bandcount1 The number of grid points spanning the prediction window,
#' from \code{prediction_time} to \code{prediction_time + horizon} (the
#' numerator of the risk probability). Larger values give a more accurate but
#' slower estimate. Defaults to \code{"auto"} (see Details).
#' @param bandcount2 The number of grid points spanning
#' \code{[prediction_time + horizon, upper_bound]}, where \code{upper_bound}
#' is set internally as the earliest time by which every at-risk patient's
#' model-based probability of still being event-free (given event-free at
#' \code{prediction_time + horizon}) has dropped below \code{1e-4}; this
#' approximates integrating out to infinity for the part of the denominator
#' beyond the prediction window. A wider follow-up range
#' needs a larger \code{bandcount2} to keep the grid spacing comparable.
#' Defaults to \code{"auto"} (see Details).
#'
#' @details
#' There is no universal correct value for \code{bandcount1}/\code{bandcount2}:
#' as a practical check, double both and confirm the resulting risk
#' probabilities barely change; if they do, keep doubling. By default
#' (\code{bandcount1 = "auto"}, \code{bandcount2 = "auto"}), this doubling
#' check is done for you: starting from small built-in values, both are
#' doubled together, and the result is compared to the previous round,
#' until the largest relative change in the risk probabilities drops below
#' 1%, or 2 doublings have been tried (so at most 3 calls' worth of work).
#' If it still has not converged by then, a warning reports this and the
#' result at the largest value tried is returned anyway (not an error), so
#' this never silently loops for an unbounded amount of time. Pass an
#' explicit number for either argument to skip auto-tuning it and use a
#' fixed value instead (as in previous package versions), or call
#' \code{\link{checkBandcountConvergence}()} directly for more control over the
#' tolerance and doubling count. See also \code{vignette("BJM-intro",
#' package = "BJM")} for a worked example.
#'
#' The denominator integrates over every event time after
#' \code{prediction_time}, including times beyond the last follow-up time
#' in the data \code{survivalSub()} was fit on. There, the baseline
#' cumulative hazard is extrapolated linearly (a constant hazard), and the
#' longitudinal sub-model's mean is evaluated at event times it was never
#' fit on. When much of an at-risk patient's survival probability lies
#' beyond the last follow-up time (e.g. a prediction late in follow-up),
#' the prediction depends on this extrapolation; in \code{pbc3} it moved
#' the risks checked by less than one percentage point.
#'
#' For a fit with an ordinal biomarker, a patient's ordinal measurements
#' contribute the probability of their observed categories. With one or two
#' ordinal random effects (e.g. one ordinal biomarker with a random
#' intercept, or with a random intercept and slope) it is computed by
#' Gauss-Hermite quadrature, with an error below the fourth significant
#' digit and no randomness; with more, by Monte Carlo
#' (\code{mvtnorm::pmvnorm()}), with an error around the fourth significant
#' digit. Each patient's Monte Carlo draws use a fixed
#' seed derived from the patient's id, so the results are the same on every
#' run and for any \code{n_cores}, without \code{set.seed()}, and the
#' caller's random-number state is left unchanged.
#'
#' A missing biomarker value leaves that measurement out, and the rest of the
#' visit is used. A patient with no measurement at all of some biomarker up
#' to \code{prediction_time} is predicted from the biomarkers they have:
#' given the event time, their measurements and the unmeasured biomarker's
#' random effects are jointly normal, so those random effects integrate out
#' exactly, and the prediction is that of the measured biomarkers' part of
#' the model (their mixed models and their block of \code{Sigma_fit}). A
#' patient without any measurement is predicted from the survival sub-model
#' alone, given their covariates, with a warning.
#' 
#' @param n_cores Number of CPU cores. With an ordinal biomarker the
#' prediction's cost is per patient, and the patients are spread over
#' \code{n_cores} cores with \code{parallel::mclapply()}; this is only
#' parallel on Unix-like systems (Linux, macOS), and runs serially on
#' Windows. The result is exactly the same for any \code{n_cores}. With
#' continuous biomarkers only, predictions are fast and \code{n_cores} has
#' no effect. Defaults to \code{1}.
#' @return An object of class \code{"predictRisk.BJM"}, a named list with elements:
#' \describe{
#'   \item{risk_prob_1}{A vector of dynamically predicted probabilities, one per at-risk
#'   patient, of experiencing the (first) event within the prediction horizon, named by
#'   patient id. All \code{0} when \code{horizon = 0}.}
#'   \item{risk_prob_2}{When \code{survival_fit_all} was fit with competing risks, a vector
#'   of dynamically predicted probabilities, one per at-risk patient, of experiencing the
#'   competing event within the prediction horizon, named by patient id (all \code{0} when
#'   \code{horizon = 0}). \code{NULL} when there is no competing risk.}
#'   \item{prob_undetected_1, prob_undetected_2}{Only for an interval-censored
#'   \code{survival_fit_all} (see below): the probability that the (first /
#'   competing) event already happened between the patient's last visit and
#'   \code{prediction_time}, undetected. \code{prob_undetected_2} is
#'   \code{NULL} without competing risks.}
#' }
#' \strong{Interval-censored fits.} An event is then only detected at a visit,
#' so at \code{prediction_time} \eqn{s} a patient is known to be event-free
#' only up to their last visit \eqn{V} (the time of their last measurement
#' up to \eqn{s}). \code{risk_prob_1} is then
#' \eqn{P(s < T \le s + horizon \mid T > V, history)} and
#' \code{prob_undetected_1} is \eqn{P(V < T \le s \mid T > V, history)} (with
#' competing risks, each \code{_1}/\code{_2} value is that probability jointly
#' with the event type); with
#' \eqn{V = s} they reduce to the usual conditioning on \eqn{T > s}.
#' Only patients still at risk at \code{prediction_time} are predicted: a patient whose
#' recorded survival time is before \code{prediction_time} is left out (one with a missing
#' survival time is kept). The names show which patients each value belongs to.
#' The numerical integration grids are shared by all patients predicted in one
#' call, so a patient's value can differ slightly (within the grid's
#' discretization error, which shrinks as \code{bandcount1}/\code{bandcount2}
#' grow) depending on which other patients are predicted alongside it.
#'
#' @examples 
#' 
#' \donttest{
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
#' long_sub_fixed = list(
#'   "long1" = serBilir ~ year + age + sex +  (years) + (years) * year,  
#'   "long2" = prothrombin ~ year + age + sex + (years) + (years) * year,  
#'   "long3" = albumin ~ year + age + age * year + sex + (years) + (years) * year,  
#'   "long4" = alkaline ~ year + age + sex + (years) + (years) * year, 
#'   "long5" = SGOT ~ year + age + sex + (years) + (years) * year, 
#'   "long6" = platelets ~ year + age + sex + (years)  + (years) * year)
#' 
#' long_sub_random =list(
#'   "long1" =  ~ year| id,   
#'   "long2" =  ~ year| id,    
#'   "long3" =  ~ year| id,    
#'   "long4" =  ~ year| id,    
#'   "long5" =  ~ year| id,    
#'   "long6" =  ~ year| id)
#' 
#' survival_variable_all = list(
#'   "Tyears1",  "Tyears2", "Tyears3", "Tyears4"
#' )
#' 
#' survival_trans_function = list(
#'   fun1 = function(x){abs(x - 1)}, 
#'   fun2 = function(x){abs(x - 3)}, 
#'   fun3 = function(x){abs(x - 5)}, 
#'   fun4 = function(x){abs(x - 7)}
#' )
#' 
#' # Complete case analysis
#' data_fit_all = list()
#' for(i in seq_len(length(long_sub_fixed))){
#'   data_fit_all[[i]] = pbc3[pbc3$status3 == 1, ]
#' }
#' 
#' # fitting longitudinal submodel
#' long_fit_all = longitudinalSub(data_fit_all, long_sub_fixed, long_sub_random)
#' 
#' i_PID = 2
#' data.raw.predict.1 = pbc3[pbc3$id == i_PID, ]
#' 
#' data_predict_all = list()
#' for(i in seq_len(length(long_sub_fixed))){
#'   data_predict_all[[i]] = data.raw.predict.1[data.raw.predict.1$year <= 3,]
#' }
#' 
#' # predict risk probability
#' risk.prob = predictRisk(data_predict_all, long_fit_all, survival_fit_all,
#'                               prediction_time = 3,
#'                               horizon = 3, time_variable = "year",
#'                               survival_variable_all, survival_trans_function,
#'                               bandcount1 = 10, bandcount2 = 10)
#'
#' # poly() in its default orthogonal mode, splines::ns()/bs(), and factor()
#' # in a continuous biomarker's long_sub_fixed produce correct dynamic
#' # predictions (see ?longitudinalSub) -- including
#' # when a patient has only a single longitudinal observation to condition
#' # on -- because the basis/contrasts fit on the full training data are
#' # cached (via each biomarker's terms object and long_fit_all$xlevels) and
#' # reused here at prediction time, instead of being recomputed from that
#' # patient's small per-prediction-time slice:
#' long_sub_fixed_nonlinear = list(
#'   "long1" = serBilir ~ poly(year, 2) + age + sex + years,
#'   "long2" = albumin ~ year + age + sex + years)
#' long_sub_random_nonlinear = list("long1" = ~ year | id, "long2" = ~ year | id)
#' long_fit_nonlinear = longitudinalSub(pbc3[pbc3$status3 == 1, ],
#'                                      long_sub_fixed_nonlinear,
#'                                      long_sub_random_nonlinear)
#'
#' data_predict_normal = data.raw.predict.1[data.raw.predict.1$year <= 3, ]
#' data_predict_sparse = data.raw.predict.1[1, ]
#'
#' risk.prob.normal = predictRisk(data_predict_normal, long_fit_nonlinear,
#'                                      survival_fit_all, prediction_time = 3,
#'                                      horizon = 3, time_variable = "year",
#'                                      survival_variable_all, survival_trans_function,
#'                                      bandcount1 = 10, bandcount2 = 10)
#' risk.prob.sparse = predictRisk(data_predict_sparse, long_fit_nonlinear,
#'                                      survival_fit_all, prediction_time = 3,
#'                                      horizon = 3, time_variable = "year",
#'                                      survival_variable_all, survival_trans_function,
#'                                      bandcount1 = 10, bandcount2 = 10)
#' # both give a sane, non-degenerate risk_prob_1 (not 0, no error)
#' risk.prob.normal$risk_prob_1
#' risk.prob.sparse$risk_prob_1
#'
#' }
#'
#' @keywords internal
#' @export
predictRisk = function(data_predict_all, long_fit_all, survival_fit_all,
                             prediction_time, horizon, time_variable,
                             survival_variable_all, survival_trans_function,
                             bandcount1 = "auto", bandcount2 = "auto", n_cores = 1){

  assert_class(long_fit_all, "longitudinalSub.BJM", "long_fit_all", "longitudinalSub")
  assert_positive_integer(n_cores, "n_cores")
  assert_class(survival_fit_all, "survivalSub.BJM", "survival_fit_all", "survivalSub")
  assert_data_list(data_predict_all, "data_predict_all", length(long_fit_all$lfit), allow_bare_df = TRUE)
  if (!is.list(data_predict_all) || is.data.frame(data_predict_all)) {
    data_predict_all <- rep(list(data_predict_all), each = length(long_fit_all$lfit))
  }
  ### a longitudinal sub-model sharing the survival sub-model's frailty
  ### (longitudinalSub(frailty = )): check the pair, and set the frailty
  ### score's column, which the prediction integrates over instead
  data_predict_all <- frailty_link_prepare(data_predict_all, long_fit_all, survival_fit_all)
  assert_scalar_numeric(prediction_time, "prediction_time")
  assert_scalar_numeric(horizon, "horizon")
  if (horizon < 0) {
    stop(sprintf("`horizon` must be >= 0 (the length of the window after prediction_time), not %g.", horizon),
         call. = FALSE)
  }
  assert_string(time_variable, "time_variable")
  assert_bandcount(bandcount1, "bandcount1")
  assert_bandcount(bandcount2, "bandcount2")
  assert_survival_trans(survival_variable_all, survival_trans_function, probe_value = prediction_time)
  check_survival_trans_training(long_fit_all, survival_fit_all, survival_variable_all,
                                survival_trans_function)
  check_complete_case_fit(long_fit_all, survival_fit_all)
  check_beyond_followup(survival_fit_all, prediction_time + horizon)
  # also keeps one row per patient without any measurement up to
  # prediction_time, who is predicted from the survival sub-model alone (see
  # prepare_risk_data())
  data_predict_all <- prepare_risk_data(data_predict_all, long_fit_all, survival_fit_all,
                                        prediction_time, time_variable, survival_variable_all)

  # bandcount1/bandcount2 = "auto" (the default): resolve them by doubling
  # from their built-in starting values until the returned risk
  # probabilities stabilize (see auto_tune_bandcount()), instead of
  # requiring the caller to pick a value. `call_args` is captured here,
  # right after validation and before any other local variables exist
  # (other than `call_args` itself), so it is exactly this call's
  # (possibly-defaulted) arguments -- `auto_names` is deliberately computed
  # afterwards so it is not swept up into `call_args` too.
  call_args <- as.list(environment())
  auto_names <- c("bandcount1", "bandcount2")[c(identical(bandcount1, "auto"), identical(bandcount2, "auto"))]
  if (length(auto_names) > 0) {
    return(auto_tune_bandcount(predictRisk, call_args, auto_names)$result)
  }
  ### read by patient_lapply() in the copula density functions
  old_options <- options(BJM.n_cores = n_cores)
  on.exit(options(old_options), add = TRUE)

  survival_variable = survival_time_variable(survival_fit_all) #survival_variable = "fuyrs"
  for (i in seq_along(data_predict_all)) {
    assert_vars_in_data(time_variable, data_predict_all[[i]],
                         "time_variable", sprintf("data_predict_all[[%d]]", i))
    assert_vars_in_data(survival_variable, data_predict_all[[i]],
                         "the survival-time variable used to fit survival_fit_all",
                         sprintf("data_predict_all[[%d]]", i))
  }

  ### patients without any measurement up to prediction_time: f(Y | T) = 1,
  ### so the code below, run on them with conditionalYT_none()/
  ### conditionalYDT_none(), gives the survival sub-model's risk. They are
  ### predicted separately, so the other patients' integration grids, and
  ### hence their predictions, are exactly as without them.
  id <- as.character(nlme::splitFormula(long_fit_all$long_sub_random[[1]], "|")[[2]])[2]
  patient_order <- unique(unlist(lapply(data_predict_all, function(d) as.character(d[[id]]))))
  parts <- split_no_measurement(data_predict_all, long_fit_all, outcome_variables(survival_fit_all),
                                survival_variable_all)
  data_predict_all <- parts$measured
  data_no_measurement <- parts$no_measurement

  ## at risk sample
  data_predict_all = subset_at_risk(data_predict_all, survival_variable, prediction_time,
                                    allow_empty = !is.null(data_no_measurement))
  patient_ids <- prediction_patient_ids(data_predict_all, long_fit_all)
  if (!is.null(data_no_measurement)) {
    data_no_measurement = subset_at_risk(data_no_measurement, survival_variable, prediction_time,
                                         allow_empty = length(patient_ids) > 0)
    if (nrow(data_no_measurement[[1]]) == 0) data_no_measurement <- NULL
  }
  has_cr <- length(survival_fit_all$form_conditional_cr) != 0

  #### handle horizon = 0 edge case: probability of event in zero-length window is 0
  #### (interval-censored fits go through the general code below, which also
  #### returns prob_undetected_*, the mass before prediction_time; the window
  #### itself then has zero width, so the risk is still 0)
  if(horizon == 0 && !is_interval_censored(survival_fit_all)){
    all_ids <- c(patient_ids, prediction_patient_ids(data_no_measurement, long_fit_all))
    if (!is.null(data_no_measurement)) all_ids <- intersect(patient_order, all_ids)
    zeros <- stats::setNames(rep(0, length(all_ids)), all_ids)
    out <- list(risk_prob_1 = zeros, risk_prob_2 = if (has_cr) zeros else NULL)
    class(out) <- "predictRisk.BJM"
    return(out)
  }

  ### Mixed continuous/ordinal (Gaussian-copula) fits -- see
  ### longitudinalSubCopula() -- need conditionalYTCopula()/
  ### conditionalYDTCopula() instead of conditionalYT()/conditionalYDT(),
  ### since the latter assume every biomarker is continuous (an exact
  ### Gaussian density evaluated at the observed value). All-continuous
  ### fits never set long_fit_all$biomarker_type at all (see
  ### longitudinalSubGaussian()), so this dispatch is a strict no-op for
  ### every fit that predates the copula extension.
  use_copula <- !is.null(long_fit_all$biomarker_type) && any(long_fit_all$biomarker_type == "ordinal")
  conditionalYT_fun <- if (use_copula) conditionalYTCopula else conditionalYT
  conditionalYDT_fun <- if (use_copula) conditionalYDTCopula else conditionalYDT

  ### the risk of the patients in data_predict_all, using the given
  ### longitudinal log densities
  risk_for <- function(data_predict_all, conditionalYT_fun, conditionalYDT_fun, linked = FALSE) {
    patient_ids <- prediction_patient_ids(data_predict_all, long_fit_all)

    ### the denominator is the window (prediction_time, prediction_time +
    ### horizon] -- the numerator itself -- plus the tail beyond it, so the tail
    ### grid starts at the end of the window. The denominator used to be one
    ### integral over (prediction_time, upper_bound] on its own grid, which
    ### discretized the window differently from the numerator: near a large
    ### jump of the step-function baseline hazard (e.g. a late event with few
    ### subjects at risk) the two disagreed by several percent, and the risk
    ### came out above 1 and was cut to exactly 1.
    surv_setup <- conditional_survival_setup(data_predict_all, long_fit_all, survival_fit_all)
    upper_bound = integration_upper_bound(data_predict_all, long_fit_all, survival_fit_all,
                                          prediction_time + horizon, setup = surv_setup)

    #### time frame used to do the integral
    ### bandcount1 intervals tiling exactly (prediction_time, prediction_time +
    ### horizon]. The previous grid's edges ran
    ### from half an interval before prediction_time to half an interval after
    ### the horizon, so the window it integrated over was horizon + 1 interval
    ### long, inflating the risk by roughly 1 / bandcount1 (about 10% at
    ### bandcount1 = 10) -- the main reason "auto" bandcount tuning kept
    ### reporting non-convergence.
    predict.time.horizon.1 = seq(prediction_time, prediction_time + horizon, length.out = bandcount1 + 1)
    ### each evaluated at its mean event time (see cell_centers())
    predict.time.horizon = cell_centers(data_predict_all, long_fit_all, survival_fit_all, predict.time.horizon.1,
                                        setup = surv_setup)

    infinity_grid <- prepare_infinity_grid(data_predict_all, long_fit_all, survival_fit_all,
                                            prediction_time + horizon, upper_bound, bandcount2,
                                            setup = surv_setup)
    predict.time.infinity = infinity_grid$predict.time.infinity
    S_T_all_infinity = infinity_grid$S_T_all_infinity

    ### a longitudinal sub-model sharing the frailty: the posterior of the
    ### event time integrates over the frailty jointly with the biomarkers
    ### (see linked_risk()), on the same grids
    if (linked) {
      return(linked_risk(data_predict_all, long_fit_all, survival_fit_all, predict.time.horizon.1,
                         infinity_grid$predict.time.infinity.1, survival_variable, time_variable,
                         survival_variable_all, survival_trans_function,
                         points = c(predict.time.horizon, predict.time.infinity)))
    }

    risk.prob.0 = risk.prob.1 = NULL
    ### marginal probability T
    S_T_all_predict = marginalT(data_predict_all, long_fit_all, survival_fit_all, l_i = predict.time.horizon.1)

    #conditional probability D|T, survival_fit_all$form_conditional_cr == form_conditional_cr
    #with competing risk
    if(length(survival_fit_all$form_conditional_cr) != 0){
      #conditional probability D|T
      D_T_all_predict = conditionalDT(data_predict_all, long_fit_all, survival_fit_all,
                                      l_i = predict.time.horizon)
      D_T_all_infinity = conditionalDT(data_predict_all, long_fit_all, survival_fit_all,
                                       l_i = predict.time.infinity)
      #conditional probability Y|D,T
      f_y_D_all_predict = conditionalYDT_fun(data_predict_all, long_fit_all, survival_fit_all,
                                         l_i = predict.time.horizon, survival_variable,
                                         time_variable, survival_variable_all,
                                         survival_trans_function)
      f_y_D_all_infinity = conditionalYDT_fun(data_predict_all, long_fit_all, survival_fit_all,
                                          l_i = predict.time.infinity, survival_variable,
                                          time_variable, survival_variable_all,
                                          survival_trans_function)
      ### the conditional densities are log densities: shift each patient's
      ### by that patient's largest value before exponentiating, so they
      ### neither underflow to 0 nor overflow (the shift cancels in the ratio)
      ### interval-censored fits: also (last visit, prediction_time], per event
      ### type (see the no-competing-risk branch below; NULL for right-censored)
      gap = interval_gap_grid(data_predict_all, long_fit_all, survival_fit_all,
                              prediction_time, time_variable, bandcount1)
      if (is.null(gap)) {
        shift = patient_log_shift(f_y_D_all_predict[[1]], f_y_D_all_predict[[2]],
                                  f_y_D_all_infinity[[1]], f_y_D_all_infinity[[2]])
        T.surv.predict.0 = t(exp_shifted(f_y_D_all_predict[[1]], shift) * D_T_all_predict[[1]] * S_T_all_predict)
        T.surv.infinity.0 = t(exp_shifted(f_y_D_all_infinity[[1]], shift) * D_T_all_infinity[[1]] * S_T_all_infinity)
        T.surv.predict.1 = t(exp_shifted(f_y_D_all_predict[[2]], shift) * D_T_all_predict[[2]] * S_T_all_predict)
        T.surv.infinity.1 = t(exp_shifted(f_y_D_all_infinity[[2]], shift) * D_T_all_infinity[[2]] * S_T_all_infinity)

        denominator = rowSums(T.surv.predict.0 + T.surv.predict.1) + rowSums(T.surv.infinity.0 + T.surv.infinity.1)
        risk.prob.0 = clamp_risk_prob(rowSums(T.surv.predict.0), denominator)
        risk.prob.1 = clamp_risk_prob(rowSums(T.surv.predict.1), denominator)
        if (is_interval_censored(survival_fit_all)) {
          prob.undetected.0 = prob.undetected.1 = rep(0, length(risk.prob.0))
        }
      } else {
        D_T_gap = gap$eval(function(d, l) conditionalDT(d, long_fit_all, survival_fit_all, l_i = l), fill = 0)
        f_y_gap = gap$eval(function(d, l) conditionalYDT_fun(d, long_fit_all, survival_fit_all, l_i = l,
                                                             survival_variable, time_variable,
                                                             survival_variable_all, survival_trans_function))
        shift = patient_log_shift(f_y_D_all_predict[[1]], f_y_D_all_predict[[2]],
                                  f_y_D_all_infinity[[1]], f_y_D_all_infinity[[2]], f_y_gap[[1]], f_y_gap[[2]])
        T.surv.predict.0 = t(exp_shifted(f_y_D_all_predict[[1]], shift) * D_T_all_predict[[1]] * S_T_all_predict)
        T.surv.infinity.0 = t(exp_shifted(f_y_D_all_infinity[[1]], shift) * D_T_all_infinity[[1]] * S_T_all_infinity)
        T.surv.predict.1 = t(exp_shifted(f_y_D_all_predict[[2]], shift) * D_T_all_predict[[2]] * S_T_all_predict)
        T.surv.infinity.1 = t(exp_shifted(f_y_D_all_infinity[[2]], shift) * D_T_all_infinity[[2]] * S_T_all_infinity)
        T.surv.gap.0 = t(exp_shifted(f_y_gap[[1]], shift) * D_T_gap[[1]] * gap$S)
        T.surv.gap.1 = t(exp_shifted(f_y_gap[[2]], shift) * D_T_gap[[2]] * gap$S)
        denominator = rowSums(T.surv.predict.0 + T.surv.predict.1) + rowSums(T.surv.infinity.0 + T.surv.infinity.1) +
          rowSums(T.surv.gap.0 + T.surv.gap.1)

        risk.prob.0 = clamp_risk_prob(rowSums(T.surv.predict.0), denominator)
        risk.prob.1 = clamp_risk_prob(rowSums(T.surv.predict.1), denominator)
        prob.undetected.0 = clamp_risk_prob(rowSums(T.surv.gap.0), denominator)
        prob.undetected.1 = clamp_risk_prob(rowSums(T.surv.gap.1), denominator)
      }

    }else{
      #without competing risk
      #conditional probability Y|T
      f_y_D_all_predict = conditionalYT_fun(data_predict_all, long_fit_all, l_i = predict.time.horizon,
                                        survival_variable, time_variable, survival_variable_all, survival_trans_function)
      f_y_D_all_infinity = conditionalYT_fun(data_predict_all, long_fit_all, l_i = predict.time.infinity,
                                         survival_variable, time_variable, survival_variable_all, survival_trans_function)

      ### see the competing-risk branch: shifted log densities. This also
      ### replaces a "+ 1e-20" added to the denominator to avoid dividing by
      ### 0, which, being absolute, swamped the denominator whenever the
      ### densities were small (biomarkers on a large scale or many
      ### observations) and drove the risk towards 0.
      ### interval-censored fits: the patient is only known to be event-free
      ### up to their last visit V <= prediction_time, so the denominator also
      ### covers (V, prediction_time], and the mass there is the probability
      ### that the event has already happened undetected (see
      ### interval_gap_grid(); NULL, leaving the code below as it was, for a
      ### right-censored fit)
      gap = interval_gap_grid(data_predict_all, long_fit_all, survival_fit_all,
                              prediction_time, time_variable, bandcount1)
      if (is.null(gap)) {
        shift = patient_log_shift(f_y_D_all_predict[[1]], f_y_D_all_infinity[[1]])
        T.surv.predict.0 = t(exp_shifted(f_y_D_all_predict[[1]], shift) * S_T_all_predict)
        T.surv.infinity.0 = t(exp_shifted(f_y_D_all_infinity[[1]], shift) * S_T_all_infinity)

        risk.prob.0 = clamp_risk_prob(rowSums(T.surv.predict.0), rowSums(T.surv.predict.0) + rowSums(T.surv.infinity.0))
        if (is_interval_censored(survival_fit_all)) prob.undetected.0 = rep(0, length(risk.prob.0))
      } else {
        f_y_gap = gap$eval(function(d, l) conditionalYT_fun(d, long_fit_all, l_i = l, survival_variable,
                                                            time_variable, survival_variable_all,
                                                            survival_trans_function)[[1]])
        shift = patient_log_shift(f_y_D_all_predict[[1]], f_y_D_all_infinity[[1]], f_y_gap)
        T.surv.predict.0 = t(exp_shifted(f_y_D_all_predict[[1]], shift) * S_T_all_predict)
        T.surv.infinity.0 = t(exp_shifted(f_y_D_all_infinity[[1]], shift) * S_T_all_infinity)
        T.surv.gap = t(exp_shifted(f_y_gap, shift) * gap$S)
        denominator = rowSums(T.surv.predict.0) + rowSums(T.surv.infinity.0) + rowSums(T.surv.gap)

        risk.prob.0 = clamp_risk_prob(rowSums(T.surv.predict.0), denominator)
        prob.undetected.0 = clamp_risk_prob(rowSums(T.surv.gap), denominator)
      }
    }

    names(risk.prob.0) <- patient_ids
    if (!is.null(risk.prob.1)) names(risk.prob.1) <- patient_ids
    out <- list(risk_prob_1 = risk.prob.0, risk_prob_2 = risk.prob.1)
    if (is_interval_censored(survival_fit_all)) {
      out$prob_undetected_1 <- stats::setNames(prob.undetected.0, patient_ids)
      out$prob_undetected_2 <- if (has_cr) stats::setNames(prob.undetected.1, patient_ids)
    }
    out
  }

  ### (a patient without measurements has no biomarker to share the frailty
  ### with: the survival sub-model alone, averaged over the frailty, as
  ### without the link)
  out <- if (length(patient_ids) > 0 || is.null(data_no_measurement)) {
    risk_for(data_predict_all, conditionalYT_fun, conditionalYDT_fun,
             linked = !is.null(long_fit_all$frailty_link))
  }
  if (!is.null(data_no_measurement)) {
    out_none <- risk_for(data_no_measurement, conditionalYT_none, conditionalYDT_none)
    out <- if (is.null(out)) out_none else
      Map(function(a, b) if (!is.null(a) || !is.null(b)) c(a, b), out, out_none)
    out <- lapply(out, function(x) if (!is.null(x)) x[intersect(patient_order, names(x))])
    out <- out[!vapply(out, is.null, logical(1))]
    if (is.null(out$risk_prob_2)) out <- c(out[1], list(risk_prob_2 = NULL), out[-1])
  }
  class(out) <- "predictRisk.BJM"
  return(out)
}


