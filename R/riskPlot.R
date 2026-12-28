#' Plot predicted risk across a sweep of landmark times
#'
#' @description
#' Fixes the prediction horizon and sweeps backward/forward over a set of
#' landmark times, calling \code{\link{predictRisk}} at each landmark
#' in \code{prediction_time} to trace out how predicted event risk over that
#' fixed-length window changes as the landmark moves -- i.e. as more (or
#' less) of the subject's longitudinal history is used to update their
#' risk. \code{prediction_time} may be a vector of landmark times to use
#' directly; a single value, which is expanded to three landmarks
#' (\code{prediction_time}, \code{1.5 * prediction_time},
#' \code{2 * prediction_time}); or \code{NULL}, which uses every observed
#' longitudinal measurement time (across subjects, from the first
#' biomarker's data) as a landmark. This contrasts with
#' \code{\link{predictPlot}}, which instead fixes the landmark and sweeps
#' over a range of horizons. The optional \code{bio_i} argument only selects
#' which biomarker's observed trajectory is overlaid on the plot for visual
#' reference -- it does not affect the risk computation itself (unlike
#' \code{\link{predictPlot}}'s \code{prediction}, which drives a biomarker
#' density prediction).
#'
#' When the data give the subject's survival time and status, a vertical
#' line marks the end of follow-up: solid for an observed event (coloured by
#' event type with competing risks), dashed grey for a censoring.
#'
#' @param fit A \code{\link{fitBJM}} fit. For the two sub-models instead,
#' see the section on them below.
#' @param newdata The patient's data, in long format: a \code{data.frame}
#' (or a list of them, one per longitudinal outcome) with the variables of
#' the fit's formulas. The event time (and event type) can be left out, as
#' for \code{\link[=predict.fitBJM]{predict()}}; given, they mark the end of
#' follow-up on the plot.
#' @param prediction_time The landmark time(s) at which risks are predicted
#' and plotted: \code{NULL} (the default) uses every visit time
#' (\code{time_variable}) in the patient's data; a single value \code{s} uses the three
#' landmarks \code{s}, \code{1.5 * s} and \code{2 * s}; a vector uses those
#' times. At each landmark only the history up to it is used.
#' @param bio_i Biomarker whose observed history is drawn alongside the
#' predicted risks (by position in the fit's \code{long_sub_fixed}); \code{NULL} (the
#' default) draws the predicted risks only.
#' @param horizon Prediction horizon.
#' @param bandcount1 The number of grid points spanning the prediction window,
#' from \code{prediction_time} to \code{prediction_time + horizon}. Larger
#' values give a more accurate but slower estimate. Defaults to \code{"auto"},
#' which resolves it once, before looping over the landmark times, (using
#' the first landmark time as a representative probe) by doubling from a
#' built-in starting value until the predicted risk stabilizes; see
#' \code{\link{predictRisk}}'s \code{bandcount1} for details of that
#' search. The resolved value is then reused, fixed, for every landmark
#' time -- it is not re-searched on every iteration.
#' @param bandcount2 The number of grid points used to approximate
#' integrating out to infinity when normalizing the predicted risk. A wider
#' follow-up range needs a larger \code{bandcount2} to keep the grid
#' spacing comparable. Defaults to \code{"auto"}; resolved the same way as
#' \code{bandcount1} (jointly with it, when both are \code{"auto"}).
#'
#' Pass explicit numbers instead of \code{"auto"} for full manual control, or
#' use \code{checkBandcountConvergence()} (applied to \code{predictRisk()}
#' directly) to inspect the convergence behavior yourself. See also
#' \code{vignette("BJM-intro", package = "BJM")} for further guidance on
#' choosing \code{bandcount1}/\code{bandcount2}.
#'
#' @param n_cores Number of CPU cores to use for computing the prediction at
#' each landmark time in \code{prediction_time}. Each landmark time is
#' computed independently, so this loop can be dispatched across cores.
#' Defaults to \code{1} (serial execution; identical behavior/output to
#' versions of this function without this argument). Values greater than
#' \code{1} use \code{parallel::mclapply()}, which relies on forking and is
#' therefore only actually parallel on Unix-like systems (Linux, macOS); on
#' Windows, \code{mclapply()} silently runs the iterations serially
#' regardless of \code{n_cores} (a limitation of R's fork-based parallelism,
#' not of this package). Parallel execution produces exactly the same
#' numeric result as serial execution -- only the order in which iterations
#' are computed (not the order results are assembled in) changes.
#' @param ... Only for a call with the sub-models; see the section on them.
#' @return Plot of risk using dynamic prediction.
#' @section The two sub-models:
#' The plot can also be drawn from the two sub-models, fitted with
#' \code{\link{survivalSub}} and \code{\link{longitudinalSub}}, by the call
#' of earlier versions, with the data first:
#' \code{riskPlot(data_predict_all_pre, long_fit_all, survival_fit_all,
#' prediction_time, bio_i, horizon, time_variable, survival_variable_all,
#' survival_trans_function, bandcount1, bandcount2, n_cores)}, where
#' \code{time_variable}, \code{survival_variable_all} and
#' \code{survival_trans_function} are as for \code{\link{predictRisk}}.
#' @examples
#' \donttest{
#' data(pbc3)
#' fit <- fitBJM(pbc3[!duplicated(pbc3$id), ], pbc3, Surv(years, status3) ~ age + sex,
#'               long_sub_fixed = list(serBilir ~ year + age + sex + I(exp(-years / 5)) +
#'                                       I(year * exp(-years / 5)),
#'                                     albumin ~ year + age + sex + I(exp(-years / 5))),
#'               long_sub_random = list(~ year | id, ~ year | id), time_variable = "year")
#'
#' # one patient's whole history; risks within 2 years of landmarks 2, 3, 4
#' patient <- pbc3[pbc3$id == 2, ]
#' riskPlot(fit, patient, prediction_time = c(2, 3, 4), horizon = 2, bio_i = 1,
#'          bandcount1 = 10, bandcount2 = 20)
#'
#' # the same from the two sub-models, with the settings spelled out
#' riskPlot(patient, fit$long_fit_all, fit$survival_fit_all, prediction_time = c(2, 3, 4),
#'          bio_i = 1, horizon = 2, time_variable = "year",
#'          survival_variable_all = NULL, survival_trans_function = NULL,
#'          bandcount1 = 10, bandcount2 = 20)
#' }
#' @export
riskPlot <- function(fit, newdata, prediction_time = NULL, horizon, bio_i = NULL,
                     bandcount1 = "auto", bandcount2 = "auto", n_cores = 1, ...) {
  if (!fit_first(missing(fit), fit)) {
    return(if (missing(fit)) submodel_form(riskPlot_submodels, sys.call(), parent.frame()) else
             submodel_form(riskPlot_submodels, sys.call(), parent.frame(), fit))
  }
  riskPlot_submodels(newdata, fit, prediction_time = prediction_time, bio_i = bio_i,
                     horizon = horizon, bandcount1 = bandcount1, bandcount2 = bandcount2,
                     n_cores = n_cores, ...)
}

#' riskPlot() with the data first, then the sub-models or a fit: the
#' signature of BJM 0.3.1
#' @noRd
riskPlot_submodels = function(data_predict_all_pre, long_fit_all, survival_fit_all,
                       prediction_time = NULL, bio_i = NULL,
                       horizon, time_variable,
                       survival_variable_all, survival_trans_function,
                       bandcount1 = "auto", bandcount2 = "auto", n_cores = 1){
  if (inherits(long_fit_all, "fitBJM")) {
    parts <- fitBJM_parts(long_fit_all, survival_fit_all, time_variable, survival_variable_all,
                          survival_trans_function, "riskPlot")
    long_fit_all <- parts$long_fit_all
    survival_fit_all <- parts$survival_fit_all
    time_variable <- parts$time_variable
    survival_variable_all <- parts$survival_variable_all
    survival_trans_function <- parts$survival_trans_function
    data_predict_all_pre <- add_unknown_outcome(data_predict_all_pre, survival_fit_all,
                                                length(long_fit_all$lfit))
  }

  assert_class(long_fit_all, "longitudinalSub.BJM", "long_fit_all", "longitudinalSub() or fitBJM")
  assert_class(survival_fit_all, "survivalSub.BJM", "survival_fit_all", "survivalSub")
  assert_data_list(data_predict_all_pre, "data_predict_all_pre", length(long_fit_all$lfit), allow_bare_df = TRUE)
  if (!is.list(data_predict_all_pre) || is.data.frame(data_predict_all_pre)) {
    data_predict_all_pre <- rep(list(data_predict_all_pre), each = length(long_fit_all$lfit))
  }
  if (!is.null(bio_i)) {
    assert_index(bio_i, length(long_fit_all$lfit), "bio_i", "longitudinal outcomes in long_fit_all")
  }
  assert_string(time_variable, "time_variable")
  assert_scalar_numeric(horizon, "horizon")
  assert_bandcount(bandcount1, "bandcount1")
  assert_bandcount(bandcount2, "bandcount2")
  assert_positive_integer(n_cores, "n_cores")
  # prediction_time may be NULL (landmarks at every visit time in the
  # data) or a vector of landmark times; probe with
  # the first usable value, or skip the probe entirely if none is available yet.
  survival_trans_probe <- if (is.numeric(prediction_time) && length(prediction_time) >= 1 && !anyNA(prediction_time[1])) {
    prediction_time[1]
  } else {
    NULL
  }
  assert_survival_trans(survival_variable_all, survival_trans_function, probe_value = survival_trans_probe)
  for (i in seq_along(data_predict_all_pre)) {
    assert_vars_in_data(time_variable, data_predict_all_pre[[i]], "time_variable",
                         sprintf("data_predict_all_pre[[%d]]", i))
  }

  survival_variable = survival_time_variable(survival_fit_all)
  
  ### event type variable name
  if(length(survival_fit_all$form_conditional_cr) != 0){
    event_type_variable = as.character(formula(survival_fit_all$form_conditional_cr)[[2]])
  }
  
  #name of biomarker
  if(is.null(bio_i)){
    bio_i_name = as.character(formula(long_fit_all$long_sub_fixed[[1]])[[2]]) 
    
    DP_data_bio = data.frame(time = unlist(data_predict_all_pre[[1]][time_variable]),
                             longitudinal = unlist(data_predict_all_pre[[1]][bio_i_name]))
  }else{
    bio_i_name = as.character(formula(long_fit_all$long_sub_fixed[[bio_i]])[[2]])

    DP_data_bio = data.frame(time = unlist(data_predict_all_pre[[bio_i]][time_variable]),
                             longitudinal = unlist(data_predict_all_pre[[bio_i]][bio_i_name]))
    
  }
  ### an ordinal history is plotted as its category codes 1:K, and the axis
  ### labelled with the categories
  history_labels <- NULL
  if (is.factor(DP_data_bio$longitudinal)) {
    history_labels <- long_fit_all$lfit[[if (is.null(bio_i)) 1 else bio_i]]$y.levels
    training_levels <- long_fit_all$lfit[[if (is.null(bio_i)) 1 else bio_i]]$y.levels
    DP_data_bio$longitudinal <- if (is.null(training_levels)) as.integer(DP_data_bio$longitudinal) else
      match(as.character(DP_data_bio$longitudinal), training_levels)
  }
  ### a missing value is not drawn; a biomarker the patient was never
  ### measured on leaves no history (an all-NA column is logical, which
  ### ggplot2 took for a discrete scale)
  DP_data_bio$longitudinal <- as.numeric(DP_data_bio$longitudinal)
  DP_data_bio <- DP_data_bio[!is.na(DP_data_bio$longitudinal), , drop = FALSE]
  ### risks are drawn on the biomarker's axis, scaled by scale_prob; it has
  ### to be positive, which 2 * max(biomarker) was not when every value was
  ### <= 0 (e.g. a log-scale biomarker), collapsing or flipping the risk axis
  scale_prob_of <- function(v) {
    v <- v[is.finite(v)]
    out <- if (length(v) > 0) 2 * max(abs(v)) else 0
    if (out <= 0) 1 else out
  }
  
  
  if(is.null(prediction_time)){
    landmark.time = unlist(getFirst(data_predict_all_pre)[time_variable])
  }else if(length(prediction_time) == 1){
    landmark.time = c(prediction_time, 1.5 * prediction_time, 2 * prediction_time)
  }else{
    landmark.time = prediction_time
  }

  ### bandcount1/bandcount2 = "auto" (the default): resolve them once here,
  ### using the first landmark time as a representative probe, rather than
  ### re-running the auto-tuning search on every landmark time in the loop
  ### below (see auto_tune_bandcount()).
  auto_names_1_2 <- c("bandcount1", "bandcount2")[c(identical(bandcount1, "auto"), identical(bandcount2, "auto"))]
  if (length(auto_names_1_2) > 0) {
    probe_data_predict_all <- list()
    for (i in seq_len(length(long_fit_all$long_sub_fixed))) {
      probe_data_predict_all[[i]] = data_predict_all_pre[[i]][data_predict_all_pre[[i]][time_variable] <= landmark.time[1], ]
    }
    probe_args <- list(data_predict_all = probe_data_predict_all, long_fit_all = long_fit_all,
                        survival_fit_all = survival_fit_all, prediction_time = landmark.time[1],
                        horizon = horizon, time_variable = time_variable,
                        survival_variable_all = survival_variable_all,
                        survival_trans_function = survival_trans_function,
                        bandcount1 = bandcount1, bandcount2 = bandcount2)
    resolved_1_2 <- auto_tune_bandcount(predictRisk, probe_args, auto_names_1_2)$bandcount
    if (!is.null(resolved_1_2$bandcount1)) bandcount1 <- resolved_1_2$bandcount1
    if (!is.null(resolved_1_2$bandcount2)) bandcount2 <- resolved_1_2$bandcount2
  }

  ### each landmark time only reads data_predict_all_pre/long_fit_all/
  ### survival_fit_all/bandcount1/bandcount2 (all fixed above), so it is an
  ### independent unit of work. It is dispatched below via lapply() (serial,
  ### n_cores == 1, the default -- identical to the old sequential for()
  ### loop) or parallel::mclapply() (n_cores > 1), and the per-landmark-time
  ### results are reassembled afterwards, in the original landmark.time
  ### order, into exactly the vectors the old loop built with c(...)
  ### accumulation.
  has_cr <- length(survival_fit_all$form_conditional_cr) != 0

  survival_variable <- survival_time_variable(survival_fit_all)
  compute_one_landmark <- function(time.cutoff) {
    data_predict_all = list()
    for(i in seq_len(length(long_fit_all$long_sub_fixed))){
      data_predict_all[[i]] = data_predict_all_pre[[i]][data_predict_all_pre[[i]][time_variable] <= time.cutoff,]
    }
    ### a landmark time after the patient's event (or censoring) has no
    ### prediction; skipped here, as predictRisk() stops when no patient is
    ### at risk
    s <- data_predict_all[[1]][[survival_variable]]
    if (!is.null(s) && !any(is.na(s) | s >= time.cutoff)) {
      return(list(time.cutoff = time.cutoff, risk_prob_1 = numeric(0),
                  risk_prob_2 = if (has_cr) numeric(0) else NULL, keep = FALSE))
    }

    risk.prob = predictRisk(data_predict_all, long_fit_all, survival_fit_all,
                                  prediction_time = time.cutoff,
                                  horizon, time_variable,
                                  survival_variable_all, survival_trans_function,
                                  bandcount1, bandcount2)

    list(time.cutoff = time.cutoff,
         risk_prob_1 = risk.prob$risk_prob_1,
         risk_prob_2 = if (has_cr) risk.prob$risk_prob_2 else NULL,
         keep = length(risk.prob$risk_prob_1) != 0)
  }

  if (n_cores > 1) {
    results_per_landmark <- parallel::mclapply(landmark.time, compute_one_landmark, mc.cores = n_cores)
    # Unlike lapply(), mclapply() does not propagate an error raised inside a
    # worker: it catches it and returns a "try-error" object in that slot of
    # the result list instead, leaving the other slots unaffected. Detect
    # that here and re-raise the original error, so a failure behaves the
    # same way (stops riskPlot() with the same message) regardless of
    # n_cores.
    failed <- vapply(results_per_landmark, function(r) inherits(r, "try-error"), logical(1))
    if (any(failed)) {
      stop(conditionMessage(attr(results_per_landmark[[which(failed)[1]]], "condition")), call. = FALSE)
    }
  } else {
    results_per_landmark <- lapply(landmark.time, compute_one_landmark)
  }

  risk.prob.1 = unlist(lapply(results_per_landmark, function(r) r$risk_prob_1))
  risk.prob.2 = if (has_cr) unlist(lapply(results_per_landmark, function(r) r$risk_prob_2)) else c()
  landmark.time.new = unlist(lapply(results_per_landmark, function(r) if (r$keep) r$time.cutoff else NULL))

  if(length(survival_fit_all$form_conditional_cr) != 0){
    # with competing risks
    DP_data = data.frame(time = landmark.time.new, 
                         probType1 = risk.prob.1, 
                         probType2 = risk.prob.2)
    
    if(is.null(bio_i)){
      ## do not plot longitudinal biomarker information
      dp_risk = ggplot() +
        geom_line(data = DP_data, aes(x = time, y = probType1, color = "Event type1"), linetype = "solid", linewidth = 1) +
        geom_point(data = DP_data, aes(x = time, y = probType1, color = "Event type1"), size = 3) + 
        geom_line(data = DP_data, aes(x = time, y = probType2, color = "Event type2"), linetype = "solid", linewidth = 1) +
        geom_point(data = DP_data, aes(x = time, y = probType2, color = "Event type2"), size = 3) +  
        
        scale_color_manual(name = "Lines",
                           values = c("Event type1" = "black", "Event type2" = "red"))   +
        ### the risks are on the main axis here: no secondary axis (it
        ### referred to scale_prob, which only the biomarker branch defines,
        ### so the plot failed when drawn)
        ylab("Predicted risk probability") + xlab("Follow-up time") +   
        #0 - 1 black, 1 - 2 red
        event_time_vline(data_predict_all_pre, survival_fit_all, event_type_variable) + 
        theme_bw(base_size = 25) +
        theme(panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              panel.background = element_blank(),
              plot.background = element_blank()) 
      
    }else{
      ## plot longitudinal biomarker information with risk prediction
      
      scale_prob = scale_prob_of(DP_data_bio$longitudinal)
      dp_risk = ggplot() +
        geom_line(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal")) + 
        geom_point(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal")) +
        geom_text(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal"), label = "L", size = 4, vjust = -0.5)    +
        
        geom_line(data = DP_data, aes(x = time, y = scale_prob * probType1, color = "Event type1"), linetype = "solid", linewidth = 1) +
        geom_point(data = DP_data, aes(x = time, y = scale_prob * probType1, color = "Event type1"), size = 3) + 
        geom_line(data = DP_data, aes(x = time, y = scale_prob * probType2, color = "Event type2"), linetype = "solid", linewidth = 1) +
        geom_point(data = DP_data, aes(x = time, y = scale_prob * probType2, color = "Event type2"), size = 3) +  
        
        scale_color_manual(name = "Lines",
                           values = c("Longitudinal" = "green",
                                      "Event type1" = "black", "Event type2" = "red"))   +
        risk_axis_scale(scale_prob, history_labels) + 
        ylab("Longitudinal biomarker") + xlab("Follow-up time") +   
        event_time_vline(data_predict_all_pre, survival_fit_all, event_type_variable) + 
        theme_bw(base_size = 25)+
        theme(panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              panel.background = element_blank(),
              plot.background = element_blank()) 
      
    }

  }else{
    # without competing risks
    DP_data = data.frame(time = landmark.time.new, 
                         probType1 = risk.prob.1)
    
    if(is.null(bio_i)){
      ## do not plot longitudinal biomarker information
      dp_risk = ggplot() +
        geom_line(data = DP_data, aes(x = time, y = probType1, color = "black"), linetype = "solid", linewidth = 1) +
        geom_point(data = DP_data, aes(x = time, y = probType1, color = "black"), size = 3) + 
        
        ylab("Predicted risk probability") + xlab("Follow-up time") +   
        theme_bw(base_size = 25) +
        theme(panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              panel.background = element_blank(),
              plot.background = element_blank(),
              legend.position = "none")
      
    }else{
      ## plot longitudinal biomarker information
      scale_prob = scale_prob_of(DP_data_bio$longitudinal)
      dp_risk = ggplot() +
        geom_line(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal")) + 
        geom_point(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal")) +
        geom_text(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal"), label = "L", size = 4, vjust = -0.5)    +
        
        geom_line(data = DP_data, aes(x = time, y = scale_prob * probType1, color = "Risk probability"), linetype = "solid", linewidth = 1) +
        geom_point(data = DP_data, aes(x = time, y = scale_prob * probType1, color = "Risk probability"), size = 3) + 

        scale_color_manual(name = "Lines",
                           values = c("Longitudinal" = "green",
                                      "Risk probability" = "black"))   +
        risk_axis_scale(scale_prob, history_labels) + 
        ylab("Longitudinal biomarker") + xlab("Follow-up time") +   
        event_time_vline(data_predict_all_pre, survival_fit_all) + 
        theme_bw(base_size = 25)+
        theme(panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              panel.background = element_blank(),
              plot.background = element_blank()) 
      
    }

    
  }
 return(dp_risk)
}

#' Biomarker axis with the risk probabilities on a secondary axis
#'
#' @description Helper for \code{riskPlot()} and \code{predictPlot()}, which
#' draw risks on the biomarker's axis multiplied by \code{scale_prob}. The
#' secondary (risk) axis is labelled only within \eqn{[0, 1]}: where the
#' biomarker goes below 0 it used to show negative "probabilities". For an
#' ordinal biomarker the primary axis is labelled with its categories.
#' @param scale_prob Factor the risks were multiplied by.
#' @param category_labels Category labels of an ordinal biomarker (plotted as
#'   their codes \code{1:K}), or \code{NULL}.
#' @return A ggplot2 scale.
#' @keywords internal
risk_axis_scale <- function(scale_prob, category_labels = NULL) {
  prob_axis <- sec_axis(~ . / scale_prob, name = "Risk Probabilities",
                        breaks = function(limits) {
                          b <- round(pretty(limits), 10)   # 1 can come out as 1 + 2e-10
                          b[b >= 0 & b <= 1]
                        })
  if (is.null(category_labels)) {
    scale_y_continuous(sec.axis = prob_axis)
  } else {
    scale_y_continuous(breaks = seq_along(category_labels), labels = category_labels,
                       sec.axis = prob_axis)
  }
}

#' Vertical line at the end of a patient's follow-up
#'
#' @description Helper for \code{riskPlot()}: a vertical line at the
#' patient's survival time, labelled in a legend -- solid, coloured by event
#' type (as the risk curves: black for the first, red for the second), for an
#' observed event, and dashed grey for a censored follow-up. Nothing is drawn
#' when the time or the status is unknown, as for a new patient or an
#' interval-censored fit. The line used to be drawn the same way (red, with no
#' legend) for a censored patient as for an event.
#'
#' @param data_predict_all_pre The patient's prediction data (list of data frames).
#' @param survival_fit_all The survival sub-model, whose \code{Surv()} outcome
#'   gives the time and the status.
#' @param event_type_variable Name of the event-type variable, or \code{NULL}.
#' @return A list of ggplot2 components (possibly empty).
#' @keywords internal
event_time_vline <- function(data_predict_all_pre, survival_fit_all, event_type_variable = NULL) {
  if (is_interval_censored(survival_fit_all)) return(list())
  first <- getFirst(data_predict_all_pre)[1, , drop = FALSE]
  surv_lhs <- survival_fit_all$form_marginal_surv[[2]]
  y <- tryCatch(eval(surv_lhs, first, environment(survival_fit_all$form_marginal_surv)),
                error = function(e) NULL)
  if (is.null(y) || !inherits(y, "Surv")) return(list())
  event_time <- unname(y[1, "time"])
  status <- unname(y[1, "status"])
  if (!is.finite(event_time) || is.na(status)) return(list())
  if (status == 0) {
    label <- "Censored"
    colour <- "grey40"
  } else if (is.null(event_type_variable)) {
    label <- "Event"
    colour <- "red"
  } else {
    ### the first event type is the one coded 0, or the first level of a
    ### factor (as in glm()); as.numeric() of a factor gave its codes, 1 and 2,
    ### so both types were drawn red and labelled "Event type2" and "type3"
    ### (a value the model does not know is drawn as a plain "Event")
    type <- unlist(first[event_type_variable], use.names = FALSE)[1]
    resp <- survival_fit_all$glm_fit$model[[1]]
    first_type <- if (is.factor(resp) || is.factor(type)) {
      lev <- if (is.factor(resp)) levels(resp) else levels(type)
      if (as.character(type) %in% lev[1:2]) as.character(type) == lev[1] else NA
    } else {
      code <- suppressWarnings(as.numeric(type))
      if (isTRUE(code %in% c(0, 1))) code == 0 else NA
    }
    if (length(first_type) != 1 || is.na(first_type)) {
      label <- "Event"
      colour <- "grey40"
    } else {
      label <- if (first_type) "Event type1" else "Event type2"
      colour <- if (first_type) "black" else "red"
    }
  }
  list(
    geom_vline(data = data.frame(time = event_time, end = label),
               aes(xintercept = time, linetype = end), color = colour, linewidth = 1.5),
    ggplot2::scale_linetype_manual(name = "End of follow-up",
                                   values = stats::setNames(if (label == "Censored") "dashed" else "solid", label))
  )
}
