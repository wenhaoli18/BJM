#' Plot risk and future biomarker predictions across a horizon sweep
#'
#' @description
#' Fixes the landmark time at \code{prediction_time} and sweeps forward over
#' a range of prediction horizons, calling \code{\link{predictRisk}}
#' (and, with \code{prediction = TRUE}, \code{\link{predictLongitudinal}})
#' at each horizon to trace out how predicted event risk (and, optionally,
#' the predicted density/point-forecast of biomarker \code{bio_i}) evolves
#' the further out the prediction window extends from a single fixed
#' landmark. This contrasts with \code{\link{riskPlot}}, which instead fixes
#' the horizon and sweeps over a set of landmark times.
#'
#' @param fit A \code{\link{fitBJM}} fit. For the two sub-models instead,
#' see the section on them below.
#' @param newdata The patient's data, in long format: a \code{data.frame}
#' (or a list of them, one per longitudinal outcome) with the variables of
#' the fit's formulas. Only the visits up to \code{prediction_time} are
#' used; the event time (and event type) can be left out, as for
#' \code{\link[=predict.fitBJM]{predict()}}.
#' @param prediction_time Time used to make the prediction.
#' @param horizon Prediction horizon.
#' @param bandcount1 The number of grid points spanning the prediction window,
#' from \code{prediction_time} to \code{prediction_time + horizon}. Larger
#' values give a more accurate but slower estimate. Defaults to \code{"auto"},
#' which resolves it once, before looping over \code{horizon} (using the
#' largest requested horizon as a representative probe), by doubling from a
#' built-in starting value until the predicted risk stabilizes; see
#' \code{\link{predictRisk}}'s \code{bandcount1} for details of that
#' search. The resolved value is then reused, fixed, for every point in
#' \code{horizon} -- it is not re-searched on every iteration.
#' @param bandcount2 The number of grid points used to approximate
#' integrating out to infinity when normalizing the predicted risk/density.
#' A wider follow-up range needs a larger \code{bandcount2} to keep the
#' grid spacing comparable. Defaults to \code{"auto"}; resolved the same way
#' as \code{bandcount1} (jointly with it, when both are \code{"auto"}).
#' @param bandcount3 The number of points in the candidate-biomarker-value
#' grid used to build the predicted density curve; controls the resolution
#' of the density, not a time integral. Defaults to \code{"auto"}; resolved
#' the same way, but only when \code{prediction = TRUE} (it is
#' unused otherwise).
#'
#' Pass explicit numbers instead of \code{"auto"} for full manual control, or
#' use \code{checkBandcountConvergence()} (applied to \code{predictRisk()}/
#' \code{predictLongitudinal()} directly) to inspect the convergence behavior
#' yourself. See also \code{vignette("BJM-intro", package = "BJM")} for
#' further guidance on choosing \code{bandcount1}/\code{bandcount2}/
#' \code{bandcount3}.
#'
#' @param bio_i The biomarker drawn (by position in the fit's
#' \code{long_sub_fixed}): its history and, with \code{prediction = TRUE},
#' its predicted future values. Default \code{1}.
#' @param prediction Logical: also predict the biomarker's future values.
#' Default \code{TRUE}; \code{FALSE} draws the history and the risks only.
#' @param density Logical: draw the predicted density of the biomarker
#' around its predicted values. Default \code{TRUE}. For an ordinal
#' biomarker the prediction is instead drawn as each category's predicted
#' probability (points sized by it), with the axis labelled by category.
#' @param n_cores Number of CPU cores to use for computing the prediction at
#' each point in \code{horizon}. Each point is computed independently, so
#' this loop can be dispatched across cores. Defaults to \code{1} (serial
#' execution; identical behavior/output to versions of this function without
#' this argument). Values greater than \code{1} use \code{parallel::mclapply()},
#' which relies on forking and is therefore only actually parallel on
#' Unix-like systems (Linux, macOS); on Windows, \code{mclapply()} silently
#' runs the iterations serially regardless of \code{n_cores} (a limitation of
#' R's fork-based parallelism, not of this package). Parallel execution
#' produces exactly the same numeric result as serial execution -- only the
#' order in which iterations are computed (not the order results are
#' assembled in) changes.
#' @param ... Only for a call with the sub-models; see the section on them.
#' @return Plot of risk and future biomarker with density using dynamic prediction.
#' @section The two sub-models:
#' The plot can also be drawn from the two sub-models, fitted with
#' \code{\link{survivalSub}} and \code{\link{longitudinalSub}}, by the call
#' of earlier versions, with the data first:
#' \code{predictPlot(data_predict_all_one, long_fit_all, survival_fit_all,
#' prediction_time, horizon, time_variable, survival_variable_all,
#' survival_trans_function, bandcount1, bandcount2, bandcount3, bio_his,
#' bio_pred, density, n_cores)}. There \code{bio_his} is the biomarker
#' drawn, \code{bio_pred} and \code{density} are \code{NULL} to leave out
#' the prediction and the density (any other value keeps them), and
#' \code{time_variable}, \code{survival_variable_all} and
#' \code{survival_trans_function} are as for \code{\link{predictRisk}}.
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
#' # patient 2's serum bilirubin up to year 5, its predicted values and the
#' # risk of an event 0.5, 1, ..., 3 years later
#' patient <- pbc3[pbc3$id == 2, ]
#' predictPlot(fit, patient, prediction_time = 5, horizon = seq(0.5, 3, 0.5),
#'             bio_i = 1, bandcount1 = 10, bandcount2 = 10, bandcount3 = 200)
#' }
#'
#' @export
predictPlot <- function(fit, newdata, prediction_time, horizon = seq(0, 3, 0.5), bio_i = 1,
                        prediction = TRUE, density = TRUE,
                        bandcount1 = "auto", bandcount2 = "auto", bandcount3 = "auto",
                        n_cores = 1, ...) {
  if (!fit_first(missing(fit), fit)) {
    return(if (missing(fit)) submodel_form(predictPlot_submodels, sys.call(), parent.frame()) else
             submodel_form(predictPlot_submodels, sys.call(), parent.frame(), fit))
  }
  assert_flag(prediction, "prediction")
  assert_flag(density, "density")
  predictPlot_submodels(newdata, fit, prediction_time = prediction_time, horizon = horizon,
                        bandcount1 = bandcount1, bandcount2 = bandcount2, bandcount3 = bandcount3,
                        bio_his = bio_i, bio_pred = if (prediction) bio_i,
                        density = if (density) 1, n_cores = n_cores, ...)
}

#' predictPlot() with the data first, then the sub-models or a fit: the
#' signature of BJM 0.3.1
#' @noRd
predictPlot_submodels = function(data_predict_all_one, long_fit_all, survival_fit_all,
                    prediction_time = 4, horizon = seq(0.0, 3.0, 0.5), time_variable,
                    survival_variable_all, survival_trans_function,
                    bandcount1 = "auto", bandcount2 = "auto", bandcount3 = "auto",
                    bio_his = 1, bio_pred = 1, density = 1, n_cores = 1){
  if (inherits(long_fit_all, "fitBJM")) {
    parts <- fitBJM_parts(long_fit_all, survival_fit_all, time_variable, survival_variable_all,
                          survival_trans_function, "predictPlot")
    long_fit_all <- parts$long_fit_all
    survival_fit_all <- parts$survival_fit_all
    time_variable <- parts$time_variable
    survival_variable_all <- parts$survival_variable_all
    survival_trans_function <- parts$survival_trans_function
    data_predict_all_one <- add_unknown_outcome(data_predict_all_one, survival_fit_all,
                                                length(long_fit_all$lfit))
  }

  assert_class(long_fit_all, "longitudinalSub.BJM", "long_fit_all", "longitudinalSub() or fitBJM")
  assert_class(survival_fit_all, "survivalSub.BJM", "survival_fit_all", "survivalSub")
  assert_index(bio_his, length(long_fit_all$lfit), "bio_his", "longitudinal outcomes in long_fit_all")
  assert_data_list(data_predict_all_one, "data_predict_all_one", length(long_fit_all$lfit), allow_bare_df = TRUE)
  if (!is.list(data_predict_all_one) || is.data.frame(data_predict_all_one)) {
    data_predict_all_one <- rep(list(data_predict_all_one), each = length(long_fit_all$lfit))
  }
  assert_scalar_numeric(prediction_time, "prediction_time")
  assert_string(time_variable, "time_variable")
  assert_bandcount(bandcount1, "bandcount1")
  assert_bandcount(bandcount2, "bandcount2")
  assert_bandcount(bandcount3, "bandcount3")
  assert_positive_integer(n_cores, "n_cores")
  assert_survival_trans(survival_variable_all, survival_trans_function, probe_value = prediction_time)
  for (i in seq_along(data_predict_all_one)) {
    assert_vars_in_data(time_variable, data_predict_all_one[[i]], "time_variable",
                         sprintf("data_predict_all_one[[%d]]", i))
  }

  #name of biomarker
  bio_i_name = as.character(formula(long_fit_all$long_sub_fixed[[bio_his]])[[2]])
  
  DP_data_bio = data.frame(time = unlist(data_predict_all_one[[bio_his]][time_variable]),
                           longitudinal = unlist(data_predict_all_one[[bio_his]][bio_i_name]))
  
  DP_data_bio = DP_data_bio[DP_data_bio$time <= prediction_time, ]
  ### an ordinal history is plotted as its category codes 1:K, the same
  ### codes dynamicPredictionBio() predicts on (max() failed on the factor)
  if (is.factor(DP_data_bio$longitudinal)) {
    training_levels <- long_fit_all$lfit[[bio_his]]$y.levels
    DP_data_bio$longitudinal <- if (is.null(training_levels)) as.integer(DP_data_bio$longitudinal) else
      match(as.character(DP_data_bio$longitudinal), training_levels)
  }
  ### a missing value is not drawn; a biomarker the patient was never
  ### measured on leaves no history (an all-NA column is logical, which
  ### ggplot2 took for a discrete scale)
  DP_data_bio$longitudinal <- as.numeric(DP_data_bio$longitudinal)
  DP_data_bio <- DP_data_bio[!is.na(DP_data_bio$longitudinal), , drop = FALSE]
  ### an ordinal biomarker: its axis is labelled with the categories, and its
  ### prediction drawn as each category's probability (quantile bands of a
  ### handful of categories came out as overlapping blocks)
  is_ordinal_bio <- !is.null(long_fit_all$biomarker_type) && long_fit_all$biomarker_type[bio_his] == "ordinal"
  category_labels <- if (is_ordinal_bio) long_fit_all$lfit[[bio_his]]$y.levels

  ### data before the prediction time -- this does not depend on
  ### prediction.horizon, so it is built once here rather than inside the
  ### loop below.
  data_predict_all = list()
  for(i in seq_len(length(long_fit_all$long_sub_fixed))){
    data_predict_all[[i]] = data_predict_all_one[[i]][data_predict_all_one[[i]][time_variable] <= (prediction_time + 1e-8),]
  }

  ### bandcount1/bandcount2/bandcount3 = "auto" (the default): resolve them
  ### once here, using the largest requested horizon as a representative
  ### probe, rather than re-running the auto-tuning search on every horizon
  ### in the loop below (see auto_tune_bandcount()).
  auto_names_1_2 <- c("bandcount1", "bandcount2")[c(identical(bandcount1, "auto"), identical(bandcount2, "auto"))]
  if (length(auto_names_1_2) > 0) {
    probe_args <- list(data_predict_all = data_predict_all, long_fit_all = long_fit_all,
                        survival_fit_all = survival_fit_all, prediction_time = prediction_time,
                        horizon = max(horizon), time_variable = time_variable,
                        survival_variable_all = survival_variable_all,
                        survival_trans_function = survival_trans_function,
                        bandcount1 = bandcount1, bandcount2 = bandcount2)
    resolved_1_2 <- auto_tune_bandcount(predictRisk, probe_args, auto_names_1_2)$bandcount
    if (!is.null(resolved_1_2$bandcount1)) bandcount1 <- resolved_1_2$bandcount1
    if (!is.null(resolved_1_2$bandcount2)) bandcount2 <- resolved_1_2$bandcount2
  }
  if (!is.null(bio_pred) && identical(bandcount3, "auto")) {
    probe_args <- list(bio_i = bio_his, data_predict_all = data_predict_all, long_fit_all = long_fit_all,
                        survival_fit_all = survival_fit_all, prediction_time = prediction_time,
                        horizon = max(horizon), time_variable = time_variable,
                        survival_variable_all = survival_variable_all,
                        survival_trans_function = survival_trans_function,
                        bandcount2 = bandcount2, bandcount3 = bandcount3)
    resolved_3 <- auto_tune_bandcount(dynamicPredictionBio, probe_args, "bandcount3")$bandcount
    bandcount3 <- resolved_3$bandcount3
  }

  ### risk predicted probability, mode/quantile biomarker prediction: each
  ### point in `horizon` only reads data_predict_all/long_fit_all/
  ### survival_fit_all/bandcount1/bandcount2/bandcount3 (all fixed above),
  ### so it is an independent unit of work. It is dispatched below via
  ### lapply() (serial, n_cores == 1, the default -- identical to the old
  ### sequential for() loop) or parallel::mclapply() (n_cores > 1), and the
  ### per-horizon results are reassembled afterwards, in the original
  ### horizon order, into exactly the vectors the old loop built with
  ### c(...) accumulation.
  has_cr <- length(survival_fit_all$form_conditional_cr) != 0

  compute_one_horizon <- function(prediction.horizon) {
    risk.prob = predictRisk(data_predict_all, long_fit_all, survival_fit_all,
                                  prediction_time,
                                  horizon = prediction.horizon, time_variable,
                                  survival_variable_all, survival_trans_function,
                                  bandcount1, bandcount2)

    out <- list(risk_prob_1 = risk.prob$risk_prob_1,
                risk_prob_2 = if (has_cr) risk.prob$risk_prob_2 else NULL)

    if(!is.null(bio_pred)){
      Y_predict_all = dynamicPredictionBio(bio_i = bio_his, data_predict_all, long_fit_all,
                                       survival_fit_all,
                                       prediction_time,
                                       horizon = prediction.horizon, time_variable,
                                       survival_variable_all, survival_trans_function,
                                       bandcount2, bandcount3)

      Y_all = unlist(Y_predict_all$Y_all)
      Y_all_diff = Y_all[2] - Y_all[1]
      my_vector = Y_predict_all$Y_density[,1]
      quantiles <- numeric(9)
      for (q in 1:9) {
        index <- which(cumsum(my_vector) >= (q / 10) * 1/Y_all_diff)[1]
        quantiles[q] <- Y_all[index]
      }
      out$Y_predict_mode <- Y_predict_all$Y_predict
      out$quantiles <- quantiles
      if (is_ordinal_bio) out$category_probs <- my_vector / sum(my_vector)
    }

    out
  }

  if (n_cores > 1) {
    results_per_horizon <- parallel::mclapply(horizon, compute_one_horizon, mc.cores = n_cores)
    # Unlike lapply(), mclapply() does not propagate an error raised inside a
    # worker: it catches it and returns a "try-error" object in that slot of
    # the result list instead, leaving the other slots unaffected. Detect
    # that here and re-raise the original error, so a failure behaves the
    # same way (stops predictPlot() with the same message) regardless of
    # n_cores.
    failed <- vapply(results_per_horizon, function(r) inherits(r, "try-error"), logical(1))
    if (any(failed)) {
      stop(conditionMessage(attr(results_per_horizon[[which(failed)[1]]], "condition")), call. = FALSE)
    }
  } else {
    results_per_horizon <- lapply(horizon, compute_one_horizon)
  }

  ### risk predicted probability
  risk.prob.1 = unlist(lapply(results_per_horizon, function(r) r$risk_prob_1))
  risk.prob.2 = if (has_cr) unlist(lapply(results_per_horizon, function(r) r$risk_prob_2)) else c()
  ### mode prediction
  Y_predict_mode = c()
  ### quantiles prediction
  Y_predict_quantile_1_10 = c()
  Y_predict_quantile_2_10 = c()
  Y_predict_quantile_3_10 = c()
  Y_predict_quantile_4_10 = c()
  Y_predict_quantile_5_10 = c()
  Y_predict_quantile_6_10 = c()
  Y_predict_quantile_7_10 = c()
  Y_predict_quantile_8_10 = c()
  Y_predict_quantile_9_10 = c()
  if(!is.null(bio_pred)){
    Y_predict_mode = unlist(lapply(results_per_horizon, function(r) r$Y_predict_mode))
    Q <- do.call(rbind, lapply(results_per_horizon, function(r) r$quantiles))
    Y_predict_quantile_1_10 = Q[, 1]
    Y_predict_quantile_2_10 = Q[, 2]
    Y_predict_quantile_3_10 = Q[, 3]
    Y_predict_quantile_4_10 = Q[, 4]
    Y_predict_quantile_5_10 = Q[, 5]
    Y_predict_quantile_6_10 = Q[, 6]
    Y_predict_quantile_7_10 = Q[, 7]
    Y_predict_quantile_8_10 = Q[, 8]
    Y_predict_quantile_9_10 = Q[, 9]
  }

  category_probs <- NULL
  if (!is.null(bio_pred) && is_ordinal_bio) {
    category_probs <- data.frame(
      time = rep(prediction_time + horizon, each = length(category_labels)),
      category = rep(seq_along(category_labels), times = length(horizon)),
      prob = unlist(lapply(results_per_horizon, function(r) r$category_probs)))
    density <- NULL   # the probabilities take the place of the density bands
  }

  ### plot figure
  ### risks are drawn on the biomarker's axis, scaled by scale_prob; it has
  ### to be positive, which 2 * max(biomarker) was not when every value was
  ### <= 0 (e.g. a log-scale biomarker), collapsing or flipping the risk axis
  scale_prob = 2 * max(abs(c(DP_data_bio$longitudinal, Y_predict_mode)), na.rm = TRUE)
  if (!is.finite(scale_prob) || scale_prob <= 0) scale_prob = 1
  if(length(survival_fit_all$form_conditional_cr) != 0 & is.null(bio_pred)){
      ## with competing risks, without longitudinal biomarker information
      
      DP_data = data.frame(time = prediction_time + horizon, 
                           probType1 = risk.prob.1, 
                           probType2 = risk.prob.2)
      
      dp_plot = ggplot() +
        geom_line(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal")) + 
        geom_point(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal")) +
        geom_text(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal"), label = "L", size = 4, vjust = -0.5)    +
        
        geom_line(data = DP_data, aes(x = time, y = scale_prob * probType1, color = "Event type1"), linetype = "solid", linewidth = 1) +
        geom_point(data = DP_data, aes(x = time, y = scale_prob * probType1, color = "Event type1"), size = 3) + 
        geom_line(data = DP_data, aes(x = time, y = scale_prob * probType2, color = "Event type2"), linetype = "solid", linewidth = 1) +
        geom_point(data = DP_data, aes(x = time, y = scale_prob * probType2, color = "Event type2"), size = 3)   + 
        
        scale_color_manual(name = "Lines",
                           values = c("Longitudinal" = "green",  
                                      "Event type1" = "black", "Event type2" = "red"),
                           guide = guide_legend(title = "Linetype"))  + 
        risk_axis_scale(scale_prob, category_labels) + 
        ylab("Longitudinal biomarker") + xlab("Follow-up time") +   
        scale_x_continuous(breaks = follow_up_breaks)  +
        geom_vline(xintercept = prediction_time, linetype = "solid", color = "brown", linewidth = 1) + 
        geom_hline(yintercept = c(0, scale_prob/5, scale_prob/5*2, scale_prob/5*3, 
                                  scale_prob/5*4, scale_prob), 
                   linetype = "dotted", color = "pink", linewidth = 1.2) +
        theme_bw(base_size = 25)+
        theme(panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              panel.background = element_blank(),
              plot.background = element_blank()) 
      
      
      
    } else if (length(survival_fit_all$form_conditional_cr) != 0 & !is.null(bio_pred) & !is.null(density)){
      
      ## with competing risks, with longitudinal biomarker information and density plots
      
      DP_data = data.frame(time = prediction_time + horizon, 
                           probType1 = risk.prob.1, 
                           probType2 = risk.prob.2,
                           predMode = Y_predict_mode,
                           predQuan1 = Y_predict_quantile_1_10,
                           predQuan2 = Y_predict_quantile_2_10,
                           predQuan3 = Y_predict_quantile_3_10,
                           predQuan4 = Y_predict_quantile_4_10,
                           predQuan5 = Y_predict_quantile_5_10,
                           predQuan6 = Y_predict_quantile_6_10,
                           predQuan7 = Y_predict_quantile_7_10,
                           predQuan8 = Y_predict_quantile_8_10,
                           predQuan9 = Y_predict_quantile_9_10)
      
      dp_plot = ggplot() +
        geom_line(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal")) + 
        geom_point(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal")) +
        geom_text(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal"), label = "L", size = 4, vjust = -0.5)    +
        
        geom_line(data = DP_data, aes(x = time, y = predMode, color = "Longitudinal"), linetype = "solid", linewidth = 4) + 
        geom_point(data = DP_data, aes(x = time, y = predMode, color = "Longitudinal")) +
        geom_text(data = DP_data, aes(x = time, y = predMode, color = "Longitudinal"), label = "L", size = 6, vjust = -0.5)    +
        
        geom_line(data = DP_data, aes(x = time, y = predQuan1, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        geom_line(data = DP_data, aes(x = time, y = predQuan2, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        geom_line(data = DP_data, aes(x = time, y = predQuan3, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        geom_line(data = DP_data, aes(x = time, y = predQuan4, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        geom_line(data = DP_data, aes(x = time, y = predQuan5, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        geom_line(data = DP_data, aes(x = time, y = predQuan6, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        geom_line(data = DP_data, aes(x = time, y = predQuan7, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        geom_line(data = DP_data, aes(x = time, y = predQuan8, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        geom_line(data = DP_data, aes(x = time, y = predQuan9, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        
        # Add the shaded area between the two lines
        geom_ribbon(data = DP_data, aes(x = time, ymin = predQuan1, ymax = predQuan2), fill = "#00FFCC", alpha = 0.5) + 
        geom_ribbon(data = DP_data, aes(x = time, ymin = predQuan2, ymax = predQuan3), fill = "#33CC99", alpha = 0.5) + 
        geom_ribbon(data = DP_data, aes(x = time, ymin = predQuan3, ymax = predQuan4), fill = "#009956", alpha = 0.5) + 
        geom_ribbon(data = DP_data, aes(x = time, ymin = predQuan4, ymax = predQuan5), fill = "#003300", alpha = 0.5) + 
        geom_ribbon(data = DP_data, aes(x = time, ymin = predQuan5, ymax = predQuan6), fill = "#006600", alpha = 0.5) + 
        geom_ribbon(data = DP_data, aes(x = time, ymin = predQuan6, ymax = predQuan7), fill = "#009956", alpha = 0.5) + 
        geom_ribbon(data = DP_data, aes(x = time, ymin = predQuan7, ymax = predQuan8), fill = "#33CC99", alpha = 0.5) + 
        geom_ribbon(data = DP_data, aes(x = time, ymin = predQuan8, ymax = predQuan9), fill = "#00FFCC", alpha = 0.5) + 
        
        geom_line(data = DP_data, aes(x = time, y = scale_prob * probType1, color = "Event type1"), linetype = "solid", linewidth = 1) +
        geom_point(data = DP_data, aes(x = time, y = scale_prob * probType1, color = "Event type1"), size = 3) + 
        geom_line(data = DP_data, aes(x = time, y = scale_prob * probType2, color = "Event type2"), linetype = "solid", linewidth = 1) +
        geom_point(data = DP_data, aes(x = time, y = scale_prob * probType2, color = "Event type2"), size = 3)   + 
        
        scale_color_manual(name = "Lines",
                           values = c("Longitudinal" = "green",  
                                      "Event type1" = "black", "Event type2" = "red"),
                           guide = guide_legend(title = "Linetype"))  + 
        risk_axis_scale(scale_prob, category_labels) + 
        ylab("Longitudinal biomarker") + xlab("Follow-up time") +  
        scale_x_continuous(breaks = follow_up_breaks)  +
        geom_vline(xintercept = prediction_time, linetype = "solid", color = "brown", linewidth = 1) + 
        geom_hline(yintercept = c(0, scale_prob/5, scale_prob/5*2, scale_prob/5*3, 
                                  scale_prob/5*4, scale_prob), 
                   linetype = "dotted", color = "pink", linewidth = 1.2) +
        theme_bw(base_size = 25)+
        theme(panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              panel.background = element_blank(),
              plot.background = element_blank()) 
      
    }else if (length(survival_fit_all$form_conditional_cr) != 0 & !is.null(bio_pred) & is.null(density)){
      ## with competing risks, with longitudinal biomarker information without density plots
      
      DP_data = data.frame(time = prediction_time + horizon, 
                           probType1 = risk.prob.1, 
                           probType2 = risk.prob.2,
                           predMode = Y_predict_mode,
                           predQuan1 = Y_predict_quantile_1_10,
                           predQuan2 = Y_predict_quantile_2_10,
                           predQuan3 = Y_predict_quantile_3_10,
                           predQuan4 = Y_predict_quantile_4_10,
                           predQuan5 = Y_predict_quantile_5_10,
                           predQuan6 = Y_predict_quantile_6_10,
                           predQuan7 = Y_predict_quantile_7_10,
                           predQuan8 = Y_predict_quantile_8_10,
                           predQuan9 = Y_predict_quantile_9_10)
      
      dp_plot = ggplot() +
        geom_line(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal")) + 
        geom_point(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal")) +
        geom_text(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal"), label = "L", size = 4, vjust = -0.5)    +
        
        geom_line(data = DP_data, aes(x = time, y = predMode, color = "Longitudinal"), linetype = "solid", linewidth = 4) + 
        geom_point(data = DP_data, aes(x = time, y = predMode, color = "Longitudinal")) +
        geom_text(data = DP_data, aes(x = time, y = predMode, color = "Longitudinal"), label = "L", size = 6, vjust = -0.5)    +
        
        geom_line(data = DP_data, aes(x = time, y = scale_prob * probType1, color = "Event type1"), linetype = "solid", linewidth = 1) +
        geom_point(data = DP_data, aes(x = time, y = scale_prob * probType1, color = "Event type1"), size = 3) + 
        geom_line(data = DP_data, aes(x = time, y = scale_prob * probType2, color = "Event type2"), linetype = "solid", linewidth = 1) +
        geom_point(data = DP_data, aes(x = time, y = scale_prob * probType2, color = "Event type2"), size = 3)   + 
        
        scale_color_manual(name = "Lines",
                           values = c("Longitudinal" = "green",  
                                      "Event type1" = "black", "Event type2" = "red"),
                           guide = guide_legend(title = "Linetype"))  + 
        risk_axis_scale(scale_prob, category_labels) + 
        ylab("Longitudinal biomarker") + xlab("Follow-up time") +   
        scale_x_continuous(breaks = follow_up_breaks)  +
        geom_vline(xintercept = prediction_time, linetype = "solid", color = "brown", linewidth = 1) + 
        geom_hline(yintercept = c(0, scale_prob/5, scale_prob/5*2, scale_prob/5*3, 
                                  scale_prob/5*4, scale_prob), 
                   linetype = "dotted", color = "pink", linewidth = 1.2) +
        theme_bw(base_size = 25)+
        theme(panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              panel.background = element_blank(),
              plot.background = element_blank()) 
      
    }else if (length(survival_fit_all$form_conditional_cr) == 0 & is.null(bio_pred) ){
      ## without competing risks, without longitudinal biomarker information
      
      DP_data = data.frame(time = prediction_time + horizon, 
                           probType1 = risk.prob.1)
      
      dp_plot = ggplot() +
        geom_line(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal")) + 
        geom_point(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal")) +
        geom_text(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal"), label = "L", size = 4, vjust = -0.5)    +
        
        geom_line(data = DP_data, aes(x = time, y = scale_prob * probType1, color = "Risk probability"), linetype = "solid", linewidth = 1) +
        geom_point(data = DP_data, aes(x = time, y = scale_prob * probType1, color = "Risk probability"), size = 3) + 

        scale_color_manual(name = "Lines",
                           values = c("Longitudinal" = "green",  
                                      "Risk probability" = "black"),
                           guide = guide_legend(title = "Linetype"))  + 
        risk_axis_scale(scale_prob, category_labels) + 
        ylab("Longitudinal biomarker") + xlab("Follow-up time") +   
        scale_x_continuous(breaks = follow_up_breaks)  +
        geom_vline(xintercept = prediction_time, linetype = "solid", color = "brown", linewidth = 1) + 
        geom_hline(yintercept = c(0, scale_prob/5, scale_prob/5*2, scale_prob/5*3, 
                                  scale_prob/5*4, scale_prob), 
                   linetype = "dotted", color = "pink", linewidth = 1.2) +
        theme_bw(base_size = 25)+
        theme(panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              panel.background = element_blank(),
              plot.background = element_blank()) 
      
      
    }else if (length(survival_fit_all$form_conditional_cr) == 0 & !is.null(bio_pred) & !is.null(density)){
      ## without competing risks, with longitudinal biomarker information with density plots
      
      DP_data = data.frame(time = prediction_time + horizon, 
                           probType1 = risk.prob.1,
                           predMode = Y_predict_mode,
                           predQuan1 = Y_predict_quantile_1_10,
                           predQuan2 = Y_predict_quantile_2_10,
                           predQuan3 = Y_predict_quantile_3_10,
                           predQuan4 = Y_predict_quantile_4_10,
                           predQuan5 = Y_predict_quantile_5_10,
                           predQuan6 = Y_predict_quantile_6_10,
                           predQuan7 = Y_predict_quantile_7_10,
                           predQuan8 = Y_predict_quantile_8_10,
                           predQuan9 = Y_predict_quantile_9_10)
      
      dp_plot = ggplot() +
        geom_line(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal")) + 
        geom_point(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal")) +
        geom_text(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal"), label = "L", size = 4, vjust = -0.5)    +
        
        geom_line(data = DP_data, aes(x = time, y = predMode, color = "Longitudinal"), linetype = "solid", linewidth = 4) + 
        geom_point(data = DP_data, aes(x = time, y = predMode, color = "Longitudinal")) +
        geom_text(data = DP_data, aes(x = time, y = predMode, color = "Longitudinal"), label = "L", size = 6, vjust = -0.5)    +
        
        geom_line(data = DP_data, aes(x = time, y = predQuan1, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        geom_line(data = DP_data, aes(x = time, y = predQuan2, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        geom_line(data = DP_data, aes(x = time, y = predQuan3, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        geom_line(data = DP_data, aes(x = time, y = predQuan4, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        geom_line(data = DP_data, aes(x = time, y = predQuan5, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        geom_line(data = DP_data, aes(x = time, y = predQuan6, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        geom_line(data = DP_data, aes(x = time, y = predQuan7, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        geom_line(data = DP_data, aes(x = time, y = predQuan8, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        geom_line(data = DP_data, aes(x = time, y = predQuan9, color = "Longitudinal"), linetype = "dashed", linewidth = 0.4) + 
        
        # Add the shaded area between the two lines
        geom_ribbon(data = DP_data, aes(x = time, ymin = predQuan1, ymax = predQuan2), fill = "#00FFCC", alpha = 0.5) + 
        geom_ribbon(data = DP_data, aes(x = time, ymin = predQuan2, ymax = predQuan3), fill = "#33CC99", alpha = 0.5) + 
        geom_ribbon(data = DP_data, aes(x = time, ymin = predQuan3, ymax = predQuan4), fill = "#009956", alpha = 0.5) + 
        geom_ribbon(data = DP_data, aes(x = time, ymin = predQuan4, ymax = predQuan5), fill = "#003300", alpha = 0.5) + 
        geom_ribbon(data = DP_data, aes(x = time, ymin = predQuan5, ymax = predQuan6), fill = "#006600", alpha = 0.5) + 
        geom_ribbon(data = DP_data, aes(x = time, ymin = predQuan6, ymax = predQuan7), fill = "#009956", alpha = 0.5) + 
        geom_ribbon(data = DP_data, aes(x = time, ymin = predQuan7, ymax = predQuan8), fill = "#33CC99", alpha = 0.5) + 
        geom_ribbon(data = DP_data, aes(x = time, ymin = predQuan8, ymax = predQuan9), fill = "#00FFCC", alpha = 0.5) + 
        
        geom_line(data = DP_data, aes(x = time, y = scale_prob * probType1, color = "Risk probability"), linetype = "solid", linewidth = 1) +
        geom_point(data = DP_data, aes(x = time, y = scale_prob * probType1, color = "Risk probability"), size = 3) + 

        scale_color_manual(name = "Lines",
                           values = c("Longitudinal" = "green",  
                                      "Risk probability" = "black"),
                           guide = guide_legend(title = "Linetype"))  + 
        risk_axis_scale(scale_prob, category_labels) + 
        ylab("Longitudinal biomarker") + xlab("Follow-up time") +   
        scale_x_continuous(breaks = follow_up_breaks)  +
        geom_vline(xintercept = prediction_time, linetype = "solid", color = "brown", linewidth = 1) + 
        geom_hline(yintercept = c(0, scale_prob/5, scale_prob/5*2, scale_prob/5*3, 
                                  scale_prob/5*4, scale_prob), 
                   linetype = "dotted", color = "pink", linewidth = 1.2) +
        theme_bw(base_size = 25)+
        theme(panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              panel.background = element_blank(),
              plot.background = element_blank()) 
      
      
    }else if (length(survival_fit_all$form_conditional_cr) == 0 & !is.null(bio_pred) & is.null(density)){
      ## without competing risks, with longitudinal biomarker information without density plots
      
      DP_data = data.frame(time = prediction_time + horizon, 
                           probType1 = risk.prob.1,
                           predMode = Y_predict_mode,
                           predQuan1 = Y_predict_quantile_1_10,
                           predQuan2 = Y_predict_quantile_2_10,
                           predQuan3 = Y_predict_quantile_3_10,
                           predQuan4 = Y_predict_quantile_4_10,
                           predQuan5 = Y_predict_quantile_5_10,
                           predQuan6 = Y_predict_quantile_6_10,
                           predQuan7 = Y_predict_quantile_7_10,
                           predQuan8 = Y_predict_quantile_8_10,
                           predQuan9 = Y_predict_quantile_9_10)
      
      dp_plot = ggplot() +
        geom_line(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal")) + 
        geom_point(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal")) +
        geom_text(data = DP_data_bio, aes(x = time, y = longitudinal, color = "Longitudinal"), label = "L", size = 4, vjust = -0.5)    +
        
        geom_line(data = DP_data, aes(x = time, y = predMode, color = "Longitudinal"), linetype = "solid", linewidth = 4) + 
        geom_point(data = DP_data, aes(x = time, y = predMode, color = "Longitudinal")) +
        geom_text(data = DP_data, aes(x = time, y = predMode, color = "Longitudinal"), label = "L", size = 6, vjust = -0.5)    +
        
        geom_line(data = DP_data, aes(x = time, y = scale_prob * probType1, color = "Risk probability"), linetype = "solid", linewidth = 1) +
        geom_point(data = DP_data, aes(x = time, y = scale_prob * probType1, color = "Risk probability"), size = 3) + 
        
        scale_color_manual(name = "Lines",
                           values = c("Longitudinal" = "green",  
                                      "Risk probability" = "black"),
                           guide = guide_legend(title = "Linetype"))  + 
        risk_axis_scale(scale_prob, category_labels) + 
        ylab("Longitudinal biomarker") + xlab("Follow-up time") +   
        scale_x_continuous(breaks = follow_up_breaks)  +
        geom_vline(xintercept = prediction_time, linetype = "solid", color = "brown", linewidth = 1) + 
        geom_hline(yintercept = c(0, scale_prob/5, scale_prob/5*2, scale_prob/5*3, 
                                  scale_prob/5*4, scale_prob), 
                   linetype = "dotted", color = "pink", linewidth = 1.2) +
        theme_bw(base_size = 25)+
        theme(panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              panel.background = element_blank(),
              plot.background = element_blank()) 
      
      
    }

  if (!is.null(category_probs)) {
    dp_plot <- dp_plot +
      geom_point(data = category_probs, aes(x = time, y = category, size = prob),
                 color = "green4", alpha = 0.5) +
      ggplot2::scale_size_area(name = "Predicted\nprobability", max_size = 10)
  }

  return(dp_plot)
}

#' Breaks of predictPlot()'s time axis
#'
#' @description One per time unit over a range of 4 to 20 units (years,
#' typically), round values otherwise. The axis had breaks at 0, 1, ..., 15
#' whatever the data: no tick beyond 15, and for times in months or days
#' every tick crowded into the start of the axis.
#' @param limits The axis' range.
#' @return A numeric vector of breaks.
#' @keywords internal
#' @noRd
follow_up_breaks <- function(limits) {
  if (!any(is.finite(limits))) return(numeric(0))
  limits <- range(limits, finite = TRUE)
  span <- diff(limits)
  if (span >= 4 && span <= 20) return(seq(floor(limits[1]), ceiling(limits[2]), by = 1))
  pretty(limits, n = if (span < 4) 6 else 10)
}
