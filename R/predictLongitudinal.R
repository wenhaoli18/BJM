#' Dynamic prediction function for future longitudinal outcomes
#'
#' @description Companion to \code{\link{predictRisk}}, using the same
#' fitted longitudinal (\code{\link{longitudinalSub}}) and survival
#' (\code{\link{survivalSub}}) sub-models, but instead of an event-risk
#' probability this returns a predictive density for a future value of one
#' or more chosen biomarkers (\code{bio_i}) at \code{prediction_time +
#' horizon}, conditional on the subject's observed longitudinal history up
#' to \code{prediction_time} and on survival (being event-free) through
#' \code{prediction_time + horizon}, the time the biomarker is predicted at.
#'
#' This is the single, unified entry point for biomarker-value prediction:
#' \itemize{
#'   \item If \code{bio_i} names \strong{exactly one} biomarker, this
#'   predicts just that biomarker and returns a single
#'   \code{"predictLongitudinal.BJM"} object.
#'   \item If \code{bio_i} names \strong{more than one} biomarker, or is left
#'   at its default \code{NULL} (meaning every biomarker in
#'   \code{long_fit_all}), this instead predicts every requested biomarker
#'   and returns a named list of \code{"predictLongitudinal.BJM"} objects
#'   (classed \code{"predictLongitudinalAll.BJM"}), computing the
#'   bio_i-\strong{independent} part of the pipeline (restricting to at-risk
#'   patients, the survival-side integration grid, and the denominator
#'   conditional density) only \strong{once} and reusing it across every
#'   biomarker, instead of recomputing it once per biomarker. This matters
#'   most under the Gaussian-copula path (see
#'   \code{\link{longitudinalSubCopula}}), where that denominator involves
#'   \code{mvtnorm::pmvnorm()} Monte-Carlo evaluations that are otherwise
#'   the dominant cost of a multi-biomarker prediction run.
#' }
#' See Value for the exact return shape in each case.
#'
#' \code{bio_i} may refer to either \strong{continuous} or \strong{ordinal}
#' biomarkers (see \code{\link{longitudinalSubCopula}}), and a single call
#' may mix both. For an ordinal biomarker, \code{Y_all}/\code{Y_predict} hold
#' integer \emph{category codes} (\code{1:K}, in the fitted factor's
#' \code{levels()}/threshold order) rather than a numeric grid, with
#' \code{Y_all} additionally carrying a \code{"category_labels"} attribute
#' giving the matching level-label strings; \code{bandcount3} is ignored for
#' that biomarker, since its candidate grid is fixed at its category count
#' (see Details).
#'
#' The prediction is conditional on the longitudinal history observed up to
#' \code{prediction_time}: rows of \code{data_predict_all} whose
#' \code{time_variable} is later than \code{prediction_time} are dropped,
#' with a warning, before predicting.
#'
#' \code{bandcount2} (controlling the shared survival-integration grid) and
#' \code{bandcount3} (controlling each biomarker's own candidate-value grid)
#' are auto-tuned separately when left at their default \code{"auto"}, via
#' the doubling-until-stable check described in Details. When \code{bio_i}
#' names more than one biomarker, \code{bandcount2} is resolved \strong{once}
#' using a single representative biomarker (the first one in \code{bio_i}),
#' and \code{bandcount3} is then resolved independently for \strong{every}
#' requested biomarker (their candidate-value grids need not converge at the
#' same resolution) -- except for any \strong{ordinal} biomarker, for which
#' \code{bandcount3} tuning is always skipped (see above) and
#' \code{"bandcount3"} is recorded as \code{NA} for that biomarker.
#'
#' @details
#' There is no universal correct value for \code{bandcount2}/\code{bandcount3}:
#' as a practical check, double both and confirm the results barely change;
#' if they do, keep doubling. By default (\code{bandcount2 = "auto"},
#' \code{bandcount3 = "auto"}), this doubling check is done for you:
#' starting from small built-in values, both are doubled together, and the
#' result is compared to the previous round, until the largest relative
#' change in \code{Y_predict} drops below 1%, or 2 doublings have been
#' tried (so at most 3 calls' worth of work). If it still has not converged
#' by then, a warning reports this and the result at the largest value
#' tried is returned anyway (not an error), so this never silently loops
#' for an unbounded amount of time. Pass an explicit number for either
#' argument to skip auto-tuning it and use a fixed value instead, or call
#' \code{\link{checkBandcountConvergence}()} directly for more control over the
#' tolerance and doubling count. See also
#' \code{vignette("BJM-intro", package = "BJM")} for a worked example.
#'
#' The integration grid, and the candidate-value grid of a continuous
#' biomarker (which spans the observed values of every patient predicted),
#' are shared by all patients predicted in one call, so a patient's value
#' can differ slightly, within the grids' discretization error, depending
#' on which other patients are predicted alongside it.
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
#' A missing biomarker value leaves that measurement out. A patient with no
#' measurement at all of some biomarker up to \code{prediction_time} is
#' predicted from the biomarkers they have (their random effects integrate
#' out the unmeasured biomarker's), and that biomarker is predicted from the
#' others through the correlation of the random effects. A patient without
#' any measurement is predicted from their covariates alone, given survival
#' to \code{prediction_time}, with a warning.
#'
#' @param bio_i Integer vector of biomarkers to predict. May include
#' continuous and/or ordinal biomarkers (see Details). Defaults to
#' \code{NULL}, meaning every biomarker in \code{long_fit_all}. Naming
#' exactly one biomarker returns a single result rather than a list of one
#' -- see Value.
#' @param data_predict_all This involves a collection of \code{data.frame}
#' objects for dynamic prediction, each corresponding to a distinct
#' longitudinal outcome. These data frames should contain the variables
#' specified in \code{long_sub_fixed} and \code{long_sub_random}. Utilizing
#' a list structure allows for the incorporation of multiple longitudinal
#' outcomes, each potentially following different measurement protocols.
#' In instances where all longitudinal outcomes are recorded at identical
#' time points across patients, a singular \code{data.frame} object may
#' be used in a \code{list}. Alternatively, a single bare \code{data.frame}
#' (not wrapped in a list) may be supplied directly; it is then reused for
#' every longitudinal outcome. It is presumed that each data frame is
#' structured in a long format.
#' @param long_fit_all Outputs from the model fitting process using the
#' \code{nlme} package, encompassing the results and parameters obtained
#' from the analysis.
#' @param survival_fit_all Results and parameters generated from the model
#' fitting procedure, utilizing the \code{coxph} function. These outputs
#' include the comprehensive findings and variables derived from the
#' analysis.
#' @param prediction_time Time used to make the prediction
#' @param horizon Prediction horizon
#' @param time_variable The name of time variable in linear mixed model.
#' @param survival_variable_all The name of the transformed time-to-event
#' outcomes variable.
#' @param survival_trans_function The transformation function used for
#' time-to-event outcomes, in the order of \code{survival_variable_all}.
#' @param bandcount2 The number of grid points spanning
#' \code{[prediction_time + horizon, upper_bound]}, where \code{upper_bound}
#' is set internally as the earliest time by which every at-risk patient's
#' model-based probability of still being event-free (given event-free at
#' \code{prediction_time + horizon}) has dropped below \code{1e-4}; this
#' approximates integrating out to infinity for the denominator that normalizes the predicted density. A wider follow-up
#' range needs a larger \code{bandcount2} to keep the grid spacing
#' comparable. Defaults to \code{"auto"} (see Details).
#' @param bandcount3 The number of points in the candidate-biomarker-value
#' grid (\code{Y_all}) used to build the predicted density
#' (\code{Y_density}) and locate its mode (\code{Y_predict}). This controls
#' the resolution of the density curve, not a time integral; increase it if
#' the density looks jagged or \code{Y_predict} jumps erratically between
#' nearby grid points. Defaults to \code{"auto"} (see Details). Ignored for
#' an ordinal biomarker (see Details) -- that candidate grid is always the
#' biomarker's fixed category count.
#'
#' @param n_cores Number of CPU cores. With an ordinal biomarker the
#' prediction's cost is per patient, and the patients are spread over
#' \code{n_cores} cores with \code{parallel::mclapply()}; this is only
#' parallel on Unix-like systems (Linux, macOS), and runs serially on
#' Windows. The result is exactly the same for any \code{n_cores}. With
#' continuous biomarkers only, predictions are fast and \code{n_cores} has
#' no effect. Defaults to \code{1}.
#' @return If \code{bio_i} names exactly one biomarker: an object of class
#' \code{"predictLongitudinal.BJM"}, a named list with elements:
#' \describe{
#'   \item{Y_predict}{A vector, one entry per at-risk patient (named by
#'   patient id), giving the MAP (most
#'   likely) predicted value of the biomarker at \code{prediction_time +
#'   horizon}. For an ordinal biomarker, this is an integer category code
#'   (see Details), not a raw value.}
#'   \item{Y_density}{A probability matrix whose rows correspond to the
#'   candidate biomarker values in \code{Y_all} and whose columns correspond
#'   to individual patients; each entry is the dynamically predicted
#'   density of the biomarker taking that value. For an ordinal biomarker,
#'   each row is instead that category's predicted probability.}
#'   \item{Y_all}{The grid of candidate biomarker values used to build
#'   \code{Y_density}. For an ordinal biomarker, this is the vector of
#'   integer category codes \code{1:K}, carrying a \code{"category_labels"}
#'   attribute with the matching level-label strings (see Details).}
#' }
#' Otherwise (\code{bio_i} names more than one biomarker, or is \code{NULL}):
#' a named list of such objects, one per requested biomarker, named by that
#' biomarker's response-variable name; with attributes \code{"bandcount2"}
#' (the single resolved/used \code{bandcount2}) and \code{"bandcount3"} (a
#' named numeric vector of the resolved/used \code{bandcount3} for each
#' biomarker, or \code{NA} for an ordinal biomarker). Classed
#' \code{"predictLongitudinalAll.BJM"}.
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
#' # A single biomarker -> a single predictLongitudinal.BJM result
#' Y_predict = predictLongitudinal(bio_i = 1, data_predict_all, long_fit_all,
#'                                 survival_fit_all, prediction_time = 3,
#'                                 horizon = 3, time_variable = "year",
#'                                 survival_variable_all, survival_trans_function,
#'                                 bandcount2 = 40, bandcount3 = 400)
#'
#' # Multiple biomarkers (or bio_i = NULL for all of them) -> a named list
#' Y_predict_all = predictLongitudinal(bio_i = NULL, data_predict_all, long_fit_all,
#'                                     survival_fit_all, prediction_time = 3,
#'                                     horizon = 3, time_variable = "year",
#'                                     survival_variable_all, survival_trans_function,
#'                                     bandcount2 = 40, bandcount3 = 400)
#'
#' }
#'
#' @seealso \code{\link{plot.predictLongitudinal.BJM}}: \code{plot()} of the result
#'   draws the predicted trajectory.
#' @keywords internal
#' @export
predictLongitudinal <- function(bio_i = NULL, data_predict_all, long_fit_all, survival_fit_all,
                                 prediction_time, horizon, time_variable,
                                 survival_variable_all, survival_trans_function,
                                 bandcount2 = "auto", bandcount3 = "auto", n_cores = 1) {
  assert_positive_integer(n_cores, "n_cores")
  ### read by patient_lapply() in the copula density functions
  old_options <- options(BJM.n_cores = n_cores)
  on.exit(options(old_options), add = TRUE)

  if (!is.null(bio_i) && length(bio_i) == 1) {
    return(dynamicPredictionBio(bio_i, data_predict_all, long_fit_all, survival_fit_all,
                                 prediction_time, horizon, time_variable,
                                 survival_variable_all, survival_trans_function,
                                 bandcount2, bandcount3))
  }

  dynamicPredictionBioAll(bio_i, data_predict_all, long_fit_all, survival_fit_all,
                           prediction_time, horizon, time_variable,
                           survival_variable_all, survival_trans_function,
                           bandcount2, bandcount3)
}
