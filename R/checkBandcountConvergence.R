#' Check whether bandcount1/bandcount2/bandcount3 are large enough
#'
#' @description \code{predictRisk()}/\code{predictLongitudinal()}
#' approximate the integrals behind the predicted risk probabilities (and,
#' for \code{predictLongitudinal()}, the predicted biomarker density) with a
#' finite grid, controlled by \code{bandcount1}/\code{bandcount2}/
#' \code{bandcount3}. There is no universal correct value: too few grid
#' points silently bias the answer, and too many just cost more time, and
#' the right value depends on the data (e.g. how wide the follow-up range
#' is). Rather than guess, or auto-loop until some tolerance is met --
#' which multiplies runtime unpredictably, especially for
#' \code{predictLongitudinal()}'s nested \code{bandcount2} x
#' \code{bandcount3} grid -- this runs the prediction once at the
#' bandcount value(s) you supply, once more with those value(s) scaled up,
#' and reports the largest relative change between the two, so you can see
#' whether you have already converged or need to increase the checked
#' bandcount(s) and re-run. It costs exactly 2 calls to \code{predict_fun},
#' regardless of how many times you invoke it.
#'
#' @param predict_fun The prediction function to check: \code{predict},
#' with a \code{\link{fitBJM}} fit as the first argument in \code{...},
#' or \code{predictRisk} or \code{predictLongitudinal} themselves (not a
#' string, and not \code{predictPlot()}/\code{riskPlot()}, which return a
#' plot rather than the underlying numeric predictions this function
#' compares). With \code{predict}, \code{type = "risk"} (the default)
#' checks the bandcounts of \code{predictRisk()} and
#' \code{type = "longitudinal"} those of \code{predictLongitudinal()}. For
#' a longitudinal prediction, forward a \code{bio_i} (via \code{...}) that
#' names exactly \strong{one} biomarker -- this function only supports
#' comparing a single biomarker's prediction at a time (see \code{...}).
#' @param ... Arguments to forward to \code{predict_fun}, exactly as you
#' would call it directly, except for the bandcount argument(s) being
#' checked, which are supplied separately via \code{bandcount_args}. Any
#' bandcount argument of \code{predict_fun} not named in
#' \code{bandcount_args} must still be supplied here (it is held fixed at
#' that value for both calls).
#' @param bandcount_args A named list giving the bandcount value(s) to
#' check, e.g. \code{list(bandcount1 = 10, bandcount2 = 40)}. Every element
#' is scaled by \code{multiplier} for the second call. To isolate which
#' bandcount is driving instability, check one at a time (e.g.
#' \code{list(bandcount2 = 40)}, with \code{bandcount3} passed as a fixed
#' value via \code{...}), rather than checking all of them together.
#' @param multiplier Factor the checked bandcount value(s) are scaled by
#' for the second call. Must be greater than 1. Defaults to \code{2}
#' (doubling).
#' @param tol Relative-change tolerance below which the result is reported
#' as converged. Defaults to \code{0.01} (1%).
#'
#' @return An object of class \code{"checkBandcountConvergence.BJM"}, a
#' named list with elements:
#' \describe{
#'   \item{base_bandcount}{The bandcount value(s) checked, as supplied in
#'   \code{bandcount_args}.}
#'   \item{scaled_bandcount}{\code{base_bandcount} scaled by
#'   \code{multiplier}.}
#'   \item{tol}{The relative-change tolerance used to decide \code{converged}.}
#'   \item{by_field}{A named numeric vector giving the largest relative
#'   change, per comparable output field (e.g. \code{risk_prob_1},
#'   \code{Y_predict}), between the base and scaled call.}
#'   \item{max_rel_diff}{The largest value in \code{by_field}, or \code{NA}
#'   if there was no comparable output (e.g. \code{horizon <= 0}).}
#'   \item{converged}{\code{TRUE} if \code{max_rel_diff < tol}, \code{FALSE}
#'   if not, \code{NA} if there was nothing to compare.}
#'   \item{base_result}{The full result of calling \code{predict_fun} at
#'   \code{base_bandcount}.}
#'   \item{scaled_result}{The full result of calling \code{predict_fun} at
#'   \code{scaled_bandcount}.}
#' }
#' Printing the object summarizes these fields.
#'
#' @examples
#'
#' \donttest{
#' data(pbc3)
#' fit <- fitBJM(pbc3[!duplicated(pbc3$id), ], pbc3, Surv(years, status3) ~ age + sex,
#'               long_sub_fixed = serBilir ~ year + age + sex + I(exp(-years / 5)) +
#'                 I(year * exp(-years / 5)),
#'               long_sub_random = ~ year | id, time_variable = "year")
#' history <- pbc3[pbc3$id == 2 & pbc3$year <= 3, ]
#'
#' # Check bandcount1/bandcount2 together: are they both already large enough?
#' check <- checkBandcountConvergence(
#'   predict, fit, newdata = history, prediction_time = 3, horizon = 3,
#'   bandcount_args = list(bandcount1 = 10, bandcount2 = 10)
#' )
#' print(check)
#'
#' # bandcount3 of the predicted biomarker density, bandcount2 held fixed
#' checkBandcountConvergence(
#'   predict, fit, newdata = history, prediction_time = 3, horizon = 2,
#'   type = "longitudinal", bio_i = 1, bandcount2 = 40,
#'   bandcount_args = list(bandcount3 = 50)
#' )
#'
#' # the same check as the first, on the sub-models
#' checkBandcountConvergence(
#'   predictRisk, history, fit$long_fit_all, fit$survival_fit_all,
#'   prediction_time = 3, horizon = 3, time_variable = "year",
#'   survival_variable_all = NULL, survival_trans_function = NULL,
#'   bandcount_args = list(bandcount1 = 10, bandcount2 = 10)
#' )
#' }
#'
#' @keywords internal
#' @export
checkBandcountConvergence <- function(predict_fun, ..., bandcount_args, multiplier = 2, tol = 0.01) {
  is_predict_risk <- identical(predict_fun, predictRisk)
  is_predict_longitudinal <- identical(predict_fun, predictLongitudinal)
  is_predict_fit <- identical(predict_fun, stats::predict)
  if (!is_predict_risk && !is_predict_longitudinal && !is_predict_fit) {
    stop(paste(
      "`predict_fun` must be `predict` (with a fitBJM() fit), `predictRisk` or `predictLongitudinal`",
      "(the function itself, not a string, and not `predictPlot`/`riskPlot`,",
      "which return a plot rather than the underlying numeric predictions",
      "this function compares)."
    ), call. = FALSE)
  }
  predict_fun_name <- if (is_predict_risk) "predictRisk()" else "predictLongitudinal()"
  bandcount_fun <- predict_fun
  if (is_predict_fit) {
    ### predict(fit, ...): the bandcounts are those of the function its
    ### `type` calls
    dots <- list(...)
    unnamed <- if (is.null(names(dots))) seq_along(dots) else which(names(dots) == "")
    fit <- if ("object" %in% names(dots)) dots$object else if (length(unnamed)) dots[[unnamed[1]]]
    if (!inherits(fit, "fitBJM")) {
      stop("With `predict_fun = predict`, pass a fitBJM() fit next, as to predict() itself.", call. = FALSE)
    }
    type <- if (is.null(dots$type)) "risk" else dots$type
    if (!identical(type, "risk") && !identical(type, "longitudinal")) {
      stop("With `predict_fun = predict`, `type` must be \"risk\" or \"longitudinal\": ",
           "type = \"event_time_distribution\" has no bandcounts to check, and ",
           "type = \"recurrent_count\" is a simulation.", call. = FALSE)
    }
    is_predict_longitudinal <- type == "longitudinal"
    bandcount_fun <- if (is_predict_longitudinal) predictLongitudinal else predictRisk
    predict_fun_name <- sprintf("predict(type = \"%s\"), i.e. %s()", type,
                                if (is_predict_longitudinal) "predictLongitudinal" else "predictRisk")
  }

  if (!is.list(bandcount_args) || length(bandcount_args) == 0 ||
      is.null(names(bandcount_args)) || any(names(bandcount_args) == "")) {
    stop("`bandcount_args` must be a non-empty named list, e.g. list(bandcount1 = 10, bandcount2 = 40).", call. = FALSE)
  }
  valid_names <- grep("^bandcount", names(formals(bandcount_fun)), value = TRUE)
  bad_names <- setdiff(names(bandcount_args), valid_names)
  if (length(bad_names) > 0) {
    stop(sprintf(
      "`bandcount_args` names %s are not bandcount argument(s) of %s; valid options are: %s.",
      paste(sprintf("`%s`", bad_names), collapse = ", "), predict_fun_name, paste(valid_names, collapse = ", ")
    ), call. = FALSE)
  }
  not_positive_scalar <- !vapply(bandcount_args, function(x) is.numeric(x) && length(x) == 1 && !is.na(x) && x > 0, logical(1))
  if (any(not_positive_scalar)) {
    stop(sprintf("`bandcount_args$%s` must be a single positive number.",
                 names(bandcount_args)[which(not_positive_scalar)[1]]), call. = FALSE)
  }
  assert_scalar_numeric(multiplier, "multiplier", positive = TRUE)
  if (multiplier <= 1) {
    stop("`multiplier` must be greater than 1, so the scaled call actually checks a larger bandcount.", call. = FALSE)
  }
  assert_scalar_numeric(tol, "tol", positive = TRUE)

  extra_args <- list(...)
  scaled_bandcount_args <- lapply(bandcount_args, function(x) x * multiplier)

  base_result <- do.call(predict_fun, c(extra_args, bandcount_args))
  if (is_predict_longitudinal && inherits(base_result, "predictLongitudinalAll.BJM")) {
    # predictLongitudinal() returns this (nested-list) shape when `bio_i`
    # names more than one biomarker, or is left NULL -- max_relative_diff()
    # below only compares flat numeric fields, so a nested-list result would
    # silently yield nothing comparable rather than a useful check. Caught
    # here, before the (redundant) second call, rather than left to produce
    # a confusing all-NA/"could not compare" result.
    stop(paste(
      "The longitudinal prediction returned a multi-biomarker result",
      "(`bio_i` named more than one biomarker, or was left NULL).",
      "checkBandcountConvergence() only supports checking one biomarker at a",
      "time: pass a `bio_i` (via `...`) that names exactly one biomarker."
    ), call. = FALSE)
  }
  scaled_result <- do.call(predict_fun, c(extra_args, scaled_bandcount_args))

  # See max_relative_diff() for which fields are comparable and why.
  comparison <- max_relative_diff(base_result, scaled_result)
  by_field <- comparison$by_field
  max_rel_diff <- comparison$max
  converged <- if (is.na(max_rel_diff)) NA else (max_rel_diff < tol)

  out <- list(
    base_bandcount = bandcount_args,
    scaled_bandcount = scaled_bandcount_args,
    tol = tol,
    by_field = by_field,
    max_rel_diff = max_rel_diff,
    converged = converged,
    base_result = base_result,
    scaled_result = scaled_result
  )
  class(out) <- "checkBandcountConvergence.BJM"
  out
}

#' @export
print.checkBandcountConvergence.BJM <- function(x, ...) {
  format_bandcount <- function(b) paste(names(b), unlist(b), sep = " = ", collapse = ", ")
  cat("Bandcount convergence check\n")
  cat(sprintf("  base:   %s\n", format_bandcount(x$base_bandcount)))
  cat(sprintf("  scaled: %s\n", format_bandcount(x$scaled_bandcount)))
  if (length(x$by_field) > 0) {
    for (field in names(x$by_field)) {
      cat(sprintf("  max relative change in %s: %s\n", field, format(x$by_field[[field]], digits = 3)))
    }
  }
  if (is.na(x$converged)) {
    cat("  Could not compare (no comparable numeric output was returned, e.g. horizon <= 0).\n")
  } else if (x$converged) {
    cat(sprintf(
      "  Converged: max relative change (%s) is below tol (%s); the base bandcount value(s) look adequate.\n",
      format(x$max_rel_diff, digits = 3), format(x$tol, digits = 3)
    ))
  } else {
    cat(sprintf(
      "  NOT converged: max relative change (%s) exceeds tol (%s); consider increasing the checked bandcount(s) and re-running.\n",
      format(x$max_rel_diff, digits = 3), format(x$tol, digits = 3)
    ))
  }
  invisible(x)
}
