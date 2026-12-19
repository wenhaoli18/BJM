#' Run a plotting call written in the sub-model form
#'
#' @description \code{predictPlot()}, \code{riskPlot()},
#' \code{performancePlot()}, \code{calibrationPlot()} and
#' \code{simulateTrajectory()} take a
#' \code{\link{fitBJM}} fit first, then the data. A call that does not start
#' with a fit -- the data first, then the two sub-models, as in BJM 0.3.1 --
#' is matched again, as written, against the earlier signature, which
#' \code{fun} keeps, so that positional calls keep working.
#' @param fun The function with the earlier signature.
#' @param call The call, from \code{sys.call()} in the plotting function.
#' @param env The frame the call was made from.
#' @noRd
submodel_form <- function(fun, call, env) {
  call[[1]] <- fun
  eval(call, env)
}

#' Whether a plotting call starts with a fitBJM fit
#' @noRd
fit_first <- function(fit_missing, fit) {
  !fit_missing && inherits(fit, "fitBJM")
}

#' Check a logical flag
#' @noRd
assert_flag <- function(x, arg_name) {
  if (!is.logical(x) || length(x) != 1 || is.na(x)) {
    stop(sprintf("`%s` must be TRUE or FALSE.", arg_name), call. = FALSE)
  }
  invisible(x)
}
