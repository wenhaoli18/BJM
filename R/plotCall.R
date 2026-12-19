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
#' @param first The value of the plotting function's first argument, if it
#'   was given; it has been evaluated to see whether it is a fit, and is put
#'   in the call in place of its expression, so that the expression is not
#'   evaluated twice (a \code{sample()} in it would draw again).
#' @noRd
submodel_form <- function(fun, call, env, first) {
  call[[1]] <- fun
  if (!missing(first) && length(call) > 1) {
    args <- as.list(call)[-1]
    arg_names <- names(args)
    if (is.null(arg_names)) arg_names <- rep("", length(args))
    ### the argument bound to `fit`: named so, or else the first unnamed one
    ### (not one passed on through `...`, which is left alone)
    pos <- match("fit", arg_names)
    if (is.na(pos)) pos <- which(arg_names == "")[1]
    if (!is.na(pos) && !identical(args[[pos]], quote(...))) {
      call[[pos + 1]] <- first
    }
  }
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
