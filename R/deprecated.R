#' Deprecated functions in BJM
#'
#' @description \code{fitImputedBJM()} was renamed \code{\link{fitBJM}}: it
#' fits the whole backward joint model, and with the default
#' \code{method = "em"} nothing is imputed. It still works, with a
#' deprecation warning, and passes its arguments to \code{fitBJM()}.
#' @param ... Passed to \code{\link{fitBJM}}.
#' @return The \code{\link{fitBJM}} fit.
#' @name BJM-deprecated
#' @keywords internal
NULL

#' @rdname BJM-deprecated
#' @export
fitImputedBJM <- function(...) {
  .Deprecated("fitBJM", package = "BJM")
  fitBJM(...)
}
