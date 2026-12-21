#' Deprecated functions in BJM
#'
#' @description \code{fitImputedBJM()} was renamed \code{\link{fitBJM}}: it
#' fits the whole backward joint model, and with the default
#' \code{method = "em"} nothing is imputed. It still works, with a
#' deprecation warning, and passes its arguments to \code{fitBJM()}.
#'
#' \code{\link{fitIntervalBJM}()} is now \code{fitBJM(..., event_time = ,
#' method = "sem")}; its own page still describes the stochastic EM. It
#' still works, with a deprecation warning.
#'
#' \code{spaghettiPlot()} is now \code{\link{cmtPlot}(type = "individual")},
#' which can also draw only the patients behind the conditional mean
#' trajectories. It still works, with a deprecation warning.
#' @param ... Passed to \code{\link{fitBJM}}.
#' @param data_plot_all,bio_variable,time_variable,id_variable,survival_variable,event_type_variable,align,n_subjects,smooth,alpha
#'   As for \code{\link{cmtPlot}}.
#' @return The \code{\link{fitBJM}} fit; for \code{spaghettiPlot()}, the
#'   \code{ggplot} object.
#' @name BJM-deprecated
#' @keywords internal
NULL

#' @rdname BJM-deprecated
#' @export
fitImputedBJM <- function(...) {
  .Deprecated("fitBJM", package = "BJM")
  fitBJM(...)
}

#' @rdname BJM-deprecated
#' @export
spaghettiPlot <- function(data_plot_all, bio_variable, time_variable, id_variable = "id",
                          survival_variable = NULL, event_type_variable = NULL,
                          align = c("baseline", "event"), n_subjects = NULL,
                          smooth = TRUE, alpha = 0.3) {
  .Deprecated(msg = "spaghettiPlot() is deprecated; use cmtPlot(type = \"individual\").",
              package = "BJM")
  cmtPlot(data_plot_all, bio_variable = bio_variable, time_variable = time_variable,
          id_variable = id_variable, survival_variable = survival_variable,
          event_type_variable = event_type_variable, type = "individual",
          align = match.arg(align), n_subjects = n_subjects, smooth = smooth, alpha = alpha)
}
