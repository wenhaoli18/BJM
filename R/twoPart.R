#' Check the long-term survivors' formulas of a two-part fit
#'
#' @description Helper for \code{\link{fitBJM}} with \code{long_sub_lts}:
#' one fixed-effects formula per biomarker, with the biomarker's response
#' and none of the event-time variables (the event time, its
#' transformations in \code{survival_variable_all}, the event type), as the
#' long-term survivors' sub-model describes \eqn{Y} given only
#' \eqn{T > \tau}; and one random-effects formula per biomarker, by
#' default the main sub-model's, grouped by the same subject id.
#' @param long_sub_lts,long_sub_lts_random The formulas given to
#'   \code{fitBJM()} (a formula or a list).
#' @param long_sub_fixed,long_sub_random The main sub-model's formulas
#'   (lists).
#' @param excluded The event-time variables.
#' @param id The subject id.
#' @return A list with \code{long_sub_fixed} and \code{long_sub_random}, one
#'   formula per biomarker.
#' @keywords internal
two_part_formulas <- function(long_sub_lts, long_sub_lts_random, long_sub_fixed, long_sub_random, excluded, id) {
  M <- length(long_sub_fixed)
  as_list <- function(x) if (inherits(x, "formula")) list(x) else x
  fixed <- as_list(long_sub_lts)
  random <- if (is.null(long_sub_lts_random)) long_sub_random else as_list(long_sub_lts_random)
  assert_all_formulas(fixed, "long_sub_lts")
  assert_all_formulas(random, "long_sub_lts_random")
  if (length(fixed) != M || length(random) != M) {
    stop(sprintf(paste0("`long_sub_lts` and `long_sub_lts_random` need one formula per biomarker (%d), as ",
                        "long_sub_fixed has."), M), call. = FALSE)
  }
  for (m in seq_len(M)) {
    if (length(fixed[[m]]) != 3 || !identical(fixed[[m]][[2]], long_sub_fixed[[m]][[2]])) {
      stop(sprintf("`long_sub_lts[[%d]]` must have the response of long_sub_fixed[[%d]], `%s`.", m, m,
                   deparse(long_sub_fixed[[m]][[2]])), call. = FALSE)
    }
    used <- intersect(c(all.vars(fixed[[m]]), all.vars(random[[m]])), excluded)
    if (length(used) > 0) {
      stop(sprintf(paste0(
        "`long_sub_lts[[%d]]` uses %s: the long-term survivors' sub-model describes the biomarkers given only ",
        "that the event comes after event_time_cap, so it cannot depend on the event time or type."),
        m, paste0("`", used, "`", collapse = ", ")), call. = FALSE)
    }
    group <- as.character(nlme::splitFormula(random[[m]], "|")[[2]])[2]
    if (!identical(group, id)) {
      stop(sprintf("`long_sub_lts_random[[%d]]` must group by `%s`, as long_sub_random does.", m, id),
           call. = FALSE)
    }
  }
  list(long_sub_fixed = fixed, long_sub_random = random)
}

#' Is a longitudinal sub-model a two-part one?
#'
#' @description A \code{\link{fitBJM}} fit with \code{long_sub_lts} holds the
#' long-term survivors' sub-model in \code{long_fit_all$lts}: it describes
#' the biomarkers of a patient whose event comes after
#' \code{long_fit_all$event_time_cap}, \eqn{\tau}.
#' @param long_fit_all A longitudinal sub-model.
#' @return \code{TRUE} or \code{FALSE}.
#' @keywords internal
is_two_part <- function(long_fit_all) is.list(long_fit_all) && !is.null(long_fit_all[["lts"]])

#' Refuse a computation a two-part fit does not support
#'
#' @param long_fit_all A longitudinal sub-model.
#' @param what What the user called, for the message: a function, or
#'   \code{predict(type = ...)} when \code{predict()} calls it.
#' @return Invisibly \code{TRUE}; an error for a two-part fit.
#' @keywords internal
assert_not_two_part <- function(long_fit_all, what) {
  if (is_two_part(long_fit_all)) {
    stop(sprintf(paste0(
      "%s does not support a two-part fit (fitBJM() with long_sub_lts) yet; predict() with ",
      "type = \"risk\" or \"longitudinal\" does."), what), call. = FALSE)
  }
  invisible(TRUE)
}

#' Keep a two-part prediction within the main sub-model's range
#'
#' @description A two-part fit describes the biomarkers given the event
#' time up to \eqn{\tau} and given only \eqn{T > \tau} beyond, so it
#' predicts events, and biomarkers given survival, up to \eqn{\tau}: how a
#' patient's risk is spread beyond \eqn{\tau} is not in the model (Li et
#' al., predictions within \eqn{s + \Delta \le \tau}).
#' @param long_fit_all A longitudinal sub-model.
#' @param end The last time predicted.
#' @param what The argument(s) that set it, for the message.
#' @return Invisibly \code{TRUE}; an error past \eqn{\tau}.
#' @keywords internal
assert_two_part_window <- function(long_fit_all, end, what = "prediction_time + horizon") {
  if (!is_two_part(long_fit_all)) return(invisible(TRUE))
  tau <- long_fit_all$event_time_cap
  if (end > tau * (1 + 1e-8)) {
    stop(sprintf(paste0(
      "%s = %g is beyond event_time_cap = %g of this two-part fit: beyond it the fit describes the ",
      "biomarkers given only that the event comes after %g, not when, so it predicts up to %g."),
      what, end, tau, tau, tau), call. = FALSE)
  }
  invisible(TRUE)
}

#' Log densities of the biomarkers in a two-part fit
#'
#' @description Used by \code{conditionalYT()}, \code{conditionalYDT()},
#' \code{conditionalYTBio()} and \code{conditionalYDTBio()} for a two-part
#' fit: at an event time \eqn{t \le \tau} the main sub-model's density
#' \eqn{f(Y \mid T = t)}, and beyond \eqn{\tau} (the open cell of the
#' event-time grid, evaluated at \code{Inf}; see
#' \code{prepare_infinity_grid()}) the long-term survivors' density
#' \eqn{f(Y \mid T > \tau)}, which does not depend on \eqn{t} (nor on the
#' event type) and is computed once.
#' @param long_fit_all The two-part sub-model.
#' @param l_i Event times.
#' @param main_dens A function of a sub-model and event times giving the
#'   log densities, as the calling function does: a list (one element per
#'   event type) of matrices with one row per event time, or of lists of
#'   such matrices.
#' @param lts_dens A function of a sub-model giving its log densities in the
#'   same layout, with one row.
#' @return The log densities, one row per element of \code{l_i}.
#' @keywords internal
two_part_logdens <- function(long_fit_all, l_i, main_dens, lts_dens) {
  tau <- long_fit_all$event_time_cap
  beyond <- l_i > tau
  main <- long_fit_all
  main$lts <- NULL
  main_out <- if (any(!beyond)) main_dens(main, l_i[!beyond])
  if (!any(beyond)) return(main_out)
  lts_out <- lts_dens(long_fit_all[["lts"]])
  fill <- function(lts_m, main_m) {
    if (is.list(lts_m)) return(Map(fill, lts_m, if (is.null(main_m)) list(NULL) else main_m))
    out <- matrix(NA_real_, length(l_i), ncol(lts_m))
    if (!is.null(main_m)) out[!beyond, ] <- main_m
    out[beyond, ] <- lts_m[rep(1, sum(beyond)), , drop = FALSE]
    out
  }
  fill(lts_out, main_out)
}

#' Variables a biomarker's rows need for its densities
#'
#' @description The variables of biomarker \code{i}'s fixed- and
#' random-effects formulas and the subject id; for a two-part fit, also
#' those of the long-term survivors' formulas, as the same rows enter both
#' densities. Used to drop incomplete rows (\code{drop_missing_longitudinal()},
#' \code{split_no_measurement()}).
#' @param long_fit_all A longitudinal sub-model.
#' @param i The biomarker.
#' @param id The subject id.
#' @return A character vector.
#' @keywords internal
longitudinal_row_vars <- function(long_fit_all, i, id) {
  vars <- unique(c(all.vars(long_fit_all$long_sub_fixed[[i]]), all.vars(long_fit_all$long_sub_random[[i]]), id))
  if (is_two_part(long_fit_all)) {
    lts <- long_fit_all[["lts"]]
    vars <- union(vars, c(all.vars(lts$long_sub_fixed[[i]]), all.vars(lts$long_sub_random[[i]])))
  }
  vars
}
