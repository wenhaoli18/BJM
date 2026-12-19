#' Plot conditional mean trajectories (CMT)
#'
#' @description With \code{type = "mean"} (the default), this function draws
#' the Conditional Mean Trajectories (CMT) plot: the mean biomarker trajectory of the patients whose event happened in
#' the window \code{(condi_time2event - event_window, condi_time2event]}. The
#' time from the first measurement up to \code{condi_time2event} is cut into
#' consecutive intervals of length \code{interval_time}; each point is the mean
#' of those patients' biomarker values measured within one interval, plotted at
#' the interval's end, and a straight line is fitted through the points. With
#' competing risks there is one trajectory per event type.
#'
#' All times -- \code{time_variable}, \code{survival_variable},
#' \code{condi_time2event}, \code{event_window} and \code{interval_time} -- are
#' in the units of the data (years, months, days, ...), and the time axis shows
#' \code{time_variable} on that scale, labelled with its name.
#'
#' With \code{type = "individual"} it draws one line per patient instead,
#' each patient's raw biomarker history, coloured by
#' \code{event_type_variable} (or \code{status_variable}) with a LOESS mean
#' trajectory per group. With \code{condi_time2event} it draws the patients
#' the mean trajectories are computed from; with \code{condi_time2event =
#' NULL}, every patient. \code{align = "event"} plots the biomarker against
#' the time left until the patient's event or censoring
#' (\code{survival_variable - time_variable}, so 0 is the event, at the left
#' edge): the backward joint model's view of the biomarker. This replaces
#' \code{spaghettiPlot()}, now deprecated.
#'
#' For the mean trajectories, only patients with an observed event enter: with competing risks, those
#' whose \code{event_type_variable} equals one of \code{event_type}; without,
#' those whose \code{status_variable} is not 0. Without competing risks and
#' with \code{status_variable = NULL}, patients are selected by their survival
#' time alone, so censored ones are included too, with a warning. An interval
#' without any measurement is left out rather than filled in.
#'
#' @param data_plot_all A \code{data.frame} that includes the biomarker used for plotting.
#' It is utilized to plot conditional mean trajectories (CMT).
#' @param condi_time2event Event time the patients are selected around. If
#' \code{NULL} (the default), the mean trajectories are drawn around the
#' midpoint of the observed range of \code{time_variable} in
#' \code{data_plot_all}, and the individual trajectories of every patient.
#' @param event_type_variable Competing risks variable indicator name. Set to NULL if
#' there are no competing risks. With \code{type = "individual"}, any
#' variable constant within each patient (an event indicator, say) to colour
#' the patients by.
#' @param event_type A vector containing the values of \code{event_type_variable}
#' for the event types to plot (at least two for the mean trajectories; with
#' \code{type = "individual"}, \code{NULL} keeps every value).
#' @param bio_variable Name of the biomarker variable used for plotting.
#' @param time_variable The name of time variable in linear mixed model.
#' @param survival_variable Name of the time-to-event outcomes variable.
#' Needed for the mean trajectories, and for the individual ones when
#' \code{condi_time2event} is given or \code{align = "event"}.
#' @param interval_time Length of the intervals the follow-up is cut into, in the
#' units of \code{time_variable}.
#' @param id_variable Name of the patient ID column in \code{data_plot_all}. Default is \code{"id"}.
#' @param status_variable Without competing risks, the name of the event
#' indicator (0 = censored), so that only patients with an event are used.
#' Ignored with competing risks.
#' @param event_window Width of the window of event times before
#' \code{condi_time2event} that a patient's event must fall in, in the units of
#' \code{survival_variable}. Default 1 (one year for data in years; use e.g. 12
#' for months or 365 for days).
#' @param type \code{"mean"} (the default) for the conditional mean
#' trajectories, \code{"individual"} for one line per patient.
#' @param align \code{type = "individual"} only: \code{"baseline"} (the
#' default) plots against \code{time_variable}, \code{"event"} against
#' the time until the event, \code{survival_variable - time_variable}.
#' @param n_subjects \code{type = "individual"} only: number of patients
#' to draw, sampled at random (call \code{set.seed()} first for a
#' reproducible sample); \code{NULL} (the default) draws them all. The
#' smoothed means use the drawn patients only.
#' @param smooth \code{type = "individual"} only: overlay a LOESS mean
#' trajectory per group. Default \code{TRUE}.
#' @param alpha \code{type = "individual"} only: transparency of the
#' individual lines. Default \code{0.3}.
#'
#' @return A \code{ggplot} object: the conditional mean trajectories, or
#' the individual ones.
#'
#' @examples
#'
#' # example without competing risks
#'
#' data(pbc3)
#'
#' pbc.cmt <- cmtPlot(data_plot_all = pbc3, condi_time2event = 5,
#'    event_type_variable = NULL, event_type = NULL,
#'    bio_variable = "serBilir", time_variable = "year",
#'    survival_variable = "years",
#'    interval_time = 1/12, status_variable = "status3"
#' )
#'
#' pbc.cmt
#'
#' @examples
#'
#' # example with competing risks
#'
#' data(pbc3)
#'
#' pbc.cmt.cr <- cmtPlot(pbc3, condi_time2event = 5,
#'    event_type_variable = 'status4', event_type = c("0", "1"),
#'    bio_variable = "albumin", time_variable = "year",
#'    survival_variable = "years",
#'    interval_time = 1/4
#' )
#'
#' pbc.cmt.cr
#'
#' @examples
#'
#' # every patient's trajectory, coloured by death (1) or not (0)
#' cmtPlot(pbc3, bio_variable = "serBilir", time_variable = "year",
#'    event_type_variable = "status2", type = "individual")
#'
#' # aligned at each patient's event or censoring time
#' cmtPlot(pbc3, bio_variable = "serBilir", time_variable = "year",
#'    survival_variable = "years", event_type_variable = "status2",
#'    type = "individual", align = "event")
#'
#' # the patients behind the mean trajectories of the first example
#' cmtPlot(pbc3, condi_time2event = 5, bio_variable = "serBilir",
#'    time_variable = "year", survival_variable = "years",
#'    status_variable = "status3", type = "individual")
#'
#' @export
cmtPlot = function(data_plot_all, condi_time2event = NULL, event_type_variable = NULL,
                   event_type = NULL, bio_variable, time_variable, survival_variable = NULL,
                   interval_time = 1/12, id_variable = "id", status_variable = NULL,
                   event_window = 1, type = c("mean", "individual"),
                   align = c("baseline", "event"), n_subjects = NULL, smooth = TRUE,
                   alpha = 0.3){

  type <- match.arg(type)
  align <- match.arg(align)
  if (type == "individual") {
    return(cmt_individual(data_plot_all, condi_time2event, event_type_variable, event_type,
                          bio_variable, time_variable, survival_variable, id_variable,
                          status_variable, event_window, align, n_subjects, smooth, alpha))
  }
  if (is.null(survival_variable)) {
    stop("`survival_variable` must be supplied for the mean trajectories.", call. = FALSE)
  }
  assert_data_frame(data_plot_all, "data_plot_all")
  assert_string(bio_variable, "bio_variable")
  assert_string(time_variable, "time_variable")
  assert_string(survival_variable, "survival_variable")
  assert_string(id_variable, "id_variable")
  assert_vars_in_data(c(bio_variable, time_variable, survival_variable, id_variable), data_plot_all,
                       "bio_variable/time_variable/survival_variable/id_variable", "data_plot_all")
  has_cr <- !is.null(event_type_variable)
  if (has_cr) {
    assert_string(event_type_variable, "event_type_variable")
    assert_vars_in_data(event_type_variable, data_plot_all, "event_type_variable", "data_plot_all")
    if (length(event_type) < 2) {
      stop("`event_type` must have at least 2 elements (one per competing event type) when `event_type_variable` is supplied.", call. = FALSE)
    }
  } else if (!is.null(status_variable)) {
    assert_string(status_variable, "status_variable")
    assert_vars_in_data(status_variable, data_plot_all, "status_variable", "data_plot_all")
  }
  if (!is.null(condi_time2event)) {
    assert_scalar_numeric(condi_time2event, "condi_time2event")
  }
  assert_scalar_numeric(interval_time, "interval_time", positive = TRUE)
  assert_scalar_numeric(event_window, "event_window", positive = TRUE)

  times <- data_plot_all[[time_variable]]
  if (is.null(condi_time2event)) {
    ### the midpoint of the observed follow-up (it used to be rounded up to a
    ### whole unit, which assumed the data were in years)
    condi_time2event <- (min(times, na.rm = TRUE) + max(times, na.rm = TRUE)) / 2
  }

  ### the patients whose event is in (condi_time2event - event_window,
  ### condi_time2event]; the window used to be a fixed 1 unit of time
  surv <- data_plot_all[[survival_variable]]
  in_window <- !is.na(surv) & surv > condi_time2event - event_window & surv <= condi_time2event
  groups <- if (has_cr) {
    lapply(event_type, function(k) in_window & as.character(data_plot_all[[event_type_variable]]) %in% as.character(k))
  } else if (!is.null(status_variable)) {
    status <- data_plot_all[[status_variable]]
    list(in_window & !is.na(status) & status != 0)
  } else {
    warning(paste0(
      "`status_variable` is not given, so patients are selected by their survival time alone and ",
      "censored ones are included; pass the event indicator (e.g. status_variable = \"status\") ",
      "to use only patients with an event."), call. = FALSE)
    list(in_window)
  }
  labels <- if (has_cr) paste0("Event", seq_along(event_type)) else "Event1"

  ### mean biomarker value in each interval (t - interval_time, t] up to
  ### condi_time2event, plotted at the interval's end. An interval without a
  ### measurement is left out: it used to be filled with the previous mean,
  ### and those copies were fitted by the line as if they were data.
  cmt_means <- function(rows) {
    d <- data_plot_all[rows & !is.na(data_plot_all[[bio_variable]]) & !is.na(times), , drop = FALSE]
    if (nrow(d) == 0) return(data.frame(time = numeric(0), probEvent = numeric(0)))
    ends <- seq(min(d[[time_variable]]), condi_time2event, by = interval_time)
    if (length(ends) == 0) ends <- condi_time2event
    if (max(d[[time_variable]]) > max(ends)) ends <- c(ends, max(ends) + interval_time)
    bin <- findInterval(d[[time_variable]], c(-Inf, ends), left.open = TRUE)
    m <- tapply(d[[bio_variable]], factor(bin, levels = seq_along(ends)), mean)
    out <- data.frame(time = ends, probEvent = as.vector(m))
    out[!is.na(out$probEvent), , drop = FALSE]
  }
  cmt_data <- lapply(groups, cmt_means)
  n_patients <- vapply(groups, function(g) length(unique(data_plot_all[[id_variable]][g])), integer(1))
  if (all(n_patients == 0)) {
    stop(sprintf("No patient has an event between %g and %g (condi_time2event - event_window and condi_time2event).",
                 condi_time2event - event_window, condi_time2event), call. = FALSE)
  }

  colours <- c("Event1" = "red", "Event2" = "black")
  Plot_p1 <- ggplot()
  for (k in seq_along(cmt_data)) {
    if (nrow(cmt_data[[k]]) == 0) next
    dk <- cmt_data[[k]]
    dk$line <- labels[k]
    Plot_p1 <- Plot_p1 +
      geom_point(data = dk, aes(x = time, y = probEvent, color = line), size = 3) +
      geom_smooth(data = dk, aes(x = time, y = probEvent, color = line), method = "lm", formula = y ~ x)
  }
  Plot_p1 +
    scale_color_manual(name = "Lines", values = colours[labels]) +
    ylab("Biomarker value") + xlab(time_variable) +
    theme_bw(base_size = 22) +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.background = element_blank(),
          plot.background = element_blank(),
          legend.position = if (has_cr) "right" else "none")
}

#' One line per patient: cmtPlot(type = "individual")
#'
#' @description The patients are every patient, or with
#' \code{condi_time2event} those the mean trajectories use: an event in
#' \code{(condi_time2event - event_window, condi_time2event]}, of a type in
#' \code{event_type}, or with a non-zero \code{status_variable}. They are
#' coloured by \code{event_type_variable}, else \code{status_variable}.
#' Formerly \code{spaghettiPlot()}.
#' @noRd
cmt_individual <- function(data_plot_all, condi_time2event, event_type_variable, event_type,
                           bio_variable, time_variable, survival_variable, id_variable,
                           status_variable, event_window, align, n_subjects, smooth, alpha) {
  assert_data_frame(data_plot_all, "data_plot_all")
  assert_string(bio_variable, "bio_variable")
  assert_string(time_variable, "time_variable")
  assert_string(id_variable, "id_variable")
  vars <- c(bio_variable, time_variable, id_variable)
  if (align == "event" || !is.null(condi_time2event)) {
    if (is.null(survival_variable)) {
      stop("`survival_variable` must be supplied when `align = \"event\"` or `condi_time2event` is given.",
           call. = FALSE)
    }
    assert_string(survival_variable, "survival_variable")
    vars <- c(vars, survival_variable)
  }
  group_variable <- if (!is.null(event_type_variable)) event_type_variable else status_variable
  if (!is.null(group_variable)) {
    assert_string(group_variable, if (!is.null(event_type_variable)) "event_type_variable" else "status_variable")
    vars <- c(vars, group_variable)
  }
  assert_vars_in_data(vars, data_plot_all, "cmtPlot() variables", "data_plot_all")
  if (!is.null(n_subjects)) {
    assert_positive_integer(n_subjects, "n_subjects")
  }
  assert_scalar_numeric(alpha, "alpha", positive = TRUE)
  assert_scalar_numeric(event_window, "event_window", positive = TRUE)

  d <- data_plot_all[!is.na(data_plot_all[[bio_variable]]) & !is.na(data_plot_all[[time_variable]]), ,
                     drop = FALSE]
  if (!is.null(survival_variable) && survival_variable %in% names(d) &&
      (align == "event" || !is.null(condi_time2event))) {
    d <- d[!is.na(d[[survival_variable]]), , drop = FALSE]
  }
  if (!is.null(event_type_variable) && !is.null(event_type)) {
    d <- d[as.character(d[[event_type_variable]]) %in% as.character(event_type), , drop = FALSE]
  }
  if (!is.null(condi_time2event)) {
    assert_scalar_numeric(condi_time2event, "condi_time2event")
    surv <- d[[survival_variable]]
    keep <- surv > condi_time2event - event_window & surv <= condi_time2event
    if (is.null(event_type_variable) && !is.null(status_variable)) {
      keep <- keep & !is.na(d[[status_variable]]) & d[[status_variable]] != 0
    }
    d <- d[keep, , drop = FALSE]
  }
  if (nrow(d) == 0) {
    stop("No patient in `data_plot_all` has a measurement to draw with these settings.", call. = FALSE)
  }

  ids <- unique(d[[id_variable]])
  if (!is.null(n_subjects) && n_subjects < length(ids)) {
    ids <- ids[sample.int(length(ids), n_subjects)]
    d <- d[d[[id_variable]] %in% ids, , drop = FALSE]
  }

  if (!is.null(group_variable)) {
    n_types <- tapply(d[[group_variable]], as.character(d[[id_variable]]),
                      function(v) length(unique(v)))
    if (any(n_types > 1)) {
      stop(sprintf("`%s` must be constant within each subject; it varies for %d subject(s).",
                   group_variable, sum(n_types > 1)), call. = FALSE)
    }
  }

  plot_df <- data.frame(
    id = as.character(d[[id_variable]]),
    x = if (align == "event") d[[survival_variable]] - d[[time_variable]] else d[[time_variable]],
    y = d[[bio_variable]],
    group = if (is.null(group_variable)) "All" else factor(d[[group_variable]], exclude = NULL)
  )
  plot_df <- plot_df[order(plot_df$id, plot_df$x), ]

  p <- ggplot(plot_df, aes(x = x, y = y, group = id))
  if (is.null(group_variable)) {
    p <- p +
      geom_line(alpha = alpha, color = "grey40") +
      geom_point(alpha = alpha, color = "grey40", size = 0.6)
    if (smooth) {
      p <- p + geom_smooth(aes(group = 1), method = "loess", formula = y ~ x,
                           color = "red", linewidth = 1.2)
    }
  } else {
    p <- p +
      geom_line(aes(color = group), alpha = alpha) +
      geom_point(aes(color = group), alpha = alpha, size = 0.6)
    if (smooth) {
      p <- p + geom_smooth(aes(group = group, color = group, fill = group), method = "loess",
                           formula = y ~ x, linewidth = 1.2)
    }
    p <- p + labs(color = group_variable, fill = group_variable)
  }

  if (align == "event") {
    p <- p + geom_vline(xintercept = 0, linetype = "dashed") +
      xlab(sprintf("Time before event (%s - %s)", survival_variable, time_variable))
  } else {
    p <- p + xlab(time_variable)
  }
  p + ylab(bio_variable) + theme_bw()
}
