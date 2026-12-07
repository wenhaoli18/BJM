#' Standardized contrast of a baseline treatment
#'
#' @description Compares a baseline (point) treatment by g-computation
#' (standardization) with the fitted backward joint model: every patient in
#' \code{data} is assigned each level of \code{treatment} in turn, with
#' their other baseline covariates kept, the model's distribution of the
#' event time and biomarkers is computed from baseline (no biomarker
#' history), and the results are averaged over the patients. The output is
#' the risk (cumulative incidence) and restricted mean event-free time under
#' each level, their differences and ratios against \code{reference}, and,
#' for each continuous biomarker, its mean among the patients still
#' event-free.
#'
#' @section Causal interpretation:
#' The risk and restricted-mean contrasts are average treatment effects in
#' the population \code{data} represents when, in addition to the model
#' being correctly specified:
#' \itemize{
#'   \item \strong{No unmeasured confounding (exchangeability):} the
#'   covariates in the sub-models (other than \code{treatment}) include every
#'   common cause of the treatment and the outcomes. This holds by design in
#'   a randomized trial; with observational data it is an assumption the
#'   data cannot check.
#'   \item \strong{Positivity:} every patient in \code{data} could have
#'   received every compared level, i.e. no level is impossible or never
#'   used for some covariate pattern; otherwise the contrast for those
#'   patients rests on the model's extrapolation.
#'   \item \strong{Consistency:} each level is a well-defined intervention,
#'   fixed at baseline (time 0 of \code{time_variable}) and not changed
#'   afterwards. A treatment that is started, stopped or switched during
#'   follow-up is a time-varying treatment, which this function does not
#'   handle (see below).
#'   \item \strong{Independent censoring} given the covariates, as the
#'   survival sub-model already assumes.
#' }
#' The coefficient of \code{treatment} in a longitudinal sub-model is
#' \emph{not} a treatment effect: the backward model conditions the
#' biomarkers on the future event time, which treatment itself affects.
#' Standardization integrates the event time out, so the contrasts here do
#' not inherit that problem.
#'
#' The biomarker summary is different. A biomarker is not defined after the
#' event (death, say), so its mean is reported among the patients still
#' event-free at each time, \eqn{E[Y(t) \mid T > t]} under each level.
#' When treatment changes who survives, the event-free patients under the
#' two levels are different groups of people, and the difference of these
#' means mixes the treatment's effect on the biomarker with its effect on
#' survival (survivor or selection bias). \code{difference_alive} is
#' therefore descriptive, not causal, even when every assumption above
#' holds. Outcomes that remain causal combine the biomarker with survival,
#' e.g. the probability of being event-free with the biomarker in a given
#' range, which can be computed from \code{\link{simulateTrajectory}} draws
#' of the same population under each level (patients with the biomarkers
#' set to \code{NA}, \code{prediction_time = 0}).
#'
#' This is not the g-formula for a treatment strategy that depends on the
#' evolving biomarkers (e.g. "start the drug once albumin falls below 3"):
#' the survival sub-model has only baseline covariates, so a treatment
#' started during follow-up cannot change the event time, and the
#' longitudinal sub-model is conditional on the event time. Such strategies
#' need a model of the hazard and the biomarkers forward in time given the
#' treatment history, e.g. the parametric g-formula.
#'
#' @details
#' Each patient's baseline covariates are those of their first row in
#' \code{data} (by \code{time_variable}); the biomarker and outcome columns
#' are not used. A covariate of a longitudinal sub-model other than time and
#' the event time keeps its baseline value at every element of \code{times}.
#' The treatment must be constant within each patient.
#'
#' For each level, the event-time distribution from time 0 is discretized on
#' \code{bandcount} equal intervals up to \code{max_event_time} (by default
#' the last follow-up time of the data \code{survivalSub()} was fit on),
#' with \code{times} added as edges, plus one interval beyond
#' \code{max_event_time} holding the probability of no event by then. The
#' risk at \eqn{t} is the probability of the intervals ending by \eqn{t}
#' (with competing risks, weighted by the probability of each event type
#' given the event time); the restricted mean event-free time integrates the
#' survival curve from 0 to \eqn{t}, linear within each interval. A
#' biomarker's mean given an event time in an interval is the longitudinal
#' sub-model's fixed-effects mean at the interval's midpoint (the random
#' effects have mean zero at baseline), at \code{max_event_time} for the last
#' interval as in \code{\link{simulateTrajectory}}. The population mean among
#' the event-free is \eqn{\sum_i E[Y_i(t) 1\{T_i > t\}] / \sum_i P(T_i > t)}.
#'
#' Patients with a missing covariate in a sub-model are dropped, with a
#' warning. Only point estimates are returned: they do not reflect the
#' uncertainty of the fitted sub-models. For confidence intervals,
#' bootstrap the patients, refit both sub-models on each resample and call
#' this function again (see Examples).
#'
#' @inheritParams predictRisk
#' @param data A data frame with the target population: one or more rows per
#'   patient (identified by the id variable of \code{long_sub_random}) with
#'   the baseline covariates of both sub-models and \code{treatment}. Often
#'   the data the sub-models were fit on, for the average effect in the
#'   study population.
#' @param treatment Name of the baseline treatment variable. It must appear
#'   in the survival sub-model or a longitudinal sub-model.
#' @param times Times (on the scale of \code{time_variable}, from baseline at
#'   0) at which to report the contrasts; at most \code{max_event_time}.
#' @param levels Treatment levels to compare. Defaults to the levels of a
#'   factor treatment, or the distinct values of a character, logical or
#'   numeric one (at most 10 distinct numeric values; give \code{levels}
#'   otherwise).
#' @param reference The level every other level is compared with; defaults
#'   to the first of \code{levels}.
#' @param bandcount Number of equal intervals the event-time distribution up
#'   to \code{max_event_time} is discretized into.
#' @param max_event_time Last time of the event-time grid; event times
#'   beyond it count as no event within follow-up. Defaults to \code{NULL},
#'   the last follow-up time of the data \code{survivalSub()} was fit on.
#'
#' @return A list of class \code{"standardizeTreatment.BJM"} with
#' \describe{
#'   \item{\code{risk}}{One row per level and time: \code{risk}, the
#'   standardized probability of the event by that time; with competing
#'   risks also \code{risk_cause1} and \code{risk_cause2}, the cumulative
#'   incidences of the event types coded 0 and 1 (as in
#'   \code{\link{predictRisk}}); and \code{rmst}, the restricted mean
#'   event-free time up to that time.}
#'   \item{\code{risk_contrast}}{One row per non-reference level and time:
#'   \code{risk_difference} and \code{risk_ratio} (level minus, or divided
#'   by, reference), the same for each cause with competing risks, and
#'   \code{rmst_difference}.}
#'   \item{\code{biomarker}}{One row per continuous biomarker, level and
#'   time: \code{p_event_free}, the standardized probability of being
#'   event-free, and \code{mean_alive}, the biomarker's mean among the
#'   event-free (descriptive; see the section on causal interpretation).}
#'   \item{\code{biomarker_contrast}}{\code{difference_alive}, the
#'   difference of \code{mean_alive} against the reference (descriptive).}
#' }
#' and the elements \code{treatment}, \code{levels}, \code{reference},
#' \code{n} (the number of patients averaged over), \code{times} and
#' \code{max_event_time}.
#'
#' @examples
#' \donttest{
#' data(pbc3)
#' # pbc3 is a randomized trial of D-penicillamine against placebo
#' data_surv = pbc3[!duplicated(pbc3$id), ]
#' survival_fit_all = survivalSub(data_surv, Surv(years, status2) ~ drug + age + sex, NULL)
#'
#' trans = survivalTrans(c(1, 3, 5, 7))
#' long_sub_fixed = list(
#'   "long1" = serBilir ~ year + drug + age + sex + (years) + (years) * year,
#'   "long2" = albumin ~ year + drug + age + sex + (years) + (years) * year)
#' long_sub_random = list("long1" = ~ year | id, "long2" = ~ year | id)
#' data_fit_all = list(pbc3[pbc3$status2 == 1, ], pbc3[pbc3$status2 == 1, ])
#' long_fit_all = longitudinalSub(data_fit_all, long_sub_fixed, long_sub_random)
#'
#' effect = standardizeTreatment(data_surv, long_fit_all, survival_fit_all,
#'                               treatment = "drug", times = c(2, 5, 8),
#'                               time_variable = "year",
#'                               trans$survival_variable_all,
#'                               trans$survival_trans_function)
#' effect
#' effect$risk_contrast
#'
#' # Bootstrap confidence interval for the 5-year risk difference
#' boot_once = function() {
#'   ids = sample(unique(pbc3$id), replace = TRUE)
#'   boot = do.call(rbind, lapply(seq_along(ids), function(k)
#'     transform(pbc3[pbc3$id == ids[k], ], id = k)))
#'   boot_surv = boot[!duplicated(boot$id), ]
#'   s_fit = survivalSub(boot_surv, Surv(years, status2) ~ drug + age + sex, NULL)
#'   l_fit = longitudinalSub(list(boot[boot$status2 == 1, ], boot[boot$status2 == 1, ]),
#'                           long_sub_fixed, long_sub_random)
#'   e = standardizeTreatment(boot_surv, l_fit, s_fit, "drug", times = 5,
#'                            time_variable = "year", trans$survival_variable_all,
#'                            trans$survival_trans_function)
#'   e$risk_contrast$risk_difference
#' }
#' # set.seed(1); quantile(replicate(200, boot_once()), c(0.025, 0.975))
#' }
#'
#' @seealso \code{\link{simulateTrajectory}} for draws of the same model,
#'   e.g. for outcomes that combine a biomarker with survival.
#' @export
standardizeTreatment <- function(data, long_fit_all, survival_fit_all, treatment, times,
                                 time_variable, survival_variable_all, survival_trans_function,
                                 levels = NULL, reference = NULL, bandcount = 200,
                                 max_event_time = NULL) {

  assert_class(long_fit_all, "longitudinalSub.BJM", "long_fit_all", "longitudinalSub")
  assert_class(survival_fit_all, "survivalSub.BJM", "survival_fit_all", "survivalSub")
  assert_data_frame(data, "data")
  assert_string(treatment, "treatment")
  assert_string(time_variable, "time_variable")
  assert_positive_integer(bandcount, "bandcount")
  assert_survival_trans(survival_variable_all, survival_trans_function)
  check_survival_trans_training(long_fit_all, survival_fit_all, survival_variable_all,
                                survival_trans_function)
  M <- length(long_fit_all$lfit)
  id <- as.character(nlme::splitFormula(long_fit_all$long_sub_random[[1]], "|")[[2]])[2]
  survival_variable <- survival_time_variable(survival_fit_all)
  has_cr <- length(survival_fit_all$form_conditional_cr) != 0
  event_type_variable <- if (has_cr) all.vars(survival_fit_all$form_conditional_cr[[2]]) else NULL
  response_names <- vapply(seq_len(M), function(i) all.vars(long_fit_all$long_sub_fixed[[i]])[1], character(1))

  for (v in c(id, treatment)) {
    if (!v %in% names(data)) stop(sprintf("`data` has no `%s` column.", v), call. = FALSE)
  }
  outcomes <- c(time_variable, survival_variable, event_type_variable, response_names,
                unlist(survival_variable_all))
  if (treatment %in% outcomes) {
    stop(sprintf("`treatment` (`%s`) is the time, an outcome or a transformation of the event time, not a baseline covariate.",
                 treatment), call. = FALSE)
  }
  survival_vars <- all.vars(survival_fit_all$form_marginal_surv[[3]])
  if (has_cr) survival_vars <- c(survival_vars, all.vars(survival_fit_all$form_conditional_cr[[3]]))
  long_vars <- unlist(lapply(long_fit_all$long_sub_fixed, function(f) all.vars(f[[3]])))
  if (!treatment %in% c(survival_vars, long_vars)) {
    stop(sprintf("`%s` is in none of the sub-models, so every contrast would be zero by construction.",
                 treatment), call. = FALSE)
  }
  if (!treatment %in% survival_vars) {
    warning(sprintf("`%s` is not in the survival sub-model: the risk contrasts are zero by construction.",
                    treatment), call. = FALSE)
  }

  ### one baseline row per patient; the treatment must not change
  if (time_variable %in% names(data)) data <- data[order(data[[id]], data[[time_variable]]), , drop = FALSE]
  n_values <- tapply(as.character(data[[treatment]]), as.character(data[[id]]),
                     function(x) length(unique(x)))
  if (any(n_values > 1)) {
    stop(sprintf("`%s` changes within patient(s) %s: standardizeTreatment() compares a treatment fixed at baseline, not a time-varying one.",
                 treatment, paste(utils::head(names(n_values)[n_values > 1], 5), collapse = ", ")),
         call. = FALSE)
  }
  base <- data[!duplicated(as.character(data[[id]])), , drop = FALSE]
  base[[time_variable]] <- 0
  for (v in c(survival_variable, event_type_variable, response_names)) {
    if (!v %in% names(base)) base[[v]] <- NA_real_
  }

  ### levels to compare
  observed <- base[[treatment]]
  if (is.null(levels)) {
    levels <- if (is.factor(observed)) base::levels(observed) else sort(unique(stats::na.omit(observed)))
    if (is.numeric(observed) && length(levels) > 10) {
      stop(sprintf("`%s` has %d distinct values; give the ones to compare in `levels`.", treatment, length(levels)),
           call. = FALSE)
    }
  }
  if (length(levels) < 2 || anyDuplicated(levels) || anyNA(levels)) {
    stop("`levels` must hold at least two distinct, non-missing treatment levels.", call. = FALSE)
  }
  if (is.factor(observed) && !all(as.character(levels) %in% base::levels(observed))) {
    stop(sprintf("`levels` has values that are not levels of `%s`: %s.", treatment,
                 paste(setdiff(as.character(levels), base::levels(observed)), collapse = ", ")), call. = FALSE)
  }
  if (is.null(reference)) reference <- levels[1]
  if (length(reference) != 1 || !as.character(reference) %in% as.character(levels)) {
    stop("`reference` must be one of `levels`.", call. = FALSE)
  }
  set_level <- function(df, level) {
    df[[treatment]] <- if (is.factor(observed)) {
      factor(rep(as.character(level), nrow(df)), levels = base::levels(observed))
    } else {
      rep(level, nrow(df))
    }
    df
  }

  ### time grid
  if (is.null(max_event_time)) max_event_time <- survival_max_followup(survival_fit_all)
  assert_scalar_numeric(max_event_time, "max_event_time")
  if (!is.finite(max_event_time) || max_event_time <= 0) {
    stop("`max_event_time` must be a positive, finite time.", call. = FALSE)
  }
  if (!is.numeric(times) || length(times) == 0 || any(!is.finite(times)) ||
      any(times < 0) || any(times > max_event_time)) {
    stop(sprintf("`times` must be finite times between 0 and max_event_time = %g.", max_event_time),
         call. = FALSE)
  }
  times <- sort(unique(times))
  edges <- sort(unique(c(seq(0, max_event_time, length.out = bandcount + 1), times)))
  K <- length(edges) - 1
  lo <- c(edges[-(K + 1)], max_event_time)
  hi <- c(edges[-1], Inf)
  ### model evaluated at each interval's midpoint; the extra interval beyond
  ### max_event_time at max_event_time, as in simulateTrajectory()
  l_model <- c((edges[-1] + edges[-(K + 1)]) / 2, max_event_time)
  d_values <- if (has_cr) c(0, 1) else NA

  is_ordinal <- if (is.null(long_fit_all$biomarker_type)) rep(FALSE, M) else long_fit_all$biomarker_type == "ordinal"
  if (any(is_ordinal)) {
    message(sprintf("Ordinal biomarker(s) %s are not summarized (only the risk contrasts use them).",
                    paste(response_names[is_ordinal], collapse = ", ")))
  }
  continuous <- which(!is_ordinal)
  n_times <- length(times)

  ### per level: interval weights (K + 1) x n, cause probabilities, and the
  ### biomarker means per interval
  per_level <- lapply(levels, function(level) {
    d_a <- set_level(base, level)
    dl <- rep(list(d_a), M)
    masses <- marginalT(dl, long_fit_all, survival_fit_all, l_i = edges)
    masses <- matrix(masses, K, nrow(d_a))
    w <- rbind(pmax(masses, 0), pmax(1 - colSums(masses), 0))
    p_d <- if (has_cr) conditionalDT(dl, long_fit_all, survival_fit_all, l_i = l_model) else NULL
    ### rows of each continuous biomarker: patient-major, then time
    rows <- lapply(seq_len(M), function(i) {
      if (!i %in% continuous) return(d_a[0, , drop = FALSE])
      r <- d_a[rep(seq_len(nrow(d_a)), each = n_times), , drop = FALSE]
      r[[time_variable]] <- rep(times, nrow(d_a))
      r
    })
    mu <- lapply(d_values, function(d) stacked_mean_on_grid(rows, long_fit_all, l_model, d, survival_variable,
                                                             event_type_variable, survival_variable_all,
                                                             survival_trans_function))
    list(w = w, p_d = p_d, mu = mu)
  })

  ### patients with a missing covariate in some sub-model
  ### the rows of mu are blocked by biomarker, then patient, then time
  patient_of_row <- unlist(lapply(continuous, function(i) rep(seq_len(nrow(base)), each = n_times)))
  bad <- Reduce(`|`, lapply(per_level, function(pl) {
    b <- colSums(!is.finite(pl$w)) > 0
    if (has_cr) b <- b | colSums(!is.finite(pl$p_d[[1]])) > 0
    for (m in pl$mu) {
      if (nrow(m) > 0) b <- b | as.vector(tapply(rowSums(!is.finite(m)) > 0,
                                                 factor(patient_of_row, levels = seq_len(nrow(base))), any))
    }
    b
  }))
  if (all(bad)) stop("Every patient has a missing covariate in some sub-model.", call. = FALSE)
  if (any(bad)) {
    warning(sprintf("%d patient(s) with a missing covariate in some sub-model were dropped: %s.",
                    sum(bad), paste(utils::head(as.character(base[[id]][bad]), 10), collapse = ", ")),
            call. = FALSE)
  }
  keep <- which(!bad)
  keep_rows <- patient_of_row %in% keep

  risk_rows <- list()
  bio_rows <- list()
  for (a in seq_along(levels)) {
    pl <- per_level[[a]]
    w <- pl$w[, keep, drop = FALSE]
    n_keep <- length(keep)
    ### survival at each edge, then risk, causes and RMST at each time
    S_edges <- c(1, 1 - cumsum(rowMeans(w[seq_len(K), , drop = FALSE])))
    at <- match(times, edges)
    rmst <- vapply(at, function(j) {
      if (j == 1) return(0)
      sum(diff(edges[seq_len(j)]) * (S_edges[seq_len(j - 1)] + S_edges[2:j]) / 2)
    }, numeric(1))
    risk_a <- data.frame(time = times, level = I(rep(levels[a], n_times)),
                         risk = 1 - S_edges[at])
    if (has_cr) {
      for (cause in 1:2) {
        cum <- c(0, cumsum(rowMeans((w * pl$p_d[[cause]][, keep, drop = FALSE])[seq_len(K), , drop = FALSE])))
        risk_a[[paste0("risk_cause", cause)]] <- cum[at]
      }
    }
    risk_a$rmst <- rmst
    risk_rows[[a]] <- risk_a

    ### E[Y(t) | T in interval k], averaging the event type
    if (length(continuous) > 0) {
      mbar_num <- NULL
      for (j in seq_along(d_values)) {
        m <- pl$mu[[j]][keep_rows, , drop = FALSE]
        pd <- if (has_cr) t(pl$p_d[[j]][, patient_of_row[keep_rows], drop = FALSE]) else 1
        mbar_num <- if (is.null(mbar_num)) m * pd else mbar_num + m * pd
      }
      w_rows <- t(w[, match(patient_of_row[keep_rows], keep), drop = FALSE])
      bio_index <- rep(continuous, each = n_keep * n_times)
      time_index <- rep(rep(seq_len(n_times), n_keep), length(continuous))
      for (ii in seq_along(continuous)) {
        for (tt in seq_len(n_times)) {
          sel <- which(bio_index == continuous[ii] & time_index == tt)
          alive <- lo >= times[tt]
          num <- sum(w_rows[sel, alive, drop = FALSE] * mbar_num[sel, alive, drop = FALSE])
          den <- sum(w_rows[sel, alive, drop = FALSE])
          bio_rows[[length(bio_rows) + 1]] <- data.frame(
            biomarker = response_names[continuous[ii]], time = times[tt], level = I(levels[a]),
            p_event_free = den / n_keep, mean_alive = if (den > 0) num / den else NA_real_)
        }
      }
    }
  }
  risk <- do.call(rbind, risk_rows)
  biomarker <- if (length(bio_rows) > 0) do.call(rbind, bio_rows) else NULL

  ### contrasts against the reference
  is_ref <- function(x) as.character(x) == as.character(reference)
  others <- levels[!is_ref(levels)]
  ref_risk <- risk[is_ref(risk$level), , drop = FALSE]
  risk_contrast <- do.call(rbind, lapply(others, function(level) {
    r <- risk[as.character(risk$level) == as.character(level), , drop = FALSE]
    out <- data.frame(time = r$time, level = I(rep(level, nrow(r))),
                      reference = I(rep(reference, nrow(r))),
                      risk_difference = r$risk - ref_risk$risk,
                      risk_ratio = ifelse(ref_risk$risk > 0, r$risk / ref_risk$risk, NA_real_))
    if (has_cr) {
      for (cause in 1:2) {
        col <- paste0("risk_cause", cause)
        out[[paste0(col, "_difference")]] <- r[[col]] - ref_risk[[col]]
        out[[paste0(col, "_ratio")]] <- ifelse(ref_risk[[col]] > 0, r[[col]] / ref_risk[[col]], NA_real_)
      }
    }
    out$rmst_difference <- r$rmst - ref_risk$rmst
    out
  }))
  biomarker_contrast <- NULL
  if (!is.null(biomarker)) {
    ref_bio <- biomarker[is_ref(biomarker$level), , drop = FALSE]
    biomarker_contrast <- do.call(rbind, lapply(others, function(level) {
      b <- biomarker[as.character(biomarker$level) == as.character(level), , drop = FALSE]
      data.frame(biomarker = b$biomarker, time = b$time, level = I(rep(level, nrow(b))),
                 reference = I(rep(reference, nrow(b))),
                 difference_alive = b$mean_alive - ref_bio$mean_alive)
    }))
  }
  for (nm in c("risk", "risk_contrast", "biomarker", "biomarker_contrast")) {
    x <- get(nm)
    if (!is.null(x)) {
      rownames(x) <- NULL
      for (col in intersect(c("level", "reference"), names(x))) x[[col]] <- unclass_level(x[[col]])
      assign(nm, x)
    }
  }

  structure(list(risk = risk, risk_contrast = risk_contrast, biomarker = biomarker,
                 biomarker_contrast = biomarker_contrast, treatment = treatment,
                 levels = levels, reference = reference, n = length(keep), times = times,
                 max_event_time = max_event_time),
            class = "standardizeTreatment.BJM")
}

#' Drop the AsIs class \code{I()} put on a level column
#' @keywords internal
unclass_level <- function(x) {
  class(x) <- setdiff(class(x), "AsIs")
  if (is.factor(x)) as.character(x) else x
}

#' Print a standardized treatment contrast
#'
#' @param x A \code{"standardizeTreatment.BJM"} object.
#' @param digits Number of significant digits.
#' @param ... Unused.
#' @return \code{x}, invisibly.
#' @export
print.standardizeTreatment.BJM <- function(x, digits = 3, ...) {
  cat(sprintf("Standardized contrast of baseline treatment `%s` (g-computation over %d patients)\n",
              x$treatment, x$n))
  cat(sprintf("Reference: %s; compared: %s\n\n", x$reference,
              paste(setdiff(as.character(x$levels), as.character(x$reference)), collapse = ", ")))
  cat("Risk and restricted mean event-free time (RMST) by level:\n")
  print(x$risk, digits = digits, row.names = FALSE)
  cat("\nContrasts against the reference:\n")
  print(x$risk_contrast, digits = digits, row.names = FALSE)
  if (!is.null(x$biomarker_contrast)) {
    cat("\nBiomarker means among the event-free (descriptive, not causal: survivor selection):\n")
    print(x$biomarker_contrast, digits = digits, row.names = FALSE)
  }
  cat("\nThe risk and RMST contrasts are causal only under no unmeasured confounding, positivity,",
      "\nconsistency and a correctly specified model; see ?standardizeTreatment.\n")
  invisible(x)
}
