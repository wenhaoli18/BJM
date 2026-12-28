## A longitudinal sub-model that shares the survival sub-model's gamma frailty:
## fitting (longitudinalSub(frailty = )) and the prediction helpers of
## predictRisk() and predictRecurrentCount().

## the covariate that carries the frailty in the longitudinal sub-model
frailty_link_variable <- "frailty_score"

#' Fit a longitudinal sub-model that shares the survival sub-model's frailty
#'
#' @description Internal workhorse of \code{longitudinalSub(frailty = )}. In
#' the shared-frailty model the biomarker depends on the log frailty
#' \eqn{\log Z_i} of the survival sub-model, \eqn{Y = X\beta + \beta_f \log
#' Z_i + Zb + \epsilon}. \eqn{Z_i} is unobserved, so the model is fit by
#' regression calibration: \eqn{\log Z_i} is replaced by its expectation
#' given all of the patient's episodes, \eqn{\psi(a_i) - \log b_i} (the
#' digamma function of the gamma posterior's shape, minus the log of its
#' rate; the column \code{frailty_score}), and the variance this leaves out,
#' \eqn{\beta_f^2 \psi'(a_i)}, is taken off the random intercept's variance,
#' which absorbed it (\eqn{\psi'} is the trigamma function; its mean over the
#' sub-model's grouping units is used).
#' @return The \code{longitudinalSub.BJM} fit, with the corrected
#'   \code{Sigma_fit} and the element \code{frailty_link}.
#' @keywords internal
longitudinalSubFrailty <- function(data_fit_all, long_sub_fixed, long_sub_random, biomarker_type,
                                   frailty) {
  assert_class(frailty, "survivalSub.BJM", "frailty", "survivalSub")
  frail <- frailty$frailty
  if (is.null(frail)) {
    stop(paste0("`frailty` has no frailty term: give the survival sub-model fit with a gamma frailty, e.g. ",
                "survivalSub(episode_data, Surv(gap, event_any) ~ age + episode + frailty(id), ...)."),
         call. = FALSE)
  }
  frailty_link_assert_training(frail, "`frailty`")
  var <- frailty_link_variable
  fixed_list <- if (is.list(long_sub_fixed)) long_sub_fixed else list(long_sub_fixed)
  random_list <- if (is.list(long_sub_random)) long_sub_random else list(long_sub_random)
  assert_all_formulas(fixed_list, "long_sub_fixed")
  assert_all_formulas(random_list, "long_sub_random")
  M <- length(fixed_list)

  uses <- frailty_link_uses(fixed_list, random_list)
  if (!any(uses)) {
    stop(sprintf(paste0(
      "With `frailty`, the biomarker depends on the patient's frailty through the covariate `%s`, ",
      "which longitudinalSub() computes: add it to the long_sub_fixed formula of each biomarker that ",
      "depends on the frailty, e.g. biomarker ~ time_in_episode + age + gap + %s."), var, var),
      call. = FALSE)
  }

  bare <- !is.list(data_fit_all) || is.data.frame(data_fit_all)
  data_list <- if (bare) list(data_fit_all) else data_fit_all
  data_norm <- if (bare) rep(data_list, M) else data_list
  if (length(data_norm) == M) {
    types <- resolve_biomarker_type(biomarker_type, data_norm, fixed_list, M)
    if (any(types != "continuous")) {
      stop("A longitudinal sub-model sharing the frailty (`frailty`) supports continuous biomarkers only.",
           call. = FALSE)
    }
  }

  caller <- "longitudinalSub(frailty = )"
  data_scored <- if (bare) {
    frailty_link_add_score(data_fit_all, "data_fit_all", frail, caller)
  } else {
    lapply(seq_along(data_list), function(i)
      frailty_link_add_score(data_list[[i]], sprintf("data_fit_all[[%d]]", i), frail, caller))
  }

  id <- as.character(nlme::splitFormula(random_list[[1]], "|")[[2]])[2]
  biomarkers <- vapply(fixed_list, function(f) all.vars(f)[1], character(1))
  data_scored_norm <- if (bare) rep(list(data_scored), M) else data_scored
  units <- frailty_link_units(data_scored_norm, fixed_list, random_list, uses, frail, id)
  ### a biomarker whose coefficient for the score the data cannot determine
  ### is fit without the score; the other biomarkers keep it
  refit_without <- function(drop, message) {
    warning(message, call. = FALSE)
    fixed_kept <- frailty_link_drop(fixed_list, drop)
    if (!is.list(long_sub_fixed)) fixed_kept <- fixed_kept[[1]]
    if (!any(uses & !drop)) return(longitudinalSub(data_fit_all, fixed_kept, long_sub_random, biomarker_type))
    longitudinalSubFrailty(data_fit_all, fixed_kept, long_sub_random, biomarker_type, frailty)
  }

  flat <- frailty_link_flat(units, frail$theta)
  if (any(flat)) return(refit_without(flat, frailty_link_flat_message(flat, biomarkers, frail$theta)))

  fit <- longitudinalSub(data_scored, long_sub_fixed, long_sub_random, biomarker_type)
  done <- frailty_link_correct(fit, units, uses, frail, biomarkers)
  if (any(done$unsupported)) {
    return(refit_without(done$unsupported,
                         frailty_link_unsupported_message(done$unsupported, done$beta, biomarkers, frail$theta)))
  }
  done$fit
}

#' Helpers of a longitudinal sub-model that shares the frailty
#'
#' @description Internal steps of \code{longitudinalSubFrailty()}, also used
#' by \code{\link{fitBJM}} for \code{frailty_score} in \code{long_sub_fixed}.
#' \code{frailty_link_uses()} checks the formulas and says which biomarkers
#' use the score; \code{frailty_link_add_score()} adds the column
#' \code{frailty_score} (each row's patient's \eqn{E[\log Z_i]} given all of
#' their episodes) to a data frame; \code{frailty_link_units()} gives each
#' biomarker's grouping units with their patient's score and its error
#' variance \eqn{\psi'(a_i)}; \code{frailty_link_flat()} flags, before the
#' fit, the biomarkers over whose units the score hardly varies;
#' \code{frailty_link_correct()} takes, after the fit, the score's error
#' variance off the random intercepts and records the link, unless a
#' biomarker's correction would take more than 99\% of its random intercept's
#' variance (\code{unsupported}); \code{frailty_link_drop()} removes the
#' score from the formulas of the biomarkers in \code{drop}.
#' @param fixed_list,random_list Lists of formulas.
#' @param frail The \code{$frailty} element of the survival sub-model.
#' @param uses Which biomarkers use the score.
#' @keywords internal
frailty_link_uses <- function(fixed_list, random_list) {
  var <- frailty_link_variable
  uses <- vapply(fixed_list, function(f) var %in% all.vars(f), logical(1))
  for (m in which(uses)) {
    labels <- attr(stats::terms(fixed_list[[m]]), "term.labels")
    with_var <- labels[vapply(labels, function(l) var %in% all.vars(parse_term(l)), logical(1))]
    if (!identical(with_var, var)) {
      stop(sprintf(paste0(
        "`long_sub_fixed[[%d]]` must use `%s` as a plain main effect (+ %s) only, not in %s: the ",
        "frailty shifts the biomarker's level, and the correction of the random-intercept variance ",
        "assumes that."), m, var, var, paste(setdiff(with_var, var), collapse = ", ")), call. = FALSE)
    }
    random_lhs <- nlme::splitFormula(random_list[[m]], "|")[[1]]
    if (attr(stats::terms(random_lhs), "intercept") != 1) {
      stop(sprintf(paste0(
        "`long_sub_random[[%d]]` has no random intercept, which the frailty's variance correction ",
        "needs: use e.g. ~ time_in_episode | episode_id."), m), call. = FALSE)
    }
  }
  for (m in seq_along(random_list)) {
    if (var %in% all.vars(random_list[[m]])) {
      stop(sprintf("`%s` cannot be used in `long_sub_random[[%d]]`.", var, m), call. = FALSE)
    }
  }
  uses
}

#' @rdname frailty_link_uses
#' @param label How to name the frailty's owner in the error.
frailty_link_assert_training <- function(frail, label) {
  if (is.null(frail$training)) {
    stop(sprintf(paste0("%s does not hold its training patients' frailty distributions (it was fit by an ",
                        "older version of BJM): refit it with survivalSub()."), label), call. = FALSE)
  }
  invisible(TRUE)
}

#' @rdname frailty_link_uses
#' @param d A data frame (anything else is returned as it is).
#' @param caller The function that computes the score, for the errors.
frailty_link_add_score <- function(d, label, frail, caller) {
  var <- frailty_link_variable
  if (!is.data.frame(d)) return(d)
  if (var %in% names(d)) {
    stop(sprintf(paste0(
      "`%s` already has a `%s` column; %s computes it from the survival sub-model. Rename or drop ",
      "that column."), label, var, caller), call. = FALSE)
  }
  if (!frail$variable %in% names(d)) {
    stop(sprintf(paste0(
      "`%s` has no `%s` column, which matches its rows to the patients of the survival sub-model's ",
      "frailty(%s)."), label, frail$variable, frail$variable), call. = FALSE)
  }
  post <- frail$training
  group <- id_label(d[[frail$variable]])
  m <- match(group, post$group)
  unknown <- unique(group[is.na(m) & !is.na(group)])
  if (length(unknown) > 0) {
    stop(sprintf(paste0(
      "%d patient(s) in `%s` (e.g. %s) are not in the data the survival sub-model was fit on, so their ",
      "frailty is unknown. Fit both sub-models on the same patients."),
      length(unknown), label, paste(first_n(unknown, 3), collapse = ", ")), call. = FALSE)
  }
  d[[var]] <- (digamma(post$shape) - log(post$rate))[m]
  d
}

#' @rdname frailty_link_uses
#' @param data_norm One data frame per biomarker, with the score.
#' @param id The grouping variable of the random effects.
#' @param exclude Variables not needed for a row to count (the event time and
#'   type, unknown for a censored subject).
frailty_link_units <- function(data_norm, fixed_list, random_list, uses, frail, id, exclude = NULL) {
  post <- frail$training
  score <- digamma(post$shape) - log(post$rate)
  lapply(seq_along(fixed_list), function(m) {
    if (!uses[m]) return(NULL)
    d <- data_norm[[m]]
    vars <- unique(c(setdiff(model_vars(fixed_list[[m]], random_list[[m]]), exclude), frail$variable))
    d <- d[rowSums(is.na(d[intersect(vars, names(d))])) == 0, , drop = FALSE]
    first <- !duplicated(as.character(d[[id]]))
    k <- match(id_label(d[[frail$variable]][first]), post$group)
    data.frame(unit = as.character(d[[id]][first]), score = score[k], variance = trigamma(post$shape[k]))
  })
}

#' @rdname frailty_link_uses
#' @param posterior The EM's posterior over each censored subject's cells
#'   (\code{censored_em()}), with the log frailty's variance in each.
#' @return \code{frailty_link_em_units()}: \code{units}, with a censored
#'   subject's variance averaged over its posterior: given its event time,
#'   the score is that of the cell (see \code{censored_cells()}).
frailty_link_em_units <- function(units, posterior) {
  if (is.null(posterior) || !"variance" %in% names(posterior)) return(units)
  p <- posterior[!is.na(posterior$variance), , drop = FALSE]
  if (nrow(p) == 0) return(units)
  v <- tapply(p$weight * p$variance, p$id, sum) / tapply(p$weight, p$id, sum)
  lapply(units, function(u) {
    if (is.null(u)) return(u)
    k <- match(u$unit, names(v))
    u$variance[!is.na(k)] <- v[k[!is.na(k)]]
    u
  })
}

#' @rdname frailty_link_uses
#' @param units Output of \code{frailty_link_units()}.
#' @param theta The frailty's variance.
#' @details Before the fit, the score must vary enough. Over \eqn{N} units
#'   its coefficient's standard error is about \eqn{\sqrt{G / (N s^2)}},
#'   \eqn{s^2} the score's variance and \eqn{G} the random intercept's; when
#'   \eqn{N s^2 < \theta}, a coefficient one standard error from 0 would put
#'   all of \eqn{G} on the frailty (whose log has variance about
#'   \eqn{\theta}), so the data cannot tell. This is a frailty variance
#'   estimated near 0, where the score hardly varies (and the fit can fail for
#'   want of it).
frailty_link_flat <- function(units, theta) {
  vapply(units, function(u) !is.null(u) && !isTRUE(nrow(u) * stats::var(u$score) >= theta), logical(1))
}

#' @rdname frailty_link_uses
#' @param drop Which biomarkers to fit without the score.
#' @param biomarkers The biomarkers' names.
frailty_link_flat_message <- function(drop, biomarkers, theta) {
  sprintf(paste0(
    "The survival sub-model's frailty (variance theta = %.3g) is too weak to tell how %s %s on it: ",
    "the patients' expected log frailties (`%s`) hardly differ. %s fit without `%s`."),
    theta, frailty_link_named(drop, biomarkers), if (sum(drop) == 1) "depends" else "depend",
    frailty_link_variable, if (sum(drop) == 1) "It was" else "They were", frailty_link_variable)
}

#' @rdname frailty_link_uses
#' @param beta The score's coefficient for each biomarker.
frailty_link_unsupported_message <- function(drop, beta, biomarkers, theta) {
  sprintf(paste0(
    "The frailty score's coefficient for %s (%s) would take more than 99%% of the random intercept's ",
    "variance: the survival sub-model's frailty (variance theta = %.3g) is too weak to tell how the ",
    "%s on it. %s fit without `%s`."),
    frailty_link_named(drop, biomarkers), paste(signif(beta[drop], 3), collapse = ", "), theta,
    if (sum(drop) == 1) "biomarker depends" else "biomarkers depend",
    if (sum(drop) == 1) "It was" else "They were", frailty_link_variable)
}

#' @rdname frailty_link_uses
frailty_link_named <- function(drop, biomarkers) paste(sprintf("`%s`", biomarkers[drop]), collapse = ", ")

#' @rdname frailty_link_uses
frailty_link_drop <- function(fixed_list, drop) {
  fixed_list[drop] <- lapply(fixed_list[drop], function(f)
    stats::update(f, stats::as.formula(paste(". ~ . -", frailty_link_variable))))
  fixed_list
}

#' @rdname frailty_link_uses
#' @param fit The \code{longitudinalSub.BJM} fit with the score among the
#'   covariates.
#' @return \code{frailty_link_correct()}: a list with \code{fit} (with the
#'   corrected \code{Sigma_fit} and the element \code{frailty_link}; \code{NULL}
#'   if some biomarker is \code{unsupported}), \code{unsupported} and
#'   \code{beta}.
frailty_link_correct <- function(fit, units, uses, frail, biomarkers) {
  var <- frailty_link_variable
  M <- length(fit$lfit)
  ### the score's error variance averaged over the grouping units
  lfit <- fit$lfit
  beta <- vapply(lfit, function(f) {
    b <- nlme::fixef(f)
    if (var %in% names(b)) b[[var]] else 0
  }, numeric(1))
  names(beta) <- biomarkers
  unit_variance <- unlist(lapply(units, function(u) stats::setNames(u$variance, u$unit)))
  unit_variance <- unit_variance[!duplicated(names(unit_variance))]
  mean_variance <- mean(unit_variance)

  ### positions of each biomarker's random intercept in Sigma_fit, which
  ### stacks the biomarkers' random effects in order, intercept first
  sizes <- vapply(lfit, function(f) nrow(as.matrix(nlme::getVarCov(f))), integer(1))
  intercept <- c(0, cumsum(sizes))[seq_len(M)] + 1
  Sigma <- fit$Sigma_fit

  ### after the fit: a coefficient whose correction would take (nearly) all
  ### of the random intercept's variance is not supported by the data either.
  ### Keeping it would let the frailty explain the biomarker's level between
  ### episodes, and the level would say nothing more about the event time.
  share <- mean_variance * beta^2 / diag(Sigma)[intercept]
  unsupported <- uses & share > 0.99
  if (any(unsupported)) return(list(fit = NULL, unsupported = unsupported, beta = beta))

  correction <- matrix(0, nrow(Sigma), ncol(Sigma))
  correction[intercept, intercept] <- mean_variance * tcrossprod(beta)
  corrected <- frailty_corrected_sigma(Sigma, correction)
  dimnames(corrected$Sigma) <- dimnames(Sigma)
  fit$Sigma_fit <- corrected$Sigma
  fit$frailty_link <- list(variable = var, group = frail$variable, theta = frail$theta,
                           coefficients = beta, mean_variance = mean_variance,
                           correction = corrected$method, Sigma_uncorrected = Sigma)
  list(fit = fit, unsupported = unsupported, beta = beta)
}

#' Subtract the frailty score's variance from the random-effects covariance
#'
#' @description \code{Sigma - correction} (\code{method = "exact"}): the
#' error of the frailty score adds to the random intercepts only, so only
#' their (co)variances are corrected. If that is not positive definite with a
#' margin (its smallest eigenvalue at least 1\% of that of \code{Sigma}) --
#' as when the random intercept and slope were estimated almost perfectly
#' correlated -- the variances are corrected and the random effects'
#' correlations kept instead (\code{"correlations kept"}): \code{S Sigma S}
#' with \code{S} the diagonal matrix of \eqn{\sqrt{1 - c_{ii} /
#' \Sigma_{ii}}}, positive definite whenever \code{Sigma} is. A variance the
#' correction would take below 1\% of its value is kept at 1\%
#' (\code{"floored"}); \code{longitudinalSubFrailty()} drops such a
#' biomarker's score before it gets here.
#' @return A list with \code{Sigma} and \code{method}.
#' @keywords internal
frailty_corrected_sigma <- function(Sigma, correction) {
  Sigma <- (Sigma + t(Sigma)) / 2
  min_eigen <- function(A) min(eigen(A, symmetric = TRUE, only.values = TRUE)$values)
  target <- Sigma - correction
  if (min_eigen(target) >= 0.01 * max(min_eigen(Sigma), 0)) return(list(Sigma = target, method = "exact"))
  corrected <- diag(correction) != 0
  ratio <- rep(1, nrow(Sigma))
  ratio[corrected] <- 1 - diag(correction)[corrected] / diag(Sigma)[corrected]
  floored <- ratio < 0.01
  ratio[floored] <- 0.01
  scale <- sqrt(ratio)
  list(Sigma = Sigma * outer(scale, scale), method = if (any(floored)) "floored" else "correlations kept")
}

#' Check that a frailty-linked longitudinal sub-model meets its survival sub-model
#'
#' @description For \code{predictRisk()} and \code{predictRecurrentCount()}:
#' a longitudinal sub-model fit with \code{frailty_score} (by \code{fitBJM()}
#' or \code{longitudinalSub(frailty = )}) must be used with a survival
#' sub-model that has the same frailty (grouping variable); a different
#' variance \eqn{\theta} is warned about. Then the
#' frailty-score column of the prediction data is set to 0: the prediction
#' integrates over the frailty instead.
#' @return \code{data_list}, with the column set.
#' @keywords internal
frailty_link_prepare <- function(data_list, long_fit_all, survival_fit_all) {
  link <- long_fit_all$frailty_link
  if (is.null(link)) return(data_list)
  frail <- survival_fit_all$frailty
  if (is.null(frail) || !identical(frail$variable, link$group)) {
    stop(sprintf(paste0(
      "`long_fit_all` shares the frailty of a survival sub-model with frailty(%s) (it was fit with ",
      "`frailty_score`, by fitBJM() or longitudinalSub(frailty = )), but `survival_fit_all` has %s. Pass ",
      "that survival sub-model, through updateFrailty() with the patients' earlier episodes."),
      link$group, if (is.null(frail)) "no frailty term" else sprintf("frailty(%s)", frail$variable)),
      call. = FALSE)
  }
  if (abs(frail$theta - link$theta) > 1e-6 * max(1, link$theta)) {
    warning(sprintf(paste0(
      "`long_fit_all` was fit with the frailty of a survival sub-model with variance %.4g, but ",
      "`survival_fit_all` has %.4g: fit them together, with fitBJM() or ",
      "longitudinalSub(frailty = survival_fit_all)."),
      link$theta, frail$theta), call. = FALSE)
  }
  lapply(data_list, function(d) {
    d[[link$variable]] <- rep(0, nrow(d))
    d
  })
}

#' Error for a frailty-linked longitudinal sub-model where it is not supported
#' @keywords internal
assert_not_frailty_linked <- function(long_fit_all) {
  if (!is.null(long_fit_all$frailty_link)) {
    stop(paste0(
      "`long_fit_all` shares the survival sub-model's frailty (it was fit with `frailty_score`); of the ",
      "prediction functions, only predictRisk() and predictRecurrentCount() support such a fit (predict() ",
      "with type = \"risk\" or \"recurrent_count\")."),
      call. = FALSE)
  }
  invisible(TRUE)
}

#' Inner products with the inverse of a factored covariance
#'
#' @description \eqn{a^\top \Sigma^{-1} e_k} for every column \eqn{e_k} of
#' \code{E}, with \eqn{\Sigma} factored by \code{cov_factor()} (see there for
#' the Woodbury form).
#' @param fac The result of \code{cov_factor()}.
#' @param a A vector of length \code{N}.
#' @param E An \code{N x m} matrix (or a vector).
#' @return A vector of length \code{m}; \code{NA} if the covariance is not
#'   positive definite.
#' @keywords internal
cov_inner <- function(fac, a, E) {
  E <- as.matrix(E)
  if (fac$method == "empty") return(rep(0, ncol(E)))
  if (fac$method == "dense") {
    if (is.null(fac$dec)) return(rep(NA_real_, ncol(E)))
    return(colSums(c(backsolve(fac$dec, a, transpose = TRUE)) * backsolve(fac$dec, E, transpose = TRUE)))
  }
  ra <- a * fac$r_inv
  ua <- backsolve(fac$K_chol, crossprod(fac$B, ra), transpose = TRUE)
  uE <- backsolve(fac$K_chol, crossprod(fac$B, E * fac$r_inv), transpose = TRUE)
  colSums(E * ra) - colSums(c(ua) * uE)
}

#' The longitudinal log density as a function of the log frailty
#'
#' @description With the frailty score a main effect with coefficients
#' \eqn{x} (per observation, \eqn{\beta_f} of its biomarker), the log density
#' of a patient's observations \eqn{y} given the event time \eqn{T} (and type)
#' and the log frailty \eqn{c} is quadratic in \eqn{c}:
#' \deqn{\ell(T, c) = \ell_0(T) + c\, u(T) - c^2 w / 2,}
#' with \eqn{\ell_0} the log density at \eqn{c = 0}, \eqn{u(T) = x^\top
#' V^{-1} (y - \mu_0(T))} and \eqn{w = x^\top V^{-1} x}. This returns
#' \eqn{\ell_0} and \eqn{u} at every grid point, and \eqn{w}, for every
#' patient, built as \code{conditionalYT()}/\code{conditionalYDT()} build
#' the density.
#' @param event_type_variable \code{NULL} without competing risks, otherwise
#'   the event type, whose values 0 and 1 give the list's two elements.
#' @return A list with \code{l0} and \code{u}, each a list of one matrix per
#'   event type (rows: \code{l_i}, columns: patients; from the biomarkers
#'   the patient has measurements of), \code{w} (one per patient) and
#'   \code{patient_ids}.
#' @keywords internal
linked_long_terms <- function(data_predict_all, long_fit_all, l_i, survival_variable, time_variable,
                              survival_variable_all, survival_trans_function, event_type_variable = NULL) {
  lfit <- long_fit_all$lfit
  Sigma <- long_fit_all$Sigma_fit
  link <- long_fit_all$frailty_link
  num <- as.character(nlme::splitFormula(long_fit_all$long_sub_random[[1]], "|")[[2]])[2]
  M <- length(lfit)
  sigma_long <- vapply(lfit, function(f) f$sigma, numeric(1))
  data.long <- data_predict_all
  if (!is.list(data.long) || is.data.frame(data.long)) data.long <- rep(list(data.long), M)
  data_index <- if (length(data.long) == 1) rep(1, M) else seq_len(M)
  ### every patient with a row of some biomarker (draw_open_linked() passes
  ### only the measurements, so a patient may have none of the first)
  patient_ids <- unique(unlist(lapply(data.long, function(d) as.character(d[[num]]))))
  patient_ids <- patient_ids[!is.na(patient_ids)]
  n <- length(patient_ids)
  K <- length(l_i)
  types <- if (is.null(event_type_variable)) list(list()) else
    list(stats::setNames(list(0), event_type_variable), stats::setNames(list(1), event_type_variable))
  if (n > 0) {
    for (i in seq_len(M)) assert_uses_event_time(formula(lfit[[i]]), i, survival_variable, survival_variable_all)
  }
  ### each biomarker's mean at frailty score 0, every row and grid point at once
  mean_grids <- lapply(types, function(fixed) lapply(seq_len(M), function(i) {
    xlev_i <- if (!is.null(long_fit_all$xlevels)) long_fit_all$xlevels[[i]] else NULL
    fixed_mean_grid(data.long[[data_index[i]]], lfit[[i]], xlev_i, l_i, survival_variable,
                    survival_variable_all, survival_trans_function,
                    fixed_values = c(stats::setNames(list(0), link$variable), fixed))
  }))
  l0 <- u <- rep(list(matrix(NA_real_, K, n)), length(types))
  w <- rep(NA_real_, n)
  response_names <- longitudinal_response_names(long_fit_all)
  for (p in seq_len(n)) {
    patient_data <- select_patient_longitudinal_data(data.long, num, patient_ids[p], M, time_variable,
                                                     response_names)
    design <- build_conditional_design(patient_data$rep_num_i_list, patient_data$data_num_i_list,
                                       lfit, Sigma, sigma_long, time_variable, M, long_fit_all$long_sub_random)
    rows <- patient_data$rows
    y <- rowSums(design$longitudinal_all_matrix)
    x <- rep(unname(link$coefficients), lengths(rows))
    w[p] <- cov_inner(design$cov_fac, x, x)
    for (j in seq_along(types)) {
      mu <- do.call(rbind, lapply(seq_len(M), function(i) mean_grids[[j]][[i]][rows[[i]], , drop = FALSE]))
      resid <- y - mu
      l0[[j]][, p] <- cov_logdens(design$cov_fac, resid)
      u[[j]][, p] <- cov_inner(design$cov_fac, x, resid)
    }
  }
  list(l0 = l0, u = u, w = w, patient_ids = patient_ids)
}

#' Integration nodes for the log frailty
#'
#' @description A grid of \code{Q} equally spaced values \eqn{c_q} of the
#' log frailty for each patient (one column each), with the log of the
#' prior mass of each, from the patient's gamma(\code{shape}, \code{rate})
#' frailty distribution given their earlier episodes (the midpoint rule on
#' the density of \eqn{\log Z}). The integrand -- that density, the
#' longitudinal density \eqn{\ell(T, c)} and the probability of the event
#' time's interval -- is log-concave in \eqn{c} at each \eqn{T}, so a grid
#' spaced at a fraction of its narrowest posterior standard deviation over
#' its whole support integrates it almost exactly. The grid covers the
#' frailty distribution given the history and survival to the prediction
#' time (\eqn{Z \sim} gamma(\code{shape}, \code{rate} + \eqn{H_s}), and one
#' more event), from its \eqn{10^{-7}} to its \eqn{1 - 10^{-7}} quantile,
#' widened to take in the conditional posterior mode of \eqn{c} (plus 7
#' standard deviations) at every event time whose posterior weight is
#' within \eqn{e^{-40}} of the largest.
#' @param shape,rate Each patient's frailty distribution (\code{frailty_params()}).
#' @param H_s,H_lo,H_hi The patients' cumulative hazards at \eqn{Z = 1}: to
#'   the prediction time (a vector), and to the lower and upper edge of each
#'   event-time interval (matrices, one column per patient).
#' @param terms Output of \code{linked_long_terms()}.
#' @param spacing The grid spacing, in posterior standard deviations.
#' @param max_nodes Most nodes per patient.
#' @return A list with \code{c} and \code{log_weight}, \code{Q x n} matrices.
#' @keywords internal
frailty_link_nodes <- function(shape, rate, H_s, H_lo, H_hi, terms,
                               spacing = getOption("BJM.frailty_node_spacing", 0.5), max_nodes = 400) {
  n <- length(shape)
  K <- nrow(H_lo)
  rate_s <- rate + H_s
  w <- terms$w
  w[is.na(w)] <- 0
  eps <- 1e-7
  lo <- log(stats::qgamma(eps, shape, rate_s))
  hi <- log(stats::qgamma(eps, shape + 1, rate_s, lower.tail = FALSE))
  ### the prior's own curvature at its mode, in c
  curvature <- shape
  A_shape <- matrix(shape, K, n, byrow = TRUE)
  B_rate <- matrix(rate_s, K, n, byrow = TRUE)
  W <- matrix(w, K, n, byrow = TRUE)
  modes <- lapply(seq_along(terms$u), function(j) {
    u <- terms$u[[j]]
    u[is.na(u)] <- 0
    A <- A_shape + u
    ### the mode of c (a + u) - c^2 w / 2 - rate_s e^c: Newton from the right
    ### of the root of its decreasing, concave derivative converges monotonically
    m <- pmax(log((pmax(A, 0) + 1) / B_rate), 0)
    for (it in seq_len(100)) {
      e <- B_rate * exp(m)
      step <- (A - W * m - e) / (W + e)
      step[!is.finite(step)] <- 0
      m <- m + step
      if (max(abs(step)) < 1e-8) break
    }
    e <- B_rate * exp(m)
    z <- exp(m)
    interval <- exp(-z * pmax(H_lo - H_s, 0)) - exp(-z * pmax(H_hi - H_s, 0))
    profile <- terms$l0[[j]] + A * m - 0.5 * W * m^2 - e + log(pmax(interval, 1e-300))
    list(m = m, kappa = W + e, profile = profile)
  })
  profile_max <- do.call(pmax, c(lapply(modes, function(x) {
    p <- x$profile
    p[!is.finite(p)] <- -Inf
    apply(p, 2, max)
  }), na.rm = TRUE))
  for (x in modes) {
    p <- x$profile
    relevant <- is.finite(p) & p >= rep(profile_max - 40, each = K)
    sd <- 1 / sqrt(x$kappa)
    lo_j <- suppressWarnings(apply(ifelse(relevant, x$m - 7 * sd, Inf), 2, min))
    hi_j <- suppressWarnings(apply(ifelse(relevant, x$m + 7 * sd, -Inf), 2, max))
    k_j <- suppressWarnings(apply(ifelse(relevant, x$kappa, -Inf), 2, max))
    lo <- pmin(lo, lo_j, na.rm = TRUE)
    hi <- pmax(hi, hi_j, na.rm = TRUE)
    curvature <- pmax(curvature, k_j, na.rm = TRUE)
  }
  h <- spacing / sqrt(curvature + 1)
  width <- hi - lo
  Q <- suppressWarnings(max(ceiling(width / h), na.rm = TRUE))
  Q <- if (is.finite(Q)) min(max(Q, 24), max_nodes) else 24
  step <- width / Q
  c_nodes <- outer(seq_len(Q) - 0.5, step) + matrix(lo, Q, n, byrow = TRUE)
  ### the density of log Z, Z ~ gamma(shape, rate), times the node spacing
  log_weight <- matrix(shape * log(rate) - lgamma(shape) + log(step), Q, n, byrow = TRUE) +
    rep(shape, each = Q) * c_nodes - rep(rate, each = Q) * exp(c_nodes)
  list(c = c_nodes, log_weight = log_weight)
}

#' Joint posterior of the event time and the frailty on a grid
#'
#' @description Shared by \code{predictRisk()} and
#' \code{predictRecurrentCount()} for a longitudinal sub-model that shares
#' the survival sub-model's frailty: for each patient, the unnormalized
#' posterior mass of each event-time interval \eqn{(e_{k-1}, e_k]}, log
#' frailty node \eqn{c_q} and event type \eqn{d},
#' \deqn{\pi(c_q) \exp(\ell_d(T_k, c_q)) P(D = d \mid T_k)
#'   [\exp(-z_q H_{k-1}) - \exp(-z_q H_k)],}
#' with \eqn{z_q = e^{c_q}}, \eqn{\pi} the frailty distribution given the
#' earlier episodes and \eqn{H} the cumulative hazards at \eqn{Z = 1}.
#' Everything but the sum is set up here: the integrand's per-patient log
#' shift (its largest value over all cells), so that it never overflows.
#' @param data_predict_all Prediction data with every patient's covariates
#'   in its first data frame (the survival part).
#' @param data_long Their biomarker measurements (complete rows).
#' @param lower,upper The intervals' edges, tiling the grid (each lower edge
#'   the previous upper one); an upper edge of \code{Inf} is the open cell
#'   beyond the grid (see \code{prepare_infinity_grid()}).
#' @param points The event times the intervals are evaluated at; by default
#'   their mean event times (see \code{cell_centers()}), and for the open
#'   cell its lower edge.
#' @param prediction_time The time the patients are known to be event-free to.
#' @return A list with the pieces, one column per patient of
#'   \code{data_predict_all[[1]]}.
#' @keywords internal
linked_setup <- function(data_predict_all, data_long, long_fit_all, survival_fit_all, lower, upper,
                         prediction_time, survival_variable, time_variable, survival_variable_all,
                         survival_trans_function, points = NULL) {
  has_cr <- length(survival_fit_all$form_conditional_cr) != 0
  event_type_variable <- if (has_cr) all.vars(survival_fit_all$form_conditional_cr[[2]]) else NULL
  K <- length(lower)
  setup <- conditional_survival_setup(data_predict_all, long_fit_all, survival_fit_all)
  mids <- if (is.null(points)) {
    stopifnot(K > 0, all(lower[-1] == upper[-K]))
    cell_centers(data_predict_all, long_fit_all, survival_fit_all, c(lower, upper[K]), setup = setup)
  } else points
  n <- length(setup$lp)
  H_lo <- H_hi <- matrix(NA_real_, K, n)
  H_s <- rep(NA_real_, n)
  for (g in setup$groups) {
    r <- exp(setup$lp[g$patients])
    L <- cumulative_baseline_at(g$cum_basehaz, c(prediction_time, lower, upper))
    H_s[g$patients] <- L[1] * r
    H_lo[, g$patients] <- outer(L[1 + seq_len(K)], r)
    H_hi[, g$patients] <- outer(L[1 + K + seq_len(K)], r)
  }
  ### the open cell holds all the survival probability beyond its lower edge
  ### (that of never having the event too, when the extrapolated hazard is 0)
  H_hi[!is.finite(upper), ] <- Inf
  frail <- setup$frailty

  ### the biomarker terms, in the patient order of the survival part; a
  ### patient without measurements contributes nothing (f(Y | T, Z) = 1)
  ids <- prediction_patient_ids(data_predict_all, long_fit_all)
  n_types <- if (has_cr) 2 else 1
  terms <- list(l0 = rep(list(matrix(0, K, n)), n_types), u = rep(list(matrix(0, K, n)), n_types),
                w = rep(0, n))
  if (!is.null(data_long) && any(vapply(data_long, nrow, integer(1)) > 0)) {
    found <- linked_long_terms(data_long, long_fit_all, mids, survival_variable, time_variable,
                               survival_variable_all, survival_trans_function, event_type_variable)
    cols <- match(found$patient_ids, ids)
    keep <- !is.na(cols)
    for (j in seq_len(n_types)) {
      terms$l0[[j]][, cols[keep]] <- found$l0[[j]][, keep]
      terms$u[[j]][, cols[keep]] <- found$u[[j]][, keep]
    }
    terms$w[cols[keep]] <- found$w[keep]
  }
  log_type <- if (has_cr) {
    lapply(conditionalDT(data_predict_all, long_fit_all, survival_fit_all, l_i = mids), log)
  } else list(matrix(0, K, n))

  nodes <- frailty_link_nodes(frail$shape, frail$rate, H_s, H_lo, H_hi, terms)
  out <- list(H_lo = H_lo, H_hi = H_hi, terms = terms, log_type = log_type, nodes = nodes,
              patient_ids = ids, n_types = n_types, K = K, n = n, lower = lower, upper = upper)
  ### the per-patient shift: the largest log integrand without the interval
  ### probability (at most 1)
  top <- rep(list(matrix(-Inf, K, n)), n_types)
  for (q in seq_len(nrow(nodes$c))) {
    for (j in seq_len(n_types)) {
      top[[j]] <- pmax(top[[j]], linked_log_integrand(out, q, j), na.rm = TRUE)
    }
  }
  out$shift <- do.call(patient_log_shift, top)
  out
}

#' @describeIn linked_setup The log integrand without the interval
#'   probability, at node \code{q} and event type \code{j}: a \code{K x n}
#'   matrix.
#' @param setup Output of \code{linked_setup()}.
#' @param q,j A node and an event type.
linked_log_integrand <- function(setup, q, j) {
  c_q <- setup$nodes$c[q, ]
  K <- setup$K
  setup$terms$l0[[j]] + setup$terms$u[[j]] * rep(c_q, each = K) -
    rep(0.5 * setup$terms$w * c_q^2 - setup$nodes$log_weight[q, ], each = K) + setup$log_type[[j]]
}

#' @describeIn linked_setup Probability of each interval given the frailty at
#'   node \code{q}: a \code{K x n} matrix.
linked_interval_prob <- function(setup, q) {
  z <- rep(exp(setup$nodes$c[q, ]), each = setup$K)
  exp(-setup$H_lo * z) - exp(-setup$H_hi * z)
}

#' @describeIn linked_setup The posterior mass of each interval and event
#'   type, summed over the frailty: a list of \code{K x n} matrices, one per
#'   event type, scaled by the patient's shift.
linked_masses <- function(setup) {
  mass <- rep(list(matrix(0, setup$K, setup$n)), setup$n_types)
  shift <- rep(setup$shift, each = setup$K)
  for (q in seq_len(nrow(setup$nodes$c))) {
    interval <- linked_interval_prob(setup, q)
    for (j in seq_len(setup$n_types)) {
      mass[[j]] <- mass[[j]] + exp(linked_log_integrand(setup, q, j) - shift) * interval
    }
  }
  mass
}

#' Risk under a longitudinal sub-model that shares the frailty
#'
#' @description The \code{predictRisk()} computation for a longitudinal
#' sub-model fit with \code{longitudinalSub(frailty = )}: the posterior of the
#' event time (and type) integrates over the patient's frailty jointly with
#' the biomarkers, on the window grid (\code{edges_window}) and the grid
#' beyond it (\code{edges_tail}), whose cells are evaluated at \code{points}
#' (those of \code{predictRisk()}).
#' @return A list with \code{risk_prob_1} and \code{risk_prob_2} (\code{NULL}
#'   without competing risks), named by patient.
#' @keywords internal
linked_risk <- function(data_predict_all, long_fit_all, survival_fit_all, edges_window, edges_tail,
                        survival_variable, time_variable, survival_variable_all, survival_trans_function,
                        points) {
  lower <- c(edges_window[-length(edges_window)], edges_tail[-length(edges_tail)])
  upper <- c(edges_window[-1], edges_tail[-1])
  in_window <- seq_along(lower) < length(edges_window)
  setup <- linked_setup(data_predict_all, data_predict_all, long_fit_all, survival_fit_all, lower, upper,
                        edges_window[1], survival_variable, time_variable, survival_variable_all,
                        survival_trans_function, points = points)
  mass <- linked_masses(setup)
  total <- Reduce(`+`, lapply(mass, colSums))
  risk <- lapply(mass, function(m) {
    stats::setNames(clamp_risk_prob(colSums(m[in_window, , drop = FALSE]), total), setup$patient_ids)
  })
  list(risk_prob_1 = risk[[1]], risk_prob_2 = if (setup$n_types == 2) risk[[2]])
}

#' Draw the open episode's event time, type and the frailty jointly
#'
#' @description Stage 1 of \code{predictRecurrentCount()} for a
#' longitudinal sub-model that shares the frailty: \code{n_sim} draws per
#' patient of the open episode's event time and type and the patient's
#' frailty, from their joint posterior given the earlier episodes and the
#' open episode's biomarkers (see \code{linked_setup()}), on the event-time
#' grid \code{simulateTrajectory()} uses (event time from the survival
#' sub-model given the frailty, within its interval, see
#' \code{draw_within_cells()}, or for the open cell beyond the grid, beyond
#' it, see \code{draw_beyond_grid()}). The later
#' episodes are then drawn given that frailty.
#' @param pids The patients, in the order of the returned rows.
#' @return A list of \code{length(pids) x n_sim} matrices: \code{event_time}
#'   (on the episode clock), \code{type} (0, or 1 for the event type coded
#'   1) and \code{Z}; \code{NA} rows for a patient not at risk.
#' @keywords internal
draw_open_linked <- function(data_predict, long_fit_all, survival_fit_all, prediction_time, time_variable,
                             survival_variable_all, survival_trans_function, n_sim, bandcount2, pids) {
  M <- length(long_fit_all$lfit)
  data_list <- if (is.data.frame(data_predict)) rep(list(data_predict), M) else data_predict
  survival_variable <- survival_time_variable(survival_fit_all)
  has_cr <- length(survival_fit_all$form_conditional_cr) != 0
  event_type_variable <- if (has_cr) all.vars(survival_fit_all$form_conditional_cr[[2]]) else NULL
  data_list <- drop_after_prediction_time(data_list, time_variable, prediction_time)
  for (i in seq_len(M)) {
    for (v in c(survival_variable, event_type_variable)) {
      if (!v %in% names(data_list[[i]])) data_list[[i]][[v]] <- NA_real_
    }
  }
  data_list <- subset_at_risk(data_list, survival_variable, prediction_time)
  ### the biomarker history: complete rows only
  data_long <- lapply(seq_len(M), function(i)
    complete_history_rows(data_list[[i]], i, long_fit_all, survival_variable,
                          c(event_type_variable, unlist(survival_variable_all))))

  surv_setup <- conditional_survival_setup(data_list, long_fit_all, survival_fit_all)
  upper_bound <- integration_upper_bound(data_list, long_fit_all, survival_fit_all, prediction_time,
                                         min_upper = prediction_time, setup = surv_setup)
  edges <- c(equal_mass_edges(data_list, long_fit_all, survival_fit_all, prediction_time, upper_bound,
                              bandcount2 + 1, setup = surv_setup), Inf)
  lower <- edges[-length(edges)]
  upper <- edges[-1]
  setup <- linked_setup(data_list, data_long, long_fit_all, survival_fit_all, lower, upper, prediction_time,
                        survival_variable, time_variable, survival_variable_all, survival_trans_function)

  n_p <- length(pids)
  out <- list(event_time = matrix(NA_real_, n_p, n_sim), type = matrix(NA_real_, n_p, n_sim),
              Z = matrix(NA_real_, n_p, n_sim))
  K <- setup$K
  Q <- nrow(setup$nodes$c)
  for (p in seq_len(setup$n)) {
    row <- match(setup$patient_ids[p], pids)
    if (is.na(row)) next
    ### the patient's cells: interval k, node q, type j (k fastest)
    z <- exp(setup$nodes$c[, p])
    interval <- exp(-outer(setup$H_lo[, p], z)) - exp(-outer(setup$H_hi[, p], z))
    weight <- unlist(lapply(seq_len(setup$n_types), function(j) {
      log_f <- outer(setup$terms$l0[[j]][, p] + setup$log_type[[j]][, p], rep(1, Q)) +
        outer(setup$terms$u[[j]][, p], setup$nodes$c[, p]) +
        matrix(setup$nodes$log_weight[, p] - 0.5 * setup$terms$w[p] * setup$nodes$c[, p]^2, K, Q, byrow = TRUE)
      exp(log_f - setup$shift[p]) * interval
    }))
    weight[!is.finite(weight) | weight < 0] <- 0
    if (sum(weight) <= 0) {
      warning(sprintf("Patient %s has no event time with positive posterior weight; skipped.",
                      setup$patient_ids[p]), call. = FALSE)
      next
    }
    cell <- sample.int(length(weight), n_sim, replace = TRUE, prob = weight) - 1L
    k <- cell %% K + 1L
    q <- (cell %/% K) %% Q + 1L
    j <- cell %/% (K * Q) + 1L
    in_open <- !is.finite(upper[k])
    ### within its interval, from the survival sub-model given the frailty
    out$event_time[row, !in_open] <- draw_within_cells(surv_setup, p, lower[k[!in_open]], upper[k[!in_open]],
                                                       z = z[q[!in_open]])
    if (any(in_open)) {
      out$event_time[row, in_open] <- draw_beyond_grid(surv_setup, p, sum(in_open), upper_bound,
                                                       z = z[q[in_open]])
    }
    out$type[row, ] <- if (has_cr) j - 1 else 0
    out$Z[row, ] <- z[q]
  }
  out
}
