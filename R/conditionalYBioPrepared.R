#' A predicted biomarker's conditional densities, prepared once per patient
#'
#' @description \code{conditionalYTBio()} and \code{conditionalYDTBio()} give
#' the log density of a patient's measurements together with a candidate
#' value \eqn{y} of biomarker \code{bio_i} at \code{time_new}, given the
#' event time (and type) at every grid point \code{l_i}. Everything but the
#' candidate value -- the patient's rows, the factored covariance and the
#' means at every grid point -- is the same for every \eqn{y}.
#' \code{bio_density_prepare()} works these out once per patient, and
#' \code{bio_density_evaluate()} then gives the densities at any candidate
#' values with matrix arithmetic alone. \code{compute_bio_marker_step()}
#' keeps the prepared object for the predictions of one biomarker, so the
#' coarse grid, the final grid and each doubling of an \code{"auto"}
#' \code{bandcount3} reuse it.
#'
#' The densities are those \code{conditionalYTBio()} and
#' \code{conditionalYDTBio()} gave when they built every candidate's rows
#' afresh: the same rows, covariance and means enter
#' \code{cov_logdens_grid()}.
#'
#' @param time_new Time of the predicted measurement.
#' @param bio_i Index of the predicted biomarker.
#' @param data_predict_all Prediction data (a data frame, or a list of one
#'   per biomarker).
#' @param long_fit_all Output of \code{longitudinalSub()}.
#' @param l_i Grid of event times.
#' @param survival_variable,time_variable,survival_variable_all,survival_trans_function
#'   As in \code{conditionalYTBio()}.
#' @param event_type_variable \code{NULL} without competing risks; else the
#'   event-type variable, whose values 0 and 1 are each given a mean.
#' @return \code{bio_density_prepare()}: a list with \code{K} (grid points),
#'   \code{n_types} (1, or 2 with competing risks) and \code{patients}, one
#'   element per patient (\code{NULL} for one with no row in
#'   \code{bio_i}'s data) holding the covariance factor \code{fac}, the
#'   stacked measurements \code{base}, the position \code{pos} of the
#'   candidate value in them and the means \code{mu} (one matrix per event
#'   type, 0 then 1).
#' @keywords internal
#' @noRd
bio_density_prepare <- function(time_new, bio_i, data_predict_all, long_fit_all, l_i, survival_variable,
                                time_variable, survival_variable_all, survival_trans_function,
                                event_type_variable = NULL) {
  assert_not_frailty_linked(long_fit_all)
  lfit <- long_fit_all$lfit
  num <- as.character(nlme::splitFormula(long_fit_all$long_sub_random[[1]], "|")[[2]])[2]
  n_longitudinal <- length(lfit)
  data.long <- data_predict_all
  if (!is.list(data.long) || is.data.frame(data.long)) {
    data.long <- rep(list(data.long), n_longitudinal)
  }
  ids <- unlist(data.long[[1]][!duplicated(data.long[[1]][num]), ][num])
  checked <- FALSE
  patients <- lapply(ids, function(num_i) {
    ### the candidate value enters neither the covariance nor the means
    patient_data <- select_patient_longitudinal_data_bio(data.long, num, num_i, n_longitudinal, time_variable,
                                                         bio_i, time_new, NA_real_, long_fit_all)
    if (is.null(patient_data)) return(NULL)
    data_num_i_list <- patient_data$data_num_i_list
    if (!checked) {
      for (i in seq_len(n_longitudinal)) {
        assert_uses_event_time(formula(lfit[[i]]), i, survival_variable, survival_variable_all)
      }
      checked <<- TRUE
    }
    base <- unname(build_longitudinal_matrix_bio(data_num_i_list, lfit, bio_i, patient_data$Y_select_all,
                                                 n_longitudinal, NA_real_)[1, ])
    pos <- sum(vapply(data_num_i_list[seq_len(bio_i)], nrow, numeric(1)))
    mean_at <- function(fixed_values) {
      patient_mean_grid(data_num_i_list, long_fit_all, l_i, survival_variable,
                        survival_variable_all, survival_trans_function, fixed_values = fixed_values)
    }
    mu <- if (is.null(event_type_variable)) {
      list(mean_at(list()))
    } else {
      lapply(c(0, 1), function(d) mean_at(stats::setNames(list(d), event_type_variable)))
    }
    fac <- process_variance_factor(data_num_i_list, long_fit_all)
    list(fac = fac, base = base, pos = pos, mu = mu, quad = candidate_quadratic(fac, base, pos, mu))
  })
  list(K = length(l_i), n_types = if (is.null(event_type_variable)) 1L else 2L, patients = patients)
}

#' @rdname bio_density_prepare
#' @param prep Output of \code{bio_density_prepare()}.
#' @param Y_all Candidate values of the predicted biomarker.
#' @return \code{bio_density_evaluate()}: as \code{conditionalYTBio()} (one
#'   event type) or \code{conditionalYDTBio()} (two): a list with one
#'   element per event type, each a list with one \code{K} x patients
#'   matrix of log densities per candidate value.
#' @keywords internal
#' @noRd
bio_density_evaluate <- function(prep, Y_all) {
  n_y <- length(Y_all)
  K <- prep$K
  n_pat <- length(prep$patients)
  out <- lapply(seq_len(prep$n_types), function(t) array(NA_real_, c(K, n_pat, n_y)))
  for (p in seq_len(n_pat)) {
    pt <- prep$patients[[p]]
    if (is.null(pt)) next
    if (!is.null(pt$quad)) {
      q <- pt$quad
      for (t in seq_len(prep$n_types)) {
        qt <- q$types[[t]]
        d <- outer(Y_all, qt$center, "-")
        out[[t]][, p, ] <- t(q$const - 0.5 * (rep(qt$q0, each = n_y) + 2 * d * rep(qt$h, each = n_y) +
                                                 d^2 * q$a))
      }
      next
    }
    x <- matrix(pt$base, n_y, length(pt$base), byrow = TRUE)
    x[, pt$pos] <- Y_all
    for (t in seq_len(prep$n_types)) {
      out[[t]][, p, ] <- t(cov_logdens_grid(pt$fac, x, pt$mu[[t]]))
    }
  }
  lapply(out, function(a) lapply(seq_len(n_y), function(y) matrix(a[, , y], K, n_pat)))
}

#' The log density as a quadratic in the candidate value
#'
#' @description For \code{bio_density_prepare()}: the candidate value
#' \eqn{y} enters a patient's residual vector at one position only, so with
#' \eqn{d = y - \mu_{pos}(t)} (its residual at grid point \eqn{t}) the
#' quadratic form is \eqn{q_0(t) + 2 d h(t) + d^2 a}, where \eqn{q_0(t)} is
#' that of the residuals with 0 at the candidate's position,
#' \eqn{g = \Sigma^{-1} e_{pos}}, \eqn{h(t)} the residuals' inner product
#' with \eqn{g} and \eqn{a = g_{pos}}. Two solves per patient then give the
#' log density of every candidate value at every grid point, instead of one
#' solve per candidate value. Centring at the mean keeps \eqn{d} small near
#' the density's mode, so the terms do not cancel.
#' @param fac The patient's \code{cov_factor()}.
#' @param base The patient's stacked measurements (the candidate's position
#'   \code{pos} is ignored).
#' @param pos The candidate's position.
#' @param mu The means, one matrix per event type (stacked rows x grid
#'   points).
#' @return \code{NULL} for a covariance that is not positive definite (left
#'   to \code{cov_logdens_grid()}), else a list with \code{const},
#'   \code{a} and, per event type, \code{center}, \code{q0} and \code{h}.
#' @keywords internal
#' @noRd
candidate_quadratic <- function(fac, base, pos, mu) {
  if (!(fac$method == "woodbury" || (fac$method == "dense" && !is.null(fac$dec)))) return(NULL)
  e_pos <- numeric(fac$N)
  e_pos[pos] <- 1
  g <- cov_solve(fac, e_pos)
  types <- lapply(mu, function(m) {
    E0 <- unname(base) - m
    E0[pos, ] <- 0
    list(center = m[pos, ], q0 = cov_quad(fac, E0), h = colSums(E0 * g))
  })
  list(const = -0.5 * (fac$N * log(2 * pi) + fac$logdet), a = g[pos], types = types)
}
