#' Build the per-patient longitudinal design pieces for a mixed
#' continuous/ordinal (Gaussian-copula) joint model
#'
#' @description Copula-aware counterpart to \code{build_conditional_design()}
#' (see \code{R/conditionalDesign.R}), for use whenever
#' \code{long_fit_all$biomarker_type} contains at least one \code{"ordinal"}
#' biomarker (see \code{longitudinalSubCopula()}). Continuous biomarkers'
#' rows are handled identically to \code{build_conditional_design()}: their
#' exact observed value is recorded. For an ordinal biomarker's rows, the
#' exact underlying latent Gaussian score is unobserved -- only the pair of
#' cumulative-link thresholds (\code{long_fit_all$thresholds[[m]]}) bracketing
#' the observed category is known (the classical Albert & Chib probit
#' data-augmentation representation, same convention as
#' \code{longitudinalSubVarCopula()} in \code{R/copulaLongitudinal.R}: latent
#' score \code{Z = eta + epsilon}, \code{epsilon ~ N(0, 1)}, category
#' \code{k} iff \code{full_alpha[k] < Z <= full_alpha[k+1]} with
#' \code{full_alpha = c(-Inf, alpha_m, Inf)}, thresholds used directly with
#' no sign flip).
#'
#' The random-effects design (\code{A_i}) and \code{Sigma_all} construction
#' is unchanged in form from \code{build_conditional_design()} -- marker type
#' only affects \code{sigma.longitudinal} (already fixed at \code{1} for
#' ordinal markers by the caller, the probit identification constraint; see
#' \code{longitudinalSubCopula()}), which flows in exactly the same way for
#' both continuous and ordinal markers.
#'
#' @return A list with \code{y_all_vec} (stacked observed values; \code{NA}
#' at ordinal-marker rows), \code{alpha_lower_vec}/\code{alpha_upper_vec}
#' (stacked threshold bounds; \code{NA} at continuous-marker rows),
#' \code{row_marker_type} (stacked per-row \code{"continuous"}/\code{"ordinal"}
#' label), \code{parameter_matrix} (block-diagonal fixed-effect coefficients,
#' \code{lfit[[i]]$coefficients$fixed} for continuous markers,
#' \code{lfit[[i]]$beta} -- no intercept -- for ordinal markers), and
#' \code{Sigma_all}.
#' @keywords internal
build_conditional_design_copula <- function(rep_num_i_list, data_num_i_list, lfit, Sigma,
                                             sigma.longitudinal, time_variable, n_longitudinal,
                                             biomarker_type, long_sub_fixed, thresholds,
                                             long_sub_random) {
  n_total <- sum(sapply(data_num_i_list, nrow))
  y_all_vec <- rep(NA_real_, n_total)
  alpha_lower_vec <- rep(NA_real_, n_total)
  alpha_upper_vec <- rep(NA_real_, n_total)
  row_marker_type <- character(n_total)

  length_y <- rep(0, n_longitudinal + 1)
  for (i in 1:n_longitudinal) {
    ni <- nrow(data_num_i_list[[i]])
    length_y[i + 1] <- length_y[i] + ni
    ### a biomarker the patient has no measurement of has no rows
    idx <- length_y[i] + seq_len(ni)
    row_marker_type[idx] <- biomarker_type[i]

    if (biomarker_type[i] == "continuous") {
      longname <- as.character(formula(lfit[[i]]))[2]
      y_all_vec[idx] <- as.numeric(data_num_i_list[[i]][[longname]])
    } else {
      ### ordinal marker: only the observed category is known, so record the
      ### pair of thresholds bracketing its (unobserved) latent Gaussian
      ### score instead of a point value -- see description above.
      resp_name <- all.vars(long_sub_fixed[[i]])[1]
      y_cat <- as.numeric(data_num_i_list[[i]][[resp_name]])
      full_alpha <- c(-Inf, thresholds[[i]], Inf)
      alpha_lower_vec[idx] <- full_alpha[y_cat]
      alpha_upper_vec[idx] <- full_alpha[y_cat + 1]
    }
  }

  ### regression parameter matrix, block-diagonal per marker (mirrors
  ### build_conditional_design()'s parameter_matrix); ordinal markers use
  ### lfit[[i]]$beta, which has no intercept column -- the per-category
  ### thresholds play that role instead -- exactly matching the
  ### names(lfit[[i]]$beta) column subsetting longitudinalSubCopula() uses
  ### to build the matching design matrix at fitting time.
  coef_list <- lapply(seq_len(n_longitudinal), function(i) {
    if (biomarker_type[i] == "continuous") lfit[[i]]$coefficients$fixed else lfit[[i]]$beta
  })
  n_lfit_total <- sum(sapply(coef_list, length))
  parameter_matrix <- matrix(0, nrow = n_lfit_total, ncol = n_longitudinal)
  length_p <- rep(0, n_longitudinal + 1)
  for (i in 1:n_longitudinal) {
    length_p[i + 1] <- length_p[i] + length(coef_list[[i]])
    parameter_matrix[(length_p[i] + 1):length_p[i + 1], i] <- coef_list[[i]]
  }

  ### random-effects design (A_i) / Sigma_all -- identical in form to
  ### build_conditional_design(); see random_effects_design().
  A_i <- random_effects_design(data_num_i_list, long_sub_random, Sigma)

  Sigma_vector <- c()
  for (i in 1:n_longitudinal) {
    Sigma_vector <- c(Sigma_vector, rep(sigma.longitudinal[i]^2, dim(data_num_i_list[[i]])[1]))
  }
  ### see build_conditional_design() for why the explicit length is passed
  ### to diag() rather than relying on diag(Sigma_vector) alone.
  Sigma_all <- A_i %*% Sigma %*% t(A_i) + diag(Sigma_vector, length(Sigma_vector))

  list(y_all_vec = y_all_vec,
       alpha_lower_vec = alpha_lower_vec,
       alpha_upper_vec = alpha_upper_vec,
       row_marker_type = row_marker_type,
       parameter_matrix = parameter_matrix,
       Sigma_all = Sigma_all)
}

#' Joint density x probability for a mixed continuous/ordinal stacked vector
#'
#' @description Given one patient's full stacked mean vector and covariance
#' matrix (across all jointly-fit biomarkers' repeated measurements),
#' computes the exact Gaussian density at the observed values for the
#' continuous-marker rows, times the Gaussian-copula probability that the
#' unobserved ordinal-marker latent scores fall in the box implied by their
#' observed categories' cumulative-link thresholds -- conditional on the
#' continuous rows' observed values (via the standard multivariate-normal
#' conditioning/Schur-complement formula). This is the quantity
#' \code{conditionalYT()}/\code{conditionalYDT()} compute directly as a
#' single Gaussian density when every marker is continuous (see the
#' quadratic-form comment in \code{R/conditionalYT.R}); setting
#' \code{oo_idx = integer(0)} here reduces to exactly that computation
#' (the full \code{(2*pi)^{-n/2}} normalizing constant is kept, not
#' dropped, even though it would cancel in \code{predictRisk()}'s own
#' ratio -- \code{dynamicPredictionBio()} instead divides this function's
#' output by \code{mvtnorm::dmvnorm()}-normalized values from
#' \code{conditionalYTBioCopula()}/\code{conditionalYDTBioCopula()}, so the
#' constant must be correct in absolute terms, not just consistent within
#' one call, for \code{Y_density} to remain a genuine, correctly-scaled
#' conditional density -- see \code{R/conditionalYTBio.R}'s analogous
#' all-continuous computation, which keeps its own constant for the same
#' reason).
#' Returns the \strong{log} of that density/probability, so that it neither
#' overflows nor underflows (see \code{predictRisk()} for how it is
#' exponentiated); \code{-Inf} if the ordinal box probability is 0.
#' @param Sigma_all Full stacked covariance matrix for this patient (as
#' returned by \code{build_conditional_design_copula()}).
#' @param mu_full Full stacked mean vector, same row order as \code{Sigma_all}.
#' @param y_all_vec Full stacked observed-value vector; entries at
#' \code{oo_idx} are ignored.
#' @param alpha_lower_vec,alpha_upper_vec Full stacked threshold-bound
#' vectors; entries at \code{cc_idx} are ignored.
#' @param cc_idx,oo_idx Integer index vectors (into the stacked row order)
#' of the continuous- and ordinal-marker rows respectively.
#' @keywords internal
mixed_density_prob_copula <- function(Sigma_all, mu_full, y_all_vec, alpha_lower_vec, alpha_upper_vec,
                                       cc_idx, oo_idx) {
  mixed_density_copula_prep(Sigma_all, cc_idx, oo_idx)(mu_full, y_all_vec, alpha_lower_vec,
                                                       alpha_upper_vec)
}

#' \code{mixed_density_prob_copula()} for many means under one covariance
#'
#' @description Factors the parts of \code{mixed_density_prob_copula()}
#' that depend only on the covariance -- the inverse and log-determinant of
#' the continuous block, and the conditional covariance of the ordinal
#' block -- once, and returns a function that evaluates the log density for
#' many means, observed values and threshold bounds at once (one per
#' column), e.g. a patient's density at every integration grid point.
#'
#' The ordinal box probability is computed by adaptive Gauss-Hermite
#' quadrature when the patient's ordinal rows involve one or two ordinal
#' random effects (e.g. one ordinal biomarker with a random intercept, or
#' with a random intercept and slope). Given the continuous values, the
#' ordinal latent scores then have covariance \eqn{L L^T + I}, \eqn{L L^T}
#' from the random effects and \eqn{I} from the latent residuals, so they
#' are independent given the random effects, and the probability is a one-
#' or two-dimensional integral of a product of univariate normal
#' probabilities (\code{box_prob_quadrature()},
#' \code{box_prob_quadrature2()}). It used to be computed by
#' \code{mvtnorm::pmvnorm()}'s Monte Carlo algorithm, which dominated the run
#' time of every fit and prediction with an ordinal biomarker, differed
#' between runs (relative error around \eqn{10^{-4}}, up to about
#' \eqn{10^{-3}}), and needed \code{set.seed()} to be reproducible.
#' \code{pmvnorm()} is still used with three or more ordinal random effects,
#' when the covariance does not have this structure, and when
#' \code{box = "pmvnorm"}.
#'
#' @inheritParams mixed_density_prob_copula
#' @param box \code{"quadrature"} (default) or \code{"pmvnorm"}.
#' @return A function \code{(mu_full, y_all_vec, alpha_lower_vec,
#'   alpha_upper_vec)} returning the log densities, with attribute
#'   \code{"monte_carlo"}: whether \code{pmvnorm()} is used, and
#'   \code{"costly"}: whether the box probability is that or the
#'   two-dimensional quadrature (see \code{copula_logdens_grid()}). \code{mu_full} is a
#'   vector or a matrix with one column per evaluation; the other three may
#'   be vectors (the same for every column) or matrices of the same shape.
#' @keywords internal
mixed_density_copula_prep <- function(Sigma_all, cc_idx, oo_idx, box = c("quadrature", "pmvnorm")) {
  box <- match.arg(box)
  if (length(cc_idx) > 0) {
    Sigma_cc <- Sigma_all[cc_idx, cc_idx, drop = FALSE]
    Sigma_cc_solve <- solve(Sigma_cc)
    ### on the log scale: det() and exp() over/underflow with many
    ### observations or large-scale biomarkers
    log_const_c <- -length(cc_idx) / 2 * log(2 * pi) -
      0.5 * as.numeric(determinant(Sigma_cc, logarithm = TRUE)$modulus)
  }
  if (length(oo_idx) > 0) {
    Sigma_oo <- Sigma_all[oo_idx, oo_idx, drop = FALSE]
    if (length(cc_idx) > 0) {
      Sigma_oc <- Sigma_all[oo_idx, cc_idx, drop = FALSE]
      Sigma_co <- Sigma_all[cc_idx, oo_idx, drop = FALSE]
      gain_o <- Sigma_oc %*% Sigma_cc_solve
      cond_cov_o <- as.matrix(Sigma_oo - Sigma_oc %*% Sigma_cc_solve %*% Sigma_co)
    } else {
      cond_cov_o <- as.matrix(Sigma_oo)
    }
    factor_o <- if (box == "quadrature") latent_factor(cond_cov_o) else NULL
  }

  dens <- function(mu_full, y_all_vec, alpha_lower_vec, alpha_upper_vec) {
    mu_full <- as.matrix(mu_full)
    n_eval <- ncol(mu_full)
    as_cols <- function(x) if (is.matrix(x)) x else matrix(x, length(x), n_eval)
    if (length(cc_idx) > 0) {
      resid_c <- as_cols(y_all_vec)[cc_idx, , drop = FALSE] - mu_full[cc_idx, , drop = FALSE]
      quad_c <- colSums(resid_c * (Sigma_cc_solve %*% resid_c))
      log_dens_c <- log_const_c - 0.5 * quad_c
    } else {
      log_dens_c <- rep(0, n_eval)
    }
    if (length(oo_idx) == 0) {
      return(log_dens_c)
    }
    cond_mean_o <- mu_full[oo_idx, , drop = FALSE]
    if (length(cc_idx) > 0) cond_mean_o <- cond_mean_o + gain_o %*% resid_c
    lower <- as_cols(alpha_lower_vec)[oo_idx, , drop = FALSE]
    upper <- as_cols(alpha_upper_vec)[oo_idx, , drop = FALSE]
    log_prob_o <- if (is.matrix(factor_o)) {
      box_prob_quadrature2(cond_mean_o, lower, upper, factor_o)
    } else if (!is.null(factor_o)) {
      box_prob_quadrature(cond_mean_o, lower, upper, factor_o)
    } else {
      vapply(seq_len(n_eval), function(k) {
        log(as.numeric(mvtnorm::pmvnorm(lower = lower[, k], upper = upper[, k],
                                        mean = cond_mean_o[, k], sigma = cond_cov_o)))
      }, numeric(1))
    }
    log_dens_c + log_prob_o
  }
  ### whether the ordinal box probability is the Monte Carlo one (see
  ### copula_logdens_grid())
  attr(dens, "monte_carlo") <- length(oo_idx) > 0 && is.null(factor_o)
  attr(dens, "costly") <- length(oo_idx) > 0 && (is.null(factor_o) || is.matrix(factor_o))
  dens
}

#' Low-rank factor of the ordinal latent scores' covariance
#'
#' @description Writes \code{cov} as \eqn{L L^T + I} when \code{cov - I} has
#' rank at most \code{max_rank}: one or two ordinal random effects, as seen
#' through the patient's ordinal rows. Returns \code{NULL} (use
#' \code{pmvnorm()}) otherwise, including when \code{cov - I} is not
#' positive semi-definite (the latent residual variance is then not 1).
#' @param cov Covariance of the ordinal latent scores.
#' @param max_rank Largest rank to factor.
#' @return For rank at most one the vector \eqn{l} (all zero for rank
#'   zero); for rank two the two-column matrix \eqn{L}; or \code{NULL}.
#' @keywords internal
latent_factor <- function(cov, max_rank = 2) {
  e <- eigen(cov - diag(nrow(cov)), symmetric = TRUE)
  scale <- max(1, abs(e$values))
  rank <- sum(e$values > 1e-10 * scale)
  if (any(e$values < -1e-8 * scale) || rank > max_rank) return(NULL)
  if (rank <= 1) return(e$vectors[, 1] * sqrt(max(e$values[1], 0)))
  sweep(e$vectors[, 1:2, drop = FALSE], 2, sqrt(e$values[1:2]), "*")
}

#' Ordinal box probabilities by adaptive Gauss-Hermite quadrature
#'
#' @description For each column \eqn{k}, \eqn{\log P(lower < m + l u + e
#' \le upper)} with \eqn{u \sim N(0, 1)} and \eqn{e \sim N(0, I)}
#' independent: \eqn{\log \int \prod_j P_j(u) \phi(u) du}, where \eqn{P_j}
#' is a univariate normal probability. The integrand is log-concave in
#' \eqn{u}; Newton's method finds its mode and the curvature there, which
#' place an \code{n_nodes}-point Gauss-Hermite rule, all columns at once.
#' With 20 nodes the relative error was below \eqn{10^{-5}} in every check.
#' @param m,lower,upper Matrices, one row per ordinal observation and one
#'   column per evaluation.
#' @param l Output of \code{latent_factor()}.
#' @param n_nodes Number of quadrature nodes.
#' @return A vector of log probabilities.
#' @keywords internal
box_prob_quadrature <- function(m, lower, upper, l, n_nodes = 20) {
  n_o <- nrow(m)
  log_lik <- function(u) {                               # u: one value per column
    colSums(matrix(probit_box_derivs(m + l %o% u, lower, upper)$logP, n_o))
  }
  if (all(l == 0)) return(log_lik(rep(0, ncol(m))))
  ### the second derivative of a log probability is never positive; where
  ### the probability underflows (a category far in a tail) the computed one
  ### can be, so it is clamped, which keeps the curvature at least 1. Newton
  ### steps are limited to 2 standard deviations of u.
  curvature <- function(d) 1 - colSums(l^2 * pmin(matrix(d$h, n_o), 0))
  u <- rep(0, ncol(m))
  for (iter in seq_len(50)) {
    d <- probit_box_derivs(m + l %o% u, lower, upper)
    step <- (colSums(l * matrix(d$g, n_o)) - u) / curvature(d)
    step <- pmax(pmin(step, 2), -2)
    u <- u + step
    if (max(abs(step)) < 1e-10) break
  }
  sd_u <- 1 / sqrt(curvature(probit_box_derivs(m + l %o% u, lower, upper)))
  gh <- gauss_hermite_normal(n_nodes)
  ### u = mode + sd_u x, x ~ N(0, 1)
  log_terms <- vapply(seq_len(n_nodes), function(k) {
    uk <- u + sd_u * gh$x[k]
    log_lik(uk) - 0.5 * uk^2 + log(gh$w[k]) + 0.5 * gh$x[k]^2
  }, numeric(ncol(m)))
  log_terms <- matrix(log_terms, ncol = n_nodes)
  top <- apply(log_terms, 1, max)
  top + log(rowSums(exp(log_terms - top))) + log(sd_u)
}

#' Ordinal box probabilities with two random effects
#'
#' @description The two-dimensional version of
#' \code{box_prob_quadrature()}: for each column \eqn{k}, \eqn{\log P(lower <
#' m + L u + e \le upper)} with \eqn{u \sim N(0, I_2)} and \eqn{e \sim N(0,
#' I)}. Newton's method finds the mode of the log-concave integrand and its
#' curvature for all columns at once, which place an \code{n_nodes} x
#' \code{n_nodes} product Gauss-Hermite grid. With 12 nodes the error of the
#' log probability was below \eqn{10^{-4}} in every check (random intercept
#' and slope with intercept variances up to 4, 2 to 10 rows), against up to
#' \eqn{1.4 \times 10^{-3}} for \code{mvtnorm::pmvnorm()} with its default
#' settings.
#' @inheritParams box_prob_quadrature
#' @param L The two-column matrix from \code{latent_factor()}.
#' @return A vector of log probabilities.
#' @keywords internal
box_prob_quadrature2 <- function(m, lower, upper, L, n_nodes = 12) {
  n_o <- nrow(m)
  eta <- function(u1, u2) m + L[, 1] %o% u1 + L[, 2] %o% u2
  ### -(Hessian) of the log integrand in u, per column; the second
  ### derivatives are clamped as in box_prob_quadrature()
  curvature <- function(d) {
    h <- pmin(matrix(d$h, n_o), 0)
    list(a = 1 - colSums(L[, 1]^2 * h), b = -colSums(L[, 1] * L[, 2] * h),
         c = 1 - colSums(L[, 2]^2 * h))
  }
  u1 <- u2 <- rep(0, ncol(m))
  for (iter in seq_len(50)) {
    d <- probit_box_derivs(eta(u1, u2), lower, upper)
    g <- matrix(d$g, n_o)
    g1 <- colSums(L[, 1] * g) - u1
    g2 <- colSums(L[, 2] * g) - u2
    H <- curvature(d)
    det <- H$a * H$c - H$b^2
    s1 <- pmax(pmin((H$c * g1 - H$b * g2) / det, 2), -2)
    s2 <- pmax(pmin((H$a * g2 - H$b * g1) / det, 2), -2)
    u1 <- u1 + s1
    u2 <- u2 + s2
    if (max(abs(s1), abs(s2)) < 1e-10) break
  }
  H <- curvature(probit_box_derivs(eta(u1, u2), lower, upper))
  det <- H$a * H$c - H$b^2
  ### upper-triangular R with R'R = H^-1 = [c, -b; -b, a] / det
  r11 <- sqrt(H$c / det)
  r12 <- -H$b / det / r11
  r22 <- sqrt(H$a / det - r12^2)
  gh <- gauss_hermite_normal(n_nodes)
  log_terms <- matrix(0, ncol(m), n_nodes^2)
  k <- 0
  for (i in seq_len(n_nodes)) {
    for (j in seq_len(n_nodes)) {
      k <- k + 1
      ### u = mode + R'x, x ~ N(0, I_2)
      v1 <- u1 + r11 * gh$x[i]
      v2 <- u2 + r12 * gh$x[i] + r22 * gh$x[j]
      log_terms[, k] <- colSums(matrix(probit_box_derivs(eta(v1, v2), lower, upper, derivs = FALSE)$logP, n_o)) -
        0.5 * (v1^2 + v2^2) + log(gh$w[i] * gh$w[j]) + 0.5 * (gh$x[i]^2 + gh$x[j]^2)
    }
  }
  top <- apply(log_terms, 1, max)
  top + log(rowSums(exp(log_terms - top))) + log(r11 * r22)
}

#' The terms an ordinal biomarker's design is rebuilt from
#'
#' @description The \code{ordinal::clmm()} fit's own \code{terms}: their
#' \code{predvars} hold the training data's basis of \code{poly()},
#' \code{splines::ns()}/\code{bs()} and \code{scale()} terms, which the
#' formula would recompute from whatever rows it is given (one patient's,
#' at prediction time), as \code{fixed_mean_grid()} uses \code{lme()}'s
#' for a continuous biomarker. Variables not in the data are looked up where
#' the formula's are, as before. The formula's terms for a fit without them.
#' @param lfit_i The biomarker's \code{clmm()} fit.
#' @param formula_i Its \code{long_sub_fixed} formula.
#' @keywords internal
#' @noRd
ordinal_fit_terms <- function(lfit_i, formula_i) {
  if (is.null(lfit_i$terms)) return(stats::terms(formula_i))
  tt <- lfit_i$terms
  if (!is.null(environment(formula_i))) environment(tt) <- environment(formula_i)
  tt
}

#' A biomarker's mean at every grid point, continuous or ordinal
#'
#' @description For the copula density functions: \code{fixed_mean_grid()}
#' for a continuous biomarker; for an ordinal one, the linear predictor
#' \eqn{X(t)\beta} of its \code{clmm()} fit (no intercept; the thresholds
#' take its place), with all grid points stacked into one
#' \code{model.matrix()} call. The design is built from the fit's terms
#' (\code{ordinal_fit_terms()}), so \code{poly()},
#' \code{splines::ns()}/\code{bs()} and \code{scale()} terms keep the
#' training data's basis, and \code{factor()} its levels; they used to be
#' recomputed from the patient's rows, which gave other predictions than the
#' model's. A formula with \code{cut()}, whose breaks no fit records, is
#' evaluated one grid point at a time, as before.
#'
#' @return A \code{nrow(data_i)} x \code{length(l_i)} matrix.
#' @keywords internal
copula_mean_grid <- function(i, data_i, long_fit_all, l_i, survival_variable, survival_variable_all,
                             survival_trans_function, fixed_values = list()) {
  lfit_i <- long_fit_all$lfit[[i]]
  if (long_fit_all$biomarker_type[i] == "continuous") {
    xlev_i <- if (!is.null(long_fit_all$xlevels)) long_fit_all$xlevels[[i]] else NULL
    return(fixed_mean_grid(data_i, lfit_i, xlev_i, l_i, survival_variable, survival_variable_all,
                           survival_trans_function, fixed_values = fixed_values))
  }
  formula_i <- long_fit_all$long_sub_fixed[[i]]
  terms_i <- ordinal_fit_terms(lfit_i, formula_i)
  beta <- lfit_i$beta
  ### the training data's factor levels: one patient's rows may hold only
  ### one level of a factor or character covariate
  xlev_i <- if (!is.null(long_fit_all$xlevels)) long_fit_all$xlevels[[i]] else NULL
  n <- nrow(data_i)
  K <- length(l_i)
  ### a biomarker the patient has no measurement of
  if (n == 0 || K == 0) return(matrix(NA_real_, n, K))
  data_i <- set_fixed_columns(data_i, fixed_values, xlev_i)
  ### the event time held at the fit's cap, as in fixed_mean_grid()
  l_raw <- l_i
  l_i <- cap_event_time(l_i, lfit_i$event_time_cap)
  if (length(unsafe_formula_calls(formula_i, "cut")) > 0) {
    out <- matrix(NA_real_, n, K)
    for (k in seq_len(K)) {
      d <- set_survival_columns(data_i, survival_variable, l_i[k], survival_variable_all,
                                survival_trans_function)
      mf <- capped_model_frame(terms_i, d, rep(l_raw[k], n), lfit_i, survival_variable, xlev = xlev_i)
      X <- model.matrix(terms_i, mf)[, names(beta), drop = FALSE]
      mu <- c(X %*% beta)
      out[, k] <- c(mu, rep(NA_real_, n - length(mu)))
    }
    return(out)
  }
  trans <- lapply(seq_along(survival_variable_all), function(surv_i)
    vapply(l_i, function(l) apply_survival_trans(survival_trans_function[[surv_i]], l, surv_i),
           numeric(1)))
  stacked <- data_i[rep(seq_len(n), times = K), , drop = FALSE]
  stacked[[survival_variable]] <- rep(l_i, each = n)
  for (surv_i in seq_along(survival_variable_all)) {
    stacked[[survival_variable_all[[surv_i]]]] <- rep(trans[[surv_i]], each = n)
  }
  mf <- capped_model_frame(terms_i, stacked, rep(l_raw, each = n), lfit_i, survival_variable, xlev = xlev_i)
  X <- model.matrix(terms_i, mf)[, names(beta), drop = FALSE]
  matrix(X %*% beta, n, K)
}

#' A patient's copula log densities at every grid point
#'
#' @description Shared by \code{conditionalYTCopula()},
#' \code{conditionalYDTCopula()}, \code{conditionalYTBioCopula()} and
#' \code{conditionalYDTBioCopula()}. The patient's covariance, observed
#' values and threshold bounds do not depend on the event time, so the
#' design (\code{build_conditional_design_copula()}) is built once per
#' candidate value of the predicted biomarker instead of once per grid
#' point, and the means at all grid points come from
#' \code{copula_mean_grid()}. All densities are evaluated at once.
#'
#' Predicting a continuous biomarker with the Monte Carlo box probability
#' (three or more ordinal random effects, see
#' \code{mixed_density_copula_prep()}) needs it at every grid point for
#' every candidate value, which made this the slowest prediction in BJM;
#' the two-dimensional quadrature (two ordinal random effects) is cheaper
#' but still dominated it.
#' The candidate value only shifts the ordinal latent scores' conditional
#' mean, so the log box probability is a smooth function of it: it is
#' computed at \code{n_exact} candidate values spread over the grid, and a
#' cubic spline gives it at the others, while the continuous
#' biomarkers' density is computed exactly at every value. In checks the
#' difference from computing every value was no larger than the Monte
#' Carlo error itself (around \eqn{10^{-4}}), at 4-8 times the speed; with
#' the two-dimensional quadrature, the predicted values were within
#' \eqn{10^{-6}} of computing every value, at 3 times the speed. With one ordinal random effect,
#' the quadrature is fast and every value is computed exactly.
#'
#' @param data_num_i_list,rep_num_i_list The patient's rows per biomarker.
#' @param sigma.longitudinal Residual SDs (1 for an ordinal biomarker).
#' @param event_type_variable \code{NULL} without competing risks;
#'   otherwise the event-type column, evaluated at 1 and at 0.
#' @param bio NULL, or a list with \code{index}, \code{name}, \code{row}
#'   and \code{values}: the predicted biomarker, its response column, the
#'   row of the predicted measurement and its candidate values.
#' @param n_exact Number of candidate values computed exactly when
#'   interpolating (see Details).
#' @return A list with one element per event type (1, then 0; just one
#'   without competing risks), each a \code{length(l_i)} x (number of
#'   candidate values, 1 without \code{bio}) matrix of log densities.
#' @keywords internal
copula_logdens_grid <- function(data_num_i_list, rep_num_i_list, long_fit_all, l_i,
                                survival_variable, time_variable, survival_variable_all,
                                survival_trans_function, sigma.longitudinal,
                                event_type_variable = NULL, bio = NULL, n_exact = 15) {
  lfit <- long_fit_all$lfit
  biomarker_type <- long_fit_all$biomarker_type
  long_sub_fixed <- long_fit_all$long_sub_fixed
  n_longitudinal <- length(lfit)

  for (i in seq_len(n_longitudinal)) {
    assert_uses_event_time(formula(long_sub_fixed[[i]]), i, survival_variable, survival_variable_all)
    data_num_i_list[[i]] <- set_survival_columns(data_num_i_list[[i]], survival_variable, l_i[1],
                                                 survival_variable_all, survival_trans_function)
    if (biomarker_type[i] == "continuous") {
      ### NA in nlme outcome (longitudinal biomarkers), replace with 999
      ### -- same convention as conditionalYT().
      resp_i <- as.character(formula(long_sub_fixed[[i]])[[2]])
      data_num_i_list[[i]][[resp_i]][is.na(data_num_i_list[[i]][[resp_i]])] <- 999
    }
  }

  event_types <- if (is.null(event_type_variable)) list(list()) else
    list(stats::setNames(list(1), event_type_variable), stats::setNames(list(0), event_type_variable))
  means <- lapply(event_types, function(fixed_values) {
    do.call(rbind, lapply(seq_len(n_longitudinal), function(i)
      copula_mean_grid(i, data_num_i_list[[i]], long_fit_all, l_i, survival_variable,
                       survival_variable_all, survival_trans_function, fixed_values)))
  })

  values <- if (is.null(bio)) list(NULL) else as.list(bio$values)
  designs <- lapply(values, function(value) {
    d <- data_num_i_list
    if (!is.null(bio)) d[[bio$index]][[bio$name]][bio$row] <- value
    build_conditional_design_copula(rep_num_i_list, d, lfit, long_fit_all$Sigma_fit,
                                    sigma.longitudinal, time_variable, n_longitudinal,
                                    biomarker_type, long_sub_fixed, long_fit_all$thresholds,
                                    long_fit_all$long_sub_random)
  })
  cc_idx <- which(designs[[1]]$row_marker_type == "continuous")
  oo_idx <- which(designs[[1]]$row_marker_type == "ordinal")
  dens <- mixed_density_copula_prep(designs[[1]]$Sigma_all, cc_idx, oo_idx)

  ### every grid point, candidate value and event type at once, columns in
  ### that order (grid point slowest), the order the evaluations had when
  ### they were made one by one
  n_t <- length(l_i)
  n_v <- length(values)
  n_e <- length(event_types)
  it <- rep(seq_len(n_t), each = n_v * n_e)
  v <- rep(rep(seq_len(n_v), each = n_e), n_t)
  e <- rep(seq_len(n_e), n_t * n_v)
  mu <- matrix(NA_real_, nrow(means[[1]]), length(it))
  for (k in seq_len(n_e)) mu[, e == k] <- means[[k]][, it[e == k], drop = FALSE]
  by_value <- function(field) do.call(cbind, lapply(designs, `[[`, field))[, v, drop = FALSE]
  y_cols <- by_value("y_all_vec")
  lower_cols <- by_value("alpha_lower_vec")
  upper_cols <- by_value("alpha_upper_vec")
  interpolate <- !is.null(bio) && long_fit_all$biomarker_type[bio$index] == "continuous" &&
    isTRUE(attr(dens, "costly")) && n_v > n_exact
  if (!interpolate) {
    log_dens <- dens(mu, y_cols, lower_cols, upper_cols)
  } else {
    ### the box probability exactly at n_exact candidate values (see Details)
    exact_v <- unique(round(seq(1, n_v, length.out = n_exact)))
    exact <- v %in% exact_v
    log_box <- rep(NA_real_, length(v))
    log_cont <- mixed_density_copula_prep(designs[[1]]$Sigma_all, cc_idx, integer(0))(mu, y_cols,
                                                                                        lower_cols, upper_cols)
    log_box[exact] <- dens(mu[, exact, drop = FALSE], y_cols[, exact, drop = FALSE],
                           lower_cols[, exact, drop = FALSE], upper_cols[, exact, drop = FALSE]) -
      log_cont[exact]
    Y <- as.numeric(unlist(values))
    for (t_k in seq_len(n_t)) {
      for (e_k in seq_len(n_e)) {
        cols <- which(it == t_k & e == e_k)                  # in candidate-value order
        known <- cols[v[cols] %in% exact_v]
        log_box[cols] <- interpolate_log_box(Y[v[known]], log_box[known], Y[v[cols]])
      }
    }
    log_dens <- log_cont + log_box
  }
  lapply(seq_len(n_e), function(k) {
    out <- matrix(NA_real_, n_t, n_v)
    out[cbind(it[e == k], v[e == k])] <- log_dens[e == k]
    out
  })
}

#' Apply a function to every patient, on one core or several
#'
#' @description Used by the copula density functions, whose cost is per
#' patient. With \code{getOption("BJM.n_cores")} above 1 (set by the
#' \code{n_cores} argument of \code{predictRisk()} and
#' \code{predictLongitudinal()}) the patients are spread over that many
#' cores with \code{parallel::mclapply()} (serially on Windows). Each
#' patient is computed with its own fixed random-number seed, derived from
#' its id (\code{patient_seed()}), and the caller's random-number state is
#' restored afterwards, so the Monte Carlo box probabilities still used with
#' three or more ordinal random effects give the same result serially, in
#' parallel, and on every run, without \code{set.seed()}.
#'
#' @param ids Patient ids.
#' @param FUN Function of one id.
#' @return A list, one element per id.
#' @keywords internal
patient_lapply <- function(ids, FUN) {
  run <- function(k) {
    local_r_seed(patient_seed(ids[[k]]))
    FUN(ids[[k]])
  }
  n_cores <- getOption("BJM.n_cores", 1L)
  if (n_cores > 1 && length(ids) > 1) {
    out <- parallel::mclapply(seq_along(ids), run, mc.cores = n_cores)
    ### mclapply() returns a worker's error as a "try-error" instead of
    ### stopping; re-raise it, so that a failure is the same on any n_cores
    failed <- vapply(out, function(r) inherits(r, "try-error"), logical(1))
    if (any(failed)) {
      stop(conditionMessage(attr(out[[which(failed)[1]]], "condition")), call. = FALSE)
    }
    out
  } else {
    lapply(seq_along(ids), run)
  }
}

#' A fixed random-number seed for a patient
#'
#' @description Derived from the printed id, so that a patient gets the
#' same seed whichever other patients are predicted alongside it.
#' @return An integer.
#' @keywords internal
patient_seed <- function(id) {
  codes <- utf8ToInt(as.character(id))
  h <- 20261018
  for (code in codes) h <- (h * 31 + code) %% 2147483629
  as.integer(h)
}

#' Spline interpolation of a log box probability over candidate values
#'
#' @description For \code{copula_logdens_grid()}: a cubic spline (end
#' conditions from the end points' own cubic, not zero curvature, which a log
#' probability, curving like a parabola in its tails, does not have) through
#' the finite log probabilities at the exactly computed values
#' \code{x}, evaluated at \code{x_out}; outside the range of the finite ones
#' (where the probability underflowed to 0) the log probability is
#' \code{-Inf}.
#' @return A vector, one value per element of \code{x_out}.
#' @keywords internal
interpolate_log_box <- function(x, y, x_out) {
  finite <- is.finite(y)
  out <- rep(-Inf, length(x_out))
  if (sum(finite) == 0) return(out)
  if (sum(finite) == 1) {
    out[x_out == x[finite]] <- y[finite]
    return(out)
  }
  inside <- x_out >= min(x[finite]) & x_out <= max(x[finite])
  out[inside] <- stats::splinefun(x[finite], y[finite], method = "fmm")(x_out[inside])
  out
}
