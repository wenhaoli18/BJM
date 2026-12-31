#' Factor a patient's joint longitudinal covariance from their rows
#'
#' @description For \code{bio_density_prepare()}: the covariance of the
#' patient's measurements and of the predicted measurement of \code{bio_i}
#' at \code{time_new}, the rows \code{select_patient_longitudinal_data_bio()}
#' gives (a biomarker the patient has no measurement of contributes no rows).
#' @param data_num_i_list The patient's rows, one data frame per biomarker.
#' @param long_fit_all Output of \code{longitudinalSub()}.
#' @return The result of \code{cov_factor()}.
#' @keywords internal
#' @noRd
process_variance_factor <- function(data_num_i_list, long_fit_all) {
  lfit <- long_fit_all$lfit
  n_longitudinal <- length(lfit)
  A_i <- random_effects_design(data_num_i_list, long_fit_all$long_sub_random, long_fit_all$Sigma_fit)
  sigma.longitudinal <- vapply(lfit, function(f) f$sigma, numeric(1))
  Sigma_vector <- unlist(lapply(seq_len(n_longitudinal), function(i)
    rep(sigma.longitudinal[i]^2, nrow(data_num_i_list[[i]]))))
  ### Sigma_all = A_i %*% Sigma %*% t(A_i) + diag(Sigma_vector), factored
  ### without necessarily forming it (see cov_factor())
  cov_factor(A_i, long_fit_all$Sigma_fit, Sigma_vector)
}
