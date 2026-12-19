#' Factor one patient's joint longitudinal covariance for conditionalYTBio()/conditionalYDTBio()
#'
#' @description The covariance of the patient's measurements and of the
#' predicted measurement of \code{bio_i} at \code{time_new}, the rows
#' \code{select_patient_longitudinal_data_bio()} gives: a biomarker the
#' patient has no measurement of contributes no rows.
#' @return The result of \code{cov_factor()}, or \code{NA} if the patient has
#' no row at all in \code{bio_i}'s data.
#' @keywords internal
process_variance <- function(num_i, time_new, bio_i, data_predict_all,
                             long_fit_all, time_variable) {
  lfit <- long_fit_all$lfit
  n_longitudinal <- length(lfit)
  num <- as.character(nlme::splitFormula(long_fit_all$long_sub_random[[1]], "|")[[2]])[2]
  data.long <- data_predict_all
  if (!is.list(data.long) || is.data.frame(data.long)) {
    data.long <- rep(list(data.long), n_longitudinal)
  }
  ### the candidate value does not enter the covariance
  patient_data <- select_patient_longitudinal_data_bio(data.long, num, num_i, n_longitudinal,
                                                       time_variable, bio_i, time_new, NA,
                                                       long_fit_all)
  if (is.null(patient_data)) return(NA)
  process_variance_factor(patient_data$data_num_i_list, long_fit_all)
}

#' Factor a patient's joint longitudinal covariance from their rows
#'
#' @description The body of \code{process_variance()}, for rows already
#' selected by \code{select_patient_longitudinal_data_bio()}.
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
