#' Standard errors robust to correlation within a cluster
#'
#' @description With recurrent episodes (\code{\link{buildRecurrentEpisodes}})
#' a patient contributes several rows, which are not independent. Adding
#' \code{cluster(id)} to the survival formula, as in
#' \code{Surv(gap, event_any) ~ age + episode + cluster(id)}, makes
#' \code{coxph()} report robust standard errors; these helpers give the
#' other sub-models the same: a sandwich estimator \eqn{V M V}, with \eqn{V}
#' the model-based covariance (the inverse information) and \eqn{M} the
#' cross-product of the score summed within each cluster.
#'
#' \code{survival_cluster_expr()} returns the expression inside
#' \code{cluster()} in a survival formula (\code{NULL} if there is none),
#' \code{cluster_values()} evaluates it on data, \code{glm_cluster_vcov()}
#' gives a logistic \code{glm}'s clustered covariance and
#' \code{cluster_sandwich()} the sandwich from a covariance and per-unit
#' scores.
#'
#' @param form A survival formula.
#' @param data A data frame.
#' @param glm_fit A fitted binomial \code{glm}.
#' @param cluster The cluster of each row (of the glm's data, or of the
#'   scores).
#' @param V A covariance (the inverse information).
#' @param scores Per-unit scores, one row per unit (summed within cluster).
#' @keywords internal
#' @noRd
survival_cluster_expr <- function(form) {
  if (is.null(form) || length(form) < 3) return(NULL)
  tt <- stats::terms(form, specials = "cluster")
  idx <- attr(tt, "specials")$cluster
  if (is.null(idx)) return(NULL)
  if (length(idx) > 1) stop("Use at most one cluster() term in the survival formula.", call. = FALSE)
  attr(tt, "variables")[[idx + 1]][[2]]
}

#' @rdname survival_cluster_expr
#' @noRd
cluster_values <- function(form, data) {
  e <- survival_cluster_expr(form)
  if (is.null(e)) return(NULL)
  eval(e, data, environment(form))
}

#' @rdname survival_cluster_expr
#' @noRd
cluster_sandwich <- function(V, scores, cluster) {
  if (is.null(V)) return(NULL)
  M <- crossprod(rowsum(as.matrix(scores), as.character(cluster), reorder = FALSE))
  out <- V %*% M %*% V
  dimnames(out) <- dimnames(V)
  (out + t(out)) / 2
}

#' @rdname survival_cluster_expr
#' @noRd
glm_cluster_vcov <- function(glm_fit, cluster) {
  b <- stats::coef(glm_fit)
  ok <- !is.na(b)
  X <- stats::model.matrix(glm_fit)[, ok, drop = FALSE]
  if (!is.null(glm_fit$na.action)) cluster <- cluster[-glm_fit$na.action]
  if (length(cluster) != nrow(X)) {
    stop("The cluster() variable does not match the rows of the event-type model.", call. = FALSE)
  }
  U <- X * (glm_fit$prior.weights * (glm_fit$y - glm_fit$fitted.values))
  V <- summary(glm_fit)$cov.unscaled
  cluster_sandwich(V, U, cluster)
}

#' The covariance of an event-type glm to report
#'
#' @description Clustered (see \code{survival_cluster_expr()}) when the
#' survival formula has a \code{cluster()} term, model-based otherwise.
#' @param glm_fit A fitted event-type \code{glm}.
#' @keywords internal
#' @noRd
event_type_vcov <- function(glm_fit) {
  if (!is.null(glm_fit$cluster_vcov)) glm_fit$cluster_vcov else stats::vcov(glm_fit)
}

#' The covariance and coefficient table of an event-type glm as reported
#'
#' @description What \code{print()}, \code{summary()} and \code{plot()} of a
#' \code{survivalSub.BJM} fit report. An event-type model that
#' \code{fitBJM()} refit to every subject carries \code{refit_info}: its
#' glm treats the censored subjects' weighted (EM) or drawn (SEM) event
#' types as data, so its own \code{vcov()} is too small, and the
#' observed-information (EM) or Rubin's-rules (SEM) covariance kept in
#' \code{refit_info$vcov} is reported instead. Otherwise
#' \code{event_type_vcov()}: clustered with a \code{cluster()} term.
#' @param glm_fit A fitted event-type \code{glm}.
#' @return \code{reported_event_type_vcov()}: a covariance matrix, or
#'   \code{NULL} if a refit kept none. \code{event_type_coef_table()}: the
#'   columns of \code{summary.glm()}'s coefficient table.
#' @keywords internal
#' @noRd
reported_event_type_vcov <- function(glm_fit) {
  if (!is.null(glm_fit$refit_info)) return(glm_fit$refit_info$vcov)
  event_type_vcov(glm_fit)
}

#' @rdname reported_event_type_vcov
#' @noRd
event_type_coef_table <- function(glm_fit) {
  if (is.null(glm_fit$refit_info) && is.null(glm_fit$cluster_vcov)) {
    return(summary(glm_fit)$coefficients)
  }
  b <- stats::coef(glm_fit)
  b <- b[!is.na(b)]
  V <- reported_event_type_vcov(glm_fit)
  se <- if (is.null(V)) rep(NA_real_, length(b)) else sqrt(diag(V))[names(b)]
  z <- b / se
  cbind(Estimate = b, `Std. Error` = se, `z value` = z, `Pr(>|z|)` = 2 * stats::pnorm(-abs(z)))
}

#' @rdname reported_event_type_vcov
#' @noRd
event_type_glm_summary <- function(glm_fit) {
  s <- summary(glm_fit)
  if (is.null(glm_fit$refit_info) && is.null(glm_fit$cluster_vcov)) return(s)
  tab <- event_type_coef_table(glm_fit)
  s$coefficients[rownames(tab), ] <- tab
  V <- reported_event_type_vcov(glm_fit)
  keep <- rownames(s$cov.unscaled)
  V <- if (!is.null(V) && all(keep %in% rownames(V))) V[keep, keep, drop = FALSE] else
    matrix(NA_real_, length(keep), length(keep), dimnames = list(keep, keep))
  s$cov.unscaled <- V
  s$cov.scaled <- V
  s
}
