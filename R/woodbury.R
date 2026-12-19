#' Factor one patient's joint longitudinal covariance
#'
#' @description The stacked (across every biomarker) observation vector of
#' one patient has covariance
#' \code{Sigma_all = A \%*\% D \%*\% t(A) + diag(r_diag)}: \code{A} is the
#' \code{N x r} random-effects design (\code{random_effects_design()}),
#' \code{D} the \code{r x r} random-effects covariance (\code{Sigma_fit})
#' and \code{r_diag} each observation's residual variance. This factors it
#' once so that \code{cov_logdens()} can evaluate the Gaussian log-density
#' at any number of residual vectors.
#'
#' With \code{method = "woodbury"}, \code{Sigma_all} is never formed. Writing
#' \code{D = G \%*\% t(G)} and \code{B = A \%*\% G}, the matrix determinant
#' lemma and the Woodbury identity give
#' \deqn{\log|\Sigma| = \sum \log r_j + \log|K|,\quad
#'   e'\Sigma^{-1}e = e'R^{-1}e - u'K^{-1}u,}
#' with \code{K = I + t(B) \%*\% R^{-1} \%*\% B} (\code{r x r}) and
#' \code{u = t(B) \%*\% R^{-1} \%*\% e}. Factoring costs
#' \code{O(N r^2 + r^3)} instead of \code{O(N^3)}, each density
#' \code{O(N r)} instead of \code{O(N^2)}, and memory \code{O(N r)} instead
#' of \code{O(N^2)}. \code{D^{-1}} is never needed: \code{G} is
#' \code{t(chol(D))}, or, when \code{D} is only positive semi-definite (a
#' random-effect variance collapsing to 0 during EM), its eigenvectors
#' scaled by the square roots of the non-negative eigenvalues, which still
#' reproduces \code{D} exactly.
#'
#' With \code{method = "dense"}, \code{Sigma_all} is formed and Cholesky
#' factored, as \code{mvtnorm::dmvnorm()} does. \code{"auto"} picks
#' \code{"woodbury"} only when every residual variance is positive and
#' \code{N >= 3 r}: in timings the two break even around \code{N = 2.5 r}
#' (the Woodbury steps carry larger constants), and dense is faster below. Both give the same density up to
#' floating-point rounding.
#'
#' @param A Random-effects design matrix, \code{N x r}.
#' @param D Random-effects covariance matrix, \code{r x r}.
#' @param r_diag Residual variances, length \code{N}.
#' With no observation at all (\code{N = 0}, a patient none of whose
#' biomarkers was measured) the density is that of an empty vector, 1:
#' \code{cov_logdens()} then returns 0.
#'
#' @param method \code{"auto"}, \code{"woodbury"} or \code{"dense"}.
#' @return An object for \code{cov_logdens()}.
#' @keywords internal
cov_factor <- function(A, D, r_diag, method = c("auto", "woodbury", "dense")) {
  method <- match.arg(method)
  N <- nrow(A)
  if (N == 0) return(list(method = "empty", N = 0L, logdet = 0))
  if (method == "auto") {
    method <- if (N >= 3 * ncol(A) && all(r_diag > 0)) "woodbury" else "dense"
  }

  if (method == "dense") {
    Sigma_all <- A %*% D %*% t(A) + diag(r_diag, N)
    ### a non-positive-definite Sigma_all is handled in cov_logdens() the
    ### way mvtnorm::dmvnorm() handles it
    dec <- tryCatch(base::chol(Sigma_all), error = function(e) NULL)
    logdet <- if (is.null(dec)) NA_real_ else 2 * sum(log(diag(dec)))
    return(list(method = "dense", N = N, dec = dec, logdet = logdet))
  }

  G <- tryCatch(t(base::chol(D)), error = function(e) {
    eig <- eigen(D, symmetric = TRUE)
    eig$vectors %*% diag(sqrt(pmax(eig$values, 0)), ncol(D))
  })
  B <- A %*% G
  r_inv <- 1 / r_diag
  K <- crossprod(B, B * r_inv)
  diag(K) <- diag(K) + 1
  K_chol <- base::chol(K)
  list(method = "woodbury", N = N, B = B, r_inv = r_inv, K_chol = K_chol,
       logdet = sum(log(r_diag)) + 2 * sum(log(diag(K_chol))))
}

#' Gaussian log-density from a factored covariance
#'
#' @description Evaluates the \code{N}-variate normal log-density with
#' covariance factored by \code{cov_factor()} at each column of a residual
#' matrix (observation minus mean).
#' @param fac The result of \code{cov_factor()}.
#' @param E Residual matrix, \code{N x m} (or a length-\code{N} vector).
#' @return A length-\code{m} vector of log-densities. If the covariance is
#' not positive definite (\code{"dense"} only), \code{-Inf}, or \code{Inf}
#' for a zero residual, as \code{mvtnorm::dmvnorm()} returns.
#' @keywords internal
cov_logdens <- function(fac, E) {
  E <- as.matrix(E)
  if (fac$method == "empty") return(rep(0, ncol(E)))
  if (fac$method == "dense") {
    if (is.null(fac$dec)) {
      return(ifelse(colSums(E != 0) == 0, Inf, -Inf))
    }
    quad <- colSums(backsolve(fac$dec, E, transpose = TRUE)^2)
  } else {
    RE <- E * fac$r_inv
    u <- backsolve(fac$K_chol, crossprod(fac$B, RE), transpose = TRUE)
    quad <- colSums(E * RE) - colSums(u^2)
  }
  -0.5 * (fac$N * log(2 * pi) + fac$logdet + quad)
}

#' Quadratic form and solve with a factored covariance
#'
#' @description \code{cov_quad()} gives \eqn{e^T \Sigma^{-1} e} for each
#' column \eqn{e} of \code{E}, as inside \code{cov_logdens()};
#' \code{cov_solve()} gives \eqn{\Sigma^{-1} v}. For a covariance from
#' \code{cov_factor()} that is positive definite (not \code{"empty"}, and
#' with a Cholesky factor if \code{"dense"}).
#' @param fac The result of \code{cov_factor()}.
#' @param E An \code{N x m} matrix.
#' @param v A length-\code{N} vector.
#' @return \code{cov_quad()}: a length-\code{m} vector; \code{cov_solve()}: a
#'   length-\code{N} vector.
#' @keywords internal
#' @noRd
cov_quad <- function(fac, E) {
  E <- as.matrix(E)
  if (fac$method == "dense") return(colSums(backsolve(fac$dec, E, transpose = TRUE)^2))
  RE <- E * fac$r_inv
  u <- backsolve(fac$K_chol, crossprod(fac$B, RE), transpose = TRUE)
  colSums(E * RE) - colSums(u^2)
}

#' @rdname cov_quad
#' @noRd
cov_solve <- function(fac, v) {
  if (fac$method == "dense") {
    return(drop(backsolve(fac$dec, backsolve(fac$dec, v, transpose = TRUE))))
  }
  rv <- v * fac$r_inv
  s <- backsolve(fac$K_chol, backsolve(fac$K_chol, crossprod(fac$B, rv), transpose = TRUE))
  drop(rv - fac$r_inv * (fac$B %*% s))
}
