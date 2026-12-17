#' Exact EM for the longitudinal sub-model with censored subjects
#'
#' @description Internal engine of \code{fitBJM(method = "em")}.
#' Maximizes the observed-data log-likelihood of the longitudinal sub-model
#' (and, with competing risks, of the event-type model), in which a subject
#' with an event contributes \eqn{\log f(Y \mid T, D) + \log P(D \mid T)}
#' and a censored subject
#' \eqn{\log \sum_k \sum_d p_k P(d \mid t_k) f(Y \mid t_k, d)}, where
#' \eqn{p_k} is the survival sub-model's probability of \eqn{T} in cell
#' \eqn{k} given \eqn{T > C}. The cells are the survival sub-model's own
#' support -- the Breslow jump times in \eqn{(C, \tau]}, merged into at most
#' \code{n_grid} cells of about equal mass -- plus one cell for
#' \eqn{T > \tau}, in which the event time enters the sub-models at
#' \eqn{\tau} (see \code{event_time_cap} in \code{\link{fitBJM}}). With a
#' gamma frailty in the survival sub-model, \eqn{p_k} averages over the
#' patient's frailty given all of their episodes (see
#' \code{censored_frailty_params()}); with \code{frailty_score} among a
#' biomarker's covariates, the censored subject's score in cell \eqn{k} is
#' the patient's expected log frailty given that the episode ends there (see
#' \code{censored_cells()}), and \code{posterior} holds it and the log
#' frailty's variance there, whose average over the posterior
#' \code{fitBJM()} takes off the random intercept's variance.
#'
#' With the biomarkers Gaussian given \eqn{T}, the random effects integrate
#' out in closed form and the E-step is exact: each state's posterior
#' weight, and the random effects' posterior mean and covariance given the
#' state. The M-step updates the fixed effects (weighted least squares),
#' the residual variances, the random-effects covariance (jointly across
#' biomarkers) and the event-type model (a weighted \code{glm}), so the
#' log-likelihood never decreases. Fitted without censoring, the fit is the
#' maximum-likelihood \code{nlme::lme()} fit, with the random-effects
#' covariance estimated jointly.
#'
#' \strong{Two-part model} (\code{lts}, see \code{long_sub_lts} in
#' \code{\link{fitBJM}}): the cell \eqn{T > \tau} is not described by the
#' sub-model at \eqn{\tau} but by a second mixed model, that of the
#' long-term survivors, \eqn{f(Y \mid T > \tau)}, with its own fixed
#' effects, residual variances and random-effects covariance. A subject
#' known to survive \eqn{\tau} (an event after it, or censored at or after
#' it) has that state only; one with an event by \eqn{\tau}, the main
#' sub-model's; one censored before \eqn{\tau}, both, with the probability
#' \eqn{S(\tau \mid T > C)} on the long-term survivors' state. That state
#' has no event type, so with competing risks it has no factor
#' \eqn{P(D \mid T)} and no row in the event-type model. Each model's M-step
#' weights a subject's data by the subject's posterior probability of its
#' states (exactly 1 for every subject without \code{lts}, which leaves the
#' one-part fit as it was).
#'
#' @param data_survival One row per subject, with non-missing status.
#' @param data_fit_all Longitudinal data, one data frame per biomarker (the
#'   event-type column filled for every row).
#' @param id Name of the subject id column.
#' @param time,status Observed time and event indicator, one per row of
#'   \code{data_survival}.
#' @param long_sub_fixed,long_sub_random Lists of formulas, as in
#'   \code{longitudinalSub()}.
#' @param survival_fit_all The survival sub-model (fit once).
#' @param event_time,event_type Names of the event-time and event-type
#'   columns (\code{event_type} \code{NULL} without competing risks).
#' @param refit_event_type Refit the event-type model in the EM.
#' @param survival_variable_all,survival_trans_function As in
#'   \code{predictRisk()}.
#' @param tau The event-time cap.
#' @param n_grid Largest number of cells per censored subject in
#'   \eqn{(C, \tau]}.
#' @param max_iter,tol Largest number of iterations; relative change in the
#'   log-likelihood taken as convergence.
#' @param start_fit A \code{longitudinalSub()} fit with the same formulas,
#'   used for the design (terms, contrasts) and as the starting value.
#' @param time_variable Name of the measurement-time column. Biomarkers whose
#'   formula has backward-time terms (see \code{backward_time_variables()})
#'   see the backward time capped at \code{tau} rather than the event time,
#'   and a censored subject's states then run up to \code{tau} plus its last
#'   measurement time (\code{tau} itself in the two-part model).
#' @param lts \code{NULL}, or for the two-part model a list with the
#'   long-term survivors' \code{long_sub_fixed} and \code{long_sub_random}
#'   formulas and their \code{start_fit} (a \code{longitudinalSub()} fit).
#' @return A list with \code{long_fit_all}, \code{survival_fit_all},
#'   \code{loglik}, \code{n_parameters}, \code{iterations},
#'   \code{converged}, \code{trace} (the log-likelihood by iteration),
#'   \code{n_states} and \code{posterior} (each censored subject's
#'   posterior over the states, with each state's \code{score} and
#'   \code{variance} of the log frailty; \code{NA} without a frailty, or
#'   where they are the patient's own). In the two-part model,
#'   \code{long_fit_all$lts} is the long-term survivors' sub-model,
#'   \code{posterior} has a column \code{lts} marking their state, and
#'   \code{lts_weight} is each subject's posterior probability of
#'   \eqn{T > \tau}.
#' @keywords internal
censored_em <- function(data_survival, data_fit_all, id, time, status, long_sub_fixed, long_sub_random,
                        survival_fit_all, event_time, event_type, refit_event_type,
                        survival_variable_all, survival_trans_function, tau, n_grid,
                        max_iter, tol, start_fit, time_variable = NULL, lts = NULL) {
  M <- length(long_sub_fixed)
  has_cr <- !is.null(event_type)
  two_part <- !is.null(lts)
  ids <- as.character(data_survival[[id]])
  n <- length(ids)
  d_obs <- if (has_cr) data_survival[[event_type]] else rep(NA_real_, n)

  ## biomarkers with backward-time terms see u = T - s capped at tau (see
  ## capped_model_frame()): beyond tau their mean still changes with T up to
  ## T = s + tau, so a censored subject's states then run up to tau plus
  ## the subject's last measurement time. In the two-part model T > tau is
  ## the long-term survivors' state, so the states end at tau.
  backward <- vapply(seq_len(M), function(m)
    is.finite(tau) && length(backward_time_variables(start_fit$lfit[[m]]$terms, event_time, time_variable)) > 0,
    logical(1))
  s_last <- rep(0, n)
  for (m in which(backward)) {
    d <- data_fit_all[[m]]
    s_m <- tapply(d[[time_variable]], factor(as.character(d[[id]]), levels = ids), max, na.rm = TRUE)
    s_m[!is.finite(s_m)] <- 0
    s_last <- pmax(s_last, as.numeric(s_m))
  }
  tau_state <- if (any(backward) && !two_part) tau + pmax(s_last, 0) else rep(tau, n)

  ## ---- states: (subject, event time capped at tau, event type) ----
  lp <- survival_lp(survival_fit_all, data_survival)
  strata <- survival_patient_strata(survival_fit_all, data_survival)
  cbh_all <- survival_cum_basehaz(survival_fit_all)
  ### with a gamma frailty: each censored episode's patient's frailty given
  ### all of their episodes
  frail_rows <- censored_frailty_params(survival_fit_all, data_survival)
  if (!is.null(frail_rows)) {
    unknown <- which(status == 0 & is.finite(lp) & is.na(frail_rows$shape))
    if (length(unknown) > 0) {
      stop(sprintf(paste0(
        "%d censored subject(s) (e.g. %s) belong to patients missing from the data the survival ",
        "sub-model was fit on, so their frailty is unknown. Fit both sub-models on the same patients."),
        length(unknown), paste(first_n(ids[unknown], 3), collapse = ", ")), call. = FALSE)
    }
  }
  states <- vector("list", n)
  for (i in seq_len(n)) {
    if (status[i] == 1) {
      states[[i]] <- data.frame(subj = i, t = min(time[i], tau_state[i]), logp = 0, d = d_obs[i], score = NA_real_,
                                variance = NA_real_, lts = two_part && time[i] > tau)
      next
    }
    cbh <- if (is.null(strata)) cbh_all else cbh_all[cbh_all$strata == strata[i], , drop = FALSE]
    cbh <- cbh[order(cbh$time), c("hazard", "time")]
    cells <- censored_cells(cbh, time[i], exp(lp[i]), tau_state[i], n_grid,
                            shape = frail_rows$shape[i], rate = frail_rows$rate[i])
    if (two_part) {
      states[[i]] <- two_part_states(i, cells, has_cr)
      next
    }
    score <- if (is.null(cells$score)) NA_real_ else cells$score
    variance <- if (is.null(cells$variance)) NA_real_ else cells$variance
    n_t <- length(cells$t)
    states[[i]] <- if (has_cr) {
      data.frame(subj = i, t = rep(cells$t, 2), logp = rep(log(cells$p), 2), d = rep(c(0, 1), each = n_t),
                 score = rep(score, length.out = 2 * n_t), variance = rep(variance, length.out = 2 * n_t),
                 lts = FALSE)
    } else {
      data.frame(subj = i, t = cells$t, logp = log(cells$p), d = NA_real_, score = rep(score, length.out = n_t),
                 variance = rep(variance, length.out = n_t), lts = FALSE)
    }
  }
  st <- do.call(rbind, states)
  st <- st[is.finite(st$logp), , drop = FALSE]
  S <- nrow(st)
  st$state <- seq_len(S)
  state_of_subj <- split(st$state, factor(st$subj, levels = seq_len(n)))

  ## state-level survival data for the event-type model
  if (has_cr) {
    glm_fit <- survival_fit_all$glm_fit
    sd <- data_survival[st$subj, , drop = FALSE]
    ### the event-type model sees the time capped at its cr_time_cap, as at
    ### prediction: the censored subjects' states beyond it do not tilt the
    ### time effect within the follow-up
    sd[[event_time]] <- cap_event_type_time(cap_event_time(st$t, tau), survival_fit_all)
    sd[[event_type]] <- st$d
    rhs_cr <- stats::delete.response(stats::terms(glm_fit))
    Xg <- model.matrix(rhs_cr, model.frame(rhs_cr, sd, na.action = stats::na.pass, xlev = glm_fit$xlevels))
    gamma <- stats::coef(glm_fit)
    gamma[is.na(gamma)] <- 0
    ### two-part: a censored subject's long-term survivors' state has no
    ### event type, so no factor P(D | T) and no row in the event-type model
    cr_rows <- if (two_part) which(!is.na(st$d)) else seq_len(S)
    log_pd <- function(g) {
      eta <- drop(Xg %*% g)
      out <- ifelse(st$d == 1, stats::plogis(eta, log.p = TRUE), stats::plogis(-eta, log.p = TRUE))
      if (two_part) out[is.na(st$d)] <- 0
      out
    }
  }

  ## ---- per-biomarker design over the states, per model ----
  ### the rows of each biomarker: complete in the variables of the sub-model
  ### (in the two-part model, of both, as a subject's data are compared
  ### across its states)
  data_rows <- lapply(seq_len(M), function(m) {
    d <- data_fit_all[[m]]
    vars <- model_vars(long_sub_fixed[[m]], long_sub_random[[m]])
    if (two_part) vars <- union(vars, model_vars(lts$long_sub_fixed[[m]], lts$long_sub_random[[m]]))
    vars <- setdiff(vars, c(event_time, event_type, unlist(survival_variable_all)))
    d <- d[stats::complete.cases(d[, intersect(vars, names(d)), drop = FALSE]), , drop = FALSE]
    si <- match(as.character(d[[id]]), ids)
    list(d = d[!is.na(si), , drop = FALSE], si = si[!is.na(si)])
  })
  ### one model (the main sub-model, or the long-term survivors') over its
  ### states: each biomarker's rows repeated once per state of their subject
  make_model <- function(fit, fixed, random, in_model, main) {
    ks <- which(in_model)
    sos <- split(ks, factor(st$subj[ks], levels = seq_len(n)))
    nss <- lengths(sos)
    blk <- vector("list", M)
    q_off <- 0
    for (m in seq_len(M)) {
      lf <- fit$lfit[[m]]
      if (main) {
        lf$event_time_cap <- tau
        lf$event_time_cap_backward <- if (backward[m]) time_variable
      }
      d <- data_rows[[m]]$d
      si <- data_rows[[m]]$si
      ff <- nlme::splitFormula(random[[m]], "|")[[1]]
      Z <- model.matrix(ff, model.frame(ff, d))
      rep_idx <- unlist(sos[si], use.names = FALSE)
      row_of <- rep(seq_len(nrow(d)), nss[si])
      big <- d[row_of, , drop = FALSE]
      t_capped <- cap_event_time(st$t, tau)
      big[[event_time]] <- t_capped[rep_idx]
      for (k in seq_along(survival_variable_all)) {
        ut <- unique(t_capped)
        tv <- vapply(ut, function(l) apply_survival_trans(survival_trans_function[[k]], l, k), numeric(1))
        big[[survival_variable_all[[k]]]] <- tv[match(t_capped[rep_idx], ut)]
      }
      if (has_cr) big[[event_type]] <- st$d[rep_idx]
      ### a censored episode's frailty score given that it ends in the state's
      ### cell (see censored_cells())
      if (frailty_link_variable %in% names(big)) {
        s_state <- st$score[rep_idx]
        big[[frailty_link_variable]] <- ifelse(is.na(s_state), big[[frailty_link_variable]], s_state)
      }
      xlev <- if (!is.null(fit$xlevels)) fit$xlevels[[m]] else NULL
      X <- model.matrix(lf$terms, capped_model_frame(lf$terms, big, st$t[rep_idx], lf, event_time, xlev = xlev),
                        contrasts.arg = lf$contrasts)
      if (anyNA(X)) {
        stop(sprintf("Biomarker %d: the fixed-effects design has missing values at some event times.", m),
             call. = FALSE)
      }
      resp <- as.character(fixed[[m]][[2]])
      beta <- lf$coefficients$fixed
      if (ncol(X) != length(beta)) {
        stop(sprintf("Biomarker %d: the fixed-effects design does not match the starting fit.", m), call. = FALSE)
      }
      blk[[m]] <- list(X = X, y = big[[resp]], Z = Z[row_of, , drop = FALSE], state = rep_idx, row = row_of,
                       subj = si, Zo = Z, q_idx = q_off + seq_len(ncol(Z)), beta = beta,
                       sigma2 = lf$sigma^2, N = nrow(d))
      q_off <- q_off + ncol(Z)
    }
    D <- as.matrix(fit$Sigma_fit)
    if (nrow(D) != q_off) stop("The random-effects covariance does not match the random-effects design.", call. = FALSE)
    ## Z_im' Z_im per subject and biomarker (independent of the parameters)
    ZtZ_raw <- lapply(blk, function(b) {
      nq <- length(b$q_idx)
      zz <- b$Zo[, rep(seq_len(nq), each = nq), drop = FALSE] * b$Zo[, rep(seq_len(nq), times = nq), drop = FALSE]
      sums <- rowsum(zz, b$subj)
      list(rows = as.integer(rownames(sums)), sums = sums, count = tabulate(b$subj, n))
    })
    list(blk = blk, q = q_off, D = D, ZtZ_raw = ZtZ_raw, states = ks)
  }
  models <- list(make_model(start_fit, long_sub_fixed, long_sub_random, !st$lts, TRUE))
  if (two_part) models[[2]] <- make_model(lts$start_fit, lts$long_sub_fixed, lts$long_sub_random, st$lts, FALSE)
  K <- length(models)
  st_subj <- st$subj
  in_fit <- sort(unique(unlist(lapply(models[[1]]$blk, `[[`, "subj"))))
  n_fit <- length(in_fit)
  ## log(2 pi) and the per-subject counts (the same rows in every model)
  n_i <- numeric(n)
  for (m in seq_len(M)) n_i <- n_i + tabulate(models[[1]]$blk[[m]]$subj, n)
  has_y <- n_i[st_subj] > 0

  ## the parameters of model k: the main sub-model's are th$beta, th$sigma2
  ## and th$D, the long-term survivors' th$lts
  model_par <- function(th, k) if (k == 1) th else th$lts
  set_model_par <- function(th, k, pk) {
    if (k == 1) return(pk)
    th$lts <- pk
    th
  }

  ## one model's part of the E-step at its parameters `pk`: every state's
  ## log f(Y | state) under the model (used for the model's states only),
  ## and what its M-step and the information need
  estep_model <- function(md, pk) {
    q <- md$q
    ZtZ <- array(0, c(q, q, n))   # Z_i' S_i^{-1} Z_i
    logsig <- numeric(n)
    for (m in seq_len(M)) {
      qi <- md$blk[[m]]$q_idx
      zr <- md$ZtZ_raw[[m]]
      for (k in seq_along(zr$rows)) {
        ZtZ[qi, qi, zr$rows[k]] <- ZtZ[qi, qi, zr$rows[k]] + matrix(zr$sums[k, ], length(qi)) / pk$sigma2[m]
      }
      logsig <- logsig + zr$count * log(pk$sigma2[m])
    }
    D_ch <- tryCatch(chol(pk$D), error = function(e) NULL)
    if (is.null(D_ch)) return(NULL)
    Dinv <- chol2inv(D_ch)
    ldD <- 2 * sum(log(diag(D_ch)))
    Minv <- array(0, c(q, q, n))
    ldM <- numeric(n)
    for (i in in_fit) {
      ch <- chol(Dinv + ZtZ[, , i])
      Minv[, , i] <- chol2inv(ch)
      ldM[i] <- 2 * sum(log(diag(ch)))
    }
    a <- numeric(S)
    u <- matrix(0, S, q)
    for (m in seq_len(M)) {
      b <- md$blk[[m]]
      e <- b$y - drop(b$X %*% pk$beta[[m]])
      a <- a + rowsum_states(e^2 / pk$sigma2[m], b$state, S)[, 1]
      u[, b$q_idx] <- u[, b$q_idx] + rowsum_states(b$Z * (e / pk$sigma2[m]), b$state, S)
    }
    bhat <- matrix(0, S, q)
    for (j in seq_len(q)) for (k in seq_len(q)) bhat[, j] <- bhat[, j] + Minv[j, k, st_subj] * u[, k]
    quad <- a - rowSums(bhat * u)
    list(log_lik_y = -0.5 * (quad + (logsig + ldD + ldM + n_i * log(2 * pi))[st_subj]),
         bhat = bhat, Minv = Minv, ZtZ = ZtZ)
  }
  ## the E-step at parameters `th` (list of beta, sigma2, D, gamma and, in
  ## the two-part model, lts): the log-likelihood and what the M-step and
  ## the information need
  estep <- function(th) {
    parts <- vector("list", K)
    log_lik_y <- numeric(S)
    for (k in seq_len(K)) {
      parts[[k]] <- estep_model(models[[k]], model_par(th, k))
      if (is.null(parts[[k]])) return(list(ll = -Inf))
      if (K == 1) {
        log_lik_y <- parts[[k]]$log_lik_y
      } else {
        log_lik_y[models[[k]]$states] <- parts[[k]]$log_lik_y[models[[k]]$states]
      }
    }
    log_lik_y[!has_y] <- 0
    ll_s <- st$logp + log_lik_y
    if (has_cr) ll_s <- ll_s + log_pd(th$gamma)
    mx <- vapply(state_of_subj, function(s) if (length(s)) max(ll_s[s]) else 0, numeric(1))
    lse <- mx + log(vapply(seq_len(n), function(i) {
      s <- state_of_subj[[i]]
      if (length(s)) sum(exp(ll_s[s] - mx[i])) else 1
    }, numeric(1)))
    w <- exp(ll_s - lse[st_subj])
    list(ll = sum(lse), w = w, parts = parts)
  }
  ## each model's subjects weighted by their posterior probability of its
  ## states (two-part model only: otherwise every subject's is 1)
  subject_weight <- function(w, k) rowsum_states(w[models[[k]]$states], st_subj[models[[k]]$states], n)[, 1]
  mstep <- function(th, E) {
    w <- E$w
    for (k in seq_len(K)) {
      md <- models[[k]]
      pk <- model_par(th, k)
      Ek <- E$parts[[k]]
      W <- if (two_part) subject_weight(w, k)
      for (m in seq_len(M)) {
        b <- md$blk[[m]]
        ws <- w[b$state]
        zb <- rowSums(b$Z * Ek$bhat[b$state, b$q_idx, drop = FALSE])
        beta <- drop(solve(crossprod(b$X * ws, b$X), crossprod(b$X * ws, b$y - zb)))
        e <- b$y - drop(b$X %*% beta) - zb
        qi <- b$q_idx
        trm <- 0
        for (i in md$ZtZ_raw[[m]]$rows) {
          trm <- trm + if (two_part) W[i] * sum(Ek$ZtZ[qi, qi, i] * Ek$Minv[qi, qi, i]) else
            sum(Ek$ZtZ[qi, qi, i] * Ek$Minv[qi, qi, i])
        }
        pk$beta[[m]] <- stats::setNames(beta, names(b$beta))
        pk$sigma2[m] <- (sum(ws * e^2) + trm * pk$sigma2[m]) / (if (two_part) sum(W[b$subj]) else b$N)
      }
      wy <- w * has_y
      D <- if (two_part) {
        (crossprod(Ek$bhat * wy, Ek$bhat) +
           apply(sweep(Ek$Minv[, , in_fit, drop = FALSE], 3, W[in_fit], `*`), c(1, 2), sum)) / sum(W[in_fit])
      } else {
        (crossprod(Ek$bhat * wy, Ek$bhat) + apply(Ek$Minv[, , in_fit, drop = FALSE], c(1, 2), sum)) / n_fit
      }
      pk$D <- (D + t(D)) / 2
      th <- set_model_par(th, k, pk)
    }
    if (has_cr && refit_event_type) {
      g <- if (two_part) {
        suppressWarnings(stats::glm.fit(Xg[cr_rows, , drop = FALSE], st$d[cr_rows], weights = w[cr_rows],
                                        family = stats::binomial(), start = th$gamma))
      } else {
        suppressWarnings(stats::glm.fit(Xg, st$d, weights = w, family = stats::binomial(), start = th$gamma))
      }
      th$gamma <- g$coefficients
      th$gamma[is.na(th$gamma)] <- 0
    }
    th
  }
  ## SQUAREM (Varadhan and Roland, 2008) on an unconstrained parametrization:
  ## log residual variances and the Cholesky factors of the random-effects
  ## covariances
  lower_of <- function(k) lower.tri(diag(models[[k]]$q), diag = TRUE)
  lower <- lower_of(1)
  lower_l <- if (two_part) lower_of(2)
  pack <- function(th) {
    c(unlist(th$beta), log(th$sigma2), chol(th$D)[t(lower)],
      if (two_part) c(unlist(th$lts$beta), log(th$lts$sigma2), chol(th$lts$D)[t(lower_l)]),
      if (has_cr) th$gamma)
  }
  unpack_model <- function(v, pos, k, low) {
    blk <- models[[k]]$blk
    pk <- list(beta = vector("list", M))
    for (m in seq_len(M)) {
      p_m <- length(blk[[m]]$beta)
      pk$beta[[m]] <- stats::setNames(v[pos + seq_len(p_m)], names(blk[[m]]$beta))
      pos <- pos + p_m
    }
    pk$sigma2 <- exp(v[pos + seq_len(M)])
    pos <- pos + M
    R <- matrix(0, nrow(low), nrow(low))
    R[t(low)] <- v[pos + seq_len(sum(low))]
    pk$D <- crossprod(R)
    list(pk = pk, pos = pos + sum(low))
  }
  unpack <- function(v) {
    main <- unpack_model(v, 0, 1, lower)
    th <- main$pk
    pos <- main$pos
    if (two_part) {
      part <- unpack_model(v, pos, 2, lower_l)
      th$lts <- part$pk
      pos <- part$pos
    }
    if (has_cr) th$gamma <- v[pos + seq_along(gamma)]
    th
  }
  start_par <- function(k) {
    list(beta = lapply(models[[k]]$blk, `[[`, "beta"), sigma2 = vapply(models[[k]]$blk, `[[`, numeric(1), "sigma2"),
         D = models[[k]]$D)
  }
  th <- start_par(1)
  th$gamma <- if (has_cr) gamma
  if (two_part) th$lts <- start_par(2)
  E <- estep(th)
  if (!is.finite(E$ll)) stop("The starting random-effects covariance is not positive definite.", call. = FALSE)
  trace <- E$ll
  converged <- FALSE
  it <- 0
  while (it < max_iter) {
    th1 <- mstep(th, E)
    E1 <- estep(th1)
    th2 <- mstep(th1, E1)
    E2 <- estep(th2)
    it <- it + 2
    v0 <- pack(th)
    r <- pack(th1) - v0
    v <- pack(th2) - pack(th1) - r
    alpha <- -sqrt(sum(r^2)) / sqrt(sum(v^2))
    th_new <- th2
    E_new <- E2
    if (is.finite(alpha) && alpha < -1) {
      th_acc <- unpack(v0 - 2 * alpha * r + alpha^2 * v)
      E_acc <- estep(th_acc)
      if (is.finite(E_acc$ll)) {
        th_st <- mstep(th_acc, E_acc)   # stabilizing EM step
        E_st <- estep(th_st)
        it <- it + 1
        if (is.finite(E_st$ll) && E_st$ll >= E2$ll) {
          th_new <- th_st
          E_new <- E_st
        }
      }
    }
    trace <- c(trace, E_new$ll)
    done <- abs(E_new$ll - E$ll) < tol * (abs(E_new$ll) + tol)
    th <- th_new
    E <- E_new
    if (done) {
      converged <- TRUE
      break
    }
  }
  ll <- E$ll
  w <- E$w
  for (k in seq_len(K)) {
    pk <- model_par(th, k)
    for (m in seq_len(M)) {
      models[[k]]$blk[[m]]$beta <- pk$beta[[m]]
      models[[k]]$blk[[m]]$sigma2 <- pk$sigma2[m]
    }
    models[[k]]$D <- pk$D
  }
  blk <- models[[1]]$blk
  D <- th$D
  q <- models[[1]]$q
  if (has_cr) gamma <- th$gamma

  ## standard errors of the fixed effects: observed information given the
  ## variance components (Louis, 1982), I = E[complete] - Var[complete score]
  var_fix <- censored_em_louis(models, E, st_subj, S, M, has_y)

  ## residuals and random effects of the EM fit, for plot(): given the event
  ## time for a subject with an event, averaged over its posterior for a
  ## censored subject
  diagnostics <- censored_em_diagnostics(models, E, w, st_subj, n, ids, status)

  ## ---- assemble the fits ----
  long_fit_all <- start_fit
  for (m in seq_len(M)) {
    long_fit_all$lfit[[m]]$coefficients$fixed[] <- blk[[m]]$beta
    long_fit_all$lfit[[m]]$sigma <- sqrt(blk[[m]]$sigma2)
    long_fit_all$lfit[[m]]$event_time_cap <- tau
    long_fit_all$lfit[[m]]$event_time_cap_backward <- if (backward[m]) time_variable
    if (!is.null(var_fix[[1]][[m]])) {
      vf <- var_fix[[1]][[m]]
      dimnames(vf) <- list(names(blk[[m]]$beta), names(blk[[m]]$beta))
      long_fit_all$lfit[[m]]$varFix <- vf
    }
  }
  dimnames(D) <- dimnames(as.matrix(start_fit$Sigma_fit))
  long_fit_all$Sigma_fit <- D
  long_fit_all$imputed_censored <- TRUE
  ## the lme objects keep the starting fit's data, residuals, random effects
  ## and log-likelihood: record what the EM was fit to, for print() and plot().
  ## Without censored subjects the starting fit is the ML fit on everyone,
  ## which the EM reproduces, so the lme objects then describe this fit.
  ## In the two-part model, each model counts the subjects with a state in it.
  em_counts <- function(k) {
    in_k <- if (two_part) tabulate(st_subj[models[[k]]$states], n) > 0 else rep(TRUE, n)
    lapply(models[[k]]$blk, function(b) {
      rows <- in_k[b$subj]
      c(subjects = length(unique(b$subj[rows])), observations = if (two_part) sum(rows) else b$N)
    })
  }
  if (any(status == 0) || two_part) long_fit_all$em_counts <- em_counts(1)
  long_fit_all$em_diagnostics <- diagnostics
  long_fit_all$event_time_cap <- tau
  lts_weight <- NULL
  if (two_part) {
    lts_fit <- lts$start_fit
    blk_l <- models[[2]]$blk
    for (m in seq_len(M)) {
      lts_fit$lfit[[m]]$coefficients$fixed[] <- blk_l[[m]]$beta
      lts_fit$lfit[[m]]$sigma <- sqrt(blk_l[[m]]$sigma2)
      if (!is.null(var_fix[[2]][[m]])) {
        vf <- var_fix[[2]][[m]]
        dimnames(vf) <- list(names(blk_l[[m]]$beta), names(blk_l[[m]]$beta))
        lts_fit$lfit[[m]]$varFix <- vf
      }
    }
    D_l <- models[[2]]$D
    dimnames(D_l) <- dimnames(as.matrix(lts$start_fit$Sigma_fit))
    lts_fit$Sigma_fit <- D_l
    lts_fit$imputed_censored <- TRUE
    lts_fit$em_counts <- em_counts(2)
    ### the long-term survivors' sub-model does not depend on the event time
    ### (see two_part_logdens())
    lts_fit$long_term_survivors <- TRUE
    long_fit_all$lts <- lts_fit
    lts_weight <- stats::setNames(subject_weight(w, 2), ids)
  }
  if (has_cr) {
    if (refit_event_type) {
      new_glm <- suppressWarnings(do.call(stats::glm, list(formula = survival_fit_all$form_conditional_cr,
                                                           data = if (two_part) sd[cr_rows, , drop = FALSE] else sd,
                                                           weights = if (two_part) w[cr_rows] else w,
                                                           family = stats::binomial, start = gamma)))
      new_glm$coefficients[] <- gamma[seq_along(new_glm$coefficients)]
      ## the glm's own summary treats the weighted states as data: keep the
      ## observed-information covariance and the event counts for print()
      vg <- if (two_part) {
        censored_em_louis_glm(Xg[cr_rows, , drop = FALSE], st$d[cr_rows], w[cr_rows], gamma, st$subj[cr_rows])
      } else {
        censored_em_louis_glm(Xg, st$d, w, gamma, st$subj)
      }
      if (!is.null(vg)) dimnames(vg) <- list(names(new_glm$coefficients), names(new_glm$coefficients))
      events <- status == 1
      new_glm$refit_info <- list(method = "em", vcov = vg,
                                 event_counts = c(sum(d_obs[events] == 0), sum(d_obs[events] == 1)))
      survival_fit_all$glm_fit <- new_glm
    }
    survival_fit_all$glm_fit$event_time_cap <- tau
  }
  n_par <- sum(vapply(blk, function(b) length(b$beta) + 1, numeric(1))) + q * (q + 1) / 2 +
    if (has_cr && refit_event_type) length(gamma) else 0
  if (two_part) {
    q_l <- models[[2]]$q
    n_par <- n_par + sum(vapply(models[[2]]$blk, function(b) length(b$beta) + 1, numeric(1))) + q_l * (q_l + 1) / 2
  }
  cens <- which(status == 0)
  posterior <- data.frame(id = ids[st$subj], t = st$t, d = st$d, weight = w, score = st$score,
                          variance = st$variance)[st$subj %in% cens, , drop = FALSE]
  if (two_part) posterior$lts <- st$lts[st$subj %in% cens]
  list(long_fit_all = long_fit_all, survival_fit_all = survival_fit_all, loglik = ll, n_parameters = n_par,
       iterations = it, converged = converged, trace = trace, n_states = S, posterior = posterior,
       lts_weight = lts_weight)
}

#' A censored subject's states in the two-part model
#'
#' @description Helper for \code{censored_em()}: the cells of
#' \code{censored_cells()} in \eqn{(C, \tau]} are states of the main
#' sub-model (one per event type with competing risks), and the cell
#' \eqn{T > \tau} the long-term survivors' state, without an event type.
#' @param i The subject's index.
#' @param cells Output of \code{censored_cells()}.
#' @param has_cr Whether there are competing risks.
#' @return A data frame with columns \code{subj}, \code{t}, \code{logp},
#'   \code{d}, \code{score}, \code{variance} and \code{lts}.
#' @keywords internal
two_part_states <- function(i, cells, has_cr) {
  main <- !cells$beyond
  t_m <- cells$t[main]
  logp_m <- log(cells$p[main])
  n_t <- length(t_m)
  n_l <- sum(!main)
  types <- if (has_cr) 2 else 1
  data.frame(subj = rep(i, types * n_t + n_l),
             t = c(rep(t_m, types), cells$t[!main]),
             logp = c(rep(logp_m, types), log(cells$p[!main])),
             d = c(if (has_cr) rep(c(0, 1), each = n_t) else rep(NA_real_, n_t), rep(NA_real_, n_l)),
             score = NA_real_, variance = NA_real_,
             lts = rep(c(FALSE, TRUE), c(types * n_t, n_l)))
}

#' Sums of rows by state, over every state
#'
#' @description \code{rowsum()} gives a row for each state present only.
#' A subject with no measurement of a biomarker has no rows for it, so its
#' states would be left out and the sums misaligned with the states (an
#' error, or a recycling warning); here they are zero instead.
#' @param x A numeric vector or matrix, one row per measurement.
#' @param state Each row's state (an integer in \code{1:S}).
#' @param S The number of states.
#' @return An \code{S}-row matrix.
#' @keywords internal
rowsum_states <- function(x, state, S) {
  x <- as.matrix(x)
  out <- matrix(0, S, ncol(x))
  if (length(state)) {
    r <- rowsum(x, state)
    out[as.integer(rownames(r)), ] <- r
  }
  out
}

#' Residuals and random effects of the exact-EM fit
#'
#' @description For each biomarker, every row's fitted value and
#' standardized (Pearson) residual, and every subject's predicted random
#' effects, at the EM estimates: the posterior means of
#' \eqn{X(T) \beta + Z b}, of \eqn{(y - X(T) \beta - Z b) / \sigma} and of
#' \eqn{b} given the subject's data, which for a subject with an event are
#' the mixed model's usual subject-level fitted values, residuals and
#' predicted random effects, and for a censored subject average these over
#' the posterior of its event time (and event type). In the two-part model
#' the average runs over both models' states, each with its own
#' \eqn{\sigma}; the random effects are averaged over both when the two
#' models have the same random effects, and are the main sub-model's
#' otherwise (\code{NA} for a subject known to survive \eqn{\tau}).
#'
#' @param models The models of \code{censored_em()}, each with its
#'   per-biomarker designs and estimates (\code{blk}).
#' @param E The E-step at the estimates.
#' @param w Each state's posterior weight.
#' @param st_subj Each state's subject.
#' @param n Number of subjects.
#' @param ids,status Each subject's id and event indicator.
#' @return A list with \code{residuals} and \code{ranef}, one data frame per
#'   biomarker: \code{id}, \code{fitted}, \code{resid} and \code{event} (the
#'   subject had an event) by row of the biomarker's data, and \code{id},
#'   \code{event} and one column per random effect by subject with data.
#' @keywords internal
censored_em_diagnostics <- function(models, E, w, st_subj, n, ids, status) {
  b_post <- lapply(seq_along(models), function(k) rowsum_states(E$parts[[k]]$bhat * w, st_subj, n))
  residuals <- ranef <- vector("list", length(models[[1]]$blk))
  for (m in seq_along(models[[1]]$blk)) {
    b <- models[[1]]$blk[[m]]
    if (length(models) == 1) {
      mu <- drop(b$X %*% b$beta) + rowSums(b$Z * E$parts[[1]]$bhat[b$state, b$q_idx, drop = FALSE])
      rows <- sort(unique(b$row))
      fitted <- rowsum_states(w[b$state] * mu, b$row, b$N)[rows, 1]
      y <- b$y[!duplicated(b$row)][order(b$row[!duplicated(b$row)])]
      resid <- (y - fitted) / sqrt(b$sigma2)
    } else {
      fitted_all <- resid_all <- numeric(b$N)
      rows <- integer(0)
      for (k in seq_along(models)) {
        bk <- models[[k]]$blk[[m]]
        mu <- drop(bk$X %*% bk$beta) + rowSums(bk$Z * E$parts[[k]]$bhat[bk$state, bk$q_idx, drop = FALSE])
        fitted_all <- fitted_all + rowsum_states(w[bk$state] * mu, bk$row, b$N)[, 1]
        resid_all <- resid_all + rowsum_states(w[bk$state] * (bk$y - mu) / sqrt(bk$sigma2), bk$row, b$N)[, 1]
        rows <- union(rows, bk$row)
      }
      rows <- sort(rows)
      fitted <- fitted_all[rows]
      resid <- resid_all[rows]
    }
    subj <- b$subj[rows]
    residuals[[m]] <- data.frame(id = ids[subj], fitted = fitted, resid = resid, event = status[subj] == 1)
    s <- sort(unique(b$subj))
    re <- b_post[[1]][s, b$q_idx, drop = FALSE]
    if (length(models) > 1) {
      bl <- models[[2]]$blk[[m]]
      if (identical(colnames(bl$Zo), colnames(b$Zo))) {
        re <- re + b_post[[2]][s, bl$q_idx, drop = FALSE]
      } else {
        W <- rowsum_states(w[models[[1]]$states], st_subj[models[[1]]$states], n)[s, 1]
        re <- re / ifelse(W > 0, W, NA)
      }
    }
    colnames(re) <- colnames(b$Zo)
    ranef[[m]] <- data.frame(id = ids[s], event = status[s] == 1, re, check.names = FALSE)
  }
  list(residuals = residuals, ranef = ranef)
}

#' Cells of a censored subject's event time
#'
#' @description The survival sub-model's distribution of \eqn{T} given
#' \eqn{T > C}: its Breslow jumps in \eqn{(C, \tau]}, merged into at most
#' \code{n_grid} cells of about equal probability (each at its
#' probability-weighted mean time), and the probability beyond \eqn{\tau}
#' at \eqn{\tau}. Given \eqn{T > C}, \eqn{T} survives to \eqn{t} with
#' probability \eqn{\exp(-r (\Lambda_0(t) - \Lambda_0(C)))}, or, averaged
#' over a gamma frailty with \code{shape} \eqn{a} and \code{rate} \eqn{b}
#' (the patient's frailty given all of their episodes, this one censored at
#' \eqn{C}), \eqn{(1 + r (\Lambda_0(t) - \Lambda_0(C)) / b)^{-a}}.
#'
#' A cap beyond the last tabulated time (\code{event_time_cap} larger than
#' the last follow-up, or \code{Inf}) leaves a stretch with no Breslow
#' jumps, where the baseline is extrapolated (\code{cumulative_baseline_at()}).
#' Its probability is spread over \code{n_tail} cells of equal probability;
#' with \code{tau = Inf} they reach out to where the conditional survival
#' falls below \code{tail_prob} (at most \code{max_multiple} times the last
#' time), the rest going to the last cell. Earlier this stretch got no cell:
#' its probability was dropped and the rest renormalized, and with
#' \code{tau = Inf} (where \eqn{S(\tau) = 0}) every censored subject was
#' placed in \eqn{(C, \tau]}.
#' @param cbh Baseline cumulative hazard (columns \code{hazard}, \code{time}),
#'   ordered by time.
#' @param C Censoring time.
#' @param r Relative hazard, \eqn{\exp(\eta)}.
#' @param tau The event-time cap.
#' @param n_grid Largest number of cells in \eqn{(C, \tau]} within the table.
#' @param shape,rate The frailty's distribution (\code{NULL} or \code{NA}:
#'   no frailty).
#' @param n_tail Number of cells beyond the table's last time, when
#'   \code{tau} lies beyond it.
#' @param tail_prob,max_multiple See Description.
#' @return A list with \code{t} and \code{p} (summing to 1) and, with a
#'   frailty, \code{score} and \code{variance}: the mean and variance of the
#'   log frailty given that \eqn{T} falls in the cell (\code{NA} where they
#'   are the patient's own, given \eqn{T > C}; see
#'   \code{frailty_cell_moments()}). Given \eqn{T > \tau}, the frailty is
#'   gamma with shape \eqn{a} and rate \eqn{b + r (\Lambda_0(\tau) -
#'   \Lambda_0(C))}. Averaged over the cells, they are the patient's own.
#'   \code{beyond} marks the cell holding \eqn{T > \tau} (the two-part
#'   model's long-term survivors, see \code{censored_em()}).
#' @keywords internal
censored_cells <- function(cbh, C, r, tau, n_grid, shape = NULL, rate = NULL, n_tail = 10, tail_prob = 1e-4,
                           max_multiple = 20) {
  frail <- length(shape) == 1 && !is.na(shape)
  own <- function(t) list(t = t, p = 1, score = if (frail) NA_real_, variance = if (frail) NA_real_,
                         beyond = t >= tau)
  if (!is.finite(r)) return(own(max(C, tau)))
  if (C >= tau) return(own(tau))
  t_last <- max(cbh$time)
  H_C <- cumulative_baseline_at(cbh, C)
  ### survival beyond C, given the baseline cumulative hazard since C
  surv_beyond_C <- function(h) if (frail) frailty_survival(h * r, shape, rate) else exp(-h * r)
  S_rel <- function(t) surv_beyond_C(cumulative_baseline_at(cbh, t) - H_C)
  jumps <- cbh$time[c(cbh$hazard[1] > 0, diff(cbh$hazard) > 0)]
  tk <- jumps[jumps > C & jumps <= min(tau, t_last)]
  pk <- sk <- vk <- numeric(0)
  if (length(tk) > 0) {
    Hk <- cumulative_baseline_at(cbh, tk) - H_C
    Sk <- surv_beyond_C(Hk)
    pk <- c(1, Sk[-length(Sk)]) - Sk
    if (frail) {
      mom <- frailty_cell_moments(c(0, Hk[-length(Hk)]), Hk, r, shape, rate)
      sk <- mom$mean
      vk <- mom$variance
    }
    if (length(tk) > n_grid) {
      cell <- pmin(n_grid, 1 + floor(cumsum(pk) / sum(pk) * n_grid - 1e-9))
      merge <- function(x) as.numeric(tapply(x * pk, cell, sum) / tapply(pk, cell, sum))
      tk <- merge(tk)
      if (frail) {
        ek <- merge(vk + sk^2)
        sk <- merge(sk)
        vk <- ek - sk^2
      }
      pk <- as.numeric(tapply(pk, cell, sum))
    }
  }
  ### the stretch past the table, up to the cap: the extrapolated baseline
  if (tau > t_last) {
    tail <- extrapolated_cells(S_rel, max(C, t_last), tau, n_tail, tail_prob, max_multiple * t_last)
    tk <- c(tk, tail$t)
    pk <- c(pk, tail$p)
    if (frail) {
      ### each cell's ends from the survival there, which is exact (its time is
      ### interpolated), so the cells average to the patient's own; S = 0 at
      ### the end of a last cell that holds everything beyond (tau = Inf)
      H_at <- function(S) rate * expm1(-log(S) / shape) / r
      mom <- frailty_cell_moments(H_at(tail$S_lower), H_at(tail$S_upper), r, shape, rate)
      sk <- c(sk, mom$mean)
      vk <- c(vk, mom$variance)
    }
  } else if (length(tk) == 0) {
    return(own(tau))
  }
  H_tau <- if (is.finite(tau)) cumulative_baseline_at(cbh, tau) - H_C
  t <- c(tk, if (is.finite(tau)) tau)
  p <- c(pk, if (is.finite(tau)) surv_beyond_C(H_tau))
  keep <- p > 0
  if (!any(keep)) return(own(min(tau, max(C, t_last))))
  out <- list(t = t[keep], p = p[keep] / sum(p[keep]))
  if (frail) {
    out$score <- c(sk, if (is.finite(tau)) digamma(shape) - log(rate + r * H_tau))[keep]
    out$variance <- pmax(c(vk, if (is.finite(tau)) trigamma(shape)), 0)[keep]
  }
  out$beyond <- c(rep(FALSE, length(tk)), if (is.finite(tau)) TRUE)[keep]
  out
}

#' The log frailty given that an event time falls in a cell
#'
#' @description Helper for \code{censored_cells()}. Given \eqn{T > C}, the
#' frailty \eqn{Z} is gamma with shape \eqn{a} and rate \eqn{b}; given
#' \eqn{T > t} it is gamma with shape \eqn{a} and rate \eqn{b + r H(t)},
#' where \eqn{H(t) = \Lambda_0(t) - \Lambda_0(C)}, so \eqn{E(\log Z \mid T >
#' t) = m(t) = \psi(a) - \log(b + r H(t))}. Given \eqn{T} in a cell
#' \eqn{(t_1, t_2]}, the frailty's law is the difference of the two (a
#' Breslow jump, or a cell of the extrapolated baseline): with \eqn{d = m(t_1)
#' - m(t_2)} and \eqn{g = P(T \le t_2 \mid T > t_1) = 1 - e^{-a d}}, the
#' log frailty's mean is \eqn{m(t_2) + d / g} and its variance
#' \eqn{\psi'(a) - d^2 (1 - g) / g^2}; for a small cell, \eqn{m(t_2) + 1 / a}
#' and \eqn{\psi'(a + 1)}, the frailty given \eqn{T = t_2}. A cell with no
#' upper end (\code{H_upper = Inf}) has those given \eqn{T > t_1}:
#' \eqn{m(t_1)} and \eqn{\psi'(a)}. Averaged over cells that cover
#' \eqn{(C, \infty)}, with their probabilities, they are the patient's own.
#' @param H_lower,H_upper \eqn{H} at each cell's ends.
#' @param r Relative hazard, \eqn{\exp(\eta)}.
#' @param shape,rate The frailty's distribution given \eqn{T > C}.
#' @return A list with \code{mean} and \code{variance}, one per cell.
#' @keywords internal
frailty_cell_moments <- function(H_lower, H_upper, r, shape, rate) {
  mean <- digamma(shape) - log(rate + r * H_lower)
  variance <- rep(trigamma(shape), length(H_lower))
  bounded <- is.finite(H_upper)
  if (any(bounded)) {
    m_upper <- digamma(shape) - log(rate + r * H_upper[bounded])
    d <- log1p(r * (H_upper[bounded] - H_lower[bounded]) / (rate + r * H_lower[bounded]))
    g <- -expm1(-shape * d)
    mean[bounded] <- ifelse(g > 0, m_upper + d / g, m_upper + 1 / shape)
    variance[bounded] <- ifelse(g > 0, trigamma(shape) - d^2 * (1 - g) / g^2, trigamma(shape + 1))
  }
  list(mean = mean, variance = variance)
}

#' Cells of equal probability where the baseline is extrapolated
#'
#' @description Helper for \code{censored_cells()}: \code{n_tail} cells of
#' equal probability between \code{start} and \code{tau} under the
#' conditional survival \code{S_rel}, each at its midpoint. With
#' \code{tau = Inf} the cells end where \code{S_rel} falls below
#' \code{tail_prob} times its value at \code{start} (or at \code{far}), and
#' the probability beyond goes to the last cell.
#' @return A list with each cell's time \code{t} and probability \code{p},
#'   and \code{S_lower} and \code{S_upper}, \code{S_rel} at its ends (0 at
#'   the end of a last cell that also holds the probability beyond).
#' @keywords internal
extrapolated_cells <- function(S_rel, start, tau, n_tail, tail_prob, far) {
  end <- if (is.finite(tau)) tau else {
    fine <- seq(start, max(far, start * (1 + 1e-6)), length.out = 4001)
    hit <- which(S_rel(fine) <= tail_prob * S_rel(start))
    if (length(hit) > 0) fine[hit[1]] else fine[length(fine)]
  }
  fine <- seq(start, end, length.out = 4001)
  S_fine <- S_rel(fine)
  levels <- seq(S_fine[1], S_fine[length(S_fine)], length.out = n_tail + 1)
  distinct <- !duplicated(S_fine)
  edges <- if (sum(distinct) > 1) {
    stats::approx(rev(S_fine[distinct]), rev(fine[distinct]), xout = levels, ties = "ordered")$y
  } else {
    seq(start, end, length.out = n_tail + 1)
  }
  edges[1] <- start
  edges[length(edges)] <- end
  p <- -diff(levels)
  if (!is.finite(tau)) p[n_tail] <- p[n_tail] + S_fine[length(S_fine)]
  S_upper <- levels[-1]
  if (!is.finite(tau)) S_upper[n_tail] <- 0
  list(t = (edges[-1] + edges[-length(edges)]) / 2, p = p, S_lower = levels[-(n_tail + 1)], S_upper = S_upper)
}

#' A censored subject's frailty distribution in the EM
#'
#' @description With a gamma frailty in the survival sub-model, the length
#' of a censored episode beyond its censoring time \eqn{C} has the hazard of
#' its patient's frailty \eqn{Z_i} given all of the patient's episodes, this
#' one censored at \eqn{C}: gamma with shape \eqn{1/\theta + D_i} and rate
#' \eqn{1/\theta + H_i} (\eqn{D_i} events, cumulative hazard \eqn{H_i}),
#' as \code{survivalSub()} stores it for its training patients
#' (\code{$frailty$training}). The censored episode's own exposure up to
#' \eqn{C} is already in \eqn{H_i}, so \eqn{P(T > t \mid T > C) = (1 + r
#' (\Lambda_0(t) - \Lambda_0(C)) / \mathrm{rate})^{-\mathrm{shape}}}.
#' @param survival_fit_all The survival sub-model.
#' @param data_survival One row per subject (episode).
#' @return \code{NULL} without a frailty term; otherwise a list with
#'   \code{shape} and \code{rate}, one per row of \code{data_survival}
#'   (\code{NA} for a patient the survival sub-model was not fit on).
#' @keywords internal
censored_frailty_params <- function(survival_fit_all, data_survival) {
  frail <- survival_fit_all$frailty
  if (is.null(frail)) return(NULL)
  post <- frail$training
  if (is.null(post)) {
    stop(paste0("The survival sub-model does not hold its training patients' frailty distributions (it was ",
                "fit by an older version of BJM): refit it with survivalSub()."), call. = FALSE)
  }
  if (!frail$variable %in% names(data_survival)) {
    stop(sprintf("`data_survival` has no `%s` column, the frailty's grouping variable.", frail$variable),
         call. = FALSE)
  }
  m <- match(id_label(data_survival[[frail$variable]]), post$group)
  list(shape = post$shape[m], rate = post$rate[m])
}

#' Observed information of the fixed effects after the EM
#'
#' @description Louis' (1982) identity for the fixed effects with the
#' variance components held at their estimates: the posterior expectation of
#' the complete-data information \eqn{X_s^\top V_i^{-1} X_s} minus the
#' posterior variance of the complete-data score \eqn{X_s^\top V_i^{-1}
#' r_s} over each subject's states \eqn{s}. In the two-part model the fixed
#' effects of both models are taken together: a state's complete-data score
#' is that of its own model, and a subject's posterior over the states of
#' both models links the two.
#' @param models The models of \code{censored_em()}, each with its
#'   per-biomarker designs and estimates (\code{blk}) and number of random
#'   effects (\code{q}).
#' @param E The E-step at the estimates (\code{parts}: each model's
#'   \code{Minv} and \code{bhat}).
#' @param st_subj Each state's subject.
#' @param S,M Numbers of states and biomarkers.
#' @param has_y Whether each state's subject has any measurement.
#' @return A list with, for each model, a list with one covariance matrix
#'   per biomarker (\code{NULL} if the information is singular).
#' @keywords internal
censored_em_louis <- function(models, E, st_subj, S, M, has_y) {
  p_beta <- lapply(models, function(md) vapply(md$blk, function(b) length(b$beta), numeric(1)))
  P_k <- vapply(p_beta, sum, numeric(1))
  P <- sum(P_k)
  k_off <- c(0, cumsum(P_k))
  w <- E$w * has_y
  info <- matrix(0, P, P)
  G <- matrix(0, S, P)            # per-state complete-data score
  for (k in seq_along(models)) {
    md <- models[[k]]
    Ek <- E$parts[[k]]
    q <- md$q
    off <- k_off[k] + c(0, cumsum(p_beta[[k]]))
    k_cols <- k_off[k] + seq_len(P_k[k])
    A <- array(0, c(S, q, P_k[k]))     # per-state Z' S^{-1} X
    for (m in seq_len(M)) {
      b <- md$blk[[m]]
      cols <- off[m] + seq_len(p_beta[[k]][m])
      e <- b$y - drop(b$X %*% b$beta) - rowSums(b$Z * Ek$bhat[b$state, b$q_idx, drop = FALSE])
      G[, cols] <- rowsum_states(b$X * (e / b$sigma2), b$state, S)
      ws <- w[b$state]
      info[cols, cols] <- info[cols, cols] + crossprod(b$X * (ws / b$sigma2), b$X)
      for (j in seq_along(b$q_idx)) {
        A[, b$q_idx[j], cols - k_off[k]] <- rowsum_states(b$X * (b$Z[, j] / b$sigma2), b$state, S)
      }
    }
    ## minus sum_s w_s A_s' Minv_i A_s
    for (j in seq_len(q)) for (l in seq_len(q)) {
      mjl <- Ek$Minv[j, l, st_subj] * w
      info[k_cols, k_cols] <- info[k_cols, k_cols] - crossprod(A[, j, , drop = TRUE] * mjl, A[, l, , drop = TRUE])
    }
  }
  ## minus the posterior variance of the score within each subject
  Gw <- G * w
  info <- info - crossprod(G, Gw)
  gbar <- rowsum(Gw, st_subj)
  info <- info + crossprod(gbar)
  V <- tryCatch(solve(info), error = function(e) NULL)
  lapply(seq_along(models), function(k) {
    off <- k_off[k] + c(0, cumsum(p_beta[[k]]))
    lapply(seq_len(M), function(m) {
      if (is.null(V)) return(NULL)
      cols <- off[m] + seq_len(p_beta[[k]][m])
      V[cols, cols, drop = FALSE]
    })
  })
}

#' Observed information of the event-type model after the EM
#'
#' @description Louis' (1982) identity for the event-type coefficients with
#' the longitudinal sub-model held at its estimates: the posterior
#' expectation of the logistic complete-data information minus the posterior
#' variance of the complete-data score over each subject's states.
#' @param X Design of the event-type model over the states.
#' @param d Each state's event type (0/1).
#' @param w Each state's posterior weight.
#' @param gamma The coefficients.
#' @param subj Each state's subject.
#' @return The covariance matrix (\code{NULL} if the information is
#'   singular).
#' @keywords internal
censored_em_louis_glm <- function(X, d, w, gamma, subj) {
  p <- stats::plogis(drop(X %*% gamma))
  G <- X * (d - p)
  Gw <- G * w
  info <- crossprod(X * (w * p * (1 - p)), X) - crossprod(G, Gw) + crossprod(rowsum(Gw, subj))
  tryCatch(solve(info), error = function(e) NULL)
}
