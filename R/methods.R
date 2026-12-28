# -- Internal formatting helper (not exported) ----------------------------------
.format_survivalSub <- function(x, digits = 4, extended = FALSE) {
  if (is_interval_censored(x)) return(.format_survivalSub_ic(x, digits, extended))

  sep_line  <- paste(rep("=", 65), collapse = "")
  dash_line <- paste(rep("-", 65), collapse = "")

  coxph_fit   <- x$coxph_fit
  cox_formula <- x$form_marginal_surv
  glm_fit     <- x$glm_fit
  glm_form    <- x$form_conditional_cr
  has_cr      <- !is.null(glm_fit)
  s_cox       <- summary(coxph_fit)
  ### an event-type model refit by fitBJM() to every subject: its glm treats
  ### the censored subjects' posterior or drawn event types as data
  refit       <- if (has_cr) glm_fit$refit_info

  # -- Header ------------------------------------------------------------
  cat("\n")
  cat("Call:\n")
  cat(sprintf("survivalSub(form_marginal_surv = %s",
              deparse(cox_formula, width.cutoff = 50L)))
  if (has_cr)
    cat(sprintf(",\n            form_conditional_cr = %s",
                deparse(glm_form, width.cutoff = 50L)))
  cat(")\n")

  # -- Data descriptives -------------------------------------------------
  cat("\n")
  cat("Data Descriptives:\n")
  cat(sprintf("  Number of subjects        : %d\n", coxph_fit$n))
  cat(sprintf("  Number of events          : %d\n", coxph_fit$nevent))
  if (has_cr) {
    ### cause 1 is the event type coded 0 (the first level of a factor),
    ### cause 2 the one coded 1, as in predictRisk()'s risk_prob_1/risk_prob_2
    ### (they used to be printed the other way round)
    resp <- glm_fit$model[[1]]
    type_labels <- if (is.factor(resp)) levels(resp)[1:2] else c("0", "1")
    type_name <- deparse(glm_form[[2]])
    counts <- if (!is.null(refit)) refit$event_counts else c(sum(glm_fit$y == 0), sum(glm_fit$y == 1))
    cat(sprintf("  Cause-1 events (%s = %s) : %d\n", type_name, type_labels[1],
                as.integer(counts[1])))
    cat(sprintf("  Cause-2 events (%s = %s) : %d\n", type_name, type_labels[2],
                as.integer(counts[2])))
  }

  # -- Marginal Survival Sub-model ---------------------------------------
  cat("\n", sep_line, "\n", sep = "")
  cat(" Marginal Survival Sub-model  [Cox PH]\n")
  cat(dash_line, "\n", sep = "")
  cat(" Formula: ")
  print(cox_formula, showEnv = FALSE)
  cat("\n")

  frail <- x$frailty
  if (is.null(frail)) {
    coef_cox <- s_cox$coefficients
    ### with cluster(id), coxph()'s robust standard errors (its z and p use them)
    se_col <- if ("robust se" %in% colnames(coef_cox)) "robust se" else "se(coef)"
    tab_cox  <- coef_cox[, c("coef", "exp(coef)", se_col, "z", "Pr(>|z|)"),
                          drop = FALSE]
  } else {
    ### a penalized (frailty) fit: summary() has no z column, and a row for
    ### the frailty term
    b  <- stats::coef(coxph_fit)
    se <- sqrt(diag(as.matrix(coxph_fit$var)))[seq_along(b)]
    tab_cox <- cbind(b, exp(b), se, b / se, 2 * stats::pnorm(-abs(b / se)))
    rownames(tab_cox) <- names(b)
  }
  colnames(tab_cox) <- c("Coef", "exp(Coef)", "SE", "z", "p-value")
  stats::printCoefmat(tab_cox,
               digits       = digits,
               P.values     = TRUE,
               has.Pvalue   = TRUE,
               signif.stars = getOption("show.signif.stars"),
               cs.ind       = 1:3,
               tst.ind      = 4)

  cat("\n")
  cat(sprintf("  n = %d,  events = %d\n", coxph_fit$n, coxph_fit$nevent))
  if (!is.null(x$cluster) && is.null(frail)) {
    cat(sprintf("  Robust standard errors, clustered by %s\n", x$cluster))
  }
  if (!is.null(frail)) {
    cat(sprintf("  Gamma frailty by %s (%d groups): variance theta = %.4g\n",
                frail$variable, frail$n_groups, frail$theta))
    if (!is.null(frail$posterior)) {
      cat(sprintf("  Earlier episodes attached for %d patient(s) (see updateFrailty())\n",
                  nrow(frail$posterior)))
    }
    if (extended) {
      bh <- frail$cum_basehaz
      cat(sprintf("\n  Baseline cumulative hazard range (with frailty offsets): [%.4f, %.4f]\n",
                  min(bh$hazard), max(bh$hazard)))
      cat(sprintf("  Time range: [%.4f, %.4f]\n", min(bh$time), max(bh$time)))
    }
  } else {
    cat(sprintf("  Concordance       = %.3f  (se = %.4f)\n",
                s_cox$concordance["C"], s_cox$concordance["se(C)"]))
    cat(sprintf("  Likelihood ratio  = %.2f  on %d df,  p = %.4g\n",
                s_cox$logtest["test"], s_cox$logtest["df"],
                s_cox$logtest["pvalue"]))
    cat(sprintf("  Wald test         = %.2f  on %d df,  p = %.4g\n",
                s_cox$waldtest["test"], s_cox$waldtest["df"],
                s_cox$waldtest["pvalue"]))
    cat(sprintf("  Score (logrank)   = %.2f  on %d df,  p = %.4g\n",
                s_cox$sctest["test"], s_cox$sctest["df"],
                s_cox$sctest["pvalue"]))

    # -- Extended: baseline hazard summary ---------------------------------
    if (extended) {
      bh <- survival::basehaz(coxph_fit, centered = FALSE)
      cat(sprintf("\n  Baseline cumulative hazard range: [%.4f, %.4f]\n",
                  min(bh$hazard), max(bh$hazard)))
      cat(sprintf("  Time range: [%.4f, %.4f]\n",
                  min(bh$time), max(bh$time)))
    }
  }

  # -- Conditional Competing-Risks Sub-model -----------------------------
  if (has_cr) {
    cat("\n", sep_line, "\n", sep = "")
    cat(" Conditional Competing-Risks Sub-model  [Logistic GLM]\n")
    cat(dash_line, "\n", sep = "")
    cat(" Formula: ")
    print(glm_form, showEnv = FALSE)
    cat("\n")

    if (!is.null(refit)) {
      b <- stats::coef(glm_fit)
      se <- if (is.null(refit$vcov)) rep(NA_real_, length(b)) else sqrt(diag(refit$vcov))
      tab_glm <- cbind(b, se, b / se, 2 * stats::pnorm(-abs(b / se)))
    } else if (!is.null(glm_fit$cluster_vcov)) {
      b <- stats::coef(glm_fit)
      b <- b[!is.na(b)]
      se <- sqrt(diag(glm_fit$cluster_vcov))
      tab_glm <- cbind(b, se, b / se, 2 * stats::pnorm(-abs(b / se)))
    } else {
      tab_glm <- summary(glm_fit)$coefficients
    }
    colnames(tab_glm) <- c("Coef", "SE", "z", "p-value")
    stats::printCoefmat(tab_glm,
                 digits       = digits,
                 P.values     = TRUE,
                 has.Pvalue   = TRUE,
                 signif.stars = getOption("show.signif.stars"),
                 cs.ind       = 1:2,
                 tst.ind      = 3)

    cat("\n")
    if (!is.null(refit)) {
      cat(sprintf(paste0("  Fit by fitBJM() to every subject, the censored with their %s event\n",
                         "  time and type; standard errors from %s%s.\n"),
                  if (refit$method == "em") "posterior" else "imputed",
                  if (refit$method == "em") "the observed information" else
                    "Rubin's rules over the imputations",
                  if (is.null(x$cluster)) "" else sprintf(",\n  robust, clustered by %s", x$cluster)))
    } else {
      if (!is.null(glm_fit$cluster_vcov)) {
        cat(sprintf("  Robust standard errors, clustered by %s\n", x$cluster))
      }
      cat(sprintf("  Null deviance     : %.2f  on %d df\n",
                  glm_fit$null.deviance, glm_fit$df.null))
      cat(sprintf("  Residual deviance : %.2f  on %d df\n",
                  stats::deviance(glm_fit), glm_fit$df.residual))
      cat(sprintf("  AIC : %.2f\n", stats::AIC(glm_fit)))
    }
    cap <- x$cr_time_cap
    if (!is.null(cap) && is.finite(cap)) {
      cat(sprintf("  Time effect held constant beyond %s = %s (cr_time_cap)\n",
                  survival_time_variable(x), format(signif(cap, digits))))
    }

    if (extended && is.null(refit)) {
      cat(sprintf("  BIC : %.2f\n", stats::BIC(glm_fit)))
      cat(sprintf("  McFadden R2 : %.4f\n",
                  1 - glm_fit$deviance / glm_fit$null.deviance))
    }
  }

  cat(sep_line, "\n\n", sep = "")
}


# -- Interval-censored survival sub-model (not exported) -------------------------
icph_coef_table <- function(ic_fit) {
  b <- ic_fit$coefficients
  se <- sqrt(diag(ic_fit$var))
  z <- b / se
  cbind(Coef = b, `exp(Coef)` = exp(b), SE = se, z = z,
        `p-value` = 2 * stats::pnorm(-abs(z)))
}

.format_survivalSub_ic <- function(x, digits = 4, extended = FALSE) {
  sep_line  <- paste(rep("=", 65), collapse = "")
  dash_line <- paste(rep("-", 65), collapse = "")
  ic <- x$ic_fit

  cat("\nCall:\n")
  cat(sprintf("survivalSub(form_marginal_surv = %s,\n            event_time = \"%s\")\n",
              deparse(x$form_marginal_surv, width.cutoff = 50L), ic$event_time))
  cat("\nData Descriptives:\n")
  cat(sprintf("  Number of subjects        : %d\n", ic$n))
  cat(sprintf("  Interval-censored         : %d\n", ic$n_interval))
  cat(sprintf("  Exactly observed          : %d\n", ic$n_exact))
  cat(sprintf("  Right-censored            : %d\n", ic$n_right))
  n_events <- ic$n_interval + ic$n_exact
  cat(sprintf("  Events before first visit : %d (%.0f%% of events)\n", ic$n_before_first_visit,
              if (n_events > 0) 100 * ic$n_before_first_visit / n_events else 0))

  cat("\n", sep_line, "\n", sep = "")
  cat(sprintf(" Marginal Survival Sub-model  [PH, %s baseline, interval-censored]\n",
              if (ic$baseline == "spline") sprintf("spline (df = %d)", ic$df) else "piecewise-constant"))
  cat(dash_line, "\n", sep = "")
  cat(" Formula: ")
  print(x$form_marginal_surv, showEnv = FALSE)
  cat("\n")
  if (length(ic$coefficients) > 0) {
    stats::printCoefmat(icph_coef_table(ic), digits = digits, P.values = TRUE, has.Pvalue = TRUE,
                        signif.stars = getOption("show.signif.stars"), cs.ind = 1:3, tst.ind = 4)
  }
  cat(sprintf("\n  Log-likelihood    = %.2f\n", ic$loglik))
  if (!is.null(ic$strata_levels)) {
    cat(sprintf("  Strata            : %s (separate baseline hazards)\n",
                paste(ic$strata_levels, collapse = ", ")))
  }
  bases <- if (!is.null(ic$bases)) ic$bases else list(ic$base)
  gammas <- if (!is.null(ic$gammas)) ic$gammas else list(ic$gamma)
  for (h in seq_along(bases)) {
    label <- if (is.null(ic$strata_levels)) "" else sprintf(" [%s]", ic$strata_levels[h])
    if (extended && ic$baseline == "spline") {
      cat(sprintf("  Spline knots (time scale)%s:", label),
          paste(signif(bases[[h]]$knot_times, digits), collapse = ", "), "\n")
    }
    if (extended && ic$baseline == "piecewise") {
      finite_cuts <- bases[[h]]$cuts[is.finite(bases[[h]]$cuts)]
      cat(sprintf("  Baseline hazard by piece%s:\n", label))
      print(data.frame(from = finite_cuts, to = c(finite_cuts[-1], Inf),
                       hazard = signif(exp(gammas[[h]]), digits)), row.names = FALSE)
    }
  }
  cat(sep_line, "\n\n", sep = "")
}


#' Print method for \code{survivalSub.BJM} objects
#'
#' Automatically called when you type \code{survival_fit_all} or
#' \code{print(survival_fit_all)} at the console. Displays a JMbayes2-style
#' formatted summary of the survival sub-model.
#'
#' @param x A \code{survivalSub.BJM} object returned by \code{\link{survivalSub}}.
#' @param digits Number of significant digits. Default is 4.
#' @param ... Additional arguments (currently unused).
#'
#' @return Invisibly returns \code{x}.
#'
#' @examples
#' data(pbc3)
#' data_survival_fitting <- pbc3[!duplicated(pbc3$id), ]
#' form_marginal_surv  <- Surv(years, status3) ~ age + sex
#' form_conditional_cr <- status4 ~ years + age + sex
#' survival_fit_all  <- survivalSub(data_survival_fitting,
#'                                  form_marginal_surv, form_conditional_cr)
#' survival_fit_all   # triggers print.survivalSub.BJM automatically
#'
#' @keywords internal
#' @export
print.survivalSub.BJM <- function(x, digits = 4, ...) {
  .format_survivalSub(x, digits = digits, extended = FALSE)
  invisible(x)
}


#' Summary method for \code{survivalSub.BJM} objects
#'
#' Called via \code{summary(survival_fit_all)}. Returns (and prints) an
#' extended summary including baseline hazard range, BIC, and McFadden R2
#' for the competing-risks GLM.
#'
#' @param object A \code{survivalSub.BJM} object returned by \code{\link{survivalSub}}.
#' @param digits Number of significant digits. Default is 4.
#' @param ... Additional arguments (currently unused).
#'
#' @return Invisibly returns a list with components \code{cox_summary} and
#'   (if competing risks) \code{glm_summary}.
#'
#' @examples
#' data(pbc3)
#' data_survival_fitting <- pbc3[!duplicated(pbc3$id), ]
#' form_marginal_surv  <- Surv(years, status3) ~ age + sex
#' form_conditional_cr <- status4 ~ years + age + sex
#' survival_fit_all  <- survivalSub(data_survival_fitting,
#'                                  form_marginal_surv, form_conditional_cr)
#' summary(survival_fit_all)
#'
#' @keywords internal
#' @export
summary.survivalSub.BJM <- function(object, digits = 4, ...) {
  .format_survivalSub(object, digits = digits, extended = TRUE)

  out <- list(
    cox_summary = if (!is_interval_censored(object)) summary(object$coxph_fit),
    glm_summary = if (!is.null(object$glm_fit)) summary(object$glm_fit) else NULL
  )
  if (is_interval_censored(object)) out$ic_coefficients <- icph_coef_table(object$ic_fit)
  class(out) <- "summary.survivalSub.BJM"
  invisible(out)
}


# -- Internal formatting helper for longitudinalSub (not exported) --------------
.format_longitudinalSub <- function(x, digits = 4, extended = FALSE) {

  sep_line  <- paste(rep("=", 65), collapse = "")
  dash_line <- paste(rep("-", 65), collapse = "")

  lfit         <- x$lfit
  Sigma_fit    <- x$Sigma_fit
  long_sub_fixed <- x$long_sub_fixed
  M            <- length(lfit)
  ### biomarker_type is only present on fits from longitudinalSubCopula();
  ### absent (NULL) means every biomarker is continuous, i.e. every lfit[[m]]
  ### is an nlme::lme object, exactly as before biomarker_type existed.
  biomarker_type <- x$biomarker_type
  if (is.null(biomarker_type)) biomarker_type <- rep("continuous", M)

  cat("\n")
  cat("Call:\n")
  cat(sprintf("longitudinalSub(M = %d longitudinal outcome%s)\n",
              M, if (M > 1) "s" else ""))

  if (extended) {
    cat("\nData Descriptives:\n")
    for (m in seq_len(M)) {
      nm <- if (!is.null(names(long_sub_fixed)[m]) && names(long_sub_fixed)[m] != "")
              names(long_sub_fixed)[m] else paste0("Outcome ", m)
      if (!is.null(x$em_counts)) {
        n_subj <- x$em_counts[[m]][["subjects"]]
        n_obs  <- x$em_counts[[m]][["observations"]]
      } else if (biomarker_type[m] == "continuous") {
        n_subj <- lfit[[m]]$dims$ngrps[1]
        n_obs  <- lfit[[m]]$dims$N
      } else {
        n_subj <- unname(lfit[[m]]$dims$nlev.re[1])
        n_obs  <- lfit[[m]]$dims$nobs
      }
      cat(sprintf("  [%d] %-15s  subjects = %d,  observations = %d\n",
                  m, nm, n_subj, n_obs))
    }
  }

  cat("\n", sep_line, "\n", sep = "")
  cat(" Longitudinal Sub-model(s)\n")

  for (m in seq_len(M)) {
    fit_m  <- lfit[[m]]
    form_m <- long_sub_fixed[[m]]
    nm     <- if (!is.null(names(long_sub_fixed)[m]) && names(long_sub_fixed)[m] != "")
                names(long_sub_fixed)[m] else paste0("Outcome ", m)

    cat(dash_line, "\n", sep = "")
    cat(sprintf(" [%d] %s (%s)\n", m, nm, biomarker_type[m]))
    cat(" Formula: ")
    print(form_m, showEnv = FALSE)
    cat("\n")

    if (biomarker_type[m] == "continuous") {
      fe   <- nlme::fixef(fit_m)
      se   <- sqrt(diag(fit_m$varFix))
      tval <- fe / se
      pval <- 2 * stats::pt(abs(tval), df = fit_m$fixDF$terms[1], lower.tail = FALSE)
      tab_fe <- cbind(Value = fe, SE = se, t = tval, "p-value" = pval)
      stats::printCoefmat(tab_fe,
                   digits       = digits,
                   P.values     = TRUE,
                   has.Pvalue   = TRUE,
                   signif.stars = getOption("show.signif.stars"),
                   cs.ind       = 1:2,
                   tst.ind      = 3)

      cat("\n")
      if (!is.null(x$se_cluster)) {
        cat(sprintf("  Robust standard errors, clustered by %s\n", x$se_cluster))
      }
      cat(sprintf("  Residual std. error (sigma): %.4f\n", fit_m$sigma))
      if (!is.null(x$em_counts)) {
        ### fit by fitBJM()'s EM: the lme object still describes the
        ### starting fit, so its counts and log-likelihood are not this fit's
        cat(sprintf("  n (subjects) = %d,  N (observations) = %d, the censored included\n",
                    as.integer(x$em_counts[[m]][["subjects"]]), as.integer(x$em_counts[[m]][["observations"]])))
        cat("  Fit by fitBJM() (exact EM); its observed-data log-likelihood is the fit's $loglik\n")
      } else {
        cat(sprintf("  n (subjects) = %d,  N (observations) = %d\n",
                    fit_m$dims$ngrps[1], fit_m$dims$N))
        cat(sprintf("  Log-likelihood: %.2f\n", stats::logLik(fit_m)[1]))
        cat(sprintf("  AIC: %.2f,  BIC: %.2f\n", stats::AIC(fit_m), stats::BIC(fit_m)))
      }

      if (extended && is.null(x$em_counts)) {
        vc <- nlme::getVarCov(fit_m)
        cat("\n  Random-effects variance-covariance (subject level):\n")
        print(round(vc, digits))
      }
    } else {
      ### Ordinal biomarker: fit_m is an ordinal::clmm object (probit
      ### cumulative link mixed model). Its fixed effects (fit_m$beta) omit
      ### an intercept by construction -- absorbed into the cumulative
      ### thresholds (fit_m$alpha) instead -- so thresholds are reported
      ### alongside, not folded into the same coefficient table.
      fe   <- fit_m$beta
      se   <- sqrt(diag(stats::vcov(fit_m))[names(fe)])
      zval <- fe / se
      pval <- 2 * stats::pnorm(abs(zval), lower.tail = FALSE)
      tab_fe <- cbind(Value = fe, SE = se, z = zval, "p-value" = pval)
      stats::printCoefmat(tab_fe,
                   digits       = digits,
                   P.values     = TRUE,
                   has.Pvalue   = TRUE,
                   signif.stars = getOption("show.signif.stars"),
                   cs.ind       = 1:2,
                   tst.ind      = 3)

      cat("\n  Cumulative thresholds (probit link):\n")
      print(round(fit_m$alpha, digits))

      cat("\n")
      cat(sprintf("  n (subjects) = %d,  N (observations) = %d\n",
                  unname(fit_m$dims$nlev.re[1]), fit_m$dims$nobs))
      cat(sprintf("  Log-likelihood: %.2f\n", stats::logLik(fit_m)[1]))
      cat(sprintf("  AIC: %.2f,  BIC: %.2f\n", stats::AIC(fit_m), stats::BIC(fit_m)))

      if (extended) {
        vc <- nlme::VarCorr(fit_m)[[1]]
        cat("\n  Random-effects variance-covariance (subject level):\n")
        print(round(vc, digits))
      }
    }
    cat("\n")
  }

  cat(sep_line, "\n", sep = "")
  cat(" Multivariate Random-Effects Covariance Matrix (D)\n")
  cat(dash_line, "\n", sep = "")
  print(round(Sigma_fit, digits))

  if (extended) {
    cat("\n  Correlations:\n")
    ### cov2cor(): diag() of a single variance would build an identity
    ### matrix of that size, which failed for one random intercept
    D <- as.matrix(Sigma_fit)
    corr_mat <- stats::cov2cor(D)
    dimnames(corr_mat) <- dimnames(D)
    print(round(corr_mat, digits))
  }

  ### a sub-model sharing the survival sub-model's frailty (longitudinalSub(frailty = ))
  link <- x$frailty_link
  if (!is.null(link)) {
    cat(dash_line, "\n", sep = "")
    cat(sprintf(" Shares the survival sub-model's gamma frailty, frailty(%s) with variance %.4g,\n",
                link$group, link$theta))
    cat(sprintf(" through `%s` (expected log frailty given all of the patient's episodes):\n", link$variable))
    used <- link$coefficients != 0
    cat(sprintf("  coefficient: %s\n", paste(sprintf("%s %.4g", names(link$coefficients)[used],
                                                       link$coefficients[used]), collapse = ", ")))
    cat(sprintf("  random-intercept variance corrected for the score's error (mean variance %.4g)%s\n",
                link$mean_variance,
                switch(link$correction, exact = "",
                       "correlations kept" = ";\n  its correlations with the other random effects kept", "")))
  }

  cat(sep_line, "\n\n", sep = "")
}


#' Print method for \code{longitudinalSub.BJM} objects
#'
#' Automatically called when you type \code{long_fit_all} at the console.
#'
#' @param x A \code{longitudinalSub.BJM} object returned by \code{\link{longitudinalSub}}.
#' @param digits Number of significant digits. Default is 4.
#' @param ... Additional arguments (currently unused).
#' @return Invisibly returns \code{x}.
#' @keywords internal
#' @export
print.longitudinalSub.BJM <- function(x, digits = 4, ...) {
  .format_longitudinalSub(x, digits = digits, extended = FALSE)
  invisible(x)
}


#' Summary method for \code{longitudinalSub.BJM} objects
#'
#' Like \code{print} but adds per-outcome random-effects variance components
#' and the full correlation matrix of D. For the longitudinal sub-model of a
#' \code{\link{fitBJM}} fit by exact EM, the per-outcome variance components
#' are left out: the mixed models still hold the starting fit's, while D
#' (\code{Sigma_fit}) is the EM's.
#'
#' @param object A \code{longitudinalSub.BJM} object.
#' @param digits Number of significant digits. Default is 4.
#' @param ... Additional arguments (currently unused).
#' @return Invisibly returns a list of per-outcome \code{summary.lme} objects.
#'   For a fit by exact EM their fixed effects are the EM's, but their
#'   log-likelihood, residuals and random effects are the starting fit's
#'   (the EM fit's residuals and random effects are in \code{em_diagnostics}
#'   and drawn by \code{plot()}).
#' @keywords internal
#' @export
summary.longitudinalSub.BJM <- function(object, digits = 4, ...) {
  .format_longitudinalSub(object, digits = digits, extended = TRUE)
  out <- lapply(object$lfit, summary)
  class(out) <- "summary.longitudinalSub.BJM"
  invisible(out)
}


# -- Internal convenience wrapper: prints both sub-model fits together (not
# exported; long_fit_all and survival_fit_all already auto-print themselves
# via print.longitudinalSub.BJM/print.survivalSub.BJM, so this saves callers
# who have both objects on hand one line -- not a distinct public capability) --
printBJM <- function(long_fit_all, survival_fit_all, digits = 4) {
  cat("\n")
  cat("Backward Joint Model (BJM) - Model Summary\n")
  print.longitudinalSub.BJM(long_fit_all,  digits = digits)
  print.survivalSub.BJM(survival_fit_all,  digits = digits)
  invisible(list(long_fit_all = long_fit_all,
                 survival_fit_all = survival_fit_all))
}


# -- Internal formatting helper for predictRisk (not exported) ------------
.format_predictRisk <- function(x, digits = 4,
                                      prediction_time = NULL,
                                      horizon = NULL,
                                      subject_ids = NULL,
                                      extended = FALSE) {

  sep_line  <- paste(rep("=", 65), collapse = "")
  dash_line <- paste(rep("-", 65), collapse = "")

  risk0  <- x$risk_prob_1
  risk1  <- x$risk_prob_2
  has_cr <- !is.null(risk1)
  n_subj <- length(risk0)
  ids    <- if (!is.null(subject_ids)) as.character(subject_ids) else
            if (!is.null(names(risk0))) names(risk0) else
              paste0("S", seq_len(n_subj))

  cat("\n", sep_line, "\n", sep = "")
  cat(" Dynamic Prediction - Event Risk\n")
  cat(dash_line, "\n", sep = "")
  if (!is.null(prediction_time))
    cat(sprintf("  Prediction time   : %g\n", prediction_time))
  if (!is.null(horizon))
    cat(sprintf("  Prediction horizon: %g\n", horizon))
  if (!is.null(prediction_time) && !is.null(horizon))
    cat(sprintf("  Risk window       : (%g, %g]\n",
                prediction_time, prediction_time + horizon))
  cat(sprintf("  Competing risks   : %s\n", ifelse(has_cr, "Yes", "No")))
  cat(sprintf("  Subjects          : %d\n", n_subj))
  cat(dash_line, "\n\n", sep = "")

  if (!has_cr) {
    tab <- data.frame(Subject   = ids,
                      Risk_Prob = round(risk0, digits),
                      stringsAsFactors = FALSE)
    colnames(tab) <- c("Subject", "Risk Prob")
    if (!is.null(x$prob_undetected_1)) {
      # interval-censored fit: see predictRisk()'s Value section
      tab[["Already, undetected"]] <- round(x$prob_undetected_1, digits)
    }
    print(tab, row.names = FALSE, right = TRUE)
    if (!is.null(x$prob_undetected_1)) {
      cat("\n  Interval-censored: risks condition on being event-free at each subject's\n",
          " last visit; 'Already, undetected' is the probability the event happened\n",
          " between that visit and the prediction time.\n", sep = "")
    }
  } else {
    tab <- data.frame(Subject = ids,
                      Risk0   = round(risk0, digits),
                      Risk1   = round(risk1, digits),
                      Total   = round(risk0 + risk1, digits),
                      stringsAsFactors = FALSE)
    colnames(tab) <- c("Subject", "Cause 1 Risk", "Cause 2 Risk", "Total Risk")
    if (!is.null(x$prob_undetected_1)) {
      tab[["Cause 1 undetected"]] <- round(x$prob_undetected_1, digits)
      tab[["Cause 2 undetected"]] <- round(x$prob_undetected_2, digits)
    }
    print(tab, row.names = FALSE, right = TRUE)
    if (!is.null(x$prob_undetected_1)) {
      cat("\n  Interval-censored: risks condition on being event-free at each subject's\n",
          " last visit; 'undetected' is the probability that event happened between\n",
          " that visit and the prediction time.\n", sep = "")
    }
  }

  if (extended) {
    cat("\n")
    cat(dash_line, "\n", sep = "")
    cat(" Summary Statistics\n")
    cat(dash_line, "\n", sep = "")
    if (!has_cr) {
      cat(sprintf("  Mean : %.4f\n", mean(risk0, na.rm = TRUE)))
      cat(sprintf("  SD   : %s\n", format_sd(risk0)))
      cat(sprintf("  Min / Max : %.4f / %.4f\n",
                  min(risk0, na.rm = TRUE), max(risk0, na.rm = TRUE)))
    } else {
      cat(sprintf("  Mean (Cause 1 / Cause 2 / Total): %.4f / %.4f / %.4f\n",
                  mean(risk0, na.rm = TRUE),
                  mean(risk1, na.rm = TRUE),
                  mean(risk0 + risk1, na.rm = TRUE)))
      cat(sprintf("  SD   (Cause 1 / Cause 2 / Total): %s / %s / %s\n",
                  format_sd(risk0), format_sd(risk1), format_sd(risk0 + risk1)))
    }
  }

  cat("\n", sep_line, "\n\n", sep = "")
}


#' Print method for \code{predictRisk.BJM} objects
#'
#' Automatically called when you type the result of \code{predictRisk()}
#' at the console.
#'
#' @param x A \code{predictRisk.BJM} object.
#' @param prediction_time Landmark time (for display). Default \code{NULL}.
#' @param horizon Prediction horizon (for display). Default \code{NULL}.
#' @param subject_ids Optional subject ID labels.
#' @param digits Decimal places. Default 4.
#' @param ... Additional arguments (currently unused).
#' @return Invisibly returns \code{x}.
#' @keywords internal
#' @export
print.predictRisk.BJM <- function(x, prediction_time = NULL,
                                        horizon = NULL,
                                        subject_ids = NULL,
                                        digits = 4, ...) {
  .format_predictRisk(x, digits = digits,
                             prediction_time = prediction_time,
                             horizon = horizon,
                             subject_ids = subject_ids,
                             extended = FALSE)
  invisible(x)
}


#' Summary method for \code{predictRisk.BJM} objects
#'
#' Like \code{print} but also shows mean, SD, and range of predicted risks.
#'
#' @param object A \code{predictRisk.BJM} object.
#' @param prediction_time Landmark time (for display). Default \code{NULL}.
#' @param horizon Prediction horizon (for display). Default \code{NULL}.
#' @param subject_ids Optional subject ID labels.
#' @param digits Decimal places. Default 4.
#' @param ... Additional arguments (currently unused).
#' @return Invisibly returns \code{object}.
#' @keywords internal
#' @export
summary.predictRisk.BJM <- function(object, prediction_time = NULL,
                                          horizon = NULL,
                                          subject_ids = NULL,
                                          digits = 4, ...) {
  .format_predictRisk(object, digits = digits,
                             prediction_time = prediction_time,
                             horizon = horizon,
                             subject_ids = subject_ids,
                             extended = TRUE)
  invisible(object)
}


# -- Internal formatting helper for predictLongitudinal (not exported) ----------
.format_predictLongitudinal <- function(x, digits = 4,
                                        bio_i = NULL,
                                        long_fit_all = NULL,
                                        prediction_time = NULL,
                                        horizon = NULL,
                                        subject_ids = NULL,
                                        extended = FALSE) {

  sep_line  <- paste(rep("=", 65), collapse = "")
  dash_line <- paste(rep("-", 65), collapse = "")

  Y_predict <- x$Y_predict
  Y_density <- x$Y_density
  Y_all     <- x$Y_all
  n_subj    <- length(Y_predict)
  ids       <- if (!is.null(subject_ids)) as.character(subject_ids) else
               if (!is.null(names(Y_predict))) names(Y_predict) else
                 paste0("S", seq_len(n_subj))

  bio_name <- if (!is.null(bio_i) && !is.null(long_fit_all)) {
    tryCatch(as.character(formula(long_fit_all$long_sub_fixed[[bio_i]])[[2]]),
             error = function(e) paste0("Biomarker ", bio_i))
  } else if (!is.null(bio_i)) {
    paste0("Biomarker ", bio_i)
  } else "Biomarker"

  cat("\n", sep_line, "\n", sep = "")
  cat(sprintf(" Dynamic Prediction - Future %s\n", bio_name))
  cat(dash_line, "\n", sep = "")
  if (!is.null(prediction_time))
    cat(sprintf("  Prediction time   : %g\n", prediction_time))
  if (!is.null(horizon))
    cat(sprintf("  Prediction horizon: %g\n", horizon))
  if (!is.null(prediction_time) && !is.null(horizon))
    cat(sprintf("  Predicted at      : t = %g\n", prediction_time + horizon))
  ### an ordinal biomarker: its "grid" is the categories, and the density
  ### their probabilities, so a mean or SD of the category codes means
  ### nothing -- the probability of each category is shown instead
  category_labels <- attr(Y_all, "category_labels")
  if (!is.null(category_labels)) {
    cat(sprintf("  Categories        : %d\n", length(category_labels)))
    cat(sprintf("  Subjects          : %d\n", n_subj))
    cat(dash_line, "\n\n", sep = "")
    probs <- sweep(Y_density, 2, pmax(colSums(Y_density), 1e-300), "/")
    tab <- data.frame(Subject = ids, t(round(probs, digits)),
                      Most.likely = category_labels[Y_predict],
                      check.names = FALSE, stringsAsFactors = FALSE)
    names(tab)[1 + seq_along(category_labels)] <- paste0("P(", category_labels, ")")
    print(tab, row.names = FALSE, right = TRUE)
    cat("\n  P(.) = predicted probability of each category; Most.likely = its mode.\n")
    if (extended) {
      cat("\n", dash_line, "\n", sep = "")
      cat(" Mean predicted probabilities (across subjects)\n")
      cat(dash_line, "\n", sep = "")
      print(stats::setNames(round(rowMeans(probs), digits), category_labels))
    }
    cat("\n", sep_line, "\n\n", sep = "")
    return(invisible(NULL))
  }
  cat(sprintf("  Y grid range      : [%.4g, %.4g]  (%d points)\n",
              min(Y_all), max(Y_all), length(Y_all)))
  cat(sprintf("  Subjects          : %d\n", n_subj))
  cat(dash_line, "\n\n", sep = "")

  get_stats <- function(i) {
    dens <- Y_density[, i]
    w    <- dens / (sum(dens) + 1e-300)
    E_Y  <- sum(w * Y_all)
    SD_Y <- sqrt(max(sum(w * Y_all^2) - E_Y^2, 0))
    cw   <- cumsum(w)
    lo   <- Y_all[which(cw >= 0.025)[1]]
    hi   <- Y_all[which(cw >= 0.975)[1]]
    c(Mean = E_Y, SD = SD_Y, Lower = lo, Upper = hi)
  }

  stats_mat <- t(sapply(seq_len(n_subj), get_stats))

  tab <- data.frame(
    Subject = ids,
    MAP     = round(Y_predict,              digits),
    Mean    = round(stats_mat[, "Mean"],    digits),
    SD      = round(stats_mat[, "SD"],      digits),
    L95     = round(stats_mat[, "Lower"],   digits),
    U95     = round(stats_mat[, "Upper"],   digits),
    stringsAsFactors = FALSE
  )
  colnames(tab) <- c("Subject",
                     sprintf("MAP(%s)", bio_name),
                     "Post.Mean", "Post.SD", "2.5%", "97.5%")
  print(tab, row.names = FALSE, right = TRUE)

  cat(sprintf("\n  MAP = mode of the predictive density (Maximum A Posteriori)\n"))
  cat(sprintf("  Posterior summaries from density grid of %d points.\n",
              length(Y_all)))

  if (extended) {
    cat("\n")
    cat(dash_line, "\n", sep = "")
    cat(" Predictive Distribution Summary (across subjects)\n")
    cat(dash_line, "\n", sep = "")
    cat(sprintf("  MAP       - Mean (SD): %.4f (%s),  Range: [%.4f, %.4f]\n",
                mean(Y_predict, na.rm = TRUE), format_sd(Y_predict),
                min(Y_predict,  na.rm = TRUE), max(Y_predict, na.rm = TRUE)))
    cat(sprintf("  Post.Mean - Mean (SD): %.4f (%s)\n",
                mean(stats_mat[, "Mean"]), format_sd(stats_mat[, "Mean"])))
    cat(sprintf("  Post.SD   - Mean (SD): %.4f (%s)\n",
                mean(stats_mat[, "SD"]),   format_sd(stats_mat[, "SD"])))
    cat(sprintf("  95%% CI width - Mean: %.4f\n",
                mean(stats_mat[, "Upper"] - stats_mat[, "Lower"])))
  }

  cat("\n", sep_line, "\n\n", sep = "")
}


#' Print method for \code{predictLongitudinal.BJM} objects
#'
#' Automatically called when you type the result of
#' \code{\link{predictLongitudinal}()} (with a single \code{bio_i}) at the
#' console.
#'
#' @param x A \code{predictLongitudinal.BJM} object.
#' @param bio_i Biomarker index (for label lookup). Default \code{NULL}.
#' @param long_fit_all \code{longitudinalSub.BJM} object for name lookup.
#' @param prediction_time Landmark time (for display). Default \code{NULL}.
#' @param horizon Prediction horizon (for display). Default \code{NULL}.
#' @param subject_ids Optional subject ID labels.
#' @param digits Decimal places. Default 4.
#' @param ... Additional arguments (currently unused).
#' @return Invisibly returns \code{x}.
#' @keywords internal
#' @export
print.predictLongitudinal.BJM <- function(x, bio_i = NULL,
                                          long_fit_all = NULL,
                                          prediction_time = NULL,
                                          horizon = NULL,
                                          subject_ids = NULL,
                                          digits = 4, ...) {
  .format_predictLongitudinal(x, digits = digits,
                              bio_i = bio_i,
                              long_fit_all = long_fit_all,
                              prediction_time = prediction_time,
                              horizon = horizon,
                              subject_ids = subject_ids,
                              extended = FALSE)
  invisible(x)
}


#' Summary method for \code{predictLongitudinal.BJM} objects
#'
#' Like \code{print} but also shows distribution-level summaries across subjects.
#'
#' @param object A \code{predictLongitudinal.BJM} object.
#' @param bio_i Biomarker index (for label lookup). Default \code{NULL}.
#' @param long_fit_all \code{longitudinalSub.BJM} object for name lookup.
#' @param prediction_time Landmark time (for display). Default \code{NULL}.
#' @param horizon Prediction horizon (for display). Default \code{NULL}.
#' @param subject_ids Optional subject ID labels.
#' @param digits Decimal places. Default 4.
#' @param ... Additional arguments (currently unused).
#' @return Invisibly returns \code{object}.
#' @keywords internal
#' @export
summary.predictLongitudinal.BJM <- function(object, bio_i = NULL,
                                            long_fit_all = NULL,
                                            prediction_time = NULL,
                                            horizon = NULL,
                                            subject_ids = NULL,
                                            digits = 4, ...) {
  .format_predictLongitudinal(object, digits = digits,
                              bio_i = bio_i,
                              long_fit_all = long_fit_all,
                              prediction_time = prediction_time,
                              horizon = horizon,
                              subject_ids = subject_ids,
                              extended = TRUE)
  invisible(object)
}


#' Print method for \code{predictLongitudinalAll.BJM} objects
#'
#' Called when you print the result of \code{\link{predictLongitudinal}()}
#' with several biomarkers (\code{bio_i} naming more than one, or
#' \code{NULL}): prints each biomarker's prediction in turn, under its name.
#'
#' @param x A \code{predictLongitudinalAll.BJM} object.
#' @param ... Passed to \code{print.predictLongitudinal.BJM()}.
#' @return Invisibly returns \code{x}.
#' @keywords internal
#' @export
print.predictLongitudinalAll.BJM <- function(x, ...) {
  for (k in seq_along(x)) {
    cat(sprintf("\n[%s]", names(x)[k]))
    print(x[[k]], ...)
  }
  invisible(x)
}

# SD across subjects for the summary() methods: "-" when it is undefined
# (a single subject) instead of printing NA
format_sd <- function(x) {
  out <- stats::sd(x, na.rm = TRUE)
  if (is.na(out)) "-" else sprintf("%.4f", out)
}
