# The two-part model, fitBJM(long_sub_lts = ): beyond event_time_cap (tau)
# the biomarkers follow the long-term survivors' own sub-model,
# f(Y | T > tau). The EM is checked against the observed-data likelihood by
# brute force over the survival sub-model's Breslow jumps, and the
# predictions against brute-force integrals over the event time.

# Event times exponential; the biomarker depends on the event time up to 5
# (with cr, also on the event type) and follows another model beyond it.
sim_two_part <- function(n = 150, seed = 2, cens = TRUE, cr = FALSE) {
  set.seed(seed)
  x <- stats::rnorm(n)
  T <- stats::rexp(n, 0.12 * exp(0.4 * x))
  D <- stats::rbinom(n, 1, stats::plogis(-0.3 + 0.25 * pmin(T, 8) + 0.5 * x))
  C <- if (cens) stats::runif(n, 2, 12) else rep(Inf, n)
  obs <- pmin(T, C)
  status <- as.integer(T <= C)
  long <- do.call(rbind, lapply(seq_len(n), function(i) {
    v <- seq(0, obs[i], by = 0.5)
    v <- v[v < obs[i]]
    if (length(v) == 0) v <- 0
    mu <- if (T[i] <= 5) 2 + 0.2 * v + 0.5 * x[i] + (1.5 + 0.8 * cr * D[i]) * exp(-(T[i] - v) / 2) else
      1.5 + 0.05 * v + 0.3 * x[i]
    data.frame(id = i, year = v, x = x[i],
               y = mu + stats::rnorm(1, 0, 0.6) + stats::rnorm(1, 0, 0.15) * v + stats::rnorm(length(v), 0, 0.4))
  }))
  surv <- data.frame(id = seq_len(n), Tobs = obs, status = status, x = x)
  long$Tobs <- obs[long$id]
  long$status <- status[long$id]
  if (cr) {
    surv$D <- ifelse(status == 1, D, NA)
    long$D <- surv$D[long$id]
  }
  list(surv = surv, long = long)
}

two_part_main <- function(cr) {
  if (cr) y ~ year + x + I(exp(-(Tobs - year) / 2)) + D:I(exp(-(Tobs - year) / 2)) else
    y ~ year + x + I(exp(-(Tobs - year) / 2))
}

fit_two_part <- function(d, cr, tau = 5, ...) {
  fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x, two_part_main(cr), ~ year | id, "year",
         form_conditional_cr = if (cr) D ~ Tobs + x, event_time_cap = tau,
         long_sub_lts = y ~ year + x, ...)
}

two_part_par <- function(fit) {
  L <- fit$long_fit_all
  Lt <- L$lts
  list(bm = L$lfit[[1]]$coefficients$fixed, bl = Lt$lfit[[1]]$coefficients$fixed,
       g = if (!is.null(fit$survival_fit_all$glm_fit)) stats::coef(fit$survival_fit_all$glm_fit),
       Dm = unname(L$Sigma_fit), s2m = L$lfit[[1]]$sigma^2, Dl = unname(Lt$Sigma_fit), s2l = Lt$lfit[[1]]$sigma^2)
}

# log densities of y under several mean vectors (the columns of MU)
two_part_dens <- function(y, MU, Z, D, s2) {
  ch <- chol(Z %*% D %*% t(Z) + diag(s2, length(y)))
  R <- backsolve(ch, y - MU, transpose = TRUE)
  -0.5 * (length(y) * log(2 * pi) + 2 * sum(log(diag(ch))) + colSums(as.matrix(R)^2))
}

# the main sub-model's means of subject rows r at event times tt with types dd
two_part_mu <- function(r, tt, dd, b, cr) {
  e <- exp(-outer(-r$year, tt, "+") / 2)
  mu <- b[1] + b[2] * r$year + b[3] * r$x + b[4] * e
  if (cr) mu <- mu + b[5] * e * rep(dd, each = nrow(r))
  mu
}

# the observed-data log-likelihood, as a function of the parameters: a
# censored subject's event time runs over the Breslow jumps in (C, tau], and
# is beyond tau with probability S(tau) / S(C)
two_part_loglik <- function(fit, d, tau, cr) {
  sfa <- fit$survival_fit_all
  cbh <- BJM:::survival_cum_basehaz(sfa)
  cbh <- cbh[order(cbh$time), c("hazard", "time")]
  H <- function(t) BJM:::cumulative_baseline_at(cbh, t)
  jumps <- cbh$time[diff(c(0, cbh$hazard)) > 0]
  lp <- BJM:::survival_lp(sfa, d$surv)
  cr_cap <- min(tau, sfa$cr_time_cap)
  subj <- split(d$long, d$long$id)
  function(p) {
    log_pd <- function(dd, t, x) {
      eta <- p$g[1] + p$g[2] * pmin(t, cr_cap) + p$g[3] * x
      if (dd == 1) stats::plogis(eta, log.p = TRUE) else stats::plogis(-eta, log.p = TRUE)
    }
    total <- 0
    for (i in seq_len(nrow(d$surv))) {
      r <- subj[[as.character(d$surv$id[i])]]
      Z <- cbind(1, r$year)
      f_lts <- two_part_dens(r$y, matrix(p$bl[1] + p$bl[2] * r$year + p$bl[3] * r$x), Z, p$Dl, p$s2l)
      C <- d$surv$Tobs[i]
      xi <- d$surv$x[i]
      if (d$surv$status[i] == 1) {
        di <- if (cr) d$surv$D[i] else NA
        total <- total + (if (cr) log_pd(di, C, xi) else 0) +
          if (C <= tau) two_part_dens(r$y, two_part_mu(r, C, di, p$bm, cr), Z, p$Dm, p$s2m) else f_lts
        next
      }
      if (C >= tau) {
        total <- total + f_lts
        next
      }
      tk <- jumps[jumps > C & jumps <= tau]
      Sk <- exp(-(H(tk) - H(C)) * exp(lp[i]))
      pk <- c(1, Sk[-length(Sk)]) - Sk
      S_tau <- exp(-(H(tau) - H(C)) * exp(lp[i]))
      types <- if (cr) c(0, 1) else NA
      lw <- unlist(lapply(types, function(dd) {
        log(pk) + (if (cr) log_pd(dd, tk, xi) else 0) +
          two_part_dens(r$y, two_part_mu(r, tk, rep(dd, length(tk)), p$bm, cr), Z, p$Dm, p$s2m)
      }))
      lw <- c(lw, log(S_tau) + f_lts)
      mx <- max(lw)
      total <- total + mx + log(sum(exp(lw - mx)))
    }
    total
  }
}

# numerical gradient and Hessian of f at v
num_grad <- function(f, v, h = 1e-4) {
  vapply(seq_along(v), function(j) {
    e <- replace(numeric(length(v)), j, h)
    (f(v + e) - f(v - e)) / (2 * h)
  }, numeric(1))
}
num_hess <- function(f, v, h = 1e-4) {
  P <- length(v)
  out <- matrix(0, P, P)
  for (j in seq_len(P)) for (k in j:P) {
    ej <- replace(numeric(P), j, h)
    ek <- replace(numeric(P), k, h)
    out[j, k] <- out[k, j] <- (f(v + ej + ek) - f(v + ej - ek) - f(v - ej + ek) + f(v - ej - ek)) / (4 * h^2)
  }
  out
}

test_that("without censored subjects, the two-part fit is the two maximum-likelihood fits", {
  skip_on_cran()
  d <- sim_two_part(n = 150, seed = 1, cens = FALSE)
  tau <- 5
  fit <- fit_two_part(d, cr = FALSE)
  expect_true(fit$settings$converged)
  early <- d$surv$id[d$surv$Tobs <= tau]
  main <- longitudinalSub(list(d$long[d$long$id %in% early, ]), list(two_part_main(FALSE)), list(~ year | id))
  lts <- longitudinalSub(list(d$long[!d$long$id %in% early, ]), list(y ~ year + x), list(~ year | id))
  for (k in 1:2) {
    got <- if (k == 1) fit$long_fit_all else fit$long_fit_all$lts
    ref <- if (k == 1) main else lts
    expect_equal(got$lfit[[1]]$coefficients$fixed, ref$lfit[[1]]$coefficients$fixed, tolerance = 1e-5)
    expect_equal(unname(got$lfit[[1]]$sigma), ref$lfit[[1]]$sigma, tolerance = 1e-5)
    expect_equal(unname(got$Sigma_fit), unname(ref$Sigma_fit), tolerance = 1e-4)
    expect_equal(sqrt(diag(got$lfit[[1]]$varFix)), sqrt(diag(ref$lfit[[1]]$varFix)), tolerance = 1e-3)
  }
  expect_equal(fit$loglik, as.numeric(logLik(main$lfit[[1]])) + as.numeric(logLik(lts$lfit[[1]])),
               tolerance = 1e-7)
  expect_equal(unname(fit$lts_weight[as.character(d$surv$id)]), as.numeric(d$surv$Tobs > tau))
  expect_equal(fit$settings$two_part$n_known_lts, sum(d$surv$Tobs > tau))
  # 2 x (4 or 3 fixed effects, 1 error variance, 3 random-effects covariances)
  expect_equal(fit$n_parameters, 8 + 7)
})

for (cr in c(FALSE, TRUE)) {
  test_that(sprintf("the two-part EM maximizes the observed-data likelihood (competing risks: %s)", cr), {
    skip_on_cran()
    d <- sim_two_part(n = 150, seed = 2 + cr, cr = cr)
    tau <- 5
    fit <- fit_two_part(d, cr, n_grid = 1e5, tol = 1e-12)
    expect_true(fit$settings$converged)
    expect_true(all(diff(fit$trace) > -1e-7))
    ll <- two_part_loglik(fit, d, tau, cr)
    p <- two_part_par(fit)
    ll0 <- unname(ll(p))
    expect_equal(fit$loglik, ll0, tolerance = 1e-9)

    # the fixed effects (and the event-type model's) are at the maximum, and
    # their standard errors are those of the observed information
    nm <- length(p$bm)
    nl <- length(p$bl)
    ng <- length(p$g)
    f <- function(v) {
      q <- p
      q$bm[] <- v[seq_len(nm)]
      q$bl[] <- v[nm + seq_len(nl)]
      if (cr) q$g[] <- v[nm + nl + seq_len(ng)]
      ll(q)
    }
    v0 <- c(p$bm, p$bl, if (cr) p$g)
    expect_lt(max(abs(num_grad(f, v0))), 0.01)
    beta <- seq_len(nm + nl)
    f_beta <- function(v) f(replace(v0, beta, v))
    se_beta <- sqrt(diag(solve(-num_hess(f_beta, v0[beta]))))
    expect_equal(unname(c(sqrt(diag(fit$long_fit_all$lfit[[1]]$varFix)),
                          sqrt(diag(fit$long_fit_all$lts$lfit[[1]]$varFix)))), se_beta, tolerance = 1e-3)
    if (cr) {
      gam <- nm + nl + seq_len(ng)
      f_gam <- function(v) f(replace(v0, gam, v))
      se_gam <- sqrt(diag(solve(-num_hess(f_gam, v0[gam]))))
      expect_equal(unname(sqrt(diag(fit$survival_fit_all$glm_fit$refit_info$vcov))), se_gam, tolerance = 1e-3)
    }

    # and so are the variance components of both sub-models
    for (eps in c(-0.02, 0.02)) {
      expect_lt(ll(replace(p, "s2m", list(p$s2m * (1 + eps)))), ll0)
      expect_lt(ll(replace(p, "s2l", list(p$s2l * (1 + eps)))), ll0)
      expect_lt(ll(replace(p, "Dm", list(p$Dm + diag(c(eps * p$Dm[1, 1], 0))))), ll0)
      expect_lt(ll(replace(p, "Dl", list(p$Dl + diag(c(eps * p$Dl[1, 1], 0))))), ll0)
    }

    # each subject's probability of an event after tau: known for the events
    # and for those censored at or after tau
    w <- fit$lts_weight[as.character(d$surv$id)]
    known <- d$surv$status == 1 | d$surv$Tobs >= tau
    expect_equal(unname(w[known]), as.numeric(d$surv$Tobs[known] > tau | d$surv$status[known] == 0))
    # censored before tau: certain when no event time falls in (C, tau]
    early_cens <- d$surv$status == 0 & d$surv$Tobs < tau
    ev <- d$surv$Tobs[d$surv$status == 1]
    none <- vapply(d$surv$Tobs, function(C) !any(ev > C & ev <= tau), logical(1))
    expect_true(all(w[early_cens & !none] > 0 & w[early_cens & !none] < 1))
    expect_equal(unname(w[early_cens & none]), rep(1, sum(early_cens & none)))
    expect_equal(fit$settings$two_part$expected_lts_censored, sum(w[early_cens]))
    post <- fit$posterior
    expect_equal(as.vector(tapply(post$weight, post$id, sum)), rep(1, sum(d$surv$status == 0)), tolerance = 1e-8)
    lts_post <- tapply(post$weight * post$lts, post$id, sum)
    expect_equal(as.vector(lts_post), unname(w[names(lts_post)]), tolerance = 1e-10)
    expect_true(all(post$t[!post$lts] <= tau))
    expect_true(all(is.na(post$d[post$lts])))
  })
}

test_that("two-part predictions use the long-term survivors' sub-model beyond tau", {
  skip_on_cran()
  tau <- 5
  s <- 2
  for (cr in c(FALSE, TRUE)) {
    d <- sim_two_part(n = 150, seed = 2 + cr, cr = cr)
    fit <- fit_two_part(d, cr)
    p <- two_part_par(fit)
    sfa <- fit$survival_fit_all
    cbh <- BJM:::survival_cum_basehaz(sfa)
    cbh <- cbh[order(cbh$time), c("hazard", "time")]
    cr_cap <- min(tau, sfa$cr_time_cap)
    pts <- d$surv$id[d$surv$Tobs > s][1:5]
    hist <- d$long[d$long$id %in% pts & d$long$year <= s, c("id", "year", "x", "y")]
    risk <- predict(fit, newdata = hist, prediction_time = s, horizon = 2, bandcount1 = 200, bandcount2 = 400)
    # by brute force: the event time over a fine grid on (s, tau], then
    # beyond tau with the long-term survivors' density
    edges <- seq(s, tau, length.out = 4001)
    mids <- (edges[-1] + edges[-length(edges)]) / 2
    for (j in seq_along(pts)) {
      r <- hist[hist$id == pts[j], ]
      Z <- cbind(1, r$year)
      lp <- BJM:::survival_lp(sfa, d$surv[d$surv$id == pts[j], ])
      S <- function(t) exp(-BJM:::cumulative_baseline_at(cbh, t) * exp(lp))
      mass <- -diff(S(edges))
      types <- if (cr) c(0, 1) else 0
      num <- vapply(types, function(dd) {
        pd <- if (cr) stats::plogis((2 * dd - 1) * (p$g[1] + p$g[2] * pmin(mids, cr_cap) + p$g[3] * r$x[1])) else 1
        exp(two_part_dens(r$y, two_part_mu(r, mids, rep(dd, length(mids)), p$bm, cr), Z, p$Dm, p$s2m)) * pd * mass
      }, numeric(length(mids)))
      f_lts <- exp(two_part_dens(r$y, matrix(p$bl[1] + p$bl[2] * r$year + p$bl[3] * r$x), Z, p$Dl, p$s2l))
      brute <- colSums(num[mids <= s + 2, , drop = FALSE]) / (sum(num) + f_lts * S(tau))
      pkg <- c(risk$risk_prob_1[j], if (cr) risk$risk_prob_2[j])
      expect_lt(max(abs(pkg - brute)), 5e-4)
    }
    # a window beyond tau is refused
    expect_error(predict(fit, newdata = hist, prediction_time = s, horizon = 4), "beyond event_time_cap")
  }

  # the predicted density of the biomarker at s + 1, given survival to it
  d <- sim_two_part(n = 150, seed = 2)
  fit <- fit_two_part(d, cr = FALSE)
  p <- two_part_par(fit)
  sfa <- fit$survival_fit_all
  cbh <- BJM:::survival_cum_basehaz(sfa)
  cbh <- cbh[order(cbh$time), c("hazard", "time")]
  pt <- d$surv$id[d$surv$Tobs > s][2]
  r <- d$long[d$long$id == pt & d$long$year <= s, c("id", "year", "x", "y")]
  pl <- predict(fit, newdata = r, prediction_time = s, horizon = 1, type = "longitudinal", bio_i = 1,
                bandcount2 = 50, bandcount3 = 60)
  lp <- BJM:::survival_lp(sfa, d$surv[d$surv$id == pt, ])
  S <- function(t) exp(-BJM:::cumulative_baseline_at(cbh, t) * exp(lp))
  edges <- seq(s + 1, tau, length.out = 3001)
  mids <- (edges[-1] + edges[-length(edges)]) / 2
  mass <- -diff(S(edges))
  log_joint <- function(rr, y) {
    Z <- cbind(1, rr$year)
    fm <- two_part_dens(y, two_part_mu(rr, mids, NA, p$bm, FALSE), Z, p$Dm, p$s2m)
    fl <- two_part_dens(y, matrix(p$bl[1] + p$bl[2] * rr$year + p$bl[3] * rr$x), Z, p$Dl, p$s2l)
    log(sum(exp(fm) * mass) + exp(fl) * S(tau))
  }
  r2 <- rbind(r, transform(r[nrow(r), ], year = s + 1))
  brute <- exp(vapply(pl$Y_all, function(y_new) log_joint(r2, c(r$y, y_new)), numeric(1)) - log_joint(r, r$y))
  expect_equal(unname(pl$Y_density[, 1]), brute, tolerance = 1e-3)
})

test_that("functions without two-part support refuse a two-part fit", {
  skip_on_cran()
  d <- sim_two_part(n = 150, seed = 2)
  fit <- fit_two_part(d, cr = FALSE)
  hist <- d$long[d$long$id %in% 1:3 & d$long$year <= 2, c("id", "year", "x", "y")]
  for (type in c("event_time_distribution", "recurrent_count")) {
    expect_error(predict(fit, newdata = hist, prediction_time = 2, horizon = 1, type = type),
                 sprintf("^predict\\(type = \"%s\"\\) does not support a two-part fit .*type = \"risk\" or \"longitudinal\" does", type))
  }
  expect_error(simulateTrajectory(hist, fit, prediction_time = 2, times = 3), "does not support a two-part fit")
  expect_error(observedLongLogLik(fit, d$surv, d$long, "year"), "does not support a two-part fit")
  printed <- capture.output(print(fit))
  expect_true(any(grepl("Two-part model", printed)))
  expect_true(any(grepl("Long-term survivors' sub-model", printed)))
})

test_that("fitBJM checks the two-part arguments", {
  d <- sim_two_part(n = 60, seed = 4)
  fit <- function(...) {
    fitBJM(d$surv, d$long, Surv(Tobs, status) ~ x, two_part_main(FALSE), ~ year | id, "year", ...)
  }
  expect_error(fit(long_sub_lts = y ~ year + x), "needs `event_time_cap`")
  expect_error(fit(event_time_cap = Inf, long_sub_lts = y ~ year + x), "needs `event_time_cap`")
  expect_error(fit(event_time_cap = 5, long_sub_lts = y ~ year + x, method = "sem"), "needs method = \"em\"")
  expect_error(fit(event_time_cap = 5, long_sub_lts = y ~ year + Tobs), "cannot depend on the event time")
  expect_error(fit(event_time_cap = 5, long_sub_lts = x ~ year), "must have the response")
  expect_error(fit(event_time_cap = 5, long_sub_lts = y ~ year, long_sub_lts_random = ~ 1 | x),
               "must group by `id`")
  expect_error(fit(event_time_cap = 5, long_sub_lts_random = ~ 1 | id), "give long_sub_lts too")
  expect_error(fit(event_time_cap = 100, long_sub_lts = y ~ year + x), "No subject is known to be event-free")
})

test_that("a patient without one biomarker gets the two-part risk of the model of the others", {
  skip_on_cran()
  old <- options(BJM.check_complete_case = FALSE)
  on.exit(options(old))
  data(pbc3, envir = environment())
  ds <- pbc3[!duplicated(pbc3$id), ]
  fit <- fitBJM(ds, pbc3, Surv(years, status3) ~ age + sex,
                long_sub_fixed = list(serBilir ~ year + age + sex + I(exp(-years / 5)) + I(exp(-years / 5)):year,
                                      albumin ~ year + age + sex + I(exp(-years / 5))),
                long_sub_random = list(~ year | id, ~ year | id), time_variable = "year", event_time_cap = 6,
                long_sub_lts = list(serBilir ~ year + age + sex, albumin ~ year + age + sex))
  # biomarker k's part of both sub-models: its fits and blocks of Sigma_fit
  submodel <- function(lf, k) {
    out <- lf
    for (field in c("lfit", "long_sub_fixed", "long_sub_random", "xlevels")) {
      if (!is.null(lf[[field]])) out[[field]] <- lf[[field]][k]
    }
    q <- vapply(lf$long_sub_random, function(f)
      ncol(model.matrix(nlme::splitFormula(f, "|")[[1]], data.frame(year = 1))), numeric(1))
    idx <- unlist(split(seq_len(sum(q)), rep(seq_along(q), q))[k])
    out$Sigma_fit <- lf$Sigma_fit[idx, idx, drop = FALSE]
    if (!is.null(lf[["lts"]])) out$lts <- submodel(lf[["lts"]], k)
    out
  }
  p6 <- pbc3[pbc3$id == 6 & pbc3$year <= 3, c("id", "year", "age", "sex", "serBilir", "albumin")]
  p6$years <- NA_real_
  risk <- function(d, lf) {
    predictRisk(d, lf, fit$survival_fit_all, 3, 2, "year", list(), list(), 10, 20)$risk_prob_1
  }
  expect_equal(risk(transform(p6, albumin = NA_real_), fit$long_fit_all), risk(p6, submodel(fit$long_fit_all, 1)),
               tolerance = 1e-12)
  expect_equal(risk(transform(p6, serBilir = NA_real_), fit$long_fit_all), risk(p6, submodel(fit$long_fit_all, 2)),
               tolerance = 1e-12)
  # and the unmeasured biomarker is predicted from the other
  pl <- predict(fit, newdata = transform(p6, albumin = NA_real_), prediction_time = 3, horizon = 2,
                type = "longitudinal", bio_i = 2, bandcount2 = 20, bandcount3 = 30)
  expect_true(all(is.finite(pl$Y_density)) && is.finite(pl$Y_predict))
})
