# A longitudinal sub-model that shares the survival sub-model's gamma
# frailty (longitudinalSub(frailty = )), and predictRisk() /
# predictRecurrentCount() integrating over it.

make_link_fixture <- function(n = 200, seed = 31) {
  set.seed(seed)
  ev <- list(); lab <- list()
  for (id in seq_len(n)) {
    age <- rnorm(1, 70, 8); age_c <- (age - 70) / 10
    z <- rgamma(1, shape = 2, rate = 2)                      # frailty: mean 1, variance 0.5
    s <- 0; k <- 0; follow_up <- runif(1, 4, 8)
    repeat {
      k <- k + 1
      G <- (-log(runif(1)) / (0.4 * z * exp(0.3 * age_c + 0.2 * (k - 1))))^(1 / 1.2)
      tv <- c(s, s + 0.4 * (1:8)); tv <- tv[tv < min(s + G, follow_up)]
      tie <- tv - s
      ### the biomarker depends on the frailty, not only on the episode's length
      y <- rnorm(length(tv), 5 + 0.6 * log(z) + rnorm(1, 0, 0.4) + 0.4 * G - 0.5 * G * tie, 0.4)
      lab[[length(lab) + 1]] <- data.frame(id = id, t = tv, bio = y, age = age)
      if (s + G > follow_up) {
        ev[[length(ev) + 1]] <- data.frame(id = id, time = follow_up, status = 0L, age = age)
        break
      }
      type <- rbinom(1, 1, plogis(-2.5 + 0.4 * G))           # 1 = death
      ev[[length(ev) + 1]] <- data.frame(id = id, time = s + G, status = if (type == 1) 2L else 1L, age = age)
      if (type == 1 || k >= 6) break
      s <- s + G
    }
  }
  ev <- do.call(rbind, ev); lab <- do.call(rbind, lab)
  b <- suppressMessages(buildRecurrentEpisodes(ev, lab, time_variable_long = "t"))
  surv_fit <- suppressWarnings(survivalSub(b$episode_data, Surv(gap, event_any) ~ age + episode + frailty(id),
                                           event_type ~ gap + age + episode))
  long_data <- b$long_data[b$long_data$event_any == 1, ]
  long_fit <- longitudinalSub(long_data, bio ~ time_in_episode + age + gap + gap:time_in_episode + frailty_score,
                              ~ time_in_episode | episode_id, frailty = surv_fit)
  ### three new patients in their 3rd episode, 0.2 after its start, with two
  ### measurements: 901 and 902 differ in their history, 902 and 903 in
  ### their biomarker
  open <- data.frame(id = rep(c(901, 902, 903), each = 2), episode = 3,
                     episode_id = factor(rep(c("901:3", "902:3", "903:3"), each = 2)),
                     time_in_episode = c(0, 0.2), bio = c(5.3, 5.2, 5.3, 5.2, 6.1, 6.0), age = 70,
                     gap = NA_real_, event_any = 0L, event_type = NA_integer_)
  history <- data.frame(id = rep(c(901, 902, 903), each = 2), gap = c(0.2, 0.3, 4, 5, 4, 5), event_any = 1L,
                        event_type = 0L, age = 70, episode = c(1, 2, 1, 2, 1, 2))
  list(episodes = b$episode_data, long_data = long_data, surv_fit = surv_fit, long_fit = long_fit,
       open = open, history = history, surv_history = updateFrailty(surv_fit, history))
}

lk <- make_link_fixture()

risk_args <- list(prediction_time = 0.2, horizon = 1, time_variable = "time_in_episode",
                  survival_variable_all = list(), survival_trans_function = list())

test_that("survivalSub() keeps each training patient's frailty given all of their episodes", {
  fit <- lk$surv_fit
  tr <- fit$frailty$training
  ed <- lk$episodes
  expect_equal(nrow(tr), length(unique(ed$id)))
  ### the gamma posterior given all of the episodes it was fit on, as updateFrailty() computes it
  post <- suppressWarnings(updateFrailty(fit, ed))$frailty$posterior
  expect_equal(tr, post)
  theta <- fit$frailty$theta
  h <- exp(survival_lp(fit, ed)) * cumulative_baseline_at(survival_cum_basehaz(fit), ed$gap)
  expect_equal(tr$shape, as.vector(1 / theta + tapply(ed$event_any, ed$id, sum)[as.character(tr$group)]))
  expect_equal(tr$rate, as.vector(1 / theta + tapply(h, ed$id, sum)[as.character(tr$group)]), tolerance = 1e-10)
  ### coxph()'s fitted frailties are their log posterior means
  expect_equal(log(tr$mean), unname(fit$coxph_fit$frail), tolerance = 1e-3)
})

test_that("longitudinalSub(frailty = ) fits the expected log frailty and corrects the random intercept", {
  fit <- lk$long_fit
  link <- fit$frailty_link
  tr <- lk$surv_fit$frailty$training
  expect_equal(link$variable, "frailty_score")
  expect_equal(link$group, "id")
  expect_equal(link$theta, lk$surv_fit$frailty$theta)
  ### the covariate is psi(shape) - log(rate) of the patient's frailty given all of their episodes
  lme_data <- fit$lfit[[1]]$data
  m <- match(lme_data$id, tr$group)
  expect_equal(lme_data$frailty_score, digamma(tr$shape[m]) - log(tr$rate[m]))
  beta <- nlme::fixef(fit$lfit[[1]])[["frailty_score"]]
  expect_equal(unname(link$coefficients), beta)
  expect_gt(beta, 0.2)                                    # truth 0.6
  ### the random intercept's variance, less beta^2 times the mean variance of the score's error over episodes
  first <- !duplicated(lme_data$episode_id)
  v <- mean(trigamma(tr$shape[m[first]]))
  expect_equal(link$mean_variance, v)
  S0 <- link$Sigma_uncorrected
  expect_equal(fit$Sigma_fit[1, 1], S0[1, 1] - beta^2 * v, tolerance = 1e-12)
  expect_equal(fit$Sigma_fit[2, 2], S0[2, 2], tolerance = 1e-12)
  ### this fit's random intercept and slope are almost perfectly correlated, so
  ### subtracting from the intercept's variance alone is not positive definite:
  ### their correlation is kept instead
  expect_equal(link$correction, "correlations kept")
  expect_equal(cov2cor(fit$Sigma_fit), cov2cor((S0 + t(S0)) / 2), tolerance = 1e-12)
  expect_equal(dimnames(fit$Sigma_fit), dimnames(S0))
  expect_output(print(fit), "Shares the survival sub-model's gamma frailty")
})

test_that("longitudinalSub(frailty = ) checks its input", {
  ld <- lk$long_data
  fixed <- bio ~ time_in_episode + age + gap + gap:time_in_episode + frailty_score
  random <- ~ time_in_episode | episode_id
  plain_surv <- survivalSub(lk$episodes, Surv(gap, event_any) ~ age + episode, NULL)
  expect_error(longitudinalSub(ld, fixed, random, frailty = plain_surv), "no frailty term")
  expect_error(longitudinalSub(ld, fixed, random, frailty = "x"), "survivalSub")
  old <- lk$surv_fit
  old$frailty$training <- NULL
  expect_error(longitudinalSub(ld, fixed, random, frailty = old), "older version")
  expect_error(longitudinalSub(ld, bio ~ time_in_episode + age + gap, random, frailty = lk$surv_fit),
               "add it to the long_sub_fixed formula")
  expect_error(longitudinalSub(ld, bio ~ time_in_episode + gap + frailty_score + frailty_score:time_in_episode,
                               random, frailty = lk$surv_fit), "plain main effect")
  expect_error(longitudinalSub(ld, bio ~ time_in_episode + gap + I(frailty_score^2), random, frailty = lk$surv_fit),
               "plain main effect")
  expect_error(longitudinalSub(ld, fixed, ~ 0 + time_in_episode | episode_id, frailty = lk$surv_fit),
               "no random intercept")
  scored <- ld
  scored$frailty_score <- 1
  expect_error(longitudinalSub(scored, fixed, random, frailty = lk$surv_fit), "already has a `frailty_score`")
  expect_error(longitudinalSub(ld[setdiff(names(ld), "id")], fixed, random, frailty = lk$surv_fit),
               "has no `id` column")
  stranger <- ld
  stranger$id[1:3] <- 99999
  expect_error(longitudinalSub(stranger, fixed, random, frailty = lk$surv_fit), "not in the data the survival")
  ord <- ld
  ord$bio <- factor(ord$bio > 5, ordered = TRUE)
  expect_error(longitudinalSub(ord, fixed, random, frailty = lk$surv_fit), "continuous biomarkers only")
})

test_that("longitudinalSub(frailty = ) fits without the score when the data do not support its coefficient", {
  fixed <- bio ~ time_in_episode + age + gap + gap:time_in_episode + frailty_score
  random <- ~ time_in_episode | episode_id
  plain <- longitudinalSub(lk$long_data, bio ~ time_in_episode + age + gap + gap:time_in_episode, random)
  same_as_plain <- function(fit) {
    expect_null(fit$frailty_link)
    expect_false("frailty_score" %in% names(nlme::fixef(fit$lfit[[1]])))
    expect_equal(nlme::fixef(fit$lfit[[1]]), nlme::fixef(plain$lfit[[1]]), tolerance = 1e-8)
    expect_equal(unname(fit$Sigma_fit), unname(plain$Sigma_fit), tolerance = 1e-8)
  }
  ### a frailty variance near 0, as coxph() estimates it when there is no
  ### frailty: the score hardly varies, its coefficient is not identified, and
  ### the score is left out before the fit (at 5e-7 the fit with it fails)
  for (theta in c(5e-5, 5e-7)) {
    surv_form <- eval(bquote(Surv(gap, event_any) ~ age + episode + frailty(id, theta = .(theta))))
    surv_flat <- suppressWarnings(survivalSub(lk$episodes, surv_form, event_type ~ gap + age + episode))
    expect_warning(fit <- longitudinalSub(lk$long_data, fixed, random, frailty = surv_flat),
                   "too weak to tell how `bio` depends on it.*hardly differ. It was fit without `frailty_score`")
    same_as_plain(fit)
  }
  ### with two biomarkers, each one the data do not support loses the score
  ld2 <- lk$long_data
  ld2$bio2 <- ld2$bio + rnorm(nrow(ld2), 0, 0.3)
  expect_warning(fit2 <- longitudinalSub(ld2, list(fixed, update(fixed, bio2 ~ .)), list(random, random),
                                         frailty = surv_flat), "how `bio`, `bio2` depend on it.*They were fit without")
  expect_null(fit2$frailty_link)
  ### after the fit: a biomarker that moves with the score itself, beyond what
  ### the frailty's error allows -- the correction would take all of the
  ### random intercept's variance
  tr <- lk$surv_fit$frailty$training
  ld3 <- lk$long_data
  ld3$bio <- ld3$bio + 5 * (digamma(tr$shape) - log(tr$rate))[match(ld3$id, tr$group)]
  expect_warning(fit3 <- longitudinalSub(ld3, fixed, random, frailty = lk$surv_fit),
                 "more than 99% of the random intercept's variance.*too weak.*It was fit without `frailty_score`")
  expect_null(fit3$frailty_link)
})

test_that("frailty_corrected_sigma() corrects the intercept's variance and keeps Sigma_fit positive definite", {
  Sigma <- matrix(c(1, 0.9, 0.9, 1), 2)
  small <- frailty_corrected_sigma(Sigma, diag(c(0.05, 0)))
  expect_equal(small$method, "exact")
  expect_equal(small$Sigma, Sigma - diag(c(0.05, 0)))
  ### subtracting 0.5 from the variance of the first of two highly correlated
  ### effects is not positive definite: the variance is corrected, the correlation kept
  big <- frailty_corrected_sigma(Sigma, diag(c(0.5, 0)))
  expect_equal(big$method, "correlations kept")
  expect_equal(diag(big$Sigma), c(0.5, 1))
  expect_equal(cov2cor(big$Sigma), Sigma)
  ### a correction beyond the variance keeps 1% of it
  over <- frailty_corrected_sigma(Sigma, diag(c(2, 0)))
  expect_equal(over$method, "floored")
  expect_equal(diag(over$Sigma), c(0.01, 1))
  ### two biomarkers: the intercepts' covariance is corrected too
  S2 <- diag(c(1, 0.5, 2, 0.5))
  S2[1, 3] <- S2[3, 1] <- 0.4
  C <- matrix(0, 4, 4)
  C[c(1, 3), c(1, 3)] <- 0.3 * tcrossprod(c(0.8, -0.5))
  expect_equal(frailty_corrected_sigma(S2, C)$Sigma, S2 - C)
})

test_that("cov_inner() is a' Sigma^-1 e with either factorization", {
  set.seed(4)
  A <- cbind(1, seq(0, 2, length.out = 9))
  D <- matrix(c(0.5, 0.1, 0.1, 0.2), 2)
  r <- rep(0.3, 9)
  S <- A %*% D %*% t(A) + diag(r)
  a <- rnorm(9)
  E <- matrix(rnorm(27), 9)
  for (method in c("dense", "woodbury")) {
    fac <- cov_factor(A, D, r, method = method)
    expect_equal(cov_inner(fac, a, E), c(t(a) %*% solve(S, E)), tolerance = 1e-10)
  }
})

### the biomarker's log density at event time Tk and log frailty c, directly
direct_logdens <- function(fit, d, Tk, c) {
  b <- nlme::fixef(fit$lfit[[1]])
  tt <- d$time_in_episode
  mu <- b[["(Intercept)"]] + b[["time_in_episode"]] * tt + b[["age"]] * d$age + b[["gap"]] * Tk +
    b[["time_in_episode:gap"]] * tt * Tk + b[["frailty_score"]] * c
  Z <- cbind(1, tt)
  V <- Z %*% fit$Sigma_fit %*% t(Z) + diag(fit$lfit[[1]]$sigma^2, length(tt))
  V <- (V + t(V)) / 2
  mvtnorm::dmvnorm(d$bio, mu, V, log = TRUE)
}

test_that("linked_long_terms() gives the log density as a quadratic in the log frailty", {
  d <- lk$open
  d$frailty_score <- 0
  l_i <- c(0.3, 1, 2.5)
  terms <- linked_long_terms(list(d), lk$long_fit, l_i, "gap", "time_in_episode", list(), list())
  expect_equal(terms$patient_ids, c("901:3", "902:3", "903:3"))
  for (p in 1:3) {
    dp <- d[d$episode_id == terms$patient_ids[p], ]
    for (c in c(-1, 0, 0.7)) {
      expect_equal(terms$l0[[1]][, p] + c * terms$u[[1]][, p] - 0.5 * c^2 * terms$w[p],
                   vapply(l_i, function(Tk) direct_logdens(lk$long_fit, dp, Tk, c), numeric(1)),
                   tolerance = 1e-10)
    }
  }
})

### predictRisk()'s risks by brute force: the same event-time grids, evaluated
### at the same times, the frailty integrated with integrate()
brute_force_risk <- function(fit_long, fit_surv, d, s, h, B1, B2) {
  data <- list(transform(d, frailty_score = 0))
  window <- seq(s, s + h, length.out = B1 + 1)
  upper <- integration_upper_bound(data, fit_long, fit_surv, s + h)
  grid <- prepare_infinity_grid(data, fit_long, fit_surv, s + h, upper, B2)
  tail <- grid$predict.time.infinity.1
  lower_e <- c(head(window, -1), head(tail, -1))
  upper_e <- c(window[-1], tail[-1])
  in_window <- seq_along(lower_e) <= B1
  ### each cell at its mean event time, the open last cell (upper edge Inf)
  ### at its lower edge
  mids <- c(cell_centers(data, fit_long, fit_surv, window), grid$predict.time.infinity)
  row <- d[1, ]
  r <- exp(survival_lp(fit_surv, row))
  cb <- survival_cum_basehaz(fit_surv)
  H_lo <- r * cumulative_baseline_at(cb, lower_e)
  H_hi <- r * cumulative_baseline_at(cb, upper_e)
  H_hi[!is.finite(upper_e)] <- Inf
  par <- frailty_params(fit_surv, row)
  p_death <- event_type_prob(fit_surv, transform(row[rep(1, length(mids)), ], gap = mids))
  ll <- function(c) vapply(mids, function(Tk) direct_logdens(fit_long, d, Tk, c), numeric(1))
  shift <- max(ll(0))
  integrand <- function(cs, cells, type_prob) vapply(cs, function(c) {
    z <- exp(c)
    stats::dgamma(z, par$shape, par$rate) * z *
      sum((exp(ll(c) - shift) * type_prob * (exp(-z * H_lo) - exp(-z * H_hi)))[cells])
  }, numeric(1))
  int <- function(cells, type_prob) stats::integrate(integrand, -25, 6, cells = cells, type_prob = type_prob,
                                                     rel.tol = 1e-10, subdivisions = 1000)$value
  total <- int(rep(TRUE, length(mids)), rep(1, length(mids)))
  c(readmission = int(in_window, 1 - p_death) / total, death = int(in_window, p_death) / total)
}

test_that("predictRisk() with a shared frailty integrates over it exactly", {
  fit <- lk$surv_history
  ### one patient at a time: the event-time grids are shared by the patients predicted together
  for (p in c("901:3", "903:3")) {
    d <- lk$open[lk$open$episode_id == p, ]
    res <- do.call(predictRisk, c(list(d, lk$long_fit, fit), risk_args, bandcount1 = 6, bandcount2 = 12))
    bf <- brute_force_risk(lk$long_fit, fit, d, 0.2, 1, 6, 12)
    expect_equal(unname(c(res$risk_prob_1, res$risk_prob_2)), unname(bf), tolerance = 1e-7)
  }
})

test_that("with a frailty coefficient of 0, sharing the frailty changes nothing", {
  zero <- lk$long_fit
  zero$lfit[[1]]$coefficients$fixed[["frailty_score"]] <- 0
  zero$frailty_link$coefficients[] <- 0
  plain <- zero
  plain$frailty_link <- NULL
  fit <- lk$surv_history
  linked <- do.call(predictRisk, c(list(lk$open, zero, fit), risk_args, bandcount1 = 10, bandcount2 = 40))
  unlinked <- do.call(predictRisk, c(list(transform(lk$open, frailty_score = 0), plain, fit), risk_args,
                                     bandcount1 = 10, bandcount2 = 40))
  expect_equal(linked$risk_prob_1, unlinked$risk_prob_1, tolerance = 1e-7)
  expect_equal(linked$risk_prob_2, unlinked$risk_prob_2, tolerance = 1e-7)
  ### the open episode drawn jointly with the frailty: Z given the history and T > s
  set.seed(2)
  d <- transform(lk$open[lk$open$episode_id == "902:3", ], frailty_score = 0)
  draws <- draw_open_linked(d, zero, fit, 0.2, "time_in_episode", list(), list(), n_sim = 20000,
                            bandcount2 = 100, pids = "902:3")
  par <- frailty_params(fit, d[1, ])
  H_s <- exp(survival_lp(fit, d[1, ])) * cumulative_baseline_at(survival_cum_basehaz(fit), 0.2)
  expect_equal(mean(draws$Z), unname(par$shape / (par$rate + H_s)), tolerance = 0.02)
})

test_that("predictRecurrentCount() draws the open episode and the frailty jointly", {
  fit <- lk$surv_history
  d <- lk$open[lk$open$episode_id == "903:3", ]
  risk <- do.call(predictRisk, c(list(d, lk$long_fit, fit), risk_args, bandcount1 = 40, bandcount2 = 200))
  set.seed(5)
  draws <- draw_open_linked(transform(d, frailty_score = 0), lk$long_fit, fit, 0.2, "time_in_episode", list(),
                            list(), n_sim = 20000, bandcount2 = 200, pids = "903:3")
  in_window <- draws$event_time <= 1.2
  expect_equal(mean(in_window & draws$type == 0), unname(risk$risk_prob_1), tolerance = 0.03)
  expect_equal(mean(in_window & draws$type == 1), unname(risk$risk_prob_2), tolerance = 0.1)
  ### the counts: complete, reproducible, and the frailer patient (short history) recurs more
  res <- predictRecurrentCount(lk$open, lk$long_fit, fit, prediction_time = 0.2, horizon = 4,
                               time_variable = "time_in_episode", n_sim = 300, max_stages = 40,
                               bandcount2 = 40, seed = 1)
  s <- res$summary
  expect_equal(rowSums(s[c("p_count_0", "p_count_1", "p_count_2", "p_count_3plus")]), rep(1, 3), tolerance = 1e-12)
  expect_gt(s$mean_count[1], s$mean_count[2])
  res2 <- predictRecurrentCount(lk$open, lk$long_fit, fit, prediction_time = 0.2, horizon = 4,
                                time_variable = "time_in_episode", n_sim = 300, max_stages = 40,
                                bandcount2 = 40, seed = 1)
  expect_identical(res$counts, res2$counts)
  ### a patient without any measurement in the open episode: the frailty from the history alone
  none <- lk$open[1, ]
  none$bio <- NA
  res3 <- predictRecurrentCount(none, lk$long_fit, fit, prediction_time = 0.2, horizon = 4,
                                time_variable = "time_in_episode", n_sim = 50, max_stages = 40,
                                bandcount2 = 40, seed = 1)
  expect_equal(nrow(res3$summary), 1)
})

test_that("a shared frailty needs its survival sub-model, and is refused where not supported", {
  fit <- lk$surv_history
  plain_surv <- survivalSub(lk$episodes, Surv(gap, event_any) ~ age + episode,
                            event_type ~ gap + age + episode)
  expect_error(do.call(predictRisk, c(list(lk$open, lk$long_fit, plain_surv), risk_args,
                                      bandcount1 = 5, bandcount2 = 10)), "has no frailty term")
  other <- fit
  other$frailty$theta <- 2 * fit$frailty$theta
  expect_warning(do.call(predictRisk, c(list(lk$open, lk$long_fit, other), risk_args, bandcount1 = 5, bandcount2 = 10)),
                 "was fit with the frailty of a survival sub-model")
  expect_error(simulateTrajectory(lk$open, lk$long_fit, fit, prediction_time = 0.2, times = 1,
                                  time_variable = "time_in_episode", survival_variable_all = list(),
                                  survival_trans_function = list(), n_sim = 5),
               "only predictRisk\\(\\) and predictRecurrentCount\\(\\)")
  expect_error(conditionalYT(list(lk$open), lk$long_fit, 1, "gap", "time_in_episode", list(), list()),
               "only predictRisk\\(\\) and predictRecurrentCount\\(\\)")
  expect_error(poolLongitudinalSub(list(lk$long_fit, lk$long_fit)), "cannot be pooled")
})

test_that("a patient without one biomarker gets the risk of the frailty-linked model of the others", {
  ld <- lk$long_data
  set.seed(5)
  ld$bio2 <- 0.5 * ld$bio + rnorm(nrow(ld), 0, 0.3)
  fit2 <- longitudinalSub(list(ld, ld),
                          list(bio ~ time_in_episode + age + gap + gap:time_in_episode + frailty_score,
                               bio2 ~ time_in_episode + age + gap + gap:time_in_episode + frailty_score),
                          list(~ time_in_episode | episode_id, ~ time_in_episode | episode_id),
                          frailty = lk$surv_fit)
  ### the first biomarker's part of the model: its fit, block of Sigma_fit and
  ### frailty coefficient
  part <- fit2
  for (field in c("lfit", "long_sub_fixed", "long_sub_random", "xlevels")) part[[field]] <- fit2[[field]][1]
  part$Sigma_fit <- fit2$Sigma_fit[1:2, 1:2]
  part$frailty_link$coefficients <- fit2$frailty_link$coefficients[1]
  d <- lk$open[lk$open$id == 903, ]
  no_bio2 <- d
  no_bio2$bio2 <- NA
  a <- do.call(predictRisk, c(list(no_bio2, fit2, lk$surv_history), risk_args, bandcount1 = 10, bandcount2 = 20))
  b <- do.call(predictRisk, c(list(d, part, lk$surv_history), risk_args, bandcount1 = 10, bandcount2 = 20))
  expect_equal(a$risk_prob_1, b$risk_prob_1, tolerance = 1e-10)
  expect_equal(a$risk_prob_2, b$risk_prob_2, tolerance = 1e-10)
  ### the recurrence counts too (the patient used to be skipped)
  res <- predictRecurrentCount(no_bio2, fit2, lk$surv_history, prediction_time = 0.2, horizon = 4,
                               time_variable = "time_in_episode", n_sim = 50, max_stages = 40,
                               bandcount2 = 20, seed = 1)
  expect_equal(nrow(res$summary), 1)
})
