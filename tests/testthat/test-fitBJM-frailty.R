# fitBJM() with a gamma frailty in the survival sub-model (recurrent
# events): the EM averages a censored episode over its patient's frailty,
# frailty_score shares the frailty with the biomarker, and predict() works
# on the fit after updateFrailty().

make_fitbjm_frailty_data <- function(n = 150, seed = 41) {
  set.seed(seed)
  ev <- list(); lab <- list()
  for (id in seq_len(n)) {
    age <- rnorm(1, 70, 8); age_c <- (age - 70) / 10
    z <- rgamma(1, shape = 2, rate = 2)                      # frailty: mean 1, variance 0.5
    s <- 0; k <- 0; follow_up <- runif(1, 3, 6)
    repeat {
      k <- k + 1
      G <- (-log(runif(1)) / (0.4 * z * exp(0.3 * age_c + 0.2 * (k - 1))))^(1 / 1.2)
      tv <- c(s, s + 0.4 * (1:8)); tv <- tv[tv < min(s + G, follow_up)]
      tie <- tv - s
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
  open <- data.frame(id = rep(c(901, 902, 903), each = 2), episode = 3,
                     episode_id = factor(rep(c("901:3", "902:3", "903:3"), each = 2)),
                     time_in_episode = c(0, 0.2), bio = c(5.3, 5.2, 5.3, 5.2, 6.1, 6.0), age = 70,
                     gap = NA_real_, event_any = 0L, event_type = NA_integer_)
  history <- data.frame(id = rep(c(901, 902, 903), each = 2), gap = c(0.2, 0.3, 4, 5, 4, 5), event_any = 1L,
                        event_type = 0L, age = 70, episode = c(1, 2, 1, 2, 1, 2))
  list(episodes = b$episode_data, long_data = b$long_data, open = open, history = history)
}

fd <- make_fitbjm_frailty_data()
LONG_FORM <- bio ~ time_in_episode + age + gap + gap:time_in_episode
LONG_RANDOM <- ~ 1 | episode_id                 # as simulated
fit_frailty <- function(long_form = LONG_FORM, ...) {
  fitBJM(fd$episodes, fd$long_data, Surv(gap, event_any) ~ age + episode + frailty(id), long_form,
         LONG_RANDOM, "time_in_episode", form_conditional_cr = event_type ~ gap + age + episode,
         ...)
}

test_that("a censored episode's cells average over the patient's frailty", {
  cbh <- data.frame(hazard = cumsum(rep(0.1, 30)), time = seq(0.2, 6, by = 0.2))
  r <- 1.3
  ### no merging: every jump after C is a cell, and the tail beyond tau
  plain <- censored_cells(cbh, C = 1, r = r, tau = 5, n_grid = 100)
  frail <- censored_cells(cbh, C = 1, r = r, tau = 5, n_grid = 100, shape = 2.5, rate = 3)
  expect_equal(frail$t, plain$t)
  H <- function(t) cumulative_baseline_at(cbh, t)
  surv <- function(t) (1 + r * (H(t) - H(1)) / 3)^(-2.5)
  jumps <- plain$t[-length(plain$t)]
  expected <- c(c(1, surv(jumps[-length(jumps)])) - surv(jumps), surv(5))
  expect_equal(frail$p, expected / sum(expected))
  expect_equal(sum(frail$p), 1)
  ### a frailty of (nearly) no variance is no frailty
  expect_equal(censored_cells(cbh, C = 1, r = r, tau = 5, n_grid = 100, shape = 1e9, rate = 1e9)$p, plain$p,
               tolerance = 1e-6)
  ### NA (a patient the survival sub-model was not fit on, NA covariates) is no frailty
  expect_equal(censored_cells(cbh, C = 1, r = r, tau = 5, n_grid = 100, shape = NA, rate = NA)$p, plain$p)
  expect_null(plain$score)
  expect_null(censored_cells(cbh, C = 1, r = r, tau = 5, n_grid = 100, shape = NA, rate = NA)$score)
})

test_that("a censored episode's cells carry the log frailty given the event time", {
  cbh <- data.frame(hazard = cumsum(rep(0.1, 30)), time = seq(0.2, 6, by = 0.2))
  r <- 1.3; a <- 2.5; b <- 3
  H <- function(t) cumulative_baseline_at(cbh, t)
  for (n_grid in c(100, 4)) {                    # every jump a cell, or merged into 4 (and the tail)
    x <- censored_cells(cbh, C = 1, r = r, tau = 5, n_grid = n_grid, shape = a, rate = b)
    expect_length(x$score, length(x$t))
    expect_length(x$variance, length(x$t))
    ### averaged over the cells, the patient's own: given T > C, gamma(a, b)
    m <- sum(x$p * x$score)
    expect_equal(m, digamma(a) - log(b), tolerance = 1e-10)
    expect_equal(sum(x$p * (x$variance + (x$score - m)^2)), trigamma(a), tolerance = 1e-10)
    ### beyond tau: survived to tau, gamma(a, b + r (H(tau) - H(C)))
    K <- length(x$t)
    expect_equal(x$score[K], digamma(a) - log(b + r * (H(5) - H(1))))
    expect_equal(x$variance[K], trigamma(a))
    ### an early end means a frail patient, a late one a robust one
    expect_true(all(diff(x$score[-K]) < 0))
    expect_gt(x$score[1], digamma(a) - log(b))
  }
  ### one jump of the baseline hazard: the cell is the interval (C, t_1], so the log frailty's
  ### moments are those of the difference of two gammas
  x <- censored_cells(cbh, C = 1, r = r, tau = 1.2, n_grid = 100, shape = a, rate = b)
  S1 <- (b / (b + r * (H(1.2) - H(1))))^a
  m1 <- digamma(a) - log(b + r * (H(1.2) - H(1)))
  expect_equal(x$score[1], (digamma(a) - log(b) - S1 * m1) / (1 - S1))
  expect_equal(x$variance[1] + x$score[1]^2,
               (trigamma(a) + (digamma(a) - log(b))^2 - S1 * (trigamma(a) + m1^2)) / (1 - S1))
  ### censored at or beyond tau: the patient's own (NA)
  expect_equal(censored_cells(cbh, C = 6, r = r, tau = 5, n_grid = 100, shape = a, rate = b)$score, NA_real_)
})

test_that("the cells beyond the last follow-up average over the frailty too", {
  cbh <- data.frame(hazard = cumsum(rep(0.1, 30)), time = seq(0.2, 6, by = 0.2))
  r <- 1.3; a <- 2.5; b <- 3
  H <- function(t) cumulative_baseline_at(cbh, t)
  for (cap in c(9, Inf)) {                       # a cap beyond the table's last time (6), or none
    x <- censored_cells(cbh, C = 1, r = r, tau = cap, n_grid = 100, shape = a, rate = b)
    expect_equal(sum(x$p), 1)
    ### the probability beyond the last follow-up is kept, under the frailty
    beyond <- x$t > 6
    expect_gt(sum(beyond), 1)
    expect_equal(sum(x$p[beyond]), frailty_survival(r * (H(6) - H(1)), a, b), tolerance = 1e-10)
    ### averaged over the cells, the patient's own
    m <- sum(x$p * x$score)
    expect_equal(m, digamma(a) - log(b), tolerance = 1e-10)
    expect_equal(sum(x$p * (x$variance + (x$score - m)^2)), trigamma(a), tolerance = 1e-10)
    ### a later end, a more robust patient
    expect_true(all(diff(x$score) < 0))
  }
  ### a finite cap: survived to it
  x <- censored_cells(cbh, C = 1, r = r, tau = 9, n_grid = 100, shape = a, rate = b)
  K <- length(x$t)
  expect_equal(x$t[K], 9)
  expect_equal(x$score[K], digamma(a) - log(b + r * (H(9) - H(1))))
  expect_equal(x$variance[K], trigamma(a))
  ### no cap: the last cell holds everything beyond its start, so its variance is the gamma's
  x <- censored_cells(cbh, C = 1, r = r, tau = Inf, n_grid = 100, shape = a, rate = b)
  expect_equal(x$variance[length(x$t)], trigamma(a))
  ### without a frailty, the cells are those of the survival sub-model alone
  expect_null(censored_cells(cbh, C = 1, r = r, tau = 9, n_grid = 100)$score)
})

test_that("fitBJM() fits a survival sub-model with a frailty and takes each patient's training frailty", {
  skip_on_cran()
  fit <- fit_frailty()
  expect_s3_class(fit, "fitBJM")
  expect_true(fit$settings$converged)
  expect_gt(fit$settings$n_censored, 0)
  frail <- fit$survival_fit_all$frailty
  expect_false(is.null(frail$training))
  expect_null(fit$long_fit_all$frailty_link)
  ### the censored episodes' frailty: their patient's given all of their episodes
  pr <- censored_frailty_params(fit$survival_fit_all, fd$episodes)
  m <- match(as.character(fd$episodes$id), frail$training$group)
  expect_equal(pr$shape, frail$training$shape[m])
  expect_equal(pr$rate, frail$training$rate[m])
  ### a frailty changes the censored episodes' distribution of the gap, so the fit
  fit0 <- fitBJM(fd$episodes, fd$long_data, Surv(gap, event_any) ~ age + episode, LONG_FORM,
                 LONG_RANDOM, "time_in_episode",
                 form_conditional_cr = event_type ~ gap + age + episode)
  expect_false(isTRUE(all.equal(nlme::fixef(fit$long_fit_all$lfit[[1]]), nlme::fixef(fit0$long_fit_all$lfit[[1]]))))
  expect_output(print(fit), "Gamma frailty by `id`")
})

test_that("without censored episodes the frailty does not change the longitudinal fit", {
  skip_on_cran()
  ### the frailty enters the EM only through the censored episodes' gaps
  closed <- fd$episodes[fd$episodes$event_any == 1, ]
  long_closed <- fd$long_data[fd$long_data$episode_id %in% closed$episode_id, ]
  fits <- lapply(c(frailty = TRUE, none = FALSE), function(frailty) {
    form <- if (frailty) Surv(gap, event_any) ~ age + episode + frailty(id) else Surv(gap, event_any) ~ age + episode
    fitBJM(closed, long_closed, form, LONG_FORM, LONG_RANDOM, "time_in_episode",
           form_conditional_cr = event_type ~ gap + age + episode)
  })
  expect_identical(fits$frailty$settings$n_censored, 0L)
  expect_equal(nlme::fixef(fits$frailty$long_fit_all$lfit[[1]]), nlme::fixef(fits$none$long_fit_all$lfit[[1]]))
  expect_equal(fits$frailty$long_fit_all$Sigma_fit, fits$none$long_fit_all$Sigma_fit)
})

test_that("frailty_score in fitBJM() shares the frailty with the biomarker", {
  skip_on_cran()
  fit <- fit_frailty(update(LONG_FORM, . ~ . + frailty_score))
  expect_true(fit$settings$converged)
  link <- fit$long_fit_all$frailty_link
  frail <- fit$survival_fit_all$frailty
  expect_equal(link$variable, "frailty_score")
  expect_equal(link$group, "id")
  expect_equal(link$theta, frail$theta)
  expect_equal(unname(link$coefficients), unname(nlme::fixef(fit$long_fit_all$lfit[[1]])[["frailty_score"]]))
  ### the score's error variance, averaged over every episode with measurements (the
  ### open ones included), comes off the random intercept's variance; an open episode's
  ### is that given its event time, averaged over the EM's posterior of it
  tr <- frail$training
  units <- fd$long_data[!duplicated(fd$long_data$episode_id), ]
  v <- trigamma(tr$shape[match(as.character(units$id), tr$group)])
  post <- fit$posterior
  expect_true(all(c("score", "variance") %in% names(post)))
  post <- post[!is.na(post$variance), ]          # censored beyond tau: the patient's own
  open <- tapply(post$weight * post$variance, post$id, sum) / tapply(post$weight, post$id, sum)
  k <- match(as.character(units$episode_id), names(open))
  expect_gt(sum(!is.na(k)), 0)
  expect_lt(mean(open[k[!is.na(k)]]), mean(v[!is.na(k)]))
  v[!is.na(k)] <- open[k[!is.na(k)]]
  expect_equal(link$mean_variance, mean(v))
  expect_equal(link$correction, "exact")
  expect_equal(link$Sigma_uncorrected[1, 1] - fit$long_fit_all$Sigma_fit[1, 1],
               link$mean_variance * unname(link$coefficients)^2)
  expect_output(print(fit), "shared with the biomarker through `frailty_score`")
})

test_that("with a cap beyond the follow-up, the open episodes reach past it under the frailty", {
  skip_on_cran()
  tau <- max(fd$episodes$gap)
  fit <- fit_frailty(update(LONG_FORM, . ~ . + frailty_score), event_time_cap = tau + 3)
  expect_true(fit$settings$converged)
  post <- fit$posterior
  beyond <- post$t > tau
  expect_gt(sum(post$weight[beyond]), 0)
  expect_equal(max(post$t), tau + 3)
  expect_true(all(is.finite(post$score[beyond])))
  expect_true(all(post$variance[beyond] >= 0))
  expect_equal(fit$long_fit_all$frailty_link$correction, "exact")
})

test_that("predict() on a frailty fit after updateFrailty() is the sub-models' prediction", {
  skip_on_cran()
  for (form in list(LONG_FORM, update(LONG_FORM, . ~ . + frailty_score))) {
    fit <- fit_frailty(form)
    now <- updateFrailty(fit, fd$history)
    expect_s3_class(now, "fitBJM")
    expect_equal(now$survival_fit_all$frailty$posterior,
                 updateFrailty(fit$survival_fit_all, fd$history)$frailty$posterior)
    expect_identical(now$survival_fit_all_list[[1]], now$survival_fit_all)
    expect_output(print(now), "Earlier episodes attached by updateFrailty\\(\\) for 3 patient")
    sub_args <- list(time_variable = "time_in_episode", survival_variable_all = list(),
                     survival_trans_function = list())
    r1 <- predict(now, newdata = fd$open, prediction_time = 0.2, horizon = 1)
    r2 <- do.call(predictRisk, c(list(fd$open, fit$long_fit_all, now$survival_fit_all, prediction_time = 0.2,
                                      horizon = 1), sub_args))
    expect_identical(r1$risk_prob_1, r2$risk_prob_1)
    expect_identical(r1$risk_prob_2, r2$risk_prob_2)
    ### a short history (901) means a higher risk of the next event than a long one (902)
    expect_gt(r1$risk_prob_1[["901:3"]] + r1$risk_prob_2[["901:3"]],
              r1$risk_prob_1[["902:3"]] + r1$risk_prob_2[["902:3"]])
    c1 <- predict(now, newdata = fd$open, prediction_time = 0.2, horizon = 1, type = "recurrent_count",
                  n_sim = 40, seed = 1)
    c2 <- predictRecurrentCount(fd$open, fit$long_fit_all, now$survival_fit_all, prediction_time = 0.2,
                                horizon = 1, time_variable = "time_in_episode", n_sim = 40, seed = 1)
    expect_identical(c1$counts, c2$counts)
    expect_identical(c1$died, c2$died)
  }
  ### the shared frailty: only risk and recurrent_count
  expect_error(predict(now, newdata = fd$open, prediction_time = 0.2, horizon = 1, type = "longitudinal"),
               "supports type = \"risk\" and \"recurrent_count\" for it, not \"longitudinal\"")
})

test_that("fitBJM() with a frailty refuses what it does not support", {
  skip_on_cran()
  expect_error(fitBJM(fd$episodes, fd$long_data, Surv(gap, event_any) ~ age + episode,
                      update(LONG_FORM, . ~ . + frailty_score), LONG_RANDOM, "time_in_episode"),
               "needs a gamma frailty in form_marginal_surv")
  expect_error(fit_frailty(method = "sem"), "needs method = \"em\"")
  expect_error(fit_frailty(update(LONG_FORM, . ~ . + frailty_score:age)), "plain main effect")
  scored <- fd$long_data
  scored$frailty_score <- 0
  expect_error(fitBJM(fd$episodes, scored, Surv(gap, event_any) ~ age + episode + frailty(id),
                      update(LONG_FORM, . ~ . + frailty_score), LONG_RANDOM, "time_in_episode"),
               "already has a `frailty_score` column; fitBJM\\(\\) computes it")
  fit0 <- fitBJM(fd$episodes, fd$long_data, Surv(gap, event_any) ~ age + episode, LONG_FORM,
                 LONG_RANDOM, "time_in_episode")
  expect_error(updateFrailty(fit0, fd$history), "has no frailty term")
  fit <- fit_frailty()
  expect_error(observedLongLogLik(fit, fd$episodes, fd$long_data, "time_in_episode"), "frailty")
  ### a censored episode of a patient the survival sub-model was not fit on
  few <- fd$episodes[fd$episodes$id != fd$episodes$id[fd$episodes$event_any == 0][1], ]
  surv_few <- survivalSub(few, Surv(gap, event_any) ~ age + episode + frailty(id), event_type ~ gap + age + episode)
  expect_error(fitBJM(fd$episodes, fd$long_data, Surv(gap, event_any) ~ age + episode + frailty(id), LONG_FORM,
                      LONG_RANDOM, "time_in_episode", survival_fit_all = surv_few),
               "1 censored subject\\(s\\) .* belong to patients missing from the data the survival sub-model")
  ### the subjects are the episodes, not the patients
  expect_error(fitBJM(fd$episodes, fd$long_data, Surv(gap, event_any) ~ age + episode + frailty(id), LONG_FORM,
                      ~ 1 | id, "time_in_episode"),
               "must have one row per subject \\(`id`, the grouping variable of long_sub_random\\)")
})

test_that("fitBJM() fits without frailty_score when the frailty is too weak to determine it", {
  skip_on_cran()
  ### the survival sub-model with a frailty of (nearly) no variance: the
  ### score hardly varies, and the biomarker is fit without it
  weak <- survivalSub(fd$episodes, Surv(gap, event_any) ~ age + episode + frailty(id),
                      event_type ~ gap + age + episode)
  cum_hazard <- weak$frailty$training$rate - 1 / weak$frailty$theta
  weak$frailty$theta <- 1e-8
  weak$frailty$training$shape <- 1e8 + weak$frailty$training$n_events
  weak$frailty$training$rate <- 1e8 + cum_hazard
  expect_warning(res <- fitBJM(fd$episodes, fd$long_data, Surv(gap, event_any) ~ age + episode + frailty(id),
                               update(LONG_FORM, . ~ . + frailty_score), LONG_RANDOM,
                               "time_in_episode", survival_fit_all = weak),
                 "too weak to tell how `bio` depends on it.*It was fit without `frailty_score`")
  expect_null(res$long_fit_all$frailty_link)
  expect_false("frailty_score" %in% names(nlme::fixef(res$long_fit_all$lfit[[1]])))
})

test_that("cluster(id) gives robust standard errors and leaves the estimates alone", {
  skip_on_cran()
  ### the event-type glm: the sandwich by hand
  ss <- survivalSub(fd$episodes, Surv(gap, event_any) ~ age + episode + cluster(id),
                    event_type ~ gap + age)
  g <- ss$glm_fit
  X <- stats::model.matrix(g)
  U <- X * (g$y - g$fitted.values)
  cl <- fd$episodes$id[fd$episodes$event_any == 1]
  expect_length(cl, nrow(X))
  meat <- crossprod(rowsum(U, cl))
  V <- summary(g)$cov.unscaled
  expect_equal(unname(g$cluster_vcov), unname(V %*% meat %*% V), tolerance = 1e-10)
  expect_equal(ss$cluster, "id")
  expect_true("robust se" %in% colnames(summary(ss$coxph_fit)$coefficients))
  expect_output(print(ss), "Robust standard errors, clustered by id")
  ### summary() and the forest plot report the robust standard errors too
  ### (they used the glm's model-based ones)
  se <- sqrt(diag(g$cluster_vcov))
  invisible(capture.output(s <- summary(ss)))
  expect_equal(s$glm_summary$coefficients[, "Std. Error"], se)
  expect_equal(sqrt(diag(s$glm_summary$cov.scaled)), se)
  or <- plot(ss)$data
  or <- or[or$model != "Survival model: hazard ratio", ]
  expect_equal(unname(log(or$upper / or$estimate) / stats::qnorm(0.975)), unname(se[-1]))
  ### a frailty already models the correlation
  expect_error(survivalSub(fd$episodes, Surv(gap, event_any) ~ age + frailty(id) + cluster(id),
                           event_type ~ gap + age), "not both")
  ### fitBJM: same estimates and predictions, other standard errors
  fit_cl <- fitBJM(fd$episodes, fd$long_data, Surv(gap, event_any) ~ age + episode + cluster(id), LONG_FORM,
                   LONG_RANDOM, "time_in_episode", form_conditional_cr = event_type ~ gap + age + episode)
  fit_0 <- fitBJM(fd$episodes, fd$long_data, Surv(gap, event_any) ~ age + episode, LONG_FORM,
                  LONG_RANDOM, "time_in_episode", form_conditional_cr = event_type ~ gap + age + episode)
  l_cl <- fit_cl$long_fit_all$lfit[[1]]; l_0 <- fit_0$long_fit_all$lfit[[1]]
  expect_equal(nlme::fixef(l_cl), nlme::fixef(l_0))
  expect_equal(stats::coef(fit_cl$survival_fit_all$glm_fit), stats::coef(fit_0$survival_fit_all$glm_fit))
  se_cl <- sqrt(diag(l_cl$varFix)); se_0 <- sqrt(diag(l_0$varFix))
  expect_false(isTRUE(all.equal(se_cl, se_0)))
  expect_gt(se_cl[["time_in_episode:gap"]], se_0[["time_in_episode:gap"]])
  newd <- fd$long_data[fd$long_data$id %in% unique(fd$long_data$id)[1:5] & fd$long_data$time_in_episode <= 0.2, ]
  p_cl <- predict(fit_cl, newd, prediction_time = 0.2, horizon = 1)
  p_0 <- predict(fit_0, newd, prediction_time = 0.2, horizon = 1)
  expect_equal(p_cl, p_0)
  expect_output(print(fit_cl), "robust, clustered by id")
})
