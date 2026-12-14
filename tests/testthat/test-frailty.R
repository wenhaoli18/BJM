# A gamma frailty in the survival sub-model of recurrent episodes
# (survivalSub(... + frailty(id)), updateFrailty(), and the predictions that
# average over it).

make_frailty_fixture <- function(n = 150, seed = 21) {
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
      y <- rnorm(length(tv), 5 + rnorm(1, 0, 0.4) + 0.4 * G - 0.5 * G * tie, 0.4)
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
  long_fit <- longitudinalSub(b$long_data[b$long_data$event_any == 1, ],
                              bio ~ time_in_episode + age + gap + gap:time_in_episode,
                              ~ time_in_episode | episode_id)
  ### two new patients, identical but for their history: in their 3rd
  ### episode, just started, after two short or two long episodes
  open <- data.frame(id = c(901, 902), episode = 3, episode_id = factor(c("901:3", "902:3")),
                     t = 0, time_in_episode = 0, bio = 5.3, age = 70, gap = NA_real_,
                     event_any = 0L, event_type = NA_integer_)
  history <- data.frame(id = rep(c(901, 902), each = 2), gap = c(0.2, 0.3, 4, 5), event_any = 1L,
                        event_type = 0L, age = 70, episode = c(1, 2, 1, 2))
  list(episodes = b$episode_data, long_data = b$long_data, surv_fit = surv_fit, long_fit = long_fit,
       open = open, history = history)
}

fr <- make_frailty_fixture()

test_that("survivalSub() with a frailty term keeps its variance and a baseline with the frailties as offsets", {
  fit <- fr$surv_fit
  cox <- fit$coxph_fit
  expect_false(is.null(fit$frailty))
  expect_equal(fit$frailty$variable, "id")
  expect_equal(fit$frailty$distribution, "gamma")
  ### the variance the final fit was computed at (the last of coxph()'s iterations, as print() shows)
  h <- cox$history[[1]]$history
  expect_equal(fit$frailty$theta, unname(h[nrow(h), 1]))
  expect_equal(fit$frailty$n_groups, length(unique(fr$episodes$id)))

  ### Breslow with the fitted frailties as offsets, by hand
  ed <- fr$episodes
  eta <- c(as.matrix(ed[, c("age", "episode")]) %*% coef(cox)) +
    cox$frail[match(ed$id, sort(unique(ed$id)))]
  times <- sort(unique(ed$gap))
  manual <- cumsum(vapply(times, function(t) sum(ed$gap == t & ed$event_any == 1) / sum(exp(eta[ed$gap >= t])),
                          numeric(1)))
  expect_equal(survival_cum_basehaz(fit)$hazard, manual, tolerance = 1e-10)
  expect_equal(survival_cum_basehaz(fit)$time, times)
  ### survival::basehaz() leaves the frailties out, and is a different (wrong) baseline here
  expect_false(isTRUE(all.equal(basehaz(cox, centered = FALSE)$hazard, manual, tolerance = 0.05)))
  ### a fit without a frailty term is untouched
  plain <- survivalSub(ed, Surv(gap, event_any) ~ age + episode, NULL)
  expect_null(plain$frailty)
  expect_equal(survival_cum_basehaz(plain), basehaz(plain$coxph_fit, centered = FALSE))
  expect_output(print(fit), "Gamma frailty by id")
})

test_that("updateFrailty() on the training episodes reproduces coxph()'s fitted frailties", {
  ### for a gamma frailty coxph() converges to the EM solution, whose
  ### frailties are the log posterior means given the episodes
  ### (the episodes cut short by the end of follow-up count as censored)
  post <- suppressWarnings(updateFrailty(fr$surv_fit, fr$episodes))$frailty$posterior
  frail <- fr$surv_fit$coxph_fit$frail
  groups <- sort(unique(fr$episodes$id))
  expect_lt(max(abs(log(post$mean[match(as.character(groups), post$group)]) - frail)), 1e-3)
})

test_that("updateFrailty() counts events and cumulative hazard per patient", {
  fit <- updateFrailty(fr$surv_fit, fr$history)
  post <- fit$frailty$posterior
  theta <- fr$surv_fit$frailty$theta
  expect_equal(post$group, c("901", "902"))
  expect_equal(post$n_events, c(2, 2))
  expect_equal(post$shape, 1 / theta + c(2, 2))
  lp <- survival_lp(fr$surv_fit, fr$history)
  H0 <- cumulative_baseline_at(survival_cum_basehaz(fr$surv_fit), fr$history$gap)
  expect_equal(post$rate, 1 / theta + c(sum((exp(lp) * H0)[1:2]), sum((exp(lp) * H0)[3:4])))
  ### short earlier episodes: frailer than average; long ones: less frail
  expect_gt(post$mean[1], 1)
  expect_lt(post$mean[2], 1)
  ### an empty history drops what was attached
  expect_null(updateFrailty(fit, fr$history[0, ])$frailty$posterior)
})

test_that("the survival averaged over a gamma frailty is the gamma Laplace transform", {
  for (a in c(0.5, 2, 7)) for (b in c(0.5, 3)) for (x in c(0.1, 1, 4)) {
    numeric_avg <- integrate(function(z) exp(-z * x) * dgamma(z, shape = a, rate = b), 0, Inf)$value
    expect_equal(frailty_survival(x, a, b), numeric_avg, tolerance = 1e-6)
  }
  ### one shape and rate per column (patient); and no frailty is exp(-x)
  x <- matrix(c(0.1, 1, 2, 0.5, 1.5, 3), 3)
  expect_equal(frailty_survival(x, c(2, 5), c(1, 4)),
               cbind((1 + x[, 1] / 1)^-2, (1 + x[, 2] / 4)^-5))
  expect_equal(frailty_survival(x), exp(-x))
  ### a tiny frailty variance is no frailty
  expect_equal(frailty_survival(x, c(1e8, 1e8), c(1e8, 1e8)), exp(-x), tolerance = 1e-6)
})

test_that("marginalT() averages each patient's episode length over their frailty distribution", {
  fit <- updateFrailty(fr$surv_fit, fr$history)
  edges <- c(0, 0.5, 1, 2, 4)
  dens <- marginalT(list(fr$open), fr$long_fit, fit, l_i = edges)
  lp <- survival_lp(fit, fr$open)
  H0 <- cumulative_baseline_at(survival_cum_basehaz(fit), edges)
  post <- fit$frailty$posterior
  for (p in 1:2) {
    S <- (1 + exp(lp[p]) * H0 / post$rate[p])^(-post$shape[p])
    expect_equal(dens[, p], -diff(S), tolerance = 1e-12)
  }
  ### the patient with short earlier episodes is likelier to have a short one now
  expect_gt(dens[1, 1], dens[1, 2])
  ### without a history, both get the population distribution
  dens0 <- marginalT(list(fr$open), fr$long_fit, fr$surv_fit, l_i = edges)
  expect_equal(dens0[, 1], dens0[, 2])
  theta <- fit$frailty$theta
  expect_equal(dens0[, 1], -diff((1 + exp(lp[1]) * H0 * theta)^(-1 / theta)), tolerance = 1e-12)
})

test_that("predictRisk() with the history attached raises the risk after short episodes", {
  fit <- updateFrailty(fr$surv_fit, fr$history)
  r <- predictRisk(fr$open, fr$long_fit, fit, prediction_time = 0, horizon = 1,
                   time_variable = "time_in_episode", survival_variable_all = list(),
                   survival_trans_function = list(), bandcount1 = 20, bandcount2 = 60)
  risk <- r$risk_prob_1 + r$risk_prob_2
  expect_gt(risk[1], risk[2])
  r0 <- predictRisk(fr$open, fr$long_fit, fr$surv_fit, prediction_time = 0, horizon = 1,
                    time_variable = "time_in_episode", survival_variable_all = list(),
                    survival_trans_function = list(), bandcount1 = 20, bandcount2 = 60)
  expect_equal(unname(r0$risk_prob_1[1]), unname(r0$risk_prob_1[2]))
  expect_true(risk[2] < r0$risk_prob_1[2] + r0$risk_prob_2[2] && risk[1] > r0$risk_prob_1[1] + r0$risk_prob_2[1])
})

test_that("predictRecurrentCount() carries the frailty on to later episodes", {
  fit <- updateFrailty(fr$surv_fit, fr$history)
  res <- predictRecurrentCount(fr$open, fr$long_fit, fit, prediction_time = 0, horizon = 4,
                               time_variable = "time_in_episode", n_sim = 400, max_stages = 40,
                               bandcount2 = 40, seed = 1)
  s <- res$summary
  expect_equal(rowSums(s[c("p_count_0", "p_count_1", "p_count_2", "p_count_3plus")]), c(1, 1), tolerance = 1e-12)
  ### the frailer patient (short earlier episodes) recurs more
  expect_gt(s$mean_count[1], s$mean_count[2] + 0.3)
  ### reproducible
  res2 <- predictRecurrentCount(fr$open, fr$long_fit, fit, prediction_time = 0, horizon = 4,
                                time_variable = "time_in_episode", n_sim = 400, max_stages = 40,
                                bandcount2 = 40, seed = 1)
  expect_identical(res$counts, res2$counts)
  ### past the first episode without a history: a warning, and the population frailty
  expect_warning(predictRecurrentCount(fr$open, fr$long_fit, fr$surv_fit, prediction_time = 0, horizon = 4,
                                       time_variable = "time_in_episode", n_sim = 20, max_stages = 40,
                                       bandcount2 = 40, seed = 1),
                 "no earlier episodes")
})

test_that("later episodes are drawn from the conditional hazard by inverting the baseline", {
  cb <- data.frame(hazard = c(0, 0.2, 0.2, 0.5, 1), time = c(0.5, 1, 1.5, 2, 3))
  ### the first time the step function reaches h; past the table, the linear extrapolation
  expect_equal(invert_cum_basehaz(cb, c(0.1, 0.2, 0.3, 1)), c(1, 1, 2, 3))
  slope <- extrapolation_slope(cb)
  expect_equal(invert_cum_basehaz(cb, 1.5), 3 + 0.5 / slope)
  expect_equal(cumulative_baseline_at(cb, invert_cum_basehaz(cb, 1.5)), 1.5)
  ### a flat table never reaches a higher value (lm()'s slope is 0 up to rounding)
  expect_gt(invert_cum_basehaz(data.frame(hazard = c(0.5, 0.5), time = c(1, 2)), 2), 1e10)
  ### E / r inverted has survival exp(-r H(t))
  set.seed(3)
  g <- invert_cum_basehaz(cb, rexp(1e5) / 1.7)
  for (t in c(1, 2, 3)) {
    expect_lt(abs(mean(g <= t) - (1 - exp(-1.7 * cumulative_baseline_at(cb, t)))), 0.006)
  }
})

test_that("unsupported uses of a frailty are errors", {
  ed <- fr$episodes
  expect_error(suppressWarnings(survivalSub(ed, Surv(gap, event_any) ~ age + frailty(id, distribution = "gaussian"), NULL)),
               "Only a gamma frailty")
  expect_error(survivalSub(ed, Surv(gap, event_any) ~ age + frailty(id) + frailty(episode), NULL),
               "at most one frailty term")
  expect_error(updateFrailty(survivalSub(ed, Surv(gap, event_any) ~ age, NULL), fr$history), "no frailty term")
  expect_error(transportBJM(fr$surv_fit, data_target = ed), "frailty")
  expect_error(fitBJM(ed, fr$long_data, Surv(gap, event_any) ~ age + frailty(id),
                      list(bio ~ time_in_episode), list(~ 1 | id), "time_in_episode"),
               "does not support a survival sub-model with a frailty term")
  expect_error(fitBJM(ed, fr$long_data, Surv(gap, event_any) ~ age,
                      list(bio ~ time_in_episode), list(~ 1 | id), "time_in_episode",
                      survival_fit_all = fr$surv_fit),
               "does not support a survival sub-model with a frailty term")
  h <- fr$history
  h$event_any[2] <- 0L
  expect_warning(updateFrailty(fr$surv_fit, h), "censored episodes")
  h$age[1] <- NA
  expect_error(suppressWarnings(updateFrailty(fr$surv_fit, h)), "missing")
})
