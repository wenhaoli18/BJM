# Shared fixture: recurrent episodes whose biomarker shares the survival
# sub-model's gamma frailty (used by test-frailty-link.R and
# test-nextVisitValue.R).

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
