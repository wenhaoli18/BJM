# Data-generating process copied from vignettes/articles/recurrent-events.Rmd
# (BJM 0.3.2), with the frailty SD as an argument and the true frailty kept.
# The gap's effect on the labs stops growing at 12 months, the longest
# follow-up, as fitBJM() assumes beyond the last follow-up time (results
# simulated before this cap: see README.md).
# frailty_dist = "gamma": the gap hazard is multiplied by Z ~ gamma with mean 1
# and variance `frailty_sd` (so frailty_sd plays theta), and `frailty` = log Z.
# `link`: how much the biomarker's level rises per unit of the log frailty.
simulate_patient <- function(id, follow_up = c(6, 12), max_episodes = 12, frailty_sd = 1,
                             frailty_dist = "lognormal", link = 0.8) {
  age <- rnorm(1, 70, 8); sex <- rbinom(1, 1, 0.5); age_c <- (age - 70) / 10
  frailty <- if (frailty_dist == "lognormal") rnorm(1, 0, frailty_sd) else
    log(rgamma(1, shape = 1 / frailty_sd, rate = 1 / frailty_sd))
  u0 <- rnorm(1, 0, 0.5) + link * frailty; u1 <- rnorm(1, 0, 0.3)
  end_of_follow_up <- if (is.null(follow_up)) Inf else runif(1, follow_up[1], follow_up[2])
  stay <- function() max(0.08, rexp(1, 1 / 0.25))        # months in hospital

  start <- 0; stay_before <- stay(); k <- 0
  events <- list(); labs <- list(); starts <- numeric(0)
  repeat {
    k <- k + 1; starts[k] <- start
    gap <- (-log(runif(1)) / (0.25 * exp(0.3 * age_c + 0.3 * sex + 0.25 * (k - 1) + frailty)))^(1 / 1.2)
    dies <- rbinom(1, 1, plogis(-2 + 0.5 * gap + 0.3 * age_c + 0.3 * (k - 1)))
    end <- start + gap
    censored <- end > end_of_follow_up
    stop_time <- if (censored) end_of_follow_up else end

    t <- c(start - stay_before * c(0.7, 0.3), start)
    j <- 1
    while (start + 0.5 * j < stop_time) { t <- c(t, start + 0.5 * j); j <- j + 1 }
    g <- min(gap, 12)              # a longer episode's labs look like those of one of 12 months
    mean_lab <- 5 + u0 + (-0.3 + u1) * (t - start) + 0.4 * g - 0.5 * g * (t - start) +
      0.05 * age_c + 0.2 * sex
    labs[[k]] <- data.frame(id = id, t = t, biomarker = rnorm(length(t), mean_lab, 0.4))

    row <- function(time, status, discharge = NA_real_)
      data.frame(id = id, time = time, status = status, discharge = discharge, age = age, sex = sex)
    if (censored) { events[[k]] <- row(end_of_follow_up, 0L); break }
    if (dies == 1) { events[[k]] <- row(end, 2L); break }
    next_stay <- stay()
    events[[k]] <- row(end, 1L, discharge = end + next_stay)
    if (end + next_stay >= end_of_follow_up || k >= max_episodes) break
    start <- end + next_stay; stay_before <- next_stay
  }
  list(events = do.call(rbind, events), labs = do.call(rbind, labs), starts = starts,
       frailty = frailty)
}

# Gap-history covariates, as in the article's "When patients differ" section
add_gap_history <- function(ev) {
  start <- c(0, head(ev$discharge, -1))
  log_gap <- log(ev$time - start)
  n <- nrow(ev)
  ev$first <- as.numeric(seq_len(n) == 1)
  ev$mean_log_gap <- c(0, cumsum(log_gap)[-n] / seq_len(n - 1))
  ev
}

# A patient's data up to their k-th discharge (as in the article), plus the
# observed outcome in the next `window` months.
history_at_discharge <- function(p, k, window = 6) {
  now <- p$starts[k]
  ev <- p$events[seq_len(k - 1), ]
  last <- data.frame(id = p$events$id[1], time = now + 0.001, status = 0L, discharge = NA_real_,
                     age = p$events$age[1], sex = p$events$sex[1])
  e <- p$events
  obs_count <- sum(e$status == 1 & e$time > now & e$time <= now + window)
  obs_death <- any(e$status == 2 & e$time > now & e$time <= now + window)
  nxt <- e[e$time > now, ][1, ]
  list(events = rbind(ev, last), labs = p$labs[p$labs$t <= now, ],
       obs_count = obs_count, obs_death = obs_death, frailty = p$frailty,
       next_gap = nxt$time - now, next_status = nxt$status)
}

make_training <- function(n, frailty_sd, seed, ...) {
  set.seed(seed)
  cohort <- lapply(seq_len(n), simulate_patient, frailty_sd = frailty_sd, ...)
  events <- do.call(rbind, lapply(cohort, `[[`, "events"))
  ### the true log frailty, for the oracle arm
  events$b <- vapply(cohort, `[[`, numeric(1), "frailty")[events$id]
  labs <- do.call(rbind, lapply(cohort, `[[`, "labs"))
  events <- do.call(rbind, lapply(split(events, events$id), add_gap_history))
  rownames(events) <- NULL
  list(events = events, labs = labs, frailty = vapply(cohort, `[[`, numeric(1), "frailty"))
}
