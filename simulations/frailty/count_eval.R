# Evaluation harness for the count prediction at the 2nd / 3rd discharge.
suppressPackageStartupMessages(library(BJM))
source("dgp.R")

auc <- function(score, y) {
  y <- as.logical(y); ok <- !is.na(score) & !is.na(y)
  score <- score[ok]; y <- y[ok]
  n1 <- sum(y); n0 <- sum(!y)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(score)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

fit_models <- function(tr, gap_history = FALSE, frailty = FALSE) {
  built <- suppressMessages(buildRecurrentEpisodes(tr$events, tr$labs, time_variable_long = "t",
                                                   restart_variable = "discharge", lookback = Inf))
  extra <- if (gap_history) " + first + mean_log_gap" else ""
  fr <- if (frailty) " + frailty(id)" else ""
  surv_fit <- survivalSub(built$episode_data,
                          as.formula(paste0("Surv(gap, event_any) ~ age + sex + episode", extra, fr)),
                          as.formula(paste0("event_type ~ gap + age + sex + episode", extra)))
  long_fit <- longitudinalSub(built$long_data[built$long_data$event_any == 1, ],
                              biomarker ~ time_in_episode + age + sex + gap + gap:time_in_episode,
                              ~ time_in_episode | episode_id)
  stay_lengths <- with(tr$events, discharge[status == 1] - time[status == 1])
  list(surv_fit = surv_fit, long_fit = long_fit, stay_lengths = stay_lengths, built = built)
}

make_test <- function(n, frailty_sd, seed, k, ...) {
  set.seed(seed)
  fresh <- lapply(seq_len(n) + 100000, simulate_patient, follow_up = NULL, max_episodes = 60,
                  frailty_sd = frailty_sd, ...)
  reach <- Filter(function(p) length(p$starts) >= k, fresh)
  hs <- lapply(reach, history_at_discharge, k = k)
  for (i in seq_along(hs)) {
    hs[[i]]$events$id <- hs[[i]]$labs$id <- 900000 + i
    hs[[i]]$events$b <- hs[[i]]$frailty
  }
  ev <- do.call(rbind, lapply(hs, `[[`, "events"))
  ev <- do.call(rbind, lapply(split(ev, ev$id), add_gap_history))
  rownames(ev) <- NULL
  labs <- do.call(rbind, lapply(hs, `[[`, "labs"))
  now <- suppressMessages(buildRecurrentEpisodes(ev, labs, time_variable_long = "t",
                                                 restart_variable = "discharge", lookback = Inf))
  ld <- now$long_data
  open <- ld[ld$episode == ave(ld$episode, ld$id, FUN = max), ]
  list(open = open, history = now$episode_data[now$episode_data$event_any == 1, ],
       truth = data.frame(id = 900000 + seq_along(hs),
                          obs_count = vapply(hs, `[[`, numeric(1), "obs_count"),
                          obs_death = vapply(hs, `[[`, logical(1), "obs_death"),
                          frailty = vapply(hs, `[[`, numeric(1), "frailty"),
                          next_gap = vapply(hs, `[[`, numeric(1), "next_gap"),
                          next_status = vapply(hs, function(h) as.numeric(h$next_status), numeric(1))))
}

score <- function(pred_summary, truth) {
  if (!"id" %in% names(pred_summary)) pred_summary$id <- as.numeric(sub(":.*", "", pred_summary[[1]]))
  m <- merge(truth, pred_summary[, setdiff(names(pred_summary), "episode_id")], by = "id")
  slope <- unname(coef(lm(obs_count ~ mean_count, m))[2])
  data.frame(n = nrow(m), mean_obs = mean(m$obs_count), mean_pred = mean(m$mean_count),
             slope = slope,
             auc_ge2 = auc(m$p_ge2, m$obs_count >= 2), auc_death = auc(m$p_death, m$obs_death))
}
