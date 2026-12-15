# Is fitBJM()'s EM with a frailty unbiased when its model is right?
# Recurrent episodes with a gamma frailty (variance 1) on the gap hazard,
# a biomarker that depends on the episode's gap (capped at 8) as the
# backward model says, a random intercept per episode and no competing
# event; each patient's last episode is open at the end of follow-up (2-8
# time units per patient; a third of the episodes). fitBJM() with `frailty(id)`,
# fitBJM() without it, and longitudinalSub() on the episodes that ended.
# 12 replicates of 600 patients; true fixed effects 5, 0, 0.2, 0.3, -0.1 and
# random-intercept SD 0.5.
# Usage: Rscript em_bias.R > results/em_bias.txt (about a minute on 3 cores)
suppressPackageStartupMessages({library(BJM); library(survival); library(parallel)})

simulate <- function(n, theta, seed, cap = 8) {
  set.seed(seed)
  ev <- list(); lab <- list()
  for (id in seq_len(n)) {
    x <- rnorm(1); z <- rgamma(1, 1 / theta, 1 / theta)
    s <- 0; k <- 0; fu <- runif(1, 2, 8)
    repeat {
      k <- k + 1
      G <- (-log(runif(1)) / (0.3 * z * exp(0.4 * x)))^(1 / 1.3)
      end <- min(s + G, fu)
      ### measurements off the episodes' boundaries: buildRecurrentEpisodes()
      ### keeps one at an event time in both episodes
      tv <- s + 0.05 + 0.5 * (0:40); tv <- tv[tv < end]
      Gc <- min(G, cap)
      y <- rnorm(length(tv), 5 + 0.3 * Gc - 0.1 * Gc * (tv - s) + 0.2 * x + rnorm(1, 0, 0.5), 0.4)
      if (length(tv) > 0) lab[[length(lab) + 1]] <- data.frame(id = id, t = tv, bio = y, x = x)
      if (s + G > fu) { ev[[length(ev) + 1]] <- data.frame(id = id, time = fu, status = 0L, x = x); break }
      ev[[length(ev) + 1]] <- data.frame(id = id, time = s + G, status = 1L, x = x)
      if (k >= 15) break
      s <- s + G
    }
  }
  suppressMessages(buildRecurrentEpisodes(do.call(rbind, ev), do.call(rbind, lab), time_variable_long = "t"))
}

LONG_FORM <- bio ~ time_in_episode + x + gap + gap:time_in_episode
one <- function(r, n = 600, theta = 1) {
  b <- simulate(n, theta, 500 + r)
  out <- list()
  for (arm in c("frailty", "none")) {
    form <- if (arm == "frailty") Surv(gap, event_any) ~ x + frailty(id) else Surv(gap, event_any) ~ x
    t0 <- proc.time()[3]
    fit <- suppressWarnings(fitBJM(b$episode_data, b$long_data, form, LONG_FORM, ~ 1 | episode_id,
                                   "time_in_episode", event_time_cap = 8))
    out[[arm]] <- c(nlme::fixef(fit$long_fit_all$lfit[[1]]), sd_b = sqrt(fit$long_fit_all$Sigma_fit[1, 1]),
                    theta = if (arm == "frailty") fit$survival_fit_all$frailty$theta else NA,
                    iter = fit$settings$iterations, secs = unname(proc.time()[3] - t0),
                    n_cens = fit$settings$n_censored, n_ep = nrow(b$episode_data))
  }
  le <- b$long_data[b$long_data$event_any == 1, ]
  lf <- longitudinalSub(le, LONG_FORM, ~ 1 | episode_id)
  out$events_only <- c(nlme::fixef(lf$lfit[[1]]), sd_b = sqrt(lf$Sigma_fit[1, 1]), theta = NA, iter = NA,
                       secs = NA, n_cens = NA, n_ep = NA)
  do.call(rbind, lapply(names(out), function(a) data.frame(rep = r, arm = a, t(out[[a]]), check.names = FALSE)))
}

res <- do.call(rbind, mclapply(1:12, one, mc.cores = 3))
dir.create("results", showWarnings = FALSE)
saveRDS(res, "results/em_bias.rds")
truth <- c(`(Intercept)` = 5, time_in_episode = 0, x = 0.2, gap = 0.3, `time_in_episode:gap` = -0.1, sd_b = 0.5)
cat("Bias over", length(unique(res$rep)), "replicates (standard error of the mean)\n")
for (a in c("frailty", "none", "events_only")) {
  m <- res[res$arm == a, names(truth)]
  cat(sprintf("\n%s\n", a))
  print(data.frame(truth = truth, bias = round(colMeans(m) - truth, 4),
                   se = round(apply(m, 2, sd) / sqrt(nrow(m)), 4),
                   sd = round(apply(m, 2, sd), 4)))
}
f <- res[res$arm == "frailty", ]
cat(sprintf("\nfrailty variance %.2f (truth 1); %.0f episodes per replicate, %.0f open; EM iterations %.1f (frailty), %.1f (none)\n",
            mean(f$theta), mean(f$n_ep), mean(f$n_cens), mean(f$iter), mean(res$iter[res$arm == "none"])))
