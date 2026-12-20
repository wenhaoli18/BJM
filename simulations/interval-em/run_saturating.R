# One replicate of the saturating design.
#   Rscript run_saturating.R <seed>
# 300 subjects, Weibull PH event times with x, visits every 0.5-1.5 years,
# follow-up ending uniformly on (4, 15) years. The biomarker depends on the
# time to the event through a term that fades away from it:
#   y = 1 + 0.3 t + 1.5 exp(-(T - t) / 3) + 0.4 x + random intercept and slope + noise,
# so a right-censored subject's unknown T matters little once it is far
# beyond follow-up. Fit by em_cc, em_all and em_all_nocap (see run.R).
# Writes results/raw/sat_<seed>.csv.
suppressMessages(devtools::load_all("../..", quiet = TRUE))
seed <- as.integer(commandArgs(TRUE)[1])
set.seed(seed)
n <- 300
x <- rnorm(n)
T <- (-log(runif(n)) / (0.05 * exp(0.5 * x)))^(1 / 1.5)
s <- data.frame(id = seq_len(n), x = x, L = NA_real_, R = NA_real_)
long <- vector("list", n)
for (i in seq_len(n)) {
  visits <- c(0, cumsum(runif(20, 0.5, 1.5)))
  visits <- visits[visits < runif(1, 4, 15)]
  if (T[i] > max(visits)) {
    s$L[i] <- max(visits); seen <- visits
  } else {
    k <- findInterval(T[i], visits)
    s$L[i] <- visits[k]; s$R[i] <- visits[k + 1]; seen <- visits[visits <= T[i]]
  }
  b <- rnorm(2, 0, c(0.5, 0.1))
  long[[i]] <- data.frame(id = i, year = seen, x = x[i],
    y = 1 + 0.3 * seen + 1.5 * exp(-(T[i] - seen) / 3) + 0.4 * x[i] + b[1] + b[2] * seen +
      rnorm(length(seen), 0, 0.3))
}
long <- do.call(rbind, long)
terms <- c("int", "year", "back", "x")
out <- list()
for (cfg in list(list("em_cc", FALSE, NULL), list("em_all", TRUE, NULL), list("em_all_nocap", TRUE, Inf))) {
  fit <- suppressMessages(suppressWarnings(fitBJM(s, long, Surv(L, R, type = "interval2") ~ x,
    event_time = "Tev", long_sub_fixed = y ~ year + I(exp(-(Tev - year) / 3)) + x,
    long_sub_random = ~ year | id, time_variable = "year",
    include_right_censored = cfg[[2]], event_time_cap = cfg[[3]])))
  lf <- fit$long_fit_all$lfit[[1]]
  out[[cfg[[1]]]] <- data.frame(seed = seed, method = cfg[[1]], term = terms,
    est = unname(nlme::fixef(lf)), se = unname(sqrt(diag(vcov(lf)))))
}
dir.create("results/raw", showWarnings = FALSE, recursive = TRUE)
write.csv(do.call(rbind, out), sprintf("results/raw/sat_%d.csv", seed), row.names = FALSE)
