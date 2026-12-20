# One replicate of the interval-censoring simulation.
#   Rscript run.R <seed> [cr]
# Without "cr": the article's design (300 subjects, visits every 1-3 years,
# about 38% right-censored), fit by
#   em_cc        fitBJM() exact EM, detected subjects only (the default)
#   em_all       exact EM with the right-censored subjects (default cap)
#   em_all_nocap exact EM with the right-censored subjects, event_time_cap = Inf
#   sem_cc       fitBJM(method = "sem"), detected subjects only
#   sem_all      method = "sem", include_right_censored = TRUE
# With "cr": competing risks (simulate_interval_cr() of the package tests,
# 400 subjects), em_cc only. Writes results/raw/<design>_<seed>.csv.
suppressMessages(devtools::load_all("../..", quiet = TRUE))
args <- commandArgs(TRUE)
seed <- as.integer(args[1])
cr <- length(args) > 1 && args[2] == "cr"
dir.create("results/raw", showWarnings = FALSE, recursive = TRUE)
one <- function(fit, label, terms) {
  lf <- fit$long_fit_all$lfit[[1]]
  if (!is.null(fit$pooled)) {
    p <- fit$pooled$pooled[[1]]
    est <- p$estimate
    se <- p$std_error
  } else {
    est <- nlme::fixef(lf)
    se <- sqrt(diag(stats::vcov(lf)))
  }
  if (!is.null(fit$survival_fit_all$glm_fit) && !is.null(fit$survival_fit_all$glm_fit$refit_info)) {
    g <- fit$survival_fit_all$glm_fit
    est <- c(est, stats::coef(g))
    se <- c(se, sqrt(diag(g$refit_info$vcov)))
  }
  data.frame(seed = seed, method = label, term = terms, est = unname(est), se = unname(se))
}
if (!cr) {
  source("dgm.R")
  st <- simulate_study(300, seed)
  fit_one <- function(...) suppressMessages(suppressWarnings(fitBJM(
    st$surv, st$long, Surv(L, R, type = "interval2") ~ x, event_time = "Tev",
    long_sub_fixed = y ~ year + Tev + x, long_sub_random = ~ year | id, time_variable = "year", ...)))
  terms <- c("int", "year", "Tev", "x")
  out <- rbind(one(fit_one(), "em_cc", terms),
               one(fit_one(include_right_censored = TRUE), "em_all", terms),
               one(fit_one(include_right_censored = TRUE, event_time_cap = Inf), "em_all_nocap", terms),
               one(fit_one(method = "sem", seed = seed), "sem_cc", terms),
               one(fit_one(method = "sem", include_right_censored = TRUE, seed = seed), "sem_all", terms))
  write.csv(out, sprintf("results/raw/main_%03d.csv", seed), row.names = FALSE)
} else {
  src <- readLines("../../tests/testthat/test-survivalSubInterval.R")
  i <- grep("^simulate_interval_cr <- function", src)
  eval(parse(text = src[i:(i + which(src[(i + 1):length(src)] == "}")[1])]))
  st <- simulate_interval_cr(400, seed)
  fit <- suppressMessages(fitBJM(st$surv, st$long, Surv(L, R, type = "interval2") ~ x, type ~ Tev + x,
                                 event_time = "Tev", long_sub_fixed = y ~ year + Tev + type + x,
                                 long_sub_random = ~ year | id, time_variable = "year"))
  out <- one(fit, "em_cc", c("int", "year", "Tev", "type", "x", "g_int", "g_T", "g_x"))
  write.csv(out, sprintf("results/raw/cr_%03d.csv", seed), row.names = FALSE)
}
