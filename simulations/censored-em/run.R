## One replicate of the simulation for fitBJM(method = "em").
## Usage: Rscript run.R <seed> <method,method,...>
## Methods: cc_<form> (usual fit, events only), em_<form> (fitBJM, exact EM),
##          sem_<form> (fitBJM, method = "sem"), known_<form> (every subject's
##          true event time revealed: the best a fit to censored data can do).
## Forms: lin, linc (linear in min(T, 6)), exp5 (exp(-T/5)), exp5c (exp(-min(T, 6)/5)),
##        ns (natural spline in min(T, 6)).
suppressMessages(library(BJM)); source("dgm.R")
options(BJM.check_complete_case = FALSE, BJM.check_extrapolation = FALSE, warn = -1)
args <- commandArgs(TRUE); seed <- as.integer(args[1]); methods_run <- strsplit(args[2], ",")[[1]]
n_train <- 500; n_test <- 800; W <- 2; LMs <- c(1, 2, 3)
set.seed(seed)
tr <- gen(n_train, 2, 6); te <- gen(n_test, Inf, Inf, id0 = 1e5)
invisible(gen(n_train, 30, 30, id0 = 5e5))  # keeps the random-number stream of the reported runs
NS <- "splines::ns(pmin(years, 6), knots = c(1, 2.5), Boundary.knots = c(0, 6))"
forms <- list(
  lin   = y ~ year + x + years + years:year,
  linc  = y ~ year + x + I(pmin(years, 6)) + year:I(pmin(years, 6)),
  exp5  = y ~ year + x + I(exp(-years / 5)) + I(year * exp(-years / 5)),
  exp5c = y ~ year + x + I(exp(-pmin(years, 6) / 5)) + I(year * exp(-pmin(years, 6) / 5)),
  ns    = as.formula(sprintf("y ~ year + x + %s + year:%s", NS, NS)))
rand <- ~ year | id
surv_fit <- survivalSub(tr$surv, Surv(years, status) ~ x, NULL)
fit_method <- function(m) {
  how <- sub("_.*", "", m); f <- forms[[sub("^[a-z]+_", "", m)]]
  switch(how,
    cc = longitudinalSub(list(tr$long[tr$long$status == 1, ]), list(f), list(rand)),
    known = { d <- tr$long; d$years <- d$true_T; longitudinalSub(list(d), list(f), list(rand)) },
    em = fitBJM(tr$surv, tr$long, Surv(years, status) ~ x, f, rand, "year",
                survival_fit_all = surv_fit)$long_fit_all,
    sem = fitBJM(tr$surv, tr$long, Surv(years, status) ~ x, f, rand, "year",
                 survival_fit_all = surv_fit, method = "sem", seed = seed)$long_fit_all)
}
TE <- lapply(LMs, function(L) {
  ids <- te$surv$id[te$surv$true_T > L]
  h <- te$long[te$long$id %in% ids & te$long$year <= L, ]; h$years <- NA
  tr_risk <- vapply(ids, function(i) true_risk(te$long[te$long$id == i, ], te$surv$x[te$surv$id == i], L, W), 0)
  list(ids = ids, h = h, true = tr_risk, y = te$surv$true_T[match(ids, te$surv$id)] <= L + W)
})
res <- list()
for (m in methods_run) {
  t0 <- Sys.time(); lf <- fit_method(m); tfit <- as.numeric(Sys.time() - t0, units = "secs")
  for (k in seq_along(LMs)) {
    L <- LMs[k]; d <- TE[[k]]
    r <- predictRisk(list(d$h), lf, surv_fit, prediction_time = L, horizon = W, time_variable = "year",
                     survival_variable_all = NULL, survival_trans_function = NULL,
                     bandcount1 = 10, bandcount2 = 30)$risk_prob_1[as.character(d$ids)]
    res[[length(res) + 1]] <- data.frame(seed = seed, method = m, L = L, n = length(d$ids),
      obs = mean(d$y), true = mean(d$true), pred = mean(r), PT = mean(r) / mean(d$true),
      slope = unname(coef(lm(d$true ~ r))[2]), rmse = sqrt(mean((r - d$true)^2)),
      cor = cor(r, d$true), tfit = tfit)
  }
}
dir.create("out", showWarnings = FALSE)
saveRDS(do.call(rbind, res), sprintf("out/r_%d_%s.rds", seed, gsub(",", "-", args[2])))
