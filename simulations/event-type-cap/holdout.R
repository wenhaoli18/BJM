## Temporal hold-out on pbc3 for survivalSub(cr_time_cap = ): does holding the
## event-type model's time effect constant beyond the last event time it was
## fit on fix the extrapolation of a linear effect, and how much noise is left
## when one event type has few events?
##
## Run with this branch of BJM installed:
##   Rscript holdout.R > results/summary.txt
## (about 2 minutes on one core)
##
## The follow-up of pbc3 is cut at 3 or 5 years (events after the cut become
## censored at the cut). The event-type model P(D | T) is fit to the cut data
## in three forms:
##   linear: status4 ~ years + age + sex, extrapolated (cr_time_cap = Inf);
##   auto:   the same formula, held constant beyond the last event time
##           (cr_time_cap = "auto", the default);
##   const:  status4 ~ age + sex (no time effect).
## Predicted cumulative incidences of death (status4 = 0) and transplantation
## (status4 = 1) at 8-10 years are compared with the Aalen-Johansen estimate on
## the full follow-up, among the patients event-free at the landmark. To
## isolate the event-type model they come from the survival sub-model alone
## (no biomarker history), through BJM's own marginalT() and conditionalDT();
## the all-cause risk is the same for every form.

suppressMessages({library(BJM); library(survival)})
options(BJM.check_extrapolation = FALSE, BJM.check_complete_case = FALSE)
data(pbc3)
first <- pbc3[!duplicated(pbc3$id), ]

cut_surv <- function(d, cut) {
  d$status3[d$years > cut] <- 0
  d$status4[d$years > cut] <- NA
  d$status5[d$years > cut] <- 0
  d$years <- pmin(d$years, cut)
  d
}
forms <- list(linear = list(f = status4 ~ years + age + sex, cap = Inf),
              auto   = list(f = status4 ~ years + age + sex, cap = "auto"),
              const  = list(f = status4 ~ age + sex, cap = "auto"))
fit_form <- function(surv, spec) suppressWarnings(
  survivalSub(surv, Surv(years, status3) ~ age + sex, spec$f, cr_time_cap = spec$cap))

## observed: Aalen-Johansen on the full data, among those event-free at the landmark
observed_cif <- function(landmark, times, d = first) {
  d <- d[d$years > landmark, ]
  s <- summary(survfit(Surv(years, factor(status5, 0:2)) ~ 1, data = d), times = times, extend = TRUE)
  p <- s$pstate
  colnames(p) <- s$states
  cbind(death = p[, "1"], transplant = p[, "2"])
}
## predicted: mean over `patients` of P(landmark < T <= t, D = d | T > landmark)
## conditionalDT()/marginalT() read only the id variable from the longitudinal fit
long_id <- list(long_sub_random = list(~ year | id))
predicted_cif <- function(sf, patients, landmark, times, n_grid = 400) {
  d <- patients
  d$years <- NA
  d$status4 <- NA
  dl <- list(d)
  S_s <- if (landmark > 0) 1 - BJM:::marginalT(dl, long_id, sf, c(0, landmark))[1, ] else rep(1, nrow(d))
  t(sapply(times, function(t) {
    g <- seq(landmark, t, length.out = n_grid + 1)
    mass <- BJM:::marginalT(dl, long_id, sf, g)
    p <- BJM:::conditionalDT(dl, long_id, sf, (g[-1] + g[-length(g)]) / 2)
    c(death = mean(colSums(p[[1]] * mass) / S_s), transplant = mean(colSums(p[[2]] * mass) / S_s))
  }))
}
summ <- function(x) sprintf("median %.2f, 95%% %.2f-%.2f, within 0.8-1.25: %2.0f%%",
                            median(x, na.rm = TRUE), quantile(x, .025, na.rm = TRUE),
                            quantile(x, .975, na.rm = TRUE), 100 * mean(x > 0.8 & x < 1.25, na.rm = TRUE))

## ---------------------------------------------------------------------------
## 0. The direct computation agrees with predictRisk() for patients without
##    biomarker history (cut at 5 years, linear)
## ---------------------------------------------------------------------------
times <- c(8, 9, 10)
train <- cut_surv(first, 5)
long_train <- pbc3[pbc3$year <= 5, setdiff(names(pbc3), c("years", "status3", "status4", "status5"))]
long_train <- merge(long_train, train[, c("id", "years", "status3", "status4")], by = "id")
long_fit <- suppressWarnings(longitudinalSub(long_train[long_train$status3 == 1, ],
                                             serBilir ~ year + age + sex + years + years:year, ~ year | id))
sf <- fit_form(train, forms$linear)
no_history <- first
no_history$serBilir <- NA
no_history$years <- NA
no_history$status4 <- NA
via_predict <- t(sapply(times, function(h) {
  r <- suppressWarnings(predictRisk(no_history, long_fit, sf, prediction_time = 0, horizon = h,
                                    time_variable = "year", survival_variable_all = list(),
                                    survival_trans_function = list(), bandcount1 = 60, bandcount2 = 60))
  c(death = mean(r$risk_prob_1), transplant = mean(r$risk_prob_2))
}))
cat("0. Check: cut 5, linear, landmark 0, 8/9/10-year CIF\n")
cat("   predictRisk():    death", sprintf("%.4f", via_predict[, 1]), "| transplant", sprintf("%.4f", via_predict[, 2]), "\n")
direct <- predicted_cif(sf, first, 0, times)
cat("   direct (below):   death", sprintf("%.4f", direct[, 1]), "| transplant", sprintf("%.4f", direct[, 2]), "\n")

## ---------------------------------------------------------------------------
## 1. Point estimates: predicted / observed 8/9/10-year cumulative incidence
## ---------------------------------------------------------------------------
cat("\n1. Predicted / observed 8/9/10-year cumulative incidence\n")
for (cut in c(3, 5, Inf)) {
  s <- cut_surv(first, cut)
  for (lm in c(0, 3, 5)) {
    if (lm >= cut) next
    pts <- first[first$years > lm, ]
    obs <- observed_cif(lm, times)
    for (nm in names(forms)) {
      pr <- predicted_cif(fit_form(s, forms[[nm]]), pts, lm, times)
      r <- pr / obs
      cat(sprintf("%-9s (transplants %2d, deaths %3d) landmark %g  %-6s death %s | transplant %s | all-cause %s\n",
                  if (is.finite(cut)) sprintf("cut %g", cut) else "full data",
                  sum(s$status4 == 1, na.rm = TRUE), sum(s$status4 == 0, na.rm = TRUE), lm, nm,
                  paste(sprintf("%.2f", r[, 1]), collapse = " "), paste(sprintf("%.2f", r[, 2]), collapse = " "),
                  paste(sprintf("%.2f", rowSums(pr) / rowSums(obs)), collapse = " ")))
    }
  }
}

## ---------------------------------------------------------------------------
## 2. Noise with few events: bootstrap refits (subjects resampled), 10-year
##    cumulative incidence predicted for the original patients
## ---------------------------------------------------------------------------
cat("\n2. Bootstrap (400 refits): predicted / observed 10-year cumulative incidence\n")
set.seed(20261213)
B <- 400
obs0 <- observed_cif(0, 10)
obs3 <- observed_cif(3, 10)
pts3 <- first[first$years > 3, ]
for (cut in c(3, 5, Inf)) {
  res <- lapply(forms, function(f) matrix(NA, B, 4, dimnames = list(NULL, c("tx0", "death0", "tx3", "death3"))))
  n_tx <- integer(B)
  for (b in seq_len(B)) {
    s <- first[sample(nrow(first), replace = TRUE), ]
    s$id <- seq_len(nrow(s))
    s <- cut_surv(s, cut)
    n_tx[b] <- sum(s$status4 == 1, na.rm = TRUE)
    for (nm in names(forms)) {
      sf <- tryCatch(fit_form(s, forms[[nm]]), error = function(e) NULL)
      if (is.null(sf)) next
      p0 <- predicted_cif(sf, first, 0, 10, n_grid = 200)
      p3 <- predicted_cif(sf, pts3, 3, 10, n_grid = 200)
      res[[nm]][b, ] <- c(p0[, "transplant"] / obs0[, "transplant"], p0[, "death"] / obs0[, "death"],
                          p3[, "transplant"] / obs3[, "transplant"], p3[, "death"] / obs3[, "death"])
    }
  }
  cat(sprintf("\n%s: transplants per bootstrap sample median %d (range %d-%d)\n",
              if (is.finite(cut)) sprintf("cut %g", cut) else "full data", median(n_tx), min(n_tx), max(n_tx)))
  for (nm in names(forms)) {
    cat(sprintf("  %-6s transplant, landmark 0: %s\n", nm, summ(res[[nm]][, "tx0"])))
    cat(sprintf("  %-6s death,      landmark 0: %s\n", nm, summ(res[[nm]][, "death0"])))
    cat(sprintf("  %-6s transplant, landmark 3: %s\n", nm, summ(res[[nm]][, "tx3"])))
    cat(sprintf("  %-6s death,      landmark 3: %s\n", nm, summ(res[[nm]][, "death3"])))
  }
}

## ---------------------------------------------------------------------------
## 3. Borrowing from an external cohort: a random half of pbc3 is the study
##    (cut at 3 years), the other half, with full follow-up, the external
##    cohort of survivalSubExternal(), which fits the event-type model to both
## ---------------------------------------------------------------------------
cat("\n3. External cohort (200 random splits): predicted / observed 10-year cumulative incidence\n")
set.seed(7)
R <- 200
labels <- c("study only, linear", "study only, auto", "survivalSubExternal(), auto")
res <- lapply(labels, function(m) matrix(NA, R, 6, dimnames = list(NULL, c("tx0", "death0", "all0", "tx3", "death3", "all3"))))
names(res) <- labels
n_tx <- integer(R)
for (r in seq_len(R)) {
  in_study <- seq_len(nrow(first)) %in% sample(nrow(first), nrow(first) / 2)
  study <- cut_surv(first[in_study, ], 3)
  external <- first[!in_study, ]
  n_tx[r] <- sum(study$status4 == 1, na.rm = TRUE)
  fits <- list(fit_form(study, forms$linear), fit_form(study, forms$auto),
               suppressWarnings(survivalSubExternal(study, external, Surv(years, status3) ~ age + sex,
                                                    status4 ~ years + age + sex)))
  for (k in seq_along(labels)) {
    p0 <- predicted_cif(fits[[k]], first, 0, 10, n_grid = 200)
    p3 <- predicted_cif(fits[[k]], pts3, 3, 10, n_grid = 200)
    res[[k]][r, ] <- c(p0[, 2] / obs0[, 2], p0[, 1] / obs0[, 1], sum(p0) / sum(obs0),
                       p3[, 2] / obs3[, 2], p3[, 1] / obs3[, 1], sum(p3) / sum(obs3))
  }
}
cat(sprintf("transplants in the study: median %d (range %d-%d)\n", median(n_tx), min(n_tx), max(n_tx)))
for (m in labels) {
  cat(sprintf("\n%s\n", m))
  for (lm in c(0, 3)) {
    cat(sprintf("  landmark %d, transplant: %s\n", lm, summ(res[[m]][, paste0("tx", lm)])))
    cat(sprintf("  landmark %d, death     : %s\n", lm, summ(res[[m]][, paste0("death", lm)])))
    cat(sprintf("  landmark %d, all-cause : %s\n", lm, summ(res[[m]][, paste0("all", lm)])))
  }
}
