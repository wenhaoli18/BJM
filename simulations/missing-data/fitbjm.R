## Missing biomarker values in fitBJM(), without imputation: how far do the
## predictions move from those of the complete-data fit?
##
## Run with BJM installed:
##   Rscript fitbjm.R > results/summary.txt
## (about a minute on three cores; set CORES to change)
##
## All 312 pbc3 patients, the 143 censored included, two biomarkers (serBilir,
## albumin), no competing risks. Three ways of deleting values, 20 random
## deletions each:
##   visits15:   15% of the visits miss each biomarker (independently);
##   patients30: 30% of the patients never had albumin;
##   patients50: 50% of the patients never had albumin.
## Each incomplete data set is fit with fitBJM() as it is, and the 2-year
## risks at year 3 of the 245 patients event-free then, each predicted from
## their complete history, are compared with those of the complete-data fit
## (mean absolute difference). Also reported: the albumin random-intercept
## variance, the albumin event-time coefficient (of exp(-years / 5), the form
## of vignette("BJM-intro")) and the correlation of the bilirubin and albumin
## random intercepts.
suppressMessages(library(BJM))
library(survival)
library(parallel)
cores <- as.integer(Sys.getenv("CORES", "3"))

data(pbc3)
first <- pbc3[!duplicated(pbc3$id), ]
fixed <- list(serBilir = serBilir ~ age + sex + year * I(exp(-years / 5)),
              albumin  = albumin  ~ age + sex + year * I(exp(-years / 5)))
random <- list(serBilir = ~ year | id, albumin = ~ year | id)
surv <- Surv(years, status3) ~ age + sex
history3 <- pbc3[pbc3$id %in% first$id[first$years > 3] & pbc3$year <= 3, ]
history3$years <- NA

summarise <- function(f) c(albumin_intercept_var = f$long_fit_all$Sigma_fit[3, 3],
                           albumin_event_time = nlme::fixef(f$long_fit_all$lfit[[2]])[["I(exp(-years/5))"]],
                           cor_intercepts = cov2cor(f$long_fit_all$Sigma_fit)[1, 3])
risk_2y <- function(f) {
  predict(f, newdata = history3, prediction_time = 3, horizon = 2,
          bandcount1 = 40, bandcount2 = 160)$risk_prob_1
}

fit_complete <- fitBJM(first, pbc3, surv, fixed, random, time_variable = "year")
risk_complete <- risk_2y(fit_complete)

scenarios <- c("visits15", "patients30", "patients50")
jobs <- expand.grid(rep = 1:20, scenario = scenarios, stringsAsFactors = FALSE)
one <- function(j) {
  scenario <- jobs$scenario[j]
  set.seed(1000 * match(scenario, scenarios) + jobs$rep[j])
  d <- pbc3
  if (scenario == "visits15") {
    for (b in c("serBilir", "albumin")) d[[b]][sample(nrow(d), round(0.15 * nrow(d)))] <- NA
  } else {
    share <- if (scenario == "patients30") 0.3 else 0.5
    d$albumin[d$id %in% sample(first$id, round(share * nrow(first)))] <- NA
  }
  f <- suppressWarnings(fitBJM(first, d, surv, fixed, random, time_variable = "year"))
  data.frame(scenario = scenario, rep = jobs$rep[j],
             prediction_error = mean(abs(risk_2y(f) - risk_complete)), t(summarise(f)))
}
res <- do.call(rbind, mclapply(seq_len(nrow(jobs)), one, mc.cores = cores))

cat(sprintf("%d patients event-free at year 3; mean complete-data 2-year risk %.3f\n",
            length(risk_complete), mean(risk_complete)))
cat("Complete data:\n")
print(round(summarise(fit_complete), 4))
cat("\nMeans over 20 deletions:\n")
out <- aggregate(cbind(prediction_error, albumin_intercept_var, albumin_event_time, cor_intercepts) ~ scenario,
                 res, mean)
print(out[match(scenarios, out$scenario), ], digits = 3, row.names = FALSE)
cat("\nLargest prediction error per scenario:\n")
print(tapply(res$prediction_error, res$scenario, max)[scenarios], digits = 3)
