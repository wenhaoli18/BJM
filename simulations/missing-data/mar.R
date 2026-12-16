## Values missing at random given another biomarker: is a fit without
## imputation still right?
##
## Run with BJM installed:
##   Rscript mar.R > results/mar.txt
## (about a minute on three cores; set CORES to change)
##
## Two biomarkers whose random effects are correlated (the intercepts at
## -0.6); the second is missing at a visit with probability
## plogis(2.5 * (y1 - 1)), where y1 is the first biomarker at that visit
## (about a third of its values). Whether a value is missing then depends
## only on what is observed (missing at random), but on another biomarker.
## 400 subjects, all with an event (no censoring), 20 data sets. The second
## biomarker's fixed effects and the correlation of the random intercepts
## are compared with those of the fit to the complete data set, for
## - longitudinalSub() without imputation (one mixed model per biomarker),
## - longitudinalSub() after multiple imputation with method = "mixed",
##   pooled with poolLongitudinalSub(),
## - fitBJM(), which fits the biomarkers jointly.
suppressMessages(library(BJM))
library(survival)
library(parallel)
cores <- as.integer(Sys.getenv("CORES", "3"))

sd_b <- c(0.6, 0.15, 0.4, 0.1)
cor_b <- diag(4)
cor_b[1, 2] <- cor_b[2, 1] <- 0.2
cor_b[3, 4] <- cor_b[4, 3] <- 0.1
cor_b[1, 3] <- cor_b[3, 1] <- -0.6
cor_b[2, 4] <- cor_b[4, 2] <- 0.3
chol_b <- chol(diag(sd_b) %*% cor_b %*% diag(sd_b))

simulate <- function(n) {
  age <- rnorm(n)
  sex <- rbinom(n, 1, 0.5)
  T <- (-log(runif(n)) / (0.06 * exp(0.5 * age - 0.4 * sex)))^(1 / 1.5)   # Weibull
  b <- matrix(rnorm(4 * n), n) %*% chol_b
  do.call(rbind, lapply(seq_len(n), function(i) {
    s <- seq(0, 12, by = 0.5)
    s <- s[s < T[i]]
    data.frame(id = i, year = s, years = T[i], status = 1, age = age[i], sex = sex[i],
               y1 = 1.0 + 0.30 * s + 0.2 * age[i] - 0.10 * T[i] - 0.02 * s * T[i] +
                 b[i, 1] + b[i, 2] * s + rnorm(length(s), 0, 0.3),
               y2 = 3.5 - 0.15 * s - 0.1 * sex[i] + 0.08 * T[i] + 0.005 * s * T[i] +
                 b[i, 3] + b[i, 4] * s + rnorm(length(s), 0, 0.25))
  }))
}

fixed <- list(y1 = y1 ~ year + age + years + years:year, y2 = y2 ~ year + sex + years + years:year)
random <- list(y1 = ~ year | id, y2 = ~ year | id)
terms <- c("(Intercept)", "year", "sex", "years", "year:years")
estimates <- function(f) {
  b <- nlme::fixef(f$lfit[[2]])
  c(b[terms], cor_intercepts = cov2cor(f$Sigma_fit)[1, 3])
}

one <- function(r) {
  set.seed(r)
  d <- simulate(400)
  first <- d[!duplicated(d$id), ]
  m <- d
  m$y2[runif(nrow(m)) < plogis(2.5 * (m$y1 - 1))] <- NA
  imputed <- imputeLongitudinal(m, fixed, random, time_variable = "year", impute = "multiple",
                                n_imputations = 5, seed = r)
  pooled <- poolLongitudinalSub(lapply(imputed$data_fit_all_list,
                                       function(x) longitudinalSub(x, fixed, random)))
  em <- fitBJM(first, m, Surv(years, status) ~ age + sex, fixed, random, time_variable = "year")
  complete <- estimates(longitudinalSub(d, fixed, random))
  rbind(no_imputation = estimates(longitudinalSub(m, fixed, random)) - complete,
        mixed_imputation = estimates(pooled$long_fit_all) - complete,
        fitBJM = estimates(em$long_fit_all) - complete,
        missing_share = mean(is.na(m$y2)))
}
res <- mclapply(1:20, one, mc.cores = cores)

cat(sprintf("Share of the second biomarker's values missing: %.2f\n\n",
            mean(sapply(res, function(x) x["missing_share", 1]))))
cat("Difference from the complete-data fit, mean (standard error) over 20 data sets:\n")
for (method in c("no_imputation", "mixed_imputation", "fitBJM")) {
  x <- t(sapply(res, function(r) r[method, ]))
  cat(sprintf("\n%s\n", method))
  print(signif(rbind(mean = colMeans(x), se = apply(x, 2, sd) / sqrt(nrow(x))), 2))
}
