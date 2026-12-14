## Summarize the pbc3 cross-validation of run.R. For each model and landmark,
## over the out-of-fold predictions of one repetition (all 5 folds):
##   ratio  = mean predicted 3-year risk of death / Aalen-Johansen cumulative
##            incidence of death (transplant competing) among the subjects
##            event-free at the landmark
##   auc, brier = IPCW time-dependent AUC and Brier score for death, as in
##            performancePlot()
## then the mean and standard deviation over the repetitions.
##
## Usage: Rscript summarize.R [results directory]
args <- commandArgs(TRUE)
indir <- if (length(args) >= 1) args[1] else "results"
suppressMessages(library(BJM))
library(survival)
horizon <- 3
files <- list.files(indir, "^cv_r[0-9]+_f[0-9]+\\.rds$", full.names = TRUE)
res <- lapply(files, readRDS)
pred <- do.call(rbind, lapply(res, `[[`, "predictions"))
info <- do.call(rbind, lapply(res, `[[`, "info"))

aj_death <- function(time, status, cause, s) {
  state <- factor(ifelse(status == 1, cause, 0), levels = 0:2)
  fit <- survfit(Surv(time - s, state) ~ 1)
  summary(fit, times = horizon, extend = TRUE)$pstate[, which(fit$states == "1")]
}
cells <- split(pred, list(pred$rep, pred$model, pred$landmark), drop = TRUE)
by_rep <- do.call(rbind, lapply(cells, function(d) {
  s <- d$landmark[1]
  observed <- aj_death(d$time, d$status, d$cause, s)
  m <- BJM:::performance_metrics(d$risk1, d$time, d$status, d$cause, 1, s, horizon)
  data.frame(rep = d$rep[1], model = d$model[1], landmark = s, n = nrow(d), folds = length(unique(d$fold)),
             predicted = mean(d$risk1), observed = observed, ratio = mean(d$risk1) / observed,
             auc = m$auc, brier = m$brier)
}))
by_rep <- by_rep[order(by_rep$model, by_rep$landmark, by_rep$rep), ]
rownames(by_rep) <- NULL
stopifnot(all(by_rep$folds == 5))

summary_of <- function(v) {
  out <- aggregate(by_rep[[v]], by_rep[c("model", "landmark")], function(x) c(mean = mean(x), sd = stats::sd(x)))
  data.frame(out[c("model", "landmark")], out$x)
}
tab <- Reduce(function(a, b) merge(a, b, by = c("model", "landmark")),
              lapply(c("ratio", "auc", "brier"), function(v) {
                s <- summary_of(v)
                names(s)[3:4] <- paste0(v, c("", "_sd"))
                s
              }))
tab$repetitions <- as.vector(table(by_rep$model, by_rep$landmark)[cbind(tab$model, as.character(tab$landmark))])
models <- c("usual_lin", "usual_exp5", "em_lin", "em_exp5", "em_ns", "sem_exp5", "sem_exp5_nocap")
tab <- tab[order(match(tab$model, models), tab$landmark), ]
rownames(tab) <- NULL
dir.create(indir, showWarnings = FALSE)
utils::write.csv(by_rep, file.path(indir, "by_repetition.csv"), row.names = FALSE)
utils::write.csv(tab, file.path(indir, "summary.csv"), row.names = FALSE)

wide <- function(v, digits) {
  w <- reshape(tab[c("model", "landmark", v)], idvar = "model", timevar = "landmark", direction = "wide")
  w[-1] <- round(w[-1], digits)
  w
}
cat("\nPredicted / observed 3-year cumulative incidence of death (mean over repetitions)\n")
print(wide("ratio", 3), row.names = FALSE)
cat("\nSD over repetitions\n")
print(wide("ratio_sd", 3), row.names = FALSE)
cat("\nAUC\n")
print(wide("auc", 3), row.names = FALSE)
cat("\nBrier score\n")
print(wide("brier", 4), row.names = FALSE)
cat("\nFit time (seconds, mean over folds), EM iterations and failures\n")
print(aggregate(cbind(seconds, iterations) ~ model, info, mean, na.action = na.pass), row.names = FALSE)
cat(sprintf("failed fits: %d; EM fits that did not converge: %d\n", sum(!is.na(info$error)),
            sum(info$converged %in% FALSE)))
