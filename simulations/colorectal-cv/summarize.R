## Summarize run.R: for each outcome and method, over the out-of-fold
## predictions of each repetition (all landmarks pooled), the AUC, the Brier
## score, the calibration slope and the mean predicted risk against the
## observed rate; then the mean and standard deviation over the repetitions.
## Usage: Rscript summarize.R [output directory]
args <- commandArgs(TRUE)
outdir <- if (length(args) >= 1) args[1] else "results"
res <- readRDS(file.path(outdir, "predictions.rds"))
auc <- function(p, y) {
  r <- rank(p); n1 <- sum(y); n0 <- sum(1 - y)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
slope <- function(p, y) unname(stats::coef(stats::glm(y ~ stats::qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6)),
                                                      stats::binomial))[2])
by_rep <- do.call(rbind, lapply(split(res, res$rep), function(d) {
  do.call(rbind, lapply(c("any", "death", "new"), function(o) do.call(rbind, lapply(c("bjm", "frail", "shared", "surv", "lr"), function(m) {
    y <- d[[paste0("y_", o)]]; p <- d[[paste0(m, "_", o)]]
    data.frame(rep = d$rep[1], outcome = o, method = m, n = length(y), rate = mean(y), mean_p = mean(p),
               auc = auc(p, y), brier = mean((p - y)^2), slope = slope(p, y))
  }))))
}))
write.csv(by_rep, file.path(outdir, "by_repetition.csv"), row.names = FALSE)
keys <- c("auc", "brier", "slope", "mean_p", "rate")
summ <- stats::aggregate(by_rep[keys], by_rep[c("outcome", "method")], function(x) c(mean = mean(x), sd = stats::sd(x)))
summ <- do.call(data.frame, summ)
write.csv(summ, file.path(outdir, "summary.csv"), row.names = FALSE)
print(summ, digits = 3)

## The AUC differences with a percentile interval from 1,000 bootstrap
## samples of the patients, on each episode's prediction averaged over the
## repetitions (the refitting in each sample is not repeated, so the
## intervals are, if anything, too narrow).
key <- paste(res$s, res$id, res$episode)
cols <- grep("_(any|death|new)$", names(res), value = TRUE)
avg <- stats::aggregate(res[cols], list(key = key), mean)
avg$id <- res$id[match(avg$key, key)]
set.seed(1)
ids <- unique(avg$id)
rows_of <- split(seq_len(nrow(avg)), avg$id)
boot <- do.call(rbind, lapply(c("any", "death", "new"), function(o) {
  y <- avg[[paste0("y_", o)]]
  d <- replicate(1000, {
    i <- unlist(rows_of[as.character(sample(ids, replace = TRUE))], use.names = FALSE)
    a <- function(m) auc(avg[[paste0(m, "_", o)]][i], y[i])
    c(bjm_minus_surv = a("bjm") - a("surv"), bjm_minus_lr = a("bjm") - a("lr"),
      frail_minus_bjm = a("frail") - a("bjm"), shared_minus_bjm = a("shared") - a("bjm"))
  })
  data.frame(outcome = o, comparison = rownames(d), t(apply(d, 1, stats::quantile, c(0.025, 0.5, 0.975))),
             check.names = FALSE)
}))
write.csv(boot, file.path(outdir, "auc_differences.csv"), row.names = FALSE)
print(boot, digits = 3)
