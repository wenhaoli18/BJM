## Summarize count.R: per repetition (both landmarks pooled), for the number
## of new lesions in the year: mean predicted against observed, the
## calibration slope (linear regression of the observed count on the
## expected count), the AUC of P(>= 1 new lesion) and of P(>= 2) ranked by
## the expected count, and for death in the year the AUC of P(death); then
## the mean and standard deviation over the repetitions, and
## patient-bootstrap intervals of the differences between the methods.
## Usage: Rscript summarize_count.R [output directory]
args <- commandArgs(TRUE)
outdir <- if (length(args) >= 1) args[1] else "results"
res <- readRDS(file.path(outdir, "count_predictions.rds"))
auc <- function(p, y) {
  r <- rank(p); n1 <- sum(y); n0 <- sum(1 - y)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
methods <- c("bjm", "frail", "shared", "pois", "poish")
metrics <- function(d, m) {
  mu <- d[[paste0(m, "_mean")]]; ge1 <- d[[paste0(m, "_ge1")]]; pd <- d[[paste0(m, "_death")]]
  c(n = nrow(d), observed = mean(d$n_new), predicted = mean(mu),
    slope = unname(stats::coef(stats::lm(d$n_new ~ mu))[2]),
    auc_ge1 = auc(ge1, as.integer(d$n_new >= 1)), auc_ge2 = auc(mu, as.integer(d$n_new >= 2)),
    auc_death = if (all(is.na(pd))) NA else auc(pd, d$death))
}
by_rep <- do.call(rbind, lapply(split(res, res$rep), function(d) do.call(rbind, lapply(methods, function(m)
  data.frame(rep = d$rep[1], method = m, t(metrics(d, m)))))))
write.csv(by_rep, file.path(outdir, "count_by_repetition.csv"), row.names = FALSE)
keys <- c("observed", "predicted", "slope", "auc_ge1", "auc_ge2", "auc_death")
summ <- stats::aggregate(by_rep[keys], by_rep["method"], function(x) c(mean = mean(x), sd = stats::sd(x)))
summ <- do.call(data.frame, summ)
write.csv(summ, file.path(outdir, "count_summary.csv"), row.names = FALSE)
print(summ, digits = 3)

## bootstrap of the patients, on each episode's predictions averaged over the repetitions
key <- paste(res$s, res$id, res$episode)
cols <- grep("_(mean|ge1|death)$", names(res), value = TRUE)
avg <- stats::aggregate(res[c("n_new", "death", cols)], list(key = key), mean)
avg$id <- res$id[match(avg$key, key)]
rows_of <- split(seq_len(nrow(avg)), avg$id)
set.seed(1)
cmp <- list(c("frail", "bjm"), c("shared", "bjm"), c("frail", "poish"), c("bjm", "pois"))
boot <- replicate(1000, {
  i <- unlist(rows_of[sample(names(rows_of), replace = TRUE)], use.names = FALSE)
  d <- avg[i, ]
  unlist(lapply(cmp, function(cc) {
    a <- metrics(d, cc[1]); z <- metrics(d, cc[2])
    v <- c(slope = a[["slope"]] - z[["slope"]], auc_ge1 = a[["auc_ge1"]] - z[["auc_ge1"]],
           auc_ge2 = a[["auc_ge2"]] - z[["auc_ge2"]], auc_death = a[["auc_death"]] - z[["auc_death"]])
    stats::setNames(v, paste(cc[1], "minus", cc[2], names(v), sep = "_"))
  }))
})
ci <- data.frame(difference = rownames(boot), t(apply(boot, 1, stats::quantile, c(0.025, 0.5, 0.975), na.rm = TRUE)),
                 check.names = FALSE)
ci <- ci[!grepl("poish_auc_death|pois_auc_death", ci$difference), ]
write.csv(ci, file.path(outdir, "count_differences.csv"), row.names = FALSE)
print(ci, digits = 3, row.names = FALSE)
