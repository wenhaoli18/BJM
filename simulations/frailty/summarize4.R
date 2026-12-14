# Tables from results/eval4_*.rds: mean over replicates (standard error),
# paired differences against the shared frailty, and the fits; one section
# per setting and number of training patients.
# Usage: Rscript summarize4.R > results/eval4_summary.txt
ms <- function(x) sprintf("%.3f (%.3f)", mean(x), sd(x) / sqrt(length(x)))
files <- list.files("results", "^eval4_S[0-9]_r[0-9]+.*\\.rds$", full.names = TRUE)
all <- lapply(files, function(f) {
  x <- readRDS(f)
  if (is.null(x$n_train)) x$n_train <- 2000
  x$group <- if (x$n_train == 2000) x$setting else sprintf("%s, %d training patients", x$setting, x$n_train)
  x
})
keep <- c("current", "frailty", "shared", "oracle")
bind <- function(xs, what) do.call(rbind, lapply(xs, function(x) x[[what]]))
for (s in sort(unique(vapply(all, `[[`, "", "group")))) {
  xs <- Filter(function(x) x$group == s, all)
  cnt <- bind(xs, "count"); rk <- bind(xs, "risk"); info <- bind(xs, "info")
  meths <- intersect(keep, unique(cnt$method))
  cat("\n================", s, ":", length(unique(cnt$rep)), "replicates ================\n")
  for (k in sort(unique(cnt$discharge))) {
    cat(sprintf("-- discharge %d --\n", k))
    tab <- do.call(rbind, lapply(meths, function(m) {
      a <- cnt[cnt$discharge == k & cnt$method == m, ]; b <- rk[rk$discharge == k & rk$method == m, ]
      data.frame(method = m, n = round(mean(a$n)), obs = round(mean(a$mean_obs), 2), pred = round(mean(a$mean_pred), 2),
                 count_slope_mc = ms(a$slope_mc), auc_ge2 = ms(a$auc_ge2), auc_death6 = ms(a$auc_death),
                 next_slope = ms(b$slope_readm), next_auc = ms(b$auc_readm),
                 next_obs = round(mean(b$obs_readm), 3), next_pred = round(mean(b$pred_readm), 3),
                 death1_slope = ms(b$slope_death))
    }))
    print(tab, row.names = FALSE, right = FALSE)
    if ("shared" %in% meths) for (m in setdiff(meths, "shared")) {
      a <- merge(cnt[cnt$discharge == k & cnt$method == "shared", c("rep", "slope_mc")],
                 cnt[cnt$discharge == k & cnt$method == m, c("rep", "slope_mc")], by = "rep")
      b <- merge(rk[rk$discharge == k & rk$method == "shared", c("rep", "slope_readm")],
                 rk[rk$discharge == k & rk$method == m, c("rep", "slope_readm")], by = "rep")
      cat(sprintf("   shared - %-7s: count slope %s   next-event slope %s\n", m,
                  ms(a$slope_mc.x - a$slope_mc.y), ms(b$slope_readm.x - b$slope_readm.y)))
    }
  }
  cat("-- fits (mean over replicates) --\n")
  num <- c("age", "sex", "episode", "theta", "long_gap", "long_score", "G11", "G11_unc")
  print(aggregate(info[, num], list(method = info$method), mean, na.rm = TRUE), digits = 3)
  sh <- info[info$method == "shared", ]
  if (nrow(sh)) cat("   shared, correction:", paste(names(table(sh$correction, useNA = "ifany")),
                                                   table(sh$correction, useNA = "ifany"), collapse = ", "), "\n")
}
