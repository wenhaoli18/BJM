# Tables from results/eval4_*.rds: mean over replicates (standard error),
# paired differences against the shared frailty (and of the gap history
# against the frailty, and of each fitBJM() arm, `_em`, against the same
# model fit to the episodes that ended), and the fits; one section per
# setting and number of training patients.
# Usage: Rscript summarize4.R > results/eval4_summary.txt
ms <- function(x) sprintf("%.3f (%.3f)", mean(x), sd(x) / sqrt(length(x)))
files <- list.files("results", "^eval4_S[0-9]_r[0-9]+.*\\.rds$", full.names = TRUE)
all <- lapply(files, function(f) {
  x <- readRDS(f)
  if (is.null(x$n_train)) x$n_train <- 2000
  x$group <- if (x$n_train == 2000) x$setting else sprintf("%s, %d training patients", x$setting, x$n_train)
  x
})
arms <- c("current", "frailty", "shared", "oracle", "gaphist", "gaphist_both")
keep <- c(arms, paste0(arms, "_em"))
pairs <- c(lapply(c("current", "frailty", "oracle"), function(m) c("shared", m)),
           lapply(c("current", "frailty", "oracle", "gaphist", "gaphist_both"), function(m) paste0(c("shared", m), "_em")),
           list(c("gaphist_em", "frailty_em"), c("gaphist_both_em", "gaphist_em")),
           lapply(arms, function(m) c(paste0(m, "_em"), m)))
### the fitBJM() runs record more about the fits than the earlier ones
bind <- function(xs, what) {
  d <- lapply(xs, function(x) x[[what]])
  cols <- unique(unlist(lapply(d, names)))
  do.call(rbind, lapply(d, function(z) { for (v in setdiff(cols, names(z))) z[[v]] <- NA; z[cols] }))
}
for (s in sort(unique(vapply(all, `[[`, "", "group")))) {
  xs <- Filter(function(x) x$group == s, all)
  cnt <- bind(xs, "count"); rk <- bind(xs, "risk"); info <- bind(xs, "info")
  meths <- intersect(keep, unique(cnt$method))
  cat("\n================", s, ":", paste(vapply(meths, function(m) sprintf("%s %d", m, length(unique(cnt$rep[cnt$method == m]))),
                                              ""), collapse = ", "), "replicates ================\n")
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
    for (p in Filter(function(p) all(p %in% meths), pairs)) {
      a <- merge(cnt[cnt$discharge == k & cnt$method == p[1], c("rep", "slope_mc", "auc_death")],
                 cnt[cnt$discharge == k & cnt$method == p[2], c("rep", "slope_mc", "auc_death")], by = "rep")
      b <- merge(rk[rk$discharge == k & rk$method == p[1], c("rep", "slope_readm", "auc_readm")],
                 rk[rk$discharge == k & rk$method == p[2], c("rep", "slope_readm", "auc_readm")], by = "rep")
      cat(sprintf("   %-10s - %-10s: count slope %s   next-event slope %s   next-event AUC %s   death AUC %s\n",
                  p[1], p[2], ms(a$slope_mc.x - a$slope_mc.y), ms(b$slope_readm.x - b$slope_readm.y),
                  ms(b$auc_readm.x - b$auc_readm.y), ms(a$auc_death.x - a$auc_death.y)))
    }
  }
  cat("-- fits (mean over replicates) --\n")
  num <- intersect(c("age", "sex", "episode", "theta", "long_gap", "long_score", "G11", "G11_unc", "em_iterations",
                     "fit_secs", "n_censored"), names(info))
  print(aggregate(info[, num], list(method = info$method), mean, na.rm = TRUE), digits = 3)
  for (m in intersect(c("shared", "shared_em"), unique(info$method))) {
    sh <- info[info$method == m, ]
    cat(sprintf("   %s: correction %s; frailty_score kept in %d of %d, its coefficient %s\n", m,
                paste(names(table(sh$correction, useNA = "ifany")), table(sh$correction, useNA = "ifany"), collapse = ", "),
                sum(!is.na(sh$long_score)), nrow(sh),
                paste(sprintf("%.2f", range(sh$long_score, na.rm = TRUE)), collapse = " to ")))
  }
  em <- info[grepl("_em$", info$method), ]
  if (nrow(em)) {
    cat(sprintf("   fitBJM(): %d of %d fits converged\n", sum(em$em_converged %in% TRUE), nrow(em)))
    w <- em[!is.na(em$fit_warnings) & nzchar(em$fit_warnings), ]
    for (i in seq_len(nrow(w))) cat(sprintf("   warning, %s replicate %d: %s\n", w$method[i], w$rep[i], w$fit_warnings[i]))
  }
}
