# Bias, empirical SD, mean SE and 95% coverage, from results/raw/ (written
# by run.R) if present, else from the combined results/replicates_*.csv.
truth <- c(int = 1, year = 0.3, Tev = -0.2, type = 0.5, x = 0.4, g_int = -1, g_T = 0.3, g_x = 0.5, back = 1.5)
for (design in c("main", "cr", "sat")) {
  f <- list.files("results/raw", sprintf("^%s_", design), full.names = TRUE)
  r <- if (length(f) > 0) {
    do.call(rbind, lapply(f, read.csv))
  } else if (file.exists(sprintf("results/replicates_%s.csv", design))) {
    read.csv(sprintf("results/replicates_%s.csv", design))
  } else next
  r$truth <- truth[r$term]
  s <- do.call(rbind, lapply(split(r, list(r$method, r$term), drop = TRUE), function(d) data.frame(
    design = design, method = d$method[1], term = d$term[1], n = nrow(d),
    rel_bias = (mean(d$est) - d$truth[1]) / abs(d$truth[1]), emp_sd = stats::sd(d$est),
    mean_se = mean(d$se), coverage = mean(abs(d$est - d$truth) < 1.96 * d$se))))
  s <- s[order(s$term, s$method), ]
  print(s, digits = 3, row.names = FALSE)
  write.csv(s, sprintf("results/summary_%s.csv", design), row.names = FALSE)
}
