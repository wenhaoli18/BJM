# Data-generating model of the interval-censoring article (simulate_study()).
simulate_study <- function(n, seed) {
  set.seed(seed)
  x <- rnorm(n)
  T <- (-log(runif(n)) / (0.05 * exp(0.5 * x)))^(1 / 1.5)
  # true_T is kept only to check the methods below; a real study does not have it
  surv <- data.frame(id = seq_len(n), x = x, L = NA_real_, R = NA_real_, true_T = T)
  long <- vector("list", n)
  for (i in seq_len(n)) {
    visits <- c(0, cumsum(runif(20, 1, 3)))
    visits <- visits[visits < runif(1, 4, 15)]
    if (T[i] > max(visits)) {                 # not detected: right-censored
      surv$L[i] <- max(visits)
      seen <- visits
    } else {                                  # detected at the next visit
      k <- findInterval(T[i], visits)
      surv$L[i] <- visits[k]
      surv$R[i] <- visits[k + 1]
      seen <- visits[visits <= T[i]]
    }
    b <- rnorm(2, 0, c(0.5, 0.1))
    long[[i]] <- data.frame(id = i, year = seen, x = x[i],
                            y = 1 + 0.3 * seen - 0.2 * T[i] + 0.4 * x[i] +
                              b[1] + b[2] * seen + rnorm(length(seen), 0, 0.3))
  }
  list(surv = surv, long = do.call(rbind, long))
}
