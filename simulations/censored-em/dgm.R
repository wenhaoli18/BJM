## Forward shared-random-effects joint model: the biomarker trajectory drives the hazard.
## The backward model is misspecified for it, so its f(Y | T) has to be learned from data.
P <- list(b0 = 0, b1 = 0.3, bx = 0.3, sd0 = 1, sd1 = 0.3, sde = 0.5,
          lam = 0.06, alpha = 0.8, gx = 0.5, dt = 0.5)
sim_T <- function(a, c, x, p = P) {
  # hazard lam * exp(gx x + alpha (a + c t)); inverse of the cumulative hazard
  E <- rexp(length(a)); k <- p$lam * exp(p$gx * x + p$alpha * a); r <- p$alpha * c
  arg <- 1 + E * r / k
  t <- ifelse(abs(r) < 1e-8, E / k, ifelse(arg > 0, log(arg) / r, Inf))
  pmin(t, 1e3)
}
gen <- function(n, cens_lo, cens_hi, p = P, id0 = 0) {
  x <- rnorm(n); u0 <- rnorm(n, 0, p$sd0); u1 <- rnorm(n, 0, p$sd1)
  a <- p$b0 + u0 + p$bx * x; c <- p$b1 + u1
  T <- sim_T(a, c, x, p)
  C <- if (is.finite(cens_hi)) runif(n, cens_lo, cens_hi) else rep(Inf, n)
  obs <- pmin(T, C); status <- as.numeric(T <= C)
  surv <- data.frame(id = id0 + seq_len(n), x = x, years = obs, status = status, true_T = T, a = a, c = c)
  long <- do.call(rbind, lapply(seq_len(n), function(i) {
    s <- seq(0, min(obs[i], 40), by = p$dt); s <- s[s < obs[i]]
    data.frame(id = id0 + i, year = s, x = x[i], y = a[i] + c[i] * s + rnorm(length(s), 0, p$sde))
  }))
  long <- merge(long, surv[, c("id", "years", "status", "true_T")], by = "id")
  long <- long[order(long$id, long$year), ]
  list(surv = surv, long = long)
}
## true risk P(T <= s + w | T > s, Y(<= s), x) by importance sampling over the random effects
true_risk <- function(long_i, x, s, w, p = P, nd = 4000) {
  h <- long_i[long_i$year <= s, ]
  Z <- cbind(1, h$year); D <- diag(c(p$sd0^2, p$sd1^2))
  mu0 <- c(p$b0 + p$bx * x, p$b1)
  V <- solve(solve(D) + crossprod(Z) / p$sde^2)
  m <- V %*% (solve(D, mu0) + crossprod(Z, h$y) / p$sde^2)
  B <- MASS::mvrnorm(nd, m, V)
  H <- function(t, a, c) { r <- p$alpha * c; k <- p$lam * exp(p$gx * x + p$alpha * a)
    ifelse(abs(r) < 1e-8, k * t, k * (exp(r * t) - 1) / r) }
  Ss <- exp(-H(s, B[, 1], B[, 2])); Sw <- exp(-H(s + w, B[, 1], B[, 2]))
  sum(Ss - Sw) / sum(Ss)
}
