# Gamma frailty distribution of each group given its episodes

Internal: the shape \\1/\theta + D\\ and rate \\1/\theta + H\\ of each
group's frailty given its episodes, from each episode's group label,
event indicator and cumulative hazard \\\Lambda_0(g) e^{x^\top \beta}\\.
`frailty_training_posterior()` applies it to the episodes the survival
sub-model was fit on (the rows
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) kept), giving
each training patient's frailty given all of their episodes.

## Usage

``` r
frailty_posterior_from(theta, group, status, hazard)

frailty_training_posterior(survival_fit_all, data)
```

## Arguments

- survival_fit_all:

  A
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
  fit with a frailty term.

- data:

  The data it was fit on.

## Value

A data frame with columns `group`, `shape`, `rate`, `n_episodes`,
`n_events` and `mean`.
