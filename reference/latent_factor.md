# Low-rank factor of the ordinal latent scores' covariance

Writes `cov` as \\L L^T + I\\ when `cov - I` has rank at most
`max_rank`: one or two ordinal random effects, as seen through the
patient's ordinal rows. Returns `NULL` (use `pmvnorm()`) otherwise,
including when `cov - I` is not positive semi-definite (the latent
residual variance is then not 1).

## Usage

``` r
latent_factor(cov, max_rank = 2)
```

## Arguments

- cov:

  Covariance of the ordinal latent scores.

- max_rank:

  Largest rank to factor.

## Value

For rank at most one the vector \\l\\ (all zero for rank zero); for rank
two the two-column matrix \\L\\; or `NULL`.
