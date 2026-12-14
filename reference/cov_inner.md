# Inner products with the inverse of a factored covariance

\\a^\top \Sigma^{-1} e_k\\ for every column \\e_k\\ of `E`, with
\\\Sigma\\ factored by
[`cov_factor()`](https://wenhaoli18.github.io/BJM/reference/cov_factor.md)
(see there for the Woodbury form).

## Usage

``` r
cov_inner(fac, a, E)
```

## Arguments

- fac:

  The result of
  [`cov_factor()`](https://wenhaoli18.github.io/BJM/reference/cov_factor.md).

- a:

  A vector of length `N`.

- E:

  An `N x m` matrix (or a vector).

## Value

A vector of length `m`; `NA` if the covariance is not positive definite.
