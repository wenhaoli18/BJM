# Ordinal box probabilities with two random effects

The two-dimensional version of
[`box_prob_quadrature()`](https://wenhaoli18.github.io/BJM/reference/box_prob_quadrature.md):
for each column \\k\\, \\\log P(lower \< m + L u + e \le upper)\\ with
\\u \sim N(0, I_2)\\ and \\e \sim N(0, I)\\. Newton's method finds the
mode of the log-concave integrand and its curvature for all columns at
once, which place an `n_nodes` x `n_nodes` product Gauss-Hermite grid.
With 12 nodes the error of the log probability was below \\10^{-4}\\ in
every check (random intercept and slope with intercept variances up to
4, 2 to 10 rows), against up to \\1.4 \times 10^{-3}\\ for
[`mvtnorm::pmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/pmvnorm.html)
with its default settings.

## Usage

``` r
box_prob_quadrature2(m, lower, upper, L, n_nodes = 12)
```

## Arguments

- m, lower, upper:

  Matrices, one row per ordinal observation and one column per
  evaluation.

- L:

  The two-column matrix from
  [`latent_factor()`](https://wenhaoli18.github.io/BJM/reference/latent_factor.md).

- n_nodes:

  Number of quadrature nodes.

## Value

A vector of log probabilities.
