# Subtract the frailty score's variance from the random-effects covariance

`Sigma - correction` (`method = "exact"`): the error of the frailty
score adds to the random intercepts only, so only their (co)variances
are corrected. If that is not positive definite with a margin (its
smallest eigenvalue at least 1\\ as when the random intercept and slope
were estimated almost perfectly correlated – the variances are corrected
and the random effects' correlations kept instead
(`"correlations kept"`): `S Sigma S` with `S` the diagonal matrix of
\\\sqrt{1 - c\_{ii} / \Sigma\_{ii}}\\, positive definite whenever
`Sigma` is. A variance the correction would take below 1\\
(`"floored"`);
[`longitudinalSubFrailty()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSubFrailty.md)
drops such a biomarker's score before it gets here.

## Usage

``` r
frailty_corrected_sigma(Sigma, correction)
```

## Value

A list with `Sigma` and `method`.
