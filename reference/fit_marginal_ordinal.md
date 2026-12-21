# Fit the marginal model for a single ordinal/categorical biomarker

Fits a cumulative link mixed model (probit link) via
[`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html), used as
the marginal model for a categorical biomarker in the Gaussian-copula
extension of
[`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
(see
[`longitudinalSubCopula()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSubCopula.md)).
The probit link is used specifically (rather than the more common logit)
because it integrates directly with the latent-Gaussian-score
representation the copula extension relies on: the underlying continuous
latent variable implied by a probit cumulative link model is, by
construction, Gaussian, which is exactly the representation needed to
fold a categorical biomarker into the same random-effects covariance
structure as the continuous biomarkers.

This follows the classical two-stage IFM (Inference Functions for
Margins; Joe 2005) strategy already used throughout `BJM`: fit each
biomarker's marginal model separately first (here, exactly as
[`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html) does for
continuous biomarkers), then re-estimate the joint random-effects
covariance across all biomarkers afterwards (see
[`longitudinalSubVarCopula()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSubVarCopula.md)).

`clmm()` maximizes its Laplace approximation with
[`nlminb()`](https://rdrr.io/r/stats/nlminb.html), whose default limit
of 150 iterations stopped a fit with a random slope far from the
maximum, without a warning (on `pbc3`, edema with `~ year | id`:
log-likelihood -1051 against -991, random-intercept standard deviation
1.05 against 2.31). The fit therefore goes on until
[`nlminb()`](https://rdrr.io/r/stats/nlminb.html) converges, from the
first start that gets there:

1.  inside
    [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)'s
    stochastic EM, the previous iteration's fit (see
    [`local_clmm_warm_starts()`](https://wenhaoli18.github.io/BJM/reference/local_clmm_warm_starts.md)),
    for 300 iterations (on `pbc3` most such fits needed 23-239, but a
    few over 1,000);

2.  `clmm()`'s own start, with
    [`nlminb()`](https://rdrr.io/r/stats/nlminb.html)'s 150 iterations,
    so a fit that converges there is `clmm()`'s default fit;

3.  with more than one random effect, the fit with a random intercept
    only (its thresholds, coefficients and standard deviation; each
    other random effect's standard deviation is 1 / its standard
    deviation in the data, and the correlations 0), for 300 iterations:
    on `pbc3` it needed 195 where `clmm()`'s own start needed 810, but
    for albumin in thirds (`~ year | id`, the subjects with an event)
    919 where `clmm()`'s own start needed 130;

4.  on from the attempt with the highest log-likelihood, for up to 2,000
    iterations.

A fit that still does not converge gives a warning. The inner updates of
the random effects warn whenever the line search tries a step at which
they fail, which is harmless; they are kept quiet.

## Usage

``` r
fit_marginal_ordinal(fixed_formula, random_formula, data)
```

## Value

A fitted [`ordinal::clmm`](https://rdrr.io/pkg/ordinal/man/clmm.html)
object.
