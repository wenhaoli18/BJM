# Fit a longitudinal sub-model that shares the survival sub-model's frailty

Internal workhorse of `longitudinalSub(frailty = )`. In the
shared-frailty model the biomarker depends on the log frailty \\\log
Z_i\\ of the survival sub-model, \\Y = X\beta + \beta_f \log Z_i + Zb +
\epsilon\\. \\Z_i\\ is unobserved, so the model is fit by regression
calibration: \\\log Z_i\\ is replaced by its expectation given all of
the patient's episodes, \\\psi(a_i) - \log b_i\\ (the digamma function
of the gamma posterior's shape, minus the log of its rate; the column
`frailty_score`), and the variance this leaves out, \\\beta_f^2
\psi'(a_i)\\, is taken off the random intercept's variance, which
absorbed it (\\\psi'\\ is the trigamma function; its mean over the
sub-model's grouping units is used).

## Usage

``` r
longitudinalSubFrailty(
  data_fit_all,
  long_sub_fixed,
  long_sub_random,
  biomarker_type,
  frailty
)
```

## Value

The `longitudinalSub.BJM` fit, with the corrected `Sigma_fit` and the
element `frailty_link`.
