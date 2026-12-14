# The longitudinal log density as a function of the log frailty

With the frailty score a main effect with coefficients \\x\\ (per
observation, \\\beta_f\\ of its biomarker), the log density of a
patient's observations \\y\\ given the event time \\T\\ (and type) and
the log frailty \\c\\ is quadratic in \\c\\: \$\$\ell(T, c) =
\ell_0(T) + c\\ u(T) - c^2 w / 2,\$\$ with \\\ell_0\\ the log density at
\\c = 0\\, \\u(T) = x^\top V^{-1} (y - \mu_0(T))\\ and \\w = x^\top
V^{-1} x\\. This returns \\\ell_0\\ and \\u\\ at every grid point, and
\\w\\, for every patient, built as
[`conditionalYT()`](https://wenhaoli18.github.io/BJM/reference/conditionalYT.md)/[`conditionalYDT()`](https://wenhaoli18.github.io/BJM/reference/conditionalYDT.md)
build the density.

## Usage

``` r
linked_long_terms(
  data_predict_all,
  long_fit_all,
  l_i,
  survival_variable,
  time_variable,
  survival_variable_all,
  survival_trans_function,
  event_type_variable = NULL
)
```

## Arguments

- event_type_variable:

  `NULL` without competing risks, otherwise the event type, whose values
  0 and 1 give the list's two elements.

## Value

A list with `l0` and `u`, each a list of one matrix per event type
(rows: `l_i`, columns: patients; `NA` for a patient without measurements
of every biomarker), `w` (one per patient) and `patient_ids`.
