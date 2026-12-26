# Drop prediction rows with a missing biomarker value or covariate

Shared helper for `predictRisk`, `dynamicPredictionBio`,
`dynamicPredictionBioAll` and the fitting code: a patient's conditional
density only involves the measurements actually observed, so for each
biomarker, rows of its `data_predict_all` element with a missing
response, or a missing covariate/time/ID used by that biomarker's
`long_sub_fixed`/`long_sub_random` formulas, are removed. Previously
such a row put an `NA` into the stacked outcome vector (or misaligned
the design matrix) and made that patient's whole prediction `NA`. The
outcome variables (`survival_variable`: the survival time and, with
competing risks, the event type – see
[`outcome_variables()`](https://wenhaoli18.github.io/BJM/reference/outcome_variables.md))
and `survival_variable_all` are not checked: they are overwritten with
each integration grid point / event type before use, and are unknown
(typically `NA`) for a patient still at risk. The event type used to be
checked, so with the event type in `long_sub_fixed` every at-risk
patient was dropped.

A patient left without any measurement of some biomarker, but with
measurements of another, keeps one row of that biomarker's data, with
its response set to `NA`: their last row whose covariates are complete
(their last row if there is none). The densities skip it
([`select_patient_longitudinal_data()`](https://wenhaoli18.github.io/BJM/reference/select_patient_longitudinal_data.md)),
so the prediction uses the biomarkers the patient has, the unmeasured
biomarker's random effects integrated out by their joint distribution;
the row carries the patient's covariates (those of the survival
sub-model are read from `data_predict_all[[1]]`) and, in
[`select_patient_longitudinal_data_bio()`](https://wenhaoli18.github.io/BJM/reference/select_patient_longitudinal_data_bio.md),
those of a predicted measurement of that biomarker. Such a patient used
to get no prediction. Rows keep their order, and running this on its own
output returns the same data, as `"auto"` bandcount tuning does.

A patient without a measurement of any biomarker is dropped and named in
a warning, and so is one without any row in `data_predict_all[[1]]`
(whose survival covariates are unknown). It is an error if that leaves
no patient at all. With `no_measurement_ok = TRUE`
([`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)),
a patient without a measurement of any biomarker is not reported: it is
predicted from the survival sub-model alone (see
[`prepare_risk_data()`](https://wenhaoli18.github.io/BJM/reference/prepare_risk_data.md)),
and the error needs `n_other` (the patients without any row up to
`prediction_time`, already removed) to be 0 as well. With
`keep_unmeasured = TRUE`
([`dynamicPredictionBio()`](https://wenhaoli18.github.io/BJM/reference/dynamicPredictionBio.md)),
such a patient keeps one row of each biomarker's data, as above, and the
warning says that their prediction uses their covariates alone.

## Usage

``` r
drop_missing_longitudinal(
  data_predict_all,
  long_fit_all,
  survival_variable,
  survival_variable_all,
  no_measurement_ok = FALSE,
  n_other = 0,
  keep_unmeasured = FALSE,
  survival_fit_all = NULL
)
```

## Arguments

- survival_fit_all:

  Optional: the survival sub-model, so that with
  `keep_unmeasured = TRUE` a patient whose survival covariates are
  missing too is not said to be predicted from their covariates: they
  get no prediction, and
  [`warn_missing_survival_covariates()`](https://wenhaoli18.github.io/BJM/reference/missing_survival_covariates.md)
  says so.

## Value

`data_predict_all`, filtered per element.
