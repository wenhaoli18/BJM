# Patients whose survival covariates are missing

The covariates of the survival sub-model (and, with competing risks, of
the event-type model) are read from each patient's first row of
`data_predict_all[[1]]`. A missing value there leaves the patient
without a prediction (`NA`), whatever their measurements.
`warn_missing_survival_covariates()` says so: a patient whose only
covariate rows also lacked a covariate of the longitudinal sub-model
used to be reported as "predicted from the survival sub-model alone" and
then got `NA` without explanation.

## Usage

``` r
missing_survival_covariates(data_predict_all, long_fit_all, survival_fit_all)

warn_missing_survival_covariates(
  data_predict_all,
  long_fit_all,
  survival_fit_all
)
```

## Value

`missing_survival_covariates()`: a list with `ids` (the patients, as
character) and `vars` (the covariates missing for them).
