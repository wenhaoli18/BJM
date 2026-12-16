# Factor one patient's joint longitudinal covariance for conditionalYTBio()/conditionalYDTBio()

The covariance of the patient's measurements and of the predicted
measurement of `bio_i` at `time_new`, the rows
[`select_patient_longitudinal_data_bio()`](https://wenhaoli18.github.io/BJM/reference/select_patient_longitudinal_data_bio.md)
gives: a biomarker the patient has no measurement of contributes no
rows.

## Usage

``` r
process_variance(
  num_i,
  time_new,
  bio_i,
  data_predict_all,
  long_fit_all,
  time_variable
)
```

## Value

The result of
[`cov_factor()`](https://wenhaoli18.github.io/BJM/reference/cov_factor.md),
or `NA` if the patient has no row at all in `bio_i`'s data.
