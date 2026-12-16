# Filter longitudinal data down to a single patient, substituting the candidate biomarker prediction value

Shared helper for
[`conditionalYTBio()`](https://wenhaoli18.github.io/BJM/reference/conditionalYTBio.md),
[`conditionalYDTBio()`](https://wenhaoli18.github.io/BJM/reference/conditionalYDTBio.md),
their copula versions and
[`process_variance()`](https://wenhaoli18.github.io/BJM/reference/process_variance.md):
each biomarker's measurements of one patient ID
([`select_patient_longitudinal_data()`](https://wenhaoli18.github.io/BJM/reference/select_patient_longitudinal_data.md)),
and for the biomarker being predicted (`bio_i`), a row at `time_new`
with each candidate value in `Y_all` substituted in turn. That row is a
copy of the patient's last measurement of `bio_i`, or, for a patient
without one, of their last row of its data (kept by
[`drop_missing_longitudinal()`](https://wenhaoli18.github.io/BJM/reference/drop_missing_longitudinal.md)),
so the covariates of the predicted measurement are the patient's latest.

## Usage

``` r
select_patient_longitudinal_data_bio(
  data.long,
  num,
  num_i,
  n_longitudinal,
  time_variable,
  bio_i,
  time_new,
  Y_all,
  long_fit_all
)
```

## Value

A list with `rep_num_i_list`, `data_num_i_list`, and `Y_select_all` (a
matrix of the substituted biomarker values, one column per element of
`Y_all`), or `NULL` if the patient has no row at all in `bio_i`'s data
(caller should skip the patient in that case).
