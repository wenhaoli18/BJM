# Filter longitudinal data down to a single patient

Shared helper for the conditional densities
([`conditionalYT()`](https://wenhaoli18.github.io/BJM/reference/conditionalYT.md),
[`conditionalYDT()`](https://wenhaoli18.github.io/BJM/reference/conditionalYDT.md),
their copula versions and
[`linked_long_terms()`](https://wenhaoli18.github.io/BJM/reference/linked_long_terms.md)):
each biomarker's measurements of one patient ID, i.e. the patient's rows
of that biomarker's data whose response is not missing. A biomarker the
patient has no measurement of contributes no rows, so the density is
that of the measurements the patient has: the joint distribution of the
random effects integrates out those of the unmeasured biomarker. (The
row
[`drop_missing_longitudinal()`](https://wenhaoli18.github.io/BJM/reference/drop_missing_longitudinal.md)
keeps for such a patient has a missing response and is skipped here.) A
patient without any measurement gets empty data frames, whose density is
1.

## Usage

``` r
select_patient_longitudinal_data(
  data.long,
  num,
  num_i,
  n_longitudinal,
  time_variable,
  response_names = NULL
)
```

## Arguments

- response_names:

  Each biomarker's response column
  ([`longitudinal_response_names()`](https://wenhaoli18.github.io/BJM/reference/longitudinal_response_names.md));
  `NULL` takes every row of the patient.

## Value

A list with `rep_num_i_list`, `data_num_i_list` and `rows`, the indices
of the rows used in each biomarker's data frame.
