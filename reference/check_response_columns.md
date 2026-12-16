# Check that each biomarker's response column is present

Errors if a data frame of `data_predict_all` has no column for the
response of its biomarker. A biomarker that was not measured has the
column, with `NA`.

## Usage

``` r
check_response_columns(data_predict_all, response_names)
```

## Arguments

- data_predict_all:

  List of data frames, one per biomarker.

- response_names:

  Response column of each biomarker
  ([`longitudinal_response_names()`](https://wenhaoli18.github.io/BJM/reference/longitudinal_response_names.md)).
