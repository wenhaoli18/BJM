# Set columns of a biomarker's prediction rows to fixed values

The prediction code sets the event type to 0 (the first type) or 1 (the
second). If the biomarker's model has the event type among its
covariates as a two-level factor (which
[`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
allows), the code becomes the factor's first or second level, as in
[`glm()`](https://rdrr.io/r/stats/glm.html); set as a number, it made
the model matrix fail with "contrasts apply only to factors". Other
columns, and columns the model has as numbers, are set as they are.

## Usage

``` r
set_fixed_columns(data_i, fixed_values, xlev_i)
```

## Arguments

- data_i:

  Prediction rows for the biomarker.

- fixed_values:

  Named list of the columns' values.

- xlev_i:

  The factor levels of the biomarker's fit, or `NULL`.

## Value

`data_i` with the columns set.
