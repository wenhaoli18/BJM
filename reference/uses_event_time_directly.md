# Does a formula use the event time other than through the backward time?

`TRUE` when a variable of `formula_i` uses the event-time variable
directly without the measurement-time variable (as in `years` or
`log(years)`). The `survival_variable_all` columns are separate columns
and do not count.

## Usage

``` r
uses_event_time_directly(terms_i, survival_variable, time_variable)
```

## Arguments

- terms_i:

  A `terms` object (or formula).

- survival_variable:

  Name of the event-time variable.

- time_variable:

  Name of the measurement-time variable.

## Value

A logical.
