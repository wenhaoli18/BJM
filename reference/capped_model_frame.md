# Model frame with the event time held at the cap

The model frame of `terms_i` on `data`, whose event-time column (and
`survival_variable_all` columns) already hold the capped event time
\\\min(t, \tau)\\. When the fit records a measurement-time variable
`lfit_i$event_time_cap_backward`, the columns that are functions of the
backward time \\u = t - s\\ (see
[`backward_time_variables()`](https://wenhaoli18.github.io/BJM/reference/backward_time_variables.md))
are instead evaluated at \\\min(t, s + \tau)\\, i.e. with \\u\\ capped
at \\\tau\\: an event \\T \> \tau\\ keeps the backward-time pattern of
the trajectory up to a backward time \\\tau\\ rather than having \\T -
s\\ shrunk to \\\tau - s\\.

## Usage

``` r
capped_model_frame(terms_i, data, t, lfit_i, survival_variable, ...)
```

## Arguments

- terms_i:

  The fit's terms (or formula).

- data:

  Rows, with the capped event time filled in.

- t:

  The uncapped event time of each row.

- lfit_i:

  The fit (its `event_time_cap` and `event_time_cap_backward`).

- ...:

  Passed to [`model.frame()`](https://rdrr.io/r/stats/model.frame.html)
  (`xlev`).

## Value

A model frame.
