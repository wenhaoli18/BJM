# Variables of a formula that are functions of the backward time

A variable (a column of the model frame, such as
`I(exp(-(years - year)/2))` or `I(abs(years - year - 2))` from
[`backwardTimeBasis`](https://wenhaoli18.github.io/BJM/reference/backwardTimeBasis.md))
whose expression uses both the event-time variable and the
measurement-time variable is taken to be a function of the backward time
\\u = T - s\\. An interaction of an event-time term with a
measurement-time term (`year:years`) is not: each of its variables uses
only one of the two.

## Usage

``` r
backward_time_variables(terms_i, survival_variable, time_variable)
```

## Arguments

- terms_i:

  A `terms` object (or formula).

- survival_variable:

  Name of the event-time variable.

- time_variable:

  Name of the measurement-time variable.

## Value

Indices into the variables of `terms_i` (the columns of its model
frame), possibly empty.
