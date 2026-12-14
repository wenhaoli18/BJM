# Record an event-time cap on fitted sub-models

See
[`cap_event_time()`](https://wenhaoli18.github.io/BJM/reference/cap_event_time.md).

## Usage

``` r
set_event_time_cap(long_fit_all, tau)

set_event_time_cap_glm(survival_fit_all, tau)
```

## Arguments

- long_fit_all:

  A
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  fit.

- tau:

  The cap (nothing is recorded when it is infinite).

- survival_fit_all:

  A
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
  fit.

## Value

The fit, with the cap recorded.
