# Warn when the event-type model has few events of one type

With fewer than `min_events` events of one type the event-type model
cannot estimate how the chance of that type changes (with time or
covariates), whatever its form; see
[`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md).

## Usage

``` r
warn_few_event_type(glm_fit, min_events = 10)
```

## Arguments

- glm_fit:

  The fitted event-type model.

- min_events:

  Threshold.
