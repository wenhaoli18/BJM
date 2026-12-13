# Refit the event-type model on the target

Refit the event-type model on the target

## Usage

``` r
refit_event_type(source_fit, data_target)
```

## Value

A list with the refit `glm_fit` and its `cr_time_cap`: recomputed from
the target's event times when the source's was `"auto"`, the source's
otherwise.
