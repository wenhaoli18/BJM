# Time after which the sub-models no longer depend on the event time

With
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)'s
`event_time_cap` \\\tau\\, an event time \\T \> \tau\\ enters the
longitudinal sub-model at \\\tau\\, and a backward-time term at
\\\min(T - s, \tau)\\ for a visit at \\s\\ (see
[`capped_model_frame()`](https://wenhaoli18.github.io/BJM/reference/capped_model_frame.md));
the event-type model holds its time effect at `cr_time_cap` or the
event-time cap. Past the returned time, \\f(Y \mid T)\\ and \\P(D \mid
T)\\ are therefore constant in \\T\\, so the part of an integral over
\\T\\ beyond it is the integrand there times the survival probability.

## Usage

``` r
event_time_flat_after(long_fit_all, survival_fit_all, latest_visit)
```

## Arguments

- long_fit_all, survival_fit_all:

  The sub-models.

- latest_visit:

  The latest visit time the longitudinal densities are evaluated at (the
  history, or a predicted biomarker's time).

## Value

A single number, `Inf` if some sub-model has no cap.
