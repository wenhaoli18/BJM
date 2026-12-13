# Time cap of the event-type model

Helpers for
[`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)'s
`cr_time_cap`: the event-type model \\P(D \mid T)\\ uses \\\min(T,
\tau)\\ in place of the survival time \\T\\, so that beyond \\\tau\\ –
by default the largest event time it was fit on – its time effect is
held constant instead of extrapolated. `resolve_cr_time_cap()` turns the
argument into \\\tau\\ (`Inf` when the model does not use the survival
time); `fit_event_type_glm()` fits the model with the survival time
capped at \\\tau\\ (no change to the data when \\\tau\\ is the largest
event time), and every refit of the event-type model goes through it;
`cap_event_type_time()` caps the times at which
[`conditionalDT()`](https://wenhaoli18.github.io/BJM/reference/conditionalDT.md)
evaluates the model.

## Usage

``` r
assert_cr_time_cap(cr_time_cap)

resolve_cr_time_cap(cr_time_cap, form_conditional_cr, time_var, event_times)

fit_event_type_glm(form_conditional_cr, data, time_var, cap)

cap_event_type_time(l_i, survival_fit_all)
```

## Arguments

- cr_time_cap:

  `"auto"`, a positive number or `Inf`.

- form_conditional_cr:

  The event-type formula.

- time_var:

  Name of the survival-time variable.

- event_times:

  The survival times of the subjects the model is fit on (for an
  interval-censored outcome, the right ends of their intervals).

- data:

  Data of the subjects with an event.

- cap:

  A resolved cap, `Inf` or `NULL` for none.

- l_i:

  Times at which the model is evaluated.

- survival_fit_all:

  Output of
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md);
  a fit from an earlier BJM version has no `cr_time_cap` and is not
  capped.
