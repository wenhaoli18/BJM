# Deprecated functions in BJM

`fitImputedBJM()` was renamed
[`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md): it
fits the whole backward joint model, and with the default
`method = "em"` nothing is imputed. It still works, with a deprecation
warning, and passes its arguments to
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md).

[`fitIntervalBJM()`](https://wenhaoli18.github.io/BJM/reference/fitIntervalBJM.md)
is now `fitBJM(..., event_time = , method = "sem")`; its own page still
describes the stochastic EM. It still works, with a deprecation warning.

`spaghettiPlot()` is now
[`cmtPlot`](https://wenhaoli18.github.io/BJM/reference/cmtPlot.md)`(type = "individual")`,
which can also draw only the patients behind the conditional mean
trajectories. It still works, with a deprecation warning.

## Usage

``` r
fitImputedBJM(...)

spaghettiPlot(
  data_plot_all,
  bio_variable,
  time_variable,
  id_variable = "id",
  survival_variable = NULL,
  event_type_variable = NULL,
  align = c("baseline", "event"),
  n_subjects = NULL,
  smooth = TRUE,
  alpha = 0.3
)
```

## Arguments

- ...:

  Passed to
  [`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md).

- data_plot_all, bio_variable, time_variable, id_variable,
  survival_variable, event_type_variable, align, n_subjects, smooth,
  alpha:

  As for
  [`cmtPlot`](https://wenhaoli18.github.io/BJM/reference/cmtPlot.md).

## Value

The [`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
fit; for `spaghettiPlot()`, the `ggplot` object.
