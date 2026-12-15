# A censored subject's frailty distribution in the EM

With a gamma frailty in the survival sub-model, the length of a censored
episode beyond its censoring time \\C\\ has the hazard of its patient's
frailty \\Z_i\\ given all of the patient's episodes, this one censored
at \\C\\: gamma with shape \\1/\theta + D_i\\ and rate \\1/\theta +
H_i\\ (\\D_i\\ events, cumulative hazard \\H_i\\), as
[`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
stores it for its training patients (`$frailty$training`). The censored
episode's own exposure up to \\C\\ is already in \\H_i\\, so \\P(T \> t
\mid T \> C) = (1 + r (\Lambda_0(t) - \Lambda_0(C)) /
\mathrm{rate})^{-\mathrm{shape}}\\.

## Usage

``` r
censored_frailty_params(survival_fit_all, data_survival)
```

## Arguments

- survival_fit_all:

  The survival sub-model.

- data_survival:

  One row per subject (episode).

## Value

`NULL` without a frailty term; otherwise a list with `shape` and `rate`,
one per row of `data_survival` (`NA` for a patient the survival
sub-model was not fit on).
