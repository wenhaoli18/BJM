# Survival averaged over a gamma frailty

`frailty_survival()`: given the conditional cumulative hazard `x` \\=
\Lambda_0(t) e^{lp}\\ (a vector, or a matrix with one column per
patient), the survival probability \\\exp(-x)\\ without a frailty
(`shape = NULL`), or averaged over a gamma(`shape`, `rate`) frailty,
\\(1 + x / \mathrm{rate})^{-\mathrm{shape}}\\, with one shape and rate
per patient. Surviving to time \\s\\ turns the rate into `rate` \\+
x(s)\\, so the survival from \\s\\ on is
`frailty_survival(x(t) - x(s), shape, rate + x(s))`.

## Usage

``` r
frailty_survival(x, shape = NULL, rate = NULL)

frailty_params(survival_fit_all, newdata)

frailty_params_subset(params, cols)

frailty_cum_basehaz_at(survival_fit_all, newdata, time)

cum_basehaz_by_strata(survival_fit_all, strata, time)
```

## Arguments

- survival_fit_all:

  Output of
  [`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md).

- newdata:

  One row per patient.

- params:

  Output of `frailty_params()`.

- cols:

  Indices of the patients to keep.

- time:

  Times, one per row of `newdata`.

- strata:

  Each patient's stratum, from
  [`survival_patient_strata()`](https://wenhaoli18.github.io/BJM/reference/survival_accessors.md).

## Functions

- `frailty_params()`: Each patient's frailty distribution (shape and
  rate), from the history attached by
  [`updateFrailty()`](https://wenhaoli18.github.io/BJM/reference/updateFrailty.md)
  or the population distribution for a patient without one; `NULL`
  without a frailty term.

- `frailty_params_subset()`: The patients in `cols` of `params`.

- `frailty_cum_basehaz_at()`: Baseline cumulative hazard at `time` for
  each row of `newdata`, in its own stratum.

- `cum_basehaz_by_strata()`: Baseline cumulative hazard at `time`, in
  the stratum `strata` (`NULL`: not stratified); `time` may be a matrix
  with one row per element of `strata`.
