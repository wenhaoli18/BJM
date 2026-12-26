# Event times drawn within cells of the event-time grid

For draws that fell in finite cells \\(a, b\]\\ of the event-time grid:
event times from the survival sub-model given \\a \< T \le b\\. The
baseline cumulative hazard is inverted
([`invert_cum_basehaz()`](https://wenhaoli18.github.io/BJM/reference/invert_cum_basehaz.md))
at a draw from its distribution between \\H_0(a)\\ and \\H_0(b)\\.
Within the follow-up the Breslow baseline is a step function, so the
draws are the cell's event times, each with its probability; beyond it
they are spread over the cell by the extrapolated baseline. They used to
be uniform over the cell, which put some in a stretch without events
(e.g. from the last event time to the last follow-up time), where the
survival sub-model has none. With a frailty, the draws are given `z`
(one per draw) or else averaged over the patient's frailty distribution
(see
[`frailty_params()`](https://wenhaoli18.github.io/BJM/reference/frailty_survival.md)).
A cell without probability gives a uniform draw over it.

## Usage

``` r
draw_within_cells(setup, patient, lower, upper, z = NULL)
```

## Arguments

- setup:

  Output of
  [`conditional_survival_setup()`](https://wenhaoli18.github.io/BJM/reference/conditional_survival_setup.md).

- patient:

  The patient's index in `setup$lp`.

- lower, upper:

  The cells' edges, one pair per draw (finite).

- z:

  Optional frailty values, one per draw.

## Value

One event time per draw.
