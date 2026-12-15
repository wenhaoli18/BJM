# Helpers of a longitudinal sub-model that shares the frailty

Internal steps of
[`longitudinalSubFrailty()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSubFrailty.md),
also used by
[`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) for
`frailty_score` in `long_sub_fixed`. `frailty_link_uses()` checks the
formulas and says which biomarkers use the score;
`frailty_link_add_score()` adds the column `frailty_score` (each row's
patient's \\E\[\log Z_i\]\\ given all of their episodes) to a data
frame; `frailty_link_units()` gives each biomarker's grouping units with
their patient's score and its error variance \\\psi'(a_i)\\;
`frailty_link_flat()` flags, before the fit, the biomarkers over whose
units the score hardly varies; `frailty_link_correct()` takes, after the
fit, the score's error variance off the random intercepts and records
the link, unless a biomarker's correction would take more than 99\\
variance (`unsupported`); `frailty_link_drop()` removes the score from
the formulas of the biomarkers in `drop`.

## Usage

``` r
frailty_link_uses(fixed_list, random_list)

frailty_link_assert_training(frail, label)

frailty_link_add_score(d, label, frail, caller)

frailty_link_units(
  data_norm,
  fixed_list,
  random_list,
  uses,
  frail,
  id,
  exclude = NULL
)

frailty_link_em_units(units, posterior)

frailty_link_flat(units, theta)

frailty_link_flat_message(drop, biomarkers, theta)

frailty_link_unsupported_message(drop, beta, biomarkers, theta)

frailty_link_named(drop, biomarkers)

frailty_link_drop(fixed_list, drop)

frailty_link_correct(fit, units, uses, frail, biomarkers)
```

## Arguments

- fixed_list, random_list:

  Lists of formulas.

- frail:

  The `$frailty` element of the survival sub-model.

- label:

  How to name the frailty's owner in the error.

- d:

  A data frame (anything else is returned as it is).

- caller:

  The function that computes the score, for the errors.

- data_norm:

  One data frame per biomarker, with the score.

- uses:

  Which biomarkers use the score.

- id:

  The grouping variable of the random effects.

- exclude:

  Variables not needed for a row to count (the event time and type,
  unknown for a censored subject).

- units:

  Output of `frailty_link_units()`.

- posterior:

  The EM's posterior over each censored subject's cells
  ([`censored_em()`](https://wenhaoli18.github.io/BJM/reference/censored_em.md)),
  with the log frailty's variance in each.

- theta:

  The frailty's variance.

- drop:

  Which biomarkers to fit without the score.

- biomarkers:

  The biomarkers' names.

- beta:

  The score's coefficient for each biomarker.

- fit:

  The `longitudinalSub.BJM` fit with the score among the covariates.

## Value

`frailty_link_em_units()`: `units`, with a censored subject's variance
averaged over its posterior: given its event time, the score is that of
the cell (see
[`censored_cells()`](https://wenhaoli18.github.io/BJM/reference/censored_cells.md)).

`frailty_link_correct()`: a list with `fit` (with the corrected
`Sigma_fit` and the element `frailty_link`; `NULL` if some biomarker is
`unsupported`), `unsupported` and `beta`.

## Details

Before the fit, the score must vary enough. Over \\N\\ units its
coefficient's standard error is about \\\sqrt{G / (N s^2)}\\, \\s^2\\
the score's variance and \\G\\ the random intercept's; when \\N s^2 \<
\theta\\, a coefficient one standard error from 0 would put all of \\G\\
on the frailty (whose log has variance about \\\theta\\), so the data
cannot tell. This is a frailty variance estimated near 0, where the
score hardly varies (and the fit can fail for want of it).
