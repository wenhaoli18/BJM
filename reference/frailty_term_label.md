# Frailty term of a survival sub-model

Internal helpers for a gamma frailty in the survival sub-model.
`frailty_term_label()` finds the term
([`frailty()`](https://rdrr.io/pkg/survival/man/frailty.html),
[`frailty.gamma()`](https://rdrr.io/pkg/survival/man/frailty.html),
[`frailty.gaussian()`](https://rdrr.io/pkg/survival/man/frailty.html) or
[`frailty.t()`](https://rdrr.io/pkg/survival/man/frailty.html)) in a
formula; `frailty_setup()` reads what prediction needs off a fitted
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html): the grouping
variable, the variance \\\theta\\, and the Breslow baseline cumulative
hazard *with each group's estimated frailty as an offset*.
[`survival::basehaz()`](https://rdrr.io/pkg/survival/man/basehaz.html)
leaves the frailties out, which on a frailty fit gives a baseline for
the wrong model (in a simulation, a third of the right one).

## Usage

``` r
frailty_term_label(form)

frailty_check_term(form)

frailty_setup(coxph_fit, form)
```
