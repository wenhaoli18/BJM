# The log frailty given that an event time falls in a cell

Helper for
[`censored_cells()`](https://wenhaoli18.github.io/BJM/reference/censored_cells.md).
Given \\T \> C\\, the frailty \\Z\\ is gamma with shape \\a\\ and rate
\\b\\; given \\T \> t\\ it is gamma with shape \\a\\ and rate \\b + r
H(t)\\, where \\H(t) = \Lambda_0(t) - \Lambda_0(C)\\, so \\E(\log Z \mid
T \> t) = m(t) = \psi(a) - \log(b + r H(t))\\. Given \\T\\ in a cell
\\(t_1, t_2\]\\, the frailty's law is the difference of the two (a
Breslow jump, or a cell of the extrapolated baseline): with \\d =
m(t_1) - m(t_2)\\ and \\g = P(T \le t_2 \mid T \> t_1) = 1 - e^{-a d}\\,
the log frailty's mean is \\m(t_2) + d / g\\ and its variance
\\\psi'(a) - d^2 (1 - g) / g^2\\; for a small cell, \\m(t_2) + 1 / a\\
and \\\psi'(a + 1)\\, the frailty given \\T = t_2\\. A cell with no
upper end (`H_upper = Inf`) has those given \\T \> t_1\\: \\m(t_1)\\ and
\\\psi'(a)\\. Averaged over cells that cover \\(C, \infty)\\, with their
probabilities, they are the patient's own.

## Usage

``` r
frailty_cell_moments(H_lower, H_upper, r, shape, rate)
```

## Arguments

- H_lower, H_upper:

  \\H\\ at each cell's ends.

- r:

  Relative hazard, \\\exp(\eta)\\.

- shape, rate:

  The frailty's distribution given \\T \> C\\.

## Value

A list with `mean` and `variance`, one per cell.
