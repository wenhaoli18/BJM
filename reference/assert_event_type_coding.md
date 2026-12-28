# Check the event-type variable of a competing-risks fit

Shared input-validation helper for
[`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md)
and [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md).
The response of `form_conditional_cr` must be a column name: the
prediction code sets that column to each event type by name. Among the
subjects with an observed event the column must be coded 0/1 (as a
number or `TRUE`/`FALSE`) or, where allowed, be a factor with two levels
(the first is coded 0, as in
[`glm()`](https://rdrr.io/r/stats/glm.html)); censored subjects may have
any value, as their event type is unknown. A 1/2 or character coding
used to fail inside [`glm()`](https://rdrr.io/r/stats/glm.html) ("y
values must be 0 \<= y \<= 1"), a factor with more than two levels was
silently merged into first level against the rest, a response such as
`I(type == 2)` failed only at prediction time, and in
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) a
factor or a missing value failed with an unrelated error (that the
starting random-effects covariance is not positive definite).

## Usage

``` r
assert_event_type_coding(
  form_conditional_cr,
  type,
  allow_factor = TRUE,
  allow_na = TRUE,
  context = ""
)
```

## Arguments

- form_conditional_cr:

  The event-type formula.

- type:

  The event type of the subjects with an observed event.

- allow_factor:

  Whether a two-level factor is accepted.

- allow_na:

  Whether a missing event type is accepted
  ([`glm()`](https://rdrr.io/r/stats/glm.html) then leaves the subject
  out of the event-type model).

- context:

  Why the stricter coding is needed, appended to the error.
