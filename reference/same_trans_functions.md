# Whether two lists of event-time transformations agree

Compares the functions by their values over a range of event times, so
that the same transformations built twice (e.g. by two calls of
[`survivalTrans()`](https://wenhaoli18.github.io/BJM/reference/survivalTrans.md))
agree.

## Usage

``` r
same_trans_functions(a, b)
```

## Arguments

- a, b:

  Lists of functions (or `NULL`).

## Value

`TRUE` or `FALSE`.
