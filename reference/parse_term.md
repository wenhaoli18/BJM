# Parse one R expression from a string

[`str2lang()`](https://rdrr.io/r/base/parse.html) needs R \>= 3.6.0, and
the package supports R \>= 3.5.0 (see DESCRIPTION); this is the same for
one expression.

## Usage

``` r
parse_term(text)
```

## Arguments

- text:

  A string holding one R expression, e.g. a term label.

## Value

The call, name or constant.
