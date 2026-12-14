# Deprecated functions in BJM

`fitImputedBJM()` was renamed
[`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md): it
fits the whole backward joint model, and with the default
`method = "em"` nothing is imputed. It still works, with a deprecation
warning, and passes its arguments to
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md).

## Usage

``` r
fitImputedBJM(...)
```

## Arguments

- ...:

  Passed to
  [`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md).

## Value

The [`fitBJM`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
fit.
