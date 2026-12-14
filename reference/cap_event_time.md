# Hold the event time at a cap

A sub-model fit by
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) with
an `event_time_cap` \\\tau\\ describes \\T \> \tau\\ by its value at
\\\tau\\: the biomarkers and the event type carry no information on how
far beyond the follow-up an event lies. Event times are therefore
entered as \\\min(t, \tau)\\; without a cap they are unchanged.

## Usage

``` r
cap_event_time(l_i, cap)
```

## Arguments

- l_i:

  Event times.

- cap:

  The cap, or `NULL`.

## Value

`l_i`, capped.
