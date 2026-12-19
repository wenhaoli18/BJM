# Observed information of the fixed effects after the EM

Louis' (1982) identity for the fixed effects with the variance
components held at their estimates: the posterior expectation of the
complete-data information \\X_s^\top V_i^{-1} X_s\\ minus the posterior
variance of the complete-data score \\X_s^\top V_i^{-1} r_s\\ over each
subject's states \\s\\.

## Usage

``` r
censored_em_louis(blk, E, st_subj, S, q, M, has_y, cluster = NULL)
```

## Arguments

- blk:

  Per-biomarker designs and parameters (from
  [`censored_em()`](https://wenhaoli18.github.io/BJM/reference/censored_em.md)).

- E:

  The E-step at the estimates.

- st_subj:

  Each state's subject.

- S, q, M:

  Numbers of states, random effects and biomarkers.

- has_y:

  Whether each state's subject has any measurement.

- cluster:

  `NULL`, or each subject's cluster (from `cluster(id)` in the survival
  formula): the covariance is then the sandwich around the inverse
  information, with the subjects' expected scores summed within each
  cluster.

## Value

A list with one covariance matrix per biomarker (`NULL` if the
information is singular).
