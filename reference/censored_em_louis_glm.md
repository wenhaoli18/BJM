# Observed information of the event-type model after the EM

Louis' (1982) identity for the event-type coefficients with the
longitudinal sub-model held at its estimates: the posterior expectation
of the logistic complete-data information minus the posterior variance
of the complete-data score over each subject's states.

## Usage

``` r
censored_em_louis_glm(X, d, w, gamma, subj, cluster = NULL)
```

## Arguments

- X:

  Design of the event-type model over the states.

- d:

  Each state's event type (0/1).

- w:

  Each state's posterior weight.

- gamma:

  The coefficients.

- subj:

  Each state's subject.

- cluster:

  `NULL`, or each subject's cluster (from `cluster(id)` in the survival
  formula): the covariance is then the sandwich around the inverse
  information, with the subjects' expected scores summed within each
  cluster.

## Value

The covariance matrix (`NULL` if the information is singular).
