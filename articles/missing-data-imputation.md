# Missing data imputation

Follow-up is rarely complete: a visit happens but one lab is not drawn,
or a biomarker is only measured for some patients.
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) needs
no imputation for this: it fits the model to every value that was
measured, for every patient, the censored ones included.
[`imputeLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/imputeLongitudinal.md)
fills in missing biomarker values for the other route, a
[`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
fit to the patients with an event, and
[`poolLongitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/poolLongitudinalSub.md)
combines the fits to several completions. This article starts with the
question that comes first: **do you need to impute at all?** Usually you
do not.

| Step | Function |
|----|----|
| Fit, leaving out the missing values | [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) |
| Fill in missing biomarker values (one or several completions) | [`imputeLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/imputeLongitudinal.md) |
| Fit each completion | [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md) |
| Combine the fits (Rubin’s rules) into one, also for prediction | [`poolLongitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/poolLongitudinalSub.md) |

``` r

library(BJM)
data(pbc3)
```

## What `fitBJM()` does with missing values

[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fits
each biomarker’s linear mixed model by maximum likelihood on every visit
at which *that* biomarker was measured, and it estimates the joint
covariance of the random effects across biomarkers, `Sigma_fit`, which
every prediction uses, from every patient: a patient who never had some
biomarker measured still contributes through the others. With the
censored patients, whose unknown event time it integrates over (see the
[Censored
subjects](https://wenhaoli18.github.io/BJM/articles/censored-subjects.md)
article), this is the maximum-likelihood fit to everything observed.
Under the usual assumption that values are **missing at random**
(whether a value is missing depends only on what is observed), it is a
valid analysis, and nothing is gained by filling in the missing values
with draws from the same model.

To illustrate, we delete albumin for 30% of the patients. The event time
enters the models through $`\exp(-T/5)`$, as in
[`vignette("BJM-intro")`](https://wenhaoli18.github.io/BJM/articles/BJM-intro.md):

``` r

first <- pbc3[!duplicated(pbc3$id), ]
fixed <- list(serBilir = serBilir ~ age + sex + year * I(exp(-years / 5)),
              albumin  = albumin  ~ age + sex + year * I(exp(-years / 5)))
random <- list(serBilir = ~ year | id, albumin = ~ year | id)

set.seed(1)
never <- sample(first$id, round(0.3 * nrow(first)))
whole <- pbc3
whole$albumin[whole$id %in% never] <- NA
```

The missing values need no special handling; the fit is the usual one:

``` r

fit_complete <- fitBJM(first, pbc3, Surv(years, status3) ~ age + sex, fixed, random,
                       time_variable = "year")
fit_missing <- fitBJM(first, whole, Surv(years, status3) ~ age + sex, fixed, random,
                      time_variable = "year")
summarise <- function(f) c(albumin_intercept_var = f$Sigma_fit[3, 3],
                           albumin_event_time = nlme::fixef(f$lfit[[2]])[["I(exp(-years/5))"]],
                           cor_intercepts = cov2cor(f$Sigma_fit)[1, 3])
round(rbind(complete_data = summarise(fit_complete$long_fit_all),
            albumin_missing = summarise(fit_missing$long_fit_all)), 3)
#>                 albumin_intercept_var albumin_event_time cor_intercepts
#> complete_data                   0.071             -0.792         -0.217
#> albumin_missing                 0.066             -0.846         -0.214
```

The albumin random-intercept variance, its event-time coefficient (of
$`\exp(-T/5)`$) and the correlation between the bilirubin and albumin
random intercepts stay close to those of the complete data. One deletion
is noisy, so we repeated it, 20 times for each of three patterns, and
compared the predicted 2-year risks at year 3 of the 245 patients
event-free then (each predicted from their complete history) with those
of the complete-data fit. The prediction error is the mean absolute
difference; the risks average 0.14.

| Missing | Prediction error | Albumin intercept variance | Albumin event-time coefficient |
|----|----|----|----|
| nothing (complete data) |  | 0.071 | -0.792 |
| 15% of visits miss each biomarker | 0.0039 | 0.072 | -0.791 |
| 30% of patients never had albumin | 0.0066 | 0.070 | -0.770 |
| 50% of patients never had albumin | 0.0085 | 0.070 | -0.795 |

The estimates stay centred on the complete-data ones, and the prediction
error stays under 0.01 even with half of the patients missing albumin,
because every patient contributes to `Sigma_fit`. The script is in
`simulations/missing-data` of the [source
repository](https://github.com/wenhaoli18/BJM).

A patient’s own history is used as observed, missing values and all:
[`predict()`](https://rdrr.io/r/stats/predict.html) drops a missing
value and keeps the rest of the visit.

``` r

patient <- pbc3[pbc3$id == 2 & pbc3$year <= 5, ]
patient$years <- NA
patient$albumin[2] <- NA
risk <- predict(fit_missing, newdata = patient, prediction_time = 5, horizon = 2)
risk
#> 
#> =================================================================
#>  Dynamic Prediction - Event Risk
#> -----------------------------------------------------------------
#>   Competing risks   : No
#>   Subjects          : 1
#> -----------------------------------------------------------------
#> 
#>  Subject Risk Prob
#>        2     0.156
#> 
#> =================================================================
```

A patient with no value at all of some biomarker up to `prediction_time`
is predicted from the biomarkers they have. Given the event time, their
bilirubin values and their unmeasured albumin are jointly normal, so
leaving albumin out is exact: the prediction uses the bilirubin part of
the model, its mixed model and its block of `Sigma_fit`.
`type = "longitudinal"` also predicts the albumin they never had, from
their bilirubin and the correlation of the two biomarkers’ random
effects:

``` r

no_albumin <- patient
no_albumin$albumin <- NA
predict(fit_missing, newdata = no_albumin, prediction_time = 5, horizon = 2)
#> 
#> =================================================================
#>  Dynamic Prediction - Event Risk
#> -----------------------------------------------------------------
#>   Competing risks   : No
#>   Subjects          : 1
#> -----------------------------------------------------------------
#> 
#>  Subject Risk Prob
#>        2    0.2443
#> 
#> =================================================================
predict(fit_missing, newdata = no_albumin, prediction_time = 5, horizon = 2,
        type = "longitudinal", bio_i = 2)
#> 
#> =================================================================
#>  Dynamic Prediction - Future Biomarker
#> -----------------------------------------------------------------
#>   Y grid range      : [0.08908, 6.022]  (201 points)
#>   Subjects          : 1
#> -----------------------------------------------------------------
#> 
#>  Subject MAP(Biomarker) Post.Mean Post.SD  2.5%  97.5%
#>        2         2.9559    2.9554  0.4644 2.047 3.8565
#> 
#>   MAP = mode of the predictive density (Maximum A Posteriori)
#>   Posterior summaries from density grid of 201 points.
#> 
#> =================================================================
```

Patient 2’s albumin, between 3.3 and 4.1 up to year 5, lowered their
risk: without it, the 2-year risk is 0.244 instead of 0.156. Their
albumin at year 7 is predicted at 2.96 (95% interval 2.05 to 3.86); they
measured 2.73 at year 6.9. A patient without any biomarker value is
predicted from their covariates alone (with a warning).

## Imputing for a `longitudinalSub()` fit

[`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
fits the longitudinal sub-model to the patients with an event. It, too,
fits each biomarker’s mixed model on every visit at which that biomarker
was measured, but it estimates `Sigma_fit` from the patients with at
least one value of *every* biomarker: a patient who never had some
biomarker measured is left out of it. This is what imputation can
recover. Imputation is also worth it when values are missing for reasons
recorded in variables that are *not* in the model (auxiliary variables):
add them to the formulas used for imputation, then fit the model without
them.

[`imputeLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/imputeLongitudinal.md)
treats the event time `years` as an ordinary covariate, so it is meant
for the patients with an event: a censored patient’s `years` is only the
end of their follow-up. The completed data sets go to
[`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md),
not to
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md), and
the model then leaves out the censored patients, with the bias that
brings (see the [Censored
subjects](https://wenhaoli18.github.io/BJM/articles/censored-subjects.md)
article).

### Do you need to impute? A simulation

To find out whether imputation helps a
[`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
fit, we took the `pbc3` patients with an event, deleted biomarker values
completely at random (independently of everything), and compared each
method’s predictions with those of the fit to the complete data. Each
method’s fits to the completed data sets were pooled with
[`poolLongitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/poolLongitudinalSub.md)
(multiple imputation, 5 completions). The prediction error is the mean
absolute difference, over 245 patients event-free at year 3, between the
predicted 2-year risks and those of the complete-data fit; averages over
20 random deletions. The models had the event time entering linearly
(`year + age + sex + years + years:year`); in the complete data, the
albumin random-intercept variance is 0.072 and the albumin `years`
(event-time) coefficient 0.078.

| Missing | Method | Prediction error | Albumin intercept variance | Albumin `years` coefficient |
|----|----|----|----|----|
| 15% of visits miss each biomarker | no imputation | **0.0056** | 0.071 | 0.078 |
|  | `"mixed"` | **0.0056** | 0.070 | 0.078 |
|  | `"miwae"`, `history = TRUE` | 0.0062 | 0.067 | 0.078 |
|  | `"diffusion"`, `history = TRUE` | 0.0077 | 0.062 | 0.076 |
|  | `"miwae"` | 0.0165 | 0.051 | 0.077 |
| 30% of patients never had albumin | no imputation | **0.0108** | 0.072 | 0.078 |
|  | `"mixed"` | 0.0114 | 0.073 | 0.078 |
|  | `"miwae"` | 0.0116 | 0.053 | 0.078 |
|  | `"miwae"`, `history = TRUE` | 0.0141 | 0.062 | 0.074 |
|  | `"diffusion"`, `history = TRUE` | 0.0157 | 0.060 | 0.067 |
| 50% of patients never had albumin | no imputation | 0.0167 | 0.070 | 0.077 |
|  | `"mixed"` | **0.0159** | 0.074 | 0.079 |
|  | `"miwae"` | 0.0192 | 0.042 | 0.078 |
|  | `"diffusion"`, `history = TRUE` | 0.0227 | 0.047 | 0.061 |
|  | `"miwae"`, `history = TRUE` | 0.0235 | 0.052 | 0.073 |

What this shows:

- **With visits missing values completely at random, do not impute.** No
  method beat the analysis without imputation; the mixed-model
  imputation tied it.
- **With many patients missing a biomarker entirely**, multiple
  imputation with `method = "mixed"` (the default) helped a little at
  50% (closer to the complete data in 15 of the 20 deletions), and was
  about even at 30% (closer in 8 of 20).
- **`"mixed"` is the only method that left the model unbiased.** The
  deep generative methods shrank the variation between patients (the
  albumin intercept variance), and with `history = TRUE` they also
  biased the event-time coefficient, the link between the biomarker and
  the event that every BJM prediction rests on.
- **When whether a value is missing depends on another biomarker**
  (still missing at random), the analysis without imputation is biased:
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  fits one mixed model per biomarker, which does not see the biomarker
  that the missingness depends on. In a simulation in which a third of
  one biomarker’s values were missing depending on the other biomarker
  at the same visit (`mar.R` in `simulations/missing-data`), its
  event-time coefficient differed from that of the complete-data fit by
  4% without imputation and 1% with `method = "mixed"`, and its time
  slope by 10% and 5%.
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md),
  which fits the biomarkers jointly, was unbiased.

### Imputing with the mixed model

We keep the deletion above, for the patients with an event; the share of
them who never had albumin:

``` r

complete <- pbc3[pbc3$status3 == 1, ]
events <- whole[whole$status3 == 1, ]
mean(unique(events$id) %in% never)
#> [1] 0.3017751
```

[`imputeLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/imputeLongitudinal.md)
takes the same data and formulas as
[`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md),
plus the visit-time variable. With the default `method = "mixed"`, it
fits that same multivariate mixed model and draws each patient’s missing
values from their distribution given everything observed for the
patient: all visits, and the other biomarkers through `Sigma_fit`. For
each completion the model’s parameters are first drawn from their
approximate posterior, so the completions also carry the uncertainty
about the fit. It needs no extra package and takes a second or two.

``` r

imputed <- imputeLongitudinal(events, fixed, random, time_variable = "year",
                              impute = "multiple", n_imputations = 5, seed = 1)
names(imputed)
#> [1] "data_fit_all"      "data_fit_all_list" "diagnostics"
```

`data_fit_all_list` holds the five completed data sets, each a list with
one data frame per biomarker, ready for
[`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
with the same formulas. Fit each, and pool the fits:

``` r

fits <- lapply(imputed$data_fit_all_list, function(d) longitudinalSub(d, fixed, random))
pooled <- poolLongitudinalSub(fits)
round(pooled$pooled$albumin, 4)
#>                       estimate std_error      df statistic p_value    riv
#> (Intercept)             4.2923    0.1959 15.3270   21.9134  0.0000 0.9982
#> age                    -0.0044    0.0031 14.1402   -1.4354  0.1729 0.9418
#> sex                    -0.1986    0.0893 13.3131   -2.2237  0.0441 1.0051
#> year                   -0.0826    0.0245 47.2921   -3.3740  0.0015 0.3829
#> I(exp(-years/5))       -0.9907    0.1458 15.4191   -6.7963  0.0000 0.8600
#> year:I(exp(-years/5))  -0.2021    0.0800 24.8926   -2.5281  0.0182 0.6367
#>                          fmi
#> (Intercept)           0.5542
#> age                   0.5451
#> sex                   0.5624
#> year                  0.3056
#> I(exp(-years/5))      0.5207
#> year:I(exp(-years/5)) 0.4328
```

`fmi`, the fraction of missing information, is the share of a
coefficient’s variance that is due to the missing values.
`pooled$long_fit_all` is a fit for prediction: the pooled fixed effects,
and the averages of the fits’ residual variances and `Sigma_fit`.
Compared with the complete-data fit and the fit without imputation:

``` r

fit_events_complete <- longitudinalSub(complete, fixed, random)
fit_events_none <- longitudinalSub(events, fixed, random)
round(rbind(complete_data = summarise(fit_events_complete),
            no_imputation = summarise(fit_events_none),
            mixed_imputation = summarise(pooled$long_fit_all)), 3)
#>                  albumin_intercept_var albumin_event_time cor_intercepts
#> complete_data                    0.074             -0.967         -0.212
#> no_imputation                    0.064             -1.013         -0.202
#> mixed_imputation                 0.062             -0.991         -0.247
```

A single deletion like this one is noisy: here neither fit is closer to
the complete data on every count. The simulation above, which averages
over 20 deletions, is what the advice rests on.

`diagnostics` compares, for each biomarker, the observed values with the
imputed ones (the means of the draws), and with a classical baseline
(each biomarker regressed on the covariates):

``` r

d <- imputed$diagnostics$albumin
round(rbind(mixed = unlist(d$deep_generative), baseline = unlist(d$classical_baseline)), 3)
#>          n_observed n_imputed observed_mean observed_sd imputed_mean imputed_sd
#> mixed           562       310         3.213       0.509        3.226      0.402
#> baseline        562       310         3.213       0.509        3.217      0.317
```

### Predicting with an imputed fit

The pooled fit is used for prediction like any other
[`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
fit, with a survival sub-model from
[`survivalSub()`](https://wenhaoli18.github.io/BJM/reference/survivalSub.md).
Only the data the models are fit on are imputed; the patient’s own
history is used as observed, as above:

``` r

survival_fit <- survivalSub(first, Surv(years, status3) ~ age + sex, NULL)
risk_pooled <- predictRisk(list(patient, patient), pooled$long_fit_all, survival_fit,
                           prediction_time = 5, horizon = 2, time_variable = "year",
                           survival_variable_all = list(), survival_trans_function = list())
#> Warning: The longitudinal sub-model has 169 subjects, no more than the 169 with
#> an event, while 46% of the 312 subjects in the survival sub-model are censored.
#> Fitted on the events only, f(Y | T) extrapolates the event-time effect to the
#> long event times of the censored, which can overestimate risk. fitBJM() fits it
#> to every subject, the censored included. (Shown once per session;
#> options(BJM.check_complete_case = FALSE) turns it off.)
c(fitBJM = unname(risk$risk_prob_1), imputed_events_only = unname(risk_pooled$risk_prob_1))
#>              fitBJM imputed_events_only 
#>           0.1560284           0.1082149
```

[`predictRisk()`](https://wenhaoli18.github.io/BJM/reference/predictRisk.md)
warns that the longitudinal sub-model was fit to the patients with an
event only, and its risk for this patient is about a third lower than
that of
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
above. Without the censored patients, the model learns the event-time
effect from the early events alone and extrapolates it to their long
event times. With the bounded form used here, such a fit’s risks are
about right on average on `pbc3`, but in simulations its individual
risks were much less accurate than those of
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) (see
the [Censored
subjects](https://wenhaoli18.github.io/BJM/articles/censored-subjects.md)
article). Imputation does not change that; it only fills in biomarker
values.

### One completion or several

`impute = "single"` (the default) returns one completed data set,
`data_fit_all`, each missing value the mean of the `n_imputations`
draws. A model fit to it treats the imputed values as observed: its
standard errors are too small, and its variances, including `Sigma_fit`,
are too small the more is imputed. Prefer `impute = "multiple"` with
[`poolLongitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/poolLongitudinalSub.md)
unless very little is missing.

## Deep generative alternatives

`method = "miwae"` (a variational autoencoder for incomplete data;
Mattei and Frellsen, 2019) and `method = "diffusion"` (a conditional
diffusion model as in CSDI; Tashiro et al., 2021) learn the joint
distribution of the biomarkers and covariates with a neural network
instead. They complete each visit from that visit’s covariates and
observed biomarkers, which is why they shrink the variation between
patients; `history = TRUE` adds a summary of the patient’s other visits
to the inputs. They are flexible, but as the simulation shows, on BJM’s
longitudinal data they did not do better than the mixed model, and could
bias the model. They need the **torch** package and its backend
(`install.packages("torch")`, then
[`torch::install_torch()`](https://torch.mlverse.org/docs/reference/install_torch.html)).

``` r

torch_available <- requireNamespace("torch", quietly = TRUE) &&
  isTRUE(tryCatch(torch::torch_is_installed(), error = function(e) FALSE))
```

``` r

imputed_miwae <- imputeLongitudinal(events, fixed, random, time_variable = "year",
                                    method = "miwae", impute = "multiple", seed = 1)
fits_miwae <- lapply(imputed_miwae$data_fit_all_list, function(d) longitudinalSub(d, fixed, random))
round(summarise(poolLongitudinalSub(fits_miwae)$long_fit_all), 3)
#> albumin_intercept_var    albumin_event_time        cor_intercepts 
#>                 0.046                -0.963                -0.290
```

## Things to watch for

- **Missing at random.** Every method assumes that whether a value is
  missing depends only on what is observed. A lab skipped because the
  patient was too ill breaks this, and no imputation fixes it. When it
  depends on another biomarker,
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  stays unbiased, while a
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  fit needs `method = "mixed"` imputation and is still slightly off (see
  the simulation above).
- **Only biomarkers are imputed.** The covariates of the formulas and
  the visit times must be complete, and the biomarkers continuous.
- **Censored patients.**
  [`imputeLongitudinal()`](https://wenhaoli18.github.io/BJM/reference/imputeLongitudinal.md)
  treats the event time as a covariate, so impute the patients with an
  event only. For an analysis that includes the censored patients, fit
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  without imputation.
- **Check on your own data.** Delete some observed values at random,
  impute them, and compare with what was deleted and with the fit
  without imputation, as in the simulation above.
- **Reproducibility.** `seed` fixes the random numbers of the call (and
  torch’s, for the deep methods, whose results can still differ slightly
  between computers).

## References

Mattei, P.-A. and Frellsen, J. (2019). MIWAE: Deep generative modelling
and imputation of incomplete data sets. *Proceedings of the 36th
International Conference on Machine Learning*, PMLR 97:4413–4423.

Rubin, D. B. (1987). *Multiple Imputation for Nonresponse in Surveys*.
Wiley.

Tashiro, Y., Song, J., Song, Y. and Ermon, S. (2021). CSDI: Conditional
score-based diffusion models for probabilistic time series imputation.
*Advances in Neural Information Processing Systems*, 34:24804–24816.
