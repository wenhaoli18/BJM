# Categorical biomarkers

Not every repeated measurement is a number. A symptom can be graded
(none, mild, severe), a finding can be present or absent, a disease can
be staged. BJM accepts such **ordinal** biomarkers, including **binary**
ones, next to continuous ones, and uses them for every prediction: the
risk of an event, the future category of the biomarker itself, and
simulated futures.

| Step | Function | With a categorical biomarker |
|----|----|----|
| Fit | [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) | an ordered-factor response is fit as an ordinal biomarker |
| Predict | [`predict()`](https://rdrr.io/r/stats/predict.html) | the observed categories inform the risk |
| Predict | `predict(type = "longitudinal")` | the probability of each category at a future time |
| Plot | [`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md), [`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md) | the categories on the biomarker axis |
| Simulate | [`simulateTrajectory()`](https://wenhaoli18.github.io/BJM/reference/simulateTrajectory.md) | simulated categories |

Fitting an ordinal biomarker needs the **ordinal** package (in
`Suggests`):

``` r

library(BJM)
data(pbc3)
requireNamespace("ordinal", quietly = TRUE)
```

## How BJM models a category

Behind each ordinal measurement, BJM assumes a continuous *latent score*
that follows a linear mixed model, just like a continuous biomarker, and
that is cut into the observed categories at estimated thresholds. This
is a probit cumulative link mixed model, fit with
[`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html). A binary
biomarker is the special case of two categories and one threshold.

The latent scores and the continuous biomarkers share one joint
random-effects distribution (a Gaussian copula). So a patient’s
categories tell the model about their continuous biomarkers and the
other way round, and both inform the event risk. The longitudinal
sub-model
([`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md),
which [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
calls) estimates this joint covariance by maximum likelihood, with an EM
algorithm that integrates over the ordinal random effects by adaptive
Gauss–Hermite quadrature; with more than four ordinal random effects in
all it switches to a stochastic approximation EM.

## The data

`edema` in `pbc3` is recorded at every visit in three ordered
categories: no edema, edema without diuretics or resolved by them, and
edema despite diuretics. We give the categories short names and make the
column an **ordered factor**, which is how BJM recognizes an ordinal
biomarker. The order of the levels is the order of the categories.

``` r

pbc3$edema <- factor(pbc3$edema, labels = c("none", "controlled", "persistent"),
                     ordered = TRUE)
table(pbc3$edema)
#> 
#>       none controlled persistent 
#>       1401        379        165
```

Edema changes during follow-up for many patients:

``` r

changes <- tapply(as.integer(pbc3$edema), pbc3$id, function(x) length(unique(x)) > 1)
sum(changes)
#> [1] 146
```

## Fitting

[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) fits
the whole model from one row per patient and all the visits. The
survival sub-model is the usual one, here with competing risks (death
and transplantation, see the [Competing
risks](https://wenhaoli18.github.io/BJM/articles/competing-risks.md)
article). The ordinal biomarker gets a formula and random effects like
any other. Because `edema` is an ordered factor, it is fit as ordinal
and `serBilir` as continuous;
`biomarker_type = c("continuous", "ordinal")` would say the same
explicitly. The model has no intercept: the thresholds take its place.
As in
[`vignette("BJM-intro")`](https://wenhaoli18.github.io/BJM/articles/BJM-intro.md),
the event time enters through $`\exp(-T/5)`$, which changes most when
the event is near; with the censored patients in the fit, a term linear
in `years` fitted the continuous biomarkers of `pbc3` worse and
underestimated the risk in cross-validation (see the [Censored
subjects](https://wenhaoli18.github.io/BJM/articles/censored-subjects.md)
article).

``` r

first <- pbc3[!duplicated(pbc3$id), ]
fit <- fitBJM(first, pbc3,
              form_marginal_surv = Surv(years, status3) ~ age + sex,
              long_sub_fixed = list(serBilir = serBilir ~ age + sex + year * I(exp(-years / 5)),
                                    edema    = edema ~ age + year * I(exp(-years / 5))),
              long_sub_random = list(serBilir = ~ year | id, edema = ~ 1 | id),
              time_variable = "year",
              form_conditional_cr = status4 ~ years + age + sex,
              method = "sem", seed = 1)
fit$long_fit_all$biomarker_type
#> [1] "continuous" "ordinal"
```

The fit uses every patient, the 143 censored ones included, whose event
time and type are unknown. With continuous biomarkers
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
integrates over them exactly (see the [Censored
subjects](https://wenhaoli18.github.io/BJM/articles/censored-subjects.md)
article); with an ordinal one it uses a stochastic EM instead
(`method = "sem"`; without it,
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
switches with a message). Each iteration draws an event time and type
for every censored patient from their distribution given the current
model and their measurements, then refits the model to all patients.
After `n_burnin = 5` iterations, the next `n_imputations = 3` fits are
pooled with Rubin’s rules. `seed` makes the draws reproducible; another
seed gives a slightly different fit (over six seeds, patient 2’s 3-year
risk of death below ranged from 0.46 to 0.47, and the much smaller risk
of transplantation from 0.015 to 0.026), and more imputations make the
difference smaller. The fit takes about half a minute here.

([`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html) may warn
about a non-finite log-likelihood at an intermediate iteration of its
optimizer; it does here, and the warnings are hidden above. They are
harmless when the fits converge, as they do here: the optimizer reports
convergence for every pooled fit, with the largest gradient at its
optimum 0.02 or less.)

``` r

fit
#> 
#> Backward joint model with imputed censored event times (fitBJM, stochastic EM)
#> 
#>   169 subjects with an event, 143 censored with T imputed; 3 imputation(s) after 5 burn-in iterations, keeping every iteration
#> 
#> Longitudinal sub-model, pooled over the imputations (Rubin's rules):
#> 
#>   [1] serBilir
#>                       estimate std_error      fmi
#> (Intercept)            0.40870  0.249400 0.007331
#> age                   -0.01331  0.003973 0.022810
#> sex                   -0.08298  0.128700 0.009377
#> year                   0.01380  0.014940 0.157600
#> I(exp(-years/5))       2.70900  0.162600 0.018540
#> year:I(exp(-years/5))  0.74280  0.060210 0.131700
#> 
#>   [2] edema
#>                       estimate std_error      fmi
#> none|controlled        5.08300   0.58010 0.007792
#> controlled|persistent  6.79200   0.60210 0.007325
#> age                    0.04133   0.01069 0.015820
#> year                   0.09505   0.02508 0.164000
#> I(exp(-years/5))       3.74500   0.48500 0.014170
#> year:I(exp(-years/5))  1.44700   0.15640 0.072750
#> 
#> predict(x, newdata, prediction_time, horizon) makes dynamic predictions; x$trace shows whether the chain has settled.
```

For `edema`, the printed fit shows the coefficients of the latent score
and the two thresholds between the three categories. Edema becomes more
likely over follow-up (`year`) and the closer a patient is to the event
(`I(exp(-years/5))`, which is larger the earlier the event, and its
interaction with `year`). `fmi`, the fraction of missing information, is
the share of each coefficient’s variance due to the unknown event times;
`fit$trace` holds the estimates at every iteration, to check that the
chain has settled.

The joint covariance of the random effects, as correlations:

``` r

round(cov2cor(fit$long_fit_all$Sigma_fit), 2)
#>               (Intercept)_1 year_1 (Intercept)_2
#> (Intercept)_1          1.00  -0.19          0.16
#> year_1                -0.19   1.00          0.11
#> (Intercept)_2          0.16   0.11          1.00
```

The edema intercept is positively correlated with the bilirubin
intercept, so patients with more edema tend to have higher bilirubin.

### A binary biomarker

A two-level factor is a binary biomarker, fit the same way. Here
`ascites` (`No`/`Yes`) goes with bilirubin:

``` r

fit_binary <- fitBJM(first, pbc3, Surv(years, status3) ~ age + sex,
                     list(serBilir ~ age + sex + year * I(exp(-years / 5)),
                          ascites ~ year + I(exp(-years / 5))),
                     list(~ year | id, ~ 1 | id), time_variable = "year",
                     form_conditional_cr = status4 ~ years + age + sex,
                     method = "sem", seed = 1)
fit_binary$long_fit_all$biomarker_type
#> [1] "continuous" "ordinal"
round(cov2cor(fit_binary$long_fit_all$Sigma_fit), 2)
#>               (Intercept)_1 year_1 (Intercept)_2
#> (Intercept)_1          1.00  -0.21          0.25
#> year_1                -0.21   1.00          0.44
#> (Intercept)_2          0.25   0.44          1.00
```

Patients with ascites tend to have higher bilirubin, and bilirubin that
rises faster (correlations 0.25 with the bilirubin intercept and 0.44
with its slope). Several ordinal biomarkers, such as `edema` and
`ascites` together, go into one model the same way, at a cost (see
“Things to watch for”).

## Predicting the event risk with `predict()`

Patient 2 had no edema at the first four visits, and controlled edema at
the visit just before year 5:

``` r

patient <- pbc3[pbc3$id == 2 & pbc3$year <= 5, ]
patient$years <- NA
patient$status4 <- NA
patient[, c("year", "serBilir", "edema")]
#>        year    serBilir      edema
#> 3 0.0000000  0.09531018       none
#> 4 0.4983025 -0.22314355       none
#> 5 0.9993429  0.00000000       none
#> 6 2.1027270  0.64185389       none
#> 7 4.9008871  0.95551145 controlled
```

[`predict()`](https://rdrr.io/r/stats/predict.html) is called as usual.
With an ordinal biomarker, each patient’s likelihood includes the
probability of their observed categories. With one ordinal random
effect, as here, BJM computes it by numerical integration over that
random effect, so the results are exact and the same on every run.

``` r

risk <- predict(fit, newdata = patient, prediction_time = 5, horizon = 3)
risk
#> 
#> =================================================================
#>  Dynamic Prediction - Event Risk
#> -----------------------------------------------------------------
#>   Competing risks   : Yes
#>   Subjects          : 1
#> -----------------------------------------------------------------
#> 
#>  Subject Cause 1 Risk Cause 2 Risk Total Risk
#>        2       0.4662       0.0184     0.4846
#> 
#> =================================================================
```

The categories matter. Had the last visit shown no edema, the predicted
risk of death within three years would be less than half as large:

``` r

no_edema <- patient
no_edema$edema[nrow(no_edema)] <- "none"
risk_no_edema <- predict(fit, newdata = no_edema, prediction_time = 5, horizon = 3)
c(observed = unname(risk$risk_prob_1), if_no_edema = unname(risk_no_edema$risk_prob_1))
#>    observed if_no_edema 
#>   0.4662308   0.2056299
```

The categories in the prediction data are matched to those of the fit by
their labels, so a character column or a factor with its levels in a
different order works too; a category the model was not fit with is an
error.

## Predicting the future category with `predict(type = "longitudinal")`

For an ordinal biomarker, `predict(type = "longitudinal")` predicts the
probability of each category at `prediction_time + horizon`, for a
patient still event-free then. Here for three patients, one year after
year 3:

``` r

three <- pbc3[pbc3$id %in% c(2, 4, 5) & pbc3$year <= 3, ]
three$years <- NA
three$status4 <- NA
edema_pred <- predict(fit, newdata = three, prediction_time = 3, horizon = 1,
                      type = "longitudinal", bio_i = 2)
edema_pred
#> 
#> =================================================================
#>  Dynamic Prediction - Future Biomarker
#> -----------------------------------------------------------------
#>   Categories        : 3
#>   Subjects          : 3
#> -----------------------------------------------------------------
#> 
#>  Subject P(none) P(controlled) P(persistent) Most.likely
#>        2  0.8354        0.1466        0.0181        none
#>        4  0.0209        0.2187        0.7604  persistent
#>        5  0.0766        0.3905        0.5329  persistent
#> 
#>   P(.) = predicted probability of each category; Most.likely = its mode.
#> 
#> =================================================================
```

In the returned object, `Y_density` holds the probabilities (one column
per patient), `Y_all` the category codes `1, 2, 3` with their labels in
the `"category_labels"` attribute, and `Y_predict` the code of the most
likely category.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
probabilities:

``` r

plot(edema_pred)
```

![Bar charts of the predicted probabilities of no, controlled and
persistent edema one year after year 3, one panel per patient: patient 2
most likely has none (about 0.84), patient 4 persistent (about 0.76),
and patient 5 is split between controlled (0.39) and persistent
(0.54).](categorical-biomarkers_files/figure-html/plot-longitudinal-1.png)

Without `bio_i` (or with `bio_i = NULL`) every biomarker is predicted in
one call, continuous and ordinal alike:

``` r

both <- predict(fit, newdata = three, prediction_time = 3, horizon = 1, type = "longitudinal")
names(both)
#> [1] "serBilir" "edema"
both$edema$Y_density
#>               2          4          5
#> [1,] 0.83536102 0.02094877 0.07658648
#> [2,] 0.14655864 0.21866717 0.39048302
#> [3,] 0.01807918 0.76038406 0.53293050
```

## Plotting a patient’s predictions

[`predictPlot()`](https://wenhaoli18.github.io/BJM/reference/predictPlot.md)
shows the history of one biomarker, chosen with `bio_i`, with its
categories on the vertical axis, the risks of the two event types, and
the predicted category probabilities as the horizon grows, as circles
whose size is the probability:

``` r

predictPlot(fit, patient, prediction_time = 5, horizon = seq(0, 3, 0.5),
            bio_i = 2)
```

![Prediction plot for patient 2 at year 5 with edema on the vertical
axis: no edema at the first four visits and controlled edema just before
year 5; after year 5, circles show the predicted probabilities of each
category up to year 8, with controlled and none most likely and
persistent growing; the risk of death rises to about 0.47 by year 8 and
that of transplantation stays near
0.](categorical-biomarkers_files/figure-html/predict-plot-1.png)

[`riskPlot()`](https://wenhaoli18.github.io/BJM/reference/riskPlot.md)
moves the landmark instead; the risk of death rises when the edema
appears:

``` r

riskPlot(fit, patient, prediction_time = c(1, 2, 3, 4, 5), horizon = 1, bio_i = 2)
```

![Patient 2's edema history, none until year 2 and controlled just
before year 5, with the predicted one-year risks of death and
transplantation at landmarks 1 to 5; the risk of death stays below 0.05
until year 4 and rises to about 0.14 at year 5, and transplantation
stays near 0.](categorical-biomarkers_files/figure-html/risk-plot-1.png)

## Simulated futures with `simulateTrajectory()`

Simulated futures draw a latent score for the ordinal biomarker and cut
it at the thresholds, so the draws are categories:

``` r

sims <- simulateTrajectory(fit, patient, prediction_time = 5, times = seq(5, 10, 0.5),
                           n_sim = 300, seed = 1)
head(as.data.frame(sims)[, c("sim", "year", "serBilir", "edema")])
#>   sim year  serBilir      edema
#> 1   1  5.0 0.9232418       none
#> 2   1  5.5 1.2921089 controlled
#> 3   1  6.0 0.9830099 controlled
#> 4   1  6.5 2.0892486       none
#> 5   1  7.0        NA       <NA>
#> 6   1  7.5        NA       <NA>
```

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows, at each
time, the share of the draws still event-free in each category:

``` r

plot(sims)
```

![Simulated futures of patient 2 from year 5 to 10 in two panels: for
bilirubin, the observed values as points with simulated trajectories and
a median rising from about 0.9 to about 1.55; for edema, stacked bars of
the share of draws in each category, with no edema falling from about
half to around 0.4 and persistent edema rising from about 0.1 to between
0.15 and 0.22 after year
7.](categorical-biomarkers_files/figure-html/simulate-plot-1.png)

## Things to watch for

- **Make the response an ordered factor**, with its levels in the order
  of the categories, or pass `biomarker_type`. A numeric column is fit
  as a continuous biomarker.
- **Formulas.** Terms whose values depend on the other rows – orthogonal
  [`poly()`](https://rdrr.io/r/stats/poly.html),
  [`splines::ns()`](https://rdrr.io/r/splines/ns.html)/`bs()`,
  [`factor()`](https://rdrr.io/r/base/factor.html) – keep the basis and
  levels of the training data at prediction, as for a continuous
  biomarker. In `long_sub_random` they do not, and
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md) and
  [`longitudinalSub()`](https://wenhaoli18.github.io/BJM/reference/longitudinalSub.md)
  warn about them there: use `poly(..., raw = TRUE)`, `I(x^2)` or
  [`log()`](https://rdrr.io/r/base/Log.html) instead (see the [Nonlinear
  terms](https://wenhaoli18.github.io/BJM/articles/nonlinear-terms.md)
  article).
- **Three or more ordinal random effects.** With one or two (a random
  intercept and slope for `edema`, or `edema` and `ascites` with a
  random intercept each) the probability of a patient’s observed
  categories is computed by numerical integration: on `pbc3`, adding
  `ascites` to the model above takes
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)
  from about half a minute to just over one. With three or more it is
  computed by Monte Carlo
  ([`mvtnorm::pmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/pmvnorm.html)),
  with an error in about the fourth significant digit (each patient’s
  draws use a fixed seed, so the results are still the same on every
  run), and fits and predictions are many times slower. `n_cores` in
  [`predict()`](https://rdrr.io/r/stats/predict.html) spreads the
  patients over several cores (on Linux and macOS).
- **Speed.** That probability is needed at every point of the
  integration grid, so a prediction with an ordinal biomarker takes
  longer than with continuous ones only. Predicting a continuous
  biomarker’s future value in a model with an ordinal one is the slowest
  case; fixed `bandcount2`/`bandcount3` values (checked with
  [`checkBandcountConvergence()`](https://wenhaoli18.github.io/BJM/reference/checkBandcountConvergence.md))
  are faster than the automatic ones.
- **Random effects.** Up to four ordinal random effects in all (e.g. two
  ordinal biomarkers with a random intercept and slope each) are
  integrated by quadrature; beyond that, the stochastic approximation EM
  is less precise (random-effects variances off by about 5% in
  simulations).
- **Random slopes** make an ordinal biomarker’s fits much slower: on
  `pbc3`,
  [`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md)’s
  stochastic EM with `edema` alone takes four and a half minutes with
  `~ year | id`, against 20 seconds with `~ 1 | id`. A fit that does not
  converge gives a warning.
