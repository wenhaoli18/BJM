# Interactive demo

This interactive demo runs BJM’s dynamic prediction for a single patient
in the browser, with no R needed. Pick a patient from the `pbc3` data,
or upload one patient’s follow-up visits as a CSV file. Then choose a
prediction time and a window and press **Predict**. The interface is
available in English and Chinese.

### Please Wait

![loading](/__static__/frontend/images/spinner.gif?v=ce6bcde20b2f6c562913c06be83f9e7c8a19b008017407a3094b76fa82bbd6b7f4048e032e07e534d4ab5442b9105294d612863735077ab13a47653a14c5866e)

If the frame does not load, [open the demo in a new
tab](https://wenhaoli18.shinyapps.io/bjm-demo/). On the free hosting
plan the app goes to sleep when nobody is using it, so the first visit
can take up to a minute to start.

## What the demo shows

The app fits the model once, when it starts, on `pbc3` with
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md),
which uses every patient, the censored ones included: a Cox model for
death or transplantation (`status3`) with age and sex, and linear mixed
models for three biomarkers (log serum bilirubin, albumin and log
prothrombin time), whose course depends on the event time through
$`\exp(-T/5)`$, as in
[`vignette("BJM-intro")`](https://wenhaoli18.github.io/BJM/articles/BJM-intro.md).
For the selected patient it then uses only the visits up to the
prediction time $`t`$ and shows:

| Panel | BJM function |
|----|----|
| Cumulative risk of the event in $`(t, t + h]`$ for $`h`$ up to the window | `predict(type = "event_time_distribution")` |
| Predicted mean and 95% interval of each biomarker at the end of the window | `predict(type = "longitudinal")` |
| Observed history and predicted future trajectory of each biomarker | `predict(type = "longitudinal")` |

The biomarker predictions are conditional on the patient still being
event-free at each future time. This is the quantity the backward joint
model predicts jointly with the event risk.

The prediction time can be at most year 14, before the end of follow-up
in `pbc3` (14.3 years). When the window goes past the end of follow-up,
the risk plot marks that year with a dotted line, and a note says that
the predictions after it are extrapolated.

## Uploading a patient

The CSV needs one row per visit and the columns `year`, `age`, `sex`,
`serBilir`, `albumin` and `prothrombin`, on the same scales as `pbc3`.
The app has a template you can download. The event time is not needed:
BJM integrates over it. A biomarker the patient was never measured on
can be left empty.

## Running the app locally

The app’s source is in the
[`shiny/bjm-demo`](https://github.com/wenhaoli18/BJM/tree/master/shiny/bjm-demo)
folder of the repository. It uses
[`fitBJM()`](https://wenhaoli18.github.io/BJM/reference/fitBJM.md), new
in BJM 0.3.2. To run it on your own computer, clone the repository and,
from the root of the clone, run:

``` r

install.packages(c("shiny", "bslib", "devtools"))
devtools::install_local(".")  # BJM from the clone
shiny::runApp("shiny/bjm-demo")
```

The demo is for illustrating the method only. Its models are fit on the
PBC data set and must not be used for clinical decisions.
