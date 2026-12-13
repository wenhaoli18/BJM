## One fold of the 5-fold cross-validation on pbc3 for fitBJM().
##
## Three biomarkers (serBilir, albumin, prothrombin), survival sub-model
## Surv(years, status3) ~ age + sex, transplant competing with death
## (status4 ~ years + age + sex). At landmarks 1, 2 and 3 years every test
## subject still event-free gets a predicted 3-year risk from the history up
## to the landmark, with the outcome hidden. Models:
##   usual_<form>: longitudinalSub() on the training subjects with an event
##   em_<form>:    fitBJM() (exact EM, event time capped at the last follow-up)
##   sem_<form>:   fitBJM(method = "sem"); sem_exp5_nocap without the cap (the
##                 setting of the earlier article table)
## Forms of the event-time effect G(T) in each biomarker's mean:
##   lin = years, exp5 = exp(-years / 5), ns = natural spline (knots 2, 5)
##
## Usage: Rscript run.R <repetition> <fold> [output directory]
args <- commandArgs(TRUE)
rep_id <- as.integer(args[1])
fold <- as.integer(args[2])
outdir <- if (length(args) >= 3) args[3] else "results"
suppressMessages(library(BJM))
options(BJM.check_complete_case = FALSE, BJM.check_extrapolation = FALSE)
data(pbc3)

ids <- unique(as.character(pbc3$id))
set.seed(1000 + rep_id)
fold_of <- stats::setNames(sample(rep_len(1:5, length(ids))), ids)
test_ids <- names(fold_of)[fold_of == fold]
train <- pbc3[!as.character(pbc3$id) %in% test_ids, ]
test <- pbc3[as.character(pbc3$id) %in% test_ids, ]
train_surv <- train[!duplicated(train$id), ]

biomarkers <- c("serBilir", "albumin", "prothrombin")
forms <- c(lin = "years", exp5 = "I(exp(-years/5))", ns = "splines::ns(years, knots = c(2, 5))")
fixed <- function(form) {
  stats::setNames(lapply(biomarkers, function(b) stats::as.formula(sprintf(paste0(
    "%s ~ year + age + sex + %2$s + year:%2$s + status4 + status4:year + status4:%2$s + ",
    "status4:year:%2$s"), b, forms[[form]]))), biomarkers)
}
random <- stats::setNames(rep(list(~ year | id), 3), biomarkers)
form_surv <- Surv(years, status3) ~ age + sex
form_cr <- status4 ~ years + age + sex

fit_model <- function(model) {
  parts <- strsplit(model, "_")[[1]]
  how <- parts[1]
  form <- parts[2]
  if (how == "usual") {
    sf <- survivalSub(train_surv, form_surv, form_cr)
    lf <- longitudinalSub(train[train$status3 == 1, ], fixed(form), random)
    return(list(long_fit_all = lf, survival_fit_all = sf, info = list()))
  }
  fit <- fitBJM(train_surv, train, form_surv, fixed(form), random, "year", form_conditional_cr = form_cr,
                method = how, event_time_cap = if (length(parts) == 3) Inf else NULL,
                seed = 100 * rep_id + fold)
  list(long_fit_all = fit$long_fit_all, survival_fit_all = fit$survival_fit_all,
       info = list(converged = fit$settings$converged, iterations = fit$settings$iterations,
                   loglik = fit$loglik))
}

models <- c("usual_lin", "usual_exp5", "em_lin", "em_exp5", "em_ns", "sem_exp5", "sem_exp5_nocap")
rows <- list()
info <- list()
for (model in models) {
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(suppressWarnings(fit_model(model)), error = function(e) e)
  t_fit <- proc.time()[["elapsed"]] - t0
  if (inherits(fit, "error")) {
    info[[model]] <- data.frame(rep = rep_id, fold = fold, model = model, seconds = t_fit,
                                error = conditionMessage(fit), converged = NA, iterations = NA)
    next
  }
  preds <- suppressMessages(suppressWarnings(BJM:::landmark_predictions(
    test, fit$long_fit_all, fit$survival_fit_all, prediction_time = c(1, 2, 3), horizon = 3,
    time_variable = "year", survival_variable_all = NULL, survival_trans_function = NULL,
    bandcount1 = "auto", bandcount2 = "auto")))
  for (lp in preds) {
    rows[[length(rows) + 1]] <- data.frame(rep = rep_id, fold = fold, model = model, landmark = lp$landmark,
                                           lp$outcome, risk1 = lp$risks[[1]], risk2 = lp$risks[[2]])
  }
  info[[model]] <- data.frame(rep = rep_id, fold = fold, model = model, seconds = t_fit, error = NA,
                              converged = if (is.null(fit$info$converged)) NA else fit$info$converged,
                              iterations = if (is.null(fit$info$iterations)) NA else fit$info$iterations)
  cat(sprintf("rep %d fold %d %-15s fit %5.1f s, total %5.1f s\n", rep_id, fold, model, t_fit,
              proc.time()[["elapsed"]] - t0))
}
saveRDS(list(predictions = do.call(rbind, rows), info = do.call(rbind, info)),
        file.path(outdir, sprintf("cv_r%d_f%d.rds", rep_id, fold)))
