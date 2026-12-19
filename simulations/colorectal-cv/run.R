## Cross-validation of fitBJM() for recurrent events on frailtypack's
## colorectal data (150 patients of the FFCD 2000-05 trial: new lesions,
## death, tumor size). See README.md.
##
## Usage: Rscript run.R [repetitions] [output directory] [data directory]
## The data come from frailtypack if it is installed, otherwise from
## colorectal.rda and colorectalLongi.rda in the data directory.
args <- commandArgs(TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 20L
outdir <- if (length(args) >= 2) args[2] else "results"
datadir <- if (length(args) >= 3) args[3] else NULL
suppressMessages({library(BJM); library(survival)})
options(BJM.check_complete_case = FALSE, BJM.check_extrapolation = FALSE)

e <- new.env()
if (is.null(datadir)) {
  utils::data(list = c("colorectal", "colorectalLongi"), package = "frailtypack", envir = e)
} else {
  load(file.path(datadir, "colorectal.rda"), e); load(file.path(datadir, "colorectalLongi.rda"), e)
}
cr <- e$colorectal
events <- data.frame(id = cr$id, time = cr$time1,
                     status = ifelse(cr$state == 1, 2L, ifelse(cr$new.lesions == 1, 1L, 0L)),
                     who.PS = cr$who.PS)
labs <- e$colorectalLongi[, c("id", "year", "tumor.size")]
b <- suppressMessages(buildRecurrentEpisodes(events, labs, time_variable_long = "year"))
ED <- b$episode_data; LD <- b$long_data

SURV <- Surv(gap, event_any) ~ who.PS + episode
SURV_F <- Surv(gap, event_any) ~ who.PS + episode + frailty(id)
CRF <- event_type ~ gap + who.PS + episode
LONG <- tumor.size ~ time_in_episode + gap + gap:time_in_episode + episode + event_type + event_type:time_in_episode
H <- 0.5                          # horizon: 6 months
LMS <- c(0, 0.25, 0.5)            # landmarks: years since the episode started

## episodes still open at landmark s whose outcome by s + H is known
landmark <- function(s) {
  at <- ED[ED$gap > s & (ED$event_any == 1 | ED$gap >= s + H), ]
  within <- at$event_any == 1 & at$gap <= s + H
  at$y_any <- as.integer(within)
  at$y_death <- as.integer(within & at$event_type == 1)
  at$y_new <- as.integer(within & at$event_type == 0)
  lab <- LD[LD$episode_id %in% at$episode_id & LD$time_in_episode <= s, ]
  last <- lab[order(lab$episode_id, -lab$time_in_episode), ]
  last <- last[!duplicated(last$episode_id), ]
  at$last_y <- last$tumor.size[match(at$episode_id, last$episode_id)]
  at$s <- s
  list(at = at[!is.na(at$last_y), ], lab = lab)
}

ids <- unique(ED$id)
out <- list()
for (r in seq_len(reps)) {
  set.seed(100 + r)
  fold <- sample(rep(1:5, length.out = length(ids)))
  for (f in 1:5) {
    tr <- ids[fold != f]; te <- ids[fold == f]
    fit <- suppressWarnings(suppressMessages(fitBJM(
      ED[ED$id %in% tr, ], LD[LD$id %in% tr, ], form_marginal_surv = SURV, form_conditional_cr = CRF,
      long_sub_fixed = LONG, long_sub_random = ~ time_in_episode | episode_id,
      time_variable = "time_in_episode")))
    ## with a gamma frailty in the survival sub-model, and also in the tumor size
    fit_f <- suppressWarnings(suppressMessages(fitBJM(
      ED[ED$id %in% tr, ], LD[LD$id %in% tr, ], form_marginal_surv = SURV_F, form_conditional_cr = CRF,
      long_sub_fixed = LONG, long_sub_random = ~ time_in_episode | episode_id,
      time_variable = "time_in_episode")))
    fit_fs <- suppressWarnings(suppressMessages(fitBJM(
      ED[ED$id %in% tr, ], LD[LD$id %in% tr, ], form_marginal_surv = SURV_F, form_conditional_cr = CRF,
      long_sub_fixed = update(LONG, . ~ . + frailty_score), long_sub_random = ~ time_in_episode | episode_id,
      time_variable = "time_in_episode")))
    ## landmark logistic regressions on the last tumor size, stacked over the landmarks
    trl <- do.call(rbind, lapply(LMS, function(s) landmark(s)$at))
    trl <- trl[trl$id %in% tr, ]
    lg <- lapply(c(any = "y_any", death = "y_death", new = "y_new"), function(v) {
      d <- trl; d$y <- d[[v]]
      stats::glm(y ~ last_y + factor(s) + who.PS + episode, stats::binomial, d)
    })
    for (s in LMS) {
      L <- landmark(s); at <- L$at[L$at$id %in% te, ]
      nd <- L$lab[L$lab$episode_id %in% at$episode_id, ]
      nd$id <- as.character(nd$episode_id)            # one prediction per episode
      nd$gap <- NA_real_; nd$event_any <- 0L; nd$event_type <- NA_integer_
      p <- suppressWarnings(predict(fit, newdata = nd, prediction_time = s, horizon = H))
      m <- match(as.character(at$episode_id), names(p$risk_prob_1))
      ## the survival sub-model alone: the same fit without the tumor sizes
      nd0 <- nd[!duplicated(nd$id), ]; nd0$tumor.size <- NA_real_
      p0 <- suppressWarnings(predict(fit, newdata = nd0, prediction_time = s, horizon = H))
      m0 <- match(as.character(at$episode_id), names(p0$risk_prob_1))
      ## frailty fits: each test episode's patient's earlier episodes, under the episode's id
      earlier <- do.call(rbind, lapply(seq_len(nrow(at)), function(j) {
        h <- ED[ED$id == at$id[j] & ED$episode < at$episode[j], ]
        if (nrow(h)) h$id <- as.character(at$episode_id[j])
        h
      }))
      pf <- lapply(list(f = fit_f, fs = fit_fs), function(ft) {
        if (!is.null(earlier) && nrow(earlier)) ft <- updateFrailty(ft, earlier)
        q <- suppressWarnings(predict(ft, newdata = nd, prediction_time = s, horizon = H))
        mm <- match(as.character(at$episode_id), names(q$risk_prob_1))
        list(new = q$risk_prob_1[mm], death = q$risk_prob_2[mm])
      })
      out[[length(out) + 1]] <- data.frame(
        rep = r, fold = f, s = s, id = at$id, episode = at$episode,
        y_any = at$y_any, y_death = at$y_death, y_new = at$y_new,
        bjm_new = p$risk_prob_1[m], bjm_death = p$risk_prob_2[m],
        surv_new = p0$risk_prob_1[m0], surv_death = p0$risk_prob_2[m0],
        frail_new = pf$f$new, frail_death = pf$f$death,
        shared_new = pf$fs$new, shared_death = pf$fs$death,
        lr_any = stats::predict(lg$any, at, type = "response"),
        lr_death = stats::predict(lg$death, at, type = "response"),
        lr_new = stats::predict(lg$new, at, type = "response"))
    }
  }
  cat("repetition", r, "done\n")
}
res <- do.call(rbind, out)
res$bjm_any <- res$bjm_new + res$bjm_death
res$surv_any <- res$surv_new + res$surv_death
res$frail_any <- res$frail_new + res$frail_death
res$shared_any <- res$shared_new + res$shared_death
dir.create(outdir, showWarnings = FALSE)
saveRDS(res, file.path(outdir, "predictions.rds"))
