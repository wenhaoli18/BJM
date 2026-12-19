## Cross-validation of predict(type = "recurrent_count") on the colorectal
## data, with and without a frailty. See README.md.
##
## Usage: Rscript count.R [repetitions] [output directory] [data directory]
args <- commandArgs(TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 10L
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
## calendar start of each episode, and each patient's end of follow-up
ED$start <- ave(ED$gap, ED$id, FUN = function(g) c(0, cumsum(g)[-length(g)]))
ED$prev_gap <- ave(ED$gap, ED$id, FUN = function(g) c(NA, g[-length(g)]))
ED$first <- as.integer(ED$episode == 1)
ED$log_prev_gap <- ifelse(ED$first == 1, 0, log(ED$prev_gap))
end_fu <- tapply(events$time, events$id, max)

SURV <- Surv(gap, event_any) ~ who.PS + episode
SURV_F <- Surv(gap, event_any) ~ who.PS + episode + frailty(id)
CRF <- event_type ~ gap + who.PS + episode
LONG <- tumor.size ~ time_in_episode + gap + gap:time_in_episode + episode + event_type + event_type:time_in_episode
H <- 1                            # window: one year
LMS <- c(0, 0.25)                 # landmarks: years since the episode started
N_SIM <- 200

## episodes open at landmark s whose window (start + s, start + s + H] is fully observed
landmark <- function(s) {
  at <- ED[ED$gap > s, ]
  from <- at$start + s; to <- from + H
  died <- vapply(seq_len(nrow(at)), function(j) any(events$id == at$id[j] & events$status == 2 &
                                                      events$time <= to[j]), logical(1))
  at <- at[died | end_fu[as.character(at$id)] >= to, ]
  from <- at$start + s; to <- from + H
  at$n_new <- vapply(seq_len(nrow(at)), function(j) sum(events$id == at$id[j] & events$status == 1 &
                                                          events$time > from[j] & events$time <= to[j]), numeric(1))
  at$death <- vapply(seq_len(nrow(at)), function(j) as.integer(any(events$id == at$id[j] & events$status == 2 &
                                                                     events$time <= to[j])), numeric(1))
  lab <- LD[LD$episode_id %in% at$episode_id & LD$time_in_episode <= s, ]
  last <- lab[order(lab$episode_id, -lab$time_in_episode), ]
  last <- last[!duplicated(last$episode_id), ]
  at$last_y <- last$tumor.size[match(at$episode_id, last$episode_id)]
  at$s <- s
  list(at = at[!is.na(at$last_y), ], lab = lab)
}
LM <- lapply(LMS, landmark)

ids <- unique(ED$id)
out <- list()
for (r in seq_len(reps)) {
  set.seed(100 + r)
  fold <- sample(rep(1:5, length.out = length(ids)))
  for (f in 1:5) {
    tr <- ids[fold != f]; te <- ids[fold == f]
    fits <- lapply(list(bjm = list(SURV, LONG), frail = list(SURV_F, LONG),
                        shared = list(SURV_F, update(LONG, . ~ . + frailty_score))), function(m)
      suppressWarnings(suppressMessages(fitBJM(
        ED[ED$id %in% tr, ], LD[LD$id %in% tr, ], form_marginal_surv = m[[1]], form_conditional_cr = CRF,
        long_sub_fixed = m[[2]], long_sub_random = ~ time_in_episode | episode_id,
        time_variable = "time_in_episode"))))
    ## Poisson regressions of the count on the last tumor size, with and without the previous gap
    trl <- do.call(rbind, lapply(LM, `[[`, "at")); trl <- trl[trl$id %in% tr, ]
    po <- stats::glm(n_new ~ last_y + factor(s) + who.PS + episode, stats::poisson, trl)
    po_h <- stats::glm(n_new ~ last_y + factor(s) + who.PS + episode + first + log_prev_gap, stats::poisson, trl)
    for (L in LM) {
      at <- L$at[L$at$id %in% te, ]
      s <- at$s[1]
      nd <- L$lab[L$lab$episode_id %in% at$episode_id, ]
      nd$id <- as.character(nd$episode_id)
      nd$gap <- NA_real_; nd$event_any <- 0L; nd$event_type <- NA_integer_
      earlier <- do.call(rbind, lapply(seq_len(nrow(at)), function(j) {
        h <- ED[ED$id == at$id[j] & ED$episode < at$episode[j], names(b$episode_data)]
        if (nrow(h)) h$id <- as.character(at$episode_id[j])
        h
      }))
      pc <- lapply(names(fits), function(m) {
        ft <- fits[[m]]
        if (m != "bjm" && !is.null(earlier) && nrow(earlier)) ft <- updateFrailty(ft, earlier)
        q <- suppressWarnings(predict(ft, newdata = nd, prediction_time = s, horizon = H,
                                      type = "recurrent_count", n_sim = N_SIM, max_stages = 15,
                                      seed = 1000 * r + 10 * f + which(LMS == s)))$summary
        q[match(as.character(at$episode_id), as.character(q[[1]])), ]
      })
      names(pc) <- names(fits)
      d <- data.frame(rep = r, fold = f, s = s, id = at$id, episode = at$episode,
                      n_new = at$n_new, death = at$death)
      for (m in names(pc)) {
        d[[paste0(m, "_mean")]] <- pc[[m]]$mean_count
        d[[paste0(m, "_ge1")]] <- pc[[m]]$p_ge1
        d[[paste0(m, "_death")]] <- pc[[m]]$p_death
      }
      for (m in c("pois", "poish")) {
        mu <- stats::predict(if (m == "pois") po else po_h, at, type = "response")
        d[[paste0(m, "_mean")]] <- mu
        d[[paste0(m, "_ge1")]] <- 1 - exp(-mu)
        d[[paste0(m, "_death")]] <- NA_real_
      }
      out[[length(out) + 1]] <- d
    }
  }
  cat("repetition", r, "done\n")
}
res <- do.call(rbind, out)
dir.create(outdir, showWarnings = FALSE)
saveRDS(res, file.path(outdir, "count_predictions.rds"))
