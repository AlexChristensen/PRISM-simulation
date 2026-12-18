#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### PRISM simulation | Storyboard data collector ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Scans the simulation folder for progress of scripts 01-03 and aggregates
# whatever results exist for Table 1 and Figures 3-6, then writes
# `storyboard_data.json` (next to this script, or to `out_file`).
#
# Usage (from anywhere):
#   Rscript storyboard/build_storyboard_data.R [sim_dir] [out_file]
#
# Read-only with respect to the simulation: nothing in `sim_dir` is modified.

suppressMessages({library(dplyr); library(jsonlite)})

args <- commandArgs(trailingOnly = TRUE)
script_dir <- tryCatch(
  dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
  error = function(e) getwd()
)
sim_dir <- if(length(args) >= 1) args[1] else normalizePath(file.path(script_dir, "..", "simulation"))
out_file <- if(length(args) >= 2) args[2] else file.path(script_dir, "storyboard_data.json")
cache_file <- file.path(script_dir, ".results_cache.rds")

#%%%%%%%%%%%%%%%%%%#
#### Design ----
#%%%%%%%%%%%%%%%%%%#

# Same design as scripts 01-03
conditions <- expand.grid(
  LowV = c(5, 10), LowF = c(3, 5, 7), LowL = c(0.50, 0.70),
  HighF = c(1, 2, 4, 6), HighL = c(0.50, 0.70), HighC = c(0.10, 0.30, 0.50)
)
conditions <- conditions[!((conditions$HighF == 1) & (conditions$HighC %in% c(0.30, 0.50))),]
conditions <- conditions[!((conditions$HighF == 1) & (conditions$LowF == 7)),]
row.names(conditions) <- NULL
n_conditions <- nrow(conditions)
n_digits <- nchar(as.character(n_conditions)) # as in latentFactoR:::digits(); ids are zero padded
conditions$id <- sprintf(paste0("%0", n_digits, "d"), seq_len(n_conditions))
N_levels <- c(500, 1000, 2500, 5000, 10000)
n_replicates <- 200

iso <- function(t) format(as.POSIXct(t, tz = "UTC"), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
now <- Sys.time()

# Condition ids are zero padded to 3 digits in the existing output
id_from <- function(x) sprintf("%03d", as.integer(x))

file_info <- function(dir, pattern){
  if(!dir.exists(dir)) return(data.frame(file = character(), mtime = as.POSIXct(character()), size = numeric()))
  files <- list.files(dir, pattern = pattern, full.names = TRUE)
  info <- file.info(files)
  data.frame(file = basename(files), mtime = info$mtime, size = info$size, stringsAsFactors = FALSE)
}

# Estimate remaining time from per-file durations (sorted by write time)
eta_hours <- function(mtimes, remaining, last = 20){
  if(remaining <= 0) return(0)
  if(length(mtimes) < 3) return(NA_real_)
  d <- as.numeric(diff(sort(mtimes)), units = "secs")
  d <- tail(d, last)
  remaining * mean(d) / 3600
}

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Script 01: conditions ----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

c01 <- file_info(file.path(sim_dir, "conditions"), "^condition_\\d+\\.RData$")
c01$id <- id_from(sub("^condition_(\\d+)\\.RData$", "\\1", c01$file))
c01 <- c01[order(c01$id),]
# Duration of condition i = write time of i minus write time of i - 1
c01$seconds <- if(nrow(c01)) c(NA, as.numeric(diff(c01$mtime), units = "secs")) else numeric(0)

# Expected number of variables (7 = varied 3-8, mean 5.5) to predict later (larger) conditions
conditions$p <- conditions$LowV * ifelse(conditions$LowF == 7, 5.5, conditions$LowF) * conditions$HighF
# Hours left, given the condition ids finished so far and when each finished. Fits
# log(seconds) ~ log(variables) on the finished conditions (needs >= 10) to predict the
# rest, which are larger; otherwise falls back to the recent average duration.
eta_by_size <- function(ids, times){
  o <- order(ids); ids <- ids[o]; times <- times[o]
  remaining_ids <- setdiff(conditions$id, ids)
  if(!length(remaining_ids)) return(0)
  est <- NA_real_
  if(length(ids) >= 10){
    d <- data.frame(id = ids, seconds = c(NA, as.numeric(diff(times), units = "secs")))
    d <- merge(d[!is.na(d$seconds) & d$seconds > 0,], conditions[, c("id", "p")], by = "id")
    fit <- try(lm(log(seconds) ~ log(p), data = d), silent = TRUE)
    if(!inherits(fit, "try-error")){
      pred <- exp(predict(fit, newdata = data.frame(p = conditions$p[match(remaining_ids, conditions$id)])))
      # smearing correction for back-transformed log model
      est <- sum(pred) * mean(exp(residuals(fit))) / 3600
    }
  }
  if(is.na(est)) est <- eta_hours(times, length(remaining_ids))
  est
}
eta01 <- eta_by_size(c01$id, c01$mtime)

s01 <- list(
  done = nrow(c01), total = n_conditions,
  last_write = if(nrow(c01)) iso(max(c01$mtime)) else NULL,
  first_write = if(nrow(c01)) iso(min(c01$mtime)) else NULL,
  eta_hours = eta01,
  items = data.frame(id = c01$id, t = iso(c01$mtime), mb = round(c01$size / 1e6, 1), sec = round(c01$seconds, 1))
)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Script 02: data files ----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

count_data <- function(skew){
  info <- file_info(file.path(sim_dir, "data", skew), "^condition-\\d+_replicate-\\d+\\.RData$")
  if(!nrow(info)) return(list(counts = table(character()), last = NA, n = 0))
  id <- id_from(sub("^condition-(\\d+)_.*$", "\\1", info$file))
  list(counts = table(id), last = max(info$mtime), n = nrow(info), mtimes = info$mtime,
       last_by_id = tapply(info$mtime, id, max))
}
d_ext <- count_data("extreme"); d_mod <- count_data("moderate")
per_condition02 <- data.frame(
  id = conditions$id,
  extreme = as.integer(d_ext$counts[conditions$id]),
  moderate = as.integer(d_mod$counts[conditions$id])
)
per_condition02[is.na(per_condition02)] <- 0L
complete02 <- per_condition02$extreme >= n_replicates & per_condition02$moderate >= n_replicates
cond_done02 <- sum(complete02)
# A condition is finished when its last replicate file (either skew) has been written
finish02 <- do.call(c, lapply(per_condition02$id[complete02], function(i){
  max(d_ext$last_by_id[[i]], d_mod$last_by_id[[i]])
}))
per_condition02$t <- NA_character_
if(length(finish02)){
  finish02 <- as.POSIXct(finish02, origin = "1970-01-01", tz = "UTC") # tapply drops the POSIXct class
  per_condition02$t[complete02] <- iso(finish02)
  per_condition02$sec <- NA_real_
  per_condition02$sec[complete02] <- round(c(NA, as.numeric(diff(finish02), units = "secs")), 1)
}
eta02 <- if(length(finish02) >= 2) eta_by_size(per_condition02$id[complete02], finish02) else NA_real_
last02 <- suppressWarnings(max(c(d_ext$last, d_mod$last), na.rm = TRUE))
first02 <- suppressWarnings(min(c(d_ext$mtimes, d_mod$mtimes), na.rm = TRUE))
s02 <- list(
  done = cond_done02, total = n_conditions, files = d_ext$n + d_mod$n,
  files_total = n_conditions * n_replicates * 2, per_skew_expected = n_replicates,
  last_write = if(is.finite(last02)) iso(last02) else NULL,
  first_write = if(is.finite(first02)) iso(first02) else NULL,
  eta_hours = eta02,
  items = per_condition02
)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Script 03: results files ----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

c03 <- file_info(file.path(sim_dir, "results"), "^N-\\d+_condition-\\d+\\.RData$")
c03$N <- as.integer(sub("^N-(\\d+)_.*$", "\\1", c03$file))
c03$id <- id_from(sub("^.*condition-(\\d+)\\.RData$", "\\1", c03$file))
c03 <- c03[order(c03$mtime),]
total03 <- n_conditions * length(N_levels)

# Time left for script 03. Runs go N-major (all conditions at N = 500, then 1000, ...),
# so the time between consecutive result files is the duration of a run. Once >= 10
# durations exist, fit log(seconds) ~ log(variables) [+ log(N) when >= 2 sample sizes have
# >= 5 durations each] and sum predictions over the runs still to do. Sample sizes that
# have not run yet are assumed to cost the same as the largest N seen, so until then the
# total is a lower bound (`lower_bound`). `current_pass_hours` is the time left at the N
# currently running.
# Times that fall inside a stretch when script 03 was stopped (stuck at a sudo prompt)
known_pauses <- as.POSIXct("2026-12-13 08:30:00")

# PRISM and Lower Order Louvain were replaced by faster C versions after condition 220 at N = 500.
# That run straddles the restart and counts as old; every run finished after it is "new speed".
# Once any exist, the forecast is calibrated on those runs only (see `post` in eta03).
switch_N <- 500L; switch_id <- id_from(220)

# Compute time per run (CPU seconds summed over replicates) from a script 03 timing folder,
# split into parallel analysis and everything else
read_timing <- function(dir){
  files <- list.files(dir, pattern = "^N-[0-9]+_condition-[0-9]+\\.RData$", full.names = TRUE)
  if(!length(files)) return(NULL)
  do.call(rbind, lapply(files, function(f){
    e <- new.env()
    if(inherits(try(load(f, envir = e), silent = TRUE), "try-error")) return(NULL)
    is_pa <- grepl("^(pa|pca|paf)", colnames(e$timing))
    data.frame(id = as.integer(sub(".*condition-([0-9]+).*", "\\1", basename(f))),
               N = as.numeric(sub("^N-([0-9]+)_.*", "\\1", basename(f))),
               pa = sum(e$timing[, is_pa], na.rm = TRUE), other = sum(e$timing[, !is_pa], na.rm = TRUE))
  }))
}

# Estimate from the previous full run (initial/timing): take each condition's old cost at the same N
# and scale it by how much more the finished runs of this study have cost than their old matches.
# The previous design is this one without the varied (3-8) lower order factor level.
eta_prior <- function(c03, seconds, todo){
  old <- read_timing(file.path(sim_dir, "initial", "timing"))
  new <- read_timing(file.path(sim_dir, "timing"))
  if(is.null(old) || is.null(new)) return(NULL)
  g <- expand.grid(LowV = c(5, 10), LowF = c(3, 5), LowL = c(.5, .7),
                   HighF = c(1, 2, 4, 6), HighL = c(.5, .7), HighC = c(.1, .3, .5))
  g <- g[!(g$HighF == 1 & g$HighC %in% c(.3, .5)),]
  keys <- c("LowV", "LowF", "LowL", "HighF", "HighL", "HighC")
  old <- cbind(old, g[old$id,])
  # How cost rises with size in the old run, used to stretch LowF = 5 to the varied level (mean 5.5)
  size <- old$LowV * old$LowF * old$HighF
  b_pa <- coef(lm(log(old$pa) ~ log(size)))[[2]]; b_other <- coef(lm(log(old$other) ~ log(size)))[[2]]
  match_old <- function(id, N){
    d <- conditions[match(id, conditions$id), keys]; d$N <- N
    varied <- d$LowF == 7; d$LowF[varied] <- 5
    k <- match(do.call(paste, d[c(keys, "N")]), do.call(paste, old[c(keys, "N")]))
    data.frame(pa = old$pa[k] * ifelse(varied, 1.1^b_pa, 1), other = old$other[k] * ifelse(varied, 1.1^b_other, 1))
  }
  # Finished runs that have both a current timing file and an old match
  done <- data.frame(id = c03$id, N = c03$N, wall = seconds, stopped = c03$stopped, use = c03$use)
  k <- match(paste(as.integer(done$id), done$N), paste(new$id, new$N))
  done$pa <- new$pa[k]; done$other <- new$other[k]
  m <- match_old(done$id, done$N); done$pa_old <- m$pa; done$other_old <- m$other
  done$p <- conditions$p[match(done$id, conditions$id)]
  cal <- done[done$use & !is.na(done$pa) & !is.na(done$pa_old),]
  if(nrow(cal) < (if(any(!c03$use)) 1 else 5)) return(NULL)
  other_ratio <- sum(cal$other) / sum(cal$other_old)
  # Parallel analysis got relatively dearer as size grows; held flat beyond the sizes run so far
  # (with fewer than 5 matched runs, as just after the C switch, one flat ratio instead of a fit)
  if(nrow(cal) >= 5){
    fit <- lm(log(pa / pa_old) ~ log(p), data = cal)
    pa_ratio <- function(p) exp(predict(fit, data.frame(p = pmin(pmax(p, min(cal$p)), max(cal$p)))))
  } else {
    flat <- sum(cal$pa) / sum(cal$pa_old)
    pa_ratio <- function(p) rep(flat, length(p))
  }
  # Replicate-seconds of compute done per second on the clock
  timed <- done[done$use & !done$stopped & !is.na(done$wall) & !is.na(done$pa),]
  speedup <- sum(timed$pa + timed$other) / sum(timed$wall)
  t_old <- match_old(todo$id, todo$N)
  per <- (other_ratio * t_old$other + pa_ratio(conditions$p[match(todo$id, conditions$id)]) * t_old$pa) / speedup
  if(anyNA(per)) return(NULL)
  list(seconds = per, other_ratio = other_ratio, pa_ratio = range(pa_ratio(cal$p)), speedup = speedup,
       matched = nrow(cal))
}

eta03 <- function(c03){
  none <- list(eta_hours = NA_real_, current_pass_hours = NA_real_, current_N = NA,
               left_same = NA, left_near = NA, pauses = 0)
  if(nrow(c03) < 3) return(none)
  c03 <- c03[order(c03$mtime),]
  seconds <- c(NA, as.numeric(diff(c03$mtime), units = "secs"))
  # A pause is not run time: charge that run the average of the runs before it
  pauses <- 0; c03$stopped <- FALSE
  for(k in seq_len(nrow(c03))[-1]){
    if(any(known_pauses > c03$mtime[k - 1] & known_pauses < c03$mtime[k])){
      seconds[k] <- mean(seconds[seq_len(k - 1)], na.rm = TRUE); pauses <- pauses + 1; c03$stopped[k] <- TRUE
    }
  }
  # New-speed runs: finished after the switch run. Until one exists, all runs are used as before.
  sw <- c03$mtime[c03$N == switch_N & c03$id == switch_id]
  post <- if(length(sw)) c03$mtime > sw[1] else rep(FALSE, nrow(c03))
  c03$use <- if(any(post)) post else rep(TRUE, nrow(c03))
  ok <- !is.na(seconds) & seconds > 0 & c03$use
  done_id <- c03$id[ok]; done_s <- seconds[ok]

  # Time per run for every condition, pooled over sample sizes, from the most similar finished runs:
  # the same condition, else the same size (LowV, LowF, HighF), else the nearest size
  size <- paste(conditions$LowV, conditions$LowF, conditions$HighF)
  by_id <- tapply(done_s, done_id, mean)
  done_size <- size[match(done_id, conditions$id)]
  by_size <- tapply(done_s, done_size, mean)
  size_p <- conditions$p[match(names(by_size), size)]
  per <- vapply(seq_len(nrow(conditions)), function(k){
    if(conditions$id[k] %in% names(by_id)) return(by_id[[as.character(conditions$id[k])]])
    if(size[k] %in% names(by_size)) return(by_size[[size[k]]])
    gap <- abs(log(size_p) - log(conditions$p[k]))
    mean(by_size[gap == min(gap)])
  }, numeric(1))
  similar <- conditions$id %in% names(by_id) | size %in% names(by_size)

  cur_N <- c03$N[nrow(c03)]
  todo <- expand.grid(id = conditions$id, N = N_levels, stringsAsFactors = FALSE)
  todo <- todo[!paste(todo$id, todo$N) %in% paste(c03$id, c03$N),]
  k <- match(todo$id, conditions$id)
  prior <- if(nrow(todo)) eta_prior(c03, seconds, todo)
  if(!is.null(prior)){
    return(list(eta_hours = sum(prior$seconds) / 3600, current_pass_hours = sum(prior$seconds[todo$N == cur_N]) / 3600,
                current_N = cur_N, left_same = NA, left_near = NA, pauses = pauses, method = "prior",
                other_ratio = round(prior$other_ratio, 1), pa_ratio_lo = round(prior$pa_ratio[1], 1),
                pa_ratio_hi = round(prior$pa_ratio[2], 1), matched = prior$matched, post_n = sum(post)))
  }
  list(eta_hours = sum(per[k]) / 3600, current_pass_hours = sum(per[k][todo$N == cur_N]) / 3600,
       current_N = cur_N, left_same = sum(similar[k]), left_near = sum(!similar[k]), pauses = pauses, post_n = sum(post))
}
e03 <- eta03(c03)
s03 <- list(
  done = nrow(c03), total = total03,
  last_write = if(nrow(c03)) iso(max(c03$mtime)) else NULL,
  first_write = if(nrow(c03)) iso(min(c03$mtime)) else NULL,
  eta_hours = e03$eta_hours, left_same = e03$left_same, left_near = e03$left_near, pauses = e03$pauses, method = e03$method,
  other_ratio = e03$other_ratio, pa_ratio_lo = e03$pa_ratio_lo, pa_ratio_hi = e03$pa_ratio_hi, matched = e03$matched, post_n = e03$post_n,
  current_N = e03$current_N, current_pass_hours = e03$current_pass_hours,
  per_N = lapply(N_levels, function(n) list(N = n, done = sum(c03$N == n), total = n_conditions)),
  items = data.frame(id = c03$id, N = c03$N, t = iso(c03$mtime))
)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Results aggregation ----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

outcomes <- c("LOWER_CORRECT", "lower_ari", "HIGHER_CORRECT", "higher_ari")
# Parallel analysis variants x factor score types (ids as in source/methods/02_parallel_analysis.R);
# all are kept so the page can pick the best PApca and best PApaf variant
pa_ids <- as.vector(outer(c("pca", "paf_psych", "paf_smc"), c("bartlett", "tenberge", "thurstone"), paste, sep = "_"))
focal <- c("prism", "lower_louvain", pa_ids)
design_factors <- c("LowV", "LowF", "LowL", "HighL", "HighF", "HighC", "N", "SKEW", "Overlap", "Error")

# Sufficient statistics (n, sum, sum of squares) per group for each outcome,
# so that groups can be combined across files without keeping every row
agg <- function(df, groups){
  out <- df %>% group_by(across(all_of(groups))) %>%
    summarize(across(all_of(outcomes), list(
      n = ~sum(!is.na(.x)), s = ~sum(as.numeric(.x), na.rm = TRUE), ss = ~sum(as.numeric(.x)^2, na.rm = TRUE)
    ), .names = "{.col}__{.fn}"), reps = n(), .groups = "drop")
  as.data.frame(out)
}

combine <- function(parts, groups){
  all <- bind_rows(parts)
  stat_cols <- setdiff(colnames(all), groups)
  out <- all %>% group_by(across(all_of(groups))) %>% summarize(across(all_of(stat_cols), sum), .groups = "drop")
  as.data.frame(out)
}

# Turn sufficient statistics into means and Monte Carlo SEs
finish <- function(x, vars){
  for(v in vars){
    n <- x[[paste0(v, "__n")]]; s <- x[[paste0(v, "__s")]]; ss <- x[[paste0(v, "__ss")]]
    m <- s / n
    variance <- pmax(ss / n - m^2, 0) * n / pmax(n - 1, 1)
    x[[paste0(v, "_mean")]] <- round(m, 5)
    x[[paste0(v, "_se")]] <- round(sqrt(variance / n), 5)
    x[[paste0(v, "_n")]] <- n
  }
  keep <- c(setdiff(colnames(x), grep("__(n|s|ss)$", colnames(x), value = TRUE)))
  x[, keep, drop = FALSE]
}

summarize_file <- function(path){
  e <- new.env(); load(path, envir = e)
  r <- e$result
  # Drop malformed rows (a failed replicate can leave an error message in every column)
  ok <- !is.na(suppressWarnings(as.numeric(as.character(r$N))))
  if(any(!ok)) message("  note: ", sum(!ok), " malformed row(s) skipped in ", basename(path))
  r <- r[ok, , drop = FALSE]
  for(v in c("N", "LowF", "HighF")) r[[v]] <- as.numeric(as.character(r[[v]]))
  # Accuracy scores the number of dimensions each method estimated (`*_estimated`),
  # not the number left with an item assigned (`*_dimensions`, which is what the
  # LOWER_CORRECT / HIGHER_CORRECT columns of script 03 use)
  if(!all(c("lower_estimated", "higher_estimated") %in% names(r))) stop("no estimated counts in ", basename(path))
  num <- function(x) as.numeric(as.character(x))
  r$LOWER_CORRECT <- as.numeric(num(r$lower_estimated) == num(r$LOWER_FACTORS))
  r$HIGHER_CORRECT <- as.numeric(num(r$higher_estimated) == r$HighF) # NA: no second order level
  r$Overlap <- as.logical(r$Overlap); r$Error <- as.logical(r$Error)

  # A) Table 1: method x overlap x error x skew
  A <- agg(r, c("METHOD", "Overlap", "Error", "SKEW"))

  # Focal methods only for the figures
  f <- r[r$METHOD %in% focal,]

  # B) Figures 3-4: method x lower factors x higher factors x N
  B <- agg(f, c("METHOD", "LowF", "HighF", "N"))

  # C) Figure 5 and the level heatmap: every method at each level of each design factor
  C <- bind_rows(lapply(design_factors, function(g){
    a <- agg(r, c("METHOD", g)); a$factor <- g; a$level <- as.character(a[[g]]); a[[g]] <- NULL; a
  }))

  # D) Figure 6: adverse-condition combinations
  f$O <- f$Overlap; f$V <- f$LowV == 5; f$F <- f$LowL == 0.50; f$S <- f$HighL == 0.70
  f$big <- f$N == 10000
  D <- agg(f, c("METHOD", "O", "V", "F", "S", "big"))

  # E) Error direction at each level: estimated minus true number of dimensions
  # (counts in five bins plus the summed signed error for the bias)
  err <- function(estimate, truth, level){
    d <- estimate - truth
    data.frame(METHOD = r$METHOD, level = level, under2 = d <= -2, under1 = d == -1,
               exact = d == 0, over1 = d == 1, over2 = d >= 2, bias = d, total = 1)[!is.na(d),]
  }
  E <- bind_rows(
    err(num(r$lower_estimated), num(r$LOWER_FACTORS), "first"),
    err(num(r$higher_estimated), r$HighF, "second") # NA: no second order level
  ) %>% group_by(METHOD, level) %>% summarize(across(everything(), sum), .groups = "drop") %>% as.data.frame()

  list(A = A, B = B, C = C, D = D, E = E)
}

# Cache per-file summaries (key = name + size + mtime) so reruns only read new files
cache <- if(file.exists(cache_file)) try(readRDS(cache_file), silent = TRUE) else list()
if(inherits(cache, "try-error") || !is.list(cache)) cache <- list()
if(nrow(c03)){
  keys <- paste("estimated-errors-levels", c03$file, c03$size, as.numeric(c03$mtime)) # first field = scoring rule
  # Skip files written in the last 5 seconds (may still be mid-write)
  settled <- as.numeric(difftime(now, c03$mtime, units = "secs")) > 5
  for(i in which(settled & !(keys %in% names(cache)))){
    res <- try(summarize_file(file.path(sim_dir, "results", c03$file[i])), silent = TRUE)
    if(!inherits(res, "try-error")) cache[[keys[i]]] <- res
  }
  cache <- cache[names(cache) %in% keys] # drop stale entries
  saveRDS(cache, cache_file)
  parts <- cache[keys[keys %in% names(cache)]]
} else parts <- list()

results <- list(available = length(parts) > 0, files_used = length(parts))
if(length(parts)){
  N_seen <- sort(unique(unlist(lapply(parts, function(p) unique(p$B$N)))))
  results$N_seen <- I(as.numeric(N_seen)) # I() keeps a length-1 vector a JSON array
  A <- finish(combine(lapply(parts, `[[`, "A"), c("METHOD", "Overlap", "Error", "SKEW")), outcomes)
  B <- finish(combine(lapply(parts, `[[`, "B"), c("METHOD", "LowF", "HighF", "N")), outcomes)
  C <- finish(combine(lapply(parts, `[[`, "C"), c("METHOD", "factor", "level")), outcomes)
  D <- finish(combine(lapply(parts, `[[`, "D"), c("METHOD", "O", "V", "F", "S", "big")), outcomes)
  rename <- function(x) setNames(x, sub("^LOWER_CORRECT", "l_acc", sub("^lower_ari", "l_ari",
    sub("^HIGHER_CORRECT", "h_acc", sub("^higher_ari", "h_ari", colnames(x))))))
  results$table1 <- rename(A); results$fig34 <- rename(B)
  results$fig5 <- rename(C); results$fig6 <- rename(D)
  results$errors <- combine(lapply(parts, `[[`, "E"), c("METHOD", "level"))
}

#%%%%%%%%%%%%%%#
#### Write ----
#%%%%%%%%%%%%%%#

payload <- list(
  generated_at = iso(now),
  design = list(
    n_conditions = n_conditions, n_replicates = n_replicates, N_levels = N_levels,
    conditions = conditions[, c("id", "LowV", "LowF", "LowL", "HighF", "HighL", "HighC")]
  ),
  s01 = s01, s02 = s02, s03 = s03, results = results
)
write_json(payload, out_file, dataframe = "rows", auto_unbox = TRUE, na = "null", digits = NA, null = "null")
cat(sprintf(
  "Wrote %s\n  01: %d/%d conditions | 02: %d/%d conditions | 03: %d/%d runs | results files used: %d\n",
  out_file, s01$done, s01$total, s02$done, s02$total, s03$done, s03$total, results$files_used
))

# Inline the data into the page template -> index.html (the file that gets published)
template_file <- file.path(script_dir, "template.html")
if(file.exists(template_file)){
  html <- paste(readLines(template_file, warn = FALSE), collapse = "\n")
  json <- paste(readLines(out_file, warn = FALSE), collapse = "")
  json <- gsub("</", "<\\\\/", json, fixed = TRUE) # keep "</script>" out of the inline data
  html <- sub("/*__DATA__*/null", json, html, fixed = TRUE)
  html_file <- sub("storyboard_data\\.json$", "index.html", out_file)
  if(html_file == out_file) html_file <- file.path(dirname(out_file), "index.html")
  writeLines(html, html_file, useBytes = TRUE)
  cat(sprintf("Wrote %s (%.0f KB)\n", html_file, file.size(html_file) / 1024))
}
