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
eta03 <- function(c03){
  none <- list(eta_hours = NA_real_, eta_upper_hours = NA_real_, current_pass_hours = NA_real_, lower_bound = FALSE, current_N = NA)
  if(nrow(c03) < 3) return(none)
  c03 <- c03[order(c03$mtime),]
  d <- data.frame(id = c03$id, N = c03$N, seconds = c(NA, as.numeric(diff(c03$mtime), units = "secs")))
  d <- merge(d[!is.na(d$seconds) & d$seconds > 0,], conditions[, c("id", "p")], by = "id")
  cur_N <- c03$N[which.max(c03$mtime)]
  todo <- expand.grid(id = conditions$id, N = N_levels, stringsAsFactors = FALSE)
  todo <- todo[!paste(todo$id, todo$N) %in% paste(c03$id, c03$N),]
  if(!nrow(todo)) return(list(eta_hours = 0, eta_upper_hours = 0, current_pass_hours = 0, lower_bound = FALSE, current_N = cur_N))
  todo$p <- conditions$p[match(todo$id, conditions$id)]
  seen_N <- sort(unique(d$N))
  usable_N <- seen_N[sapply(seen_N, function(n) sum(d$N == n) >= 5)]
  fit <- NULL; uses_N <- FALSE
  if(nrow(d) >= 10){
    if(length(usable_N) >= 2){
      fit <- try(lm(log(seconds) ~ log(p) + log(N), data = d[d$N %in% usable_N,]), silent = TRUE); uses_N <- TRUE
    } else fit <- try(lm(log(seconds) ~ log(p), data = d), silent = TRUE)
    if(inherits(fit, "try-error")) fit <- NULL
  }
  if(is.null(fit)){
    # Not enough to model: recent average duration
    per <- mean(tail(d$seconds, 20)) / 3600
    # Upper figure: cost grows in proportion to N beyond the N seen so far
    up <- sum(per * pmax(1, todo$N / max(seen_N)))
    lb <- length(seen_N) < length(N_levels)
    return(list(eta_hours = nrow(todo) * per, eta_upper_hours = if(lb) up else nrow(todo) * per,
                current_pass_hours = sum(todo$N == cur_N) * per, lower_bound = lb, current_N = cur_N))
  }
  newdata <- todo
  if(uses_N){
    # N levels not seen yet are priced at the largest N seen so far (no extrapolation)
    newdata$N <- ifelse(newdata$N %in% usable_N, newdata$N, max(usable_N))
    lower_bound <- any(!N_levels %in% usable_N)
  } else lower_bound <- length(N_levels) > 1
  pred <- exp(predict(fit, newdata = newdata)) * mean(exp(residuals(fit))) / 3600
  ref_N <- if(uses_N) max(usable_N) else max(seen_N)
  scale <- if(lower_bound) pmax(1, todo$N / ref_N) else 1
  list(eta_hours = sum(pred), eta_upper_hours = sum(pred * scale), current_pass_hours = sum(pred[todo$N == cur_N]),
       lower_bound = lower_bound, current_N = cur_N)
}
e03 <- eta03(c03)
s03 <- list(
  done = nrow(c03), total = total03,
  last_write = if(nrow(c03)) iso(max(c03$mtime)) else NULL,
  first_write = if(nrow(c03)) iso(min(c03$mtime)) else NULL,
  eta_hours = e03$eta_hours, eta_upper_hours = e03$eta_upper_hours, eta_lower_bound = e03$lower_bound,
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
  r$LOWER_CORRECT <- as.numeric(r$LOWER_CORRECT); r$HIGHER_CORRECT <- as.numeric(r$HIGHER_CORRECT)
  r$Overlap <- as.logical(r$Overlap); r$Error <- as.logical(r$Error)

  # A) Table 1: method x overlap x error x skew
  A <- agg(r, c("METHOD", "Overlap", "Error", "SKEW"))

  # Focal methods only for the figures
  f <- r[r$METHOD %in% focal,]

  # B) Figures 3-4: method x lower factors x higher factors x N
  B <- agg(f, c("METHOD", "LowF", "HighF", "N"))

  # C) Figure 5: best / worst level of each design factor
  C <- bind_rows(lapply(design_factors, function(g){
    a <- agg(f, c("METHOD", g)); a$factor <- g; a$level <- as.character(a[[g]]); a[[g]] <- NULL; a
  }))

  # D) Figure 6: adverse-condition combinations
  f$O <- f$Overlap; f$V <- f$LowV == 5; f$F <- f$LowL == 0.50; f$S <- f$HighL == 0.70
  f$big <- f$N == 10000
  D <- agg(f, c("METHOD", "O", "V", "F", "S", "big"))

  list(A = A, B = B, C = C, D = D)
}

# Cache per-file summaries (key = name + size + mtime) so reruns only read new files
cache <- if(file.exists(cache_file)) try(readRDS(cache_file), silent = TRUE) else list()
if(inherits(cache, "try-error") || !is.list(cache)) cache <- list()
if(nrow(c03)){
  keys <- paste(c03$file, c03$size, as.numeric(c03$mtime))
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
