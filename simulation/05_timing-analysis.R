#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Hierarchical | Timing ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Load packages
library(tidyverse)

# Conditions (must match 01_simulate_conditions.R)
conditions <- expand.grid(
  LowV = c(5, 10), # number of variables per lower order factor
  LowF = c(3, 5, 7), # number of lower order factors per higher order factor (7 = varied, 3-8)
  LowL = c(0.50, 0.70), # lower loading sizes
  HighF = c(1, 2, 4, 6), # number of higher order factors
  HighL = c(0.50, 0.70), # higher order loadings
  HighC = c(0.10, 0.30, 0.50) # higher order correlations
)

# Skip redundant conditions for unidimensional
conditions <- conditions[
  !((conditions$HighF == 1) & (conditions$HighC %in% c(0.30, 0.50))),
]

# Skip variable number of lower order factors for unidimensional
conditions <- conditions[
  !((conditions$HighF == 1) & (conditions$LowF == 7)),
]

# Remove row names
row.names(conditions) <- NULL

# Number of conditions and condition numbers (as formatted in 03_simulation.R)
n_conditions <- nrow(conditions)
n_digits <- latentFactoR:::digits(n_conditions) - 1
conditions$condition <- latentFactoR:::format_integer(seq_len(n_conditions), n_digits)

# Set directory and files (N-<N>_condition-<number>.RData)
DIR <- "./timing/"
FILES <- list.files(DIR, pattern = "^N-.*_condition-.*\\.RData$")

# Parse sample size and condition number from file names
file_N <- as.numeric(sub("^N-([0-9]+)_condition-.*$", "\\1", FILES))
file_condition <- sub("^N-[0-9]+_condition-(.*)\\.RData$", "\\1", FILES)

# Check that every condition has timing files
missing_conditions <- setdiff(conditions$condition, file_condition)
if(length(missing_conditions) > 0){
  warning(
    "No timing files for condition(s): ",
    paste(missing_conditions, collapse = ", "), call. = FALSE
  )
}

# Load every timing file
timing_df <- do.call(
  rbind.data.frame, lapply(seq_along(FILES), function(i){

    # Load file (provides `timing`)
    load(paste0(DIR, FILES[i]))

    # Add sample size and condition
    timing <- as.data.frame(timing)
    timing$N <- file_N[i]
    timing$condition <- file_condition[i]

    # Return timing
    return(timing)

  })
)

# Save timing
save(timing_df, file = "timing_df.RData")

# Make longer
timing_long <- timing_df %>%
  pivot_longer(
    cols = ends_with("_time"),
    names_to = "method",
    values_to = "seconds"
  )

# Breakdown by condition
timing_condition <- timing_long %>%
  filter(method == "prism_time") %>%
  group_by(method, condition) %>%
  summarize(average_seconds = mean(seconds, na.rm = TRUE), .groups = "drop") %>%
  as.data.frame()

# Combine conditions with timing (matched on condition number)
combined <- merge(conditions, timing_condition, by = "condition", sort = FALSE)

# Average number of lower order factors per condition (varies across
# replicates when LowF = 7, so obtain from the simulation results)
load("./results.RData")
lower_factors <- results %>%
  group_by(number) %>%
  summarize(lower_factors = mean(LOWER_FACTORS), .groups = "drop") %>%
  as.data.frame()
combined$lower_factors <- lower_factors$lower_factors[
  match(combined$condition, lower_factors$number)
]

# Determine effect
summary(lm(log(average_seconds) ~ log(lower_factors), data = combined))
plot(
  x = log(combined$lower_factors),
  y = log(combined$average_seconds)
)
