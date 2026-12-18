#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Hierarchical | Results ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Provide password
system("sudo -v")
system(sprintf(
  "( while kill -0 %d 2>/dev/null; do sudo -n -v; sleep 60; done ) >/dev/null 2>&1 &",
  Sys.getpid()))
system("sudo sh -c 'echo 3 > /proc/sys/vm/drop_caches'")

# Make sure environment has single threaded applications
Sys.setenv(BLIS_NUM_THREADS = "1")
Sys.setenv(AOCL_NUM_THREADS = "1")
Sys.setenv(OMP_NUM_THREADS = "1")
RhpcBLASctl::blas_set_num_threads(1)
RhpcBLASctl::omp_set_num_threads(1)

# Load packages
library(latentFactoR); library(parallel); library(tidyverse)

# Load sources
source("./source/methods.R")
source("./source/results.R")
source("./source/obtain_results.R")

# Create directory
dir.create("./timing/")
dir.create("./results/")

# Set structure names
structure_names <- c("no_overlap", "no_overlap_error", "overlap", "overlap_error")

# Conditions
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

# Set sample sizes
N <- c(500, 1000, 2500, 5000, 10000)

# Number of conditions
n_conditions <- nrow(conditions)
n_digits <- latentFactoR:::digits(n_conditions) - 1

# Set files
FILES <- list.files("./conditions/")

# Log of failed replicates (appended to across runs)
failure_log <- "./failures.log"

# Loop over sample sizes first so every condition (and condition structure)
# finishes at the current N before moving on to the next N
#
# A condition is skipped at N when its result file already exists, so the
# script can be restarted. Clear `./results/` after changing any method
for(n in N){

  # Loop over conditions
  for(i in seq_along(FILES)){

    # Obtain condition
    condition <- conditions[i,]

    # Set condition number
    condition <- cbind.data.frame(
      number = latentFactoR:::format_integer(i, n_digits), condition
    )

    # Condition row to attach (replicated once per method in `obtain_results`)
    condition_df <- condition

    # Skip if already completed
    result_file <- paste0("./results/N-", n, "_condition-", condition$number, ".RData")
    if(file.exists(result_file)){next}

    # Load replicates
    load(paste0("./conditions/", FILES[i]))

    # Generate replicate results
    result <- mclapply(
      seq_along(replicate), function(j){

        # Set condition structure
        condition_structure <- replicate[[j]]

        # Remove bad generation check
        condition_structure <- condition_structure[structure_names]

        # True number of lower order factors (varies across replicates
        # when LowF = 7, so obtain from the generated structure)
        lower_factors <- condition_structure$no_overlap$parameters$lower$factors

        # Load pre-generated extreme skew data
        load(paste0(
          "./data/extreme/condition-", condition$number,
          "_replicate-", EGAnet:::format_integer(j, 2),
          ".RData"
        ))

        # Load pre-generated moderate skew data
        load(paste0(
          "./data/moderate/condition-", condition$number,
          "_replicate-", EGAnet:::format_integer(j, 2),
          ".RData"
        ))

        # Obtain extreme results
        extreme_results <- obtain_results(extreme_data, condition_structure, condition_df, n)
        extreme_results$SKEW <- "extreme"
        extreme_results$Replicate <- j
        extreme_results$LOWER_FACTORS <- lower_factors
        extreme_results$LOWER_CORRECT <- extreme_results$lower_dimensions == lower_factors
        extreme_results$LOWER_MBE <- extreme_results$lower_dimensions - lower_factors
        extreme_results$HIGHER_CORRECT <- extreme_results$higher_dimensions == condition$HighF
        extreme_results$HIGHER_MBE <- extreme_results$higher_dimensions - condition$HighF

        # Remove row names
        row.names(extreme_results) <- NULL

        # Obtain moderate results
        moderate_results <- obtain_results(moderate_data, condition_structure, condition_df, n)
        moderate_results$SKEW <- "moderate"
        moderate_results$Replicate <- j
        moderate_results$LOWER_FACTORS <- lower_factors
        moderate_results$LOWER_CORRECT <- moderate_results$lower_dimensions == lower_factors
        moderate_results$LOWER_MBE <- moderate_results$lower_dimensions - lower_factors
        moderate_results$HIGHER_CORRECT <- moderate_results$higher_dimensions == condition$HighF
        moderate_results$HIGHER_MBE <- moderate_results$higher_dimensions - condition$HighF

        # Remove row names
        row.names(moderate_results) <- NULL

        # Combine for final result
        final_result <- rbind.data.frame(extreme_results, moderate_results)
        attr(final_result, "timing") <- rbind(
          attributes(extreme_results)$timing, attributes(moderate_results)$timing
        )

        # Combine results
        return(final_result)

      }, mc.cores = 50, mc.preschedule = FALSE
    )

    # Check for failed replicates: an error returns a "try-error" and a
    # killed worker returns `NULL`
    failed <- which(!vapply(result, is.data.frame, logical(1)))

    # Log failures and save nothing, so the next run retries this condition
    if(length(failed) > 0){

      messages <- vapply(result[failed], function(x){
        if(is.null(x)){
          "no result returned (worker killed?)"
        }else{
          trimws(paste(x, collapse = " "))
        }
      }, character(1))
      cat(
        paste0(
          format(Sys.time()), " | N = ", n, " | condition ", condition$number,
          " | replicate ", failed, " | ", messages, "\n"
        ),
        file = failure_log, sep = "", append = TRUE
      )
      cat(paste0(
        "\n N = ", n, ": condition ", condition$number, " had ", length(failed),
        " failed replicate(s); see ", failure_log, "\n"
      ))

      rm(result)
      gc(verbose = FALSE)
      next

    }

    # Obtain timing
    timing <- do.call(rbind, lapply(result, function(x){attributes(x)$timing}))

    # Save timing
    save(timing, file = paste0("./timing/N-", n, "_condition-", condition$number, ".RData"))

    # Combine result
    result <- do.call(rbind.data.frame, result)

    # Save result (renamed once fully written so that an interrupted save is
    # not mistaken for a completed condition)
    save(result, file = paste0(result_file, ".tmp"))
    file.rename(paste0(result_file, ".tmp"), result_file)

    # Remove result
    rm(result)
    gc(verbose = FALSE)
    if((i %% 10) == 0){
      system("sudo sh -c 'echo 3 > /proc/sys/vm/drop_caches'")
    }

    # Print update
    cat(paste0("\r N = ", n, ": Run ", condition$number, " of ", n_conditions, " completed."))

  }

}

# Every condition at every N must be present before combining
expected <- paste0(
  "N-", rep(N, each = length(FILES)), "_condition-",
  latentFactoR:::format_integer(seq_along(FILES), n_digits), ".RData"
)
missing_files <- expected[!file.exists(paste0("./results/", expected))]
if(length(missing_files) > 0){
  stop(
    length(missing_files), " result file(s) missing; see ", failure_log,
    " and run this script again"
  )
}

# Load results
results <- do.call(rbind.data.frame, lapply(expected, function(file){
  load(paste0("./results/", file))
  return(result)
}))

# Save score results
save(results, file = "./results.RData")

# Load results
timing <- do.call(rbind.data.frame, lapply(expected, function(file){
  load(paste0("./timing/", file))
  return(timing)
}))

# Save score results
save(timing, file = "./timing.RData")
