#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Methods | Obtain Methods ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Obtain methods ----
# Runs every method on a simulated sample and returns the `status`,
# `loadings`, `dimensions`, and `timing` of each (lower and higher order)
# Updated 08.12.2026
obtain_methods <- function(simulated)
{

  # Get variable names
  variables <- colnames(simulated$data)

  # Get sample size
  N <- dim(simulated$data)[1]

  # Set parallel analysis iterations
  n_iter <- 100

  # Create timing list
  time_list <- list()

  # Estimate correlations
  time_list$R_time <- system.time(
    R <- polychoric(simulated$data), gcFirst = FALSE
  )

  # Hierarchical EGA
  time_list$network_time <- system.time(
    network <- EGA(R, n = N, plot.EGA = FALSE)$network,
    gcFirst = FALSE
  )

  ## Lower order Louvain
  time_list$lower_louvain_time <- system.time(
    lower_louvain <- lower_order_louvain(network, R, N, variables),
    gcFirst = FALSE
  )

  ## PRISM
  time_list$prism_time <- system.time(
    prism_result <- prism(network, R, N, variables),
    gcFirst = FALSE
  )

  # Estimate lower order for parallel analysis (PApca, PApaf-psych, PApaf-SMC)
  time_list$pa_time <- system.time(
    pa_lower <- parallel_analysis(simulated$data, corr = "polychoric", n.iter = n_iter),
    gcFirst = FALSE
  )

  # Estimate lower and higher order for each parallel analysis variant and
  # factor score type (lower order EFAs are shared through `cache` so their
  # time is attributed to the first variant that needs them)
  pa_higher <- list()
  efa_cache <- new.env()
  for(pa_method in PA_METHODS){

    time_list[[paste0(pa_method, "_time")]] <- system.time(
      for(score_method in SCORE_METHODS){
        pa_higher[[paste(pa_method, score_method, sep = "_")]] <- efa_custom(
          simulated$data, pa_lower[[pa_method]], pa_method, score_method,
          n.iter = n_iter, cache = efa_cache
        )
      }, gcFirst = FALSE
    )

  }

  # Collect results for every parallel analysis x factor score combination
  pa_names <- PA_SCORE_METHODS$METHOD
  pa_loadings_lower <- lapply(pa_higher[pa_names], function(x){x$loadings$lower})
  pa_loadings_higher <- lapply(pa_higher[pa_names], function(x){x$loadings$higher})
  pa_dimensions_lower <- lapply(pa_higher[pa_names], function(x){x$dimensions$lower})
  pa_dimensions_higher <- lapply(pa_higher[pa_names], function(x){x$dimensions$higher})
  pa_status <- lapply(pa_higher[pa_names], function(x){x$status})

  # Estimate lower order for EKC
  time_list$ekc_time <- system.time(
    ekc_lower <- EKC(R, N)$dimensions,
    gcFirst = FALSE
  )

  # Estimate loadings for EKC
  time_list$ekc_loadings_time <- system.time(
    ekc_loadings <- efa(R, ekc_lower, corr = "polychoric", n.obs = N)$loadings,
    gcFirst = FALSE
  )

  # Set maximum dimensions
  k_max <- 2 * simulated$parameters$lower$factors

  # Estimate lower order for MAP and VSS
  time_list$map_vss_time <- system.time(
    map_vss_lower <- map_vss(R, N, k_max),
    gcFirst = FALSE
  )

  # Estimate loadings
  time_list$map_time <- system.time(
    map_loadings <- efa(R, map_vss_lower[["map"]], corr = "polychoric", n.obs = N)$loadings,
    gcFirst = FALSE
  )
  time_list$vss1_time <- system.time(
    vss1_loadings <- efa(R, map_vss_lower[["vss1"]], corr = "polychoric", n.obs = N)$loadings,
    gcFirst = FALSE
  )
  time_list$vss2_time <- system.time(
    vss2_loadings <- efa(R, map_vss_lower[["vss2"]], corr = "polychoric", n.obs = N)$loadings,
    gcFirst = FALSE
  )

  # Determine minimum and maximum to search between
  k_range <- range(c(pa_lower, map_vss_lower))

  # Estimate lower order for maximum loading
  time_list$max_time <- system.time(
    max_lower <- max_loading(
      R, N,
      min_k = max(1, k_range[1] - 2),
      max_k = min(k_range[2] + 2, length(variables))
    ),
    gcFirst = FALSE
  )

  # Return results
  return(
    list(
      status = list(
        higher = c(
          list(
            lower_louvain = lower_louvain$status,
            prism = prism_result$status
          ),
          pa_status,
          list(
            ekc = "not_applicable", map = "not_applicable", vss1 = "not_applicable",
            vss2 = "not_applicable", max = "not_applicable"
          )
        )
      ),
      loadings = list(
        lower = c(
          list(
            lower_louvain = lower_louvain$loadings$lower,
            prism = prism_result$loadings$lower
          ),
          pa_loadings_lower,
          list(
            ekc = ekc_loadings,
            map = map_loadings,
            vss1 = vss1_loadings,
            vss2 = vss2_loadings,
            max = max_lower$loadings
          )
        ),
        higher = c(
          list(
            lower_louvain = lower_louvain$loadings$higher,
            prism = prism_result$loadings$higher
          ),
          pa_loadings_higher,
          list(ekc = NA, map = NA, vss1 = NA, vss2 = NA, max = NA)
        )
      ),
      dimensions = list(
        lower = c(
          list(
            lower_louvain = lower_louvain$dimensions$lower,
            prism = prism_result$dimensions$lower
          ),
          pa_dimensions_lower,
          list(
            ekc = ekc_lower,
            map = map_vss_lower[["map"]],
            vss1 = map_vss_lower[["vss1"]],
            vss2 = map_vss_lower[["vss2"]],
            max = dim(max_lower$loadings)[2]
          )
        ),
        higher = c(
          list(
            lower_louvain = lower_louvain$dimensions$higher,
            prism = prism_result$dimensions$higher
          ),
          pa_dimensions_higher,
          list(ekc = NA, map = NA, vss1 = NA, vss2 = NA, max = NA)
        )
      ),
      timing = EGAnet:::nvapply(time_list, function(x){x[["elapsed"]]})
    )
  )

}

# Compile
obtain_methods <- cmpfun(obtain_methods)
