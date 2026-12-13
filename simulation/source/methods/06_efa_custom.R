#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Methods | Hierarchical EFA ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Hierarchical EFA ----
# Lower order: polychoric EFA with `lower_order` factors (from parallel
# analysis). Higher order: the lower order factor scores (`score_method`) are
# submitted to the same parallel analysis variant (`pa_method`) and then to an
# EFA with the resulting number of factors
#
# `cache` (an environment) stores the lower order EFAs and scores so every
# parallel analysis variant and score type with the same number of lower
# order factors shares one solution (geomin random starts otherwise change
# the solution between calls)
#
# `status` describes the higher order outcome:
#
# - estimated: higher order EFA estimated
# - estimated_heywood_lower: estimated; Heywood case in the lower order EFA
# - estimated_heywood_higher: estimated; Heywood case in the higher order EFA
# - estimated_heywood_lower_and_higher: estimated; Heywood case in both
# - no_lower_order: zero lower order dimensions
# - lower_equals_variables: lower order dimensions equal the variables
# - unidimensional_lower: one lower order dimension
# - failed_heywood_lower_order: scoring failed with a lower order Heywood case
# - failed_scoring: scoring errored (no Heywood case)
# - failed_nonfinite_scores: scores were non-finite (no Heywood case)
# - failed_higher_parallel_analysis: parallel analysis on the scores errored
# - zero_higher_order_dimensions: parallel analysis on the scores found none
# - higher_equals_lower_dimensions: higher order equals lower order dimensions
# - failed_higher_efa: higher order EFA errored
# Updated 08.12.2026
efa_custom <- function(
    data, lower_order, pa_method = PA_METHODS, score_method = SCORE_METHODS,
    n.iter = 100, cache = new.env()
)
{

  # Check methods
  pa_method <- match.arg(pa_method, PA_METHODS)
  score_method <- match.arg(score_method, SCORE_METHODS)

  # Initialize (no higher order loadings unless estimated below)
  higher_order <- 0
  higher_order_efa <- list(loadings = NA)
  lower_order_efa <- list(loadings = NA)

  # Check for zero lower-order dimensions
  if(lower_order == 0){

    status <- "no_lower_order"

  }else if(lower_order == dim(data)[2]){

    status <- "lower_equals_variables"

  }else{

    # Estimate EFA (cached by number of factors)
    key <- paste0("efa_", lower_order)
    if(is.null(cache[[key]])){
      cache[[key]] <- efa(data = data, nfactors = lower_order, corr = "polychoric")
    }
    lower_order_efa <- cache[[key]]

    # Check for Heywood case (communality at or above 1) at lower order
    lower_heywood <- any(lower_order_efa$communalities >= 1 - 1e-6, na.rm = TRUE)

    # Check for single dimension
    if(lower_order == 1){

      status <- "unidimensional_lower"

    }else{

      # Compute scores (cached by number of factors and score type)
      key <- paste0("scores_", lower_order, "_", score_method)
      if(is.null(cache[[key]])){
        cache[[key]] <- try(
          factor_scores(
            data = data, loadings = lower_order_efa$loadings,
            Phi = lower_order_efa$Phi, R = lower_order_efa$r,
            method = score_method
          ), silent = TRUE
        )
      }
      lower_scores <- cache[[key]]

      # Check scores
      if(is(lower_scores, "try-error") || !all(is.finite(lower_scores))){

        # Scoring failed (Heywood cases make the weights singular or non-finite)
        status <- EGAnet:::swiftelse(
          lower_heywood, "failed_heywood_lower_order",
          EGAnet:::swiftelse(
            is(lower_scores, "try-error"), "failed_scoring", "failed_nonfinite_scores"
          )
        )

      }else{

        # Obtain higher order
        higher_order <- try(
          parallel_analysis(
            lower_scores, corr = "pearson", n.iter = n.iter, pa_methods = pa_method
          )[[pa_method]], silent = TRUE
        )

        # Check for failure
        if(is(higher_order, "try-error")){

          higher_order <- 0
          status <- "failed_higher_parallel_analysis"

        }else if(higher_order == 0){

          status <- "zero_higher_order_dimensions"

        }else if(dim(lower_scores)[2] == higher_order){

          status <- "higher_equals_lower_dimensions"

        }else{

          # Estimate EFA
          higher_order_efa <- try(
            efa(data = lower_scores, nfactors = higher_order, corr = "pearson"),
            silent = TRUE
          )

          # Check for optimization issue
          if(is(higher_order_efa, "try-error")){

            higher_order_efa <- list(loadings = NA)
            status <- "failed_higher_efa"

          }else{

            # Check for Heywood cases (estimated but flagged)
            higher_heywood <- any(higher_order_efa$communalities >= 1 - 1e-6, na.rm = TRUE)
            status <- EGAnet:::swiftelse(
              lower_heywood & higher_heywood, "estimated_heywood_lower_and_higher",
              EGAnet:::swiftelse(
                lower_heywood, "estimated_heywood_lower",
                EGAnet:::swiftelse(higher_heywood, "estimated_heywood_higher", "estimated")
              )
            )

          }

        }

      }

    }

  }

  # Collect output
  return(
    list(
      status = status,
      dimensions = list(
        lower = lower_order,
        higher = higher_order
      ),
      loadings = list(
        lower = lower_order_efa$loadings,
        higher = higher_order_efa$loadings
      )
    )
  )

}

# Compile
efa_custom <- cmpfun(efa_custom)
