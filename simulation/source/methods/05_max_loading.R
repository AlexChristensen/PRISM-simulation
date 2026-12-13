#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Methods | Maximum Loading ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Maximum loading (bass-ackwards) ----
# Increases the number of minres factors (varimax-rotated) from 1
# until a factor no longer has a variable with its maximum absolute
# loading (up to `k_max`), and returns the last solution where every
# factor did
# Updated 10.12.2026
max_loading <- function(R, N, k_max)
{

  # Can't extract more factors than variables
  k_max <- min(k_max, ncol(R))

  # Initialize count
  count <- 0

  # Cache of the previous iteration's fit, so the degenerate-solution
  # branch below can reuse it instead of re-fitting an identical model
  previous_EFA <- NULL
  previous_count <- NA

  # Loop over until criterion is met
  while(TRUE){

    # Increase count
    count <- count + 1

    # Estimate EFA on correlation matrix
    EFA <- latentFactoR::efa(
      data = R, factors = count, method = "minres",
      rotation = EGAnet:::swiftelse(count == 1, "none", "varimax")
    )

    # Check loadings
    estimated <- EGAnet:::unique_length(
      apply(abs(EFA$loadings), 1, which.max)
    )

    # Keep valid EFA
    if(estimated == count){
      valid_EFA <- EFA
    }

    # Check for break condition
    if(estimated < count){

      # The degenerate count-factor solution collapses to `estimated`
      # factors, which matches the previous iteration's fit whenever
      # estimated == count - 1 -- reuse it instead of refitting
      if(!is.null(previous_EFA) && estimated == previous_count){

        valid_EFA <- previous_EFA

      }else{

        # Obtain solution where valida
        valid_EFA <- latentFactoR::efa(
          data = R, factors = estimated, method = "minres",
          rotation = EGAnet:::swiftelse(estimated == 1, "none", "varimax")
        )

      }

      # Break
      break

    }

    # Cache this fit for potential reuse next iteration
    previous_EFA <- EFA
    previous_count <- count

    # Don't let it run
    if(count == k_max){
      break
    }

  }

  # Return EFA
  return(valid_EFA)

}

# Compile
max_loading <- cmpfun(max_loading)
