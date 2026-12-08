#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Methods | Maximum Loading ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Maximum loading (bass-ackwards) ----
# Increases the number of minres factors (varimax-rotated) from `min_k`
# until a factor no longer has a variable with its maximum absolute
# loading, and returns the last solution where every factor did
# Updated 08.12.2026
max_loading <- function(R, N, min_k, max_k)
{

  # Initialize count
  count <- min_k - 1

  # Cache of the previous iteration's fit, so the degenerate-solution
  # branch below can reuse it instead of re-fitting an identical model
  previous_EFA <- NULL
  previous_count <- NA

  # Loop over until criterion is met
  while(TRUE){

    # Increase count
    count <- count + 1

    # Estimate EFA on correlation matrix
    EFA <- fa(
      r = R, n.obs = N, nfactors = count,
      rotate = EGAnet:::swiftelse(count == 1, "none", "varimax"),
      fm = "minres"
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
        valid_EFA <- fa(
          r = R, n.obs = N, nfactors = estimated,
          rotate = EGAnet:::swiftelse(count == 1, "none", "varimax"),
          fm = "minres"
        )

      }

      # Break
      break

    }

    # Cache this fit for potential reuse next iteration
    previous_EFA <- EFA
    previous_count <- count

    # Don't let it run
    if(count == max_k){
      break
    }

  }

  # Return EFA
  return(valid_EFA)

}

# Compile
max_loading <- cmpfun(max_loading)
