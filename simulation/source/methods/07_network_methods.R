#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Methods | Network Methods ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Network loadings ----
# Standardized network loadings (`EGAnet::net.loads`) for `variables`
# Updated 08.12.2026
network_loadings <- function(network, wc, variables)
{

  # Obtain network loadings
  loadings <- EGAnet:::silent_call(net.loads(A = network, wc = wc)$std[variables,, drop = FALSE])

  # Return loadings
  return(loadings[,which(dimnames(loadings)[[2]] != "NA"), drop = FALSE])


}

# Compile
network_loadings <- cmpfun(network_loadings)

# Simple structure loadings ----
# Keeps only the loadings of each variable on its own community
# Updated 08.12.2026
simple_loadings <- function(loadings, memberships, dimensions)
{

  # Obtain simple structure
  simple_structure <- outer(memberships, seq_len(dimensions), "==")

  # Check for missing in simple structure
  simple_NA <- is.na(simple_structure)
  if(any(simple_NA)){simple_structure[simple_NA] <- FALSE}

  # Obtain simple loadings
  simple_loadings <- loadings * simple_structure
  simple_loadings[is.na(simple_loadings)] <- 0

  # Send simple loadings
  return(simple_loadings)

}

# Compile
simple_loadings <- cmpfun(simple_loadings)

# Composite correlations ----
# Correlations between the composites formed by `loadings`
# Updated 08.12.2026
composite_correlations <- function(R, loadings)
{
  return(cov2cor(crossprod(loadings, R) %*% loadings))
}

# Compile
composite_correlations <- cmpfun(composite_correlations)

# Unidimensional check ----
# Updated 08.12.2026
unidimensional <- function(R, N)
{
  return(EGAnet:::unique_length(community.unidimensional(R, n = N, resolution = 0.95)))
}

# Compile
unidimensional <- cmpfun(unidimensional)

# Lower order Louvain (hierEGA) ----
# Lower order communities from consensus Louvain; second order structure
# from EGA on the correlations among the lower order composites
#
# `status` describes the second order outcome: `no_lower_order`,
# `unidimensional_lower`, `higher_ega_no_dimensions`,
# `higher_equals_lower_dimensions`, or `estimated`
# Updated 13.12.2026
lower_order_louvain <- function(network, R, N, variables)
{

  ## Lower order Louvain
  ega_lower_louvain <- community.consensus(network, order = "lower")
  ega_lower_louvain_dimensions <- EGAnet:::unique_length(ega_lower_louvain)


  # Check for no dimension
  if(ega_lower_louvain_dimensions == 0){

    # Return empty results
    ega_lower_louvain_loadings <- NA
    ega_lower_louvain_higher <- NA
    ega_lower_louvain_status <- "no_lower_order"

  }else{

    # Estimate loadings
    ega_lower_louvain_loadings <- network_loadings(network, ega_lower_louvain, variables)

    # Check for single dimension
    if(ega_lower_louvain_dimensions == 1){

      # Send back missing
      ega_lower_louvain_higher <- NA
      ega_lower_louvain_status <- "unidimensional_lower"

    }else{

      # Compute for higher order
      ega_lower_louvain_simple <- simple_loadings(
        ega_lower_louvain_loadings, ega_lower_louvain, ega_lower_louvain_dimensions
      )
      ega_lower_louvain_R <- composite_correlations(R, ega_lower_louvain_simple)
      ega_lower_louvain_ega <- EGA(ega_lower_louvain_R, n = N, plot.EGA = FALSE)

      ## Check for unidimensional
      if(ega_lower_louvain_ega$n.dim == 0){

        # Send back missing
        ega_lower_louvain_higher <- NA
        ega_lower_louvain_status <- "higher_ega_no_dimensions"

      }else if(unidimensional(ega_lower_louvain_R, N) == 1){

        ega_lower_louvain_higher <- network_loadings(
          ega_lower_louvain_ega$network,
          ega_lower_louvain_ega$wc,
          colnames(ega_lower_louvain_ega$network)
        )

      }else{

        # Higher order communities from consensus Louvain
        ega_lower_louvain_higher_wc <- community.consensus(
          ega_lower_louvain_ega$network, order = "higher"
        )

        # Check for no dimensions (all `NA` membership makes
        # `net.loads` fail so treat as no higher order dimensions)
        if(EGAnet:::unique_length(ega_lower_louvain_higher_wc) == 0){

          # Send back missing
          ega_lower_louvain_higher <- NA
          ega_lower_louvain_status <- "higher_ega_no_dimensions"

        }else{

          ega_lower_louvain_higher <- network_loadings(
            ega_lower_louvain_ega$network,
            ega_lower_louvain_higher_wc,
            colnames(ega_lower_louvain_ega$network)
          )

        }

      }

    }

  }

  # Check for estimated higher order
  if(!exists("ega_lower_louvain_status", inherits = FALSE)){
    ega_lower_louvain_status <- EGAnet:::swiftelse(
      dim(ega_lower_louvain_higher)[2] == ega_lower_louvain_dimensions,
      "higher_equals_lower_dimensions", "estimated"
    )
  }

  # Return results
  return(
    list(
      status = ega_lower_louvain_status,
      loadings = list(
        lower = ega_lower_louvain_loadings,
        higher = ega_lower_louvain_higher
      ),
      dimensions = list(
        lower = ega_lower_louvain_dimensions,
        higher = EGAnet:::swiftelse(
          all(is.na(ega_lower_louvain_higher)), 0, dim(ega_lower_louvain_higher)[2]
        )
      )
    )
  )

}

# Compile
lower_order_louvain <- cmpfun(lower_order_louvain)

# PRISM ----
# Lower order communities from `community.prism`; second order structure
# from EGA on the correlations among the lower order composites
#
# `status` describes the second order outcome: `no_lower_order`,
# `unidimensional_lower`, `higher_ega_no_dimensions`,
# `higher_equals_lower_dimensions`, or `estimated`
# Updated 08.12.2026
prism <- function(network, R, N, variables)
{

  ## PRISM
  ega_prism <- community.prism(network)
  ega_prism_dimensions <- EGAnet:::unique_length(ega_prism)


  # Check for no dimension
  if(ega_prism_dimensions == 0){

    # Return empty results
    ega_prism_loadings <- NA
    ega_prism_higher <- NA
    ega_prism_status <- "no_lower_order"

  }else{

    # Estimate loadings
    ega_prism_loadings <- network_loadings(network, ega_prism, variables)

    # Check for single dimension
    if(ega_prism_dimensions == 1){

      # Send back missing
      ega_prism_higher <- NA
      ega_prism_status <- "unidimensional_lower"

    }else{

      # Compute for higher order
      ega_prism_simple <- simple_loadings(
        ega_prism_loadings, ega_prism, ega_prism_dimensions
      )
      ega_prism_R <- composite_correlations(R, ega_prism_simple)
      ega_prism_ega <- EGA(ega_prism_R, n = N, plot.EGA = FALSE)

      ## Check for unidimensional
      if(ega_prism_ega$n.dim == 0){

        # Send back missing
        ega_prism_higher <- NA
        ega_prism_status <- "higher_ega_no_dimensions"

      }else if(unidimensional(ega_prism_R, N) == 1){

        ega_prism_higher <- network_loadings(
          ega_prism_ega$network,
          ega_prism_ega$wc,
          colnames(ega_prism_ega$network)
        )

      }else{

        # Higher order communities from `community.prism`
        ega_prism_higher_wc <- community.prism(ega_prism_ega$network)

        # Check for no dimensions (all `NA` membership makes
        # `net.loads` fail so treat as no higher order dimensions)
        if(EGAnet:::unique_length(ega_prism_higher_wc) == 0){

          # Send back missing
          ega_prism_higher <- NA
          ega_prism_status <- "higher_ega_no_dimensions"

        }else{

          ega_prism_higher <- network_loadings(
            ega_prism_ega$network,
            ega_prism_higher_wc,
            colnames(ega_prism_ega$network)
          )

        }

      }

    }

  }

  # Check for estimated higher order
  if(!exists("ega_prism_status", inherits = FALSE)){
    ega_prism_status <- EGAnet:::swiftelse(
      dim(ega_prism_higher)[2] == ega_prism_dimensions,
      "higher_equals_lower_dimensions", "estimated"
    )
  }

  # Return results
  return(
    list(
      status = ega_prism_status,
      loadings = list(
        lower = ega_prism_loadings,
        higher = ega_prism_higher
      ),
      dimensions = list(
        lower = ega_prism_dimensions,
        higher = EGAnet:::swiftelse(
          all(is.na(ega_prism_higher)), 0, dim(ega_prism_higher)[2]
        )
      )
    )
  )

}

# Compile
prism <- cmpfun(prism)
