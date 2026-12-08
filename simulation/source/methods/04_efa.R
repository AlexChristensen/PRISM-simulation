#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Methods | EFA and Factor Scores ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Exploratory factor analysis ----
# Polychoric EFA (ULS) or Pearson EFA (ML) with geomin rotation (random
# starts) when there is more than one factor. Returns the `psych::fa`
# object with the rotated `loadings`, factor correlations `Phi`, and
# model-implied correlations `implied_R`. `data` can be a correlation
# matrix (`n.obs` defaults to a very large sample when not provided)
# Updated 08.12.2026
efa <- function(data, nfactors, corr, n.obs = NULL, randomStarts = 100L, ...)
{

  # Data dimensions
  dimensions <- dim(data)

  # Check for correlations
  if(dimensions[1] != dimensions[2]){
    data <- switch(
      corr,
      "pearson" = cor(data),
      "polychoric" = polychoric(data)
    )
    n.obs <- dimensions[1]
  }else if(is.null(n.obs)){
    n.obs <- 8.3e09
  }

  # Estimate EFA on population correlation matrix
  EFA <- fa(
    r = data, n.obs = n.obs, nfactors = nfactors,
    rotate = "none", fm = EGAnet:::swiftelse(corr == "pearson", "ml", "uls")
  )

  # Check for whether rotation is necessary
  if(nfactors != 1){

    # Rotate loadings
    rotated <- GPArotation::geominQ(
      EFA$loadings, randomStarts = randomStarts, eps = switch(
        as.character(nfactors),
        "2" = 0.0001,
        "3" = 0.001,
        0.01
      )
    )

    # Update output
    EFA$loadings <- rotated$loadings
    EFA$Phi <- rotated$Phi

    # Obtain model-implied correlations
    EFA$implied_R <- EFA$loadings %*% tcrossprod(EFA$Phi, EFA$loadings)
    diag(EFA$implied_R) <- 1

  }else{

    # Obtain model-implied correlations
    EFA$Phi <- matrix(1)
    EFA$implied_R <- tcrossprod(EFA$loadings)
    diag(EFA$implied_R) <- 1

  }

  # Return
  return(EFA)

}

# Compile
efa <- cmpfun(efa)

# Factor scores ----
# Computed by `psych::factor.scores` from the observed correlation matrix
# `R` and the rotated loadings and factor correlations:
#
# - bartlett: Bartlett (weighted least squares) scores
# - tenberge: Ten Berge et al. (1999) correlation-preserving scores
# - thurstone: Thurstone (regression) scores
# Updated 08.12.2026
factor_scores <- function(data, loadings, Phi, R, method = SCORE_METHODS)
{

  # Check method
  method <- match.arg(method, SCORE_METHODS)

  # Set psych's naming
  psych_method <- switch(
    method,
    "bartlett" = "Bartlett",
    "tenberge" = "tenBerge",
    "thurstone" = "Thurstone"
  )

  # Return scores
  return(
    psych::factor.scores(
      x = data, f = unclass(as.matrix(loadings)), Phi = Phi,
      method = psych_method, rho = R
    )$scores
  )

}

# Compile
factor_scores <- cmpfun(factor_scores)
