#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Methods | EFA and Factor Scores ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Exploratory factor analysis ----
# Polychoric EFA (ULS) or Pearson EFA (ML) with geomin rotation (random
# starts) when there is more than one factor. Estimation and rotation are
# performed by `latentFactoR::efa`. Returns the `latentFactoR::efa` object
# (rotated `loadings`, factor correlations `Phi`, `communalities`) with the
# correlation matrix `r` and the model-implied correlations `implied_R`
# added. `data` can be a correlation matrix (`n.obs` is only passed on as the
# sample size and is not needed for ULS or ML)
# Updated 10.12.2026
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
  }

  # Rotation settings (geomin; none for a single factor)
  if(nfactors != 1){
    rotation <- "geominQ"
    rotation_args <- list(
      randomStarts = randomStarts, eps = switch(
        as.character(nfactors),
        "2" = 0.0001,
        "3" = 0.001,
        0.01
      )
    )
  }else{
    rotation <- "none"
    rotation_args <- list()
  }

  # Estimate and rotate EFA (explicit namespace: this function masks `efa`)
  EFA <- latentFactoR::efa(
    data = data, factors = nfactors,
    method = EGAnet:::swiftelse(corr == "pearson", "ml", "uls"),
    rotation = rotation, sample_size = n.obs, rotation_args = rotation_args
  )

  # Attach correlation matrix
  EFA$r <- data

  # Obtain factor correlations and model-implied correlations
  if(nfactors != 1){
    EFA$implied_R <- EFA$loadings %*% tcrossprod(EFA$Phi, EFA$loadings)
  }else{
    EFA$Phi <- matrix(1)
    EFA$implied_R <- tcrossprod(EFA$loadings)
  }
  diag(EFA$implied_R) <- 1

  # Return
  return(EFA)

}

# Compile
efa <- cmpfun(efa)

# Factor scores ----
# Hand-rolled equivalents of `psych::factor.scores` (matches to ~1e-14) that
# skip its extra outputs (determinacy, score correlations, etc.). Uses the
# observed correlation matrix `R` and the rotated loadings and factor
# correlations:
#
# - bartlett: Bartlett (weighted least squares) scores
# - tenberge: Ten Berge et al. (1999) correlation-preserving scores
# - thurstone: Thurstone (regression) scores
#
# Falls back to `psych::factor.scores` when `R` is not positive definite
# or the weights are not finite (psych smooths or uses pseudo-inverses there)
# Updated 10.12.2026
factor_scores <- function(data, loadings, Phi, R, method = SCORE_METHODS)
{

  # Check method
  method <- match.arg(method, SCORE_METHODS)

  # Loadings and factor correlations
  lambda <- unclass(as.matrix(loadings))
  if(is.null(Phi)){Phi <- diag(ncol(lambda))}

  # Weights
  weights <- switch(
    method,

    "bartlett" = {
      inverse_uniqueness <- 1 / (1 - rowSums((lambda %*% Phi) * lambda))
      weighted <- lambda * inverse_uniqueness
      try(weighted %*% solve(crossprod(lambda, weighted)), silent = TRUE)
    },

    "thurstone" = try(solve(R, lambda %*% Phi), silent = TRUE),

    "tenberge" = {

      # Eigendecompositions (R once; Phi and the k x k matrix are small)
      eigen_R <- eigen(R, symmetric = TRUE)

      if(min(eigen_R$values) >= .Machine$double.eps){

        vectors <- eigen_R$vectors
        R_inverse <- vectors %*% (t(vectors) / eigen_R$values)

        eigen_Phi <- eigen(Phi, symmetric = TRUE)
        Phi_root <- eigen_Phi$vectors %*% (
          t(eigen_Phi$vectors) * sqrt(pmax(eigen_Phi$values, .Machine$double.eps))
        )

        L <- lambda %*% Phi_root
        eigen_M <- eigen(crossprod(L, R_inverse %*% L), symmetric = TRUE)
        M_inverse_root <- eigen_M$vectors %*% (
          t(eigen_M$vectors) / sqrt(pmax(eigen_M$values, .Machine$double.eps))
        )

        R_inverse %*% L %*% M_inverse_root %*% Phi_root

      }else{NULL}

    }
  )

  # Fall back to psych if weights could not be computed
  if(is.null(weights) || is(weights, "try-error") || !all(is.finite(weights))){
    return(
      psych::factor.scores(
        x = data, f = lambda, Phi = Phi, rho = R,
        method = switch(
          method, "bartlett" = "Bartlett", "tenberge" = "tenBerge",
          "thurstone" = "Thurstone"
        )
      )$scores
    )
  }

  # Standardize data inside the product (avoids copying a scaled matrix)
  data <- as.matrix(data)
  cases <- nrow(data)
  means <- colMeans(data)
  scaled_weights <- weights / sqrt((colSums(data^2) - cases * means^2) / (cases - 1))
  scores <- data %*% scaled_weights
  scores <- scores - rep(drop(crossprod(means, scaled_weights)), each = cases)
  colnames(scores) <- colnames(loadings)

  # Return scores
  return(scores)

}

# Compile
factor_scores <- cmpfun(factor_scores)
