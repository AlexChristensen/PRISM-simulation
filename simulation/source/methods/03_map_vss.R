#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Methods | MAP and VSS ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Velicer's MAP and Very Simple Structure (VSS1 and VSS2) ----
# Custom replacement for `psych::vss(fm = "pc")` that computes the
# eigendecomposition of `R` once and reuses it for MAP and for the VSS sweep
# (psych repeats it once per candidate number of components). Only
# complexity 1 (VSS1) and complexity 2 (VSS2) are computed because they are
# the only ones used downstream
#
# Loadings are varimax-rotated twice to match psych's pipeline: `vss()`
# calls `principal()` (which varimax-rotates by default) and then rotates
# the already-rotated loadings again. The double rotation reproduces psych's
# fit values to machine precision (~2e-16) and its selected number of
# components in all cases checked (a single rotation did so in 11 of 12)
# Updated 08.12.2026
map_vss <- function(R, N, max_k)
{

  # Number of variables
  nvar <- ncol(R)

  # Single eigendecomposition of R, reused for MAP and VSS
  eigen_R <- eigen(R, symmetric = TRUE)
  components <- eigen_R$vectors %*% diag(sqrt(pmax(eigen_R$values, 0)))

  # Velicer's MAP
  map_values <- numeric(max_k)
  for(k in seq_len(max_k)){

    # Partial out first k principal components
    partialed <- R - tcrossprod(components[, seq_len(k), drop = FALSE])
    scaled <- diag(1 / sqrt(diag(partialed)))
    partial_R <- scaled %*% partialed %*% scaled
    diag(partial_R) <- 0

    # Average squared partial correlation
    map_values[k] <- sum(partial_R * partial_R) / (nvar * (nvar - 1))

  }

  # Very Simple Structure (complexity 1 and 2 only)
  total_original <- sum(R * R)
  cfit1 <- numeric(max_k)
  cfit2 <- numeric(max_k)

  for(k in seq_len(max_k)){

    # Loadings for k components, rotated twice when k > 1 to match
    # psych's principal() + vss() double-rotation pipeline
    loadings <- components[, seq_len(k), drop = FALSE]
    if(k > 1){
      loadings <- unclass(varimax(loadings)$loadings)
      loadings <- unclass(varimax(loadings)$loadings)
    }

    # Complexity 1: keep only the largest |loading| per variable
    top1 <- max.col(abs(loadings), ties.method = "first")
    simple1 <- matrix(0, nvar, k)
    simple1[cbind(seq_len(nvar), top1)] <- loadings[cbind(seq_len(nvar), top1)]
    resid1 <- R - tcrossprod(simple1)
    cfit1[k] <- 1 - sum(resid1 * resid1) / total_original

    # Complexity 2: keep only the two largest |loadings| per variable
    if(k >= 2){
      top2 <- t(apply(abs(loadings), 1, order, decreasing = TRUE))[, 1:2, drop = FALSE]
      simple2 <- matrix(0, nvar, k)
      index2 <- cbind(rep(seq_len(nvar), 2), as.vector(top2))
      simple2[index2] <- loadings[index2]
      resid2 <- R - tcrossprod(simple2)
      cfit2[k] <- 1 - sum(resid2 * resid2) / total_original
    }else{
      cfit2[k] <- cfit1[k]
    }

  }

  # Return dimensions
  return(
    c(
      vss1 = which.max(cfit1),
      vss2 = which.max(cfit2),
      map = which.min(map_values)
    )
  )

}

# Compile
map_vss <- cmpfun(map_vss)
