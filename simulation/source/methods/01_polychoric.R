#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Methods | Polychoric Correlations ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Polychoric correlations ----
# Wraps `EGAnet::polychoric.matrix` and smooths the matrix to the
# nearest positive definite correlation matrix when it has negative eigenvalues
# Updated 08.12.2026
polychoric <- function(data)
{

  # Obtain polychoric matrix
  R <- polychoric.matrix(data)

  # Check for smoothing
  if(any(eigen(R, symmetric = TRUE, only.values = TRUE)$values < 0)){
    R <- as.matrix(nearPD(R, corr = TRUE, keepDiag = TRUE, ensureSymmetry = TRUE)$mat)
  }

  # Return correlation matrix
  return(R)

}

# Compile function
polychoric <- cmpfun(polychoric)
