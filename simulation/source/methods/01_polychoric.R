#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Methods | Polychoric Correlations ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Polychoric matrix ----
# Same result as `EGAnet::polychoric.matrix` (with default arguments). Data that
# are already whole numbers from 0 to 11, without missing values or constant
# variables, go straight to EGAnet's C routine to skip the input checks and
# category re-coding (most of the run time, especially at larger sample sizes).
# Any other data are passed to `polychoric.matrix`
#
# The C routine is internal to EGAnet (written against version 2.5.0): check
# that the results still match after updating EGAnet
# Updated 14.12.2026
polychoric_matrix <- function(data)
{

  # Ensure matrix
  categories <- as.matrix(data)
  dimensions <- dim(categories)

  # Check whether the input checks can be skipped (conditions are sequential:
  # each one is only evaluated when those before it pass)
  skip_checks <-
    is.numeric(categories) && all(dimensions > 1L) && !anyNA(categories) &&
    min(categories) >= 0 && max(categories) <= 11 &&
    all(categories == trunc(categories)) &&
    # Every variable differs from its first value somewhere (column by column:
    # much cheaper than comparing the whole matrix at once)
    all(vapply(
      seq_len(dimensions[2L]),
      function(j){any(categories[,j] != categories[1L,j])}, logical(1)
    ))

  # Fall back for all other data
  if(!skip_checks){
    return(polychoric.matrix(data))
  }

  # Call C routine
  R <- matrix(
    .Call(
      "r_polychoric_correlation_matrix", as.raw(categories),
      0L, 0, dimensions[1L], dimensions[2L], # no empty category adjustment
      PACKAGE = "EGAnet"
    ), nrow = dimensions[2L], ncol = dimensions[2L]
  )

  # Attach variable names
  return(EGAnet:::transfer_names(categories, R))

}

# Compile function
polychoric_matrix <- cmpfun(polychoric_matrix)

# Polychoric correlations ----
# Obtains the polychoric matrix and smooths it to the nearest positive
# definite correlation matrix when it has negative eigenvalues
# Updated 14.12.2026
polychoric <- function(data)
{

  # Obtain polychoric matrix
  R <- polychoric_matrix(data)

  # Check for smoothing
  if(any(eigen(R, symmetric = TRUE, only.values = TRUE)$values < 0)){
    R <- as.matrix(nearPD(R, corr = TRUE, keepDiag = TRUE, ensureSymmetry = TRUE)$mat)
  }

  # Return correlation matrix
  return(R)

}

# Compile function
polychoric <- cmpfun(polychoric)
