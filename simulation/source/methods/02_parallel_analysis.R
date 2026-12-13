#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Methods | Parallel Analysis ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Parallel analysis variants ----
# Variants of parallel analysis (dimensions are counted while the empirical
# eigenvalue is at least the mean of the shuffled eigenvalues):
#
# - pca: eigenvalues of the correlation matrix (principal components)
# - paf_psych: principal axis factoring following `psych::fa.parallel(fm = "pa",
# fa = "fa", SMC = FALSE)`; observed eigenvalues are from `fa(fm = "pa")` with
# psych's SMC starting values and shuffled eigenvalues are from
# `fa(fm = "pa", SMC = FALSE)` (eigenvalues of the iterated solution)
# - paf_smc: eigenvalues of the correlation matrix with squared multiple
# correlations (SMC) on the diagonal for both observed and shuffled
# matrices (no iteration)
#
# Differences from `fa.parallel`: shuffling (permutation instead of
# resampling with replacement) and criterion (mean instead of the 95th
# percentile of the shuffled eigenvalues)
# Updated 08.12.2026
PA_METHODS <- c("pca", "paf_psych", "paf_smc")

# Factor score types ----
# Computed from the lower order EFA for the higher order parallel analysis
# Updated 08.12.2026
SCORE_METHODS <- c("bartlett", "tenberge", "thurstone")

# Parallel analysis x factor score methods ----
# Every combination that is output in the results (`METHOD` is the unique id;
# `PA` and `SCORES` are its components)
# Updated 08.12.2026
PA_SCORE_METHODS <- expand.grid(
  SCORES = SCORE_METHODS, PA = PA_METHODS, stringsAsFactors = FALSE
)
PA_SCORE_METHODS$METHOD <- paste(PA_SCORE_METHODS$PA, PA_SCORE_METHODS$SCORES, sep = "_")
PA_SCORE_METHODS <- PA_SCORE_METHODS[, c("METHOD", "PA", "SCORES")]

# Sub-routine to count the number of dimensions ----
# Updated 08.12.2026
count_dimensions <- function(greater_than, variables)
{

  # Initialize count
  count <- 0

  # Loop over to count consecutive dimensions
  for(i in seq_len(variables)){
    if(greater_than[i]){count <- count + 1}else{break}
  }

  # Return dimensions
  return(count)

}

# Compile function
count_dimensions <- cmpfun(count_dimensions)

# Sub-routine to obtain PA eigenvalues ----
# Eigenvalues for each requested variant from a correlation matrix
# (`observed` matches psych: SMC starting values for observed, none for shuffled)
# Updated 08.12.2026
pa_eigenvalues <- function(R, pa_methods, observed)
{

  # Initialize
  eigenvalues <- list()

  # Principal components
  if("pca" %in% pa_methods){
    eigenvalues$pca <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  }

  # Principal axis factoring, same as psych::fa.parallel
  if("paf_psych" %in% pa_methods){
    eigenvalues$paf_psych <- EGAnet:::silent_call(
      latentFactoR::efa(
        data = R, factors = 1, method = "pa", rotation = "none",
        smc = observed
      )$eigenvalues
    )
  }

  # Principal axis eigenvalues with SMC on the diagonal
  if("paf_smc" %in% pa_methods){
    R_smc <- R
    smc_values <- EGAnet:::silent_call(psych::smc(R))
    smc_values[!is.finite(smc_values)] <- 1
    diag(R_smc) <- smc_values
    eigenvalues$paf_smc <- eigen(R_smc, symmetric = TRUE, only.values = TRUE)$values
  }

  # Return eigenvalues
  return(eigenvalues)

}

# Compile function
pa_eigenvalues <- cmpfun(pa_eigenvalues)

# Parallel analysis ----
# Returns the number of dimensions for each variant in `pa_methods`. All
# variants share the same correlation matrices and shuffles so the (expensive)
# polychoric correlations are computed once per iteration
# Updated 08.12.2026
parallel_analysis <- function(data, corr, n.iter = 100, pa_methods = PA_METHODS)
{

  # Check requested methods
  pa_methods <- match.arg(pa_methods, PA_METHODS, several.ok = TRUE)

  # Set up correlation function
  corr_FUN <- switch(
    corr,
    "pearson" = cor,
    "polychoric" = polychoric
  )

  # Set dimensions
  dimensions <- dim(data)
  variables <- dimensions[2]

  # Compute empirical correlations
  R_empirical <- corr_FUN(data)

  # Obtain empirical eigenvalues
  empirical <- pa_eigenvalues(R_empirical, pa_methods, observed = TRUE)

  # Collect shuffled eigenvalues
  resampled <- lapply(seq_len(n.iter), function(i){

    # Shuffle data
    shuffled <- apply(data, 2, EGAnet:::shuffle)

    # Compute shuffled correlations and return eigenvalues
    return(pa_eigenvalues(corr_FUN(shuffled), pa_methods, observed = FALSE))

  })

  # Count dimensions (empirical eigenvalues >= mean of shuffled eigenvalues)
  dimensions_found <- vapply(pa_methods, function(method){

    # Obtain mean shuffled eigenvalues
    shuffled_mean <- rowMeans(
      do.call(cbind, lapply(resampled, function(x){x[[method]]})), na.rm = TRUE
    )

    # Return dimensions
    return(count_dimensions(empirical[[method]] >= shuffled_mean, variables))

  }, numeric(1))

  # Return results
  return(dimensions_found)

}

# Compile
parallel_analysis <- cmpfun(parallel_analysis)
