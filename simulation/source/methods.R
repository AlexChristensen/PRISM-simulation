#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### Dimensionality Methods ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# Load packages
library(EGAnet); library(latentFactoR); library(psych)
library(GPArotation); library(compiler); library(Matrix)

# Source methods ----
# Index of the method scripts in `./source/methods/` (sourced in order). The
# directory is located relative to this script so it can be sourced from any
# working directory (falls back to `./source/methods`)
# Updated 08.12.2026
methods_dir <- NULL
for(frame in rev(seq_len(sys.nframe()))){
  ofile <- sys.frame(frame)$ofile
  if(!is.null(ofile) && basename(ofile) == "methods.R"){
    methods_dir <- file.path(dirname(ofile), "methods")
    break
  }
}
if(is.null(methods_dir) || !dir.exists(methods_dir)){
  methods_dir <- "./source/methods"
}

# Source in order
for(file in c(
  "01_polychoric.R",          # polychoric correlations; loads packages
  "02_parallel_analysis.R",   # PApca, PApaf (psych), PApaf (SMC)
  "03_map_vss.R",             # MAP, VSS1, VSS2
  "04_efa.R",                 # EFA and factor scores
  "05_max_loading.R",         # maximum loading (bass-ackwards)
  "06_efa_custom.R",          # hierarchical EFA (lower and higher order)
  "07_network_methods.R",     # lower order Louvain and PRISM
  "08_obtain_methods.R"       # all methods on one sample
)){
  source(file.path(methods_dir, file))
}

# Clean up
rm(methods_dir, file, frame, ofile)
