library(EGAnet); library(psychTools); library(igraph)

source("../simulation/source/methods.R")

data("spi")
data("spi.dictionary")

spi.dictionary$item_id
spi.dictionary$item
facet_items <- unlist(spi.keys[-c(1:5)])
facet_items <- gsub("-", "", facet_items)
facets <- gsub("[[:digit:]]", "", names(facet_items))
facets_numeric <- as.numeric(factor(facets))

spi_items <- spi[,facet_items]

simulated <- list(
  data = spi_items,
  parameters = list(lower = list(factors = 40))
)

methods <- obtain_methods(simulated)

methods$dimensions$lower
methods$dimensions$higher

ega <- EGA(simulated$data, plot.EGA = FALSE)

louvain <- community.consensus(ega$network)
lower_louvain <- community.consensus(ega$network, order = "lower")
prism <- community.prism(ega$network)

compare(walktrap, facets_numeric, method = "adjusted.rand")
compare(louvain, facets_numeric, method = "adjusted.rand")
compare(lower_louvain, facets_numeric, method = "adjusted.rand")
compare(prism, facets_numeric, method = "adjusted.rand")
compare(apply(abs(methods$loadings$lower$map), 1, which.max), facets_numeric, method = "adjusted.rand")
compare(apply(abs(methods$loadings$lower$prism), 1, which.max), facets_numeric, method = "adjusted.rand")
