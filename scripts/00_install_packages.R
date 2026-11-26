#00_install_packages
#This script will install the neccessary packages for the following scripts

cran_pkgs <- c(
  "Seurat",         # single-cell / spatial RNA-seq
  "tidyverse",      # dplyr, ggplot2, etc.
  "data.table",     # fast I/O for large matrices
  "Rcpp",           # dependency for spatial packages
  "spdep",          # spatial autocorrelation (Moran's I, variogram)
  "sp",             # spatial data structures
  "sf",             # simple features (alternative spatial)
  "Matrix",         # sparse matrices (usually pre-installed)
  "glmnet",         # regularized regression (for RCTD if needed)
  "igraph",         # network visualization
  "viridis",        # colorblind-friendly palettes
  "countreg",       # regression models for gene count data, needed for RCTD
  "hdf5r"           # allows Seurat to read HDF5 files
)

#Bioconductor packages
bioc_pkgs <- c(
  "SpatialExperiment",     # spatial data class
  "scran",                 # normalization, feature selection
  "DESeq2",                # differential expression (shared prep)
  "SingleCellExperiment",  # scRNA base class
  "Biobase",               # base expression classes
  "limma",                 # linear models (contingency)
  "clusterProfiler",       # enrichment (Phase 2)
  "org.Hs.eg.db",          # human gene annotations
  "SPONGE",                # identify ceRNA interactions
  "SpotSweeper",           # Spatial QC
  "escheR",                # spatial visualization
  "HDF5Array"              # allows HDF5 objects to be used in-memory
)
#set mirror to download CRAN packages from
options(repos = c(CRAN = "https://cloud.r-project.org"))
cat("Installing CRAN packages...\n")
install.packages(cran_pkgs, quietly = TRUE)

cat("Installing Bioconductor packages...\n")
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install(bioc_pkgs, quietly = TRUE, update = FALSE)

cat("Installing specalized packages...\n")
if (!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools")
}
devtools::install_github("dmcable/spacexr", quiet = TRUE)  # RCTD inside


req <- c("tidyverse", "Seurat", "SpatialExperiment", "spdep", 
         "spacexr", "SPONGE", "data.table", "igraph")

lapply(req, library, character.only = TRUE)

cat("\n✓ Package installation complete. \n")




