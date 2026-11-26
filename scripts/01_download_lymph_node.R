#01_download_lymph_node
#This script will created download the human lymph node dataset from 10x genomics


library(Seurat)
library(here)
library(hdf5r)
data_dir <- here("data/raw/lymph_node/outs")
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(data_dir, "spatial"), showWarnings = FALSE)


matrix_url <- "https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Human_Lymph_Node/V1_Human_Lymph_Node_filtered_feature_bc_matrix.h5"
spatial_url <- "https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Human_Lymph_Node/V1_Human_Lymph_Node_spatial.tar.gz"

matrix_path <- file.path(data_dir, "filtered_feature_bc_matrix.h5")
spatial_tarball <- file.path(data_dir, "spatial.tar.gz")
 
if (!file.exists(matrix_path)) {
  cat("Downloading expression matrix (~27 MB)...\n")
  download.file(matrix_url, matrix_path, mode = "wb", quiet = FALSE)
} else {
  cat("Matrix already downloaded, skipping.\n")
}

if (!file.exists(file.path(data_dir, "spatial", "tissue_positions_list.csv"))) {
  cat("Downloading spatial imaging bundle (~8.4 MB)...\n")
  download.file(spatial_url, spatial_tarball, mode = "wb", quiet = FALSE)
  untar(spatial_tarball, exdir = data_dir)
} else {
  cat("Spatial bundle already extracted, skipping.\n")
}

cat("\n✓ Download complete. Total size on disk:\n")
system(paste("du -sh", data_dir))


#load dataset into Seurat

lymph_node <- Load10X_Spatial(
  data.dir = data_dir,
  filename = "filtered_feature_bc_matrix.h5",
  assay = "Spatial",
  slice = "lymph_node"
)

cat("\n=== CONFIRMED DATASET SUMMARY ===\n")
cat("Spots under tissue:", ncol(lymph_node), "\n")
cat("Genes:", nrow(lymph_node), "\n")
cat("Median UMI per spot:", median(lymph_node$nCount_Spatial), "\n")
cat("Median genes per spot:", median(lymph_node$nFeature_Spatial), "\n\n")


dir.create(here("data/processed"), showWarnings = FALSE, recursive = TRUE)
saveRDS(lymph_node, here("data/processed/lymph_node_seurat.rds"))





