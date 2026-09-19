#This script will perform QC on the lymph node dataset using the SpotSweeper package

library(tidyverse)
library(Seurat)
library(SpatialExperiment)
library(SpotSweeper)
library(scuttle)
library(here)
library(viridis)
library(spdep)
library(escheR)
library(HDF5Array)

set.seed(42)


dir.create(here("figures/qc"), showWarnings = FALSE, recursive = TRUE)
dir.create(here("results/qc"), showWarnings = FALSE, recursive = TRUE)
dir.create(here("data/processed"), showWarnings = FALSE, recursive = TRUE)


raw_dir <- here("data/raw/lymph_node/outs")
#second call as spatial experiment for input into SpotSweeper
spe <- read10xVisium(
  samples = raw_dir,
  sample_id = "lymph_node",
  type = "HDF5",
  data = "filtered",
  images = "lowres",
  load = TRUE
)

lymph_node_seurat <- readRDS(here("data/processed/lymph_node_seurat.rds"))


cat("  SpatialExperiment:", ncol(spe), "spots x", nrow(spe), "genes\n")
cat("  Seurat object:    ", ncol(lymph_node_seurat), "spots x", nrow(lymph_node_seurat), "genes\n")
stopifnot(ncol(spe) == ncol(lymph_node_seurat))  # sanity check: same spots
cat("  ✓ Spot counts match between representations\n\n")

#remove spots out of tissue
spe <- spe[, spe$in_tissue == 1]

# ----------------------------------------------------------------------------
# 1. Standard per-spot QC metrics (via scuttle, feeding into SpotSweeper)
# ----------------------------------------------------------------------------


cat("1. Computing QC metrics via scuttle::addPerCellQCMetrics...\n")
rownames(spe) <- rowData(spe)$symbol 

is_mito <- rownames(spe)[grepl("^MT-", rownames(spe))]
cat("   MT genes found:", length(is_mito), "\n")

spe <- addPerCellQCMetrics(spe, subsets = list(Mito = is_mito))

# Resulting colData columns include: sum (library size), detected (n genes),
# subsets_Mito_sum, subsets_Mito_percent — confirmed from scuttle's own docs.
cat("   Added QC columns:", paste(c("sum", "detected", "subsets_Mito_percent"), collapse = ", "), "\n\n")



# ----------------------------------------------------------------------------
# 2. SpotSweeper — spot-level LOCAL outlier detection
# ----------------------------------------------------------------------------

cat("2. SpotSweeper: local outlier detection (spot-level)...\n")

# library size
spe <- localOutliers(spe,
                     metric = "sum",
                     direction = "lower",
                     log = TRUE
)

# unique genes
spe <- localOutliers(spe,
                     metric = "detected",
                     direction = "lower",
                     log = TRUE
)

# mitochondrial percent
spe <- localOutliers(spe,
                     metric = "subsets_Mito_percent",
                     direction = "higher",
                     log = FALSE
)

# combine all outliers into "local_outliers" column
spe$local_outliers <- as.logical(spe$sum_outliers) |
  as.logical(spe$detected_outliers) |
  as.logical(spe$subsets_Mito_percent_outliers)

#plot  all local outliers
local_outlier_plot <-plotQCmetrics(spe, 
                                   metric = "sum_log", 
                                   outliers = "local_outliers", 
                                   point_size = 1.1, 
              stroke = 0.75) +
  ggtitle("All Local Outliers")
ggsave("local_outlier_plot_lymph_node.png", 
       plot = local_outlier_plot, 
       device = png,
       width = 6,
       height = 6,
       units = "in",
       path = "figures/qc",
       dpi = 300,
       bg = rgb(1,1,1))

# ----------------------------------------------------------------------------
# 2. SpotSweeper — regional-level ARTIFACT outlier detection
# ----------------------------------------------------------------------------
cat("3. SpotSweeper: artifact outlier detection (regional-leevl)...\n")
spe <- findArtifacts(spe,
                     mito_percent = "subsets_Mito_percent",
                     mito_sum     = "subsets_Mito_sum",
                     n_order = 5,
                     name = "artifact")

artifact_plot  <- plotQCmetrics(spe,
                                metric = "subsets_Mito_percent",
                                outliers = "artifact", point_size = 1.1) +
                  ggtitle("Artifacts identifed by mitochondiral %")
ggsave("artifact_detection_plot.png",
       plot = artifact_plot,
       device = png,
       width = 6,
       height = 6,
       units = "in",
       path = "figures/qc",
       dpi = 300,
       bg = rgb(1,1,1))

# ----------------------------------------------------------------------------
# 4. Spatial cluster identifications
# ----------------------------------------------------------------------------
cat("4. Finding spatial clusters...\n")
lymph_node_norm <- SCTransform(lymph_node_seurat, assay = "Spatial", verbose = FALSE)
lymph_node_norm <- RunPCA(lymph_node_norm, assay = "SCT", verbose = FALSE)
lymph_node_norm <- FindNeighbors(lymph_node_norm, reduction = "pca", dims = 1:30)
lymph_node_norm <- FindClusters(lymph_node_norm, verbose = FALSE)

cluster_plot <- SpatialDimPlot(
  lymph_node_norm,
  label = TRUE, label.size = 3,
  pt.size.factor = 2.2,      # bigger spots
  image.alpha = 0.75         # fade H&E way down
) + scale_fill_viridis_d(option = "D")

ggsave("clusters_spatial.png", plot = cluster_plot, device = png,
       width = 6, height = 6, units = "in", path = "figures/qc",
       dpi = 300, bg = rgb(1,1,1))
# ----------------------------------------------------------------------------
# 5. Outlier removal
# ----------------------------------------------------------------------------
cat("5. Removing outliers...\n")
n_total <- ncol(spe)
n_outliers <- sum(spe$local_outliers, na.rm = TRUE)
n_artifacts <- sum(spe$artifact == "TRUE", na.rm = TRUE)  
n_removed   <- sum(spe$local_outliers | (spe$artifact == "TRUE"), na.rm = TRUE)

cat(sprintf(
  "Total spots: %d\nLocal outliers: %d (%.1f%%)\nRegional artifacts: %d (%.1f%%)\nTotal removed: %d (%.1f%%)\nRemaining: %d\n",
  n_total, n_outliers, 100 * n_outliers / n_total,
  n_artifacts, 100 * n_artifacts / n_total,
  n_removed, 100 * n_removed / n_total,
  n_total - n_removed
))

spe_filtered <- spe[, !(spe$local_outliers | spe$artifact)]
counts(spe_filtered) <- as(realize(counts(spe_filtered)), "CsparseMatrix")

saveRDS(spe_filtered, here("data", "processed", "lymph_node_spe_filtered.rds"))



