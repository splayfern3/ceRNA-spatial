#02_lymph_QC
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
rowData(spe)$gene_id <- rownames(spe)                  # keep Ensembl IDs
rownames(spe) <- make.unique(rowData(spe)$symbol)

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
# 5. Per-cluster QC summary and artifact-vs-cluster association
# ----------------------------------------------------------------------------
cat("5. Per-cluster QC summary...\n")

stopifnot(all(colnames(spe) %in% colnames(lymph_node_norm)))  # barcodes must match
spe$cluster <- lymph_node_norm$seurat_clusters[colnames(spe)]
spe$artifact <- as.logical(spe$artifact)

# one table: size, artifact rate, local outlier rate, mito stats per cluster
cluster_summary <- colData(spe) %>%
  as_tibble() %>%
  group_by(cluster) %>%
  summarise(
    n_spots           = n(),
    n_artifact        = sum(artifact, na.rm = TRUE),
    pct_artifact      = round(100 * mean(artifact, na.rm = TRUE), 1),
    n_local_outlier   = sum(local_outliers, na.rm = TRUE),
    pct_local_outlier = round(100 * mean(local_outliers, na.rm = TRUE), 1),
    mean_mito         = round(mean(subsets_Mito_percent), 2),
    sd_mito           = round(sd(subsets_Mito_percent), 2)
  )
print(cluster_summary, n = Inf)
write_csv(cluster_summary, here("results/qc/cluster_qc_summary.csv"))

# artifact flag vs. cluster: Cramér's V + standardized residuals
tab <- table(cluster = spe$cluster, artifact = spe$artifact)
chi <- chisq.test(tab)
cramers_v <- sqrt(unname(chi$statistic) / (sum(tab) * (min(dim(tab)) - 1)))
cat(sprintf("Cramér's V = %.3f\n", cramers_v))

write_csv(
  tibble(cluster = rownames(chi$stdres),
         stdres_artifact = round(chi$stdres[, "TRUE"], 2)),
  here("results/qc/artifact_cluster_stdres.csv")
)
write_csv(
  tibble(cramers_v = cramers_v, chisq = unname(chi$statistic),
         p_value_inflated = chi$p.value),   # spots not independent: do not interpret p
  here("results/qc/artifact_cluster_association.csv")
)

# ----------------------------------------------------------------------------
# 6. Outlier removal: LOCAL OUTLIERS ONLY
# ----------------------------------------------------------------------------
# Artifact flag stays in colData for reporting but is NOT used to remove spots
# (49% of spots flagged, enriched in specific clusters, V = 0.33).
cat("6. Removing local outliers...\n")

remove_spot <- spe$local_outliers %in% TRUE   # NA treated as keep
n_total     <- ncol(spe)
n_removed   <- sum(remove_spot)

cat(sprintf(
  "Total spots: %d\nLocal outliers removed: %d (%.1f%%)\nRemaining: %d\nArtifact-flagged but retained: %d (%.1f%%)\n",
  n_total, n_removed, 100 * n_removed / n_total, n_total - n_removed,
  sum(spe$artifact, na.rm = TRUE), 100 * mean(spe$artifact, na.rm = TRUE)
))

spe_filtered <- spe[, !remove_spot]
counts(spe_filtered) <- as(realize(counts(spe_filtered)), "CsparseMatrix")

stopifnot(ncol(spe_filtered) == n_total - n_removed)
saveRDS(spe_filtered, here("data/processed/lymph_node_spe_filtered.rds"))
cat("Saved: data/processed/lymph_node_spe_filtered.rds\n")