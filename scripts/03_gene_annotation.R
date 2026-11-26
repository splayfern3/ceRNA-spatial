#03_gene_annotation
# Annotate genes with Ensembl biotype and build the 5%-detection candidate gene set
library(tidyverse)
library(SpatialExperiment)
library(Matrix)
library(here)

set.seed(42)

MIN_FRAC   <- 0.05                       # primary detection threshold (>= 5% of spots)
SENS_FRACS <- c(0.01, 0.05, 0.10, 0.20)  # threshold table (10% = planned sensitivity analysis)

# Reference counts for 10x GRCh38-2020-A vs GENCODE v32 (verified in Python on the 1.1.0 h5 file)
REF_LNC <- 16562L
REF_PC  <- 19394L

dir.create(here("results/annotation"), showWarnings = FALSE, recursive = TRUE)
dir.create(here("data/processed"),     showWarnings = FALSE, recursive = TRUE)

# ----------------------------------------------------------------------------
# 1. Load data
# ----------------------------------------------------------------------------
spe <- readRDS(here("data/processed/lymph_node_spe_filtered.rds"))
cat("Loaded:", ncol(spe), "spots x", nrow(spe), "genes\n")

# Script 02 stores Ensembl IDs in rowData before renaming rows to symbols.
cat("rowData columns:", paste(colnames(rowData(spe)), collapse = ", "), "\n")
for (col in c("gene_id", "symbol")) {
  if (!col %in% colnames(rowData(spe))) {
    stop("rowData(spe)$", col, " missing. Check the column list printed above and, if needed, ",
         "re-run 02_lymph_QC.R (it should set rowData(spe)$gene_id <- rownames(spe) before renaming).")
  }
}

genes_in <- tibble(
  gene_id  = as.character(rowData(spe)$gene_id),
  symbol   = as.character(rowData(spe)$symbol),
  row_name = rownames(spe)           # make.unique'd symbol used as rownames in the SPE
)
if (anyDuplicated(genes_in$gene_id)) stop("Duplicated Ensembl IDs in rowData(spe)$gene_id.")


# ----------------------------------------------------------------------------
# 2. Pull Ensembl 98 annotation (needs internet on first run; cached afterwards)
# ----------------------------------------------------------------------------
cat("\nQuerying AnnotationHub for EnsDb Ensembl 98 (first run downloads a file of tens of MB)...\n")
ah <- AnnotationHub::AnnotationHub()
q  <- AnnotationHub::query(ah, c("EnsDb", "Homo sapiens", "Ensembl 98"))
if (length(q) != 1) {
  print(S4Vectors::mcols(q)[, c("title", "genome", "rdataclass")])
  stop("Expected exactly 1 EnsDb hit for Ensembl 98; got ", length(q),
       ". Pick the correct AH id by hand: edb <- ah[['AH....']] and rerun from here.")
}
cat("Using:", q$title, "(", names(q), ")\n")
edb <- q[[1]]

ens <- ensembldb::genes(edb,
                        columns     = c("gene_id", "gene_name", "gene_biotype", "seq_name"),
                        return.type = "DataFrame") %>%
  as.data.frame() %>%
  as_tibble() %>%
  dplyr::select(gene_id, ens_symbol = gene_name, biotype = gene_biotype, chr = seq_name)



# ----------------------------------------------------------------------------
# 3. Join + integrity checks
# ----------------------------------------------------------------------------
annot <- genes_in %>% left_join(ens, by = "gene_id")

n_unmatched <- sum(is.na(annot$biotype))
sym_agree   <- mean(annot$symbol == annot$ens_symbol, na.rm = TRUE)
cat(sprintf("\nGenes without an Ensembl 98 match: %d of %d\n", n_unmatched, nrow(annot)))
cat(sprintf("Symbol agreement (10x vs Ensembl 98): %.4f\n", sym_agree))
if (n_unmatched > 0) {
  cat("Unmatched examples:\n")
  print(head(dplyr::filter(annot, is.na(biotype)), 10))
}

cat("\nBiotype counts (top 12):\n")
print(annot %>% dplyr::count(biotype, sort = TRUE) %>% head(12), n = Inf)

if (!"lncRNA" %in% annot$biotype) {
  stop("No 'lncRNA' biotype in this annotation. Inspect the biotype table above before defining ",
       "the lncRNA set (older Ensembl releases split it into lincRNA / antisense / ...).")
}
n_lnc <- sum(annot$biotype == "lncRNA", na.rm = TRUE)
n_pc  <- sum(annot$biotype == "protein_coding", na.rm = TRUE)
cat(sprintf("\nlncRNA: %d | protein_coding: %d  (GENCODE v32 reference: %d / %d)\n",
            n_lnc, n_pc, REF_LNC, REF_PC))
if (n_lnc != REF_LNC || n_pc != REF_PC) {
  warning("Biotype counts differ from the GENCODE v32 reference. Small differences are possible ",
          "(Ensembl 98 vs GENCODE v32 biotype labels); large ones mean a wrong release or a join problem.")
}

# ----------------------------------------------------------------------------
# 4. Detection statistics (sparse; no dense conversion, memory-safe on 16 GB)
# ----------------------------------------------------------------------------
cnt <- counts(spe)
if (!is(cnt, "sparseMatrix")) {
  cat("counts() is", class(cnt)[1], "- coercing to dgCMatrix\n")
  cnt <- as(cnt, "dgCMatrix")
}
stopifnot(identical(nrow(cnt), nrow(annot)))

annot <- annot %>%
  mutate(
    n_spots_detected    = as.integer(Matrix::rowSums(cnt > 0)),
    frac_spots          = n_spots_detected / ncol(spe),
    total_counts        = as.numeric(Matrix::rowSums(cnt)),
    mean_count          = total_counts / ncol(spe),                  # mean raw UMI per spot
    mean_count_detected = if_else(n_spots_detected > 0,
                                  total_counts / pmax(n_spots_detected, 1L), NA_real_)
  )

# ----------------------------------------------------------------------------
# 5. Survival table across thresholds
# ----------------------------------------------------------------------------
survival <- map_dfr(SENS_FRACS, function(t) {
  n_l <- sum(annot$biotype == "lncRNA"         & annot$frac_spots >= t, na.rm = TRUE)
  n_p <- sum(annot$biotype == "protein_coding" & annot$frac_spots >= t, na.rm = TRUE)
  tibble(min_frac = t, n_lncRNA = n_l, n_protein_coding = n_p,
         candidate_pairs = as.numeric(n_l) * n_p)
})
cat("\nDetection survival table (compare with the Python numbers: 995 lncRNA / 12,320 PC at 5%\n",
    "on 4035 spots; expect small shifts because this uses 3944 spots):\n")
print(survival, n = Inf)

# ----------------------------------------------------------------------------
# 6. Candidate gene set at MIN_FRAC
# ----------------------------------------------------------------------------
annot <- annot %>%
  mutate(
    role = case_when(
      biotype == "lncRNA"         & frac_spots >= MIN_FRAC ~ "lncRNA_candidate",
      biotype == "protein_coding" & frac_spots >= MIN_FRAC ~ "mRNA_candidate",
      TRUE ~ "excluded"
    )
  )
cat(sprintf("\nCandidate set at >= %.0f%% of spots:\n", 100 * MIN_FRAC))
print(dplyr::count(annot, role))

top_lnc <- annot %>%
  dplyr::filter(role == "lncRNA_candidate") %>%
  arrange(desc(frac_spots)) %>%
  dplyr::select(row_name, gene_id, chr, frac_spots, mean_count) %>%
  head(25)
cat("\nTop 25 detected lncRNAs (check how many are nuclear / snoRNA host genes):\n")
print(top_lnc, n = Inf)

# Mean UMI per spot among candidates: very low values mean mostly zeros -> noisy correlations.
cat("\nMean UMI/spot among lncRNA candidates (quantiles):\n")
print(quantile(annot$mean_count[annot$role == "lncRNA_candidate"], c(0, .25, .5, .75, 1)))

# ----------------------------------------------------------------------------
# 7. Save
# ----------------------------------------------------------------------------
cand_lnc <- annot %>%
  dplyr::filter(role == "lncRNA_candidate") %>%
  dplyr::select(gene_id, symbol, row_name, chr, frac_spots, mean_count)

write_csv(annot,    here("results/annotation/gene_annotation.csv"))
write_csv(survival, here("results/annotation/detection_survival.csv"))
write_csv(top_lnc,  here("results/annotation/top_lncRNAs.csv"))
write_csv(cand_lnc, here("results/annotation/candidate_lncRNAs.csv"))
saveRDS(annot,      here("data/processed/gene_annotation.rds"))
cat("\nSaved to results/annotation/ and data/processed/gene_annotation.rds\n")

