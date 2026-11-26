# 04_encori_coverage
# Download ENCORI (starBase) miRNA-lncRNA and miRNA-mRNA interactions (hg38), check that
# every file is complete, record provenance, and measure coverage of the 5% candidate set.
#
# Input : data/processed/gene_annotation.rds   (from 03)
# Output: data/raw/encori/encori_hg38_lncRNA_clip1.txt         (raw; private, do not redistribute)
#         data/raw/encori/mrna_by_mirna/<miRNA>.txt             (raw; private)
#         results/encori/encori_manifest.csv
#         results/encori/mrna_chunk_log.csv                     (per-miRNA status + md5)
#         results/encori/coverage_by_tier.csv
#         results/encori/coverage_by_expression.csv
#         results/encori/shared_mirna_pairs_by_tier.csv
#         results/encori/symbol_fallback_matches.csv
#         data/processed/encori_gene_mirna.rds
#         data/processed/shared_mirna_{tier}.rds
# Cite: Zhou K et al., "An Encyclopedic Regulatory and Functional Atlas of RNA Interactomes",
#       Nature Methods (2026) and starBase v2.0 (NAR 2014).

library(tidyverse)
library(data.table)
library(Matrix)
library(here)

set.seed(42)
options(timeout = 3600)

ASSEMBLY    <- "hg38"
CLIP_MIN    <- 1      # loose tier (applied LOCALLY: the server returned rows with clipExpNum = 0)
CLIP_STRICT <- 3      # robustness tier
PAUSE_S     <- 5      
API_BASE    <- "https://rnasysu.com/encori/api/miRNATarget/"
NEED        <- c("miRNAname", "geneID", "geneName", "clipExpNum")

raw_dir   <- here("data/raw/encori")
chunk_dir <- file.path(raw_dir, "mrna_by_mirna")
res_dir   <- here("results/encori")
for (d in c(raw_dir, chunk_dir, res_dir, here("data/processed"))) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# ----------------------------------------------------------------------------
# 0. Helpers
# ----------------------------------------------------------------------------
build_query <- function(gene_type, mirna = "all") {
  paste0(API_BASE,
         "?assembly=", ASSEMBLY,
         "&geneType=", gene_type,
         "&miRNA=", URLencode(mirna, reserved = TRUE),
         "&clipExpNum=", CLIP_MIN,
         "&degraExpNum=0&pancancerNum=0",
         "&programNum=1&program=None",
         "&target=all&cellType=all")
}

download_one <- function(url, path) {
  tryCatch(download.file(url, path, mode = "wb", quiet = TRUE) == 0,
           error   = function(e) { message("  ", conditionMessage(e)); FALSE },
           warning = function(w) { message("  ", conditionMessage(w)); FALSE })
}

count_tabs <- function(x) lengths(regmatches(x, gregexpr("\t", x, fixed = TRUE)))

# Check an ENCORI file: HTML error page? header present? last line complete?
# A truncated download ends mid-row, so its last line has fewer tabs than the header.
inspect_encori <- function(path) {
  if (!file.exists(path)) return(list(status = "missing"))
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(lines)]
  if (any(grepl("<html|<!DOCTYPE", head(lines, 20), ignore.case = TRUE))) {
    return(list(status = "html_error"))
  }
  n_skip <- sum(cumprod(startsWith(lines, "#")))
  cite   <- lines[seq_len(n_skip)]
  if (length(lines) == n_skip) {                       # comments only: no header, no rows
    return(list(status = "empty", n_skip = n_skip, n_rows = 0L, cite = cite))
  }
  # ENCORI answers a miRNA it has no data for (for this geneType) with a text message instead
  # of rows: 'The "miRNA" parameter haven't been set correctly! Or the input of "miRNA"
  # parameter is not available!'. That is a valid "no targets" answer, not a truncated file.
  if (any(grepl("parameter haven't been set correctly", lines, fixed = TRUE))) {
    return(list(status = "empty", n_skip = n_skip, n_rows = 0L, cite = cite))
  }
  # Server-side PHP errors come back as "<br />" / "<b>Fatal error</b>" text, not as an
  # HTML page, so the <html> check above misses them.
  if (any(grepl("<br />|<b>(Fatal error|Warning|Notice)", lines))) {
    return(list(status = "server_error", n_skip = n_skip))
  }
  # The header must be ENCORI's real column header, not whatever line happens to follow the comments
  header <- lines[n_skip + 1]
  if (!startsWith(header, "miRNAid\tmiRNAname")) {
    return(list(status = "bad_header", n_skip = n_skip))
  }
  header_tabs <- count_tabs(header)
  data_lines  <- lines[-seq_len(n_skip + 1)]
  n_rows      <- length(data_lines)
  # Every row (not just the last) must have the header's field count
  status <- if (n_rows == 0L) "empty"
  else if (all(count_tabs(data_lines) == header_tabs)) "ok"
  else "truncated"
  list(status = status, n_skip = n_skip, n_rows = n_rows, cite = cite)
}

# Read the needed columns and collapse to one row per gene-miRNA (genes can have several sites)
read_collapse <- function(path, n_skip) {
  hdr <- names(fread(path, skip = n_skip, nrows = 0, sep = "\t", quote = ""))
  missing <- setdiff(NEED, hdr)
  if (length(missing)) stop("Missing column(s) in ", basename(path), ": ",
                            paste(missing, collapse = ", "), ". Header: ", paste(hdr, collapse = ", "))
  fread(path, skip = n_skip, select = NEED, sep = "\t", quote = "") %>%
    as_tibble() %>%
    mutate(gene_id = sub("\\.\\d+$", "", geneID))     # strip Ensembl version suffix
}

collapse_pairs <- function(d) {
  d %>%
    group_by(miRNAname, gene_id, geneName) %>%
    summarise(clip = max(clipExpNum), n_sites = n(), .groups = "drop")
}

# ----------------------------------------------------------------------------
# 1. lncRNA side: one full-table call (verified complete: last line is whole, ends at miR-99b-5p)
# ----------------------------------------------------------------------------
lnc_path <- file.path(raw_dir, sprintf("encori_%s_lncRNA_clip%d.txt", ASSEMBLY, CLIP_MIN))
lnc_url  <- build_query("lncRNA")
if (!file.exists(lnc_path)) {
  cat("Downloading ENCORI lncRNA table...\n")
  if (!download_one(lnc_url, lnc_path)) stop("lncRNA download failed; rerun or download in a browser.")
}
lnc_info <- inspect_encori(lnc_path)
if (lnc_info$status != "ok") stop("lncRNA file status: ", lnc_info$status, ". Delete it and rerun.")

lnc_raw <- read_collapse(lnc_path, lnc_info$n_skip)
cat(sprintf("lncRNA: %s rows, %.1f%% with clipExpNum = 0 (filtered out locally)\n",
            format(nrow(lnc_raw), big.mark = ","), 100 * mean(lnc_raw$clipExpNum == 0)))
lnc_tbl <- collapse_pairs(lnc_raw)

# ----------------------------------------------------------------------------
# 2. mRNA side: one request per miRNA, only miRNAs seen on the lncRNA side
# ----------------------------------------------------------------------------
old_bulk <- file.path(raw_dir, sprintf("encori_%s_mRNA_clip%d.txt", ASSEMBLY, CLIP_MIN))
if (file.exists(old_bulk)) {
  cat("Note: the truncated bulk mRNA file is no longer used:", basename(old_bulk), "\n")
}

mirs <- sort(unique(lnc_tbl$miRNAname))
cat(sprintf("Fetching mRNA targets for %d miRNAs (~%d min; finished files are skipped on rerun)...\n",
            length(mirs), ceiling(length(mirs) * (PAUSE_S + 1) / 60)))

fetch_mirna <- function(mir, i) {
  path <- file.path(chunk_dir, paste0(gsub("[^A-Za-z0-9._-]", "_", mir), ".txt"))
  info <- inspect_encori(path)
  source <- "cached"
  
  if (!info$status %in% c("ok", "empty")) {
    source <- "downloaded"
    for (attempt in 1:2) {                            # one retry
      ok   <- download_one(build_query("mRNA", mir), path)
      Sys.sleep(PAUSE_S)
      info <- if (ok) inspect_encori(path) else list(status = "download_failed")
      if (info$status %in% c("ok", "empty")) break
    }
  }
  if (i %% 50 == 0) cat(sprintf("  %d / %d\n", i, length(mirs)))
  
  tibble(miRNAname = mir, file = basename(path), status = info$status,
         n_rows = info$n_rows %||% NA_integer_, n_skip = info$n_skip %||% NA_integer_,
         source = source,
         md5 = if (file.exists(path)) unname(tools::md5sum(path)) else NA_character_,
         recorded_on = as.character(Sys.Date()))
}

chunk_log <- imap_dfr(mirs, ~ fetch_mirna(.x, .y))
write_csv(chunk_log, file.path(res_dir, "mrna_chunk_log.csv"))
cat("\nmRNA chunk status:\n"); print(count(chunk_log, status))

bad <- filter(chunk_log, !status %in% c("ok", "empty"))
if (nrow(bad) > 0) {
  print(bad)
  stop(nrow(bad), " miRNA file(s) failed or are truncated. Rerun the script: completed files ",
       "are skipped, only these are retried. If one keeps truncating, report it.")
}

mrna_raw <- chunk_log %>%
  filter(status == "ok") %>%
  pmap_dfr(function(file, n_skip, ...) read_collapse(file.path(chunk_dir, file), n_skip))
cat(sprintf("mRNA: %s rows from %d miRNAs, %.1f%% with clipExpNum = 0 (filtered out locally)\n",
            format(nrow(mrna_raw), big.mark = ","), n_distinct(mrna_raw$miRNAname),
            100 * mean(mrna_raw$clipExpNum == 0)))
mrna_tbl <- collapse_pairs(mrna_raw)

# ----------------------------------------------------------------------------
# 3. Provenance manifest
# ----------------------------------------------------------------------------
manifest <- tibble(
  gene_type   = c("lncRNA", "mRNA"),
  file        = c(basename(lnc_path), "mrna_by_mirna/ (see mrna_chunk_log.csv)"),
  query       = c(lnc_url, build_query("mRNA", "<miRNA>")),
  n_files     = c(1L, sum(chunk_log$status %in% c("ok", "empty"))),
  size_mb     = c(round(file.size(lnc_path) / 1e6, 1),
                  round(sum(file.size(file.path(chunk_dir, chunk_log$file))) / 1e6, 1)),
  md5         = c(unname(tools::md5sum(lnc_path)),
                  unname(tools::md5sum(file.path(res_dir, "mrna_chunk_log.csv")))),
  recorded_on = as.character(Sys.Date()),
  citation    = paste(lnc_info$cite, collapse = " | ")
)
write_csv(manifest, file.path(res_dir, "encori_manifest.csv"))
print(select(manifest, gene_type, n_files, size_mb, md5), width = Inf)

enc <- list(lncRNA = lnc_tbl, mRNA = mrna_tbl)
walk2(enc, names(enc), function(d, nm) {
  cat(sprintf("%s: %.1f%% ENSG IDs; %d genes; %d miRNAs\n", nm,
              100 * mean(startsWith(d$gene_id, "ENSG")), n_distinct(d$gene_id), n_distinct(d$miRNAname)))
})

# ----------------------------------------------------------------------------
# 4. Match to the 5% candidate set (Ensembl ID first, symbol fallback logged)
# ----------------------------------------------------------------------------
annot <- readRDS(here("data/processed/gene_annotation.rds"))
cand  <- annot %>%
  filter(role %in% c("lncRNA_candidate", "mRNA_candidate")) %>%
  select(gene_id, symbol, role, mean_count, frac_spots)

match_to_candidates <- function(d, cand_role) {
  cands <- filter(cand, role == cand_role)
  by_id <- semi_join(d, cands, by = "gene_id") %>% mutate(match = "ensembl")
  unmatched <- anti_join(cands, distinct(by_id, gene_id), by = "gene_id")
  by_sym <- d %>%
    filter(!gene_id %in% cand$gene_id) %>%
    inner_join(select(unmatched, cand_gene_id = gene_id, symbol), by = c("geneName" = "symbol")) %>%
    mutate(encori_gene_id = gene_id, gene_id = cand_gene_id, match = "symbol") %>%
    select(-cand_gene_id)
  bind_rows(by_id, by_sym)
}

hits <- list(lncRNA = match_to_candidates(enc$lncRNA, "lncRNA_candidate"),
             mRNA   = match_to_candidates(enc$mRNA,   "mRNA_candidate"))

sym_log <- bind_rows(hits, .id = "side") %>%
  filter(match == "symbol") %>%
  distinct(side, gene_id, encori_gene_id, geneName)
write_csv(sym_log, file.path(res_dir, "symbol_fallback_matches.csv"))
cat(sprintf("Symbol-fallback matches (inspect by hand): %d genes\n", nrow(sym_log)))
saveRDS(hits, here("data/processed/encori_gene_mirna.rds"))

# ----------------------------------------------------------------------------
# 5. Coverage per tier, and coverage vs expression (abundance-bias check, loose tier)
# ----------------------------------------------------------------------------
tiers <- c(loose = CLIP_MIN, strict = CLIP_STRICT)
sides <- c(lncRNA = "lncRNA_candidate", mRNA = "mRNA_candidate")

coverage <- imap_dfr(tiers, function(clip_min, tier) {
  imap_dfr(sides, function(r, side) {
    per_gene <- hits[[side]] %>%
      filter(clip >= clip_min) %>%
      distinct(gene_id, miRNAname) %>%
      count(gene_id, name = "n_mirna")
    n_cand <- sum(cand$role == r)
    tibble(tier = tier, clip_min = clip_min, side = side, n_candidates = n_cand,
           n_covered = nrow(per_gene), frac_covered = round(nrow(per_gene) / n_cand, 3),
           median_mirna_per_covered_gene = median(per_gene$n_mirna))
  })
})
cat("\nCoverage of the 5% candidate set:\n"); print(coverage, width = Inf)
write_csv(coverage, file.path(res_dir, "coverage_by_tier.csv"))

cov_expr <- imap_dfr(sides, function(r, side) {
  covered_ids <- hits[[side]] %>% filter(clip >= CLIP_MIN) %>% pull(gene_id) %>% unique()
  cand %>%
    filter(role == r) %>%
    mutate(expr_quartile = ntile(mean_count, 4), covered = gene_id %in% covered_ids) %>%
    group_by(expr_quartile) %>%
    summarise(n = n(), frac_covered = round(mean(covered), 3),
              median_mean_count = round(median(mean_count), 3), .groups = "drop") %>%
    mutate(side = side, .before = 1)
})
cat("\nCoverage by expression quartile (loose tier; 1 = lowest):\n"); print(cov_expr, n = Inf)
write_csv(cov_expr, file.path(res_dir, "coverage_by_expression.csv"))

# ----------------------------------------------------------------------------
# 6. Shared-miRNA candidate pairs (sparse incidence product)
# ----------------------------------------------------------------------------
lnc_levels  <- cand$gene_id[cand$role == "lncRNA_candidate"]
mrna_levels <- cand$gene_id[cand$role == "mRNA_candidate"]
n_all_pairs <- as.numeric(length(lnc_levels)) * length(mrna_levels)

incidence <- function(d, gene_levels, mir_levels) {
  d <- distinct(d, gene_id, miRNAname)
  sparseMatrix(i = match(d$gene_id, gene_levels), j = match(d$miRNAname, mir_levels), x = 1,
               dims = c(length(gene_levels), length(mir_levels)),
               dimnames = list(gene_levels, mir_levels))
}

pair_summary <- imap_dfr(tiers, function(clip_min, tier) {
  l <- filter(hits$lncRNA, clip >= clip_min)
  m <- filter(hits$mRNA,   clip >= clip_min)
  mir_levels <- intersect(unique(l$miRNAname), unique(m$miRNAname))
  L <- incidence(filter(l, miRNAname %in% mir_levels), lnc_levels,  mir_levels)
  M <- incidence(filter(m, miRNAname %in% mir_levels), mrna_levels, mir_levels)
  shared <- L %*% t(M)   # dgCMatrix; worst case ~12M nonzeros (~150 MB)
  saveRDS(shared, here("data/processed", sprintf("shared_mirna_%s.rds", tier)))
  x <- shared@x
  tibble(tier = tier, clip_min = clip_min, n_mirna_used = length(mir_levels),
         pairs_ge1 = sum(x >= 1), pairs_ge2 = sum(x >= 2), pairs_ge3 = sum(x >= 3),
         frac_of_all_pairs_ge1 = round(sum(x >= 1) / n_all_pairs, 3))
})
cat(sprintf("\nShared-miRNA pairs (out of %s possible):\n", format(n_all_pairs, big.mark = ",")))
print(pair_summary, width = Inf)
write_csv(pair_summary, file.path(res_dir, "shared_mirna_pairs_by_tier.csv"))

cat("\nDone. Raw ENCORI files stay in data/raw/encori (do not commit or redistribute).\n")