# =============================================================================
# 02_decontX.R — Ambient RNA correction with decontX
# =============================================================================
#
# PURPOSE
# -------
# During droplet-based scRNA-seq, lysed cells release mRNA into the suspension
# (the "ambient soup"). Every droplet captures some of this ambient RNA,
# contaminating all cell profiles. decontX models the ambient transcriptome
# and returns counts in a `decontXcounts` assay, which replaces
# raw counts as the primary count basis for the atlas integration pipeline.
#
# INPUTS
# ------
# For studies where 10x Genomics raw (unfiltered) barcodes are available:
#   data/{StudyID}/h5ad/filtered_feature_bc_matrix/*.h5ad  (cell-containing)
#   data/{StudyID}/h5ad/raw_feature_bc_matrix/*.h5ad       (ambient background)
# For studies with only pre-filtered h5ad files:
#   data/{StudyID}/h5ad/*.h5ad
# A few (demultiplexed) studies that already have Tier 1 metadata attached:
#   data/{StudyID}/h5ad_T1/*.h5ad
#
# OUTPUTS
# -------
#   data/{StudyID}/h5ad_decontX/{sample}_decontX.h5ad
# Output files include a `decontXcounts` assay (corrected, integer)
# and `counts` assay (original), plus decontX contamination scores in colData.
#
# NOTE ON ROUNDING
# ----------------
# decontX returns fractional corrected counts. These are rounded to the nearest
# integer and negative values are clamped to zero before saving. Integer counts
# are required by downstream tools (scVI, scran, DESeq2) and by scanpy's sparse
# matrix expectations. This matches the `decontX_raw_round.r` production script.
#
# STRATEGY
# --------
# When raw (empty-droplet) barcodes exist alongside filtered barcodes, decontX
# is run with `background = sce_raw`. Supplying the raw background gives a
# better estimate of the ambient composition than the filtered matrix alone,
# leading to more accurate correction.
#
# ENVIRONMENT
# -----------
# Run in an R environment with decontX, zellkonverter, and reticulate available.
# =============================================================================


# RStudio 4.5.0-mkl (2025-04-11)
# Bioconductor version 3.22 (BiocManager 1.30.25)

# Install in terminal:
# sudo apt-get update -y && sudo apt-get install -y libhdf5-dev
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("rhdf5",        ask = FALSE)
BiocManager::install("anndataR",     ask = FALSE)
BiocManager::install("decontX",      force = TRUE, ask = FALSE)
BiocManager::install("SingleCellExperiment",       ask = FALSE)

library(rhdf5)
library(anndataR)
library(decontX)
library(SingleCellExperiment)
library(glue)
library(reticulate)


# --- Setup -------------------------------------------------------------------

setwd("/work/Branco/")
data_dir <- "./data"

# --- Run decontX -------------------------------------------------------------

data_dirs <- list.files(data_dir, full.names = TRUE, recursive = FALSE)

for (study_dir in data_dirs) {
  f_name <- basename(study_dir)
  
  print(f_name)

  if (f_name %in% c("00_other", "01_upload_directory")) {
    message("Skipping: ", f_name)
    next
  }

  # A subset of unpublished studies already have Tier 1 metadata merged into
  # their h5ad files (stored in h5ad_T1/ rather than h5ad/).
  if (f_name %in% c("Rosen_unpubl", "Tong_Liu_unpubl", "Mandrup_unpubl", "Schmidt_unpubl")) {
    study_dir <- file.path(study_dir, "h5ad_T1")
  } else {
    study_dir <- file.path(study_dir, "h5ad")
  }

  h5ad_files <- list.files(study_dir, full.names = TRUE)

  for (h5ad_file in h5ad_files) {

    if (grepl("filtered_feature_bc_matrix", h5ad_file)) {
      # --- 10x studies with separate filtered + raw barcode matrices ----------
      # CellRanger outputs two matrices: `filtered_feature_bc_matrix` (cells
      # only) and `raw_feature_bc_matrix` (all barcodes including empty
      # droplets). Using the raw matrix as background gives decontX a cleaner
      # estimate of the ambient transcriptome.
      filtered_dir <- h5ad_file
      h5ad_files_filtered <- list.files(filtered_dir, pattern = "\\.h5ad$", full.names = TRUE)

      for (filt_file in h5ad_files_filtered) {
        sce_filt <- anndataR::read_h5ad(filt_file, as = "SingleCellExperiment")
        assayNames(sce_filt)[assayNames(sce_filt) == "X"] <- "counts"

        raw_file <- gsub("filtered_feature_bc_matrix", "raw_feature_bc_matrix", filt_file)

        if (!file.exists(raw_file)) {
          message("WARNING: Raw barcode file not found — running decontX without background.")
          sce_filt <- decontX(sce_filt)
        } else {
          sce_raw <- anndataR::read_h5ad(raw_file, as = "SingleCellExperiment")
          assayNames(sce_raw)[assayNames(sce_raw) == "X"] <- "counts"

          sce_filt <- decontX(sce_filt, background = sce_raw)
        }

        # Round decontXcounts to integers and clamp negatives to zero.
        # decontX returns fractional corrected counts; integer counts are
        # required by downstream tools such as scVI, scran, and DESeq2.
        decont_counts <- assay(sce_filt, "decontXcounts")
        decont_counts <- round(decont_counts)
        decont_counts[decont_counts < 0] <- 0
        assay(sce_filt, "decontXcounts") <- decont_counts

        out_dir <- glue("./data/{f_name}/h5ad_decontX")
        if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

        fname_out   <- gsub(".h5ad", "_decontX.h5ad", basename(filt_file))
        h5ad_outpath <- file.path(out_dir, fname_out)
        message("Saving: ", h5ad_outpath)
        anndataR::write_h5ad(sce_filt, h5ad_outpath, compression = "gzip", mode = "w", x_mapping = "counts")
        rm(sce_filt)
      }

    } else if (grepl("raw_feature_bc_matrix", h5ad_file)) {
      # Raw barcodes are only used as background above; skip as standalone.
      next

    } else if (grepl("\\.h5ad$", h5ad_file)) {
      # --- Studies with a single pre-filtered h5ad (no raw background) -------
      sce <- anndataR::read_h5ad(h5ad_file, as = "SingleCellExperiment")
      assayNames(sce)[assayNames(sce) == "X"] <- "counts"

      sce <- decontX(sce)

      # Round decontXcounts to integers and clamp negatives to zero.
      decont_counts <- assay(sce, "decontXcounts")
      decont_counts <- round(decont_counts)
      decont_counts[decont_counts < 0] <- 0
      assay(sce, "decontXcounts") <- decont_counts

      out_dir <- glue("./data/{f_name}/h5ad_decontX")
      if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

      fname_out    <- gsub(".h5ad", "_decontX.h5ad", basename(h5ad_file))
      h5ad_outpath <- file.path(out_dir, fname_out)
      message("Saving: ", h5ad_outpath)
      anndataR::write_h5ad(sce, h5ad_outpath, compression = "gzip", mode = "w", x_mapping = "counts")
      rm(sce)
    }
  }
  gc()
}
