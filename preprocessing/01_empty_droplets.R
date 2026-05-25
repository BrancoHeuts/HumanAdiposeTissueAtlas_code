# =============================================================================
# 01_empty_droplets.R — Cell calling from raw barcode matrices with EmptyDrops
# =============================================================================
#
# PURPOSE
# -------
# CellRanger's default cell-calling algorithm can miss rare cell types with low
# UMI counts. EmptyDrops (from DropletUtils) uses a likelihood ratio test to
# distinguish true cells from empty droplets, allowing recovery of cells that
# fall below CellRanger's UMI threshold.
#
# This script was applied to studies that provided raw (unfiltered) barcode
# matrices without a corresponding CellRanger-filtered output — specifically
# Sun_2020. For all other studies, CellRanger-filtered barcodes were used
# directly as input to decontX (01_decontX.R).
#
# INPUTS
# ------
#   data/Sun_2020/h5ad/raw_feature_bc_matrix/*.h5ad  (all barcodes)
#
# OUTPUTS
# -------
#   data/Sun_2020/h5ad/filtered_feature_bc_matrix/*.h5ad  (EmptyDrops-filtered)
#   data/Sun_2020/EmptyDrops_diagnostics/*_knee_plot.png
#   data/Sun_2020/EmptyDrops_diagnostics/*_counts_vs_neg_log_prob_plot.png
#
# The filtered output files are named and placed to match the CellRanger
# `filtered_feature_bc_matrix` convention so that 01_decontX.R can process
# them in the standard path without special-casing.
#
# PARAMETERS
# ----------
# FDR cutoff: 0.01 — barcodes with FDR ≤ 0.01 are retained as cells.
# set.seed(123) ensures reproducible EmptyDrops results.
# =============================================================================

# RStudio 4.5.0-mkl (2025-04-11)
# Bioconductor version 3.22 (BiocManager 1.30.25)

# Install in terminal:
# sudo apt-get update -y && sudo apt-get install -y libhdf5-dev
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("DropletUtils",  ask = FALSE)
BiocManager::install("rhdf5",        ask = FALSE)
BiocManager::install("anndataR",     ask = FALSE)
BiocManager::install("SingleCellExperiment",       ask = FALSE)

library(reticulate)
library(DropletUtils)
library(rhdf5)
library(anndataR)
library(SingleCellExperiment)


# --- Setup -------------------------------------------------------------------

setwd("/work/Branco/")
data_dir <- "./data/Sun_2020/h5ad/raw_feature_bc_matrix"
set.seed(123)


# --- Run EmptyDrops ----------------------------------------------------------

h5ad_files <- list.files(data_dir, full.names = TRUE)

for (h5ad_file in h5ad_files) {
  message("Processing: ", basename(h5ad_file))
  f_name <- basename(h5ad_file)

  sce <- anndataR::read_h5ad(h5ad_file, as = "SingleCellExperiment")
  assayNames(sce)[assayNames(sce) == "X"] <- "counts"

  # Barcode rank plot — visual diagnostic to inspect the knee/inflection points
  # and confirm that the UMI distribution separates cells from empty droplets.
  my_counts <- counts(sce)
  br_out    <- barcodeRanks(my_counts)

  diagn_dir <- "./data/Sun_2020/EmptyDrops_diagnostics"
  if (!dir.exists(diagn_dir)) dir.create(diagn_dir, recursive = TRUE)

  knee_outpath <- file.path(diagn_dir, gsub(".h5ad", "_knee_plot.png", f_name))
  png(knee_outpath, width = 7, height = 6, units = "in", res = 300)
  plot(br_out$rank, br_out$total, log = "xy", xlab = "Rank", ylab = "Total UMI")
  o <- order(br_out$rank)
  lines(br_out$rank[o], br_out$fitted[o], col = "red")
  abline(h = metadata(br_out)$knee,       col = "dodgerblue",  lty = 2)
  abline(h = metadata(br_out)$inflection, col = "forestgreen", lty = 2)
  legend("bottomleft", lty = 2, col = c("dodgerblue", "forestgreen"),
         legend = c("knee", "inflection"))
  dev.off()

  # EmptyDrops test — models ambient RNA from barcodes with very low counts and
  # tests each barcode for significant deviation from the ambient profile.
  e_out   <- emptyDrops(counts(sce))
  is_cell <- e_out$FDR <= 0.01

  # Diagnostic scatter: cells (red) should cluster at high total UMI and high
  # -log probability, separated from empty droplets (black).
  log_prob_outpath <- file.path(diagn_dir, gsub(".h5ad", "_counts_vs_neg_log_prob_plot.png", f_name))
  png(log_prob_outpath, width = 7, height = 6, units = "in", res = 300)
  plot(e_out$Total, -e_out$LogProb,
       col  = ifelse(is_cell, "red", "black"),
       xlab = "Total UMI count", ylab = "-Log Probability")
  dev.off()

  # Retain only barcodes called as cells at FDR ≤ 0.01.
  sig_barcodes <- which(is_cell)
  sce_filtered <- sce[, sig_barcodes]

  # Write to the filtered_feature_bc_matrix path so the decontX script can
  # process this study in the same way as CellRanger-filtered studies.
  out_file <- gsub("raw_feature_bc_matrix", "filtered_feature_bc_matrix", h5ad_file)
  message("Saving: ", basename(out_file))
  anndataR::write_h5ad(sce_filtered, out_file, compression = "gzip", mode = "w", x_mapping = "counts")
}
