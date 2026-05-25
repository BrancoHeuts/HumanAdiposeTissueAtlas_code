# =============================================================================
# 03_doublet_scoring.R — Doublet scoring with scDblFinder and scds
# =============================================================================
#
# PURPOSE
# -------
# Doublets arise when two cells are captured in the same droplet and sequenced
# as a single cell. They are a common artifact in droplet-based scRNA-seq and
# can create spurious "hybrid" cell populations if not removed.
#
# This script adds doublet scores from two R-based tools — scDblFinder and
# scds — to cells that have already been scored by Scrublet (in Python, during
# notebook 01_preprocessing.ipynb). Using three independent methods improves
# doublet detection sensitivity.
#
# TOOL SUMMARY
# ------------
# scDblFinder : simulation-based approach; trains a classifier on artificial
#               doublets created by summing random pairs of real cells.
# scds cxds   : co-expression-based score; exploits the fact that in doublets,
#               gene pairs that are rarely co-expressed become co-expressed.
# scds bcds   : binary classification score using observed vs simulated doublets.
# scds hybrid : combines cxds and bcds scores.
#
# INPUTS
# ------
#   results/preprocessing/filtered_doublet_scored/{hash_dir}/
#     *_QC-filtered_doublet_scored.h5ad   (QC-filtered + Scrublet-scored)
#
# OUTPUTS
# -------
#   results/preprocessing/filtered_doublet_scored/{hash_dir}/
#     *_QC-filtered_doublet_scored_3x.h5ad
# Scores from all three tools (Scrublet + scDblFinder + scds) are stored in
# colData. The "_3x" suffix reflects scoring by three doublet detection tools.
# Doublets are NOT removed here — removal happens during harmonization after
# visual inspection of per-study score distributions.
#
# ENVIRONMENT
# -----------
# Run with the scDblFinder/scds Bioconductor environment:
#   source("/env/RStudio/autoload_scDblFinder_scds.sh")
# =============================================================================

# RStudio 4.5.0-mkl (2025-04-11)
# Bioconductor version 3.22 (BiocManager 1.30.25)

# Install in terminal:
# sudo apt-get update -y && sudo apt-get install -y libhdf5-dev
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")  
BiocManager::install("rhdf5",        ask = FALSE)
BiocManager::install("anndataR",     ask = FALSE)
BiocManager::install("scDblFinder",  ask = FALSE)
BiocManager::install("scds",         ask = FALSE)
BiocManager::install("SingleCellExperiment", ask = FALSE)

library(reticulate)
library(rhdf5)
library(anndataR)
library(scDblFinder)
library(scds)
library(SingleCellExperiment)


# --- Setup -------------------------------------------------------------------

setwd("/work/Branco/")
data_dir <- "./results/preprocessing/filtered_doublet_scored/"

# --- Run doublet scoring -----------------------------------------------------

data_dirs <- list.files(data_dir, full.names = TRUE, recursive = FALSE)

for (study in data_dirs) {
  f_name <- basename(study)

  if (f_name == "all_runs_qc_parameters_with_hashes.json") {
    message("Skipping: ", f_name)
    next
  }

  h5ad_files <- list.files(
    study,
    pattern    = "\\_QC-filtered_doublet_scored.h5ad$",
    full.names = TRUE
  )

  for (h5ad_file in h5ad_files) {
    message("Processing: ", basename(h5ad_file))

    sce <- anndataR::read_h5ad(h5ad_file, as = "SingleCellExperiment")
    assayNames(sce)[assayNames(sce) == "X"] <- "counts"

    assayNames(sce)

    # scDblFinder: simulation-based doublet scoring.
    sce <- scDblFinder(sce)

    # scds: run on a copy to avoid colData conflicts with scDblFinder output,
    # then transfer the three scds scores back to the main SCE object.
    sce2 <- cxds(sce,            retRes = TRUE)
    sce2 <- bcds(sce2,           retRes = TRUE)
    sce2 <- cxds_bcds_hybrid(sce2)

    sce$scds.cxds_score   <- sce2$cxds_score
    sce$scds.bcds_score   <- sce2$bcds_score
    sce$scds.hybrid_score <- sce2$hybrid_score
  # 
    h5ad_outname <- gsub(
      "_QC-filtered_doublet_scored.h5ad",
      "_QC-filtered_doublet_scored_3x.h5ad",
      basename(h5ad_file)
    )
    h5ad_outpath <- file.path(study, h5ad_outname)
    message("Saving: ", h5ad_outname)
    anndataR::write_h5ad(sce, h5ad_outpath, compression = "gzip", mode = "w", x_mapping = "counts")
  }
}

message("Done.")
