# =============================================================================
# Gerhart-Hines_unpubl.R — Convert Seurat RDS objects to h5ad
#
# PURPOSE
# -------
# Loads called-droplets Seurat RDS files from Gerhart-Hines_unpubl raw data
# and converts them to .h5ad via zellkonverter/SingleCellExperiment.
#
# DATA AVAILABILITY
# -----------------
# Available upon request.
#
# USAGE
# -----
# Set project_dir below, then source or Rscript this file.
# =============================================================================

## Install packages (run once)
# if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("zellkonverter", "Seurat"))

library(zellkonverter)
library(Seurat)
library(SingleCellExperiment)


# ----------------------------------------------------------------- Parameters

project_dir <- "/work/Branco/HCA_Adipose"

dataset_id  <- "Gerhart-Hines_unpubl"
data_dir    <- file.path(project_dir, "data", dataset_id)
rds_dir     <- file.path(data_dir, "original")
output_dir  <- file.path(data_dir, "h5ad_from_RDS")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


# ----------------------------------------------------------------- Convert RDS

rds_files <- list.files(rds_dir, pattern = "called_droplets_seurat\\.RDS$",
                        full.names = TRUE, recursive = TRUE)

for (rds_file in rds_files) {
  message("Processing: ", rds_file)

  filename    <- basename(rds_file)
  sample_base <- gsub("\\.RDS$", "", filename)
  sample_base <- gsub("_called_droplets_seurat", "", sample_base)
  sample_base <- gsub("S4_", "_", sample_base)
  sample_base <- gsub("SP_", "_", sample_base)

  h5ad_path <- file.path(output_dir, paste0(dataset_id, sample_base, ".h5ad"))

  seurat_obj <- readRDS(rds_file)
  sce_out    <- as.SingleCellExperiment(seurat_obj)
  writeH5AD(sce_out, h5ad_path, verbose = TRUE)
}
