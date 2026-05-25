# =============================================================================
# Rosen_unpubl_demultiplex.R — HTO demultiplexing for Rosen_unpubl samples
#
# PURPOSE
# -------
# Loads multiplexed .h5ad files and per-sample HTO count CSVs, adds the HTO
# assay to a Seurat object, and runs HTODemux to assign donor identities.
# Saves demultiplexed objects back to .h5ad via zellkonverter.
#
# DATA AVAILABILITY
# -----------------
# Available upon request.
#
# INPUT
# -----
# data/Rosen_unpubl/h5ad_multiplexed/raw_feature_bc_matrix/*.h5ad
# data/Rosen_unpubl/original/htos/{sample_short}.htos.csv
#
# OUTPUT
# ------
# data/Rosen_unpubl/h5ad/raw_feature_bc_matrix/{sample_id}.h5ad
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

dataset_id <- "Rosen_unpubl"
data_dir   <- file.path(project_dir, "data", dataset_id)
h5ad_dir   <- file.path(data_dir, "h5ad_multiplexed", "raw_feature_bc_matrix")
hto_dir    <- file.path(data_dir, "original", "htos")
output_dir <- file.path(data_dir, "h5ad", "raw_feature_bc_matrix")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


# --------------------------------------------------------------- Demultiplex

h5ad_files <- list.files(h5ad_dir, pattern = "\\.h5ad$", full.names = TRUE)

for (h5ad_file in h5ad_files) {
  message("Processing: ", h5ad_file)

  sample_id    <- gsub("\\.h5ad$", "", basename(h5ad_file))
  sample_short <- sub("^Rosen_unpubl_", "", sample_id)  # e.g. "mux_26-1"

  hto_csv <- file.path(hto_dir, paste0(sample_short, ".htos.csv"))
  if (!file.exists(hto_csv)) {
    warning("HTO file not found for ", sample_short, "; skipping...")
    next
  }

  # Load h5ad and convert to Seurat
  sce        <- readH5AD(h5ad_file, verbose = TRUE)
  assayNames(sce) <- "counts"
  assay(sce, "logcounts") <- log1p(assay(sce, "counts"))
  seurat_obj <- as.Seurat(sce)

  # Load HTO data
  hto_data <- read.csv(hto_csv, row.names = 1)
  colnames(hto_data) <- paste0(colnames(hto_data), "-1")

  # Restrict to jointly present barcodes
  joint_barcodes <- intersect(colnames(seurat_obj), colnames(hto_data))
  seurat_obj     <- subset(seurat_obj, cells = joint_barcodes)
  hto_data       <- hto_data[, joint_barcodes]

  # Add HTO assay and demultiplex
  seurat_obj[["HTO"]] <- CreateAssayObject(counts = hto_data)
  seurat_obj <- NormalizeData(seurat_obj, assay = "HTO", normalization.method = "CLR")
  seurat_obj <- HTODemux(seurat_obj, assay = "HTO", positive.quantile = 0.99)

  print(table(seurat_obj$HTO_classification.global))

  sce_out     <- as.SingleCellExperiment(seurat_obj)
  output_file <- file.path(output_dir, paste0(sample_id, ".h5ad"))
  writeH5AD(sce_out, output_file, verbose = TRUE)
  message("Saved: ", output_file)
}

print("done")
