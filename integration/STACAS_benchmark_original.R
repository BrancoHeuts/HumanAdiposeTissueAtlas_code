# =============================================================================
# STACAS_benchmark_original.R — In-memory STACAS benchmark (unsupervised and
# semi-supervised) on the 134k-cell integration benchmark subset.
#
# PURPOSE
# -------
# Benchmarks the standard in-memory STACAS implementation as part of a
# comparison that also includes the custom OnDisk variant
# (STACAS_benchmark_ondisk.R).
#
# Two modes are controlled by the `semisupervised` flag:
#   FALSE — unsupervised STACAS, no cell-type label guidance
#   TRUE  — semi-supervised ssSTACAS, guided by 'harmonized_cell_type_cleaned'
#
# INPUT
# -----
# Per-batch .h5ad files from batch_list_path/ (134k-cell subset, 27 batches).
# saveQS() converts these to .qs components on the first run; subsequent runs
# reuse the cached .qs files.
#
# OUTPUT
# ------
# {output_fname}.h5ad             — integrated AnnData written by anndataR
# pipeline_progress_log.txt       — timestamped run log
#
# USAGE
# -----
# Set `semisupervised` below, then source or Rscript this file.
# =============================================================================

## Install packages (sudo in terminal)
# sudo apt-get update -y && sudo apt-get install -y libhdf5-dev
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")  
BiocManager::install("rhdf5")
BiocManager::install("anndataR")
install.packages('qs2')
install.packages("Seurat")
install.packages("glue")
install.packages("remotes")
remotes::install_github("carmonalab/STACAS")

library(rhdf5)
library(qs2)
library(Seurat)
library(Matrix)
library(STACAS)
library(future)
library(future.apply)
library(glue)


# ----------------------------------------------------------------- Parameters

seed <- 1234
set.seed(seed)

# Set TRUE for label-guided ssSTACAS, FALSE for unsupervised STACAS.
semisupervised <- TRUE
method_string  <- if (semisupervised) "ssSTACAS_original" else "STACAS_original"

# Dataset identifiers used to construct all derived paths below.
atlas_tag  <- "core_atlas_v9"
subset_tag <- "subset_134k"

label_key      <- "harmonized_cell_type_cleaned"
barcode_id_key <- "barcode_id"
nfeatures      <- 500
ndim           <- 30
scale_data     <- TRUE
scaled_string  <- if (scale_data) "scaled" else "unscaled"
param_string   <- glue("_{subset_tag}_{nfeatures}hvg-{ndim}dim-{scaled_string}")

# ---------------------------------------------------------------------- Paths
#
# Two root variables control everything; changing project_dir or results_dir
# cascades to all derived paths automatically.

project_dir <- "/work/Branco/"
results_dir <- file.path(project_dir, "results", "integration")

stacas_dir <- file.path(results_dir, "STACAS")
atlas_dir  <- file.path(results_dir, "datasets", "core_atlas")

batch_list_path        <- file.path(atlas_dir, paste0(atlas_tag, "_", subset_tag, "_batch_list"))
reference_batches_path <- file.path(atlas_dir, "core_atlas_dataset_v9_harmonized_cleaned_reference_batches.txt")
batch_id_path          <- file.path(batch_list_path, "batch_ids.txt")

output_dir_path <- file.path(stacas_dir, glue("{method_string}_{atlas_tag}{param_string}"))
output_fname    <- file.path(output_dir_path, glue("{method_string}_{atlas_tag}_{subset_tag}"))

dir.create(stacas_dir,      showWarnings = FALSE, recursive = TRUE)
dir.create(output_dir_path, showWarnings = FALSE)

pipeline_log_file <- file.path(output_dir_path, "pipeline_progress_log.txt")
if (file.exists(pipeline_log_file)) file.remove(pipeline_log_file)

# Load shared OnDisk helper functions (must be in the same directory as this script).
source(file.path(project_dir, "scripts", "integration", "STACAS_ondisk_functions.R"))

# ----------------------------------------------------------------- Run STACAS

### STEP 1: Serialize batches
# Convert each h5ad batch (0-indexed) to .qs components for loadQS().
for (batch_num in seq(0, 26)) {
  saveQS(number = batch_num, label_key = label_key, barcode_id_key = barcode_id_key,
         directory = batch_list_path, output_dir = output_dir_path)
}

### STEP 2: Resolve reference batch indices
# The reference batch table uses study-level batch IDs; translate them to
# 1-based .qs indices so Run.STACAS knows which batches to treat as reference.
reference_table      <- read.table(reference_batches_path, header = TRUE)
batch_id_index       <- read.table(batch_id_path,          header = TRUE)
reference_index_list <- list()
for (batch in reference_table$batch_id) {
  batch_index          <- batch_id_index$key[batch_id_index$value == batch] + 1L
  reference_index_list <- append(reference_index_list, batch_index)
}

### STEP 3: Run in-memory STACAS
# All 27 batches are loaded into memory simultaneously. cell.labels is set
# only when semisupervised=TRUE to activate label-guided anchor filtering;
# omitting it runs the unsupervised baseline used to isolate the contribution
# of label guidance from batch correction.
objects <- list()
for (i in seq_len(27)) {
  objects[[as.character(i)]] <- loadQS(i)
}

cell_labels_arg <- if (semisupervised) "labels" else NULL

LogSteps("Run.STACAS")
stacas <- Run.STACAS(
  objects,
  reference       = unlist(reference_index_list),
  cell.labels     = cell_labels_arg,
  scale.data      = scale_data,
  dims            = seq_len(ndim),
  anchor.features = nfeatures,
  verbose         = TRUE
)

LogSteps("ScaleData + RunPCA")
stacas <- ScaleData(stacas)
stacas <- RunPCA(stacas)

anndataR::write_h5ad(stacas, paste0(output_fname, ".h5ad"),
                     compression = "gzip", mode = "w")
LogSteps("Done.")
