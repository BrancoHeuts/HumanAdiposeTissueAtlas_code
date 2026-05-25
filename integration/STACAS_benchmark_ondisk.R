# =============================================================================
# STACAS_benchmark_ondisk.R — OnDisk ssSTACAS benchmark on the 134k-cell
# integration subset.
#
# PURPOSE
# -------
# Runs the custom OnDisk implementation of semi-supervised STACAS (ssSTACAS)
# on the 134k-cell benchmark subset and compares the result to the standard
# in-memory version (STACAS_benchmark_original.R). This validates that the
# OnDisk approach — which avoids loading all batches into memory simultaneously
# — produces equivalent integration quality to the in-memory method, justifying
# its use for the full atlas integration (STACAS_integration_ondisk.R).
#
# The OnDisk implementation (FindIntegrationAnchors.OnDisk,
# FindAnchors.OnDisk, SampleTree.OnDisk, MapQueryData.OnDisk,
# IntegrateData.OnDisk, PairwiseIntegrateReference.OnDisk,
# Run.STACAS.OnDisk) is a disk-backed variant of the STACAS integration
# pipeline. Instead of keeping all Seurat objects in memory, each batch is
# serialized to .qs files by saveQS() and loaded on demand by loadQS().
# PCA embeddings and nearest-neighbour graphs are written to temporary .Rds
# files during anchor finding and removed after integration.
#
# INPUT
# -----
# Per-batch .h5ad files from batch_list_path/ (27 batches, ~134k cells total).
# saveQS() converts them to .qs components on the first run.
#
# OUTPUT
# ------
# {output_fname}.h5ad             — integrated reference (anndataR)
# {output_fname}_anchors.Rds      — serialized IntegrationAnchorSet
# {output_fname}_anchors.json     — anchor object list + reference objects
# {output_fname}_labels.txt       — per-cell label and barcode-ID table
# pipeline_progress_log.txt       — timestamped run log
#
# USAGE
# -----
# Source or Rscript this file. All parameters are defined in the Parameters
# section below.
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
library(jsonlite)


# ----------------------------------------------------------------- Parameters

seed <- 1234
set.seed(seed)

# Dataset identifiers used to construct all derived paths below.
atlas_tag  <- "core_atlas_v9"
subset_tag <- "subset_134k"

# OnDisk benchmark always runs the semi-supervised variant (ssSTACAS_ondisk).
method_string  <- "ssSTACAS_ondisk"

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
# Translate study-level batch IDs to 1-based .qs indices for Run.STACAS.OnDisk.
reference_table      <- read.table(reference_batches_path, header = TRUE)
batch_id_index       <- read.table(batch_id_path,          header = TRUE)
reference_index_list <- list()
for (batch in reference_table$batch_id) {
  batch_index          <- batch_id_index$key[batch_id_index$value == batch] + 1L
  reference_index_list <- append(reference_index_list, batch_index)
}

### STEP 3: Run ssSTACAS OnDisk
# cell.labels = "labels" activates semi-supervised anchor filtering using the
# harmonized_cell_type_cleaned labels stored in the .qs files by saveQS().
LogSteps("Run.STACAS.OnDisk")
Run.STACAS.OnDisk(
  object.list      = seq(1, 27),
  save_as_seurat   = FALSE,
  output_file      = output_fname,
  remove_tmp_files = FALSE,
  reference        = unlist(reference_index_list),
  cell.labels      = "labels",
  barcode.ids      = "barcode_ids",
  scale.data       = scale_data,
  dims             = seq_len(ndim),
  anchor.features  = nfeatures,
  verbose          = TRUE
)

### STEP 4: Export anchor metadata to JSON for downstream inspection
anchors        <- readRDS(paste0(output_fname, "_anchors.Rds"))
anchors_export <- list(
  object_list       = anchors@object.list,
  reference_objects = anchors@reference.objects
)
write_json(anchors_export, paste0(output_fname, "_anchors.json"), auto_unbox = TRUE)
