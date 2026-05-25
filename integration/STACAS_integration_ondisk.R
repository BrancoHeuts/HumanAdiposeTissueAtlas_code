# =============================================================================
# STACAS_integration_ondisk.R — Production ssSTACAS OnDisk integration for
# the full Human Adipose Cell Atlas (ASAT, AVAT, CSAT depots).
#
# PURPOSE
# -------
# Runs the custom OnDisk semi-supervised STACAS integration on the full atlas
# across three adipose depot subsets: ASAT (subcutaneous), AVAT (visceral),
# and CSAT (cardiac). The OnDisk implementation avoids loading all batches
# into memory simultaneously, making it feasible for the full atlas scale.
# Validation that OnDisk matches in-memory STACAS quality is in
# STACAS_benchmark_ondisk.R.
#
# TWO ROUNDS
# ----------
# This script was run twice with different cell-type label keys:
#   Round 1: label_key = "harmonized_cell_type_cleaned"
#            Initial integration before the cross-study annotation event.
#            Labels were harmonized manually per study prior to integration.
#   Round 2: label_key = "lineages_cell_type"  [currently active]
#            Re-integration after the annotation event, using consensus
#            lineage-level labels that are more coarse-grained and consistent
#            across studies. Coarser labels reduce label conflicts and improve
#            semi-supervised anchor guidance at the atlas scale.
#
# DATASET MODES (select active list in Parameters below)
# -------------------------------------------------------
#   Depots  (production):  post-CAP_ASAT, post-CAP_AVAT, post-CAP_CSAT
#   Lineages (experimental): post-CAP_ASPCs, post-CAP_Adipocytes, etc.
#   All cells (experimental): post-CAP
#
# INPUT
# -----
# Per-batch .h5ad files from atlas_dir/{atlas_tag}_{dataset}_batch_list/.
# saveQS() serializes them to .qs components on the first run; subsequent
# runs reuse the cached files. The batch count is determined automatically
# from the files present in each batch_list directory.
#
# OUTPUT (per depot)
# ------------------
# {output_fname}.h5ad             — integrated reference (anndataR)
# {output_fname}_anchors.Rds      — serialized IntegrationAnchorSet
# {output_fname}_anchors.json     — anchor object list + reference objects
# {output_fname}_labels.txt       — per-cell label and barcode-ID table
# pipeline_progress_log.txt       — per-depot timestamped run log
#
# USAGE
# -----
# Set the active label_key and dataset_list below, then source or Rscript
# this file from its own directory. Each depot is processed sequentially;
# errors are caught per depot so a single failure does not abort the rest.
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

# Dataset identifier used to derive all per-depot paths inside the loop.
atlas_tag <- "core_atlas_dataset_v8"  # no reference was used
use_reference <- FALSE

# atlas_tag <- "core_atlas_dataset_v9"  # reference datasets were selected
use_reference <- TRUE

# Label key options (select one):
#   Round 1 — harmonized labels from per-study manual curation (pre-annotation)
# label_key <- "harmonized_cell_type_cleaned"
#   Round 2 — lineage-level consensus labels from the annotation event [active]
label_key      <- "harmonized_cell_type_cleaned"
barcode_id_key <- "barcode_id"
nfeatures      <- 500
ndim           <- 30
scale_data     <- TRUE
scaled_string  <- if (scale_data) "scaled" else "unscaled"



# Active dataset list — production depot integration:
# dataset_list <- c(
#   "post-CAP_ASAT",
# etc.
# )

# Alternative lists (commented — run interactively as needed):
# Lineage-specific re-integration:
dataset_list <- c(
#   "post-CAP_Lymphoid"
    # "pre-CAP_Lymphoid",
    "final-annotation_Lymphoid"
)
# Full atlas (all cells, single run):
# dataset_list <- c("pre-CAP_All") 
# dataset_list <- c("post-CAP_All")


# ---------------------------------------------------------------------- Paths
#
# Two root variables control everything; per-depot derived paths are computed
# inside the dataset loop below.

project_dir <- "/work/Branco/"
results_dir <- file.path(project_dir, "results", "integration")

stacas_dir <- file.path(results_dir, "STACAS")
atlas_dir  <- file.path(results_dir, "datasets", "core_atlas")

dir.create(stacas_dir, showWarnings = FALSE, recursive = TRUE)

# pipeline_log_file and output_dir_path are free variables consumed by the
# sourced functions; they are reassigned per depot inside the loop below.
pipeline_log_file <- NULL
output_dir_path   <- NULL
batch_list_path   <- NULL

# Load shared OnDisk helper functions (must be in the same directory as this script).
source(file.path(project_dir, "scripts", "integration", "STACAS_ondisk_functions.R"))


# ---------------------------------------------------------- Loop over datasets

for (dataset in dataset_list) {
  message("Processing dataset: ", dataset)
  
  # Per-depot paths derived from the roots defined above.
  param_string    <- glue("{nfeatures}hvg-{dataset}")
  output_dir_path <- file.path(stacas_dir,
                               glue("ssSTACAS_ondisk_{atlas_tag}-{param_string}"))
  dir.create(output_dir_path, showWarnings = FALSE, recursive = TRUE)
  
  pipeline_log_file <- file.path(output_dir_path, "pipeline_progress_log.txt")
  
  tryCatch({
    
    batch_list_path        <- file.path(atlas_dir,
                                        paste0(atlas_tag, "_", dataset, "_batch_list"))
    batch_id_path          <- file.path(batch_list_path, "batch_ids.txt")
    output_fname           <- file.path(output_dir_path,
                                        glue("ssSTACAS_ondisk_{atlas_tag}"))
    
    ### Serialize batches
    # Count h5ad files in the batch list directory; subtract 1 to get the
    # 0-based upper bound for saveQS (h5ad files are 0-indexed).
    batch_count <- length(list.files(batch_list_path, pattern = "\\.h5ad$")) - 1L
    for (batch_num in seq(0, batch_count)) {
      saveQS(number = batch_num, label_key = label_key, barcode_id_key = barcode_id_key,
             directory = batch_list_path, output_dir = output_dir_path)
    }
    
    if (use_reference == TRUE){
      ### Resolve reference batch indices (only used for v9 atlas, post-CAP)
      # Translate study-level batch IDs to 1-based .qs indices for Run.STACAS.OnDisk.
      reference_batches_path <- file.path(atlas_dir,
                                          paste0(atlas_tag, "_", dataset, "_reference_batches.txt"))
      reference_table      <- read.table(reference_batches_path, header = TRUE)
      batch_id_index       <- read.table(batch_id_path,          header = TRUE)
      reference_index_list <- list()
      for (batch in reference_table$batch_id) {
        batch_index <- batch_id_index$key[batch_id_index$value == batch]
        if (length(batch_index) > 0) {
          reference_index_list <- append(reference_index_list, batch_index + 1L)
        }
      }
      
      ### Run ssSTACAS OnDisk with reference
      # cell.labels = "labels" activates semi-supervised anchor filtering using
      # the label_key column stored in the .qs files by saveQS().
      Run.STACAS.OnDisk(
        object.list      = seq(1, batch_count + 1L),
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
    } else {
      ### Run ssSTACAS OnDisk without reference
      # cell.labels = "labels" activates semi-supervised anchor filtering using
      # the label_key column stored in the .qs files by saveQS().
      Run.STACAS.OnDisk(
        object.list      = seq(1, batch_count + 1L),
        save_as_seurat   = FALSE,
        output_file      = output_fname,
        remove_tmp_files = FALSE,
        # reference        = unlist(reference_index_list),  # No reference
        cell.labels      = "labels",
        barcode.ids      = "barcode_ids",
        scale.data       = scale_data,
        dims             = seq_len(ndim),
        anchor.features  = nfeatures,
        verbose          = TRUE
      )
    }
    
    ### Export anchor metadata to JSON for downstream inspection
    anchors        <- readRDS(paste0(output_fname, "_anchors.Rds"))
    anchors_export <- list(
      object_list       = anchors@object.list,
      reference_objects = anchors@reference.objects
    )
    write_json(anchors_export, paste0(output_fname, "_anchors.json"), auto_unbox = TRUE)
    
    cat(paste(Sys.time(), "- Success:", dataset, "\n"),
        file = pipeline_log_file, append = TRUE)
    
  }, error = function(e) {
    error_msg <- paste(Sys.time(), "- ERROR in dataset", dataset, ":", e$message, "\n")
    message(error_msg)
    cat(error_msg, file = pipeline_log_file, append = TRUE)
    return(NULL)
  })
}