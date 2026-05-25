# =============================================================================
# STACAS_ondisk_functions.R — Shared helper functions for disk-backed STACAS
# integration.
#
# PURPOSE
# -------
# Defines the custom OnDisk implementation of the STACAS integration pipeline.
# Instead of keeping all Seurat batch objects in memory simultaneously, each
# batch is serialized to .qs files by saveQS() and loaded on demand by
# loadQS(). PCA embeddings and kNN graphs are cached as temporary .Rds files
# during anchor finding and deleted after use.
#
# Sourced by STACAS_benchmark_ondisk.R and STACAS_integration_ondisk.R.
# Both calling scripts must define the following free variables before sourcing:
#   project_dir       — root data directory (used as default path fallback)
#   output_dir_path   — per-run output directory (used as default by loadQS/saveQS)
#   batch_list_path   — input h5ad directory (used as default by saveQS)
#   pipeline_log_file — log file path (used by LogSteps)
#
# FUNCTIONS
# ---------
#   LogSteps()                          — timestamped pipeline logging
#   loadQS() / saveQS()                 — batch serialization and loading
#   InconsistentAnchors.OnDisk()        — label-consistency anchor filter
#   SaveLabels.OnDisk()                 — export cell labels to text file
#   FindVariableFeatures.OnDisk()       — per-batch HVG selection
#   FindIntegrationAnchors.OnDisk()     — pairwise anchor finding
#   FindAnchors.OnDisk()                — full anchor pipeline with reweighting
#   SampleTree.OnDisk()                 — hierarchical integration tree
#   MapQueryData.OnDisk()               — project query batches onto reference
#   PairwiseIntegrateReference.OnDisk() — pairwise reference integration
#   IntegrateData.OnDisk()              — orchestrate reference + query mapping
#   Run.STACAS.OnDisk()                 — top-level entry point
# =============================================================================

# ------------------------------------------------------------------- Functions

#' Log a pipeline step with a timestamp.
#'
#' Appends a timestamped entry to the pipeline log file, creating it on the
#' first call.
#'
#' @param step_name Character. Label for the step being started.
LogSteps <- function(step_name) {
  timestamp <- format(Sys.time(), "[%Y-%m-%d %H:%M:%S]")
  log_entry <- paste(timestamp, "Started:", step_name, "\n")
  if (!file.exists(pipeline_log_file)) {
    cat("--- Pipeline Analysis Log ---\n", log_entry, file = pipeline_log_file)
  } else {
    cat(log_entry, file = pipeline_log_file, append = TRUE)
  }
}

#' Load a serialized batch from .qs files into a Seurat object.
#'
#' Reads the count matrix, feature names, cell-type labels, and barcode IDs
#' saved by \code{saveQS()} and reconstructs a normalized Seurat object.
#' Cells whose label matches \code{mask_cat} are set to NA so that STACAS
#' treats them as unlabelled during semi-supervised anchor filtering.
#'
#' @param number        Integer batch index (1-based, matching .qs filenames).
#' @param directory     Directory containing the .qs files.
#' @param return_seurat Logical; if TRUE return a full Seurat object (default).
#' @param return_genes  Logical; if TRUE return only the feature name vector.
#' @param return_bcs    Logical; if TRUE return only the cell name vector.
#' @param mask_cat      Label value to recode as NA (default \code{"unknown"}).
#' @return A normalized Seurat object, or a character vector when
#'   \code{return_genes} or \code{return_bcs} is TRUE, or an integer cell
#'   count otherwise.
loadQS <- function(number, directory = output_dir_path,
                   return_seurat = TRUE, return_genes = FALSE,
                   return_bcs = FALSE, mask_cat = "unknown") {
  if (return_seurat) {
    counts      <- qs_read(file.path(directory, paste0("batch_", number, "_counts.qs")))
    feats       <- qs_read(file.path(directory, paste0("batch_", number, "_feature.qs")))
    labels      <- qs_read(file.path(directory, paste0("batch_", number, "_labels.qs")))
    barcode_ids <- qs_read(file.path(directory, paste0("batch_", number, "_barcode_ids.qs")))
    colnames(counts) <- feats
    rownames(counts) <- paste0("Batch_", number, "_Cell_", seq_along(labels))
    out <- CreateSeuratObject(suppressWarnings(CreateAssayObject(counts = Matrix::t(counts))))
    out <- NormalizeData(out, verbose = FALSE)
    if (!is.null(mask_cat)) labels[labels == mask_cat] <- NA
    out$labels      <- labels
    out$barcode_ids <- barcode_ids
  } else if (return_genes) {
    out <- qs_read(file.path(directory, paste0("batch_", number, "_feature.qs")))
  } else if (return_bcs) {
    labels <- qs_read(file.path(directory, paste0("batch_", number, "_labels.qs")))
    out    <- paste0("Batch_", number, "_Cell_", seq_along(labels))
  } else {
    labels <- qs_read(file.path(directory, paste0("batch_", number, "_labels.qs")))
    out    <- length(labels)
  }
  return(out)
}

#' Serialize one h5ad batch file to .qs components for fast on-demand loading.
#'
#' Reads the sparse count matrix (CSR format), cell-type labels, barcode IDs,
#' and gene names from \code{directory/adata_{number}.h5ad} and saves each
#' component as a separate .qs file in \code{output_dir}. The h5ad file uses
#' 0-based indices; they are converted to 1-based so \code{loadQS()} can use
#' standard R indexing.
#'
#' @param number         Integer batch index (0-based, matching h5ad filenames).
#' @param label_key      Name of the obs column containing cell-type labels.
#' @param barcode_id_key Name of the obs column containing barcode identifiers.
#' @param directory      Directory containing the input h5ad files.
#' @param output_dir     Directory where .qs files are written.
saveQS <- function(number, label_key, barcode_id_key,
                   directory = batch_list_path, output_dir = output_dir_path) {
  file <- file.path(directory, paste0("adata_", number, ".h5ad"))
  fid  <- H5Fopen(file)

  data    <- h5read(fid, "X/data")
  indices <- h5read(fid, "X/indices")
  indptr  <- h5read(fid, "X/indptr")
  dims    <- h5readAttributes(fid, "X")$shape
  n_cells <- dims[1]
  n_genes <- dims[2]

  X_sparse <- sparseMatrix(
    i    = rep(seq_len(length(indptr) - 1L), diff(indptr)),
    j    = indices + 1L,   # 0-based h5ad → 1-based R
    x    = as.numeric(data),
    dims = c(n_cells, n_genes)
  )

  labels_raw <- h5read(fid, paste0("obs/", label_key))
  labels     <- as.character(factor(
    labels_raw$codes + 1L,
    levels = seq_along(labels_raw$categories),
    labels = labels_raw$categories
  ))

  barcode_ids <- h5read(fid, paste0("obs/", barcode_id_key))
  feature     <- h5read(fid, "var")$gene_id_stripped

  # Output filenames are 1-based (number + 1) to match loadQS() conventions.
  out_prefix <- file.path(output_dir, paste0("batch_", number + 1L))
  qs_save(X_sparse,    paste0(out_prefix, "_counts.qs"))
  qs_save(feature,     paste0(out_prefix, "_feature.qs"))
  qs_save(labels,      paste0(out_prefix, "_labels.qs"))
  qs_save(barcode_ids, paste0(out_prefix, "_barcode_ids.qs"))

  H5Fclose(fid)
}

#' Filter integration anchors by cross-batch label consistency.
#'
#' For each anchor pair, loads the cell-type labels for the two cells and
#' flags the anchor as inconsistent if the labels differ and neither is
#' "unknown". Anchors are then probabilistically retained based on
#' \code{label.confidence}: consistent anchors are always kept; inconsistent
#' anchors are kept with probability \code{1 - label.confidence}. Because
#' loading every batch into memory to check labels is expensive, each batch is
#' swapped in, inspected, and immediately discarded.
#'
#' @param anchors         An \code{IntegrationAnchorSet} from
#'   \code{FindIntegrationAnchors.OnDisk}.
#' @param seed            Integer random seed for probabilistic rejection.
#' @param cell.labels     Name of the Seurat metadata column with cell-type
#'   labels (must exist in every batch).
#' @param label.confidence Numeric in [0, 1]. Probability of retaining a
#'   label-inconsistent anchor (0 = discard all; 1 = keep all).
#' @param quantile_ss     Numeric quantile threshold passed to
#'   \code{STACAS:::probabilistic_reject}.
#' @return The \code{anchors} object with inconsistent anchors removed or
#'   down-weighted.
InconsistentAnchors.OnDisk <- function(anchors, seed = 123, cell.labels = NULL,
                                       label.confidence = 1, quantile_ss = 0) {
  temp_placeholder <- anchors@object.list[[1]]
  anchors@object.list[[1]] <- loadQS(1)

  if (!cell.labels %in% colnames(anchors@object.list[[1]]@meta.data)) {
    stop(sprintf(
      "Please specify a valid metadata column with label annotations (cell.labels). %s not found",
      cell.labels
    ))
  }

  anchors@object.list[[1]] <- temp_placeholder
  gc()

  labels <- data.frame()
  for (i in seq_along(anchors@object.list)) {
    temp_placeholder       <- anchors@object.list[[i]]
    anchors@object.list[[i]] <- loadQS(i)
    x      <- anchors@object.list[[i]]
    labels <- rbind(labels, data.frame(
      dataset = i,
      ncell   = seq_len(ncol(x)),
      label   = as.character(x@meta.data[, cell.labels])
    ))
    anchors@object.list[[i]] <- temp_placeholder
    gc()
  }

  labels[, "dataset_cell"] <- paste0(labels[, "dataset"], "_", labels[, "ncell"])

  nas <- is.na(labels[, "label"]) | labels[, "label"] == "NaN"
  labels[nas, "label"] <- "unknown"

  multis <- tolower(labels[, "label"]) == "multi"
  labels[multis, "label"] <- "unknown"

  df <- anchors@anchors
  df[, "dataset1_cell1"] <- paste0(df[, "dataset1"], "_", df[, "cell1"])
  df[, "dataset2_cell2"] <- paste0(df[, "dataset2"], "_", df[, "cell2"])

  df[, "Label_1"] <- labels[match(df$dataset1_cell1, labels$dataset_cell), "label"]
  df[, "Label_2"] <- labels[match(df$dataset2_cell2, labels$dataset_cell), "label"]

  df$Consistent <- df$Label_1 == df$Label_2 | df$Label_1 == "unknown" | df$Label_2 == "unknown"
  df$Consistent[is.na(df$Consistent)] <- TRUE

  df <- STACAS:::probabilistic_reject(
    anchors        = df,
    accept_rate    = 1 - label.confidence,
    q              = quantile_ss,
    seed           = seed
  )
  anchors@anchors <- df
  return(anchors)
}

#' Export per-cell labels and barcode IDs to a flat text file.
#'
#' Iterates over all batches in \code{anchors}, loads their labels and barcode
#' IDs from disk, and writes a tab-delimited table to
#' \code{output_file}_labels.txt. This file is used downstream to map
#' integration results back to the original cell identifiers.
#'
#' @param anchors      An \code{IntegrationAnchorSet}.
#' @param cell.labels  Name of the metadata column with cell-type labels.
#' @param barcode.ids  Name of the metadata column with barcode identifiers.
#' @param output_file  Prefix for the output file path (without extension).
SaveLabels.OnDisk <- function(anchors, cell.labels = NULL, barcode.ids = NULL,
                              output_file = file.path(project_dir, "Corrected_Reference")) {
  labels <- data.frame()
  for (i in seq_along(anchors@object.list)) {
    temp_placeholder       <- anchors@object.list[[i]]
    anchors@object.list[[i]] <- loadQS(i)
    x      <- anchors@object.list[[i]]
    labels <- rbind(labels, data.frame(
      dataset    = i,
      ncell      = seq_len(ncol(x)),
      label      = as.character(x@meta.data[, cell.labels]),
      barcode_id = as.character(x@meta.data[, barcode.ids])
    ))
    anchors@object.list[[i]] <- temp_placeholder
    gc()
  }

  labels[, "dataset_cell"]       <- paste0(labels[, "dataset"], "_", labels[, "ncell"])
  labels[, "dataset_cell_names"] <- paste0("Batch_", labels[, "dataset"], "_Cell_", labels[, "ncell"])

  write.table(
    labels,
    paste0(output_file, "_labels.txt"),
    sep       = "\t",
    row.names = FALSE,
    col.names = TRUE,
    quote     = FALSE
  )
}

#' Find pairwise integration anchors across all batches without loading all
#' batches into memory simultaneously.
#'
#' Implements the Seurat/STACAS anchor-finding pipeline in a disk-backed manner.
#' For each batch, PCA embeddings and k-nearest-neighbour graphs are computed
#' and written to temporary .Rds files; pairwise object combinations are
#' similarly cached. Anchor finding is then parallelised across pairs using
#' \code{future_lapply}. Optional parameters \code{cell.labels} and
#' \code{label.confidence} activate semi-supervised anchor filtering via
#' \code{InconsistentAnchors.OnDisk}.
#'
#' @param object.list     Integer vector of batch indices (1-based).
#' @param assay           Character vector of assay names, one per batch.
#' @param reference       Integer vector of reference batch indices.
#' @param normalization.method Normalization method (default "LogNormalize").
#' @param anchor.features Number of HVGs to use as anchor features.
#' @param l2.norm         Logical; apply L2 normalization to embeddings.
#' @param dims            PCA dimensions to use.
#' @param k.anchor        Number of neighbors for anchor identification.
#' @param k.filter        Deprecated; set to NA internally.
#' @param k.score         Number of neighbors for anchor scoring.
#' @param max.features    Maximum number of features for anchor scoring.
#' @param verbose         Logical; print progress messages.
#' @param scale.data      Logical; scale data before PCA.
#' @param output_file     Prefix for temporary and output files.
#' @param ncpus           Number of parallel workers for anchor finding.
#' @param remove_tmp_files Logical; delete temporary .Rds files after use.
#' @return An \code{IntegrationAnchorSet} containing pairwise anchors.
FindIntegrationAnchors.OnDisk <- function(object.list = NULL, assay = NULL,
                                          reference = NULL,
                                          normalization.method = "LogNormalize",
                                          anchor.features = 2000, l2.norm = TRUE,
                                          dims = 1:10, k.anchor = 5, k.filter = 200,
                                          k.score = 30, max.features = 200,
                                          verbose = TRUE, scale.data = FALSE,
                                          output_file = file.path(project_dir, "Corrected_Reference"),
                                          ncpus = 2, remove_tmp_files = TRUE) {
  reduction    <- "pca"
  nn.method    <- "rann"
  eps          <- 0
  slot         <- "data"
  nn.reduction <- reduction

  object.ncells <- sapply(X = object.list, FUN = function(x) loadQS(x, return_seurat = FALSE))
  if (any(object.ncells <= max(dims))) {
    bad.obs <- which(object.ncells <= max(dims))
    stop("Max dimension too large: objects ", paste(bad.obs, collapse = ", "),
         " contain fewer than ", max(dims), " cells. Please specify a maximum ",
         "dimensions less than the smallest object (", min(object.ncells), ").")
  }

  k.filter   <- NA
  k.neighbor <- max(k.anchor, k.score)

  combinations <- expand.grid(seq_along(object.list), seq_along(object.list))
  combinations <- combinations[combinations$Var1 < combinations$Var2, , drop = FALSE]
  objects.ncell <- object.ncells
  offsets       <- as.vector(cumsum(c(0, objects.ncell)))[seq_along(object.list)]

  if (is.null(reference)) {
    if (verbose) message("Finding all pairwise anchors")
  } else {
    reference <- unique(sort(reference))
    if (max(reference) > length(object.list)) {
      stop("Error: requested reference object ", max(reference),
           " but only ", length(object.list), " objects provided")
    }
    if (verbose) {
      message("Finding anchors between all query and reference datasets")
      ok.rows  <- (combinations$Var1 %in% reference) | (combinations$Var2 %in% reference)
      combinations <- combinations[ok.rows, ]
    }
  }

  # Compute PCA and kNN for each batch; cache to temporary .Rds files so each
  # batch only needs to be loaded into memory once.
  written_tmp_files <- c()
  for (idx in unique(c(combinations[, 1], combinations[, 2]))) {
    pca_tmpfile <- paste0(output_file, "_tmp_pca_", idx, ".Rds")
    nn_tmpfile  <- paste0(output_file, "_tmp_nn_",  idx, ".Rds")
    if (!file.exists(nn_tmpfile)) {
      object <- loadQS(object.list[idx])
      object <- ScaleData(object, assay = assay[idx], model.use = "linear",
                          do.center = scale.data, do.scale = scale.data,
                          features = anchor.features, verbose = FALSE)
      object <- RunPCA(object, features = anchor.features, npcs = max(dims),
                       ndims.print = NA, nfeatures.print = NA, verbose = FALSE)
      saveRDS(object@reductions$pca, pca_tmpfile)
      saveRDS(
        Seurat:::NNHelper(
          data   = Embeddings(object[[nn.reduction]])[, dims],
          k      = k.neighbor + 1L,
          method = nn.method,
          eps    = eps
        ),
        nn_tmpfile
      )
    }
    written_tmp_files <- c(written_tmp_files, pca_tmpfile, nn_tmpfile)
  }

  # Build projected pair objects for each batch combination.
  i_prev <- max(combinations[, 1]) + 1L
  j_prev <- max(combinations[, 2]) + 1L
  for (row in seq_len(nrow(combinations))) {
    pair_tmpfile <- paste0(output_file, "_tmp_pair_", row, ".Rds")
    if (!file.exists(pair_tmpfile)) {
      i <- combinations[row, 1]
      if (i != i_prev) {
        object.1 <- loadQS(object.list[i])
        object.1 <- ScaleData(object.1, assay = assay[i], model.use = "linear",
                              do.center = scale.data, do.scale = scale.data,
                              features = anchor.features, verbose = FALSE)
        object.1[["pca"]] <- readRDS(paste0(output_file, "_tmp_pca_", i, ".Rds"))
        suppressWarnings(object.1 <- DietSeurat(
          object = object.1, assays = assay[i], features = anchor.features,
          counts = FALSE, scale.data = TRUE, dimreducs = reduction
        ))
        suppressWarnings(object.1[["ToIntegrate"]] <- object.1[[assay[i]]])
        DefaultAssay(object.1) <- "ToIntegrate"
        if (reduction %in% Reductions(object.1)) {
          slot(object.1[[reduction]], name = "assay.used") <- "ToIntegrate"
        }
        object.1 <- DietSeurat(object.1, assays = "ToIntegrate",
                               scale.data = TRUE, dimreducs = reduction)
      }

      j <- combinations[row, 2]
      if (j != j_prev) {
        object.2 <- loadQS(object.list[j])
        object.2 <- ScaleData(object.2, assay = assay[j], model.use = "linear",
                              do.center = scale.data, do.scale = scale.data,
                              features = anchor.features, verbose = FALSE)
        object.2[["pca"]] <- readRDS(paste0(output_file, "_tmp_pca_", j, ".Rds"))
        suppressWarnings(object.2 <- DietSeurat(
          object = object.2, assays = assay[j], features = anchor.features,
          counts = FALSE, scale.data = TRUE, dimreducs = reduction
        ))
        suppressWarnings(object.2[["ToIntegrate"]] <- object.2[[assay[j]]])
        DefaultAssay(object.2) <- "ToIntegrate"
        if (reduction %in% Reductions(object.2)) {
          slot(object.2[[reduction]], name = "assay.used") <- "ToIntegrate"
        }
        object.2 <- DietSeurat(object.2, assays = "ToIntegrate",
                               scale.data = TRUE, dimreducs = reduction)
      }

      common.features <- intersect(
        rownames(Loadings(object.1[["pca"]])),
        rownames(Loadings(object.2[["pca"]]))
      )
      object.pair <- merge(x = object.1, y = object.2, merge.data = TRUE)

      projected.1 <- t(GetAssayData(object.1, layer = "scale.data")[common.features, ]) %*%
        Loadings(object.2[["pca"]])[common.features, ]
      object.pair[["projectedpca.1"]] <- CreateDimReducObject(
        embeddings = rbind(projected.1, Embeddings(object.2[["pca"]])),
        assay = DefaultAssay(object.1), key = "projectedpca1_"
      )

      projected.2 <- t(GetAssayData(object.2, layer = "scale.data")[common.features, ]) %*%
        Loadings(object.1[["pca"]])[common.features, ]
      object.pair[["projectedpca.2"]] <- CreateDimReducObject(
        embeddings = rbind(projected.2, Embeddings(object.1[["pca"]])),
        assay = DefaultAssay(object.2), key = "projectedpca2_"
      )

      object.pair[["pca"]] <- CreateDimReducObject(
        embeddings = rbind(Embeddings(object.1[["pca"]]), Embeddings(object.2[["pca"]])),
        assay = DefaultAssay(object.1), key = "pca_"
      )

      for (red in c("projectedpca.1", "projectedpca.2")) {
        slot(object.pair[[red]], name = "cell.embeddings") <- STACAS:::Sweep(
          x      = Embeddings(object.pair[[red]]),
          MARGIN = 2,
          STATS  = apply(Embeddings(object.pair[[red]]), 2, sd),
          FUN    = "/"
        )
      }
      object.pair <- L2Dim(object.pair, reduction = "projectedpca.1")
      object.pair <- L2Dim(object.pair, reduction = "projectedpca.2")

      saveRDS(object.pair, file = pair_tmpfile, compress = FALSE)
      i_prev <- i
      j_prev <- j
    }
    written_tmp_files <- c(written_tmp_files, pair_tmpfile)
  }

  # Find anchors for each pair in parallel.
  plan(multisession, workers = ncpus)
  options(future.globals.maxSize = 50 * 1024^3)
  all.anchors <- future_lapply(
    X           = seq_len(nrow(combinations)),
    future.seed = TRUE,
    FUN = function(row) {
      object.pair <- readRDS(paste0(output_file, "_tmp_pair_", row, ".Rds"))
      nn1 <- readRDS(paste0(output_file, "_tmp_nn_", combinations[row, 1], ".Rds"))
      nn2 <- readRDS(paste0(output_file, "_tmp_nn_", combinations[row, 2], ".Rds"))
      anchors <- STACAS:::FindAnchors.wdist(
        object.pair        = object.pair,
        assay              = c("ToIntegrate", "ToIntegrate"),
        slot               = slot,
        cells1             = nn1@cell.names,
        cells2             = nn2@cell.names,
        internal.neighbors = list(nn1, nn2),
        reduction          = "projectedpca.1.l2",
        reduction.2        = "projectedpca.2.l2",
        nn.reduction       = nn.reduction,
        dims               = dims,
        k.anchor           = k.anchor,
        k.filter           = k.filter,
        k.score            = k.score,
        max.features       = max.features,
        nn.method          = nn.method,
        eps                = eps,
        verbose            = verbose
      )
      anchors[, 1] <- anchors[, 1] + offsets[combinations[row, 1]]
      anchors[, 2] <- anchors[, 2] + offsets[combinations[row, 2]]
      return(anchors)
    }
  )
  plan(sequential)

  all.anchors <- do.call("rbind", all.anchors)
  all.anchors <- rbind(all.anchors, all.anchors[, c(2, 1, 3, 5, 4)])
  all.anchors <- STACAS:::AddDatasetID.2(
    anchor.df  = all.anchors,
    offsets    = offsets,
    obj.lengths = objects.ncell
  )

  command    <- LogSeuratCommand(object = object.list[[1]], return.command = TRUE)
  anchor.set <- new(
    Class              = "IntegrationAnchorSet",
    object.list        = as.list(object.list),
    reference.objects  = reference %||% seq_along(object.list),
    anchors            = all.anchors,
    offsets            = offsets,
    anchor.features    = anchor.features,
    command            = command
  )

  if (remove_tmp_files) {
    for (tmpfile in unique(written_tmp_files)) file.remove(tmpfile)
  }
  return(anchor.set)
}

#' Select highly variable genes for one batch without retaining the full object.
#'
#' Loads the batch, computes HVGs, applies the STACAS gene block list and
#' expression-level filters, then strips the object down to a single cell so
#' the result can be passed to \code{SelectIntegrationFeatures()} without
#' holding all cells in memory.
#'
#' @param obj          Integer batch index passed to \code{loadQS()}.
#' @param nfeat        Number of HVGs to retain.
#' @param genesBlockList Genes to exclude. "default" uses STACAS built-in list.
#' @param min.exp      Minimum mean expression threshold.
#' @param max.exp      Maximum mean expression threshold.
#' @return A single-cell Seurat object with \code{VariableFeatures} set.
FindVariableFeatures.OnDisk <- function(obj, nfeat = 1500,
                                        genesBlockList = "default",
                                        min.exp = 0.01, max.exp = 3) {
  obj   <- loadQS(obj)
  assay <- DefaultAssay(obj)
  obj   <- Seurat::FindVariableFeatures(obj, nfeatures = 10000, verbose = FALSE)
  varfeat <- VariableFeatures(obj)

  genes.block <- if (is.list(genesBlockList)) {
    unlist(genesBlockList)
  } else if (genesBlockList[1] == "default") {
    unlist(STACAS:::get.blocklist(obj))
  } else {
    genesBlockList
  }
  varfeat <- setdiff(varfeat, genes.block)

  means        <- apply(GetAssayData(obj, assay = assay, layer = "data")[varfeat, ], 1, mean)
  remove_genes <- names(means[means < min.exp | means > max.exp])
  varfeat      <- setdiff(varfeat, remove_genes)

  n <- min(length(varfeat), nfeat)
  VariableFeatures(obj) <- varfeat[seq_len(n)]
  obj <- obj[, 1]   # discard cells; only VariableFeatures is needed downstream
  return(obj)
}

#' Compute integration anchors with STACAS distance reweighting and optional
#' semi-supervised label filtering.
#'
#' Wraps \code{FindIntegrationAnchors.OnDisk} with STACAS-specific steps:
#' (1) per-batch HVG selection via \code{FindVariableFeatures.OnDisk},
#' (2) combined feature selection via \code{SelectIntegrationFeatures},
#' (3) pairwise anchor finding and distance-based reweighting, and
#' (4) optional label-consistency filtering via
#' \code{InconsistentAnchors.OnDisk} when \code{cell.labels} is supplied.
#'
#' @param object.list       Integer vector of batch indices.
#' @param assay             Character vector of assay names, one per batch.
#' @param reference         Integer vector of reference batch indices.
#' @param min.sample.size   Minimum cells per batch; smaller batches abort.
#' @param max.seed.objects  If no reference supplied and more than this many
#'   batches exist, the largest batches are chosen as reference automatically.
#' @param anchor.features   Number of HVGs to use.
#' @param genesBlockList    Genes to exclude from HVG selection.
#' @param dims              PCA dimensions.
#' @param k.anchor          Neighbors for anchor identification.
#' @param k.score           Neighbors for anchor scoring.
#' @param alpha             STACAS distance reweighting parameter.
#' @param anchor.coverage   STACAS distance coverage parameter.
#' @param correction.scale  STACAS correction scale parameter.
#' @param cell.labels       Metadata column for semi-supervised label guidance.
#' @param barcode.ids       Metadata column for barcode identifiers.
#' @param label.confidence  Probability of retaining label-inconsistent anchors.
#' @param scale.data        Logical; scale data before PCA.
#' @param seed              Random seed.
#' @param verbose           Logical; print progress.
#' @param output_file       Path prefix for temporary and output files.
#' @param ncpus             Parallel workers.
#' @param remove_tmp_files  Logical; delete temporary files after use.
#' @return An \code{IntegrationAnchorSet}.
FindAnchors.OnDisk <- function(object.list = NULL, assay = NULL, reference = NULL,
                               min.sample.size = 100, max.seed.objects = 10,
                               anchor.features = 1000, genesBlockList = "default",
                               dims = 30, k.anchor = 5, k.score = 30,
                               alpha = 0.8, anchor.coverage = 0.5,
                               correction.scale = 2, cell.labels = NULL,
                               barcode.ids = NULL, label.confidence = 1,
                               scale.data = FALSE, seed = 123, verbose = TRUE,
                               output_file = file.path(project_dir, "Corrected_Reference"),
                               ncpus = 2, remove_tmp_files = TRUE) {
  if (label.confidence < 0 | label.confidence > 1)
    stop("label.confidence must be a number between 0 and 1")
  if (anchor.coverage < 0 | anchor.coverage > 1)
    stop("anchor.coverage must be a number between 0 and 1")
  if (alpha < 0 | alpha > 1)
    stop("alpha must be a number between 0 and 1")

  if (length(dims) == 1 & is.numeric(dims)) {
    dims.vec <- seq_len(dims)
  } else if (is.numeric(dims)) {
    dims.vec <- dims
    dims     <- max(dims)
  } else {
    stop("unsupported type for 'dims' parameter")
  }

  sizes   <- sapply(object.list, FUN = function(x) loadQS(x, return_seurat = FALSE))
  exclude <- which(sizes < min.sample.size)
  if (length(exclude) > 0) {
    message(sprintf("Excluding %i datasets with fewer than %i cells.",
                    length(exclude), min.sample.size))
    stop(sprintf("Function stopped: one or more datasets contain fewer than %i cells.",
                 min.sample.size))
  }

  nobj <- length(object.list)
  if (is.null(assay)) assay <- rep("RNA", nobj)
  if (length(assay) != nobj)
    stop("If specifying the assay, please specify one assay per object in the object.list")

  if (is.numeric(anchor.features)) {
    n.this <- anchor.features
    if (verbose) message("Computing ", anchor.features, " integration features")

    LogSteps("FindVariableFeatures.OnDisk")
    feat.list <- lapply(object.list, function(x) {
      FindVariableFeatures.OnDisk(x, nfeat = n.this, genesBlockList = genesBlockList)
    })

    LogSteps("SelectIntegrationFeatures")
    anchor.features <- SelectIntegrationFeatures(
      object.list = feat.list,
      nfeatures   = n.this,
      assay       = assay
    )
    feat.list <- NULL
    gc()
  }

  if (verbose) cat("\nFinding integration anchors...\n")

  if (is.null(reference) & nobj > max.seed.objects) {
    sizes      <- sapply(object.list, FUN = function(x) loadQS(x, return_seurat = FALSE))
    names(sizes) <- seq_along(sizes)
    sizes      <- sort(sizes, decreasing = TRUE)[seq_len(max.seed.objects)]
    reference  <- sort(as.numeric(names(sizes)))
  }

  LogSteps("FindIntegrationAnchors.OnDisk")
  ref.anchors <- FindIntegrationAnchors.OnDisk(
    object.list     = object.list,
    dims            = dims.vec,
    k.anchor        = k.anchor,
    anchor.features = anchor.features,
    reference       = reference,
    assay           = assay,
    k.score         = k.score,
    verbose         = verbose,
    scale.data      = scale.data,
    output_file     = output_file,
    ncpus           = ncpus,
    remove_tmp_files = remove_tmp_files
  )

  ref.anchors@anchors["knn.score"] <- ref.anchors@anchors["score"]
  mat <- ref.anchors@anchors[, c("dist1.2", "dist2.1")]
  ref.anchors@anchors["dist.mean"] <- apply(mat, 1, mean)

  LogSteps("STACAS:::reweight_anchors")
  ref.anchors <- STACAS:::reweight_anchors(
    ref.anchors,
    alpha            = alpha,
    dist.pct         = anchor.coverage,
    dist.scale.factor = correction.scale
  )

  if (!is.null(cell.labels)) {
    LogSteps("InconsistentAnchors.OnDisk")
    ref.anchors <- InconsistentAnchors.OnDisk(
      ref.anchors,
      cell.labels      = cell.labels,
      seed             = seed,
      label.confidence = label.confidence,
      quantile_ss      = 0
    )
  }

  LogSteps("SaveLabels.OnDisk")
  SaveLabels.OnDisk(ref.anchors, cell.labels = cell.labels,
                    barcode.ids = barcode.ids, output_file = output_file)
  return(ref.anchors)
}

#' Build a hierarchical integration tree from anchor similarity scores.
#'
#' Constructs a similarity matrix between reference batches from the pairwise
#' anchor weights, clusters it with hierarchical clustering, and returns the
#' merge tree. If \code{semisupervised} is TRUE, only label-consistent anchors
#' are used to compute similarities. The most-connected batch becomes the tree
#' root (integration base).
#'
#' @param anchorset      An \code{IntegrationAnchorSet}.
#' @param obj.names      Optional character vector of dataset names for labelling.
#' @param hclust.method  Hierarchical clustering linkage method.
#' @param usecol         Anchor score column used for similarity ("score" or
#'   "dist.mean").
#' @param method         Aggregation method for anchor weights ("weight.sum" or
#'   "counts").
#' @param semisupervised Logical; filter to label-consistent anchors only.
#' @param plot           Logical; plot the dendrogram.
#' @return Integer matrix: the hierarchical merge tree (hclust$merge format).
SampleTree.OnDisk <- function(anchorset, obj.names = NULL,
                              hclust.method = c("single", "complete", "ward.D2", "average"),
                              usecol = c("score", "dist.mean"),
                              method = c("weight.sum", "counts"),
                              semisupervised = TRUE, plot = TRUE) {
  hclust.method    <- hclust.method[1]
  method           <- method[1]
  usecol           <- usecol[1]
  object.list      <- slot(anchorset, "object.list")
  reference.objects <- slot(anchorset, "reference.objects")
  anchors          <- slot(anchorset, "anchors")
  objects.ncell    <- sapply(object.list, FUN = function(x) loadQS(x, return_seurat = FALSE))
  offsets          <- slot(anchorset, "offsets")

  if (length(reference.objects) == 1) return(reference.objects)

  if (semisupervised & "Retain_ss" %in% colnames(anchors)) {
    anchors <- anchors[anchors$Retain_ss == TRUE, ]
  }

  similarity.matrix <- STACAS:::weighted.Anchors.STACAS(
    anchor.df   = anchors,
    offsets     = offsets,
    obj.lengths = objects.ncell,
    usecol      = usecol,
    method      = method
  )
  similarity.matrix <- similarity.matrix[reference.objects, reference.objects]
  similarity.matrix <- similarity.matrix + 1e-6

  names <- obj.names[reference.objects]
  if (!is.null(names)) {
    rownames(similarity.matrix) <- names
    colnames(similarity.matrix) <- names
  }

  distance.matrix <- as.dist(1 - similarity.matrix)
  if (plot & length(reference.objects) > 2) plot(hclust(distance.matrix, method = hclust.method))

  sample.tree <- hclust(distance.matrix, method = hclust.method)$merge
  sample.tree <- STACAS:::AdjustSampleTree.Seurat(
    x                 = sample.tree,
    reference.objects = reference.objects
  )

  nanch <- list()
  names(object.list) <- as.character(-(seq_along(object.list)))
  for (i in reference.objects) {
    nanch[[as.character(-i)]] <- STACAS:::strength_function(
      subset(anchors, dataset1 == i),
      method = method,
      usecol = usecol
    )
  }
  base <- which.max(nanch)
  if (!is.null(names)) base <- names[base]
  message(sprintf("Building integration tree with base dataset: %s", base))

  for (r in seq_len(nrow(sample.tree))) {
    pair <- sample.tree[r, ]
    w1   <- nanch[[as.character(pair[1])]]
    w2   <- nanch[[as.character(pair[2])]]
    if (w2 > w1) {
      pair <- rev(pair)
      sample.tree[r, ] <- pair
    }
    nanch[[as.character(r)]] <- max(w1, w2)
  }
  return(sample.tree)
}

#' Map query batches onto an integrated reference using precomputed anchors.
#'
#' For each query batch (non-reference), retrieves anchors linking it to the
#' reference, calls \code{Seurat:::RunIntegration}, and writes the corrected
#' expression to disk. Batches with too few anchor cells are skipped with a
#' warning rather than causing a fatal error.
#'
#' @param anchorset           An \code{IntegrationAnchorSet}.
#' @param reference           A Seurat object representing the integrated reference.
#' @param new.assay.name      Name for the integrated assay slot.
#' @param normalization.method Normalization method.
#' @param features            Anchor feature names.
#' @param features.to.integrate Features to integrate (default: anchor features).
#' @param dims                PCA dimensions.
#' @param k.weight            Number of anchors used for weight computation.
#' @param weight.reduction    Optional DimReduc for weight computation.
#' @param weights.matrix      Optional precomputed weight matrix.
#' @param no.offset           Logical; disable offset correction.
#' @param sd.weight           Standard deviation weight for anchor smoothing.
#' @param preserve.order      Logical; preserve cell order.
#' @param eps                 Numeric epsilon for kNN.
#' @param verbose             Logical; print progress.
#' @param output_file         Path prefix for per-batch output files.
#' @param save_as_seurat      Logical; save as .Rds instead of .h5ad.
MapQueryData.OnDisk <- function(anchorset, reference, new.assay.name = "integrated",
                                normalization.method = "LogNormalize",
                                features = NULL, features.to.integrate = NULL,
                                dims = 1:30, k.weight = 100,
                                weight.reduction = NULL, weights.matrix = NULL,
                                no.offset = FALSE, sd.weight = 1,
                                preserve.order = FALSE, eps = 0, verbose = TRUE,
                                output_file = file.path(project_dir, "Corrected_Reference"),
                                save_as_seurat = FALSE) {
  reference.datasets   <- slot(anchorset, "reference.objects")
  nobj                 <- length(anchorset@object.list)
  anchors              <- slot(anchorset, "anchors")
  features             <- features %||% slot(anchorset, "anchor.features")
  features.to.integrate <- features.to.integrate %||% features

  cellnames.list <- lapply(seq_len(nobj), function(ii) {
    loadQS(anchorset@object.list[[ii]], return_bcs = TRUE, return_seurat = FALSE)
  })

  query.datasets <- if (length(reference.datasets) == nobj) {
    NULL
  } else {
    setdiff(seq_len(nobj), reference.datasets)
  }

  lapply(query.datasets, function(this.dataset) {
    LogSteps(glue("Integrating dataset {this.dataset} with reference"))
    if (verbose) message("\nIntegrating dataset ", this.dataset, " with reference dataset")

    filtered.anchors <- anchors[
      anchors$dataset1 %in% reference.datasets & anchors$dataset2 == this.dataset,
    ]
    if (nrow(filtered.anchors) < k.weight) {
      LogSteps(glue("Skipping dataset {this.dataset}: anchor count < k.weight"))
      return(NULL)
    }

    object.1   <- loadQS(anchorset@object.list[[this.dataset]])
    integrated <- tryCatch(
      Seurat:::RunIntegration(
        filtered.anchors      = filtered.anchors,
        reference             = reference,
        query                 = object.1,
        new.assay.name        = new.assay.name,
        normalization.method  = normalization.method,
        cellnames.list        = cellnames.list,
        features.to.integrate = features.to.integrate,
        weight.reduction      = weight.reduction,
        weights.matrix        = weights.matrix,
        no.offset             = no.offset,
        features              = features,
        dims                  = dims,
        k.weight              = k.weight,
        sd.weight             = sd.weight,
        eps                   = eps,
        verbose               = verbose
      ),
      error = function(e) {
        if (grepl("Number of anchor cells is less than k.weight", conditionMessage(e))) {
          message("Skipping dataset: insufficient anchor cells (< k.weight).")
          LogSteps(glue("Skipping dataset {this.dataset}: insufficient anchor cells"))
          return(NULL)
        }
        stop(e)
      }
    )
    if (is.null(integrated)) return(NULL)

    seu             <- CreateSeuratObject(CreateAssayObject(data = integrated))
    seu$orig.ident  <- paste0("Batch_", anchorset@object.list[[this.dataset]])
    if (save_as_seurat) {
      saveRDS(seu, paste0(output_file, "_", anchorset@object.list[[this.dataset]], ".Rds"))
    } else {
      anndataR::write_h5ad(seu,
        paste0(output_file, "_", anchorset@object.list[[this.dataset]], ".h5ad"),
        compression = "gzip", mode = "w"
      )
    }
  })
}

#' Pairwise integrate the reference batches following the merge tree.
#'
#' Iterates over the merge tree produced by \code{SampleTree.OnDisk}, loading
#' each pair of batches from disk, running \code{Seurat:::RunIntegration} on
#' the filtered anchors, and building up an integrated reference object. Memory
#' is freed aggressively between pairs via \code{CheckGC()}.
#'
#' @param anchorset         An \code{IntegrationAnchorSet}.
#' @param new.assay.name    Name for the integrated assay.
#' @param features          Anchor feature names.
#' @param features.to.integrate Features to write to the integrated assay.
#' @param normalization.method Normalization method.
#' @param dims              PCA dimensions.
#' @param k.weight          Neighbors for weight computation.
#' @param weight.reduction  Optional DimReduc.
#' @param sd.weight         Standard deviation weight.
#' @param sample.tree       Merge tree from \code{SampleTree.OnDisk}.
#' @param preserve.order    Logical; preserve cell order.
#' @param verbose           Logical; print progress.
#' @return A Seurat object with the integrated reference data.
PairwiseIntegrateReference.OnDisk <- function(anchorset, new.assay.name = "integrated",
                                              features = NULL, features.to.integrate = NULL,
                                              normalization.method = "LogNormalize",
                                              dims = 1:30, k.weight = 100,
                                              weight.reduction = NULL, sd.weight = 1,
                                              sample.tree = NULL, preserve.order = TRUE,
                                              verbose = TRUE) {
  nobj              <- length(anchorset@object.list)
  reference.objects <- slot(anchorset, "reference.objects")
  features          <- features          %||% slot(anchorset, "anchor.features")
  features.to.integrate <- features.to.integrate %||% features

  if (length(reference.objects) == 1) {
    ref.obj               <- loadQS(anchorset@object.list[[reference.objects]])
    ref.obj[[new.assay.name]] <- CreateAssayObject(
      data = GetAssayData(ref.obj, layer = "data")[features.to.integrate, ]
    )
    DefaultAssay(ref.obj) <- new.assay.name
    return(ref.obj)
  }

  anchors      <- slot(anchorset, "anchors")
  offsets      <- slot(anchorset, "offsets")
  objects.ncell <- sapply(anchorset@object.list,
                          FUN = function(x) loadQS(x, return_seurat = FALSE))

  if (!is.null(weight.reduction)) {
    if (length(weight.reduction) == 1 | inherits(weight.reduction, "DimReduc")) {
      if (nobj == 2) {
        weight.reduction <- list(NULL, weight.reduction)
      } else if (inherits(weight.reduction, "character")) {
        weight.reduction <- as.list(rep(weight.reduction, nobj))
      } else {
        stop("Invalid input for weight.reduction.")
      }
    }
    if (length(weight.reduction) != nobj)
      stop("Please specify one weight.reduction per object.")
    if (inherits(weight.reduction, "character"))
      weight.reduction <- as.list(weight.reduction)

    available.reductions <- lapply(anchorset@object.list, FilterObjects,
                                   classes.keep = "DimReduc")
    for (ii in seq_along(weight.reduction)) {
      if (ii == 1 & is.null(weight.reduction[[ii]])) next
      if (!inherits(weight.reduction[[ii]], "DimReduc")) {
        if (!weight.reduction[[ii]] %in% available.reductions[[ii]])
          stop("Requested dimension reduction not present in object ", ii)
        weight.reduction[[ii]] <- anchorset@object.list[[ii]][[weight.reduction[[ii]]]]
      }
    }
  }

  if (is.null(sample.tree)) {
    sample.tree <- SampleTree.OnDisk(anchorset = anchorset, plot = FALSE)
  }

  cellnames.list <- lapply(seq_len(nobj), function(ii) {
    loadQS(anchorset@object.list[[ii]], return_bcs = TRUE, return_seurat = FALSE)
  })

  names(anchorset@object.list) <- as.character(-(seq_len(nobj)))
  if (!is.null(weight.reduction))
    names(weight.reduction) <- names(anchorset@object.list)

  if (verbose & length(reference.objects) != nobj) message("Building integrated reference")

  for (ii in seq_len(nrow(sample.tree))) {
    merge.pair <- as.character(sample.tree[ii, ])
    object.1 <- if (inherits(anchorset@object.list[[merge.pair[1]]], "Seurat")) {
      anchorset@object.list[[merge.pair[1]]]
    } else {
      loadQS(anchorset@object.list[[merge.pair[1]]])
    }
    object.2 <- if (inherits(anchorset@object.list[[merge.pair[2]]], "Seurat")) {
      anchorset@object.list[[merge.pair[2]]]
    } else {
      loadQS(anchorset@object.list[[merge.pair[2]]])
    }

    if (!preserve.order & ncol(object.2) > ncol(object.1)) {
      merge.pair <- rev(merge.pair)
      sample.tree[ii, ] <- as.numeric(merge.pair)
    }
    weight.pair <- if (!is.null(weight.reduction)) weight.reduction[merge.pair] else NULL

    object.1 <- DietSeurat(object.1, assays = DefaultAssay(object.1), counts = FALSE)
    object.2 <- DietSeurat(object.2, assays = DefaultAssay(object.2), counts = FALSE)

    suppressWarnings(object.1[["ToIntegrate"]] <- object.1[[DefaultAssay(object.1)]])
    DefaultAssay(object.1) <- "ToIntegrate"
    object.1 <- DietSeurat(object.1, assays = "ToIntegrate")
    suppressWarnings(object.2[["ToIntegrate"]] <- object.2[[DefaultAssay(object.2)]])
    DefaultAssay(object.2) <- "ToIntegrate"
    object.2 <- DietSeurat(object.2, assays = "ToIntegrate")

    datasets        <- STACAS:::ParseMergePair.local(sample.tree, ii)
    merged.obj      <- merge(x = object.1, y = object.2, merge.data = TRUE)
    if (verbose) message("Merging dataset ", paste(datasets$object2, collapse = " "),
                         " into ", paste(datasets$object1, collapse = " "))

    filtered.anchors <- anchors[
      anchors$dataset1 %in% datasets$object1 & anchors$dataset2 %in% datasets$object2,
    ]
    if (nrow(filtered.anchors) == 0) {
      stop(sprintf("Zero anchors found between datasets %s and %s",
                   paste0(datasets$object1, collapse = ","),
                   paste0(datasets$object2, collapse = ",")))
    }

    nanch.d2 <- length(unique(filtered.anchors$cell2))
    k.use    <- if (k.weight == "max" | k.weight > nanch.d2) nanch.d2 else k.weight

    integrated.matrix <- Seurat:::RunIntegration(
      filtered.anchors      = filtered.anchors,
      normalization.method  = normalization.method,
      reference             = object.1,
      query                 = object.2,
      cellnames.list        = cellnames.list,
      new.assay.name        = new.assay.name,
      features.to.integrate = features.to.integrate,
      features              = features,
      dims                  = dims,
      weight.reduction      = weight.reduction,
      k.weight              = k.use,
      sd.weight             = sd.weight,
      eps                   = 0,
      verbose               = verbose
    )
    integrated.matrix <- cbind(
      integrated.matrix,
      GetAssayData(object.1, layer = "data")[features.to.integrate, ]
    )

    merged.obj[[new.assay.name]] <- CreateAssayObject(data = integrated.matrix)
    DefaultAssay(merged.obj)     <- new.assay.name
    anchorset@object.list[[as.character(ii)]] <- merged.obj
    anchorset@object.list[[merge.pair[[1]]]]  <- NULL
    anchorset@object.list[[merge.pair[[2]]]]  <- NULL
    invisible(CheckGC())
  }

  integrated.data <- GetAssayData(
    object = anchorset@object.list[[as.character(ii)]],
    assay  = new.assay.name,
    layer  = "data"
  )
  integrated.data <- CreateSeuratObject(
    CreateAssayObject(
      data          = integrated.data,
      scale.data    = matrix(),
      var.features  = vector(),
      meta.features = data.frame(row.names = rownames(integrated.data)),
      misc          = NULL
    ),
    assay = new.assay.name
  )
  DefaultAssay(integrated.data)      <- new.assay.name
  VariableFeatures(integrated.data)  <- features
  integrated.data <- SetIntegrationData(integrated.data, "Integration", "anchors", anchors)
  integrated.data <- SetIntegrationData(integrated.data, "Integration", "sample.tree", sample.tree)
  integrated.data[["FindIntegrationAnchors"]] <- slot(anchorset, "command")
  suppressWarnings(integrated.data <- LogSeuratCommand(integrated.data))
  return(integrated.data)
}

#' Integrate batches with STACAS using on-disk loading throughout.
#'
#' Top-level entry point for the OnDisk integration pipeline. Calls
#' \code{FindAnchors.OnDisk} → \code{SampleTree.OnDisk} →
#' \code{IntegrateData.OnDisk} in sequence. Because batches are loaded and
#' discarded one at a time, peak memory usage scales with the largest single
#' batch rather than the sum of all batches.
#'
#' @param object.list      Integer vector of batch indices.
#' @param assay            Character vector of assay names.
#' @param new.assay.name   Name for the integrated assay.
#' @param reference        Integer vector of reference batch indices.
#' @param max.seed.objects Maximum number of auto-selected reference objects.
#' @param min.sample.size  Minimum cells per batch.
#' @param anchor.features  Number of HVGs.
#' @param genesBlockList   Genes to exclude from HVG selection.
#' @param dims             PCA dimensions.
#' @param k.anchor         Neighbors for anchor identification.
#' @param k.score          Neighbors for anchor scoring.
#' @param k.weight         Neighbors for weight computation.
#' @param alpha            STACAS distance reweighting parameter.
#' @param anchor.coverage  STACAS anchor coverage parameter.
#' @param correction.scale STACAS correction scale.
#' @param cell.labels      Metadata column for semi-supervised label guidance.
#' @param barcode.ids      Metadata column for barcode identifiers.
#' @param label.confidence Probability of retaining label-inconsistent anchors.
#' @param scale.data       Logical; scale data before PCA.
#' @param hclust.method    Hierarchical clustering linkage method.
#' @param seed             Random seed.
#' @param verbose          Logical; print progress.
#' @param save_as_seurat   Logical; save outputs as .Rds instead of .h5ad.
#' @param output_file      Path prefix for all output and temporary files.
#' @param ncpus            Parallel workers.
#' @param remove_tmp_files Logical; delete temporary .Rds files after use.
Run.STACAS.OnDisk <- function(object.list = NULL, assay = NULL,
                              new.assay.name = "integrated", reference = NULL,
                              max.seed.objects = 10, min.sample.size = 100,
                              anchor.features = 1000, genesBlockList = "default",
                              dims = 30, k.anchor = 5, k.score = 30, k.weight = 100,
                              alpha = 0.8, anchor.coverage = 0.5, correction.scale = 2,
                              cell.labels = NULL, barcode.ids = NULL,
                              label.confidence = 1, scale.data = FALSE,
                              hclust.method = c("single", "complete", "ward.D2", "average"),
                              seed = 123, verbose = FALSE, save_as_seurat = FALSE,
                              output_file = file.path(project_dir, "Corrected"),
                              ncpus = 10, remove_tmp_files = TRUE) {
  if (length(dims) == 1 & is.numeric(dims)) {
    dims.vec <- seq_len(dims)
  } else if (is.numeric(dims)) {
    dims.vec <- dims
    dims     <- max(dims)
  } else {
    stop("unsupported type for 'dims' parameter")
  }

  semisupervised <- !is.null(cell.labels)

  LogSteps("FindAnchors.OnDisk")
  stacas_anchors <- FindAnchors.OnDisk(
    object.list      = object.list,
    assay            = assay,
    anchor.features  = anchor.features,
    reference        = reference,
    min.sample.size  = min.sample.size,
    max.seed.objects = max.seed.objects,
    genesBlockList   = genesBlockList,
    dims             = dims,
    k.anchor         = k.anchor,
    k.score          = k.score,
    alpha            = alpha,
    anchor.coverage  = anchor.coverage,
    correction.scale = correction.scale,
    cell.labels      = cell.labels,
    barcode.ids      = barcode.ids,
    seed             = seed,
    label.confidence = label.confidence,
    scale.data       = scale.data,
    verbose          = verbose,
    output_file      = output_file,
    ncpus            = ncpus,
    remove_tmp_files = remove_tmp_files
  )

  LogSteps("SampleTree.OnDisk")
  tree <- SampleTree.OnDisk(
    anchorset      = stacas_anchors,
    semisupervised = semisupervised,
    hclust.method  = hclust.method[1],
    plot           = FALSE
  )

  LogSteps("IntegrateData.OnDisk")
  IntegrateData.OnDisk(
    stacas_anchors,
    dims                  = dims,
    sample.tree           = tree,
    new.assay.name        = new.assay.name,
    k.weight              = k.weight,
    semisupervised        = semisupervised,
    features.to.integrate = stacas_anchors@anchor.features,
    output_file           = output_file,
    save_as_seurat        = save_as_seurat
  )
  LogSteps("Done.")
}

#' Orchestrate multi-step OnDisk integration with pairwise reference merging
#' followed by query mapping.
#'
#' Calls \code{PairwiseIntegrateReference.OnDisk} to integrate the reference
#' batches, then \code{MapQueryData.OnDisk} to project the remaining query
#' batches. Writes the integrated reference to \code{output_file}.h5ad (or
#' .Rds) and saves the full anchor set to \code{output_file}_anchors.Rds.
#'
#' @param anchorset           An \code{IntegrationAnchorSet}.
#' @param new.assay.name      Name for the integrated assay.
#' @param features.to.integrate Features to write to the integrated assay.
#' @param dims                PCA dimensions.
#' @param k.weight            Neighbors for weight computation.
#' @param sample.tree         Merge tree; computed if NULL.
#' @param hclust.method       Hierarchical clustering linkage.
#' @param semisupervised      Logical; filter to label-consistent anchors.
#' @param verbose             Logical; print progress.
#' @param output_file         Path prefix for output files.
#' @param save_as_seurat      Logical; save as .Rds instead of .h5ad.
IntegrateData.OnDisk <- function(anchorset, new.assay.name = "integrated",
                                 features.to.integrate = NULL, dims = 30,
                                 k.weight = 100, sample.tree = NULL,
                                 hclust.method = c("single", "complete", "ward.D2", "average"),
                                 semisupervised = TRUE, verbose = TRUE,
                                 output_file = file.path(project_dir, "Corrected_Reference"),
                                 save_as_seurat = FALSE) {
  if (length(dims) == 1 & is.numeric(dims)) {
    dims.vec <- seq_len(dims)
  } else if (is.numeric(dims)) {
    dims.vec <- dims
    dims     <- max(dims)
  } else {
    stop("unsupported type for 'dims' parameter")
  }

  if (is.null(sample.tree)) {
    sample.tree <- SampleTree.OnDisk(
      anchorset      = anchorset,
      semisupervised = semisupervised,
      hclust.method  = hclust.method[1],
      plot           = FALSE
    )
  }

  if (semisupervised & "Retain_ss" %in% colnames(anchorset@anchors)) {
    anchorset@anchors <- anchorset@anchors[anchorset@anchors$Retain_ss == TRUE, ]
  }

  reference.datasets <- slot(anchorset, "reference.objects")
  nobj               <- length(anchorset@object.list)
  features           <- slot(anchorset, "anchor.features")

  if (!is.null(features.to.integrate)) {
    features.to.integrate <- intersect(
      features.to.integrate,
      Reduce(intersect, lapply(anchorset@object.list, function(x) {
        loadQS(x, return_genes = TRUE, return_seurat = FALSE)
      }))
    )
  }

  LogSteps("PairwiseIntegrateReference.OnDisk")
  reference.integrated <- PairwiseIntegrateReference.OnDisk(
    anchorset             = anchorset,
    new.assay.name        = new.assay.name,
    features              = features,
    features.to.integrate = features.to.integrate,
    dims                  = dims.vec,
    k.weight              = k.weight,
    sample.tree           = sample.tree,
    preserve.order        = TRUE,
    verbose               = verbose
  )

  data <- GetAssayData(reference.integrated[[new.assay.name]], layer = "data")
  cell_order <- unlist(lapply(sort(anchorset@reference.objects), function(idx) {
    loadQS(idx, return_seurat = FALSE, return_bcs = TRUE)
  }))
  data                 <- data[, match(cell_order, colnames(data))]
  reference.integrated <- CreateSeuratObject(
    CreateAssayObject(data = data, check.matrix = FALSE)
  )
  VariableFeatures(reference.integrated) <- features

  if (length(reference.datasets) != nobj) {
    LogSteps("MapQueryData.OnDisk")
    MapQueryData.OnDisk(
      anchorset             = anchorset,
      reference             = reference.integrated,
      new.assay.name        = new.assay.name,
      features              = features,
      features.to.integrate = features.to.integrate,
      dims                  = dims.vec,
      k.weight              = k.weight,
      verbose               = verbose,
      output_file           = output_file,
      save_as_seurat        = save_as_seurat
    )
  }

  if (save_as_seurat) {
    saveRDS(reference.integrated, paste0(output_file, ".Rds"))
  } else {
    anndataR::write_h5ad(reference.integrated, paste0(output_file, ".h5ad"),
                         compression = "gzip", mode = "w")
  }
  saveRDS(anchorset, paste0(output_file, "_anchors.Rds"))
}