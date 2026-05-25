"""
Before committing to a single integration strategy, eight methods were benchmarked
on a subset of the atlas to identify which approach best removed
technical batch effects while preserving biological variation. The methods tested: 
scVI, scANVI, Harmony, Scanorama, SysVI, scPoli, and ssscPoli (the latter
two in separate scripts), as well as STACAS and ssSTACAS (also separate scripts). 
ssSTACAS was ultimately selected as the primary method based on benchmark scores.

All Python-based methods are wrapped in the :class:`IntegrationMethods` class, 
which handles data loading, HVG selection, and output saving in a consistent way. 
Each integration method stores its low-dimensional embedding in 
``adata.obsm["X_emb"]`` and saves the result to ``output_dir``.

Typical usage::

    from integration.integration_methods import IntegrationMethods

    im = IntegrationMethods(
        adata_path="results/integration/.../atlas_subset.h5ad",
        batch_key="batch_id",
        label_key="harmonized_cell_type_cleaned",
        n_top_genes=500,
        models_path="results/integration/models/",
        output_dir="results/integration/benchmark/",
    )
    im.convert_ensembl_to_symbol("data/00_other/genes.gtf")
    im.remove_blacklist_genes("integration/black_listed_genes/")
    im.subset_hvg(batch_key="batch_id")
    im.scvi()
"""

import glob
import os

import numpy as np
import pandas as pd
import scanpy as sc
import scanpy.external as sce
import scanorama
import scvi
from scvi.external import SysVI

from scripts.utils.utils import parse_gtf


class IntegrationMethods:
    """Benchmark wrapper for single-cell integration methods.

    Loads an AnnData object, exposes preprocessing utilities (Ensembl →
    symbol conversion, blacklist gene removal, HVG selection), and provides
    one method per integration algorithm. All methods store their embedding
    in ``adata.obsm["X_emb"]`` and save the result via :meth:`save_adata`.

    Parameters
    ----------
    adata_path : str
        Path to the input h5ad file (typically the HVG-subset atlas or a
        stratified subset for benchmarking).
    batch_key : str
        ``adata.obs`` column identifying the batch variable for integration.
    label_key : str
        ``adata.obs`` column with cell type labels, used by semi-supervised
        methods (scANVI).
    n_top_genes : int
        Number of highly variable genes to select in :meth:`subset_hvg`.
    models_path : str
        Directory where trained model weights are saved/loaded.
    output_dir : str
        Directory where integrated h5ad files are written.
    """

    def __init__(self, adata_path, batch_key, label_key, n_top_genes, models_path, output_dir):
        self.adata_path  = adata_path
        self.batch_key   = batch_key
        self.label_key   = label_key
        self.n_top_genes = n_top_genes
        self.models_path = models_path
        self.output_dir  = output_dir
        self.fname_model = os.path.basename(adata_path)

        self.adata = sc.read_h5ad(adata_path)

        # Fix random seeds for reproducibility across all methods.
        self.max_epochs    = 200
        self.early_stopping = True
        self.seed          = 0
        scvi.settings.seed = self.seed
        np.random.seed(self.seed)

    def save_adata(self, adata, suffix):
        """Write an AnnData object to ``output_dir`` with a standardised filename.

        If the HVG count is not yet encoded in the filename, it is appended
        (e.g. ``atlas_hvg500_scVI.h5ad``). Also updates ``self.fname_model``
        so subsequent model save/load paths are consistent.

        Parameters
        ----------
        adata : anndata.AnnData
            Object to save.
        suffix : str
            Method-specific suffix appended to the filename
            (e.g. ``"_scVI"``, ``"_Harmonypy"``).
        """
        base = os.path.basename(self.adata_path).replace(".h5ad", "")
        if f"_hvg{self.n_top_genes}" not in self.adata_path:
            out_fname        = f"{base}_hvg{self.n_top_genes}{suffix}.h5ad"
            self.fname_model = f"{base}_hvg{self.n_top_genes}.h5ad"
        else:
            out_fname = f"{base}{suffix}.h5ad"

        os.makedirs(self.output_dir, exist_ok=True)
        adata.write_h5ad(os.path.join(self.output_dir, out_fname))

    def convert_ensembl_to_symbol(self, valid_genes_file_path):
        """Map Ensembl gene IDs in ``adata.var_names`` to gene symbols.

        Parses a GTF file to build an ID → symbol mapping and stores the
        result in ``adata.var["gene_name"]``. Required before
        :meth:`remove_blacklist_genes`, which filters by symbol.

        Parameters
        ----------
        valid_genes_file_path : str
            Path to the GTF or GTF.gz annotation file
            (e.g. ``refdata-gex-GRCh38-2020-A/genes/genes.gtf``).
        """
        adata = self.adata.copy()
        valid_gene_ids = parse_gtf(valid_genes_file_path)
        valid_gene_ids["gene_name_clean"] = valid_gene_ids["gene_name"].str.split(".").str[0]

        adata.var_names = adata.var_names.astype(str)
        valid_gene_ids["gene_id"] = valid_gene_ids["gene_id"].astype(str)
        mapping = (
            valid_gene_ids
            .drop_duplicates(subset="gene_id", keep="first")
            .set_index("gene_id")["gene_name_clean"]
        )
        adata.var["gene_name"] = adata.var_names.map(mapping)
        self.adata = adata.copy()
        return adata.copy()

    def remove_blacklist_genes(self, blacklist_genes_dpath):
        """Remove blacklisted genes from the atlas before HVG selection.

        Reads all ``*.txt`` files from ``blacklist_genes_dpath`` (one gene
        symbol per line) and removes any matching genes from ``adata``. The
        blacklist covers gene categories that are technically informative but
        biologically uninformative for integration: mitochondrial, ribosomal,
        pseudogenes, immunoglobulin, TCR, and non-coding RNA genes. Removing
        these prevents them from dominating HVG selection and driving spurious
        batch structure.

        Requires :meth:`convert_ensembl_to_symbol` to have been called first
        so that ``adata.var["gene_name"]`` is populated.

        Parameters
        ----------
        blacklist_genes_dpath : str
            Directory containing the blacklist ``.txt`` files
            (e.g. ``integration/black_listed_genes/``).
        """
        adata = self.adata.copy()
        gene_sets = {
            os.path.basename(f).replace(".txt", ""): pd.read_csv(f, sep="\t", header=None)[0].astype(str).tolist()
            for f in glob.glob(f"{blacklist_genes_dpath}/*.txt")
        }
        blacklist = set().union(*gene_sets.values())

        # Temporarily set var_names to gene symbols for filtering, then restore
        # Ensembl IDs so downstream tools that expect ENSG identifiers still work.
        adata.var["gene_id_stripped"] = adata.var_names.astype(str)
        adata.var_names = adata.var["gene_name"].astype(str)

        adata_clean = adata[:, ~adata.var_names.isin(blacklist)].copy()
        adata_clean.var_names = adata_clean.var["gene_id_stripped"].astype(str)
        adata_clean.var_names_make_unique()
        self.adata = adata_clean.copy()

    def subset_hvg(self, batch_key):
        """Normalise, select HVGs, run PCA, and save the pre-integration object.

        Uses the ``seurat`` HVG flavour (log-normalised counts), which is
        appropriate for benchmarking methods that expect log-normalised input.
        Methods that require raw counts (scVI, scANVI) access ``adata.layers["counts"]``.

        Parameters
        ----------
        batch_key : str
            ``adata.obs`` column used for per-batch HVG selection.
        """
        adata = self.adata.copy()

        if "counts" in adata.layers:
            adata.X = adata.layers["counts"].copy()
        adata.layers["counts"] = adata.X.copy()

        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
        adata.layers["log_normalized"] = adata.X.copy()

        sc.pp.highly_variable_genes(
            adata,
            n_top_genes=self.n_top_genes,
            subset=True,
            flavor="seurat",
            batch_key=batch_key,
        )
        print(f"HVG subset: {adata.shape}")

        sc.tl.pca(adata, n_comps=50)

        adata.obs = adata.obs.astype(str)
        self.save_adata(adata, "_unintegrated")
        self.save_adata(adata, "")
        self.adata = adata.copy()

    def scvi(self, n_workers=32):
        """Run scVI integration and save the latent embedding.

        scVI (single-cell Variational Inference) learns a low-dimensional
        latent space that removes batch effects via a variational autoencoder
        conditioned on the batch key. Operates on raw counts
        (``adata.layers["counts"]``). If a trained model already exists at
        ``models_path``, it is loaded rather than retrained.

        Parameters
        ----------
        n_workers : int
            Number of data loader workers for GPU training.
        """
        adata = self.adata.copy()
        model_path = os.path.join(
            self.models_path, self.fname_model.replace(".h5ad", "_scVI_model"), "model.pt"
        )
        scvi.settings.dl_num_workers = n_workers
        scvi.model.SCVI.setup_anndata(adata, layer="counts", batch_key=self.batch_key)

        if os.path.exists(model_path):
            model = scvi.model.SCVI.load(model_path, adata)
        else:
            model = scvi.model.SCVI(adata, n_layers=2, n_latent=30, gene_likelihood="nb")
            model.train()
            model.save(model_path, overwrite=True)

        adata.obsm["X_emb"] = model.get_latent_representation()
        self.save_adata(adata, "_scVI")

    def scanvi(self, n_workers=32):
        """Run scANVI semi-supervised integration and save the latent embedding.

        scANVI extends scVI by incorporating cell type labels as supervision
        during training. The scVI model is trained first (or loaded if cached),
        then used to initialise scANVI. Cells without a label are assigned
        the ``"Unknown"`` category so they contribute to the unsupervised
        reconstruction loss without influencing the classification objective.

        Parameters
        ----------
        n_workers : int
            Number of data loader workers for GPU training.
        """
        adata = self.adata.copy()
        model_path_scVI  = os.path.join(self.models_path, self.fname_model.replace(".h5ad", "_scVI_model"),  "model.pt")
        model_path_scANVI = os.path.join(self.models_path, self.fname_model.replace(".h5ad", "_scANVI_model"), "model.pt")

        adata.obs[self.label_key] = (
            adata.obs[self.label_key]
            .astype("category")
            .cat.add_categories(["Unknown"])
            .fillna("Unknown")
        )

        scvi.settings.dl_num_workers = n_workers

        if os.path.exists(model_path_scVI):
            model = scvi.model.SCVI.load(model_path_scVI, adata)
        else:
            scvi.model.SCVI.setup_anndata(adata, layer="counts", batch_key=self.batch_key)
            model = scvi.model.SCVI(adata, n_layers=2, n_latent=30, gene_likelihood="nb")
            model.train()

        scanvi_model = scvi.model.SCANVI.from_scvi_model(
            model, labels_key=self.label_key, unlabeled_category="Unknown"
        )
        scanvi_model.train()

        adata.obsm["X_emb"] = scanvi_model.get_latent_representation()

        # Remove unused categories — required for scib graph connectivity metric.
        adata.obs[self.label_key] = (
            adata.obs[self.label_key].astype("category").cat.remove_unused_categories()
        )
        self.save_adata(adata, "_scANVI")

    def harmonypy(self, scale=True):
        """Run Harmony integration on the PCA embedding.

        Harmony works by iteratively adjusting principal components to remove
        batch-specific shifts. Scaling before PCA improves performance when
        batches differ in total counts or gene detection rates. The corrected
        embedding is stored in ``adata.obsm["X_pca_harmony"]``.

        Parameters
        ----------
        scale : bool
            Whether to scale gene expression before recomputing PCA.
        """
        adata = self.adata.copy()
        if scale:
            sc.pp.scale(adata)
            sc.tl.pca(adata, n_comps=50)

        sce.pp.harmony_integrate(
            adata=adata, key=self.batch_key,
            basis="X_pca", adjusted_basis="X_pca_harmony",
        )
        self.save_adata(adata, "_Harmonypy")

    def scanorama(self, scale=True):
        """Run Scanorama integration and store the corrected embedding.

        Scanorama finds mutual nearest neighbours across batches in PCA space
        and uses them to estimate and correct batch-specific rotations and
        translations. Each batch is processed separately then merged into a
        single corrected embedding stored in ``adata.obsm["X_emb"]``.

        Parameters
        ----------
        scale : bool
            Whether to scale gene expression before recomputing PCA.
        """
        adata = self.adata.copy()
        if scale:
            sc.pp.scale(adata)
            sc.tl.pca(adata, n_comps=50)

        batches    = adata.obs[self.batch_key].unique()
        adata_list = [adata[adata.obs[self.batch_key] == b].copy() for b in batches]
        corrected  = scanorama.correct_scanpy(adata_list, return_dimred=True, verbose=True)
        adata.obsm["X_emb"] = np.concatenate([ad.obsm["X_scanorama"] for ad in corrected])
        self.save_adata(adata, "_Scanorama")

    def sysvi(self):
        """Run SysVI integration and store the latent embedding.

        SysVI (Systematic Variational Integration) is a VAE-based method
        designed to handle strong batch effects by explicitly modelling
        system-level variation as a latent variable separate from biological
        variation.
        """
        adata = self.adata.copy()
        SysVI.setup_anndata(adata, self.batch_key)
        model = SysVI(adata=adata)
        model.train()
        adata.obsm["X_emb"] = model.get_latent_representation(adata=adata)
        self.save_adata(adata, "_sysVI")

    def create_test_data(self, keep_batches=None, n_cells=1500):
        """Create a small multi-batch test dataset for rapid pipeline checks.

        Subsets to a few representative batches, samples up to ``n_cells``
        per batch, normalises, and writes the result alongside the input file.

        Parameters
        ----------
        keep_batches : list of str or None
            Batch IDs to retain. Defaults to three diverse batches spanning
            different studies and tissue types.
        n_cells : int
            Maximum cells sampled per batch.
        """
        np.random.seed(0)
        adata = self.adata.copy()

        if "log_normalized" not in adata.layers:
            adata.layers["counts"] = adata.X.copy()

        if not keep_batches:
            keep_batches = ["Massier_2023_batch_split1", "MacDougald_unpubl", "Emont_2022_batch_split2"]

        adata = adata[adata.obs["batch_id"].isin(keep_batches)].copy()
        sampled_obs = (
            adata.obs
            .groupby("batch_id", group_keys=False)
            .apply(lambda x: x.sample(min(len(x), n_cells)))
        )
        adata = adata[sampled_obs.index, :].copy()

        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
        adata.layers["log_normalized"] = adata.X.copy()
        adata.obs = adata.obs.astype(str)
        del adata.uns["log1p"]

        out_fname = self.adata_path.replace(
            ".h5ad", f"_test_{len(keep_batches)}batches_x_{n_cells}cells.h5ad"
        )
        adata.write_h5ad(out_fname)

    def stratify_and_sample_adata_batchwise(self, n_cells, min_cells_per_stratum=1, random_state=None):
        """Sample cells from each batch while preserving cell type proportions.

        Performs proportional stratified sampling within each batch so that
        rare cell types are represented even after subsampling. The total
        number of cells allocated to each batch is proportional to its size
        in the full dataset.

        Used to create the benchmark subset that preserves the
        biological composition of the full atlas.

        Parameters
        ----------
        n_cells : int
            Total number of cells to sample across all batches.
        min_cells_per_stratum : int
            Minimum cells sampled per (batch, cell type) stratum. Ensures
            rare cell types are not dropped entirely.
        random_state : int or None
            Seed for the random number generator.

        Returns
        -------
        anndata.AnnData
            Subsampled AnnData object.
        """
        adata = self.adata.copy()

        if n_cells >= len(adata):
            print(f"Requested {n_cells} cells but dataset has {len(adata)}. Returning full dataset.")
            return adata.copy()

        rng             = np.random.default_rng(random_state)
        sampled_indices = []

        for b in adata.obs[self.batch_key].unique():
            batch_mask  = adata.obs[self.batch_key] == b
            adata_batch = adata[batch_mask]
            batch_size  = int(np.round(n_cells * batch_mask.sum() / len(adata)))

            ct_counts     = adata_batch.obs[self.label_key].value_counts()
            ideal_n       = (ct_counts / len(adata_batch) * batch_size).astype(float)
            n_to_sample   = np.floor(ideal_n).astype(int)

            n_to_sample = np.maximum(n_to_sample, min_cells_per_stratum)
            n_to_sample = np.minimum(n_to_sample, ct_counts)

            remainder = batch_size - n_to_sample.sum()
            if remainder > 0:
                residuals = ideal_n - n_to_sample
                for idx in residuals.nlargest(remainder).index:
                    if n_to_sample[idx] < ct_counts[idx]:
                        n_to_sample[idx] += 1

            for ct, n in n_to_sample.items():
                ct_mask    = adata_batch.obs[self.label_key] == ct
                ct_indices = np.where(batch_mask)[0][ct_mask.values]
                if len(ct_indices) <= n:
                    sampled_indices.extend(ct_indices)
                else:
                    sampled_indices.extend(rng.choice(ct_indices, n, replace=False))

        return adata[sampled_indices].copy()
