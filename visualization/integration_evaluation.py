"""
UMAP figure helper for integration evaluation.
"""

import scanpy as sc

import scripts.visualization.visualization_utils as vu


def save_umap(adata, covariates, fname):
    """Save a UMAP embedding coloured by one or more covariates.

    Parameters
    ----------
    adata : anndata.AnnData
        Object with UMAP embedding computed (``X_umap`` in ``obsm``).
    covariates : list of str
        ``adata.obs`` columns to use as colour variables.
    fname : str
        Label appended to the output filename:
        ``umap_embedding_{fname}.{figure_format}``.
    """
    sc.pl.umap(
        adata,
        color=covariates,
        frameon=False,
        ncols=1,
        show=True,
        save=f"_embedding_{fname}.{vu.figure_format}",
    )
