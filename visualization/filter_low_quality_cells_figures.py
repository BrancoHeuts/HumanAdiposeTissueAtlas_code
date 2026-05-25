"""
QC diagnostic figures for the cell filtering step.

Called by :class:`preprocessing.filter_low_quality_cells.CellFilter` at three
points during :meth:`~preprocessing.filter_low_quality_cells.CellFilter.filter_cells`:

1. ``filtered="unfiltered"`` — violin and scatter plots of raw QC metrics before
   any cell removal, used to set thresholds visually.
2. ``filtered="filtered"`` — the same plots after threshold-based filtering, plus
   the log(UMI) vs log(gene) regression scatter with outliers highlighted.
3. ``filtered=None, output_path=<dir>`` — final call that moves the accumulated
   ``./figures/`` directory into the hash-addressed output directory.

All figures are written to scanpy's default ``./figures/`` directory via
``sc.pl.*`` and then relocated at the final call. SVG format is used throughout
for lossless scaling in manuscripts.
"""

import matplotlib.pyplot as plt
import scanpy as sc
import seaborn as sns
from shutil import move

import scripts.visualization.visualization_utils as vu


def save_figures(adata, filtered="", output_path=None, predictions=None):
    """Generate and save QC metric plots for one filtering stage.

    Parameters
    ----------
    adata : anndata.AnnData
        AnnData object at the current filtering stage. Must have QC metrics
        in ``adata.obs`` (computed by :func:`scanpy.pp.calculate_qc_metrics`).
    filtered : str or None
        Stage label appended to filenames. Pass ``"unfiltered"`` before
        filtering, ``"filtered"`` after threshold cuts (triggers the regression
        scatter), and ``None`` for the final move-only call.
    output_path : str or None
        Destination directory for the ``./figures/`` folder. Only used when
        ``filtered is None``.
    predictions : array-like or None
        Predicted log(gene) values from the log(UMI) linear regression, used
        to draw the model line on the regression scatter. Required when
        ``filtered="filtered"``.
    """
    if filtered is None and output_path:
        move("./figures", output_path)
        return

    if filtered is not None:
        sc.pl.violin(adata, "total_counts",   show=False, save=f"_total_counts_violin_{filtered}.{vu.figure_format}")
        sc.pl.violin(adata, "pct_counts_mt",  show=False, save=f"_pct_counts_mt_violin_{filtered}.{vu.figure_format}")
        sc.pl.violin(adata, "pct_counts_ribo", show=False, save=f"_pct_counts_ribo_violin_{filtered}.{vu.figure_format}")
        sc.pl.violin(adata, "pct_counts_hb",  show=False, save=f"_pct_counts_hb_violin_{filtered}.{vu.figure_format}")

        sc.pl.scatter(adata, "total_counts", "n_genes_by_counts", color="pct_counts_mt",
                      show=False, save=f"_total_counts_vs_n_genes_mt_{filtered}.{vu.figure_format}")
        sc.pl.scatter(adata, "total_counts", "n_genes_by_counts", color="pct_counts_ribo",
                      show=False, save=f"_total_counts_vs_n_genes_ribo_{filtered}.{vu.figure_format}")
        sc.pl.scatter(adata, "total_counts", "n_genes_by_counts", color="pct_counts_hb",
                      show=False, save=f"_total_counts_vs_n_genes_hb_{filtered}.{vu.figure_format}")

        p1 = sns.displot(adata.obs["total_counts"], bins=100, kde=False)
        p1.savefig(
            fname=f"./figures/displot_total_counts_distribution_{filtered}.{vu.figure_format}",
            format=vu.figure_format,
        )
        plt.close()

        if filtered == "filtered":
            # Scatter of log(UMI) vs log(gene) with outliers highlighted in red
            # and the linear model overlaid in green. Cells deviating strongly
            # from the regression line are flagged as count-vs-gene outliers.
            log_umis  = adata.obs["log1p_total_counts"]
            log_genes = adata.obs["log1p_n_genes_by_counts"]
            outliers  = adata.obs["count_against_genes_outlier"]

            plt.figure(figsize=(10, 6))
            plt.scatter(log_umis[~outliers], log_genes[~outliers], label="Inliers",  alpha=0.5)
            plt.scatter(log_umis[outliers],  log_genes[outliers],  label="Outliers", alpha=0.5, color="red")
            plt.plot(log_umis, predictions, color="green", label="Linear Model")
            plt.xlabel("Log of UMIs")
            plt.ylabel("Log of Genes")
            plt.legend()
            plt.title("Log of UMIs vs Log of Genes with Outliers Highlighted")
            plt.savefig(
                f"./figures/scatter_linear_regression_log_umis_vs_log_genes_with_outliers.{vu.figure_format}",
                format=vu.figure_format,
            )
            plt.close()

            sc.pl.highest_expr_genes(adata, show=False, save=f"_highest_expr_genes.{vu.figure_format}")
