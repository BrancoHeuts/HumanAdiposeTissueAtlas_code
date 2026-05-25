"""
Batch analysis diagnostic figures for the Human Adipose Cell Atlas.

Called by :class:`batch_analysis.principal_component_regression_analysis.BatchAnalysis`
to produce three types of figures:

1. **PCR strip/violin plot** (:func:`save_figures_pcr`) — for each covariate,
   the observed PCR score (diamond) is overlaid on the null distribution from
   permuted labels (violin). Significance stars and z-scores are annotated
   directly on the plot. Covariates are sorted by observed PCR score descending.

2. **PCA scatter** (:func:`save_figures_pca`) — single-cell or pseudobulk PCA
   coloured by the covariate under test. Pseudobulk PCA aggregates counts per
   sample (or per sample × covariate) to reveal study- and donor-level
   structure that is diluted in single-cell embeddings.

3. **Cramér's V heatmap** (:func:`save_cramer_V_heatmap`) — pairwise
   collinearity matrix across all tested covariates. High values indicate
   confounded covariates that should not both be used as independent batch keys.

All figures use a consistent blue colour palette matching the atlas style.
"""

import os

import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
import seaborn as sns
from matplotlib.lines import Line2D

import scripts.visualization.visualization_utils as vu


def save_figures_pca(adata, covariate, pseudobulk=False, combined_key=False):
    """Save a PCA scatter coloured by one batch covariate.

    Generates either a single-cell PCA (PC1/2 and PC3/4) or a pseudobulk PCA
    (PC1/2 only, larger point size) depending on ``pseudobulk``. The filename
    encodes whether a combined sample × covariate key was used for pseudobulk
    aggregation, so figures from both grouping strategies are kept alongside
    each other without overwriting.

    Parameters
    ----------
    adata : anndata.AnnData
        Object with ``X_pca`` already computed.
    covariate : str
        ``adata.obs`` column used as the colour variable.
    pseudobulk : bool
        If ``True``, plot pseudobulk PCA (PC1/2 only, large points).
        If ``False``, plot single-cell PCA (PC1/2 and PC3/4).
    combined_key : bool
        If ``True``, prepend ``"combined_sample-key_and_"`` to the filename to
        distinguish figures generated with a sample × covariate grouping key.
    """
    key_str = "combined_sample-key_and_" if combined_key else ""

    if pseudobulk:
        sc.pl.pca_variance_ratio(adata, show=False, log=True, save=f".{vu.figure_format}")
        sc.pl.pca(
            adata,
            color=[covariate],
            dimensions=[(0, 1)],
            frameon=True,
            size=300,
            ncols=1,
            hspace=1,
            show=False,
            save=f"_pseudobulk_{key_str}{covariate}.{vu.figure_format}",
            title=[f"{covariate} PC1 vs PC2"],
        )
    else:
        sc.pl.pca(
            adata,
            color=[covariate],
            dimensions=[(0, 1), (2, 3)],
            ncols=1,
            size=3,
            hspace=1,
            show=False,
            save=f"_{covariate}.{vu.figure_format}",
            title=[f"{covariate} PC1 vs PC2", f"{covariate} PC3 vs PC4"],
        )


def save_figures_pcr(pcr_scores=None, output_dname=None, figure_format=vu.figure_format):
    """Save the PCR batch analysis strip/violin plot.

    For each covariate, draws the permutation null distribution as a violin
    (light blue) and the observed PCR score as a navy diamond. A dashed
    vertical line marks the permutation mean. Significance stars (``*`` for
    z > 1.5, ``**`` for z > 3) and z-scores are annotated to the right of
    each row.

    Covariates are sorted by observed PCR score descending so the strongest
    batch effects appear at the top.

    Parameters
    ----------
    pcr_scores : pandas.DataFrame
        Output of
        :meth:`batch_analysis.principal_component_regression_analysis.BatchAnalysis.save_pcr_results`,
        containing columns ``covariate``, ``permuted``, ``pcr``, ``z_score``.
    output_dname : str
        Directory where the figure is saved. Created if absent.
    figure_format : str
        File format for the saved figure (default: ``vu.figure_format``).
    """
    base_blue   = "#CFE2F3"
    dark_blue   = "#6FA8DC"
    accent_navy = "#3D85C6"

    obs_order = (
        pcr_scores[pcr_scores["permuted"] == False]
        .sort_values("pcr", ascending=False)["covariate"]
        .unique()
        .tolist()
    )
    pcr_scores["covariate"] = pd.Categorical(pcr_scores["covariate"], categories=obs_order, ordered=True)
    pcr_scores = pcr_scores.sort_values("covariate")

    def _fmt(x, prefix="", n_digits=3):
        if pd.isna(x):
            return ""
        if x < 10 ** (-n_digits):
            return f"{prefix}{x:.2e}"
        return f"{prefix}{x:.{n_digits}f}"

    summary_info = pcr_scores[pcr_scores["permuted"] == False].copy()
    summary_info["signif_star"] = summary_info["z_score"].apply(
        lambda x: "**" if x > 3 else "*" if x > 1.5 else ""
    )
    summary_info["z_str"] = summary_info["z_score"].apply(lambda x: _fmt(x, prefix="z=", n_digits=2))

    fig, ax = plt.subplots(figsize=(10, 6), facecolor="white")
    sns.set_style("white")
    ax.grid(axis="x", linestyle="--", alpha=0.4, color="#CCCCCC", zorder=0)

    sns.violinplot(
        data=pcr_scores[pcr_scores["permuted"] == True],
        x="pcr", y="covariate",
        color=base_blue,
        inner=None, linewidth=1.0, density_norm="width",
        ax=ax, zorder=1,
    )
    sns.stripplot(
        data=pcr_scores[pcr_scores["permuted"] == False],
        x="pcr", y="covariate",
        color=accent_navy, marker="D", size=7, jitter=False,
        label="Observed Score", ax=ax, zorder=3,
    )

    xlim    = ax.get_xlim()
    x_range = xlim[1] - xlim[0]
    x_text  = xlim[1] + x_range * 0.03

    for i, cov in enumerate(obs_order):
        perm_subset = pcr_scores[(pcr_scores["covariate"] == cov) & (pcr_scores["permuted"] == True)]
        if not perm_subset.empty:
            ax.vlines(x=perm_subset["pcr"].mean(), ymin=i - 0.25, ymax=i + 0.25,
                      colors=dark_blue, linestyles="dashed", alpha=0.8, linewidth=1.5, zorder=2)

        row = summary_info[summary_info["covariate"] == cov].iloc[0]
        ax.text(x=x_text, y=i, s=f"{row['signif_star']} ({row['z_str']})",
                color="#333333", va="center", fontsize=10, fontweight="bold")

    ax.set_title("Principal Component Regression (PCR) of Covariates", weight="bold", fontsize=14, pad=15)
    ax.set_xlabel("Variance Explained (PCR Score)", fontsize=11, weight="bold")
    ax.set_ylabel("Covariate", fontsize=11, weight="bold")
    ax.tick_params(axis="both", labelsize=10)

    legend_elements = [
        Line2D([0], [0], marker="D", color="w", label="Observed Score",
               markerfacecolor=accent_navy, markersize=8),
        Line2D([0], [0], color=dark_blue, linestyle="--", label="Permutation Mean", linewidth=1.5),
    ]
    ax.legend(handles=legend_elements, loc="lower right", frameon=False, fontsize=10)

    sns.despine()
    plt.tight_layout()

    if not os.path.exists(output_dname):
        os.makedirs(output_dname)
    save_path = os.path.join(output_dname, f"pcr_batch_analysis_violin.{figure_format}")
    plt.savefig(save_path, bbox_inches="tight", dpi=300)
    print(f"Figure saved to: {save_path}")
    plt.close()


def save_cramer_V_heatmap(cramers_v_matrix, output_dname, figure_format=vu.figure_format):
    """Save the pairwise Cramér's V collinearity heatmap.

    Visualises the symmetric Cramér's V matrix computed by
    :meth:`batch_analysis.principal_component_regression_analysis.BatchAnalysis.determine_covariate_colinearity`.
    Values range from 0 (no association) to 1 (perfect association). Diagonal
    entries are always 1.0. A custom blue gradient highlights the degree of
    collinearity: light grey for independent covariates, deep navy for
    perfectly confounded pairs.

    Parameters
    ----------
    cramers_v_matrix : pandas.DataFrame
        Square DataFrame with covariate names as both index and columns.
    output_dname : str
        Directory where the figure is saved. Created if absent.
    figure_format : str
        File format for the saved figure (default: ``vu.figure_format``).
    """
    custom_cmap = sns.blend_palette(
        ["#F8F9F9", "#CFE2F3", "#3D85C6", "#0B243B"], as_cmap=True
    )

    plt.figure(figsize=(10, 8), facecolor="white")
    sns.heatmap(
        cramers_v_matrix.astype(float),
        annot=True, fmt=".2f",
        cmap=custom_cmap,
        square=True, vmin=0, vmax=1,
        cbar_kws={"shrink": 0.7, "label": "Association Strength (Cramér's V)", "drawedges": False},
        linewidths=1.0, linecolor="white",
        annot_kws={"size": 9, "weight": "bold"},
    )

    plt.title("Metadata Covariate Collinearity", fontsize=14, weight="bold", pad=20)
    plt.xticks(rotation=45, ha="right", fontsize=10, weight="bold")
    plt.yticks(rotation=0, fontsize=10, weight="bold")
    sns.despine(left=True, bottom=True, top=True, right=True)
    plt.tight_layout()

    if not os.path.exists(output_dname):
        os.makedirs(output_dname)
    save_path = os.path.join(output_dname, f"covariate_collinearity_heatmap.{figure_format}")
    plt.savefig(save_path, bbox_inches="tight", dpi=300)
    print(f"Heatmap saved to: {save_path}")
    plt.close()
