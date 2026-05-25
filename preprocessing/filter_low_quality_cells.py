"""
Cells are removed based on three complementary strategies:

1. **Hard thresholds** — fixed upper bounds on mitochondrial, ribosomal, and
   haemoglobin gene expression percentages (``mt_cutoff``, ``ribo_cutoff``,
   ``hb_cutoff``). Thresholds are chosen per study/batch based on prior
   knowledge and visual inspection of QC plots.

2. **MAD-based adaptive thresholds** (optional) — cells that deviate more than
   ``mad_cutoff`` median absolute deviations from the median of
   ``log1p_total_counts``, ``log1p_n_genes_by_counts``, or
   ``pct_counts_in_top_20_genes``. Activated when ``filter_mad=True``.

3. **Count-vs-gene regression outliers** — cells whose log(UMI) vs log(gene)
   relationship deviates significantly from the population trend, flagged via
   z-scored residuals of a linear regression (``count_vs_genes_outlier_cutoff``).

Before cell-level filtering, genes not present in a curated annotation file
(typically the 10x Genomics GRCh38-2020-A reference) are removed to exclude
non-human or deprecated Ensembl entries.

Output files are written to a hash-addressed directory so every unique
parameter combination produces its own isolated output (see
:mod:`utils.utils` for the hash-registry system).

Typical usage::

    from preprocessing.filter_low_quality_cells import CellFilter

    cf = CellFilter(adata, results_path="results/", input_fname="sample.h5ad")
    cf.gene_type_filtering(valid_gene_ids=gtf_df, gene_type_file="genes.gtf")
    filtered_adata = cf.filter_cells(mt_cutoff=20, filter_mad=True)
"""

import hashlib
import json
import os
from pathlib import Path
from shutil import rmtree

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import median_abs_deviation, zscore
from sklearn.linear_model import LinearRegression

from scripts.utils.utils import parse_gtf
from scripts.visualization.filter_low_quality_cells_figures import save_figures


class CellFilter:
    """QC filtering pipeline for a single AnnData sample.

    Stores all filtering parameters in ``self.parameters``, which is
    MD5-hashed at save time to produce a unique output directory name. All
    parameter values are also written into ``adata.uns`` so every output file
    carries its own provenance.

    Parameters
    ----------
    adata_obj : anndata.AnnData
        Input AnnData object, typically after ambient RNA correction (decontX)
        and doublet scoring.
    results_path : str
        Root directory under which
        ``preprocessing/filtered_low_quality_cells/`` is created.
    input_fname : str
        Original filename of the input h5ad (used to derive output filenames
        and stored in parameters for traceability).
    """

    def __init__(self, adata_obj, results_path, input_fname):
        self.adata = adata_obj
        self.results_path = results_path
        self.input_fname = input_fname
        self.parameters = {
            "processing_gene_type_file": "",
            "processing_pct_invalid_gene_type": 0,
            "processing_min_genes": 0,
            "processing_min_cells": 0,
            "processing_filter_mad": False,
            "processing_mad_cutoff": 0,
            "processing_mt_cutoff": 0,
            "processing_ribo_cutoff": 0,
            "processing_hb_cutoff": 0,
            "processing_count_vs_genes_outlier_cutoff": 0,
            "processing_input_fname": self.input_fname,
            "processing_unfiltered_count": self.adata.n_obs,
            "processing_genes_removed": "",
            "processing_filtering_hash": "",
        }

    def gene_type_filtering(self, valid_gene_ids, gene_type_file):
        """Remove genes not present in a curated Ensembl annotation.

        Strips Ensembl version suffixes (``ENSG00000123456.5`` →
        ``ENSG00000123456``) before matching so the dataset can be filtered
        against any GTF version regardless of whether version numbers were
        appended during alignment.

        Parameters
        ----------
        valid_gene_ids : pandas.DataFrame
            DataFrame with a ``gene_id`` column listing accepted Ensembl IDs,
            typically produced by :func:`utils.utils.parse_gtf`.
        gene_type_file : str
            Path to the GTF/annotation file (stored in parameters for
            traceability only — parsing must be done before calling this
            method).

        Raises
        ------
        KeyError
            If ``adata.var["gene_ids"]`` does not contain Ensembl IDs
            (``ENSG`` prefix absent).
        Exception
            If ≥80 % of genes are absent from ``valid_gene_ids``, which
            suggests a genome reference mismatch.
        """
        valid_gene_id_set = set(valid_gene_ids["gene_id"])

        if not str(self.adata.var["gene_ids"].iloc[0]).startswith("ENSG"):
            raise KeyError(
                "No Ensembl ID detected. Check if ENSG is present in this dataset."
            )

        self.adata.var["gene_id_stripped"] = (
            self.adata.var["gene_ids"].str.split(".").str[0]
        )
        genes_to_remove = self.adata.var[
            ~self.adata.var["gene_id_stripped"].isin(valid_gene_id_set)
        ]
        print(f"Removed genes: {genes_to_remove.shape[0]}")

        percent_invalid = genes_to_remove.shape[0] / self.adata.shape[1] * 100
        if percent_invalid >= 80:
            raise Exception(
                f"≥80 % of genes are absent from the annotation file — "
                "possible genome reference mismatch."
            )

        self.parameters["processing_gene_type_file"] = gene_type_file
        self.parameters["processing_pct_invalid_gene_type"] = percent_invalid

        self.adata = self.adata[
            :, self.adata.var["gene_id_stripped"].isin(valid_gene_id_set)
        ].copy()
        self.adata.var.drop(columns="gene_id_stripped", inplace=True)

    def calc_mad(self, metric: str, nmads: int):
        """Flag cells that deviate more than ``nmads`` MADs from the median.

        Uses median absolute deviation (MAD) rather than standard deviation
        because MAD is robust to the extreme-value skew typical in count-based
        QC metrics.

        Parameters
        ----------
        metric : str
            Column in ``adata.obs`` to evaluate (e.g. ``"log1p_total_counts"``).
        nmads : int
            Number of MADs beyond which a cell is considered an outlier.

        Returns
        -------
        pandas.Series of bool
            Boolean mask; ``True`` = outlier.
        """
        M = self.adata.obs[metric]
        outlier = (M < np.median(M) - nmads * median_abs_deviation(M)) | (
            np.median(M) + nmads * median_abs_deviation(M) < M
        )
        return outlier

    def flag_outlier(self, obs_column, description, filter_mad):
        """Compute MAD and threshold outlier flags and store counts in parameters.

        Adds boolean columns to ``adata.obs`` and records how many cells were
        flagged in ``self.parameters``. Actual removal happens later in
        :meth:`filter_cells` so that all flags are visible together in QC plots.

        Parameters
        ----------
        obs_column : str
            Base name used to construct the ``adata.obs`` column:
            ``outlier_mad_{obs_column}`` and ``outlier_threshold_{obs_column}``.
        description : dict
            Must contain ``"metric"`` (obs column to evaluate) and
            ``"mad_cutoff"`` (number of MADs). Optionally contains
            ``"threshold"`` (hard upper bound for the metric).
        filter_mad : bool
            Whether MAD outliers will actually be removed. Controls the
            parameter key prefix (``"filtered_mad_"`` vs ``"unfiltered_mad_"``).
        """
        mad_outliers = self.calc_mad(description["metric"], description["mad_cutoff"])
        key_prefix = "filtered" if filter_mad else "unfiltered"
        self.parameters[f"processing_{key_prefix}_mad_{description['metric']}"] = int(
            mad_outliers.sum()
        )
        self.adata.obs[f"outlier_mad_{obs_column}"] = mad_outliers

        if "threshold" in description:
            threshold_outliers = (
                self.adata.obs[description["metric"]] > description["threshold"]
            )
            self.parameters[
                f"processing_filtered_cutoff_{description['metric']}"
            ] = int(threshold_outliers.sum())
            self.adata.obs[f"outlier_threshold_{obs_column}"] = threshold_outliers

    def save_output(self):
        """Write the filtered AnnData and parameter registry to disk.

        Creates a hash-addressed output directory under
        ``{results_path}/preprocessing/filtered_low_quality_cells/`` and
        appends this run's parameters to the shared
        ``all_runs_qc_parameters_with_hashes.json`` registry. The hash is also
        written into ``adata.uns`` so downstream steps can look up the correct
        input files via :func:`utils.utils.get_matching_hashes`.
        """
        fname_base = Path(self.input_fname).stem
        param_hash = hashlib.md5(str(self.parameters).encode()).hexdigest()
        self.parameters["processing_filtering_hash"] = param_hash

        qc_path = os.path.join(
            self.results_path, "preprocessing", "filtered_low_quality_cells"
        )
        output_path = os.path.join(qc_path, f"{fname_base}_{param_hash}")
        if os.path.exists(output_path):
            print(f"Directory '{output_path}' exists. Replacing it with new output.")
            rmtree(output_path)
        os.makedirs(output_path)

        params_file_path = os.path.join(
            qc_path, "all_runs_qc_parameters_with_hashes.json"
        )
        if os.path.exists(params_file_path):
            with open(params_file_path, "r") as f:
                registry = json.load(f)
        else:
            registry = {}
        registry[param_hash] = self.parameters
        with open(params_file_path, "w") as f:
            json.dump(registry, f, indent=4)

        self.adata.uns.update(self.parameters)
        self.adata.write_h5ad(
            os.path.join(output_path, f"{fname_base}_QC-filtered.h5ad")
        )
        save_figures(self.adata, filtered=None, output_path=output_path)

    def filter_cells(
        self,
        min_genes=200,
        min_cells=2,
        mt_cutoff=10,
        ribo_cutoff=10,
        hb_cutoff=10,
        filter_mad=False,
        mad_cutoff=3,
        count_vs_genes_outlier_cutoff=3,
        genes_to_remove=None,
    ):
        """Apply all QC filters and save the result.

        Filtering is applied in order:

        1. Minimum gene count per cell (``min_genes``) and minimum cell count
           per gene (``min_cells``) via :func:`scanpy.pp.filter_cells` /
           :func:`scanpy.pp.filter_genes`.
        2. Optional removal of user-specified genes (``genes_to_remove``).
        3. Hard threshold cuts on mt / ribo / hb percentages.
        4. Optional MAD-based cuts on count/gene distribution metrics
           (``filter_mad=True``).
        5. Regression-based outlier removal: cells with unusually high or low
           gene counts relative to their UMI count (z-scored residuals of a
           log(UMI)~log(gene) linear regression).

        QC figures are generated before and after filtering via
        :func:`visualization.filter_low_quality_cells_figures.save_figures`.

        Parameters
        ----------
        min_genes : int
            Minimum number of genes expressed per cell.
        min_cells : int
            Minimum number of cells a gene must be detected in.
        mt_cutoff : float
            Upper bound for ``pct_counts_mt`` (percentage of counts from
            mitochondrial genes).
        ribo_cutoff : float
            Upper bound for ``pct_counts_ribo``.
        hb_cutoff : float
            Upper bound for ``pct_counts_hb`` (haemoglobin genes; elevated
            levels indicate red blood cell contamination).
        filter_mad : bool
            Whether to remove MAD outliers for count/gene distribution metrics
            in addition to the hard threshold cuts. Default ``False`` because
            MAD filtering can be overly aggressive in heterogeneous tissues.
        mad_cutoff : int
            Number of MADs for the adaptive threshold. Only used when
            ``filter_mad=True``.
        count_vs_genes_outlier_cutoff : float
            Z-score threshold for the log(UMI)~log(gene) regression residuals.
        genes_to_remove : list of str or None
            Gene symbols to remove before QC metric calculation (e.g. known
            contaminant genes). Pass ``None`` to skip this step.

        Returns
        -------
        anndata.AnnData
            Filtered AnnData object. Also saved to disk via
            :meth:`save_output`.
        """
        unfiltered_count = self.adata.n_obs
        self.parameters.update(
            {
                "processing_min_genes": min_genes,
                "processing_min_cells": min_cells,
                "processing_filter_mad": filter_mad,
                "processing_mad_cutoff": mad_cutoff,
                "processing_mt_cutoff": mt_cutoff,
                "processing_ribo_cutoff": ribo_cutoff,
                "processing_hb_cutoff": hb_cutoff,
                "processing_count_vs_genes_outlier_cutoff": count_vs_genes_outlier_cutoff,
                "processing_input_fname": self.input_fname,
                "processing_unfiltered_count": unfiltered_count,
                "processing_genes_removed": genes_to_remove,
                "processing_filtering_hash": "",
            }
        )

        sc.pp.filter_cells(self.adata, min_genes=min_genes)
        self.parameters["processing_filtered_min_genes"] = (
            unfiltered_count - self.adata.n_obs
        )

        cell_count = self.adata.n_obs
        sc.pp.filter_genes(self.adata, min_cells=min_cells)
        self.parameters["processing_filtered_min_cells"] = (
            cell_count - self.adata.n_obs
        )

        self.adata.var["mt"] = self.adata.var_names.str.startswith("MT-")
        self.adata.var["ribo"] = self.adata.var_names.str.startswith(("RPS", "RPL"))
        self.adata.var["hb"] = self.adata.var_names.str.contains("^HB[^(P)]")

        if genes_to_remove != 'NA':
            initial_gene_count = self.adata.n_vars
            self.adata = self.adata[
                :, ~self.adata.var_names.isin(genes_to_remove)
            ].copy()
            self.parameters["processing_removed_genes_count"] = (
                initial_gene_count - self.adata.n_vars
            )

        sc.pp.calculate_qc_metrics(
            self.adata, qc_vars=["mt", "ribo", "hb"], inplace=True,
            percent_top=[20], log1p=True,
        )

        if os.path.isdir("./figures"):
            rmtree("./figures")
        save_figures(self.adata, filtered="unfiltered", output_path=None)

        filtering_steps = [
            {"metric": "log1p_total_counts", "mad_cutoff": mad_cutoff},
            {"metric": "log1p_n_genes_by_counts", "mad_cutoff": mad_cutoff},
            {"metric": "pct_counts_in_top_20_genes", "mad_cutoff": mad_cutoff},
            {"metric": "pct_counts_mt", "mad_cutoff": mad_cutoff, "threshold": mt_cutoff},
            {"metric": "pct_counts_ribo", "mad_cutoff": mad_cutoff, "threshold": ribo_cutoff},
            {"metric": "pct_counts_hb", "mad_cutoff": mad_cutoff, "threshold": hb_cutoff},
        ]
        for step in filtering_steps:
            self.flag_outlier(step["metric"], step, filter_mad)

        for column_name in self.adata.obs.columns:
            if "outlier_mad_" in column_name and filter_mad:
                self.adata = self.adata[~self.adata.obs[column_name]].copy()
            if "outlier_threshold_" in column_name:
                self.adata = self.adata[~self.adata.obs[column_name]].copy()
                self.adata.obs.drop(columns=[column_name], inplace=True)

        filtered_count = self.adata.n_obs

        log_umis = self.adata.obs["log1p_total_counts"]
        log_genes = self.adata.obs["log1p_n_genes_by_counts"]
        model = LinearRegression().fit(log_umis.values.reshape(-1, 1), log_genes.values)
        predictions = model.predict(log_umis.values.reshape(-1, 1))
        residuals = log_genes.values - predictions
        self.adata.obs["count_against_genes_outlier"] = (
            np.abs(zscore(residuals)) > count_vs_genes_outlier_cutoff
        )

        save_figures(self.adata, filtered="filtered", output_path=None, predictions=predictions)

        self.adata = self.adata[~self.adata.obs["count_against_genes_outlier"]].copy()
        self.adata.obs.drop(columns=["count_against_genes_outlier"], inplace=True)
        self.parameters["processing_filtered_count_against_genes_outlier"] = (
            filtered_count - self.adata.n_obs
        )
        self.parameters["processing_total_cells_left"] = self.adata.n_obs

        self.save_output()
        return self.adata
