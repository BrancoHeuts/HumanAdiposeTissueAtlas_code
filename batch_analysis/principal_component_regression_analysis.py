"""
Before integration, it is critical to understand which technical covariates
drive transcriptional variation across studies. This module provides three
complementary quantification approaches:

**Principal Component Regression (PCR)**
    For each PC, the PC scores are regressed against a batch covariate and the
    R² is recorded. R² values are summed across PCs, weighted by the variance
    each PC explains, yielding a single score per covariate. A high PCR score
    means the covariate accounts for a large fraction of the total transcriptional
    variance — a strong batch effect. Permutation testing (shuffling covariate
    labels at the sample level) builds a null distribution; the observed score
    is compared against this null via a z-score and an empirical p-value.

**Pseudobulk PCA**
    Counts are summed per sample (or per sample × covariate combination) to
    produce a pseudobulk matrix, which is then normalised and reduced with PCA.
    Pseudobulk PCA surfaces donor-level and study-level structure that is
    diluted in single-cell PCA by within-sample cell heterogeneity. Outlier
    samples and study-level clustering are clearly visible at this level.

**Cramér's V collinearity**
    Cramér's V measures the association between two categorical variables. A
    pairwise matrix across all batch covariates reveals which variables are
    confounded with each other (e.g. tissue type and sequencing platform may
    be perfectly collinear if all VAT samples happen to come from one platform).
    Highly collinear covariates should not both be used as independent batch
    keys for integration.

Typical usage::

    from batch_analysis.principal_component_regression_analysis import BatchAnalysis

    ba = BatchAnalysis(
        f_path="results/batch_analysis/Emont_2022/Emont_2022_concat.h5ad",
        covariates=["sample_id", "tissue_type", "sex_ontology_term"],
        sample_key="sample_id",
        counts_layer="decontXcounts",
    )
    ba.save_pcr_results(n_permute=100)
    ba.pseudobulk_for_PCA(pcr_results_path="..._PCR_results.tsv", use_combined_key=False)
    ba.determine_covariate_colinearity(pcr_results_path="..._PCR_results.tsv")
"""

import os
from pathlib import Path
from shutil import move, rmtree

import numpy as np
import pandas as pd
import scanpy as sc
import scib
from scipy.stats import chi2_contingency

from scripts.visualization.principal_component_regression_analysis import (
    save_cramer_V_heatmap,
    save_figures_pca,
    save_figures_pcr,
)


class BatchAnalysis:
    """Quantify batch effects in a concatenated study-level AnnData object.

    Loads the h5ad file, removes cells with missing values in any requested
    covariate (e.g. cells from multiplexed samples inferred as inter-species
    doublets that lack ``organism_ontology_term_id``), and exposes methods for
    PCR scoring, pseudobulk PCA, and Cramér's V collinearity analysis.

    Parameters
    ----------
    f_path : str
        Path to the concatenated h5ad file for a single study or study group.
    covariates : list of str
        ``adata.obs`` columns to test as batch covariates (e.g.
        ``["sample_id", "tissue_type", "library_preparation_batch"]``).
    sample_key : str
        ``adata.obs`` column that uniquely identifies each sequencing sample.
        Permutations are performed at this level to preserve within-sample
        covariate structure.
    counts_layer : str
        Layer containing raw counts used for pseudobulk aggregation and HVG
        selection (typically ``"decontXcounts"``).

    Attributes
    ----------
    adata : anndata.AnnData
        Loaded and NA-filtered AnnData object.
    skipped_covariates : list of str
        Covariates skipped during PCR because they are identical to the sample
        key or perfectly nested within it. Included in pseudobulk PCA as
        single-cell-only visualisations.
    """

    def __init__(self, f_path, covariates, sample_key, counts_layer):
        self.f_path             = f_path
        self.covariates         = covariates
        self.sample_key         = sample_key
        self.counts_layer       = counts_layer
        self.skipped_covariates = []

        self.adata = sc.read_h5ad(f_path)
        self.adata.obs_names_make_unique()

        # Drop cells that have NaN in any requested covariate. This primarily
        # affects multiplexed studies (e.g. Mandrup, Schmidt) where demultiplexed
        # inter-species doublets lack organism_ontology_term_id. These cells are
        # excluded from batch analysis but retained in the h5ad for downstream QC.
        covariates_present = [c for c in covariates if c in self.adata.obs.columns]
        before = self.adata.obs["organism_ontology_term_id"].value_counts()
        mask = ~(
            self.adata.obs[covariates_present].isna().any(axis=1)
            | self.adata.obs[covariates_present].astype(str).eq("nan").any(axis=1)
        )
        self.adata = self.adata[mask].copy()
        after = self.adata.obs["organism_ontology_term_id"].value_counts()
        if not before.equals(after):
            print("Warning: organism_ontology_term_id counts changed after NA filtering.")
            print("Before:\n", before)
            print("After:\n", after)

    def pseudobulk_for_PCA(self, pcr_results_path, use_combined_key):
        """Generate pseudobulk PCA figures for each covariate.

        For every covariate that was tested by PCR (plus any skipped covariates),
        produces both a single-cell PCA coloured by the covariate and a
        pseudobulk PCA. Pseudobulk profiles are constructed by summing raw
        counts per sample (``use_combined_key=False``) or per
        sample × covariate level (``use_combined_key=True``).

        Using a combined key is appropriate when the same covariate level can
        appear in multiple samples with different transcriptional profiles —
        for example, when the same tissue type was collected at different sites.
        Using the sample key alone is appropriate when you want to assess
        variability introduced by the covariate across independent samples.

        The number of PCs is chosen to explain 99 % of pseudobulk variance,
        ensuring the visualisation captures the dominant structure without
        overfitting to noise in small pseudobulk matrices.

        Parameters
        ----------
        pcr_results_path : str
            Path to the TSV file written by :meth:`save_pcr_results`.
        use_combined_key : bool
            If ``True``, pseudobulk groups are defined as
            ``{sample_key}_{covariate}`` rather than ``{sample_key}`` alone.
        """
        adata = self.adata.copy()
        df = pd.read_csv(pcr_results_path, sep="\t")
        covariates = list(df.covariate.unique()) + list(self.skipped_covariates)

        for covariate in covariates:
            save_figures_pca(adata, covariate, pseudobulk=False, combined_key=use_combined_key)

            if use_combined_key:
                pb_cov = f"pseudobulk_{covariate}"
                adata.obs[pb_cov] = (
                    adata.obs[self.sample_key].astype(str)
                    + "_"
                    + adata.obs[covariate].astype(str)
                )
                group_key = pb_cov
            else:
                group_key = self.sample_key

            pseudobulk_list     = []
            pseudobulk_obs_list = []

            for group_id in adata.obs[group_key].unique():
                subset = adata[adata.obs[group_key] == group_id].copy()
                pseudobulk_list.append(
                    sc.AnnData(
                        X=np.asarray(subset.layers[self.counts_layer].sum(axis=0)),
                        var=subset.var,
                    )
                )
                pseudobulk_obs_list.append({
                    group_key:        group_id,
                    self.sample_key:  ", ".join(subset.obs[self.sample_key].unique()),
                    covariate:        ", ".join(sorted(set(subset.obs[covariate]))),
                })

            adata_pb = sc.concat(pseudobulk_list, axis="obs", join="inner")
            adata_pb.obs_names_make_unique()
            adata_pb.obs = pd.DataFrame(pseudobulk_obs_list, index=adata_pb.obs_names)
            adata_pb.obs[group_key]       = adata_pb.obs[group_key].astype("category")
            adata_pb.obs[self.sample_key] = adata_pb.obs[self.sample_key].astype("category")
            adata_pb.obs[covariate]       = adata_pb.obs[covariate].astype("category")

            adata_pb.layers[self.counts_layer] = adata_pb.X.copy()
            sc.pp.normalize_total(adata_pb, target_sum=1e4)
            sc.pp.log1p(adata_pb)
            adata_pb.layers["log_normalized"] = adata_pb.X.copy()

            sc.pp.highly_variable_genes(
                adata_pb,
                n_top_genes=2000,
                subset=True,
                layer=self.counts_layer,
                flavor="seurat_v3",
            )

            # Use the minimum dimension of the pseudobulk matrix as the upper
            # bound for n_comps, then trim to the number needed for 99% variance.
            n_comps_max = min(adata_pb.X.shape) - 1
            sc.tl.pca(adata_pb, n_comps=n_comps_max)

            cumvar = np.cumsum(adata_pb.uns["pca"]["variance_ratio"])
            idx_99 = np.where(cumvar >= 0.99)[0]
            if len(idx_99) > 0:
                n_comps_final = idx_99[0] + 1
                print(f"{covariate}: {n_comps_final} PCs explain 99% of pseudobulk variance.")
            else:
                n_comps_final = n_comps_max
                print(
                    f"{covariate}: all {n_comps_final} PCs explain "
                    f"{cumvar[-1] * 100:.1f}% variance (99% target not reached)."
                )

            sc.tl.pca(adata_pb, n_comps=n_comps_final)
            save_figures_pca(adata_pb, covariate, pseudobulk=True, combined_key=use_combined_key)

        output_dname = os.path.dirname(pcr_results_path)
        if use_combined_key:
            output_figures_dname = os.path.join(output_dname, "figures_combined_key")
            if os.path.exists(output_figures_dname):
                print(f"Directory '{output_figures_dname}' exists. Replacing with new output.")
                rmtree(output_figures_dname)
            os.rename("./figures", "./figures_combined_key")
            move("./figures_combined_key", output_dname)
        else:
            output_figures_dname = os.path.join(output_dname, "figures")
            if os.path.exists(output_figures_dname):
                print(f"Directory '{output_figures_dname}' exists. Replacing with new output.")
                rmtree(output_figures_dname)
            move("./figures", output_dname)

    def pcr_batch_analysis(self, covariate, n_permute):
        """Compute the PCR score for one covariate and assess significance.

        The PCR score (from :func:`scib.me.pcr`) is the R²-weighted sum across
        PCs: how much of the total transcriptional variance is explained by
        this covariate. Permutations shuffle covariate labels at the sample
        level (not the cell level) to preserve within-sample covariate
        structure while breaking the association between covariate and gene
        expression across samples.

        Two statistics were used:

        * z-score: how many standard deviations the observed PCR score
          lies above the permutation mean. Computed for every row (observed
          and permuted) to allow visual inspection of the full distribution.
          A threshold of z > 1.5 is used as a pragmatic significance cut-off
          (``signif`` column).

        * empirical p-value: the fraction of permuted PCR scores that are
          ≥ the observed score. This is a proper one-sided empirical p-value:
          if none of the 100 random shuffles produced a score as high as the
          real data, p = 0 / 100 = 0.

        A covariate is skipped — and added to ``self.skipped_covariates`` for
        pseudobulk visualisation — if it is identical to the sample key or
        perfectly nested within it (i.e. each sample has exactly one covariate
        level). In those cases, permuting sample labels is equivalent to
        permuting covariate labels, so the test is uninformative.

        Parameters
        ----------
        covariate : str
            Column in ``adata.obs`` to test.
        n_permute : int
            Number of label permutations for the null distribution.
            Use 0 to skip significance testing.

        Returns
        -------
        pandas.DataFrame
            One row per scored condition (observed + permutations) with
            columns: ``covariate``, ``permuted``, ``pcr``, ``n_covariates``,
            ``perm_mean``, ``perm_std``, ``z_score``, ``signif``, ``p-val``.
            Returns an empty DataFrame if the covariate is skipped.
        """
        adata = self.adata[self.adata.obs[covariate].notna()].copy()

        if covariate not in adata.obs.columns:
            raise KeyError(f"'{covariate}' not found in adata.obs.")
        if adata.obs[covariate].nunique() < 2:
            print(f'"{covariate}" has fewer than 2 levels — skipping.')
            return pd.DataFrame()

        n_covariate = adata.obs[covariate].nunique()

        if covariate == self.sample_key:
            print(f'"{covariate}" is identical to the sample key — skipping.')
            self.skipped_covariates.append(covariate)
            return pd.DataFrame()

        # Skip if the covariate is perfectly nested within the sample key
        # (each sample has exactly one covariate level). Permuting sample
        # labels would be equivalent to permuting covariate labels.
        if (adata.obs.groupby(covariate, observed=False)[self.sample_key].nunique() == 1).all():
            print(f'"{covariate}" is perfectly nested within the sample key — skipping.')
            self.skipped_covariates.append(covariate)
            return pd.DataFrame()

        # Build permuted covariate columns by shuffling labels at sample level.
        series_dict           = {}
        covariate_permutation = []
        for i in range(n_permute):
            cov_per_sample = adata.obs.groupby(self.sample_key, observed=True).agg(
                {covariate: "first"}
            )
            cov_map        = dict(zip(cov_per_sample.index, cov_per_sample[covariate].sample(frac=1)))
            covariate_perm = f"{covariate}-{i}"
            series_dict[covariate_perm] = adata.obs[self.sample_key].map(cov_map)
            covariate_permutation.append(covariate_perm)

        permuted_df = pd.DataFrame(series_dict)
        adata.obs = pd.concat(
            [adata.obs[[self.sample_key, covariate]], permuted_df], axis=1
        ).copy()

        pcr_scores = []
        for cov in [covariate] + covariate_permutation:
            score = scib.me.pcr(
                adata,
                covariate=cov,
                embed="X_pca",
                recompute_pca=False,
                verbose=False,
                linreg_method="numpy",
            )
            pcr_scores.append((cov, cov in covariate_permutation, score))

        df = pd.DataFrame.from_records(pcr_scores, columns=["covariate", "permuted", "pcr"])
        df["covariate"]    = df["covariate"].str.split("-", expand=True)[0].astype("category")
        df["n_covariates"] = n_covariate

        if n_permute > 0:
            perm_mask = df["permuted"]
            obs_mask  = ~perm_mask
            perm_mean = df.loc[perm_mask, "pcr"].mean()
            perm_std  = df.loc[perm_mask, "pcr"].std()
            obs_pcr   = df.loc[obs_mask, "pcr"].values[0]

            df["perm_mean"] = perm_mean
            df["perm_std"]  = perm_std
            # z-score: how many SDs above the null mean is the observed (or permuted) PCR?
            df["z_score"]   = (df["pcr"] - perm_mean) / perm_std
            df["signif"]    = df["z_score"] > 1.5
            # Empirical p-value: fraction of null draws >= observed score.
            df["p-val"]     = (df.loc[perm_mask, "pcr"] >= obs_pcr).sum() / n_permute

            # ----------------------------------------------------------------
            # significance logic — used for integration (round 1: pre-annotation event)
            # ----------------------------------------------------------------
            # The script initially used a different empirical p-value:
            #
            #   df['p-val'] = df.loc[df['permuted'], 'signif'].sum() / n_permute
            #
            # This counts the fraction of permuted scores that are themselves
            # "significant" (z > 1.5 relative to the permutation mean), rather
            # than the fraction of permuted scores that exceed the observed
            # score. Because all z-scores are computed relative to the same
            # permutation mean, this inflates the apparent p-value for
            # covariates with a heavy-tailed null distribution. For the second
            # iteration of the integrated object, we used the empirical p-value.
            # ----------------------------------------------------------------

        else:
            df["perm_mean"] = np.nan
            df["perm_std"]  = np.nan
            df["z_score"]   = np.nan
            df["signif"]    = np.nan
            df["p-val"]     = np.nan

        return df

    def save_pcr_results(self, n_permute):
        """Run PCR for all covariates and write results to a TSV file.

        Iterates over ``self.covariates``, calls :meth:`pcr_batch_analysis` for
        each, concatenates the results, saves them as a TSV alongside the input
        h5ad, and generates summary figures via
        :func:`visualization.principal_component_regression_analysis.save_figures_pcr`.

        Parameters
        ----------
        n_permute : int
            Number of permutations passed to :meth:`pcr_batch_analysis`.
        """
        pcr_results = pd.DataFrame()
        for covariate in self.covariates:
            df = self.pcr_batch_analysis(covariate, n_permute)
            if not df.empty:
                pcr_results = pd.concat([pcr_results, df], ignore_index=True)

        output_fname = self.f_path.replace(".h5ad", "_PCR_results.tsv")
        output_dname = os.path.dirname(self.f_path)
        pcr_results.to_csv(output_fname, sep="\t", index=False)
        save_figures_pcr(pcr_scores=pcr_results, output_dname=output_dname)

    def cramers_v(self, x, y):
        """Compute Cramér's V association between two categorical Series.

        Cramér's V is a normalised version of the chi-squared statistic that
        ranges from 0 (no association) to 1 (perfect association). The
        bias-corrected variant is used here (Bergsma & Wicher, 2013), which
        adjusts for the tendency of uncorrected Cramér's V to overestimate
        association in small samples.

        Parameters
        ----------
        x : pandas.Series
            First categorical variable.
        y : pandas.Series
            Second categorical variable.

        Returns
        -------
        float
            Bias-corrected Cramér's V, or ``np.nan`` if the contingency table
            is degenerate (fewer than two categories in either variable, zero
            total observations, or zero corrected denominator).
        """
        confusion_matrix = pd.crosstab(x, y)
        if confusion_matrix.shape[0] < 2 or confusion_matrix.shape[1] < 2:
            return np.nan
        chi2, _, _, _ = chi2_contingency(confusion_matrix)
        n = confusion_matrix.values.sum()
        if n == 0:
            return np.nan
        phi2     = chi2 / n
        r, k     = confusion_matrix.shape
        phi2corr = max(0, phi2 - ((k - 1) * (r - 1)) / (n - 1))
        rcorr    = r - ((r - 1) ** 2) / (n - 1)
        kcorr    = k - ((k - 1) ** 2) / (n - 1)
        denom    = min(kcorr - 1, rcorr - 1)
        if denom == 0:
            return np.nan
        return np.sqrt(phi2corr / denom)

    def determine_covariate_colinearity(self, pcr_results_path):
        """Compute and visualise pairwise Cramér's V for all tested covariates.

        Reads the covariates from the PCR results file and computes a symmetric
        Cramér's V matrix. Diagonal entries are 1.0 by definition. The matrix
        is saved as a heatmap alongside the h5ad file.

        High off-diagonal values (approaching 1.0) indicate that two covariates
        are confounded — they carry largely the same information. In that case,
        only one should be used as the batch key for integration.

        Parameters
        ----------
        pcr_results_path : str
            Path to the TSV file written by :meth:`save_pcr_results`.

        Raises
        ------
        TypeError
            If any covariate column in ``adata.obs`` is not of category dtype.
        """
        df         = pd.read_csv(pcr_results_path, sep="\t")
        unique_cov = list(df.covariate.unique())

        for cov in unique_cov:
            if self.adata.obs[cov].dtype != "category":
                raise TypeError(
                    f"Covariate '{cov}' must be category dtype for Cramér's V computation."
                )

        cramers_v_matrix = pd.DataFrame(index=unique_cov, columns=unique_cov, dtype=float)
        for col1 in unique_cov:
            for col2 in unique_cov:
                cramers_v_matrix.loc[col1, col2] = (
                    1.0 if col1 == col2
                    else self.cramers_v(self.adata.obs[col1], self.adata.obs[col2])
                )

        output_dname = os.path.dirname(self.f_path)
        save_cramer_V_heatmap(cramers_v_matrix, output_dname)
