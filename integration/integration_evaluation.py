import os
from pathlib import Path
import scanpy as sc
import scib
from tqdm import tqdm
import pegasus as pg
import pegasusio
import pandas as pd
import scib_metrics
from shutil import rmtree, move
from scripts.visualization.integration_evaluation import save_umap
from joblib import Parallel, delayed
import math
import numpy as np
import itertools
from scipy import sparse


class IntegrationMetrics:
    def __init__(self,
                 adata_post, label_key, cluster_key, depot_key, n_cores, batch_key, integration_method_output_type, integration_method, n_hvg=2000, n_threads=1, num_mappings=10,
                 depot_cell_types=['Adipocytes', 'ASPCs', 'Macrophages and Monocytes']):
        self.adata_post=adata_post
        self.label_key=label_key
        self.batch_key=batch_key
        self.cluster_key=cluster_key
        self.depot_key=depot_key
        self.n_cores=n_cores
        self.n_hvg=n_hvg
        self.n_threads=n_threads
        self.num_mappings=num_mappings
        self.integration_method_output_type=integration_method_output_type
        self.integration_method=integration_method

        self.depot_cell_types = depot_cell_types  # ['Adipocytes', 'ASPCs', 'Macrophages and Monocytes'] Shown depot-specificity in Emont 2022 study. Other cell types tend to mix across depots
        self.target_lineage_labels = ["DCs", 'Macrophages and Monocytes']  # To assess local ASW: how well do DCs cluster seperately from other myeloid cells

        self.metric_function_map = {

            # Bio conservation metrics
            'ari': self.ari,
            'clisi': self.clisi,
            'isolated_label_asw': self.isolated_label_asw,
            'isolated_label_f1': self.isolated_label_f1,
            'nmi': self.nmi,
            'asw_label': self.asw_label,
            'local_asw': self.local_asw,
            'ksim': self.ksim,

            # Batch correction metrics
            'graph_connectivity': self.graph_connectivity,
            'ilisi': self.ilisi,
            'asw_batch': self.asw_batch,
            'bras': self.bras,
            'kbet': self.kbet,
            'kbet_per_celltype': self.kbet_per_celltype,
            'morans_i': self.morans_i,

            # Depot-specific metrics
            'kbet_per_depot': self.kbet_per_depot,
            'ilisi_per_depot': self.ilisi_per_depot,
            'asw_per_depot': self.asw_per_depot,
            'morans_i_depot': self.morans_i_depot,
        }

    def create_spaces(self):
        """
        Creates the data spaces required for various metrics, such as embedding or kNN space.
        """

        input_type_list = []

        if self.integration_method_output_type in ['feat', 'embed']:
            if "X_emb" in self.adata_post.obsm:
                print("Using X_emb for evaluation")
            elif "X_pca_harmony" in self.adata_post.obsm:
                self.adata_post.obsm["X_emb"] = self.adata_post.obsm["X_pca_harmony"]
                print("Using Harmony embedding")
            elif "PCA" in self.adata_post.obsm:
                self.adata_post.obsm["X_emb"] = self.adata_post.obsm["PCA"]
                print("Using PCA embedding")
            else:
                self.adata_post.obsm["X_emb"] = self.adata_post.obsm["X_pca"]
                print("Using default PCA embedding")
            sc.pp.neighbors(self.adata_post, use_rep="X_emb")
            input_type_list.append('embed')

        if self.integration_method_output_type in ['feat', 'embed', 'knn']:
            if not 'neighbors' in list(self.adata_post.obsp) and not 'connectivities' in list(self.adata_post.obsp):
                raise KeyError('KNN graph outputs not in adata_post.')
            input_type_list.append('knn')
            self.adata_post.uns.update({"integr_eval_input_type": input_type_list})


    def create_umap(self, covariates, umap_outpath, adata_post_fpath, min_dist=0.25):
        sc.tl.umap(self.adata_post, min_dist=min_dist)

        if os.path.isdir('./figures'):
            rmtree('./figures')

        fname = Path(umap_outpath).name
        fname = fname.replace('.h5ad', '')
        save_umap(self.adata_post, covariates, fname)

        output_path = os.path.dirname(umap_outpath)
        umap_fname = os.listdir("./figures/")[0]
        umap_path = os.path.join('./figures', umap_fname)

        output_fname = os.path.join(output_path, umap_fname)
        print(output_fname)
        if os.path.exists(output_fname):
            os.remove(output_fname)
        move(umap_path, output_path)
        if os.path.isdir('./figures'):
            rmtree('./figures')

        out_path = adata_post_fpath.replace(".h5ad", "_optimized.h5ad")
        self.adata_post.write(out_path)


    def find_optimal_cluster_resolution(self, out_path):
        sc.tl.leiden(self.adata_post, flavor="igraph", n_iterations=2, resolution=0.2)

        out_path = out_path.replace(".h5ad", "_optimized.h5ad")
        self.adata_post.write(out_path)


    def evaluate_integration(self, integration_methods_used, metrics_to_use):
        results = []

        for category, metric_list in metrics_to_use.items():
            for metric in tqdm(metric_list):
                fn = self.metric_function_map.get(metric)
                if fn:
                    try:
                        score = fn()
                    except Exception as e:
                        print(e)
                        score = f"Error: {str(e)}"
                else:
                    score = "Function not implemented"

                if isinstance(score, dict):
                    for sub_key, sub_val in score.items():
                        results.append({
                            "metric": metric,
                            "method": self.integration_method,
                            "input_type": self.integration_method_output_type,
                            "metric_type": category,
                            "cell_type": sub_key,
                            "score": sub_val,
                        })
                else:
                    results.append({
                        "metric": metric,
                        "method": self.integration_method,
                        "input_type": self.integration_method_output_type,
                        "metric_type": category,
                        "cell_type": None,
                        "score": score,
                    })

        return results



    def ari(self):
        """
        Adjusted Rand Index (ARI).
        Evaluates the pair-wise accuracy of clustering vs. ground truth label assignments.
        kNN as input space.
        """
        print("✅ Calculating ARI...")
        return scib.me.ari(
            adata=self.adata_post,
            cluster_key=self.cluster_key,
            label_key=self.label_key,
        )


    def clisi(self):
        """
        Cell-type Local Inverse Simpson's Index (cLISI).
        Assess how well-mixed different categories of cells are within a local neighborhood.
        kNN as input (but also allows feature and embedding).
        """
        print("✅ Calculating cLISI...")
        return scib.me.clisi_graph(
            adata=self.adata_post,
            label_key=self.label_key,
            type_='knn',
            scale=True,
            n_cores=self.n_cores,
        )


    def isolated_label_asw(self):
        """
        Isolated label score using the average-width silhouette score (ASW).
        Scores how well isolated labels are distinguished from all other labels.
        AWS: It's the difference between the average distance to other points within its own cluster (average dissimilarity) and the smallest average distance to points in any other cluster (average dissimilarity), divided by the maximum of these two values.
        Embedding as input.
        """
        print("✅ Calculating Isolated label ASW...")
        if list(self.adata_post.uns.get("integr_eval_input_type")) == ['knn']:
            print("Returning NaN as input type is only kNN")
            return np.nan

        print(self.adata_post.obs[self.label_key].isna().sum())

        return scib.me.isolated_labels_asw(
            adata=self.adata_post,
            label_key=self.label_key,
            batch_key=self.batch_key,
            embed='X_emb',
        )


    def isolated_label_f1(self):
        """
        Isolated label score using F1.
        Score how well isolated labels are distinguished from other labels by data-driven clustering.
        The F1 score is used to evaluate clustering with respect to the ground truth labels.
        kNN as input.
        """
        print("✅ Calculating Isolated label F1...")
        return scib.me.isolated_labels_f1(
            adata=self.adata_post,
            label_key=self.label_key,
            batch_key=self.batch_key,
            cluster_key=self.cluster_key,
            embed=None,
        )


    def nmi(self):
        """
        Normalized mutual information (NMI).
        How much information is shared between two labelings.
        kNN as input.
        """
        print("✅ Calculating NMI...")
        return scib.me.nmi(
            adata=self.adata_post,
            label_key=self.label_key,
            cluster_key=self.cluster_key,
        )


    def asw_label(self):
        """
        Average silhouette width (ASW).
        Scores how well isolated labels are distinguished from all other labels.
        AWS: It's the difference between the average distance to other points within its own cluster (average dissimilarity) and the smallest average distance to points in any other cluster (average dissimilarity), divided by the maximum of these two values.
        Embedding as input.
        """
        print("✅ Calculating ASW...")
        if list(self.adata_post.uns.get("integr_eval_input_type")) == ['knn']:
            print("Returning NaN as input type is only kNN")
            return np.nan

        return scib.me.silhouette(
            adata=self.adata_post,
            label_key=self.label_key,
            embed='X_emb',
        )


    def local_asw(self):
        """
        Evaluates how well DCs are separated from other myeloid cells
        using scIB's silhouette score, restricted to the target lineage labels.
        """

        print("✅ Calculating local ASW...")
        if list(self.adata_post.uns.get("integr_eval_input_type")) == ['knn']:
            print("Returning NaN as input type is only kNN")
            return np.nan

        mask = self.adata_post.obs[self.label_key].isin(self.target_lineage_labels)
        if mask.sum() == 0:
            raise ValueError(f"No cells found with labels {self.target_lineage_labels} in {self.label_key}.")

        subset = self.adata_post[mask].copy()

        sil_score = scib.me.silhouette(subset, label_key=self.label_key, embed='X_emb')
        print(f"Local ASW score ({self.target_lineage_labels}): {sil_score:.4f}")

        return sil_score


    def ksim(self):
        """
        k-Nearest Neighbors Similarity.
        This metric quantifies local biological label purity, measuring the proportion of cells whose neighbors share the same label.
        A higher kSIM indicates better preservation of local biological structure; a lower value suggests undesired mixing.
        Embedding as input.
        """
        print("✅ Calculating kSIM...")
        _mmdata = pegasusio.MultimodalData(self.adata_post)
        kSIM_mean, kSIM_accept_rate = pg.calc_kSIM(
                _mmdata,
                attr=self.label_key,
                rep='emb',
        )
        return kSIM_accept_rate


    def graph_connectivity(self):
        """
        Graph Connectivity.
        Quantify the connectivity of the subgraph per cell type label.
        kNN as input.
        """
        print("✅ Calculating Graph Connectivity...")
        return scib.me.graph_connectivity(
            adata=self.adata_post,
            label_key=self.label_key
        )


    def ilisi(self):
        """
        Integration Local Inverse Simpson's Index (iLISI)
        Assess how well-mixed different categories of cells are within a local neighborhood
        kNN as input (but also allows feature and embedding)
        """
        print("✅ Calculating iLISI...")
        return scib.me.ilisi_graph(
            adata=self.adata_post,
            batch_key=self.batch_key,
            type_='knn',
            scale=True,
            n_cores=self.n_cores,
        )


    def asw_batch(self):
        """
        Modified average silhouette width (ASW) of batch.
        Measures the silhouette of a given batch.
        Embedding as input.
        """
        print("✅ Calculating ASW of batch...")
        if list(self.adata_post.uns.get("integr_eval_input_type")) == ['knn']:
            print("Returning NaN as input type is only kNN")
            return np.nan

        return scib.me.silhouette_batch(
            adata=self.adata_post,
            batch_key=self.batch_key,
            label_key=self.label_key,
            embed='X_emb',
        )


    def bras(self):
        """
        Batch removal adapted silhouette (BRAS) for single-cell data integration assessment.
        Unlike standard silhouette, BRAS computes between-cluster distances using the between_cluster_distances method rather than nearest-cluster approach.
        Embedding as input.
        """
        print("✅ Calculating BRAS...")
        if list(self.adata_post.uns.get("integr_eval_input_type")) == ['knn']:
            print("Returning NaN as input type is only kNN")
            return np.nan

        X = np.array(self.adata_post.obsm["X_emb"])

        return scib_metrics.bras(
            X,
            labels=self.adata_post.obs[self.label_key].values.astype(str),
            batch=self.adata_post.obs[self.batch_key].values.astype(str)
        )


    def kbet(self):
        """
        Compute the average of k-nearest neighbour batch effect test (kBET) score per label.
        kBET measures the bias of a batch variable in the kNN graph.
        kBET is quantified as the average rejection rate of Chi-squared tests of local vs global batch label distributions.
        Embedding as input.
        """
        print("✅ Calculating kBET...")
        _mmdata = pegasusio.MultimodalData(self.adata_post)
        stat_mean, pvalue_mean, accept_rate = pg.calc_kBET(
                _mmdata,
                attr=self.batch_key,
                rep='emb',
        )
        return accept_rate


    def kbet_per_celltype(self):
        """
        Compute the average kBET (k-nearest neighbor Batch Effect Test) acceptance rate
        across all cell types in the dataset.

        This method evaluates batch mixing quality per cell type using the kBET metric
        (via Pegasus). For each cell type:
            - If it appears in more than one batch, a kBET score is calculated.
            - If it appears in only one batch, it is skipped.

        The function returns the mean of all per-cell-type kBET acceptance rates, which
        reflects how well batches are mixed after integration, stratified by cell type.
        """
        print("✅ Calculating kBET across cell type...")
        def compute_kbet(mmdata, *args, **kwargs):
            stat_mean, pvalue_mean, accept_rate = pg.calc_kBET(mmdata, *args, **kwargs)
            return accept_rate

        if list(self.adata_post.uns.get("integr_eval_input_type")) == ['knn']:
            print("Returning NaN as input type is only kNN")
            return np.nan

        cell_types = self.adata_post.obs[self.label_key].unique()
        mmdata_per_cell_type = []

        for cell_type in cell_types:
            ad_sub = self.adata_post[self.adata_post.obs[self.label_key] == cell_type]
            if ad_sub.obs[self.batch_key].nunique() <= 1:
                print(f'Skipping cell type {cell_type} because it\'s present in only one batch', flush=True)
                continue
            _mmdata = pegasusio.MultimodalData(ad_sub.copy())
            mmdata_per_cell_type.append(_mmdata)

        scores = Parallel(n_jobs=self.n_threads)(
            delayed(compute_kbet)(
                _mmdata,
                attr=self.batch_key,
                rep='emb',
            ) for _mmdata in tqdm(
                mmdata_per_cell_type,
                desc=f'Compute per cell type with {self.n_threads} threads',
                miniters=1,
            )
        )
        return np.nanmean(scores)

    def kbet_per_depot(self):
        """
        Compute kBET acceptance rate (flipped to 1-acceptance if desired)
        for each depot-sensitive cell type separately.
        Returns a dict {cell_type: score}.
        """
        print("✅ Calculating kBET per depot...")

        def compute_kbet(mmdata, *args, **kwargs):
            stat_mean, pvalue_mean, accept_rate = pg.calc_kBET(mmdata, *args, **kwargs)
            return accept_rate

        if list(self.adata_post.uns.get("integr_eval_input_type")) == ['knn']:
            print("Returning NaN as input type is only kNN")
            return {"all": np.nan}

        scores = {}
        for cell_type in self.depot_cell_types:
            ad_sub = self.adata_post[self.adata_post.obs[self.label_key] == cell_type]
            if ad_sub.obs[self.depot_key].nunique() <= 1:
                print(f'Skipping {cell_type}, only one depot present.')
                continue

            _mmdata = pegasusio.MultimodalData(ad_sub.copy())
            accept_rate = compute_kbet(_mmdata, attr=self.depot_key, rep='emb')
            scores[cell_type] = 1 - accept_rate

        return scores

    def ilisi_per_depot(self):
        """
        Compute iLISI per cell type,
        using depot labels as the 'batch' key.

        Returns
        -------
        dict : {cell_type: ilisi_score}
            Mean iLISI per cell type, reflecting how well depots are mixed locally
            after integration.
        """
        print("✅ Calculating iLISI per cell type (depots)...")

        scores = {}

        for cell_type in self.depot_cell_types:
            ad_sub = self.adata_post[self.adata_post.obs[self.label_key] == cell_type].copy()

            if ad_sub.obs[self.depot_key].nunique() <= 1:
                print(f"Skipping {cell_type}: only one depot present.")
                continue

            try:
                score = scib.me.ilisi_graph(
                    adata=ad_sub,
                    batch_key=self.depot_key,
                    type_='knn',
                    scale=True,
                    n_cores=self.n_threads,
                    verbose=False
                )
                scores[cell_type] = float(1) - float(score)

            except Exception as e:
                print(f"Error computing iLISI for {cell_type}: {e}")
                scores[cell_type] = np.nan

        return scores


    def asw_per_depot(self):
        """
        Compute Average Silhouette Width (ASW) per cell type,
        using depot labels as the 'batch' key (i.e., ASW_Depot).
        High score (close to 1) indicates good separation of depots.
        """
        print("✅ Calculating ASW per cell type (depots)...")
    
        # Define which cell types you want to check (consistent with other functions)
        label_key = self.label_key # Assuming this holds the primary cell type label
    
        # Check for embedding availability (consistent with your original code, though simplified)
        if 'X_emb' not in self.adata_post.obsm:
            print("Returning NaN as required embedding 'X_emb' not found.")
            return {"all": np.nan}
    
        scores = {}
    
        for cell_type in self.depot_cell_types:
            # Subset the AnnData object for the current cell type
            ad_sub = self.adata_post[self.adata_post.obs[self.label_key] == cell_type].copy()
    
            # Skip if less than 3 depots are present or too few cells (ASW needs >1 label and multiple cells)
            if ad_sub.obs[self.depot_key].nunique() <= 1 or ad_sub.n_obs < 10:
                print(f"Skipping {cell_type}: insufficient depots or cell count.")
                scores[cell_type] = np.nan
                continue
    
            try:
                # High score means good separation.
                score = scib.me.silhouette_batch(
                    adata=ad_sub,
                    batch_key=self.depot_key,  
                    label_key=label_key,  # Not strictly needed for ASW_batch, but scib.me.silhouette_batch uses it for stability
                    embed='X_emb',
                    scale=True
                )
                scores[cell_type] = float(1) - float(score)    # Flip if you want to reward separation instead of mixing
    
            except Exception as e:
                print(f"Error computing ASW for {cell_type}: {e}")
                scores[cell_type] = np.nan
    
        return scores


    def morans_i_depot(self):
        """
        Compute Moran's I statistic for depot covariates in an AnnData object.

        Moran's I measures spatial autocorrelation — i.e., the degree to which similar values
        cluster together in space. For numeric covariates, Moran's I is computed directly.
        For categorical covariates, the method uses multiple random or exhaustive mappings
        of categories to numeric values, computes Moran's I for each mapping, and returns the average.
        """
        print("✅ Calculating Moran's I...")

        def morans_i_categorical(adata, covariate) -> float:
            unique_categories = adata.obs[covariate].unique()
            num_categories = len(unique_categories)

            total_permutations = math.factorial(num_categories)

            if self.num_mappings >= total_permutations:
                unique_permutations = np.array(list(itertools.permutations(range(1, num_categories + 1))))
            else:
                unique_permutations = np.array([np.random.permutation(range(1, num_categories + 1)) for _ in range(self.num_mappings)])

            morans = []
            inv_score = False
            for perm in unique_permutations:
                mapping_dict = dict(zip(unique_categories, perm))
                mapped = adata.obs[covariate].map(mapping_dict).astype(float)
                score = self._morans_i(adata, covariate=mapped, inv_score=inv_score)
                morans.append(score)

            return np.mean(morans)

        covariate = self.depot_key
        covariates = covariate if isinstance(covariate, list) else [covariate]

        scores = {}
        for cell_type in self.depot_cell_types:
            ad_sub = self.adata_post[self.adata_post.obs[self.label_key] == cell_type].copy()

            for covariate in tqdm(covariates, desc='Compute Moran\'s I for covariates'):
                is_numeric = pd.api.types.is_numeric_dtype(ad_sub.obs[covariate])
                morans_i_func = self._morans_i if is_numeric else morans_i_categorical
                score = morans_i_func(ad_sub, covariate)
                scores[cell_type] = float(score)

        return scores


    def _morans_i(self, adata, covariate, inv_score, **kwargs) -> float:
        """
        Moran's I wrapper (inverted).
        Ensures the value is scaled to [0, 1] where 1 = better batch mixing.
        """
        if isinstance(covariate, str):
            series = adata.obs[covariate]
            if isinstance(series.dtype, pd.CategoricalDtype):
                values = series.cat.codes.values
            else:
                values = series.values
        elif isinstance(covariate, pd.Series):
            values = covariate.values
        elif isinstance(covariate, (np.ndarray, sparse.spmatrix)):
            values = covariate.T
        else:
            raise ValueError(f'Invalid covariate type: {type(covariate)}')

        try:
            score = sc.metrics.morans_i(
                adata.obsp['connectivities'],
                vals=values,
                **kwargs
            )
        except ZeroDivisionError:
            return np.array([np.nan])

        if inv_score:
            if isinstance(score, np.ndarray):
                return [1 - max(s, 0) for s in score]
            return 1 - max(score, 0)
        else:
            if isinstance(score, np.ndarray):
                return [max(s, 0) for s in score]
            return max(score, 0)


    def morans_i(self):
        """
        Compute Moran's I statistic for one or more covariates in an AnnData object.

        Moran's I measures spatial autocorrelation — i.e., the degree to which similar values
        cluster together in space. For numeric covariates, Moran's I is computed directly.
        For categorical covariates, the method uses multiple random or exhaustive mappings
        of categories to numeric values, computes Moran's I for each mapping, and returns the average.
        """
        print("✅ Calculating Moran's I...")
        def morans_i_categorical(adata, covariate) -> float:
            unique_categories = adata.obs[covariate].unique()
            num_categories = len(unique_categories)

            total_permutations = math.factorial(num_categories)

            if self.num_mappings >= total_permutations:
                unique_permutations = np.array(list(itertools.permutations(range(1, num_categories + 1))))
            else:
                unique_permutations = np.array([np.random.permutation(range(1, num_categories + 1)) for _ in range(self.num_mappings)])

            morans = []
            inv_score = True
            for perm in unique_permutations:
                mapping_dict = dict(zip(unique_categories, perm))
                mapped = adata.obs[covariate].map(mapping_dict).astype(float)
                score = self._morans_i(adata, covariate=mapped, inv_score=inv_score)
                morans.append(score)

            return np.mean(morans)

        covariate = self.batch_key
        covariates = covariate if isinstance(covariate, list) else [covariate]

        scores = []
        for covariate in tqdm(covariates, desc='Compute Moran\'s I for covariates'):
            is_numeric = pd.api.types.is_numeric_dtype(self.adata_post.obs[covariate])
            morans_i_func = self._morans_i if is_numeric else morans_i_categorical
            score = morans_i_func(self.adata_post, covariate)
            scores.append(score)

        return scores[0]
