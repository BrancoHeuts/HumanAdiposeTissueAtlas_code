"""
Runs scPoli without cell-type supervision (``cell_type_keys`` omitted), acting
as a pure batch-correction baseline. Called via the integration benchmark
notebook alongside ssscPoli, scVI, scANVI, Harmony, Scanorama, SysVI, and STACAS.

Input:  HVG-filtered AnnData from the 134k-cell integration benchmark subset.
Output: same AnnData with ``X_emb`` (cell latent embedding) and
        ``scpoli_{batch_key}_embeddings`` (condition embeddings) written to
        ``obsm``/``uns``, saved to a new ``_scPoli.h5ad`` file.

Usage
-----
python scPoli.py \\
    --adata_hvg_path <path/to/adata.h5ad> \\
    --model_path     <path/to/model_dir> \\
    --batch_key      <obs_column_for_batch> \\
    --label_key      <obs_column_for_celltypes>
"""

import argparse
from pathlib import Path

import scanpy as sc
from scarches.models.scpoli import scPoli


parser = argparse.ArgumentParser()
parser.add_argument("--adata_hvg_path", type=str, required=True)
parser.add_argument("--model_path",     type=str, required=True)
parser.add_argument("--batch_key",      type=str, required=True)
parser.add_argument("--label_key",      type=str, required=True)
args = parser.parse_args()

adata     = sc.read_h5ad(args.adata_hvg_path)
batch_key = args.batch_key
label_key = args.label_key

# scPoli requires a dense count matrix; convert from sparse.
# See: https://github.com/theislab/scarches/issues/250#issuecomment-2356748838
adata.X = adata.layers['counts'].toarray()

# Unsupervised scPoli: cell_type_keys is omitted so no label supervision is
# applied during training. This isolates the batch-correction effect from the
# cell-type-guided training present in the semi-supervised ssscPoli variant.
model = scPoli(
    adata=adata,
    condition_keys=batch_key,
    # cell_type_keys=label_key,  # omitted — unsupervised variant; see ssscPoli.py
    recon_loss='nb',
)
model.train()
# model.save(model_path, save_anndata=True, overwrite=True)

adata.obsm["X_emb"]                         = model.get_latent(model.adata, mean=True)
adata.uns[f"scpoli_{batch_key}_embeddings"] = model.get_conditional_embeddings().X

fname_old     = Path(args.adata_hvg_path).name
fname_new     = fname_old.replace('.h5ad', '_scPoli.h5ad')
adata_outpath = args.adata_hvg_path.replace(fname_old, fname_new)
adata.write_h5ad(adata_outpath)
