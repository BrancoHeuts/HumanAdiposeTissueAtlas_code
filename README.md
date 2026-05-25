# Human Adipose Tissue Atlas v1.0

Analysis pipeline for the **Human Adipose Tissue Atlas v1.0**, a comprehensive single-nucleus transcriptomic atlas of human white adipose tissue (WAT) integrating data from **22 studies**, **384 donors**, **411 samples**, and **1,037,815 nuclei** across three depots:

| Abbreviation | Depot |
|---|---|
| ASAT | Abdominal Subcutaneous Adipose Tissue |
| AVAT | Abdominal Visceral Adipose Tissue |
| CSAT | Cervical Subcutaneous Adipose Tissue |

---

## Repository structure

```
.
├── create_h5ad/            # Per-study notebooks to build h5ad from CellRanger output
├── preprocessing/          # QC filtering, doublet scoring R scripts
├── batch_analysis/         # Batch effect quantification module (PCR, pseudobulk PCA)
├── integration/            # STACAS (R) and alternative integration method scripts
├── metadata/               # HCA Tier 1 metadata handler
├── utils/                  # Hash-based reproducibility utilities
├── visualization/          # Plotting helpers for QC, batch analysis, and integration
└── notebooks/              # Main pipeline notebooks
```

---

## Pipeline overview

The pipeline is split into sequential stages, each implemented as a numbered notebook in `notebooks/`. Notebooks must be opened from within the `scripts/` subtree so that `Path.cwd()` correctly resolves the project root.

### Stage 1 — h5ad creation (`create_h5ad/`)

One notebook (or R script) per study converts raw CellRanger output into a standardised `.h5ad` object and runs ambient RNA correction with **decontX**.

> Run the per-study R scripts before proceeding:
> ```bash
> Rscript preprocessing/01_empty_droplets.R (Sun_2020 only)
> Rscript preprocessing/02_decontX.R
> ```

---

### Stage 2 — Preprocessing (`notebooks/01_preprocessing.ipynb`)

Runs across all studies simultaneously.

- Cell QC filtering via `CellFilter` (MT/ribo/HB thresholds + count-vs-genes outlier detection)
- Doublet scoring:
  - **Scrublet** (Python, in-notebook)
  - **scDblFinder + scds** (R — run separately before proceeding):
    ```bash
    source /env/RStudio/autoload_scDblFinder_scds.sh
    Rscript preprocessing/03_doublet_scoring.R
    ```
- HCA **Tier 1 metadata** attachment (`TierOnedata` — reads per-study Excel files)

---

### Stage 3 — Batch analysis & harmonisation

| Notebook | What it does |
|---|---|
| `02_batch_analysis.ipynb` | Per-study concatenation, disease/BAT filtering, PCR + pseudobulk PCA + Cramér's V batch effect quantification |
| `03_harmonization.ipynb` | Maps study-specific cell type labels to a shared taxonomy (`harmonized_cell_type_cleaned`) used for semi-supervised integration |

---

### Stage 4 — Integration benchmarking

| Notebook | What it does |
|---|---|
| `04_integration_prep.ipynb` | Ambient RNA profiling; selects low-contamination reference batches for STACAS |
| `05_integration_benchmarks.ipynb` | Runs alternative integration methods (scVI, scANVI, scPoli, harmonypy) for benchmarking |
| `06_integration_evaluation.ipynb` | Scores integration quality (biological conservation + batch correction metrics via scib) |

---

### Stage 5 — Full atlas integration (STACAS)

Integration itself runs as standalone R scripts, not inside a notebook, because it operates on-disk across large batches.

```bash
# Split atlas into per-batch h5ad files
# (notebook 07 writes the files, then run the R script)
Rscript integration/STACAS_integration_ondisk.R
```

| Notebook | What it does |
|---|---|
| `07_integration_pre-annotation-event_prep.ipynb` | Splits atlas into per-batch `.h5ad` files; selects STACAS reference batches |
| `08_integration_STACAS_output_concat.ipynb` | Concatenates per-batch STACAS outputs into a single integrated object |
| `09_integration_pre-annotation-event_cleanup.ipynb` | Two-pass doublet/low-quality cluster removal from the integrated atlas |
| `10_integration_pre-annotation-event_prep_lineages.ipynb` | Subsets cell lineages for lineage-specific re-integration |

---

### Stage 6 — Expert annotation event (Cell Annotation Platform)

The cleaned atlas is uploaded to the **Cell Annotation Platform (CAP)** for collaborative expert annotation. Experts propose cell-type labels across Myeloid, Lymphoid, and All-cells objects.

| Notebook | What it does |
|---|---|
| `11_CAP_prep.ipynb` | Prepares `.h5ad` files for CAP upload (pre- and post-annotation event) |

---

### Stage 7 — Post-annotation event cleanup

| Notebook | What it does |
|---|---|
| `12a_post-annotation-event_cleanup.ipynb` | Distils annotation results into consensus labels |
| `12b–12e_post-annotation-event_cleanup.ipynb` | Iterative refinement: marker validation, lineage re-integration, final QC |
| `13_CAP_celltype_metadata.ipynb` | Attaches Cell Ontology terms, marker genes, rationale, and DOIs to every cell type; writes final CAP-ready `.h5ad` objects |

---

## Data flow

```
data/{StudyID}/h5ad_decontX/
  └─▶ results/preprocessing/filtered_low_quality_cells/{hash}/   QC-filtered
        └─▶ results/preprocessing/filtered_doublet_scored/{hash}/ + doublet scores
              └─▶ data/{StudyID}/h5ad_filtered_doublets_T1/        + Tier 1 metadata
                    └─▶ data/{StudyID}/h5ad_concat_all_healthy/    study concat (healthy WAT only)
                          └─▶ results/batch_analysis/{StudyID}/    PCR + PCA figures
                                └─▶ results/integration/datasets/core_atlas/  integrated atlas
```

---

## Hash-based approach

Every processing step is controlled by an explicit parameter dictionary. When a step completes, its parameters are fingerprinted with an MD5 hash and stored in a JSON registry (e.g. `all_runs_qc_parameters_with_hashes.json`). Output directories embed this hash, so different parameter sets coexist safely on disk without overwriting prior runs.

To reload outputs from a prior run in a downstream notebook:

```python
from utils.utils import get_matching_hashes, get_h5ad_files

matching_hashes = get_matching_hashes(json_path, **parameters)
h5ad_dict = get_h5ad_files(
    data_path=results_path,
    file_suffix="_QC-filtered.h5ad",
    matching_hashes=matching_hashes,
)
```

---

## Key modules

| Module | Class / function | Purpose |
|---|---|---|
| `utils/utils.py` | `get_matching_hashes`, `get_h5ad_files` | Hash-based output retrieval |
| `preprocessing/filter_low_quality_cells.py` | `CellFilter` | QC cell filtering |
| `batch_analysis/principal_component_regression_analysis.py` | `BatchAnalysis` | PCR scoring, pseudobulk PCA, Cramér's V |
| `metadata/Tier1Metadata.py` | `TierOnedata` | HCA Tier 1 metadata loader |

---

## Studies included

| Study ID | Published as |
|---|---|
| AlZaim_2024 | AlZaim_2026 |
| Emont_2022 | Emont_2022 |
| Gerhart-Hines_unpubl | Grothen_2026 |
| Hinte_2024 | Hinte_2024 |
| Jalkanen_unpubl | Jalkanen_2026 |
| Lazarescu_2025 | Lazarescu_2025 |
| Lumeng_unpubl | — |
| MacDougald_unpubl | — |
| Mandrup_unpubl | Loft_2026 |
| Massier_2023 | Massier_2023 |
| Mori_Boroni_Moraes_unpubl | — |
| NonoNankam_unpubl | — |
| Patti_unpubl | — |
| Reinisch_2025 | Reinisch_2025 |
| Rosen_unpubl | — |
| Schmidt_unpubl | — |
| Stener-Victorin_unpubl | — |
| Strieder-Barboza_unpubl | — |
| Sun_2020 | Sun_2020 |
| Tong_Liu_unpubl | — |
| Tseng_unpubl | — |
| Wang_2024 | Wang_2024 |

---

## Dependencies

**Python** (pinned versions used per notebook):
```
scanpy==1.11.2
anndata
scib==1.1.7
openpyxl==3.1.5
scikit-image==0.25.2
pandas
numpy
tqdm
```

**R** — five isolated environments managed by [renv](https://rstudio.github.io/renv/), one per pipeline stage.
Lockfiles with exact package versions are in [`envs/`](envs/README.md).

| Environment | Pipeline stage |
|---|---|
| `DropletUtils` | Empty-droplet filtering |
| `decontX` | Ambient RNA correction |
| `scDblFinder_scds` | Doublet scoring |
| `STACAS` | Atlas integration |
| `Seurat` | Post-integration UMAP generation |

To restore any R environment:
```r
install.packages("renv")
renv::restore(project = "envs/<env-name>")
```

**Python (conda)** — one environment for integration benchmarking (`scPoli_env`):
```bash
conda env create -f envs/scPoli_env/environment.yml
conda activate scPoli_env
```

---

## Contact

For questions about this repository, please contact the corresponding authors.
