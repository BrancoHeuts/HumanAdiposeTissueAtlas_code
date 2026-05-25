# Environments

## R environments

Each R subdirectory corresponds to one isolated environment managed by [renv](https://rstudio.github.io/renv/).
The `renv.lock` file pins every package and its version exactly as used in the pipeline.

| Environment | Used for | Key packages |
|---|---|---|
| `DropletUtils` | Empty-droplet filtering (`preprocessing/01_empty_droplets.R`) | DropletUtils 1.30.0 |
| `decontX` | Ambient RNA correction (`preprocessing/02_decontX.R`) | celda / decontX |
| `scDblFinder_scds` | Doublet scoring (`preprocessing/03_doublet_scoring.R`) | scDblFinder, scds |
| `STACAS` | Atlas integration (`integration/STACAS_integration_ondisk.R`) | STACAS, Seurat |
| `Seurat` | Post-integration UMAP generation | Seurat |

## Python environment

| Environment | Used for | Key packages |
|---|---|---|
| `scPoli_env` | Integration benchmarking (`notebooks/05_integration_benchmarks.ipynb`) | scarches 0.6.1, scvi-tools 1.3.3, jax 0.6.2, torch 2.8.0, scanpy 1.11.4 |

---

## Restoring an R environment

1. Install R (version listed in `renv.lock` under `"R": { "Version": ... }`)
2. Clone this repository
3. In R, from the repo root:

```r
install.packages("renv")
renv::restore(project = "envs/<env-name>")
```

This reinstalls all packages at the exact versions recorded in the lockfile.

---

## Restoring the Python (conda) environment

```bash
conda env create -f envs/scPoli_env/environment.yml
conda activate scPoli_env
```

---

## Activating an environment (on the original system)

Each environment ships with an `autoload.sh` script that writes the activation
commands to `~/.Rprofile`, making the environment the active one for the current
RStudio/R session:

```bash
source envs/<env-name>/autoload.sh
# then start RStudio or Rscript — the environment is loaded automatically
```

> **Note:** `autoload.sh` overwrites `~/.Rprofile` on each call, so only one
> environment can be active at a time. Source the appropriate script before
> running each pipeline stage.
