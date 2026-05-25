# R Environments

Each subdirectory corresponds to one isolated R environment managed by [renv](https://rstudio.github.io/renv/).
The `renv.lock` file pins every package and its version exactly as used in the pipeline.

| Environment | Used for | Key packages |
|---|---|---|
| `DropletUtils` | Empty-droplet filtering (`preprocessing/01_empty_droplets.R`) | DropletUtils 1.30.0 |
| `decontX` | Ambient RNA correction (`preprocessing/02_decontX.R`) | celda / decontX |
| `scDblFinder_scds` | Doublet scoring (`preprocessing/03_doublet_scoring.R`) | scDblFinder, scds |
| `STACAS` | Atlas integration (`integration/STACAS_integration_ondisk.R`) | STACAS, Seurat |
| `Seurat` | Post-integration UMAP generation | Seurat |

---

## Restoring an environment

1. Install R (version listed in `renv.lock` under `"R": { "Version": ... }`)
2. Clone this repository
3. In R, from the repo root:

```r
install.packages("renv")
renv::restore(project = "envs/<env-name>")
```

This reinstalls all packages at the exact versions recorded in the lockfile.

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
