#!/bin/bash

echo "Sys.setenv(RENV_PATHS_CACHE = '/work/Branco/env/RStudio/Seurat/renv/cache')" > ~/.Rprofile
echo "renv::load(project = '/work/Branco/env/RStudio/Seurat')" >> ~/.Rprofile