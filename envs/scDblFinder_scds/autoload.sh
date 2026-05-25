#!/bin/bash

echo "Sys.setenv(RENV_PATHS_CACHE = '/work/Branco/env/RStudio/scDblFinder_scds/renv/cache')" > ~/.Rprofile
echo "renv::load(project = '/work/Branco/env/RStudio/scDblFinder_scds')" >> ~/.Rprofile