"""
This module is imported by all other visualization modules to ensure consistent
figure style and format across the pipeline. It sets scanpy's global figure
parameters on import, so any module that imports it inherits these settings.
"""

import scanpy as sc

sc.settings.verbosity = 0
sc.settings.set_figure_params(
    dpi=80,
    facecolor="white",
    frameon=False,
)

figure_format = "svg"
