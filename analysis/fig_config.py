"""Colours and labels shared by every figure script in analysis/, so an entity keeps its colour across figures."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap, LogNorm

from helpers import entity_colors

SETS = ["W26", "CP26"]
SET_COLORS = entity_colors(SETS)  # W26 blue, CP26 vermillion (Okabe-Ito)
DATASET_COLORS = entity_colors(["ckdmip", "rfmip", "rce"], palette=["#009E73", "#CC79A7", "#E69F00"])

# weight ratio f1/f0 (heating over flux): ordinal, light = flux-heavy, dark = heating-heavy
RATIO_CMAP = ListedColormap(plt.get_cmap("viridis_r")(np.linspace(0.12, 1.0, 256)))  # without the palest yellow
RATIO_NORM = LogNorm(0.4, 70)
PAPER_RATIO = 1 / 0.15

# nu0 penalty strength lambda: marker shape (the colour carries the ratio)
LAMBDA_MARKERS = {0.0: "o", 0.001: "v", 0.003: "<", 0.01: ">", 0.03: "^", 0.1: "s", 0.3: "D", 1.0: "P"}

QUANTITY_LABELS = {  # axis labels of the three loss terms
    "flux": "net flux",
    "heating": "heating rate",
    "forcing_co2": "8xCO$_2$ forcing",
}
QUANTITY_UNITS = {"flux": "W m$^{-2}$", "heating": "K day$^{-1}$", "forcing_co2": "W m$^{-2}$"}
METRIC_LABELS = {"rmse": "RMSE", "mae": "MAE", "bias": "bias", "p50": "median |error|", "p95": "95th pct |error|",
                 "std": "error std", "skill_mse": "1 - MSE skill", "skill_mae": "1 - MAE skill"}

DEFAULT_COLOR = "0.45"  # the published (untuned) triangles
