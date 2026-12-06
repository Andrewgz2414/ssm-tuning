"""Parameter space and multi-dataset loss for tuning the SSM triangles.

Each triangle (tag) has three parameters, in this order in the parameter vector x:
nu0 [cm-1], l [cm-1] and log10(kappa0 [m2 kg-1]). The optimizers work in [0, 1] units
of the bounds below; scripts/run_tuning.py does that mapping.

The loss of a triangle set is the mean of the per-dataset C over the datasets used
(CKDMIP, RFMIP, RCE by default), one weight per dataset so that RFMIP's many columns
do not dominate.
"""

import os

import numpy as np
from pyrte_rrtmgp.rrtmgp.data_files import REF, GasOpticsFiles, get_cache_dir
from pyrte_rrtmgp.ssm.gas_optics import SSM_CP26, SSM_W26

from .loss import WEIGHTS, ssm_loss

BASES = {"W26": SSM_W26, "CP26": SSM_CP26}  # published triangle sets: Williams 2026, Czarnecki & Pincus 2026
DATASETS = {"ckdmip": "ckdmip-states.nc", "rfmip": "rfmip-states.nc", "rce": "rce-states.nc"}

# Train/test split by profile, not by column: the variants of a profile group share T, h2o and o3,
# so a column-level split would leak. Profile groups: each CKDMIP evaluation set, all RFMIP
# experiments together, both RCE variants together.
TEST_FRACTION = 0.5  # share of the profiles of each profile group held out for testing
SPLIT_SEED = 0

# The RRTMGP LW_G256 file once pyrte_rrtmgp has unpacked its data archive. Loading it by this path
# instead of by name avoids re-extracting the archive into the shared cache on every start, which
# breaks jobs that start at the same moment (they read half-written files).
RRTMGP_FILE = os.path.join(get_cache_dir(), f"rrtmgp-data-{REF.removeprefix('v')}", GasOpticsFiles.LW_G256.value)

NU0_BOUNDS = {  # nu0 [cm-1], about one grid spacing (73.75) or more around the defaults
    "co2": (590.0, 745.0),
    "h2o-rot": (0.0, 300.0),
    "h2o-vr": (1400.0, 1800.0),
    "h2o-cont": (400.0, 1000.0),
}
L_BOUNDS = {  # l [cm-1]
    "co2": (2.0, 60.0),
    "h2o-rot": (20.0, 200.0),
    "h2o-vr": (20.0, 200.0),
    "h2o-cont": (100.0, 1000.0),
}
LOG_KAPPA0_BOUNDS = (-2.0, 4.0)  # log10(kappa0 [m2 kg-1])
NU0_GRID_SPACING = 73.75  # spacing of the SSM's 41-point wavenumber grid, 50-3000 cm-1

# optimizer settings
DE_POPSIZE, DE_MAXITER = 15, 200
DIRECT_MAXFUN = 20000
CMA_SIGMA0 = 0.2  # initial CMA-ES step size, as a fraction of the bound width
SLICE_POINTS, SLICE_LOCAL_POINTS = 41, 21  # sensitivity slices: over the bounds, near the final value


def to_triangles(x: np.ndarray, base):
    """Copy of `base` with x = [nu0, l, log10 kappa0] per tag (in tag order) filled in."""
    tri = base.copy(deep=True)
    for i, tag in enumerate(base["tags"].values):
        tri["triangles"].loc[tag, "nu0"] = x[3 * i]
        tri["triangles"].loc[tag, "l"] = x[3 * i + 1]
        tri["triangles"].loc[tag, "kappa0"] = 10 ** x[3 * i + 2]
    return tri


def evaluate(tri, atms, refs, weights=WEIGHTS) -> dict:
    """Loss C with the f coefficients `weights` and its RMSE terms for triangle set
    `tri`, each the mean over the data sets in `atms` (equal weight per data set),
    plus C of every data set (C_<name>) and C with the paper's weights (C_paper)."""
    per = {s: ssm_loss(tri, atms[s], refs[s])[1] for s in atms}  # unweighted RMSE terms
    c = {s: sum(weights[k] * t[k] for k in WEIGHTS) for s, t in per.items()}
    terms = {k: float(np.mean([t[k] for t in per.values()])) for k in WEIGHTS}
    return {"C": float(np.mean(list(c.values()))), **terms,
            "C_paper": float(sum(WEIGHTS[k] * terms[k] for k in WEIGHTS)),
            **{f"C_{s}": float(v) for s, v in c.items()}}
