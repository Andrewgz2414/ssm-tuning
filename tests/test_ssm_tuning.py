"""Regression tests against a stored tuning run, on the RCE test profiles only (a few seconds).

The stored run is results/ratio_sweep/W26_multistart_s0_r6.67_lam0_b15000 (made on the Ginsburg cluster with the same
pyRTE-RRTMGP commit). The first use downloads the RRTMGP data (about 100 MB) into pyrte_rrtmgp's cache.

  usage:  pytest
"""

import json
import os
import subprocess
import sys

import numpy as np

from pyrte_rrtmgp.rrtmgp import GasOptics as GasOptics_rrtmgp
from pyrte_rrtmgp.rrtmgp.data_files import GasOpticsFiles
from ssm_tuning.loss import DATA_DIR, load_states, radiative_quantities
from ssm_tuning.tune import BASES, DATASETS, RRTMGP_FILE, evaluate, to_triangles

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STORED = json.load(open(os.path.join(REPO, "results", "ratio_sweep", "W26_multistart_s0_r6.67_lam0_b15000_runs.json")))

# RCE test profiles of the stored split, and their RRTMGP reference
atm = load_states(os.path.join(DATA_DIR, DATASETS["rce"]))
n_prof = atm.sizes["col"] // len(atm.attrs["variants"])
test = {"rce": atm.isel(col=sorted(i * n_prof + p for i in range(len(atm.attrs["variants"]))
                                   for p in STORED["split"]["test_profiles"]["rce"]["rce"]))}
rrtmgp = (GasOptics_rrtmgp(file_path=RRTMGP_FILE) if os.path.isfile(RRTMGP_FILE)
          else GasOptics_rrtmgp(gas_optics_file=GasOpticsFiles.LW_G256))
ref = {"rce": radiative_quantities(rrtmgp, test["rce"])}


def test_to_triangles_round_trip():
    base = BASES["CP26"]
    x = np.ravel([[float(base.triangles.loc[t, "nu0"]), float(base.triangles.loc[t, "l"]),
                   np.log10(float(base.triangles.loc[t, "kappa0"]))] for t in base["tags"].values])
    np.testing.assert_allclose(to_triangles(x, base)["triangles"].values, base["triangles"].values, rtol=1e-12)


def test_default_triangles_match_stored_score():
    e = evaluate(BASES["W26"], test, ref, STORED["weights"])
    np.testing.assert_allclose(e["C_rce"], STORED["test_default"]["C_rce"], rtol=1e-9)


def test_stored_final_parameters_match_stored_score():
    e = evaluate(to_triangles(np.array(STORED["x_final"]), BASES["W26"]), test, ref, STORED["weights"])
    np.testing.assert_allclose(e["C_rce"], STORED["test_final"]["C_rce"], rtol=1e-9)


def test_driver_short_run_improves_on_default(tmp_path):
    subprocess.run([sys.executable, os.path.join(REPO, "scripts", "run_tuning.py"), "--datasets", "rce",
                    "--budget", "30", "--out", str(tmp_path)], check=True, capture_output=True)
    d = json.load(open(tmp_path / "W26_multistart_s0_r6.67_lam0_rce_b30_runs.json"))
    assert d["datasets"] == ["rce"]
    assert d["split"]["test_profiles"] == STORED["split"]["test_profiles"]  # the split does not depend on --datasets
    assert d["runs"][-1]["train"]["C"] < d["runs"][0]["train"]["C"]


def test_hard_constraint_keeps_published_nu0(tmp_path):
    # start from a run with nu0 free (CO2 nu0 near 625): hard must still use the published 667 and 1600
    start = os.path.join(REPO, "results", "ratio_sweep", "W26_multistart_s0_r6.67_lam0_b15000_runs.json")
    subprocess.run([sys.executable, os.path.join(REPO, "scripts", "run_tuning.py"), "--datasets", "rce", "--budget", "30",
                    "--constraint", "hard", "--start", start, "--out", str(tmp_path)], check=True, capture_output=True)
    d = json.load(open(tmp_path / "W26_multistart_s0_r6.67_lam0_fixed-nu0_co2-nu0_h2o-vr_rce_b30_runs.json"))
    x = dict(zip(d["parameters"], d["x_final"]))
    assert (d["constraint"], x["nu0_co2"], x["nu0_h2o-vr"]) == ("hard", 667.0, 1600.0)
