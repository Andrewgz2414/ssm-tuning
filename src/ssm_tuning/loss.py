"""Loss of the RTE simple spectral model (SSM) against a reference, with the cost
function of Czarnecki & Brath 2026 (Eq. 3), without the DDQ parts:

    C = f0 RMSE(F) + f1 RMSE(H) + f2 RMSE(Forcing_co2),   paper: f0 = 0.15, f1 = f2 = 1

  F        net LW flux profile, down - up                  [W m-2]
  H        heating rate from F                             [K day-1]
  Forcing  TOA forcing  F_TOA(present) - F_TOA(8 x co2)    [W m-2]

The paper's other forcing terms (ch4, n2o, o3, cfc11, cfc12) are left out: the LW
SSM includes only h2o and co2, so its forcing by those gases is zero.

The reference is RTE-RRTMGP LW_G256. Any source (e.g. line-by-line) that gives the
same dict as radiative_quantities() can replace it.

`ssm_loss(triangles, atm, ref)` is the function to minimise when tuning the triangle
parameters; `triangles` is a Dataset in the SSM_W26 / SSM_CP26 layout.

  usage:  python -m ssm_tuning.loss     (C of the default triangles on CKDMIP, by variant)
"""

import os

import numpy as np
import xarray as xr

import pyrte_rrtmgp.rte as rte  # noqa: F401  (registers the .rte accessor)
from pyrte_rrtmgp.rrtmgp import GasOptics as GasOptics_rrtmgp
from pyrte_rrtmgp.rrtmgp.data_files import GasOpticsFiles

try:
    from pyrte_rrtmgp.ssm import GasOptics as GasOptics_ssm
    from pyrte_rrtmgp.ssm.gas_optics import SSM_CP26, SSM_W26
except ModuleNotFoundError as err:
    if err.name != "pyrte_rrtmgp.ssm":
        raise
    raise ImportError(
        "ssm_tuning needs the pyRTE-RRTMGP build with the SSM module (pyrte_rrtmgp.ssm). "
        "The release on PyPI/conda-forge does not have it yet; install the pinned commit, see README.md, 'Install'."
    ) from err

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")  # the three rte-examples state files
STATES = os.path.join(DATA_DIR, "ckdmip-states.nc")
GASES = ["h2o", "co2", "o3", "ch4", "n2o", "cfc11", "cfc12", "n2", "o2", "co"]

G = 9.81  # gravity [m s-2]
CP = 1004.0  # specific heat of dry air [J kg-1 K-1]
SCALING = 3600 * 24  # K s-1 -> K day-1
PERTURBATION = 8.0  # forcing is computed for 8 x the gas

FORCING_GASES = ["co2"]  # gases of the paper's forcing terms that the SSM includes
WEIGHTS = {"flux": 0.15, "heating": 1.0, "forcing_co2": 1.0}  # paper's f coefficients


def load_states(path: str = STATES, prefix: str = "") -> xr.Dataset:
    """Variants of the state file `path` (default CKDMIP; also rfmip-/rce-states.nc)
    whose name starts with `prefix` (default: all), concatenated along col
    (variant-major), col first. E.g. prefix="evaluation1".

    Pressures and gases are broadcast to (variant, layer/level, col) first so every
    variable carries col; the variant names (expt_names, or the variant index if the
    file has none) are kept in attrs["variants"]. Gases of GASES the file lacks (cfc11
    and cfc12 in RCE) are left out.
    """
    ds = xr.open_dataset(path, engine="netcdf4")
    names = ([str(n).replace("ckdmip_", "").replace("_concentrations", "").removesuffix(".nc")
              for n in ds.expt_names.values] if "expt_names" in ds
             else [str(v) for v in range(ds.sizes["variant"])])
    keep = [i for i, n in enumerate(names) if n.startswith(prefix)]
    ds, names = ds.isel(variant=keep), [names[i] for i in keep]
    gases = [g for g in GASES if g in ds]
    ds = ds[["pres_level", "pres_layer", "temp_level", "temp_layer",
             "surface_temperature", "surface_emissivity", *gases]]
    ds = ds.assign(
        pres_level=ds.pres_level.broadcast_like(ds.temp_level),
        pres_layer=ds.pres_layer.broadcast_like(ds.temp_layer),
        **{g: ds[g].broadcast_like(ds.temp_layer) for g in gases},
    )
    atm = xr.concat([ds.isel(variant=v) for v in range(ds.sizes["variant"])], dim="col")
    return atm.transpose("col", ...).load().assign_attrs(variants=names)


def radiative_quantities(gas_optics, atm: xr.Dataset) -> dict:
    """Net flux (down - up) [W m-2] and heating rate [K day-1], both (level, col),
    and 8x TOA forcing per gas in FORCING_GASES [W m-2], shape (col,)."""
    fluxes = {}
    for case in ["present", *FORCING_GASES]:
        state = atm if case == "present" else atm.assign({case: atm[case] * PERTURBATION})
        optics = gas_optics.compute(state, add_to_input=False)
        f = xr.merge([optics, state.surface_emissivity]).rte.solve(add_to_input=False)
        fluxes[case] = (f.lw_flux_down - f.lw_flux_up).transpose("level", "col").values

    flux = fluxes["present"]
    pres = atm.pres_level.transpose("level", "col").values
    toa = int(np.argmin(pres[:, 0]))
    heating = -SCALING * np.gradient(flux, axis=0) * G / np.gradient(pres, axis=0) / CP

    out = {"flux": flux, "heating": heating}
    out.update({f"forcing_{g}": flux[toa] - fluxes[g][toa] for g in FORCING_GASES})
    return out


def ssm_loss(triangles: xr.Dataset, atm: xr.Dataset, ref: dict, pref: float | None = None) -> tuple[float, dict]:
    """Cost C (paper weights) and its unweighted RMSE terms of the SSM with the given triangle parameters."""
    est = radiative_quantities(GasOptics_ssm(spectral_data=triangles, pref=pref), atm)
    terms = {k: float(np.sqrt(np.mean((est[k] - ref[k]) ** 2))) for k in WEIGHTS}
    return sum(WEIGHTS[k] * terms[k] for k in WEIGHTS), terms


if __name__ == "__main__":
    atm = load_states()
    names = atm.attrs["variants"]
    ref = radiative_quantities(GasOptics_rrtmgp(gas_optics_file=GasOpticsFiles.LW_G256), atm)
    ests = {name: radiative_quantities(GasOptics_ssm(spectral_data=tri), atm)
            for name, tri in [("SSM_W26", SSM_W26), ("SSM_CP26", SSM_CP26)]}

    print(f"CKDMIP: {len(names)} variants, {atm.sizes['col']} columns, "
          f"{atm.sizes['level']} levels; reference RTE-RRTMGP LW_G256")
    print("C = " + " + ".join(f"{w} RMSE({k})" for k, w in WEIGHTS.items()) + "\n")

    results = {name: ssm_loss(tri, atm, ref) for name, tri in [("SSM_W26", SSM_W26), ("SSM_CP26", SSM_CP26)]}
    print(f"{'':<28}" + "".join(f"{n:>12}" for n in ests))
    print(f"{'C':<28}" + "".join(f"{c:>12.4f}" for c, _ in results.values()))
    for k, unit in zip(WEIGHTS, ["W m-2", "K day-1", "W m-2"]):
        print(f"{f'RMSE {k} [{unit}]':<28}" + "".join(f"{t[k]:>12.4f}" for _, t in results.values()))
    print(f"{'mean forcing_co2 [W m-2]':<28}"
          + "".join(f"{e['forcing_co2'].mean():>12.4f}" for e in ests.values())
          + f"   (reference {ref['forcing_co2'].mean():.4f})")

    print("\nC by variant")
    n = atm.sizes["col"] // len(names)
    for i, variant in enumerate(names):
        sub = {k: v[..., i * n:(i + 1) * n] for k, v in ref.items()}
        print(f"  {variant:<26}"
              + "".join(f"{ssm_loss(tri, atm.isel(col=slice(i * n, (i + 1) * n)), sub)[0]:>12.4f}"
                        for tri in (SSM_W26, SSM_CP26)))
