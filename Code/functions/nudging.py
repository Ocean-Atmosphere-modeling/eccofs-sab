import os
from datetime import datetime
import numpy as np
import xarray as xr
import xroms
from scipy.ndimage import uniform_filter

# --- Configuration & File Paths ---
grid_file = "/projects/f_omg_1/moa/eccofs/pr/grid/grd_pr3km_402x530.nc"
ic_file = "/projects/f_omg_1/moa/eccofs/pr/clm_and_bdy_erin/clm_avg_pr3km_402x530_erin_2025-08-15_12.nc"


nscale = 15  # roughly 7 coarse grid cells (width of nudging zone)
dt = 120     # model time step in seconds
ndtfast = 30 # fast time step factor from roms.in

nudg_file = f"test3_nud_pr3km_402x530_DT{dt}_Nf{nscale}.nc"

# --- Read Grid & IC via xroms (replaces roms_get_grid) ---
ds = xroms.open_netcdf(grid_file)

with xr.open_dataset(ic_file) as ds_ic:
    s_rho = ds_ic.sizes["s_rho"]
    s_rho_coord = ds_ic["s_rho"]

mask_rho = ds["mask_rho"].values
eta_rho, xi_rho = ds["h"].shape

# --- Pseudo-Diffusion from Open Boundaries ---
wrk = np.zeros((eta_rho, xi_rho), dtype=np.float64)
wrk[:, [0, -1]] = mask_rho[:, [0, -1]]
wrk[[0, -1], :] = mask_rho[[0, -1], :]

# Replicate MATLAB edge padding: wrk([1 1:end end], [1 1:end end])
wrk = np.pad(wrk, pad_width=1, mode="edge")

for _ in range(nscale**2):
    tmp = uniform_filter(wrk, size=3, mode="constant", cval=0.0)
    wrk = np.maximum(tmp, wrk)
    # Enforce zero on the north boundary (last row in eta_rho)
    wrk[-1, :] = 0.0

# Extract interior rho-point grid subset
wrk = wrk[1:-1, 1:-1]

# Force small interior values to exact zero (matches MATLAB eps('single'))
nought = np.finfo(np.float32).eps
wrk[wrk <= nought] = 0.0

# Normalize to [0, 1] and apply land/sea mask
max_val = np.max(wrk)
if max_val > 0:
    wrk = wrk / max_val

# Wrap as plain DataArrays without xroms index coordinates
nudg2D = xr.DataArray(
    wrk * mask_rho,
    dims=("eta_rho", "xi_rho"),
)

# Broadcast 2D nudging field across vertical s_rho levels (using integer size, not s_rho_coord)
nudg3D = nudg2D.expand_dims(s_rho=s_rho)

# --- Compute Inverse Nudging Time Scales (day^-1) ---
dtdays = dt / 86400.0
gamma3D = 1.0 / (10.0 * dtdays)
gamma2D = 1.0 / (10.0 * (dtdays / ndtfast))

# --- Build Output Dataset ---
script_path = os.path.abspath(__file__) if "__file__" in globals() else "nudg_pr_in_eccofs.py"
date_str = datetime.now().strftime("%Y-%m-%d")

ds_out = xr.Dataset(
    data_vars={
        "spherical": xr.DataArray(
            np.int32(1),
            attrs={
                "long_name": "grid type logical switch",
                "flag_values": np.array([0, 1], dtype=np.int32),
                "flag_meanings": "Cartesian spherical",
            },
        ),
        "lon_rho": xr.DataArray(
            ds["lon_rho"].values.astype(np.float64),
            dims=("eta_rho", "xi_rho"),
            attrs={
                "long_name": "longitude of RHO-points",
                "units": "degree_east",
                "standard_name": "longitude",
            },
        ),
        "lat_rho": xr.DataArray(
            ds["lat_rho"].values.astype(np.float64),
            dims=("eta_rho", "xi_rho"),
            attrs={
                "long_name": "latitude of RHO-points",
                "units": "degree_north",
                "standard_name": "latitude",
            },
        ),
        "M2_NudgeCoef": (gamma2D * nudg2D).astype(np.float64).assign_attrs(
            long_name="2D momentum inverse nudging coefficients",
            units="day-1",
            coordinates="xi_rho eta_rho ",
        ),
        "M3_NudgeCoef": (gamma3D * nudg3D).astype(np.float64).assign_attrs(
            long_name="3D momentum inverse nudging coefficients",
            units="day-1",
            coordinates="xi_rho eta_rho s_rho ",
        ),
        "temp_NudgeCoef": (gamma3D * nudg3D).astype(np.float64).assign_attrs(
            long_name="temp inverse nudging coefficients",
            units="day-1",
            coordinates="xi_rho eta_rho s_rho ",
        ),
        "salt_NudgeCoef": (gamma3D * nudg3D).astype(np.float64).assign_attrs(
            long_name="salt inverse nudging coefficients",
            units="day-1",
            coordinates="xi_rho eta_rho s_rho ",
        ),
       "tracer_NudgeCoef": xr.full_like(
            nudg3D, fill_value=9.969209968386869e+36, dtype=np.float64
        ).assign_attrs(
            long_name="generic tracer inverse nudging coefficients",
            units="day-1",
            coordinates="xi_rho eta_rho s_rho ",
        ),
    },
    attrs={
        "type": "Nudging Coeffcients file",
        "title": "Hurricane Dorian test case nested in 3-km ECCOFS",
        "history": f"Created by J. Zavala {date_str} for {grid_file} using {script_path}",
        "grd_file": grid_file,
        "comment1": (
            f"Using very stiff perimeter 3D nudging time scale of {1.0 / (dtdays * gamma3D):.0f} "
            "times delta-t and M2/2D time scale further reduced by NDTFAST"
        ),
    },
)

# --- Write NetCDF File ---
encoding = {var: {"_FillValue": None} for var in ds_out.data_vars}
ds_out.to_netcdf(nudg_file, format="NETCDF4", encoding=encoding)
print(f"Successfully wrote {nudg_file}")
