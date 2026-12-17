# Nesting, downscaling, and coupling for a sub-region of ECCOFS

ECCOFS is the **East Coast Community Ocean Forecast System**, an operational, data-assimilative ocean model. This class project develops a method to easily build a subset of ECCOFS for any region inside its domain, and to run it as a nested [ROMS](https://www.myroms.org) model. Puerto Rico (PR) is the test case.

The longer-term goal is to couple the ocean subset to a regional WRF model for real-time prediction with a coupled ocean-atmosphere system, for example during extreme events such as hurricanes.

**Why start from ECCOFS?** ECCOFS already incorporates observations. A better estimate of the initial ocean state in the subset model should lead to better forecasts.

![ECCOFS domain and the Puerto Rico subset](figures/pr_subset_box.png)

*Left: the ECCOFS 3 km grid, with the PR subset in the red box. Right: the subset, 402 x 530 grid points. Axes are grid indices and colors are water depth.*

## Repository contents

| | Section | What it covers |
|---|---|---|
| 1 | README | This page |
| 2 | [Introduction and workflow](2_introduction_workflow/) | Workflow document, including notes on coupling and future work |
| 3 | [Code](3_code/) | [Master script](3_code/master_script/) and the [other Python functions](3_code/functions/) that went into it |
| 4 | [Analysis](4_analysis/) | [Hindcast run (Hurricane Erin)](4_analysis/hindcast_erin/) and [forecast run](4_analysis/forecast/) |
| 5 | [Validation](5_validation/) | [Hindcast vs. observations](5_validation/hindcast_vs_obs/) (CARICOOS buoys and gliders) and [forecast vs. observations](5_validation/forecast_vs_obs/) |

## The parent model: ECCOFS

| Component | Configuration |
|---|---|
| Horizontal resolution | 3 km forecast |
| Vertical grid | 50 terrain-following levels |
| Open boundaries | GLORYS analysis/forecast |
| Surface forcing | National Weather Service HRRR/GFS |
| Tides | TPXO tides and tidal potential |
| Rivers | GloFAS |
| Data assimilation | 6 km, using a large collection of satellite and in-situ observations |
| Forecast | Posted every day, 5 days into the future |

## Workflow

1. **Generate the input files** with the master script, `subset_eccofs.py`.
2. **Set the CPP options** to the same ones ECCOFS uses.
3. **Compile** ROMS.
4. **Update the ROMS input file** (`ocean.in`) to read the files from step 1. The master script does not make the surface forcing, so also point `ocean.in` to your atmospheric forcing files.
5. **Run** the model for the 5-day forecast.

### Master script

`subset_eccofs.py` reads ECCOFS output from the [NOAA Open Data Dissemination (NODD) bucket on AWS](https://noaa-nos-eccofs-pds.s3.amazonaws.com/index.html). Each ECCOFS cycle covers 8 days: 3 days of ocean analysis and 5 days of forecast. Only the part of each file inside the subset is extracted.

```bash
pip install numpy scipy xarray netCDF4 h5py h5netcdf

python subset_eccofs.py --xmin 597 --xmax 998 --ymin 89 --ymax 618 \
                        --date YYYYMMDD --app_name pr
```

- `--xmin`, `--xmax`, `--ymin`, `--ymax`: limits of the subset, as grid indices on the ECCOFS grid (counted from 0, inclusive). The values above are the PR subset.
- `--date`: date of the ECCOFS cycle, which is the first day of its analysis. The cycle must be available in the bucket.
- `--app_name`: name used in the output files.
- `--forecast 1`: skip the grid, tide, and nudging files, which don't change between runs of the same subset.

The script writes these files to `eccofs_pr_subset_files/`:

| File | Contents |
|---|---|
| `pr_grd.nc` | Grid |
| `pr_tid.nc` | Tides |
| `pr_nud.nc` | Nudging coefficients |
| `pr_ini_<date>.nc` | Initial condition |
| `pr_clm_<date>.nc` | Climatology |
| `pr_bdy_<date>.nc` | Boundary forcing |
| `pr_riv_<date>.nc` | Rivers |

## Test cases

| Run | Period (UTC) | Purpose |
|---|---|---|
| Hindcast | 15 to 23 August 2025 | Ocean response to Hurricane Erin, compared with observations |
| Forecast | 4 to 12 December 2026 | Test of the subset method with a recent ECCOFS cycle |

## Status

- [x] Method to build a subset of ECCOFS, demonstrated around Puerto Rico
- [x] Ocean hindcast for Hurricane Erin
- [x] Hindcast validated against concurrent CARICOOS observations
- [ ] Forecast compared with observations
- [ ] Coupled WRF-ROMS forecast using the real-time ECCOFS analysis/forecast

We have a coupled model for the PR application and are still learning how to configure it for other subsets. It will be added here when complete.
