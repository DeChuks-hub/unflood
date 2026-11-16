"""GloFAS historical reanalysis discharge (the second, independent inflow estimate).

GloFAS (Global Flood Awareness System, Copernicus Emergency Management Service) runs the
LISFLOOD hydrological model on a 0.05 degree grid, forced by ERA5. Access needs a free account
on the Early Warning Data Store (EWDS) and acceptance of the CEMS-FLOODS licence on the dataset
page. The user creates the account and writes %USERPROFILE%\\.cdsapirc themselves:

    url: https://ewds.climate.copernicus.eu/api
    key: <the personal access token shown on your EWDS profile page>

The request below follows the API schema checked on 15 Nov 2026. If EWDS changes it, compare
with the "API request" box on
https://ewds.climate.copernicus.eu/datasets/cems-glofas-historical, which shows the exact
parameter names for the current system version.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from ambaliya.paths import raw_dir

DATASET = "cems-glofas-historical"
AREA = [8.35, 6.45, 7.40, 7.60]  # north, west, south, east: the domain plus the Benue reach


def request(year: int, months: list[int], system_version: str = "version_5_0") -> dict:
    """Request body, with parameter names checked against the EWDS API's published schema
    (https://ewds.climate.copernicus.eu/api/retrieve/v1/processes/cems-glofas-historical,
    15 Nov 2026)."""
    return {
        "system_version": [system_version],
        "hydrological_model": ["lisflood"],
        "product_type": ["consolidated"],
        "timespan": ["time_mean"],
        "variable": ["average_river_discharge_in_the_last_24_hours"],
        "year": [str(year)],
        "month": [f"{m:02d}" for m in months],
        "day": [f"{d:02d}" for d in range(1, 32)],
        "data_format": "netcdf",
        "download_format": "unarchived",
        "area": AREA,
    }


def target(year: int, system_version: str = "version_5_0") -> Path:
    return raw_dir() / "glofas" / f"glofas_{system_version}_{year}_lokoja.nc"


def fetch(year: int = 2022, months=(8, 9, 10, 11), system_version: str = "version_5_0") -> Path:
    """Download one year of daily discharge over AREA (a few MB at most)."""
    import cdsapi  # installed with the user's OK on 15 Nov 2026

    out = target(year, system_version)
    if out.exists():
        return out
    out.parent.mkdir(parents=True, exist_ok=True)
    client = cdsapi.Client()
    client.retrieve(DATASET, request(year, list(months), system_version), str(out))
    return out


def series_near(path: Path, lon: float, lat: float, radius: float = 0.1):
    """Daily discharge of the main river near (lon, lat): the grid cell within ``radius``
    degrees with the largest mean flow (on a 0.05 degree grid the river may sit one cell
    away from the point). Returns (dates, discharge m^3/s, (lon, lat) of the cell)."""
    import netCDF4

    with netCDF4.Dataset(path) as ds:
        var = next(v for v in ds.variables.values() if v.ndim == 3)
        names = {d.lower(): d for d in ds.variables}
        lons = ds.variables[names.get("longitude", names.get("lon"))][:]
        lats = ds.variables[names.get("latitude", names.get("lat"))][:]
        tname = next(n for n in ds.variables if n.lower() in ("valid_time", "time"))
        tvar = ds.variables[tname]
        times = netCDF4.num2date(tvar[:], tvar.units)
        q = np.asarray(var[:], dtype=float)
    jj = np.flatnonzero(np.abs(lats - lat) <= radius)
    ii = np.flatnonzero(np.abs(lons - lon) <= radius)
    block = q[:, jj][:, :, ii]
    mean = np.nanmean(block, axis=0)
    j, i = np.unravel_index(np.nanargmax(mean), mean.shape)
    dates = np.array([np.datetime64(t.strftime("%Y-%m-%d")) for t in times])
    return dates, block[:, j, i], (float(lons[ii[i]]), float(lats[jj[j]]))
