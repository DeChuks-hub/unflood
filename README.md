# Ambaliya

An open 2D flood model for Nigerian rivers. Its numerics are verified against exact solutions, and it is validated
against satellite radar on the 2022 flood at Lokoja, where the Niger and the Benue meet.

> *Ambaliya* is a working name: it is Hausa for "flood". Status: November 2026, research code under active development.

## Why

In 2022, floods in Nigeria killed 662 people and displaced 2.43 million, according to the National Emergency
Management Agency. Lokoja, at the confluence of the country's two largest rivers, was among the worst-hit places.
Open, tested flood models that anyone can run and check are still rare for Nigerian rivers.

## What it does

1. **Solves the 2D shallow-water equations** with first-order finite volumes: HLL fluxes, hydrostatic
   reconstruction (well-balanced and positivity-preserving), semi-implicit Manning friction, wet/dry fronts, and
   discharge, stage and normal-depth boundaries.
2. **Runs fast** in a C++17/OpenMP core behind a Python interface. The core reproduces the Python reference
   **bit for bit** on the frictionless verification cases (to round-off once cube roots and powers enter), on
   any number of threads.
3. **Checks itself** against exact solutions: lake at rest, Stoker and Ritter dam breaks, Thacker's oscillating
   bowl, steady flow over a bump and uniform flow at Manning's normal depth ([verification](docs/verification.md)).
4. **Compares with what satellites saw** in 2022: Sentinel-1 radar flood maps, processed here from the raw scenes,
   including a terrain correction of the radar geometry.
5. **Treats calibration as an inverse problem:** the unknown river bed is estimated from satellite-observed water
   levels, and roughness and inflow by a grid search, with images held back for validation.

![Sentinel-1 radar and the observed flood](figures/lokoja_observation.png)

## Results

**Verification.** Lake at rest held to ~1e-15 m/s; mass conserved to 1e-13; convergence order ~0.8 with shocks and
dry fronts and ~1.0 on smooth flows; Manning's normal depth within 1 %; moving wet/dry fronts in 2D converge.

![Convergence](figures/convergence.png)

**Validation at Lokoja (2022).** Critical Success Index (CSI; 1 is perfect) and bias (above 1 means too much flooding)
against the Sentinel-1 flood maps, 360 m grid unless stated. Normal river water is not scored.

| Configuration | 19 Sep | 13 Oct (calibration) | 25 Oct (validation) | 6 Nov (validation) |
|---|---|---|---|---|
| As set up (GEOGloWS discharge, land-cover roughness) | CSI 0.22, bias 4.5 | CSI 0.48, bias 2.0 | CSI 0.40, bias 2.5 | CSI 0.07, bias 13.7 |
| River bed inverted from the 19 Sep water levels | CSI 0.26, bias 3.8 | CSI 0.52, bias 1.6 | CSI 0.48, bias 1.5 | CSI 0.12, bias 6.5 |
| Calibrated on 13 Oct (discharge x0.6, floodplain roughness x0.5) | CSI 0.26, bias 3.6 | CSI 0.52, bias 1.6 | CSI 0.47, bias 1.8 | CSI 0.10, bias 9.3 |
| As set up, with the GLO-30 DEM instead of FABDEM | CSI 0.22, bias 4.5 | CSI 0.49, bias 2.0 | CSI 0.40, bias 2.4 | CSI 0.07, bias 13.6 |
| Calibrated settings on a 180 m grid (resolution check) | CSI 0.32, bias 3.0 | CSI 0.52, bias 1.4 | CSI 0.48, bias 1.6 | CSI 0.15, bias 6.3 |

![Hits, misses and false alarms](figures/lokoja_validation.png)

What this shows, honestly:
- **At the flood peak the model finds 88 % of the observed flood (CSI 0.52) but floods too much.** The false alarms
  sit in the broad backswamp between the two rivers. **It fails on the recession:** by 6 November the satellite
  shows the floodplains emptying while the model keeps them wet.
- **The diagnosis** ([docs/METHOD.md](docs/METHOD.md#7-lokoja-what-we-found-diagnosis-in-order)) found simulated
  water levels 5-7 m above the levels the satellite observed. Two model-geometry defects were found and fixed: a
  fragmented burned channel and one-cell "staircase" channels. The unknown river bed was then estimated from the
  satellite water levels as an inverse problem.
- **Two independent calibrations agree:** the bed fitted to 19 Sep water levels and the discharge and roughness fitted
  to 13 Oct flood extent both score CSI 0.52 at the peak and ~0.47 on the held-out 25 Oct.
- **Equifinality, made visible:** across 15 discharge and roughness settings the peak CSI only ranges from 0.47 to
  0.52 ([figure](figures/calibration_grid.png)). Flood extent barely constrains these parameters; water levels do.
- **The prime suspect is the inflow:** with a plausible river bed, the observed levels need 50-70 % of the GEOGloWS
  discharge. GloFAS, an independent reanalysis, will test that next.

![Water levels along the rivers](figures/lokoja_levels.png)

**Performance.** On a 512 x 512 test grid, Python manages 1.5 million cell-updates per second and the C++ core 15.7
on one thread and 54 on twelve (35x). Skipping dry land, which is exact, makes the real Lokoja case another 3.6x
faster: a 72-day flood season takes 14 minutes on the 180 m grid (135,000 cells, 922,000 time steps). On
1536 x 1536 cells the parallel speed-up levels off near 3x. This laptop has 2 fast and 8 slow cores, so dynamic
scheduling beats static scheduling, and the 15 W chip lowers its clock when every core is busy.

![Strong scaling](figures/scaling.png)

## Reproduce

Windows 11 with Python 3.11+ and Visual Studio 2022 Build Tools (or Linux with GCC):

    python -m venv .venv
    .venv\Scripts\python -m pip install -e ".[dev,geo]"     # builds the C++ core
    .venv\Scripts\python -m pytest                          # the verification suite
    .venv\Scripts\python scripts\verify.py                  # verification figures
    .venv\Scripts\python scripts\benchmark.py               # performance figures

The real case downloads about 1.9 GB of public data (no accounts) to `D:\ambaliya-data` (set `AMBALIYA_DATA` to
change it):

    .venv\Scripts\python scripts\fetch_static_data.py
    .venv\Scripts\python scripts\fetch_discharge.py
    .venv\Scripts\python scripts\fetch_sentinel1.py
    .venv\Scripts\python scripts\lokoja_run.py --dx 360          # one flood season in a few minutes
    .venv\Scripts\python scripts\lokoja_calibrate_grid.py        # 15 seasons, calibration and validation

## Repository

| Path | What |
|---|---|
| `src/ambaliya/kernels.py` | the three key numerical kernels: HLL flux, hydrostatic reconstruction, CFL time step |
| `src/ambaliya/solver1d.py`, `solver2d.py` | Python reference solvers |
| `cpp/` | C++17/OpenMP core, pybind11 bindings, C++ unit tests |
| `src/ambaliya/data/` | downloads: DEMs, land cover, surface water, GEOGloWS, Sentinel-1, GloFAS |
| `src/ambaliya/lokoja.py`, `calibrate.py`, `floodmap.py`, `metrics.py` | the real case, inversion, radar flood mapping, scores |
| `tests/` | verification and unit tests (`pytest`); `--kernels=mine` runs them on `exercises/my_kernels.py` |
| `docs/` | [method](docs/METHOD.md), [decisions](docs/decisions.md), [data and licences](docs/DATA.md), [plan](docs/PLAN.md) |

## Limitations

First-order accuracy (smeared fronts); no infiltration or evaporation; unknown channel bathymetry; discharge from
global reanalyses, not gauges; radar misses floods under trees and among buildings; a 90 m or coarser grid does not
resolve levees and roads. Each is discussed in [docs/METHOD.md](docs/METHOD.md#8-known-limitations).

## Data and licences

Code: MIT. Data keep their own licences and are never stored in this repository: FABDEM (CC BY-NC-SA 4.0), Copernicus
DEM GLO-30, ESA WorldCover (CC BY 4.0), JRC Global Surface Water, GEOGloWS (CC BY 4.0), Copernicus Sentinel-1 data
(via Microsoft Planetary Computer). Sources, versions and hashes: [docs/DATA.md](docs/DATA.md).
