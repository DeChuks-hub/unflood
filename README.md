# Ambaliya

An open 2D flood model for Nigerian rivers. Its numerics are verified against exact solutions, and it is validated
against satellite radar on the 2022 flood at Lokoja, where the Niger and the Benue meet.

> *Ambaliya* is a working name: it is Hausa for "flood". Status: November 2026, research code under active development.

## Why

In 2022, floods in Nigeria killed 662<!--r:nema.deaths--> people and displaced 2.43<!--r:nema.displaced_million--> million, according to the National
Emergency Management Agency. Lokoja, at the confluence of the country's two largest rivers, was among the worst-hit
places. Open, tested flood models that anyone can run and check are still rare for Nigerian rivers.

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

Every number below is checked against `figures/results.json` by `tests/test_claims.py`.

**Verification.** Lake at rest held to ~1e-15<!--r:verify.lake_max_speed:oom--> m/s; mass conserved to better than 1e-13<!--r:verify.mass_max_change:lt-->; convergence order
0.77<!--r:verify.order.stoker-->-0.80<!--r:verify.order.ritter--> with shocks and dry fronts and 0.99<!--r:verify.order.bump--> on smooth flow; Manning's normal depth to 1.0<!--r:verify.normal_depth_error_pct--> %; moving wet/dry
fronts in 2D converge (order 0.92<!--r:verify.order.thacker-->).

![Convergence](figures/convergence.png)

**Validation at Lokoja (2022).** Critical Success Index (CSI; 1 is perfect) and bias (above 1 means too much flooding)
against the Sentinel-1 flood maps, 360<!--r:grid.dx_360--> m grid unless stated. Normal river water is not scored.

| Configuration | 19 Sep | 13 Oct (calibration) | 25 Oct (validation) | 6 Nov (validation) |
|---|---|---|---|---|
| As set up (GEOGloWS discharge, land-cover roughness) | CSI 0.22<!--r:lokoja.as_set_up.2022-09-19.csi-->, bias 4.6<!--r:lokoja.as_set_up.2022-09-19.bias--> | CSI 0.49<!--r:lokoja.as_set_up.2022-10-13.csi-->, bias 2.0<!--r:lokoja.as_set_up.2022-10-13.bias--> | CSI 0.40<!--r:lokoja.as_set_up.2022-10-25.csi-->, bias 2.5<!--r:lokoja.as_set_up.2022-10-25.bias--> | CSI 0.07<!--r:lokoja.as_set_up.2022-11-06.csi-->, bias 14.2<!--r:lokoja.as_set_up.2022-11-06.bias--> |
| River bed inverted from the 19 Sep water levels | CSI 0.25<!--r:lokoja.bed_inverted.2022-09-19.csi-->, bias 3.9<!--r:lokoja.bed_inverted.2022-09-19.bias--> | CSI 0.53<!--r:lokoja.bed_inverted.2022-10-13.csi-->, bias 1.7<!--r:lokoja.bed_inverted.2022-10-13.bias--> | CSI 0.48<!--r:lokoja.bed_inverted.2022-10-25.csi-->, bias 1.7<!--r:lokoja.bed_inverted.2022-10-25.bias--> | CSI 0.12<!--r:lokoja.bed_inverted.2022-11-06.csi-->, bias 7.1<!--r:lokoja.bed_inverted.2022-11-06.bias--> |
| Calibrated on 13 Oct (discharge x0.5<!--r:calibration.q_mult-->, floodplain roughness x1.0<!--r:calibration.fp_mult-->) | CSI 0.26<!--r:lokoja.calibrated_360.2022-09-19.csi-->, bias 3.5<!--r:lokoja.calibrated_360.2022-09-19.bias--> | CSI 0.52<!--r:lokoja.calibrated_360.2022-10-13.csi-->, bias 1.5<!--r:lokoja.calibrated_360.2022-10-13.bias--> | CSI 0.47<!--r:lokoja.calibrated_360.2022-10-25.csi-->, bias 1.7<!--r:lokoja.calibrated_360.2022-10-25.bias--> | CSI 0.10<!--r:lokoja.calibrated_360.2022-11-06.csi-->, bias 9.2<!--r:lokoja.calibrated_360.2022-11-06.bias--> |
| As set up, with the GLO-30 DEM instead of FABDEM | CSI 0.22<!--r:lokoja.glo30.2022-09-19.csi-->, bias 4.5<!--r:lokoja.glo30.2022-09-19.bias--> | CSI 0.49<!--r:lokoja.glo30.2022-10-13.csi-->, bias 2.0<!--r:lokoja.glo30.2022-10-13.bias--> | CSI 0.40<!--r:lokoja.glo30.2022-10-25.csi-->, bias 2.4<!--r:lokoja.glo30.2022-10-25.bias--> | CSI 0.07<!--r:lokoja.glo30.2022-11-06.csi-->, bias 14.0<!--r:lokoja.glo30.2022-11-06.bias--> |
| Calibrated settings on a 180<!--r:grid.dx_180--> m grid (resolution check) | CSI 0.32<!--r:lokoja.calibrated_180.2022-09-19.csi-->, bias 2.9<!--r:lokoja.calibrated_180.2022-09-19.bias--> | CSI 0.51<!--r:lokoja.calibrated_180.2022-10-13.csi-->, bias 1.4<!--r:lokoja.calibrated_180.2022-10-13.bias--> | CSI 0.48<!--r:lokoja.calibrated_180.2022-10-25.csi-->, bias 1.6<!--r:lokoja.calibrated_180.2022-10-25.bias--> | CSI 0.15<!--r:lokoja.calibrated_180.2022-11-06.csi-->, bias 6.2<!--r:lokoja.calibrated_180.2022-11-06.bias--> |
| Calibrated settings on a 90<!--r:grid.dx_90--> m grid (resolution check) | CSI 0.35<!--r:lokoja.calibrated_90.2022-09-19.csi-->, bias 2.2<!--r:lokoja.calibrated_90.2022-09-19.bias--> | CSI 0.49<!--r:lokoja.calibrated_90.2022-10-13.csi-->, bias 1.1<!--r:lokoja.calibrated_90.2022-10-13.bias--> | CSI 0.46<!--r:lokoja.calibrated_90.2022-10-25.csi-->, bias 1.2<!--r:lokoja.calibrated_90.2022-10-25.bias--> | CSI 0.17<!--r:lokoja.calibrated_90.2022-11-06.csi-->, bias 4.3<!--r:lokoja.calibrated_90.2022-11-06.bias--> |

![Hits, misses and false alarms](figures/lokoja_validation.png)

What this shows, honestly:
- **At the flood peak the calibrated model finds 86<!--r:lokoja.calibrated_360.2022-10-13.hit_rate_pct--> % of the observed flood (CSI 0.52<!--r:lokoja.calibrated_360.2022-10-13.csi-->) but floods too
  much.** The false alarms sit in the broad backswamp between the two rivers. **It fails on the recession:** by
  6 November the satellite shows the floodplains emptying while the model keeps them wet.
- **The diagnosis** ([docs/METHOD.md](docs/METHOD.md#7-lokoja-what-we-found-diagnosis-in-order)) found and fixed two
  model-geometry defects: the channel taken from the satellite water map was broken into 54<!--r:diag.channel_pieces_360m--> pieces on the
  360<!--r:grid.dx_360--> m grid, each acting as a weir, and one-cell "staircase" channels needed 32<!--r:channel.one_cell_staircase_extra_pct--> % more depth than straight
  ones. With those fixed, the simulated river levels at the peak were still 4.5<!--r:diag.level_error.as_set_up.niger.median_m--> m (Niger) and 4.3<!--r:diag.level_error.as_set_up.benue.median_m--> m (Benue)
  above the levels the satellite observed, so the unknown river bed was estimated from the 19 Sep water levels as an
  inverse problem.
- **Two independent calibrations agree:** the bed fitted to 19 Sep water levels and the discharge and roughness fitted
  to 13 Oct flood extent score CSI 0.53<!--r:lokoja.bed_inverted.2022-10-13.csi--> and 0.52<!--r:lokoja.calibrated_360.2022-10-13.csi--> at the peak, and 0.48<!--r:lokoja.bed_inverted.2022-10-25.csi--> and 0.47<!--r:lokoja.calibrated_360.2022-10-25.csi--> on the held-out
  25 Oct.
- **Resolution helps the recession but not the peak:** with the settings calibrated at 360<!--r:grid.dx_360--> m, finer grids
  drain the floodplains better (6 Nov CSI 0.10<!--r:lokoja.calibrated_360.2022-11-06.csi-->, 0.15<!--r:lokoja.calibrated_180.2022-11-06.csi--> and 0.17<!--r:lokoja.calibrated_90.2022-11-06.csi-->; bias 9.2<!--r:lokoja.calibrated_360.2022-11-06.bias-->, 6.2<!--r:lokoja.calibrated_180.2022-11-06.bias--> and 4.3<!--r:lokoja.calibrated_90.2022-11-06.bias--> at 360<!--r:grid.dx_360-->, 180<!--r:grid.dx_180--> and 90<!--r:grid.dx_90--> m),
  but they also flood less at the peak (bias 1.5<!--r:lokoja.calibrated_360.2022-10-13.bias-->, 1.4<!--r:lokoja.calibrated_180.2022-10-13.bias--> and 1.1<!--r:lokoja.calibrated_90.2022-10-13.bias--> on 13 Oct). At 90<!--r:grid.dx_90--> m the misses outweigh the
  gain: the model finds only 69<!--r:lokoja.calibrated_90.2022-10-13.hit_rate_pct--> % of the observed flood and the peak CSI falls from 0.52<!--r:lokoja.calibrated_360.2022-10-13.csi--> to 0.49<!--r:lokoja.calibrated_90.2022-10-13.csi-->.
  Settings calibrated on one grid do not carry over unchanged to another. The headline stays at 360<!--r:grid.dx_360--> m, where
  the settings were calibrated, by a rule fixed before the 90<!--r:grid.dx_90--> m run ([docs/decisions.md](docs/decisions.md)).
- **Equifinality, made visible:** across 15<!--r:calibration.runs--> discharge and roughness settings the peak CSI only ranges from
  0.47<!--r:calibration.peak_csi_min--> to 0.52<!--r:calibration.peak_csi_max--> ([figure](figures/calibration_grid.png)). The two best settings (discharge x0.5<!--r:calibration.q_mult--> with floodplain
  roughness x1.0<!--r:calibration.fp_mult-->, and x0.6<!--r:calibration.runner_up_q_mult--> with x0.5<!--r:calibration.runner_up_fp_mult-->) differ by less than 0.001<!--r:calibration.top_two_csi_gap:lt--> in CSI, and an update of the
  global surface-water layer (JRC v1.4 to v1.5), which shapes the river channel and marks the normal water left out
  of the scores, was enough to swap them. Flood extent barely constrains these parameters; water levels do.
- **The over-prediction is structural, not a matter of tuning:** 83<!--r:ensemble.2022-10-13.best_false_alarms_in_always_pct--> % of the calibrated model's false alarms at
  the peak, and 88<!--r:ensemble.2022-11-06.best_false_alarms_in_always_pct--> % on 6 Nov, are flooded by every one of the 15<!--r:ensemble.runs--> settings, while under 1<!--r:ensemble.2022-10-13.observed_in_never_pct:lt--> % of the
  observed flood is missed by all of them (figure below). No discharge or roughness in the range searched removes
  them: the cause lies in what the model leaves out (drainage finer than the grid, infiltration, evaporation) or in
  what the radar cannot see.
- **What the errors mean for people:** about 22,000<!--r:exposure.2022-10-13.observed:about--> people (WorldPop 2020 estimates) live where the radar saw
  flood water on 13 Oct, out of about 680,000<!--r:exposure.population_domain:about--> in the model domain. The calibrated model's flood holds
  2.4<!--r:exposure.2022-10-13.model_over_observed--> times as many at the peak and 9.6<!--r:exposure.2022-11-06.model_over_observed--> times as many on 6 Nov. Radar misses water among buildings, so the
  observed figure is a lower bound, and living where the water was is not the same as being displaced or harmed.
  Still, used for warnings, this model would overstate who is affected, most of all as the water falls.
- **The prime suspect is the inflow:** with a plausible river bed, the observed levels need 45<!--r:diag.matching_q_pct_burn6-->-68<!--r:diag.matching_q_pct_burn10--> % of the
  GEOGloWS discharge. GloFAS, an independent reanalysis, will test that next.

![How many of the calibration settings flood each cell](figures/lokoja_ensemble.png)

![Water levels along the rivers](figures/lokoja_levels.png)

**Performance** (benchmark measured on battery power, which slows this laptop's chip). On a 512<!--r:perf.compare_grid--> x 512<!--r:perf.compare_grid--> test grid,
Python manages 1.1<!--r:perf.python_mcells--> million cell-updates per second and the C++ core 11.0<!--r:perf.cpp_1_mcells--> on one thread and 50<!--r:perf.cpp_n_mcells--> on 12<!--r:perf.threads--> threads (46<!--r:perf.speedup_n_threads-->x).
Skipping dry land, which is exact, makes the real Lokoja case another 3.1<!--r:perf.skip_dry_speedup-->x faster. On mains power, a 72<!--r:lokoja.calibrated_180.days-->-day flood
season took 15<!--r:lokoja.calibrated_180.wall_minutes--> minutes on the 180<!--r:grid.dx_180--> m grid (135,408<!--r:grid.cells_180--> cells, 883,133<!--r:lokoja.calibrated_180.steps--> time steps) and 201<!--r:lokoja.calibrated_90.wall_minutes--> minutes on the 90<!--r:grid.dx_90--> m grid
(541,632<!--r:grid.cells_90--> cells, 1,677,684<!--r:lokoja.calibrated_90.steps--> time steps). On 1536<!--r:perf.scaling_grid--> x 1536<!--r:perf.scaling_grid--> cells the parallel speed-up levels off near 4<!--r:perf.scaling_max_speedup-->x. This
laptop's 12<!--r:perf.logical_cpus--> threads run on two kinds of core, fast and slow, so dynamic scheduling beats static scheduling (by up to
31<!--r:perf.dynamic_over_static_max_pct--> %), and the chip lowers its clock when every core is busy.

![Strong scaling](figures/scaling.png)

## Reproduce

Windows 11 with Python 3.11+ and Visual Studio 2022 Build Tools (or Linux with GCC):

    python -m venv .venv
    .venv\Scripts\python -m pip install -e ".[dev,geo]"     # builds the C++ core
    .venv\Scripts\ambaliya demo                             # a flood in seconds, no data needed
    .venv\Scripts\python -m pytest                          # the verification suite
    .venv\Scripts\python scripts\verify.py                  # verification figures
    .venv\Scripts\python scripts\benchmark.py               # performance figures

To flood your own terrain, start from [examples/quickstart.py](examples/quickstart.py): a few lines from a grid of
bed elevations to a map of the deepest water, with a check that no water is lost.

The real case downloads about 1.9<!--r:data.raw_gb--> GB of public data (no accounts) to `D:\ambaliya-data` (set `AMBALIYA_DATA` to
change it):

    .venv\Scripts\python scripts\fetch_static_data.py
    .venv\Scripts\python scripts\fetch_discharge.py
    .venv\Scripts\python scripts\fetch_sentinel1.py
    .venv\Scripts\python scripts\make_all.py                     # every run, figure and number (hours)

`scripts\make_all.py --skip-runs` rebuilds the figures, `figures/results.json` and the report from existing runs.

## Maps you can open

`scripts/export_maps.py` turns a run into files that open in QGIS (free) or any other GIS: the simulated water
depth (GeoTIFF), the simulated and the satellite-observed flood outlines on each image date (GeoJSON, longitude and
latitude) and a map of hits, misses and false alarms. Each file carries the data credits and the licence, and a
README lists the run's scores.

    .venv\Scripts\python scripts\export_maps.py                      # calibrated, 360 m grid
    .venv\Scripts\python scripts\export_maps.py --run calibrated_90  # the same settings, 90 m grid

These are research outputs from a model with known errors (see Limitations), not flood warnings or official maps.

## Repository

| Path | What |
|---|---|
| `src/ambaliya/kernels.py` | the three key numerical kernels: HLL flux, hydrostatic reconstruction, CFL time step |
| `src/ambaliya/solver1d.py`, `solver2d.py` | Python reference solvers |
| `cpp/` | C++17/OpenMP core, pybind11 bindings, C++ unit tests |
| `src/ambaliya/data/` | downloads: DEMs, land cover, surface water, GEOGloWS, Sentinel-1, GloFAS |
| `src/ambaliya/lokoja.py`, `calibrate.py`, `floodmap.py`, `metrics.py` | the real case, inversion, radar flood mapping, scores |
| `scripts/` | runs, figures, `export_maps.py` (GIS files), `collect_results.py` (every quoted number) and `make_all.py` (the whole pipeline) |
| `tests/` | verification and unit tests (`pytest`); `--kernels=mine` runs them on `exercises/my_kernels.py` |
| `docs/` | [method](docs/METHOD.md), [decisions](docs/decisions.md), [data and licences](docs/DATA.md), [plan](docs/PLAN.md), [references](docs/references.md) |

## Limitations

- **The recession fails.** By 6 Nov the satellite shows the floodplains draining, but the model keeps them wet
  (calibrated CSI 0.10<!--r:lokoja.calibrated_360.2022-11-06.csi-->, bias 9.2<!--r:lokoja.calibrated_360.2022-11-06.bias-->). Water can leave the model's floodplain only over the land surface; the real
  floodplain also soaks into the ground, evaporates and drains through creeks narrower than a grid cell. A finer grid
  helps (CSI 0.17<!--r:lokoja.calibrated_90.2022-11-06.csi--> at 90<!--r:grid.dx_90--> m) but does not fix it.
- **Equifinality.** Different parameters fit equally well: 15<!--r:calibration.runs--> discharge and roughness settings all score
  0.47<!--r:calibration.peak_csi_min--> to 0.52<!--r:calibration.peak_csi_max--> at the peak, and a deeper river bed or less water explain the same water levels. The calibrated
  values are one plausible combination, not measurements; only gauged discharge or a surveyed river bed can separate
  them.
- **What the model leaves out:** rain falling on the floodplain, infiltration and evaporation; the real river bed
  (estimated, not surveyed); gauged discharge (the inflows come from a global model); levees, roads and channels
  narrower than a grid cell (90<!--r:grid.dx_90--> to 360<!--r:grid.dx_360--> m); and second-order accuracy, so fronts are smeared over a few
  cells. The radar, for its part, misses water under trees and among buildings.
- **One event.** The model is tested on a single flood at one confluence, against four radar images. Each calibration
  used one of them, so 25 Oct and 6 Nov are the only held-out tests. How well it does in other years or on other
  rivers is unknown.

More detail: [docs/METHOD.md](docs/METHOD.md#8-known-limitations).

## How this was built

I built Ambaliya with AI coding assistants (Claude, by Anthropic). They let one person do in weeks what would
normally take months, and they made my main job proving every result: each part of the solver is tested against
exact solutions, every number in this README is checked against `figures/results.json` by `tests/test_claims.py`,
and the validation reports where the model fails as well as where it works. Commits written with an assistant say
so in a `Co-Authored-By` line. [docs/LEARN.md](docs/LEARN.md) sets out my plan to rewrite the three core kernels
myself, so that I can explain every line.

## Data and licences

Code: MIT. The data keep their own licences and are never stored in this repository. **Figures and maps made from
them are shared under CC BY-NC-SA 4.0** (non-commercial, with credit, under the same licence), because FABDEM's
licence requires it. Credits, in the words each provider asks for:

- Contains modified Copernicus Sentinel data 2022 (Sentinel-1, via Microsoft Planetary Computer).
- Terrain: FABDEM v1-2 (Hawker et al. 2022), CC BY-NC-SA 4.0.
- Produced using Copernicus WorldDEM-30 © DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018 provided
  under COPERNICUS by the European Union and ESA; all rights reserved.
- © ESA WorldCover project 2021 / Contains modified Copernicus Sentinel data (2021) processed by ESA WorldCover
  consortium.
- Surface water: Source: EC JRC/Google (Pekel et al. 2016).
- Population: WorldPop (www.worldpop.org), 2020 estimates constrained to building footprints (Bondarenko et al.
  2020, doi:10.5258/SOTON/WP00682), CC BY 4.0.
- Contains information from the GEOGloWS ECMWF Streamflow Service which is made available under the CC BY 4.0
  licence.

Sources, versions, hashes, where each credit was checked and known data issues: [docs/DATA.md](docs/DATA.md).
