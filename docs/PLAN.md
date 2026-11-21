# Plan and live checklist

Status values: `todo`, `doing`, `done (commit)`, `blocked (why)`. Update this file as work lands.
The plan was written on Sat 14 Nov 2026 and runs to the v0.1.0 release around 12 Dec 2026, with the neural
surrogate in January 2027. Items finished before the first commit (16 Nov) say "done (first commit)".

## Week 1 (Sun 15 to Sat 21 Nov): Python reference solver and verification

| # | Task | Done when | Status |
|---|---|---|---|
| 1.1 | Environment: `.venv`, dev tools, CI file runs locally | `pytest` passes in `.venv`; see docs/SETUP.md (downloads need the user's OK) | done (first commit), 15 Nov |
| 1.2 | Tests first: write the 1D verification tests before the solver | Lake at rest, closed-box mass conservation, Stoker (wet-bed) and Ritter (dry-bed) dam breaks, each with a tolerance | done (first commit): tests/test_solver1d.py |
| 1.3 | 1D finite-volume solver (HLL flux, hydrostatic reconstruction, wet/dry, Manning friction, adaptive CFL time step) | All 1D tests pass; the user can explain each piece | done (first commit); **the user's rewrite of the three kernels is pending** (docs/LEARN.md, exercises/) |
| 1.4 | 1D convergence study | Error vs grid size plotted; observed order recorded in docs/METHOD.md | done (first commit): scripts/verify.py, figures/convergence.png |
| 1.5 | 2D extension on a uniform raster grid | 2D lake at rest (well-balanced to ~1e-12), 2D mass conservation, radial dam break stays symmetric | done (first commit) |

## Week 2 (Sun 22 to Sat 28 Nov): C++ core and parallel performance

| # | Task | Done when | Status |
|---|---|---|---|
| 2.1 | C++ compiler and build (scikit-build-core + pybind11) | `pip install -e .` builds the extension on Windows | done (first commit), 15 Nov |
| 2.2 | C++17 port of the 2D update | Matches the Python reference within a stated tolerance on every verification case | done (first commit): **bitwise** (frictionless cases on any platform; all cases on Windows; 1e-11 otherwise) |
| 2.3 | OpenMP | The same results for 1, 2, 4 and 8 threads; the time-step reduction is correct | done (first commit): bitwise, static and dynamic schedules; C++ unit tests (CTest) |
| 2.4 | Performance | Cell-updates per second; Python vs C++ speed-up; a strong-scaling plot; medians on a quiet laptop | done (first commit): Python 1.5, C++ 15.7 (1 thread) and 54 (12 threads) M cell-updates/s; scaling ~3x, dynamic > static; dry-cell skipping 3.6x on Lokoja (figures/scaling.png). Rerun on a quiet laptop before the final report |
| 2.5 | Wet/dry test in 2D | Thacker's planar oscillation matches the analytical solution within tolerance | done (first commit) |

## Week 3 (Sun 29 Nov to Sat 5 Dec): Lokoja 2022, the real case

| # | Task | Done when | Status |
|---|---|---|---|
| 3.1 | Data | DEM, land cover, permanent water, discharge and observed extent stored under `D:\ambaliya-data`, with sources and licences in docs/DATA.md | done, 15 Nov (GEOGloWS instead of GloFAS for now; GloFAS waits for the user's EWDS account) |
| 3.2 | Model set-up | Domain, grid, channel burn-in, Manning's n map, inflows, outflow | done (first commit); connected minimum-width channel network |
| 3.3 | Run the 2022 event | Peak period simulated; outputs saved; run manifest | done at 360 m (6 min per season) and 180 m (14 min with dry-cell skipping); 90 m 219 min (done 18 Nov, resumed once from its checkpoint); 360 m stays the headline by the 16 Nov rule. 21 Nov: all rerun on JRC v1.5 with the new best setting (180 m 15 min on mains, 90 m 201 min); 360 m still the headline |
| 3.4 | Compare with satellites | CSI, hit rate, FAR, bias; hit/miss/false-alarm map | done (first commit): first results and diagnosis in docs/METHOD.md section 7 |
| 3.5 | Calibrate (inverse problem) | Roughness multiplier by grid search; equifinality; a held-out check | done (first commit): bed inversion (19 Sep levels) and grid search (13 Oct extent) agree: CSI 0.52-0.53 at the peak, 0.47-0.48 on 25 Oct, ~0.1 on 6 Nov; equifinality shown (figures/calibration_grid.png); 21 Nov, JRC v1.5: the best setting changed from (x0.6, x0.5) to (x0.5, x1), 0.0005 apart. Possible follow-ups: extend the discharge search below x0.5; run the runner-up at 90 m |
| 3.6 | Sensitivity | DEM, channel depth, grid size, discharge | done (first commit): burn depth, roughness, discharge, resolution (360/180 m), DEM (GLO-30 within 0.01 CSI) |
| 3.7 | GloFAS as a second discharge | Second reanalysis compared with GEOGloWS on the image dates | blocked (needs the user's EWDS account and .cdsapirc); scripts/fetch_glofas.py ready |

## Week 4 (Sun 6 to Sat 12 Dec): write-up and release

| # | Task | Done when | Status |
|---|---|---|---|
| 4.1 | Figures from scripts only | Every figure regenerates from raw data with one command | done (first commit): scripts/make_all.py regenerates everything from the downloaded data |
| 4.2 | README | What, why, results, how to reproduce, limitations | done: first full version 15 Nov; 16 Nov every number tied to figures/results.json (tests/test_claims.py) and the limitations written plainly; the user rewrites it in stage 3 |
| 4.3 | Report (~4 pages, PDF) | Problem, method, verification, validation, performance, limitations, next steps; references | draft: report/report.html -> report/ambaliya_report.pdf (4 pages); references verified 16 Nov (docs/references.md); every number tested 16 Nov; the user rewrites it section by section in stage 3 |
| 4.4 | Clean-clone check | A fresh clone reproduces the tests and the headline numbers | done 16 Nov: found and fixed three faults (src/ambaliya/data was never committed; the grid's logs needed runs/ to exist; parallel runs raced to build the input caches). Then a fresh clone with fresh outputs passed the tests and ran make_all.py in 76 min: every score and figure identical, only timings differ. The core was built with CMake, as pip would have fetched its build tools; CI tests the pip install. Repeat before release |
| 4.5 | Public repo (only with the user's yes) | Actions pinned to commit SHAs (done 15 Nov); no secrets or data in history | prepared 19 Nov: history scanned (clean), data credits and the CC BY-NC-SA 4.0 licence for figures and maps, CHANGELOG, release checklist (docs/RELEASE.md); waiting on stage 3 and the user's yes |
| 4.6 | The author writes the three key kernels | `pytest --kernels=mine` passes, then the user's versions replace the reference | todo (author) |

## January 2027: the neural surrogate

| # | Task | Done when | Status |
|---|---|---|---|
| 5.1 | Training set | N simulations at coarse resolution with inflow hydrographs sampled from the 1990-2023 GEOGloWS record | todo (the 34-year record is downloaded) |
| 5.2 | Surrogate (U-Net or Fourier Neural Operator) | CSI vs the solver, depth RMSE, speed-up; 2022 held out | todo |
